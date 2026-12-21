"""Static driver processing and georeferencing.

GIS counterpart of paraview_vis/utils/static_driver.py. Reads grid geometry
(nx, ny, dx, dy and optionally nz, dz from the _p3d namelist), the combined
terrain + building elevation, the domain origin (origin_x, origin_y,
origin_time) and converts the metre-based `bounds` section into grid index
ranges. Everything downstream is written in ABSOLUTE projected coordinates
(crs.palm), so ArcGIS/QGIS place the layers correctly with no manual
shifting.
"""

import re
import datetime

import numpy as np
from netCDF4 import Dataset
from pyproj import CRS

from ..log import debug, get_logger, info, progress, warning
from .thermo import TEMP_PREFIXES as _TEMP_VAR_PREFIXES
from .thermo import CELSIUS_UNITS as _THERMO_CELSIUS_UNITS
from .thermo import CELSIUS_PREFIXES as _THERMO_CELSIUS_PREFIXES
from .thermo import (P_SURFACE_DEFAULT, PT_SURFACE_DEFAULT,
                     TemperatureUnitError, exner_basic_state,
                     fit_basic_state, temperature_scale)

log = get_logger()


# ------------------------------
# 1. GRID CONTAINER
# ------------------------------
class Grid:
    """Everything the conversion stages need to know about the domain:
    grid geometry, origin, origin_time, CRS, the terrain + building
    elevation of the cut subdomain, and the bounds index ranges."""

    __slots__ = ("nx", "ny", "nz", "dx", "dy", "dz",
                 "origin_x", "origin_y", "origin_z", "origin_time",
                 "crs", "crs_raw", "reproj",
                 "zt", "elev", "x_stat", "y_stat", "p3d",
                 "nx0", "nxmax", "ny0", "nymax", "nz0", "nzmax",
                 "zt_min", "zt_max", "zmax_req")

    def rio_crs_candidates(self):
        """CRS candidates for rasterio, best first.

        Handing rasterio a CRS that merely *constructs* is not enough: on
        some GDAL/PROJ installations a PROJ-string CRS builds fine but
        cannot be encoded into a GeoTIFF, and the file ends up with NO
        georeferencing. Explicit WKT is tried first because it needs no
        proj.db lookup, and each candidate is checked for a non-empty WKT
        before being offered.
        """
        import rasterio.crs

        out = []
        for src in (self.crs.to_wkt(), self.crs_raw,
                    "EPSG:{}".format(self.crs.to_epsg())
                    if self.crs.to_epsg() else None):
            if not src:
                continue
            try:
                c = rasterio.crs.CRS.from_user_input(src)
                if c and c.to_wkt():
                    out.append(c)
            except Exception:
                continue
        if not out:
            warning("[static] could not build a rasterio CRS from {} - "
                    "rasters may be written without georeferencing.",
                    self.crs_raw)
        return out

    def rio_crs(self):
        """Best CRS for rasterio, or None."""
        c = self.rio_crs_candidates()
        return c[0] if c else None

    # float64 explicitly, in all three. PALM files store x/y/z (and the
    # surface xs/ys/zs) as float32, and numpy keeps float32 + a Python
    # float in float32: at a UTM northing of 5.5e6 that resolves only
    # 0.5 m, so every absolute y was rounded to the nearest half metre and
    # a 3D wind arrow's y extent with it (a 2 m arrow off by up to ~3 deg).
    def abs_x(self, x_local):
        return np.asarray(x_local, dtype="f8") + self.origin_x

    def abs_y(self, y_local):
        return np.asarray(y_local, dtype="f8") + self.origin_y

    def abs_z(self, z_local):
        """PALM height above the domain base -> height above sea level.

        PALM's z = 0 sits at origin_z, so every zu_3d / zs / terrain value
        is RELATIVE. x and y were already being shifted by origin_x /
        origin_y while z was written raw, which put voxels, LAD, surface
        quads and wind arrows origin_z metres too low - 175 m for the
        Holesovice domain.

        NOT for thermodynamics. exner_basic_state pairs z with
        `surface_pressure`, which is defined as the pressure at the
        model's z = 0; feeding them absolute heights would put a second,
        larger error on every derived temperature. Keep a relative z for
        those and use this only for output geometry.
        """
        return np.asarray(z_local, dtype="f8") + self.origin_z

    def times_to_datetime(self, seconds, tz_aware=False):
        """Absolute timestamps for PALM's time-in-seconds. Entries that are
        NaN or absurdly large (an unwritten time variable left at its
        _FillValue) come back as None rather than overflowing datetime."""
        out = []
        for s in np.atleast_1d(seconds):
            s = float(s)
            if not np.isfinite(s) or abs(s) > 1.0e12:
                out.append(None)
            else:
                dt = self.origin_time + datetime.timedelta(seconds=s)
                # PALM origin_time is UTC. Tagging the datetimes as UTC
                # keeps GDAL from writing them as naive local times into
                # the GeoPackage, which shifts a temporal animation by the
                # local offset.
                out.append(dt.replace(tzinfo=datetime.timezone.utc)
                           if tz_aware else dt)
        return out

    @staticmethod
    def label(dt, it):
        """Timestamp string for an output label, or a record tag when the
        source file carried no usable time value."""
        return (dt.strftime("%Y-%m-%d %H:%M:%S") if dt is not None
                else "record {}".format(it))

    def z_levels(self):
        """PALM zu levels: 0, dz/2, 3dz/2, ..."""
        return np.append(0.0, np.arange(self.dz / 2.0,
                                        (self.nz - 1) * self.dz, self.dz))


# ------------------------------
# 2. P3D NAMELIST PARSER
# ------------------------------
_P3D_KEYS = ("nx", "ny", "nz", "dx", "dy", "dz")

# Namelist keys holding output timing, per product and per averaging mode.
# PALM keeps SEPARATE intervals for 3D and surface output, which is why one
# file can carry 10-minute records and another hourly ones in the same run.
TIME_KEYS = {
    "voxel": (("dt_data_output_av", "skip_time_data_output_av"),
              ("dt_data_output", "skip_time_data_output")),
    "wind": (("dt_data_output_av", "skip_time_data_output_av"),
             ("dt_data_output", "skip_time_data_output")),
    "surfaces": (("dt_dosurf_av", "skip_time_dosurf_av"),
                 ("dt_dosurf", "skip_time_dosurf")),
    # the summary reads all three products, each under its own tag
    "summary": (("dt_data_output_av", "skip_time_data_output_av"),
                ("dt_data_output", "skip_time_data_output")),
    "summary-surface": (("dt_dosurf_av", "skip_time_dosurf_av"),
                        ("dt_dosurf", "skip_time_dosurf")),
    "summary-2d": (("dt_data_output_av", "skip_time_data_output_av"),
                   ("dt_do2d_xy", "skip_time_do2d_xy")),
}


def read_p3d(path):
    """Parse every `key = value` numeric setting from a PALM namelist.

    Assignments are matched wherever they occur, not only when they are
    alone on their line: PALM namelists routinely pack several onto one
    line, e.g.

        nx = 511, ny = 607, nz = 512,
        dx = 1.0, dy = 1.0, dz = 1.0,

    An earlier version anchored the pattern to whole lines and so read
    nothing at all from those two. Fortran's trailing-dot reals
    (`surface_pressure = 1000.`, `pt_surface = 285.`) are matched too: the
    pattern used to demand a digit after the point, silently dropping both,
    so palm2gis fell back to a default instead of the run's own value.

    Comment lines (`!`) are stripped first, so a commented-out or
    documentary value cannot override the real one. Values that are not
    plain numbers - strings, arrays, logicals - are skipped; only the
    scalar numeric settings are of interest here.
    """
    out = {}
    for raw_line in open(path, "r"):
        line = raw_line.split("!", 1)[0]          # drop trailing comments
        for m in re.finditer(
                r"([A-Za-z_][A-Za-z0-9_]*)\s*=\s*"
                r"([-+]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eEdD][-+]?[0-9]+)?)"
                r"\s*(?=[,\s/]|$)",
                line):
            key = m.group(1).lower()
            raw = m.group(2).replace("d", "e").replace("D", "e")
            try:
                val = float(raw)
            except ValueError:
                continue
            # First occurrence wins: PALM applies the first namelist block,
            # and a later &..._parameters block may reuse a name.
            if key not in out:
                out[key] = (int(val) if key.startswith("n")
                            and val.is_integer() else val)
    return out


# ------------------------------
# 2b. PALM BASIC STATE (surface_pressure, pt_surface)
# ------------------------------
# Deriving ta / t_surface / ah from potential temperature needs the basic
# state PALM ITSELF ran with (see thermo). Which source holds it depends on
# the domain, established on real output (holesovice_stern_adapt):
#
#   root domain   - `surface_forcing_surface_pressure` of the dynamic
#                   driver, FIRST value only (PALM does not update the basic
#                   state later), overriding the namelist surface_pressure;
#   nested child  - the namelist surface_pressure. A child p3d normally does
#                   not repeat it, and the child then runs with the PARENT
#                   p3d's value, not with PALM's 1013.25 hPa default;
#   both          - pt_surface from the namelist, own p3d first, then the
#                   parent's.
#
# A config value wins over all of these. Whenever a 3D file of the same
# domain holds both ta and theta, ta / theta is PALM's exact Exner function
# and the result is checked against it (calibrate_basic_state).
_CHILD_P3D_RE = re.compile(r"^(?P<base>.+)_N(?P<n>\d\d)$")
DYN_PRESSURE_VAR = "surface_forcing_surface_pressure"
BASIC_STATE_TOL_K = 0.05          # allowed disagreement with ta / theta


def _hpa_to_pa(raw, where):
    """Namelist surface_pressure (hPa) -> Pa. A four- or six-digit number
    means the namelist was written in Pa instead; take it at face value but
    say so, because PALM itself would have read it as hPa."""
    raw = float(raw)
    if raw > 2000.0:
        # PALM itself would have read raw * 100 Pa.
        warning("[static] {} surface_pressure = {:g} looks like Pa, not hPa - "
                "taking it as {:.0f} Pa; check the namelist.", where, raw, raw)
        return raw
    return raw * 100.0


def domain_files(cfg):
    """(p3d, parent p3d, dynamic driver, child tag) for the configured
    domain. Paths are None when not applicable; nothing is checked for
    existence except the auto-detected dynamic driver."""
    dom = cfg["domain"]
    p3d = cfg.resolve(dom["p3d"]) if dom["p3d"] else None
    parent = child = None
    if p3d is not None:
        m = _CHILD_P3D_RE.match(p3d.name)
        if m:
            child = "N" + m.group("n")
            parent = p3d.with_name(m.group("base"))
    if dom.get("dynamic_driver"):
        dyn = cfg.resolve(dom["dynamic_driver"])
    elif p3d is not None and child is None and p3d.name.endswith("_p3d"):
        dyn = p3d.with_name(p3d.name[:-len("_p3d")] + "_dynamic")
        dyn = dyn if dyn.is_file() else None
    else:
        dyn = None
    return p3d, parent, dyn, child


def _dynamic_surface_pressure(path):
    """First valid surface_forcing_surface_pressure [Pa] of a dynamic
    driver, or None."""
    try:
        with Dataset(path, "r") as nc:
            if DYN_PRESSURE_VAR not in nc.variables:
                return None
            vals = np.ma.masked_invalid(nc.variables[DYN_PRESSURE_VAR][:])
            vals = np.ma.masked_where(np.abs(vals + 9999.0) < 1e-3, vals)
            vals = vals.compressed()
            return float(vals[0]) if vals.size else None
    except OSError as exc:
        warning("[static] cannot read the dynamic driver {} ({}).",
                cfg_disp_path(path), exc)
        return None


def cfg_disp_path(path):
    return getattr(path, "name", str(path))


def resolve_basic_state(cfg, p3d):
    """Fill in cfg surface_pressure [Pa] and pt_surface [K] - the basic
    state PALM ran with - and cross-check them against ta / theta."""
    explicit = cfg.basic_state_explicit()
    p3d_path, parent_path, dyn_path, child = domain_files(cfg)
    own = p3d or {}
    parent = {}
    if parent_path is not None:
        if parent_path.is_file():
            parent = read_p3d(parent_path)
        else:
            debug("[static] parent p3d {} not found.", parent_path)

    # -- surface pressure ----------------------------------------------------
    if explicit["surface_pressure"]:
        p_s, p_src = float(cfg["surface_pressure"]), "the config"
    else:
        p_s = _dynamic_surface_pressure(dyn_path) if dyn_path else None
        p_src = "dynamic driver {}".format(cfg_disp_path(dyn_path))
        if p_s is None and own.get("surface_pressure") is not None:
            p_s = _hpa_to_pa(own["surface_pressure"], "p3d")
            p_src = "p3d {}".format(cfg_disp_path(p3d_path))
        if p_s is None and parent.get("surface_pressure") is not None:
            p_s = _hpa_to_pa(parent["surface_pressure"], "parent p3d")
            p_src = "parent p3d {}".format(cfg_disp_path(parent_path))
        if p_s is None:
            p_s, p_src = P_SURFACE_DEFAULT, "PALM's default"
            # A wrong value shifts derived ta / t_surface / ah by about
            # 0.85 K / 1 % per 10 hPa.
            warning("[static] surface_pressure not found - PALM's default "
                    "{:.2f} hPa assumed.", p_s / 100.0)

    # -- reference potential temperature -------------------------------------
    if explicit["pt_surface"]:
        th, th_src = float(cfg["pt_surface"]), "the config"
    elif own.get("pt_surface") is not None:
        th, th_src = float(own["pt_surface"]), "p3d {}".format(
            cfg_disp_path(p3d_path))
    elif parent.get("pt_surface") is not None:
        th, th_src = float(parent["pt_surface"]), "parent p3d {}".format(
            cfg_disp_path(parent_path))
    else:
        th, th_src = PT_SURFACE_DEFAULT, "PALM's default"
        # A wrong value drifts derived ta / t_surface by about 0.1 K per km
        # per 10 K of error.
        warning("[static] pt_surface not found - PALM's default {:.0f} K "
                "assumed.", th)

    cfg.set_basic_state(p_s, th)
    info("[static] basic state{}: {:.2f} hPa, {:.2f} K",
         " of child {}".format(child) if child else "", p_s / 100.0, th)
    debug("[static] surface_pressure from {}, pt_surface from {}", p_src,
          th_src)
    calibrate_basic_state(cfg, explicit)


def calibrate_basic_state(cfg, explicit=None):
    """Check the basic state against PALM's own ta / theta, when a 3D input
    of this domain holds both.

    ta / theta IS PALM's Exner function, so a linear fit of its horizontal
    mean against z gives the surface pressure and pt_surface PALM used.
    The fit is accepted only when it matches the linear basic state closely
    (a file whose ta was edited, or a synthetic one, may not). A resolved
    value that disagrees is REPLACED by the fit; a value set in the config
    is kept, with a warning.
    """
    explicit = explicit or cfg.basic_state_explicit()
    path = None
    for stage in ("voxel", "wind"):
        f = cfg[stage].get("file_from")
        if f and cfg.resolve(f).is_file():
            path = cfg.resolve(f)
            break
    if path is None:
        return
    try:
        with Dataset(path, "r") as nc:
            axes = z_axes(nc)
            if axes is None or not {"ta", "theta"} <= set(nc.variables):
                debug("[static] {} lacks ta, theta or zu_3d - basic state "
                      "not cross-checked.", cfg_disp_path(path))
                return
            v_ta, v_th = nc.variables["ta"], nc.variables["theta"]
            if v_ta.ndim != 4 or v_ta.shape != v_th.shape:
                return
            z = np.asarray(nc.variables[axes[0]][:], dtype="f8")
            ks = np.where(z > 0)[0]
            if ks.size < 2:
                return
            ks = np.unique(ks[np.linspace(0, ks.size - 1,
                                          min(24, ks.size)).astype(int)])
            sy = max(1, v_ta.shape[2] // 64)
            sx = max(1, v_ta.shape[3] // 64)
            scale = temperature_scale(getattr(v_ta, "units", None), "ta",
                                      dict(cfg["temperature_units"] or {}))

            def _read(v):
                a = np.ma.masked_invalid(
                    v[0, ks, ::sy, ::sx]).astype("f8")
                return np.ma.masked_where(np.abs(a + 9999.0) < 1e-3, a)

            ta, th = _read(v_ta), _read(v_th)
    except (OSError, TemperatureUnitError) as exc:
        warning("[static] basic state not cross-checked against {}: {}",
                cfg_disp_path(path), exc)
        return

    if scale == "C":
        ta = ta + 273.15
    pi_bar = np.ma.masked_where(th < 100.0, ta / th).mean(
        axis=(1, 2)).filled(np.nan)
    fit = fit_basic_state(z[ks], pi_bar)
    if (fit is None or fit[2] > 0.01 or not 150.0 < fit[1] < 400.0
            or not 50000.0 < fit[0] < 110000.0):
        warning("[static] ta / theta in {} fit no PALM basic state{} - "
                "basic state left unchecked.", cfg_disp_path(path),
                "" if fit is None else " (residual {:.3f} K)".format(fit[2]))
        return
    p_fit, th_fit, resid = fit

    p_s, th = cfg["surface_pressure"], cfg["pt_surface"]
    zz = np.array([0.0, float(z[ks[-1]])])
    dT = float(np.max(np.abs(exner_basic_state(zz, p_s, th)
                             - exner_basic_state(zz, p_fit, th_fit)))) \
        * th_fit
    if dT <= BASIC_STATE_TOL_K:
        info("[static] basic state confirmed by {} (within {:.3f} K)",
             cfg_disp_path(path), dT)
        debug("[static] fit: {:.2f} hPa, {:.2f} K, residual {:.4f} K",
              p_fit / 100.0, th_fit, resid)
        return
    if explicit["surface_pressure"] or explicit["pt_surface"]:
        warning("[static] configured basic state is up to {:.2f} K off {} "
                "- kept; remove it to use PALM's.", dT, cfg_disp_path(path))
        debug("[static] configured {:.2f} hPa, {:.2f} K; file fits "
              "{:.2f} hPa, {:.2f} K", p_s / 100.0, th, p_fit / 100.0,
              th_fit)
        return
    warning("[static] basic state is up to {:.2f} K off {} - using its "
            "fit ({:.2f} hPa, {:.2f} K).", dT, cfg_disp_path(path),
            p_fit / 100.0, th_fit)
    debug("[static] fit residual {:.4f} K", resid)
    cfg.set_basic_state(p_fit, th_fit)


# ------------------------------
# 3. STATIC DRIVER + BOUNDS
# ------------------------------
def process_static_driver(cfg):
    """Read the static driver (and optionally the p3d file); return a Grid."""
    progress("Reading the static driver")
    reset_time_windows()          # a fresh run: forget the previous windows

    dom = cfg["domain"]
    bnd = cfg["bounds"]
    g = Grid()
    g.crs_raw = str(cfg["crs"]["palm"])
    g.crs = CRS.from_user_input(g.crs_raw)

    # nz, dz either from p3d or given explicitly (config wins)
    nz, dz = dom["nz"], dom["dz"]
    g.p3d = {}
    if dom["p3d"]:
        g.p3d = read_p3d(cfg.resolve(dom["p3d"]))
        log.debug("p3d: " + ", ".join(
            "{}={}".format(k, g.p3d[k]) for k in sorted(g.p3d)))
        nz = nz if nz is not None else g.p3d.get("nz")
        dz = dz if dz is not None else g.p3d.get("dz")
    if nz is None or dz is None:
        raise RuntimeError("nz/dz not found in p3d and not set in config.")
    g.nz, g.dz = int(nz), float(dz)

    resolve_basic_state(cfg, g.p3d)

    with Dataset(cfg.resolve(dom["static_driver"]), "r") as nc:
        x = np.asarray(nc.variables["x"][:])
        y = np.asarray(nc.variables["y"][:])
        g.nx, g.ny = x.size, y.size
        g.dx = float(x[1] - x[0])
        g.dy = float(y[1] - y[0])

        # horizontal bounds (metres, local coords) -> index ranges
        ix = np.where((x >= bnd.get("x0", -1.0e30))
                      & (x <= bnd.get("xmax", 1.0e30)))[0]
        iy = np.where((y >= bnd.get("y0", -1.0e30))
                      & (y <= bnd.get("ymax", 1.0e30)))[0]
        if ix.size == 0 or iy.size == 0:
            raise RuntimeError("bounds cut leaves an empty domain.")
        g.nx0, g.nxmax = int(ix[0]), int(ix[-1]) + 1
        g.ny0, g.nymax = int(iy[0]), int(iy[-1]) + 1

        # terrain + buildings elevation of the cut subdomain
        zt = np.ma.filled(nc.variables["zt"][g.ny0:g.nymax, g.nx0:g.nxmax],
                          0.0)
        if "buildings_2d" in nc.variables:
            zb = np.ma.filled(
                nc.variables["buildings_2d"][g.ny0:g.nymax, g.nx0:g.nxmax],
                0.0)
            if not np.any(zb > 0.0):
                # Static drivers that describe buildings only in 3D
                # (building_id / building_surface_level) leave buildings_2d
                # entirely at its fill value. The local surface is then bare
                # terrain, so heights above ground reference it even on roofs.
                warning("[static] buildings_2d is empty in the cut - "
                        "heights above ground reference bare TERRAIN, not "
                        "rooftops.")
        else:
            warning("[static] buildings_2d not found in the static "
                    "driver - elevation is terrain only.")
            zb = np.zeros_like(zt)
        g.zt = zt
        g.elev = zt + zb
        g.x_stat = x[g.nx0:g.nxmax]
        g.y_stat = y[g.ny0:g.nymax]

        # vertical index range from zmax (height above the highest surface)
        g.zt_min = float(np.min(zt))
        g.zt_max = float(np.max(g.elev))
        z = g.z_levels()
        g.nz0 = int(max(np.searchsorted(z, g.zt_min) - 1, 0))
        zmax = bnd.get("zmax", 1.0e30)
        g.zmax_req = float(zmax)
        g.nzmax = int(min(np.searchsorted(z, g.zt_max + zmax) + 1, z.size))

        # domain origin
        g.origin_x = float(nc.origin_x)
        g.origin_y = float(nc.origin_y)
        g.origin_z = float(dom["origin_z"]) if dom.get("origin_z") is not None \
            else float(getattr(nc, "origin_z", 0.0))
        g.origin_time = _parse_origin_time(dom["origin_time"],
                                           getattr(nc, "origin_time", None))

    # Output CRS mapping. Built after the cut is known, since the
    # resampled grids of the netCDF outputs cover exactly the cut.
    from .reproject import Reprojection
    g.reproj = Reprojection(g, cfg["crs"].get("output"),
                            cfg["crs"].get("resampling") or "conservative")
    if not g.reproj.identity:
        info("[static] output CRS {} (grids resampled: {})",
             g.reproj.crs.name, g.reproj.method)

    info("[static] {} x {} x {} pts, d = {}/{}/{} m, origin "
         "({:.2f}, {:.2f})", g.nx, g.ny, g.nz, g.dx, g.dy, g.dz,
         g.origin_x, g.origin_y)
    debug("[static] crs: {}", cfg["crs"]["palm"])
    info("[static] cut x[{}:{}] y[{}:{}] z[{}:{}], t0 = {}",
         g.nx0, g.nxmax, g.ny0, g.nymax, g.nz0, g.nzmax, g.origin_time)
    if g.origin_z:
        info("[static] origin_z = {:.2f} m - z output is height above sea "
             "level.", g.origin_z)
    else:
        # 3D layers then sit too low in ArcGIS Pro.
        warning("[static] origin_z is 0 - z is height above the domain base, "
                "not sea level; set domain.origin_z.")
    return g


# ------------------------------
# 3b. TIME ZONES
# ------------------------------
# Everything inside palm2gis runs on UTC: origin_time is converted to UTC
# when it is read, and so is every time the user writes with a zone. A
# time written WITHOUT a zone is UTC.
_ZONE_RE = re.compile(
    r"^(?P<rest>.*?\d)\s*(?P<zone>Z|UTC|GMT|[+-]\d{1,2}(?::?\d{2})?"
    r"|[A-Za-z][A-Za-z_+-]*/[A-Za-z0-9_+/-]+)$")


def parse_zone(text, key=""):
    """A tzinfo for "Z", "UTC", "+02", "+02:00", "-0530" or an IANA name
    such as "Europe/Prague". RuntimeError if it is none of these."""
    z = text.strip()
    if z.upper() in ("Z", "UTC", "GMT"):
        return datetime.timezone.utc
    m = re.match(r"^([+-])(\d{1,2})(?::?(\d{2}))?$", z)
    if m:
        sign, hh, mm = m.groups()
        delta = datetime.timedelta(hours=int(hh), minutes=int(mm or 0))
        if delta > datetime.timedelta(hours=14):
            raise RuntimeError("{}: UTC offset {!r} is out of range."
                               .format(key or "time", z))
        return datetime.timezone(-delta if sign == "-" else delta)
    try:
        from zoneinfo import ZoneInfo, ZoneInfoNotFoundError
    except ImportError:                          # Python < 3.9
        raise RuntimeError("{}: time zone names need Python 3.9 or newer; "
                           "give a UTC offset such as +02 instead."
                           .format(key or "time"))
    try:
        return ZoneInfo(z)
    except (ZoneInfoNotFoundError, ValueError):
        raise RuntimeError(
            "{}: unknown time zone {!r}. Use an IANA name such as "
            "Europe/Prague, a UTC offset such as +02, or UTC. (On Windows "
            "the zone names need the tzdata package: pip install tzdata.)"
            .format(key or "time", z))


def split_zone(text, key=""):
    """("2023-08-24 07:00", tzinfo) from "2023-08-24 07:00 Europe/Prague";
    (text, None) when *text* names no zone."""
    m = _ZONE_RE.match(text.strip())
    if not m or ":" not in m.group("rest"):
        return text.strip(), None
    return m.group("rest").strip(), parse_zone(m.group("zone"), key)


def to_utc(dt, tz=None):
    """Naive UTC datetime from *dt*: aware, or naive in zone *tz* (naive
    with no *tz* is already UTC)."""
    if dt.tzinfo is None and tz is not None:
        dt = dt.replace(tzinfo=tz)
    if dt.tzinfo is not None:
        dt = dt.astimezone(datetime.timezone.utc).replace(tzinfo=None)
    return dt


def _parse_origin_time(override, nc_attr):
    """origin_time from the config override or the static driver attribute,
    as a naive UTC datetime.

    PALM writes it with a UTC offset ('2023-08-23 19:00:00 +00'). The
    offset is HONOURED: '2023-08-23 21:00:00 +02' is 19:00 UTC. Up to
    0.40.0 it was dropped, which shifted every time by the offset. With no
    zone at all the time is taken as UTC, as PALM documents it.
    """
    s = override or nc_attr
    if not s:
        warning("[static] origin_time not found - using "
                "2000-01-01 00:00:00 UTC (set domain.origin_time).")
        return datetime.datetime(2000, 1, 1)
    if isinstance(s, datetime.datetime):        # YAML parsed the override
        return to_utc(s)
    rest, tz = split_zone(str(s), "origin_time")
    m = re.match(r"^(\d{4}-\d{2}-\d{2})[ T](\d{2}:\d{2}(?::\d{2})?)$",
                 rest.strip())
    if not m:
        raise RuntimeError(f"Cannot parse origin_time: {s}")
    hms = m.group(2) if m.group(2).count(":") == 2 else m.group(2) + ":00"
    dt = datetime.datetime.strptime(m.group(1) + " " + hms,
                                    "%Y-%m-%d %H:%M:%S")
    utc = to_utc(dt, tz)
    if utc != dt:
        info("[static] origin_time {} = {} UTC.", str(s).strip(),
             utc.strftime("%Y-%m-%d %H:%M:%S"))
    return utc


# ------------------------------
# 4. SHARED TIME SELECTION
# ------------------------------
def infer_time_params(grid, tag, source=""):
    """Output interval and first-record time for a stage, from the p3d.

    PALM writes averaged output at
        skip_time_* + n * dt_*
    with the FIRST record one full interval after the skip time, and it
    keeps separate settings for 3D output (`dt_data_output_av`) and
    surface output (`dt_dosurf_av`) - which is why one file in a run can
    hold 10-minute records and another hourly ones.

    Returns (step, start, key) or (None, None, None) when the namelist
    does not say. The averaged keys are preferred for a file whose name
    marks it as averaged.
    """
    p3d = getattr(grid, "p3d", None) or {}
    if not p3d:
        return None, None, None

    variants = TIME_KEYS.get(tag)
    if not variants:
        return None, None, None
    if "_av" not in str(source):          # instantaneous output: try it first
        variants = tuple(reversed(variants))

    for dt_key, skip_key in variants:
        step = p3d.get(dt_key)
        if step and step > 0:
            skip = float(p3d.get(skip_key, 0.0) or 0.0)
            return float(step), skip + float(step), dt_key
    return None, None, None


# ------------------------------
# 4b. TIME WINDOW PARSING
# ------------------------------
# `skip_times` / `n_times` count RECORDS, and a record means a different
# amount of wall-clock time in each file: PALM keeps separate output
# intervals for 3D and surface output, so record 18 of a 10-minute 3D file
# is 3 hours in while record 18 of an hourly surface file is 18 hours in.
# Selecting the same index range from both therefore converts two
# completely different periods. `bounds.time_from` / `time_to` state the
# window ONCE, in time, and every stage resolves it against its own file.
_UNIT_S = {"s": 1.0, "sec": 1.0, "secs": 1.0, "second": 1.0, "seconds": 1.0,
           "m": 60.0, "min": 60.0, "mins": 60.0, "minute": 60.0,
           "minutes": 60.0,
           "h": 3600.0, "hr": 3600.0, "hrs": 3600.0, "hour": 3600.0,
           "hours": 3600.0,
           "d": 86400.0, "day": 86400.0, "days": 86400.0}

_OFFSET_RE = re.compile(r"^([-+]?\d+(?:\.\d+)?)\s*([a-zA-Z]*)$")
_STAMP_RE = re.compile(r"^(\d{4})-(\d{1,2})-(\d{1,2})[ T](\d{1,2}):(\d{2})"
                       r"(?::(\d{2}))?$")
_CLOCK_RE = re.compile(r"^(\d{1,2}):(\d{2})(?::(\d{2}))?$")


def parse_time_bound(value, origin_time, key, after=None):
    """One end of the bounds.time_from / time_to window.

    Returns (seconds_since_origin_time, absolute_datetime_or_None), or
    (None, None) when the value is unset. Accepted forms:

        3600            seconds since origin_time (a bare number)
        "6h" / "90min"  the same, with a unit (s/min/h/d)
        "2023-08-24 13:00:00"   an absolute timestamp
        "13:00"         a clock time - the FIRST occurrence at or after
                        origin_time (or after `after`, so a window like
                        "22:00" -> "02:00" crosses midnight correctly)

    Timestamps and clock times are UTC unless they name a zone:
    "2023-08-24 15:00 Europe/Prague", "15:00 +02", "13:00 UTC". Every
    result is UTC.

    YAML quirks worth knowing: an unquoted `2023-08-24 13:00:00` is parsed
    by YAML itself into a datetime (handled here), while an unquoted
    `13:00:00` becomes the sexagesimal integer 46800 - which would be read
    as seconds. Clock times must be QUOTED.
    """
    if value is None or value == "":
        return None, None

    origin = getattr(origin_time, "year", None) and origin_time or None

    def _to_pair(dt, tz=None):
        # Aware (YAML parsed an offset) or zoned by the user: to UTC, the
        # clock origin_time is held in. Dropping the zone instead - as up
        # to 0.40.0 - read 07:00+02:00 as 07:00 UTC.
        dt = to_utc(dt, tz)
        if origin is None:
            raise RuntimeError(
                "{} is a timestamp, but the domain origin_time is unknown - "
                "give domain.origin_time, or use seconds instead."
                .format(key))
        return (dt - origin).total_seconds(), dt

    if isinstance(value, bool):
        raise RuntimeError("{}: expected a time, got {!r}.".format(key, value))
    if isinstance(value, datetime.datetime):     # YAML parsed it for us
        return _to_pair(value)
    if isinstance(value, datetime.date):
        return _to_pair(datetime.datetime(value.year, value.month, value.day))
    if isinstance(value, (int, float)):
        return float(value), None

    s, tz = split_zone(str(value), key)

    m = _STAMP_RE.match(s)
    if m:
        y, mo, d, hh, mm, ss = m.groups()
        return _to_pair(datetime.datetime(int(y), int(mo), int(d), int(hh),
                                          int(mm), int(ss or 0)), tz)

    m = _CLOCK_RE.match(s)
    if m:
        hh, mm, ss = m.groups()
        if origin is None:
            raise RuntimeError(
                "{}: a clock time needs the domain origin_time to be "
                "resolved.".format(key))
        # The first occurrence at or after the reference, both read on the
        # clock of the zone given (UTC when none): '07:00 Europe/Prague'
        # is 07:00 Prague time, whatever UTC date that falls on.
        ref = after if after is not None else origin
        zone = tz or datetime.timezone.utc
        ref_local = ref.replace(tzinfo=datetime.timezone.utc) \
            .astimezone(zone)
        cand = datetime.datetime.combine(
            ref_local.date(), datetime.time(int(hh), int(mm), int(ss or 0)))
        while to_utc(cand, zone) < ref:          # roll into the next day(s)
            cand += datetime.timedelta(days=1)
        return _to_pair(cand, zone)
    if tz is not None:
        raise RuntimeError(
            "{}: a time zone goes with a timestamp or a clock time, not "
            "with {!r}.".format(key, s))

    m = _OFFSET_RE.match(s)
    if m:
        num, unit = m.groups()
        unit = (unit or "s").lower()
        if unit not in _UNIT_S:
            raise RuntimeError(
                "{}: unknown time unit {!r} in {!r} (use s, min, h or d)."
                .format(key, unit, s))
        return float(num) * _UNIT_S[unit], None

    raise RuntimeError(
        "{}: cannot read {!r} as a time. Use seconds (3600), a unit "
        "(\"6h\"), a timestamp (\"2023-08-24 13:00:00\") or a quoted clock "
        "time (\"13:00\").".format(key, s))


def parse_time_every(value, key="bounds.time_every"):
    """time.every - the spacing of the records to keep, in SECONDS.

    The unit is REQUIRED ("30min", "1h", "600s"), so the config says what
    it means: a bare 30 could be seconds (as in time.from) or minutes.
    None / "" means every record.
    """
    if value is None or value == "":
        return None
    hint = ("Give it with a unit, e.g. every: 30min (or 1h, 600s); "
            "null keeps every record.")
    if isinstance(value, bool):
        raise RuntimeError("{}: expected an interval, got {!r}. {}".format(
            key, value, hint))
    if isinstance(value, (int, float)):
        raise RuntimeError(
            "{}: {!r} has no unit - minutes or seconds? {}".format(
                key, value, hint))
    m = _OFFSET_RE.match(str(value).strip())
    if not m:
        raise RuntimeError("{}: cannot read {!r} as an interval. {}".format(
            key, value, hint))
    num, unit = m.groups()
    if not unit:
        raise RuntimeError(
            "{}: {!r} has no unit - minutes or seconds? {}".format(
                key, value, hint))
    unit = unit.lower()
    if unit not in _UNIT_S:
        raise RuntimeError(
            "{}: unknown time unit {!r} in {!r} (use s, min, h or d)."
            .format(key, unit, value))
    sec = float(num) * _UNIT_S[unit]
    if not sec > 0:
        raise RuntimeError("{}: the interval must be positive, got {!r}."
                           .format(key, value))
    return sec


def _thin_records(its, times, every, anchor, grid, label):
    """Keep the records of *its* that fall on anchor + n * every.

    The grid is anchored on time.from (or origin_time), NOT on the first
    record of the file, so a 10-minute 3D file and an hourly surface file
    keep the same moments.
    """
    idx = np.asarray(its, dtype=int)
    t = times[idx]
    if not np.isfinite(t).all():
        raise RuntimeError(
            "{}time.every needs real timestamps, but this file carries "
            "none and none could be rebuilt. Set advanced.time_axis.step, "
            "or remove time.every.".format(label))
    d = np.diff(t)
    file_dt = float(np.median(d)) if d.size else None
    tol = float(np.clip(0.5 * file_dt, 1.0, 60.0)) if file_dt else 1.0
    tol = min(tol, 0.1 * every)
    phase = np.mod(t - anchor, every)
    keep = np.minimum(phase, every - phase) <= tol
    kept = [int(i) for i in idx[keep]]

    def _mins(sec):
        return "{:g} min".format(sec / 60.0)

    if file_dt and every < file_dt - tol:
        warning("{}time.every = {} is finer than this file's own interval "
                "({}) - every record kept.", label, _mins(every),
                _mins(file_dt))
    elif file_dt and abs(every / file_dt - round(every / file_dt)) \
            * file_dt > tol:
        warning("{}time.every = {} is not a multiple of this file's "
                "interval ({}) - only records that land on it are kept.",
                label, _mins(every), _mins(file_dt))
    if not kept:
        raise RuntimeError(
            "{}time.every = {} keeps no record: none of the {} selected "
            "record(s) ({} .. {}) falls on a multiple of it counted from "
            "{}.".format(label, _mins(every), idx.size,
                         _fmt_stamp(grid, float(t[0])),
                         _fmt_stamp(grid, float(t[-1])),
                         _fmt_stamp(grid, anchor)))
    info("{}time.every = {}: {} of {} records kept.", label, _mins(every),
         len(kept), idx.size)
    return kept


# Windows already resolved in this run, so a later stage can notice that it
# is converting a different period than an earlier one - the exact failure
# that index-based selection causes across files of unequal interval.
_RUN_WINDOWS = {}


def reset_time_windows():
    """Forget the per-stage windows of a previous run (same process)."""
    _RUN_WINDOWS.clear()


def _fmt_stamp(grid, seconds):
    """`seconds` as a timestamp when origin_time is known, else as s."""
    if grid is not None and getattr(grid, "origin_time", None) is not None \
            and np.isfinite(seconds):
        dt = grid.times_to_datetime([seconds])[0]
        if dt is not None:
            return dt.strftime("%Y-%m-%d %H:%M:%S UTC")
    return "{:g} s".format(seconds)


def select_times(cfg, nc, tag="", grid=None, source=""):
    """Timestep indices to convert, plus the time value of every record.

    Two ways to pick the window:

    * bounds.time_from / time_to - a window in TIME. Each file is matched
      on its own time axis, so a 10-minute 3D file and an hourly surface
      file both come back covering the same period. Prefer this whenever
      more than one stage runs.
    * bounds.skip_times / n_times (or time_end) - a window in RECORD
      INDICES, clamped per file. Simple, but index n means a different
      moment in files written at different intervals.

    `times` is returned FULL LENGTH and aligned with the file's record
    dimension (NaN where a record carries no usable time), because callers
    index it with the returned record indices.

    PALM pads unwritten records at the end of a file with the time variable's
    _FillValue (a large integer), so trailing fill entries are dropped. A
    file whose time variable is fill/masked THROUGHOUT still has usable data
    records - its times are rebuilt from the p3d rather than leaving nothing
    to convert.
    """
    label = "[{}] ".format(tag) if tag else ""
    bnd = cfg["bounds"]

    if "time" not in nc.variables:
        raise RuntimeError("No 'time' variable in the file.")
    tvar = nc.variables["time"][:]
    raw = np.atleast_1d(np.squeeze(np.ma.getdata(tvar).astype("f8")))
    mask = np.atleast_1d(np.squeeze(np.ma.getmaskarray(tvar)))
    if mask.shape != raw.shape:
        mask = np.zeros(raw.shape, dtype=bool)

    # fill/sentinel detection: masked, non-finite, or absurdly large
    bad = mask | ~np.isfinite(raw) | (np.abs(raw) > 1.0e15)
    fv = getattr(nc.variables["time"], "_FillValue", None)
    if fv is not None:
        bad |= raw == float(fv)

    n_all = raw.size
    step = bnd.get("time_step")
    start = bnd.get("time_start") or 0.0
    src_key = None
    if step is None and grid is not None:
        # Nothing set by hand: ask the namelist for this stage's interval.
        step, start_auto, src_key = infer_time_params(grid, tag, source)
        if step:
            start = (bnd.get("time_start")
                     if bnd.get("time_start") else start_auto)
    if bad.all():
        # Some PALM surface files are written with the time variable left at
        # its _FillValue (~1e36). Those numbers are not times - using them
        # would put every record ~3e29 years after origin_time (and overflow
        # datetime). Reconstruct from the configured interval if given,
        # otherwise carry NaN and let each stage fall back to record indices.
        if step:
            times = start + float(step) * np.arange(n_all)
            origin = ("the p3d ({} = {:g} s)".format(src_key, step)
                      if src_key else
                      "bounds.time_start/time_step")
            warning("{}time variable is all fill - rebuilt, every {:g} s.",
                    label, step)
            debug("{}time rebuilt from {}: start {:g} s, every {:g} s.",
                  label, origin, start, step)
        else:
            times = np.full(n_all, np.nan)
            warning("{}time variable is all fill - using record indices "
                    "(set bounds.time_step).", label)
        good = np.ones(n_all, dtype=bool)
        n_valid = n_all
    else:
        # Times stay FULL LENGTH with NaN in the fill slots: the indices
        # returned here are used to index the DATA arrays as well, so
        # compacting the time array would shift every label after a gap.
        times = np.where(bad, np.nan, raw)
        good = ~bad
        n_valid = int(np.argmax(bad)) if bad.any() else n_all
        if bad[:n_valid].any():          # fill in the middle: keep all good
            n_valid = int(good.sum())
        else:                            # trailing fill: nothing past n_valid
            good = good & (np.arange(n_all) < n_valid)
        if int(good.sum()) < n_all:
            debug("{}{} of {} records are fill/masked and were dropped.",
                  label, n_all - int(good.sum()), n_all)

    # ---- window in TIME (preferred: file-interval independent) ----------
    origin_time = getattr(grid, "origin_time", None) if grid is not None \
        else None
    t0, dt0 = parse_time_bound(bnd.get("time_from"), origin_time,
                               "bounds.time_from")
    t1, dt1 = parse_time_bound(bnd.get("time_to"), origin_time,
                               "bounds.time_to", after=dt0)
    by_time = t0 is not None or t1 is not None

    if by_time:
        if t0 is not None and t1 is not None and t1 < t0:
            raise RuntimeError(
                "bounds.time_to ({:g} s) is before bounds.time_from ({:g} s)."
                .format(t1, t0))
        for key in ("skip_times", "n_times", "time_end"):
            val = bnd.get(key)
            if val not in (None, 0, 99999):
                warning("{}bounds.{} = {} is ignored: the window is set by "
                        "bounds.time_from/time_to.", label, key, val)
        usable = good & np.isfinite(times)
        if not usable.any():
            raise RuntimeError(
                "bounds.time_from/time_to need real timestamps, but this "
                "file carries none and none could be rebuilt. Set "
                "bounds.time_step (and time_start), or select by "
                "skip_times/n_times instead.")
        # PALM writes output at the first model timestep AT OR AFTER the
        # target, so record times carry a residue: this run's hourly
        # surface file holds 3600.73, 7200.73, ... A record nominally at
        # 16:00 is really at 16:00:00.73, and an exact comparison against
        # `time_to: "16:00:00"` silently dropped it - the window looked
        # exclusive at the end when it is meant to be inclusive. Match with
        # a tolerance tied to the file's OWN spacing, so the residue cannot
        # cost a record while the next one stays safely out.
        tol = 1.0
        tv_all = times[usable]
        if tv_all.size > 1:
            step_file = float(np.median(np.diff(tv_all)))
            if np.isfinite(step_file) and step_file > 0:
                tol = float(np.clip(0.5 * step_file, 1.0, 60.0))
        keep = usable.copy()
        if t0 is not None:
            keep &= times >= t0 - tol
        if t1 is not None:
            keep &= times <= t1 + tol
        its = [int(i) for i in np.flatnonzero(keep)]
        if not its:
            tv = times[usable]
            raise RuntimeError(
                "No timesteps in the requested window: bounds.time_from/"
                "time_to ask for {} .. {}, while this file covers {} .. {} "
                "({} record(s)).".format(
                    _fmt_stamp(grid, t0) if t0 is not None else "start",
                    _fmt_stamp(grid, t1) if t1 is not None else "end",
                    _fmt_stamp(grid, float(tv.min())),
                    _fmt_stamp(grid, float(tv.max())), tv.size))
    # ---- window in RECORD INDICES (the original behaviour) --------------
    else:
        skip = bnd["skip_times"]

        # `n_times` is a COUNT of records to keep, starting at skip_times. It
        # used to be passed straight to range() as the END index, so it
        # behaved as "stop at record n_times" instead: skip_times=10 with
        # n_times=5 selected nothing at all, and the error message had to
        # explain that n_times must exceed skip_times. The name said count,
        # the code meant end index. `time_end` is available for anyone who
        # wants the old exclusive-end meaning explicitly.
        end = bnd.get("time_end")
        if end is not None:
            stop = min(int(end), n_valid)
        else:
            want = bnd["n_times"]
            stop = n_valid if want >= 99999 else min(skip + int(want), n_valid)
        its = [i for i in range(skip, stop) if good[i]]
        if not its:
            raise RuntimeError(
                "No timesteps selected: this file holds {} usable record(s) "
                "(of {} in the time dimension), while bounds.skip_times={} "
                "and bounds.{}={}. Lower skip_times, raise the count, or "
                "select by time with bounds.time_from/time_to.".format(
                    n_valid, n_all, skip,
                    "time_end" if end is not None else "n_times",
                    end if end is not None else bnd["n_times"]))

    # ---- snap to the nominal output interval ----------------------------
    times = regularize_times(times, its, grid, tag, source)

    # ---- every n minutes (time.every) -----------------------------------
    every = parse_time_every(bnd.get("time_every"))
    if every:
        its = _thin_records(its, times, every, t0 if t0 is not None else 0.0,
                            grid, label)

    # ---- report, and cross-check against the other stages ---------------
    sel_t = times[np.asarray(its)]
    span = ""
    if np.isfinite(sel_t).all():
        span = " ({} .. {})".format(_fmt_stamp(grid, float(sel_t[0])),
                                    _fmt_stamp(grid, float(sel_t[-1])))
    if len(its) == n_all:
        debug("{}all {} records selected{}.", label, n_all, span)
    else:
        info("{}{} record(s), {}..{} of {}, selected{}.", label, len(its),
             its[0], its[-1], n_all, span)

    if np.isfinite(sel_t).all() and tag:
        lo, hi = float(sel_t[0]), float(sel_t[-1])
        for other, (o_lo, o_hi, o_tag) in _RUN_WINDOWS.items():
            if other == tag:
                continue
            if hi < o_lo or lo > o_hi:    # no overlap at all
                # Record indices mean different times in files of unequal
                # output interval.
                warning("{}window {} .. {} does not overlap [{}] ({} .. {}) - "
                        "set bounds.time_from/time_to to align the stages.",
                        label, _fmt_stamp(grid, lo), _fmt_stamp(grid, hi),
                        o_tag, _fmt_stamp(grid, o_lo), _fmt_stamp(grid, o_hi))
                break
        _RUN_WINDOWS[tag] = (lo, hi, tag)

    return its, times


# ------------------------------
# 4c. REGULAR TIME AXIS
# ------------------------------
# PALM writes output at the first model timestep AT OR AFTER each target
# time, so record times carry a residue that varies from record to record:
# 600.4, 1200.9, 1800.2 ... Rounding to whole seconds leaves 601, 600,
# 599 s steps, and ArcGIS Pro reads such a voxel time axis as IRREGULAR
# (no fixed interval for the time slider). The nominal times are what the
# run was configured to output, so the residue is snapped away.
def regularize_times(times, its, grid=None, tag="", source=""):
    """*times* with the selected finite records snapped to a regular grid.

    The grid is `start + n * step`: the p3d output interval when the
    namelist gives one, otherwise the median spacing of the file anchored
    on its first record. Snapping is applied only when every selected
    record lies within 10 % of a step (at most 60 s) of a grid point;
    anything larger is a genuine irregularity and is left as written, with
    a warning. Missing records (a gap of two or more steps) are warned
    about too, since ArcGIS reads that axis as irregular as well.
    """
    label = "[{}] ".format(tag) if tag else ""
    times = np.array(times, dtype="f8", copy=True)
    idx = np.asarray(its, dtype=int)
    if idx.size < 2:
        return times
    t = times[idx]
    fin = np.isfinite(t)
    if fin.sum() < 2:
        return times
    tf = t[fin]

    # Candidate grids (step, start): the p3d interval, and the file's own
    # median and smallest spacing - the latter so a missing record still
    # resolves the true interval - each rounded to whole minutes, tens of
    # seconds and seconds. The one that fits the records most closely wins.
    candidates = []
    step_p3d, start_p3d, _ = (infer_time_params(grid, tag, source)
                              if grid is not None else (None, None, None))
    if step_p3d:
        candidates.append((float(step_p3d), float(start_p3d), "p3d"))
    d = np.diff(tf)
    if d.size and np.all(d > 0):
        for base in (float(np.median(d)), float(d.min())):
            for q in (60.0, 10.0, 1.0):
                step_f = round(base / q) * q
                if step_f > 0:
                    candidates.append((step_f, round(tf[0] / q) * q,
                                       "file"))

    best = None
    for step, start, origin in candidates:
        n = np.round((tf - start) / step)
        snapped = start + n * step
        resid = float(np.max(np.abs(tf - snapped)))
        if resid > min(0.1 * step, 60.0) or np.any(np.diff(n) < 1):
            continue
        # A residue within a couple of model timesteps is PALM's normal
        # overshoot: take the first (roundest) such grid, so hourly output
        # lands on 3600 s rather than 3601 s. Beyond that, the closest fit.
        rank = 0.0 if resid <= 2.0 else resid
        if best is None or rank < best[0]:
            best = (rank, resid, step, origin, n, snapped)

    if best is not None:
        _, resid, step, origin, n, snapped = best
        out = t.copy()
        out[fin] = snapped
        times[idx] = out
        if resid > 0.0:
            debug("{}record times snapped to a regular {:g} s interval "
                  "(from the {}), residue up to {:.2f} s.",
                  label, step, origin, resid)
        gaps = np.flatnonzero(np.diff(n) != 1)
        if gaps.size:
            warning("{}{} gap(s) in the records (e.g. {:g} -> {:g} s): "
                    "irregular time axis.", label, gaps.size,
                    snapped[gaps[0]], snapped[gaps[0] + 1])
        return times

    warning("{}record times are irregular (steps {:g} .. {:g} s).", label,
            float(d.min()) if d.size else 0.0,
            float(d.max()) if d.size else 0.0)
    return times


# ------------------------------
# 5. RAW-INPUT GUARD
# ------------------------------
# palm2gis reads RAW (or join-only) PALM output: local metre coordinates,
# temperatures in kelvin, original variable layout. Files processed by the
# palm_postproc `coord` step carry ABSOLUTE projected coordinates and
# degrees-C temperatures; feeding one in here would add origin_x/origin_y a
# second time (layers land ~440 km off for UTM 33N Prague) and break the
# ta-from-theta derivation. `coord` marks its work unambiguously, so this
# is detected and rejected with an explanation instead of failing silently.

# _TEMP_VAR_PREFIXES and the unit lists are imported from thermo.py
# (single source of truth). The local copy this replaces listed
# "degrees_c" but not "degree_c", so it missed PALM's own truncated
# "degree_" entirely.
#
# `ta*` is deliberately EXCLUDED from the Celsius signal below. PALM
# writes `ta` and `ta_2m*` in degrees Celsius natively, so "this
# temperature is in degC" is not evidence of post-processing for those -
# it is what a raw file looks like. Only the variables PALM writes in
# kelvin (theta*, tsurf*, t_surf*) can testify here.
_COORD_EVIDENCE_PREFIXES = ("theta", "tsurf", "t_surf")


# Which PALM product each stage needs, and how to recognise it. `file_from`
# is one key name across four stages that want three DIFFERENT files, which
# is easy to get wrong and previously surfaced as a confusing KeyError deep
# inside a stage ("no variable 'theta_surface'") rather than "this is the
# 3D file, surfaces wants the SURFACE_DATA one".
PRODUCTS = {
    "3d": ("3D output", "DATA_3D_NETCDF*",
           "gridded volume: dimensions x, y, zu_3d/zw_3d (or zu/zw)"),
    "surface": ("surface output", "SURFACE_DATA_NETCDF*",
                "unstructured surface elements listed along the s "
                "dimension"),
    "static": ("static driver", "*_static*",
               "the domain description: zt, buildings, lad - no time axis"),
    "2d": ("2D cross-section output", "DATA_2D_XY/XZ/YZ_NETCDF*",
           "single slices on zu_xy, zu_xz or zu_yz, not a volume"),
}

# Vertical dimensions of PALM's 2D cross-section output. Such a file has
# x, y and time like the 3D output, so it used to pass as "unrecognised"
# and fail later with a bare KeyError: 'zu_3d'.
_CROSS_SECTION_DIMS = {"zu_xy", "zw_xy", "zu1_xy", "zu_xz", "zw_xz",
                       "zu_yz", "zw_yz"}

STAGE_PRODUCT = {"voxel": "3d", "wind": "3d", "surfaces": "surface",
                 "canopy": "static", "summary": "3d",
                 "summary-surface": "surface", "summary-2d": "2d"}


def identify_product(nc):
    """Which PALM product a file is, from its dimensions. None if unclear."""
    dims = set(nc.dimensions)
    if "s" in dims and "x" not in dims:
        return "surface"
    if {"zu_3d", "zw_3d"} & dims:
        return "3d"
    # Newer PALM (data-output module) names the 3D axes zu / zw.
    if {"zu", "zw"} & dims and {"x", "y"} <= dims:
        return "3d"
    if _CROSS_SECTION_DIMS & dims:
        return "2d"
    if "zlad" in dims or ("time" not in dims and "x" in dims):
        return "static"
    return None


def check_product(nc, tag, source=""):
    """Raise RuntimeError if *nc* is not the PALM product *tag* needs.

    Recognition is by DIMENSIONS rather than by filename, so a renamed or
    joined file is judged on what it actually holds.
    """
    want = STAGE_PRODUCT.get(tag)
    if want is None:
        return
    got = identify_product(nc)
    if got is None or got == want:
        return                      # unrecognised: let the stage try anyway

    w_name, w_glob, w_how = PRODUCTS[want]
    g_name = PRODUCTS[got][0]
    raise RuntimeError(
        "[{tag}] this looks like the {got} file, but the {tag} stage needs "
        "the {want} ({glob}) - {how}.{src}\n"
        "  Set {tag}.file_from to your {want} file. The stages read "
        "different PALM products: voxel and wind take the 3D output, "
        "surfaces takes the surface output, canopy takes the static "
        "driver.".format(
            tag=tag, got=g_name, want=w_name, glob=w_glob, how=w_how,
            src="\n  Given: {}".format(source) if source else ""))


def resolve_z_range(nc, grid, tag, z_coord=None):
    """Vertical index range for *nc*, against the FILE's own z axis.

    grid.nz0 / grid.nzmax come from `nz` and `dz`, i.e. from the FULL
    model grid. That is only the same axis the file has when nothing has
    already cut it. Feed palm2gis a palm_postproc splitz output and the
    same `bounds.zmax` silently produced a different result - 19 m from
    OUTPUT_splitvar, 11 m from OUTPUT_splitz, with no warning - because
    indices derived from the full axis were applied to a truncated one.

    Recomputing from the file's own levels makes `bounds.zmax` mean the
    same thing either way. Falls back to the configured range when the
    file has no usable z axis.
    """
    label = "[{}] ".format(tag) if tag else ""
    if z_coord is None:
        z_coord = (z_axes(nc) or ("zu_3d",))[0]
    if z_coord not in nc.variables:
        return grid.nz0, grid.nzmax

    z_file = np.asarray(nc.variables[z_coord][:], dtype=float)
    nz0 = int(max(np.searchsorted(z_file, grid.zt_min) - 1, 0))
    nzmax = int(min(np.searchsorted(z_file, grid.zt_max + grid.zmax_req) + 1,
                    z_file.size))

    pre_cut = getattr(nc, "palm_postproc_z_max", None)
    if pre_cut is not None:
        warning("{}file already cut to z <= {} m by palm_postproc splitz - "
                "bounds.zmax applies to its {} levels.",
                label, pre_cut, z_file.size)

    if (nz0, nzmax) != (grid.nz0, grid.nzmax):
        debug("{}z range from the file's own axis: [{}:{}] "
              "(nz/dz would have given [{}:{}])",
              label, nz0, nzmax, grid.nz0, grid.nzmax)
    return nz0, nzmax


# PALM's vertical axes in the 3D output, in the two namings PALM has used:
# the legacy netCDF interface writes zu_3d / zw_3d, the newer data-output
# module (DOM) writes zu / zw. Same levels, same meaning.
Z_AXIS_NAMES = (("zu_3d", "zw_3d"), ("zu", "zw"))


def z_axes(nc):
    """(zu, zw) names of the 3D vertical axes in *nc*, or None.

    The scalar axis must be a coordinate VARIABLE (it carries the level
    heights); the w axis name is returned whether or not the file has it.
    """
    for zu, zw in Z_AXIS_NAMES:
        if zu in nc.variables and zu in nc.dimensions:
            return zu, zw
    return None


def require_zu_axis(nc, tag, source=""):
    """Return the (zu, zw) axis names, or raise a readable error.

    voxel and wind take the height of every level from the scalar axis.
    Without this guard a file lacking it stopped the stage with a bare
    `KeyError: 'zu_3d'`, which names neither the cause nor the fix.
    """
    axes = z_axes(nc)
    if axes is not None:
        return axes
    dims = set(nc.dimensions)
    zu_dim = next((zu for zu, _ in Z_AXIS_NAMES if zu in dims), None)
    zw_dim = next((zw for _, zw in Z_AXIS_NAMES if zw in dims), None)
    if zu_dim:
        why = ("It has the {0} DIMENSION but not the {0} coordinate "
               "variable that holds the level heights: a tool that "
               "rewrote the file (CDO, NCO, xarray ...) dropped it. Use "
               "the file as PALM or palm_postproc wrote it, or keep the "
               "coordinate variables when rewriting it.".format(zu_dim))
    elif zw_dim:
        on_w = sorted(n for n, v in nc.variables.items()
                      if zw_dim in v.dimensions and n != zw_dim)
        why = ("Its only vertical axis is {}, the w levels; it holds "
               "{} and nothing on the scalar levels. A palm_postproc "
               "splitvar file of w alone looks like this. Read the "
               "grouped u/v/w file (steps.splitvar.group_vars) or the "
               "joined file instead.".format(
                   zw_dim, ", ".join(on_w) or "no variables on them"))
    else:
        z_dims = sorted(d for d in dims if d.startswith("z"))
        why = ("It has no 3D vertical axis at all (vertical dimensions: "
               "{}), so it is not PALM 3D output. Point input.data_3d at "
               "the DATA_3D_NETCDF* file.".format(
                   ", ".join(z_dims) or "none"))
    raise RuntimeError(
        "[{}] this file has no 'zu_3d' (or 'zu') variable, the heights of "
        "PALM's scalar levels, which the {} stage needs.\n  {}{}".format(
            tag, tag, why, "\n  Given: {}".format(source) if source else ""))


def require_variables(nc, names, tag, source="", hint=""):
    """Raise a readable error when *nc* lacks any of *names*.

    Without this a palm_postproc splitvar file - one variable per file by
    design - failed with a bare `KeyError: 'u'` from somewhere inside the
    stage, which says nothing about the cause or the fix.
    """
    missing = [n for n in names if n not in nc.variables]
    if not missing:
        return
    have = ", ".join(sorted(v for v in nc.variables
                            if nc.variables[v].dimensions
                            and nc.variables[v].dimensions[0] == "time"))
    raise RuntimeError(
        "[{}] this file does not contain {}. It holds: {}.{}\n"
        "  A palm_postproc splitvar/splitz/splittime file holds ONE "
        "variable (or one group) per file by design, so a stage that "
        "needs several has to read the joined file instead - or be "
        "configured for what this one actually has.{}".format(
            tag, ", ".join("'{}'".format(m) for m in missing),
            have or "(no time-dependent variables)",
            "\n  Given: {}".format(source) if source else "",
            "\n  {}".format(hint) if hint else ""))


def check_raw_input(nc, grid, tag, source=""):
    """Raise RuntimeError if *nc* looks like palm_postproc `coord` output.

    Three independent signals, any one of which rejects the file:
      a) x/y coordinate variable with standard_name projection_*_coordinate
         (written by coord when it overwrites local coords with UTM);
      b) x[0] far outside the local domain extent (absolute easting);
      c) a KELVIN-defined temperature variable arriving in degrees C.

    Surface-output files have no `x`/`y` dimension coordinates (elements
    are listed along `s` with xs/ys), so (a)/(b) are skipped when `x` is
    absent and (c) alone decides.

    A file stamped `palm_postproc_stage = "join"` short-circuits all
    three. join output is the intended feed for palm2gis, and a positive
    marker beats inferring safety from the absence of coord's
    fingerprints - which is what signal (c) used to do badly enough to
    nearly reject raw files containing PALM's own Celsius `ta`.
    """
    label = "[{}] ".format(tag) if tag else ""

    stage = str(getattr(nc, "palm_postproc_stage", "")).strip().lower()
    if stage == "join":
        debug("{}input is palm_postproc join output - raw-input guard "
              "satisfied by its stage marker.", label)
        return
    src = " ({})".format(source) if source else ""
    reject = None

    # a) + b) - dimension coordinates
    if "x" in nc.variables:
        xv = nc.variables["x"]
        std = str(getattr(xv, "standard_name", "")).lower()
        if std == "projection_x_coordinate":
            reject = ("x carries standard_name=projection_x_coordinate, "
                      "i.e. absolute projected coordinates")
        else:
            x0 = float(np.asarray(xv[:1])[0])
            extent = grid.nx * grid.dx
            if abs(x0) > max(10.0 * extent, 1.0e4):
                reject = ("x starts at {:.1f} m, far beyond the local "
                          "domain extent of {:.1f} m - these are absolute "
                          "coordinates".format(x0, extent))

    # c) - kelvin-defined temperatures that arrived in Celsius
    if reject is None:
        for name in nc.variables:
            if not name.lower().startswith(_COORD_EVIDENCE_PREFIXES):
                continue
            units = str(getattr(nc.variables[name], "units", "")).strip().lower()
            units = units.replace(" ", "")
            if units in _THERMO_CELSIUS_UNITS or (
                    units and units.startswith(_THERMO_CELSIUS_PREFIXES)):
                reject = ("variable '{}' has units '{}' but PALM writes it "
                          "in kelvin, i.e. it has already been converted"
                          .format(name, getattr(nc.variables[name], "units")))
                break

    if reject is not None:
        raise RuntimeError(
            "{}this input file{} appears to be palm_postproc `coord` "
            "output: {}. palm2gis must read raw PALM output (or "
            "palm_postproc `join` output) together with the static driver "
            "- it applies origin_x/origin_y and unit handling itself. "
            "Point file_from at the raw OUTPUT/ or OUTPUT_join/ file, not "
            "at OUTPUT_coord/.".format(label, src, reject))
    debug("{}raw-input guard passed.", label)
