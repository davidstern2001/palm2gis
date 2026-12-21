"""Scenario summary: domain averages per record, as a CSV table and a PNG
dashboard, so a user knows the scenario before opening the 3D layers.

What it averages, per selected record:

  pedestrian level (3D output, `input.data_3d`)
      air temperature, relative and specific humidity at
      `summary.height` metres above the GROUND, in every column without a
      building - so never above a roof. Each column's ground is the top
      of PALM's own terrain there (the first level that holds data), and
      the value is interpolated between the two PALM levels around
      ground + height.
  wind (3D output)
      horizontal wind speed, and the direction of the mean wind, at each
      of `summary.wind_heights` metres above the ground, the same way.
  thermal comfort (2D cross-section output, `input.data_2d`, optional)
      PALM's biometeorological indices (bio_utci*, bio_pet*, bio_perct*,
      bio_mrt*) in every column without a building, and the share of
      that area in each UTCI heat-stress class. PALM computes them at its
      own biometeorology level just above the local surface, which on a
      building is the roof: those columns are left out.
  surfaces (surface output, `input.surface_data`)
      surface temperature (t_surface: PALM's own, or derived from
      theta_surface) of the ground, the roofs, the walls (all, and per
      facing direction) and the building envelope (roofs + walls).
      Means are area-weighted.

Statistics: mean, min, p05, p50, p95, max and the number of cells or
elements, plus one row per quantity over the whole window ("all records":
mean of the record means, lowest min, highest max).
"""

import datetime
import re

import numpy as np
from netCDF4 import Dataset

from ..csvfile import CsvOut
from ..log import debug, get_logger, info, stopwatch, warning
from .georef import (check_product, check_raw_input, parse_zone,
                     require_zu_axis, select_times)
from .thermo import (TemperatureUnitError, convert_temperature,
                     exner_basic_state, humidity_scale, pressure_from_exner,
                     relative_humidity, temperature_scale, theta_to_ta)
from .voxel import destagger

log = get_logger()

STATS = ("mean", "min", "p05", "p50", "p95", "max")
ALL_RECORDS = "all records"

# UTCI assessment scale (Blazejczyk et al. 2013, Brode et al. 2012), degC.
UTCI_CLASSES = (
    ("extreme cold stress", -np.inf, -40.0),
    ("very strong cold stress", -40.0, -27.0),
    ("strong cold stress", -27.0, -13.0),
    ("moderate cold stress", -13.0, 0.0),
    ("slight cold stress", 0.0, 9.0),
    ("no thermal stress", 9.0, 26.0),
    ("moderate heat stress", 26.0, 32.0),
    ("strong heat stress", 32.0, 38.0),
    ("very strong heat stress", 38.0, 46.0),
    ("extreme heat stress", 46.0, np.inf),
)
_UTCI_COLOURS = ("#08306b", "#2171b5", "#6baed6", "#c6dbef", "#e0f3f8",
                 "#a1d99b", "#fdae61", "#f46d43", "#d73027", "#67001f")

# PALM's biometeorology output, 2D (xy, one level). The '*' marks a
# quantity PALM puts on its own vertical position; joined or renamed
# files may drop it, and an averaged file may carry '_av'.
_BIO_RE = re.compile(r"^bio_(utci|pet|perct|mrt)\*?(_xy)?(_av)?$", re.I)
_BIO_NAMES = {"utci": "UTCI", "pet": "PET", "perct": "perceived temperature",
              "mrt": "mean radiant temperature"}

GROUND = "outdoor ground"           # columns without a building


# ------------------------------
# 1. STATISTICS TABLE
# ------------------------------
def _stats(vals, weights=None):
    """{stat: value} over the finite entries of *vals* (mean weighted by
    *weights* if given), and the count."""
    vals = np.asarray(vals, dtype="f8").ravel()
    ok = np.isfinite(vals)
    if weights is not None:
        weights = np.asarray(weights, dtype="f8").ravel()
        ok &= np.isfinite(weights) & (weights > 0)
    n = int(ok.sum())
    if n == 0:
        return {s: None for s in STATS}, 0
    v = vals[ok]
    mean = (float(np.average(v, weights=weights[ok])) if weights is not None
            else float(v.mean()))
    p05, p50, p95 = (float(x) for x in np.percentile(v, (5, 50, 95)))
    return {"mean": mean, "min": float(v.min()), "p05": p05, "p50": p50,
            "p95": p95, "max": float(v.max())}, n


class Table:
    """Rows of the summary: one per record and quantity, plus the
    'all records' rows added at the end."""

    def __init__(self):
        self.rows = []          # dicts

    def add(self, key, when, quantity, where, height, unit, stats, n):
        """key = (panel, series) for the plot; when = datetime or a label."""
        self.rows.append({"key": key, "when": when, "quantity": quantity,
                          "where": where, "height": height, "unit": unit,
                          "n": n, **stats})

    def series(self, key):
        """(times, rows) of one quantity, in record order."""
        rows = [r for r in self.rows if r["key"] == key
                and r["when"] != ALL_RECORDS]
        return [r["when"] for r in rows], rows

    def keys(self):
        return list(dict.fromkeys(r["key"] for r in self.rows))

    def add_totals(self):
        for key in self.keys():
            _t, rows = self.series(key)
            means = [r["mean"] for r in rows if r["mean"] is not None]
            if not means:
                continue
            r0 = rows[0]
            stats = {s: None for s in STATS}
            stats["mean"] = float(np.mean(means))
            mins = [r["min"] for r in rows if r["min"] is not None]
            maxs = [r["max"] for r in rows if r["max"] is not None]
            if r0["min"] is not None and mins:
                stats["min"] = float(min(mins))
            if r0["max"] is not None and maxs:
                stats["max"] = float(max(maxs))
            self.add(key, ALL_RECORDS, r0["quantity"], r0["where"],
                     r0["height"], r0["unit"], stats, r0["n"])


def _when(grid, times, it):
    """The record's time (aware UTC datetime), or 'record n'."""
    dt = grid.times_to_datetime([times[it]], tz_aware=True)[0]
    return dt if dt is not None else "record {}".format(it)


# ------------------------------
# 2. HEIGHT ABOVE THE GROUND, OUTSIDE BUILDINGS
# ------------------------------
def building_mask(grid):
    """True in columns that hold a building (elevation above terrain)."""
    return np.asarray(grid.elev, dtype="f8") > np.asarray(grid.zt,
                                                          dtype="f8") + 1e-3


def ground_levels(nc, grid, z, scalar, it, outdoor):
    """(kfirst, z_ground) per column of the cut: the first PALM level
    above the ground and the ground height (relative z), NaN / -1 where
    not *outdoor* or not found.

    The ground is PALM's own: the first level holding data (PALM masks
    the cells inside its terrain), half a level below that level's
    centre. A file without masked terrain falls back to the static
    driver's zt.
    """
    ny, nx = outdoor.shape
    zt_out = np.where(outdoor, grid.zt, np.nan)
    lo = float(np.nanmin(zt_out)) if outdoor.any() else 0.0
    hi = float(np.nanmax(zt_out)) if outdoor.any() else 0.0
    k_pos = int(np.searchsorted(z, 1e-6, side="left"))  # skip z = 0
    k_lo = max(int(np.searchsorted(z, lo)) - 1, k_pos)
    k_hi = min(int(np.searchsorted(z, hi + 3.0 * grid.dz)) + 1, z.size)
    kfirst = np.full((ny, nx), -1, dtype=int)
    masked_any = False
    if scalar is not None:
        # Level by level, upwards, until every outdoor column has its
        # first level in the air: a few 2D slices, not a 3D block.
        for k in range(k_lo, k_hi):
            solid = np.ma.getmaskarray(
                nc.variables[scalar][it, k, grid.ny0:grid.nymax,
                                     grid.nx0:grid.nxmax])
            masked_any |= bool(solid.any())
            kfirst[(kfirst < 0) & ~solid] = k
            if not (outdoor & (kfirst < 0)).any():
                break
    if not masked_any:
        # No terrain mask in the file: the first level above zt.
        kfirst = np.maximum(np.searchsorted(z, grid.zt, side="right"),
                            k_pos).astype(int)
        kfirst[kfirst >= z.size] = -1
    kfirst = np.where(outdoor, kfirst, -1)
    dz_up = np.empty(z.size)
    dz_up[:-1] = np.diff(z)
    dz_up[-1] = dz_up[-2] if z.size > 1 else grid.dz
    zg = np.where(kfirst >= 0, z[np.clip(kfirst, 0, z.size - 1)]
                  - 0.5 * dz_up[np.clip(kfirst, 0, z.size - 1)], np.nan)
    return kfirst, zg


class Sampler:
    """Interpolation at a fixed height above each column's ground: the
    two PALM levels around it and the weight, for every outdoor column."""

    def __init__(self, z, kfirst, zg, height):
        self.ok = kfirst >= 0
        target = zg + float(height)
        self.target = target
        k0 = np.searchsorted(z, np.where(self.ok, target, 0.0),
                             side="right") - 1
        k0 = np.clip(np.maximum(k0, kfirst), 0, max(z.size - 2, 0))
        k1 = np.minimum(k0 + 1, z.size - 1)
        span = np.where(k1 > k0, z[k1] - z[k0], 1.0)
        w = np.clip((target - z[k0]) / span, 0.0, 1.0)
        # below the first level above the ground: that level
        self.below_first = self.ok & (target < z[np.clip(kfirst, 0,
                                                         z.size - 1)])
        self.k0, self.k1 = np.where(self.ok, k0, -1), np.where(self.ok, k1, -1)
        self.w = np.where(self.ok, w, np.nan)

    def levels(self):
        return sorted(set(np.unique(self.k0[self.ok]).tolist())
                      | set(np.unique(self.k1[self.ok]).tolist()))

    def sample(self, read_level):
        """Values at the height: read_level(k) -> 2D array of the cut."""
        a0 = np.full(self.k0.shape, np.nan)
        a1 = np.full(self.k0.shape, np.nan)
        for k in self.levels():
            lev = np.asarray(read_level(k), dtype="f8")
            m0, m1 = self.ok & (self.k0 == k), self.ok & (self.k1 == k)
            a0[m0] = lev[m0]
            a1[m1] = lev[m1]
        return np.where(self.ok, (1.0 - self.w) * a0 + self.w * a1, np.nan)


def _cached(read):
    """read(k) that reads each level once: the wind heights share most
    of their levels, and a compressed file re-decodes a chunk per read."""
    memo = {}

    def get(k):
        if k not in memo:
            memo[k] = read(k)
        return memo[k]
    return get


def _level_reader(nc, grid, var, it):
    v = nc.variables[var]

    def read(k):
        return np.ma.filled(
            v[it, k, grid.ny0:grid.nymax, grid.nx0:grid.nxmax]
            .astype("f8"), np.nan)
    return read


def _wind_reader(nc, grid, var, it):
    def read(k):
        return destagger(nc, var, it, k, k + 1, grid.ny0, grid.nymax,
                         grid.nx0, grid.nxmax)[0]
    return read


# ------------------------------
# 3. PEDESTRIAN LEVEL AND WIND (3D OUTPUT)
# ------------------------------
def _summary_3d(cfg, grid, sm, table, outdoor):
    src = sm["file_from"]
    target = "C" if cfg["celsius"] else "K"
    t_unit = "°C" if target == "C" else "K"
    overrides = dict(cfg["temperature_units"] or {})
    with Dataset(cfg.resolve(src), "r") as nc:
        check_product(nc, "summary", src)
        check_raw_input(nc, grid, "summary", src)
        zu_name, _zw = require_zu_axis(nc, "summary", src)
        z = np.asarray(nc.variables[zu_name][:], dtype="f8")
        its, times = select_times(cfg, nc, "summary", grid, src)
        have = set(nc.variables)

        temp = "ta" if "ta" in have else ("theta" if "theta" in have
                                          else None)
        hum = "rh" if "rh" in have else ("q" if "q" in have else None)
        scalar = temp or hum or next(
            (v for v in ("q", "s", "e") if v in have), None)
        wind_ok = {"u", "v"} <= have
        if temp is None:
            warning("[summary] the 3D file holds neither 'ta' nor 'theta' - "
                    "no air temperature.")
        if hum is None:
            info("[summary] the 3D file holds neither 'rh' nor 'q' - no "
                 "humidity.")
        if not wind_ok and sm["wind_heights"]:
            warning("[summary] the 3D file has no u and v - no wind.")
        t_scale = None
        if temp == "ta":
            t_scale = temperature_scale(
                getattr(nc.variables["ta"], "units", None), "ta", overrides)
        q_factor = (humidity_scale(getattr(nc.variables["q"], "units", None))
                    if "q" in have else None)

        kfirst, zg = ground_levels(nc, grid, z, scalar, its[0], outdoor)
        n_out = int((kfirst >= 0).sum())
        if n_out == 0:
            warning("[summary] no outdoor column above the ground in the 3D "
                    "file - pedestrian level and wind skipped.")
            return
        h = float(sm["height"])
        ped = Sampler(z, kfirst, zg, h)
        if ped.below_first.any():
            info("[summary] {:g} m above the ground is below the first PALM "
                 "level there ({:.0f} % of the columns): that level is "
                 "used.", h, 100.0 * ped.below_first.sum() / n_out)
        # The basic-state pressure / Exner function at each column's
        # target height (relative z, see thermo).
        pi = exner_basic_state(ped.target, cfg["surface_pressure"],
                               cfg["pt_surface"])
        p = pressure_from_exner(pi)

        winds = [(float(wh), Sampler(z, kfirst, zg, wh))
                 for wh in (sm["wind_heights"] or [])] if wind_ok else []
        info("[summary] 3D: {} outdoor columns; {:g} m above the ground"
             "{}.", n_out, h, "; wind at {} m".format(
                 ", ".join("{:g}".format(w) for w, _s in winds))
             if winds else "")

        for it in its:
            when = _when(grid, times, it)
            ta_k = None
            if temp is not None:
                vals = ped.sample(_level_reader(nc, grid, temp, it))
                if temp == "theta":
                    ta_k = theta_to_ta(vals, pi)
                else:
                    ta_k = convert_temperature(vals, t_scale, "K")
                out_t = convert_temperature(ta_k, "K", target)
                st, n = _stats(out_t)
                table.add(("air", "ta"), when, "air temperature", GROUND, h,
                          t_unit, st, n)
            if hum == "rh":
                st, n = _stats(ped.sample(_level_reader(nc, grid, "rh", it)))
                table.add(("hum", "rh"), when, "relative humidity", GROUND,
                          h, "%", st, n)
            if "q" in have:
                q = ped.sample(_level_reader(nc, grid, "q", it)) * q_factor
                st, n = _stats(q * 1.0e3)
                table.add(("hum_q", "q"), when, "specific humidity", GROUND,
                          h, "g/kg", st, n)
                if hum == "q" and ta_k is not None:
                    st, n = _stats(relative_humidity(q, ta_k, p))
                    table.add(("hum", "rh"), when,
                              "relative humidity (from q)", GROUND, h, "%",
                              st, n)
            read_u = _cached(_wind_reader(nc, grid, "u", it))
            read_v = _cached(_wind_reader(nc, grid, "v", it))
            for wh, smp in winds:
                u = smp.sample(read_u)
                v = smp.sample(read_v)
                st, n = _stats(np.hypot(u, v))
                table.add(("wind", "{:g}".format(wh)), when, "wind speed",
                          GROUND, wh, "m/s", st, n)
                um, vm = np.nanmean(u), np.nanmean(v)
                dirm = {s: None for s in STATS}
                if np.isfinite(um) and np.isfinite(vm):
                    dirm["mean"] = float(np.degrees(
                        np.arctan2(-um, -vm)) % 360.0)
                table.add(("wind_dir", "{:g}".format(wh)), when,
                          "wind direction (of the mean wind, from)", GROUND,
                          wh, "degree", dirm, n)


# ------------------------------
# 4. THERMAL COMFORT (2D OUTPUT)
# ------------------------------
def _summary_2d(cfg, grid, sm, table, outdoor):
    src = sm["data_2d_from"]
    with Dataset(cfg.resolve(src), "r") as nc:
        check_product(nc, "summary-2d", src)
        bio = [v for v in nc.variables if _BIO_RE.match(v)]
        if not bio:
            warning("[summary] {} holds no biometeorological index "
                    "(bio_utci*, bio_pet*, bio_perct*, bio_mrt*) - thermal "
                    "comfort skipped.", src)
            return
        its, times = select_times(cfg, nc, "summary-2d", grid, src)
        overrides = dict(cfg["temperature_units"] or {})
        info("[summary] 2D: {} on {} outdoor columns.", ", ".join(bio),
             int(outdoor.sum()))
        for var in bio:
            ncv = nc.variables[var]
            if ncv.ndim < 3 or ncv.shape[-2:] != (grid.ny, grid.nx):
                warning("[summary] {}: shape {} does not match the domain "
                        "({} x {}) - skipped.", var, ncv.shape, grid.ny,
                        grid.nx)
                continue
            kind = _BIO_RE.match(var).group(1).lower()
            try:
                scale = temperature_scale(getattr(ncv, "units", None), var,
                                          overrides)
            except TemperatureUnitError:
                scale = "C"
                debug("[summary] {}: units {!r} unread - taken as degC.",
                      var, getattr(ncv, "units", None))
            for it in its:
                a = ncv[it]
                while a.ndim > 2:           # the one vertical position
                    a = a[0]
                a = np.ma.filled(a[grid.ny0:grid.nymax, grid.nx0:grid.nxmax]
                                 .astype("f8"), np.nan)
                a = convert_temperature(a, scale, "C")
                a = np.where(outdoor & (np.abs(a) < 900.0), a, np.nan)
                when = _when(grid, times, it)
                st, n = _stats(a)
                table.add(("bio", kind), when, _BIO_NAMES[kind], GROUND,
                          "PALM bio level", "°C", st, n)
                if kind == "utci" and n:
                    good = a[np.isfinite(a)]
                    for name, lo, hi in UTCI_CLASSES:
                        share = 100.0 * float(((good >= lo) & (good < hi))
                                              .sum()) / good.size
                        stats = {s: None for s in STATS}
                        stats["mean"] = share
                        label = ("{} (UTCI below {:g} °C)".format(name, hi)
                                 if np.isinf(lo) else
                                 "{} (UTCI above {:g} °C)".format(name, lo)
                                 if np.isinf(hi) else
                                 "{} (UTCI {:g} .. {:g} °C)".format(name, lo,
                                                                    hi))
                        table.add(("utci_class", name), when, label, GROUND,
                                  "PALM bio level", "% of area", stats, n)


# ------------------------------
# 5. SURFACE TEMPERATURE
# ------------------------------
def _count(n):
    """A count for a log line: 950, 12k, 1.2M."""
    if n < 10_000:
        return str(n)
    if n < 1_000_000:
        return "{:.0f}k".format(n / 1e3)
    return "{:.1f}M".format(n / 1e6)


def _dilate(mask):
    """mask grown by one cell in all 8 directions."""
    p = np.pad(mask, 1)
    out = np.zeros_like(mask)
    for dj in (0, 1, 2):
        for di in (0, 1, 2):
            out |= p[dj:dj + mask.shape[0], di:di + mask.shape[1]]
    return out


def _summary_surfaces(cfg, grid, sm, table, bldg):
    from .surfaces import (_bounds_mask, _derive_values, _load_geometry,
                           _orientation, output_vars)
    src = sm["surface_from"]
    with Dataset(cfg.resolve(src), "r") as nc:
        check_product(nc, "summary-surface", src)
        plan = output_vars({"variables": [], "derive_t_surface": True},
                           set(nc.variables), verbose=False)
        if not plan:
            warning("[summary] {} holds neither t_surface / t_surf nor "
                    "theta_surface - surface temperature skipped.", src)
            return
        name, var, derive = plan[0]
        its, times = select_times(cfg, nc, "summary-surface", grid, src)
        xs, ys, zs, zen, az = _load_geometry(nc)
        sel = _bounds_mask(cfg, xs, ys)
        orient = np.array([_orientation(a, b) for a, b in zip(zen, az)])
        i = np.clip(np.round((xs - grid.dx / 2.0) / grid.dx).astype(int)
                    - grid.nx0, 0, grid.zt.shape[1] - 1)
        j = np.clip(np.round((ys - grid.dy / 2.0) / grid.dy).astype(int)
                    - grid.ny0, 0, grid.zt.shape[0] - 1)
        on_bldg = bldg[j, i]
        near_bldg = _dilate(bldg)[j, i]
        up = orient == "up"
        wall = np.char.startswith(orient.astype(str), "wall_")
        area = np.where(up | (orient == "down"), grid.dx * grid.dy,
                        np.where(np.isin(orient, ("wall_N", "wall_S")),
                                 grid.dx * grid.dz, grid.dy * grid.dz))
        groups = [
            ("ground", sel & up & ~on_bldg),
            ("roofs", sel & up & on_bldg),
            ("walls", sel & wall & near_bldg),
            ("walls facing N", sel & (orient == "wall_N") & near_bldg),
            ("walls facing E", sel & (orient == "wall_E") & near_bldg),
            ("walls facing S", sel & (orient == "wall_S") & near_bldg),
            ("walls facing W", sel & (orient == "wall_W") & near_bldg),
            ("buildings (roofs + walls)",
             sel & ((up & on_bldg) | (wall & near_bldg))),
            ("terrain steps", sel & wall & ~near_bldg),
        ]
        groups = [(g, m) for g, m in groups if m.any()]
        # The main groups in the log; per facing direction with -v.
        main = ("ground", "roofs", "walls", "terrain steps")
        info("[summary] surfaces: {}{}; {}", name,
             " derived from {}".format(var) if derive else "",
             ", ".join("{} {}".format(g, _count(int(m.sum())))
                       for g, m in groups if g in main))
        debug("[summary] surface elements: {}", ", ".join(
            "{} {}".format(g, int(m.sum())) for g, m in groups))
        unit = "°C" if cfg["celsius"] else "K"
        src_units = getattr(nc.variables[var], "units", None)
        for it in its:
            vals = np.ma.filled(nc.variables[var][it, :].astype("f8"),
                                np.nan)
            vals = _derive_values(cfg, vals, zs, derive, name=name,
                                  src_units=src_units)
            vals = np.where(np.abs(vals) < 9000.0, vals, np.nan)
            when = _when(grid, times, it)
            for g, m in groups:
                st, n = _stats(vals[m], area[m])
                table.add(("surf", g), when, "surface temperature", g, "",
                          unit, st, n)


# ------------------------------
# 6. OUTPUT: CSV
# ------------------------------
def _fmt_when(when, tz):
    if isinstance(when, datetime.datetime):
        utc = when.strftime("%Y-%m-%d %H:%M:%S")
        local = (when.astimezone(tz).strftime("%Y-%m-%d %H:%M:%S")
                 if tz is not None else None)
        return utc, local
    return str(when), (str(when) if tz is not None else None)


def write_csv(table, path, fmt, tz, tz_name):
    head = ["time (UTC)"]
    if tz is not None:
        head.append("time ({})".format(tz_name))
    head += ["quantity", "where", "height above ground (m)", "unit",
             "n"] + list(STATS)
    with CsvOut(path, fmt) as w:
        w.row(head)
        for r in table.rows:
            utc, local = _fmt_when(r["when"], tz)
            row = [utc] + ([local] if tz is not None else [])
            row += [r["quantity"], r["where"], r["height"], r["unit"],
                    r["n"]] + [r[s] for s in STATS]
            w.row(row)


# ------------------------------
# 7. OUTPUT: PNG DASHBOARD
# ------------------------------
def _x(times, tz):
    if times and all(isinstance(t, datetime.datetime) for t in times):
        return [t.astimezone(tz) if tz is not None else t for t in times], \
            True
    return list(range(len(times))), False


def _band(ax, table, key, label, colour, tz, band=True, dashed=False):
    times, rows = table.series(key)
    if not rows:
        return False
    x, _dt = _x(times, tz)
    mean = np.array([r["mean"] if r["mean"] is not None else np.nan
                     for r in rows], dtype="f8")
    p05 = np.array([r["p05"] if r["p05"] is not None else np.nan
                    for r in rows], dtype="f8")
    p95 = np.array([r["p95"] if r["p95"] is not None else np.nan
                    for r in rows], dtype="f8")
    ax.plot(x, mean, marker="o" if len(x) < 30 else None, ms=3,
            color=colour, label=label, ls="--" if dashed else "-",
            lw=1.0 if dashed else 1.6)
    if band and np.isfinite(p05).any():
        ax.fill_between(x, p05, p95, color=colour, alpha=0.15, lw=0)
    return True


def _key_numbers(table):
    """Lines for the 'whole window' panel."""
    lines = []
    for r in table.rows:
        if r["when"] != ALL_RECORDS or r["key"][0] in ("utci_class",
                                                       "wind_dir"):
            continue
        what = r["quantity"]
        if r["key"][0] == "surf":
            what = "{} - {}".format(r["quantity"], r["where"])
        elif r["height"] not in ("", None) and not isinstance(r["height"],
                                                               str):
            what = "{} at {:g} m".format(what, r["height"])
        rng = ""
        if r["min"] is not None and r["max"] is not None:
            rng = "  ({:.1f} .. {:.1f})".format(r["min"], r["max"])
        lines.append("{}: {:.1f} {}{}".format(what, r["mean"], r["unit"],
                                              rng))
    return lines


def write_png(table, path, title, subtitle, tz, tz_label):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt

    keys = table.keys()
    has = {k[0] for k in keys}
    panels = ["numbers"]
    for p in ("air", "hum", "bio", "utci_class", "surf", "wind"):
        if p in has:
            panels.append(p)
    ncol = 2
    nrow = (len(panels) + ncol - 1) // ncol
    fig, axes = plt.subplots(nrow, ncol, figsize=(13, 3.6 * nrow + 0.8),
                             squeeze=False)
    fig.suptitle("{}\n{}".format(title, subtitle), fontsize=12)
    flat = axes.ravel()
    cycle = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    is_dt = False

    for ax, panel in zip(flat, panels):
        if panel == "numbers":
            ax.axis("off")
            lines = _key_numbers(table)
            ax.set_title("Whole window: mean (lowest .. highest)",
                         loc="left", fontsize=10)
            ax.text(0.0, 1.0, "\n".join(lines) or "no data",
                    va="top", ha="left", family="monospace", fontsize=8,
                    transform=ax.transAxes)
            continue
        series = [k for k in keys if k[0] == panel]
        first = table.series(series[0])[1][0]
        if panel == "utci_class":
            times, _r = table.series(series[0])
            x, is_dt = _x(times, tz)
            ys = [np.array([r["mean"] for r in table.series(k)[1]],
                           dtype="f8") for k in series]
            cols = [_UTCI_COLOURS[[c[0] for c in UTCI_CLASSES].index(k[1])]
                    for k in series]
            keep = [i for i, y in enumerate(ys) if np.nanmax(y) > 0]
            ax.stackplot(x, [ys[i] for i in keep],
                         labels=[series[i][1] for i in keep],
                         colors=[cols[i] for i in keep])
            ax.set_ylim(0, 100)
            ax.set_ylabel("% of outdoor area")
            ax.set_title("UTCI heat stress", loc="left", fontsize=10)
        else:
            # The 5-95 % band only where one line is drawn: several bands
            # on top of each other hide more than they show.
            band = len(series) == 1
            for n, k in enumerate(series):
                r0 = table.series(k)[1][0]
                if panel == "wind":
                    label = "{:g} m".format(r0["height"])
                elif panel in ("surf",):
                    label = r0["where"]
                else:
                    label = r0["quantity"]
                _band(ax, table, k, label, cycle[n % len(cycle)], tz,
                      band=band, dashed=label.startswith("walls facing"))
            times, _r = table.series(series[0])
            _x0, is_dt = _x(times, tz)
            ax.set_ylabel(first["unit"])
            ax.set_title({
                "air": "Air temperature, {h} m above the ground",
                "hum": "Relative humidity, {h} m above the ground",
                "bio": "Thermal comfort indices (outdoor, PALM bio level)",
                "surf": "Surface temperature (area-weighted mean)",
                "wind": "Wind speed above the ground",
            }[panel].format(h="{:g}".format(first["height"])
                            if not isinstance(first["height"], str)
                            else first["height"]), loc="left", fontsize=10)
            if band:
                ax.text(0.99, 0.02, "line: mean, band: 5-95 %",
                        transform=ax.transAxes, ha="right", fontsize=7,
                        color="0.4")
        ax.grid(alpha=0.3)
        if len(series) > 1 or panel == "utci_class":
            ax.legend(fontsize=7, ncol=2 if len(series) > 4 else 1)
        if is_dt:
            ax.xaxis.set_major_formatter(mdates.DateFormatter(
                "%d.%m.\n%H:%M", tz=tz))
            ax.set_xlabel("time ({})".format(tz_label), fontsize=8)
        else:
            ax.set_xlabel("record", fontsize=8)
    for ax in flat[len(panels):]:
        ax.axis("off")
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    # The name may be a temporary one (.partial): format named outright.
    fig.savefig(path, dpi=110, format="png")
    plt.close(fig)


# ------------------------------
# 8. STAGE ENTRY
# ------------------------------
def png_path(csv_path):
    return csv_path.with_suffix(".png")


def stage_summary(cfg, grid):
    sm = cfg["summary"]
    csv_path = cfg.out_path(sm["file_to"])
    pic = png_path(csv_path)
    do_csv = cfg.prepare_output(csv_path, "summary")
    do_png = cfg.prepare_output(pic, "summary")
    if not (do_csv or do_png):
        return
    sw = stopwatch()
    tz, tz_name = None, None
    if sm.get("time_zone"):
        tz_name = str(sm["time_zone"])
        tz = parse_zone(tz_name, "summary.time_zone")

    bldg = building_mask(grid)
    outdoor = ~bldg
    table = Table()
    if sm.get("file_from"):
        _summary_3d(cfg, grid, sm, table, outdoor)
    if sm.get("data_2d_from"):
        _summary_2d(cfg, grid, sm, table, outdoor)
    if sm.get("surface_from"):
        _summary_surfaces(cfg, grid, sm, table, bldg)
    if not table.rows:
        raise RuntimeError("[summary] nothing to summarise: give "
                           "input.data_3d, input.data_2d or "
                           "input.surface_data.")
    table.add_totals()

    whens = sorted({r["when"] for r in table.rows
                    if isinstance(r["when"], datetime.datetime)})
    span = ""
    if whens:
        a, b = whens[0], whens[-1]
        if tz is not None:
            span = "{} .. {} {}  ({} .. {} UTC)".format(
                a.astimezone(tz).strftime("%Y-%m-%d %H:%M"),
                b.astimezone(tz).strftime("%Y-%m-%d %H:%M"), tz_name,
                a.strftime("%Y-%m-%d %H:%M"), b.strftime("%H:%M"))
        else:
            span = "{} .. {} UTC".format(a.strftime("%Y-%m-%d %H:%M"),
                                         b.strftime("%Y-%m-%d %H:%M"))
    area = outdoor.sum() * grid.dx * grid.dy
    area = ("{:.2f} km²".format(area / 1e6) if area >= 5e4
            else "{:.0f} m²".format(area))
    subtitle = "{}{}outdoor area {}, buildings cover {:.0f} %".format(
        span, " | " if span else "", area, 100.0 * bldg.sum() / bldg.size)

    if do_csv:
        with cfg.atomic_output(csv_path, "summary") as tmp:
            write_csv(table, tmp, cfg["csv_format"], tz, tz_name)
        info("[summary] wrote {} ({} rows)", cfg.disp(csv_path),
             len(table.rows))
    if do_png:
        import importlib.util
        if importlib.util.find_spec("matplotlib") is None:
            warning("[summary] matplotlib is not installed - {} not "
                    "written (pip install matplotlib).", pic.name)
            return
        with cfg.atomic_output(pic, "summary") as tmp:
            write_png(table, tmp, "{} - scenario summary".format(
                cfg["project"]["name"]), subtitle, tz, tz_name or "UTC")
        info("[summary] wrote {} in {}", cfg.disp(pic), sw)
