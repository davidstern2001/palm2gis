"""YAML config loading + defaults for palm2gis."""

import copy
import os
import shutil
import re
from contextlib import contextmanager
from pathlib import Path

import yaml

from .layout import LayoutError, is_new_layout, translate
from .log import debug, get_logger, info, warning

log = get_logger()

# ------------------------------
# 1. STAGE REGISTRY
# ------------------------------
STAGES = ("voxel", "surfaces", "wind", "canopy", "bio", "summary",
          "compare")

# ------------------------------
# 2. DEFAULTS
# ------------------------------
DEFAULTS = {
    "project": {
        "name": "palm2gis",
        # Base directory for ALL relative paths in this config. Default (null)
        # is the directory of the YAML file itself; set this when configs are
        # stored centrally (e.g. in config/) away from the simulation data.
        "root": None,
        "output_dir": ".",
        # false (default): an output file that already exists is KEPT and its
        # product is skipped, so a rerun only fills in what is missing.
        # true: regenerate everything, replacing existing outputs.
        "overwrite": False,
    },
    "crs": {
        # CRS of the PALM coordinate system. origin_x/origin_y from the
        # static driver are interpreted in this CRS and every output layer
        # is written in it (absolute coordinates - no manual shifting in
        # ArcGIS/QGIS).
        "palm": "EPSG:32633",
        # How the grid_mapping variable of every netCDF output (voxel,
        # wind, canopy) carries the CRS:
        #   "wkt" - WKT only (crs_wkt, spatial_ref, esri_pe_string,
        #           EPSG_code). ArcGIS Pro reads CF grid_mapping parameters
        #           BEFORE any WKT, and CF has no name, EPSG code or datum,
        #           so with them present it shows a nameless "Custom"
        #           Transverse_Mercator instead of WKID 32633. Leaving them
        #           out lets it read crs_wkt and recognise the WKID.
        #   "cf"  - also the CF parameters (grid_mapping_name, ...), for
        #           CF-only readers (xarray/cf-xarray); ArcGIS then shows a
        #           custom CRS with the same parameters.
        "netcdf_attributes": "wkt",
        # CRS every output is WRITTEN in. null = crs.palm (no change).
        # Anything else, e.g. "EPSG:4326" for an ArcGIS scene in WGS 84:
        # vector layers are transformed exactly, gridded netCDF (voxel,
        # wind, canopy) is resampled by nearest neighbour onto a regular
        # grid in that CRS, and u/v are rotated to its east/north.
        "output": None,
        # How gridded netCDF is resampled when `output` differs from
        # `palm` (ignored otherwise):
        #   "conservative" - area-weighted average of the PALM cells each
        #                    output cell overlaps, over air cells only.
        #                    PALM values are cell averages, so this keeps
        #                    means and totals; a cell under half air is
        #                    NoData.
        #   "nearest"      - the PALM cell under each output cell centre:
        #                    values exact, positions within half a cell.
        "resampling": "conservative",
    },
    "domain": {
        "static_driver": None,     # [required] static driver nc file
        "p3d": None,               # optional: read nz/dz (and dx/dy) from
                                   # the _p3d namelist
        "nz": None,                # required when p3d is not given
        "dz": None,                # required when p3d is not given
        # Override the static driver's origin_time attribute,
        # format "YYYY-MM-DD HH:MM:SS" (any UTC-offset suffix is ignored).
        "origin_time": None,
        # Override the static driver's origin_z attribute [m above sea
        # level]. PALM's z = 0 sits at origin_z, so this is what turns
        # relative heights into absolute ones. Static drivers often carry
        # 0 because nobody set it; the run warns when that happens.
        "origin_z": None,
        # PALM dynamic driver, read for the basic-state surface pressure
        # (`surface_forcing_surface_pressure`, first value). Null = look
        # for <job>_dynamic next to the p3d, for the ROOT domain only: a
        # nested child runs with the namelist value instead.
        "dynamic_driver": None,
    },
    "bounds": {
        # Subdomain cut in metres, LOCAL PALM coordinates. Unset = no cut.
        # x0 / xmax / y0 / ymax
        # zmax: height above the highest surface (terrain + buildings)
        #       inside the cut subdomain.
        # ---- window in TIME (preferred) ----------------------------------
        # The period to convert, stated ONCE and resolved against each
        # file's own time axis. PALM keeps separate output intervals for 3D
        # and surface output, so the same RECORD INDEX means a different
        # moment in each file - record 18 is 3 hours in for a 10-minute 3D
        # file and 18 hours in for an hourly surface file. Set these and
        # every stage converts the same period. Accepted:
        #   3600                  seconds since origin_time
        #   "6h" / "90min"        the same, with a unit (s/min/h/d)
        #   "2023-08-24 13:00:00" an absolute timestamp
        #   "13:00"               clock time, first occurrence at or after
        #                         origin_time (QUOTE it - YAML reads a bare
        #                         13:00:00 as the number 46800)
        # Both ends are INCLUSIVE. Either may be left null for "from the
        # start" / "to the end". When set, skip_times/n_times/time_end are
        # ignored.
        "time_from": None,
        "time_to": None,
        # Keep only every n minutes inside the window, WITH a unit:
        # "30min", "1h", "600s" (a bare number is refused). Counted from
        # time_from (or origin_time), so files of different output
        # interval keep the same moments. null = every record.
        "time_every": None,
        # ---- window in RECORD INDICES (simple, but per-file) -------------
        "skip_times": 0,
        # NUMBER of records to convert, counted from skip_times. The
        # default keeps everything. Up to 0.9.0 this was passed to range()
        # as the exclusive END index, so skip_times=10 with n_times=5
        # selected nothing; it is a genuine count from 0.10.0 on. Set
        # `time_end` instead for the old exclusive-end meaning.
        "n_times": 99999,
        "time_end": None,
        # Some PALM files (surface output in particular) are written with the
        # time variable left at its _FillValue, so they carry no timestamps.
        # Left as null, the output interval is read from the p3d namelist
        # (dt_dosurf_av / dt_data_output_av and the matching skip_time_*,
        # chosen per product), and the first record is placed one interval
        # in. Set these only to override that, or when there is no p3d.
        "time_step": None,
        "time_start": None,    # seconds since origin_time of the FIRST record
    },
    "voxel": {
        "enabled": False,
        "file_from": None,         # DATA_3D_NETCDF*
        "file_to": None,           # output .nc (relative -> output_dir)
        "do_velocity": True,       # destagger and write u, v, w
        "scalars": [],             # e.g. ["theta", "p"]
        # Drop the z = 0 level so vertical spacing is uniform
        # (dz/2, 3dz/2, ...) - voxel layers handle that best.
        "drop_k0": True,
        # Ensure `ta` - AIR temperature. Not the surface skin temperature,
        # which is `t_surface` and comes from the surfaces stage; `ta` and
        # `t_surface` are different quantities and neither is ever named
        # ta_surf/ta_surface. Derived from theta with PALM's basic-state
        # Exner function (T = theta * Pi, Pi from surface_pressure and
        # pt_surface, see below). Requires theta, which is added to scalars
        # if missing. A derived value is tagged derived_from = "theta" so it
        # cannot be confused with PALM's own. PALM's `p` output is the
        # PERTURBATION pressure and is deliberately NOT used. If PALM
        # already writes `ta`, it is copied - the model's own value is
        # exact.
        "derive_ta": False,
        # Ensure `ah` - absolute humidity (water vapour density, g/m3).
        # PALM's own `ah` is copied if the file has one; otherwise it is
        # derived from `q` as q * p / (Rd * Tv), with T from PALM's `ta`
        # (or from theta, as for derive_ta) and p from the same basic
        # state. Requires q.
        "derive_ah": False,
        # Write `speed_3d` - the full 3D wind speed sqrt(u^2 + v^2 + w^2)
        # from the components destaggered to cell centres. Needs u, v and w
        # in the file; they are written only if do_velocity is also on.
        # Not the wind stage's `speed`, which is horizontal.
        "derive_speed_3d": False,
        # Write `speed` - the HORIZONTAL wind speed sqrt(u^2 + v^2), the
        # same quantity as the wind stage's `speed`. Needs u and v.
        "derive_speed": False,
    },
    "surfaces": {
        "enabled": False,
        "file_from": None,         # SURFACE_DATA_NETCDF*
        "prefix": "palm_",         # output name prefix
        "variables": [],           # e.g. ["theta_surface"]
        # File Geodatabase holding the same elements as PolygonZ. The
        # GeoPackage is for QGIS; this is what ArcGIS opens natively, with
        # real datetimes, full-length field names and NULLs.
        "fgdb_to": None,
        "write_fgdb": True,
        # The same elements as an ESRI MultiPatch shapefile, for web
        # ArcGIS (a 3D object scene layer is published from multipatch):
        # one feature per element, one field per variable and record
        # (<var>_<nnn>, map in <name>_fields.csv), NoData -9999.
        "multipatch_to": None,
        "write_multipatch": False,
        # "columns": one feature per element, one field per variable and
        # record (the default). "rows": one feature per element per
        # record, with the time in the fields time ('YYYY-MM-DD
        # hh:mm:ss') and time_num (YYYYMMDDhhmmss), UTC, which ArcGIS Pro
        # time-enables directly.
        "multipatch_layout": "columns",
        # Add `t_surface` - the actual SURFACE (skin) temperature - next
        # to every surface potential temperature (`theta_surface`),
        # converted at each face's own height. If the file already holds
        # it (`t_surface` or `t_surf`) its own value is used.
        #
        # NOT to be confused with voxel.derive_ta: `ta` is PALM's TRUE AIR
        # temperature, an atmospheric quantity, and nothing in this stage
        # produces one. This option was called `derive_ta` up to 0.17.0,
        # which was wrong twice over, and `derive_t_surf` up to 0.21 (the
        # output was then `t_surf`); both old names still work and warn.
        "derive_t_surface": False,
        # EVERY surface element of the static driver geometry - ground,
        # roofs and all four wall orientations - as PolygonZ in one
        # GeoPackage, with an `orient` column (up / down / wall_N / wall_E
        # / wall_S / wall_W) and `z_agl` (height above that column's
        # terrain). This is the complete surface-temperature picture; it is
        # also the largest output (rows = n_elements x n_times).
        "write_all_elements_gpkg": False,
        "all_elements_to": None,   # null -> <prefix>surfaces.gpkg
        # Layer name inside the GeoPackage (null -> "surfaces").
        "layer_name": None,
    },
    "wind": {
        "enabled": False,
        "file_from": None,         # DATA_3D_NETCDF* (needs u, v)
        # Gridded NetCDF for ArcGIS's flow / vector-field renderers:
        # (time, z, y, x) with u, v, w, speed and dir_met at ABSOLUTE
        # heights. Default: ONE file, every height on its z axis. With
        # grid_per_height (or {z} in grid_to): one file per height, z of
        # length 1, in one folder named after the pattern (x_wind.nc ->
        # x_wind/x_wind_z<height>m.nc).
        "grid_to": None,           # output .nc (pattern with {z} = the
                                   # height, per-height files only)
        "grid_per_height": False,
        # Heights every n metres a.s.l. (multiples of n) inside the
        # voxel's vertical range, instead of every PALM level; None = every
        # level. Not together with grid_heights.
        "grid_height_step": None,
        "grid_heights": None,      # heights ABOVE SEA LEVEL [m]; each is
                                   # interpolated between the two PALM
                                   # levels around it. None: every PALM
                                   # level of the voxel's vertical range
                                   # (region.height_above_surface)
        # Thinning for grid_to only. Default 1 (full resolution): the
        # renderer thins its own streamlines, and a 200x200x7x2 grid of
        # five float32 variables is about 11 MB.
        "grid_stride": 1,
        # 3D arrows (LineStringZ) in a GeoPackage at the same absolute
        # heights: from each kept column along (u, v, w), fields time, z,
        # u, v, w, speed_3d. Columns in terrain / buildings get no arrow.
        "file_to": None,           # output .gpkg (relative -> output_dir)
        "stride": 1,               # arrows: keep every n-th grid column
        "arrow_scale": 2.0,        # arrows: metres of arrow per m/s
    },
    # Write QGIS style sidecars (<layer>.qml, plus an embedded style in
    # each GeoPackage) so layers open with their time settings already
    # configured: the `time` field recognised on the vector layers. Harmless for ArcGIS, which ignores
    # them.
    "qgis_styles": True,
    # Add a 3D renderer block to the vector styles, so wall polygons
    # keep their true height in a QGIS 3D scene instead of
    # being draped on the terrain. The 3D symbol schema has moved between
    # QGIS releases more than the rest of the QML: if a layer refuses to
    # open, set this to false and the 2D style and temporal settings are
    # unaffected.
    "qgis_styles_3d": True,
    # CSV files (voxel ranges and histogram, MultiPatch field map):
    # "excel_cz" = ';' and decimal ',' (UTF-8 with BOM), what Excel with
    # Czech / European settings splits into columns; "standard" = ',' and
    # '.', for English Excel, pandas, R. See palm2gis/csvfile.py.
    "csv_format": "excel_cz",
    # Set by advanced.units.temperature (C | K), and C by default: an air
    # or surface temperature is wanted in degrees C, while a POTENTIAL
    # temperature (theta*) is kelvin-defined and is exempt whatever this
    # says. Covers tsurf*/t_surf*, t_surface and ta*, in EVERY product:
    # voxel NetCDF
    # and the surface element layers. Applied at
    # write time only - all physics (the Exner/ta derivation) still runs in
    # kelvin, and NoData cells keep their fill value. The `units` attribute
    # in the NetCDF outputs is set to "degC" accordingly. Inputs must stay
    # raw kelvin either way (see the raw-input guard).
    "celsius": True,
    # Explicit temperature scale for variables whose `units` attribute
    # cannot be read. Maps a variable name to "K" or "C", e.g.
    # {ta_2m*_xy: C}. Needed rarely: PALM's own unit strings are
    # recognised, including the truncated "degree_" it writes from a
    # fixed-length buffer. A stage RAISES on an unrecognised unit rather
    # than guessing, so this is the escape hatch when a new PALM version
    # writes something new.
    "temperature_units": {},
    # PALM's basic state, which fixes the Exner function used to derive ta,
    # t_surface and ah from potential temperature:
    #   Pi(z) = (surface_pressure / p0)^kappa - g z / (cp pt_surface)
    # Both are what PALM itself ran with, NOT the real atmosphere - PALM
    # converted T <-> theta with them, so only the same values invert that
    # exactly. Left null (the default) they are resolved per domain: see
    # georef.resolve_basic_state (dynamic driver for the root domain, the
    # p3d, the parent p3d for a nested child), and cross-checked against
    # ta / theta whenever a 3D file holds both. A value set here wins.
    # surface_pressure is in Pa (the namelist gives hPa), pt_surface in K.
    "surface_pressure": None,
    "pt_surface": None,
    "canopy": {
        "enabled": False,
        # Where `lad` lives - the static driver, unless overridden.
        "file_from": None,
        "prefix": "palm_",
        # LAD lifted from height-above-terrain onto absolute heights, as a
        # CF NetCDF: the ArcGIS voxel / QGIS mesh equivalent of what
        # paraview_vis produced for ParaView. The stage's only output.
        "write_volume": True,
        "volume_to": None,         # null -> <prefix>lad_3d.nc
    },
    # PALM's biometeorological indices (UTCI, PET, perceived temperature,
    # MRT) from the 2D xy output as a time-enabled 2D netCDF raster, with
    # roofs NoData and the UTCI heat-stress class (palm2gis/steps/bio.py).
    "bio": {
        "enabled": False,
        "file_from": None,         # DATA_2D_XY*_NETCDF* (bio_* quantities)
        "file_to": None,           # output .nc
        "indices": [],             # utci / pet / perct / mrt; [] = all
    },
    # Domain averages per record: a CSV and a PNG dashboard beside it.
    "summary": {
        "enabled": False,
        "file_to": None,           # the CSV; the PNG takes its name
        "file_from": None,         # 3D output: pedestrian level, wind
        "surface_from": None,      # surface output: surface temperature
        "data_2d_from": None,      # 2D xy output: bio indices
        "height": 2.0,             # m above the ground
        "wind_heights": [2.0, 4.0, 6.0, 8.0, 10.0],
        "time_zone": None,         # extra local-time column / plot axis
    },
    # This run minus a baseline run, from the products palm2gis made for
    # both (see palm2gis/steps/compare.py). Each *_to is an output file;
    # null skips it.
    "compare": {
        "enabled": False,
        "baseline": None,          # the baseline run's palm2gis config
        "voxel_to": None,          # .nc: delta_<var> of the voxel file
        "wind_to": None,           # .nc: delta_u/v/w/speed/dir_met
        "bio_to": None,            # .nc: delta_utci, ..., delta_utci_class
        "surfaces_gpkg_to": None,  # .gpkg: delta_<var> per element
        "surfaces_fgdb_to": None,  # .gdb: the same as MultiPatch
        "summary_to": None,        # .csv (+ .png): change in the averages
    },
    "stages": list(STAGES),
}


# ------------------------------
# 3. HELPERS
# ------------------------------
# Keys renamed since a released version: {section: {old: new}}. Honoured
# on load with a warning, so an existing job config keeps working.
_RENAMED_KEYS = {
    "surfaces": {"derive_ta": "derive_t_surface",
                 "derive_t_surf": "derive_t_surface"},
}


def _migrate_renamed_keys(user):
    """Accept pre-0.18 key names, warning once per key.

    surfaces.derive_ta derived the SURFACE skin temperature - while `ta`
    in PALM is the true AIR temperature. The name claimed the wrong
    quantity and the wrong medium, and sat next to voxel.derive_ta, which
    does genuinely derive air temperature. surfaces.derive_t_surf became
    derive_t_surface in 0.22 with the output renamed to `t_surface`, to
    match `theta_surface`. A legacy `t_surf` in surfaces.variables is
    renamed too.
    """
    sf = user.get("surfaces")
    if isinstance(sf, dict) and isinstance(sf.get("variables"), list) \
            and "t_surf" in sf["variables"]:
        warning("[config] surfaces.variables: 't_surf' is now 't_surface' "
                "(old name still works).")
        sf["variables"] = ["t_surface" if v == "t_surf" else v
                           for v in sf["variables"]]
    for section, renames in _RENAMED_KEYS.items():
        block = user.get(section)
        if not isinstance(block, dict):
            continue
        for old, new in renames.items():
            if old not in block:
                continue
            if new in block:
                warning("[config] {}.{} and {}.{} are both set - using "
                        "{}.{}.", section, old, section, new, section, new)
            else:
                warning("[config] {}.{} is now {}.{} (old name still works).",
                        section, old, section, new)
                block[new] = block[old]
            block.pop(old)


# Keys whose output was removed: {section: (key, ...)}. Ignored on load with
# a warning, so an existing job config still runs instead of silently
# producing less than it asks for.
_REMOVED_KEYS = {
    "surfaces": {**dict.fromkeys(("write_topview_raster",
                                  "write_topview_netcdf",
                                  "write_walls_gpkg", "wall_lines"),
                                 "0.19.0"),
                 # The per-timestep split of the old MultiPatch.
                 "multipatch_split": "0.30.0"},
    "canopy": dict.fromkeys(("write_lai", "write_canopy_height",
                             "lad_threshold"), "0.19.0"),
    # The wind GeoPackage (points / 3D arrows above the surface).
    "wind": dict.fromkeys(("heights_agl", "write_lines_3d", "include_w"),
                          "0.29.0"),
}


def _drop_removed_keys(user):
    """Warn about and discard keys for outputs that were removed."""
    for section, keys in _REMOVED_KEYS.items():
        block = user.get(section)
        if not isinstance(block, dict):
            continue
        for key, version in keys.items():
            if key not in block:
                continue
            if block.pop(key):
                warning("[config] {}.{} was removed in {} and is "
                        "ignored.",
                        section, key, version)


def _deep_merge(base, override):
    out = copy.deepcopy(base)
    for k, v in (override or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = _deep_merge(out[k], v)
        elif v is None and isinstance(out.get(k), dict):
            # A section header whose every option is commented out parses as
            # None - `bounds:` with nothing under it. That means "leave this
            # section at its defaults", not "replace it with null", and
            # taking it literally made everything downstream fail on
            # NoneType. Nulling a whole section has no useful meaning, so
            # the defaults are kept.
            continue
        else:
            out[k] = copy.deepcopy(v)
    return out



def _expand_path(value, name, key):
    """project.root / project.output_dir: fill in {name} (the project name)
    and expand ~ (home directory) and $VARIABLES."""
    text = str(value).replace("{name}", str(name))
    if "{" in text or "}" in text:
        raise ConfigError(f"{key}: only {{name}} can be filled in, "
                          f"got {value!r}.")
    text = os.path.expandvars(text)
    if "$" in text:
        raise ConfigError(f"{key}: {value!r} uses an environment variable "
                          f"that is not set.")
    return Path(text).expanduser()

class ConfigError(Exception):
    pass


# `time_from: 13:00` looks like a clock time but YAML 1.1 resolves it as a
# SEXAGESIMAL NUMBER - 780 here, 46800 for 13:00:00 - which then arrives as
# a plain seconds offset and silently converts the wrong period. There is no
# way to tell that apart from a genuine number once YAML has parsed it, so
# the raw text is checked instead.
_UNQUOTED_CLOCK = re.compile(
    r"^\s*(time_from|time_to)\s*:\s*(\d{1,2}:\d{2}(?::\d{2})?)\s*(?:#.*)?$",
    re.M)


def _check_unquoted_clock(text):
    m = _UNQUOTED_CLOCK.search(text)
    if m:
        key, val = m.group(1), m.group(2)
        raise ConfigError(
            "{key}: {val} must be QUOTED (\"{val}\"). Unquoted, YAML "
            "reads it as a sexagesimal number, not a clock time, and it "
            "would be taken as an offset in seconds from origin_time."
            .format(key=key, val=val))


# ------------------------------
# 4. CONFIG CLASS
# ------------------------------
class Config:
    """Loaded + validated palm2gis configuration.

    Access settings with item notation (cfg["voxel"]["file_to"]). Relative
    paths resolve against project.root (default: the config file's
    directory); output paths additionally resolve against
    project.output_dir.
    """

    def __init__(self, path):
        self._path = Path(path).resolve()
        if not self._path.is_file():
            raise FileNotFoundError(f"Config file not found: {path}")
        text = self._path.read_text()
        user = yaml.safe_load(text) or {}
        _check_unquoted_clock(text)

        # Two layouts load: the newcomer layout (input / region / one
        # block per output, see palm2gis.layout) is translated onto the
        # internal settings; the legacy layout already IS those settings.
        if is_new_layout(user):
            try:
                user, notes = translate(user)
            except LayoutError as exc:
                raise ConfigError(str(exc))
            from .layout import to_new_names
            from .log import set_message_names
            set_message_names(to_new_names)
            for note in notes:
                info("[config] {}", note)
            self.layout = "new"
        else:
            from .log import set_message_names
            set_message_names(None)
            _migrate_renamed_keys(user)
            _drop_removed_keys(user)
            self.layout = "legacy"
        self._cfg = _deep_merge(DEFAULTS, user)
        self._explicit_basic_state = {
            k: self._cfg[k] is not None
            for k in ("surface_pressure", "pt_surface")}
        name = self._cfg["project"]["name"]
        root = self._cfg["project"]["root"]
        self.root = (_expand_path(root, name, "project.root").resolve()
                     if root else self._path.parent)
        self.output_dir = self.resolve(_expand_path(
            self._cfg["project"]["output_dir"], name, "project.output_dir"))

        self._validate()

    # -- access ------------------------------------------------------------
    def __getitem__(self, key):
        return self._cfg[key]

    def as_plain_dict(self):
        return copy.deepcopy(self._cfg)

    # -- paths -------------------------------------------------------------
    def resolve(self, p):
        """Resolve a path against project.root (~ is the home directory)."""
        p = Path(p).expanduser()
        return p if p.is_absolute() else (self.root / p)

    def out_path(self, p):
        """Resolve an output path against project.output_dir."""
        p = Path(p).expanduser()
        return p if p.is_absolute() else (self.output_dir / p)

    def disp(self, p):
        """Path as shown in logs: relative to output_dir where possible, so
        lines stay short (the output dir is logged once per run)."""
        p = Path(p)
        try:
            return str(p.relative_to(self.output_dir))
        except ValueError:
            return str(p)

    # -- run-derived settings ----------------------------------------------
    def basic_state_explicit(self):
        """Which basic-state values the user set in the config (as loaded,
        before resolve_basic_state filled the rest in)."""
        return dict(self._explicit_basic_state)

    def set_basic_state(self, surface_pressure, pt_surface):
        """Store the resolved basic state [Pa, K]; see
        georef.resolve_basic_state."""
        self._cfg["surface_pressure"] = float(surface_pressure)
        self._cfg["pt_surface"] = float(pt_surface)

    # -- overwrite policy --------------------------------------------------
    @property
    def overwrite(self):
        return bool(self._cfg["project"]["overwrite"])

    def prepare_output(self, path, tag=""):
        """Decide whether `path` may be written, and get it ready.

        Returns False when the file already exists and project.overwrite is
        false - the caller then skips that product, so a rerun only fills in
        what is missing. With overwrite on, an existing file is REMOVED
        first: GDAL appends to an existing GeoPackage layer instead of
        replacing it, which would silently duplicate every feature.

        An existing file is never replaced unless overwrite is on. When
        the settings that produced it differ from the current ones (see
        palm2gis.state), the run keeps it and WARNS, naming the part of the
        config that changed; deciding to rewrite is the user's. Up to
        0.42.0 such a file was rewritten automatically.
        """
        path = Path(path)
        label = "[{}] ".format(tag) if tag else ""
        if path.exists():
            if not self.overwrite:
                changed = self.changed_settings(path, tag)
                if changed:
                    from .state import SECTION_NAMES
                    warning("{}kept: {} - it was written with different "
                            "settings (changed: {}). Rerun with --overwrite "
                            "to rewrite it, or delete it.", label,
                            self.disp(path),
                            ", ".join(dict.fromkeys(
                                SECTION_NAMES.get(k, k) for k in changed)))
                else:
                    info("{}kept (exists): {}", label, self.disp(path))
                return False
            # A File Geodatabase is a DIRECTORY, not a file, so unlink
            # raises on it. Everything else here is a plain file.
            if path.is_dir():
                shutil.rmtree(path, ignore_errors=True)
            else:
                path.unlink()
            # A shapefile is several files; a stale .dbf / .shx beside a
            # new or missing .shp makes a broken layer.
            if path.suffix.lower() == ".shp":
                for ext in (".shx", ".dbf", ".prj", ".cpg", ".qix",
                            ".sbn", ".sbx", ".shp.xml"):
                    side = path.with_suffix(ext)
                    if side.exists():
                        side.unlink()
            debug("{}replacing {}", label, self.disp(path))
        path.parent.mkdir(parents=True, exist_ok=True)
        # Remember that this run is (re)writing the file. Only these get
        # re-stamped with provenance afterwards; stamping every existing
        # output would touch files a rerun is supposed to leave alone.
        try:
            self._written.add(Path(path).resolve())
        except AttributeError:
            self._written = {Path(path).resolve()}
        return True

    def was_written(self, path):
        """True when this run actually (re)wrote `path`."""
        return Path(path).resolve() in getattr(self, "_written", set())

    @contextmanager
    def atomic_output(self, path, tag=""):
        """Write to a temporary file, move it into place only on success.

        Yields the temporary path to write to. A stage that raises - or a
        run that is interrupted - therefore leaves no half-written output
        behind that a later rerun would mistake for a finished product
        (the skip logic goes by file existence, so a truncated NetCDF
        would be kept silently). The temporary sits in the destination
        directory so the final move stays on one filesystem and is atomic.
        """
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        # GDAL recognises a File Geodatabase only by the .gdb ending, so
        # its temporary twin is <name>.partial.gdb.
        tmp = (path.with_name(path.stem + ".partial.gdb")
               if path.suffix.lower() == ".gdb"
               else path.with_name(path.name + ".partial"))

        def _remove(p):
            # A File Geodatabase is a DIRECTORY.
            if p.is_dir():
                shutil.rmtree(p, ignore_errors=True)
            elif p.exists():
                p.unlink()

        _remove(tmp)
        try:
            yield tmp
        except BaseException:
            if tmp.exists():
                _remove(tmp)
                debug("{}discarded the partial {}",
                      "[{}] ".format(tag) if tag else "", tmp.name)
            raise
        if tmp.is_dir() and path.exists():
            _remove(path)               # os.replace cannot overwrite a dir
        os.replace(tmp, path)

    def changed_settings(self, path, tag=""):
        """Config sections that differ from those *path* was written with
        ([] if the same, unknown, or state tracking is off)."""
        state = getattr(self, "_state", None)
        if state is None or not tag:
            return []
        from .state import stage_parts
        return state.changed(path, stage_parts(self, tag))

    def note_written(self, path, tag=""):
        """Record which config produced `path` (see palm2gis.state)."""
        state = getattr(self, "_state", None)
        if state is not None and tag:
            from .state import stage_parts
            state.record(path, stage_parts(self, tag))

    # -- validation --------------------------------------------------------
    def _validate(self):
        c = self._cfg
        if not c["domain"]["static_driver"]:
            raise ConfigError("domain.static_driver is required.")
        if not c["domain"]["p3d"] and (c["domain"]["nz"] is None
                                       or c["domain"]["dz"] is None):
            raise ConfigError("Give either domain.p3d or both domain.nz "
                              "and domain.dz.")

        # Catch a malformed time window at load time rather than halfway
        # through the first stage. A dummy origin is enough to check the
        # form; the real origin_time is only needed for the conversion.
        import datetime as _dt
        from .steps.georef import parse_time_bound
        ref = _dt.datetime(2000, 1, 1)
        try:
            _, dt0 = parse_time_bound(c["bounds"].get("time_from"), ref,
                                      "bounds.time_from")
            parse_time_bound(c["bounds"].get("time_to"), ref,
                             "bounds.time_to", after=dt0)
            from .steps.georef import parse_time_every
            parse_time_every(c["bounds"].get("time_every"))
        except RuntimeError as exc:
            raise ConfigError(str(exc))

        for stage in c["stages"]:
            if stage not in STAGES:
                raise ConfigError(f"Unknown stage in stages: {stage} "
                                  f"(known: {', '.join(STAGES)}).")

        for key in ("palm", "output"):
            val = c["crs"].get(key)
            if val is None:
                continue
            try:
                from pyproj import CRS as _CRS
                _CRS.from_user_input(val)
            except Exception as exc:
                raise ConfigError(f"crs.{key}: {val!r} is not a CRS pyproj "
                                  f"understands ({exc}).")

        if c["crs"].get("resampling") not in ("conservative", "nearest"):
            raise ConfigError(f"crs.resampling must be 'conservative' or "
                              f"'nearest', got "
                              f"{c['crs'].get('resampling')!r}.")

        mode = c["crs"]["netcdf_attributes"]
        if mode not in ("wkt", "cf"):
            raise ConfigError(f"crs.netcdf_attributes must be 'wkt' or "
                              f"'cf', got {mode!r}.")

        if c["voxel"]["enabled"]:
            for key in ("file_from", "file_to"):
                if not c["voxel"][key]:
                    raise ConfigError(f"voxel.{key} is required when "
                                      "voxel.enabled: true.")
            if not (c["voxel"]["do_velocity"] or c["voxel"]["scalars"]
                    or c["voxel"]["derive_ta"] or c["voxel"]["derive_ah"]
                    or c["voxel"]["derive_speed_3d"]
                    or c["voxel"]["derive_speed"]):
                raise ConfigError("voxel: nothing to write - enable "
                                  "do_velocity, derive_ta, derive_ah or "
                                  "derive_speed_3d, "
                                  "or list scalars.")
        if c["surfaces"]["enabled"]:
            if not c["surfaces"]["file_from"]:
                raise ConfigError("surfaces.file_from is required when "
                                  "surfaces.enabled: true.")
            if not (c["surfaces"]["variables"]
                    or c["surfaces"]["derive_t_surface"]):
                raise ConfigError("surfaces.variables must list at least "
                                  "one variable.")
        bo = c["bio"]
        if bo["enabled"]:
            for key in ("file_from", "file_to"):
                if not bo[key]:
                    raise ConfigError(f"bio.{key} is required when "
                                      "bio.enabled: true.")
            from .steps.bio import INDICES
            bad = [i for i in (bo["indices"] or [])
                   if str(i).lower() not in INDICES]
            if bad:
                raise ConfigError("bio.indices: {} unknown - choose from {}."
                                  .format(", ".join(map(str, bad)),
                                          ", ".join(INDICES)))
        sm = c["summary"]
        if sm["enabled"]:
            if not sm["file_to"]:
                raise ConfigError("summary needs a file (the CSV).")
            if not (sm["file_from"] or sm["surface_from"]
                    or sm["data_2d_from"]):
                raise ConfigError("summary needs input.data_3d, "
                                  "input.surface_data or input.data_2d.")
            h = sm["height"]
            if isinstance(h, bool) or not isinstance(h, (int, float)) \
                    or h <= 0:
                raise ConfigError("summary.height must be a positive number "
                                  "of metres above the ground, got {!r}."
                                  .format(h))
            whs = sm["wind_heights"] or []
            if not isinstance(whs, (list, tuple)) or any(
                    isinstance(w, bool) or not isinstance(w, (int, float))
                    or w <= 0 for w in whs):
                raise ConfigError("summary.wind_heights must list positive "
                                  "heights above the ground in metres, e.g. "
                                  "[2, 5, 10], got {!r}.".format(whs))
            if sm.get("time_zone"):
                from .steps.georef import parse_zone
                try:
                    parse_zone(str(sm["time_zone"]), "summary.time_zone")
                except RuntimeError as exc:
                    raise ConfigError(str(exc))
        if c["wind"]["enabled"]:
            if not c["wind"]["file_from"]:
                raise ConfigError("wind.file_from is required when "
                                  "wind.enabled: true.")
            if not (c["wind"]["grid_to"] or c["wind"]["file_to"]):
                raise ConfigError("wind: set grid_to (netCDF), file_to "
                                  "(arrows .gpkg) or both.")
            sc = c["wind"]["arrow_scale"]
            if (isinstance(sc, bool) or not isinstance(sc, (int, float))
                    or sc <= 0):
                raise ConfigError(f"wind.arrow_scale must be a positive "
                                  f"number, got {sc!r}.")
            gh = c["wind"]["grid_heights"]
            if not isinstance(c["wind"]["grid_per_height"], bool):
                raise ConfigError("wind.grid_per_height must be true or "
                                  "false (without quotes), got {!r}."
                                  .format(c["wind"]["grid_per_height"]))
            hs = c["wind"]["grid_height_step"]
            if hs is not None:
                if (isinstance(hs, bool) or not isinstance(hs, (int, float))
                        or hs <= 0):
                    raise ConfigError(
                        "wind.grid_height_step must be a positive number of "
                        "metres, got {!r}.".format(hs))
                if gh:
                    raise ConfigError(
                        "wind.grid_height_step and wind.grid_heights are both "
                        "set - use one: a step for evenly spaced heights, or "
                        "a list.")
            if c["wind"]["grid_to"] and gh is not None:
                # None: every PALM level of the voxel range.
                if not isinstance(gh, (list, tuple)) or not gh:
                    raise ConfigError(
                        "wind.grid_heights must list heights ABOVE SEA "
                        "LEVEL [m], e.g. [200, 210], or be left out for "
                        "every level of the voxel range; got {!r}."
                        .format(gh))
                for h in gh:
                    if isinstance(h, bool) or not isinstance(h, (int,
                                                                 float)):
                        raise ConfigError("wind.grid_heights: {!r} is not "
                                          "a number.".format(h))
                if len(set(float(h) for h in gh)) != len(gh):
                    raise ConfigError("wind.grid_heights lists a height "
                                      "more than once.")
            for key in ("grid_stride", "stride"):
                v = c["wind"][key]
                if not isinstance(v, int) or isinstance(v, bool) or v < 1:
                    raise ConfigError(f"wind.{key} must be a whole number "
                                      f"of at least 1, got {v!r}.")
        cp = c["compare"]
        if cp["enabled"]:
            from .steps.compare import OUTPUTS, missing_products
            if not cp["baseline"]:
                raise ConfigError("compare.baseline is required: the "
                                  "palm2gis config of the baseline run.")
            if not any(cp.get(k) for k, _p in OUTPUTS):
                raise ConfigError("compare: no output set - give at least "
                                  "one of {}.".format(", ".join(
                                      "compare." + k for k, _p in OUTPUTS)))
            for key, prod, need in missing_products(self):
                raise ConfigError(
                    "compare.{} differences the {} output, which this "
                    "config does not make - set {}.".format(key, prod,
                                                             need))
        from .csvfile import FORMATS as _CSV_FORMATS
        if c["csv_format"] not in _CSV_FORMATS:
            raise ConfigError("csv_format must be {}, got {!r}.".format(
                " or ".join(_CSV_FORMATS), c["csv_format"]))
        for key, val in (("project.overwrite", c["project"]["overwrite"]),
                         ("celsius", c["celsius"])):
            if not isinstance(val, bool):
                raise ConfigError(f"{key} must be true or false (without "
                                  f"quotes), got {val!r}.")

        # Two outputs on one path: the later stage silently replaces the
        # earlier one's file (a wind grid named like the voxel NetCDF left
        # no voxel output at all, and the run still reported success).
        from .pipeline import stage_outputs
        seen = {}
        for stage in STAGES:
            if not c[stage]["enabled"]:
                continue
            for path in stage_outputs(self, stage):
                key = str(Path(path).resolve())
                if key in seen:
                    raise ConfigError(
                        "{} and {} would both write {} - give them "
                        "different filenames.".format(seen[key], stage,
                                                      Path(path).name))
                seen[key] = stage

        # An output on an INPUT: prepare_output deletes an existing file
        # before writing (with overwrite on), and it runs before the
        # input is opened - so the PALM output was deleted and the stage
        # then failed on the missing file. Compared after resolving links
        # and "..", and also when an output (a .gdb folder) would contain
        # an input.
        inputs = {"domain.static_driver": c["domain"]["static_driver"],
                  "domain.p3d": c["domain"]["p3d"],
                  "domain.dynamic_driver": c["domain"]["dynamic_driver"]}
        for stage in STAGES:
            if c[stage]["enabled"] and c[stage].get("file_from"):
                inputs[f"{stage}.file_from"] = c[stage]["file_from"]
        if c["summary"]["enabled"]:
            for key in ("surface_from", "data_2d_from"):
                if c["summary"].get(key):
                    inputs[f"summary.{key}"] = c["summary"][key]
        in_paths = {name: self.resolve(p).resolve()
                    for name, p in inputs.items() if p}
        if c["compare"]["enabled"] and c["compare"]["baseline"]:
            from .steps.compare import baseline_path
            in_paths["compare.baseline"] = baseline_path(self).resolve()
        if getattr(self, "_path", None):
            in_paths["the config file"] = Path(self._path).resolve()
        for key, stage in seen.items():
            out = Path(key)
            for name, inp in in_paths.items():
                if inp == out or out in inp.parents:
                    raise ConfigError(
                        "{} output {} would overwrite {} ({}) - write the "
                        "outputs somewhere else.".format(stage, out.name,
                                                         name, inp))
