"""Scenario comparison: this run minus a baseline run, product by product.

A PALM study usually asks what a change does - trees planted, a green
roof, a new building - so the layer people want is the DIFFERENCE
between two runs of the same domain. This stage writes it from the
products palm2gis has already made for both runs, never from raw PALM
output:

  voxel     `delta_<var>` on the voxel grid, for every variable both
            voxel files hold (u, v, w, ta, theta, q, speed, ...)
  wind      `delta_u`, `delta_v`, `delta_w`, `delta_speed` and
            `delta_dir_met` at the wind file's heights
  bio       `delta_utci`, `delta_pet`, ... on the 2D map of the
            thermal comfort indices, and `delta_utci_class`: how many
            UTCI heat-stress classes the change moved each place
  surfaces  `delta_<var>` on every ground, roof and wall element of this
            run, matched to the baseline's element at the same place
  summary   the change in each domain average, per record, as a CSV and
            a PNG

Working on the products means both runs went through exactly the same
code: velocities are already destaggered to cell centres, temperatures
converted, the region and time window cut, and terrain and buildings
are NoData. Destaggering is linear, so the difference of two
destaggered fields is the destaggered difference; a SPEED, though, is
not linear - the change in speed is not the speed of the change in the
vector - so each run's speed is computed first (as both products do)
and only then subtracted.

Rules:

  * Sign: scenario (this config) minus baseline (compare.baseline).
  * The horizontal grid must be identical (same domain, resolution,
    origin, region and output CRS); the stage stops otherwise rather
    than subtract two different places. Levels and records are matched
    by VALUE: only those in both files are compared.
  * A cell that is NoData in EITHER run - terrain, or a building that
    exists in only one of them - is NoData in the difference.
  * Surface elements are matched by position and orientation, not by
    their index, which shifts as soon as the buildings differ. An
    element of this run with no counterpart (a new wall) is kept with
    NULL differences and `matched` = 0.
  * A temperature difference is in kelvin (1 K = 1 degC of change),
    marked CF `units_metadata = "temperature: difference"`, so no reader
    applies the 273.15 offset of an absolute temperature.
"""

import datetime
from pathlib import Path

import numpy as np
from netCDF4 import Dataset, num2date

from ..csvfile import CsvOut, read_rows
from ..descriptions import (long_name, write_gpkg_descriptions,
                            write_with_aliases)
from ..log import debug, info, stopwatch, warning
from .histogram import distribution, percentiles

PREFIX = "delta_"

# Below this speed [m/s] in either run, a wind direction is noise: its
# change is NoData.
CALM = 0.2

# Element attributes that describe the element, not a quantity.
_ELEMENT_FIELDS = ("elem_id", "orient", "zenith", "azimuth", "z", "z_agl",
                   "rec", "time")

_TEMP_UNITS = {"k", "kelvin", "degc", "degree_c", "degrees_c", "deg_c",
               "celsius", "degree_celsius", "degrees_celsius", "°c",
               "degree_"}

# compare.<key> -> the product it differences.
OUTPUTS = (("voxel_to", "voxel"), ("wind_to", "wind"), ("bio_to", "bio"),
           ("surfaces_gpkg_to", "surfaces"),
           ("surfaces_fgdb_to", "surfaces"), ("summary_to", "summary"))

# What a product needs in a config, for the messages.
_NEEDS = {
    "voxel": "voxel.file_to",
    "wind": "wind.grid_to (one file, not per height)",
    "bio": "bio.file_to",
    "surfaces": "surfaces.write_all_elements_gpkg",
    "summary": "summary.file_to",
}


# ------------------------------
# 1. PRODUCTS OF A RUN
# ------------------------------
def product_paths(cfg):
    """{product: path} of the outputs a config makes that a comparison
    can read: the voxel netCDF, the wind netCDF (one file), the surface
    GeoPackage and the summary CSV."""
    from .wind import per_height
    out = {}
    vx = cfg["voxel"]
    if vx["enabled"] and vx["file_to"]:
        out["voxel"] = cfg.out_path(vx["file_to"])
    wd = cfg["wind"]
    if wd["enabled"] and wd["grid_to"] and not per_height(wd):
        out["wind"] = cfg.out_path(wd["grid_to"])
    bo = cfg["bio"]
    if bo["enabled"] and bo["file_to"]:
        out["bio"] = cfg.out_path(bo["file_to"])
    sf = cfg["surfaces"]
    if sf["enabled"] and sf["write_all_elements_gpkg"]:
        out["surfaces"] = cfg.out_path(
            sf["all_elements_to"] or "{}surfaces.gpkg".format(sf["prefix"]))
    sm = cfg["summary"]
    if sm["enabled"] and sm["file_to"]:
        out["summary"] = cfg.out_path(sm["file_to"])
    return out


def missing_products(cfg):
    """compare outputs that ask for a product this config does not make:
    [(compare key, product, what it needs)]."""
    cp = cfg["compare"]
    have = product_paths(cfg)
    return [(key, prod, _NEEDS[prod]) for key, prod in OUTPUTS
            if cp.get(key) and prod not in have]


def output_paths(cfg):
    """compare outputs in the order they are written (the summary CSV is
    followed by its PNG)."""
    cp = cfg["compare"]
    out = []
    for key, _prod in OUTPUTS:
        if cp.get(key):
            p = cfg.out_path(cp[key])
            out.append(p)
            if key == "summary_to":
                out.append(p.with_suffix(".png"))
    return out


def baseline_path(cfg):
    """compare.baseline as a path. A relative one is read from the folder
    of THIS config file, not project.root: configs usually sit side by
    side in config/, while each run's data has a root of its own."""
    p = Path(str(cfg["compare"]["baseline"])).expanduser()
    return p if p.is_absolute() else Path(cfg._path).parent / p


def load_baseline(cfg):
    """The baseline run's Config (compare.baseline)."""
    from ..config import Config, ConfigError
    from ..layout import to_new_names
    from ..log import set_message_names

    path = baseline_path(cfg)
    if not path.is_file():
        raise RuntimeError("[compare] compare.baseline: {} not found. Give "
                           "the palm2gis config of the baseline run."
                           .format(path))
    if path.resolve() == Path(cfg._path).resolve():
        raise RuntimeError("[compare] compare.baseline is this run's own "
                           "config - give the baseline run's config.")
    try:
        base = Config(path)
    except (ConfigError, FileNotFoundError) as exc:
        raise RuntimeError("[compare] the baseline config {} does not "
                           "load: {}".format(path, exc))
    finally:
        # Loading a config installs ITS message vocabulary; this run's
        # messages keep this config's.
        set_message_names(to_new_names if cfg.layout == "new" else None)
    return base


# ------------------------------
# 2. SHARED HELPERS
# ------------------------------
def _is_temperature_unit(units):
    return str(units or "").strip().lower() in _TEMP_UNITS


def _seconds(nc):
    """Times of a palm2gis netCDF as POSIX seconds (None for a file whose
    time axis is a record index)."""
    tv = nc.variables["time"]
    units = getattr(tv, "units", "")
    vals = np.asarray(tv[:], dtype="f8")
    if "since" not in units:
        return None
    dts = num2date(vals, units, getattr(tv, "calendar", "standard"),
                   only_use_cftime_datetimes=False,
                   only_use_python_datetimes=True)
    out = []
    for d in np.atleast_1d(dts):
        if d.tzinfo is None:
            d = d.replace(tzinfo=datetime.timezone.utc)
        out.append(round(d.timestamp()))
    return out


def _fmt_utc(sec):
    return datetime.datetime.fromtimestamp(
        sec, datetime.timezone.utc).strftime("%Y-%m-%d %H:%M")


def _match(a, b, tol):
    """Index pairs (ia, ib) of the values a[ia] == b[ib] within tol, in
    the order of a."""
    b = np.asarray(b, dtype="f8")
    ia, ib = [], []
    for i, v in enumerate(np.asarray(a, dtype="f8")):
        d = np.abs(b - v)
        j = int(np.argmin(d)) if d.size else -1
        if j >= 0 and d[j] <= tol:
            ia.append(i)
            ib.append(j)
    return ia, ib


def _stale(cfg, out, inputs):
    """Warn when an existing output is older than what it was made from:
    the products of either run were rewritten after it."""
    if not out.exists() or cfg.overwrite:
        return
    t_out = out.stat().st_mtime
    newer = [p for p in inputs if Path(p).exists()
             and Path(p).stat().st_mtime > t_out]
    if newer:
        warning("[compare] kept: {} is older than {} - rerun with "
                "--overwrite to compare the current outputs.",
                cfg.disp(out), ", ".join(cfg.disp(p) for p in newer))


def _prepare(cfg, out, inputs):
    ok = cfg.prepare_output(out, "compare")
    if not ok:
        _stale(cfg, out, inputs)
    return ok


def _symmetric_range(ncvar, n_rec, lo, hi, fill):
    """[-a, a] with a = the larger of |p2|, |p98| of the difference: a
    Min/Max for a diverging colour ramp centred on no change."""
    edges, counts = distribution(ncvar, n_rec, lo, hi, fill)
    pct = percentiles(edges, counts, (2, 98))
    a = max(abs(pct[2]), abs(pct[98]))
    return -a, a


# ------------------------------
# 3. GRIDDED PRODUCTS (VOXEL, WIND)
# ------------------------------
def _grid_dims(nc, name):
    """(time, z, y, x) - or (time, y, x) for a 2D map - dimension names of
    the data variables of a palm2gis netCDF, from the first one found."""
    for ndim in (4, 3):
        for var in nc.variables.values():
            if var.ndim == ndim and var.dimensions[0] == "time":
                return var.dimensions
    raise RuntimeError("[compare] {} holds no (time, [z,] y, x) variable - "
                       "not a palm2gis voxel, wind or bio file."
                       .format(name))


def _check_horizontal(sc, bs, dims, names):
    """Stop unless the horizontal axes are the same in both files."""
    for d in dims:
        if d not in sc.variables or d not in bs.variables:
            raise RuntimeError("[compare] {} or {} has no '{}' axis."
                               .format(*names, d))
        a = np.asarray(sc.variables[d][:], dtype="f8")
        b = np.asarray(bs.variables[d][:], dtype="f8")
        step = float(np.median(np.abs(np.diff(a)))) if a.size > 1 else 1.0
        if a.size != b.size or not np.allclose(a, b, rtol=0.0,
                                               atol=1e-3 * step):
            raise RuntimeError(
                "[compare] the {d} axes differ: {} has {} cells "
                "{:.6g} .. {:.6g}, {} has {} cells {:.6g} .. {:.6g}. A "
                "difference needs the same grid: the same domain, "
                "resolution, region and output CRS in both configs."
                .format(names[0], a.size, a.min(), a.max(), names[1],
                        b.size, b.min(), b.max(), d=d))
    wkt = [getattr(nc.variables["crs"], "crs_wkt", None)
           if "crs" in nc.variables else None for nc in (sc, bs)]
    if wkt[0] and wkt[1] and wkt[0] != wkt[1]:
        raise RuntimeError("[compare] {} and {} are in different CRS - "
                           "set the same input.crs and project.output_crs "
                           "in both configs.".format(*names))


def _pair_times(sc, bs, names):
    """[(record in scenario, record in baseline, seconds or None)]."""
    ta, tb = _seconds(sc), _seconds(bs)
    na, nb = len(sc.dimensions["time"]), len(bs.dimensions["time"])
    if ta is None or tb is None:
        n = min(na, nb)
        warning("[compare] {} has no real times - records are paired by "
                "position ({} of them).", names[0 if ta is None else 1], n)
        return [(i, i, None) for i in range(n)]
    ia, ib = _match(ta, tb, 0.5)
    if not ia:
        raise RuntimeError(
            "[compare] no time in common: {} covers {} .. {} UTC, {} "
            "covers {} .. {} UTC. Set the same time window in both "
            "configs.".format(names[0], _fmt_utc(ta[0]), _fmt_utc(ta[-1]),
                              names[1], _fmt_utc(tb[0]), _fmt_utc(tb[-1])))
    if len(ia) < max(na, nb):
        warning("[compare] {} of {} records in {} and {} of {} in {} are "
                "at the same time - only those are compared.", len(ia), na,
                names[0], len(ib), nb, names[1])
    return [(i, j, ta[i]) for i, j in zip(ia, ib)]


def _pair_levels(sc, bs, zdim, names):
    za = np.asarray(sc.variables[zdim][:], dtype="f8")
    zb = np.asarray(bs.variables[zdim][:], dtype="f8")
    ia, ib = _match(za, zb, 1e-3)
    if not ia:
        raise RuntimeError(
            "[compare] no height in common: {} spans {:.2f} .. {:.2f} m, "
            "{} {:.2f} .. {:.2f} m.".format(names[0], za.min(), za.max(),
                                             names[1], zb.min(), zb.max()))
    if len(ia) < max(za.size, zb.size):
        info("[compare] {} of {} heights in {} are also in {} - only those "
             "are compared.", len(ia), za.size, names[0], names[1])
    return ia, ib


def _copy_var(src, dst, name, index=None):
    """Copy a 1-D coordinate (or the scalar crs) variable with its
    attributes, optionally only the entries in *index*."""
    v = src.variables[name]
    attrs = {k: v.getncattr(k) for k in v.ncattrs() if k != "_FillValue"}
    out = dst.createVariable(name, v.dtype, v.dimensions)
    out.setncatts(attrs)
    if v.ndim:
        data = v[:]
        out[:] = data if index is None else np.asarray(data)[index]
    return out


def _diff_netcdf(cfg, kind, sc_path, bs_path, out_path, names_run):
    """One gridded difference file (voxel or wind)."""
    sw = stopwatch()
    names = (cfg.disp(sc_path), cfg.disp(bs_path))
    with Dataset(sc_path) as sc, Dataset(bs_path) as bs:
        dims = _grid_dims(sc, names[0])
        if _grid_dims(bs, names[1]) != dims:
            raise RuntimeError("[compare] {} and {} have different axes ({} "
                               "and {}).".format(*names, dims,
                                                 _grid_dims(bs, names[1])))
        if len(dims) == 4:
            tdim, zdim, ydim, xdim = dims
        else:
            (tdim, ydim, xdim), zdim = dims, None
        _check_horizontal(sc, bs, (ydim, xdim), names)
        recs = _pair_times(sc, bs, names)
        # A 2D map has one "level", read as (time, y, x).
        ka, kb = (_pair_levels(sc, bs, zdim, names) if zdim
                  else ([None], [None]))

        data = [n for n, v in sc.variables.items()
                if v.dimensions == dims and n in bs.variables
                and bs.variables[n].dimensions == dims]
        only = sorted(set(n for n, v in sc.variables.items()
                          if v.dimensions == dims) ^ set(
            n for n, v in bs.variables.items() if v.dimensions == dims))
        if only:
            info("[compare] {}: in one run only, not compared: {}", kind,
                 ", ".join(only))
        if not data:
            raise RuntimeError("[compare] {} and {} share no variable."
                               .format(*names))
        for n in data:
            ua = str(getattr(sc.variables[n], "units", ""))
            ub = str(getattr(bs.variables[n], "units", ""))
            if ua != ub:
                raise RuntimeError(
                    "[compare] {} is in {} in this run and in {} in the "
                    "baseline - set the same advanced.units in both "
                    "configs.".format(n, ua or "no units", ub or
                                      "no units"))

        with cfg.atomic_output(out_path, "compare") as tmp, \
                Dataset(tmp, "w", format="NETCDF4") as fo:
            for k in sc.ncattrs():
                if k.startswith("palm2gis_") or k == "history":
                    continue
                fo.setncattr(k, sc.getncattr(k))
            fo.title = "Change, {} minus {}: {}".format(
                names_run[0], names_run[1], getattr(sc, "title", kind))
            fo.palm2gis_compare_scenario = str(sc_path)
            fo.palm2gis_compare_baseline = str(bs_path)
            fo.comment = ("Each delta_<variable> is the scenario's value "
                          "minus the baseline's. NoData where either run "
                          "has none (terrain, or a building in either).")
            fo.createDimension(tdim, len(recs))
            if zdim:
                fo.createDimension(zdim, len(ka))
            fo.createDimension(ydim, len(sc.dimensions[ydim]))
            fo.createDimension(xdim, len(sc.dimensions[xdim]))
            _copy_var(sc, fo, tdim, [r[0] for r in recs])
            if zdim:
                _copy_var(sc, fo, zdim, ka)
            _copy_var(sc, fo, ydim)
            _copy_var(sc, fo, xdim)
            gm = None
            if "crs" in sc.variables:
                _copy_var(sc, fo, "crs")
                gm = "crs"

            outs = {}
            for n in data:
                src = sc.variables[n]
                fill = float(getattr(src, "_FillValue", np.nan))
                ov = fo.createVariable(PREFIX + n, "f4", dims,
                                       fill_value=fill, zlib=True,
                                       complevel=4)
                if gm:
                    ov.grid_mapping = gm
                units = str(getattr(src, "units", ""))
                ov.long_name = long_name(PREFIX + n,
                                         getattr(src, "long_name", None))
                if _is_temperature_unit(units):
                    ov.units = "K"
                    ov.units_metadata = "temperature: difference"
                    ov.comment = ("change in temperature: 1 K of change is "
                                  "1 degC of change")
                    ov.palm2gis_source_units = units
                elif n == "dir_met":
                    ov.units = "degree"
                    ov.comment = (
                        "change in the direction the wind blows FROM, "
                        "-180 .. 180 degrees, positive = turned clockwise. "
                        "NoData where either run is below {:g} m/s, where a "
                        "direction is noise.".format(CALM))
                elif n == "utci_class":
                    ov.units = "1"
                    ov.comment = (
                        "change in the UTCI heat-stress class, in classes: "
                        "-1 = one class cooler (e.g. strong -> moderate "
                        "heat stress), +1 = one class hotter, 0 = the same "
                        "class")
                elif units:
                    ov.units = units
                outs[n] = (ov, fill, [np.inf, -np.inf, 0.0, 0])

            def read(nc, n, it, k):
                # One level at a time: a whole 3D record of a large cut is
                # hundreds of MB per array, and four are alive at once.
                idx = (it,) if k is None else (it, k)
                a = np.ma.filled(nc.variables[n][idx].astype("f8"), np.nan)
                a[a == -9999.0] = np.nan
                return a

            only_one = 0
            for q, (ia, ib, _s) in enumerate(recs):
                for kz, (k_a, k_b) in enumerate(zip(ka, kb)):
                    calm = None
                    if "dir_met" in outs and "speed" in data:
                        calm = ((read(sc, "speed", ia, k_a) < CALM)
                                | (read(bs, "speed", ib, k_b) < CALM))
                    for n in data:
                        ov, fill, acc = outs[n]
                        a, b = read(sc, n, ia, k_a), read(bs, n, ib, k_b)
                        if q == 0 and n == data[0]:
                            only_one += int((np.isfinite(a)
                                             ^ np.isfinite(b)).sum())
                        d = a - b
                        if n == "dir_met":
                            d = (d + 180.0) % 360.0 - 180.0
                            if calm is not None:
                                d[calm] = np.nan
                        ok = np.isfinite(d)
                        if ok.any():
                            acc[0] = min(acc[0], float(d[ok].min()))
                            acc[1] = max(acc[1], float(d[ok].max()))
                            acc[2] += float(d[ok].sum())
                            acc[3] += int(ok.sum())
                        ov[(q,) if zdim is None else (q, kz)] = np.where(
                            ok, d, fill).astype("f4")
                debug("[compare] {}: record {}/{} written", kind, q + 1,
                      len(recs))

            for n in data:
                ov, fill, (lo, hi, total, cnt) = outs[n]
                if not cnt:
                    continue
                ov.actual_range = np.array([lo, hi], dtype="f4")
                r0, r1 = _symmetric_range(ov, len(recs), lo, hi, fill)
                ov.palm2gis_display_range = np.array([r0, r1], dtype="f4")
                ov.palm2gis_display_range_comment = (
                    "-a .. a, a = the larger of |p2| and |p98| of the "
                    "change over all records: a Min/Max for a diverging "
                    "colour ramp centred on no change")
                info("[compare] {}{}: mean {:+.3g}, {:+.3g} .. {:+.3g} {}; "
                     "suggested Min/Max {:.3g} .. {:.3g}", PREFIX, n,
                     total / cnt, lo, hi, getattr(ov, "units", ""), r0, r1)
    if only_one:
        info("[compare] {}: {} cells of the first record are NoData in one "
             "run only (terrain or a building that differs) - NoData in "
             "the difference.", kind, only_one)
    info("[compare] wrote {}: {} variables x {} records in {}",
         cfg.disp(out_path), len(data), len(recs), sw)


# ------------------------------
# 4. SURFACES
# ------------------------------
def _gpkg_layer(path):
    import pyogrio
    layers = [str(n) for n, _g in pyogrio.list_layers(path)
              if str(n) != "layer_styles"]
    if not layers:
        raise RuntimeError("[compare] {} holds no surface layer."
                           .format(path))
    return layers[0]


def _records(path, layer):
    """{record index: POSIX seconds} of a surface GeoPackage."""
    import pyogrio
    df = pyogrio.read_dataframe(path, layer=layer, columns=["rec", "time"],
                                read_geometry=False)
    import pandas as pd
    t = pd.to_datetime(df["time"], utc=True, errors="coerce")
    out = {}
    for r, tt in zip(df["rec"].to_numpy(), t):
        if int(r) not in out:
            out[int(r)] = (None if pd.isna(tt)
                           else round(tt.timestamp()))
    return out


def _element_keys(frame):
    """One hashable key per element: orientation and the mean of its
    corners, quantised to 1 mm (1e-8 degree in a geographic CRS)."""
    import shapely
    coords, idx = shapely.get_coordinates(frame.geometry.values,
                                          include_z=True,
                                          return_index=True)
    n = len(frame)
    cnt = np.bincount(idx, minlength=n).astype("f8")
    mean = np.stack([np.bincount(idx, coords[:, c], minlength=n) / cnt
                     for c in range(3)], axis=1)
    geo = frame.crs is not None and frame.crs.is_geographic
    q = np.array([1e-8, 1e-8, 1e-3]) if geo else np.array([1e-3] * 3)
    cells = np.round(mean / q).astype(np.int64)
    orient = frame["orient"].astype(str).to_numpy()
    return [(o, int(c[0]), int(c[1]), int(c[2]))
            for o, c in zip(orient, cells)]


def _diff_surfaces(cfg, sc_path, bs_path, gpkg_out, fgdb_out, names_run):
    import geopandas as gpd
    import pyogrio
    from shapely.geometry import GeometryCollection

    sw = stopwatch()
    names = (cfg.disp(sc_path), cfg.disp(bs_path))
    la, lb = _gpkg_layer(sc_path), _gpkg_layer(bs_path)
    ra, rb = _records(sc_path, la), _records(bs_path, lb)
    if not ra or not rb:
        raise RuntimeError("[compare] {} holds no elements."
                           .format(names[0] if not ra else names[1]))
    recs_a, recs_b = sorted(ra), sorted(rb)
    if any(ra[r] is None for r in recs_a) or any(rb[r] is None
                                                 for r in recs_b):
        n = min(len(recs_a), len(recs_b))
        warning("[compare] surfaces: a file has no real times - records "
                "are paired by position ({} of them).", n)
        pairs = [(recs_a[i], recs_b[i], ra[recs_a[i]]) for i in range(n)]
    else:
        ia, ib = _match([ra[r] for r in recs_a], [rb[r] for r in recs_b],
                        0.5)
        pairs = [(recs_a[i], recs_b[j], ra[recs_a[i]])
                 for i, j in zip(ia, ib)]
        if not pairs:
            raise RuntimeError(
                "[compare] surfaces: no time in common between {} and {} - "
                "set the same time window in both configs.".format(*names))
        if len(pairs) < max(len(recs_a), len(recs_b)):
            warning("[compare] surfaces: {} of {} records in {} and {} in "
                    "{} are at the same time - only those are compared.",
                    len(pairs), len(recs_a), names[0], len(recs_b),
                    names[1])

    # Geometry once, from the first compared record of each file.
    ga = pyogrio.read_dataframe(sc_path, layer=la,
                                where="rec = {}".format(pairs[0][0]))
    gb = pyogrio.read_dataframe(bs_path, layer=lb,
                                where="rec = {}".format(pairs[0][1]))
    ga = ga.sort_values("elem_id").reset_index(drop=True)
    gb = gb.sort_values("elem_id").reset_index(drop=True)
    if ga.crs is not None and gb.crs is not None and not ga.crs.equals(
            gb.crs):
        raise RuntimeError("[compare] {} and {} are in different CRS - set "
                           "the same project.output_crs in both configs."
                           .format(*names))
    variables = [c for c in ga.columns
                 if c not in _ELEMENT_FIELDS and c != ga.geometry.name
                 and c in gb.columns
                 and np.issubdtype(ga[c].dtype, np.number)]
    if not variables:
        raise RuntimeError("[compare] {} and {} share no surface variable."
                           .format(*names))
    only = sorted((set(ga.columns) ^ set(gb.columns))
                  - set(_ELEMENT_FIELDS) - {ga.geometry.name,
                                            gb.geometry.name})
    if only:
        info("[compare] surfaces: in one run only, not compared: {}",
             ", ".join(only))

    keys_b = {}
    dup = 0
    for pos, k in enumerate(_element_keys(gb)):
        if k in keys_b:
            dup += 1
            continue
        keys_b[k] = pos
    if dup:
        warning("[compare] surfaces: {} baseline elements share a place "
                "and orientation with another - the first is used.", dup)
    match = np.array([keys_b.get(k, -1) for k in _element_keys(ga)])
    matched = match >= 0
    n_new = int((~matched).sum())
    n_gone = len(gb) - len(set(match[matched].tolist()))
    info("[compare] surfaces: {} of {} elements matched to the baseline{}{}",
         int(matched.sum()), len(ga),
         "; {} only in this run (NULL differences, matched = 0)"
         .format(n_new) if n_new else "",
         "; {} baseline elements have no counterpart here".format(n_gone)
         if n_gone else "")

    ids_a = ga["elem_id"].to_numpy()
    ids_b = gb["elem_id"].to_numpy()
    base = ga[[c for c in _ELEMENT_FIELDS if c in ga.columns
               and c not in ("rec", "time")]].copy()
    base["matched"] = matched.astype("i4")
    geoms = ga.geometry

    def values(path, layer, rec, ids, cols):
        df = pyogrio.read_dataframe(path, layer=layer,
                                    columns=["elem_id"] + cols,
                                    where="rec = {}".format(rec),
                                    read_geometry=False)
        df = df.set_index("elem_id").reindex(ids)
        return {c: df[c].to_numpy(dtype="f8") for c in cols}

    frames_lo = {v: np.inf for v in variables}
    frames_hi = {v: -np.inf for v in variables}

    def frames():
        for q, (rec_a, rec_b, sec) in enumerate(pairs):
            va = values(sc_path, la, rec_a, ids_a, variables)
            vb = values(bs_path, lb, rec_b, ids_b, variables)
            rec = base.copy()
            rec["time"] = (datetime.datetime.fromtimestamp(
                sec, datetime.timezone.utc) if sec is not None else None)
            for v in variables:
                d = np.full(len(ga), np.nan)
                d[matched] = va[v][matched] - vb[v][match[matched]]
                rec[PREFIX + v] = d
                ok = np.isfinite(d)
                if ok.any():
                    frames_lo[v] = min(frames_lo[v], float(d[ok].min()))
                    frames_hi[v] = max(frames_hi[v], float(d[ok].max()))
            yield q, gpd.GeoDataFrame(rec, geometry=geoms.values,
                                      crs=ga.crs)

    layer = "surfaces"
    if gpkg_out is not None:
        # Written in place, as the surfaces stage does: GDAL picks the
        # GeoPackage driver by the .gpkg ending. A failure removes it, so
        # no half-written file is kept by the next run.
        try:
            for q, frame in frames():
                frame.to_file(gpkg_out, layer=layer, driver="GPKG",
                              mode="w" if q == 0 else "a")
            write_gpkg_descriptions(gpkg_out, layer)
            if cfg["qgis_styles"]:
                from .qgis_style import (embed_gpkg_style, vector_qml,
                                         write_sidecar)
                v0 = variables[0]
                a = (max(abs(frames_lo[v0]), abs(frames_hi[v0]))
                     if np.isfinite(frames_lo[v0]) else None)
                qml = vector_qml("time", _median_gap([p[2] for p in pairs]),
                                 geom="polygon", attr=PREFIX + v0,
                                 vmin=-a if a else None,
                                 vmax=a if a else None,
                                 clamp_absolute=bool(cfg["qgis_styles_3d"]),
                                 diverging=True)
                write_sidecar(gpkg_out, qml)
                embed_gpkg_style(gpkg_out, layer, qml)
        except BaseException:
            if gpkg_out.exists():
                gpkg_out.unlink()
            raise
        info("[compare] wrote {}: {} elements x {} records", cfg.disp(
            gpkg_out), len(ga), len(pairs))
    if fgdb_out is not None:
        with cfg.atomic_output(fgdb_out, "compare") as tmp:
            for q, frame in frames():
                frame[frame.geometry.name] = gpd.GeoSeries(
                    [GeometryCollection([g]) for g in frame.geometry],
                    index=frame.index, crs=frame.crs)
                write_with_aliases(frame, tmp, "OpenFileGDB", layer,
                                   append=(q > 0),
                                   geometry_type="MultiPolygon Z",
                                   layer_options={"CREATE_MULTIPATCH":
                                                  "YES"})
        info("[compare] wrote {}: {} elements x {} records",
             cfg.disp(fgdb_out), len(ga), len(pairs))
    for v in variables:
        if np.isfinite(frames_lo[v]):
            info("[compare] surfaces {}{}: {:+.3g} .. {:+.3g}", PREFIX, v,
                 frames_lo[v], frames_hi[v])
    debug("[compare] surfaces done in {}", sw)


def _median_gap(secs, default=3600.0):
    s = sorted(x for x in secs if x is not None)
    if len(s) < 2:
        return default
    gaps = sorted(b - a for a, b in zip(s, s[1:]))
    return float(gaps[len(gaps) // 2]) or default


# ------------------------------
# 5. SUMMARY
# ------------------------------
_KEY = ("time (UTC)", "quantity", "where", "height above ground (m)")
_DELTA_STATS = ("mean", "p05", "p50", "p95", "min", "max")


def _num(v):
    return float(v) if isinstance(v, float) else None


def _summary_rows(path):
    rows, _d = read_rows(path)
    head = [str(h) for h in rows[0]]
    for k in _KEY + ("unit", "n", "mean"):
        if k not in head:
            raise RuntimeError("[compare] {} is not a palm2gis summary CSV "
                               "(no '{}' column).".format(path, k))
    return head, [dict(zip(head, r)) for r in rows[1:]]


def _key(r):
    h = r["height above ground (m)"]
    return (str(r["time (UTC)"]), str(r["quantity"]), str(r["where"]),
            "{:g}".format(h) if isinstance(h, float) else str(h))


def _diff_summary(cfg, sc_path, bs_path, csv_out, png_out, names_run):
    head_a, rows_a = _summary_rows(sc_path)
    _hb, rows_b = _summary_rows(bs_path)
    by_b = {_key(r): r for r in rows_b}
    tz_col = next((h for h in head_a if h.startswith("time (")
                   and h != "time (UTC)"), None)
    out, skipped, n_diff = [], 0, set()
    for r in rows_a:
        b = by_b.get(_key(r))
        if b is None:
            skipped += 1
            continue
        if str(r["unit"]) != str(b["unit"]):
            raise RuntimeError(
                "[compare] summary: {} is in {} in this run and in {} in the "
                "baseline - set the same advanced.units in both configs."
                .format(r["quantity"], r["unit"], b["unit"]))
        d = {}
        for s in _DELTA_STATS:
            x, y = _num(r.get(s)), _num(b.get(s))
            v = None if x is None or y is None else x - y
            if v is not None and str(r["quantity"]).startswith(
                    "wind direction"):
                v = (v + 180.0) % 360.0 - 180.0
            d[s] = v
        if _num(r.get("n")) != _num(b.get("n")):
            n_diff.add((str(r["quantity"]), str(r["where"])))
        out.append((r, b, d))
    if not out:
        raise RuntimeError("[compare] summary: no row of {} has a "
                           "counterpart in {} - are they from the same "
                           "period?".format(cfg.disp(sc_path),
                                            cfg.disp(bs_path)))
    if skipped:
        warning("[compare] summary: {} rows of this run have no counterpart "
                "in the baseline (another time, height or quantity) - left "
                "out.", skipped)
    if n_diff:
        info("[compare] summary: {} quantities are averaged over a different "
             "area in the two runs (the buildings differ; see the n "
             "columns). The voxel and surface differences are cell by "
             "cell.", len(n_diff))
        debug("[compare] summary: different area for {}", "; ".join(
            sorted("{} ({})".format(*k) for k in n_diff)))

    if csv_out is not None:
        head = ["time (UTC)"] + ([tz_col] if tz_col else []) + [
            "quantity", "where", "height above ground (m)", "unit",
            "scenario mean", "baseline mean"] + [
            "change in {}".format(s) for s in _DELTA_STATS] + [
            "n scenario", "n baseline"]
        with cfg.atomic_output(csv_out, "compare") as tmp, \
                CsvOut(tmp, cfg["csv_format"]) as w:
            w.row(head)
            for r, b, d in out:
                w.row([r["time (UTC)"]] + ([r[tz_col]] if tz_col else [])
                      + [r["quantity"], r["where"],
                         r["height above ground (m)"], r["unit"],
                         _num(r.get("mean")), _num(b.get("mean"))]
                      + [d[s] for s in _DELTA_STATS]
                      + [_int(r.get("n")), _int(b.get("n"))])
        info("[compare] wrote {} ({} rows)", cfg.disp(csv_out), len(out))
    if png_out is not None:
        import importlib.util
        if importlib.util.find_spec("matplotlib") is None:
            warning("[compare] matplotlib is not installed - {} not "
                    "written (pip install matplotlib).", png_out.name)
            return
        with cfg.atomic_output(png_out, "compare") as tmp:
            _summary_png(out, tmp, names_run)
        info("[compare] wrote {}", cfg.disp(png_out))


def _int(v):
    return int(v) if isinstance(v, float) else None


def _panel(r):
    """(panel title, series label) of a summary row."""
    q, where = str(r["quantity"]), str(r["where"])
    h = r["height above ground (m)"]
    hs = "{:g} m".format(h) if isinstance(h, float) else str(h)
    if str(r["unit"]) == "% of area":
        return "UTCI heat stress class (change in % of outdoor area)", q
    if q == "surface temperature":
        return "Surface temperature", where
    if q == "wind speed":
        return "Wind speed above the ground", hs
    if q.startswith("wind direction"):
        return "Mean wind direction (change, clockwise +)", hs
    if str(h) == "PALM bio level":
        return "Thermal comfort indices", q
    return "{} at {}".format(q[:1].upper() + q[1:], hs), q


def _summary_png(out, path, names_run):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt

    series, totals, units = {}, [], {}
    for r, _b, d in out:
        if d["mean"] is None:
            continue
        title, label = _panel(r)
        units[title] = str(r["unit"])
        if r["time (UTC)"] == "all records":
            head = title.split(" (")[0]
            if label.lower() not in head.lower():
                head = "{} - {}".format(head, label)
            totals.append("{}: {:+.3g} {}".format(head, d["mean"],
                                                  r["unit"]))
            continue
        try:
            t = datetime.datetime.strptime(str(r["time (UTC)"]),
                                           "%Y-%m-%d %H:%M:%S")
        except ValueError:
            t = None
        series.setdefault(title, {}).setdefault(label, []).append(
            (t, d["mean"]))
    panels = list(series)
    n = len(panels) + 1
    ncol = 2
    nrow = (n + ncol - 1) // ncol
    fig, axes = plt.subplots(nrow, ncol, figsize=(13, 3.4 * nrow + 0.8),
                             squeeze=False)
    fig.suptitle("Change in domain averages: {} minus {}".format(
        *names_run), fontsize=12)
    flat = axes.ravel()
    flat[0].axis("off")
    flat[0].set_title("Whole window: change in the mean", loc="left",
                      fontsize=10)
    flat[0].text(0.0, 1.0, "\n".join(totals) or "no data", va="top",
                 ha="left", family="monospace", fontsize=8,
                 transform=flat[0].transAxes)
    for ax, title in zip(flat[1:], panels):
        for label, pts in series[title].items():
            xs = [p[0] for p in pts]
            if any(x is None for x in xs):
                xs = list(range(len(pts)))
            ax.plot(xs, [p[1] for p in pts], marker="o" if len(pts) < 30
                    else None, ms=3, lw=1.4, label=label)
        ax.axhline(0.0, color="0.3", lw=0.8)
        ax.set_title(title, loc="left", fontsize=10)
        ax.set_ylabel("change ({})".format(units[title]))
        ax.grid(alpha=0.3)
        if len(series[title]) > 1:
            ax.legend(fontsize=7, ncol=2 if len(series[title]) > 4 else 1)
        if all(isinstance(x, datetime.datetime)
               for pts in series[title].values() for x, _ in pts):
            ax.xaxis.set_major_formatter(mdates.DateFormatter(
                "%d.%m.\n%H:%M"))
            ax.set_xlabel("time (UTC)", fontsize=8)
    for ax in flat[n:]:
        ax.axis("off")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(path, dpi=110, format="png")
    plt.close(fig)


# ------------------------------
# 6. STAGE ENTRY
# ------------------------------
def stage_compare(cfg, grid):
    cp = cfg["compare"]
    base = load_baseline(cfg)
    names_run = (str(cfg["project"]["name"]), str(base["project"]["name"]))
    if names_run[0] == names_run[1]:
        names_run = ("scenario", "baseline")
    if bool(cfg["celsius"]) != bool(base["celsius"]):
        raise RuntimeError("[compare] this run writes temperatures in {}, "
                           "the baseline in {} - set the same "
                           "advanced.units.temperature in both configs."
                           .format("degC" if cfg["celsius"] else "K",
                                   "degC" if base["celsius"] else "K"))
    mine, theirs = product_paths(cfg), product_paths(base)
    info("[compare] {} minus {} (baseline config {})", names_run[0],
         names_run[1], cfg.disp(base._path))

    def sources(prod):
        """(scenario path, baseline path) of a product, checked."""
        if prod not in theirs:
            raise RuntimeError(
                "[compare] the baseline config does not make the {} output "
                "this comparison needs ({}).".format(prod, _NEEDS[prod]))
        a, b = mine[prod], theirs[prod]
        if a.resolve() == b.resolve():
            raise RuntimeError("[compare] this run and the baseline write "
                               "the same file {} - give them different "
                               "output directories.".format(a))
        for p, who in ((a, "this run"), (b, "the baseline")):
            if not p.exists():
                raise RuntimeError(
                    "[compare] {} of {} not found: {}. Run {} first{}."
                    .format(prod, who, p,
                            "this config's {} stage".format(prod)
                            if who == "this run" else
                            "palm2gis on the baseline config ({})".format(
                                base._path),
                            "" if who == "this run" else
                            " with the same region and time window"))
        return a, b

    for key, kind in (("voxel_to", "voxel"), ("wind_to", "wind"),
                      ("bio_to", "bio")):
        if not cp.get(key):
            continue
        out = cfg.out_path(cp[key])
        a, b = sources(kind)
        if _prepare(cfg, out, (a, b)):
            _diff_netcdf(cfg, kind, a, b, out, names_run)

    if cp.get("surfaces_gpkg_to") or cp.get("surfaces_fgdb_to"):
        a, b = sources("surfaces")
        gp = (cfg.out_path(cp["surfaces_gpkg_to"])
              if cp.get("surfaces_gpkg_to") else None)
        fg = (cfg.out_path(cp["surfaces_fgdb_to"])
              if cp.get("surfaces_fgdb_to") else None)
        gp = gp if gp is not None and _prepare(cfg, gp, (a, b)) else None
        fg = fg if fg is not None and _prepare(cfg, fg, (a, b)) else None
        if gp is not None or fg is not None:
            _diff_surfaces(cfg, a, b, gp, fg, names_run)

    if cp.get("summary_to"):
        a, b = sources("summary")
        csv = cfg.out_path(cp["summary_to"])
        png = csv.with_suffix(".png")
        csv = csv if _prepare(cfg, csv, (a, b)) else None
        png = png if _prepare(cfg, png, (a, b)) else None
        if csv is not None or png is not None:
            _diff_summary(cfg, a, b, csv, png, names_run)
