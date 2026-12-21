"""PALM's biometeorological indices as a 2D map: a time-enabled netCDF
raster for ArcGIS Pro (multidimensional raster layer) and QGIS.

PALM's 2D xy output (`input.data_2d`) holds the thermal comfort indices
on one level just above the local surface:

  bio_utci*  UTCI, universal thermal climate index
  bio_pet*   PET, physiological equivalent temperature
  bio_perct* perceived temperature
  bio_mrt*   mean radiant temperature

Each found index is written as `utci`, `pet`, `perct`, `mrt` on
(time, y, x), in degrees C - the scale the indices are defined on, so
advanced.units does not apply - in absolute coordinates of the output
CRS. PALM computes them above the local SURFACE, which on a building is
its roof; columns with a building are NoData, as in the summary, so the
map shows where people walk. The UTCI heat-stress class (the UTCI
assessment scale) is added as `utci_class`: -5 (extreme cold stress)
.. -1 (slight cold stress), 0 (no thermal stress), 1 (moderate heat
stress) .. 4 (extreme heat stress).

This is also what compare.bio differences between two runs.
"""

import re

import numpy as np
from netCDF4 import Dataset

from ..descriptions import long_name
from ..log import debug, info, stopwatch, warning
from .georef import check_product, select_times
from .histogram import distribution, percentiles
from .thermo import (TemperatureUnitError, convert_temperature,
                     temperature_scale)
from .voxel import write_crs_var

FILL = -9999.0

# PALM's names (the '*' marks its own vertical position; joined or
# renamed files may drop it, an averaged file may carry '_av').
BIO_RE = re.compile(r"^bio_(utci|pet|perct|mrt)\*?(_xy)?(_av)?$", re.I)
INDICES = ("utci", "pet", "perct", "mrt")

# UTCI assessment scale (Blazejczyk et al. 2013), degC: the upper edge of
# each class, coded -5 .. 4 (extreme cold .. extreme heat stress).
UTCI_EDGES = (-40.0, -27.0, -13.0, 0.0, 9.0, 26.0, 32.0, 38.0, 46.0)
UTCI_CODES = np.arange(-5, 5)          # 10 classes; 0 = 9 .. 26 degC


def utci_class(utci):
    """UTCI [degC] -> heat-stress class code (NaN stays NaN)."""
    out = UTCI_CODES[np.searchsorted(UTCI_EDGES, utci, side="right")
                     ].astype("f8")
    out[~np.isfinite(utci)] = np.nan
    return out


def bio_variables(nc, wanted=None):
    """[(output name, PALM variable)] of the indices in *nc*, in the order
    of INDICES; *wanted* (names from INDICES) narrows it."""
    found = {}
    for v in nc.variables:
        m = BIO_RE.match(v)
        if m:
            found.setdefault(m.group(1).lower(), v)
    return [(k, found[k]) for k in INDICES
            if k in found and (not wanted or k in wanted)]


def stage_bio(cfg, grid):
    bo = cfg["bio"]
    src = bo["file_from"]
    path = cfg.out_path(bo["file_to"])
    if not cfg.prepare_output(path, "bio"):
        return
    sw = stopwatch()
    from .summary import building_mask
    outdoor = ~building_mask(grid)

    with Dataset(cfg.resolve(src), "r") as nc:
        check_product(nc, "bio", src)
        wanted = [str(w).lower() for w in (bo.get("indices") or [])]
        names = bio_variables(nc, wanted)
        missing = [w for w in wanted if w not in dict(names)]
        if missing:
            warning("[bio] {} not in {} - left out.", ", ".join(missing),
                    src)
        if not names:
            raise RuntimeError(
                "[bio] {} holds no biometeorological index (bio_utci*, "
                "bio_pet*, bio_perct*, bio_mrt*). Point bio.file_from at "
                "PALM's 2D xy output with the bio quantities in "
                "data_output.".format(src))
        for _k, var in names:
            shp = nc.variables[var].shape
            if len(shp) < 3 or shp[-2:] != (grid.ny, grid.nx):
                raise RuntimeError(
                    "[bio] {}: shape {} does not match the domain ({} x "
                    "{}) - is bio.file_from the 2D output of the same "
                    "domain as the static driver?".format(var, shp,
                                                          grid.ny, grid.nx))
        its, times = select_times(cfg, nc, "bio", grid, src)
        overrides = dict(cfg["temperature_units"] or {})
        scales = {}
        for k, var in names:
            try:
                scales[k] = temperature_scale(
                    getattr(nc.variables[var], "units", None), var,
                    overrides)
            except TemperatureUnitError:
                scales[k] = "C"
                debug("[bio] {}: units {!r} unread - taken as degC.", var,
                      getattr(nc.variables[var], "units", None))
        out_names = [k for k, _v in names]
        if "utci" in out_names:
            out_names.append("utci_class")
        info("[bio] {} on {} outdoor columns, {} record(s).",
             ", ".join(f"{k} ({v})" for k, v in names), int(outdoor.sum()),
             len(its))

        og = grid.reproj.grid()
        yd, xd = og.dims
        mask_out = og.mask(~outdoor)
        ranges = {}
        with cfg.atomic_output(path, "bio") as tmp, \
                Dataset(tmp, "w", format="NETCDF4") as fo:
            fo.Conventions = "CF-1.8"
            fo.title = "PALM biometeorological indices (2D)"
            fo.source = str(cfg.resolve(src))
            fo.comment = ("At PALM's biometeorology level just above the "
                          "local surface. Columns with a building (where "
                          "that level is on the roof) are NoData.")
            fo.createDimension("time", len(its))
            og.write_axes(fo)
            tv = fo.createVariable("time", "f8", ("time",))
            t_sel = np.asarray(times, dtype="f8")[its]
            if np.all(np.isfinite(t_sel)):
                tv[:] = np.round(t_sel)
                tv.standard_name = "time"
                tv.units = "seconds since {}".format(
                    grid.origin_time.strftime("%Y-%m-%d %H:%M:%S"))
                tv.calendar = "standard"
            else:
                warning("[bio] no usable time values - the time axis "
                        "carries record indices.")
                tv[:] = np.arange(len(its), dtype="f8")
                tv.units = "1"
                tv.long_name = "record index"
            tv.axis = "T"
            gm = write_crs_var(fo, grid.reproj.crs,
                               cfg["crs"]["netcdf_attributes"])
            for k in out_names:
                ov = fo.createVariable(k, "f4", ("time", yd, xd),
                                       fill_value=FILL, zlib=True,
                                       complevel=4)
                ov.grid_mapping = gm
                ov.long_name = long_name(k)
                if k == "utci_class":
                    ov.units = "1"
                    ov.flag_values = UTCI_CODES.astype("i4")
                    ov.flag_meanings = (
                        "extreme_cold_stress very_strong_cold_stress "
                        "strong_cold_stress moderate_cold_stress "
                        "slight_cold_stress no_thermal_stress "
                        "moderate_heat_stress strong_heat_stress "
                        "very_strong_heat_stress extreme_heat_stress")
                    ov.comment = ("UTCI assessment scale: below -40, -40 .. "
                                  "-27, -27 .. -13, -13 .. 0, 0 .. 9, 9 .. "
                                  "26, 26 .. 32, 32 .. 38, 38 .. 46, above "
                                  "46 degC")
                else:
                    ov.units = "degC"
                    ov.palm2gis_source = dict(names)[k]

            for q, it in enumerate(its):
                utci = None
                for k, var in names:
                    a = nc.variables[var][it]
                    while a.ndim > 2:           # the one vertical position
                        a = a[0]
                    a = np.ma.filled(a[grid.ny0:grid.nymax,
                                       grid.nx0:grid.nxmax].astype("f8"),
                                     np.nan)
                    a = convert_temperature(a, scales[k], "C")
                    # PALM's own NoData (-999 / -9999) and the roofs
                    ok = outdoor & np.isfinite(a) & (np.abs(a) < 900.0)
                    a = np.where(ok, a, FILL)
                    val = np.array(og.take(a, FILL, valid=ok), dtype="f8",
                                   copy=True)
                    val[mask_out | ~np.isfinite(val)] = FILL
                    _put(fo, ranges, k, q, val)
                    if k == "utci":
                        utci = np.where(val == FILL, np.nan, val)
                if utci is not None:
                    cls = utci_class(utci)
                    _put(fo, ranges, "utci_class", q,
                         np.where(np.isfinite(cls), cls, FILL))
                debug("[bio] record {}/{} written", q + 1, len(its))

            for k in out_names:
                if k not in ranges:
                    continue
                ov = fo.variables[k]
                lo, hi = ranges[k]
                ov.actual_range = np.array([lo, hi], dtype="f4")
                if k == "utci_class":
                    continue
                edges, counts = distribution(ov, len(its), lo, hi, FILL)
                pct = percentiles(edges, counts, (2, 98))
                ov.palm2gis_display_range = np.array([pct[2], pct[98]],
                                                     dtype="f4")
                info("[bio] {}: {:.1f} .. {:.1f} degC, suggested Min/Max "
                     "{:.1f} .. {:.1f}", k, lo, hi, pct[2], pct[98])
    info("[bio] wrote {}: {} x {} records in {}", cfg.disp(path),
         ", ".join(out_names), len(its), sw)


def _put(fo, ranges, name, q, val):
    fo.variables[name][q, ...] = val.astype("f4")
    good = val[np.isfinite(val) & (val != FILL)]
    if good.size:
        lo, hi = float(good.min()), float(good.max())
        old = ranges.get(name)
        ranges[name] = ((lo, hi) if old is None
                        else (min(old[0], lo), max(old[1], hi)))
