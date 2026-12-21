# palm2gis

**PALM outputs → ArcGIS Pro / QGIS layers** — companion to `palm_preproc` and `palm_postproc`.

From a PALM run's static driver and NetCDF outputs, `palm2gis` produces georeferenced GIS layers: a CF-compliant NetCDF that ArcGIS Pro opens directly as a 3D Voxel Layer (destaggered velocities and scalars, terrain as NoData), surface temperatures on every ground, roof and wall element as time-enabled 3D polygons, gridded wind at absolute heights for ArcGIS Pro's flow renderer, and the plant canopy's leaf area density as a voxel NetCDF. Every layer is written in absolute projected coordinates taken from the static driver's `origin_x`/`origin_y`, so it lands in the right place on the map with no manual shifting. It began as an adaptation of `paraview_vis`, a PALM visualisation script by [Martin Bureš](https://www.cs.cas.cz/staff/buresm/en) (Institute of Computer Science, Czech Academy of Sciences), and keeps its configuration concepts (domain, subdomain cut, timestep window) while targeting GIS software rather than ParaView. See [Origins and attribution](#origins-and-attribution).

> **Status.** Two recent parts are not yet checked in ArcGIS on real data: the wind netCDF's NoData handling in the flow renderer (0.28.1) and publishing `surfaces.all_elements_multipatch` as a web scene layer (0.32). Please report problems at [GitHub Issues](https://github.com/davidstern2001/palm2gis/issues), with the version from the first line of `palm2gis.log`.

---

## Table of contents

- [How it works (the seven stages)](#how-it-works-the-seven-stages)
- [Installing and running](#installing-and-running)
- [Files you get back, and how to load them](#files-you-get-back-and-how-to-load-them)
- [Configuration](#configuration)
- [Stage details](#stage-details)
  - [voxel — the 3D volume in ArcGIS Pro](#voxel--the-3d-volume-in-arcgis-pro)
  - [surfaces — roofs, ground, and walls](#surfaces--roofs-ground-and-walls)
  - [wind — gridded at absolute heights](#wind--gridded-at-absolute-heights)
  - [bio — thermal comfort as a map](#bio--thermal-comfort-as-a-map)
  - [summary — the scenario at a glance](#summary--the-scenario-at-a-glance)
  - [compare — what the change did](#compare--what-the-change-did)
- [Command-line reference](#command-line-reference)
- [Things worth knowing](#things-worth-knowing)
- [Origins and attribution](#origins-and-attribution)
- [Authors](#authors)

---

## How it works (the seven stages)

Every run first reads the **static driver** (and optionally the `_p3d` namelist for `nz`/`dz`): it provides the grid geometry, the terrain + building elevation, the domain origin and `origin_time`, and converts the metre-based `region` section into grid index ranges shared by all stages. Then the enabled stages run in order:

| # | Stage | What it produces |
|---|-------|------------------|
| 1 | `voxel` | CF-compliant NetCDF for the ArcGIS Pro Voxel Layer — destaggered `u`/`v`/`w` plus chosen scalars on `(time, z, y, x)`, terrain and building cells as NoData |
| 2 | `surfaces` | Every ground, roof and wall element as a time-enabled 3D quad, every face's normal pointing out of the building: GeoPackage (PolygonZ, mainly QGIS) and File Geodatabase (MultiPatch, local ArcGIS Pro); MultiPatch shapefile (web ArcGIS) |
| 3 | `wind` | Gridded netCDF at absolute heights with `u`, `v`, `w`, `speed`, `dir_met` per timestep, for ArcGIS's flow / vector-field renderers — one file with every height on its z axis (or one file per height); optionally 3D wind arrows in a GeoPackage at the same heights |
| 4 | `canopy` | Plant canopy from the static driver: the LAD volume lifted onto absolute heights, as a voxel NetCDF |
| 5 | `bio` | PALM's thermal comfort indices (UTCI, PET, perceived temperature, MRT) from the 2D output as a time-enabled 2D netCDF raster in °C, roofs NoData, with the UTCI heat-stress class |
| 6 | `summary` | The scenario at a glance: domain averages per record — air temperature, humidity and wind above the ground outside buildings, thermal comfort indices, surface temperature of ground, roofs and walls — as a CSV table and a PNG dashboard |
| 7 | `compare` | This run minus a baseline run (trees planted, a green roof, a new building): `delta_<variable>` on the voxel grid, at the wind heights, on the thermal comfort map, on every surface element, and the change in every domain average of the summary |

Each stage is enabled/disabled in its own config section; the order (and the default for `--stages`) is the `stages:` list.

---

## Installing and running

```bash
# 1. Dependencies
pip install -r requirements.txt
#    Tested with Python 3.13, numpy 2.5, netCDF4 1.7, geopandas 1.2,
#    shapely 2.2, pyproj 3.8, pyogrio 0.13, GDAL 3.12, PROJ 9.8. Install
#    GDAL, rasterio and pyproj from ONE source (all conda-forge or all
#    pip) - see the PROJ note below. The File Geodatabase surface output
#    (MultiPatch) needs GDAL >= 3.11; the rest runs on older GDAL.

# 2. Check that the environment works. This builds a small synthetic dataset
#    in a temporary directory, runs the whole pipeline over it and verifies
#    the outputs — no real data needed, a few seconds.
python test.py

# 3. Make a config from the annotated template, then edit it
#    NOTE: config/ holds your project configs; git ignores everything
#    there except example_minimal.yaml, so they stay on your machine. If
#    you ever re-extract this package over an existing checkout, extract
#    to a scratch directory and copy files across.
cp template.yaml config/my_project.yaml
#    → set at least project.root, the input files, and a `file:` for
#      each output you want

# 4. Run
python run_palm2gis.py -c config/my_project.yaml
```

If `test.py` fails, the message says whether a dependency is missing or a stage broke — fix that before pointing the pipeline at real data.

**A note on PROJ.** If GDAL and its `proj.db` come from different installations — the usual result of mixing conda and pip packages in one environment — GDAL cannot encode a CRS, and rasters get written with no georeferencing while everything else looks fine. It announces itself as:

```
PROJ: internal_proj_create_from_database: .../proj.db contains
DATABASE.LAYOUT.VERSION.MINOR = 4 whereas a number >= 6 is expected.
```

palm2gis detects this at startup and repoints GDAL at a matching database (rasterio's bundled copy, or pyproj's) for the duration of the run, so the outputs are correct anyway. It is a workaround and says so. The real fix is to install `gdal`, `rasterio` and `pyproj` from a **single** source — all conda-forge, or all pip — and to clear any stale `PROJ_DATA` / `PROJ_LIB` variable:

```bash
conda list | grep -E "gdal|rasterio|pyproj|proj"   # look for mixed channels ("pypi")
conda install -c conda-forge --force-reinstall rasterio pyproj libgdal proj
echo $PROJ_DATA $PROJ_LIB                          # should be empty or match
```

Useful variations:

```bash
# Validate the config and print the plan without writing anything
python run_palm2gis.py -c config/my_project.yaml --dry-run

# Re-run only certain stages (e.g. after adding a wind height)
python run_palm2gis.py -c config/my_project.yaml --stages wind

# Per-timestep progress lines
python run_palm2gis.py -c config/my_project.yaml -v
```

`python -m palm2gis -c ...` works as an alternative to `run_palm2gis.py`.

---

## Files you get back, and how to load them

Everything is written under `project.output_dir`, with the filename given in each output block. A relative `output_dir` is under `project.root`; an absolute one can be anywhere, and `~` (your home directory) and `{name}` (the project name) are filled in, e.g. `output_dir: '~/gis/{name}'`. The folder is created if missing.

| File | Stage | Loading it |
|------|-------|-----------|
| `voxel.netcdf` | voxel | ArcGIS Pro: **Local Scene → Add Data → Multidimensional Voxel Layer**. Pick a variable, get a true 3D volume with isosurfaces and section slicing — the GIS counterpart of ParaView volume rendering |
| `surfaces.all_elements_gpkg` (`.gpkg`) | surfaces | **Mainly for QGIS.** Every surface element — ground, roofs and all four wall orientations — as PolygonZ, one row per element per timestep, with `orient`, `z` and `z_agl` columns and the time setup embedded as a QGIS style. The largest output |
| `surfaces.all_elements_fgdb` (`.gdb`) | surfaces | **For local ArcGIS Pro.** File Geodatabase, feature classes `surfaces` and `walls`, the same elements as MultiPatch (ArcGIS's 3D geometry), one row per element per timestep. What ArcGIS opens natively, with real datetimes, full-length field names and NULLs — nothing is lost relative to the GeoPackage, and the time slider works on `time` |
| `surfaces.all_elements_multipatch` (`.shp`) | surfaces | **For web ArcGIS.** The same elements as ESRI MultiPatch — what a 3D object scene layer is published from (ArcGIS Pro: Share → Web Layer, or Create 3D Object Scene Layer Content). One feature per element instead of one per element per timestep; each variable and record is its own field. See below |
| `wind.netcdf` | wind | **One file, every height on its z axis** (m a.s.l.): every level of the voxel's range by default, or those in `wind.netcdf.heights`, `(time, z, y, x)` with `u`, `v`, `w`, `speed`, `dir_met`, for ArcGIS's **flow / vector-field** renderers. Pick the height with the layer's z slider in ArcGIS Pro, or its `multidimensionalDefinition` in the ArcGIS Maps SDK. `per_height: true` writes one file per height instead, in a folder named after the file. A height between two PALM levels is interpolated linearly; cells where either level is inside terrain or a building are NoData. See the recipe below |
| `summary.file` (`.csv` + `.png`) | summary | **A first look before the 3D layers.** The CSV opens in Excel (one row per record and quantity, plus "all records"); the PNG beside it is the dashboard. See below |
| `bio.netcdf` (`.nc`) | bio | **Thermal comfort map**: `utci`, `pet`, `perct`, `mrt` (whichever the 2D output holds) and `utci_class` on `(time, y, x)`. ArcGIS Pro: **Add Multidimensional Raster Layer**, pick a variable, step through time with the slider; QGIS opens it as a raster with one band per record |
| `compare.voxel`, `compare.wind`, `compare.bio` (`.nc`) | compare | **What the change did**, this run minus the baseline: `delta_<variable>` on the same grid as the voxel / wind file, opened the same way. Each carries a symmetric `palm2gis_display_range` (±a) for a diverging ramp centred on no change. See below |
| `compare.surfaces_gpkg` / `_fgdb` | compare | `delta_<variable>` on every ground, roof and wall element of this run, matched to the baseline's element at the same place, with `matched` = 0 where the baseline has none |
| `compare.summary` (`.csv` + `.png`) | compare | The change in each domain average per record: scenario mean, baseline mean, change in mean / percentiles / min / max, and both counts |
| `wind.gpkg` | wind | **3D wind arrows**, layer `wind`: LineStringZ from each grid column along (u, v, w) at the same absolute heights as `wind.netcdf`, with `time`, `z`, `u`, `v`, `w`, `speed_3d`. Readable in a 3D scene (QGIS 3D view, ArcGIS Pro local scene); the time slider steps through the records. See below |

Because the style is stored inside each GeoPackage, those files contain a second, non-spatial `layer_styles` table. QGIS hides it automatically, but when reading a GeoPackage in your own scripts, name the layer explicitly — `gpd.read_file(path, layer="surfaces")` — or GeoPandas/pyogrio warns about the ambiguity. Set `advanced.qgis.styles: false` if you would rather have single-layer files.

**Opening them in QGIS.** With `advanced.qgis.styles: true` (the default) every layer is written with a `.qml` style sidecar, and GeoPackages additionally carry the style in their own `layer_styles` table. QGIS applies these automatically when the layer is added, so the time setup is already done: the vector layers have their `time` field registered with a feature duration equal to the output interval. Add the layer, open the Temporal Controller, press play. Older QGIS versions ignore the temporal block and simply open the layer untimed.

**The ArcGIS flow renderer.** Add Data → **Add Multidimensional Raster Layer**, pick the `wind.netcdf` file, tick **two** variables, and set Output Configuration to either *Vector Field (U-V)* — tick `u` and `v` — or *Vector Field (Magnitude-Direction)* — tick `speed` and `dir_met`, then set Reference System to **Geographic** and Angle Representation to **From**, which is what `dir_met` means; with `u` and `v` the flow direction is **To**. Both pairings are written so neither needs a regenerated file. The height is a dimension of the layer like time: choose it in the layer's multidimensional settings in Pro, or in a web app by setting the imagery layer's `multidimensionalDefinition` to the wanted `z` (as in Esri's 3D flow sample). Verify the sign convention once against `dir_met` on a case with known flow: this is the classic place for a 180° flip.

**Horizontal CRS in the netCDF outputs.** The `crs` grid-mapping variable carries the CRS as WKT only (`crs_wkt`, `spatial_ref`, `esri_pe_string`, `EPSG_code`), plus a global `esri_pe_string`. ArcGIS Pro reads CF grid-mapping parameters *before* any WKT. CF has no name, EPSG code or datum, so with those parameters present ArcGIS shows a nameless "Custom" Transverse_Mercator on an assumed WGS 1984 instead of *WGS 1984 UTM zone 33N (32633)*. Without them it reads `crs_wkt` and recognises the WKID, and a non-WGS84 datum (S-JTSK) is honoured. GDAL/QGIS read `spatial_ref` either way. `advanced.netcdf.crs: cf` adds the CF parameters back for CF-only readers (xarray/cf-xarray), at the cost of the custom CRS in ArcGIS. Strict CF checkers flag the default `crs` variable for lacking `grid_mapping_name`.

**Vertical datum.** Every z in every product is **height above sea level**: PALM's z = 0 sits at `origin_z`, which is added on output exactly as `origin_x` / `origin_y` are added to the horizontal coordinates. If your static driver leaves `origin_z` at 0 — many do — the run warns and you can set `advanced.grid.origin_z` yourself. In an ArcGIS scene, set the layer's elevation to *absolute height from the feature's z-values*.

**Temperature units.** PALM writes `ta` and `ta_2m*` in **degrees Celsius** and `theta`, `tsurf*`, `t_surf*` (and palm2gis' `t_surface`) in **kelvin**. `advanced.units.temperature` selects the output scale for actual temperatures and is **`C` by default** (it was kelvin before 0.25.0, under the `celsius` flag, which still works). The input scale is read from each variable's `units`, so an already-Celsius variable is never shifted again. Potential temperature is exempt: `theta` and `theta_surface` are kelvin-defined, `advanced.units.potential_temperature` accepts only `K`, and a Celsius value is rejected rather than silently producing something that is not a potential temperature. An unrecognised unit string raises rather than being guessed — use `advanced.units.overrides` to state the scale explicitly.

**Output in another CRS (`project.output_crs`).** An ArcGIS scene in WGS 84 wants files that *are* in EPSG:4326, not files it can reproject on the fly. `project.output_crs: 'EPSG:4326'` (any CRS pyproj knows works) writes every product in that CRS, and the two kinds of product are handled differently:

- *Vector layers* (surfaces, in both formats) are transformed **exactly**: every vertex goes through pyproj, z stays metres above sea level.
- *Gridded netCDF* (voxel, wind, canopy) **cannot** be transformed exactly: PALM's grid is regular in UTM and not in lon/lat (at Prague UTM 33N is turned about 0.45° against the meridians, and a cell is not square in degrees). ArcGIS takes a voxel source only with 1-D coordinates and no auxiliary variables, so the data is **resampled** onto a regular `(lat, lon)` grid whose spacing is one native cell at the centre of the cut. The corners of the lon/lat box outside the (rotated) PALM domain are NoData. `advanced.netcdf.resampling` chooses how:
  - `conservative` (default): PALM is a finite-volume model, so each value is the *average* over its cell. Each output cell gets the average of the PALM cells it overlaps, weighted by the exact overlap area and taken over air cells only. Area means and totals are kept (the canopy's total leaf area to 10⁻⁸, the float32 storage precision), and a cell less than half air is NoData, so walls stay within half a cell of their true position. It is first-order: a smooth field is reproduced to ~10⁻⁴ of a cell at Prague's rotation. With `scipy` installed this takes about 2 s per variable and record on a 1000 × 1000 × 60 cut, roughly 4× nearest neighbour; without it, the numpy path is about 4× slower again.
  - `nearest`: each output cell copies the PALM cell under its centre. Values are exactly PALM's, positions good to half a cell.
- *Wind components* `u`, `v` are turned from PALM's grid axes to true east/north (the local meridian convergence, found per column), and `speed` and `dir_met` follow; `w`, `speed_3d` and scalars are unchanged.

The voxel file then carries `lon` / `lat` (`degrees_east` / `degrees_north`) and a `crs` variable with the EPSG:4326 WKT, which ArcGIS Pro reads as WKID 4326. The default, `null`, writes everything in `input.crs` exactly as before.

Without `output_crs`, `u`, `v` and `dir_met` refer to the UTM **grid** north, which at Prague is 0.45° from true north.

All layers share the CRS from `project.output_crs`, or `input.crs` (default `EPSG:32633`) when it is not set, and absolute coordinates, so they overlay each other — and any basemap — correctly. The `gis` module of `paraview_vis` (draping an orthophoto exported from QGIS) has no counterpart here for exactly that reason: in GIS the basemap is already underneath.

---

## Configuration

A config says what to read once (`input`), which part of the run to convert (`region`), and lists every output as its own block with a `file:` line. A filename produces that output; `null` or a missing block skips it, so nothing is written that the config does not name. Settings you leave out take their defaults, and an unknown or misspelt setting stops the run with a suggestion instead of being silently ignored. `template.yaml` lists every setting; `config/example_minimal.yaml` shows how short a real config can be, with the sections almost every project uses:

```yaml
project:
    name: my_project                      # {name} in the filenames below
    root: /storage/data/palm/my_project   # base for the input paths
    output_dir: ./gis                     # relative to root

input:
    static_driver: INPUT/my_project_static_N02
    p3d:           INPUT/my_project_p3d_N02
    data_3d:       OUTPUT/DATA_3D_NETCDF_N02       # voxel and wind
    surface_data:  OUTPUT/SURFACE_DATA_NETCDF_N02  # surfaces
    #data_2d:      OUTPUT/DATA_2D_XY_AV_NETCDF_N02 # summary: bio indices

region:
    x: [100, 300]                         # metres, local PALM coordinates
    y: [100, 300]                         # null = whole domain
    height_above_surface: 20              # above terrain and rooftops

time:                                     # UTC unless a zone is named
    from: '2023-08-24 13:00'              # or '2023-08-24 15:00 Europe/Prague'
    to:   '2023-08-24 16:00'              # both ends inclusive; null = all
    every: 30min                          # null = every record

voxel:                                    # ArcGIS Pro voxel layer
    variables: [u, v, w, theta, ta]
    netcdf:
        file: '{name}_voxel.nc'

surfaces:                                 # ground, roofs and walls
    variables: [theta_surface, t_surface]
    all_elements_gpkg:
        file: '{name}_surfaces.gpkg'      # QGIS
    all_elements_fgdb:
        file: '{name}_surfaces.gdb'       # ArcGIS Pro
    all_elements_multipatch:
        file: null                        # web ArcGIS; null = skipped

wind:
    netcdf:
        file: '{name}_wind.nc'            # every height on z
        #height_step: 5                   # or: every 5 m a.s.l.
    gpkg:
        file: null                        # 3D arrows; '{name}_wind.gpkg'

canopy:                                   # leaf area density (static driver)
    lad_netcdf:
        file: '{name}_lad_3d.nc'

summary:                                  # scenario at a glance: CSV + PNG
    file: '{name}_summary.csv'
    time_zone: Europe/Prague              # local time next to UTC
```

To compare two runs, add a `compare` block to the scenario's config and point it at the baseline's (see [compare](#compare--what-the-change-did)).

A stage runs when its section is present; `enabled: false` switches it off without deleting its settings. Rarely needed settings (`nz`/`dz` without a p3d, `origin_z`, `surface_pressure`, `qgis_styles`, record-index time selection, ...) sit in an `advanced` block.

**Configs in the earlier layout still load.** Up to 0.19.0 a config named the internal settings directly — `domain`, `bounds`, `crs`, and per stage `file_from` / `file_to` / `write_*` flags. Such a file runs unchanged; palm2gis recognises the newer layout by its `input`, `region` or `advanced` block, and mixing the two in one file is rejected with a pointer to where each key went. The rest of this README uses the new names.

**Existing outputs are never replaced by default.** A file that is already there is kept and its product skipped, so a rerun costs almost nothing and fills in only what is missing — delete a single output and rerun to regenerate just that one. To regenerate everything, set `project.overwrite: true` or pass `--overwrite`; the run then logs a warning and replaces each output. Use `--dry-run` to see, per file, whether it would be kept, written, or replaced.

**Select the timestep window in time, not in record indices.** PALM keeps separate output intervals for 3D and surface output — `dt_data_output_av` and `dt_dosurf_av` — so a single run routinely produces a 10-minute 3D file next to an hourly surface file. A record index is then meaningful for one file only: `advanced.records.skip: 18` starts 3 hours into the 3D file and 18 hours into the surface file, and the stages quietly convert two different periods. `time.from` / `time.to` state the window once and each stage resolves it against its own time axis. Accepted forms are an absolute time (`'2023-08-24 13:00'`), a clock time (`'13:00'`, first occurrence after `origin_time`), an offset (`'18h'`, `'90min'`) or seconds since `origin_time`. Times are **UTC**, the clock PALM's `origin_time` is kept in, unless they name a zone: `'2023-08-24 15:00 Europe/Prague'` is Prague time (CEST in summer, CET in winter), `'15:00 +02'` a fixed offset, `'13:00 UTC'` or `Z` UTC explicitly. Each is converted to UTC, and the log states every selected time in UTC. (On Windows, zone names such as `Europe/Prague` need the `tzdata` package, listed in `requirements.txt`; offsets work everywhere.) Both ends are inclusive, either may be left `null` for "from the first record" / "to the last", and the run reports what each stage picked:

```
[surfaces] 4 record(s), 17..20 of 24, selected (2023-08-24 13:00:00 UTC .. 2023-08-24 16:00:00 UTC).
[voxel]    19 record(s), 107..125 of 144, selected (2023-08-24 13:00:00 UTC .. 2023-08-24 16:00:00 UTC).
```

**Every n minutes.** `time.every: 30min` keeps only the records 30 minutes apart inside the window. The unit is required (`30min`, `1h`, `600s`): a bare `30` is refused, since it could mean seconds as easily as minutes. The spacing is counted from `time.from` (from `origin_time` when `from` is unset), not from each file's first record, so the 10-minute 3D file and the hourly surface file keep the same moments. Use a multiple of each file's own output interval: a finer spacing keeps every record, and one that is not a multiple keeps only the records that land on it, each with a warning. The run reports how many were kept:

```
[voxel] time.every = 30 min: 13 of 37 records kept.
```

Quote clock times. Unquoted, YAML 1.1 reads `13:00` as the sexagesimal number 780, which would arrive as an offset in seconds; the config is rejected with an explanation rather than converting the wrong hours.

`advanced.records.skip` and `advanced.records.count` still select by record index (`count` is a count, `end` the exclusive end index) and are clamped per file, but they are ignored while `time.from`/`time.to` are set. When they are used and two stages end up on windows that do not even overlap, the run warns and points at `time.from`/`time.to`.

---

## Stage details

### voxel — the 3D volume in ArcGIS Pro

The 3D output is destaggered onto scalar mass centres (`u` averaged over the two x-faces, `v` over the y-faces, `w` over the z-faces), cut by `region`, and written with everything a voxel layer needs: `(time, z, y, x)` dimension order, absolute `x`/`y` with CF standard names, a `crs` grid-mapping variable carrying ASCII WKT1 (`spatial_ref`, `crs_wkt`) and an Esri PE string, plus the Esri PE string as a global attribute (where the voxel layer reads it), and CF time (`seconds since <origin_time>`). Cells inside terrain or buildings carry the `_FillValue` and render as empty space. With `advanced.netcdf.voxel_drop_k0: true` (default) the z = 0 level is dropped, making the vertical spacing uniform (`dz/2, 3dz/2, …`), which voxel layers handle best. Each variable also carries CF `actual_range`, its minimum and maximum over **all** written records (the log prints them too): ArcGIS Pro computes a voxel layer's statistics from the loaded time step, so its default stretch fits one record and hides the change over time. That full range is set by a few extreme cells, though, so palm2gis also bins every value of every record and writes `<name>_voxel_ranges.csv` (min, p1 … p99, max and a **suggested Min/Max = p2 … p98** per variable), `<name>_voxel_histogram.csv` and, with `matplotlib` installed, `<name>_voxel_histogram.png` (one histogram per variable with p2/p98 marked). Type the suggested Min/Max into the voxel layer's symbology; each variable also carries it as `palm2gis_display_range`. The CSV files (these two and the MultiPatch `<name>_fields.csv`) open in columns in Excel with Czech or other European regional settings: `;` between fields, a decimal comma, UTF-8 with a byte-order mark. `advanced.csv_format: standard` writes `,` and a decimal point instead, for English Excel, pandas or R.

### Which PALM file goes where

palm2gis reads three different PALM files, each named once in `input`:

| setting | PALM file | used by | typical name |
| --- | --- | --- | --- |
| `input.static_driver` | static driver (model input) | all stages; `canopy` reads LAD from it | `*_static*` |
| `input.p3d` | `_p3d` namelist (model input) | grid, output intervals, `surface_pressure`, `pt_surface` | `*_p3d*` |
| `input.dynamic_driver` | dynamic driver (model input, optional) | root-domain `surface_pressure`; found automatically next to the p3d | `*_dynamic` |
| `input.data_3d` | 3D output | `voxel`, `wind`, `summary` | `DATA_3D_NETCDF*` |
| `input.surface_data` | surface output | `surfaces`, `summary` | `SURFACE_DATA_NETCDF*` |
| `input.data_2d` | 2D xy cross-section output (optional) | `summary` (biometeorology: `bio_utci*`, `bio_pet*`, `bio_perct*`, `bio_mrt*`) | `DATA_2D_XY_AV_NETCDF*` |

If the names were changed, the contents tell them apart: the 3D output is a gridded volume (dimensions `x`, `y`, `zu_3d`) holding `u`, `v`, `w`, `theta`; the surface output lists individual surface elements along a dimension `s` with `xs`/`ys`/`zs` and `azimuth`/`zenith`. Stages check this at start and stop immediately if they were handed the wrong product, naming both what they got and what they need, rather than failing partway through with a missing-variable error.

### surfaces — roofs, ground, and walls

The unstructured surface elements are classified by orientation, the same `zenith`/`azimuth` logic `paraview_vis` used to pick quad geometry, and reconstructed as the same quads the VTU writer produced, but as georeferenced 3D features. Elements with any other zenith than 0 or 90 (sloped roofs) are counted and reported in a warning rather than silently dropped.

**Face normals.** Every quad's corners run counter-clockwise seen from outside, so its normal (right-hand rule) points out of the building into the air: up for roofs and ground, down for `down` faces, towards the wall's azimuth for walls. That is the front face in Blender, OpenGL and CityGML, and it holds in all three formats. The `.gdb` is MultiPatch rather than PolygonZ, which needs **GDAL 3.11 or newer** (older GDAL cannot create a MultiPatch layer in a File Geodatabase; the run then stops at the start with the fix, see 0.41.1 in the changelog), for this reason: for a polygon layer GDAL rewrites each ring into Esri's clockwise-from-above order, which turns roofs upside down and gives a wall, which has no area seen from above, a direction decided by rounding noise in its reprojected corners. Before 0.37.0 north and west walls and `down` faces were wound inwards in every format, and the `.gdb` walls pointed in or out at random.

The element layers hold **every** face of the static driver's geometry in a single layer, horizontal faces as dx × dy quads at their own height and walls as dz-tall vertical quads, each carrying the configured variables. The `orient` column (`up`, `down`, `wall_N`, `wall_E`, `wall_S`, `wall_W`) drives symbology and filtering, and `z_agl` (face height minus that column's terrain) separates roofs from ground **without** needing `buildings_2d`, which some static drivers leave empty. In a 3D scene this is the layer that shows a whole city block's surface temperature — roofs and every wall facing — at once. It is also by far the largest output: rows = elements × timesteps, and the run warns above two million.

**Which format for what.**

| Output | For | Why |
| --- | --- | --- |
| `all_elements_gpkg` (`.gpkg`) | QGIS, mainly | Open format, temporal style embedded, every element |
| `all_elements_fgdb` (`.gdb`) | local ArcGIS Pro | ArcGIS's native container: datetimes for the time slider, full field names, NULLs, every element |
| `all_elements_multipatch` (`.shp`) | web ArcGIS (scene viewer, ArcGIS Maps SDK for JavaScript) | Multipatch is what a 3D object scene layer is built from, and a scene layer is tiled with levels of detail, so a browser can draw tens of thousands of faces |

**Every element for the web (`all_elements_multipatch`).** A browser cannot draw hundreds of thousands of polygons as a feature layer, and an elevation layer cannot hold a vertical face, so the web output is a multipatch published as a 3D object scene layer, with every element (ground, roofs and walls). Two things keep it small and publishable:

- **One feature per element.** Each variable at each selected record is its own field, `<code>_<nnn>`: `<code>` is the variable shortened to fit DBF's 10 characters (`t_surface` → `t_surf`, `theta_surface` → `theta`) and `nnn` counts the selected records from `000`. `<name>_fields.csv` beside the shapefile maps every field to its variable and time. Animate in the web app by switching the field the renderer reads: this layout has no time field, so no time slider (`layout: rows` below, or the `.gdb`, have one). A shapefile holds at most 255 fields, so variables × records can be at most 250 — narrow `time` or `variables` otherwise (the run says so).
- **Or one feature per element per record, with the time** (`all_elements_multipatch.layout: rows`). The same faces, repeated for every selected record, each carrying `rec` and its time in two fields: `time`, text `YYYY-MM-DD hh:mm:ss`, and `time_num`, the number `YYYYMMDDhhmmss`, both **UTC**. A shapefile has no date-and-time field (a DBF date has no time of day), so these are the two forms ArcGIS Pro time-enables directly: Layer Properties → Time → *Each feature has a single time field*, `time` with the format `yyyy-MM-dd HH:mm:ss` (or `time_num` with `yyyyMMddHHmmss`), time zone UTC. Each variable is one field (`theta_surf`, `t_surface`; map in `<name>_fields.csv`). The file grows with the number of records, and a shapefile's `.shp` and `.dbf` stop at 2 GB each: the run projects both sizes after the first record and stops with a message if either would pass that. For ArcGIS Online, a scene layer's time slider wants a real date field; the `.gdb` has one, or a date field can be made from `time` with Convert Temporal Field after loading the shapefile into a geodatabase.
- **Fixed fields** `elem_id`, `orient` (`up`, `down`, `wall_N` / `wall_E` / `wall_S` / `wall_W`), `azimuth`, `z` (m a.s.l.) and `z_agl`. NoData is **−9999**: a shapefile has no NULL, so exclude it in the renderer's range. `azimuth` is −9999 on horizontal faces as well; use `orient` there.

**Actual temperature from potential temperature.** PALM's prognostic variables are potential temperatures: `theta` in the volume, `theta_surface` (or `theta_surf`) at the surface. The actual temperatures are `ta` and `t_surface`, related by `T = theta * Pi`. The Exner function is **PALM's own basic state**, because PALM converted between the two with it: a constant-theta column fixed at initialisation, `Pi(z) = (surface_pressure / p0)^kappa - g z / (cp pt_surface)`, linear in z and unchanged for the whole run. (On real output `ta / theta` fits that line to under 0.0001 K; integrating the current theta profile instead, as up to 0.21 did, was off by about 0.3 K per km.)

`surface_pressure` and `pt_surface` must be what the run used, not the real atmosphere, and PALM takes them from different places per domain:

| domain | `surface_pressure` | `pt_surface` |
| --- | --- | --- |
| root | dynamic driver `surface_forcing_surface_pressure`, **first value only** (`input.dynamic_driver`, or `<job>_dynamic` next to the p3d); else its p3d | its p3d |
| nested child (`*_p3d_N02`) | its p3d, else the **parent** p3d (`*_p3d`) | same order |

**The namelist gives `surface_pressure` in hPa**; palm2gis converts to Pa. `advanced.basic_state.surface_pressure` (Pa) and `advanced.basic_state.pt_surface` (K) override everything. When nothing is found, PALM's defaults (1013.25 hPa, 300 K) are used with a warning — roughly 0.85 K per 10 hPa of error. Whenever the 3D input holds both `ta` and `theta`, their ratio is PALM's exact Exner function: palm2gis fits it, confirms the resolved values, and replaces them if they disagree by more than 0.05 K (a config value is kept, with a warning). The values used are written as `palm2gis_surface_pressure` / `palm2gis_pt_surface` attributes on derived variables.

Listing `ta` in `voxel.variables` or `t_surface` in `surfaces.variables` *ensures* those variables rather than always computing them (`t_surface` also when listed alone, then reading `theta_surface` without writing it): **if the file already holds PALM's own `ta` or surface temperature (`t_surface` or `t_surf`), that value is used**, because it is exact; only when it is absent is it reconstructed, and the reconstruction is tagged `derived_from = "theta"` so the two can never be confused. Surface temperature is evaluated at each face's own height and appears in every element layer. Both `theta_surface` and `theta_surf` are accepted, and a listed variable missing under one spelling is substituted from the other. PALM's `p` output is the *perturbation* pressure and is deliberately never used as absolute pressure.

**3D wind speed.** Listing `speed_3d` in `voxel.variables` adds `sqrt(u² + v² + w²)` in m/s, computed from the components after destaggering to cell centres. The file must hold `u`, `v` and `w`; they are written only if also listed. It is the full 3D magnitude and is tagged `derived_from = "u v w"`. Listing `speed` instead (or as well) adds the **horizontal** speed `sqrt(u² + v²)`, the same quantity as `speed` in the wind files (CF `wind_speed`).

**Absolute humidity from `q`.** Listing `ah` in `voxel.variables` adds the water vapour density in g/m³, ensured like `ta`: PALM's own `ah` is copied if the file has one, otherwise it is derived as `ah = q · p / (Rd · Tv)` with `Tv = T (1 + 0.608 q)`. `T` is PALM's `ta` when the file holds it (exact) and the theta-derived air temperature otherwise; `p` comes from the same basic state the `ta` derivation uses, so a wrong `surface_pressure` biases `ah` by about 1 % per 10 hPa. `q` is read in kg/kg, or g/kg when its `units` say so. PALM's `q` is the total water content, which equals specific humidity when no cloud water is present. The result is tagged `derived_from = "q"`.

The two names are different quantities, and only one of them is an air temperature. `ta` is PALM's **true air temperature**, an atmospheric field. `t_surface` is a **surface skin temperature**, named to match `theta_surface`. In the earlier config layout they were `voxel.derive_ta` and `surfaces.derive_t_surface` (called `surfaces.derive_ta` up to 0.17.0, which claimed both the wrong quantity and the wrong medium, and `derive_t_surf` up to 0.21, when the output was `t_surf`; the old names, and `t_surf` in `surfaces.variables`, still work with a warning).

### wind — gridded at absolute heights

**Gridded netCDF (`wind.netcdf`).** At **absolute heights** — metres above sea level, the same z as the voxel file, not heights above the ground. By default the heights are the voxel's own levels: every PALM level from the bottom of the cut up to `region.height_above_surface` above the highest surface (the voxel's k = 0 rule included), so each height lies exactly on one voxel z. `wind.netcdf.heights` lists specific heights instead. `wind.netcdf.height_step: n` keeps the voxel's range but writes only every multiple of *n* metres above sea level inside it (185, 190, 195 … for `n = 5`), each interpolated between the two PALM levels around it — at dz = 1 m and a 40 m range that is 8 heights instead of 40, so the file shrinks by the same factor; the 3D arrows use the same heights. A step with no multiple inside the range stops the run with a message; `heights` and `height_step` cannot both be set. By default it is **one file** `(time, z, y, x)` with every height on `z` (ascending), all selected records on the time axis, and `u`, `v`, `w`, `speed` (horizontal) and `dir_met`; a single layer then carries every height and the viewer picks one. A listed height that falls between two PALM levels is interpolated linearly between them, so the file holds the wind at exactly that height; a cell is NoData where either of the two levels is inside terrain or a building. A height outside the file's levels is skipped with a warning. For tools without a height selector, `wind.netcdf.per_height: true` writes one file per height instead (`z` of length 1), all in one folder named after `file` without its extension — `{name}_wind.nc` writes `{name}_wind/{name}_wind_z<height>m.nc`. A `{z}` in `file` also selects that layout and places the height in the name yourself (`{name}_wind_{z}m.nc` → `{name}_wind/{name}_wind_200m.nc`).

**3D arrows (`wind.gpkg`).** One arrow per grid column (`every_nth_column` thins them), height and record, at the same absolute heights as the netCDF — `wind.netcdf.heights`, or every voxel level, also when `wind.netcdf.file` is null. Each arrow starts at the cell centre at that height and points along (u, v, w), `arrow_length_per_ms` metres per m/s (default 2). Columns inside terrain or a building at that height get no arrow. Fields: `time`, `z` (m a.s.l.), `u`, `v`, `w` and `speed_3d` = √(u² + v² + w²). The arrow is built in PALM's grid and transformed exactly into `project.output_crs`, so it keeps its metre length; `u` and `v` are turned to that CRS's east and north. At full resolution the layer has columns × heights × records arrows (a 1 m grid gives one per square metre per height per record) and the run warns above two million — raise `every_nth_column` for overviews. `wind.heights_above_surface` (the heights above the ground of the pre-0.29 layer) and `gpkg.arrows_3d` / `gpkg.tilt_with_w` are ignored with a note.


### bio — thermal comfort as a map

PALM's biometeorological indices from the 2D xy output (`input.data_2d`) — whichever of `bio_utci*`, `bio_pet*`, `bio_perct*`, `bio_mrt*` it holds — as one netCDF raster on `(time, y, x)`, named `utci`, `pet`, `perct` and `mrt`, in °C (the scale they are defined on, so `advanced.units` does not apply), in absolute coordinates of the output CRS like every other layer. `bio.indices: [utci, pet]` keeps only those.

PALM computes the indices at its biometeorology level just above the local surface, which on a building is the roof. Those columns are NoData, as in the summary, so the map shows where people are. With UTCI, `utci_class` holds the UTCI heat-stress class of each cell: −5 extreme cold stress, −4 very strong, −3 strong, −2 moderate, −1 slight cold stress, **0 no thermal stress (9–26 °C)**, 1 moderate (26–32), 2 strong (32–38), 3 very strong (38–46), 4 extreme heat stress (above 46 °C). It is the layer to classify for "where is it strong heat stress at 15:00?".

```yaml
bio:
    netcdf:
        file: '{name}_bio.nc'
```

### summary — the scenario at a glance

A CSV table and a PNG dashboard of domain averages, one set per selected record, so the scenario can be judged before any 3D layer is opened. Each part comes from the input that holds it; a part whose input is not given is left out.

- **Pedestrian level** (`input.data_3d`): air temperature, relative humidity and specific humidity at `summary.height` (default 2 m) **above the ground, in every column without a building** — never above a roof. The ground is PALM's own in that column: the first level that holds data (PALM masks the cells inside its terrain), half a level below its centre. The value is interpolated between the two PALM levels around ground + height; where that height lies below the first level above the ground (dz > 2 × height), that level is used and the log says for how much of the area. `ta` is PALM's own when the file has it, otherwise derived from `theta` with PALM's basic state (as in the voxel stage). Relative humidity is PALM's `rh` when present, otherwise computed from `q`, the air temperature and the basic-state pressure (Magnus formula over water).
- **Wind** (`input.data_3d`): horizontal wind speed at each of `summary.wind_heights` (default 2, 4, 6, 8, 10 m) above the ground, the same way, and the direction of the mean wind (where it blows from).
- **Thermal comfort** (`input.data_2d`, optional): PALM's biometeorological indices — UTCI, PET, perceived temperature, mean radiant temperature, whichever of `bio_utci*`, `bio_pet*`, `bio_perct*`, `bio_mrt*` the 2D xy output holds — in every column without a building. PALM computes them just above the local surface, which on a building is its roof, so those columns are left out. For UTCI, also the share of the outdoor area in each heat-stress class of the UTCI assessment scale (no thermal stress 9–26 °C, moderate heat stress 26–32, strong 32–38, very strong 38–46, extreme above 46, and the cold classes).
- **Surface temperature** (`input.surface_data`): `t_surface` (PALM's own, or derived from `theta_surface`) of the ground, the roofs, the walls (all, and per facing direction), and the building envelope (roofs + walls). Means are area-weighted. Vertical faces of terrain steps, away from buildings, are reported on their own row (`terrain steps`) rather than counted as walls.

Statistics per row: `n` (cells or elements), `mean`, `min`, `p05`, `p50`, `p95`, `max`. Each quantity also has an `all records` row: the mean of the record means, the lowest minimum and the highest maximum over the window. Times are UTC; `summary.time_zone: Europe/Prague` adds a local-time column and puts the plots on local time. Every source file is matched to the `time` window on its own time axis, like the other stages.

The PNG has a panel with the window's key numbers, then time series: air temperature and relative humidity (mean, with the 5–95 % band of the area), the comfort indices, the UTCI heat-stress shares of the outdoor area, surface temperature per group, and wind speed per height.

### compare — what the change did

A PALM study usually asks what a change does — trees planted, a green roof, a new building — so the layer people want is the **difference** between two runs of the same domain. Put a `compare` block in the scenario's config and point `baseline` at the baseline run's palm2gis config:

```yaml
compare:
    baseline: 'baseline.yaml'             # the baseline run's palm2gis config
    voxel:
        file: '{name}_minus_baseline_voxel.nc'
    wind:
        file: '{name}_minus_baseline_wind.nc'
    bio:
        file: '{name}_minus_baseline_bio.nc'
    surfaces_gpkg:
        file: '{name}_minus_baseline_surfaces.gpkg'
    surfaces_fgdb:
        file: '{name}_minus_baseline_surfaces.gdb'
    summary:
        file: '{name}_minus_baseline_summary.csv'
```

A relative `baseline` path is read from the folder of the scenario's config file — not from `project.root`, since the two runs' data usually live in different places while their configs sit side by side in `config/`. Run palm2gis on the baseline config first, then on the scenario: the scenario writes its own outputs, then subtracts the baseline's. `--stages compare` redoes only the comparison. Each output needs the matching product in **both** configs (`voxel.netcdf.file`, a one-file `wind.netcdf.file`, `bio.netcdf.file`, `surfaces.all_elements_gpkg.file`, `summary.file`); one the baseline does not make, or has not written yet, stops the stage with a message saying which.

**It works on palm2gis's own outputs, not on raw PALM output**, so both runs have been through the same code: velocities destaggered to cell centres, temperatures converted, region and time window cut, terrain and buildings NoData. Destaggering is linear, so the difference of two destaggered fields is the destaggered difference; a speed is not, which is why `delta_speed` is the change in each run's speed (as each product computes it), not the length of the change in the wind vector — a wind that turns without slowing has `delta_speed` = 0 but a non-zero `delta_u` / `delta_v`.

- **Sign**: this run minus the baseline. A cooling is negative.
- **Same grid**: the horizontal axes must be identical — the same domain, resolution, `region`, and `project.output_crs` in both configs — or the stage stops and names the axis. Heights and records are matched by value; only those in both files are compared, and the log says when some are not.
- **NoData**: a cell that is NoData in either run is NoData in the difference: terrain, and a building that exists in only one of them. The log counts those cells.
- **Surfaces** are matched by place and orientation, not by element index, which shifts as soon as the buildings differ. A face of this run with no counterpart (the walls of a new building) is kept with empty differences and `matched` = 0; faces only the baseline has are counted in the log. The GeoPackage's QGIS style is a blue–white–red ramp symmetric around zero.
- **Temperature changes** are in **K** (1 K of change = 1 °C of change) with CF `units_metadata = "temperature: difference"`, so no reader adds the 273.15 offset of an absolute temperature. Both configs must use the same `advanced.units`.
- **Thermal comfort** (`compare.bio`): `delta_utci`, `delta_pet`, … in K on the 2D map, NoData on the roofs of either run, and `delta_utci_class`: how many UTCI heat-stress classes each place moved — −1 where strong heat stress became moderate, 0 where the class stayed. Classify it with a few discrete colours rather than a ramp.
- **Wind direction**: `delta_dir_met` is the turn in degrees, −180 … 180, clockwise positive; NoData where either run is below 0.2 m/s, where a direction is noise.
- **Summary**: per record and quantity, the scenario and baseline means, the change in mean, p05, p50, p95, min and max (the change in each statistic, not a statistic of a change), and both counts. If the buildings differ, the outdoor area differs too, so those means are over different cells — the `n` columns show it; the voxel and surface differences are cell by cell. The PNG plots the change in each mean over time.
- **Reruns**: like every output, a difference file is kept when it exists. If either run's product was rewritten after it, the run warns that it is older than its inputs; `--overwrite` redoes it.

Not compared: the canopy (the LAD change is the scenario's input, already known), the MultiPatch shapefile and the 3D wind arrows.

---

## Command-line reference

```
python run_palm2gis.py -c CONFIG [options]

  -c, --config      YAML config file (required)
  --stages S [S..]  subset of stages to run (default: stages list from config)
  --overwrite       replace existing outputs (same as project.overwrite: true)
  -n, --dry-run     validate config and print the plan, write nothing
  -v, --verbose     DEBUG-level logging (per-timestep progress)
  -q, --quiet       WARNING-level logging only
  --log-datetime    full date in timestamps (time-only is the default)
  --log-file PATH   also write this run's log to a file, replacing the
                    previous run's (uncoloured, dated);
                    defaults to <output_dir>/palm2gis.log
  --ignore-state    do not compare existing outputs with the settings
                    that produced them (no "different settings" warning)
  --version         print the version and exit
```

---

## Things worth knowing

**The original destaggering had a bug.** The `paraview_vis` `utils/operation_3d.py` averaged staggered components as `(var[..., 1:] + var[..., -1:]) / 2` — the `-1:` broadcasts the *last* slice against everything, so every interpolated value was averaged with the domain-edge column instead of its neighbouring face. `palm2gis` uses the correct `0.5 * (v[..., :-1] + v[..., 1:])`. Interpolated NetCDFs produced by the old tool carry the wrong velocities.

**`nz`/`dz` are not in the static driver** — that is why `input.p3d` (or `advanced.grid.nz` + `advanced.grid.dz`) is required, exactly as in `paraview_vis`. The `_p3d` parser matches `key = value` pairs with a regex, so the usual namelist formatting variations are fine.

**Timestamps** in every output are `origin_time` + PALM's time-in-seconds. `origin_time` comes from the static driver attribute and is converted to UTC using its offset (`'2023-08-23 21:00:00 +02'` is 19:00 UTC; with no offset it is taken as UTC); override it with `advanced.grid.origin_time`, which accepts the same zones as `time.from`, when the attribute is missing or wrong. Every output time is UTC: the netCDF axes count `seconds since` the UTC `origin_time` (CF's default zone), and the GeoPackage and File Geodatabase times are tagged UTC. ArcGIS may show them in your local time, depending on the layer's time settings.

**Some PALM files carry no usable times.** Surface output in particular is sometimes written with the `time` variable left at its `_FillValue` (~1e36) — the same quirk the ParaView guide flags for the last timestep, but occasionally for every record. Those values are not seconds and are never treated as such. The run warns, and the affected outputs fall back to record labels: the GeoPackages get an empty `time` field alongside a `rec` column you can still animate or filter on. In that case palm2gis reads the output interval from the `_p3d` namelist and rebuilds the timestamps itself: `dt_dosurf_av` / `dt_dosurf` for surface output, `dt_data_output_av` / `dt_data_output` for 3D, each with its matching `skip_time_*`, and the first record placed one interval in. PALM keeps those settings separate per product, so a run whose 3D file holds 10-minute records and whose surface file holds hourly ones is handled correctly without being told. The run says where the numbers came from (`times rebuilt from the p3d (dt_dosurf_av = 3600 s)`). `advanced.time_axis.step` / `advanced.time_axis.start` override it, and are only needed when there is no `p3d` or the namelist is wrong. Trailing fill records, the more common case, are simply dropped and need no configuration at all.

**Reruns are cheap, and config changes are noticed.** Existing outputs are kept, so a rerun after adding a wind height or a surface variable only writes the new products. `--stages` narrows it further, and `--overwrite` forces a full regeneration.

**An existing output is never replaced unless you ask** (`--overwrite`, `project.overwrite: true`, or delete the file). A `.palm2gis_state.json` sidecar in the output directory records which settings produced each file, so when you rerun with a changed config the run keeps the file and **warns**, naming what changed: `[voxel] kept: <name>_voxel.nc - it was written with different settings (changed: region / time). Rerun with --overwrite to rewrite it, or delete it.` `--dry-run` shows the same per file. The comparison is per stage over the sections that stage reads, so a wind edit says nothing about the voxel, and only settings that differ from the defaults count, so a new palm2gis version adding a setting does not flag every output. Up to 0.42.0 such files were rewritten automatically. `--ignore-state` turns the comparison off.

**Every output says where it came from.** Each file gets a `<name>.palm2gis.json` sidecar with the version, config path and hash, stage, source file, bounds and command line. NetCDF outputs get global attributes plus a CF `history` line.

**Voxel z is height above the domain base** (the PALM `zu` axis), not metres above sea level. The volume overlays 2D layers correctly in map view; in a Local Scene, place it with the voxel layer's vertical offset if you combine it with a real terrain surface.

---

## Origins and attribution

`palm2gis` grew out of `paraview_vis`, a PALM visualisation script for
ParaView by [Martin Bureš](https://www.cs.cas.cz/staff/buresm/en) (Institute
of Computer Science of the Czech Academy of Sciences). From that work come the
approach to georeferencing the domain from the static driver, the shape of the
3D conversion (cutting a subdomain and moving the staggered velocities to cell
centres), the reconstruction of surface quads from each element's zenith and
azimuth, the configuration concepts (domain, subdomain cut, timestep window)
and several internal names. The logging style follows PALM-GeM's (Martin
Bureš, Jaroslav Rešler).

The implementation is new: no code from `paraview_vis` is carried over, and
palm2gis writes GIS-native formats through a configurable, stage-based
pipeline. One behavioural difference matters for anyone holding older results:
the destaggering has been corrected, and interpolated NetCDFs produced by the
earlier script carry incorrect velocities — see
[Things worth knowing](#things-worth-knowing).

## Authors

David Stern ([IPR Praha](https://iprpraha.cz/) /
[KFA MFF UK](https://www.mff.cuni.cz/en/faculty/organizational-structure/department?code=115))
— design, PALM workflow, this implementation.
