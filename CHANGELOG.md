# Changelog

## 0.46.1

- `[summary] surfaces` is one short line: the main groups with compact
  counts (`ground 214k, roofs 97k, walls 237k, terrain steps 12k`). The
  walls per facing direction and the roofs + walls total are listed with
  `-v`.
- Shorter `[compare]` lines for cells that are NoData in one run only,
  matched surface elements and the summary's differing areas.

## 0.46.0

**New stage `bio`: thermal comfort as a 2D map** *(new feature)*

- A `bio:` block (`bio.netcdf.file`) writes PALM's biometeorological
  indices from `input.data_2d` - UTCI, PET, perceived temperature, MRT,
  whichever the file holds (`bio.indices` narrows it) - as one
  time-enabled netCDF raster `(time, y, x)` in degC, in the output CRS,
  for ArcGIS Pro's multidimensional raster layer and QGIS.
- Columns with a building are NoData: PALM's bio level is on the roof
  there.
- `utci_class` holds the UTCI heat-stress class, -5 extreme cold stress
  .. 0 no thermal stress .. 4 extreme heat stress.
- `compare.bio` differences it between two runs: `delta_utci`,
  `delta_pet`, ... (K) and `delta_utci_class`, how many heat-stress
  classes each place moved.

## 0.45.0

**New stage `compare`: this run minus a baseline run** *(new feature)*

- A `compare:` block in the scenario's config, with `baseline:` naming
  the baseline run's palm2gis config (a relative path is from the
  scenario config's own folder), writes the difference of the two
  runs' products: `compare.voxel` and `compare.wind` (`delta_<variable>`
  on the voxel / wind grid), `compare.surfaces_gpkg` and
  `compare.surfaces_fgdb` (per ground, roof and wall element) and
  `compare.summary` (the change in every domain average, CSV + PNG).
- It reads palm2gis's own outputs, so both runs are destaggered,
  converted, cut and masked by the same code. `delta_speed` is the change
  in each run's speed, not the length of the change in the vector.
- The horizontal grid must be identical in both runs; heights and records
  are matched by value. A cell that is NoData in either run (terrain, or
  a building in either) is NoData in the difference.
- Surface elements are matched by place and orientation, not by index;
  a face of this run with no counterpart gets `matched` = 0 and empty
  differences.
- A temperature change is in K, marked `units_metadata = "temperature:
  difference"`; a direction change is -180 .. 180 degrees, NoData below
  0.2 m/s. Each netCDF variable carries a symmetric display range, and
  the GeoPackage style a blue-white-red ramp centred on zero.
- An existing difference file older than either run's product is kept
  with a warning (`--overwrite` redoes it).

## 0.44.1

- `stage done in` and `palm2gis finished OK` read long times in minutes
  too (`44 min 25 s`), like the `wrote ... in` lines; they were plain
  seconds (`2665.0 s`).

## 0.44.0

**New stage `summary`: the scenario at a glance** *(new feature)*

- A `summary:` block writes `<file>.csv` and a PNG dashboard beside it:
  domain averages per record (mean, min, 5/50/95 % percentiles, max,
  count) and over the whole window.
- From `input.data_3d`: air temperature, relative and specific humidity
  at `summary.height` (2 m), and wind speed and direction at
  `summary.wind_heights` (2-10 m), all above PALM's own ground in
  columns without a building - never above a roof.
- From the new, optional `input.data_2d` (PALM's 2D xy output): the
  biometeorological indices (UTCI, PET, perceived temperature, MRT)
  without the roofs, and the share of the outdoor area per UTCI
  heat-stress class.
- From `input.surface_data`: surface temperature of the ground, roofs,
  walls (all and per facing direction) and roofs + walls, area-weighted.
- `summary.time_zone` (e.g. `Europe/Prague`) adds local time next to UTC.

## 0.43.1

- An `output_dir` that cannot be created or written to stops with one
  readable line naming the folder you lack rights to, instead of a
  `PermissionError` traceback from opening the log file.

## 0.43.0

**`t_surface` on its own** *(new behaviour)*

- `surfaces.variables: [t_surface]` alone now works on any surface
  file: PALM's own `t_surf` if the file has it, otherwise derived from
  `theta_surface`, which is read but not written. Up to 0.42 `t_surface`
  listed alone was only ever copied from the file. The MultiPatch then
  holds just `t_surf_000`, `t_surf_001`, ... (times in
  `<name>_fields.csv`).

## 0.42.2

**`~` and `{name}` in `project.output_dir`** *(bug fix)*

- `output_dir: '~/gis/{name}'` used to be taken literally: the outputs
  went to a folder named `~/gis/{name}` under `project.root`. Now `~`
  is your home directory and `{name}` the project name, so the outputs
  go to e.g. `/home/<you>/gis/holesovice_adapt`. The same holds for
  `project.root`; `~` also works in input paths.
- `$VARIABLES` are expanded too; an unset one, or a `{...}` other than
  `{name}`, stops with a message instead of creating a strange folder.

## 0.42.1

**A changed config never rewrites an output by itself** *(changes the
rerun behaviour)*

- Up to 0.42.0 an existing output whose settings had changed was
  rewritten automatically (`config changed since it was written -
  rewriting ...`), throwing away e.g. a finished voxel file. Now it is
  **kept**, and the run warns with what changed:
  `[voxel] kept: <name>_voxel.nc - it was written with different settings
  (changed: region / time). Rerun with --overwrite to rewrite it, or
  delete it.` Rewriting is yours to decide: `--overwrite`,
  `project.overwrite: true`, or delete the file.
- `--dry-run` marks such files: `keep (exists; written with different
  settings: wind - --overwrite to rewrite)`.
- Only settings that differ from the defaults are compared, per config
  section. A new palm2gis version adding a setting (as 0.40.0 did with
  `time.every`) made every output look changed; it no longer does.
- State records from older versions are kept without a warning; the
  comparison starts with the next file written.
- `--ignore-state` now means "do not compare"; it no longer changes
  what is written.

## 0.42.0

**MultiPatch shapefile with the time in it** *(new setting)*

- `surfaces.all_elements_multipatch.layout: rows` writes one MultiPatch
  feature per element **per record**, each with `rec` and its time in
  two fields, both UTC: `time`, text `YYYY-MM-DD hh:mm:ss`, and
  `time_num`, the number `YYYYMMDDhhmmss`. A shapefile has no
  date-and-time field type, and these are the two forms ArcGIS Pro
  time-enables directly (Layer Properties -> Time, format
  `yyyy-MM-dd HH:mm:ss` or `yyyyMMddHHmmss`, time zone UTC), so the time
  slider works on the shapefile. One field per variable (`theta_surf`,
  `t_surface`), mapped in `<name>_fields.csv`; NoData -9999.
- `layout: columns` (the default) is unchanged: one feature per element,
  a field per variable and record.
- The rows layout grows with the records, and a shapefile's `.shp` and
  `.dbf` stop at 2 GB each. Both sizes are projected after the first
  record; past 2 GB the run stops with a message and leaves nothing
  behind. Text and integer fields are sized to their content (164
  instead of 317 bytes per feature in the test).
- Written as `<name>.partial.shp` and renamed when complete.

**Fixed**

- Replacing a shapefile (`--overwrite`, or a changed config) deleted only
  the `.shp` and left the old `.dbf`, `.shx`, `.prj` and `.cpg`; a run
  that then failed left a broken layer. All of them are removed now.
- The log named the temporary `<name>.partial.gdb` as written; it names
  the `.gdb`.
- README: scene layers do support a time slider when published with a
  time field; the columns layout simply has none.

## 0.41.1

**File Geodatabase on GDAL older than 3.11** *(fix)*

- GDAL writes MultiPatch into a File Geodatabase only from 3.11. An
  older GDAL ignored the `CREATE_MULTIPATCH` option with a bare
  `RuntimeWarning`, created a polygon layer, and the surfaces stage then
  failed after reading the whole surface file: `Can only insert a
  Polygon/MultiPolygon/CurvePolygon/MultiSurface in a esriGeometryPolygon
  layer`. The run now stops before any stage starts, and in `--dry-run`,
  with the GDAL version found and how to update it (`conda install -c
  conda-forge "gdal>=3.11" pyogrio`, or `pip install -U "pyogrio>=0.12"`)
  or to skip the `.gdb` (`all_elements_fgdb.file: null`). A run that
  does not write the `.gdb` (e.g. `--stages voxel`) is not blocked.
  Checked against GDAL 3.9.1 and 3.10.3 (fail) and 3.11.4 and 3.12.4.
- The `.gdb` is built as `<name>.partial.gdb` and moved into place only
  when both feature classes are written. A failed write used to leave a
  half-built `.gdb` that the next run kept as "exists".
- `requirements.txt` asks for `pyogrio>=0.12` (bundling GDAL 3.11+).

## 0.41.0

**Time zones: UTC, said and selectable** *(new setting; fix that changes
output times when origin_time has a non-zero offset)*

- `time.from` / `time.to` are UTC, the clock PALM's `origin_time` is kept
  in. That was always so but stated nowhere; the template and README now
  say it, and the selection line in the log ends each time with `UTC`.
- They may name a zone, converted to UTC:
  `'2023-08-24 07:00 Europe/Prague'` (CEST in summer, CET in winter),
  `'07:00 +02'`, `'2023-08-24T07:00:00+02:00'`, `'05:00 UTC'` or `Z`.
  An unknown zone or an offset beyond 14 h stops at load with a message.
  On Windows, zone names need `tzdata` (now in `requirements.txt`).
- The UTC offset of `origin_time` is **honoured**: a static driver with
  `origin_time = "2023-08-23 21:00:00 +02"` now starts at 19:00 UTC.
  Up to 0.40.0 the offset was dropped, so such a run was read as 21:00
  UTC and every output time - netCDF axes, GeoPackage and Geodatabase
  times, the `time.from`/`to` window - was two hours late. Drivers stamped
  `+00` are unchanged.
  `advanced.grid.origin_time` accepts the same zones.
- A YAML-parsed timestamp with an offset (unquoted
  `2023-08-24 07:00:00+02:00`) was likewise read as 07:00 UTC; it is now
  converted.

## 0.40.0

**Every n minutes: `time.every`** *(new setting)*

- `time.every: 30min` keeps only the records 30 minutes apart inside the
  `time.from` .. `time.to` window, in voxel, wind and surfaces. The unit
  is required (`30min`, `1h`, `600s`): a bare `30` is refused with a
  message, since it could mean seconds as easily as minutes. `null` (the
  default) keeps every record.
- Counted from `time.from`, or from `origin_time` when `from` is unset,
  not from each file's first record, so files written at different
  intervals (a 10-minute 3D file, an hourly surface file) keep the same
  moments.
- A spacing finer than a file's own interval keeps every record, and one
  that is not a multiple of it keeps only the records that land on it;
  both warn. One that keeps nothing stops the run with a message.
- The selection line in the log now states how many records were taken:
  `19 record(s), 107..125 of 144, selected (...)`.

## 0.39.1

**3D output with `zu`/`zw` axes is read** *(fix)*

- Newer PALM (the data-output module) writes the 3D vertical axes as
  `zu` / `zw` instead of `zu_3d` / `zw_3d`. palm2gis knew only the old
  names, so voxel stopped on such a file with a bare
  `Stage voxel failed: 'zu_3d'`. voxel, wind and the basic-state
  cross-check now accept either naming; the output is identical.
- A 3D-input file with neither axis now stops voxel and wind with a
  message naming the cause instead of a `KeyError`:
  - the axis dimension is there but its coordinate variable is not
    (dropped by a tool that rewrote the file: CDO, NCO, xarray ...);
  - the only vertical axis is the w axis (a palm_postproc splitvar file
    of `w` alone): read the grouped u/v/w file or the joined file;
  - no 3D vertical axis at all: the file is not PALM 3D output.
- PALM's 2D cross-section output (`DATA_2D_XY/XZ/YZ_NETCDF*`, on
  `zu_xy`, `zu_xz`, `zu_yz`) is recognised and rejected as the wrong
  product at the start of voxel and wind.
- `diagnose.py` lists `zu` / `zw` among the coordinates it checks.

## 0.39.0

**CSV files open in columns in a Czech Excel** *(changes the CSV format)*

- The CSV files palm2gis writes (`<name>_voxel_ranges.csv`,
  `<name>_voxel_histogram.csv`, the MultiPatch `<name>_fields.csv`) now
  use `;` between fields, a decimal comma and UTF-8 with a byte-order
  mark by default (`advanced.csv_format: excel_cz`). Comma-separated, a
  Czech or other European Excel put each whole line into column A and
  read `19.44` as text or a date.
- `advanced.csv_format: standard` (legacy top-level `csv_format`) keeps
  `,` and a decimal point, for English Excel, pandas, R and scripts.
- Numbers keep 6 significant digits in both formats.

## 0.38.0

**Wind heights every n metres** *(new setting)*

- `wind.netcdf.height_step: n` (legacy `wind.grid_height_step`) writes
  the wind only at every multiple of n metres above sea level inside the
  voxel's vertical range (185, 190, 195 ... for n = 5) instead of at
  every PALM level, each height interpolated linearly between the two
  levels around it, NoData where either is in terrain or a building. The
  wind netCDF shrinks by the same factor (at dz = 1 m and a 40 m range,
  8 heights instead of 40); the 3D arrows use the same heights.
- Not together with `wind.netcdf.heights`; a step with no multiple in the
  range stops the run with a message.

## 0.37.0

**Surface face normals point outwards, consistently** *(fix; changes the
`.gdb` geometry type)*

- The corner order of a surface quad depended only on the axis a wall
  runs along, so north- and west-facing walls and `down` faces were wound
  inwards while south and east walls and roofs were wound outwards - in
  the GeoPackage, the File Geodatabase and the MultiPatch shapefile. Every
  quad now runs counter-clockwise seen from outside: its normal
  (right-hand rule) points out of the building into the air (Blender,
  OpenGL and CityGML front face).
- The File Geodatabase feature classes `surfaces` and `walls` are now
  **MultiPatch** instead of PolygonZ. For a polygon layer GDAL rewrites
  every ring into Esri's clockwise-from-above order: that turned every
  roof upside down, and a wall - no area seen from above - got its
  direction from rounding noise in the reprojected corners, so faces of
  one facade pointed in and out at random (about three walls in four
  inwards in EPSG:3857). MultiPatch keeps the corner order. Fields,
  datetimes, NULLs and aliases are unchanged.
- Tests read the face normals back from all three formats (the `.shp`
  from its bytes), in the PALM CRS and reprojected.

## 0.36.0

**Wind netCDF: one file with every height** *(changes the wind output)*

- `wind.netcdf` now writes ONE file, `(time, z, y, x)`, whose z axis
  holds every height (ascending; the voxel's levels by default, or
  `wind.netcdf.heights`), instead of a folder of one file per height. A
  single layer then carries all heights: the z slider in ArcGIS Pro, or
  the imagery layer's `multidimensionalDefinition` in the ArcGIS Maps
  SDK, picks one. Values are those of the per-height files.
- `wind.netcdf.per_height: true` (legacy `grid_per_height`), or `{z}` in
  the file name, keeps the 0.29 layout: one file per height in
  `{name}_wind/`, for tools without a height selector.

## 0.35.1

- README, Origins and attribution: palm2gis "grew out of" `paraview_vis`
  rather than being "derived from" it. The section lists what comes from
  Martin Bureš's work (the georeferencing approach, the shape of the 3D
  conversion, the surface-quad reconstruction, the configuration
  concepts, several internal names) and states that the implementation
  is new, with no code carried over.

## 0.35.0

**3D wind arrows in a GeoPackage** *(new output)*

- `wind.gpkg` (`file`, `every_nth_column` default 1,
  `arrow_length_per_ms` default 2; legacy `file_to`, `stride`,
  `arrow_scale`) writes layer `wind`: one LineStringZ per grid column,
  height and record, from the cell centre along (u, v, w), at the same
  absolute heights as the wind netCDF (`wind.netcdf.heights` or every
  voxel level). Fields `time`, `z`, `u`, `v`, `w`, `speed_3d`. No arrow
  inside terrain or buildings. Built in PALM's grid and transformed
  exactly into `project.output_crs`, u / v turned to its east / north;
  QGIS temporal and 3D style embedded. Warns above two million arrows.
- `wind.heights_above_surface`, `gpkg.arrows_3d` and `gpkg.tilt_with_w`
  (pre-0.29) are ignored with a note.

## 0.34.1

- README: a status note (what is not yet checked in ArcGIS on real
  data, where to report problems) and the library versions the tests
  pass with.

## 0.34.0

**An output can no longer delete an input** *(bug fix)*

- With overwrite on, an existing file at an output path is deleted
  before the new one is written, and that happened before the input was
  opened. An output path that resolved to an input (an absolute path
  pasted into the wrong line, `output_dir` on the folder with the PALM
  output, a symlink) therefore deleted the PALM output, and the stage
  then failed on the missing file. The config is now refused at load
  time when any output resolves to an input file (static driver, p3d,
  dynamic driver, 3D / surface data, canopy source, the config itself)
  or, as a `.gdb` folder, would contain one. Nothing is read or deleted.
- The job configs `holesovice_stern_adapt.yaml` and
  `prague_center_stern.yaml` left the repository; `config/` is
  git-ignored except `example_minimal.yaml`.

## 0.33.1

**Shorter log lines**

- Normal log lines fit one line again: "wrote ..." lines give the file,
  a count and the time ("[wind] wrote x_wind/x_wind_z180m.nc in 0.4 s");
  array shapes, variable lists, orientation counts, the field map,
  the sources of the basic state, the full value range and the
  resampling details moved to debug (`-v`).
- Warnings and config notes shortened the same way ("... (old name
  still works)", "wind.gpkg was removed in 0.29.0 - ignored.").

## 0.33.0

**Run time per output in the log**

- Every "wrote ..." line ends with the time that file took ("... in
  42.3 s", "... in 3 min 12 s"), and each stage closes with "[stage]
  stage done in ...". Shows where a real run spends its time before
  anything is optimised.

## 0.32.1

- `surfaces.all_elements_multipatch`: the shapefile's 255-field limit
  (variables x records + 5) is checked at the start of the surfaces
  stage. It used to be checked only when the shapefile was written, so
  a long run wrote the GeoPackage and the geodatabase first and then
  failed.

## 0.32.0

**The web MultiPatch holds every element** *(changes 0.31.0's output)*

- `surfaces.walls_multipatch` is now `surfaces.all_elements_multipatch`
  (`.shp`, default `<prefix>surfaces.shp`; legacy `write_multipatch` /
  `multipatch_to`) and holds ground, roofs and walls, not the walls
  alone. Still one feature per element with each variable and record as
  a field, mapped in `<name>_fields.csv`; NoData -9999, which is also
  the `azimuth` of horizontal faces.
- `all_elements_multipatch` and the legacy `write_multipatch` are no
  longer ignored as removed; `advanced.shapefile.multipatch_split` still
  is (the file is one table, the records are fields).

## 0.31.0

**Walls as MultiPatch for web ArcGIS** *(new output)*

- `surfaces.walls_multipatch` (`.shp`; legacy `write_walls_multipatch` /
  `walls_multipatch_to`) writes the walls alone as ESRI MultiPatch, the
  input of a 3D object scene layer. One feature per wall, each variable
  at each selected record as its own field (`<code>_<nnn>`, e.g.
  `t_surf_000`), mapped to variable and time in `<name>_fields.csv`;
  NoData -9999. A browser then draws each wall once instead of once per
  record; ground and roofs come from PALM's own top-view output. More
  than 255 fields (variables x records) stop the run with a hint.
- README and template say what each surfaces format is for: `.gpkg`
  mainly QGIS, `.gdb` local ArcGIS Pro, `.shp` (walls) web ArcGIS.
- The note for the removed `all_elements_multipatch` now points at
  `walls_multipatch`.

## 0.30.0

**MultiPatch shapefile removed** *(changes the surfaces output)*

- `surfaces.all_elements_multipatch` (`.shp`, ESRI MultiPatch) is gone.
  The surface elements are written as the GeoPackage (QGIS) and the File
  Geodatabase (ArcGIS), which holds the same elements without the
  shapefile's 10-character field names, text-only times, missing NULLs
  and 2 GB split. Configs that still set `all_elements_multipatch` or
  `advanced.shapefile.multipatch_split` (legacy: `write_multipatch`,
  `multipatch_to`, `multipatch_split`) run, with the settings ignored and
  a note.
- In the legacy config layout the shapefile was written by default
  (`write_multipatch: true`); such configs now write one file fewer.

## 0.29.0

**Wind GeoPackage removed; wind netCDFs in one folder** *(changes the wind
output)*

- The wind GeoPackage (`wind.gpkg`: points at heights above the surface
  and the optional `wind_3d` arrows) is gone. The flow / vector-field
  renderer draws its own arrows and streamlines from the netCDF, which
  is now the only wind output. Configs that still set `wind.gpkg` or
  `wind.heights_above_surface` (legacy layout: `file_to`, `heights_agl`,
  `stride`, `write_lines_3d`, `arrow_scale`, `include_w`) still run; the
  settings are ignored with a note.
- The per-height netCDFs go into **one folder** named after
  `wind.netcdf.file` without its extension: `{name}_wind.nc` writes
  `{name}_wind/{name}_wind_z<height>m.nc` instead of dozens of files
  loose in the output directory. With `{z}` in the name the placeholder
  is dropped from the folder name (`{name}_wind_{z}m.nc` ->
  `{name}_wind/`).

## 0.28.1

**Wind netCDF: NoData is NaN** *(fixes the ArcGIS flow renderer)*

- The per-height wind files wrote NoData (terrain, buildings, outside the
  domain) as `-9999`. ArcGIS Pro's flow renderer advected that fill as a
  real `(u, v) = (-9999, -9999)` m/s vector: every building cell became
  a huge wind towards the south-west, so all streaks ran along one
  NE-SW axis, crossed the buildings, and drowned the real field. All five
  variables now use `_FillValue = NaN`, which cannot be advected and is
  NoData to every reader. Regenerate the `wind.netcdf` files.

## 0.28.0

**Wind netCDF: one file per ABSOLUTE height** *(changes the wind output)*

- `wind.netcdf` now writes one netCDF per absolute height - metres
  **above sea level**, the voxel's z - in place of the single
  `(time, height, y, x)` file at heights above the ground. Each file is
  `(time, z, y, x)`, `z` of length 1 holding the height, all selected
  records, with `u`, `v`, `w`, `speed` and `dir_met` as before, for
  ArcGIS Pro's flow / vector-field renderers.
- **Default heights = the voxel's levels:** every PALM level from the
  bottom of the cut up to `region.height_above_surface` above the highest
  surface, with the voxel's k = 0 rule, so each file lies exactly on one
  voxel z (no interpolation).
- `wind.netcdf.heights` (optional) lists specific heights instead; one
  between two PALM levels is interpolated linearly, NoData where either
  level is inside terrain or a building. Heights outside the levels are
  skipped with a warning.
- Names: `<file>_z<height>m.nc` (e.g. `holesovice_stern_adapt_wind_z200m.nc`),
  or `{z}` in `wind.netcdf.file` places the height.
- NoData inside terrain and buildings comes from PALM's own scalar mask,
  as in the voxel.
- `wind.heights_above_surface` now applies to the GeoPackage only and is
  required only with `wind.gpkg`. Legacy layout: `wind.grid_heights`.

**Voxel `speed` (horizontal)**

- `speed` in `voxel.variables` adds the horizontal wind speed
  sqrt(u^2 + v^2) (CF `wind_speed`), the same quantity as in the wind
  files. It used to be looked up in the PALM file and fail ("this file
  does not contain 'speed'"). `speed_3d` still gives the 3D magnitude.

## 0.27.5

**Voxel value histograms and a suggested display range**

- The full-run min/max (`actual_range`, 0.27.3) are single extreme cells,
  so a voxel stretch over them left most of the field in one colour.
  After writing, the voxel stage bins every value of every record and
  writes next to the voxel file:
  - `<name>_voxel_ranges.csv` - per variable min, p1, p2, p5, p50, p95,
    p98, p99, max and the **suggested Min/Max = p2 .. p98**;
  - `<name>_voxel_histogram.csv` - the binned counts;
  - `<name>_voxel_histogram.png` - one histogram per variable with p2 and
    p98 marked (needs `matplotlib`, now an optional requirement).
- Each voxel variable also carries `palm2gis_display_range` = [p2, p98],
  and the log prints the suggestion per variable.
- Percentiles come from a 4000-bin histogram between min and max, exact
  to (max - min) / 4000; one extra read of the finished file, one record
  at a time.

## 0.27.4

**`palm2gis.log` holds the last run only**

- The log file (default `<output_dir>/palm2gis.log`, or `--log-file`) is
  now replaced at the start of each run instead of appended to, so it
  shows exactly the run just computed. It used to grow with every rerun.

## 0.27.3

**Voxel value range over all records (`actual_range`)**

- An ArcGIS voxel layer computes its statistics from the data it has
  loaded - in practice the current time step - so its stretch fitted one
  record and hid the change between records (a warming or cooling
  temperature field looked constant).
- Every voxel variable now carries CF `actual_range` = [min, max] over
  ALL written records (NoData excluded), and the log prints it per
  variable. Whether ArcGIS Pro reads `actual_range` is undocumented; the
  logged range is the one to enter as the layer's Min/Max otherwise.
- Accumulated while writing, so no second pass over the file.

## 0.27.2

**Fix - canopy `lad_3d.nc` showed nothing as a voxel layer**

- The canopy volume kept PALM's k = 0 level (z = 0), only dz/2 below
  k = 1, so its z axis was uneven (0, dz/2, 3dz/2, ...). An ArcGIS voxel
  layer needs a regular z and drew nothing. k = 0 is now dropped, as
  `voxel.drop_k0` does for the voxel file; it never holds LAD, so the
  leaf area is unchanged.

## 0.27.1

**Fix - surfaces ignored `project.output_crs`**

- The surface layers (GeoPackage, MultiPatch shapefile, File Geodatabase)
  were still written in `input.crs`: the 0.26.0 transform had reached the
  voxel, wind and canopy stages but not `surfaces.py`. Their quads are now
  built in PALM's CRS and transformed exactly per vertex (z untouched),
  and the layers carry the output CRS - the same mapping the voxel grid
  uses, so surfaces, wind and voxel line up.
- Surface `xs`/`ys`/`zs` are read as float64. The 0.26.0 float64 fix
  covered `abs_x`/`abs_y` but not the surface quads, which added the
  origin to float32 values and snapped every corner to 0.5 m in a UTM
  northing.

## 0.27.0

**Conservative resampling for `project.output_crs`**

- `advanced.netcdf.resampling: conservative | nearest` (legacy layout
  `crs.resampling`) chooses how voxel, wind and canopy netCDF reach the
  output grid. **The default is now `conservative`**; 0.26.0 used nearest
  neighbour.
- Conservative: each output cell is the area-weighted average of the PALM
  cells it overlaps, over air cells only, with exact overlap areas from
  vectorised polygon clipping (checked against shapely to 1e-15). PALM
  values are cell averages, so area means and totals are kept - the
  canopy's total leaf area to within float precision - and a cell under
  half air is NoData. The wind netCDF averages every column's own
  terrain-following sample; u/v are rotated after the remap.
- With `scipy` (now an optional requirement) the remap is a sparse matrix
  product, ~2 s per variable and record on a 1000 x 1000 x 60 cut; without
  it a numpy path gives the same sums about 4x slower. The air fraction is
  computed once per mask and reused across variables and records.

## 0.26.0

**Output in another CRS - `project.output_crs`, e.g. EPSG:4326**

- `project.output_crs` (legacy layout: `crs.output`) writes every product
  in that CRS instead of `input.crs`, for an ArcGIS scene that must match
  it exactly. `null`, the default, changes nothing.
- Vector layers - surfaces (GeoPackage, MultiPatch shapefile, File
  Geodatabase), wind points and `wind_3d` arrows - are transformed
  exactly, z untouched.
- Voxel, wind and canopy netCDF are resampled onto a regular grid in the
  output CRS, `(lat, lon)` in degrees for a geographic one, with the
  native cell size and nearest neighbour, so values are PALM's own and
  NoData edges stay sharp. No auxiliary coordinates, so the files remain
  valid voxel-layer sources.
- `u` and `v` are rotated from PALM's grid axes into the output CRS's
  east/north by the per-column meridian convergence (+0.45 deg at
  Prague), and `speed` / `dir_met` follow.

**Fix - absolute coordinates in float64**

- PALM stores x/y (and the surface `xs`/`ys`) as float32, and adding
  `origin_x`/`origin_y` kept them float32, which resolves a UTM northing
  only to 0.5 m. Every absolute y was rounded to the nearest half metre;
  most visibly, a short `wind_3d` arrow's direction was off by up to
  ~3 degrees against its own `u`/`v`. Coordinates are now float64.
  Outputs on a half-metre grid are unchanged; arrow tips move by up to
  0.25 m.

## 0.25.0

**Config layout, shared with palm_preproc and palm_postproc**

- `region` now holds the spatial window only, and the time window moves to
  its own `time:` section (`from`, `to`).
- `region.height_above_highest_surface` is now
  `region.height_above_surface`, matching `wind.heights_above_surface`;
  both measure from the surface below (terrain and rooftops).
- `advanced` is grouped into `units`, `grid`, `basic_state`, `netcdf`,
  `qgis`, `shapefile`, `records` and `time_axis` instead of one flat list.
- `celsius` is replaced by `advanced.units.temperature` (`K` or `C`), and
  **the default changes to `C`**: an air or surface temperature is wanted
  in degrees C. `advanced.units.potential_temperature` accepts only `K`
  and rejects `C`, since `theta` and `theta_surface` are kelvin-defined.
  `advanced.temperature_units` becomes `advanced.units.overrides`.
- Every pre-0.25 name still loads and is reported once at startup, as the
  pre-0.20 layout is. Log messages use the new names.

## 0.24.1

**Logging**

- Long warnings shortened to one line: the fact and the fix. The
  background (error magnitudes, why ArcGIS misreads a datum, why record
  indices differ between stages) moved into code comments; secondary
  numbers (fit residual, Exner profile, CRS string) moved to debug.
- `config:` messages are tagged `[config]`, PROJ repair messages `[proj]`.
- The final line reports the run time: `palm2gis finished OK (12.3s)`.
- The same style is now used by palm_preproc and palm_postproc.

## 0.24.0

**netCDF CRS recognised by ArcGIS Pro (WKID instead of "Custom")**

ArcGIS Pro reads CF grid_mapping parameters before any WKT attribute and
builds a nameless custom CRS from them (no name, EPSG code or datum in
CF). The `crs` variable of the voxel, wind and canopy netCDFs now holds
WKT only by default (`crs_wkt`, `spatial_ref`, `esri_pe_string`, new
`EPSG_code`), so ArcGIS reads `crs_wkt` and shows the EPSG WKID.
A CRS given as a PROJ string that pyproj identifies as an EPSG code is
written from that EPSG definition, so its WKT carries the authority too.
`advanced.netcdf_crs: cf` (legacy: `crs.netcdf_attributes: cf`) restores
the CF parameters. The WGS 84 datum-shift warning now fires only in `cf`
mode, the only one where ArcGIS assumes WGS 1984.

## 0.23.0

**3D wind speed in the voxel output**

`speed_3d` in `voxel.variables` (legacy layout: `voxel.derive_speed_3d:
true`) adds `sqrt(u^2 + v^2 + w^2)` in m s-1 from the components
destaggered to cell centres, NoData in terrain and buildings. Requires
`u`, `v`, `w` in the file; they are written only if also listed. The
components are destaggered once per record and shared.

## 0.22.0

**Derived `ta` / `t_surface` / `ah` use PALM's own basic state**

- The Exner function is now PALM's basic state, fixed at initialisation
  and linear in z: `Pi(z) = (surface_pressure/p0)^kappa - g z/(cp
  pt_surface)`. It replaces the integration over the current theta
  profile, which departed from PALM's Pi by ~0.3 K per km. Verified on
  holesovice_stern_adapt: `ta / theta` fits the line to < 0.0001 K at every
  timestep, while the dynamic driver's surface pressure moved by 8 hPa.
- `surface_pressure` and `pt_surface` are resolved per domain from what the
  run used: root domain - the dynamic driver's
  `surface_forcing_surface_pressure` (first value; `input.dynamic_driver`
  or `<job>_dynamic` next to the p3d), else its p3d; nested child - its
  p3d, else the parent `*_p3d`. `advanced.surface_pressure` (Pa) and the
  new `advanced.pt_surface` (K) override.
- When the 3D input holds both `ta` and `theta`, their ratio is fitted to
  confirm the basic state; resolved values off by more than 0.05 K are
  replaced by the fit, config values are kept with a warning.
- The lapse-rate warning is gone (it could not detect a wrong pressure).
  Derived variables carry `palm2gis_surface_pressure` /
  `palm2gis_pt_surface`.

**Fix: `read_p3d` dropped Fortran trailing-dot reals**

- `surface_pressure = 1000.`, `pt_surface = 285.`, `dt_data_output_av =
  600.` and the like were silently skipped, so palm2gis fell back to
  defaults (101325 Pa for holesovice_stern_adapt N02: t_surface ~1.1 K too
  warm).

**`t_surf` renamed to `t_surface`**

- The derived / copied surface skin temperature is written as `t_surface`,
  matching `theta_surface`. A file's own `t_surf` is still recognised as
  input. `t_surf` in `surfaces.variables` and the legacy key
  `surfaces.derive_t_surf` (now `derive_t_surface`) still work, with a
  warning.


**ArcGIS Pro voxel layer: CRS no longer "unsupported (0)"**

- `esri_pe_string` is now also written as a GLOBAL attribute, which is
  where the voxel layer reads the coordinate system from.
- `spatial_ref` and `crs_wkt` are ASCII WKT1 (GDAL flavour) instead of
  pyproj's WKT2. The WKT2 carried a non-ASCII degree sign, so it was stored
  as NC_STRING, and its `ENSEMBLE` datum node is WKT2-only; ArcGIS Pro
  parsed it into WKID 0.
- A CRS with no CF grid mapping (S-JTSK Krovak, EPSG:5514) no longer warns
  that ArcGIS cannot read it: the global `esri_pe_string` covers it.
  Applies to the voxel, wind and canopy NetCDF outputs.

**Variable and field descriptions**

- Every voxel variable gets a descriptive `long_name`, which ArcGIS Pro
  shows as the Description when the voxel layer is added. PALM writes only
  the bare name there (`theta`); unlisted variables fall back to PALM's
  own text. The wind grid NetCDF uses the same table.
- GeoPackage fields (surfaces, wind, wind_3d) carry an alias and a
  description in `gpkg_data_columns`.
- File Geodatabase fields carry an alias (written through GDAL's Arrow
  writer; needs `pyarrow` and GDAL >= 3.8, otherwise skipped). The
  multipatch shapefile cannot hold either.
- One table for all of it: `palm2gis/descriptions.py`.

**Regular time axis**

- Record times are snapped to the nominal output interval. PALM writes
  each record at the first model timestep at or after its target, so the
  times carry a per-record residue (600.4, 1200.9, ...); rounded, that gave
  599/601 s steps, which ArcGIS Pro reads as an irregular voxel time axis.
  The interval comes from the p3d or the file's own spacing; times more
  than 10 % of a step off any regular grid are left as written, with a
  warning, and so are gaps from missing records.

## 0.21.0

**Absolute humidity in the voxel output**

`ah` in `voxel.variables` (legacy layout: `voxel.derive_ah: true`) adds the
water vapour density in g/m3. PALM's own `ah` is copied if the file has
one; otherwise it is derived from `q` as `q * p / (Rd * Tv)`, with
`Tv = T (1 + 0.608 q)`, `T` from PALM's `ta` when present or from theta,
and `p` from the hydrostatic Exner profile used for `ta`. `q` is read in
kg/kg, or g/kg when its `units` say so, and a value above 0.05 kg/kg
warns. A file without `q` stops the stage before anything is written.

## 0.20.0

**New config layout, written for newcomers**

- Input files are named once in `input` (`static_driver`, `p3d`,
  `data_3d`, `surface_data`, `crs`) instead of per stage.
- `region` holds the window: `x: [from, to]`, `y`,
  `height_above_highest_surface`, `time_from`, `time_to`.
- Every output is its own block with a `file:` line. A filename produces
  it; `null` or a missing block skips it. Nothing is written that the
  config does not name, so `surfaces` no longer produces a `.shp` and a
  `.gdb` nobody asked for. `{name}` in a filename expands to
  `project.name`.
- Variables are plain lists: `voxel.variables: [u, v, w, theta, ta]`
  replaces `do_velocity` + `scalars` + `derive_ta`; `t_surf` in
  `surfaces.variables` replaces `derive_t_surf`.
- Rarely needed settings sit in `advanced`.
- Unknown or misspelt settings stop the run with a suggestion, and a
  legacy block in a new-layout file says where its keys went.
- For a new-layout config, log and error messages use the new setting
  names.

Configs in the earlier layout still load unchanged. `template.yaml` and
the project configs are rewritten in the new layout.

**Fixed**

- `wind` no longer requires the GeoPackage (`file_to`) when only the
  gridded NetCDF (`grid_to`) is wanted.
- Two outputs configured on the same path are rejected. A wind grid named
  like the voxel NetCDF used to replace it, and the run reported success.
- Wind samples above the input file's top level (a vertically cut file,
  or a large height over a tall building) are NoData. The index was
  clipped to the top level, so they carried wind from another height.
- `voxel` with only `ta` (or `derive_ta` and nothing else) is accepted.
- A surface variable missing from the file is reported before any output
  is written, naming what the file holds, instead of a bare `KeyError`.
- The canopy NetCDF no longer carries a `coordinates` attribute, which
  ArcGIS rejects as auxiliary coordinates.
- Toggling `qgis_styles` / `qgis_styles_3d` rewrites the GeoPackages whose
  embedded styles it controls.
- In the new layout, values of the wrong type are rejected with the
  setting's name: a quoted `'false'` (which Python reads as true), a bare
  name where a list is expected (which was split into single letters),
  `every_nth_column: 0` (a division by zero at run time), a duplicated
  variable, and an output filename with the wrong extension (a `.gdb`
  without the extension failed only after the other surface layers were
  written).

The surfaces and canopy outputs gained an explicit-filename setting, so
their recorded config hash changes and existing outputs are rewritten once
on the first run.

## 0.19.0

**Removed: top-view raster and mesh NetCDF, walls-only GeoPackage, LAI and
canopy height rasters**

- `surfaces.write_topview_raster` (`<prefix><var>_topview.tif`),
  `surfaces.write_topview_netcdf` (`<prefix>surface_2d.nc`),
  `surfaces.write_walls_gpkg` (`<prefix>walls.gpkg`, a strict subset of
  the all-elements layer) and `surfaces.wall_lines` (the `<layer>_2d`
  plan-view traces).
- `canopy.write_lai`, `canopy.write_canopy_height` and
  `canopy.lad_threshold`.

A config that still sets one of these loads; a key set to `true` warns
that its output is no longer produced. `canopy.write_volume` now defaults
to `true`, since the LAD volume is the stage's only output.

Also: the dry-run plan now lists the MultiPatch, File Geodatabase and wind
grid outputs, and `diagnose.py` no longer crashes on string columns.

## 0.18.1

**Fixed: the wind grid crashed under a subdomain cut**

`_wind_netcdf` sliced `grid.x_stat` / `grid.y_stat` by `[nx0:nxmax]`, but
those arrays are ALREADY the cut subdomain. With `bounds.x0: 100,
xmax: 300` a 200-element array became 100 and was then indexed to 199:
`index 100 is out of bounds for axis 0 with size 100`. Introduced in
0.17.0 with the gridded wind output.

The self-test fixture had no horizontal cut, so `nx0 = 0` and
`nxmax = NX` made every coordinate-slicing mistake a no-op. It now runs
the wind stage under a cut and cross-checks the grid's geolocation
against the independently computed point layer.

## 0.18.0

**`surfaces.derive_ta` renamed to `surfaces.derive_t_surf`**

The old name claimed the wrong quantity and the wrong medium. It derives
`t_surf`, a SURFACE skin temperature, from the surface potential
temperature — while `ta` in PALM is the *true air temperature*, an
atmospheric field. Worse, it sat next to `voxel.derive_ta`, which does
genuinely derive air temperature, so the same key name meant two different
things in two stages.

`voxel.derive_ta` is unchanged and correct. The old `surfaces.derive_ta`
still loads and warns, so existing job configs keep working.

## 0.17.0

**Two wrong numbers, both of which looked right**

- **Temperature scale is read from `units`, not guessed from the variable
  name.** PALM writes `ta` and `ta_2m*` in degrees Celsius while `theta`,
  `tsurf*` and `t_surf*` are kelvin. Subtracting 273.15 by name produced a
  voxel layer reading -253 degC. `celsius` now selects the OUTPUT scale and
  conversion runs only when source and target differ, so an already-Celsius
  variable is left alone. PALM's truncated `"degree_"` is recognised. An
  unrecognised unit **raises** rather than being guessed — `temperature_units`
  is the override.
- **`theta` is exempt from `celsius`.** Potential temperature is a
  kelvin-defined quantity; it no longer gets relabelled `degC`.
- **Every output z is now height above sea level.** `origin_z` was read and
  never used, so voxels, LAD, surface quads and wind arrows sat `origin_z`
  metres too low while x and y were already absolute — 175 m for the
  Holesovice domain. **This moves every existing 3D layer vertically**; saved
  ArcGIS Pro projects will see things jump. `domain.origin_z` overrides the
  static driver, and a run whose `origin_z` is 0 now warns.
  The Exner profile keeps a separate RELATIVE z: `surface_pressure` is
  defined at the model's z = 0, so absolute heights there would have traded
  a geometry error for a temperature one.

**New products**

- **`<prefix>surfaces.shp`** — ESRI MultiPatch (shape type 31), ArcGIS's
  native 3D geometry type. One file, all orientations, `orient` as the
  discriminator. DBF caps field names at 10 characters (reported, never
  truncated silently) and has no datetime, so `time` is a deliberate ISO
  string; `azimuth` is omitted because shapefiles have no numeric NULL.
  `surfaces.multipatch_split` splits into one file per timestep past 2 GB.
- **`<prefix>surfaces.gdb`** — File Geodatabase with `surfaces` and `walls`
  feature classes as PolygonZ. Keeps real datetimes, full-length field names
  and NULLs; nothing is lost relative to the GeoPackage.
- **`<wind.grid_to>.nc`** — gridded `(time, height, y, x)` with `u`, `v`,
  `w`, `speed` and `dir_met` for ArcGIS Pro's flow / vector-field renderers.
  Both renderer pairings are written so neither needs a regenerated file.
  `height` is terrain-following AGL and deliberately carries no CF
  `standard_name`, which would assert an elevation it does not have.
  `wind.grid_stride` is independent of `wind.stride`.

**ArcGIS conformance**

- No CF `coordinates` attribute on the netCDF outputs. It declares auxiliary
  coordinates, and Esri accepts only netCDF with no auxiliary variables as a
  voxel source.
- The voxel stage checks that z is regularly spaced and names `drop_k0` /
  `bounds.z0` when it is not — an ArcGIS voxel layer requires it.
- `write_crs_var` warns when `to_cf()` yields no `grid_mapping_name` (Krovak
  / S-JTSK, which pyproj cannot express in CF) and when the datum is not
  WGS 84, since Esri assumes WGS 1984 for netCDF regardless.
- `azimuth` is NULL rather than -9999 in the GeoPackage and geodatabase.

**Reading palm_postproc output**

- The raw-input guard no longer treats "temperature in degC" as proof of
  `coord` output for `ta*` — PALM writes those in Celsius natively, so the
  old rule was one variable away from rejecting valid raw files. Only
  kelvin-defined variables testify now, and the unit lists come from
  `thermo.py` instead of a second copy that lacked `degree_c`.
- A file stamped `palm_postproc_stage = "join"` satisfies the guard outright.
- `bounds.zmax` resolves against the FILE's own z axis rather than `nz`/`dz`.
  The same config previously gave 19 m from `OUTPUT_splitvar` and 11 m from
  `OUTPUT_splitz`, silently. Pre-cut files now say so.
- Missing variables produce a readable error naming what the file holds and
  why a splitvar file cannot satisfy a multi-variable stage, instead of a
  bare `KeyError: 'u'`. Mismatched `zu_3d`/`zw_3d` lengths are caught before
  numpy raises a boolean-index error.

**Fixed**

- `test.py` died with an `IndexError` in the canopy verification, so the
  self-test could not certify an environment. It reduced the LAD volume over
  the wrong axes, assuming a 3D array where the variable is 4D.
- `prepare_output` raised `Is a directory` on a File Geodatabase.
- The test fixture used `origin_z = 0`, which is precisely why the vertical
  misalignment never failed a test. It is now 175 m, and the suite covers
  the units, height, multipatch, geodatabase and wind-grid regressions.

## 0.16.0

**Wind in 3D**

- New `wind_3d` layer in the wind GeoPackage: LineStringZ arrows at the
  TRUE sample height (local surface + `height_agl`). The point layer holds
  2D geometry with the height as an attribute only, so in a 3D scene every
  level collapsed onto the ground and the 2 m and 10 m samples sat exactly
  on top of each other. Both layers are written - a line layer reads badly
  from directly above, a flat point layer reads badly in a scene.
- `wind.write_lines_3d` (default false), `wind.arrow_scale` (metres per
  m/s) and `wind.include_w` (tilt with vertical velocity, default false).
  `speed` and `dir_met` stay HORIZONTAL whether or not w is included, so
  the two layers stay comparable; with `include_w` the `w` value is also
  written as a field.

**Canopy volume**

- `lad_3d.nc` gained a length-1 time dimension, so it stays visible while
  a scene animates the voxel layer instead of dropping out as soon as the
  time slider moves. The timestamp is the start of the converted window
  (`bounds.time_from`, else `origin_time`), resolved without opening a 3D
  output file, so the canopy stage stays independent of the voxel stage.
- `bad` (basal area density - branches and trunks) is written as a second
  variable in the SAME file when the static driver has it, since ArcGIS
  voxel layers carry several variables. Optional and often absent, so its
  absence is silent. Adding the woody part is what makes a 3D canopy read
  as trees rather than floating crowns.
- `lad` is therefore now `(time, z, y, x)`, not `(z, y, x)` - external
  scripts indexing the file directly need the extra leading axis.

**QGIS styles**

- Vector styles gained a graduated colour ramp over the first output
  variable, spanning the whole animation (the range is accumulated as the
  timesteps are written, with no second pass). Until now GeoPackage layers
  carried only temporal settings and opened in a flat default colour.
- The polygon layer and its 2D trace layer share ONE ramp definition over
  the same variable and range, so plan view and 3D scene agree.
- A `<layer3DRenderer>` block clamps geometry to absolute height, so walls
  and wind arrows keep their Z in a scene instead of being draped on the
  terrain. New `qgis_styles_3d` (default true) turns just that block off:
  the 3D symbol schema has moved between QGIS releases more than the rest
  of the QML, and the 2D style and temporal settings are unaffected by it.

**Documentation**

- `template.yaml` now says which of the four surface products duplicate
  each other - `write_walls_gpkg` is a strict subset of
  `write_all_elements_gpkg` - so the redundant ones can be turned off
  deliberately. No defaults changed.

## 0.15.0

**Usability**

- Rewrote `template.yaml` in the palmmeteo style: every option is listed
  but COMMENTED OUT at its default, so what is uncommented is exactly what
  a project has to decide. 314 lines down to 176. The long explanations
  move to a separate guide; the template keeps only the file map, the time
  window forms, and the traps that cost a run (the quoted clock time, the
  hPa/Pa split on surface_pressure).

**Correctness**

- A config section whose every option is commented out parses as None -
  `bounds:` with nothing under it - and `_deep_merge` took that literally,
  replacing the whole section with null and failing downstream on
  NoneType. It now means "leave this section at its defaults", which is
  the only sensible reading and the one the new template relies on.

## 0.14.0

**Usability**

- Made it clear which PALM file each setting wants. `file_from` appears in
  four stages that read THREE different products - the 3D output for voxel
  and wind, the surface output for surfaces, the static driver for canopy -
  and one key name gave no hint of that. The template opens with a table
  mapping every setting to its file, each `file_from` says which product it
  needs and how to recognise it, and the README carries the same table.
- Stages now verify the product at start, by DIMENSIONS rather than by
  filename, so a renamed or joined file is judged on what it holds. Pointing
  surfaces at the 3D output used to fail deep inside the stage with a
  missing-variable error; it now stops immediately:

      [surfaces] this looks like the 3D output file, but the surfaces stage
      needs the surface output (SURFACE_DATA_NETCDF*) - unstructured surface
      elements listed along the s dimension.
        Given: OUTPUT/DATA_3D_NETCDF_N02
        Set surfaces.file_from to your surface output file. ...

  An unrecognised file is passed through to the stage as before, so nothing
  unusual is blocked.

## 0.13.1

**Correctness**

- `bounds.time_to` is now genuinely inclusive. PALM writes output at the
  first model timestep AT OR AFTER the target, so record times carry a
  residue - the prague_center files hold 600.73, 1200.73, ... A record
  nominally at 16:00 is really at 16:00:00.73, and the exact comparison
  dropped it, costing the last record of every window in every stage.
  Records are matched with a tolerance of half the file's own spacing
  (capped at 60 s), so the residue cannot cost a record while the next one
  stays out.

**Diagnostics**

- The voxel ta line reported `+nan K` for the lowest level whenever that
  level lay entirely inside terrain, which is normal for a coarse domain
  where the first output levels sit below the terrain across the whole
  cut. The offset is now reported from the gap-filled profile the
  integration actually used, and the buried levels are counted and named
  with the height of the lowest level holding air. Nothing was wrong with
  the data: `exner_profile` already interpolated those gaps.
- An all-terrain z-cut now says so instead of reporting that no valid
  potential temperature was found.

## 0.13.0

**Correctness**

- `surface_pressure` is read from the `_p3d` namelist instead of defaulting
  to a hardcoded 101325 Pa. That constant is the standard atmosphere at SEA
  LEVEL; the Prague domains sit near 200 m, some 20 hPa lower, so every
  derived `ta` / `t_surf` came out about 1.7 K too warm - a uniform offset
  that nothing in the output could reveal. PALM gives the key in
  HECTOPASCALS and it is converted to Pa here. A value set in the config is
  in Pa and still wins; the standard-atmosphere fallback applies only when
  neither source has it, and now says so. A namelist value above 2000 is
  taken as Pa with a warning, since PALM itself would have read it as hPa.
- `surface_pressure` joined the state hash for the voxel and surfaces
  stages, so changing it invalidates the products carrying derived
  temperatures. Previously a rerun kept them.

## 0.12.1

**Correctness**

- `exner_profile` anchored the Exner function at the LOWEST OUTPUT LEVEL
  rather than at z = 0, where `surface_pressure` actually applies. A
  bounds z-cut therefore shifted the whole derived-ta column by
  g/cp * z[0]: 0.04 K for a cut starting at 4 m, but 1 K for one starting
  at 100 m. The profile now descends from z = 0 to the first output level.

**Diagnostics**

- The voxel ta derivation says what it does to the numbers instead of
  reporting the Exner function:

      before: [voxel] Exner 1.00377..1.00227 over z 4..48 m
              (p_s = 101325 Pa): ta - theta = +1.11..+0.67 K
      after:  [voxel] deriving ta from theta: ta comes out 1.08 K warmer
              at z = 4 m, 0.65 K warmer at 48 m.

  The Exner values, the decay rate and p_surface moved to debug.
- Warn when the theta -> ta offset does not decay at the dry adiabatic
  rate. theta * dPi/dz = -g/cp holds whatever the stratification, so a
  departure means `surface_pressure` or the height axis is wrong - the
  kind of error that otherwise produces plausible-looking temperatures.
- `test.py` gained a check that the Exner profile is anchored at z = 0.

## 0.12.0

**Correctness**

- The timestep window can now be given in TIME
  (`bounds.time_from` / `bounds.time_to`) instead of record indices.
  `skip_times` / `n_times` count records, and a record is not the same
  amount of time in every file: PALM keeps separate output intervals for
  3D and surface output, so a run whose 3D file holds 10-minute records
  and whose surface file holds hourly ones gave

      [surfaces] records 18..21 of 24 selected     -> 18-21 h into the run
      [voxel]    records 18..21 of 144 selected    ->  3-3.5 h into the run

  from one config - two stages converting completely different periods,
  with nothing in the log to say so. Each stage now resolves the same
  window against its own time axis. Both ends are inclusive; either may be
  left null. Accepted: seconds since `origin_time` (`64800`), an offset
  with a unit (`"18h"`, `"90min"`), an absolute timestamp
  (`"2023-08-24 13:00:00"`), or a quoted clock time (`"13:00"`, resolved
  to its first occurrence at or after `origin_time`, so a window crossing
  midnight works).
- `select_times` returned a COMPACTED time array when fill records sat in
  the middle of a file, while the record indices it returned alongside
  index the data arrays. Every label after such a gap was therefore taken
  from the wrong record. Times are now returned full length and aligned
  with the file's record dimension, with NaN in the fill slots, and those
  records are excluded from the selection.

**Diagnostics**

- The selection line now reports the period, not just the indices:
  `[voxel] records 107..125 of 144 selected (2023-08-24 13:00:00 .. 2023-08-24 16:00:00).`
- When two stages are selected by record index and land on windows that do
  not overlap at all, the run warns and points at `time_from`/`time_to` -
  the case above would have been caught immediately.
- An unquoted clock time (`time_from: 13:00`) is rejected at config load.
  YAML 1.1 resolves it as the sexagesimal number 780, which would have
  been read as an offset in seconds; nothing downstream could tell it from
  a genuine number.
- A window that falls outside a file now says what the file actually
  covers instead of only reporting that nothing was selected.
- Malformed `time_from`/`time_to` values fail at config load rather than
  part-way through the first stage.

**Housekeeping**

- Removed stale duplicates of `config.py`, `pipeline.py` and `state.py`
  that were sitting unused (and unimportable) under `palm2gis/steps/`.

## 0.11.1

**Correctness**

- The `_p3d` parser read nothing from lines holding more than one
  assignment. PALM namelists routinely pack them, e.g.

      nx = 511, ny = 607, nz = 512,
      dx = 1.0, dy = 1.0, dz = 1.0,

  and 0.7.0 anchored the pattern to whole lines when it was generalised
  from six fixed keys to every setting - so those two lines matched
  nothing and a run with a valid namelist failed with "nz/dz not found in
  p3d and not set in config". Assignments are now matched wherever they
  occur.
- Comments are stripped before parsing, so the descriptive header PALM
  writes (`!-- Grid: ... (nx=511, ny=607, nz=512)`) cannot override the
  real settings, and the first occurrence of a key wins.

## 0.11.0

**Correctness**

- `Config.atomic_output()` was called by the voxel stage but never
  existed, so `stage voxel failed: 'Config' object has no attribute
  'atomic_output'` on every run - the stage could not complete at all, and
  `test.py` failed at the first check. Implemented as intended: the output
  is written to a `.partial` file in the destination directory and moved
  into place only on success, so an interrupted or failing run leaves no
  truncated file behind for the existence-based skip logic to keep.
- `--version` required `-c/--config` to be given as well, so it could
  never be used on its own. It is now argparse's own version action and
  exits immediately.

**Features**

- New `canopy` stage, the last part of `paraview_vis` that had no
  counterpart here. PALM stores `lad` on `zlad` - height ABOVE THE LOCAL
  TERRAIN - and the stage serves it three ways:
  - `<prefix>lai.tif`, LAD integrated over the column (leaf area index);
  - `<prefix>canopy_height.tif`, the highest level above `lad_threshold`
    in metres above the local terrain. Derived from LAD itself, so unlike
    a buildings-based height it works on static drivers that leave
    `buildings_2d` empty;
  - `<prefix>lad_3d.nc` (optional), LAD lifted onto absolute heights - the
    ArcGIS voxel / QGIS mesh equivalent of what paraview_vis rendered in
    ParaView. Respects the `bounds` z-cut, which the original ignored.
- The original `tree_gen.py` used `np.int`, removed in NumPy 1.24, so it
  raises AttributeError on any current install; the per-column Python loop
  over the whole domain is replaced by a vectorised lift.

**Tests**

- The synthetic dataset gains a canopy block on sloping terrain, and
  checks that LAI equals LAD x depth, that the canopy height matches, that
  the volume holds every canopy cell, and that the terrain lift spreads
  one canopy over several absolute levels - which is the whole point of
  the lift and what a naive copy would get wrong.

## 0.10.0

**Logging**

- The startup version line is no longer printed twice on the terminal when
  the default log file is attached (it is emitted to the file handler alone
  via `emit_to_file_only()`).

**Correctness**

- Wall geometry and wall labels now agree. `_element_quad` decided a wall's
  axis with `az in (0.0, 180.0)` (exact float equality) while
  `_orientation` used `round(az, 1)`, so an azimuth of 179.99999 was
  labelled `wall_S` but given an x-normal quad - a polygon rotated 90
  degrees from its own label, in the layer used to attribute wall
  temperatures. Both now go through one tolerance-based `_wall_facing()`.

**Breaking**

- `bounds.n_times` is a COUNT of records, not the exclusive END index. It
  was passed straight to `range(skip_times, n_times)`, so `skip_times: 10`
  with `n_times: 5` selected nothing at all and the error message had to
  explain that n_times must exceed skip_times. The name said count, the
  code meant end index. Behaviour is unchanged when `skip_times` is 0 or
  `n_times` is left at its default; it differs only in the case that used
  to misbehave. Set `bounds.time_end` for the old meaning explicitly.

**Performance and memory**

- GeoPackages are written one timestep at a time (first `mode="w"`, then
  appended) instead of building every frame in a list and concatenating.
  Peak memory was elements x timesteps, so the "this will hold N rows"
  warning only fired after the memory had already been committed; it is
  now one timestep regardless of how many are selected. Applies to the
  surface element, wall and wind layers.

- `_topview_raster` selects the topmost element per cell with a
  sort-and-take-last instead of a Python loop over every upward surface
  element - millions of iterations on a real domain, and the dominant cost
  of the stage. Verified to give identical results, including ties.

**Features**

- Config-change detection. The skip used to be by file existence alone, so
  editing `bounds`, `celsius`, a variable list or the wind heights and
  rerunning silently kept the old outputs - the README had to warn about
  it and tell you to pass `--overwrite`. A `.palm2gis_state.json` sidecar
  in the output directory now records which config produced each file, and
  a file whose recorded hash differs is rewritten. Only the settings a
  stage actually reads go into its hash, so a wind edit does not
  invalidate the surface rasters. A file with no record is left alone, so
  an existing output directory is not wiped on the first run after
  upgrading. `--ignore-state` restores the old behaviour.

- Provenance on every output. A `<name>.palm2gis.json` sidecar records the
  version, config path, config hash, project, stage, source file, bounds
  and command line. GeoTIFFs also carry it in their own metadata tags
  (visible in `gdalinfo` and QGIS layer properties, and it survives being
  copied elsewhere); NetCDF outputs get global attributes plus a CF-style
  `history` line appended to any existing history. Only files this run
  actually wrote are stamped, so a rerun still leaves untouched outputs
  untouched.

- `--log-file PATH` appends the full log to a file, uncoloured and always
  dated. Defaults to `<output_dir>/palm2gis.log`; `--log-file ''` opts out.

- `--version` prints the version and exits. The version is now logged in
  the startup banner instead of only at DEBUG level.

- Added `LICENSE` (MIT).

**Tests**

- `test.py` gains checks for config-change detection (a wind edit rewrites
  the wind layer, leaves the voxel output alone, and the rewritten file
  reflects the new setting; `--ignore-state` suppresses it) and exact
  GeoPackage row counts, which is what would catch a botched incremental
  append duplicating or dropping a timestep.

## 0.9.0

**Features**

- New top-level option `celsius` (default `false`): temperature variables
  (`theta*`, `tsurf*`/`t_surf*`, `ta*`) are written in degrees Celsius in
  every product - voxel NetCDF, top-view GeoTIFF and mesh NetCDF, and the
  GeoPackage element layers. Conversion is applied at write time only: the
  Exner/`ta` derivation still runs in kelvin, NoData cells keep their
  -9999 fill value, and the NetCDF `units` attributes are set to `degC`.
- Raw-input guard: each stage now rejects, at start and with an
  explanation, an input file that appears to be `palm_postproc` `coord`
  output (absolute projected coordinates or Celsius temperatures).
  palm2gis and palm_postproc are parallel branches after `join`, not a
  chain - feeding `coord` output in would apply `origin_x`/`origin_y` a
  second time and break the kelvin-based `ta` derivation. Detection uses
  three independent signals: `standard_name = projection_x_coordinate` on
  `x`, an `x[0]` far beyond the local domain extent, or a temperature
  variable already in degrees C.

## 0.8.0

**Naming (breaking)**

- The derived surface temperature is `t_surf`, not `ta_surface`, matching
  PALM's own naming: `t_surf` is the actual surface (skin) temperature,
  `theta_surface` / `theta_surf` the surface POTENTIAL temperature. Both
  spellings of the potential form are accepted, and a listed variable
  missing under one spelling is substituted from the other with a warning.
- The derived volume variable is `ta`, not `ta_derived`. A derived field
  carries `derived_from = "theta"` and an explanatory `comment`, so it is
  never mistaken for the model's own output.

**Features**

- `derive_ta` now ENSURES the actual temperature rather than always
  computing it: if the source file already holds `ta` (volume) or `t_surf`
  (surface), PALM's own - exact - value is used, and the reconstruction
  runs only when it is absent. The run says which happened.
- The surface stage reads the file header before choosing output names, so
  the decision is made against what the file actually contains.

## 0.7.1

**Correctness**

- `surfaces.derive_ta` produced `ta_surface` only in the GeoPackage
  element layers; the top-view GeoTIFF and the mesh NetCDF still held the
  potential temperature alone. All three products now share one variable
  list (`output_vars`), so a derived field can no longer be present in one
  and missing from another. `<prefix>ta_surface_topview.tif` appears
  alongside the theta raster, and `ta_surface` alongside `theta_surface`
  in the mesh NetCDF.
- Derived values are computed only where the source is valid, so NoData
  cells stay NoData instead of being scaled.

## 0.7.0

**Features**

- Time parameters are read from the files themselves. When a file's `time`
  variable is unusable, the output interval is taken from the `_p3d`
  namelist - `dt_dosurf_av` / `dt_dosurf` for surface output,
  `dt_data_output_av` / `dt_data_output` for 3D, each with its matching
  `skip_time_*` - and the first record is placed one interval in. PALM
  keeps these settings SEPARATE per product, so a run with a 10-minute 3D
  file and an hourly surface file is now handled correctly with no manual
  configuration. The averaged keys are preferred for files whose name
  marks them as averaged. The run reports which key it used.
- `bounds.time_step` / `bounds.time_start` become overrides rather than
  requirements, needed only when there is no p3d or the namelist is wrong.
- The p3d parser now reads every scalar numeric setting in the namelist,
  not just nx/ny/nz/dx/dy/dz.

## 0.6.0

**Features**

- New `palm2gis.steps.thermo`, and `voxel.derive_ta` / `surfaces.derive_ta`:
  actual air temperature from PALM's potential temperature, `T = theta *
  Pi`. The Exner function is integrated hydrostatically up the column
  (`dPi/dz = -g/(cp*theta)`, exact for dry air) from the new
  `surface_pressure` setting, using the horizontally averaged theta
  profile from the data. The voxel stage adds a `ta_derived` variable; the
  surface element layers gain a `ta_*` column beside every `theta_*` one,
  evaluated at each face's own height.
- PALM's `p` output is the PERTURBATION pressure (order tens of Pa) and is
  deliberately NOT used as absolute pressure; its true effect on T is
  about 0.02 K.
- The self-test checks the thermodynamics analytically: with theta
  constant the derived temperature must fall at exactly g/cp
  (9.761 K/km), and the Exner function must be 1 at the reference
  pressure.

## 0.5.0

**Features**

- `surfaces.write_topview_netcdf` (default true): the top-view fields are
  also written as a CF NetCDF, `<prefix>surface_2d.nc`, which QGIS opens
  as a MESH layer. MDAL reads the CF time axis natively, so the Temporal
  Controller works with no style sidecar and no band-to-time mapping -
  the reliable route for animation in QGIS, where the GeoTIFF per-band
  temporal mode proved fragile. All variables share the file as separate
  dataset groups.

**Correctness**

- Raster QML band timestamps now carry an explicit UTC marker. QGIS writes
  per-band ranges without a timezone (unlike its other temporal modes), so
  a naive string is read back as LOCAL time while the map range is UTC -
  shifting every band by the local offset and potentially rendering
  nothing.
- The raster QML no longer contains a renderer. The pseudocolour block it
  used to write was incomplete (empty colour ramp, NaN classification
  bounds) and could leave the layer blank; QGIS's own default stretch is a
  better starting point.

## 0.4.2

**Correctness**

- New `palm2gis.proj_env`: environments that mix conda and pip can end up
  with GDAL linked against one PROJ and resolving its database from
  another ("proj.db contains DATABASE.LAYOUT.VERSION.MINOR = 4 whereas a
  number >= 6 is expected"). The only visible symptom is that every raster
  is written WITHOUT a CRS. palm2gis now probes PROJ at startup and, when
  it is broken, repoints GDAL's search path at a matching database
  (rasterio's bundled copy, or pyproj's) for the duration of the run.
  Nothing on disk or outside the process is changed, and the run reports
  both the workaround and the permanent fix.
- `test.py` performs the same check before its own assertions, so a broken
  environment no longer produces a confusing CRS failure.

## 0.4.1

**Correctness**

- The raster CRS fallback never triggered: a CRS that merely *constructs*
  was accepted, but on installations with a stale or mismatched PROJ
  database a PROJ-string CRS builds fine and still cannot be encoded into
  a GeoTIFF, so the file was written unreferenced and the fallback was
  never reached. Candidates are now validated (explicit WKT first, which
  needs no proj.db lookup), and a raster that still lands without a CRS is
  REPAIRED in place by reopening it and trying the remaining candidates.
  Only if all of them fail does the run warn.
- `test.py` reads GeoPackages with an explicit `layer=`, since the
  embedded QGIS style makes them multi-layer files (pyogrio warned about
  the ambiguity). Same applies to your own scripts - see the README.

## 0.4.0

**Features**

- `qgis_styles` (default true): every layer is written with a QGIS `.qml`
  style sidecar, and GeoPackages additionally carry the style in their own
  `layer_styles` table. QGIS applies both automatically when a layer is
  added, so no Temporal tab work is needed:
  - multiband rasters arrive with every band mapped to its own time range
    (`FixedRangePerBand`, QGIS 3.38+), derived from the band timestamps;
  - vector layers arrive with the `time` field registered and a feature
    duration equal to the median output interval, so an hourly layer stays
    visible for the whole hour instead of a single instant;
  - rasters also get a pseudocolour renderer so the first view is not grey.
  Older QGIS versions ignore the temporal block and open the layer untimed;
  ArcGIS ignores the sidecars entirely.
- The XML follows QgsRasterLayerTemporalProperties::writeXml and
  QgsVectorLayerTemporalProperties::writeXml from the QGIS sources.

## 0.3.0

**Features**

- `surfaces.write_all_elements_gpkg`: EVERY surface element of the static
  driver geometry in one GeoPackage - ground, roofs and all four wall
  orientations - as PolygonZ carrying the configured variables. The
  existing products are selective (the raster keeps only the topmost face
  per column, the walls layer only the vertical faces); this is the
  complete surface picture, meant for 3D scenes where a whole block's
  roofs and wall facings are shown at once.
- New columns on the element layers: `orient` (`up`, `down`, `wall_N`,
  `wall_E`, `wall_S`, `wall_W`) for symbology and filtering, `z` (absolute
  face height) and `z_agl` (height above that column's terrain), which
  separates roofs from ground even when `buildings_2d` is empty.
- `surfaces.layer_name` overrides the layer name inside the GeoPackage.
- The run reports the orientation breakdown of what it wrote, and warns
  when a layer would exceed two million rows.

## 0.2.3

**Correctness**

- The top-view GeoTIFF could be written WITHOUT a CRS on installations
  where GDAL silently rejects a pyproj CRS object (typically a stale
  `proj.db`). The CRS is now handed to rasterio as the literal config
  string, falling back to explicit WKT, and the file is reopened after
  writing to confirm - a missing CRS is reported instead of shipping an
  unreferenced raster.
- A static driver that describes buildings only in 3D
  (`building_id` / `building_surface_level`) leaves `buildings_2d` entirely
  at its fill value. The local surface is then bare terrain, so
  `wind.heights_agl` references the ground even on rooftops; this is now
  warned about rather than passing silently.
- `origin_z` is read from the static driver (the voxel z axis is height
  above the domain base; add `origin_z` for metres above sea level).

## 0.2.2

**Logging**

- Output paths are logged relative to `project.output_dir`, which is itself
  logged once per run - the full absolute path no longer repeats on every
  line.
- One line per product instead of two: `[voxel] wrote x_voxel.nc: 29 x 46 x
  200 x 200 (t,z,y,x), u, v, w, ta`, `[wind] wrote x_wind.gpkg: 2500 pts x 2
  heights x 29 times (stride 4)`.
- The static-driver summary is two lines instead of three, and the
  fill-value warnings are one line each.
- The record-selection line appears only when the window is actually a
  subset; selecting every record is a debug detail. The version banner
  moved to debug as well.
- Everything removed from the default output is still available under `-v`.

## 0.2.1

**Correctness**

- A time variable left at its `_FillValue` (~1e36) throughout - as some PALM
  surface files are written - is no longer passed on as seconds. Doing so
  crashed the stage with "Python int too large to convert to C int" when
  building timestamps (1e36 s is ~3e29 years).
- Such files now degrade gracefully: raster bands are labelled `record N`,
  the GeoPackages carry an empty `time` field plus a new `rec` (record
  index) column that can still drive animation and filtering, and the voxel
  time axis falls back to record indices with a warning.
- New `bounds.time_step` / `bounds.time_start` reconstruct real timestamps
  for such a file from its known output interval
  (`time_start + n * time_step`).
- `rec` is written to the walls and wind GeoPackages in all cases, so a
  layer can be stepped through by record regardless of the time situation.

## 0.2.0

**Features**

- `project.overwrite` (and the `--overwrite` flag), following the
  `palm_preproc` convention: by default an output file that already exists
  is KEPT and its product skipped, so a rerun only fills in what is
  missing - delete one GeoTIFF and rerun to regenerate just that one. With
  overwrite on, every output is regenerated and the run logs a warning.
  The check is per product, not per stage, so the `surfaces` stage refills
  a single missing raster without rewriting the others, and skips opening
  the surface file at all when there is nothing to write.
- Existing files are REMOVED before being rewritten. GDAL appends to an
  existing GeoPackage layer rather than replacing it, which would silently
  duplicate every feature on each rerun.
- `--dry-run` now reports the overwrite setting and, for every output file,
  whether it would be kept, written, or replaced.

## 0.1.2

**Correctness**

- Time selection is now per file and fill-aware. PALM pads unwritten records
  at the end of a file with the time variable's `_FillValue` (a large
  integer - the same quirk the ParaView guide warns about for the last
  timestep); trailing fill records are dropped, and a file whose time
  variable is fill/masked throughout falls back to its raw values with a
  warning instead of selecting nothing.
- Different output files of the same run hold different numbers of records
  (3D and surface output use separate intervals), so `bounds.n_times` is
  clamped per file and the selected window is logged per stage
  (`[surfaces] 3 of 3 records selected (indices 0..2)`).
- When the window really is empty, the error now reports what the file
  contains and which setting to change, instead of "check bounds.skip_times
  / n_times".

## 0.1.1

**Correctness**

- `voxel`/`wind`: destaggering now handles real PALM 3D-output files, where
  the staggered dimensions `xu`/`yv`/`zw_3d` have the **same length** as
  `x`/`y`/`zu_3d` (the outermost face is not stored). Previously, when the
  `bounds` cut reached the domain edge, the staggered slice came back one
  face short and the stage failed with a boolean-index shape mismatch
  ("size of axis is N but size of corresponding boolean axis is N+1"). The
  last available face is now reused for the edge half-cell (zero-gradient
  assumption), and the idealised one-point-longer convention keeps working
  unchanged.
- `test.py`: the synthetic 3D file now uses the real PALM same-length
  staggered-dimension convention, so the self-test exercises exactly the
  case above.

## 0.1.0

Initial release — GIS-oriented re-implementation of the `paraview_vis`
pipeline for ArcGIS Pro / QGIS targets.

**Stages**

- `voxel`: destaggered 3D output as a CF-compliant NetCDF for the ArcGIS Pro
  Voxel Layer — `(time, z, y, x)`, absolute projected coordinates, `crs`
  grid-mapping variable with an Esri PE string, CF time from `origin_time`,
  terrain/building cells as NoData, optional `drop_k0` for uniform vertical
  spacing.
- `surfaces`: topmost upward-facing element per column rasterised into one
  multiband GeoTIFF per variable (band = timestep, timestamp in the band
  description); wall elements as vertical PolygonZ quads in a time-enabled
  GeoPackage.
- `wind`: wind vector point layer (`u`, `v`, `speed`, `dir_met`) sampled at
  heights above the local surface (terrain + buildings), thinnable by
  `stride`.

**Correctness**

- Destaggering fixed relative to the original `operation_3d.py`, which
  averaged each staggered component with the **domain-edge** slice
  (`var[..., -1:]` broadcast) instead of the neighbouring face
  (`var[..., :-1]`).
- The `_p3d` parser matches `key = value` pairs with a regex instead of
  whitespace splitting, so namelist formatting variations parse correctly.
- Elements with zenith outside (0, 90) are counted and reported instead of
  being silently misclassified.

**Infrastructure**

- Configuration, logging, CLI, self-test and repository layout follow
  `palm_preproc`: deep-merged defaults + annotated `template.yaml` +
  `config/example_minimal.yaml`, the PALM-GeM-style logger
  (`progress`/info/debug, `-v`/`-q`, `--log-datetime`), `--stages` and
  `--dry-run` flags, and `test.py` building a synthetic dataset in a
  temporary directory (`--keep` to inspect it).
