"""palm2gis pipeline: stage orchestration and CLI.

Usage (via the root entry point):
    python run_palm2gis.py -c config/<project>.yaml [flags]

Stages:
    voxel     DATA_3D_NETCDF* -> CF-compliant NetCDF for the ArcGIS Pro
              Voxel Layer (destaggered u/v/w + scalars, terrain as NoData)
    surfaces  SURFACE_DATA_NETCDF* -> every ground/roof/wall element as
              time-enabled PolygonZ (GeoPackage, File GDB),
              and MultiPatch for web ArcGIS
    wind      DATA_3D_NETCDF* -> gridded NetCDF per absolute height,
              all heights in one folder
    canopy    static driver LAD -> voxel NetCDF on absolute heights
    bio       2D output -> UTCI, PET, perceived temperature, MRT and the
              UTCI heat-stress class as a time-enabled 2D netCDF raster
    summary   3D, surface and 2D output -> domain averages per record:
              a CSV table and a PNG dashboard
    compare   this run minus a baseline run, from both runs' products:
              voxel, wind, surfaces and summary differences

The static driver is read first in every run - it provides the grid, the
georeferencing (origin_x/origin_y in crs.palm) and the bounds index ranges
shared by all stages.
"""

import argparse
import sys
import os
from pathlib import Path

from .config import Config, ConfigError, STAGES
from .log import (emit_to_file_only, get_logger, progress,
                  setup_logging, stopwatch)
from .proj_env import ensure_proj_data
from .steps.georef import process_static_driver
from .steps.voxel import stage_voxel
from .steps.surfaces import stage_surfaces
from .steps.wind import stage_wind
from .steps.canopy import stage_canopy
from .steps.summary import png_path, stage_summary
from .steps.compare import stage_compare
from .steps.bio import stage_bio

log = get_logger()


# ------------------------------
# 1. STAGE TABLE
# ------------------------------
STAGE_LABELS = {
    "voxel": "Writing the ArcGIS voxel NetCDF",
    "surfaces": "Converting the surface output",
    "wind": "Sampling wind vectors",
    "canopy": "Converting the plant canopy",
    "bio": "Mapping the thermal comfort indices",
    "summary": "Summarising the scenario",
    "compare": "Comparing with the baseline run",
}

STAGE_FUNCS = {"voxel": stage_voxel, "surfaces": stage_surfaces,
               "wind": stage_wind, "canopy": stage_canopy,
               "bio": stage_bio, "summary": stage_summary,
               "compare": stage_compare}


# ------------------------------
# 2. DRY-RUN PLAN
# ------------------------------
def stage_outputs(cfg, stage):
    """Output paths a stage would produce, in the order it writes them."""
    if stage == "voxel":
        return [cfg.out_path(cfg["voxel"]["file_to"])]
    if stage == "surfaces":
        sf = cfg["surfaces"]
        out = []
        if sf["write_all_elements_gpkg"]:
            out.append(cfg.out_path(sf["all_elements_to"]
                                    or "{}surfaces.gpkg".format(sf["prefix"])))
        if sf["write_multipatch"]:
            out.append(cfg.out_path(sf["multipatch_to"]
                                    or "{}surfaces.shp".format(sf["prefix"])))
        if sf["write_fgdb"]:
            out.append(cfg.out_path(sf["fgdb_to"]
                                    or "{}surfaces.gdb".format(sf["prefix"])))
        return out
    if stage == "wind":
        wd = cfg["wind"]
        out = [cfg.out_path(wd["file_to"])] if wd["file_to"] else []
        from .steps.wind import level_path, per_height
        if wd["grid_to"] and not per_height(wd):
            out.append(cfg.out_path(wd["grid_to"]))
        # Per height without an explicit list: the heights are the voxel's
        # levels, known only once the 3D file is read, so not listed.
        elif wd["grid_to"] and wd["grid_heights"]:
            out += [cfg.out_path(level_path(wd["grid_to"], h))
                    for h in (wd["grid_heights"] or [])]
        return out
    if stage == "canopy":
        cn = cfg["canopy"]
        out = []
        if cn["write_volume"]:
            out.append(cfg.out_path(cn["volume_to"]
                                    or "{}lad_3d.nc".format(cn["prefix"])))
        return out
    if stage == "bio":
        return [cfg.out_path(cfg["bio"]["file_to"])]
    if stage == "summary":
        csv = cfg.out_path(cfg["summary"]["file_to"])
        return [csv, png_path(csv)]
    if stage == "compare":
        from .steps.compare import output_paths
        return output_paths(cfg)
    return []


def print_plan(cfg, stages):
    log.info("Plan (dry run - nothing written):")
    log.info(f"  static driver: {cfg.resolve(cfg['domain']['static_driver'])}")
    log.info(f"  output dir:    {cfg.output_dir}")
    log.info(f"  overwrite:     {cfg.overwrite}")
    for stage in stages:
        if not cfg[stage]["enabled"]:
            log.info(f"  {stage}: disabled")
            continue
        if stage == "compare":
            from .steps.compare import baseline_path
            log.info(f"  compare: this run minus the baseline "
                     f"{baseline_path(cfg)}")
        else:
            src = (cfg[stage]["file_from"]
                   or cfg["domain"]["static_driver"])
            log.info(f"  {stage}: from {src}")
        for path in stage_outputs(cfg, stage):
            if path.exists() and not cfg.overwrite:
                # The basic state is resolved from the drivers only in a
                # real run, so a dry run leaves it out of the comparison.
                from .state import SECTION_NAMES
                changed = [SECTION_NAMES.get(k, k)
                           for k in cfg.changed_settings(path, stage)
                           if k not in ("surface_pressure", "pt_surface")]
                action = ("keep (exists; written with different settings: "
                          "{} - --overwrite to rewrite)".format(
                              ", ".join(dict.fromkeys(changed)))
                          if changed else "keep (exists)")
            elif path.exists():
                action = "REPLACE"
            else:
                action = "write"
            log.info(f"      {action}: {path}")


def _preflight(cfg, stages):
    """A message if an output this run would write cannot be written in
    this environment, else None."""
    sf = cfg["surfaces"]
    if "surfaces" in stages and sf["enabled"] and sf["write_fgdb"]:
        from .steps.surfaces import fgdb_multipatch_problem
        gdb = cfg.out_path(sf["fgdb_to"]
                           or "{}surfaces.gdb".format(sf["prefix"]))
        if cfg.overwrite or not gdb.exists():
            return fgdb_multipatch_problem()
    cp = cfg["compare"]
    if "compare" in stages and cp["enabled"] and cp["surfaces_fgdb_to"]:
        from .steps.surfaces import fgdb_multipatch_problem
        gdb = cfg.out_path(cp["surfaces_fgdb_to"])
        if cfg.overwrite or not gdb.exists():
            problem = fgdb_multipatch_problem()
            if problem:
                return problem.replace("surfaces.all_elements_fgdb",
                                       "compare.surfaces_fgdb")
    return None


# ------------------------------
# 3. CLI ENTRY
# ------------------------------
def _output_dir_problem(out):
    """A readable message when project.output_dir cannot be created or
    written to, else None. Checked before anything else touches it: the
    log file used to fail there with a bare PermissionError traceback."""
    try:
        out.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        # The deepest existing parent is the folder the user lacks rights
        # to (or the one in the way).
        have = out.parent
        while have != have.parent:
            try:
                if have.exists():
                    break
            except OSError:
                pass
            have = have.parent
        why = ("no permission to create folders in {}".format(have)
               if isinstance(exc, PermissionError)
               else exc.strerror or str(exc))
        return ("project.output_dir {} cannot be created: {}. Check the "
                "path in the config.".format(out, why))
    if not os.access(out, os.W_OK | os.X_OK):
        return ("project.output_dir {} exists but you cannot write to it. "
                "Check the path in the config.".format(out))
    return None


def main(argv=None):
    ap = argparse.ArgumentParser(prog="palm2gis",
                                 description="PALM outputs -> ArcGIS Pro / "
                                             "QGIS layers.")
    ap.add_argument("-c", "--config", required=True, help="YAML config file")
    ap.add_argument("--stages", nargs="+", default=None,
                    help="subset of stages to run (default: from config)")
    ap.add_argument("--overwrite", action="store_true",
                    help="replace existing outputs (default: keep them and "
                         "write only what is missing)")
    ap.add_argument("-n", "--dry-run", action="store_true",
                    help="validate config and print plan, write nothing")
    ap.add_argument("-v", "--verbose", action="store_true",
                    help="DEBUG-level logging (per-timestep progress)")
    ap.add_argument("-q", "--quiet", action="store_true",
                    help="WARNING-level logging only")
    ap.add_argument("--log-file", default=None, metavar="PATH",
                    help="also write the log of this run to this file, "
                         "replacing the previous run's (uncoloured, always "
                         "dated); default <output_dir>/palm2gis.log, "
                         "disable with --log-file ''")
    # argparse's own "version" action so it works WITHOUT -c: the flag is
    # useless if it still demands a config file.
    from . import __version__ as _ver
    ap.add_argument("--version", action="version",
                    version="palm2gis {}".format(_ver),
                    help="print the palm2gis version and exit")
    ap.add_argument("--ignore-state", action="store_true",
                    help="do not compare existing outputs with the "
                         "settings that produced them (no 'different "
                         "settings' warning)")
    ap.add_argument("--log-datetime", action="store_true",
                    help="full date in timestamps (time-only is the default)")
    args = ap.parse_args(argv)
    t_run = stopwatch()

    verbosity = "debug" if args.verbose else ("warning" if args.quiet
                                              else "info")
    from . import __version__

    setup_logging(verbosity, args.log_datetime, args.log_file or None)
    log.info(f"palm2gis {__version__}")

    try:
        cfg = Config(args.config)
    except (ConfigError, FileNotFoundError) as exc:
        log.error(f"Config error: {exc}")
        return 1

    # The output dir is only known once the config is read, so the default
    # log file is attached here. Re-initialising clears the handlers, hence
    # the version line is re-emitted into the freshly opened file.
    problem = _output_dir_problem(cfg.output_dir)
    if problem:
        log.error(problem)
        return 1
    if args.log_file is None:
        setup_logging(verbosity, args.log_datetime,
                      cfg.output_dir / "palm2gis.log")
        # Into the FILE only: stderr already showed it above.
        emit_to_file_only(f"palm2gis {__version__}")

    # Records which config produced each output, so a settings change
    # invalidates the affected files instead of silently keeping them.
    from .state import State
    cfg._state = State(cfg.output_dir, enabled=not args.ignore_state)

    if args.overwrite:
        cfg["project"]["overwrite"] = True
    if cfg.overwrite:
        log.warning("project.overwrite: existing outputs will be REPLACED.")

    stages = args.stages or cfg["stages"]
    for stage in stages:
        if stage not in STAGES:
            log.error(f"Unknown stage: {stage} "
                      f"(known: {', '.join(STAGES)}).")
            return 1

    # A mismatched PROJ database silently strips the CRS from every
    # raster, so check (and repair) it before any work is done.
    ensure_proj_data()

    progress("Reading configuration")
    # Logged once, so every later "wrote ..." line can use a bare filename.
    log.info(f"output dir: {cfg.output_dir}")
    log.debug(f"project: {cfg['project']['name']}")
    log.debug(f"stages: {' -> '.join(stages)}")

    # Requirements of the outputs this run will actually write, checked
    # before any stage starts (and in a dry run), not halfway through.
    problem = _preflight(cfg, stages)
    if problem:
        log.error(problem)
        return 1

    if args.dry_run:
        print_plan(cfg, stages)
        return 0

    try:
        grid = process_static_driver(cfg)
    except Exception as exc:
        log.error(f"Static driver failed: {exc}")
        return 1

    for stage in stages:
        if not cfg[stage]["enabled"]:
            log.info(f"Stage {stage}: disabled, skipping.")
            continue
        progress(STAGE_LABELS.get(stage, stage))
        t_stage = stopwatch()
        try:
            STAGE_FUNCS[stage](cfg, grid)
        except Exception as exc:
            log.error(f"Stage {stage} failed: {exc}")
            return 1
        log.info(f"[{stage}] stage done in {t_stage}")
        # Record the config behind whatever that stage actually produced,
        # and stamp each file so it can be identified on its own later.
        from .provenance import stamp_file
        # `canopy` reads the static driver when it has no file_from of its
        # own, so the source is resolved only once it is known to exist.
        src_cfg = (cfg[stage].get("file_from")
                   or (cfg["domain"]["static_driver"]
                       if stage == "canopy" else None)
                   or (cfg["compare"]["baseline"]
                       if stage == "compare" else None))
        for path in stage_outputs(cfg, stage):
            if Path(path).exists() and cfg.was_written(path):
                cfg.note_written(path, stage)
                stamp_file(cfg, path, stage,
                           src=cfg.resolve(src_cfg) if src_cfg else None)
        cfg._state.save()

    progress("palm2gis finished OK ({})", t_run)
    return 0


if __name__ == "__main__":
    sys.exit(main())
