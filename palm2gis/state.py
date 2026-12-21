"""
palm2gis.state
--------------
Remembers WHICH SETTINGS produced each output file, so a rerun can say
when an existing output was made with different ones.

It never decides for you. An existing output is KEPT unless you ask for
it to be replaced (--overwrite / project.overwrite: true, or delete the
file); when the settings that produced it differ from the current ones,
the run warns and names which part of the config changed. Up to 0.42.0 such
a file was rewritten automatically, which threw away outputs (an hour of
voxel work) on a change the user did not mean to apply to them.

The state is a small JSON sidecar in the output directory mapping each
output path to a hash per config section the stage reads. Only settings
that differ from the DEFAULTS are hashed, so a new version adding a
setting (with its default) does not make every output look changed. A
file with no record, or one recorded by an older version, is simply
kept, with no warning.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

from .log import debug, warning

STATE_FILE = ".palm2gis_state.json"

# Which config sections each stage's output depends on. `domain` and
# `bounds` affect every product; the rest are per stage.
_STAGE_KEYS = {
    # surface_pressure and pt_surface feed the theta -> ta derivation, so a
    # change to either must invalidate the products that carry derived
    # temperatures.
    "voxel":    ("domain", "bounds", "crs", "celsius", "surface_pressure",
                 "pt_surface", "voxel"),
    # qgis_styles decides what goes INTO the GeoPackages (an embedded
    # layer_styles table), so toggling it must rewrite them.
    "surfaces": ("domain", "bounds", "crs", "celsius", "surface_pressure",
                 "pt_surface", "qgis_styles", "qgis_styles_3d", "surfaces"),
    "wind":     ("domain", "bounds", "crs", "qgis_styles", "qgis_styles_3d",
                 "wind"),
    "canopy":   ("domain", "bounds", "crs", "canopy"),
    # The indices are always degC (the scale they are defined on).
    "bio":      ("domain", "bounds", "crs", "temperature_units", "bio"),
    "summary":  ("domain", "bounds", "celsius", "surface_pressure",
                 "pt_surface", "csv_format", "summary"),
    # The products it reads carry the rest; a product rewritten after the
    # comparison is caught by file time (compare._stale).
    "compare":  ("csv_format", "qgis_styles", "qgis_styles_3d", "compare"),
}


def _stable(obj):
    """JSON-serialisable form with stable ordering."""
    if isinstance(obj, dict):
        return {k: _stable(obj[k]) for k in sorted(obj)}
    if isinstance(obj, (list, tuple)):
        return [_stable(v) for v in obj]
    if isinstance(obj, Path):
        return str(obj)
    return obj


_SAME = object()


def _non_default(val, default):
    """The part of *val* that differs from *default*, or _SAME."""
    if isinstance(val, dict) and isinstance(default, dict):
        out = {}
        for k in val:
            if k in default:
                d = _non_default(val[k], default[k])
                if d is not _SAME:
                    out[k] = d
            elif val[k] is not None:
                out[k] = _stable(val[k])
        return out if out else _SAME
    return _SAME if _stable(val) == _stable(default) else _stable(val)


def _digest(obj) -> str:
    blob = json.dumps(obj, sort_keys=True, default=str)
    return hashlib.sha256(blob.encode("utf-8")).hexdigest()[:16]


def stage_parts(cfg, stage: str) -> dict:
    """{config section: hash} for the sections *stage* reads, over the
    settings that differ from the defaults."""
    from .config import DEFAULTS
    parts = {}
    for k in _STAGE_KEYS.get(stage, (stage,)):
        try:
            val = cfg[k]
        except Exception:
            val = None
        d = _non_default(val, DEFAULTS.get(k))
        parts[k] = _digest(None if d is _SAME else d)
    return parts


def stage_hash(cfg, stage: str) -> str:
    """One hash over stage_parts (kept for callers that want a single
    value)."""
    return _digest(stage_parts(cfg, stage))


# Internal section -> what the user's config calls it, for the warning.
SECTION_NAMES = {
    "domain": "input / advanced.grid", "bounds": "region / time",
    "crs": "input.crs / project.output_crs", "celsius": "advanced.units",
    "surface_pressure": "basic state (surface_pressure)",
    "pt_surface": "basic state (pt_surface)",
    "qgis_styles": "advanced QGIS styles",
    "qgis_styles_3d": "advanced QGIS styles",
}


class State:
    """Output-path -> config-hash record, persisted as JSON."""

    def __init__(self, output_dir, enabled: bool = True):
        self.path = Path(output_dir) / STATE_FILE
        self.enabled = bool(enabled)
        self._data = {}
        if self.enabled and self.path.is_file():
            try:
                self._data = json.loads(self.path.read_text())
            except (OSError, ValueError) as exc:
                warning("[state] could not read {} ({}) - treating all "
                        "existing outputs as unknown.", self.path, exc)
                self._data = {}

    def _key(self, path) -> str:
        try:
            return str(Path(path).resolve().relative_to(
                self.path.parent.resolve()))
        except ValueError:
            return str(Path(path).resolve())

    def changed(self, path, parts: dict) -> list:
        """Config sections whose settings differ from those that produced
        *path*; [] when they match or when there is no usable record (no
        record, or one from before 0.42.1)."""
        if not self.enabled:
            return []
        rec = self._data.get(self._key(path))
        if not rec or rec.get("scheme") != 2:
            return []
        old = rec.get("parts") or {}
        return sorted(k for k in parts if old.get(k) != parts[k])

    def record(self, path, parts: dict) -> None:
        if not self.enabled:
            return
        self._data[self._key(path)] = {"scheme": 2, "parts": dict(parts)}

    def forget(self, path) -> None:
        self._data.pop(self._key(path), None)

    def save(self) -> None:
        if not self.enabled:
            return
        try:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            self.path.write_text(json.dumps(self._data, indent=2,
                                            sort_keys=True))
            debug("[state] wrote {} ({} entries)", self.path,
                  len(self._data))
        except OSError as exc:
            warning("[state] could not write {} ({}) - the next run will "
                    "not detect config changes.", self.path, exc)
