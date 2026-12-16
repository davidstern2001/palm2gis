"""Static driver -> one MultiPatch shapefile of grid boxes.

The static driver as PALM sees it, grid box by grid box, for a 3D scene in
ArcGIS:

  * ground   one column per grid cell, its top at PALM's stepped terrain
             (zt rounded to whole dz), with the cell's surface type,
             surface fractions, soil type and parameter arrays
             (vegetation_pars, pavement_pars, water_pars, albedo_pars,
             ...) as fields - the land cover attributes of the cell.
  * building one column per building cell, from the terrain up to the
             rounded building top, with building_id and building_type.
  * crown    one feature per cell with leaf area density (lad > 0) that
             borders a cell without leaves: only its outer faces, so a
             crown reads as one solid, each face carrying the cell's lad
             and bad. Cells that touch (faces, not edges) are numbered as
             one tree, and every crown cell carries that tree's height,
             crown base, crown width and leaf area.

A column draws its top and the sides where a neighbour is lower, down to
that neighbour, so the layer is one closed surface without hidden faces.
Every face is wound counter-clockwise seen from outside (normal out into
the air), as in the surfaces stage.

No trunks: the static driver holds none. PALM-GeM writes bad (branch area
density) only into crown cells, as a share of the leaves, so a crown
floats above its trunk-free column exactly as the model sees it.
"""

import os

import numpy as np
import pyogrio
import shapely
import geopandas as gpd
from netCDF4 import Dataset

from ..csvfile import CsvOut
from ..log import debug, get_logger, info, stopwatch, warning

log = get_logger()

FILL = -9999.0
IFILL = -9999
_DBF_NAME_MAX = 10
_DBF_FIELDS_MAX = 255
_SHP_PART_MAX = 2 ** 31 - 1

# PALM's type codes, as listed in the PALM static driver documentation.
VEGETATION_TYPES = {
    0: "user defined", 1: "bare soil", 2: "crops, mixed farming",
    3: "short grass", 4: "evergreen needleleaf trees",
    5: "deciduous needleleaf trees", 6: "evergreen broadleaf trees",
    7: "deciduous broadleaf trees", 8: "tall grass", 9: "desert",
    10: "tundra", 11: "irrigated crops", 12: "semidesert",
    13: "ice caps and glaciers", 14: "bogs and marshes",
    15: "evergreen shrubs", 16: "deciduous shrubs",
    17: "mixed forest/woodland", 18: "interrupted forest"}
PAVEMENT_TYPES = {
    0: "user defined", 1: "asphalt/concrete mix", 2: "asphalt",
    3: "concrete", 4: "sett", 5: "paving stones", 6: "cobblestone",
    7: "metal", 8: "wood", 9: "gravel", 10: "fine gravel",
    11: "pebblestone", 12: "woodchips", 13: "tartan (sports)",
    14: "artificial turf (sports)", 15: "clay (sports)"}
WATER_TYPES = {0: "user defined", 1: "lake", 2: "river", 3: "ocean",
               4: "pond", 5: "fountain"}
SOIL_TYPES = {1: "coarse", 2: "medium", 3: "medium-fine", 4: "fine",
              5: "very fine", 6: "organic"}
BUILDING_TYPES = {1: "residential, before 1950",
                  2: "residential, 1950-2000",
                  3: "residential, after 2000",
                  4: "office, before 1950", 5: "office, 1950-2000",
                  6: "office, after 2000"}

# 2-D type variables -> (field, description). Read when present.
_TYPE_VARS = (
    ("vegetation_type", "veg_type", "vegetation_type"),
    ("pavement_type", "pav_type", "pavement_type"),
    ("water_type", "wat_type", "water_type"),
    ("soil_type", "soil_type", "soil_type"),
    ("building_type", "bld_type", "building_type"),
    ("building_id", "bld_id", "building_id"),
)
# Parameter arrays (n, y, x) -> field prefix. building_pars (150 values)
# would not fit a shapefile's 255 fields and is left out.
_PARS_PREFIX = {"vegetation_pars": "veg", "pavement_pars": "pav",
                "water_pars": "wat", "albedo_pars": "alb",
                "soil_pars": "soil"}
_PARS_SKIP = {"building_pars", "building_surface_pars",
              "building_general_pars"}
# What PALM-GeM writes at each index (config/default_lsm_config.yaml);
# indices it does not fill are described by index only.
_PARS_MEANING = {
    ("vegetation_pars", 4): "roughness length for momentum [m]",
    ("vegetation_pars", 5): "roughness length for heat [m]",
    ("vegetation_pars", 10): "albedo_type",
    ("vegetation_pars", 11): "surface emissivity",
    ("pavement_pars", 0): "roughness length for momentum [m]",
    ("pavement_pars", 1): "roughness length for heat [m]",
    ("pavement_pars", 2): "albedo_type",
    ("pavement_pars", 3): "surface emissivity",
    ("water_pars", 5): "albedo_type",
    ("water_pars", 6): "surface emissivity",
}
# 2-D variables that are coordinates or handled elsewhere.
_SKIP_2D = {"x", "y", "zt", "buildings_2d", "lat", "lon", "E_UTM",
            "N_UTM", "crs"} | {v for v, _f, _d in _TYPE_VARS}

_SURFACES = ("vegetation", "pavement", "water")


# ------------------------------
# 1. READING
# ------------------------------
def _read_cut(nc, name, grid):
    """A (y, x) or (n, y, x) variable inside the cut, NaN where unset."""
    v = nc.variables[name]
    sl = (slice(grid.ny0, grid.nymax), slice(grid.nx0, grid.nxmax))
    raw = v[(slice(None),) * (v.ndim - 2) + sl]
    out = np.ma.filled(np.ma.asarray(raw).astype("f8"), np.nan)
    fv = getattr(v, "_FillValue", None)
    if fv is not None:
        out[out == float(fv)] = np.nan
    out[~np.isfinite(out) | (np.abs(out) > 1.0e15)] = np.nan
    return out


def _yx_dims(v):
    return len(v.dimensions) >= 2 and v.dimensions[-2:] == ("y", "x")


# ------------------------------
# 2. FACES
# ------------------------------
def _quad(x0, x1, y0, y1, z0, z1, side):
    """(n, 4, 3) corner arrays of one face of n boxes, counter-clockwise
    seen from outside. side: top, bottom, east, west, north, south."""
    x0, x1, y0, y1, z0, z1 = np.broadcast_arrays(
        *(np.asarray(a, dtype="f8") for a in (x0, x1, y0, y1, z0, z1)))
    pts = {
        "top":    ((x0, y0, z1), (x1, y0, z1), (x1, y1, z1), (x0, y1, z1)),
        "bottom": ((x0, y0, z0), (x0, y1, z0), (x1, y1, z0), (x1, y0, z0)),
        "east":   ((x1, y0, z0), (x1, y1, z0), (x1, y1, z1), (x1, y0, z1)),
        "west":   ((x0, y1, z0), (x0, y0, z0), (x0, y0, z1), (x0, y1, z1)),
        "north":  ((x1, y1, z0), (x0, y1, z0), (x0, y1, z1), (x1, y1, z1)),
        "south":  ((x0, y0, z0), (x1, y0, z0), (x1, y0, z1), (x0, y0, z1)),
    }[side]
    return np.stack([np.stack(c, axis=-1) for c in pts], axis=-2)


class _Faces:
    """Faces collected per feature, turned into MultiPolygons at the end."""

    def __init__(self):
        self.coords, self.owner = [], []

    def add(self, coords, owner):
        if len(owner):
            self.coords.append(coords)
            self.owner.append(np.asarray(owner, dtype="i8"))

    def geometries(self, n_features):
        coords = np.concatenate(self.coords)
        owner = np.concatenate(self.owner)
        order = np.argsort(owner, kind="stable")
        coords, owner = coords[order], owner[order]
        rings = np.concatenate([coords, coords[:, :1]], axis=1)
        polys = shapely.polygons(rings)
        geoms = shapely.multipolygons(polys, indices=owner)
        if len(geoms) != n_features:
            raise RuntimeError("[static] internal error: {} geometries for "
                               "{} features".format(len(geoms), n_features))
        return geoms, len(owner)


def _column_faces(faces, owner, top, base, xe, ye, oz):
    """Top face of each column, plus its sides wherever the neighbouring
    column is lower (down to it; down to *base* at the edge of the cut).

    top: (ny, nx) column tops [m, relative]; owner: (ny, nx) feature
    index, -1 where the column belongs to no feature of this call.
    xe, ye: absolute cell edges (nx + 1, ny + 1)."""
    ny, nx = top.shape
    jj, ii = np.nonzero(owner >= 0)
    t = top[jj, ii] + oz
    faces.add(_quad(xe[ii], xe[ii + 1], ye[jj], ye[jj + 1], t, t, "top"),
              owner[jj, ii])
    pad = np.pad(top, 1, constant_values=base)
    for side, dj, di in (("east", 0, 1), ("west", 0, -1),
                         ("north", 1, 0), ("south", -1, 0)):
        nb = pad[1 + jj + dj, 1 + ii + di]
        low = nb < top[jj, ii]
        j, i = jj[low], ii[low]
        faces.add(_quad(xe[i], xe[i + 1], ye[j], ye[j + 1],
                        nb[low] + oz, top[j, i] + oz, side), owner[j, i])


# ------------------------------
# 3. TREES
# ------------------------------
def _label(keys, shape):
    """Connected components (6-neighbourhood) of the cells *keys*
    (sorted linear indices into *shape* = (nk, ny, nx)). Returns labels
    0..n-1 in order of each component's first cell."""
    nk, ny, nx = shape
    n = keys.size
    a_all, b_all = [], []
    for step, ok in ((1, lambda k: (k % nx) != nx - 1),
                     (nx, lambda k: (k // nx) % ny != ny - 1),
                     (nx * ny, lambda k: k // (nx * ny) != nk - 1)):
        cand = keys + step
        pos = np.searchsorted(keys, cand)
        pos = np.minimum(pos, n - 1)
        hit = (keys[pos] == cand) & ok(keys)
        a_all.append(np.nonzero(hit)[0])
        b_all.append(pos[hit])
    a = np.concatenate(a_all)
    b = np.concatenate(b_all)
    lab = np.arange(n)
    while True:
        m = np.minimum(lab[a], lab[b])
        new = lab.copy()
        np.minimum.at(new, a, m)
        np.minimum.at(new, b, m)
        new = new[new]                       # pointer jumping
        if np.array_equal(new, lab):
            break
        lab = new
    _u, first, inv = np.unique(lab, return_index=True, return_inverse=True)
    order = np.argsort(np.argsort(first))     # number by first cell
    return order[inv], _u.size


# ------------------------------
# 4. STAGE
# ------------------------------
def _name_table(codes, table):
    return [table.get(int(c), "code {}".format(int(c))) if np.isfinite(c)
            else "" for c in codes]


def stage_static(cfg, grid):
    st = cfg["static"]
    src = cfg.resolve(st["file_from"] or cfg["domain"]["static_driver"])
    path = cfg.out_path(st["multipatch_to"]
                        or "{}static.shp".format(st["prefix"]))
    if not cfg.prepare_output(path, "static"):
        return
    sw = stopwatch()
    dz = float(grid.dz)
    ny, nx = grid.zt.shape
    oz = float(grid.origin_z)

    with Dataset(src, "r") as nc:
        names = set(nc.variables)
        zt = grid.zt.astype("f8")
        bld_h = (_read_cut(nc, "buildings_2d", grid)
                 if "buildings_2d" in names else np.full((ny, nx), np.nan))
        types = {var: _read_cut(nc, var, grid)
                 for var, _f, _d in _TYPE_VARS if var in names}
        frac = None
        if "surface_fraction" in names:
            f = _read_cut(nc, "surface_fraction", grid)
            if f.ndim == 3 and f.shape[0] >= 3:
                frac = f[:3]
        other2d = [v for v in sorted(names)
                   if v not in _SKIP_2D and nc.variables[v].ndim == 2
                   and _yx_dims(nc.variables[v])
                   and np.issubdtype(nc.variables[v].dtype, np.number)]
        extra = {v: _read_cut(nc, v, grid) for v in other2d}
        pars = {}
        for v in sorted(names):
            var = nc.variables[v]
            if (not v.endswith("_pars") or v in _PARS_SKIP
                    or var.ndim != 3 or not _yx_dims(var)):
                continue
            arr = _read_cut(nc, v, grid)
            used = [k for k in range(arr.shape[0])
                    if np.isfinite(arr[k]).any()]
            if used:
                pars[v] = (arr, used)
        lad = bad = zlad = None
        if "lad" in names:
            lad = _read_cut(nc, "lad", grid)
            if "bad" in names:
                bad = _read_cut(nc, "bad", grid)
                if bad.shape != lad.shape:
                    warning("[static] 'bad' has shape {} but 'lad' {} - "
                            "bad left out.", bad.shape, lad.shape)
                    bad = None
            zlad = (np.asarray(nc.variables["zlad"][:], dtype="f8")
                    if "zlad" in names else
                    (np.arange(lad.shape[0]) + 0.5) * dz)
        else:
            warning("[static] no 'lad' in the static driver - ground and "
                    "buildings only.")

    # -- columns -----------------------------------------------------------
    k_terrain = np.round(zt / dz)
    t_ground = k_terrain * dz                 # PALM's stepped terrain
    has_bld = np.isfinite(bld_h) & (bld_h > 0)
    if "building_id" in types:
        has_bld |= np.isfinite(types["building_id"]) & np.isfinite(bld_h)
    t_bld = np.where(has_bld,
                     np.maximum(np.round((zt + np.nan_to_num(bld_h)) / dz)
                                * dz, t_ground + dz), t_ground)
    top = np.where(has_bld, t_bld, t_ground)
    base = float(np.min(t_ground)) - dz       # plinth under the cut's edge

    # -- surface of each column --------------------------------------------
    surf = np.full((ny, nx), "", dtype=object)
    code = np.full((ny, nx), np.nan)
    tname = np.full((ny, nx), "", dtype=object)
    tables = {"vegetation": ("vegetation_type", VEGETATION_TYPES),
              "pavement": ("pavement_type", PAVEMENT_TYPES),
              "water": ("water_type", WATER_TYPES)}
    have = np.stack([np.isfinite(types[tables[s][0]])
                     if tables[s][0] in types else np.zeros((ny, nx), bool)
                     for s in _SURFACES])
    if frac is not None:
        score = np.where(have, np.nan_to_num(frac, nan=0.0) + 1e-9, -1.0)
    else:
        score = np.where(have, 1.0, -1.0) - np.arange(3)[:, None, None] * 0.1
    pick = np.argmax(score, axis=0)
    any_type = have.any(axis=0)
    for n, s in enumerate(_SURFACES):
        var, table = tables[s]
        m = any_type & (pick == n)
        if not m.any():
            continue
        surf[m] = s
        code[m] = types[var][m]
        tname[m] = _name_table(types[var][m], table)
    if "building_type" in types:
        bt = types["building_type"]
        code[has_bld] = bt[has_bld]
        tname[has_bld] = _name_table(bt[has_bld], BUILDING_TYPES)
    else:
        code[has_bld] = np.nan
        tname[has_bld] = ""
    surf[has_bld] = "building"

    # -- crowns ------------------------------------------------------------
    crowns = None
    if lad is not None:
        levels = np.nonzero(zlad > 0)[0]
        dzl = (float(np.median(np.diff(zlad[levels])))
               if levels.size > 1 else dz)
        if abs(dzl - dz) > 1e-3 * dz:
            warning("[static] zlad is spaced {:g} m, the grid {:g} m - "
                    "crown cells are drawn {:g} m tall.", dzl, dz, dzl)
        m_idx, jj, ii = np.nonzero(
            np.isfinite(lad[levels]) & (lad[levels] > 0))
        if m_idx.size == 0:
            warning("[static] 'lad' is empty inside the cut - no crowns.")
        else:
            m_idx = levels[m_idx]
            rel_bot = zlad[m_idx] - dzl / 2.0
            r = np.round(rel_bot / dzl).astype("i8")
            kb = np.round(t_ground[jj, ii] / dzl).astype("i8")
            kabs = kb + r
            k0 = int(kabs.min())
            nk = int(kabs.max()) - k0 + 1
            key = ((kabs - k0) * ny + jj) * nx + ii
            order = np.argsort(key)
            key, m_idx, jj, ii, rel_bot = (key[order], m_idx[order],
                                          jj[order], ii[order],
                                          rel_bot[order])
            lad_v = lad[m_idx, jj, ii]
            bad_v = (np.nan_to_num(bad[m_idx, jj, ii], nan=0.0)
                     if bad is not None else np.full(key.size, np.nan))
            tree, n_trees = _label(key, (nk, ny, nx))
            # Number the trees south to north, west to east.
            first = np.full(n_trees, np.iinfo("i8").max)
            np.minimum.at(first, tree, jj * nx + ii)
            tree = np.argsort(np.argsort(first, kind="stable"))[tree]
            z_bot = t_ground[jj, ii] + rel_bot
            crowns = dict(key=key, m=m_idx, j=jj, i=ii, lad=lad_v,
                          bad=bad_v, tree=tree, n_trees=n_trees,
                          z_bot=z_bot, z_top=z_bot + dzl,
                          h_rel=zlad[m_idx], dzl=dzl, nk=nk)
            info("[static] {} leaf cells in {} crowns", key.size, n_trees)

    # -- tree statistics ---------------------------------------------------
    if crowns is not None:
        t = crowns["tree"]
        n_t = crowns["n_trees"]
        vol = grid.dx * grid.dy * crowns["dzl"]
        leaf_area = np.bincount(t, crowns["lad"] * vol, n_t)
        lad_max = np.full(n_t, -np.inf)
        np.maximum.at(lad_max, t, crowns["lad"])
        base_rel = np.full(n_t, np.inf)
        np.minimum.at(base_rel, t, crowns["h_rel"] - crowns["dzl"] / 2.0)
        top_rel = np.full(n_t, -np.inf)
        np.maximum.at(top_rel, t, crowns["h_rel"] + crowns["dzl"] / 2.0)
        wx, wy = [], []
        for ax in ("i", "j"):
            lo = np.full(n_t, np.iinfo("i8").max)
            hi = np.full(n_t, np.iinfo("i8").min)
            np.minimum.at(lo, t, crowns[ax])
            np.maximum.at(hi, t, crowns[ax])
            (wx if ax == "i" else wy).append(hi - lo + 1)
        tree_stats = {"tree_h": top_rel, "crown_base": base_rel,
                      "crown_wx": wx[0] * grid.dx,
                      "crown_wy": wy[0] * grid.dy,
                      "leaf_area": leaf_area, "lad_max": lad_max}
        # Tree over each column: the one with the lowest leaf cell.
        tree_above = np.full((ny, nx), IFILL, dtype="i8")
        low_first = np.lexsort((crowns["z_bot"],))
        jj_, ii_ = crowns["j"][low_first], crowns["i"][low_first]
        _u, first = np.unique(jj_ * nx + ii_, return_index=True)
        tree_above.flat[_u] = crowns["tree"][low_first][first] + 1

    # -- features ----------------------------------------------------------
    xe = grid.abs_x(np.append(grid.x_stat - grid.dx / 2.0,
                              grid.x_stat[-1] + grid.dx / 2.0))
    ye = grid.abs_y(np.append(grid.y_stat - grid.dy / 2.0,
                              grid.y_stat[-1] + grid.dy / 2.0))
    faces = _Faces()
    owner = np.arange(ny * nx).reshape(ny, nx)
    _column_faces(faces, owner, top, base, xe, ye, oz)
    n_col = ny * nx

    jc, ic = np.divmod(np.arange(n_col), nx)
    n_crown_feat = 0
    if crowns is not None:
        key, j, i = crowns["key"], crowns["j"], crowns["i"]
        nk = crowns["nk"]
        kk = key // (nx * ny)
        n = key.size
        exposed = np.zeros(n, dtype=bool)
        for side, dk, dj, di in (("top", 1, 0, 0), ("bottom", -1, 0, 0),
                                 ("east", 0, 0, 1), ("west", 0, 0, -1),
                                 ("north", 0, 1, 0), ("south", 0, -1, 0)):
            k2, j2, i2 = kk + dk, j + dj, i + di
            inside = ((k2 >= 0) & (k2 < nk) & (j2 >= 0) & (j2 < ny)
                      & (i2 >= 0) & (i2 < nx))
            nb = (k2 * ny + j2) * nx + i2
            pos = np.minimum(np.searchsorted(key, nb), n - 1)
            open_ = ~(inside & (key[pos] == nb))
            if side == "bottom":
                # A crown resting on the ground (or a roof) shares its
                # bottom with that column's top: drawn once, by the column.
                open_ &= crowns["z_bot"] > top[j, i] + 1e-6
            exposed |= open_
            crowns["open_" + side] = open_
        feat = np.full(n, -1, dtype="i8")
        feat[exposed] = n_col + np.arange(int(exposed.sum()))
        n_crown_feat = int(exposed.sum())
        for side in ("top", "bottom", "east", "west", "north", "south"):
            s = crowns["open_" + side]
            faces.add(_quad(xe[i[s]], xe[i[s] + 1], ye[j[s]], ye[j[s] + 1],
                            crowns["z_bot"][s] + oz,
                            crowns["z_top"][s] + oz, side), feat[s])
        crowns["feat"] = feat
        crowns["exposed"] = exposed

    n_feat = n_col + n_crown_feat
    geoms, n_faces = faces.geometries(n_feat)

    # -- attribute table ---------------------------------------------------
    fields = []          # (name, description, source)

    def col(name, values, desc, source=""):
        rec[name] = values
        fields.append((name, desc, source))

    def both(col_vals, crown_vals, dtype):
        return np.concatenate([np.asarray(col_vals, dtype=dtype),
                               np.asarray(crown_vals, dtype=dtype)])

    if crowns is not None:
        cs = crowns["exposed"]
        cj, ci = crowns["j"][cs], crowns["i"][cs]
    else:
        cs = np.zeros(0, dtype=bool)
        cj = ci = np.zeros(0, dtype="i8")
    nc_f = int(cs.sum())
    fi = lambda a: np.where(np.isfinite(a), a, IFILL).astype("i4")
    ff = lambda a: np.where(np.isfinite(a), a, FILL)

    rec = {}
    kind = np.where(has_bld, "building", "ground").ravel()
    col("kind", list(kind) + ["crown"] * nc_f,
        "ground, building or crown")
    col("i", both(ic + grid.nx0, ci + grid.nx0, "i4"),
        "x index in the static driver")
    col("j", both(jc + grid.ny0, cj + grid.ny0, "i4"),
        "y index in the static driver")
    col("lev", both(np.full(n_col, IFILL),
                    crowns["m"][cs] if crowns is not None else [], "i4"),
        "zlad level of a crown cell (-9999 otherwise)", "zlad")
    xc, yc = grid.reproj.points(
        grid.abs_x(grid.x_stat)[np.r_[ic, ci]],
        grid.abs_y(grid.y_stat)[np.r_[jc, cj]])
    col("x", np.asarray(xc, dtype="f8"), "cell centre x, output CRS")
    col("y", np.asarray(yc, dtype="f8"), "cell centre y, output CRS")
    zb_col = np.where(has_bld, t_ground, base).ravel()
    col("z_bot", both(zb_col + oz,
                      crowns["z_bot"][cs] + oz if crowns is not None
                      else [], "f8"),
        "bottom of the box [m a.s.l.] (ground: the plinth under the cut)")
    col("z_top", both(top.ravel() + oz,
                      crowns["z_top"][cs] + oz if crowns is not None
                      else [], "f8"),
        "top of the box [m a.s.l.]: stepped terrain, building top or "
        "crown cell top")
    col("zt", both(zt.ravel() + oz, zt[cj, ci] + oz, "f8"),
        "terrain height from the static driver [m a.s.l.], not rounded",
        "zt")
    hgt = np.where(has_bld, np.nan_to_num(bld_h), 0.0).ravel()
    col("height", both(hgt, crowns["h_rel"][cs] if crowns is not None
                       else [], "f4"),
        "building: buildings_2d [m]; crown: cell centre above the terrain "
        "(zlad) [m]; ground: 0", "buildings_2d / zlad")
    col("surface", list(surf.ravel()) + [""] * nc_f,
        "vegetation, pavement, water or building (the largest "
        "surface_fraction where there is one)")
    col("type", both(fi(code.ravel()), np.full(nc_f, IFILL), "i4"),
        "type code of that surface (building_type for buildings)")
    col("type_name", list(tname.ravel()) + [""] * nc_f,
        "name of that type code in PALM")
    for var, fld, desc in _TYPE_VARS:
        if var in types:
            v = types[var]
            col(fld, both(fi(v.ravel()), fi(v[cj, ci]), "i4"), desc, var)
    if "soil_type" in types:
        st_names = _name_table(types["soil_type"].ravel(), SOIL_TYPES)
        col("soil_name", st_names + [""] * nc_f, "soil type name",
            "soil_type")
    if frac is not None:
        for n, s in enumerate(("veg", "pav", "wat")):
            col("frac_" + s, both(ff(frac[n].ravel()), ff(frac[n][cj, ci]),
                                  "f4"),
                "surface_fraction of {}".format(_SURFACES[n]),
                "surface_fraction[{}]".format(n))
    taken = set(rec)
    for v, arr in extra.items():
        fld = v[:_DBF_NAME_MAX]
        while fld in taken:
            fld = fld[:_DBF_NAME_MAX - 1] + "_"
        taken.add(fld)
        col(fld, both(ff(arr.ravel()), ff(arr[cj, ci]), "f4"), v, v)
    if crowns is not None:
        tr = crowns["tree"][cs]
        col("tree_id", both(np.full(n_col, IFILL), tr + 1, "i4"),
            "tree number: crown cells that touch share one")
        col("lad", both(np.full(n_col, FILL), crowns["lad"][cs], "f4"),
            "leaf area density [m2/m3]", "lad")
        col("bad", both(np.full(n_col, FILL), ff(crowns["bad"][cs]), "f4"),
            "branch area density [m3/m3]", "bad")
        for name, desc in (("tree_h", "tree height above the terrain [m]"),
                           ("crown_base",
                            "crown base above the terrain [m]"),
                           ("crown_wx", "crown width west-east [m]"),
                           ("crown_wy", "crown width south-north [m]"),
                           ("leaf_area", "leaf area of the tree [m2]"),
                           ("lad_max", "highest lad in the tree [m2/m3]")):
            col(name, both(np.full(n_col, FILL), tree_stats[name][tr],
                           "f4"), desc, "lad")
        col("tree_above",
            both(tree_above.ravel(), np.full(nc_f, IFILL), "i4"),
            "ground and building: the tree whose crown is over the cell")

    # Parameter arrays last: they are the part that can run out of fields.
    room = _DBF_FIELDS_MAX - len(rec)
    dropped = []
    for v, (arr, used) in pars.items():
        pfx = _PARS_PREFIX.get(v, v.replace("_pars", "")[:4])
        for k in used:
            fld = "{}_p{:02d}".format(pfx, k)[:_DBF_NAME_MAX]
            if room <= 0:
                dropped.append("{}[{}]".format(v, k))
                continue
            room -= 1
            meaning = _PARS_MEANING.get((v, k), "")
            col(fld, both(ff(arr[k].ravel()), ff(arr[k][cj, ci]), "f4"),
                "{}[{}]{}".format(v, k, " " + meaning if meaning else ""),
                "{}[{}]".format(v, k))
    if dropped:
        warning("[static] a shapefile holds {} fields - left out {}.",
                _DBF_FIELDS_MAX, ", ".join(dropped))

    # -- size check and write ----------------------------------------------
    n_pts = n_faces * 5
    shp_b = 100 + n_feat * 120 + n_pts * 24
    if shp_b > _SHP_PART_MAX:
        raise RuntimeError(
            "[static] {}: {} grid boxes would make a .shp of {:.1f} GB; a "
            "shapefile stops at 2 GB. Narrow the region.".format(
                cfg.disp(path), n_feat, shp_b / 1e9))
    frame = gpd.GeoDataFrame(rec, geometry=grid.reproj.geoms(geoms),
                             crs=grid.reproj.crs)
    tmp = path.with_name(path.stem + ".partial.shp")
    siblings = (".shp", ".shx", ".dbf", ".prj", ".cpg")

    def _remove(stem_path):
        for ext in siblings:
            f = stem_path.with_suffix(ext)
            if f.exists():
                f.unlink()

    _remove(tmp)
    try:
        pyogrio.write_dataframe(frame, tmp, driver="ESRI Shapefile",
                                SHPT="MULTIPATCH", ENCODING="UTF-8",
                                RESIZE="YES")
        dbf = tmp.with_suffix(".dbf")
        if dbf.exists() and dbf.stat().st_size > _SHP_PART_MAX:
            raise RuntimeError(
                "[static] {}: the .dbf passed 2 GB, which ArcGIS cannot "
                "read. Narrow the region.".format(cfg.disp(path)))
    except BaseException:
        _remove(tmp)
        raise
    _remove(path)
    for ext in siblings:
        f = tmp.with_suffix(ext)
        if f.exists():
            os.replace(f, path.with_suffix(ext))
    if not path.with_suffix(".prj").exists():
        warning("[static] {} has no .prj - the CRS was not written.",
                path.name)

    fmap = path.with_name(path.stem + "_fields.csv")
    with CsvOut(fmap, cfg["csv_format"]) as w:
        w.row(["field", "description", "static driver variable"])
        for row in fields:
            w.row(row)
    n_b = int(has_bld.sum())
    info("[static] wrote {}: {} ground, {} building, {} crown boxes "
         "({} faces), {} fields (described in {}) in {}", cfg.disp(path),
         n_col - n_b, n_b, n_crown_feat, n_faces, len(rec), fmap.name, sw)
