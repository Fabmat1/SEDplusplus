#!/usr/bin/env python3
"""regions.py -- region-driven refit setups for an already-fitted campaign.

A *region* is a part of some diagram (HRD, Kiel, Teff-radius, ...) drawn over
a campaign's result tables, together with the extra fit *setups* the stars in
it should be tried with. This module holds the file format, the geometry test
and the setup->candidate resolution; `bulk_fit.py --regions` runs the fits and
`bulk_plot.py --draw-regions` draws the polygons.

The point is that re-fitting a badly-fitted corner of a finished campaign
should not mean re-running the campaign: the stars are picked out of the
result tables, only they are refitted, and everything that was tried is
recorded alongside the old solution.

Region file (JSON):

    {
     "campaign": "configs/bulk_sdb_hunt.json",
     "setups": {
       "elm": {"from": "composite",
               "patch": {"sdb": {"griddirectories": ["sdB/processed_ELM_BHB/"]}}},
       "logg": {"from": "MS", "patch": {"par": {"c*_logg": {"freeze": 0}}}}
     },
     "regions": [
       {"name": "teff_floor",
        "x": "teff", "y": "R",
        "polygon": [[14800, 0.08], [15300, 0.08], [15300, 0.35], [14800, 0.35]],
        "where": "best_candidate.str.startswith('cp_')",
        "setups": ["elm"],
        "adopt": "better"}
     ]
    }

A star is in a region when it is inside `polygon` (in the `x`/`y` columns,
which take the same shorthand as bulk_plot's -x/-y) AND passes `where` (a
pandas query). Either may be omitted: a region with only `where` is the
programmatic case, one with only a polygon the drawn case.

`adopt` decides what happens to the star's stored solution:
  "better"  (default) the setup competes with it on quality_key
  "always"  the setup's result replaces it outright
  "never"   the setup is fitted and recorded, never adopted

A setup is a patch of something the campaign already defines:
  "from": "<candidate>"  a campaign candidate (its per-star resolution --
                         coverage freeze flags, and the GSP-Phot seeding for
                         the ms_first candidate -- still runs)
  "from": "composite"    the campaign's composite recipe; the patch is merged
                         onto the "composite" block, so swapping the hot
                         component's grids or the companion seeds is a line.
                         Yields one candidate per companion.
  "from": "binary"       the two-component rf_binary recipe; the patch may
                         carry "teff": [t1, t2] and refit keys
                         (binary_grids, binary_dt)
  no "from"              the setup dict IS a full candidate block

Patches merge recursively; lists replace wholesale, except `par` given as a
mapping {"<parameter>": {"value": ..., "freeze": ...}}, which is merged
entry-wise so freeing one parameter does not mean restating the block. NB the
per-star resolution runs AFTER the patch, so a parameter left free is still
seeded per star (that is what the campaign did); freeze it to pin a value.

Setup candidates are named rg_<setup> (rg_<setup>_<companion> for a
composite), which cannot collide with campaign, rf_ or cp_ names.
"""
import json
import math
from pathlib import Path

RG_PREFIX = "rg_"
ADOPT_MODES = ("better", "always", "never")
RECIPES = ("composite", "binary")


class RegionError(Exception):
    """A bad region file -- reported to the user, not a traceback."""


# ---------------------------------------------------------------------------
# patching
# ---------------------------------------------------------------------------

def deep_merge(base, patch):
    """Recursive dict merge, returning a new structure. Lists and scalars in
    `patch` replace whatever `base` had; dicts merge key-wise. `base` is
    never mutated (the campaign's own blocks are shared)."""
    if not isinstance(base, dict) or not isinstance(patch, dict):
        return _copy(patch)
    out = {k: _copy(v) for k, v in base.items()}
    for k, v in patch.items():
        out[k] = deep_merge(out[k], v) if isinstance(out.get(k), dict) \
            and isinstance(v, dict) else _copy(v)
    return out


def _copy(v):
    if isinstance(v, dict):
        return {k: _copy(x) for k, x in v.items()}
    if isinstance(v, list):
        return [_copy(x) for x in v]
    return v


def merge_par(par, mapping):
    """Merge {'c*_logg': {'freeze': 0}} into a canonical par block in place-
    free fashion (returns a new block). Entries not already present are
    appended, so a patch can add a parameter the candidate never named."""
    out = {k: list(v) for k, v in (par or {}).items()}
    out.setdefault("name", [])
    out.setdefault("value", [])
    out.setdefault("freeze", [])
    for name, spec in mapping.items():
        if not isinstance(spec, dict):
            raise RegionError(
                f"par patch for '{name}' must be an object with 'value' "
                f"and/or 'freeze' (got {spec!r})")
        if name in out["name"]:
            i = out["name"].index(name)
        else:
            i = len(out["name"])
            out["name"].append(name)
            out["value"].append(0)
            out["freeze"].append(1)
        if "value" in spec:
            out["value"][i] = spec["value"]
        if "freeze" in spec:
            out["freeze"][i] = spec["freeze"]
    return out


def patch_candidate(cand, patch):
    """Apply a setup patch to a candidate block, honouring the par mapping
    form. Neither argument is mutated."""
    patch = dict(patch or {})
    par_patch = patch.pop("par", None)
    out = deep_merge(cand, patch)
    if par_patch is not None:
        # canonical block replaces, mapping merges entry-wise
        out["par"] = (_copy(par_patch)
                      if isinstance(par_patch, dict) and "name" in par_patch
                      else merge_par(cand.get("par"), par_patch))
    return out


# ---------------------------------------------------------------------------
# geometry
# ---------------------------------------------------------------------------

def point_in_poly(xs, ys, poly):
    """Even-odd crossing test for many points against one polygon, vectorised
    over numpy arrays. The polygon is a list of (x, y) vertices, implicitly
    closed.

    Deliberately not matplotlib.path: this runs inside bulk_fit, which must
    not grow a matplotlib import on its fitting path."""
    import numpy as np
    xs = np.asarray(xs, float)
    ys = np.asarray(ys, float)
    px = np.array([p[0] for p in poly], float)
    py = np.array([p[1] for p in poly], float)
    inside = np.zeros(xs.shape, bool)
    finite = np.isfinite(xs) & np.isfinite(ys)
    n = len(px)
    for i in range(n):
        j = (i - 1) % n
        # does the horizontal ray from the point cross edge j->i?
        straddles = (py[i] > ys) != (py[j] > ys)
        dy = py[j] - py[i]
        if dy == 0.0:
            continue
        with np.errstate(invalid="ignore"):
            xcross = (px[j] - px[i]) * (ys - py[i]) / dy + px[i]
        inside ^= straddles & (xs < xcross)
    return inside & finite


def resolve_column(columns, name):
    """Map a (shorthand) column name onto a result table's columns, in
    bulk_plot's order: exact, p_<name>, p_c1_<name>. Returns None when the
    table has none of them."""
    for cand in (name, f"p_{name}", f"p_c1_{name}"):
        if cand in columns:
            return cand
    return None


def region_mask(df, region):
    """Boolean numpy array: which rows of `df` fall in this region (polygon
    AND where). Raises RegionError when the table lacks a named column."""
    import numpy as np
    mask = np.ones(len(df), bool)
    poly = region.get("polygon")
    if poly:
        cols = []
        for axis in ("x", "y"):
            col = resolve_column(df.columns, region[axis])
            if col is None:
                raise RegionError(
                    f"region '{region['name']}': no column for "
                    f"{axis}='{region[axis]}' in the result table")
            cols.append(col)
        mask &= point_in_poly(df[cols[0]].to_numpy(float),
                              df[cols[1]].to_numpy(float), poly)
    where = region.get("where")
    if where:
        try:
            hit = np.asarray(df.eval(where))
        except Exception:
            # eval covers the arithmetic/comparison expressions; query is the
            # fallback for the ones only it parses (the same syntax
            # bulk_plot's --where takes)
            try:
                hit = df.index.isin(df.query(where).index)
            except Exception as e:
                raise RegionError(f"region '{region['name']}': bad 'where' "
                                  f"expression ({e})")
        hit = np.asarray(hit)
        if hit.dtype != bool:
            raise RegionError(f"region '{region['name']}': 'where' must be a "
                              f"boolean expression")
        mask &= hit
    return mask


# ---------------------------------------------------------------------------
# region file
# ---------------------------------------------------------------------------

def load_regions(path, campaign=None):
    """Parse and validate a region file. `campaign` (a loaded campaign dict)
    enables the checks that need it: that a setup's 'from' names something
    the campaign defines, and that the recipes it uses are configured.

    Returns the parsed dict with defaults filled in ('adopt', region names).
    """
    p = Path(path)
    try:
        spec = json.loads(p.read_text())
    except FileNotFoundError:
        raise RegionError(f"no such region file: {p}")
    except json.JSONDecodeError as e:
        raise RegionError(f"{p}: invalid JSON ({e})")
    if not isinstance(spec, dict):
        raise RegionError(f"{p}: the region file must be a JSON object")

    setups = spec.setdefault("setups", {})
    if not isinstance(setups, dict):
        raise RegionError(f"{p}: 'setups' must be an object "
                          f"{{name: setup}}")
    names = [c["name"] for c in (campaign or {}).get("candidates", [])]
    for name, s in setups.items():
        if not isinstance(s, dict):
            raise RegionError(f"setup '{name}': must be an object")
        src = s.get("from")
        if src is None:
            if not s.get("griddirectories"):
                raise RegionError(
                    f"setup '{name}': a setup without 'from' is a full "
                    f"candidate block and needs 'griddirectories'")
        elif campaign is not None and src not in RECIPES and src not in names:
            raise RegionError(
                f"setup '{name}': from='{src}' is neither a campaign "
                f"candidate ({', '.join(names) or 'none'}) nor a recipe "
                f"({', '.join(RECIPES)})")
        if campaign is not None and src == "composite" \
                and not (campaign.get("composite") or {}).get("sdb"):
            raise RegionError(
                f"setup '{name}': from='composite' needs the campaign's "
                f"'composite' block (sdb grids + companions)")

    regions = spec.setdefault("regions", [])
    if not isinstance(regions, list):
        raise RegionError(f"{p}: 'regions' must be a list")
    seen = set()
    for i, r in enumerate(regions):
        if not isinstance(r, dict):
            raise RegionError(f"{p}: region {i} must be an object")
        r.setdefault("name", f"region_{i}")
        if r["name"] in seen:
            raise RegionError(f"duplicate region name '{r['name']}'")
        seen.add(r["name"])
        poly = r.get("polygon")
        if poly:
            if len(poly) < 3 or any(len(v) != 2 for v in poly):
                raise RegionError(
                    f"region '{r['name']}': 'polygon' needs at least 3 "
                    f"[x, y] vertices")
            for axis in ("x", "y"):
                if not r.get(axis):
                    raise RegionError(
                        f"region '{r['name']}': a polygon needs '{axis}' "
                        f"(the column it is drawn in)")
        elif not r.get("where"):
            raise RegionError(f"region '{r['name']}': needs a 'polygon', a "
                              f"'where', or both")
        r["adopt"] = r.get("adopt", "better")
        if r["adopt"] not in ADOPT_MODES:
            raise RegionError(f"region '{r['name']}': 'adopt' must be one of "
                              f"{', '.join(ADOPT_MODES)}")
        rs = r.setdefault("setups", [])
        if not isinstance(rs, list):
            raise RegionError(f"region '{r['name']}': 'setups' must be a list")
        for s in rs:
            if s not in setups:
                raise RegionError(f"region '{r['name']}': unknown setup "
                                  f"'{s}' (defined: "
                                  f"{', '.join(setups) or 'none'})")
    return spec


def campaign_path(spec, region_file):
    """The campaign JSON a region file refers to, resolved relative to the
    region file itself when it is a relative path that does not exist from
    the working directory."""
    c = spec.get("campaign")
    if not c:
        return None
    p = Path(c)
    if not p.exists():
        alt = Path(region_file).parent / c
        if alt.exists():
            return alt
    return p


# ---------------------------------------------------------------------------
# setup -> candidate
# ---------------------------------------------------------------------------

def setup_candidates(campaign, name, spec, meta, rec):
    """The fit candidates one setup runs for one star.

    `meta` is the star's prepared metadata (sed_local.prepare_star), `rec` the
    flat record the recipes read the base fit's result from (the stored result
    row merged over meta). Returns a list of candidate dicts, named
    rg_<setup>[_<companion>].

    Import-time-free of bulk_fit: it is imported here so that bulk_plot can
    use the geometry half of this module without pulling the fitter in."""
    import bulk_fit
    src = spec.get("from")
    patch = spec.get("patch") or {}
    label = RG_PREFIX + name

    if src == "composite":
        cp = deep_merge(campaign["composite"], patch)
        if not cp.get("companions"):
            raise RegionError(f"setup '{name}': the patched composite block "
                              f"has no companions")
        camp = dict(campaign)
        camp["composite"] = cp
        out = []
        for comp in cp["companions"]:
            c = bulk_fit.composite_candidate(camp, comp, rec)
            c["name"] = f"{label}_{comp['name']}"
            out.append(c)
        return out

    if src == "binary":
        rf = deep_merge(campaign["refit"], patch)
        camp = dict(campaign)
        camp["refit"] = rf
        t1, t2 = _binary_teffs(rf, patch, rec)
        if t1 is None:
            return []
        c = bulk_fit.binary_candidate(camp, t1, t2, rec)
        c["name"] = label
        return [c]

    if src is None:                       # a full candidate block
        cand = {k: v for k, v in _copy(spec).items()
                if k not in ("from", "patch")}
    else:
        byname = {c["name"]: c for c in campaign["candidates"]}
        cand = patch_candidate(byname[src], patch)
    cand["name"] = label
    # per-star resolution, exactly as the fit stage does it: the ms_first
    # candidate gets its GSP-Phot seeding, everything else the coverage rules
    ms = campaign.get("ms_first")
    if ms and src == ms["candidate"]:
        return [bulk_fit.ms_candidate_for_star(campaign, cand, meta)]
    return [bulk_fit.resolve_auto_freeze(campaign, cand, meta)]


def _binary_teffs(rf, patch, rec):
    """(t1, t2) for a 'binary' setup: an explicit "teff": [t1, t2] in the
    patch, else the fitted Teff split into a hot and a cool component the way
    plan_refits does for HRD-gap stars, else the GSP-Phot value +- binary_dt.
    (None, None) when the star offers no temperature at all."""
    teff = patch.get("teff")
    if teff is not None:
        if len(teff) != 2:
            raise RegionError("a 'binary' setup's patch 'teff' must be "
                              "[t1, t2]")
        return float(teff[0]), float(teff[1])
    dt = float(rf.get("binary_dt", 1000.0))
    for key, split in (("p_c1_teff", "ratio"), ("teff_gspphot", "offset")):
        v = rec.get(key)
        try:
            v = float(v)
        except (TypeError, ValueError):
            continue
        if not math.isfinite(v) or v <= 0:
            continue
        return (1.4 * v, 0.7 * v) if split == "ratio" else (v + dt, v - dt)
    return None, None


def setup_grid_sources(campaign, name, spec):
    """The {griddirectories, bpaths} blocks a setup can fit with, resolvable
    without a star -- so the mag grids a region file introduces can be built
    before the pass starts, like the campaign's own."""
    src = spec.get("from")
    patch = spec.get("patch") or {}
    label = RG_PREFIX + name
    if src == "composite":
        cp = deep_merge(campaign["composite"], patch)
        out = [dict(cp["sdb"], name=f"{label}_hot")]
        ms = {c["name"]: c for c in campaign["candidates"]}.get(
            cp.get("ms_candidate"))
        if ms:
            out.append(ms)
        return out
    if src == "binary":
        rf = deep_merge(campaign["refit"], patch)
        byname = {c["name"]: c for c in campaign["candidates"]}
        return [byname[n] for n in rf["binary_grids"] if n in byname]
    if src is None:
        return [dict(spec, name=label)]
    byname = {c["name"]: c for c in campaign["candidates"]}
    return [dict(patch_candidate(byname[src], patch), name=label)]


def setup_names(campaign, name, spec):
    """The candidate names a setup will produce, without needing a star (for
    the dry run's bookkeeping and the output-column plan)."""
    label = RG_PREFIX + name
    if spec.get("from") == "composite":
        cp = deep_merge(campaign["composite"], spec.get("patch") or {})
        return [f"{label}_{c['name']}" for c in cp.get("companions", [])]
    return [label]
