#!/usr/bin/env python3
"""bulk_fit.py -- bulk SED fitting of the local parquet SED tables with
sedfit, trying several grid / initial-value candidates per star and keeping
the best solution.

Everything is declared in one campaign JSON (see configs/campaign_example.json):
paths (sedfit, refdata, SED table), a star selection, shared fit settings, and
a list of *candidates* -- each a named combination of model grid(s) and
initial parameter values (`par` / `par_full`, same syntax as a sedfit
config). Every selected star is fitted once per candidate and the winner is
the candidate with the smallest (norm_chi_red, chisqr_reduced): sedfit
normalises chi2_red > 1 fits to 1 by adding excess noise `norm_chi_red`, so
that pair orders solutions by actual fit quality.

The campaign is processed ONE HEALPix pixel at a time (bounded memory; a
100M-star table never lives in RAM), and every pixel's result table is
written before the next pixel is fitted, which makes runs resumable: a
pixel whose out_root table already exists is skipped, so interrupting and
rerunning the same command continues where the run stopped (--overwrite
refits). While one pixel is being fitted by the sedfit processes, the NEXT
pixel is loaded, joined and prepared in a background thread, so the
per-star preparation stays off the critical path.

The work tree is scratch space: every file in it (photometry.dat,
star_meta.json, the per-candidate configs and result text files) is either
regenerated from the SED table + campaign or fully parsed into the output
parquet. The script therefore cleans up after itself BY DEFAULT: once a
pixel's results are collected, its per-star workdirs, the pixel dir and its
sedfit logs are deleted, bounding the work tree to ~one pixel in flight
(essential at 100M-star scale, where keeping the workdirs costs terabytes
and hundreds of millions of inodes). Logs of a unit whose sedfit runs
failed or produced missing results are kept for debugging. Use --keep-work
(or campaign "clean": false) to keep everything instead.

Pipeline per HEALPix pixel file (fully offline):
  0. Mag-grid preprocessing (once per campaign): every candidate grid gets
     a precomputed per-band magnitude grid (<griddir>/mag/,
     `sedfit --premag`) that replaces the per-fit passband integration;
     rebuilt only when the passbands (filter archive / GaiaXP boxes)
     change. Fits default to the bulk fast paths (error_mode "covar",
     nMC 0, use_mag_grid, fast_ext) -- deliberately NOT ISIS-parity; see
     DEFAULT_FIT.
  1. Optional per-pixel joins: the local Gaia store (`gaia_store`) attaches
     corrected parallaxes (fallback: uncorrected) + GSP-Phot priors; the
     reddening join (`reddening: "table"` + `reddening_tables`, the
     photometry pipeline's precomputed per-pixel shards or the E4455 columns
     merged into the SED table itself as in sed_qmost) attaches E(44-55) at
     the star's distance and the line-of-sight total. Band columns are
     classified via `catalogs` (catalogs_use.txt; catname vs filter system)
     when configured.
  2. sed_local.prepare_star writes photometry.dat + astrometry header per
     star.
  3. Fits: with `ms_first`, the named (main-sequence) candidate runs first
     for every star, Teff initialised from Gaia GSP-Phot and logg from a
     ZAMS estimate; stars whose fit is good (excess noise below
     accept_norm_chi_red) AND plausible against the MS mass-radius relation
     skip the remaining candidates. Everything else (or without `ms_first`:
     everything) is fitted with every candidate. Config lists are grouped by
     candidate so sedfit --multi reloads each model grid once per process,
     split over N parallel sedfit processes.
  4. Refit stage (campaign section "refit"; --no-refit skips it): each
     star's adopted result is checked against four triggers -- fitted
     E(44-55) redder than the local reddening-survey value ('e4455'),
     > outlier_frac of the photometry flagged as sed_outlier ('outliers'),
     an HRD position between the main sequence and the WD cooling track
     ('gap') or below the WD track ('sub_wd'). Flagged stars get targeted
     extra candidates: rf_redder (winning candidate, cooler initial Teff),
     rf_loose (winning candidate, looser outlier rejection) and rf_binary
     (a two-component fit, grids from refit.binary_grids, components
     initialised at split temperatures). The refit results compete with the
     adopted result; the overall best is adopted per star.
  5. Results are collected into one parquet (or CSV) per pixel:
     identity, per-candidate chi2 quality, ms_accepted, refit_reasons, best
     candidate, its fitted parameters (+ confidence bounds) and MC
     radius/mass/luminosity (per component for two-component solutions).

Tables written before the refit stage existed can be upgraded in place with
--refit-existing: the triggers are evaluated on the stored rows (reddening
rejoined from the survey tables), only flagged stars are refit, and each
table is rewritten atomically with the best solution adopted.

Usage:
  python scripts/bulk_fit.py configs/campaign_example.json
  python scripts/bulk_fit.py campaign.json --pixels 300 301 --max-stars 50
  python scripts/bulk_fit.py campaign.json --refit-existing
"""
import argparse
import importlib.util
import json
import math
import multiprocessing
import os
import queue
import shutil
import subprocess
import sys
import threading
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

# ---------------------------------------------------------------------------
# interpreter guard: the machine's default `python` is a foreign conda env
# without the campaign dependencies. When required modules are missing,
# re-exec this script with the known-good interpreter (override:
# SEDPP_PYTHON) instead of crashing mid-pipeline with a ModuleNotFoundError.
# ---------------------------------------------------------------------------

_PREFERRED_PYTHON = os.environ.get(
    "SEDPP_PYTHON", "/home/taurus/userdata/fmattig/miniforge3/bin/python3")
_REQUIRED_MODULES = ("numpy", "pyarrow", "astropy")
_OPTIONAL_MODULES = ("dustmaps", "rich", "psutil")


def _ensure_interpreter():
    missing = [m for m in _REQUIRED_MODULES + _OPTIONAL_MODULES
               if importlib.util.find_spec(m) is None]
    if not missing:
        return
    exe = Path(_PREFERRED_PYTHON)
    if (not os.environ.get("_SEDPP_REEXEC") and exe.is_file()
            and os.access(exe, os.X_OK)
            and Path(sys.executable).resolve() != exe.resolve()):
        print(f"bulk_fit: module(s) {', '.join(missing)} missing in "
              f"{sys.executable} -- re-executing with {exe}",
              file=sys.stderr)
        os.environ["_SEDPP_REEXEC"] = "1"
        os.execv(str(exe), [str(exe), str(Path(__file__).resolve()),
                            *sys.argv[1:]])
    hard = [m for m in missing if m in _REQUIRED_MODULES]
    if hard:
        sys.exit(f"bulk_fit: missing required module(s) "
                 f"{', '.join(hard)} in {sys.executable}.\n"
                 f"Run with {_PREFERRED_PYTHON} (or set SEDPP_PYTHON to an "
                 f"interpreter that has pyarrow/astropy).")
    print(f"bulk_fit: optional module(s) {', '.join(missing)} unavailable "
          f"in {sys.executable} -- continuing with reduced functionality",
          file=sys.stderr)


_ensure_interpreter()

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sed_local  # noqa: E402
from bulk_tui import Dashboard  # noqa: E402

NAN = float("nan")


# ---------------------------------------------------------------------------
# campaign config
# ---------------------------------------------------------------------------

DEFAULT_FIT = {
    "conf_level": 0,
    "apply_ZPO_corr": 1,
    "remove_outliers": 5,
    # bulk fast paths (not ISIS-parity, validated against the parity path):
    # covariance errors instead of the conf-limit loop, analytic R/M/L error
    # propagation instead of the MC, precomputed per-band mag grids instead
    # of flux interpolation + passband integration, fast 10^x extinction.
    "error_mode": "covar",
    "nMC": 0,
    "use_mag_grid": 1,
    "fast_ext": 1,
    "mc_seed": 42,
    # only relevant when a campaign switches error_mode back to "conf":
    # degenerate bulk fits can "improve" by micro-amounts forever in the
    # conf-limit loop; cap the restart cycles (sedfit default 1000 = ISIS)
    "max_conf_restarts": 10,
}

# targeted second-chance refits ("refit" campaign section; see refit_reasons)
REFIT_DEFAULTS = {
    "enable": True,
    # trigger 'e4455': fitted E(44-55) redder than the reddening-survey value
    # by more than e4455_nsig * sigma_fit OR by more than e4455_abs mag
    # (one-sided: only an over-reddened fit indicates a wrongly-blue Teff).
    # The sigma criterion additionally requires the difference to exceed
    # e4455_floor mag: bulk sigmas are ~0.05 mag, so without the floor half
    # the catalogue is "significantly" off by amounts a refit cannot improve
    "e4455_nsig": 1.0,
    "e4455_abs": 0.25,
    "e4455_floor": 0.05,
    # trigger 'outliers': fraction of prepared flag-0 points the fit flagged
    # as sed_outlier
    "outlier_frac": 0.25,
    "loose_outliers": 10,     # remove_outliers for the rf_loose refit
    # rf_redder initial Teff: min(teff_gspphot, redder_factor * fitted Teff)
    "redder_factor": 0.7,
    # rf_binary initial Teffs: teff_gspphot +- binary_dt (K); HRD-gap stars
    # use 1.4 / 0.7 * the fitted Teff instead (hot + cool component)
    "binary_dt": 1000.0,
    # the two candidates whose (first) grids form the two-component model;
    # default: the ms_first candidate (or the first candidate) twice
    "binary_grids": None,
    # HRD region boundaries: the WD cooling track is the constant-radius
    # line L(R=wd_radius, Teff); 'sub_wd' = more than wd_margin_dex below
    # it, 'gap' = between wd_margin_dex above it and ms_margin_dex below
    # the ZAMS luminosity
    "wd_radius": 0.013,
    "wd_margin_dex": 0.4,
    "ms_margin_dex": 0.5,
}

# fixed refit candidate names (stable output columns)
RF_REDDER, RF_LOOSE, RF_BINARY = "rf_redder", "rf_loose", "rf_binary"


def load_campaign(path):
    c = json.loads(Path(path).read_text())
    for key in ("sedfit", "refdata", "sed_dir", "work_root", "out_root",
                "candidates"):
        if key not in c:
            sys.exit(f"campaign config: missing '{key}'")
    names = [cand["name"] for cand in c["candidates"]]
    if len(set(names)) != len(names):
        sys.exit("campaign config: candidate names must be unique")
    # jobs: "auto" (or 0/None) = all available cores
    c.setdefault("jobs", "auto")
    if c["jobs"] in (None, 0, "auto"):
        c["jobs"] = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") \
            else (os.cpu_count() or 4)
    # prep workers: parallel parquet->row conversion + per-star file writes
    # in the prefetch stage (0 or 1 = serial, the pre-round-4 behaviour)
    c.setdefault("prep_jobs", "auto")
    if c["prep_jobs"] in (None, "auto"):
        c["prep_jobs"] = min(8, c["jobs"])
    c["prep_jobs"] = int(c["prep_jobs"])
    c.setdefault("premag", True)  # build/refresh mag grids before fitting
    c.setdefault("clean", True)   # delete per-star workdirs after collection
    c.setdefault("distance", "parallax")     # parallax | bj_geo | bj_pgeo
    c.setdefault("reddening", "sfd")     # sfd | none | table | <E(B-V)>
    c.setdefault("keep_blends", False)
    # stars with fewer good photometry points are skipped outright: the SED
    # is unconstrained and outlier removal can leave fewer points than free
    # parameters
    c.setdefault("min_points", 5)
    c.setdefault("selection", {})
    # optional local refdata / catalogue paths (fully offline operation):
    c.setdefault("catalogs", None)          # catalogs_use.txt
    c.setdefault("gaia_store", None)        # big_surveys/store/gaia_edr3
    c.setdefault("reddening_tables", None)  # precomputed reddening shards
    # reddening "table" without 'reddening_tables' is allowed when the SED
    # table itself carries the merged E4455_bj/E4455_los columns (sed_qmost);
    # sed_local errors out per pixel if neither source is available.
    if c["catalogs"]:
        sed_local.load_catalogs(c["catalogs"])
    # optional MS-first mode: fit the named candidate for every star first
    # (Teff init from Gaia GSP-Phot, ZAMS logg); stars whose MS fit is good
    # AND plausible against the MS mass-radius relation skip the remaining
    # candidates.
    ms = c.get("ms_first")
    if ms:
        if ms.get("candidate") not in {n for n in names}:
            sys.exit("campaign config: ms_first.candidate must name a "
                     "candidate")
        # thresholds tuned for faint survey stars (weak parallaxes make the
        # MC mass/radius noisy and photometric logg is barely constrained)
        ms.setdefault("accept_norm_chi_red", 0.1)  # mag of excess noise
        ms.setdefault("mr_tol_dex", 0.3)   # |log10 R - log10 R_MS(M)| limit
        # use the mass-radius check only when the R/M relative 1-sigma is
        # below this; noisier estimates (weak parallax) use the logg range
        ms.setdefault("mr_max_rel_err", 1.0)
        ms.setdefault("logg_range", [3.4, 5.6])  # fallback when R/M are NaN
    c["fit"] = {**DEFAULT_FIT, **c.get("fit", {})}
    # targeted refit stage ("refit": false disables it entirely)
    if any(n.startswith("rf_") for n in names):
        sys.exit("campaign config: candidate names must not start with "
                 "'rf_' (reserved for the refit stage)")
    rf_cfg = c.get("refit")
    rf = {**REFIT_DEFAULTS, **(rf_cfg if isinstance(rf_cfg, dict) else {})}
    if rf_cfg is False:
        rf["enable"] = False
    if rf["binary_grids"] is None:
        base = (c.get("ms_first") or {}).get("candidate") or names[0]
        rf["binary_grids"] = [base, base]
    if (len(rf["binary_grids"]) != 2
            or any(n not in names for n in rf["binary_grids"])):
        sys.exit("campaign config: refit.binary_grids must name two "
                 "candidates (their first grids become the two components)")
    c["refit"] = rf
    return c


# ---------------------------------------------------------------------------
# main-sequence helpers (ms_first mode)
# ---------------------------------------------------------------------------

# crude ZAMS logg(Teff) (piecewise-linear in log10 Teff; from ZAMS M-R-Teff
# tables) -- only an initial value for the fit, accuracy ~0.1 dex suffices
_ZAMS_LOGG = [(3000.0, 4.85), (4000.0, 4.65), (5800.0, 4.44), (7300.0, 4.30),
              (9800.0, 4.15), (20000.0, 4.05), (40000.0, 3.95)]


def zams_logg(teff):
    pts = _ZAMS_LOGG
    lt = math.log10(max(teff, 1.0))
    if lt <= math.log10(pts[0][0]):
        return pts[0][1]
    for (t0, g0), (t1, g1) in zip(pts, pts[1:]):
        if teff <= t1:
            f = (lt - math.log10(t0)) / (math.log10(t1) - math.log10(t0))
            return g0 + f * (g1 - g0)
    return pts[-1][1]


def ms_radius(mass):
    """MS mass-radius relation (Demircan & Kahraman 1991), R/Rsun."""
    return 1.06 * mass ** 0.945 if mass < 1.66 else 1.33 * mass ** 0.555


def ms_plausible(res, ms):
    """Is a fit result consistent with a main-sequence star?  Mass-radius
    check when R and M are actually constrained (relative 1-sigma below
    ms_mr_max_rel_err), with the tolerance widened by the propagated
    uncertainty of log(R/R_MS(M)); else the fitted logg must look dwarf-like.
    (The analytic nMC=0 error propagation returns R/M for weak parallaxes
    where the MC used to yield NaN -- without the gate those meaningless
    point estimates would drive the acceptance.)"""
    m, r = res.get("p_c1_M", NAN), res.get("p_c1_R", NAN)
    if math.isfinite(m) and math.isfinite(r) and m > 0 and r > 0:
        def rel_halfwidth(name, value):
            lo, hi = res.get(f"{name}_lo", NAN), res.get(f"{name}_hi", NAN)
            if not (math.isfinite(lo) and math.isfinite(hi) and hi >= lo):
                return None
            return (hi - lo) / (2 * value)
        sr = rel_halfwidth("p_c1_R", r)
        sm = rel_halfwidth("p_c1_M", m)
        if sr is not None and sm is not None \
                and max(sr, sm) <= ms["mr_max_rel_err"]:
            slope = 0.945 if m < 1.66 else 0.555  # dlogR_MS/dlogM
            sig = math.hypot(sr, slope * sm) / math.log(10)
            return abs(math.log10(r) - math.log10(ms_radius(m))) \
                <= ms["mr_tol_dex"] + sig
        # R/M unconstrained (weak parallax): fall through to the logg check
    lo, hi = ms["logg_range"]
    logg = res.get("p_c1_logg", NAN)
    return math.isfinite(logg) and lo <= logg <= hi


def ms_accept(res, ms):
    """Full acceptance: fit quality (excess noise below the threshold) and
    MS plausibility."""
    if res is None:
        return False
    n = res["norm_chi_red"]
    if not (math.isfinite(n) and n <= ms["accept_norm_chi_red"]):
        return False
    return ms_plausible(res, ms)


_grid_trange_cache = {}


def grid_ranges(campaign, cand):
    """(teff_min, teff_max, logg_min, logg_max) of the candidate's first
    model grid (grid.fits), for clamping per-star initial values."""
    key = cand["name"]
    if key in _grid_trange_cache:
        return _grid_trange_cache[key]
    gdir = cand["griddirectories"][0]
    for bp in cand.get("bpaths", ["./"]):
        p = Path(bp) / gdir / "grid.fits"
        if p.exists():
            break
    else:
        sys.exit(f"candidate {cand['name']}: grid.fits not found under "
                 f"bpaths")
    from astropy.io import fits as pf
    import numpy as np
    with pf.open(p) as h:
        d = h[1].data
        t = np.unique(np.concatenate([np.atleast_1d(x) for x in d["t"]]))
        g = np.unique(np.concatenate([np.atleast_1d(x) for x in d["g"]]))
    r = (float(t.min()), float(t.max()), float(g.min()), float(g.max()))
    _grid_trange_cache[key] = r
    return r


def ms_candidate_for_star(campaign, cand, meta):
    """Per-star copy of the MS candidate with Teff/logg initial values from
    Gaia GSP-Phot (clamped into the grid) and a ZAMS logg estimate.
    Parameters frozen in the campaign keep their configured value (e.g. a
    campaign that freezes c*_logg is not overridden by the ZAMS estimate)."""
    tmin, tmax, gmin, gmax = grid_ranges(campaign, cand)
    teff = meta.get("teff_gspphot")
    if teff is None or not math.isfinite(teff):
        return cand  # no prior: keep the configured initial values
    teff = min(max(teff, tmin), tmax)
    logg = min(max(zams_logg(teff), gmin), gmax)
    out = dict(cand)
    par = {k: list(v) for k, v in cand["par"].items()}
    for name, val in (("c*_teff", round(teff, 1)), ("c*_logg", round(logg, 3))):
        if name in par["name"]:
            i = par["name"].index(name)
            if par["freeze"][i]:  # frozen in the campaign: keep its value
                continue
            par["value"][i] = val
        else:
            par["name"].append(name)
            par["value"].append(val)
            par["freeze"].append(0)
    out["par"] = par
    return out


def _passes(sel, row):
    if sel.get("max_ruwe") is not None:
        ruwe = row.get("ruwe")
        if ruwe is not None and math.isfinite(ruwe) \
                and ruwe > sel["max_ruwe"]:
            return False
    if sel.get("min_surveys") is not None:
        ns = row.get("n_surveys") or 0
        if ns < sel["min_surveys"]:
            return False
    return True


def _result_exists(base):
    return (base.with_suffix(".parquet").exists()
            or base.with_suffix(".csv").exists())


def plan_batches(campaign, args, out_root, dash):
    """The campaign's pending work units as (selection, [(pixel, out_base)],
    star estimate): one unit per HEALPix pixel (or a single by-id unit),
    resume-skipping every unit whose result table already exists (--overwrite
    refits). The star count is a cheap pre-selection estimate from the
    parquet metadata, for the dashboard only."""
    sel = dict(campaign["selection"])
    if args.pixels:
        sel["pixels"] = args.pixels
        sel.pop("ids", None)
    if args.max_stars:
        sel["max_stars"] = args.max_stars
    sed = campaign["sed_dir"]
    if sel.get("ids"):
        base = out_root / "byid"
        if _result_exists(base) and not args.overwrite:
            dash.log("resume: the by-id results exist -- nothing to do "
                     "(--overwrite refits)")
            return sel, [], 0
        est = len(sel["ids"])
        return sel, [(None, base)], min(est, sel.get("max_stars") or est)
    pixels = sel.get("pixels") or sed_local.list_pixels(sed)
    pending, n_done = [], 0
    for pix in pixels:
        base = out_root / f"hpx_{pix:07d}"
        if _result_exists(base) and not args.overwrite:
            n_done += 1
        else:
            pending.append((pix, base))
    if n_done:
        dash.log(f"resume: {n_done}/{len(pixels)} pixel(s) already have "
                 f"results -- skipped (--overwrite refits)")
    est = sum(sed_local.pixel_nrows(sed, pix) for pix, _ in pending)
    if sel.get("max_stars"):
        est = min(est, sel["max_stars"])
    return sel, pending, est


def _prep_rows(campaign, rows, pixdir):
    """Prepare joined rows into per-star dirs, pre-writing EVERY candidate's
    config alongside (configs only depend on the meta; writing them here --
    in the parallel prep workers, overlapped with the previous unit's fits --
    keeps all per-star file writes off the serial fit-phase critical path,
    where 20k of them contend with the collector's cleanup for the disk).
    Returns ([(stardir, meta)], {stardir: {candidate name: config path}},
    n_skipped)."""
    ms = campaign.get("ms_first")
    stars, cfgs, n_skip = [], {}, 0
    for row in rows:
        stardir = pixdir / str(int(row["u_obj_id"]))
        meta = sed_local.prepare_star(
            row, stardir, campaign["distance"], campaign["reddening"],
            campaign["keep_blends"], campaign["min_points"])
        if meta is None:
            n_skip += 1
            continue
        stars.append((stardir, meta))
        percand = {}
        for cand in campaign["candidates"]:
            if ms and cand["name"] == ms["candidate"]:
                cand = ms_candidate_for_star(campaign, cand, meta)
            percand[cand["name"]] = write_config(campaign, cand, stardir,
                                                 meta)
        cfgs[stardir] = percand
    return stars, cfgs, n_skip


def _prep_chunk(campaign, sel, pix, lo, hi, pixdir):
    """Prep-pool worker: rows [lo, hi) of one pixel file -> filtered, joined
    and prepared per-star dirs (spawn workers rebuild the module state the
    main process set up in load_campaign: the catalogs_use lookup)."""
    if campaign["catalogs"] and sed_local._catalogs is None:
        sed_local.load_catalogs(campaign["catalogs"])
    rows = [r for r in sed_local.pixel_rows_slice(campaign["sed_dir"], pix,
                                                  lo, hi)
            if _passes(sel, r)]
    if campaign["gaia_store"]:
        sed_local.attach_gaia(rows, campaign["gaia_store"], pix)
    if campaign["reddening"] == "table":
        sed_local.attach_reddening_table(
            rows, campaign["reddening_tables"], pix)
    stars, cfgs, n_skip = _prep_rows(campaign, rows, Path(pixdir))
    return stars, cfgs, len(rows), n_skip


def load_batch(campaign, sel, work_root, pix, limit, log, pool=None):
    """Load, filter, join and prepare ONE work unit (a pixel, or the by-id
    selection when pix is None). Returns ([(stardir, meta)],
    {stardir: {candidate: config path}}, n_selected, n_skipped). Runs in the
    prefetch thread; only log() touches the UI. With `pool`, a full pixel is
    prepped in parallel chunks (the by-id / max_stars paths stay serial: the
    star budget is order-dependent)."""
    sed = campaign["sed_dir"]
    t0 = time.time()
    label = f"pixel {pix}" if pix is not None else "by-id selection"
    pixdir = work_root / (f"hpx_{pix:07d}" if pix is not None else "byid")
    if pix is not None and pool is not None and limit is None:
        nrows = sed_local.pixel_nrows(sed, pix)
        nchunks = max(1, min(campaign["prep_jobs"],
                             (nrows + 999) // 1000))
        step = (nrows + nchunks - 1) // nchunks
        futs = [pool.submit(_prep_chunk, campaign, sel, pix, lo,
                            min(lo + step, nrows), str(pixdir))
                for lo in range(0, nrows, step)]
        stars, cfgs, n_sel, n_skip = [], {}, 0, 0
        for f in futs:
            s, m, ns, nk = f.result()
            stars += s
            cfgs.update(m)
            n_sel += ns
            n_skip += nk
    else:
        if pix is None:
            rows = []
            for uid in sel["ids"]:
                row = sed_local.row_by_id(sed, uid)
                if row is None:
                    log(f"WARNING: u_obj_id {uid} not in {sed}")
                elif _passes(sel, row):
                    rows.append(row)
        else:
            rows = [r for r in sed_local.pixel_rows(sed, pix)
                    if _passes(sel, r)]
        if limit is not None:
            rows = rows[:max(limit, 0)]
        if campaign["gaia_store"]:
            if pix is None:  # by-id selection: rows carry their own pixel
                for row in rows:
                    sed_local.attach_gaia([row], campaign["gaia_store"],
                                          row["_pixel"])
            else:
                sed_local.attach_gaia(rows, campaign["gaia_store"], pix)
        if campaign["reddening"] == "table":
            sed_local.attach_reddening_table(
                rows, campaign["reddening_tables"], pix)
        stars, cfgs, n_skip = _prep_rows(campaign, rows, pixdir)
        n_sel = len(rows)
    log(f"{label}: prepared {len(stars)} stars ({n_skip} skipped: fewer "
        f"than {campaign['min_points']} usable points) in "
        f"{time.time() - t0:.1f}s")
    return stars, cfgs, n_sel, n_skip


def prepared_batches(campaign, sel, pending, work_root, log, pool=None):
    """Generator over the prepared work units: (pix, out_base, stars,
    cfgs, n_skip). Enforces the global max_stars budget across units."""
    left = sel.get("max_stars")
    for pix, base in pending:
        stars, cfgs, n_sel, n_skip = load_batch(campaign, sel, work_root,
                                                pix, left, log, pool)
        if left is not None:
            left -= n_sel
        yield pix, base, stars, cfgs, n_skip
        if left is not None and left <= 0:
            return


_SENTINEL = object()


def prefetched(gen, depth=1):
    """Iterate `gen` through a background thread that keeps up to `depth`
    items ready: the next pixel is loaded and prepared WHILE the current one
    is being fitted, so the (single-threaded) prep never blocks the fit
    processes between pixels."""
    q = queue.Queue(maxsize=depth)
    err = []

    def worker():
        try:
            for item in gen:
                q.put(item)
        except BaseException as e:   # re-raised on the consumer side
            err.append(e)
        finally:
            q.put(_SENTINEL)

    threading.Thread(target=worker, daemon=True).start()
    while True:
        item = q.get()
        if item is _SENTINEL:
            if err:
                raise err[0]
            return
        yield item


# ---------------------------------------------------------------------------
# mag-grid preprocessing (sedfit --premag)
# ---------------------------------------------------------------------------

def resolve_griddir(cand, gdir):
    """Resolve a candidate grid directory against its bpaths."""
    for bp in cand.get("bpaths", ["./"]):
        p = Path(bp) / gdir
        if (p / "grid.fits").exists():
            return p
    sys.exit(f"candidate {cand['name']}: grid {gdir} not found under bpaths")


def gaiaxp_boxes():
    """Box passband names ('l0_l1') of all GaiaXP bands known to the loaded
    catalogs table -- the fixed universe of synthetic tophat boxes that the
    mag grids must cover."""
    cats = getattr(sed_local, "_catalogs", None) or {}
    return sorted({band for (_, system, band, _) in cats.values()
                   if system == "GaiaXP"})


def ensure_mag_grids(campaign, dash):
    """Build/refresh the precomputed mag grid (<griddir>/mag/) of every
    candidate grid via `sedfit --premag`. Cheap when up to date: sedfit
    compares the manifest (filter-archive hash + box coverage) and exits
    immediately unless the passbands changed."""
    if not campaign.get("premag", True):
        return
    boxes = gaiaxp_boxes()
    dirs = sorted({str(resolve_griddir(cand, g))
                   for cand in campaign["candidates"]
                   for g in cand["griddirectories"]})
    for gdir in dirs:
        cmd = [campaign["sedfit"], "--premag", gdir, campaign["refdata"],
               *boxes]
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, text=True,
                                env=_sedfit_env())
        phase = False
        done = 0
        for line in proc.stdout:
            tok = line.split()
            if not tok or tok[0] != "PREMAG":
                continue
            if tok[1] == "UPTODATE":
                dash.log(f"mag grid up-to-date: {gdir}")
            elif tok[1] == "DONE":
                dash.log(f"mag grid ready: {gdir} ({tok[2]} nodes)")
            elif len(tok) == 3:
                if not phase:
                    dash.set_phase(f"premag {Path(gdir).parent.name}",
                                   int(tok[2]), count_stars=False, fits=False)
                    phase = True
                dash.step(int(tok[1]) - done)
                done = int(tok[1])
                dash.tick()
        if proc.wait() != 0:
            sys.exit(f"sedfit --premag failed for {gdir} "
                     f"(rerun: {' '.join(cmd)})")


# ---------------------------------------------------------------------------
# sedfit configs + execution
# ---------------------------------------------------------------------------

def _sedfit_env():
    """sedfit links conda's OpenBLAS (via GSL), which spawns one spin-waiting
    thread per core in EVERY sedfit process; with `jobs` processes that
    oversubscribes the machine jobs-fold, and the spinning alone costs ~30%
    of the per-fit CPU. The fits' BLAS calls are tiny -- pin to one thread."""
    return {**os.environ,
            "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"}


def write_config(campaign, cand, stardir, meta):
    """One sedfit config for (star, candidate); returns its path."""
    fit = {**campaign["fit"], **cand.get("fit", {})}
    cfg = {
        "star": f"uid{meta['u_obj_id']}",
        "coordinates": {"ra": meta["ra"], "dec": meta["dec"]},
        "griddirectories": cand["griddirectories"],
        "bpaths": cand.get("bpaths", ["./"]),
        "refdata": campaign["refdata"],
        "workdir": str(stardir),
        "outdir": str(stardir / f"cand_{cand['name']}"),
        **fit,
    }
    if "par" in cand:
        cfg["par"] = cand["par"]
    if "par_full" in cand:
        cfg["par_full"] = cand["par_full"]
    if "fix_distance" in meta:
        cfg["fix_distance"] = meta["fix_distance"]
        cfg["fix_distance_err"] = meta["fix_distance_err"]
    path = stardir / f"cand_{cand['name']}.json"
    path.write_text(json.dumps(cfg, indent=1))
    # a result file left over from a previous run would be mistaken for this
    # run's output (by the progress polling AND by parse_result)
    stale = stardir / f"cand_{cand['name']}" / "photometry_results.txt"
    stale.unlink(missing_ok=True)
    _parse_cache.pop(str(stardir / f"cand_{cand['name']}"), None)
    return path


def run_multi(campaign, config_paths, log_dir, dash=None, clean=False):
    """Run the configs through `sedfit --multi`, `jobs` processes in
    parallel. Config order is preserved within each job list (grouped by
    candidate by the caller -> each process reloads grids rarely).

    While the processes run, completion is tracked by polling each config's
    result file (<stardir>/cand_X/photometry_results.txt) and reported to
    the dashboard: fits done, plus stars done once ALL of a star's configs
    in this batch have results.

    With `clean`, log_dir is deleted when every fit succeeded; the logs of
    units with failures/missing results are kept for debugging."""
    jobs = max(1, int(campaign["jobs"]))
    log_dir.mkdir(parents=True, exist_ok=True)
    chunks = [config_paths[i::jobs] for i in range(jobs)]
    procs = []
    for i, chunk in enumerate(c for c in chunks if c):
        lst = log_dir / f"configs_{i}.txt"
        lst.write_text("".join(str(p) + "\n" for p in chunk))
        log = open(log_dir / f"job_{i}.log", "w")
        procs.append((subprocess.Popen(
            [campaign["sedfit"], "--multi", str(lst)],
            stdout=log, stderr=subprocess.STDOUT, env=_sedfit_env()), log))

    # cand_X.json -> cand_X/photometry_results.txt written on fit completion
    pending = {p: p.parent / p.stem / "photometry_results.txt"
               for p in config_paths}
    cfgs_left = {}   # stardir -> configs of this batch still running
    for p in config_paths:
        cfgs_left[p.parent] = cfgs_left.get(p.parent, 0) + 1
    poll = min(5.0, max(1.0, len(pending) / 2e5))
    while True:
        alive = any(p.poll() is None for p, _ in procs)
        done = [c for c, m in pending.items() if m.exists()]
        n_stars = 0
        for c in done:
            del pending[c]
            cfgs_left[c.parent] -= 1
            if cfgs_left[c.parent] == 0:
                n_stars += 1
        if dash:
            dash.batch_advance(len(done), n_stars if dash.count_stars else 0)
            dash.tick(force=not alive)
        if not alive:
            break
        time.sleep(poll)

    fails = 0
    for p, log in procs:
        fails += p.wait() != 0
        log.close()
    warn = print if dash is None else dash.log
    if pending:
        warn(f"WARNING: {len(pending)} fit(s) produced no result file "
             f"(see {log_dir}/job_*.log)")
    if fails:
        warn(f"WARNING: {fails} sedfit process(es) reported failed configs "
             f"(see {log_dir}/job_*.log)")
    if clean and not pending and not fails:
        shutil.rmtree(log_dir, ignore_errors=True)


# ---------------------------------------------------------------------------
# result parsing
# ---------------------------------------------------------------------------

def _header_kv(lines):
    kv = {}
    for line in lines:
        if not line.startswith("#"):
            break
        for part in line[1:].split(";"):
            if "=" in part:
                k, _, v = part.partition("=")
                kv[k.strip()] = v.strip()
    return kv


# one candidate run is fitted once but parsed up to 4x (MS acceptance,
# refit planning, collection); the result file never changes in between, so
# memoize by outdir. write_config invalidates the entry when a candidate is
# (re)scheduled; the collect/refit cleanup pops the finished stars' entries.
_parse_cache = {}


def parse_result(outdir):
    """photometry_results.txt (+ stellar MC files) of one candidate run ->
    flat dict, or None if the fit did not produce results. Cached per
    outdir; callers must not mutate the returned dict."""
    key = str(outdir)
    if key not in _parse_cache:
        _parse_cache[key] = _parse_result_uncached(outdir)
    return _parse_cache[key]


def _parse_result_uncached(outdir):
    f = Path(outdir) / "photometry_results.txt"
    if not f.exists():
        return None
    lines = f.read_text().splitlines()
    kv = _header_kv(lines)
    out = {
        "norm_chi_red": float(kv.get("norm_chi_red", "nan")),
        "chisqr_reduced": float(kv.get("chisqr_reduced", "nan")),
        "nmag_good": int(float(kv.get("nmag_good", "0"))),
        "grid": kv.get("grid", ""),
    }
    in_table = False
    for line in lines:
        if line.startswith("index"):
            in_table = True
            continue
        if not in_table or not line.strip():
            continue
        tok = line.split()
        if len(tok) < 10:
            continue
        name = tok[1]
        if name.startswith("dummy_"):
            continue
        out[f"p_{name}"] = float(tok[2])
        out[f"p_{name}_lo"] = float(tok[6])
        out[f"p_{name}_hi"] = float(tok[7])
    for st in sorted(Path(outdir).glob("photometry_results_stellar_c*.txt")):
        for line in st.read_text().splitlines()[1:]:
            tok = line.split()
            if len(tok) >= 4:
                out[f"p_{tok[0]}"] = float(tok[1])
                out[f"p_{tok[0]}_lo"] = float(tok[2])
                out[f"p_{tok[0]}_hi"] = float(tok[3])
    return out


def quality_key(res):
    """Ordering key: smaller is better. Failed/NaN fits sort last."""
    n, c = res["norm_chi_red"], res["chisqr_reduced"]
    if not (math.isfinite(n) and math.isfinite(c)):
        return (math.inf, math.inf)
    return (n, c)


# ---------------------------------------------------------------------------
# targeted refit stage: trigger evaluation + refit candidates
# ---------------------------------------------------------------------------

# crude ZAMS log10 L(Teff) (piecewise-linear in log10 Teff) -- only an HRD
# region boundary for the refit triggers, ~0.2 dex accuracy suffices
_ZAMS_LOGL = [(3000.0, -1.9), (4000.0, -1.1), (5000.0, -0.55),
              (5772.0, -0.05), (7000.0, 0.55), (10000.0, 1.5),
              (15000.0, 2.5), (20000.0, 3.2), (30000.0, 4.2),
              (40000.0, 4.9)]


def zams_logl(teff):
    pts = _ZAMS_LOGL
    lt = math.log10(max(teff, 1.0))
    if lt <= math.log10(pts[0][0]):
        return pts[0][1]
    for (t0, l0), (t1, l1) in zip(pts, pts[1:]):
        if teff <= t1:
            f = (lt - math.log10(t0)) / (math.log10(t1) - math.log10(t0))
            return l0 + f * (l1 - l0)
    return pts[-1][1]


def wd_logl(teff, radius):
    """log10 L/Lsun of the constant-radius line (the WD cooling track for
    radius ~ 0.013 Rsun)."""
    return 2.0 * math.log10(radius) + 4.0 * math.log10(teff / 5772.0)


def _num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return NAN


def refit_reasons(campaign, rec):
    """Which refit triggers fire for one star. `rec` is a flat dict holding
    the adopted single-component fit (p_c1_teff, p_c1_L, p_E_44m55[_lo/_hi],
    nmag_good) plus the star fields (n_good_bands, E4455_3d/E4455_los_3d,
    teff_gspphot) -- either {**meta, **result} in the pipeline or an output
    row (+ rejoined reddening) in the --refit-existing post-pass.

      e4455    fitted E(44-55) redder than the survey value (wrongly blue)
      outliers > outlier_frac of the prepared points flagged as sed_outlier
      gap      HRD position between the main sequence and the WD track
      sub_wd   HRD position below the WD cooling track
    """
    rf = campaign["refit"]
    reasons = []
    e_fit, e_ref = _num(rec.get("p_E_44m55")), _num(rec.get("E4455_3d"))
    if not math.isfinite(e_ref):
        e_ref = _num(rec.get("E4455_los_3d"))
    if math.isfinite(e_fit) and math.isfinite(e_ref):
        lo, hi = _num(rec.get("p_E_44m55_lo")), _num(rec.get("p_E_44m55_hi"))
        sig = ((hi - lo) / 2.0
               if math.isfinite(lo) and math.isfinite(hi) and hi >= lo
               else NAN)
        diff = e_fit - e_ref     # one-sided: over-reddened = fit too blue
        if diff > rf["e4455_abs"] or (sig > 0 and diff > rf["e4455_floor"]
                                      and diff > rf["e4455_nsig"] * sig):
            reasons.append("e4455")
    n0, ng = _num(rec.get("n_good_bands")), _num(rec.get("nmag_good"))
    if n0 > 0 and math.isfinite(ng) and (n0 - ng) / n0 > rf["outlier_frac"]:
        reasons.append("outliers")
    teff, lum = _num(rec.get("p_c1_teff")), _num(rec.get("p_c1_L"))
    if teff > 0 and lum > 0:
        logl = math.log10(lum)
        wd = wd_logl(teff, rf["wd_radius"])
        if logl < wd - rf["wd_margin_dex"]:
            reasons.append("sub_wd")
        elif (wd + rf["wd_margin_dex"] <= logl
                <= zams_logl(teff) - rf["ms_margin_dex"]):
            reasons.append("gap")
    return reasons


def _set_teff_init(par, teff):
    """Copy of a candidate `par` block with the (c*_/c1_) Teff initial value
    replaced; None when Teff is frozen (a redder init would be pointless)."""
    par = {k: list(v) for k, v in par.items()}
    for key in ("c*_teff", "c1_teff"):
        if key in par["name"]:
            i = par["name"].index(key)
            if par["freeze"][i]:
                return None
            par["value"][i] = teff
            return par
    par["name"].append("c*_teff")
    par["value"].append(teff)
    par["freeze"].append(0)
    return par


def redder_candidate(campaign, base, rec):
    """Copy of the star's winning candidate with a cooler (redder) initial
    Teff: min(teff_gspphot, redder_factor * fitted Teff), clamped into the
    grid. None when no usable Teff exists or Teff is frozen."""
    rf = campaign["refit"]
    tmin, tmax, _, _ = grid_ranges(campaign, base)
    opts = [t for t in (_num(rec.get("teff_gspphot")),
                        rf["redder_factor"] * _num(rec.get("p_c1_teff")))
            if math.isfinite(t) and t > 0]
    if not opts:
        return None
    par = _set_teff_init(base.get("par", {"name": [], "value": [],
                                          "freeze": []}),
                         round(min(max(min(opts), tmin), tmax), 1))
    if par is None:
        return None
    out = dict(base)
    out["name"] = RF_REDDER
    out["par"] = par
    return out


def loose_candidate(campaign, base):
    """Copy of the star's winning candidate with a looser sed_outlier
    rejection threshold."""
    out = dict(base)
    out["name"] = RF_LOOSE
    out["fit"] = {**base.get("fit", {}),
                  "remove_outliers": campaign["refit"]["loose_outliers"]}
    return out


def binary_candidate(campaign, t1, t2):
    """Two-component candidate: the refit.binary_grids candidates' first
    grids stacked, their single-component par blocks translated to c1_/c2_,
    and the components' initial Teffs set to t1/t2 (clamped per grid)."""
    byname = {c["name"]: c for c in campaign["candidates"]}
    srcs = [byname[n] for n in campaign["refit"]["binary_grids"]]
    grids, bpaths = [], []
    par = {"name": [], "value": [], "freeze": []}
    pfull = {"name": [], "value": [], "freeze": [], "min": [], "max": []}
    for comp, (src, t0) in enumerate(zip(srcs, (t1, t2)), start=1):
        grids.append(src["griddirectories"][0])
        for bp in src.get("bpaths", ["./"]):
            if bp not in bpaths:
                bpaths.append(bp)
        tmin, tmax, _, _ = grid_ranges(campaign, src)
        teff = round(min(max(t0, tmin), tmax), 1)
        seen_teff = False
        p = src.get("par", {"name": [], "value": [], "freeze": []})
        for n, v, f in zip(p["name"], p["value"], p["freeze"]):
            if n.startswith(("c*_", "c1_")):
                n = f"c{comp}_" + n.split("_", 1)[1]
            if n == f"c{comp}_teff":
                v, f, seen_teff = teff, 0, True
            par["name"].append(n)
            par["value"].append(v)
            par["freeze"].append(f)
        if not seen_teff:
            par["name"].append(f"c{comp}_teff")
            par["value"].append(teff)
            par["freeze"].append(0)
        pf = src.get("par_full")
        if pf:
            for i, n in enumerate(pf["name"]):
                if n.startswith(("c*_", "c1_")):
                    n = f"c{comp}_" + n.split("_", 1)[1]
                elif comp > 1:
                    continue          # shared entries (R_55) only once
                if n in pfull["name"]:
                    continue
                pfull["name"].append(n)
                for key in ("value", "freeze", "min", "max"):
                    pfull[key].append(pf[key][i])
    out = {"name": RF_BINARY, "griddirectories": grids, "bpaths": bpaths,
           "par": par}
    if pfull["name"]:
        out["par_full"] = pfull
    return out


def plan_refits(campaign, base, rec):
    """(trigger reasons, refit candidate dicts) for one star; `base` is the
    star's winning campaign candidate, `rec` the flat record refit_reasons
    describes. No triggers -> ([], [])."""
    reasons = refit_reasons(campaign, rec)
    if not reasons:
        return [], []
    rf = campaign["refit"]
    fired = set(reasons)
    cands = []
    if fired & {"e4455", "sub_wd"}:
        c = redder_candidate(campaign, base, rec)
        if c:
            cands.append(c)
    if "outliers" in fired:
        cands.append(loose_candidate(campaign, base))
    if fired & {"e4455", "outliers", "gap"}:
        t_fit = _num(rec.get("p_c1_teff"))
        tg = _num(rec.get("teff_gspphot"))
        if "gap" in fired and t_fit > 0:
            t1, t2 = 1.4 * t_fit, 0.7 * t_fit   # hot + cool component
        elif tg > 0:
            t1, t2 = tg + rf["binary_dt"], tg - rf["binary_dt"]
        elif t_fit > 0:
            t1, t2 = t_fit + rf["binary_dt"], t_fit - rf["binary_dt"]
        else:
            t1 = None
        if t1 is not None:
            cands.append(binary_candidate(campaign, t1, t2))
    return reasons, cands


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def write_table(rows, out_path, log=print):
    if not rows:
        # a 0-row marker table: the unit is DONE (e.g. every star skipped),
        # so the resume logic must not refit it forever
        try:
            import pyarrow as pa
            import pyarrow.parquet as pq
            pq.write_table(pa.table({"u_obj_id": pa.array([], pa.int64())}),
                           out_path.with_suffix(".parquet"))
        except Exception:
            out_path.with_suffix(".csv").write_text("u_obj_id\n")
        log(f"no results for {out_path} -- wrote an empty marker table")
        return
    cols = []
    for r in rows:  # union of keys, first-seen order
        for k in r:
            if k not in cols:
                cols.append(k)
    try:
        import pyarrow as pa
        import pyarrow.parquet as pq
        table = pa.table({c: [r.get(c) for r in rows] for c in cols})
        pq.write_table(table, out_path.with_suffix(".parquet"))
        log(f"wrote {out_path.with_suffix('.parquet')} ({len(rows)} stars)")
    except Exception as e:  # pyarrow missing/typing trouble: CSV fallback
        import csv
        with open(out_path.with_suffix(".csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols)
            w.writeheader()
            w.writerows(rows)
        log(f"wrote {out_path.with_suffix('.csv')} ({len(rows)} stars) "
            f"[parquet failed: {e}]")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("campaign", help="campaign JSON")
    ap.add_argument("--pixels", type=int, nargs="+",
                    help="override the campaign's pixel selection")
    ap.add_argument("--max-stars", type=int,
                    help="override the campaign's max_stars (a global budget "
                         "across pixels; NB a pixel fitted under a budget "
                         "writes a partial table and counts as done for "
                         "the resume logic)")
    ap.add_argument("--jobs", type=int,
                    help="override the campaign's parallel sedfit processes "
                         "(campaign default: all available cores)")
    ap.add_argument("--no-premag", action="store_true",
                    help="skip the mag-grid preprocessing check")
    ap.add_argument("--clean", action="store_true",
                    help="(default; kept for compatibility) delete per-star "
                         "workdirs + logs after collecting a unit's results")
    ap.add_argument("--keep-work", action="store_true",
                    help="keep the per-star workdirs and sedfit logs instead "
                         "of cleaning them up (debugging; also a campaign "
                         "key 'clean': false). NB a full-catalogue run "
                         "leaves terabytes of small files this way")
    ap.add_argument("--overwrite", action="store_true",
                    help="refit pixels whose result table already exists "
                         "(default: skip them = resume an interrupted run)")
    ap.add_argument("--no-tui", action="store_true",
                    help="plain status lines instead of the live dashboard")
    ap.add_argument("--no-refit", action="store_true",
                    help="skip the targeted refit stage (campaign key "
                         "'refit')")
    ap.add_argument("--refit-existing", action="store_true",
                    help="post-pass over the ALREADY-WRITTEN result tables "
                         "in out_root: evaluate the refit triggers on the "
                         "stored rows, refit only the flagged stars and "
                         "rewrite each table with the adopted best solution "
                         "(no full refit; --pixels restricts the tables)")
    args = ap.parse_args()
    campaign = load_campaign(args.campaign)
    if args.jobs:
        campaign["jobs"] = args.jobs
    if args.no_premag:
        campaign["premag"] = False
    if args.no_refit:
        campaign["refit"]["enable"] = False

    work_root = Path(campaign["work_root"])
    out_root = Path(campaign["out_root"])
    out_root.mkdir(parents=True, exist_ok=True)

    with Dashboard(enabled=not args.no_tui) as dash:
        if args.refit_existing:
            _refit_existing(campaign, args, work_root, out_root, dash)
        else:
            _run_campaign(campaign, args, work_root, out_root, dash)


def _fit_batch(campaign, pix, stars, cfgs, work_root, dash, clean):
    """Fit the prepared stars of one work unit; returns ({stardir:
    ms_accepted}, n_fits). MS-first semantics as before, scoped to the
    unit. All candidate configs come pre-written from the prep stage
    (cfgs: {stardir: {candidate: path}}); the fallback write covers stars
    prepped by older paths."""
    label = f"pixel {pix}" if pix is not None else "by-id selection"
    name = f"hpx_{pix:07d}" if pix is not None else "byid"
    ms = campaign.get("ms_first")

    def cfg_for(cand, stardir, meta, per_star=None):
        return (cfgs.get(stardir, {}).get(cand["name"])
                or write_config(campaign, per_star or cand, stardir, meta))

    accepted = {}
    nfits = 0
    if ms:
        mscand = next(c for c in campaign["candidates"]
                      if c["name"] == ms["candidate"])
        run = [cfg_for(mscand, stardir, meta,
                       ms_candidate_for_star(campaign, mscand, meta))
               for stardir, meta in stars]
        dash.set_phase(f"{label}: MS-first fits ('{ms['candidate']}')",
                       len(run), count_stars=False)
        run_multi(campaign, run, work_root / "logs" / f"{name}_ms", dash,
                  clean)
        nfits += len(run)
        for stardir, meta in stars:
            r = parse_result(stardir / f"cand_{ms['candidate']}")
            accepted[stardir] = ms_accept(r, ms)
        n_acc = sum(accepted.values())
        dash.add_stars(n_acc)
        dash.log(f"{label}: MS-first accepted {n_acc}/{len(stars)} stars")
        rest = [c for c in campaign["candidates"]
                if c["name"] != ms["candidate"]]
        run = [cfg_for(cand, stardir, meta)
               for cand in rest
               for stardir, meta in stars if not accepted[stardir]]
        if run:
            dash.set_phase(f"{label}: remaining candidates", len(run))
            run_multi(campaign, run, work_root / "logs" / f"{name}_rest",
                      dash, clean)
            nfits += len(run)
    else:
        run = [cfg_for(cand, stardir, meta)
               for cand in campaign["candidates"]
               for stardir, meta in stars]
        dash.set_phase(f"{label}: fitting all candidates", len(run))
        run_multi(campaign, run, work_root / "logs" / name, dash, clean)
        nfits += len(run)
    return accepted, nfits


def _adopted(campaign, stardir, accepted):
    """(winning candidate name, its result, all parsed results) of one
    star's campaign fits; (None, None, {}) when nothing produced results."""
    results = {}
    for cand in campaign["candidates"]:
        r = parse_result(stardir / f"cand_{cand['name']}")
        if r is not None:
            results[cand["name"]] = r
    if not results:
        return None, None, results
    ms = campaign.get("ms_first")
    if ms and accepted.get(stardir) and ms["candidate"] in results:
        best = ms["candidate"]
    else:
        best = min(results, key=lambda k: quality_key(results[k]))
    return best, results[best], results


def _refit_batch(campaign, pix, stars, accepted, work_root, dash, clean):
    """Refit stage of one work unit: evaluate the refit triggers on every
    star's adopted result and run the scheduled refit candidates. Returns
    ({stardir: (reasons, [refit cand names])}, n_fits)."""
    if not campaign["refit"]["enable"] or not stars:
        return {}, 0
    label = f"pixel {pix}" if pix is not None else "by-id selection"
    name = f"hpx_{pix:07d}" if pix is not None else "byid"
    byname = {c["name"]: c for c in campaign["candidates"]}
    info, cfgs = {}, []
    for stardir, meta in stars:
        best, res, _ = _adopted(campaign, stardir, accepted)
        if res is None:
            continue
        reasons, cands = plan_refits(campaign, byname[best],
                                     {**meta, **res})
        if reasons:
            info[stardir] = (reasons, [c["name"] for c in cands])
        for c in cands:
            cfgs.append((c["name"],
                         write_config(campaign, c, stardir, meta)))
    if not cfgs:
        return info, 0
    cfgs.sort(key=lambda t: t[0])   # group by candidate: rare grid reloads
    paths = [p for _, p in cfgs]
    dash.set_phase(f"{label}: refits ({len(info)} flagged stars)",
                   len(paths), count_stars=False)
    run_multi(campaign, paths, work_root / "logs" / f"{name}_refit", dash,
              clean)
    dash.log(f"{label}: refit stage ran {len(paths)} fit(s) on "
             f"{len(info)} flagged star(s)")
    return info, len(paths)


class _Collector:
    """Runs _collect_batch on a background thread so one unit's collection
    (result parsing, row building, cleanup, table write) overlaps the next
    unit's fits -- the main thread spends the fit phase sleeping in
    run_multi's poll loop, so the GIL is available. Worker errors re-raise
    on the next submit() or on close()."""

    def __init__(self):
        self._q = queue.Queue(maxsize=2)
        self._err = []
        self._t = threading.Thread(target=self._worker, daemon=True)
        self._t.start()

    def _worker(self):
        while True:
            item = self._q.get()
            if item is None:
                return
            if self._err:      # poisoned: drain so submit() never blocks
                continue
            try:
                _collect_batch(*item)
            except BaseException as e:
                self._err.append(e)

    def _check(self):
        if self._err:
            raise self._err[0]

    def submit(self, *args):
        self._check()
        self._q.put(args)

    def close(self):
        self._q.put(None)
        self._t.join()
        self._check()


def _collect_batch(campaign, pix, stars, accepted, refits, out_base, clean,
                   dash):
    """Collect one work unit's results, pick the best candidate per star and
    write the unit's output table (this is what marks the unit done for the
    resume logic). Runs on the _Collector thread during the next unit's
    fits: only dash.log (thread-safe) touches the UI."""
    label = f"pixel {pix}" if pix is not None else "by-id selection"
    ms = campaign.get("ms_first")
    cand_names = [c["name"] for c in campaign["candidates"]]
    rows = []
    for stardir, meta in stars:
        results = {}
        for cand in campaign["candidates"]:
            r = parse_result(stardir / f"cand_{cand['name']}")
            if r is not None:
                results[cand["name"]] = r
        row = {"u_obj_id": meta["u_obj_id"],
               "source_id": meta["source_id"],
               "ra": meta["ra"], "dec": meta["dec"],
               "ruwe": meta["ruwe"],
               "n_good_bands": meta["n_good_bands"],
               "E4455_3d": meta.get("E4455_3d", NAN)}
        if ms:
            row["ms_accepted"] = bool(accepted.get(stardir, False))
        for name in (c["name"] for c in campaign["candidates"]):
            r = results.get(name)
            row[f"cand_{name}_norm_chi_red"] = \
                r["norm_chi_red"] if r else NAN
            row[f"cand_{name}_chisqr_reduced"] = \
                r["chisqr_reduced"] if r else NAN
        # refit stage: record the fired triggers, parse the refit results
        # and let them compete with the adopted campaign result
        reasons, rf_names = refits.get(stardir, ((), ()))
        row["refit_reasons"] = ",".join(reasons)
        rf_results = {}
        for name in rf_names:
            r = parse_result(stardir / f"cand_{name}")
            if r is not None:
                rf_results[name] = r
                row[f"cand_{name}_norm_chi_red"] = r["norm_chi_red"]
                row[f"cand_{name}_chisqr_reduced"] = r["chisqr_reduced"]
        if ms and accepted.get(stardir) and ms["candidate"] in results:
            pool = {ms["candidate"]: results[ms["candidate"]]}
        else:
            pool = dict(results)
        pool.update(rf_results)
        if pool:
            best = min(pool, key=lambda k: quality_key(pool[k]))
            row["best_candidate"] = best
            row.update(pool[best])
        else:
            row["best_candidate"] = ""
        rows.append(row)
        for name in cand_names + list(rf_names):
            _parse_cache.pop(str(stardir / f"cand_{name}"), None)
    if clean and stars:
        # one recursive delete of the whole pixel dir (NOT one rmtree per
        # star: 20k of those contend with the next unit's config writes and
        # prep for the disk). Before write_table: the table marks the unit
        # done for the resume logic, so its work tree must already be gone.
        shutil.rmtree(stars[0][0].parent, ignore_errors=True)
    write_table(rows, out_base, dash.log)


def _run_campaign(campaign, args, work_root, out_root, dash):
    # ---- 0. mag-grid preprocessing (no-op when the passbands are unchanged)
    ensure_mag_grids(campaign, dash)

    # ---- 1. plan: one work unit per pixel; units with an existing result
    #         table are skipped (resume)
    sel, pending, est = plan_batches(campaign, args, out_root, dash)
    if not pending:
        dash.log("nothing to do")
        return
    dash.set_total_stars(est)
    dash.log(f"{len(pending)} work unit(s) pending (~{est} stars, "
             f"pre-selection estimate)")
    clean = (args.clean or campaign["clean"]) and not args.keep_work
    if not clean:
        dash.log("cleanup disabled -- the work tree will keep every "
                 "per-star dir (fine for debugging, not for large runs)")

    # ---- 2. per-unit pipeline: load+join+prepare in a background thread
    #         (one unit ahead, its per-star work fanned out over the prep
    #         pool), fits in the main thread, collect+write on the collector
    #         thread (overlapping the NEXT unit's fits). An interrupted
    #         campaign resumes at the units whose tables were not yet
    #         written (at most the 1-2 still in flight are refit).
    prep_pool = (ProcessPoolExecutor(
        max_workers=campaign["prep_jobs"],
        mp_context=multiprocessing.get_context("spawn"))
        if campaign["prep_jobs"] > 1 else None)
    collector = _Collector()
    t0 = time.time()
    tot_stars = tot_fits = tot_skip = n_units = 0
    dash.set_phase("preparing the first work unit", None, count_stars=False,
                   fits=False)
    try:
        for pix, base, stars, cfgs, n_skip in prefetched(
                prepared_batches(campaign, sel, pending, work_root,
                                 dash.log, prep_pool)):
            n_units += 1
            tot_skip += n_skip
            accepted, refits = {}, {}
            if stars:
                accepted, nfits = _fit_batch(campaign, pix, stars, cfgs,
                                             work_root, dash, clean)
                tot_fits += nfits
                refits, nfits = _refit_batch(campaign, pix, stars, accepted,
                                             work_root, dash, clean)
                tot_fits += nfits
            collector.submit(campaign, pix, stars, accepted, refits, base,
                             clean, dash)
            tot_stars += len(stars)
            dash.tick(force=True)
        collector.close()   # last unit's table written before the summary
    finally:
        if prep_pool:
            prep_pool.shutdown(wait=False, cancel_futures=True)
    dt = time.time() - t0
    dash.log(f"campaign: {tot_stars} stars fitted ({tot_fits} fits, "
             f"{tot_skip} stars skipped) in {n_units} work unit(s), "
             f"{_fmt_dur(dt)}  [{dt / max(tot_fits, 1):.2f}s/fit]")
    if n_units < len(pending):
        dash.log("hit the max_stars budget -- rerun the same command to "
                 "continue with the remaining pixels")


def _refit_existing(campaign, args, work_root, out_root, dash):
    """--refit-existing: post-pass over the already-written per-pixel result
    tables. Per table: evaluate the refit triggers on every stored row (the
    reddening survey value + GSP-Phot prior are rejoined from the SED/Gaia
    tables, since old tables predate the E4455_3d column), re-prepare and
    refit only the flagged stars, and rewrite the table (atomically) with
    the best solution adopted per star. Rows that already carry a
    refit_reasons entry (from a run with the refit stage) are skipped, so
    the pass is resumable/idempotent."""
    tables = sorted(out_root.glob("hpx_*.parquet"))
    if args.pixels:
        want = {f"hpx_{p:07d}.parquet" for p in args.pixels}
        tables = [t for t in tables if t.name in want]
    if not tables:
        dash.log("refit-existing: no hpx_*.parquet result tables found")
        return
    ensure_mag_grids(campaign, dash)
    import pyarrow.parquet as pq
    byname = {c["name"]: c for c in campaign["candidates"]}
    clean = not args.keep_work and (args.clean or campaign["clean"])
    t0 = time.time()
    tot_flag = tot_fits = tot_adopt = 0
    for tbl in tables:
        pix = int(tbl.stem[4:])
        rows = pq.read_table(tbl).to_pylist()
        todo = [r for r in rows
                if r.get("best_candidate")
                and not str(r["best_candidate"]).startswith("rf_")
                and not r.get("refit_reasons")]
        if not todo:
            dash.log(f"{tbl.name}: nothing to check")
            continue
        dash.set_phase(f"pixel {pix}: checking {len(todo)} stars", None,
                       count_stars=False, fits=False)
        # rejoin the SED pixel (reddening survey value, GSP-Phot prior;
        # also the source rows for re-preparing the flagged stars)
        srows = {int(r["u_obj_id"]): r
                 for r in sed_local.pixel_rows(campaign["sed_dir"], pix)}
        sub = [srows[int(r["u_obj_id"])] for r in todo
               if int(r["u_obj_id"]) in srows]
        if campaign["gaia_store"]:
            sed_local.attach_gaia(sub, campaign["gaia_store"], pix)
        if campaign["reddening"] == "table":
            sed_local.attach_reddening_table(
                sub, campaign["reddening_tables"], pix)
        pixdir = work_root / "refit" / f"hpx_{pix:07d}"
        cfgs, per_star = [], {}
        for row in todo:
            uid = int(row["u_obj_id"])
            srow = srows.get(uid)
            rec = dict(row)
            if srow:
                for k in ("E4455_3d", "E4455_los_3d", "teff_gspphot"):
                    if k not in rec or not math.isfinite(_num(rec.get(k))):
                        rec[k] = srow.get(k)
            base = byname.get(row["best_candidate"])
            if base is None:
                continue
            reasons, cands = plan_refits(campaign, base, rec)
            if not reasons:
                row["refit_reasons"] = ""
                continue
            row["refit_reasons"] = ",".join(reasons)
            tot_flag += 1
            if not cands or srow is None:
                continue
            meta = sed_local.prepare_star(
                srow, pixdir / str(uid), campaign["distance"],
                campaign["reddening"], campaign["keep_blends"],
                campaign["min_points"])
            if meta is None:
                continue
            for c in cands:
                cfgs.append((c["name"], write_config(campaign, c,
                                                     pixdir / str(uid),
                                                     meta)))
            per_star[uid] = (row, pixdir / str(uid),
                             [c["name"] for c in cands])
        if cfgs:
            cfgs.sort(key=lambda t: t[0])
            paths = [p for _, p in cfgs]
            dash.set_phase(f"pixel {pix}: refits ({len(per_star)} flagged "
                           f"stars)", len(paths), count_stars=False)
            run_multi(campaign, paths,
                      work_root / "logs" / f"hpx_{pix:07d}_refit", dash,
                      clean)
            tot_fits += len(paths)
        n_adopt = 0
        for uid, (row, stardir, names) in per_star.items():
            pool = {"": {"norm_chi_red": _num(row.get("norm_chi_red")),
                         "chisqr_reduced": _num(row.get("chisqr_reduced"))}}
            for name in names:
                r = parse_result(stardir / f"cand_{name}")
                if r is not None:
                    pool[name] = r
                    row[f"cand_{name}_norm_chi_red"] = r["norm_chi_red"]
                    row[f"cand_{name}_chisqr_reduced"] = r["chisqr_reduced"]
            best = min(pool, key=lambda k: quality_key(pool[k]))
            if best:              # "" = the stored solution stays adopted
                row["best_candidate"] = best
                row.update(pool[best])
                n_adopt += 1
            for name in names:
                _parse_cache.pop(str(stardir / f"cand_{name}"), None)
            if clean:
                shutil.rmtree(stardir, ignore_errors=True)
        if clean:
            shutil.rmtree(pixdir, ignore_errors=True)
        tot_adopt += n_adopt
        # atomic rewrite: never leave a half-written table behind
        tmp = tbl.parent / ("_tmp_" + tbl.stem)
        write_table(rows, tmp, dash.log)
        os.replace(tmp.with_suffix(".parquet"), tbl)
        dash.log(f"{tbl.name}: {len(per_star)} stars refit, {n_adopt} "
                 f"adopted a refit solution")
    dash.log(f"refit-existing: {len(tables)} table(s), {tot_flag} stars "
             f"flagged, {tot_fits} refits, {tot_adopt} adoptions in "
             f"{_fmt_dur(time.time() - t0)}")


def _fmt_dur(seconds):
    m, s = divmod(int(seconds), 60)
    h, m = divmod(m, 60)
    return f"{h}:{m:02d}:{s:02d}" if h else f"{m}:{s:02d}"


if __name__ == "__main__":
    main()
