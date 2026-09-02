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

--regions is the same idea aimed by hand: a region file (scripts/regions.py)
names parts of a diagram -- a polygon drawn with bulk_plot.py --draw-regions,
a pandas query, or both -- and the extra fit setups the stars in each should
be tried with. Only those stars are refit; every result is recorded in
cand_rg_* columns, and the region's `adopt` mode decides whether the new
solution replaces the stored one ("better": only if it wins on quality_key,
"always": outright, "never": recorded only). The selected rows are pulled out
of the SED tables through the extract cache, so a pass over a badly-fitted
corner of a finished campaign costs minutes rather than a re-run. The updated
tables go to a fresh out_root (--regions-out, default <out_root>_rg) with the
untouched ones linked through; --in-place rewrites the campaign's own.

Usage:
  python scripts/bulk_fit.py configs/campaign_example.json
  python scripts/bulk_fit.py campaign.json --pixels 300 301 --max-stars 50
  python scripts/bulk_fit.py campaign.json --refit-existing
  python scripts/bulk_fit.py campaign.json --regions regions.json --dry-run
  python scripts/bulk_fit.py campaign.json --regions regions.json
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
import regions  # noqa: E402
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

# coverage rules ("coverage" campaign section; see coverage_par_overrides).
# Which parameters a star's SED can actually support follows from how many
# bands it has and how far they reach: metallicity and surface gravity live
# in the blue (line blanketing, the Balmer jump), the reddening law's R(55)
# only shows up over a long wavelength baseline AND only when there is
# reddening to shape. Freeing a parameter the data cannot constrain does not
# yield a measurement -- it widens every other error bar.
# Measured on the qmost tables (78k stars, >=5 good bands): the median star
# has 27 points, 81% have a band blueward of 4000 A, 99% reach past 1 um.
COVERAGE_DEFAULTS = {
    "enable": True,
    # a "blue anchor" / "red anchor" is a fitted band below/above these
    "blue_anchor": 4000.0,       # A -- Balmer jump + blanketing region
    "red_anchor": 10000.0,       # A -- the Rayleigh-Jeans side
    # per-parameter gates: a parameter listed here is freed only for stars
    # meeting ALL of its conditions, and frozen at its configured value
    # otherwise. Parameters absent from this map are left as the candidate
    # configures them. Conditions (all optional):
    #   min_points   flag-0 bands
    #   blue/red     needs an anchor on that side
    #   min_span     log10(lam_max/lam_min)
    #   min_e4455    reddening prior [mag] (for R_55: no dust, no signal)
    "free_if": {
        # metallicity: blue blanketing, and enough points that z is not
        # trading off against Teff and reddening
        "z": {"min_points": 10, "blue": True},
        # the reddening law: needs a long lever arm and actual reddening
        "R_55": {"min_points": 12, "blue": True, "red": True,
                 "min_span": 0.6, "min_e4455": 0.15},
        # NB no entry for logg. Broadband colours do not constrain surface
        # gravity for FGK stars at all: measured on a synthe run of hpx 7,
        # freeing logg wherever coverage looked sufficient railed 55% of
        # those stars at the grid's logg ceiling with zero-width confidence
        # intervals (median fitted mass 19 Msun), and MS-first acceptance
        # fell 4021 -> 2242 of 4202. The railing rate was flat in both band
        # count and blue coverage, so no gate here can separate the stars
        # that carry the information -- there aren't any. Gravity is a
        # broadband observable only where the Balmer jump is deep, which is
        # what the targeted 'ob_logg' refit pass is for (see REFIT_DEFAULTS).
    },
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
    # trigger 'teff_wide': Teff confidence interval wider than
    # teff_wide_rel * fitted Teff -- the signature of a fit trapped in a
    # shallow secondary chi^2 minimum along the Teff/E degeneracy ridge
    # (grid-node artifacts); well-constrained fits are at 0.05-0.15
    "teff_wide_rel": 0.25,
    # rf_redder initial Teff: min(teff_gspphot, redder_factor * fitted Teff)
    "redder_factor": 0.7,
    # rf_binary initial Teffs: teff_gspphot +- binary_dt (K); HRD-gap stars
    # use 1.4 / 0.7 * the fitted Teff instead (hot + cool component)
    "binary_dt": 1000.0,
    # the two candidates whose (first) grids form the two-component model;
    # default: the ms_first candidate (or the first candidate) twice
    "binary_grids": None,
    # rf_binary itself. Off makes the e4455/outliers/gap triggers produce
    # only their single-component refits -- for a campaign that searches for
    # one specific kind of composite (the "composite" section), a generic
    # two-of-the-same-grid binary is a competitor for 'best candidate' that
    # the campaign never asked for.
    "binary": True,
    # HRD region boundaries: the WD cooling track is the constant-radius
    # line L(R=wd_radius, Teff); 'sub_wd' = more than wd_margin_dex below
    # it, 'gap' = between wd_margin_dex above it and ms_margin_dex below
    # the ZAMS luminosity
    "wd_radius": 0.013,
    "wd_margin_dex": 0.4,
    "ms_margin_dex": 0.5,
    # trigger 'cool_z': cool dwarfs (dK/dM), where metallicity reshapes the
    # optical SED through molecular/atomic line blanketing far more than it
    # does at higher Teff -- the base pass may have had to freeze z (no blue
    # anchor, too few points), so give these stars a pass with z free.
    # Off by default: enable it in the campaign's "refit" section.
    "cool_z": False,
    "cool_z_teff_max": 5300.0,      # K -- dK and later
    "cool_z_logg_min": 4.0,         # dwarfs only (giants are a different
                                    # z/logg degeneracy and need spectra)
    # trigger 'ob_logg': hot stars, where the Balmer jump depth is a real
    # gravity diagnostic (main-sequence B vs. blue horizontal branch vs.
    # subdwarf), so a logg frozen at the ZAMS value biases Teff and radius
    "ob_logg": False,
    "ob_logg_teff_min": 10000.0,    # K -- late B and hotter
}

# composite stage ("composite" campaign section): stars the single-star model
# fails to describe are refitted as a hot subdwarf plus a main-sequence
# companion, one fit per companion seed. Unlike the generic rf_binary refit
# (two copies of the same grid, initial Teffs derived from the star), this is
# a targeted search for a specific kind of object, so both the hot component
# and the companion seeds are prescribed by the campaign.
COMPOSITE_DEFAULTS = {
    "enable": False,
    # 'the single-star model does not describe the star': excess noise above
    # this, or a free grid parameter pinned at an edge of its grid
    "norm_chi_red": 0.1,
    "rail_tol": 1e-3,          # relative distance to a grid edge = railed
    # also treat a single-star fit whose radius is implausible for the main
    # sequence (the ms_first mass-radius check) as a failure. Off by
    # default: it fires on a good-looking chi^2, and on weak parallaxes the
    # radius is noisy -- but a composite hidden inside a normal-looking fit
    # shows up exactly there, as a radius that is not a main sequence star's
    "mr_implausible": False,
    "ms_candidate": None,      # campaign candidate for the cool component
    "sdb": None,               # {griddirectories, bpaths, par} of the hot one
    "sdb_radius": 0.15,        # R_sun; sets the sur_ratio initial value
    "companions": [],          # [{name, teff, logg, radius}]
}

# fixed refit candidate names (stable output columns)
RF_REDDER, RF_LOOSE, RF_BINARY = "rf_redder", "rf_loose", "rf_binary"
RF_COOL_Z, RF_OB_LOGG = "rf_coolz", "rf_oblogg"
CP_PREFIX = "cp_"            # composite candidates: cp_<companion name>
CP_REASON = "composite"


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
    # work units prepared ahead of the one being fitted. 1 is enough when
    # preparing a unit costs about as much as fitting it; a read-bound
    # campaign (a numeric pre-selection over a huge table) wants 2, so the
    # prep pool never sits idle waiting for the fits to hand back the queue
    # slot -- the disk is the scarce resource there, and it must not idle.
    c.setdefault("prefetch", 2 if (c.get("selection") or {}).get("filters")
                 else 1)
    c["prefetch"] = max(1, int(c["prefetch"]))
    c.setdefault("premag", True)  # build/refresh mag grids before fitting
    c.setdefault("clean", True)   # delete per-star workdirs after collection
    c.setdefault("distance", "parallax")     # parallax | bj_geo | bj_pgeo
    c.setdefault("reddening", "sfd")     # sfd | none | table | <E(B-V)>
    c.setdefault("keep_blends", False)
    # store EVERY candidate's full fitted parameters in the output table
    # (cand_<name>_p_* columns), not only its chi2 quality -- for small
    # comparison campaigns where the per-candidate solutions matter, not
    # just the winner (at 100M-star scale this would bloat the tables)
    c.setdefault("store_all_candidates", False)
    # extract cache: for an id-selected campaign, pull the selected stars'
    # SED rows out of the (huge, million-row-group) source shards ONCE into a
    # compact sed_xgaia-shaped directory, then fit from there. The source
    # shards decode ~a whole 1M-row group per scattered id, so the first read
    # is I/O-bound; the cache makes every re-fit (wider grid, param tweaks)
    # near-instant. Path is a directory; True picks <work_root>/sed_cache.
    # Only the id-selection paths use it; pixel campaigns ignore it.
    c.setdefault("extract_cache", False)
    # stars with fewer good photometry points are skipped outright: the SED
    # is unconstrained and outlier removal can leave fewer points than free
    # parameters
    c.setdefault("min_points", 5)
    c.setdefault("selection", {})
    # numeric pre-selection evaluated on the SED table itself, before any
    # row is turned into Python (see sed_local.select_mask): distance,
    # parallax quality, colour, ruwe. Empty = every row of every pixel, the
    # behaviour of every campaign written before this existed.
    c["selection"].setdefault("filters", {})
    # optional local refdata / catalogue paths (fully offline operation):
    c.setdefault("catalogs", None)          # catalogs_use.txt
    c.setdefault("gaia_store", None)        # big_surveys/store/gaia_edr3
    c.setdefault("reddening_tables", None)  # precomputed reddening shards
    # bound E(44-55) to the 3D-dust map value +- e_bound mag (par_full
    # min/max; 0/None disables). Stars without a map value fit unconstrained.
    c.setdefault("e_bound", 0.2)
    # Gaussian prior on E(44-55) instead of the e_bound box: the dust map
    # is a measurement with an uncertainty, and a box says only "anywhere in
    # this interval is equally good". Off by default (no "priors" block in
    # the config = the plain chi^2 statistic, bit for bit).
    #   sigma_floor  smallest sigma to use (mag) -- the map interval is
    #                formal and often absurdly narrow for a nearby star
    #   sigma_scale  multiplies the map's half-interval before the floor
    #   sigma        fixed sigma, used where the tables carry no interval
    #                (and everywhere when the interval is not wanted)
    rp = c.setdefault("reddening_prior", {})
    rp.setdefault("enable", False)
    rp.setdefault("sigma_floor", 0.03)
    rp.setdefault("sigma_scale", 1.0)
    rp.setdefault("sigma", None)
    if rp["enable"] and c["reddening"] not in ("table",):
        sys.exit("campaign config: reddening_prior needs reddening 'table' "
                 "(the prior's mean is the map value)")
    # R(55), the reddening law's A(55)/E(44-55): the reddening tables carry
    # a per-sightline value (2.8 over most of the sky, well away from
    # sedfit's built-in 3.02).
    #   "free"   initial value from the table, fitted where the star's
    #            photometry can constrain it (coverage.free_if.R_55)
    #   "table"  initial value from the table, always frozen
    #   "ignore" leave R_55 entirely to the candidates (pre-R55 behaviour)
    c.setdefault("r55", "free")
    if c["r55"] not in ("free", "table", "ignore"):
        sys.exit("campaign config: 'r55' must be free | table | ignore")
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
    # coverage rules ("coverage": false disables them entirely)
    cov_cfg = c.get("coverage")
    cov = {**COVERAGE_DEFAULTS, **(cov_cfg if isinstance(cov_cfg, dict)
                                   else {})}
    if cov_cfg is False:
        cov["enable"] = False
    # per-parameter gates are merged key-wise: a campaign that tunes one
    # parameter's gate keeps the defaults for the others
    cov["free_if"] = {**COVERAGE_DEFAULTS["free_if"],
                      **((cov_cfg or {}).get("free_if", {})
                         if isinstance(cov_cfg, dict) else {})}
    c["coverage"] = cov
    # targeted refit stage ("refit": false disables it entirely)
    if any(n.startswith(("rf_", CP_PREFIX, regions.RG_PREFIX))
           for n in names):
        sys.exit("campaign config: candidate names must not start with "
                 "'rf_', 'cp_' or 'rg_' (reserved for the refit, composite "
                 "and region stages)")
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
    # composite (hot subdwarf + main sequence) stage
    cp_cfg = c.get("composite")
    cp = {**COMPOSITE_DEFAULTS, **(cp_cfg if isinstance(cp_cfg, dict) else {})}
    if cp_cfg is False:
        cp["enable"] = False
    if cp["enable"]:
        if cp["ms_candidate"] not in names:
            sys.exit("campaign config: composite.ms_candidate must name a "
                     "candidate (it supplies the companion's grid and its "
                     "frozen parameters)")
        if not (cp["sdb"] or {}).get("griddirectories"):
            sys.exit("campaign config: composite.sdb needs griddirectories "
                     "(the hot component's model grid)")
        if not cp["companions"]:
            sys.exit("campaign config: composite.companions is empty -- "
                     "nothing to fit")
        seen = set()
        for comp in cp["companions"]:
            for key in ("name", "teff"):
                if comp.get(key) is None:
                    sys.exit(f"campaign config: composite.companions needs "
                             f"'{key}' in every entry")
            if comp["name"] in seen:
                sys.exit("campaign config: duplicate composite companion "
                         f"name '{comp['name']}'")
            seen.add(comp["name"])
    c["composite"] = cp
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
_grid_axes_cache = {}

# grid.fits column -> the model parameter suffix it bounds
_GRID_AXIS_COLS = {"teff": "t", "logg": "g", "xi": "x", "z": "z", "HE": "HHE"}


def grid_axes(campaign, cand):
    """{parameter suffix: (min, max)} over the candidate's first model grid,
    for clamping per-star initial values onto axes the grid actually has.
    A single-node axis comes back as (v, v) -- sedfit freezes those, so
    callers deciding what to free must check min < max."""
    key = cand["name"]
    if key in _grid_axes_cache:
        return _grid_axes_cache[key]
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
    axes = {}
    with pf.open(p) as h:
        d = h[1].data
        for par, col in _GRID_AXIS_COLS.items():
            if col not in d.names:
                continue
            v = np.unique(np.concatenate([np.atleast_1d(x) for x in d[col]]))
            if v.size:
                axes[par] = (float(v.min()), float(v.max()))
    _grid_axes_cache[key] = axes
    return axes


def grid_ranges(campaign, cand):
    """(teff_min, teff_max, logg_min, logg_max) of the candidate's first
    model grid (grid.fits), for clamping per-star initial values."""
    key = cand["name"]
    if key in _grid_trange_cache:
        return _grid_trange_cache[key]
    axes = grid_axes(campaign, cand)
    t = axes.get("teff", (NAN, NAN))
    g = axes.get("logg", (NAN, NAN))
    r = (t[0], t[1], g[0], g[1])
    _grid_trange_cache[key] = r
    return r


def _par_suffix(name):
    """'c*_logg' / 'c1_logg' -> 'logg'; other names unchanged."""
    pre, sep, rest = name.partition("_")
    return rest if sep and (pre == "c*" or (pre[:1] == "c"
                                            and pre[1:].isdigit())) else name


def resolve_auto_freeze(campaign, cand, meta):
    """Per-star copy of the candidate whose `par` freeze flags of "auto" are
    resolved to 0/1 by the coverage rules: "auto" means "free this parameter
    where the star's photometry can constrain it, otherwise freeze it at the
    configured value". A parameter whose grid axis has a single node is
    always frozen (sedfit would freeze it anyway).

    Returns the candidate unchanged when it uses no "auto" flags, so the
    existing campaigns' behaviour is bit-for-bit untouched."""
    par = cand.get("par") or {}
    if not any(f == "auto" for f in par.get("freeze", [])):
        return cand
    axes = grid_axes(campaign, cand)
    out = dict(cand)
    par = {k: list(v) for k, v in par.items()}
    for i, (name, freeze) in enumerate(zip(par["name"], par["freeze"])):
        if freeze != "auto":
            continue
        sfx = _par_suffix(name)
        lo, hi = axes.get(sfx, (NAN, NAN))
        degenerate = math.isfinite(lo) and math.isfinite(hi) and lo >= hi
        par["freeze"][i] = 0 if (not degenerate
                                 and coverage_free(campaign, sfx, meta)) else 1
        # a coverage-controlled metallicity starts from the Gaia GSP-Phot
        # prior (clamped onto the grid) whether or not it ends up free: a
        # frozen z is an assumption, and the measured one beats z = 0
        if sfx == "z":
            mh = _num(meta.get("mh_gspphot"))
            if math.isfinite(mh) and math.isfinite(lo):
                par["value"][i] = round(min(max(mh, lo), hi), 3)
    out["par"] = par
    return out


def ms_candidate_for_star(campaign, cand, meta):
    """Per-star copy of the MS candidate with Teff/logg initial values from
    Gaia GSP-Phot (clamped into the grid) and a ZAMS logg estimate, on top of
    the coverage-resolved freeze flags. Parameters frozen in the campaign
    keep their configured value (e.g. a campaign that freezes c*_logg is not
    overridden by the ZAMS estimate)."""
    cand = resolve_auto_freeze(campaign, cand, meta)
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


def _selection_ids(sel):
    """The explicit star selection: 'ids' (inline list) + 'ids_file' (one
    integer per whitespace-separated token; # comments allowed)."""
    ids = [int(u) for u in (sel.get("ids") or [])]
    f = sel.get("ids_file")
    if f:
        for line in Path(f).read_text().splitlines():
            ids += [int(tok) for tok in line.split("#")[0].split()]
    return ids


def _gaia_pixel(uid):
    """Norder=4 nested HEALPix pixel encoded in a Gaia source_id (the SED
    tables' u_obj_id): source_id = hpx12 * 2^35 + ..., order 12 -> 4 is a
    >> 2*(12-4) on top. Matches the sed_xgaia sharding for 99.998% of rows
    (the handful sharded by a neighbouring pixel are reported as missing by
    the per-unit log and can be mopped up with a plain 'ids' selection)."""
    return int(uid) >> 51


def _extract_one_shard(src_sed, cache_dir, pix, uids):
    """Copy the requested u_obj_ids of ONE source pixel shard into a compact
    cache shard (same hpx_NNNNNNN.parquet layout, small row groups + page
    index so a later by-id read decodes almost nothing). Returns (pix,
    n_written, n_missing). Runs in the extract pool."""
    import pyarrow.parquet as pq
    src = Path(src_sed) / f"hpx_{pix:07d}.parquet"
    dst = Path(cache_dir) / f"hpx_{pix:07d}.parquet"
    if not src.exists():
        return pix, 0, len(uids)
    t = sed_local.shard_table_by_ids(src, uids)
    if t is None:
        return pix, 0, len(uids)
    n = t.num_rows
    # 8k-row groups + a page index: the cache shards are tiny, but this keeps
    # a by-id read on them from ever decoding more than a page
    pq.write_table(t, dst, row_group_size=8192, write_page_index=True,
                   compression="zstd")
    return pix, n, len(uids) - n


def _cached_ids(path):
    """The u_obj_ids an existing cache shard holds, or None when it cannot be
    read. One small column of a small file -- cheap enough to check on every
    shard before deciding to reuse it."""
    import pyarrow.parquet as pq
    try:
        return set(pq.read_table(path, columns=["u_obj_id"])["u_obj_id"]
                   .to_pylist())
    except Exception:
        return None


def build_extract_cache(campaign, sel, cache_dir, log):
    """Populate a compact sed_xgaia-shaped cache with just this campaign's
    id-selected stars, reading each source shard once (in parallel). Returns
    the number of pixels cached. The caller repoints campaign['sed_dir'] at
    cache_dir afterwards, so the whole fit path (pixel_rows_by_ids) runs
    unchanged against the cache.

    A shard already in the cache is reused only when it holds every id this
    selection wants from that pixel; otherwise it is rebuilt for the union of
    the two id sets. Presence alone is not enough -- a cache directory shared
    between runs (successive region passes, say) would otherwise silently
    hide every star the first selection did not ask for."""
    ids = _selection_ids(sel)
    if not ids:
        return 0
    by_pix = {}
    for u in ids:
        by_pix.setdefault(_gaia_pixel(u), []).append(u)
    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    src_sed = campaign["sed_dir"]
    todo, n_topup = [], 0
    for p, uids in sorted(by_pix.items()):
        dst = cache_dir / f"hpx_{p:07d}.parquet"
        if not dst.exists():
            todo.append((p, uids))
            continue
        have = _cached_ids(dst)
        if have is None:
            todo.append((p, uids))
        elif not set(uids) <= have:
            todo.append((p, sorted(set(uids) | have)))
            n_topup += 1
    if not todo:
        log(f"extract cache: {len(by_pix)} pixel shard(s) already present in "
            f"{cache_dir} -- reusing")
        return len(by_pix)
    log(f"extract cache: reading {len(todo)} source shard(s) once into "
        f"{cache_dir} (one-time; re-fits then read only the cache)"
        + (f"; {n_topup} of them extended for ids the cache did not have"
           if n_topup else ""))
    t0 = time.time()
    n_rows = n_miss = 0
    workers = max(1, min(campaign["prep_jobs"], len(todo)))
    if workers > 1:
        with ProcessPoolExecutor(
                max_workers=workers,
                mp_context=multiprocessing.get_context("spawn")) as pool:
            futs = [pool.submit(_extract_one_shard, src_sed, str(cache_dir),
                                p, uids) for p, uids in todo]
            for i, f in enumerate(futs, 1):
                _, nw, nm = f.result()
                n_rows += nw
                n_miss += nm
                if i % 50 == 0 or i == len(futs):
                    log(f"extract cache: {i}/{len(todo)} shards, "
                        f"{n_rows} stars cached")
    else:
        for p, uids in todo:
            _, nw, nm = _extract_one_shard(src_sed, str(cache_dir), p, uids)
            n_rows += nw
            n_miss += nm
    log(f"extract cache: {n_rows} stars into {len(by_pix)} shard(s) in "
        f"{time.time() - t0:.1f}s"
        + (f" ({n_miss} ids not in source shards)" if n_miss else ""))
    return len(by_pix)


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
        sel.pop("ids_file", None)
    if args.max_stars:
        sel["max_stars"] = args.max_stars
    sed = campaign["sed_dir"]
    # explicit star lists ('ids_file', or 'ids' + 'group_ids_by_pixel'):
    # the ids are grouped by their HEALPix pixel (encoded in the Gaia
    # source_id) and processed as units of pixels_per_unit pixels, each
    # pixel read with a parquet pushdown filter -- the only way a large
    # id list is feasible on tables without a usable by-id index
    # (sed_xgaia's _index.parquet has 1.8G rows; per-id scans don't scale)
    ids = _selection_ids(sel)
    if ids and sel.get("group_ids_by_pixel", bool(sel.get("ids_file"))):
        by_pix = {}
        for u in ids:
            by_pix.setdefault(_gaia_pixel(u), []).append(u)
        per_unit = int(sel.get("pixels_per_unit", 64))
        pixlist = sorted(by_pix)
        pending, n_done, est = [], 0, 0
        for i in range(0, len(pixlist), per_unit):
            chunk = [(p, by_pix[p]) for p in pixlist[i:i + per_unit]]
            base = out_root / f"part_{i // per_unit:04d}"
            if _result_exists(base) and not args.overwrite:
                n_done += 1
            else:
                pending.append((("part", i // per_unit, chunk), base))
                est += sum(len(uids) for _, uids in chunk)
        if n_done:
            dash.log(f"resume: {n_done} id unit(s) already have results -- "
                     f"skipped (--overwrite refits)")
        if sel.get("max_stars"):
            est = min(est, sel["max_stars"])
        dash.log(f"id selection: {len(ids)} stars over {len(pixlist)} "
                 f"pixels, {len(pending)} pending unit(s) of <= {per_unit} "
                 f"pixels")
        return sel, pending, est
    if ids:
        sel["ids"] = ids       # ids_file merged in for the by-id loader
        base = out_root / "byid"
        if _result_exists(base) and not args.overwrite:
            dash.log("resume: the by-id results exist -- nothing to do "
                     "(--overwrite refits)")
            return sel, [], 0
        est = len(ids)
        return sel, [(None, base)], min(est, sel.get("max_stars") or est)
    pixels = sel.get("pixels") or sed_local.list_pixels(sed)
    filters = sel.get("filters") or {}
    if filters:
        missing = sed_local.missing_select_cols(sed, filters)
        if missing:
            sys.exit(f"campaign config: selection.filters needs columns the "
                     f"SED table does not have: {', '.join(missing)}")
        dash.log("selection filters: "
                 + ", ".join(f"{k}={v}" for k, v in sorted(filters.items())))
    # A pre-selection that keeps a fraction of a percent of the sky makes
    # one pixel far too small a work unit -- every unit reloads the model
    # grids in every sedfit process. Whole pixels are therefore grouped, the
    # group read in parallel by the prep pool and fitted as one batch.
    #
    # The grouping is by BYTES, not by pixel count: shard sizes span 8 MB to
    # 2.2 GB (HEALPix-consecutive pixels clump by sky density), so equal-count
    # groups differ by two orders of magnitude in read time -- the pipeline
    # then alternates between units that finish instantly and units that read
    # for minutes with no fits left to overlap them. Equal-bytes groups make
    # every unit cost about the same, which is what keeps the fit processes
    # fed continuously.
    per_unit = int(sel.get("pixels_per_unit", 64 if filters else 1))
    if filters and per_unit > 1:
        budget = int(sel.get("bytes_per_unit", 2 << 30))
        pending, n_done, npix_left = [], 0, 0
        for n, chunk in enumerate(_pack_pixels(sed, pixels, budget, per_unit)):
            base = out_root / f"part_{n:04d}"
            if _result_exists(base) and not args.overwrite:
                n_done += 1
            else:
                pending.append((("pix", n, chunk), base))
                npix_left += len(chunk)
        if n_done:
            dash.log(f"resume: {n_done} pixel group(s) already have results "
                     f"-- skipped (--overwrite refits)")
        est = _selected_estimate(sed, pixels, filters, npix_left, dash)
        if sel.get("max_stars"):
            est = min(est, sel["max_stars"])
        dash.log(f"{len(pixels)} pixel(s) packed into {len(pending) + n_done} "
                 f"group(s) of <= {budget >> 30} GiB / {per_unit} pixels, "
                 f"{len(pending)} pending")
        return sel, pending, est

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


def _pack_pixels(sed, pixels, budget, max_pixels):
    """Group consecutive pixels into work units of roughly `budget` bytes
    (at most `max_pixels` each). A pixel bigger than the budget becomes its
    own unit -- the prep pool splits those internally by row group. Purely a
    function of the pixel list and the on-disk sizes, so the grouping (and
    with it the part_NNNN numbering resume depends on) is reproducible."""
    unit, used = [], 0
    for pix in pixels:
        try:
            size = (Path(sed) / f"hpx_{pix:07d}.parquet").stat().st_size
        except OSError:
            size = 0
        if unit and (used + size > budget or len(unit) >= max_pixels):
            yield unit
            unit, used = [], 0
        unit.append(pix)
        used += size
    if unit:
        yield unit


def _selected_estimate(sed, pixels, filters, npix_pending, dash, n_probe=3):
    """Rough star count behind a numeric pre-selection, for the dashboard's
    progress bar only: the pre-selection is applied to a few sample pixels
    (reading just the filter columns) and the surviving fraction scaled to
    the pending pixels. Sampling is spread over the pixel list because the
    selectivity varies enormously with Galactic latitude."""
    import pyarrow.parquet as pq
    probe = pixels[::max(1, len(pixels) // max(n_probe, 1))][:n_probe] \
        or pixels[:1]
    n_rows = n_sel = 0
    for pix in probe:
        try:
            f = Path(sed) / f"hpx_{pix:07d}.parquet"
            cols = [c for c in sed_local.SELECT_COLS
                    if c in pq.read_schema(f).names]
            t = pq.read_table(f, columns=cols)
        except Exception:
            continue
        n_rows += t.num_rows
        n_sel += int(sed_local.select_mask(t, filters).sum())
    if not n_rows:
        return 0
    per_pixel = (n_sel / len(probe))
    est = int(per_pixel * npix_pending)
    dash.log(f"pre-selection keeps {n_sel}/{n_rows} stars in {len(probe)} "
             f"sample pixel(s) ({100.0 * n_sel / n_rows:.2f}%) -- estimating "
             f"~{est} stars over {npix_pending} pending pixel(s)")
    return est


def _unit_names(pix):
    """(human label, dir/file stem) of one work unit. `pix` is an int
    HEALPix pixel, None (the legacy by-id selection), a
    ("part", part_no, [(pixel, [ids])]) tuple (pixel-grouped id lists) or a
    ("pix", part_no, [pixel]) tuple (a group of whole pixels, used when a
    numeric pre-selection keeps only a small fraction of each)."""
    if pix is None:
        return "by-id selection", "byid"
    if isinstance(pix, tuple) and pix[0] == "pix":
        return (f"pixels {pix[2][0]}-{pix[2][-1]}", f"part_{pix[1]:04d}")
    if isinstance(pix, tuple):
        return f"id part {pix[1]}", f"part_{pix[1]:04d}"
    return f"pixel {pix}", f"hpx_{pix:07d}"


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
            campaign["keep_blends"], campaign["min_points"],
            refdata=campaign["refdata"])
        if meta is None:
            n_skip += 1
            continue
        stars.append((stardir, meta))
        percand = {}
        for cand in campaign["candidates"]:
            if ms and cand["name"] == ms["candidate"]:
                cand = ms_candidate_for_star(campaign, cand, meta)
            else:
                cand = resolve_auto_freeze(campaign, cand, meta)
            percand[cand["name"]] = write_config(campaign, cand, stardir,
                                                 meta)
        cfgs[stardir] = percand
    return stars, cfgs, n_skip


def _prep_ids_chunk(campaign, sel, pix, uids, pixdir):
    """Prep-pool worker for the grouped-id units: the requested u_obj_ids of
    ONE pixel file -> filtered (pushdown), joined and prepared per-star dirs.
    Returns (stars, cfgs, n_selected, n_skipped, missing ids)."""
    if campaign["catalogs"] and sed_local._catalogs is None:
        sed_local.load_catalogs(campaign["catalogs"])
    rows = sed_local.pixel_rows_by_ids(campaign["sed_dir"], pix, uids)
    missing = sorted(set(int(u) for u in uids)
                     - {int(r["u_obj_id"]) for r in rows})
    rows = [r for r in rows if _passes(sel, r)]
    if campaign["gaia_store"]:
        sed_local.attach_gaia(rows, campaign["gaia_store"], pix)
    if campaign["reddening"] == "table":
        sed_local.attach_reddening_table(
            rows, campaign["reddening_tables"], pix)
    stars, cfgs, n_skip = _prep_rows(campaign, rows, Path(pixdir))
    return stars, cfgs, len(rows), n_skip, missing


def _split_row_groups(campaign, pix, target_bytes=192 << 20):
    """[(rg_lo, rg_hi)] splitting one oversized pixel file into chunks of
    roughly `target_bytes`, or None when the file is small enough to be one
    task. Row groups are the smallest unit a parquet reader can start at, so
    a shard with a single row group cannot be split at all."""
    try:
        size = (Path(campaign["sed_dir"]) /
                f"hpx_{pix:07d}.parquet").stat().st_size
    except OSError:
        return None
    if size <= target_bytes:
        return None
    n_rg = sed_local.pixel_row_groups(campaign["sed_dir"], pix)
    nchunk = min(n_rg, max(2, (size + target_bytes - 1) // target_bytes))
    if nchunk < 2:
        return None
    step = (n_rg + nchunk - 1) // nchunk
    return [(lo, min(lo + step, n_rg)) for lo in range(0, n_rg, step)]


def _prep_pixel_chunk(campaign, sel, pix, pixdir, rg_lo=None, rg_hi=None):
    """Prep-pool worker for the grouped-pixel units: one pixel file (or a
    range of its row groups), read through the numeric pre-selection
    (sed_local.pixel_rows_selected -- only the surviving rows ever become
    Python objects), joined and prepared.
    Returns (stars, cfgs, n_selected, n_skipped)."""
    if campaign["catalogs"] and sed_local._catalogs is None:
        sed_local.load_catalogs(campaign["catalogs"])
    rows = [r for r in sed_local.pixel_rows_selected(campaign["sed_dir"], pix,
                                                     sel["filters"],
                                                     rg_lo, rg_hi)
            if _passes(sel, r)]
    if campaign["gaia_store"]:
        sed_local.attach_gaia(rows, campaign["gaia_store"], pix)
    if campaign["reddening"] == "table":
        sed_local.attach_reddening_table(
            rows, campaign["reddening_tables"], pix)
    stars, cfgs, n_skip = _prep_rows(campaign, rows, Path(pixdir))
    return stars, cfgs, len(rows), n_skip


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
    label, name = _unit_names(pix)
    pixdir = work_root / name
    if isinstance(pix, tuple) and pix[0] == "pix":
        # a group of whole pixels under a numeric pre-selection: one
        # filtered read per pixel file, fanned out over the prep pool (the
        # read is ~1-2 s per shard and is what this phase costs)
        stars, cfgs, n_sel, n_skip = [], {}, 0, 0

        def _consume_pix(res):
            nonlocal n_sel, n_skip
            st, cf, ns, nk = res
            stars.extend(st)
            cfgs.update(cf)
            n_sel += ns
            n_skip += nk

        if pool is not None and limit is None:
            # One task per pixel, except that a shard much bigger than the
            # median is split over several tasks by row group: the dense
            # plane pixels are up to 2 GB, and reading one of those in a
            # single worker leaves the other workers -- and every sedfit
            # process behind them -- with nothing to do.
            tasks = []
            for p in pix[2]:
                nrg = _split_row_groups(campaign, p)
                if nrg is None:
                    tasks.append((p, None, None))
                else:
                    tasks += [(p, lo, hi) for lo, hi in nrg]
            futs = [pool.submit(_prep_pixel_chunk, campaign, sel, p,
                                str(pixdir), lo, hi) for p, lo, hi in tasks]
            for f in futs:
                _consume_pix(f.result())
        else:
            for p in pix[2]:
                if limit is not None and n_sel >= limit:
                    break
                _consume_pix(_prep_pixel_chunk(campaign, sel, p, str(pixdir)))
                if limit is not None and len(stars) > limit:
                    del stars[limit:]
        log(f"{label}: {n_sel} of {len(pix[2])} pixel(s) selected, prepared "
            f"{len(stars)} stars ({n_skip} skipped: fewer than "
            f"{campaign['min_points']} usable points) in "
            f"{time.time() - t0:.1f}s")
        return stars, cfgs, n_sel, n_skip
    if isinstance(pix, tuple):      # ("part", n, [(pixel, [ids])])
        # one pushdown-filtered read per pixel file; each takes seconds
        # (row-group skipping over ~1-3M-row files), so the per-pixel work
        # is fanned out over the prep pool. Under a max_stars budget the
        # pixels run serially instead (the budget is order-dependent).
        n_want = sum(len(uids) for _, uids in pix[2])
        stars, cfgs, n_sel, n_skip = [], {}, 0, 0

        def _consume(res):
            nonlocal n_sel, n_skip
            s, m, ns, nk, missing = res
            stars.extend(s)
            cfgs.update(m)
            n_sel += ns
            n_skip += nk
            for uid in missing:
                log(f"WARNING: u_obj_id {uid} not in {sed}")
        if pool is not None and limit is None:
            futs = [pool.submit(_prep_ids_chunk, campaign, sel, p, uids,
                                str(pixdir))
                    for p, uids in pix[2]]
            for f in futs:
                _consume(f.result())
        else:
            for p, uids in pix[2]:
                if limit is not None and n_sel >= limit:
                    break
                if limit is not None:
                    uids = uids[:limit - n_sel]
                _consume(_prep_ids_chunk(campaign, sel, p, uids,
                                         str(pixdir)))
        log(f"{label}: prepared {len(stars)}/{n_want} stars ({n_skip} "
            f"skipped: fewer than {campaign['min_points']} usable points) "
            f"in {time.time() - t0:.1f}s")
        return stars, cfgs, n_sel, n_skip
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


def ensure_mag_grids(campaign, dash, extra=None):
    """Build/refresh the precomputed mag grid (<griddir>/mag/) of every
    candidate grid via `sedfit --premag`. Cheap when up to date: sedfit
    compares the manifest (filter-archive hash + box coverage) and exits
    immediately unless the passbands changed.

    `extra` adds grid sources the campaign itself does not name -- the grids
    a region file's setups introduce, which would otherwise be fitted without
    the mag-grid fast path."""
    if not campaign.get("premag", True):
        return
    boxes = gaiaxp_boxes()
    # every grid the campaign can fit with, including the composite stage's
    # hot component -- it is not one of the candidates, but its fits go
    # through the same mag-grid fast path
    sources = list(campaign["candidates"])
    cp = campaign.get("composite") or {}
    if cp.get("enable") and cp.get("sdb"):
        sources.append(cp["sdb"])
    sources += list(extra or ())
    dirs = sorted({str(resolve_griddir(cand, g))
                   for cand in sources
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
            elif len(tok) == 3 and tok[1].isdigit():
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


# R_55 hard limits from src/fitfun.cpp (set_par REJECTS a value or a
# min/max interval outside them, and the fitter only warns -- the entry is
# then silently not applied). The reddening tables do contain R55 = 2.426
# values, so clamping here is not hypothetical.
R55_HARD_MIN, R55_HARD_MAX = 2.5, 6.0
R55_DEFAULT = 3.02        # sedfit's built-in initial value


def _pf_entries(cand):
    """The candidate's par_full as {name: (value, freeze, min, max)} plus the
    original name order."""
    pf = cand.get("par_full") or {}
    names = list(pf.get("name", []))
    out = {}
    for i, n in enumerate(names):
        out[n] = tuple(pf[k][i] if k in pf and i < len(pf[k]) else None
                       for k in ("value", "freeze", "min", "max"))
    return out, names


def _pf_dict(entries, order):
    """Rebuild a par_full block from _pf_entries output ({} -> None)."""
    if not order:
        return None
    out = {k: [] for k in ("name", "value", "freeze", "min", "max")}
    for n in order:
        v, f, lo, hi = entries[n]
        out["name"].append(n)
        out["value"].append(v)
        out["freeze"].append(f)
        out["min"].append(lo)
        out["max"].append(hi)
    return out


def _par_frozen(cand, suffix):
    """Is the candidate's `par` block freezing this model parameter (checked
    for both the c*_ and c1_ spellings)? None when it does not mention it."""
    par = cand.get("par") or {}
    for pre in ("c*_", "c1_"):
        name = pre + suffix
        if name in par.get("name", []):
            return bool(par["freeze"][par["name"].index(name)])
    return None


def coverage_free(campaign, suffix, meta):
    """Does the star's photometry support freeing this parameter? Applies
    the campaign's coverage.free_if gate for `suffix` ('z', 'logg', 'R_55',
    ...); True when coverage rules are off or the parameter is ungated.
    Missing statistics (no refdata, no reddening prior) fail the conditions
    that need them: freeing on an unknown is how degenerate fits happen."""
    cov = campaign.get("coverage") or {}
    if not cov.get("enable"):
        return True
    rule = (cov.get("free_if") or {}).get(suffix)
    if not rule:
        return True
    n = _num(meta.get("n_good_bands"))
    if n < rule.get("min_points", 0):
        return False
    lo, hi = _num(meta.get("lam_min")), _num(meta.get("lam_max"))
    if rule.get("blue") and not (math.isfinite(lo)
                                 and lo <= cov["blue_anchor"]):
        return False
    if rule.get("red") and not (math.isfinite(hi)
                                and hi >= cov["red_anchor"]):
        return False
    if rule.get("min_span") is not None:
        if not (math.isfinite(lo) and math.isfinite(hi) and lo > 0
                and math.log10(hi / lo) >= rule["min_span"]):
            return False
    if rule.get("min_e4455") is not None:
        e = _num(meta.get("E4455_3d"))
        if not math.isfinite(e):
            e = _num(meta.get("E4455_los_3d"))
        if not (math.isfinite(e) and e >= rule["min_e4455"]):
            return False
    return True


def _r55_entry(campaign, cand, meta):
    """(value, freeze, min, max) for R_55, or None to leave the candidate's
    own setting alone. The sightline's R(55) from the reddening tables is
    the initial value (clamped into sedfit's hard limits: the tables do
    carry values below 2.5, which set_par would reject outright); it is
    freed only for stars whose photometry can constrain the reddening law at
    all -- with little reddening or a short wavelength baseline R(55) is
    degenerate with E(44-55) and only inflates the other errors.

    A candidate that sets R_55 in its own par_full keeps that setting: an
    explicit choice in the campaign file outranks the driver's default, so
    adding the r55 machinery cannot silently change what an existing
    campaign fits. Drop the candidate's R_55 entry to opt in."""
    mode = campaign.get("r55")
    if mode == "ignore" or "R_55" in _pf_entries(cand)[0]:
        return None                    # candidates keep their own R_55
    r = _num(meta.get("R55"))
    have = math.isfinite(r)
    value = (round(min(max(r, R55_HARD_MIN), R55_HARD_MAX), 4) if have
             else _num((_pf_entries(cand)[0].get("R_55") or (NAN,))[0]))
    if not math.isfinite(value):
        value = R55_DEFAULT
    free = mode == "free" and coverage_free(campaign, "R_55", meta)
    if not have and not free:
        return None                    # nothing to change
    return (value, 0 if free else 1, R55_HARD_MIN, R55_HARD_MAX)


def star_priors(campaign, meta):
    """The config's "priors" block for one star, or None.

    Currently only E(44-55): the reddening map measured this star's sightline
    and distance and produced a value WITH an uncertainty, which is what a
    Gaussian prior expresses. The e_bound box is the alternative and the two
    are mutually exclusive -- a box says every value inside it is equally
    good and everything outside impossible, which for a dust-map value is
    both too weak in the middle and too strong at the edges.

    sigma is the map's own half-interval (E4455_bj_lo..hi, scaled by
    sigma_scale) floored at sigma_floor, or the campaign's fixed `sigma`
    where the tables carry no interval. Stars the map does not cover get no
    prior at all -- their reddening stays free, as it always was."""
    rp = campaign["reddening_prior"]
    if not rp["enable"]:
        return None
    mu = _num(meta.get("E4455_3d"))
    if not math.isfinite(mu):
        return None
    lo, hi = _num(meta.get("E4455_lo_3d")), _num(meta.get("E4455_hi_3d"))
    sig = NAN
    if math.isfinite(lo) and math.isfinite(hi) and hi >= lo:
        sig = 0.5 * (hi - lo) * float(rp["sigma_scale"])
    if not math.isfinite(sig) and rp["sigma"] is not None:
        sig = float(rp["sigma"])
    if not math.isfinite(sig):
        sig = 0.0
    sig = max(sig, float(rp["sigma_floor"]))
    if not (sig > 0):
        return None
    return {"name": ["E_44m55"], "value": [round(max(0.0, mu), 4)],
            "sigma": [round(sig, 4)]}


def star_par_full(campaign, cand, meta):
    """The candidate's par_full specialised for one star: the E(44-55) bound
    from the 3D-dust map and the sightline's R(55). Returns None when neither
    applies (the caller then uses the candidate's own block unchanged).

    Both entries are merged INTO the candidate's par_full rather than
    replacing it, so a candidate that pins e.g. R_55 itself keeps its
    setting."""
    entries, order = _pf_entries(cand)
    changed = False

    # E(44-55): initial value + a +-e_bound window around the map value.
    # Keeps degenerate few-band fits from sliding along the Teff/E reddening
    # ridge into secondary chi^2 minima.
    width = campaign.get("e_bound")
    if campaign["reddening_prior"]["enable"]:
        width = 0        # the prior replaces the box (see star_priors)
    e3d = _num(meta.get("E4455_3d"))
    if (width and math.isfinite(e3d) and "E_44m55" not in entries
            and "E_44m55" not in (cand.get("par") or {}).get("name", [])):
        e3d = max(0.0, e3d)
        entries["E_44m55"] = (round(e3d, 4), 0,
                              round(max(0.0, e3d - width), 4),
                              round(e3d + width, 4))
        order.append("E_44m55")
        changed = True

    r55 = _r55_entry(campaign, cand, meta)
    if r55 is not None:
        if "R_55" not in entries:
            order.append("R_55")
        entries["R_55"] = r55
        changed = True

    return _pf_dict(entries, order) if changed else None


def write_config(campaign, cand, stardir, meta):
    """One sedfit config for (star, candidate); returns its path."""
    # safety net: sedfit's JSON reader wants a number for `freeze`, so an
    # "auto" that reached here unresolved would abort the fit. A candidate
    # without "auto" flags comes back unchanged, so this costs nothing.
    cand = resolve_auto_freeze(campaign, cand, meta)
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
    pfull = star_par_full(campaign, cand, meta)
    if pfull is not None:
        cfg["par_full"] = pfull
    elif "par_full" in cand:
        cfg["par_full"] = cand["par_full"]
    priors = star_priors(campaign, meta)
    if priors is not None:
        cfg["priors"] = priors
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
    # Every sedfit process reloads the grids it needs (~120 ms with the mag
    # grids) against ~13 ms for the fit itself, so splitting a small batch
    # over all `jobs` processes spends far more on startup than on fitting.
    # Give each process at least MIN_PER_JOB fits before adding another; a
    # full campaign unit has thousands, so this leaves it at `jobs` exactly.
    MIN_PER_JOB = 16
    jobs = max(1, min(jobs, -(-len(config_paths) // MIN_PER_JOB)))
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
    # A poll costs one stat() per pending config, so the 1 s floor is right
    # for a campaign unit (thousands pending) and pure latency for a region
    # batch that finishes in under a second.
    poll = (min(5.0, max(1.0, len(pending) / 2e5)) if len(pending) >= 500
            else 0.05)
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
        # written only when the fit had priors (chisqr_reduced stays purely
        # photometric; this is the prior's share of the statistic)
        "prior_chi2": float(kv.get("prior_chi2", "0")),
        "dof": int(float(kv.get("dof", "0"))),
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
    """Ordering key: smaller is better. Failed/NaN fits sort last.

    With priors configured the ranking uses the FULL statistic the fits
    minimized, chi2_phot + prior_chi2, per degree of freedom: a candidate
    that buys photometric agreement by pushing the reddening away from its
    dust-map value has not actually explained the star better, and the same
    prior applies to every candidate, so the comparison stays fair. Without
    priors prior_chi2 is 0 and this is the plain (norm_chi_red,
    chisqr_reduced) ordering, unchanged."""
    n, c = res["norm_chi_red"], res["chisqr_reduced"]
    if not (math.isfinite(n) and math.isfinite(c)):
        return (math.inf, math.inf)
    pen, dof = res.get("prior_chi2", 0.0), res.get("dof", 0)
    if pen and dof > 0:
        c += pen / dof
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

      e4455     fitted E(44-55) redder than the survey value (wrongly blue)
      outliers  > outlier_frac of the prepared points flagged as sed_outlier
      gap       HRD position between the main sequence and the WD track
      sub_wd    HRD position below the WD cooling track
      teff_wide Teff confidence interval wider than teff_wide_rel * Teff
      cool_z    cool dwarf (dK/dM) fitted with a frozen metallicity
      ob_logg   hot star (OB) fitted with a frozen surface gravity

    cool_z/ob_logg are classification triggers, not failure triggers: they
    fire on a perfectly good fit whose parameter set was too restrictive for
    that kind of star. Both are off by default.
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
    t_lo, t_hi = _num(rec.get("p_c1_teff_lo")), _num(rec.get("p_c1_teff_hi"))
    if (teff > 0 and math.isfinite(t_lo) and math.isfinite(t_hi)
            and t_hi - t_lo > rf["teff_wide_rel"] * teff):
        reasons.append("teff_wide")
    # spectral-type triggers: the fit is fine, but a parameter this kind of
    # star needs was frozen (the base pass freezes what the coverage rules
    # cannot justify -- for these stars the parameter is worth a second fit
    # even on marginal data, because frozen it is simply wrong)
    logg = _num(rec.get("p_c1_logg"))
    if (rf["cool_z"] and 0 < teff <= rf["cool_z_teff_max"]
            and logg >= rf["cool_z_logg_min"]):
        reasons.append("cool_z")
    if rf["ob_logg"] and teff >= rf["ob_logg_teff_min"]:
        reasons.append("ob_logg")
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


def _free_par_candidate(campaign, base, rec, name, suffix, init=None):
    """Copy of the star's winning candidate with one model parameter freed
    (and started from the adopted fit, or `init`). None when the candidate's
    grid cannot vary that parameter, or the base fit already had it free --
    refitting an already-free parameter from its own solution just repeats
    the fit. (A grid parameter the candidate does not mention at all is
    already free: sedfit only freezes single-node axes.)"""
    axes = grid_axes(campaign, base)
    lo, hi = axes.get(suffix, (NAN, NAN))
    if not (math.isfinite(lo) and math.isfinite(hi) and lo < hi):
        return None
    if _par_frozen(base, suffix) is not True:
        return None
    if init is None:
        init = _num(rec.get(f"p_c1_{suffix}"))
    if not math.isfinite(init):
        init = 0.5 * (lo + hi)
    par = {k: list(v) for k, v in (base.get("par") or {
        "name": [], "value": [], "freeze": []}).items()}
    # the pass asks "does this one extra degree of freedom improve the
    # adopted solution?", so it restarts FROM that solution rather than from
    # the campaign's generic initial values -- otherwise it is a fresh fit
    # that happens to have one more free parameter, and a worse chi^2 says
    # nothing about the parameter.
    for i, (n, frozen) in enumerate(zip(par["name"], par["freeze"])):
        if frozen:
            continue
        sfx = _par_suffix(n)
        v = _num(rec.get(f"p_c1_{sfx}"))
        a_lo, a_hi = axes.get(sfx, (NAN, NAN))
        if math.isfinite(v) and math.isfinite(a_lo):
            par["value"][i] = round(min(max(v, a_lo), a_hi), 3)
    val = round(min(max(init, lo), hi), 3)
    for pre in ("c*_", "c1_"):
        if pre + suffix in par["name"]:
            i = par["name"].index(pre + suffix)
            par["value"][i], par["freeze"][i] = val, 0
            break
    else:
        par["name"].append("c*_" + suffix)
        par["value"].append(val)
        par["freeze"].append(0)
    out = dict(base)
    out["name"] = name
    out["par"] = par
    return out


def cool_z_candidate(campaign, base, rec):
    """dK/dM second pass with the metallicity free. Cool dwarfs' optical
    fluxes are reshaped by line/molecular blanketing, so a z frozen at the
    campaign default (or at the GSP-Phot prior) biases Teff -- and with it
    the radius. Starts from the Gaia prior where there is one."""
    return _free_par_candidate(campaign, base, rec, RF_COOL_Z, "z",
                               init=_num(rec.get("mh_gspphot")))


def ob_logg_candidate(campaign, base, rec):
    """OB second pass with the surface gravity free. The Balmer jump makes
    logg a genuine broadband observable for hot stars, and it is what
    separates a main-sequence B star from a blue horizontal-branch star or a
    subdwarf -- the ZAMS logg the base pass assumes prejudges exactly that.
    Starts from the base fit's (assumed) value."""
    return _free_par_candidate(campaign, base, rec, RF_OB_LOGG, "logg")


def binary_candidate(campaign, t1, t2, meta=None):
    """Two-component candidate: the refit.binary_grids candidates' first
    grids stacked, their single-component par blocks translated to c1_/c2_,
    and the components' initial Teffs set to t1/t2 (clamped per grid).

    The sources go through resolve_auto_freeze first (each against its own
    grid's axes), so a campaign using "auto" freeze flags cannot leak them
    into the two-component config."""
    byname = {c["name"]: c for c in campaign["candidates"]}
    srcs = [resolve_auto_freeze(campaign, byname[n], meta or {})
            for n in campaign["refit"]["binary_grids"]]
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


def _railed(campaign, cand, rec, tol):
    """Which FREE grid axes of the adopted single-component fit sit on an
    edge of their grid ('the fit ran into the grid boundary'): the model
    cannot follow the star any further in that direction, so the value it
    reports is a limit, not a measurement. Frozen axes are skipped -- a
    frozen value that happens to coincide with an edge says nothing about
    the fit."""
    hits = []
    tmin, tmax, gmin, gmax = grid_ranges(campaign, cand)
    for suffix, val, lo, hi in (
            ("teff", _num(rec.get("p_c1_teff")), tmin, tmax),
            ("logg", _num(rec.get("p_c1_logg")), gmin, gmax)):
        if not math.isfinite(val) or _par_frozen(cand, suffix):
            continue
        if not (math.isfinite(lo) and math.isfinite(hi)):
            continue
        for edge in (lo, hi):
            if abs(val - edge) <= tol * max(abs(edge), 1.0):
                hits.append(suffix)
                break
    return hits


def composite_fails(campaign, base, rec):
    """Does the adopted single-star solution fail to describe this star?
    Either the excess noise the fit needed exceeds the threshold, or a free
    grid axis is railed. Returns the reason detail (a short string) or None.
    """
    cp = campaign["composite"]
    if not cp["enable"]:
        return None
    n = _num(rec.get("norm_chi_red"))
    if math.isfinite(n) and n > cp["norm_chi_red"]:
        return "chi2"
    rails = _railed(campaign, base, rec, cp["rail_tol"])
    if rails:
        return "rail_" + "_".join(rails)
    ms = campaign.get("ms_first")
    if cp["mr_implausible"] and ms and not ms_plausible(rec, ms):
        return "radius"
    # a fit that produced no statistic at all (sedfit failed on this star)
    # is not evidence for a composite; leave it to the failure bookkeeping
    return None


def composite_candidate(campaign, comp, meta):
    """One hot-subdwarf + main-sequence candidate: component 1 is the
    campaign's prescribed hot star (a standard sdB unless the campaign says
    otherwise), component 2 the ms_candidate's grid seeded at this
    companion's temperature.

    The surface ratio -- the parameter that actually decides whether a
    composite is detected -- starts at (R_companion / R_sdB)^2 and is the
    only extra free parameter: an sdB contributes a few percent of the
    optical flux of an F star, so a fit started at sur_ratio = 1 sits in a
    region of parameter space no real composite occupies."""
    cp = campaign["composite"]
    byname = {c["name"]: c for c in campaign["candidates"]}
    ms_src = resolve_auto_freeze(campaign, byname[cp["ms_candidate"]], meta)
    sdb_src = cp["sdb"]
    grids, bpaths = [], []
    par = {"name": [], "value": [], "freeze": []}
    pfull = {"name": [], "value": [], "freeze": [], "min": [], "max": []}

    for comp_no, src in ((1, sdb_src), (2, ms_src)):
        grids.append(src["griddirectories"][0])
        for bp in src.get("bpaths", ["./"]):
            if bp not in bpaths:
                bpaths.append(bp)
        p = src.get("par", {"name": [], "value": [], "freeze": []})
        for n, v, f in zip(p["name"], p["value"], p["freeze"]):
            if n.startswith(("c*_", "c1_")):
                n = f"c{comp_no}_" + n.split("_", 1)[1]
            par["name"].append(n)
            par["value"].append(v)
            par["freeze"].append(f)
        pf = src.get("par_full")
        if pf:
            for i, n in enumerate(pf["name"]):
                if n.startswith(("c*_", "c1_")):
                    n = f"c{comp_no}_" + n.split("_", 1)[1]
                elif comp_no > 1:
                    continue          # shared entries (R_55) only once
                if n in pfull["name"]:
                    continue
                pfull["name"].append(n)
                for key in ("value", "freeze", "min", "max"):
                    pfull[key].append(pf[key][i])

    # the companion's seed overrides whatever the ms candidate carried
    tmin, tmax, gmin, gmax = grid_ranges(campaign, ms_src)
    teff = round(min(max(float(comp["teff"]), tmin), tmax), 1)
    _set_entry(par, "c2_teff", teff, 0)
    if comp.get("logg") is not None:
        _set_entry(par, "c2_logg",
                   round(min(max(float(comp["logg"]), gmin), gmax), 3), 1)
    sur = comp.get("sur_ratio")
    if sur is None:
        radius = float(comp.get("radius", 1.0))
        sur = (radius / float(cp["sdb_radius"])) ** 2
    _set_entry(par, "c2_sur_ratio", round(float(sur), 4), 0)

    out = {"name": CP_PREFIX + str(comp["name"]),
           "griddirectories": grids, "bpaths": bpaths, "par": par}
    if pfull["name"]:
        out["par_full"] = pfull
    return out


def _set_entry(par, name, value, freeze):
    """Set (or append) one entry of a `par` block in place."""
    if name in par["name"]:
        i = par["name"].index(name)
        par["value"][i] = value
        par["freeze"][i] = freeze
    else:
        par["name"].append(name)
        par["value"].append(value)
        par["freeze"].append(freeze)


def plan_refits(campaign, base, rec):
    """(trigger reasons, refit candidate dicts) for one star; `base` is the
    star's winning campaign candidate, `rec` the flat record refit_reasons
    describes. No triggers -> ([], [])."""
    reasons = refit_reasons(campaign, rec)
    cp_detail = composite_fails(campaign, base, rec)
    if cp_detail:
        reasons = reasons + [CP_REASON + ":" + cp_detail]
    if not reasons:
        return [], []
    rf = campaign["refit"]
    fired = {r.split(":", 1)[0] for r in reasons}
    cands = []
    if fired & {"e4455", "sub_wd", "teff_wide"}:
        # teff_wide: the fit is trapped in a shallow secondary minimum along
        # the Teff/E ridge -- restart from the GSP-Phot (or cooler) seed
        c = redder_candidate(campaign, base, rec)
        if c:
            cands.append(c)
    if "outliers" in fired:
        cands.append(loose_candidate(campaign, base))
    if rf["binary"] and fired & {"e4455", "outliers", "gap"}:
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
            cands.append(binary_candidate(campaign, t1, t2, rec))
    # spectral-type passes: one extra free parameter each, on the winning
    # candidate's own grid
    for fires, build in (("cool_z", cool_z_candidate),
                         ("ob_logg", ob_logg_candidate)):
        if fires in fired:
            c = build(campaign, base, rec)
            if c:
                cands.append(c)
    # composite pass: one two-component fit per companion seed
    if cp_detail:
        cands += [composite_candidate(campaign, comp, rec)
                  for comp in campaign["composite"]["companions"]]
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

    rg = ap.add_argument_group(
        "region refits",
        "Refit the stars in a drawn/queried region of a diagram with extra "
        "setups (see scripts/regions.py for the file format; draw the "
        "polygons with bulk_plot.py --draw-regions).")
    rg.add_argument("--regions", metavar="FILE",
                    help="region file: post-pass over the written result "
                         "tables that refits the stars falling in each "
                         "region with that region's extra setups, records "
                         "every result in cand_rg_* columns and adopts the "
                         "new solution per the region's 'adopt' mode")
    rg.add_argument("--regions-out", metavar="DIR",
                    help="where the updated tables go (default: "
                         "<out_root>_rg); untouched tables are linked "
                         "through, so the directory is a complete campaign")
    rg.add_argument("--in-place", action="store_true",
                    help="rewrite the campaign's OWN tables instead "
                         "(atomically, per table) -- there is no second "
                         "copy to fall back on")
    rg.add_argument("--max-tables", type=int, metavar="N",
                    help="only process the first N result tables -- try a "
                         "region file on a couple of them before committing "
                         "to the whole campaign")
    rg.add_argument("--dry-run", action="store_true",
                    help="report how many stars each region and setup would "
                         "take and stop; reads only the result tables")
    rg.add_argument("--no-extract-cache", action="store_true",
                    help="read the selected stars straight from the "
                         "campaign's SED tables instead of caching them "
                         "first (only sensible when those are small)")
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

    spec = None
    if args.regions:
        try:
            spec = regions.load_regions(args.regions, campaign)
        except regions.RegionError as e:
            sys.exit(f"bulk_fit: {e}")
        if not spec["regions"]:
            sys.exit(f"bulk_fit: {args.regions} defines no regions")
        # the region file records the campaign its polygons were drawn
        # against; running it against a different one silently resolves the
        # setups from the wrong candidates
        named = regions.campaign_path(spec, args.regions)
        if named and named.resolve() != Path(args.campaign).resolve():
            print(f"bulk_fit: WARNING: {args.regions} was written for "
                  f"{named}, not {args.campaign} -- its setups resolve "
                  f"against the campaign given here", file=sys.stderr)

    with Dashboard(enabled=not args.no_tui) as dash:
        if spec is not None:
            _region_refit(campaign, spec, args, work_root, out_root, dash)
        elif args.refit_existing:
            _refit_existing(campaign, args, work_root, out_root, dash)
        else:
            _run_campaign(campaign, args, work_root, out_root, dash)


def _fit_batch(campaign, pix, stars, cfgs, work_root, dash, clean):
    """Fit the prepared stars of one work unit; returns ({stardir:
    ms_accepted}, n_fits). MS-first semantics as before, scoped to the
    unit. All candidate configs come pre-written from the prep stage
    (cfgs: {stardir: {candidate: path}}); the fallback write covers stars
    prepped by older paths."""
    label, name = _unit_names(pix)
    ms = campaign.get("ms_first")

    def cfg_for(cand, stardir, meta, per_star=None):
        return (cfgs.get(stardir, {}).get(cand["name"])
                or write_config(campaign,
                                per_star or resolve_auto_freeze(
                                    campaign, cand, meta),
                                stardir, meta))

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
    label, name = _unit_names(pix)
    byname = {c["name"]: c for c in campaign["candidates"]}
    info, cfgs = {}, []
    for stardir, meta in stars:
        best, res, _ = _adopted(campaign, stardir, accepted)
        if res is None:
            continue
        # the refits build on what this star was actually fitted with, so
        # the winning candidate's "auto" freeze flags are resolved first
        reasons, cands = plan_refits(
            campaign, resolve_auto_freeze(campaign, byname[best], meta),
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
    label, _ = _unit_names(pix)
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
               # quality/coverage columns the plotting filters work on
               "lam_min": meta.get("lam_min", NAN),
               "lam_max": meta.get("lam_max", NAN),
               "plx_rel_err": meta.get("plx_rel_err", NAN),
               # the quantities a numeric pre-selection cuts on, so the
               # output table can be re-cut without going back to the SED
               # table (NaN on tables without Gaia BP/RP or a parallax)
               "bp_rp": meta.get("bp_rp", NAN),
               "dist_pc": meta.get("dist_pc", NAN),
               "E4455_3d": meta.get("E4455_3d", NAN),
               "E4455_lo_3d": meta.get("E4455_lo_3d", NAN),
               "E4455_hi_3d": meta.get("E4455_hi_3d", NAN),
               "R55_table": meta.get("R55", NAN)}
        if ms:
            row["ms_accepted"] = bool(accepted.get(stardir, False))
        for name in (c["name"] for c in campaign["candidates"]):
            r = results.get(name)
            row[f"cand_{name}_norm_chi_red"] = \
                r["norm_chi_red"] if r else NAN
            row[f"cand_{name}_chisqr_reduced"] = \
                r["chisqr_reduced"] if r else NAN
            if campaign["store_all_candidates"] and r:
                row.update({f"cand_{name}_{k}": v for k, v in r.items()
                            if k.startswith("p_")})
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

    # ---- 0b. extract cache (id-selected campaigns): pull the selected stars'
    #          SED rows out of the huge source shards ONCE into a compact
    #          sed_xgaia-shaped cache and fit from there. Repointing sed_dir
    #          is all it takes -- pixel_rows_by_ids reads the cache unchanged.
    ec = campaign.get("extract_cache")
    if ec and _selection_ids(dict(campaign["selection"])) \
            and not (args.pixels):
        cache_dir = Path(ec) if isinstance(ec, str) else work_root / "sed_cache"
        build_extract_cache(campaign, dict(campaign["selection"]),
                            cache_dir, dash.log)
        campaign["sed_dir"] = str(cache_dir)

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
                                 dash.log, prep_pool),
                depth=campaign["prefetch"]):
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
                for k in ("E4455_3d", "E4455_los_3d", "teff_gspphot",
                          "mh_gspphot", "R55"):
                    if k not in rec or not math.isfinite(_num(rec.get(k))):
                        rec[k] = srow.get(k)
            base = byname.get(row["best_candidate"])
            if base is None:
                continue
            # tables written before the coverage columns have no lam_min/
            # lam_max, so the gated parameters resolve to "frozen" -- which
            # is exactly what those runs fitted
            reasons, cands = plan_refits(
                campaign, resolve_auto_freeze(campaign, base, rec), rec)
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
                campaign["min_points"], refdata=campaign["refdata"])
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


# ---------------------------------------------------------------------------
# region-driven refit pass (--regions)
# ---------------------------------------------------------------------------

_ADOPT_RANK = {"never": 0, "better": 1, "always": 2}


def _result_tables(out_root, pixels=None):
    """The campaign's written result tables, in a stable order. Both unit
    namings are accepted: hpx_NNNNNNN (one pixel per unit) and part_NNNN
    (byte-packed pixel groups / id parts)."""
    tables = sorted(list(out_root.glob("hpx_*.parquet"))
                    + list(out_root.glob("part_*.parquet")))
    if pixels:
        want = {f"hpx_{p:07d}.parquet" for p in pixels}
        tables = [t for t in tables if t.name in want]
    return tables


def _region_plan(campaign, spec, tables, dash):
    """Sweep the result tables and decide which stars get which setups.

    Returns ({table name: {u_obj_id: ({setup: adopt mode}, [region names])}},
    {region name: star count}, {setup name: star count}). The sweep reads
    only the result tables (a few hundred MB), never the SED tables, so a
    --dry-run costs seconds."""
    try:
        import pandas as pd
    except ImportError:
        sys.exit("bulk_fit: --regions needs pandas (the region masks are "
                 "evaluated on the result tables)")
    import pyarrow.parquet as pq
    plan = {}
    per_region = {r["name"]: 0 for r in spec["regions"]}
    per_setup = {}
    for tbl in tables:
        df = pq.read_table(tbl).to_pandas()
        if not len(df) or "u_obj_id" not in df.columns:
            continue
        uids = df["u_obj_id"].to_numpy()
        hits = {}
        for region in spec["regions"]:
            try:
                mask = regions.region_mask(df, region)
            except regions.RegionError as e:
                sys.exit(f"bulk_fit: {e}")
            n = int(mask.sum())
            if not n:
                continue
            per_region[region["name"]] += n
            for uid in uids[mask]:
                want, names = hits.setdefault(int(uid), ({}, []))
                names.append(region["name"])
                for s in region["setups"]:
                    cur = want.get(s)
                    if cur is None or _ADOPT_RANK[region["adopt"]] > \
                            _ADOPT_RANK[cur]:
                        want[s] = region["adopt"]
                    per_setup[s] = per_setup.get(s, 0) + (cur is None)
        if hits:
            plan[tbl.name] = hits
    return plan, per_region, per_setup


def _region_star_candidates(campaign, spec, want, meta, rec, dash, uid):
    """Every candidate one star's setups produce, with the adoption mode each
    of them inherits from the setup. Returns ([candidates], {name: mode})."""
    cands, modes = [], {}
    for setup, mode in want.items():
        try:
            built = regions.setup_candidates(campaign, setup,
                                             spec["setups"][setup], meta, rec)
        except regions.RegionError as e:
            sys.exit(f"bulk_fit: {e}")
        except Exception as e:
            dash.log(f"WARNING: star {uid}: setup '{setup}' could not be "
                     f"built ({type(e).__name__}: {e}) -- skipped")
            continue
        for c in built:
            cands.append(c)
            modes[c["name"]] = mode
    return cands, modes


def _region_prepare(campaign, uids, pixdir, dash):
    """Prepare the selected stars of one table: fetch their SED rows (grouped
    by the HEALPix pixel encoded in the id), join Gaia and the reddening
    tables, and write the per-star work dirs. Returns {uid: (stardir, meta)}.
    """
    by_pix = {}
    for uid in uids:
        by_pix.setdefault(_gaia_pixel(uid), []).append(uid)
    out = {}
    n_missing = n_thin = 0
    for pix, ids in sorted(by_pix.items()):
        try:
            srows = sed_local.pixel_rows_by_ids(campaign["sed_dir"], pix, ids)
        except FileNotFoundError:
            srows = []
        if campaign["gaia_store"] and srows:
            sed_local.attach_gaia(srows, campaign["gaia_store"], pix)
        if campaign["reddening"] == "table" and srows:
            sed_local.attach_reddening_table(
                srows, campaign["reddening_tables"], pix)
        found = set()
        for srow in srows:
            uid = int(srow["u_obj_id"])
            found.add(uid)
            stardir = pixdir / str(uid)
            meta = sed_local.prepare_star(
                srow, stardir, campaign["distance"], campaign["reddening"],
                campaign["keep_blends"], campaign["min_points"],
                refdata=campaign["refdata"])
            if meta is None:
                n_thin += 1
                continue
            out[uid] = (stardir, meta)
        n_missing += len(set(ids) - found)
    if n_missing or n_thin:
        dash.log(f"  {n_missing} star(s) not found in the SED tables, "
                 f"{n_thin} with too few photometry points -- left unchanged")
    return out


def _region_extract_cache(campaign, plan, work_root, dash):
    """Pull every selected star's SED row out of the (huge) source shards
    once, into a compact cache, and repoint sed_dir at it. This is what makes
    a region pass cost minutes: the stars are scattered over thousands of
    shards, and a by-id read of a source shard decodes a whole row group.

    Location: the campaign's 'extract_cache' when it names a directory, else
    <work_root>/sed_cache. --no-extract-cache reads the source tables
    directly (right only when they are already small)."""
    ids = sorted({uid for hits in plan.values() for uid in hits})
    if not ids:
        return
    ec = campaign.get("extract_cache")
    cache_dir = Path(ec) if isinstance(ec, str) else work_root / "sed_cache"
    build_extract_cache(campaign, {"ids": ids}, cache_dir, dash.log)
    campaign["sed_dir"] = str(cache_dir)


def _same_cell(x, y):
    """Equality that treats NaN as equal to itself. Without it every NaN
    parameter column would look changed and the whole table would be
    rewritten, which is exactly the cost this path exists to avoid."""
    if x is y:
        return True
    if isinstance(x, float) and isinstance(y, float):
        return x == y or (math.isnan(x) and math.isnan(y))
    return x == y


def _patch_table(at, sel_idx, before, after):
    """Write the refitted rows back into the Arrow table they came from.

    The obvious implementation -- to_pylist(), edit, from_pylist() -- costs
    ~3.6 s per part table (27k rows x 188 columns) whether the region touched
    147 stars or 2, and dwarfs the fits themselves (13 ms each). Instead only
    the selected rows are materialized, and only the columns that actually
    changed are rebuilt; everything else is carried over as the Arrow arrays
    already read from disk. Columns keep their original type where the new
    values still fit, and new ones (regions, region_setups, cand_rg_*) are
    appended null-filled outside the selection."""
    import pyarrow as pa
    changed = set()
    for b, a in zip(before, after):
        for k in set(b) | set(a):
            if not _same_cell(b.get(k), a.get(k)):
                changed.add(k)
    if not changed:
        return at
    have = set(at.schema.names)
    # New columns are appended in the order the refitted rows acquired them,
    # which is the order the older dict-based path produced -- so tables
    # written by either path share one column order.
    fresh = []
    for a in after:
        for k in a:
            if k in changed and k not in have and k not in fresh:
                fresh.append(k)
    out = at
    for k in sorted(k for k in changed if k in have) + fresh:
        if k in have:
            vals = at.column(k).to_pylist()
            typ = at.schema.field(k).type
        else:
            vals = [None] * at.num_rows
            typ = None
        for i, a in zip(sel_idx, after):
            vals[i] = a.get(k)
        try:
            arr = pa.array(vals, type=typ) if typ is not None else pa.array(vals)
        except (pa.ArrowInvalid, pa.ArrowTypeError, OverflowError):
            arr = pa.array(vals)   # a value outside the stored type: widen it
        if k in have:
            out = out.set_column(out.schema.get_field_index(k), k, arr)
        else:
            out = out.append_column(k, arr)
    return out


def _region_adopt(row, cands, modes, campaign, results):
    """Merge one star's region fits into its stored row: record every result,
    then adopt by the setups' modes -- 'always' replaces the stored solution
    outright (the best of the always-setups if there are several), 'better'
    competes with it on quality_key, 'never' is recorded only."""
    always, better = {}, {}
    for c in cands:
        r = results.get(c["name"])
        if r is None:
            continue
        row[f"cand_{c['name']}_norm_chi_red"] = r["norm_chi_red"]
        row[f"cand_{c['name']}_chisqr_reduced"] = r["chisqr_reduced"]
        if campaign["store_all_candidates"]:
            row.update({f"cand_{c['name']}_{k}": v for k, v in r.items()
                        if k.startswith("p_")})
        (always if modes[c["name"]] == "always" else
         better if modes[c["name"]] == "better" else {})[c["name"]] = r
    if always:
        best = min(always, key=lambda k: quality_key(always[k]))
        row["best_candidate"] = best
        row.update(always[best])
        return True
    if better:
        # "" is the stored solution; it keeps the prior penalty it was
        # ranked with, so the comparison is the one the campaign made
        pool = dict(better)
        pool[""] = {"norm_chi_red": _num(row.get("norm_chi_red")),
                    "chisqr_reduced": _num(row.get("chisqr_reduced")),
                    "prior_chi2": _num(row.get("prior_chi2")) or 0.0,
                    "dof": _num(row.get("dof")) or 0}
        best = min(pool, key=lambda k: quality_key(pool[k]))
        if best:
            row["best_candidate"] = best
            row.update(pool[best])
            return True
    return False


def _region_refit(campaign, spec, args, work_root, out_root, dash):
    """--regions: post-pass over the already-written result tables. Stars
    that fall in a region of the region file are refitted with that region's
    extra setups; everything tried is recorded in cand_rg_* columns and the
    region's adoption mode decides whether the new solution replaces the old
    one. Writes a fresh out_root (untouched tables linked through) unless
    --in-place rewrites the campaign's own tables."""
    tables = _result_tables(out_root, args.pixels)
    if not tables:
        dash.log(f"regions: no result tables in {out_root}")
        return
    if args.max_tables:
        tables = tables[:args.max_tables]
        dash.log(f"regions: limited to the first {len(tables)} table(s)")
    dash.set_phase(f"regions: scanning {len(tables)} result table(s)", None,
                   count_stars=False, fits=False)
    t0 = time.time()
    plan, per_region, per_setup = _region_plan(campaign, spec, tables, dash)
    n_stars = sum(len(h) for h in plan.values())
    for r in spec["regions"]:
        dash.log(f"region '{r['name']}': {per_region[r['name']]} star(s), "
                 f"setups {','.join(r['setups']) or '(none)'}, "
                 f"adopt={r['adopt']}")
    for s, n in sorted(per_setup.items()):
        dash.log(f"setup '{s}': {n} star(s) x "
                 f"{len(regions.setup_names(campaign, s, spec['setups'][s]))} "
                 f"fit(s)")
    dash.log(f"regions: {n_stars} star(s) selected in "
             f"{len(plan)}/{len(tables)} table(s) "
             f"({_fmt_dur(time.time() - t0)})")
    if args.dry_run:
        dash.log("regions: --dry-run, no fits")
        return
    if not n_stars:
        return

    dest = out_root if args.in_place else (
        Path(args.regions_out) if args.regions_out
        else Path(str(out_root).rstrip("/") + "_rg"))
    if not args.in_place:
        if dest.resolve() == out_root.resolve():
            sys.exit("bulk_fit: --regions-out is the campaign's own out_root "
                     "-- pass --in-place if you really mean to rewrite it")
        dest.mkdir(parents=True, exist_ok=True)
        dash.log(f"regions: writing to {dest} (the campaign's own tables "
                 f"are left untouched)")
    ensure_mag_grids(campaign, dash, extra=[
        g for name, setup in spec["setups"].items()
        if name in {s for r in spec["regions"] for s in r["setups"]}
        for g in regions.setup_grid_sources(campaign, name, setup)])
    if not args.no_extract_cache:
        _region_extract_cache(campaign, plan, work_root, dash)
    clean = not args.keep_work and (args.clean or campaign["clean"])

    import pyarrow as pa
    import pyarrow.parquet as pq
    tot_fits = tot_adopt = tot_stars = 0
    for tbl in tables:
        outp = dest / tbl.name
        hits = plan.get(tbl.name)
        if not args.in_place and outp.exists() and not args.overwrite:
            continue                      # resume
        if not hits:
            if not args.in_place:
                _link_through(tbl, outp)
            continue
        at = pq.read_table(tbl)
        # only the selected stars become Python objects; the rest of the
        # table stays in Arrow and is carried through untouched
        all_uids = at.column("u_obj_id").to_pylist()
        sel_idx = [i for i, u in enumerate(all_uids) if int(u) in hits]
        rows = at.take(pa.array(sel_idx, pa.int64())).to_pylist()
        before = [dict(r) for r in rows]
        pixdir = work_root / "regions" / tbl.stem
        dash.set_phase(f"{tbl.name}: preparing {len(hits)} star(s)", None,
                       count_stars=False, fits=False)
        prepared = _region_prepare(campaign, sorted(hits), pixdir, dash)
        cfgs, per_star = [], {}
        for row in rows:
            uid = int(row["u_obj_id"])
            hit = hits.get(uid)
            if hit is None:
                continue
            want, names = hit
            row["regions"] = ",".join(names)
            if uid not in prepared:
                continue
            stardir, meta = prepared[uid]
            # the stored result is what the recipes read the base fit from;
            # meta fills in what the table does not carry (the GSP-Phot
            # prior, the coverage span). Nulls never clobber a real value.
            rec = {**meta, **{k: v for k, v in row.items() if v is not None}}
            cands, modes = _region_star_candidates(campaign, spec, want, meta,
                                                   rec, dash, uid)
            if not cands:
                continue
            row["region_setups"] = ",".join(c["name"] for c in cands)
            for c in cands:
                cfgs.append((c["name"],
                             write_config(campaign, c, stardir, meta)))
            per_star[uid] = (row, stardir, cands, modes)
        if cfgs:
            cfgs.sort(key=lambda t: t[0])   # group by candidate: fewer grid
            paths = [p for _, p in cfgs]    # reloads per sedfit process
            dash.set_phase(f"{tbl.name}: region fits ({len(per_star)} stars)",
                           len(paths), count_stars=False)
            run_multi(campaign, paths,
                      work_root / "logs" / f"{tbl.stem}_rg", dash, clean)
            tot_fits += len(paths)
        n_adopt = 0
        for uid, (row, stardir, cands, modes) in per_star.items():
            results = {}
            for c in cands:
                r = parse_result(stardir / f"cand_{c['name']}")
                if r is not None:
                    results[c["name"]] = r
                _parse_cache.pop(str(stardir / f"cand_{c['name']}"), None)
            n_adopt += _region_adopt(row, cands, modes, campaign, results)
        if clean:
            shutil.rmtree(pixdir, ignore_errors=True)
        tot_adopt += n_adopt
        tot_stars += len(per_star)
        # atomic: an interrupted pass never leaves a half-written table
        final = tbl if args.in_place else outp
        tmp = (final.parent / ("_tmp_" + final.stem)).with_suffix(".parquet")
        pq.write_table(_patch_table(at, sel_idx, before, rows), tmp)
        dash.log(f"wrote {tmp} ({at.num_rows} stars)")
        os.replace(tmp, final)
        dash.log(f"{tbl.name}: {len(per_star)} star(s) refit, {n_adopt} "
                 f"adopted a region solution")
    dash.log(f"regions: {tot_stars} star(s), {tot_fits} fit(s), {tot_adopt} "
             f"adoptions in {_fmt_dur(time.time() - t0)}")


def _link_through(src, dst):
    """Carry an untouched table into the new out_root, so it is a complete,
    plottable copy of the campaign. A hardlink when the filesystem allows
    it (no second copy of the bytes), a plain copy otherwise."""
    if dst.exists():
        dst.unlink()
    try:
        os.link(src, dst)
    except OSError:
        shutil.copy2(src, dst)


def _fmt_dur(seconds):
    m, s = divmod(int(seconds), 60)
    h, m = divmod(m, 60)
    return f"{h}:{m:02d}:{s:02d}" if h else f"{m}:{s:02d}"


if __name__ == "__main__":
    main()
