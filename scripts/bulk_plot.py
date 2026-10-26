#!/usr/bin/env python3
"""bulk_plot.py -- plot any bulk_fit.py output parameter against any other.

Reads the per-pixel result parquets a campaign wrote into its out_root
(out/hpx_*.parquet) and draws an x-vs-y plot of any two columns, with
optional confidence-interval error bars, log axes, a third parameter as
colour (sequential colourbar for numbers, fixed hues for categories like
best_candidate) and pandas-query row filters.

Small samples (<= 5000 stars) are drawn as per-star markers; larger ones
switch to an mpl-scatter-density raster (density colourbar, or per-pixel
mean colour / per-category density overlays with --color), which stays
fast and readable up to hundreds of millions of stars. --scatter /
--density force either mode. In density mode --log-x/--log-y plot log10 of
the data on linear axes (the density artist cannot bin on log axes), but
the ticks are relabelled with the values themselves, so a --hrd Teff axis
still reads 4000 / 10000 / 30000 rather than 3.6 / 4.0 / 4.5 (--exp-ticks
restores the exponents).

--debug CAMPAIGN makes the plot interactive: clicking a star prints its
whole stored result row (adopted parameters with confidence bounds, the
per-candidate chi^2 ranking, refit triggers) and re-fits it with the
configuration the campaign actually adopted for it -- including the
two-component models the second stage builds (the rf_binary refit and the
cp_* composites), so a star clicked in --component 2 is refitted as the
binary it was fitted as, not as a single star.

--draw-regions FILE turns the window into a region editor: press 'r', click a
polygon around a group of stars and close it, and its outline is appended to
a region file (vertices in the data's own units, whatever the axes are doing).
Fill in each region's fit `setups` and `adopt` mode by hand, then
`bulk_fit.py <campaign> --regions FILE` refits exactly those stars with them.
Regions already in the file are outlined on matching axes.

--by-setup colours the stars by which candidate setup won their fit, either
all of them at once or only the ones named (the rest go grey) -- the map of
where in the diagram each configuration is winning. --only-setup takes the
same setup list but drops the other stars altogether, so 'cp_*' plots the
composites alone.

Column names may be given in shorthand: 'teff' resolves to p_c1_teff, 'R' to
p_c1_R, 'E_44m55' to p_E_44m55 (tried in the order: exact, p_<name>,
p_c1_<name>). `--list` shows every available column.

Beyond the free-form --where query there are quality filters for the cuts
that need more than one column: --max-err on any parameter's confidence
interval, and --min-points / --max-plx-err / --blue-anchor / --red-anchor /
--min-span on what the star's photometry and astrometry could support.

Each stage reports its elapsed time on stderr (--quiet silences it), because
opening the window over a forwarded X11 link is slow for reasons that have
nothing to do with the data: Tk needs hundreds of server round trips to map
a window, so at ssh latencies (100-500 ms) that step alone can take a
minute while the fitting results load in about two seconds. Use --save to
skip the window entirely when you only want the image.

Examples:
  python scripts/bulk_plot.py out/ --hrd --color best_candidate
  python scripts/bulk_plot.py out/ --hrd --component 2   # companion HRD
  python scripts/bulk_plot.py out/ --hrd --by-setup      # who won where
  python scripts/bulk_plot.py out/ --hrd --by-setup 'cp_*,rf_binary'
  python scripts/bulk_plot.py out/ --hrd --only-setup rf_binary  # binaries only
  python scripts/bulk_plot.py out/ --hrd --where "refit_reasons != ''"
  python scripts/bulk_plot.py out/ --hrd --debug configs/bulk_campaign.json
  python scripts/bulk_plot.py out/ -x teff -y R --draw-regions regions.json
  python scripts/bulk_plot.py out/ -x R -y M --log-x --log-y --errors
  python scripts/bulk_plot.py out/ -x teff -y HE --color best_candidate
  python scripts/bulk_plot.py out/ -x teff -y logg --color norm_chi_red \\
      --where "best_candidate == 'sdB'" --flip-y --save teff_logg.png
  python scripts/bulk_plot.py out/ --hrd --max-err teff=200 --max-plx-err 0.2
  python scripts/bulk_plot.py out/ -x teff -y z --min-points 12 --blue-anchor 4000
  python scripts/bulk_plot.py out/ --list
"""
import argparse
import glob
import math
import os
import re
import sys
import time
from pathlib import Path

import numpy as np


# ---------------------------------------------------------------------------
# progress reporting
# ---------------------------------------------------------------------------

class Progress:
    """Stage timing on stderr, so a slow load -- or a GUI window crawling
    through X11 round trips -- says what it is waiting on instead of looking
    hung. On a tty each stage rewrites one line; piped, each gets its own."""

    def __init__(self, enabled=True):
        self.on = enabled
        self.t0 = time.perf_counter()
        self.tty = sys.stderr.isatty()
        self.stage = None
        self.tstage = 0.0

    def _w(self, s):
        sys.stderr.write(s)
        sys.stderr.flush()

    @property
    def elapsed(self):
        return time.perf_counter() - self.t0

    def start(self, msg):
        """Open a stage. Closes the previous one if it is still open."""
        if not self.on:
            return
        self.finish()
        self.stage, self.tstage = msg, time.perf_counter()
        self._w(f"[{self.elapsed:5.1f}s] {msg} ...")
        if not self.tty:
            self._w("\n")

    def step(self, note):
        """Update the open stage in place (tty only -- piped output would
        otherwise get one line per file)."""
        if self.on and self.tty and self.stage:
            self._w(f"\r[{self.elapsed:5.1f}s] {self.stage} ... {note}\x1b[K")

    def finish(self, note="done"):
        if not self.on or not self.stage:
            return
        dt = time.perf_counter() - self.tstage
        if self.tty:
            self._w(f"\r[{self.elapsed:5.1f}s] {self.stage} ... {note} "
                    f"({dt:.1f}s)\x1b[K\n")
        else:
            self._w(f"[{self.elapsed:5.1f}s]   -> {note} ({dt:.1f}s)\n")
        self.stage = None

    def note(self, msg):
        """A standalone line that is not a timed stage."""
        if not self.on:
            return
        if self.stage and self.tty:
            self._w("\n")
            stage, tstage = self.stage, self.tstage
            self.stage = None
            self._w(f"[{self.elapsed:5.1f}s] {msg}\n")
            self.stage, self.tstage = stage, tstage
            self._w(f"[{self.elapsed:5.1f}s] {self.stage} ...")
        else:
            self._w(f"[{self.elapsed:5.1f}s] {msg}\n")


# ---------------------------------------------------------------------------
# result loading
# ---------------------------------------------------------------------------

def result_files(paths):
    """Expand dirs / globs / plain paths to the list of result files."""
    files = []
    for p in paths:
        p = Path(p)
        if p.is_dir():
            hits = (sorted(p.glob("hpx_*.parquet"))
                    + sorted(p.glob("part_*.parquet"))
                    or sorted(p.glob("hpx_*.csv"))
                    + sorted(p.glob("part_*.csv")))
            if not hits:
                sys.exit(
                    f"bulk_plot: no hpx_*/part_*.parquet/csv in {p}")
            files += hits
        elif p.exists():
            files.append(p)
        else:
            hits = sorted(glob.glob(str(p)))
            if not hits:
                sys.exit(f"bulk_plot: no such file or dir: {p}")
            files += [Path(h) for h in hits]
    return files


def load_results(paths, prog=None, jobs=8):
    """All result rows from parquet/CSV files, dirs of hpx_*.parquet, or a
    mix, as one pandas DataFrame with a `_file` provenance column.

    The files are read on a thread pool -- pyarrow drops the GIL for the
    decode, so this scales with the disk -- but concatenated in path order,
    so the row order does not depend on which read finished first."""
    import pandas as pd
    from concurrent.futures import ThreadPoolExecutor, as_completed

    files = result_files(paths)
    prog = prog or Progress(False)
    prog.start(f"reading {len(files)} result file(s)")

    def one(i, f):
        df = (pd.read_csv(f) if f.suffix == ".csv" else pd.read_parquet(f))
        df["_file"] = f.name
        return i, df

    frames = [None] * len(files)
    with ThreadPoolExecutor(max_workers=max(1, min(jobs, len(files)))) as ex:
        futs = [ex.submit(one, i, f) for i, f in enumerate(files)]
        for k, fut in enumerate(as_completed(futs), 1):
            i, df = fut.result()
            frames[i] = df
            prog.step(f"{k}/{len(files)}")
    prog.finish(f"{len(files)} file(s)")

    prog.start("concatenating")
    df = pd.concat(frames, ignore_index=True)
    prog.finish(f"{len(df):,} stars x {len(df.columns)} columns")
    return df


def resolve_column(df, name, comp=None):
    """Map a (shorthand) name to a DataFrame column. Default: exact,
    p_<name>, p_c1_<name>; with --component N the per-component column
    p_c<N>_<name> is preferred (so 'teff' means component N's Teff)."""
    if comp:
        order = (f"p_c{comp}_{name}", name, f"p_{name}")
    else:
        order = (name, f"p_{name}", "p_c1_" + name)
    for cand in order:
        if cand in df.columns:
            return cand
    sys.exit(f"bulk_plot: no column for '{name}' (tried "
             f"{', '.join(order)}); see --list")


# axis labels for the common fit parameters (fallback: the column name)
_LABELS = {
    "p_c1_teff": r"$T_\mathrm{eff}$ [K]",
    "p_bb_teff": r"$T_\mathrm{eff,bb}$ [K]",
    "p_bb2_teff": r"$T_\mathrm{eff,bb2}$ [K]",
    "p_c1_logg": r"$\log g$ [cgs]",
    "p_c1_HE": r"$\log n(\mathrm{He})/n(\mathrm{H})$",
    "p_c1_z": r"$z$ [dex]",
    "p_c1_xi": r"$\xi$ [km/s]",
    "p_c1_vsini": r"$v \sin i$ [km/s]",
    "p_c1_R": r"$R$ [$R_\odot$]",
    "p_c1_M": r"$M$ [$M_\odot$]",
    "p_c1_L": r"$L$ [$L_\odot$]",
    "p_logtheta": r"$\log \Theta$",
    "p_E_44m55": r"$E(44-55)$ [mag]",
    "p_R_55": r"$R(55)$",
    "norm_chi_red": "excess noise (norm_chi_red) [mag]",
    "chisqr_reduced": r"$\chi^2_\mathrm{red}$",
    "n_good_bands": "good bands",
    "nmag_good": "fitted magnitudes",
    "ruwe": "RUWE",
    "lam_min": r"$\lambda_\mathrm{min}$ [$\mathrm{\AA}$]",
    "lam_max": r"$\lambda_\mathrm{max}$ [$\mathrm{\AA}$]",
    "plx_rel_err": r"$\sigma_\varpi/\varpi$",
    "E4455_3d": r"$E(44-55)_\mathrm{3D}$ [mag]",
    "R55_table": r"$R(55)_\mathrm{table}$",
    "_setup": "winning setup",
    "best_candidate": "winning setup",
}


def axis_label(col):
    if col in _LABELS:
        return _LABELS[col]
    import re
    m = re.match(r"p_c(\d+)_(.+)", col)
    if m and m.group(1) != "1":
        base = _LABELS.get(f"p_c1_{m.group(2)}")
        if base:
            return f"{base} (comp {m.group(1)})"
    return col


# ---------------------------------------------------------------------------
# quality filters
# ---------------------------------------------------------------------------

def _err_halfwidth(df, col):
    """Half the <col>_lo/_hi confidence interval, or None when the column has
    no stored bounds. NaN half-widths (unconstrained parameter) come back as
    inf, so a --max-err cut removes them: an error bar that could not be
    determined is not evidence of a small one."""
    lo, hi = f"{col}_lo", f"{col}_hi"
    if lo not in df.columns or hi not in df.columns:
        return None
    w = 0.5 * (df[hi].to_numpy(float) - df[lo].to_numpy(float))
    w = np.where(np.isfinite(w), w, np.inf)
    return np.clip(w, 0.0, None)


def apply_quality_filters(df, a, comp=None, log=print):
    """Drop stars failing the --max-err / coverage / parallax / point-count
    cuts. Each cut reports how many stars it removed, because a filter that
    silently empties the sample looks exactly like a campaign that never
    fitted anything."""
    keep = np.ones(len(df), bool)

    def cut(mask, what):
        nonlocal keep
        n0 = int(keep.sum())
        keep &= np.asarray(mask, bool)
        n = n0 - int(keep.sum())
        if n:
            log(f"bulk_plot: {what} removed {n} star(s)")

    def column(name, what):
        """Numeric column as an array, or None (with a warning) when the
        tables predate it."""
        if name not in df.columns:
            log(f"bulk_plot: no '{name}' column in these tables -- {what} "
                f"skipped (refit or re-run the campaign to get it)")
            return None
        return df[name].to_numpy(float)

    for spec in a.max_err or []:
        col, _, lim = spec.partition("=")
        if not lim:
            sys.exit(f"bulk_plot: --max-err needs COLUMN=VALUE (got "
                     f"'{spec}')")
        try:
            lim = float(lim)
        except ValueError:
            sys.exit(f"bulk_plot: --max-err limit is not a number: '{lim}'")
        resolved = resolve_column(df, col.strip(), comp)
        w = _err_halfwidth(df, resolved)
        if w is None:
            sys.exit(f"bulk_plot: '{resolved}' has no _lo/_hi bounds to "
                     f"filter on; see --list")
        if a.rel_err:
            v = np.abs(df[resolved].to_numpy(float))
            with np.errstate(divide="ignore", invalid="ignore"):
                w = np.where(v > 0, w / v, np.inf)
        cut(w <= lim, f"--max-err {resolved}<={lim:g}"
                      f"{' (relative)' if a.rel_err else ''}")

    if a.min_points is not None:
        n = column("nmag_good", "--min-points")
        if n is None:
            n = column("n_good_bands", "--min-points")
        if n is not None:
            cut(n >= a.min_points, f"--min-points {a.min_points}")
    if a.max_plx_err is not None:
        v = column("plx_rel_err", "--max-plx-err")
        if v is not None:
            cut(np.isfinite(v) & (v <= a.max_plx_err),
                f"--max-plx-err {a.max_plx_err:g}")
    if a.blue_anchor is not None:
        v = column("lam_min", "--blue-anchor")
        if v is not None:
            cut(np.isfinite(v) & (v <= a.blue_anchor),
                f"--blue-anchor {a.blue_anchor:g} A")
    if a.red_anchor is not None:
        v = column("lam_max", "--red-anchor")
        if v is not None:
            cut(np.isfinite(v) & (v >= a.red_anchor),
                f"--red-anchor {a.red_anchor:g} A")
    if a.min_span is not None:
        lo = column("lam_min", "--min-span")
        hi = column("lam_max", "--min-span")
        if lo is not None and hi is not None:
            with np.errstate(divide="ignore", invalid="ignore"):
                span = np.log10(np.where((lo > 0) & (hi > 0), hi / lo,
                                         np.nan))
            cut(np.isfinite(span) & (span >= a.min_span),
                f"--min-span {a.min_span:g} dex")

    return df[keep]


def error_arrays(df, col, values):
    """Asymmetric (lower, upper) error-bar arrays from the <col>_lo/_hi
    confidence bounds, or None if the bounds are missing."""
    lo, hi = f"{col}_lo", f"{col}_hi"
    if lo not in df.columns or hi not in df.columns:
        return None
    el = np.clip(values - df[lo].to_numpy(float), 0, None)
    eu = np.clip(df[hi].to_numpy(float) - values, 0, None)
    el = np.where(np.isfinite(el), el, 0.0)
    eu = np.where(np.isfinite(eu), eu, 0.0)
    return el, eu


# fixed categorical hue order (validated palette; never cycled)
_CAT_COLORS = ["#2a78d6", "#1baf7a", "#eda100", "#008300",
               "#4a3aa7", "#e34948", "#e87ba4", "#eb6834"]

# sequential blue ramp (same palette) for the plain density raster
_SEQ_RAMP = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5",
             "#256abf", "#184f95", "#0d366b"]


# stars outside a --by-setup selection: present, but visibly not the point
_OTHER_CAT = "other"
_OTHER_COLOR = "#c2c7ce"


def auto_alpha(n):
    """Marker opacity for a scatter of n points: opaque when they are few,
    transparent enough to show structure when they crowd."""
    return 0.9 if n <= 200 else 0.5 if n <= 5000 else 0.2


def category_style(df, ccol, order=None):
    """[(value, colour, legend label)] for a categorical hue column, in draw
    order. `order` pins the sequence (--by-setup ranks the setups by star
    count); the 'other' bucket is always drawn first, in grey, so the
    highlighted stars sit on top of it. Labels carry the star count."""
    counts = df[ccol].value_counts()
    if order is not None:
        cats = [c for c in order if counts.get(c, 0)]
    else:
        cats = sorted(counts.index, key=str)
    cats = ([c for c in cats if c == _OTHER_CAT]
            + [c for c in cats if c != _OTHER_CAT])
    hues = [c for c in cats if c != _OTHER_CAT]
    if len(hues) > len(_CAT_COLORS):
        sys.exit(f"bulk_plot: {ccol} has {len(hues)} categories (at most "
                 f"{len(_CAT_COLORS)} fit the palette); use a numeric "
                 f"column, name the ones you want, or filter with --where")
    out, nxt = [], iter(_CAT_COLORS)
    for cat in cats:
        color = _OTHER_COLOR if cat == _OTHER_CAT else next(nxt)
        out.append((cat, color, f"{cat} ({counts[cat]:,})"))
    return out


def winning_setup(df, opt):
    """The best_candidate column as plain strings ('' where the star has no
    winner), for the --by-setup / --only-setup options."""
    if "best_candidate" not in df.columns:
        sys.exit(f"bulk_plot: {opt} needs the best_candidate column (the "
                 f"result tables of this campaign do not have it)")
    return df["best_candidate"].fillna("").astype(str)


def setup_mask(best, spec, opt):
    """Boolean mask of the stars whose winning setup matches `spec`, a
    comma/space separated list of names in which a trailing '*' is a prefix
    match ('cp_*' = every composite companion)."""
    keep = np.zeros(len(best), bool)
    for w in (w for w in re.split(r"[,\s]+", spec or "") if w):
        keep |= (best.str.startswith(w[:-1]) if w.endswith("*")
                 else best == w).to_numpy()
    if not keep.any():
        sys.exit(f"bulk_plot: {opt} '{spec}' matches none of the setups "
                 f"present: {', '.join(sorted(set(best) - {''}))}")
    return keep


def only_setup(df, spec):
    """--only-setup: drop every star a different setup won."""
    best = winning_setup(df, "--only-setup")
    keep = setup_mask(best, spec, "--only-setup")
    print(f"bulk_plot: --only-setup '{spec}': {int(keep.sum()):,}/"
          f"{len(df):,} stars won by "
          f"{', '.join(sorted(set(best[keep])))}", file=sys.stderr)
    return df[keep]


def setup_column(df, spec):
    """Add the --by-setup hue column: which candidate configuration won the
    star, from best_candidate. `spec` is a list of setups to highlight (see
    setup_mask) -- everything else falls into 'other'; empty spec = every
    setup gets its own hue, most common first. Returns the ordered category
    list."""
    best = winning_setup(df, "--by-setup")
    if spec:
        keep = setup_mask(best, spec, "--by-setup")
        df["_setup"] = np.where(keep, best, _OTHER_CAT)
        order = [c for c in best[keep].value_counts().index] + [_OTHER_CAT]
    else:
        order = list(best.value_counts().index)
        if len(order) > len(_CAT_COLORS):
            # more setups than hues: keep the common ones, pool the tail
            # rather than refusing to plot
            head, tail = order[:len(_CAT_COLORS)], order[len(_CAT_COLORS):]
            print(f"bulk_plot: {len(tail)} rare setup(s) pooled as "
                  f"'{_OTHER_CAT}': {', '.join(map(str, tail))}",
                  file=sys.stderr)
            best = best.where(best.isin(head), _OTHER_CAT)
            order = head + [_OTHER_CAT]
        df["_setup"] = best
    return order


def density_vmax(array):
    """Upper clim for a density raster, floored above the LogNorm's vmin=1.

    mpl_scatter_density recomputes the clim from the *visible* raster on
    every draw (GenericDensityArtist.set_data). Zoom into a region a
    category has no stars in and that raster is all zeros, so the default
    np.nanmax hands set_clim a vmax of 0 -- below the vmin=1 the log norm
    needs, which makes matplotlib raise inside the draw. The aborted draw is
    what leaves the window looking frozen when you try to zoom."""
    top = float(np.nanmax(array)) if array.size else 0.0
    return max(top, 2.0) if math.isfinite(top) else 2.0


def density_artist(ax, *args, **kwargs):
    """ax.scatter_density(), made safe for the layout pass.

    A ScatterDensityArtist is an AxesImage whose `_extent` stays None until
    its first draw, and AxesImage.get_window_extent unpacks `_extent`
    directly -- so laying it out before it has drawn raises "cannot unpack
    non-iterable NoneType". It is normally excluded from the tight bbox by
    its clip path, but constrained_layout measures while it is still solving
    the axes position, and the clip-path bounds can then disagree with
    ax.bbox for exactly one pass. That depends on the figure size and dpi,
    which is why it shows up as a broken draw in an interactive window
    (every redraw over X11) and never when the same plot is written with
    --save.

    Two belts: the raster always covers exactly the axes and so can never
    widen the tight bbox -- set_in_layout(False) keeps it out of the pass
    outright -- and get_extent() fills `_extent` in from the current limits
    right away, for anything else that asks before the first draw."""
    art = ax.scatter_density(*args, **kwargs)
    art.set_in_layout(False)
    try:
        art.get_extent()
    except Exception:      # never let a cosmetic guard break the plot
        pass
    return art


def density_cmap(colors, base_alpha=1.0):
    """Colormap for a scatter_density raster: `colors` light->dark (or a
    single hue faded in from base_alpha), empty pixels transparent."""
    from matplotlib.colors import LinearSegmentedColormap, to_rgba
    if isinstance(colors, str):
        colors = [to_rgba(colors, base_alpha), to_rgba(colors, 1.0)]
    cm = LinearSegmentedColormap.from_list("bulk_density", colors)
    cm.set_bad((0, 0, 0, 0))   # log(0) pixels: show the surface
    return cm


# ---------------------------------------------------------------------------
# readable ticks on logarithmic axes
# ---------------------------------------------------------------------------

def _plain(v):
    """A number as a person would write it: 10000, 5500, 0.05 -- never
    1e+04. Outside 1e-4..1e6, where the digit string stops being readable
    (a luminosity axis reaching 1e12), fall back to 10^n mathtext -- still
    the value, just not spelled out."""
    if v == 0:
        return "0"
    a = abs(v)
    if a >= 1e6 or a < 1e-4:
        e = math.log10(a)
        if abs(e - round(e)) < 1e-9:
            return (r"$-10^{%d}$" if v < 0 else r"$10^{%d}$") % round(e)
        m, _, ex = f"{v:.3g}".partition("e")
        return r"$%s \times 10^{%d}$" % (m, int(ex)) if ex else f"{v:.3g}"
    if a >= 1:
        return f"{v:.0f}" if abs(v - round(v)) < 1e-6 * a else f"{v:.4g}"
    return f"{v:.4g}"


# tick mantissas per decade, finest to coarsest; the finest set that keeps
# the tick count reasonable over the plotted range wins
_MANTISSAS = [(1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 8), (1, 1.5, 2, 3, 5, 7),
              (1, 2, 3, 5), (1, 2, 5), (1, 3), (1,)]


def _linear_ticks(lo, hi, target=6):
    """1-2-5 ticks on a linear step within [lo, hi] -- for views too narrow
    for the per-decade positions to yield more than one or two values (an
    HRD zoomed onto the main sequence spans well under a decade in Teff)."""
    if not (math.isfinite(lo) and math.isfinite(hi)) or hi <= lo:
        return []
    raw = (hi - lo) / target
    mag = 10.0 ** math.floor(math.log10(raw))
    step = next((m * mag for m in (1, 2, 2.5, 5) if m * mag >= raw), 10 * mag)
    t, ticks = math.ceil(lo / step) * step, []
    while t <= hi * (1 + 1e-12):
        ticks.append(t)
        t += step
    return ticks


def _decade_ticks(lo, hi, target=7):
    """Tick values in [lo, hi] (linear units, lo > 0) at 1-2-5-style
    positions: the finest mantissa set that yields at most ~`target` ticks,
    falling back to a linear step when the view is narrower than the
    per-decade positions can resolve, and to thinned decades when it spans
    so many that even one tick per decade overshoots."""
    if not (math.isfinite(lo) and math.isfinite(hi)) or lo <= 0 or hi <= lo:
        return []
    d0, d1 = int(math.floor(math.log10(lo))), int(math.ceil(math.log10(hi)))
    best = []
    for mants in _MANTISSAS:
        ticks = [m * 10.0 ** d for d in range(d0, d1 + 1) for m in mants]
        ticks = [t for t in ticks if lo <= t <= hi]
        if len(ticks) > target:
            continue
        if len(ticks) >= 3:
            return ticks
        best = ticks or best
    if best:          # only 1-2 decade positions in view: a zoomed-in axis
        return _linear_ticks(lo, hi)
    dec = [10.0 ** d for d in range(d0, d1 + 1) if lo <= 10.0 ** d <= hi]
    return dec[::max(1, len(dec) // target)] or _linear_ticks(lo, hi)


def _plain_log_ticker(dlog):
    """(locator, formatter) labelling a log axis with the values themselves
    -- 5000, 10000 -- instead of 10^3.7 or 1e+04.

    `dlog` marks the density-mode axes, where the DATA is log10 and the axis
    is linear: the tick positions are then logs while the labels stay the
    linear values, which is the case that was unreadable before. Both
    recompute from the current view interval on every draw, so panning and
    zooming (the --debug window) keep sensible ticks."""
    from matplotlib.ticker import Locator, FuncFormatter

    class _Loc(Locator):
        def __call__(self):
            return self.tick_values(*self.axis.get_view_interval())

        def tick_values(self, vmin, vmax):
            lo, hi = sorted((vmin, vmax))
            if dlog:
                lo, hi = 10.0 ** lo, 10.0 ** hi
            return np.asarray([math.log10(t) if dlog else t
                               for t in _decade_ticks(lo, hi)], float)

    def fmt(v, _pos):
        # the locator's positions come back through float arithmetic, so
        # 10**log10(5500) is 5499.9999...; round before rendering
        return _plain(float(f"{(10.0 ** v if dlog else v):.10g}"))

    return _Loc(), FuncFormatter(fmt)


def plain_log_axis(ax, which, dlog):
    """Apply the plain-number ticker to the x or y axis."""
    from matplotlib.ticker import NullLocator
    a = ax.xaxis if which == "x" else ax.yaxis
    loc, fmt = _plain_log_ticker(dlog)
    a.set_major_locator(loc)
    a.set_major_formatter(fmt)
    a.set_minor_locator(NullLocator())   # unlabelled log minors add clutter


# ---------------------------------------------------------------------------
# --debug: click a star -> re-fit it with the configuration the campaign
#          actually adopted for it, with full output products
# ---------------------------------------------------------------------------

def _num(v):
    try:
        f = float(v)
    except (TypeError, ValueError):
        return float("nan")
    return f


def _fin(v):
    return math.isfinite(_num(v))


def _fmt_num(v):
    """Compact fixed-point rendering of a fit parameter."""
    f = _num(v)
    if not math.isfinite(f):
        return "nan"
    a = abs(f)
    if a >= 1e5 or (a and a < 1e-3):
        return f"{f:.4g}"
    if a >= 100:
        return f"{f:.2f}"
    return f"{f:.4g}"


def print_stored_row(row, campaign):
    """The clicked star's row from the result table: identity, coverage and
    quality columns, the per-candidate chi^2 ranking the campaign chose
    from, and every adopted p_* parameter with its confidence bounds. This
    is the stored answer -- the fresh re-fit below has to reproduce it."""
    cand_names = [c["name"] for c in campaign["candidates"]]
    best = str(row.get("best_candidate") or "")
    print("--- stored result row " + "-" * 47)
    ident = []
    for k in ("u_obj_id", "source_id"):
        if row.get(k) is not None and _fin(row.get(k)):
            ident.append(f"{k}={int(_num(row[k]))}")
    if _fin(row.get("ra")) and _fin(row.get("dec")):
        ident.append(f"ra={_num(row['ra']):.6f} dec={_num(row['dec']):.6f}")
    print("  " + "  ".join(ident))
    qual = []
    for k, fmt in (("ruwe", "{:.3f}"), ("n_good_bands", "{:.0f}"),
                   ("nmag_good", "{:.0f}"), ("plx_rel_err", "{:.3f}"),
                   ("lam_min", "{:.0f}"), ("lam_max", "{:.0f}"),
                   ("E4455_3d", "{:.3f}"), ("R55_table", "{:.3f}")):
        if k in row and _fin(row.get(k)):
            qual.append(f"{k}={fmt.format(_num(row[k]))}")
    if "ms_accepted" in row:
        qual.append(f"ms_accepted={bool(row['ms_accepted'])}")
    if qual:
        print("  " + "  ".join(qual))
    print(f"  best_candidate='{best}'  "
          f"refit_reasons='{row.get('refit_reasons') or ''}'  "
          f"norm_chi_red={_fmt_num(row.get('norm_chi_red'))}  "
          f"chisqr_reduced={_fmt_num(row.get('chisqr_reduced'))}")

    # the candidate ranking: campaign candidates first, then whatever refit
    # candidates this star ran (only flagged stars have those columns filled)
    ranked = []
    for key in row.index if hasattr(row, "index") else row:
        if key.startswith("cand_") and key.endswith("_norm_chi_red"):
            ranked.append(key[len("cand_"):-len("_norm_chi_red")])
    ranked.sort(key=lambda nm: (nm not in cand_names, nm))
    shown = [nm for nm in ranked if _fin(row.get(f"cand_{nm}_norm_chi_red"))]
    if shown:
        print("  candidate            norm_chi_red  chisqr_reduced")
        for nm in shown:
            mark = " <- adopted" if nm == best else ""
            print(f"    {nm:<18s} "
                  f"{_fmt_num(row.get(f'cand_{nm}_norm_chi_red')):>12s}  "
                  f"{_fmt_num(row.get(f'cand_{nm}_chisqr_reduced')):>14s}"
                  f"{mark}")
        missing = [nm for nm in ranked if nm not in shown and nm in cand_names]
        if missing:
            print(f"    (no result: {', '.join(missing)})")

    # the adopted solution's parameters, with bounds
    keys = list(row.index if hasattr(row, "index") else row)
    pars = [k for k in keys
            if k.startswith("p_") and not k.endswith(("_lo", "_hi"))]
    rows = [(k[2:], row.get(k), row.get(f"{k}_lo"), row.get(f"{k}_hi"))
            for k in pars if _fin(row.get(k))]
    if rows:
        print("  adopted parameters (value [lower, upper]):")
        for name, v, lo, hi in rows:
            bnd = (f"  [{_fmt_num(lo)}, {_fmt_num(hi)}]"
                   if _fin(lo) or _fin(hi) else "")
            print(f"    {name:<16s} {_fmt_num(v):>12s}{bnd}")
    n_per_cand = sum(1 for k in keys
                     if k.startswith("cand_") and "_p_" in k
                     and not k.endswith(("_lo", "_hi")))
    if n_per_cand:
        print(f"  ({n_per_cand} per-candidate parameter columns stored but "
              f"not listed; --list shows every column)")
    print("-" * 69)


def _base_candidate_name(campaign, row):
    """The campaign candidate the star's refit stage built on: the MS-first
    candidate when the star was MS-accepted, otherwise the best-ranked
    campaign candidate -- exactly bulk_fit._adopted's choice, replayed from
    the stored per-candidate chi^2 columns."""
    import bulk_fit
    ms = campaign.get("ms_first")
    have = {n: {"norm_chi_red": _num(row.get(f"cand_{n}_norm_chi_red")),
                "chisqr_reduced": _num(row.get(f"cand_{n}_chisqr_reduced"))}
            for n in (c["name"] for c in campaign["candidates"])}
    have = {k: v for k, v in have.items()
            if math.isfinite(v["norm_chi_red"])}
    if not have:
        return None
    if ms and row.get("ms_accepted") and ms["candidate"] in have:
        return ms["candidate"]
    return min(have, key=lambda k: bulk_fit.quality_key(have[k]))


def _resolved_candidate(campaign, cand, meta):
    """Per-star candidate as the campaign's fit stage would build it: the MS
    candidate gets its GSP-Phot initial values, everything else just has its
    'auto' freeze flags resolved by the coverage rules."""
    import bulk_fit
    ms = campaign.get("ms_first")
    if ms and cand["name"] == ms["candidate"]:
        return bulk_fit.ms_candidate_for_star(campaign, cand, meta)
    return bulk_fit.resolve_auto_freeze(campaign, cand, meta)


def _planning_base(campaign, name, meta):
    """The base candidate as the refit/composite planner saw it. The fit
    stage runs the MS candidate with GSP-Phot initial values, but
    bulk_fit._refit_batch plans from the plain coverage-resolved config --
    and rf_loose/rf_redder copy that `par` block, so planning from the
    seeded one would rebuild them with initial values the run never used."""
    import bulk_fit
    return bulk_fit.resolve_auto_freeze(
        campaign, {c["name"]: c for c in campaign["candidates"]}[name], meta)


def _run_fit(campaign, cand, stardir, meta, full=False, quiet=False):
    """Write the candidate's config and run sedfit on it. `full` adds the
    single-star output products (TeX, SED_results.fits, model spectrum).
    Returns (outdir, parsed result or None)."""
    import subprocess
    import bulk_fit
    cand = dict(cand)
    if full:
        # the SED plot is rendered below with THIS interpreter (sedfit's own
        # `plot` toggle shells out to a bare python3)
        cand["fit"] = {**cand.get("fit", {}),
                       "write_tex": 1, "write_fits": 1, "write_model": 1}
    cfg = bulk_fit.write_config(campaign, cand, stardir, meta)
    sys.stdout.flush()   # sedfit writes to the same fd; keep the order sane
    r = subprocess.run([campaign["sedfit"], str(cfg)],
                       **({"stdout": subprocess.DEVNULL,
                           "stderr": subprocess.DEVNULL} if quiet else {}))
    outdir = stardir / f"cand_{cand['name']}"
    res = bulk_fit.parse_result(outdir)
    if r.returncode != 0 or res is None:
        print(f"debug: sedfit failed for '{cand['name']}' "
              f"(exit {r.returncode}); config: {cfg}")
        return outdir, None
    return outdir, res


def _is_derived(name):
    """A winner built by the second stage rather than named in the campaign:
    the refit candidates (rf_*) and the composite ones (cp_<companion>).
    Both are derived from the base fit's result, so both have to be replayed
    -- a cp_ winner treated as unknown would silently fall back to a
    single-star candidate."""
    import bulk_fit
    return name.startswith(("rf_", bulk_fit.CP_PREFIX))


def debug_candidate(campaign, row, stardir, meta):
    """Rebuild the exact candidate the campaign adopted for this star.

    For a campaign candidate that is just the per-star resolution of its
    config. For a second-stage winner (rf_binary's two-component model,
    rf_redder, rf_loose, rf_coolz, rf_oblogg, and the cp_* composite models)
    the candidate is *derived* from the base fit's result, so the base
    candidate is refitted first (quietly, with the campaign's own output
    settings) and the refit/composite stage is replayed on that result --
    which also reproduces the trigger diagnostics.

    Returns (candidate dict, base result or None)."""
    import bulk_fit
    byname = {c["name"]: c for c in campaign["candidates"]}
    want = str(row.get("best_candidate") or "")

    if want in byname:
        return _resolved_candidate(campaign, byname[want], meta), None
    if not _is_derived(want):
        fallback = campaign["candidates"][0]
        print(f"debug: stored best_candidate '{want}' is not in the "
              f"campaign; falling back to '{fallback['name']}'")
        return _resolved_candidate(campaign, fallback, meta), None

    # refit winner: replay the base fit, then the refit planner
    base_name = _base_candidate_name(campaign, row)
    if base_name is None:
        print(f"debug: cannot tell which candidate '{want}' was built on "
              f"(no per-candidate chi^2 in the table); fitting "
              f"'{campaign['candidates'][0]['name']}' instead")
        return _resolved_candidate(campaign,
                                   campaign["candidates"][0], meta), None
    base = _resolved_candidate(campaign, byname[base_name], meta)
    print(f"debug: '{want}' is a second-stage candidate -- refitting its "
          f"base '{base_name}' first to rebuild it")
    _, base_res = _run_fit(campaign, base, stardir, meta, quiet=True)
    if base_res is None:
        print("debug: the base fit produced no result; fitting the base "
              "candidate with full outputs instead")
        return base, None

    reasons, cands = bulk_fit.plan_refits(
        campaign, _planning_base(campaign, base_name, meta),
        {**meta, **base_res})
    print(f"debug: refit triggers now firing: "
          f"{','.join(reasons) or '(none)'}  "
          f"(stored: '{row.get('refit_reasons') or ''}')")
    print(f"debug: candidates planned: "
          f"{', '.join(c['name'] for c in cands) or '(none)'}")
    for c in cands:
        if c["name"] == want:
            return c, base_res
    print(f"debug: the stored winner '{want}' is not among the candidates "
          f"the current campaign JSON plans for this star (the campaign's "
          f"refit/composite settings or grids changed since the run); "
          f"fitting the base candidate '{base_name}' instead")
    return base, base_res


def _describe_candidate(campaign, cand):
    """What this fit actually is: how many components, on which grids, and
    which parameters are free vs. frozen (with their frozen values). For a
    two-component refit this is where 'components: 2' shows up."""
    grids = cand.get("griddirectories") or []
    par = cand.get("par") or {"name": [], "value": [], "freeze": []}
    free, frozen = [], []
    for n, v, f in zip(par["name"], par["value"], par["freeze"]):
        (frozen if f else free).append(f"{n}={_num(v):g}")
    print(f"  components: {len(grids)}  grid(s): "
          f"{', '.join(Path(str(g).rstrip('/')).name for g in grids) or '-'}")
    print(f"  free:   {', '.join(free) or '(none, or grid defaults)'}")
    print(f"  frozen: {', '.join(frozen) or '(none)'}")


def debug_refit(campaign, row):
    """Re-fit one plotted star with the configuration the campaign adopted
    for it -- including two-component refit models -- and full output
    products (photometry_results.tex, SED_results.fits, SED plot).

    The star is re-prepared from the SED table (the bulk workdir may be
    cleaned or stale) into <work_root>/debug/<u_obj_id>/. Returns the SED
    plot as a live matplotlib figure (also written to photometry_SED.png),
    or None."""
    os.environ.setdefault("_SEDPP_REEXEC", "1")  # no bulk_fit self re-exec
    import bulk_fit
    import sed_local

    uid = int(row["u_obj_id"])
    print(f"\n=== u_obj_id {uid} "
          f"(adopted candidate '{row.get('best_candidate') or '?'}') ===")
    print_stored_row(row, campaign)

    srow = sed_local.row_by_id(campaign["sed_dir"], uid)
    if srow is None:
        print(f"debug: u_obj_id {uid} not found in {campaign['sed_dir']}")
        return None
    if campaign["gaia_store"]:
        sed_local.attach_gaia([srow], campaign["gaia_store"],
                              srow["_pixel"])
    if campaign["reddening"] == "table":
        sed_local.attach_reddening_table([srow],
                                         campaign["reddening_tables"],
                                         srow.get("_pixel"))
    stardir = Path(campaign["work_root"]) / "debug" / str(uid)
    # refdata: without it prepare_star reports no wavelength coverage, and
    # the coverage rules would freeze parameters the campaign left free
    meta = sed_local.prepare_star(
        srow, stardir, campaign["distance"], campaign["reddening"],
        campaign["keep_blends"], campaign["min_points"],
        refdata=campaign["refdata"])
    if meta is None:
        print(f"debug: star {uid} has too few usable photometry points")
        return None

    cand, base_res = debug_candidate(campaign, row, stardir, meta)
    print(f"\n=== re-fitting with candidate '{cand['name']}' ===")
    _describe_candidate(campaign, cand)
    outdir, res = _run_fit(campaign, cand, stardir, meta, full=True)
    results = outdir / "photometry_results.txt"
    if res is None:
        return None
    print()
    print(results.read_text())

    # per-component radius/mass/luminosity: a separate file per component,
    # so a two-component fit only shows its second star here
    for st in sorted(outdir.glob("photometry_results_stellar_c*.txt")):
        print(f"--- {st.name} " + "-" * max(0, 65 - len(st.name)))
        print(st.read_text().rstrip())
    if base_res is not None:
        print(f"debug: base fit norm_chi_red="
              f"{_fmt_num(base_res.get('norm_chi_red'))} -> refit "
              f"norm_chi_red={_fmt_num(res.get('norm_chi_red'))}")
    elif campaign["refit"]["enable"]:
        # triggers, when they were not already reported above while
        # rebuilding a refit candidate
        names = [c["name"] for c in campaign["candidates"]]
        planning = (_planning_base(campaign, cand["name"], meta)
                    if cand["name"] in names else cand)
        reasons, cands = bulk_fit.plan_refits(campaign, planning,
                                              {**meta, **res})
        print(f"debug: refit triggers on this fit: "
              f"{','.join(reasons) or '(none)'}  "
              f"(stored: '{row.get('refit_reasons') or ''}')")
        if cands:
            print(f"debug: the refit stage would try: "
                  f"{', '.join(c['name'] for c in cands)}")
    else:
        print("debug: the campaign has the refit stage disabled, so this "
              "is the only fit it runs for the star")

    # built in-process (not via plot_sed.py as a subprocess) so the caller
    # gets the live figure: a window showing the png would pixelate as soon
    # as one zooms into it
    import plot_sed
    png = outdir / "photometry_SED.png"
    try:
        fig = plot_sed.build_figure(outdir / "SED_results.fits", figscale=1.7)
        fig.savefig(png, bbox_inches="tight")
    except Exception as e:
        print(f"debug: SED plot rendering failed ({type(e).__name__}: {e})")
        fig, png = None, None
    print(f"debug: outputs in {outdir}/ (photometry_results.txt/.tex, "
          f"SED_results.fits{', photometry_SED.png' if png else ''})")
    return fig


# ---------------------------------------------------------------------------
# region drawing (--draw-regions)
# ---------------------------------------------------------------------------

def _to_data(v, dlog):
    """A coordinate read off the axes, in the units the results are stored
    in. In density mode a log axis holds log10 of the data (see dlog_x /
    dlog_y where the density branch rewrites x/y), so a vertex picked there
    is an exponent and has to be undone -- otherwise the region file would
    say 3.7 where the runner expects 5000 K."""
    v = 10.0 ** v if dlog else v
    # 6 significant digits: the file is hand-edited, and a vertex read off a
    # log axis would otherwise land in it as 12000.000000000007
    return float(f"{v:.6g}")


def _to_plot(v, dlog):
    if not dlog:
        return v
    return math.log10(v) if v > 0 else float("nan")


def load_region_file(path, campaign_hint=None):
    """The region file's current contents, or a fresh skeleton. Only the
    geometry is written here; setups and adoption modes are edited by hand
    (see scripts/regions.py)."""
    import json
    p = Path(path)
    if p.exists():
        spec = json.loads(p.read_text())
        spec.setdefault("setups", {})
        spec.setdefault("regions", [])
        if campaign_hint and not spec.get("campaign"):
            spec["campaign"] = campaign_hint
        return spec
    return {"campaign": campaign_hint or "", "setups": {}, "regions": []}


def draw_stored_regions(ax, spec, df, xcol, ycol, dlog_x, dlog_y):
    """Outline the file's polygons that live in the plotted columns, so the
    current plan is visible against the data. Returns how many were drawn."""
    import regions as rg
    from matplotlib.patches import Polygon
    drawn = 0
    for r in spec.get("regions", []):
        poly = r.get("polygon")
        if not poly:
            continue
        if (rg.resolve_column(df.columns, r.get("x") or "") != xcol
                or rg.resolve_column(df.columns, r.get("y") or "") != ycol):
            continue
        pts = [(_to_plot(vx, dlog_x), _to_plot(vy, dlog_y)) for vx, vy in poly]
        if any(not math.isfinite(v) for pt in pts for v in pt):
            continue          # a non-positive vertex on a log axis
        ax.add_patch(Polygon(pts, closed=True, fill=False, ec="crimson",
                             lw=1.2, ls="--", zorder=5))
        ax.annotate(r["name"],
                    (sum(p[0] for p in pts) / len(pts),
                     sum(p[1] for p in pts) / len(pts)),
                    color="crimson", fontsize=8, ha="center", va="center",
                    zorder=6)
        drawn += 1
    return drawn


class RegionDrawer:
    """Draw polygons on the plot and append them to a region file.

    Geometry only: the region is written with a placeholder name, the plotted
    columns and an empty setup list, and the fit setups + adoption mode are
    filled in by hand afterwards (bulk_fit.py --regions then runs it).

    Drawing is armed with 'r' rather than owning the left button outright, so
    --debug's click-to-refit keeps working between polygons."""

    def __init__(self, fig, ax, df, x, y, path, xcol, ycol,
                 dlog_x, dlog_y, campaign_hint=None):
        self.fig, self.ax, self.df = fig, ax, df
        self.x, self.y = x, y
        self.path = Path(path)
        self.xcol, self.ycol = xcol, ycol
        self.dlog_x, self.dlog_y = dlog_x, dlog_y
        self.spec = load_region_file(path, campaign_hint)
        self.pts = []
        self.armed = False
        fig._rg_armed = False          # --debug checks this before picking
        self.line, = ax.plot([], [], "-o", color="crimson", lw=1.4, ms=3,
                             zorder=7)
        self.rubber, = ax.plot([], [], "--", color="crimson", lw=0.8,
                               zorder=7)
        n = draw_stored_regions(ax, self.spec, df, xcol, ycol,
                                dlog_x, dlog_y)
        # 'r' is matplotlib's second binding for "reset view"; drawing needs
        # it more than the toolbar's Home button does
        import matplotlib
        matplotlib.rcParams["keymap.home"] = [
            k for k in matplotlib.rcParams["keymap.home"] if k != "r"]
        fig.canvas.mpl_connect("key_press_event", self._on_key)
        fig.canvas.mpl_connect("button_press_event", self._on_click)
        fig.canvas.mpl_connect("motion_notify_event", self._on_move)
        print(f"regions: {self.path} ({len(self.spec['regions'])} region(s)"
              + (f", {n} drawn on these axes" if n else "") + ")")
        print("regions: press 'r' to start a polygon, then left-click "
              "vertices, 'u' undo, 'enter'/right-click to close, 'escape' "
              "to cancel")

    # -- state -------------------------------------------------------------
    def _arm(self, on):
        self.armed = on
        self.fig._rg_armed = on
        if not on:
            self.pts = []
        self._redraw()

    def _redraw(self):
        self.line.set_data([p[0] for p in self.pts], [p[1] for p in self.pts])
        if not self.pts:
            self.rubber.set_data([], [])
        self.fig.canvas.draw_idle()

    # -- events ------------------------------------------------------------
    def _on_key(self, ev):
        if ev.key == "r":
            self._arm(not self.armed)
            print("regions: drawing armed -- click the polygon's vertices"
                  if self.armed else "regions: drawing cancelled")
        elif not self.armed:
            return
        elif ev.key == "u" and self.pts:
            self.pts.pop()
            self._redraw()
        elif ev.key == "enter":
            self._close()
        elif ev.key == "escape":
            self._arm(False)
            print("regions: drawing cancelled")

    def _on_click(self, ev):
        if not self.armed or ev.inaxes is not self.ax:
            return
        if getattr(self.fig.canvas.toolbar, "mode", ""):
            return                      # a zoom/pan drag, not a vertex
        if ev.button == 1 and ev.xdata is not None:
            self.pts.append((ev.xdata, ev.ydata))
            self._redraw()
        elif ev.button == 3:
            self._close()

    def _on_move(self, ev):
        if not (self.armed and self.pts) or ev.inaxes is not self.ax \
                or ev.xdata is None:
            return
        self.rubber.set_data([self.pts[-1][0], ev.xdata, self.pts[0][0]],
                             [self.pts[-1][1], ev.ydata, self.pts[0][1]])
        self.fig.canvas.draw_idle()

    # -- writing -----------------------------------------------------------
    def _close(self):
        import json
        import regions as rg
        from matplotlib.patches import Polygon
        if len(self.pts) < 3:
            print(f"regions: a polygon needs at least 3 vertices "
                  f"({len(self.pts)} so far)")
            return
        pts = list(self.pts)
        inside = int(rg.point_in_poly(self.x, self.y, pts).sum())
        name = f"region_{len(self.spec['regions'])}"
        self.spec["regions"].append({
            "name": name,
            "x": self.xcol, "y": self.ycol,
            "polygon": [[_to_data(px, self.dlog_x), _to_data(py, self.dlog_y)]
                        for px, py in pts],
            "setups": [],
            "adopt": "better"})
        tmp = self.path.with_suffix(self.path.suffix + ".tmp")
        tmp.write_text(json.dumps(self.spec, indent=1) + "\n")
        os.replace(tmp, self.path)
        self.ax.add_patch(Polygon(pts, closed=True, fill=False, ec="crimson",
                                  lw=1.2, ls="--", zorder=5))
        self.ax.annotate(name, (sum(p[0] for p in pts) / len(pts),
                                sum(p[1] for p in pts) / len(pts)),
                         color="crimson", fontsize=8, ha="center",
                         va="center", zorder=6)
        self._arm(False)
        print(f"regions: wrote '{name}' to {self.path} -- {inside} of the "
              f"{len(self.x)} plotted stars are inside; add its 'setups' "
              f"(and 'adopt') in the file, then run "
              f"bulk_fit.py <campaign> --regions {self.path}")


def install_scroll_zoom(fig, ax=None, base=1.3):
    """Wheel zoom about the cursor, on any axes of `fig`.

    The Tk toolbar only offers drag-a-rectangle, which is awkward on a dense
    HRD and easy to miss altogether on the SED popup. Works on log axes (it
    scales in log space) and on inverted ones (the limits keep their
    order). With `ax=None` whichever pane is under the cursor zooms, which
    is what the multi-pane SED popup wants."""
    def zoom(ev):
        if ev.xdata is None or ev.ydata is None:
            return
        target = ax if ax is not None else ev.inaxes
        if ev.inaxes is not target or target.get_figure() is not fig:
            return
        if ev.button == "up":
            f = 1.0 / base
        elif ev.button == "down":
            f = base
        else:
            return
        for get_lim, set_lim, scale, c in (
                (target.get_xlim, target.set_xlim, target.get_xscale(),
                 ev.xdata),
                (target.get_ylim, target.set_ylim, target.get_yscale(),
                 ev.ydata)):
            lo, hi = get_lim()
            if scale == "log":
                if min(lo, hi, c) <= 0:
                    continue
                llo, lhi, lc = (math.log10(lo), math.log10(hi),
                                math.log10(c))
                set_lim(10 ** (lc + (llo - lc) * f),
                        10 ** (lc + (lhi - lc) * f))
            else:
                set_lim(c + (lo - c) * f, c + (hi - c) * f)
        fig.canvas.draw_idle()

    fig.canvas.mpl_connect("scroll_event", zoom)


def install_debug(fig, ax, df, x, y, campaign_path):
    """Bind left-clicks on the scatter to debug_refit; the star's SED plot
    opens in a new figure window."""
    os.environ.setdefault("_SEDPP_REEXEC", "1")  # no bulk_fit self re-exec
    import bulk_fit
    campaign = bulk_fit.load_campaign(campaign_path)
    pick_r2 = 12.0 ** 2   # max click distance in screen pixels

    def onclick(ev):
        if ev.inaxes is not ax or ev.button != 1:
            return
        if getattr(fig.canvas.toolbar, "mode", ""):
            return   # zoom/pan drag, not a pick
        if getattr(fig, "_rg_armed", False):
            return   # --draw-regions owns the clicks while a polygon is open
        # cheap data-space prefilter around the click (transforming every
        # point to pixels is infeasible for 1e8 stars), then exact pixel
        # distance on the few candidates
        r = math.sqrt(pick_r2)
        inv = ax.transData.inverted()
        box = inv.transform([(ev.x - r, ev.y - r), (ev.x + r, ev.y + r)])
        (xlo, xhi), (ylo, yhi) = np.sort(box[:, 0]), np.sort(box[:, 1])
        idx = np.flatnonzero((x >= xlo) & (x <= xhi) &
                             (y >= ylo) & (y <= yhi))
        if idx.size == 0:
            return
        pts = ax.transData.transform(np.column_stack([x[idx], y[idx]]))
        d2 = (pts[:, 0] - ev.x) ** 2 + (pts[:, 1] - ev.y) ** 2
        i = int(np.argmin(d2))
        if d2[i] > pick_r2:
            return
        row = df.iloc[int(idx[i])]
        # one unfittable star must not take the session down with it: the
        # whole point of the mode is clicking around suspicious regions
        try:
            f2 = debug_refit(campaign, row)
        except Exception as e:
            import traceback
            traceback.print_exc()
            print(f"debug: re-fitting u_obj_id {int(row['u_obj_id'])} "
                  f"failed ({type(e).__name__}: {e}) -- click another star")
            return
        if f2 is not None:
            f2.canvas.manager.set_window_title(
                f"u_obj_id {int(row['u_obj_id'])} "
                f"({row.get('best_candidate') or '?'})")
            # the png is written with bbox_inches="tight"; a window is not
            # trimmed, so leave room for the labels (the colour pane carries
            # its tick labels outside the axes, on the right)
            f2.subplots_adjust(left=0.09, top=0.98, bottom=0.10,
                               right=0.84 if len(f2.axes) > 2 else 0.98)
            # plot_sed pins the wavelength ticks at fixed decades, which
            # leaves a zoomed-in window with no ticks at all; this locator
            # recomputes them from the view interval on every draw
            plain_log_axis(f2.axes[1], "x", False)
            install_scroll_zoom(f2)
            f2.show()

    fig.canvas.mpl_connect("button_press_event", onclick)
    print("debug: click a star to print its stored fit and re-fit it with "
          "the campaign's own configuration (TeX + SED plot)")


def main():
    ap = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__.split("Examples:")[1])
    ap.add_argument("results", nargs="+",
                    help="campaign out_root dir(s), hpx_*.parquet/csv "
                         "file(s), or globs")
    ap.add_argument("-x", help="x column (shorthand ok, e.g. teff, R, M)")
    ap.add_argument("-y", help="y column")
    ap.add_argument("--hrd", action="store_true",
                    help="HRD preset: L (log scale) over Teff (log scale, "
                         "decreasing rightward); -x/-y still override the "
                         "columns")
    ap.add_argument("--component", "-C", type=int, metavar="N",
                    help="plot component N's parameters: shorthands resolve "
                         "to p_c<N>_<name> first (e.g. --hrd --component 2 "
                         "= the HRD of the fitted companions; stars without "
                         "a two-component solution drop out automatically)")
    ap.add_argument("--color", "-c",
                    help="third column as colour: numeric -> viridis "
                         "colourbar, categorical (best_candidate, grid, "
                         "ms_accepted) -> fixed hues + legend")
    ap.add_argument("--by-setup", nargs="?", const="", metavar="SETUPS",
                    help="colour the stars by the candidate setup that won "
                         "the fit (best_candidate): bare, every setup gets "
                         "its own hue, most common first; with a "
                         "comma-separated list ('rf_binary,cp_*' -- a "
                         "trailing * is a prefix match) only those are "
                         "coloured and the rest go grey. Legend entries "
                         "carry the star counts. Overrides --color")
    ap.add_argument("--only-setup", metavar="SETUPS",
                    help="keep only the stars a given setup won: same "
                         "syntax as --by-setup ('cp_*' = every composite "
                         "companion, 'MS,rf_loose' = either). Reports how "
                         "many stars survived. Combine with --by-setup to "
                         "give the survivors one hue each")
    ap.add_argument("--errors", action="store_true",
                    help="error bars from the <col>_lo/_hi confidence bounds")
    ap.add_argument("--where", help="pandas query filter, e.g. "
                    "\"best_candidate == 'MS' and norm_chi_red < 0.05\"")

    q = ap.add_argument_group(
        "quality filters",
        "Cuts on the fit's own error bars and on what the star's photometry "
        "could support. Each reports how many stars it removed. The "
        "coverage/parallax cuts need the lam_min/lam_max/plx_rel_err "
        "columns, which campaigns run before those were added do not have.")
    q.add_argument("--max-err", metavar="COL=VALUE", action="append",
                   help="drop stars whose COL confidence interval is wider "
                        "than 2*VALUE (i.e. half-width > VALUE); COL takes "
                        "the same shorthand as -x/-y. Repeatable, e.g. "
                        "--max-err teff=200 --max-err logg=0.3. Stars whose "
                        "bounds are NaN are dropped too")
    q.add_argument("--rel-err", action="store_true",
                   help="interpret every --max-err limit as a fraction of "
                        "the fitted value instead of an absolute width "
                        "(--max-err teff=0.05 --rel-err = 5%% in Teff)")
    q.add_argument("--min-points", type=int, metavar="N",
                   help="keep stars with at least N magnitudes in the fit "
                        "(nmag_good, i.e. after outlier rejection; falls "
                        "back to n_good_bands)")
    q.add_argument("--max-plx-err", type=float, metavar="F",
                   help="keep stars with sigma_parallax/parallax <= F "
                        "(0.2 = 20%%); negative parallaxes never pass")
    q.add_argument("--blue-anchor", type=float, metavar="ANGSTROM",
                   help="keep stars with a fitted band at or blueward of "
                        "this wavelength (4000 = a Balmer-jump anchor, "
                        "which ~81%% of the qmost sample has)")
    q.add_argument("--red-anchor", type=float, metavar="ANGSTROM",
                   help="keep stars with a fitted band at or redward of "
                        "this wavelength (10000 = into the IR)")
    q.add_argument("--min-span", type=float, metavar="DEX",
                   help="keep stars whose fitted bands span at least this "
                        "log10(lam_max/lam_min) (1.0 = a decade)")
    ap.add_argument("--log-x", action="store_true")
    ap.add_argument("--log-y", action="store_true")
    ap.add_argument("--flip-x", action="store_true",
                    help="invert the x axis (e.g. Teff in a Kiel diagram)")
    ap.add_argument("--flip-y", action="store_true",
                    help="invert the y axis (e.g. logg in a Kiel diagram)")
    ap.add_argument("--exp-ticks", dest="plain_ticks", action="store_false",
                    help="label log axes with exponents (10^3.7 / 1e+04) "
                         "instead of the values themselves (5000, 10000); "
                         "in density mode this is the raw log10 data")
    ap.add_argument("--save", "-o", metavar="FILE",
                    help="write the figure (png/pdf/...) instead of showing "
                         "it; default when no display is available: "
                         "bulk_plot.png")
    ap.add_argument("--density", action="store_true",
                    help="force the scatter-density raster (default for "
                         "> 5000 stars)")
    ap.add_argument("--scatter", action="store_true",
                    help="force per-star markers even for large samples")
    ap.add_argument("--dpi", type=float, default=72.0,
                    help="density raster resolution in dots/inch "
                         "(default 72; higher = finer bins)")
    ap.add_argument("--size", type=float, default=14.0,
                    help="marker area in scatter mode (default 14)")
    ap.add_argument("--alpha", type=float,
                    help="marker opacity in scatter mode (default: auto "
                         "from star count)")
    ap.add_argument("--list", action="store_true",
                    help="list the available columns and exit")
    ap.add_argument("--debug", metavar="CAMPAIGN",
                    help="interactive outlier inspection: click a marker to "
                         "print that star's full stored result row and "
                         "re-fit it with the configuration the campaign "
                         "adopted for it (the two-component rf_binary and "
                         "cp_* models included), then pop up its SED plot; "
                         "TeX + FITS + "
                         "plot land in <work_root>/debug/<u_obj_id>/. Needs "
                         "the campaign JSON and an interactive window (no "
                         "--save)")
    ap.add_argument("--draw-regions", metavar="FILE",
                    help="draw polygons on the plot and append them to a "
                         "region file (created if absent): press 'r', click "
                         "the vertices, 'enter' or right-click to close. "
                         "Only the geometry is written -- add each region's "
                         "'setups' and 'adopt' mode in the file, then run "
                         "bulk_fit.py <campaign> --regions FILE to refit "
                         "those stars. Regions already in the file are "
                         "outlined on matching axes. Needs an interactive "
                         "window (no --save)")
    ap.add_argument("--jobs", "-j", type=int, default=8, metavar="N",
                    help="threads for reading result files (default: 8)")
    ap.add_argument("--quiet", "-q", action="store_true",
                    help="no progress reporting on stderr")
    a = ap.parse_args()
    prog = Progress(not a.quiet)
    if a.hrd:
        a.x = a.x or "teff"
        a.y = a.y or "L"
        a.log_x = True
        a.log_y = True
        a.flip_x = True

    df = load_results(a.results, prog, a.jobs)

    if a.list:
        print(f"{len(df)} stars from {df['_file'].nunique()} file(s); "
              f"columns (shorthand = name without p_ / p_c1_):")
        for col in df.columns:
            if col == "_file" or col.endswith(("_lo", "_hi")):
                continue
            err = " (+errors)" if f"{col}_lo" in df.columns else ""
            print(f"  {col}{err}")
        return
    if not a.x or not a.y:
        ap.error("-x and -y are required (or use --list)")

    if a.where:
        try:
            df = df.query(a.where)
        except Exception as e:
            sys.exit(f"bulk_plot: bad --where expression: {e}")
        if df.empty:
            sys.exit("bulk_plot: --where filter matches no stars")

    if a.only_setup:
        df = only_setup(df, a.only_setup)

    n_before = len(df)
    df = apply_quality_filters(df, a, a.component,
                               log=lambda m: print(m, file=sys.stderr))
    if df.empty:
        sys.exit("bulk_plot: the quality filters match no stars")
    if len(df) != n_before:
        print(f"bulk_plot: {len(df)}/{n_before} stars pass the quality "
              f"filters", file=sys.stderr)

    cat_order = None
    if a.by_setup is not None:
        df = df.copy()          # a filtered view cannot take a new column
        cat_order = setup_column(df, a.by_setup)
        a.color = "_setup"

    xcol = resolve_column(df, a.x, a.component)
    ycol = resolve_column(df, a.y, a.component)
    x = df[xcol].to_numpy(float)
    y = df[ycol].to_numpy(float)
    good = np.isfinite(x) & np.isfinite(y)
    ccol = resolve_column(df, a.color, a.component) if a.color else None
    if ccol is not None and df[ccol].dtype.kind in "fc":
        good &= np.isfinite(df[ccol].to_numpy(float))
    df, x, y = df[good], x[good], y[good]
    n = len(df)
    if n == 0:
        sys.exit(f"bulk_plot: no star has finite {xcol} and {ycol}")

    if a.density and a.scatter:
        ap.error("--density and --scatter are mutually exclusive")
    use_density = a.density or (n > 5000 and not a.scatter)
    dlog_x = dlog_y = False
    if use_density and (a.log_x or a.log_y):
        # the density artist bins linearly and cannot live on log axes,
        # so plot log10 of the data instead (tick values are exponents)
        pos = np.ones(n, bool)
        if a.log_x:
            pos &= x > 0
        if a.log_y:
            pos &= y > 0
        if not pos.all():
            print(f"bulk_plot: dropping {n - int(pos.sum())} stars with "
                  f"non-positive values on a log axis", file=sys.stderr)
            df, x, y = df[pos], x[pos], y[pos]
            n = len(df)
            if n == 0:
                sys.exit("bulk_plot: no stars left after the log-axis cut")
        if a.log_x:
            x, dlog_x, a.log_x = np.log10(x), True, False
        if a.log_y:
            y, dlog_y, a.log_y = np.log10(y), True, False

    if a.draw_regions and a.save:
        sys.exit("bulk_plot: --draw-regions is interactive; drop --save")
    if a.debug:
        if a.save:
            sys.exit("bulk_plot: --debug is interactive; drop --save")
        if not Path(a.debug).is_file():
            sys.exit(f"bulk_plot: no such campaign JSON: {a.debug}")
        if "u_obj_id" not in df.columns:
            sys.exit("bulk_plot: --debug needs u_obj_id in the results")

    if not a.save and not os.environ.get("DISPLAY"):
        a.save = "bulk_plot.png"
        prog.note("no DISPLAY -- writing bulk_plot.png")

    import matplotlib
    matplotlib.use("Agg" if a.save else "TkAgg", force=True)
    import matplotlib.pyplot as plt
    if use_density:
        import warnings
        import mpl_scatter_density  # noqa: F401 -- registers the projection
        # the artist's pre-data first draw warns about all-NaN rasters
        warnings.filterwarnings("ignore", message="All-NaN slice",
                                module="mpl_scatter_density.*")

    alpha = a.alpha if a.alpha is not None else auto_alpha(n)
    prog.start("building the figure")
    fig, ax = plt.subplots(figsize=(7.2, 5.4), constrained_layout=True,
                           subplot_kw=({"projection": "scatter_density"}
                                       if use_density else {}))

    if a.errors and use_density:
        print("bulk_plot: --errors is not drawn in density mode "
              "(use --scatter with a --where filter)", file=sys.stderr)
    elif a.errors:
        for col, vals, axis in ((xcol, x, "x"), (ycol, y, "y")):
            err = error_arrays(df, col, vals)
            if err is None:
                print(f"bulk_plot: no {col}_lo/_hi bounds -- no {axis} "
                      f"error bars", file=sys.stderr)
                continue
            ax.errorbar(x, y, **{f"{axis}err": np.vstack(err)},
                        fmt="none", ecolor="0.55", elinewidth=0.8,
                        alpha=min(1.0, alpha + 0.1), zorder=1)

    mappable = None
    if use_density:
        prog.finish()
        prog.start(f"rasterizing {n:,} stars")
        from matplotlib.colors import LogNorm
        if ccol is None:
            d = density_artist(ax, x, y, cmap=density_cmap(_SEQ_RAMP),
                               norm=LogNorm(vmin=1), vmin=1.0,
                               vmax=density_vmax, dpi=a.dpi, zorder=2)
            fig.canvas.draw()   # rasterize now so the norm has data
            fig.colorbar(d, ax=ax, label="stars per pixel", pad=0.01)
        elif df[ccol].dtype.kind in "fc" and df[ccol].nunique() > 8:
            cm = plt.get_cmap("viridis").copy()
            cm.set_bad((0, 0, 0, 0))    # empty pixels: show the surface
            mappable = density_artist(ax, x, y,
                                      c=df[ccol].to_numpy(float),
                                      cmap=cm, dpi=a.dpi, zorder=2)
            fig.canvas.draw()   # rasterize now so the norm has data
            fig.colorbar(mappable, ax=ax, pad=0.01,
                         label=f"mean {axis_label(ccol)}")
        else:                       # categorical: one density per hue
            from matplotlib.lines import Line2D
            handles = []
            for cat, color, label in category_style(df, ccol, cat_order):
                m = (df[ccol] == cat).to_numpy()
                if m.any():
                    density_artist(ax, x[m], y[m],
                                   cmap=density_cmap(color, 0.6),
                                   norm=LogNorm(vmin=1), vmin=1.0,
                                   vmax=density_vmax, dpi=a.dpi,
                                   zorder=2)
                handles.append(Line2D([], [], marker="s", ls="none",
                                      color=color, label=label))
            # every scatter_density call reset the limits to ITS category's
            # range; restore the full data range
            ax.set_xlim(np.min(x), np.max(x))
            ax.set_ylim(np.min(y), np.max(y))
            ax.legend(handles=handles, title=axis_label(ccol),
                      frameon=False, handletextpad=0.2)
    elif ccol is None:
        ax.scatter(x, y, s=a.size, c=_CAT_COLORS[0], alpha=alpha,
                   linewidths=0, zorder=2)
    elif df[ccol].dtype.kind in "fc" and df[ccol].nunique() > 8:
        mappable = ax.scatter(x, y, s=a.size, c=df[ccol].to_numpy(float),
                              cmap="viridis", alpha=alpha, linewidths=0,
                              zorder=2)
        fig.colorbar(mappable, ax=ax, label=axis_label(ccol), pad=0.01)
    else:                           # categorical / few discrete values
        for cat, color, label in category_style(df, ccol, cat_order):
            m = (df[ccol] == cat).to_numpy()
            # the 'other' bucket is context, not the subject: keep it faint
            # and underneath whatever --by-setup singled out
            grey = cat == _OTHER_CAT
            # the auto alpha comes from the whole sample; a highlighted
            # handful of stars must not inherit the bulk's transparency
            ca = (alpha if a.alpha is not None
                  else min(alpha, 0.35) if grey
                  else auto_alpha(int(m.sum())))
            ax.scatter(x[m], y[m], s=a.size, c=color, alpha=ca,
                       linewidths=0, zorder=1.5 if grey else 2, label=label)
        ax.legend(title=axis_label(ccol), frameon=False, markerscale=1.6,
                  handletextpad=0.2)

    prog.finish()
    prog.start("styling axes")
    if a.log_x:
        ax.set_xscale("log")
    if a.log_y:
        ax.set_yscale("log")
    if a.flip_x:
        ax.invert_xaxis()
    if a.flip_y:
        ax.invert_yaxis()
    # plain numbers on the log axes (Teff = 10000, not 10^4 or 1e+04). In
    # density mode the data is log10 on a linear axis, so the tick VALUES
    # would otherwise be bare exponents -- unreadable as temperatures.
    if a.plain_ticks:
        if a.log_x or dlog_x:
            plain_log_axis(ax, "x", dlog_x)
        if a.log_y or dlog_y:
            plain_log_axis(ax, "y", dlog_y)
    lx = dlog_x and not a.plain_ticks
    ly = dlog_y and not a.plain_ticks
    ax.set_xlabel((r"$\log_{10}$ " if lx else "") + axis_label(xcol))
    ax.set_ylabel((r"$\log_{10}$ " if ly else "") + axis_label(ycol))
    ax.set_title(f"{n:,} stars", fontsize=10, color="0.35", loc="right")
    ax.grid(True, color="0.9", linewidth=0.6, zorder=0)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("0.6")
    ax.tick_params(color="0.6", labelcolor="0.25")

    prog.finish()

    if a.save:
        prog.start(f"writing {a.save}")
        fig.savefig(a.save, dpi=150)
        prog.finish()
        print(f"bulk_plot: wrote {a.save} ({n} stars: {xcol} vs {ycol})")
        return

    install_scroll_zoom(fig, ax)
    if a.draw_regions:
        RegionDrawer(fig, ax, df, x, y, a.draw_regions, xcol, ycol,
                     dlog_x, dlog_y, campaign_hint=a.debug)
    if a.debug:
        install_debug(fig, ax, df, x, y, a.debug)
    # over a forwarded X11 link the window costs hundreds of round trips and
    # can take a minute to appear; say so rather than looking hung
    prog.start("opening the window (slow over forwarded X11)")
    plt.show()
    prog.finish()


if __name__ == "__main__":
    main()
