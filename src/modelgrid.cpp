#include "modelgrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>

#include "fitsio_util.hpp"
#include "gridio.hpp"

namespace sed {

std::vector<std::string> search_grid_dirs(
    const std::vector<std::string>& bpaths,
    std::vector<std::string> griddirectories, const std::string& sfile) {
  for (auto& dir : griddirectories) {
    if (dir.empty() || dir.back() != '/') dir += "/";
    for (auto bp : bpaths) {
      if (!bp.empty() && bp.back() != '/') bp += "/";
      if (grid_path_exists(bp + dir + sfile)) {
        dir = bp + dir;
        break;
      }
    }
    if (!grid_path_exists(dir + sfile))
      throw std::runtime_error("Requested grid " + dir + " does not exist!");
  }
  return griddirectories;
}

ModelGrid::ModelGrid(const std::string& location) : location_(location) {
  const std::string gridfits = localize_grid_path(location_ + "grid.fits");
  cov_.t = fits_read_double_column(gridfits + "[Grid]", "t");
  cov_.g = fits_read_double_column(gridfits + "[Grid]", "g");
  cov_.x = fits_read_double_column(gridfits + "[Grid]", "x");
  cov_.z = fits_read_double_column(gridfits + "[Grid]", "z");
  cov_.HHE = fits_read_double_column(gridfits + "[Grid]", "HHE");
  lambda_ = fits_read_double_column(
      localize_grid_path(location_ + "ATLAS12/lambda.fits") + "[1]", "l");
}

void enclosing_gridpoints(double x, const dvec& arr, dvec& out) {
  out.clear();
  const size_t len = arr.size();
  if (len > 1) {
    // wherefirst(x < arr)
    size_t i = 0;
    while (i < len && !(x < arr[i])) ++i;
    if (i == 0)
      i = 1;
    else if (i == len)
      i = len - 1;
    out.push_back(arr[i - 1]);
    out.push_back(arr[i]);
  } else {
    out.push_back(arr[0]);
  }
}

const dvec& ModelGrid::node_flux(const std::string& relpath) const {
  auto it = nodes_.find(relpath);
  if (it != nodes_.end()) return it->second;
  dvec f = fits_read_double_column(
      localize_grid_path(location_ + relpath + ".fits") + "[1]", "c");
  return nodes_.emplace(relpath, std::move(f)).first->second;
}

const dvec& ModelGrid::node_flux_sub(const std::string& relpath) const {
  auto it = nodes_sub_.find(relpath);
  if (it != nodes_sub_.end()) return it->second;
  const dvec& full = node_flux(relpath);
  dvec f(subset_.size());
  for (size_t k = 0; k < subset_.size(); ++k) f[k] = full[subset_[k]];
  return nodes_sub_.emplace(relpath, std::move(f)).first->second;
}

void ModelGrid::set_subset(const std::vector<int>& idx) const {
  // Keep the caches when the subset is unchanged (re-prepare after outlier
  // removal): the full-path cache also persisted across select_data, and the
  // fit-path results are only reproduced bit-exactly if cached spectra
  // survive the re-prepare the same way.
  if (idx == subset_) return;
  subset_ = idx;
  nodes_sub_.clear();
  interp_cache_sub_.clear();
  lru_sub_.clear();
}

// ---------------------------------------------------------------------------
// interpolation core: multilinear columns over Z/HE/X/G, PCHIP along Teff
// ---------------------------------------------------------------------------

namespace {

// One grid-axis path component ("/Z%.2f" etc). Negative zero is normalised
// to +0: a fitter stepping a free axis down to exactly 0 can arrive at -0.0,
// which compares equal to every 0 node (so the exact-node short-circuit
// fires) but prints as "/Z-0.00" -- a directory no grid has.
void fmt_dim(char* buf, size_t n, const char* fmt, double v) {
  std::snprintf(buf, n, fmt, v == 0.0 ? 0.0 : v);
}

// Fritsch-Carlson node slope: weighted harmonic mean of the adjacent cell
// secants, 0 at local extrema. Keeps the Hermite interpolant monotone within
// each cell and bounded by its node values.
double pchip_slope(double h0, double h1, double d0, double d1) {
  if (!(d0 * d1 > 0.0)) return 0.0;
  const double w0 = 2.0 * h1 + h0, w1 = h1 + 2.0 * h0;
  return (w0 + w1) / (w0 / d0 + w1 / d1);
}

// Teff levels for one interpolation: exact node (nT == 1), pchip stencil of
// the 3-4 enclosing nodes (cubic), or the 2-point linear fallback (edge
// extrapolation, <3-node grids), mirroring enclosing_gridpoints semantics.
struct TLevels {
  int n = 1;
  bool cubic = false;
  int cell = 0;
  double xs[4];
  double wl[2] = {1.0, 0.0};
};

void teff_levels(double T, const dvec& arr, TLevels& out) {
  out.cubic = false;
  out.cell = 0;
  out.wl[0] = 1.0;
  out.wl[1] = 0.0;
  int nmatch = 0;
  for (double g : arr)
    if (T == g) ++nmatch;
  if (nmatch == 1) {  // exact node match short-circuits, as before
    out.n = 1;
    out.xs[0] = T;
    return;
  }
  const int len = int(arr.size());
  if (len >= 3 && T > arr.front() && T < arr.back()) {
    // wherefirst(T < arr): T lies in [arr[i-1], arr[i])
    int i = 0;
    while (i < len && !(T < arr[i])) ++i;
    const int lo = std::max(i - 2, 0), hi = std::min(i + 1, len - 1);
    out.n = hi - lo + 1;
    out.cell = (i - 1) - lo;
    for (int k = 0; k < out.n; ++k) out.xs[k] = arr[lo + k];
    out.cubic = true;
    return;
  }
  dvec gp;
  enclosing_gridpoints(T, arr, gp);
  out.n = int(gp.size());
  for (int k = 0; k < out.n; ++k) out.xs[k] = gp[k];
  if (out.n == 2) {
    out.wl[0] = (T - gp[1]) / (gp[0] - gp[1]);
    out.wl[1] = (T - gp[0]) / (gp[1] - gp[0]);
  }
}

// Column paths + multilinear weights over the non-Teff dimensions
// (exact-node short-circuit, single-gridpoint weight 1, linear pair
// otherwise); returns the number of columns (<= 16).
int expand_columns(const char* const* fmts, const double* values,
                   const dvec* const* covs, std::string* paths, double* ws) {
  char buf[64];
  int n = 1;
  ws[0] = 1.0;
  dvec gp;
  for (int i = 0; i < 4; ++i) {
    enclosing_gridpoints(values[i], *covs[i], gp);
    int nmatch = 0;
    for (double g : gp)
      if (values[i] == g) ++nmatch;
    if (nmatch == 1 || gp.size() == 1) {
      const double v = nmatch == 1 ? values[i] : gp[0];
      fmt_dim(buf, sizeof buf, fmts[i], v);
      for (int c = 0; c < n; ++c) paths[c] += buf;
      continue;
    }
    const double x = values[i];
    const double w0 = (x - gp[1]) / (gp[0] - gp[1]);
    const double w1 = (x - gp[0]) / (gp[1] - gp[0]);
    for (int c = n - 1; c >= 0; --c) {
      fmt_dim(buf, sizeof buf, fmts[i], gp[0]);
      std::string p0 = paths[c] + buf;
      fmt_dim(buf, sizeof buf, fmts[i], gp[1]);
      paths[2 * c + 1] = paths[c] + buf;
      ws[2 * c + 1] = ws[c] * w1;
      paths[2 * c] = std::move(p0);
      ws[2 * c] = ws[c] * w0;
    }
    n *= 2;
  }
  return n;
}

// fmts/values/covs order used throughout: Z, HE, X, G (columns) then T
const char* const kDimFmts[5] = {"/Z%.2f", "/HE%.3f", "/X%.2f", "/G%.3f",
                                 "/T%.0f"};

}  // namespace

double pchip4(const double* xs, const double* ys, int n, int cell, double x) {
  double h[3], d[3];
  for (int i = 0; i + 1 < n; ++i) {
    h[i] = xs[i + 1] - xs[i];
    d[i] = (ys[i + 1] - ys[i]) / h[i];
  }
  const double m0 = (cell > 0 && std::isfinite(ys[cell - 1]))
                        ? pchip_slope(h[cell - 1], h[cell], d[cell - 1], d[cell])
                        : d[cell];
  const double m1 = (cell + 2 < n && std::isfinite(ys[cell + 2]))
                        ? pchip_slope(h[cell], h[cell + 1], d[cell], d[cell + 1])
                        : d[cell];
  const double hc = h[cell];
  const double t = (x - xs[cell]) / hc, t2 = t * t, t3 = t2 * t;
  return (2.0 * t3 - 3.0 * t2 + 1.0) * ys[cell] +
         (t3 - 2.0 * t2 + t) * hc * m0 +
         (-2.0 * t3 + 3.0 * t2) * ys[cell + 1] + (t3 - t2) * hc * m1;
}

dvec ModelGrid::interpol_flux(const double* values, bool sub) const {
  const dvec* covs[4] = {&cov_.z, &cov_.HHE, &cov_.x, &cov_.g};
  std::string paths[16];
  paths[0] = "ATLAS12";
  double ws[16];
  const int ncol = expand_columns(kDimFmts, values, covs, paths, ws);

  TLevels tl;
  teff_levels(values[4], cov_.t, tl);

  // per-level column blends (identical arithmetic full vs sub, so the subset
  // values equal the full-path values gathered onto subset_)
  const size_t m = sub ? subset_.size() : lambda_.size();
  char buf[64];
  if (is_remote_path(location_)) {
    // fetch the whole stencil in one batch rather than a file at a time
    std::vector<std::string> need;
    for (int k = 0; k < tl.n; ++k) {
      fmt_dim(buf, sizeof buf, kDimFmts[4], tl.xs[k]);
      for (int c = 0; c < ncol; ++c) {
        const std::string p = paths[c] + buf;
        if (!nodes_.count(p) && !(sub && nodes_sub_.count(p)))
          need.push_back(location_ + p + ".fits");
      }
    }
    localize_grid_paths(need);
  }
  dvec lev[4];
  for (int k = 0; k < tl.n; ++k) {
    fmt_dim(buf, sizeof buf, kDimFmts[4], tl.xs[k]);
    dvec& y = lev[k];
    y.assign(m, 0.0);
    for (int c = 0; c < ncol; ++c) {
      const std::string p = paths[c] + buf;
      const dvec& nf = sub ? node_flux_sub(p) : node_flux(p);
      const double w = ws[c];
      for (size_t i = 0; i < m; ++i) y[i] += nf[i] * w;
    }
  }
  if (tl.n == 1) return std::move(lev[0]);
  dvec out(m);
  if (tl.cubic) {
    const double T = values[4];
    double ys[4];
    for (size_t i = 0; i < m; ++i) {
      for (int k = 0; k < tl.n; ++k) ys[k] = lev[k][i];
      out[i] = pchip4(tl.xs, ys, tl.n, tl.cell, T);
    }
  } else {
    const double w0 = tl.wl[0], w1 = tl.wl[1];
    for (size_t i = 0; i < m; ++i) out[i] = lev[0][i] * w0 + lev[1][i] * w1;
  }
  return out;
}

const dvec& ModelGrid::interpolate_sub(double T, double G, double X, double Z,
                                       double HE, size_t cache_capacity,
                                       std::uint64_t& generation) const {
  char key[256];
  // +0 for -0 as in fmt_dim, so a -0.0 axis value shares the cache entry
  std::snprintf(key, sizeof key, "ATLAS12Z%.4fHE%.5fX%.4fG%.5fT%.2fc[1]",
                Z == 0.0 ? 0.0 : Z, HE == 0.0 ? 0.0 : HE, X == 0.0 ? 0.0 : X,
                G == 0.0 ? 0.0 : G, T);
  auto it = interp_cache_sub_.find(key);
  if (it != interp_cache_sub_.end()) {
    lru_sub_.splice(lru_sub_.end(), lru_sub_, it->second.it);
    generation = it->second.gen;
    return it->second.f;
  }
  const double values[5] = {Z, HE, X, G, T};
  dvec f = interpol_flux(values, /*sub=*/true);

  lru_sub_.push_back(key);
  generation = ++gen_counter_;
  auto ins = interp_cache_sub_.emplace(
      key, SubEntry{std::move(f), generation, std::prev(lru_sub_.end())});
  while (lru_sub_.size() > cache_capacity) {
    interp_cache_sub_.erase(lru_sub_.front());
    lru_sub_.pop_front();
  }
  return ins.first->second.f;
}

// ---------------------------------------------------------------------------
// precomputed mag grid
// ---------------------------------------------------------------------------

bool ModelGrid::mag_available(std::uint64_t filters_hash) const {
  if (mag_state_ != 0 && mag_hash_ == filters_hash) return mag_state_ == 1;
  mag_state_ = -1;
  mag_hash_ = filters_hash;
  const std::string mdir = location_ + "mag/";
  if (!grid_path_exists(mdir + "manifest.txt")) return false;
  int ver = 0;
  std::uint64_t h = 0;
  if (!read_mag_manifest(localize_grid_path(mdir + "manifest.txt"), ver, h) ||
      ver != MAG_GRID_VERSION || h != filters_hash) {
    std::fprintf(stderr,
                 "Warning: %smanifest.txt is stale (rerun sedfit --premag); "
                 "using the flux path\n",
                 mdir.c_str());
    return false;
  }
  try {
    mag_bands_ = read_mag_bands(localize_grid_path(mdir + "bands.fits"));
  } catch (const std::exception& e) {
    std::fprintf(stderr, "Warning: %s -- using the flux path\n", e.what());
    return false;
  }
  mag_nodes_.clear();
  mag_state_ = 1;
  return true;
}

const MagNodeData& ModelGrid::mag_node(const std::string& relpath) const {
  auto it = mag_nodes_.find(relpath);
  if (it != mag_nodes_.end()) return it->second;
  const std::string p =
      localize_grid_path(location_ + relpath + ".fits") + "[1]";
  MagNodeData d;
  d.I0 = fits_read_double_column(p, "I0");
  d.K = fits_read_double_column(p, "K");
  d.S = fits_read_double_column(p, "S");
  d.V00 = fits_read_double_column(p, "V00");
  d.V01 = fits_read_double_column(p, "V01");
  d.V11 = fits_read_double_column(p, "V11");
  if (d.I0.size() != mag_bands_.size())
    throw std::runtime_error("mag node " + relpath +
                             " does not match bands.fits");
  return mag_nodes_.emplace(relpath, std::move(d)).first->second;
}

void ModelGrid::mag_stencil(double T, double G, double X, double Z, double HE,
                            MagStencil& out) const {
  const double values[4] = {Z, HE, X, G};
  const dvec* covs[4] = {&cov_.z, &cov_.HHE, &cov_.x, &cov_.g};
  std::string paths[16];
  paths[0] = "mag";
  double ws[16];
  const int ncol = expand_columns(kDimFmts, values, covs, paths, ws);

  TLevels tl;
  teff_levels(T, cov_.t, tl);
  out.nT = tl.n;
  out.cubic = tl.cubic;
  out.cell = tl.cell;
  out.T = T;
  for (int k = 0; k < tl.n; ++k) out.t[k] = tl.xs[k];
  out.wl[0] = tl.wl[0];
  out.wl[1] = tl.wl[1];
  out.ncol = ncol;
  out.corners.clear();
  char buf[64];
  if (is_remote_path(location_)) {
    std::vector<std::string> need;
    for (int k = 0; k < tl.n; ++k) {
      fmt_dim(buf, sizeof buf, kDimFmts[4], tl.xs[k]);
      for (int c = 0; c < ncol; ++c)
        if (!mag_nodes_.count(paths[c] + buf))
          need.push_back(location_ + paths[c] + buf + ".fits");
    }
    localize_grid_paths(need);
  }
  for (int k = 0; k < tl.n; ++k) {
    fmt_dim(buf, sizeof buf, kDimFmts[4], tl.xs[k]);
    for (int c = 0; c < ncol; ++c)
      out.corners.push_back({&mag_node(paths[c] + buf), ws[c]});
  }
}

const dvec& ModelGrid::interpolate(double T, double G, double X, double Z,
                                   double HE, size_t cache_capacity) const {
  char key[256];
  // same fixed-precision cache key as interpol_syn ("%s%sZ%.4fHE%.5fX%.4fG%.5fT%.2f" + "c[1]")
  std::snprintf(key, sizeof key, "ATLAS12Z%.4fHE%.5fX%.4fG%.5fT%.2fc[1]",
                Z == 0.0 ? 0.0 : Z, HE == 0.0 ? 0.0 : HE, X == 0.0 ? 0.0 : X,
                G == 0.0 ? 0.0 : G, T);
  auto it = interp_cache_.find(key);
  if (it != interp_cache_.end()) {
    // move-to-back without reallocating the list node
    lru_.splice(lru_.end(), lru_, it->second.second);
    return it->second.first;
  }
  const double values[5] = {Z, HE, X, G, T};
  dvec f = interpol_flux(values, /*sub=*/false);

  lru_.push_back(key);
  auto ins = interp_cache_.emplace(
      key, std::make_pair(std::move(f), std::prev(lru_.end())));
  while (lru_.size() > cache_capacity) {
    interp_cache_.erase(lru_.front());
    lru_.pop_front();
  }
  return ins.first->second.first;
}

}  // namespace sed
