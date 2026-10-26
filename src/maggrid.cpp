#include "maggrid.hpp"

#include <fitsio.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>

#include "extinction.hpp"
#include "fitsio_util.hpp"
#include "modelgrid.hpp"
#include "passbands.hpp"
#include "synthmag.hpp"

namespace sed {

namespace {

namespace fs = std::filesystem;

std::uint64_t fnv1a_file(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  if (!in) throw std::runtime_error("cannot open " + path);
  std::uint64_t h = 1469598103934665603ULL;
  char buf[1 << 16];
  while (in) {
    in.read(buf, sizeof buf);
    for (std::streamsize i = 0; i < in.gcount(); ++i)
      h = (h ^ std::uint8_t(buf[i])) * 1099511628211ULL;
  }
  return h;
}

std::string mag_dir(const std::string& griddir) {
  std::string g = griddir;
  if (g.empty() || g.back() != '/') g += '/';
  return g + "mag/";
}

// ---- Teff-node outlier repair (leave-one-out PCHIP cross-validation) ----
//
// Individual grid nodes can carry mmag-level photometric anomalies (model-
// atmosphere convergence / preprocessing noise). Linear interpolation smeared
// them; PCHIP preserves them as smooth wiggles in color-Teff space, which act
// as secondary chi^2 minima and collect fitted stars into blobs near the bad
// node. Detect them per column (fixed Z/HE/X/G, MAG vs Teff): predict each
// interior node from its 4 surrounding nodes with the same pchip4 the fit
// uses, take the median absolute deviation of the per-band residuals (median-
// centered, so a genuine spectral feature moving all bands together does not
// trigger), and iteratively replace the worst node while it stands out from
// the local score baseline. Repaired values replace I0/MAG (via mag space)
// and the extinction moments (interpolated directly).

struct NodeData {
  double T = 0.0;
  int idx = -1;  // index into the premag node list
  dvec I0, K, S, V00, V01, V11, MAG;
};

// Leave-one-out pchip4 prediction of y(t[i]) from nodes i-2, i-1, i+1, i+2.
// NaN when any stencil value is missing or i is too close to the edge.
double loo_predict(const std::vector<NodeData>& col, int i,
                   const dvec NodeData::*field, size_t j) {
  const int n = int(col.size());
  if (i < 2 || i > n - 3) return std::numeric_limits<double>::quiet_NaN();
  double xs[4], ys[4];
  const int src[4] = {i - 2, i - 1, i + 1, i + 2};
  for (int k = 0; k < 4; ++k) {
    xs[k] = col[src[k]].T;
    ys[k] = (col[src[k]].*field)[j];
    if (!std::isfinite(ys[k]))
      return std::numeric_limits<double>::quiet_NaN();
  }
  return pchip4(xs, ys, 4, /*cell=*/1, col[i].T);
}

double median_of(dvec v) {
  if (v.empty()) return std::numeric_limits<double>::quiet_NaN();
  std::sort(v.begin(), v.end());
  const size_t n = v.size();
  return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

// Median-centered median absolute LOO residual of node i across bands
// (mag). NaN when fewer than 8 bands have a full stencil.
double node_score(const std::vector<NodeData>& col, int i) {
  dvec r;
  for (size_t j = 0; j < col[i].MAG.size(); ++j) {
    const double pred = loo_predict(col, i, &NodeData::MAG, j);
    if (std::isfinite(pred) && std::isfinite(col[i].MAG[j]))
      r.push_back(pred - col[i].MAG[j]);
  }
  if (r.size() < 8) return std::numeric_limits<double>::quiet_NaN();
  const double c = median_of(r);
  for (double& x : r) x = std::fabs(x - c);
  return median_of(r);
}

// One column's repair loop; returns (T, score-mag) of the repaired nodes.
std::vector<std::pair<double, double>> repair_column(
    std::vector<NodeData>& col, const std::vector<bool>& hbeta_mask,
    size_t nb) {
  constexpr double SCORE_FLOOR = 1.0e-3;  // 1 mmag
  constexpr double SCORE_RATIO = 3.0;     // vs local score baseline
  const int nT = int(col.size());
  std::vector<std::pair<double, double>> repaired;
  const int max_repairs = std::max(2, nT / 6);
  for (int iter = 0; iter < max_repairs; ++iter) {
    dvec score(nT);
    for (int i = 0; i < nT; ++i) score[i] = node_score(col, i);
    int best = -1;
    for (int i = 2; i <= nT - 3; ++i) {
      if (!(score[i] > SCORE_FLOOR)) continue;
      dvec base;
      for (int k = 2; k <= nT - 3; ++k)
        if (std::abs(k - i) >= 2 && std::abs(k - i) <= 5 &&
            std::isfinite(score[k]))
          base.push_back(score[k]);
      if (base.size() < 3) continue;
      if (score[i] < SCORE_RATIO * median_of(base)) continue;
      // a bad node inflates its neighbors' scores too: only repair the
      // locally-worst node so the true offender goes first
      const double n_lo = i - 1 >= 2 && std::isfinite(score[i - 1])
                              ? score[i - 1] : 0.0;
      const double n_hi = i + 1 <= nT - 3 && std::isfinite(score[i + 1])
                              ? score[i + 1] : 0.0;
      if (score[i] < n_lo || score[i] < n_hi) continue;
      if (best < 0 || score[i] > score[best]) best = i;
    }
    if (best < 0) break;
    NodeData& nd = col[best];
    for (size_t j = 0; j < nb; ++j) {
      const double mpred = loo_predict(col, best, &NodeData::MAG, j);
      if (std::isfinite(mpred) && std::isfinite(nd.MAG[j])) {
        nd.MAG[j] = mpred;
        nd.I0[j] = std::pow(
            10.0, -0.4 * (mpred - (hbeta_mask[j] ? 0.0 : MAG_AB_REF)));
      }
      for (auto field : {&NodeData::K, &NodeData::S, &NodeData::V00,
                         &NodeData::V01, &NodeData::V11}) {
        const double pred = loo_predict(col, best, field, j);
        if (std::isfinite(pred) && std::isfinite((nd.*field)[j]))
          (nd.*field)[j] = pred;
      }
      nd.V00[j] = std::max(0.0, nd.V00[j]);
      nd.V11[j] = std::max(0.0, nd.V11[j]);
    }
    repaired.emplace_back(nd.T, score[best]);
  }
  return repaired;
}

}  // namespace

std::uint64_t mag_filters_hash(const std::string& refdata) {
  static std::map<std::string, std::uint64_t> cache;
  auto it = cache.find(refdata);
  if (it != cache.end()) return it->second;
  std::string path = refdata + "/filter_passbands.fits.gz";
  if (!fs::exists(path)) path = refdata + "/filter_passbands.fits";
  std::uint64_t h = fnv1a_file(path);
  h = (h ^ std::uint64_t(MAG_GRID_VERSION)) * 1099511628211ULL;
  cache.emplace(refdata, h);
  return h;
}

std::vector<MagBandInfo> read_mag_bands(const std::string& bands_fits) {
  fitsfile* fp = nullptr;
  int status = 0;
  if (fits_open_file(&fp, (bands_fits + "[1]").c_str(), READONLY, &status))
    throw std::runtime_error("cannot open " + bands_fits);
  long nrows = 0;
  fits_get_num_rows(fp, &nrows, &status);
  auto colnum = [&](const char* name) {
    int c = 0;
    fits_get_colnum(fp, CASEINSEN, const_cast<char*>(name), &c, &status);
    return c;
  };
  const int c_sys = colnum("SYSTEM"), c_pb = colnum("PASSBAND"),
            c_hb = colnum("HBETA"), c_le = colnum("LEFF");
  std::vector<MagBandInfo> bands(nrows);
  std::vector<int> hb(nrows);
  dvec le(nrows);
  {
    char val[128];
    char* valp = val;
    for (long r = 1; r <= nrows && !status; ++r) {
      int anynul = 0;
      fits_read_col(fp, TSTRING, c_sys, r, 1, 1, nullptr, &valp, &anynul,
                    &status);
      bands[r - 1].system = val;
      fits_read_col(fp, TSTRING, c_pb, r, 1, 1, nullptr, &valp, &anynul,
                    &status);
      bands[r - 1].passband = val;
    }
    int anynul = 0;
    if (nrows) {
      fits_read_col(fp, TINT, c_hb, 1, 1, nrows, nullptr, hb.data(), &anynul,
                    &status);
      fits_read_col(fp, TDOUBLE, c_le, 1, 1, nrows, nullptr, le.data(),
                    &anynul, &status);
    }
  }
  fits_close_file(fp, &status);
  if (status) throw std::runtime_error("error reading " + bands_fits);
  for (long r = 0; r < nrows; ++r) {
    bands[r].hbeta = hb[r] != 0;
    bands[r].leff = le[r];
  }
  return bands;
}

bool read_mag_manifest(const std::string& manifest_txt, int& version,
                       std::uint64_t& filters_hash) {
  std::ifstream in(manifest_txt);
  if (!in) return false;
  version = 0;
  filters_hash = 0;
  std::string key;
  while (in >> key) {
    if (key == "version")
      in >> version;
    else if (key == "filters")
      in >> std::hex >> filters_hash >> std::dec;
    else
      in.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
  }
  return version != 0;
}

// ---------------------------------------------------------------------------
// --premag: walk the ATLAS12/ node tree and write the mag/ mirror
// ---------------------------------------------------------------------------

int premag_main(int argc, char** argv) {
  std::vector<std::string> boxes;
  bool force = false;
  std::string griddir, refdata;
  for (int i = 2; i < argc; ++i) {
    std::string a = argv[i];
    if (a == "--force")
      force = true;
    else if (griddir.empty())
      griddir = a;
    else if (refdata.empty())
      refdata = a;
    else
      boxes.push_back(a);
  }
  if (griddir.empty() || refdata.empty()) {
    std::fprintf(stderr,
                 "usage: sedfit --premag <griddir> <refdata> [--force] "
                 "[box ...]\n");
    return 1;
  }
  if (griddir.back() != '/') griddir += '/';
  const std::string mdir = mag_dir(griddir);
  const std::uint64_t fhash = mag_filters_hash(refdata);

  // up-to-date check: manifest version + filter hash match and the existing
  // band table already covers every requested box
  std::set<std::string> box_set(boxes.begin(), boxes.end());
  {
    int ver = 0;
    std::uint64_t h = 0;
    if (!force && read_mag_manifest(mdir + "manifest.txt", ver, h) &&
        ver == MAG_GRID_VERSION && h == fhash &&
        fs::exists(mdir + "bands.fits")) {
      std::set<std::string> have;
      for (const auto& b : read_mag_bands(mdir + "bands.fits"))
        if (b.system == "box") have.insert(b.passband);
      if (std::includes(have.begin(), have.end(), box_set.begin(),
                        box_set.end())) {
        std::printf("PREMAG UPTODATE\n");
        return 0;
      }
      // rebuild with the union so alternating campaigns do not thrash
      box_set.insert(have.begin(), have.end());
    }
  }

  boxes.assign(box_set.begin(), box_set.end());
  PassbandDB db(refdata, /*apply_ZPO_corr=*/false, boxes);
  dvec lambda =
      fits_read_double_column(griddir + "ATLAS12/lambda.fits[1]", "l");
  dvec k0, s;
  extinction_curve_components(lambda, k0, s);
  std::vector<int> rows(db.n_magnitudes());
  for (size_t i = 0; i < rows.size(); ++i) rows[i] = int(i);
  SynthMag synth(db, lambda, rows);
  const auto& filters = synth.filters();
  const size_t nb = filters.size();
  if (nb == 0) {
    std::fprintf(stderr, "premag: no filter overlaps the grid wavelengths\n");
    return 1;
  }

  // per-band premultiplied moment weights: coeff, coeff*k0, coeff*s, ...
  struct BandW {
    std::vector<int> idx;
    dvec c, ck, cs, ckk, cks, css;
  };
  std::vector<BandW> bw(nb);
  std::vector<MagBandInfo> bands(nb);
  for (size_t j = 0; j < nb; ++j) {
    const auto& fw = filters[j];
    const BandEntry& be = db.entries()[fw.row];
    const size_t n = fw.idx.size();
    BandW& w = bw[j];
    w.idx = fw.idx;
    w.c.resize(n);
    w.ck.resize(n);
    w.cs.resize(n);
    w.ckk.resize(n);
    w.cks.resize(n);
    w.css.resize(n);
    double csum = 0.0, clsum = 0.0;
    for (size_t k = 0; k < n; ++k) {
      const int i = fw.idx[k];
      const double c = fw.coeff[k];
      w.c[k] = c;
      w.ck[k] = c * k0[i];
      w.cs[k] = c * s[i];
      w.ckk[k] = c * k0[i] * k0[i];
      w.cks[k] = c * k0[i] * s[i];
      w.css[k] = c * s[i] * s[i];
      csum += c;
      clsum += c * lambda[i];
    }
    bands[j] = {be.system, be.passband, fw.hbeta,
                csum > 0 ? clsum / csum : 0.0};
  }

  // node list from the actual files (grids can be ragged).
  //
  // Some grids symlink a node to an identical neighbour (synthe does this
  // for 22 of its nodes). The mag mirror must key on the link's OWN path,
  // because that is the path the fit looks up -- so relative paths are
  // taken lexically (fs::relative resolves symlinks and would file the
  // node under its target, overwriting a real node and leaving the link's
  // path with no mag file at all).
  std::vector<std::string> nodes;  // relpath below ATLAS12/, without .fits
  {
    const fs::path root = fs::path(griddir) / "ATLAS12";
    for (auto e = fs::recursive_directory_iterator(
             root, fs::directory_options::follow_directory_symlink);
         e != fs::recursive_directory_iterator(); ++e) {
      // is_regular_file() follows the link, which is what we want: a
      // symlinked node is a node, it just carries a duplicate of the
      // target's flux.
      if (!e->is_regular_file() || e->path().extension() != ".fits") continue;
      if (e->path().filename() == "lambda.fits") continue;
      std::string rel = e->path().lexically_relative(root).string();
      nodes.push_back(rel.substr(0, rel.size() - 5));
    }
    std::sort(nodes.begin(), nodes.end());
  }
  const int total = int(nodes.size());
  if (total == 0) {
    std::fprintf(stderr, "premag: no node files under %sATLAS12/\n",
                 griddir.c_str());
    return 1;
  }

  // bands.fits
  fs::create_directories(mdir);
  {
    std::vector<FitsCol> cols(4);
    cols[0] = {"SYSTEM", 'A', {}, {}, {}};
    cols[1] = {"PASSBAND", 'A', {}, {}, {}};
    cols[2] = {"HBETA", 'J', {}, {}, {}};
    cols[3] = {"LEFF", 'D', {}, {}, {}};
    for (const auto& b : bands) {
      cols[0].s.push_back(b.system);
      cols[1].s.push_back(b.passband);
      cols[2].i.push_back(b.hbeta ? 1 : 0);
      cols[3].d.push_back(b.leff);
    }
    FitsWriter w(mdir + "bands.fits");
    w.primary_hdu();
    w.binary_table("BANDS", cols);
    w.close();
  }

  // nodes: band-integrate every node, grouped into Teff columns (all nodes
  // sharing the Z/HE/X/G directory) for the outlier repair below
  const double NaN = std::numeric_limits<double>::quiet_NaN();
  dvec LEFF(nb);
  std::vector<bool> hbeta(nb);
  for (size_t j = 0; j < nb; ++j) {
    LEFF[j] = bands[j].leff;
    hbeta[j] = bands[j].hbeta;
  }
  std::map<std::string, std::vector<NodeData>> columns;
  int done = 0;
  for (size_t ni = 0; ni < nodes.size(); ++ni) {
    const std::string& rel = nodes[ni];
    dvec f = fits_read_double_column(griddir + "ATLAS12/" + rel + ".fits[1]",
                                     "c");
    if (f.size() != lambda.size())
      throw std::runtime_error("flux/lambda size mismatch in " + rel);
    NodeData nd;
    nd.idx = int(ni);
    nd.I0.resize(nb);
    nd.K.resize(nb);
    nd.S.resize(nb);
    nd.V00.resize(nb);
    nd.V01.resize(nb);
    nd.V11.resize(nb);
    nd.MAG.resize(nb);
    for (size_t j = 0; j < nb; ++j) {
      const BandW& w = bw[j];
      double i0 = 0, mk = 0, ms = 0, mkk = 0, mks = 0, mss = 0;
      for (size_t k = 0; k < w.idx.size(); ++k) {
        const double fv = f[w.idx[k]];
        i0 += w.c[k] * fv;
        mk += w.ck[k] * fv;
        ms += w.cs[k] * fv;
        mkk += w.ckk[k] * fv;
        mks += w.cks[k] * fv;
        mss += w.css[k] * fv;
      }
      if (!(i0 > 0) || !std::isfinite(i0)) {
        nd.I0[j] = nd.K[j] = nd.S[j] = nd.V00[j] = nd.V01[j] = nd.V11[j] =
            nd.MAG[j] = NaN;
        continue;
      }
      const double kb = mk / i0, sb = ms / i0;
      nd.I0[j] = i0;
      nd.K[j] = kb;
      nd.S[j] = sb;
      nd.V00[j] = std::max(0.0, mkk / i0 - kb * kb);
      nd.V01[j] = mks / i0 - kb * sb;
      nd.V11[j] = std::max(0.0, mss / i0 - sb * sb);
      nd.MAG[j] = -2.5 * std::log10(i0) + (hbeta[j] ? 0.0 : MAG_AB_REF);
    }
    // column key = directory part; Teff from the trailing "/T<value>"
    const size_t slash = rel.rfind('/');
    const std::string dir = slash == std::string::npos
                                ? std::string()
                                : rel.substr(0, slash);
    const std::string leaf = rel.substr(slash + 1);
    nd.T = leaf.size() > 1 && leaf[0] == 'T' ? std::atof(leaf.c_str() + 1)
                                             : NaN;
    columns[dir].push_back(std::move(nd));
    if (++done % 200 == 0 || done == total) {
      std::printf("PREMAG %d %d\n", done, total);
      std::fflush(stdout);
    }
  }

  // Teff-node outlier repair per column, then write the node files
  int n_repaired = 0;
  for (auto& [dir, col] : columns) {
    std::sort(col.begin(), col.end(),
              [](const NodeData& a, const NodeData& b) { return a.T < b.T; });
    bool tvalid = col.size() >= 5;
    for (const NodeData& nd : col) tvalid &= std::isfinite(nd.T);
    if (tvalid) {
      auto rep = repair_column(col, hbeta, nb);
      for (const auto& [T, score] : rep) {
        std::printf("PREMAG REPAIR %s/T%.0f %.2f\n", dir.c_str(), T,
                    score * 1000.0);
        ++n_repaired;
      }
    }
    for (const NodeData& nd : col) {
      const fs::path out = fs::path(mdir) / (nodes[nd.idx] + ".fits");
      fs::create_directories(out.parent_path());
      std::vector<FitsCol> cols = {
          {"I0", 'D', nd.I0, {}, {}},   {"K", 'D', nd.K, {}, {}},
          {"S", 'D', nd.S, {}, {}},     {"V00", 'D', nd.V00, {}, {}},
          {"V01", 'D', nd.V01, {}, {}}, {"V11", 'D', nd.V11, {}, {}},
          {"MAG", 'D', nd.MAG, {}, {}}, {"LEFF", 'D', LEFF, {}, {}}};
      FitsWriter w(out.string());
      w.primary_hdu();
      w.binary_table("MAGS", cols);
      w.close();
    }
  }
  if (n_repaired) {
    std::printf("PREMAG REPAIRED %d\n", n_repaired);
    std::fflush(stdout);
  }

  // manifest last: an interrupted run never validates
  {
    std::ofstream m(mdir + "manifest.txt");
    m << "version " << MAG_GRID_VERSION << "\n"
      << "filters " << std::hex << fhash << std::dec << "\n"
      << "nbands " << nb << "\n"
      << "nnodes " << total << "\n";
  }
  std::printf("PREMAG DONE %d\n", total);
  return 0;
}

}  // namespace sed
