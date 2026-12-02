#include "astrometry.hpp"

#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <thread>
#include <vector>

#include "http.hpp"
#include "query.hpp"  // angular_separation_deg
#include "votable.hpp"

namespace sed {

namespace {

// Gaia DR4 TAP services, tried in order. FORMAT selects TABLEDATA
// serialization (our VOTable parser cannot read BINARY): the ESA archive
// ignores `votable/td` and needs `votable_plain`; the Heidelberg DaCHS
// service takes `votable/td`.
struct TapService {
  const char* url;
  const char* format;
};
const TapService kServices[] = {
    {"https://gea.esac.esa.int/tap-server/tap/sync", "votable_plain"},
    {"https://gaia.ari.uni-heidelberg.de/tap/sync", "votable%2Ftd"},
};
constexpr int kRounds = 3;           // query rounds over all services
constexpr int kRetryPauseS = 15;     // pause after a round with an HTTP 429

// Columns of the photometry.sl call (the caller's list, +ra,dec for
// closest_object, +phot_g_mean_mag) plus the DR4 additions.
const char* kCols =
    "designation,source_id,parallax,parallax_error,tentative_parallax_bias,"
    "ruwe,ipd_gof_harmonic_amplitude,ipd_frac_multi_peak,"
    "visibility_periods_used,unreliable_astrometry,ra,dec,phot_g_mean_mag";

// Synchronous TAP query on one service, returning the first non-empty table.
// *rate_limited is set when the service answered HTTP 429.
std::optional<votable::Table> tap_query_td(const TapService& svc,
                                           const std::string& adql,
                                           bool* rate_limited) {
  std::string body = std::string("REQUEST=doQuery&LANG=ADQL&FORMAT=") +
                     svc.format + "&QUERY=" + http::url_encode(adql);
  http::Options opt;
  opt.timeout_s = 180;
  http::Response resp;
  try {
    resp = http::post(svc.url, body, "application/x-www-form-urlencoded", opt);
  } catch (const std::exception&) {
    return std::nullopt;
  }
  if (resp.status == 429) *rate_limited = true;
  if (!resp.ok()) return std::nullopt;
  auto doc = votable::parse(resp.body);
  for (auto& t : doc.tables)
    if (!t.rows.empty()) return t;
  return std::nullopt;
}

// Run an ADQL query against the DR4 services in order; see kServices.
// Returns std::nullopt when no service produced a non-empty table.
std::optional<votable::Table> gaia_dr4_query(const std::string& adql,
                                             const char* who) {
  for (int round = 0; round < kRounds; ++round) {
    bool rate_limited = false;
    for (const auto& svc : kServices) {
      auto t = tap_query_td(svc, adql, &rate_limited);
      if (t) return t;
      std::fprintf(stderr, "%s: query not successful for %s\n", who, svc.url);
    }
    if (!rate_limited || round + 1 == kRounds) break;
    std::fprintf(stderr, "%s: rate limited (HTTP 429), retrying in %d s\n",
                 who, kRetryPauseS);
    std::this_thread::sleep_for(std::chrono::seconds(kRetryPauseS));
  }
  return std::nullopt;
}

// Cell access with empty -> NaN, like the query layer.
double cell_num(const votable::Table& t, int row, const char* name) {
  int i = t.field_index(name);
  if (i < 0) i = t.field_index_ci(name);
  if (i < 0) return std::numeric_limits<double>::quiet_NaN();
  const std::string& v = t.rows[row][i];
  if (v.empty()) return std::numeric_limits<double>::quiet_NaN();
  return std::atof(v.c_str());
}

std::string cell_str(const votable::Table& t, int row, const char* name) {
  int i = t.field_index(name);
  if (i < 0) i = t.field_index_ci(name);
  if (i < 0) return "";
  return t.rows[row][i];
}

// VOTable boolean cell: ESA writes T/F, DaCHS 1/0 or True/False; empty or
// '?' is NULL.
std::optional<bool> cell_bool(const votable::Table& t, int row,
                              const char* name) {
  std::string v = cell_str(t, row, name);
  if (v.empty()) return std::nullopt;
  char c = (char)std::tolower((unsigned char)v[0]);
  if (c == 't' || c == '1') return true;
  if (c == 'f' || c == '0') return false;
  return std::nullopt;
}

// Corrections, quality warnings and NaN-masking for the selected row.
AstrometryResult evaluate_row(const votable::Table& t, int best) {
  AstrometryResult out;
  out.designation = cell_str(t, best, "designation");
  {
    std::string s = cell_str(t, best, "source_id");
    out.source_id = s.empty() ? 0 : std::atoll(s.c_str());
  }
  out.ra = cell_num(t, best, "ra");
  out.dec = cell_num(t, best, "dec");
  double parallax = cell_num(t, best, "parallax");
  double parallax_error = cell_num(t, best, "parallax_error");
  double bias = cell_num(t, best, "tentative_parallax_bias");
  double ruwe = cell_num(t, best, "ruwe");
  double ipd_gof = cell_num(t, best, "ipd_gof_harmonic_amplitude");
  double ipd_frac = cell_num(t, best, "ipd_frac_multi_peak");
  double vpu = cell_num(t, best, "visibility_periods_used");
  if (!std::isnan(ruwe)) out.ruwe = ruwe;
  if (!std::isnan(ipd_gof)) out.ipd_gof_harmonic_amplitude = ipd_gof;
  if (!std::isnan(vpu)) out.visibility_periods_used = vpu;
  if (!std::isnan(bias)) out.parallax_bias = bias;
  out.unreliable_astrometry = cell_bool(t, best, "unreliable_astrometry");

  // quality_warnings (query_astrometry.sl:195-205). The thresholds are the
  // DR3 ones of the S-Lang; they only trigger warnings.
  struct QI {
    const char* name;
    double value, threshold;
  } qis[] = {{"ruwe", ruwe, 1.4},
             {"ipd_gof_harmonic_amplitude", ipd_gof, 0.1},
             {"ipd_frac_multi_peak", ipd_frac, 10},
             {"visibility_periods_used", vpu, 1e10}};
  for (const auto& q : qis)
    if (q.value > q.threshold)
      std::fprintf(stderr,
                   "Warning in 'query_astrometry': The quality indicator '%s' "
                   "(%g) exceeds its recommended threshold (%g).\n",
                   q.name, q.value, q.threshold);
  if (out.unreliable_astrometry.value_or(false))
    std::fprintf(stderr,
                 "Warning in 'query_astrometry': Gaia DR4 flags the "
                 "astrometry of %s as unreliable (unreliable_astrometry).\n",
                 out.designation.c_str());

  // DR4 parallax bias correction (note the minus sign). Without a bias value
  // the published parallax is used unchanged.
  if (!std::isnan(parallax) && !std::isnan(bias))
    parallax -= bias;
  else if (!std::isnan(parallax))
    std::fprintf(stderr,
                 "Warning in 'query_astrometry': no tentative_parallax_bias "
                 "for %s, using the uncorrected parallax.\n",
                 out.designation.c_str());

  // NaN-masking (photometry.sl:216, 229-248).
  const double NaN = std::numeric_limits<double>::quiet_NaN();
  if (!(parallax > 0)) parallax = NaN;
  if (!(parallax / parallax_error >= 1.0)) parallax = NaN;
  out.good = !std::isnan(parallax) && parallax > 0;
  out.parallax = parallax;
  out.parallax_error = parallax_error;
  return out;
}

}  // namespace

std::optional<AstrometryResult> query_astrometry(double ra, double dec,
                                                 double search_radius_deg) {
  char adql[1024];
  std::snprintf(adql, sizeof adql,
                "SELECT %s FROM gaiadr4.gaia_source WHERE 1=CONTAINS("
                "POINT('ICRS', ra, dec), CIRCLE('ICRS', %f, %f, %f ))",
                kCols, ra, dec, search_radius_deg);
  auto table = gaia_dr4_query(adql, "query_astrometry");
  if (!table) return std::nullopt;
  const votable::Table& t = *table;

  // Closest row by true angular separation (closest_object).
  int best = -1;
  double best_ang = 1e18;
  for (int r = 0; r < (int)t.rows.size(); ++r) {
    double rr = cell_num(t, r, "ra"), dd = cell_num(t, r, "dec");
    double ang = angular_separation_deg(ra, dec, rr, dd);
    if (ang < best_ang) {
      best_ang = ang;
      best = r;
    }
  }
  if (best < 0) return std::nullopt;
  return evaluate_row(t, best);
}

std::optional<AstrometryResult> query_astrometry_source_id(
    long long source_id) {
  char adql[1024];
  std::snprintf(adql, sizeof adql,
                "SELECT %s FROM gaiadr4.gaia_source WHERE source_id = %lld",
                kCols, source_id);
  auto table = gaia_dr4_query(adql, "query_astrometry");
  if (!table) return std::nullopt;
  return evaluate_row(*table, 0);
}

std::optional<long long> parse_gaia_dr4_designation(const std::string& name) {
  size_t a = name.find_first_not_of(" \t\r\n");
  if (a == std::string::npos) return std::nullopt;
  size_t b = name.find_last_not_of(" \t\r\n");
  std::string s = name.substr(a, b - a + 1);
  static const std::string kPrefix = "gaia dr4";
  if (s.size() <= kPrefix.size()) return std::nullopt;
  for (size_t i = 0; i < kPrefix.size(); ++i)
    if (std::tolower((unsigned char)s[i]) != kPrefix[i]) return std::nullopt;
  size_t p = kPrefix.size();
  if (s[p] != ' ' && s[p] != '_') return std::nullopt;
  while (p < s.size() && (s[p] == ' ' || s[p] == '_')) ++p;
  if (p == s.size() || s.size() - p > 19) return std::nullopt;
  for (size_t i = p; i < s.size(); ++i)
    if (!std::isdigit((unsigned char)s[i])) return std::nullopt;
  return std::atoll(s.c_str() + p);
}

std::optional<GaiaPosition> gaia_dr4_position_j2000(long long source_id) {
  char adql[512];
  std::snprintf(adql, sizeof adql,
                "SELECT designation,ra,dec,pmra,pmdec,ref_epoch FROM "
                "gaiadr4.gaia_source WHERE source_id = %lld",
                source_id);
  auto table = gaia_dr4_query(adql, "gaia_dr4_position");
  if (!table) return std::nullopt;
  const votable::Table& t = *table;
  GaiaPosition p;
  p.designation = cell_str(t, 0, "designation");
  p.ra = cell_num(t, 0, "ra");
  p.dec = cell_num(t, 0, "dec");
  if (std::isnan(p.ra) || std::isnan(p.dec)) return std::nullopt;
  double pmra = cell_num(t, 0, "pmra");    // mas/yr, includes cos(dec)
  double pmdec = cell_num(t, 0, "pmdec");  // mas/yr
  double epoch = cell_num(t, 0, "ref_epoch");
  if (std::isnan(epoch)) epoch = 2017.5;
  if (!std::isnan(pmra) && !std::isnan(pmdec)) {
    const double dt = 2000.0 - epoch;  // yr
    const double cosd = std::cos(p.dec * M_PI / 180.0);
    p.dec += pmdec * dt / 3.6e6;
    if (cosd > 1e-9) p.ra += pmra * dt / 3.6e6 / cosd;
    p.ra = std::fmod(p.ra, 360.0);
    if (p.ra < 0) p.ra += 360.0;
  }
  return p;
}

}  // namespace sed
