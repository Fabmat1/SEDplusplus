// The photometric_fitting flow: chi-square minimization with mpfit (same
// engine and configuration as ISIS), initial guesses, outlier removal,
// excess-noise normalization (norm_chi_red), and single-parameter confidence
// limits ported from ISIS fit-chisqrconf.c (delta chi^2 = 1.00/2.71/6.63,
// tolerance 1e-3).
#pragma once

#include <limits>
#include <string>
#include <vector>

#include "fitfun.hpp"
#include "photometry_table.hpp"
#include "util.hpp"

namespace sed {

struct FitResults {
  std::vector<int> index;  // 1-based parameter indices (ISIS convention)
  std::vector<std::string> name;
  dvec value;
  std::vector<int> freeze;
  dvec min, max;
  dvec conf_min, conf_max;
  dvec buf_below, buf_above;
  std::vector<std::string> tex;
  double chisqr_red = std::numeric_limits<double>::quiet_NaN();
  double norm_chi_red = 0.0;
  // sum((p - mu)/sigma)^2 of the configured priors at the adopted solution
  // (0 when no prior is configured). chisqr_red stays purely photometric, so
  // that norm_chi_red keeps its meaning; this is reported alongside it.
  double prior_chi2 = 0.0;
};

struct ParSet {
  std::vector<std::string> name;
  dvec value;
  std::vector<int> freeze;
  dvec min, max;  // only used by par_full
};

// Gaussian prior on one fit parameter: the residual (p - value)/sigma is
// appended to the vector mpfit minimizes, i.e. the statistic becomes
// chi^2_phot + sum((p_i - mu_i)/sigma_i)^2. Used for external knowledge that
// is a measurement with an uncertainty rather than a hard interval -- the
// reddening from a 3D dust map, say, which a box constraint can only
// represent as "anywhere in +-0.2 mag, all equally good".
struct PriorSpec {
  std::string name;
  double value = 0.0;   // mu
  double sigma = 0.0;   // <= 0 disables (the entry is ignored)
};

// A PriorSpec resolved against the fit function's parameter table.
struct ResolvedPrior {
  int index;
  double mu;
  double inv_sigma;
};

// Dynamic ZAMS constraint on a surface gravity. Broadband colours carry
// almost no gravity signal for cool stars, so a free logg wanders to a grid
// edge; freezing it at the ZAMS value of the *initial* Teff instead throws
// away the little signal there is and goes stale as soon as the fit moves
// Teff. This is the middle course: logg stays free, and a residual
// (logg - zams_logg(Teff))/sigma is appended to the vector mpfit minimizes,
// with Teff read at every evaluation -- so the target follows the fit rather
// than being fixed before it starts. sigma is how far the data are allowed to
// pull logg off the ZAMS relation (dex); small sigma approaches a hard slave,
// large sigma approaches a free parameter.
struct ZamsLoggSpec {
  std::string name;    // parameter name or glob, e.g. "c*_logg"
  double sigma = 0.0;  // dex; <= 0 disables (the entry is ignored)
};

// A ZamsLoggSpec resolved against the fit function's parameter table: one
// entry per matched, unfrozen logg parameter, paired with its own component's
// Teff (c2_logg follows c2_teff, not c1_teff).
struct ResolvedZams {
  int i_logg;
  int i_teff;
  double inv_sigma;
};

// ZAMS surface gravity for an effective temperature, dex. Piecewise linear in
// log10(Teff) through ZAMS M-R-Teff tables, flat outside 3000-40000 K. Kept
// identical to zams_logg() in scripts/bulk_fit.py, which seeds the initial
// value the fit starts from.
double zams_logg(double teff);

class Fitter {
 public:
  Fitter(FitFunction& fun, PhotometryTable& phot);

  // The full photometric_fitting equivalent. conf_level: -1,0,1,2.
  // remove_outliers: sigma threshold (0 disables). Updates phot flags (-2)
  // for removed outliers.
  FitResults run(const ParSet& par, const ParSet& par_full, int conf_level,
                 double remove_outliers, bool verbose);

  // Re-minimize with the current dataset (used by the prescribed-parameter
  // error propagation); returns best statistic.
  double refit();
  // Evaluate statistic at current parameter values.
  double eval_statistic();

  FitFunction& fun() { return fun_; }
  const std::vector<int>& ind_m() const { return ind_m_; }
  const std::vector<int>& ind_n() const { return ind_n_; }
  int n_data() const { return int(ind_m_.size()); }
  int num_free_params() const;

  double norm_chi_red() const { return norm_chi_red_; }

  // Cap on conf-loop restart-on-improvement cycles (and renormalize repeats).
  void set_max_conf_restarts(int n) { max_conf_restarts_ = n; }
  // Conf-limit search tolerance (ISIS conf() tol, default 1e-3 = parity).
  void set_conf_tol(double t) { conf_tol_ = t; }
  // Gaussian priors (resolved against the fit function's parameter names in
  // run(); unknown names and sigma <= 0 are dropped with a warning). No
  // priors = the statistic is unchanged, bit for bit.
  void set_priors(const std::vector<PriorSpec>& p) { priors_ = p; }
  // Dynamic ZAMS logg constraints (resolved in run() like the priors above).
  // Empty = the statistic is unchanged, bit for bit.
  void set_zams_logg(const std::vector<ZamsLoggSpec>& z) { zams_ = z; }
  // Penalty term at the current parameter values: the Gaussian priors plus
  // the ZAMS logg tethers. Zero when neither is configured.
  double prior_chi2() const;
  // Error estimation: false = ISIS conf-limit search (parity), true =
  // mpfit covariance errors scaled to the requested delta-chi^2 level
  // (no re-fits at all; the dominant cost of a bulk fit disappears).
  void set_covar_errors(bool on) { covar_errors_ = on; }

 private:
  void build_dataset();  // data/err arrays from phot + ZP_err (+norm)
  void select_data(bool verbose);
  double fit_once();  // mpfit over free params, returns statistic
  double statistic_at_current() ;
  void model_vector(const std::vector<double>& fullpar, dvec& out) const;
  // conf-limit search for free parameter ipar; returns (lo, hi)
  int conf(int ipar, double delta_stat, double tol, double& lo, double& hi);
  int find_limit(int ipar, double ptest, double prange, double pbest,
                 double min_chisqr, double delta, double tol,
                 double& conf_limit);

  FitFunction& fun_;
  PhotometryTable& phot_;
  std::vector<int> ind_m_;    // indices into phot entries (flag==0, computable)
  std::vector<int> ind_n_;    // indices into db entries
  std::vector<int> mag_ind_;  // magnitude rows needed
  dvec data_, err_;           // observed magnitudes and total uncertainties
  double norm_chi_red_ = 0.0;
  std::vector<PriorSpec> priors_;
  std::vector<ZamsLoggSpec> zams_;
  // the priors that resolved, rebuilt at the start of each run(); empty for
  // a run without priors, which is what keeps the statistic unchanged there.
  std::vector<ResolvedPrior> rp_;
  // likewise for the ZAMS tethers; both penalties are reported as prior_chi2
  std::vector<ResolvedZams> rz_;
  int max_conf_restarts_ = 1000;
  double conf_tol_ = 1e-3;
  bool covar_errors_ = false;
  // 1-sigma covariance errors of the free parameters from the most recent
  // fit_once() (mpfit xerror; free-parameter order). 0 for pegged parameters.
  dvec xerror_;
};

}  // namespace sed
