// Live Gaia DR4 astrometry query. Originally a port of query_astrometry.sl as
// invoked by templates/photometry.sl:213-215 (`quality_warnings,
// corrected_values, search_radius=4/3600, columns=designation,parallax,
// parallax_error,ruwe,ipd_gof_harmonic_amplitude,ipd_frac_multi_peak,
// visibility_periods_used`) against Gaia DR3; now queries
// `gaiadr4.gaia_source` instead.
//
// Services: the ESA Gaia archive TAP first, then the ARI Heidelberg TAP
// mirror (both carry gaiadr4.gaia_source with identical values). The ESA
// service often answers HTTP 429; a round in which every service failed and
// at least one answered 429 is retried after a short pause.
//
// Parallax correction (DR4): parallax_corrected = parallax -
// tentative_parallax_bias (per-source column of gaiadr4.gaia_source, recipe
// of Lindegren et al. 2026). parallax_error is used as published: the
// El-Badry, Rix & Heintz 2021 error inflation and the Lindegren et al. 2021
// zero point (gaiadr3.gaia_source_corrections) are DR3 calibrations and are
// not applied. The NaN-masking of photometry.sl:229-248 is kept.
//
// See PHASE2.md "Phase 3" for the original DR3 provenance.
#pragma once

#include <optional>
#include <string>

namespace sed {

struct AstrometryResult {
  std::string designation;  // "Gaia DR4 <source_id>"
  long long source_id = 0;
  double ra = 0, dec = 0;  // coordinates of the matched source (epoch 2017.5)
  double parallax = 0;         // final (bias-corrected if available), NaN-masked
  double parallax_error = 0;   // as published (no inflation)
  std::optional<double> ruwe, ipd_gof_harmonic_amplitude,
      visibility_periods_used;
  std::optional<double> parallax_bias;        // tentative_parallax_bias (mas)
  std::optional<bool> unreliable_astrometry;  // DR4 flag (NULL for 2p)
  bool good = false;  // parallax not-NaN and > 0 after masking
};

// Query the Gaia DR4 astrometry for the source closest to (ra, dec) in decimal
// degrees. Returns std::nullopt if every TAP service is unreachable or no row
// is returned. search_radius_deg defaults to 4 arcsec (the template value).
// DR4 positions refer to epoch J2017.5; for fast movers (> ~200 mas/yr) input
// coordinates at another epoch may fall outside the search radius.
std::optional<AstrometryResult> query_astrometry(
    double ra, double dec, double search_radius_deg = 4.0 / 3600.0);

// Query the Gaia DR4 astrometry of one source by its DR4 source_id. Same
// corrections and masking as query_astrometry; std::nullopt when no row.
std::optional<AstrometryResult> query_astrometry_source_id(
    long long source_id);

// The DR4 source_id of a "Gaia DR4 <digits>" designation (case-insensitive
// prefix, surrounding blanks ignored), std::nullopt for anything else.
std::optional<long long> parse_gaia_dr4_designation(const std::string& name);

// Position of a Gaia DR4 source propagated linearly by its proper motion from
// the DR4 reference epoch (J2017.5) to J2000.0, the epoch SIMBAD positions
// refer to. Sources without a proper motion keep their DR4 position.
struct GaiaPosition {
  double ra = 0, dec = 0;  // decimal degrees, epoch J2000.0
  std::string designation;
};
std::optional<GaiaPosition> gaia_dr4_position_j2000(long long source_id);

}  // namespace sed
