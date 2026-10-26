// Model-grid loading and interpolation, mirroring initialize_grid_fit_photometry
// and interpol_syn (linear interpolation between the two enclosing nodes per
// dimension over Z / HE / X / G with exact-node short-circuit), except along
// Teff: there a monotone cubic Hermite (PCHIP, Fritsch-Carlson slopes) over
// the up-to-4 enclosing nodes is used. Linear interpolation makes chi^2 kink
// at every grid node and the minimizer collects on the nodes (Teff stripes in
// bulk results); PCHIP is C1 across nodes and, being monotonicity-preserving,
// never overshoots the node values (band intensities stay positive).
#pragma once

#include <cstdint>
#include <list>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

#include "maggrid.hpp"
#include "util.hpp"

namespace sed {

struct GridCoverage {
  dvec t, g, x, z, HHE;
};

class ModelGrid {
 public:
  // location: grid directory ending in '/', containing grid.fits and
  // ATLAS12/lambda.fits plus the node tree ATLAS12/Z*/HE*/X*/G*/T*.fits.
  explicit ModelGrid(const std::string& location);

  const std::string& location() const { return location_; }
  const GridCoverage& coverage() const { return cov_; }
  const dvec& lambda() const { return lambda_; }

  // interpol_syn("ATLAS12", T, G, X, Z, HE, ...): calibrated flux on lambda().
  // Results are cached with the same fixed-precision keys as the S-Lang code
  // so that indistinguishable parameter values reuse the identical spectrum.
  const dvec& interpolate(double T, double G, double X, double Z, double HE,
                          size_t cache_capacity) const;

  // Restrict the fit-path interpolation to a subset of lambda() indices
  // (ascending). Clears the subset caches; called once per star from
  // FitFunction::prepare().
  void set_subset(const std::vector<int>& idx) const;

  // Like interpolate(), but computes flux only at the set_subset() indices.
  // Uses the same rounded keys, capacity and LRU policy as interpolate(), so
  // the hit/miss history of the fit path is unchanged, and the values equal
  // interpolate(...)[idx] point by point. `generation` identifies the cached
  // entry: it changes whenever an entry is (re)computed, so equal generations
  // guarantee bit-identical spectra (used as a memoization key upstream).
  const dvec& interpolate_sub(double T, double G, double X, double Z, double HE,
                              size_t cache_capacity,
                              std::uint64_t& generation) const;

  // ---- precomputed mag grid (mag/ next to ATLAS12/, see maggrid.hpp) ----
  // Load bands + manifest once; false when mag/ is absent or its manifest
  // does not match (version, filter-archive hash). Warns once on mismatch.
  bool mag_available(std::uint64_t filters_hash) const;
  const std::vector<MagBandInfo>& mag_bands() const { return mag_bands_; }
  struct MagCorner {
    const MagNodeData* node;
    double w;
  };
  // Node stencil for the mag path, replicating interpolate()'s semantics:
  // `ncol` corners per Teff level carry the multilinear weights of the
  // Z/HE/X/G dimensions; the per-level band intensities are then combined
  // across the `nT` Teff levels -- pchip4() when `cubic`, otherwise the
  // linear weights `wl` (exact node / edge / extrapolation fallback).
  struct MagStencil {
    int nT = 1;      // Teff levels
    bool cubic = false;
    int cell = 0;    // pchip cell: T lies in [t[cell], t[cell+1]]
    double T = 0.0;  // evaluation Teff
    double t[4];     // level Teff values
    double wl[2] = {1.0, 0.0};  // linear weights when !cubic
    int ncol = 0;    // corners per level
    std::vector<MagCorner> corners;  // [level*ncol + column]
  };
  void mag_stencil(double T, double G, double X, double Z, double HE,
                   MagStencil& out) const;

  // Drop the interpolated-spectrum caches (NOT the node-file cache). Called
  // between stars in --multi mode: the interpolation cache uses rounded keys
  // and bounded capacity, so its content is part of the per-star behaviour,
  // while node fluxes are exact and safe to share.
  void clear_interp_cache() const {
    interp_cache_.clear();
    lru_.clear();
    interp_cache_sub_.clear();
    lru_sub_.clear();
    nodes_sub_.clear();
  }

 private:
  const dvec& node_flux(const std::string& relpath) const;
  const dvec& node_flux_sub(const std::string& relpath) const;
  // shared implementation of interpolate()/interpolate_sub(): multilinear
  // columns over Z/HE/X/G, pchip4 across the Teff levels
  dvec interpol_flux(const double* values, bool sub) const;

  std::string location_;
  GridCoverage cov_;
  dvec lambda_;

  // node-file cache (path -> flux) and interpolated-spectrum LRU cache
  mutable std::unordered_map<std::string, dvec> nodes_;
  mutable std::unordered_map<std::string, std::pair<dvec, std::list<std::string>::iterator>> interp_cache_;
  mutable std::list<std::string> lru_;

  // subset fit path: lambda indices, node fluxes gathered onto the subset,
  // and the subset interpolation LRU cache (value also carries the entry's
  // generation id)
  mutable std::vector<int> subset_;
  mutable std::unordered_map<std::string, dvec> nodes_sub_;
  struct SubEntry {
    dvec f;
    std::uint64_t gen;
    std::list<std::string>::iterator it;
  };
  mutable std::unordered_map<std::string, SubEntry> interp_cache_sub_;
  mutable std::list<std::string> lru_sub_;
  mutable std::uint64_t gen_counter_ = 0;

  // mag grid: state (0 unchecked, 1 ok, -1 unavailable), band table, and the
  // node cache (exact data, persists across stars like nodes_)
  const MagNodeData& mag_node(const std::string& relpath) const;
  mutable int mag_state_ = 0;
  mutable std::uint64_t mag_hash_ = 0;
  mutable std::vector<MagBandInfo> mag_bands_;
  mutable std::unordered_map<std::string, MagNodeData> mag_nodes_;
};

// search_grid_fit_photometry: resolve grid directories against base paths.
std::vector<std::string> search_grid_dirs(
    const std::vector<std::string>& bpaths,
    std::vector<std::string> griddirectories, const std::string& sfile);

// Enclosing gridpoints for x in ascending array (interpol_syn_get_min_max).
void enclosing_gridpoints(double x, const dvec& arr, dvec& out);

// Monotone cubic Hermite (PCHIP, Fritsch-Carlson slopes) through the n (3 or
// 4) nodes (xs, ys), evaluated at x inside [xs[cell], xs[cell+1]]. C1 across
// grid nodes and bounded by the cell's node values (no overshoot). Non-finite
// outer-node values degrade the affected slope to the cell secant instead of
// poisoning the cell.
double pchip4(const double* xs, const double* ys, int n, int cell, double x);

}  // namespace sed
