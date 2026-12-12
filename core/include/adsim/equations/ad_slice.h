#pragma once

// A templated copy of one vertical slice of the residual, for measuring
// automatic differentiation (adsim/math/ad.h) against the difference-quotient
// Jacobian. Experimental: nothing in the solver calls it, and the engine's
// own residual functions are unchanged.
//
// The slice is the rows of
//   * the total mass balance (UpdatePressure, ideal gas),
//   * the total concentration (UpdateConcentration, ideal gas),
//   * the component mass balances (UpdateMoleFraction, one dispersion
//     coefficient or one per component with the drift correction of
//     UpdateDispersionDrift), with the upwind, WENO and WENO-scaled face values
//     (UpdateMoleFractionFace*, including RescaleInteriorMoleFractionFaces),
//   * the loading balances (UpdateAdsorbedConcentration) with the first-order
//     LDF rate and the extended dual-site Langmuir (concentration form),
//     Arrhenius-Sips and inert isotherms,
// at the interior cells. Their arithmetic is copied operation for operation,
// so the double instantiation reproduces the engine's residual bit for bit
// (AdSlice::Residual<double> against UpdateResiduals; see
// test_ad_slice.cpp). The columns are every unknown the slice rows read
// (P, C, u, the fluid and solid temperatures, y, q, and their time
// derivatives through c_j). Everything else the slice rows read is captured
// from the state and held fixed: the dispersion and mass-transfer
// coefficients and the geometry. Other residual functions compute those
// fixed inputs, outside the slice; a full templating would make them dual
// too. The energy balances and the momentum balance are not slice rows.
//
// AdSlice::Residual<S> evaluates the slice rows for any scalar S with the
// operations of ad::Dual (double, ad::Dual<N>, Eigen's AutoDiffScalar with
// the helpers val / max / min / clamp found by argument-dependent lookup).

#include "adsim/math/ad.h"
#include "adsim/math/constants.h"
#include "adsim/solver/ida_settings.h"

#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace adsim {

  class UserData;

  namespace ad_slice {

    using ad::val;
    using ad::max;
    using ad::min;
    using ad::clamp;
    using std::exp;
    using std::log;
    using std::tanh;
    using std::atan;

    constexpr double kR = constants::kIdealGasConstant;

    // detail::DenomFloor
    template <class S>
    inline S DenomFloor(const S& x, double floor) { return (x > floor) ? x : S(floor); }

    // detail::UpwindWeight
    template <class S>
    inline S UpwindWeight(const S& u) {
      const S x = u / constants::kUpwindSmoothingVelocity;
      if (x >= 20.0) return S(1.0);
      if (x <= -20.0) return S(0.0);
      return 0.5 * (1.0 + tanh(x));
    }

    // UpwindFace (adsorbent_equations.cpp)
    template <class S, class Left, class Right>
    inline S UpwindFace(const S& u, Left left, Right right) {
      const S w = UpwindWeight(u);
      if (w == 1.0) return left();
      if (w == 0.0) return right();
      return w * left() + (1.0 - w) * right();
    }

    // BoundFace: clamp to [min(0, y_a, y_b), max(1, y_a, y_b)].
    template <class S>
    inline S BoundFace(const S& y_f, const S& y_a, const S& y_b) {
      return clamp(y_f, min(min(S(0.0), y_a), y_b), max(max(S(1.0), y_a), y_b));
    }

    // WenoFace (third-order WENO, optional scaled epsilon)
    template <class S>
    inline S WenoFace(const S& y_cu, const S& y_c, const S& y_cd,
                      double dx_cu, double dx_c, double dx_cd, bool cu_lumped,
                      double eps_rel = 0.0) {
      constexpr double kEps = 1e-12;
      S eps = S(kEps);
      if (eps_rel > 0.0) {
        const S hi = max(max(y_cu, y_c), y_cd);
        const S lo = min(min(y_cu, y_c), y_cd);
        const S s = max(S(0.0), min(hi, S(1.0 - lo)));
        eps = kEps + eps_rel * s * s;
      }
      const double h_up = cu_lumped ? 0.5 * dx_c : 0.5 * (dx_cu + dx_c);
      const double h_dn = 0.5 * (dx_c + dx_cd);
      const S s_up = (y_c - y_cu) / h_up;
      const S s_dn = (y_cd - y_c) / h_dn;
      const S cand_up = y_c + 0.5 * dx_c * s_up;
      const S cand_dn = y_c + 0.5 * dx_c * s_dn;
      const S beta_up = (s_up * dx_c) * (s_up * dx_c);
      const S beta_dn = (s_dn * dx_c) * (s_dn * dx_c);
      const S alpha_up = (1.0 / 3.0) / ((beta_up + eps) * (beta_up + eps));
      const S alpha_dn = (2.0 / 3.0) / ((beta_dn + eps) * (beta_dn + eps));
      return (alpha_up * cand_up + alpha_dn * cand_dn) / (alpha_up + alpha_dn);
    }

    // safe_pow (isotherm.cpp): exp(e log(max(base, 1e-300)))
    template <class S, class E>
    inline S SafePow(const S& base, const E& exponent) {
      return exp(exponent * log(max(base, 1e-300)));
    }

    // SipsTraceTerm (isotherm.cpp)
    constexpr double kSipsTraceY0 = 1e-5;
    template <class S>
    inline S SipsTraceTerm(const S& bP, const S& y, const S& s) {
      if (y >= kSipsTraceY0) return SafePow(S(bP * y), s);
      if (s >= 2.0) return y > 0.0 ? SafePow(S(bP * y), s) : S(0.0);
      const S z0 = SafePow(S(bP * kSipsTraceY0), s);
      const S t = y / kSipsTraceY0;
      if (y >= 0.0) return z0 * t * ((2.0 - s) - (1.0 - s) * t);
      return z0 * (2.0 - s) * tanh(t);
    }

    // IdealGasEOS, with the operation order of equation_of_state.h.
    struct IdealGas {
      template <class P, class T> static auto Concentration(const P& p, const T& t) { return p / (kR * t); }
      template <class P, class T, class Y> static auto ConcentrationOf(const P& p, const T& t, const Y& y) { return p * y / (kR * t); }
      template <class X, class P> static auto ApplyDlnCdP(const X& x, const P& p) { return x / p; }
      template <class X, class T> static auto ApplyMinusDlnCdT(const X& x, const T& t) { return x / t; }
      template <class T, class P, class Src> static auto SourceOverConcentration(const T& t, const P& p, double dx, const Src& s) {
        return kR * t * dx * s / p;
      }
      template <class Pc, class Tc, class Pf, class Tf, class U>
      static auto ConvectiveFlux(const Pc& pc, const Tc& tc, const Pf& pf, const Tf& tf, const U& u) {
        return (tc / pc) * (pf * u / tf);
      }
      template <class Pc, class Tc, class Pf, class Tf, class Y, class U>
      static auto ConvectiveFlux(const Pc& pc, const Tc& tc, const Pf& pf, const Tf& tf, const Y& y, const U& u) {
        return tc / pc * (y * pf * u / tf);
      }
      template <class Pc, class Tc, class Pf, class Tf, class Dy>
      static auto DispersiveFlux(const Pc& pc, const Tc& tc, const Pf& pf, const Tf& tf,
                                 double a, double k, double h, const Dy& dy) {
        return ((a * tc * k) / (pc * h)) * (pf / tf * dy);
      }
      template <class Pc, class Tc, class Pf, class Tf, class J>
      static auto DispersiveFluxJ(const Pc& pc, const Tc& tc, const Pf& pf, const Tf& tf, double h, const J& j_f) {
        return (tc / (pc * h)) * (pf / tf) * j_f;
      }
    };

  } // namespace ad_slice

  // The slice over one run's state layout (the banded state vector of the
  // solver: cell-major, the registered equations within a cell, inactive
  // entries skipped; see BandedJacobian::Initialise).
  class AdSlice {
  public:
    // Builds the layout from udata.state. Throws std::runtime_error, naming
    // the feature, when the deck uses something outside the slice (a liquid,
    // the Maxwell-Stefan dispersion closure, van Leer faces, reactions,
    // condensation, slow sites, another isotherm or rate law, IAST).
    explicit AdSlice(UserData& udata);

    std::ptrdiff_t Size() const { return n_; }
    // The state entries whose residual rows the slice owns.
    const std::vector<std::ptrdiff_t>& Rows() const { return rows_; }
    // The short name of the variable of state entry j ("P", "C", "u", "y<k>",
    // "q<slot>", or "other") and its cell.
    std::string NameOf(std::ptrdiff_t j) const;
    int CellOf(std::ptrdiff_t j) const { return cell_[j]; }

    // Copies the fields the slice holds fixed, and the base values of every
    // field it reads, from udata.state. Call after a residual evaluation at
    // the state of interest (the fields are then consistent with it).
    void Capture();

    // The slice rows of F(y, yp) (entries of res outside Rows() are left
    // alone). y, yp and res have Size() entries.
    template <class S>
    void Residual(const S* y, const S* yp, S* res);

  private:
    UserData& udata_;
    std::ptrdiff_t n_ = 0;
    int cells_ = 0;        // cells including the two ghosts (N)
    int faces_ = 0;        // face values (N - 1)
    int velocity_size_ = 0;
    int n_comp_ = 0;
    std::vector<std::string> components_;  // fluid order
    AdvectionScheme scheme_ = AdvectionScheme::Upwind;
    bool has_conc_ = false;

    // Field ids of the banded layout: C, P, u, the fluid and solid
    // temperatures, then y_k, then the q slots; kOther (the wall temperature)
    // is an unknown no slice row reads.
    enum : int { kOther = -2, kC = 0, kP = 1, kU = 2, kT = 3, kTs = 4, kY0 = 5 };
    bool ts_aliased_ = false;  // Ts is a copy of Tf (Equations::SolidTemperatureAliased)
    std::vector<int> var_field_;  // per state entry: field id or -1
    std::vector<int> cell_;
    std::vector<std::ptrdiff_t> rows_;

    // Loading slots (adsorbent, component).
    struct Slot {
      std::size_t ads = 0;
      std::string component;
      int k = -1;                 // component index
      std::vector<bool> active;   // interior cells with a loading residual
    };
    std::vector<Slot> slots_;
    // Per adsorbent id (dense index over the deck's adsorbents): the slot of
    // each component (-1: none), and the loading-rate slots in the order
    // Equations::GetLoadingRateTerms lists them.
    std::vector<std::size_t> ads_ids_;
    std::vector<std::vector<int>> slot_of_ads_comp_;
    std::vector<std::vector<int>> rate_term_slots_;
    // Per cell: (dense adsorbent index, bulk density).
    std::vector<std::vector<std::pair<int, double>>> cell_ads_;

    // Isotherm groups per adsorbent and layer range.
    struct IsoGroup {
      int ads = 0;                 // dense adsorbent index
      int kind = 0;                // 0 inert, 1 extended DSL (concentration), 2 Arrhenius-Sips
      int start = 0, end = -1;     // cell range (layer)
      std::vector<int> term_k;     // components of the shared denominator (param-map order)
      std::vector<std::vector<double>> par;  // per term: the parameters
      std::vector<int> out_k;      // components written (fluid order)
      std::vector<int> out_term;   // index into term_k
    };
    std::vector<IsoGroup> iso_groups_;

    // The order RescaleInteriorMoleFractionFaces visits the components.
    std::vector<int> face_order_;
    std::vector<bool> lumped_;     // IsLumpedCell per cell index 0..N
    int last_cell_ = 0;

    // Captured base values (doubles).
    std::vector<double> P0_, dP0_, C0_, u0_, T0_, dT0_, Ts0_, dTs0_, Dax_, dx_, et_, eb_;
    std::vector<std::vector<double>> y0_, dy0_;          // [k][n]
    // Per-component dispersion: the face coefficient of each component (the
    // DispersionFaceCoefficient of its D_ax,i) per face, and the closure.
    bool per_component_dispersion_ = false;
    bool drift_correction_ = false;
    int drift_faces_ = 0;
    std::vector<std::vector<double>> Kface_;             // [k][face]
    std::vector<std::vector<double>> q0_, dq0_, K_;      // [slot][n]
    std::vector<std::ptrdiff_t> index_of_;               // [cell * fields + field] -> state entry or -1
    int n_fields_ = 0;

  };

} // namespace adsim

#include "adsim/equations/ad_slice_impl.h"
