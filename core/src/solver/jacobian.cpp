#include "../pch.h"
#include "adsim/solver/jacobian.h"
#include "adsim/equations/reaction_kinds.h"
#include "adsim/objects/reaction.h"
#include "adsim/objects/user_data.h"

#include <ida/ida.h>
#include <nvector/nvector_serial.h>
#include <sunmatrix/sunmatrix_band.h>

#include <cmath>
#include <random>
#include <utility>

namespace adsim {

  namespace {

    // Short, deck-independent name for equation-type index `e` (registration
    // order in Equations::Initialise: C, P, Tf, Ts, Tw, u, y[k]..., q[a][k]...;
    // an isothermal run registers no Tf / Ts / Tw, so the fixed block is
    // matched by identity and the per-component block starts after it).
    std::string VariableName(const Equations& eqs, size_t e) {
      const auto& equations = eqs.GetEquations();
      // The wall liquid film is registered after every other field
      // (Equations::HasWallFilm): named by identity, outside the blocks below.
      if (e < equations.size() && equations[e] == &eqs.wall_liquid_film) return "Lw";
      // The liquid hold-up on the solid, after the wall film (HasLiquidHoldup).
      if (e < equations.size() && equations[e] == &eqs.liquid_holdup) return "L";
      const std::pair<const Equation*, const char*> fixed[] = {
        { &eqs.concentration, "C" }, { &eqs.pressure, "P" },
        { &eqs.fluid_temperature, "Tf" }, { &eqs.solid_temperature, "Ts" },
        { &eqs.wall_temperature, "Tw" }, { &eqs.velocity, "u" } };
      size_t n_fixed = 0;
      for (const auto* eq : equations)
        for (const auto& [ptr, name] : fixed)
          if (eq == ptr) ++n_fixed;
      if (e < equations.size())
        for (const auto& [ptr, name] : fixed)
          if (equations[e] == ptr) return name;
      const size_t n_components = eqs.mole_fraction.size();
      const size_t k = e - n_fixed;
      if (k < n_components) return "y" + std::to_string(k);
      const size_t q = k - n_components;
      return "q" + std::to_string(q / n_components) + "_" + std::to_string(q % n_components);
    }

    // DQ increment for column j: IDA's (idaLsBandDQJac, no constraints),
    //   sqrt(eps) max(|y|, |h y'|), floored at the error-weight scale
    //   1 / ewt = reltol |y| + abstol,
    // except for a pressure column (pressure = true), whose floor is the
    // pressure's absolute tolerance `pressure_floor` instead of 1 / ewt.
    //
    // With reltol = 1e-6 the 1 / ewt floor is what sets every increment: a
    // 1e-6 relative perturbation. For the pressure that is 0.1 Pa at 1 bar,
    // and the flow does not depend on the pressure itself but on pressure
    // DIFFERENCES between neighbouring cells, which on a fine grid or at a
    // low flow are far smaller than that (about 2e-3 Pa per cell in
    // Ward2022_Q50ccm on 320 cells). The momentum residuals are linear in the
    // pressures except at the boundary face of a pressure condition, whose
    // explicit Ergun root u - ErgunVelocity(2 (P_bc - P_1), A, B) bends on
    // the scale A^2 / (4 B), proportional to the cell width (0.02 Pa on 320
    // cells there). A 0.1 Pa difference quotient across that bend gives a
    // secant slope of half the true one (0.48 on 320 cells, 0.75 on 60), the
    // modified Newton iteration overshoots the end-cell pressure by about 2x
    // and diverges once the step size is not tiny, and the run stalls
    // ("too much work"). sqrt(eps) |P| (1.5e-3 Pa at 1 bar) resolves the
    // bend (secant slope 0.97 on 320 cells, 0.94 on 640). The residuals read
    // P through closed forms or through inner solves converged to round-off
    // (IAST, 1e-14), so a 1.5e-8 relative perturbation is still far above
    // their noise.
    inline sunrealtype Increment(sunrealtype yj, sunrealtype ypj, sunrealtype ewtj,
                                 sunrealtype hh, sunrealtype srur,
                                 bool pressure = false, sunrealtype pressure_floor = 0.0) {
      const sunrealtype floor = pressure ? pressure_floor : SUN_RCONST(1.0) / ewtj;
      sunrealtype inc = SUNMAX(srur * SUNMAX(SUNRabs(yj), SUNRabs(hh * ypj)), floor);
      if (!(inc > SUN_RCONST(0.0))) inc = SUN_RCONST(1.0) / ewtj;  // P = P' = 0 with no floor
      if (hh * ypj < SUN_RCONST(0.0)) { inc = -inc; }
      return (yj + inc) - yj;
    }

    bool& ReactionIncrementOn() {
      static bool on = true;
      return on;
    }

  } // namespace

  void BandedJacobian::SetReactionIncrementForTesting(bool on) { ReactionIncrementOn() = on; }

  const std::string& BandedJacobian::ComponentOf(int e) const {
    static const std::string none;
    return e >= 0 && e < static_cast<int>(var_components_.size()) ? var_components_[e] : none;
  }

  void BandedJacobian::MarkReactionColumns(UserData& udata) {
    reaction_column_.assign(n_, ReactionColumn::None);
    reaction_floor_.assign(n_, 0.0);
    num_reaction_columns_ = 0;
    const auto& state = udata.state;
    if (!ReactionIncrementOn() || !state.HasReactions()) return;
    const auto& dv = state.domain_vectors;
    const auto& P = state.pressure.var;
    const auto& T = state.fluid_temperature.var;
    // Per (mole-fraction variable, cell): the column's treatment and floor.
    std::vector<std::vector<ReactionColumn>> kind_of(n_vars_);
    std::vector<std::vector<double>> floor_of(n_vars_);
    for (const auto& field : state.reaction_fields) {
      const Reaction* r = udata.adsorbent_directory.Get(field->adsorbent).reaction_source_.Find(field->reaction);
      if (!r || !r->rate_) continue;
      for (int e = 0; e < n_vars_; ++e) {
        const std::string& c = var_components_[e];
        if (c.empty()) continue;
        const double m = r->rate_->MinExponent(c, r->nu_);
        if (!std::isfinite(m) && r->nu_.count(c) == 0) continue;  // the reaction does not involve c
        const ReactionColumn kind = m < 1.0 ? ReactionColumn::Singular : ReactionColumn::Participant;
        if (kind_of[e].empty()) {
          kind_of[e].assign(n_cells_, ReactionColumn::None);
          floor_of[e].assign(n_cells_, 0.0);
        }
        const int cells = std::min(n_cells_, static_cast<int>(dv.cell_adsorbents.size()));
        for (int n = 0; n < cells; ++n) {
          bool present = false;
          for (const auto& ca : dv.cell_adsorbents[n])
            if (ca.id == field->adsorbent) { present = true; break; }
          if (!present) continue;
          kind_of[e][n] = std::max(kind_of[e][n], kind);
          if (m < 0.0 && n < static_cast<int>(T.size()) && n < static_cast<int>(P.size()))
            floor_of[e][n] = std::max(floor_of[e][n],
                                      ActivityFloorMoleFraction(r->basis_, T[n], P[n], &state.equation_of_state));
        }
      }
    }
    // The loading columns of the adsorbed species: the same treatment, with
    // the coverage floor's loading as the floor of a negative power. A clean
    // bed starts at theta = 0, where a loading is as close to its clip as a
    // product mole fraction ahead of its front. An expression rate's
    // theta_free reads every capacity of the solid; it counts as power 1.
    const auto& equations = state.GetEquations();
    for (const auto& field : state.reaction_fields) {
      const auto& source = udata.adsorbent_directory.Get(field->adsorbent).reaction_source_;
      const Reaction* r = source.Find(field->reaction);
      if (!r || !r->rate_) continue;
      const auto* expr = dynamic_cast<const ExpressionRate*>(r->rate_.get());
      const bool free_coverage = expr && expr->UsesFreeCoverage();
      const auto ads_q = state.ads_concentration.find(field->adsorbent);
      if (ads_q == state.ads_concentration.end()) continue;
      for (const auto& [component, q_ref] : source.reference_capacity_) {
        const std::string key = AdsorbedKey(component);
        double m = r->rate_->MinExponent(key, r->nu_);
        if (!std::isfinite(m) && free_coverage) m = 1.0;
        if (!std::isfinite(m) && r->nu_.count(key) == 0) continue;
        const auto qc = ads_q->second.find(component);
        if (qc == ads_q->second.end()) continue;
        int e = -1;
        for (int k = 0; k < n_vars_ && k < static_cast<int>(equations.size()); ++k)
          if (equations[k] == &qc->second) { e = k; break; }
        if (e < 0) continue;  // not an unknown
        const ReactionColumn kind = m < 1.0 ? ReactionColumn::Singular : ReactionColumn::Participant;
        if (kind_of[e].empty()) {
          kind_of[e].assign(n_cells_, ReactionColumn::None);
          floor_of[e].assign(n_cells_, 0.0);
        }
        const double q_floor = m < 0.0 ? kMinCoverage * q_ref.Get() : 0.0;
        const int cells = std::min(n_cells_, static_cast<int>(dv.cell_adsorbents.size()));
        for (int n = 0; n < cells; ++n) {
          bool present = false;
          for (const auto& ca : dv.cell_adsorbents[n])
            if (ca.id == field->adsorbent) { present = true; break; }
          if (!present) continue;
          kind_of[e][n] = std::max(kind_of[e][n], kind);
          if (std::isfinite(q_floor)) floor_of[e][n] = std::max(floor_of[e][n], q_floor);
        }
      }
    }
    for (sunindextype j = 0; j < n_; ++j) {
      const auto& kinds = kind_of[var_[j]];
      if (kinds.empty() || kinds[cell_[j]] == ReactionColumn::None) continue;
      reaction_column_[j] = kinds[cell_[j]];
      reaction_floor_[j] = floor_of[var_[j]][cell_[j]];
      ++num_reaction_columns_;
    }
  }

  sunrealtype BandedJacobian::ColumnIncrement(sunindextype j, sunrealtype yj, sunrealtype ypj, sunrealtype ewtj,
                                              sunrealtype hh, sunrealtype srur) const {
    const sunrealtype inc = Increment(yj, ypj, ewtj, hh, srur, var_[j] == pressure_var_, pressure_abstol_);
    if (reaction_column_.empty() || reaction_column_[j] == ReactionColumn::None) return inc;
    if (reaction_column_[j] == ReactionColumn::Singular) {
      const sunrealtype rel = kReactionRelIncrement * SUNMAX(yj, static_cast<sunrealtype>(reaction_floor_[j]));
      if (rel > SUN_RCONST(0.0) && rel < SUNRabs(inc)) return (yj + rel) - yj;
    }
    // Away from zero: a decreasing mole fraction (h y' < 0) below the
    // increment would be perturbed into the clipped region y < 0.
    if (inc < SUN_RCONST(0.0) && yj + inc < SUN_RCONST(0.0)) return (yj - inc) - yj;
    return inc;
  }

  sunrealtype BandedJacobian::IncrementOf(sunindextype j, sunrealtype yj, sunrealtype ypj, sunrealtype ewtj,
                                          sunrealtype hh) const {
    return ColumnIncrement(j, yj, ypj, ewtj, hh, SUNRsqrt(SUN_UNIT_ROUNDOFF));
  }

  BandedJacobian::~BandedJacobian() {
    if (ewt_) N_VDestroy(ewt_);
    for (N_Vector v : probe_vecs_) N_VDestroy(v);
    if (check_matrix_) SUNMatDestroy(check_matrix_);
    if (centred_minus_) N_VDestroy(centred_minus_);
  }

  void BandedJacobian::Initialise(void* ida_mem, const Equations& eqs, SUNContext ctx,
                                  sunindextype mu, sunindextype ml, JacobianMode mode,
                                  bool record_pattern, sunindextype scan_mu, sunindextype scan_ml) {
    ida_mem_ = ida_mem;
    mode_ = mode;
    mu_ = mu;
    ml_ = ml;
    scan_mu_ = scan_mu < mu ? mu : scan_mu;
    scan_ml_ = scan_ml < ml ? ml : scan_ml;
    num_out_of_band_ = 0;
    record_pattern_ = record_pattern;
    num_res_evals_ = 0;
    num_centred_extra_res_evals_ = 0;
    num_audits_ = 0;
    num_failure_audits_ = 0;
    last_conv_fails_ = 0;
    num_misses_ = 0;
    learn_once_ = false;
    pattern_counts_.clear();

    // Banded layout: same loop order as Equations::PackBanded.
    const auto& equations = eqs.GetEquations();
    const auto* void_mask = &eqs.domain_vectors.is_void_cell;
    size_t max_size = 0;
    for (const auto* eq : equations) max_size = std::max(max_size, eq->Size());

    n_vars_ = static_cast<int>(equations.size());
    n_cells_ = static_cast<int>(max_size);
    var_.clear();
    cell_.clear();
    index_of_.assign(static_cast<size_t>(n_cells_) * n_vars_, -1);
    for (int cell = 0; cell < n_cells_; ++cell) {
      for (int e = 0; e < n_vars_; ++e) {
        if (!equations[e]->IsActiveAt(cell, void_mask)) continue;
        index_of_[static_cast<size_t>(cell) * n_vars_ + e] = static_cast<sunindextype>(var_.size());
        var_.push_back(e);
        cell_.push_back(cell);
      }
    }
    n_ = static_cast<sunindextype>(var_.size());

    var_names_.clear();
    for (int e = 0; e < n_vars_; ++e)
      var_names_.push_back(VariableName(eqs, e));
    var_components_.assign(n_vars_, std::string{});
    for (const auto& [component, eq] : eqs.mole_fraction)
      for (int e = 0; e < n_vars_; ++e)
        if (equations[e] == &eq) var_components_[e] = component;
    reaction_column_.clear();
    reaction_floor_.clear();
    num_reaction_columns_ = 0;
    velocity_var_ = -1;
    pressure_var_ = -1;
    for (int e = 0; e < n_vars_; ++e) {
      if (equations[e] == &eqs.velocity) velocity_var_ = e;
      if (equations[e] == &eqs.pressure) pressure_var_ = e;
    }
    pressure_abstol_ = eqs.pressure.abstol;

    if (ewt_) N_VDestroy(ewt_);
    ewt_ = N_VNew_Serial(n_, ctx);
    for (N_Vector v : probe_vecs_) N_VDestroy(v);
    probe_vecs_.clear();
    if (mode_ != JacobianMode::BandDQ)
      for (int k = 0; k < 3; ++k) probe_vecs_.push_back(N_VNew_Serial(n_, ctx));
    if (check_matrix_) SUNMatDestroy(check_matrix_);
    check_matrix_ = nullptr;
    if (centred_minus_) N_VDestroy(centred_minus_);
    centred_minus_ = mode_ == JacobianMode::ColouredCentred ? N_VNew_Serial(n_, ctx) : nullptr;
    num_check_mismatches_ = 0;
    max_check_rel_ = 0.0;
    check_report_.clear();
    if (mode_ == JacobianMode::ColouredCheck) {
      // Same storage bandwidth IDA's matrix gets from SUNBandMatrix(n, mu, ml).
      check_matrix_ = SUNBandMatrix(n_, mu_, ml_, ctx);
    }

    InitialiseBand();
  }

  void BandedJacobian::InitialiseBand() {
    // IDA's column groups: stride mu + ml + 1 (over the scanned reach).
    const sunindextype width = scan_mu_ + scan_ml_ + 1;
    band_groups_.assign(SUNMIN(width, n_), {});
    for (sunindextype g = 0; g < static_cast<sunindextype>(band_groups_.size()); ++g)
      for (sunindextype j = g; j < n_; j += width) band_groups_[g].push_back(j);

    // Largest cell offset reachable inside the band, for the interior table.
    max_offset_ = 0;
    for (sunindextype j = 0; j < n_; ++j) {
      max_offset_ = std::max(max_offset_, cell_[SUNMIN(j + ml_, n_ - 1)] - cell_[j]);
      max_offset_ = std::max(max_offset_, cell_[j] - cell_[SUNMAX(0, j - mu_)]);
    }
    n_offsets_ = 2 * max_offset_ + 1;
    interior_.assign(static_cast<size_t>(n_vars_) * n_vars_ * n_offsets_, 0);
    boundary_.assign(n_, {});
    for (sunindextype j = 0; j < n_; ++j)
      if (IsBoundaryColumn(j)) boundary_[j].assign(mu_ + ml_ + 1, 0);

    row_ptr_.clear();
    rows_.clear();
    colour_groups_.clear();
    learn_budget_ = learn_once_ ? 1 : kLearnPerStep;  // covers IDACalcIC and the first step
    probe_pending_ = mode_ != JacobianMode::BandDQ && !learn_once_;
    evals_since_audit_ = 0;
  }

  void BandedJacobian::ResizeBand(sunindextype mu, sunindextype ml) {
    mu_ = SUNMIN(mu, scan_mu_);
    ml_ = SUNMIN(ml, scan_ml_);
    num_out_of_band_ = 0;
    if (check_matrix_) {
      SUNContext ctx = check_matrix_->sunctx;
      SUNMatDestroy(check_matrix_);
      check_matrix_ = SUNBandMatrix(n_, mu_, ml_, ctx);
    }
    InitialiseBand();
  }

  void BandedJacobian::SetLearnOnceForTesting(bool on) {
    learn_once_ = on;
    if (!on) return;
    learn_budget_ = 1;
    probe_pending_ = false;
  }

  void BandedJacobian::OnStepStart(int cycle_index) {
    if (mode_ != JacobianMode::BandDQ && cycle_index == 0 && !learn_once_) {
      learn_budget_ = kLearnPerStep;
      probe_pending_ = true;
    }
  }

  bool BandedJacobian::IsBoundaryColumn(sunindextype j) const {
    return cell_[j] < kBoundaryCells || cell_[j] >= n_cells_ - kBoundaryCells;
  }

  bool BandedJacobian::Learn(sunindextype j, sunindextype i) {
    const int d = cell_[i] - cell_[j];
    char* slot = &interior_[(static_cast<size_t>(var_[j]) * n_vars_ + var_[i]) * n_offsets_ + d + max_offset_];
    if (IsBoundaryColumn(j)) {
      if (*slot) return false;  // the interior pattern already covers it (see Recolour)
      slot = &boundary_[j][i - j + mu_];
    }
    if (*slot) return false;
    *slot = 1;
    return true;
  }

  void BandedJacobian::Recolour() {
    // Rows of each column under the current pattern, clipped to the band. A
    // boundary column reads its own learned rows plus the interior pattern of
    // its variable: its own rows come from one column's evaluations, which can
    // miss a coupling the translation-invariant pattern has seen along the
    // whole bed (the higher-order faces next to a ghost cell do).
    row_ptr_.assign(n_ + 1, 0);
    rows_.clear();
    for (sunindextype j = 0; j < n_; ++j) {
      const sunindextype lo = SUNMAX(0, j - mu_);
      const sunindextype hi = SUNMIN(j + ml_, n_ - 1);
      if (IsBoundaryColumn(j)) {
        const size_t base = static_cast<size_t>(var_[j]) * n_vars_ * n_offsets_;
        for (sunindextype i = lo; i <= hi; ++i) {
          const int d = cell_[i] - cell_[j];
          if (boundary_[j][i - j + mu_] ||
              interior_[base + static_cast<size_t>(var_[i]) * n_offsets_ + d + max_offset_])
            rows_.push_back(i);
        }
      } else {
        const size_t base = static_cast<size_t>(var_[j]) * n_vars_ * n_offsets_;
        for (int e = 0; e < n_vars_; ++e) {
          for (int d = -max_offset_; d <= max_offset_; ++d) {
            if (!interior_[base + static_cast<size_t>(e) * n_offsets_ + d + max_offset_]) continue;
            const int c = cell_[j] + d;
            if (c < 0 || c >= n_cells_) continue;
            const sunindextype i = index_of_[static_cast<size_t>(c) * n_vars_ + e];
            if (i >= lo && i <= hi) rows_.push_back(i);
          }
        }
      }
      row_ptr_[j + 1] = static_cast<sunindextype>(rows_.size());
    }

    // Greedy colouring: columns sharing a row must be perturbed separately.
    // Columns with no learned rows are never perturbed.
    std::vector<int> colour(n_, -1);
    std::vector<std::vector<sunindextype>> row_cols(n_);
    std::vector<sunindextype> stamp;  // stamp[c] == j  <=> colour c is taken for column j
    colour_groups_.clear();
    for (sunindextype j = 0; j < n_; ++j) {
      if (row_ptr_[j] == row_ptr_[j + 1]) continue;
      for (sunindextype k = row_ptr_[j]; k < row_ptr_[j + 1]; ++k)
        for (sunindextype other : row_cols[rows_[k]]) stamp[colour[other]] = j;
      int c = 0;
      while (c < static_cast<int>(stamp.size()) && stamp[c] == j) ++c;
      if (c == static_cast<int>(stamp.size())) {
        stamp.push_back(-1);
        colour_groups_.emplace_back();
      }
      colour[j] = c;
      colour_groups_[c].push_back(j);
      for (sunindextype k = row_ptr_[j]; k < row_ptr_[j + 1]; ++k) row_cols[rows_[k]].push_back(j);
    }
  }

  namespace {
    BandedJacobian::EvaluationObserver& EvaluationObserverForTesting() {
      static BandedJacobian::EvaluationObserver observer;
      return observer;
    }
  } // namespace

  void BandedJacobian::SetEvaluationObserverForTesting(EvaluationObserver observer) {
    EvaluationObserverForTesting() = std::move(observer);
  }

  int BandedJacobian::Evaluate(sunrealtype tt, sunrealtype c_j, N_Vector yy, N_Vector yp,
                               N_Vector rr, SUNMatrix Jac, UserData* udata,
                               N_Vector tmp1, N_Vector tmp2, N_Vector tmp3) {
    last_pass_coloured_ = false;
    const int retval = EvaluateMatrix(tt, c_j, yy, yp, rr, Jac, udata, tmp1, tmp2, tmp3);
    const auto& observer = EvaluationObserverForTesting();
    if (retval != 0 || !observer) return retval;

    // Testing only: the column increments EvaluateGroups used.
    sunrealtype hh = 0.0;
    IDAGetCurrentStep(ida_mem_, &hh);
    IDAGetErrWeights(ida_mem_, ewt_);
    const sunrealtype* ewt_data = N_VGetArrayPointer(ewt_);
    const sunrealtype* y_data = N_VGetArrayPointer(yy);
    const sunrealtype* yp_data = N_VGetArrayPointer(yp);
    const sunrealtype srur = SUNRsqrt(SUN_UNIT_ROUNDOFF);
    std::vector<sunrealtype> increments(n_);
    for (sunindextype j = 0; j < n_; ++j)
      increments[j] = ColumnIncrement(j, y_data[j], yp_data[j], ewt_data[j], hh, srur);
    EvaluationView view;
    view.kind = last_pass_coloured_ ? EvaluationView::Kind::Coloured : EvaluationView::Kind::Band;
    view.tt = tt;
    view.c_j = c_j;
    view.yy = yy;
    view.yp = yp;
    view.jac = Jac;
    view.mu = mu_;
    view.ml = ml_;
    view.increments = &increments;
    view.udata = udata;
    observer(view);
    return retval;
  }

  int BandedJacobian::EvaluateMatrix(sunrealtype tt, sunrealtype c_j, N_Vector yy, N_Vector yp,
                                     N_Vector rr, SUNMatrix Jac, UserData* udata,
                                     N_Vector tmp1, N_Vector tmp2, N_Vector tmp3) {
    if (reaction_column_.empty()) MarkReactionColumns(*udata);
    if (mode_ == JacobianMode::BandDQ) {
      return EvaluateGroups(band_groups_, Pass::Band, tt, c_j, yy, yp, rr, Jac, udata, tmp1, tmp2, tmp3);
    }

    if (probe_pending_) {
      probe_pending_ = false;
      ProbeGenericStates(tt, c_j, yy, yp, udata, tmp1, tmp2, tmp3);
    }

    // A Newton convergence failure since the previous Jacobian means the
    // iteration matrix was not good enough: rebuild this one from the full band.
    long conv_fails = 0;
    IDAGetNumNonlinSolvConvFails(ida_mem_, &conv_fails);
    const bool after_failure = conv_fails > last_conv_fails_;
    last_conv_fails_ = conv_fails;

    const bool learning = learn_budget_ > 0 || colour_groups_.empty();
    const bool audit = !learning && (after_failure || ++evals_since_audit_ >= kAuditInterval);
    if (audit && after_failure) ++num_failure_audits_;
    if (!learning && !audit) {
      last_pass_coloured_ = true;
      const int retval = EvaluateGroups(colour_groups_, Pass::Coloured, tt, c_j, yy, yp, rr, Jac, udata,
                                        tmp1, tmp2, tmp3);
      // ColouredCheck: compare with a band evaluation that only observes. It
      // must not learn (that would add the missed coupling to the pattern
      // without recolouring, so the coloured evaluation would keep missing it
      // and no audit would ever count it), count residual calls (they seed the
      // generic-state probes) or out-of-band couplings (they widen the band),
      // or fail the step, so the run is exactly the Coloured run.
      if (retval == 0 && mode_ == JacobianMode::ColouredCheck) {
        SUNMatZero(check_matrix_);
        const std::string residual_error = udata->residual_error_;
        if (EvaluateGroups(band_groups_, Pass::Check, tt, c_j, yy, yp, rr, check_matrix_, udata,
                           tmp1, tmp2, tmp3) != 0) {
          udata->residual_error_ = residual_error;
          return retval;
        }
        for (sunindextype j = 0; j < n_; ++j) {
          const sunindextype i1 = SUNMAX(0, j - mu_);
          const sunindextype i2 = SUNMIN(j + ml_, n_ - 1);
          for (sunindextype i = i1; i <= i2; ++i) {
            const sunrealtype a = SM_ELEMENT_B(Jac, i, j);
            const sunrealtype b = SM_ELEMENT_B(check_matrix_, i, j);
            if (a == b) continue;
            ++num_check_mismatches_;
            sunrealtype col_max = 0.0;
            for (sunindextype k = i1; k <= i2; ++k)
              col_max = SUNMAX(col_max, SUNRabs(SM_ELEMENT_B(check_matrix_, k, j)));
            const double rel = col_max > 0.0 ? SUNRabs(a - b) / col_max : 0.0;
            max_check_rel_ = SUNMAX(max_check_rel_, rel);
            if (rel > 1e-6) {
              char buf[256];
              std::snprintf(buf, sizeof(buf), "row %s@%d col %s@%d coloured=%.3e band=%.3e rel=%.2e",
                            var_names_[var_[i]].c_str(), cell_[i], var_names_[var_[j]].c_str(), cell_[j],
                            a, b, rel);
              if (check_report_.size() < 60) check_report_.push_back(buf);
            }
          }
        }
      }
      return retval;
    }

    // Band evaluation: learn the pattern from it, or audit the pattern.
    if (learn_budget_ > 0) --learn_budget_;
    if (audit) {
      ++num_audits_;
      evals_since_audit_ = 0;
    }
    const long misses_before = num_misses_;
    new_entries_ = 0;
    const int retval = EvaluateGroups(band_groups_, Pass::Band, tt, c_j, yy, yp, rr, Jac, udata,
                                      tmp1, tmp2, tmp3);
    if (audit) num_misses_ = misses_before + new_entries_;
    if (new_entries_ > 0 || colour_groups_.empty()) Recolour();
    return retval;
  }

  void BandedJacobian::ProbeGenericStates(sunrealtype tt, sunrealtype c_j, N_Vector yy, N_Vector yp,
                                         UserData* udata, N_Vector tmp1, N_Vector tmp2, N_Vector tmp3) {
    const int kVelocity = velocity_var_;    // equation index of the face velocity
    constexpr sunrealtype kRelJitter = 1e-2;
    constexpr sunrealtype kVelocityJitter = 0.05;  // [m/s], applied with random sign

    sunrealtype hh = 0.0;
    IDAGetCurrentStep(ida_mem_, &hh);
    IDAGetErrWeights(ida_mem_, ewt_);
    const sunrealtype* ewt_data = N_VGetArrayPointer(ewt_);
    const sunrealtype* y_data = N_VGetArrayPointer(yy);
    const sunrealtype* yp_data = N_VGetArrayPointer(yp);
    sunrealtype* ys = N_VGetArrayPointer(probe_vecs_[0]);
    sunrealtype* yps = N_VGetArrayPointer(probe_vecs_[1]);
    sunrealtype* rs = N_VGetArrayPointer(probe_vecs_[2]);
    sunrealtype* rtemp = N_VGetArrayPointer(tmp1);
    sunrealtype* ytemp = N_VGetArrayPointer(tmp2);
    sunrealtype* yptemp = N_VGetArrayPointer(tmp3);
    const sunrealtype srur = SUNRsqrt(SUN_UNIT_ROUNDOFF);

    std::mt19937_64 rng(0x5eed + num_res_evals_);
    std::uniform_real_distribution<sunrealtype> jitter(-1.0, 1.0);

    for (int s = 0; s < kProbeStates; ++s) {
      for (sunindextype j = 0; j < n_; ++j) {
        const sunrealtype abs_scale = SUN_RCONST(1.0) / ewt_data[j];
        if (var_[j] == kVelocity) {
          ys[j] = y_data[j] + (SUNRabs(y_data[j]) + kVelocityJitter) * jitter(rng);
        } else {
          ys[j] = y_data[j] + (kRelJitter * SUNRabs(y_data[j]) + abs_scale) * jitter(rng);
        }
        yps[j] = yp_data[j] + (kRelJitter * SUNRabs(yp_data[j]) + abs_scale) * jitter(rng);
      }

      // Residual evaluation at an arbitrary state may fail; such a probe is
      // simply skipped (the learning windows and audits still apply).
      try {
        if (UpdateResiduals(tt, probe_vecs_[0], probe_vecs_[1], probe_vecs_[2], udata) != 0) continue;
        ++num_res_evals_;
        std::copy(ys, ys + n_, ytemp);
        std::copy(yps, yps + n_, yptemp);
        for (const auto& group : band_groups_) {
          for (sunindextype j : group) {
            const sunrealtype inc = Increment(ys[j], yps[j], ewt_data[j], hh, srur, var_[j] == pressure_var_, pressure_abstol_);
            ytemp[j] += inc;
            yptemp[j] += c_j * inc;
          }
          if (UpdateResiduals(tt, tmp2, tmp3, tmp1, udata) != 0) break;
          ++num_res_evals_;
          for (sunindextype j : group) {
            ytemp[j] = ys[j];
            yptemp[j] = yps[j];
            const sunindextype i1 = SUNMAX(0, j - scan_mu_);
            const sunindextype i2 = SUNMIN(j + scan_ml_, n_ - 1);
            for (sunindextype i = i1; i <= i2; ++i) {
              if (std::isnan(rs[i])) continue;
              const sunrealtype diff = rtemp[i] - rs[i];
              if (diff == SUN_RCONST(0.0)) continue;  // NaN != 0 counts as a coupling
              if (i < j - mu_ || i > j + ml_) { ++num_out_of_band_; continue; }
              Learn(j, i);
            }
          }
        }
      } catch (...) {
        continue;
      }
    }
    Recolour();
  }

  int BandedJacobian::EvaluateGroups(const std::vector<std::vector<sunindextype>>& groups, Pass pass,
                                     sunrealtype tt, sunrealtype c_j, N_Vector yy, N_Vector yp, N_Vector rr,
                                     SUNMatrix Jac, UserData* udata,
                                     N_Vector tmp1, N_Vector tmp2, N_Vector tmp3) {
    sunrealtype hh = 0.0;
    IDAGetCurrentStep(ida_mem_, &hh);
    IDAGetErrWeights(ida_mem_, ewt_);

    N_Vector rtemp = tmp1;
    N_Vector ytemp = tmp2;
    N_Vector yptemp = tmp3;

    const sunrealtype* ewt_data = N_VGetArrayPointer(ewt_);
    const sunrealtype* r_data = N_VGetArrayPointer(rr);
    const sunrealtype* y_data = N_VGetArrayPointer(yy);
    const sunrealtype* yp_data = N_VGetArrayPointer(yp);
    sunrealtype* rtemp_data = N_VGetArrayPointer(rtemp);
    sunrealtype* ytemp_data = N_VGetArrayPointer(ytemp);
    sunrealtype* yptemp_data = N_VGetArrayPointer(yptemp);

    N_VScale(SUN_RCONST(1.0), yy, ytemp);
    N_VScale(SUN_RCONST(1.0), yp, yptemp);

    const sunrealtype srur = SUNRsqrt(SUN_UNIT_ROUNDOFF);
    const bool band = pass != Pass::Coloured;
    const bool observe = pass != Pass::Check;  // a check leaves every counter and the pattern alone
    const bool learn = pass == Pass::Band && mode_ != JacobianMode::BandDQ;
    // ColouredCentred: F(y - h) of the group as well (not for the Check
    // pass, which only ColouredCheck runs).
    const bool centred = centred_minus_ && pass != Pass::Check;
    const sunrealtype* rminus_data = centred ? N_VGetArrayPointer(centred_minus_) : nullptr;
    // A reaction column whose y - h would cross zero stays one-sided (see
    // ColouredCentred in jacobian.h).
    auto one_sided = [&](sunindextype j, sunrealtype inc) {
      if (reaction_column_.empty() || reaction_column_[j] == ReactionColumn::None) return false;
      const sunrealtype y_minus = y_data[j] - inc;
      return (y_data[j] >= SUN_RCONST(0.0)) != (y_minus >= SUN_RCONST(0.0));
    };
    int retval = 0;

    for (const auto& group : groups) {
      if (centred) {
        for (sunindextype j : group) {
          const sunrealtype inc = ColumnIncrement(j, y_data[j], yp_data[j], ewt_data[j], hh, srur);
          if (one_sided(j, inc)) continue;
          ytemp_data[j] -= inc;
          yptemp_data[j] -= c_j * inc;
        }
        retval = UpdateResiduals(tt, ytemp, yptemp, centred_minus_, udata);
        if (observe) { ++num_res_evals_; ++num_centred_extra_res_evals_; }
        if (retval != 0) break;
        for (sunindextype j : group) {
          ytemp_data[j] = y_data[j];
          yptemp_data[j] = yp_data[j];
        }
      }
      for (sunindextype j : group) {
        const sunrealtype inc = ColumnIncrement(j, y_data[j], yp_data[j], ewt_data[j], hh, srur);
        ytemp_data[j] += inc;
        yptemp_data[j] += c_j * inc;
      }

      retval = UpdateResiduals(tt, ytemp, yptemp, rtemp, udata);
      if (observe) ++num_res_evals_;
      if (retval != 0) break;

      for (sunindextype j : group) {
        ytemp_data[j] = y_data[j];
        yptemp_data[j] = yp_data[j];
        const sunrealtype inc = ColumnIncrement(j, y_data[j], yp_data[j], ewt_data[j], hh, srur);
        sunrealtype inc_inv = SUN_RCONST(1.0) / inc;
        // Centred: (F(y + h) - F(y - h)) / 2h; one-sided: (F(y + h) - F(y)) / h.
        const sunrealtype* r_base = r_data;
        if (centred && !one_sided(j, inc)) {
          inc_inv = SUN_RCONST(1.0) / (inc + inc);
          r_base = rminus_data;
        }
        sunrealtype* col_j = SUNBandMatrix_Column(Jac, j);

        if (band) {
          const sunindextype i1 = SUNMAX(0, j - scan_mu_);
          const sunindextype i2 = SUNMIN(j + scan_ml_, n_ - 1);
          for (sunindextype i = i1; i <= i2; ++i) {
            const sunrealtype value = inc_inv * (rtemp_data[i] - r_base[i]);
            if (i < j - mu_ || i > j + ml_) {
              // Outside the matrix: cannot be stored, only counted.
              if (observe && value != SUN_RCONST(0.0)) ++num_out_of_band_;
              continue;
            }
            SM_COLUMN_ELEMENT_B(col_j, i, j) = value;
            if (value == SUN_RCONST(0.0)) continue;
            if (learn && Learn(j, i)) ++new_entries_;
            if (observe && record_pattern_)
              ++pattern_counts_[{ var_names_[var_[i]], var_names_[var_[j]], cell_[i] - cell_[j] }];
          }
        } else {
          for (sunindextype k = row_ptr_[j]; k < row_ptr_[j + 1]; ++k) {
            const sunindextype i = rows_[k];
            SM_COLUMN_ELEMENT_B(col_j, i, j) = inc_inv * (rtemp_data[i] - r_base[i]);
          }
        }
      }
    }
    return retval;
  }

  bool BandedJacobian::ProbeBandwidth(const Equations& eqs, UserData* udata, SUNContext ctx,
                                      N_Vector y, N_Vector yp, N_Vector abstol, sunindextype reach,
                                      sunindextype& mu, sunindextype& ml) {
    const sunindextype n = N_VGetLength(y);
    if (n <= 0 || reach <= 0) return false;

    // Variable index of each state entry (same loop order as PackBanded), to
    // jitter the face velocity with its own absolute scale.
    const auto& equations = eqs.GetEquations();
    const auto* void_mask = &eqs.domain_vectors.is_void_cell;
    size_t max_size = 0;
    for (const auto* eq : equations) max_size = std::max(max_size, eq->Size());
    std::vector<bool> is_velocity;
    is_velocity.reserve(n);
    for (size_t cell = 0; cell < max_size; ++cell)
      for (const auto* eq : equations)
        if (eq->IsActiveAt(cell, void_mask)) is_velocity.push_back(eq == &eqs.velocity);
    if (static_cast<sunindextype>(is_velocity.size()) != n) return false;

    N_Vector vs = N_VNew_Serial(n, ctx), vps = N_VNew_Serial(n, ctx), r0 = N_VNew_Serial(n, ctx);
    N_Vector ytemp = N_VNew_Serial(n, ctx), yptemp = N_VNew_Serial(n, ctx), rtemp = N_VNew_Serial(n, ctx);
    const sunrealtype* y_data = N_VGetArrayPointer(y);
    const sunrealtype* yp_data = N_VGetArrayPointer(yp);
    const sunrealtype* atol = N_VGetArrayPointer(abstol);
    sunrealtype* ys = N_VGetArrayPointer(vs);
    sunrealtype* yps = N_VGetArrayPointer(vps);
    sunrealtype* rs = N_VGetArrayPointer(r0);
    sunrealtype* yt = N_VGetArrayPointer(ytemp);
    sunrealtype* ypt = N_VGetArrayPointer(yptemp);
    sunrealtype* rt = N_VGetArrayPointer(rtemp);
    const sunrealtype srur = SUNRsqrt(SUN_UNIT_ROUNDOFF);
    constexpr sunrealtype kRelJitter = 1e-2;
    constexpr sunrealtype kVelocityJitter = 0.05;  // [m/s]
    std::mt19937_64 rng(0x5eed);
    std::uniform_real_distribution<sunrealtype> jitter(-1.0, 1.0);

    const sunindextype width = 2 * reach + 1;
    sunindextype mu_meas = 0, ml_meas = 0;
    bool any = false;
    for (int s = 0; s <= kProbeStates; ++s) {
      for (sunindextype j = 0; j < n; ++j) {
        if (s == 0) { ys[j] = y_data[j]; yps[j] = yp_data[j]; continue; }
        if (is_velocity[j]) ys[j] = y_data[j] + (SUNRabs(y_data[j]) + kVelocityJitter) * jitter(rng);
        else ys[j] = y_data[j] + (kRelJitter * SUNRabs(y_data[j]) + atol[j]) * jitter(rng);
        yps[j] = yp_data[j] + (kRelJitter * SUNRabs(yp_data[j]) + atol[j]) * jitter(rng);
      }
      try {
        if (UpdateResiduals(0.0, vs, vps, r0, udata) != 0) continue;
        std::copy(ys, ys + n, yt);
        std::copy(yps, yps + n, ypt);
        for (sunindextype g = 0; g < SUNMIN(width, n); ++g) {
          for (sunindextype j = g; j < n; j += width) {
            const sunrealtype inc = SUNMAX(srur * SUNRabs(ys[j]), atol[j]);
            yt[j] += inc;
            ypt[j] += inc;
          }
          if (UpdateResiduals(0.0, ytemp, yptemp, rtemp, udata) != 0) break;
          any = true;
          for (sunindextype j = g; j < n; j += width) {
            yt[j] = ys[j];
            ypt[j] = yps[j];
            const sunindextype i1 = SUNMAX(0, j - reach);
            const sunindextype i2 = SUNMIN(j + reach, n - 1);
            for (sunindextype i = i1; i <= i2; ++i) {
              if (std::isnan(rs[i])) continue;
              if (rt[i] - rs[i] == SUN_RCONST(0.0)) continue;  // NaN counts as a coupling
              if (i < j) mu_meas = SUNMAX(mu_meas, j - i);
              else if (i > j) ml_meas = SUNMAX(ml_meas, i - j);
            }
          }
        }
      } catch (...) {
        continue;
      }
    }
    // Leave the state (and its independent fields) at the real initial point.
    try { UpdateResiduals(0.0, y, yp, rtemp, udata); } catch (...) {}
    udata->residual_error_.clear();
    for (N_Vector v : { vs, vps, r0, ytemp, yptemp, rtemp }) N_VDestroy(v);
    if (!any) return false;
    mu = mu_meas;
    ml = ml_meas;
    return true;
  }

  int BandedJacobianFn(sunrealtype tt, sunrealtype c_j, N_Vector yy, N_Vector yp,
                       N_Vector rr, SUNMatrix Jac, void* user_data,
                       N_Vector tmp1, N_Vector tmp2, N_Vector tmp3) {
    auto* udata = static_cast<UserData*>(user_data);
    return udata->jacobian_->Evaluate(tt, c_j, yy, yp, rr, Jac, udata, tmp1, tmp2, tmp3);
  }

} // end adsim namespace
