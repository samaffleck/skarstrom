#include "../pch.h"
#include "adsim/equations/ad_slice.h"
#include "adsim/equations/adsorbent_equations.h"
#include "adsim/equations/isotherm.h"
#include "adsim/equations/mass_transfer_model.h"
#include "adsim/objects/user_data.h"

#include <algorithm>
#include <stdexcept>

namespace adsim {

  namespace {
    [[noreturn]] void Unsupported(const std::string& what) {
      throw std::runtime_error("AdSlice: outside the slice: " + what);
    }

    template <class V>
    std::vector<double> CopyOr(const V& v, std::size_t n, double fill = 0.0) {
      std::vector<double> out(n, fill);
      for (std::size_t i = 0; i < n && i < v.size(); ++i) out[i] = v[i];
      return out;
    }
  } // namespace

  AdSlice::AdSlice(UserData& udata) : udata_(udata) {
    Equations& state = udata.state;
    if (state.equation_of_state.liquid) Unsupported("a liquid");
    per_component_dispersion_ = state.PerComponentDispersion();
    if (per_component_dispersion_) {
      const DispersionClosure closure = GetDispersionClosureForTesting();
      if (closure == DispersionClosure::kMaxwellStefan) Unsupported("the Maxwell-Stefan dispersion closure");
      drift_correction_ = closure == DispersionClosure::kRamshaw;
    }
    if (state.HasReactions()) Unsupported("reactions");
    if (state.HasWallFilm() || state.HasLiquidHoldup()) Unsupported("condensation");
    if (state.HasSlowSites()) Unsupported("slow sites");
    scheme_ = udata.settings.advection_scheme_;
    if (scheme_ == AdvectionScheme::VanLeer) Unsupported("van Leer faces");

    components_ = udata.fluid.components_;
    n_comp_ = static_cast<int>(components_.size());
    auto comp_index = [&](const std::string& c) {
      const auto it = std::find(components_.begin(), components_.end(), c);
      if (it == components_.end()) Unsupported("component " + c + " outside the fluid");
      return static_cast<int>(it - components_.begin());
    };

    // Adsorbents with loading unknowns, in id order, and their slots.
    for (const auto& [id, comps] : state.ads_concentration) ads_ids_.push_back(id);
    std::sort(ads_ids_.begin(), ads_ids_.end());
    auto dense = [&](std::size_t id) {
      const auto it = std::find(ads_ids_.begin(), ads_ids_.end(), id);
      return it == ads_ids_.end() ? -1 : static_cast<int>(it - ads_ids_.begin());
    };
    slot_of_ads_comp_.assign(ads_ids_.size(), std::vector<int>(n_comp_, -1));
    for (std::size_t a = 0; a < ads_ids_.size(); ++a) {
      const auto& source = udata.adsorbent_directory.Get(ads_ids_[a]).adsorption_source_;
      if (source.mixing_rule_ == MixingRule::IAST) Unsupported("IAST");
      if (source.HasActivity()) Unsupported("degradation activity");
      for (const auto& [c, m] : source.desorption_params_)
        if (!m.empty()) Unsupported("isotherm hysteresis");
      for (int k = 0; k < n_comp_; ++k) {
        const auto& comps = state.ads_concentration.at(ads_ids_[a]);
        if (comps.find(components_[k]) == comps.end()) continue;
        const auto mt = source.mass_transfer_models_.find(components_[k]);
        if (mt == source.mass_transfer_models_.end() || !mt->second ||
            mt->second->GetModelType() != MassTransferModelType::LDF)
          Unsupported("a rate law other than first-order LDF");
        Slot s;
        s.ads = ads_ids_[a];
        s.component = components_[k];
        s.k = k;
        slot_of_ads_comp_[a][k] = static_cast<int>(slots_.size());
        slots_.push_back(s);
      }
    }
    rate_term_slots_.assign(ads_ids_.size(), {});
    for (std::size_t a = 0; a < ads_ids_.size(); ++a) {
      for (const vec* term : state.GetLoadingRateTerms(ads_ids_[a])) {
        int found = -1;
        for (std::size_t s = 0; s < slots_.size(); ++s)
          if (&state.ads_concentration.at(slots_[s].ads).at(slots_[s].component).ddt_var == term)
            found = static_cast<int>(s);
        if (found < 0) Unsupported("a loading-rate term that is not a loading's time derivative");
        rate_term_slots_[a].push_back(found);
      }
    }

    // The banded layout (BandedJacobian::Initialise, Equations::PackBanded).
    const auto& equations = state.GetEquations();
    const auto* void_mask = &state.domain_vectors.is_void_cell;
    std::size_t max_size = 0;
    for (const auto* eq : equations) max_size = std::max(max_size, eq->Size());
    std::vector<int> field_of_eq(equations.size(), -1);
    n_fields_ = kY0 + n_comp_ + static_cast<int>(slots_.size());
    for (std::size_t e = 0; e < equations.size(); ++e) {
      const Equation* eq = equations[e];
      if (eq == &state.concentration) { field_of_eq[e] = kC; has_conc_ = true; continue; }
      if (eq == &state.pressure) { field_of_eq[e] = kP; continue; }
      if (eq == &state.velocity) { field_of_eq[e] = kU; continue; }
      if (eq == &state.fluid_temperature) { field_of_eq[e] = kT; continue; }
      if (eq == &state.solid_temperature) { field_of_eq[e] = kTs; continue; }
      if (eq == &state.wall_temperature) { field_of_eq[e] = kOther; continue; }
      for (int k = 0; k < n_comp_; ++k)
        if (eq == &state.mole_fraction.at(components_[k])) field_of_eq[e] = kY0 + k;
      for (std::size_t s = 0; s < slots_.size(); ++s)
        if (eq == &state.ads_concentration.at(slots_[s].ads).at(slots_[s].component))
          field_of_eq[e] = kY0 + n_comp_ + static_cast<int>(s);
      if (field_of_eq[e] == -1) Unsupported("an unknown of another balance");
    }
    cells_ = static_cast<int>(state.pressure.var.size());
    index_of_.assign(static_cast<std::size_t>(std::max<std::size_t>(max_size, cells_ + 1)) * n_fields_, -1);
    for (std::size_t cell = 0; cell < max_size; ++cell) {
      for (std::size_t e = 0; e < equations.size(); ++e) {
        if (!equations[e]->IsActiveAt(cell, void_mask)) continue;
        if (field_of_eq[e] >= 0)
          index_of_[cell * n_fields_ + field_of_eq[e]] = static_cast<std::ptrdiff_t>(var_field_.size());
        var_field_.push_back(field_of_eq[e]);
        cell_.push_back(static_cast<int>(cell));
      }
    }
    n_ = static_cast<std::ptrdiff_t>(var_field_.size());
    ts_aliased_ = state.SolidTemperatureAliased();

    faces_ = static_cast<int>(state.mole_fraction_face.at(components_.front()).var.size());
    velocity_size_ = static_cast<int>(state.velocity.var.size());
    last_cell_ = faces_;
    const auto& dv = state.domain_vectors;
    lumped_.assign(cells_ + 2, true);
    for (int c = 0; c < cells_ + 2; ++c)
      lumped_[c] = c <= 0 || c >= last_cell_ || dv.IsVoidCell(static_cast<std::size_t>(c));
    for (const auto& [comp, eq] : state.mole_fraction_face) face_order_.push_back(comp_index(comp));

    // Cells' adsorbents and the loading rows.
    cell_ads_.assign(cells_, {});
    for (int n = 0; n < cells_ && n < static_cast<int>(dv.cell_adsorbents.size()); ++n)
      for (const auto& ca : dv.cell_adsorbents[n]) {
        const int a = dense(ca.id);
        if (a < 0) Unsupported("an adsorbent without loadings");
        cell_ads_[n].emplace_back(a, ca.bulk_density);
      }
    for (auto& s : slots_) {
      s.active.assign(cells_, false);
      const auto* mask = state.GetAdsorbentMask(s.ads);
      for (int i = 1; i < cells_ - 1; ++i) {
        if (i < static_cast<int>(dv.is_void_cell.size()) && dv.is_void_cell[i]) continue;
        if (mask && !(*mask)[i]) continue;
        s.active[i] = true;
      }
    }

    // Isotherm groups (AdsorptionSource::UpdateIsothermAll), per layer.
    for (const auto& layer : udata.bed.layers_.layers_) {
      for (std::size_t a = 0; a < ads_ids_.size(); ++a) {
        if (layer.composition_.find(ads_ids_[a]) == layer.composition_.end()) continue;
        auto& source = udata.adsorbent_directory.Get(ads_ids_[a]).adsorption_source_;
        std::vector<std::pair<IIsotherm*, std::vector<int>>> groups;
        for (int k = 0; k < n_comp_; ++k) {
          IIsotherm* iso = source.GetIsotherm(components_[k]).get();
          auto it = std::find_if(groups.begin(), groups.end(), [iso](const auto& g) { return g.first == iso; });
          if (it == groups.end()) groups.emplace_back(iso, std::vector<int>{ k });
          else it->second.push_back(k);
        }
        for (auto& [iso, ks] : groups) {
          IsoGroup g;
          g.ads = static_cast<int>(a);
          g.start = layer.domain_.start_index;
          g.end = layer.domain_.end_index;
          g.out_k = ks;
          if (auto* inert = dynamic_cast<InertIsotherm*>(iso)) {
            (void)inert;
            g.kind = 0;
          } else if (auto* dsl = dynamic_cast<ExtendedDualSiteLangmuirIsotherm_Concentration*>(iso)) {
            g.kind = 1;
            for (int k : ks) dsl->params_[components_[k]];
            for (const auto& [c, p] : dsl->params_) {
              if (DslWaterFactors::Active(p)) Unsupported("dual-site Langmuir water factors");
              g.term_k.push_back(comp_index(c));
              g.par.push_back({ p.m1.Get(), p.b1.Get(), p.q1.Get(), p.m2.Get(), p.b2.Get(), p.q2.Get() });
            }
          } else if (auto* sips = dynamic_cast<ArrheniusSipsIsotherm*>(iso)) {
            g.kind = 2;
            for (int k : ks) sips->params_[components_[k]];
            for (const auto& [c, p] : sips->params_) {
              g.term_k.push_back(comp_index(c));
              g.par.push_back({ p.n_inf_a.Get(), p.n_inf_b.Get(), p.k_A.Get(), p.k_B.Get(),
                                p.c_ref.Get(), p.c_amp.Get(), p.c_beta.Get(), p.c_Tref.Get() });
            }
          } else {
            Unsupported("an isotherm other than inert, extended dual-site Langmuir (concentration) or Arrhenius-Sips");
          }
          if (g.term_k.size() > 16) Unsupported("more than 16 components in one isotherm");
          for (int k : ks) {
            const auto t = std::find(g.term_k.begin(), g.term_k.end(), k);
            g.out_term.push_back(static_cast<int>(t - g.term_k.begin()));
          }
          iso_groups_.push_back(std::move(g));
        }
      }
    }

    // The rows the slice owns: the interior cells of its balances.
    for (std::ptrdiff_t j = 0; j < n_; ++j) {
      const int f = var_field_[j];
      const int c = cell_[j];
      if (c < 1 || c > cells_ - 2 || f == kU || f == kT || f == kTs || f < 0) continue;
      if (f >= kY0 + n_comp_ && !slots_[f - kY0 - n_comp_].active[c]) continue;
      rows_.push_back(j);
    }
  }

  std::string AdSlice::NameOf(std::ptrdiff_t j) const {
    const int f = var_field_[j];
    if (f == kC) return "C";
    if (f == kP) return "P";
    if (f == kU) return "u";
    if (f == kT) return "T";
    if (f == kTs) return "Ts";
    if (f == kOther) return "Tw";
    if (f < kY0 + n_comp_) return "y" + std::to_string(f - kY0);
    if (f >= 0) return "q" + std::to_string(f - kY0 - n_comp_);
    return "other";
  }

  void AdSlice::Capture() {
    const Equations& state = udata_.state;
    const auto& dv = state.domain_vectors;
    const std::size_t N = static_cast<std::size_t>(cells_);
    P0_ = CopyOr(state.pressure.var, N);
    dP0_ = CopyOr(state.pressure.ddt_var, N);
    C0_ = CopyOr(state.concentration.var, N);
    u0_ = CopyOr(state.velocity.var, static_cast<std::size_t>(velocity_size_));
    T0_ = CopyOr(state.fluid_temperature.var, N);
    dT0_ = CopyOr(state.fluid_temperature.ddt_var, N);
    Ts0_ = CopyOr(state.solid_temperature.var, N);
    Dax_ = CopyOr(state.axial_dispersion_coefficient.var, N);
    dx_ = CopyOr(dv.cell_width, N + 2);
    et_ = CopyOr(dv.et, N);
    eb_ = CopyOr(dv.eb, N);
    if (per_component_dispersion_) {
      // DispersionFaceCoefficient (adsorbent_equations.cpp) of each D_ax,i.
      drift_faces_ = static_cast<int>(state.dispersion_drift.var.size());
      Kface_.assign(n_comp_, std::vector<double>(drift_faces_, 0.0));
      for (int k = 0; k < n_comp_; ++k) {
        const auto& D = state.component_axial_dispersion.at(components_[k]).var;
        const auto& eb = dv.eb;
        const auto& dx = dv.cell_width;
        for (int a = 0; a < drift_faces_; ++a) {
          const int b = a + 1;
          const double f = dx[b] / (dx[a] + dx[b]);
          const double d = 1 / ((1 - f) / D[a] + f / D[b]);
          double kf;
          if (eb[a] == eb[b]) kf = eb[a] * d;
          else if (!(d > 0.0)) kf = 0.0;
          else kf = ad_slice::FaceCoefficient(eb[a] * D[a], dx[a], eb[b] * D[b], dx[b]);
          Kface_[k][a] = kf;
        }
      }
    }
    y0_.assign(n_comp_, {});
    dy0_.assign(n_comp_, {});
    for (int k = 0; k < n_comp_; ++k) {
      const auto& eq = state.mole_fraction.at(components_[k]);
      y0_[k] = CopyOr(eq.var, N + 1);
      dy0_[k] = CopyOr(eq.ddt_var, N);
    }
    q0_.assign(slots_.size(), {});
    dq0_.assign(slots_.size(), {});
    K_.assign(slots_.size(), {});
    for (std::size_t s = 0; s < slots_.size(); ++s) {
      const auto& eq = state.ads_concentration.at(slots_[s].ads).at(slots_[s].component);
      q0_[s] = CopyOr(eq.var, N);
      dq0_[s] = CopyOr(eq.ddt_var, N);
      K_[s] = CopyOr(state.mass_transfer_coefficient.at(slots_[s].ads).at(slots_[s].component).var, N);
    }
  }

  // The instantiations the engine itself uses (tests and the AD benchmark).
  template void AdSlice::Residual<double>(const double*, const double*, double*);
  template void AdSlice::Residual<ad::Jet>(const ad::Jet*, const ad::Jet*, ad::Jet*);

} // namespace adsim
