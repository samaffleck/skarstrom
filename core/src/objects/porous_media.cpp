/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/solver/state.h"
#include "adsim/objects/porous_media.h"
#include "adsim/objects/fluid.h"
#include "adsim/objects/reactor.h"
#include "adsim/equations/isotherm.h"
#include "adsim/equations/isotherm_kinds.h"
#include "adsim/boundary_conditions/step.h"
#include <algorithm>
#include <cstring>
#include <iomanip>
#include "adsim/math/constants.h"


namespace adsim {

	Adsorbent::Adsorbent(const std::string& name) : name_(name) {}

	void Adsorbent::EvaluateExpressions(const EvalContext& ctx) {
		solid_density_.Evaluate(ctx);
		heat_capacity_.Evaluate(ctx);
		thermal_conductivity_.Evaluate(ctx);
		ep_.Evaluate(ctx);
		adsorption_source_.EvaluateExpressions(ctx);
		reaction_source_.EvaluateExpressions(ctx);
		pore_structure_.EvaluateExpressions(ctx);
		degradation_.EvaluateExpressions(ctx);
		// The activity a run starts from without a per-cell state.
		if (!ctx.audit) {
			std::map<std::string, double> a;
			for (const auto& [target, value] : degradation_.initial_activity_) a[target] = value.Get();
			adsorption_source_.SetUniformActivity(std::move(a));
		}
	}

	// ---- degradation activities ------------------------------------------------

	void AdsorptionSource::SetUniformActivity(std::map<std::string, double> activity) {
		activity_ = std::move(activity);
		has_uniform_activity_ = false;
		for (const auto& [t, a] : activity_)
			if (a != 1.0) has_uniform_activity_ = true;
	}

	bool AdsorptionSource::HasActivity(const State& run, AdsorbentID id) const {
		return has_uniform_activity_ || run.HasCellActivity(id);
	}

	double AdsorptionSource::Activity(const State& run, AdsorbentID id, const std::string& target, int cell) const {
		if (const std::vector<double>* cells = run.CellActivity(id, target)) {
			if (cell >= 0 && static_cast<size_t>(cell) < cells->size()) return (*cells)[cell];
		}
		auto it = activity_.find(target);
		return it == activity_.end() ? 1.0 : it->second;
	}

	double AdsorptionSource::CapacityFactor(const State& run, AdsorbentID id, const std::string& component, int cell) const {
		return Activity(run, id, kDegradationAllComponents, cell) * Activity(run, id, component, cell);
	}

	void AdsorptionSource::ScaleByActivity(const State& run, AdsorbentID id, const std::string& component,
	                                       int start_index, int end_index, std::vector<double>& q) const {
		if (!HasActivity(run, id)) return;
		const int last = std::min<int>(end_index, static_cast<int>(q.size()) - 1);
		for (int c = std::max(start_index, 0); c <= last; ++c) q[c] *= CapacityFactor(run, id, component, c);
	}

	void AdsorptionSource::Initialise(const Fluid& fluid) {
		// Purge entries for components the fluid does not contain (e.g. a library
		// adsorbent imported with extra components, or one that missed a
		// Bed::RemoveComponent). Competitive isotherms iterate all of params_ and
		// look each key up in the mole-fraction map, so a stale key would throw.
		const auto& components = fluid.components_;
		auto in_fluid = [&components](const std::string& c) {
			return std::find(components.begin(), components.end(), c) != components.end();
		};
		std::vector<std::string> stale;
		auto collect = [&](const std::string& c) {
			if (!in_fluid(c) && std::find(stale.begin(), stale.end(), c) == stale.end()) {
				stale.push_back(c);
			}
		};
		for (const auto& [c, type] : isotherm_map_) collect(c);
		for (const auto& [c, hoa] : heat_of_adsorption_) collect(c);
		for (const auto& [c, mode] : heat_of_adsorption_mode_) collect(c);
		for (const auto& [c, mtm] : mass_transfer_models_) collect(c);
		for (const auto& [type, isotherm] : isotherms_) {
			if (isotherm) for (const auto& c : isotherm->GetComponents()) collect(c);
		}
		for (const auto& c : stale) RemoveComponent(c);

		for (const std::string& component : fluid.components_) {
			auto it_hoa = heat_of_adsorption_.find(component);
			if (it_hoa == heat_of_adsorption_.end()) {
				heat_of_adsorption_[component] = 0.0;
			}
			heat_of_adsorption_mode_.try_emplace(component, HeatOfAdsorptionMode::Constant);

			auto it_mtc = mass_transfer_models_.find(component);
			if (it_mtc == mass_transfer_models_.end()) {
				mass_transfer_models_[component] = std::make_unique<LinearDrivingForce>();
			}
			// A dual-rate model's slow site takes the fast site's coefficient kind.
			if (auto* dual = dynamic_cast<DualRateLinearDrivingForce*>(mass_transfer_models_[component].get()))
				dual->SyncSlowSite();

			if (isotherm_map_.find(component) == isotherm_map_.end()) {
				SetIsothermType(component, IsothermType::INERT);
			}

			// Ensure each component only has 1 isotherm (the current one it is pointing to)
			auto isotherm_type = isotherm_map_[component];
			for (auto& [type, isotherm] : isotherms_) {
				if (type != isotherm_type) {
					isotherm->RemoveComponent(component);
				}
			}
		}
	}

	void AdsorptionSource::RemoveComponent(const std::string& component) {
		isotherm_map_.erase(component);
		heat_of_adsorption_.erase(component);
		heat_of_adsorption_mode_.erase(component);
		mass_transfer_models_.erase(component);
		desorption_params_.erase(component);
		isotherm_pressure_basis_.erase(component);
		for (auto& [type, isotherm] : isotherms_) {
			if (isotherm) isotherm->RemoveComponent(component);
		}
		// Drop isotherm objects that no component maps to any more (as AssignIsotherm does),
		// so a removed component leaves no empty isotherm behind.
		for (auto it = isotherms_.begin(); it != isotherms_.end();) {
			const IsothermType t = it->first;
			const bool used = std::any_of(isotherm_map_.begin(), isotherm_map_.end(),
			                              [t](const auto& m) { return m.second == t; });
			it = used ? std::next(it) : isotherms_.erase(it);
		}
	}

	void AdsorptionSource::SetIsothermType(const std::string& component, IsothermType isotherm_type) {
		if (isotherms_.find(isotherm_type) == isotherms_.end()) {
			isotherms_[isotherm_type] = CreateIsotherm(isotherm_type, component);
		}

		isotherm_map_[component] = isotherm_type;
	}

	void AdsorptionSource::AssignIsotherm(const std::vector<std::string>& components, IsothermType type) {
		if (components.empty()) return;
		for (const auto& c : components) {
			auto it = isotherm_map_.find(c);
			if (it == isotherm_map_.end() || it->second == type) continue;
			auto old = isotherms_.find(it->second);
			if (old != isotherms_.end() && old->second) old->second->RemoveComponent(c);
		}
		auto& iso = isotherms_[type];
		if (!iso) iso = CreateIsotherm(type, components.front());
		for (const auto& c : components) {
			EnsureIsothermComponent(iso.get(), c);
			isotherm_map_[c] = type;
			// Desorption parameters the new kind does not have are dropped.
			auto d = desorption_params_.find(c);
			if (d == desorption_params_.end()) continue;
			const auto fields = IsothermFields(iso.get(), c);
			for (auto p = d->second.begin(); p != d->second.end();) {
				const bool known = std::any_of(fields.begin(), fields.end(),
				                               [&](const auto& f) { return f.first == p->first; });
				p = known ? std::next(p) : d->second.erase(p);
			}
			if (d->second.empty()) desorption_params_.erase(d);
		}
		for (auto it = isotherms_.begin(); it != isotherms_.end();) {
			const IsothermType t = it->first;
			const bool used = std::any_of(isotherm_map_.begin(), isotherm_map_.end(),
			                              [t](const auto& m) { return m.second == t; });
			it = used ? std::next(it) : isotherms_.erase(it);
		}
	}

	void AdsorptionSource::AddIsotherm(const std::vector<std::string>& components, std::unique_ptr<IIsotherm> isotherm) {
		auto isotherm_type = isotherm->GetIsothermType();
		for (const auto& component : components) {
			isotherm_map_[component] = isotherm_type;
		}
		isotherms_[isotherm_type] = std::move(isotherm);
	}

  namespace {
    // The adsorbent's actual loadings, for the isotherm kinds that read
    // another component's loading (IsothermUpdateParams::q_map).
    const ComponentEquation* AdsorbedLoadings(const Equations& state, AdsorbentID ads_id) {
      auto it = state.ads_concentration.find(ads_id);
      return it == state.ads_concentration.end() ? nullptr : &it->second;
    }
  }  // namespace

  IIsotherm* AdsorptionSource::BranchIsotherm(const Equations& state, IIsotherm* iso) const {
    if (!iso || desorption_params_.empty()) return iso;
    const Step* step = state.CurrentStep();
    if (!step || step->isotherm_branch_ != IsothermBranch::Desorption) return iso;
    const std::vector<std::string> comps = iso->GetComponents();
    const bool any = std::any_of(comps.begin(), comps.end(), [&](const std::string& c) {
      auto d = desorption_params_.find(c);
      return d != desorption_params_.end() && !d->second.empty();
    });
    if (!any) return iso;
    // A copy of the whole isotherm object (a competitive kind shares it
    // between components), refreshed from the stored parameters at every
    // call so a value set between runs is always used.
    const IsothermType type = iso->GetIsothermType();
    auto& copy = desorption_isotherms_[type];
    if (!copy) copy = CreateIsotherm(type, comps.front());
    for (const auto& c : comps) {
      EnsureIsothermComponent(copy.get(), c);
      const auto from = IsothermFields(iso, c);
      const auto to = IsothermFields(copy.get(), c);
      for (size_t i = 0; i < from.size() && i < to.size(); ++i) to[i].second->Get() = from[i].second->Get();
      auto d = desorption_params_.find(c);
      if (d == desorption_params_.end()) continue;
      for (const auto& [name, value] : d->second)
        for (const auto& f : to)
          if (f.first == name) f.second->Get() = value.Get();
    }
    return copy.get();
  }

  bool CellFugacityCoefficients(const Equations& state, size_t i, double* phi) {
    const FluidEquationOfState& eos = state.equation_of_state;
    if (!eos.real_gas) return false;
    const RealGasFields& f = state.real_gas_fields;
    const auto& C = state.concentration.var;
    if (i >= C.size() || i >= f.P_eos.size() || !(C[i] > 0.0) || !(f.P_eos[i] > 0.0)) return false;
    const CubicEOS& cubic = eos.cubic;
    std::array<double, CubicEOS::kMaxComponents> y{}, y_hat{}, ln_phi{};
    state.CellMoleFractions(i, y.data());
    NormaliseMoleFractions(y.data(), cubic.n, y_hat.data());
    // The state of UpdateRealGasFields: (T, P^EOS, Z) at v = 1 / C, where
    // Z_bar and h_bar^R are evaluated, so the heat of adsorption on the
    // fugacity basis (q_st,f + h_bar^R) and phi refer to the same state.
    const double T = detail::DenomFloor(state.fluid_temperature.var[i], constants::kMinDenomTemperature);
    const CubicMixture m = cubic.Mix(T, y_hat.data());
    cubic.LnFugacityCoefficients(T, f.P_eos[i], f.Z[i], m, ln_phi.data());
    for (size_t k = 0; k < cubic.n; ++k) phi[k] = std::exp(ln_phi[k]);
    return true;
  }

  AdsorptionSource::FugacityBasisScope::FugacityBasisScope(const AdsorptionSource& source, Equations& state,
                                                           int start_index, int end_index) {
    if (!state.IsRealGas() || source.basis_scope_open_ || !source.HasFugacityBasis()) return;
    // The fugacity-basis components of this source that are fluid components,
    // with their index in the EOS (found once per run: the mole-fraction
    // vectors of a run's state do not move).
    auto& targets = source.basis_targets_;
    if (source.basis_targets_state_ != &state) {
      targets.clear();
      const auto& components = state.equation_of_state.components;
      for (const auto& [c, basis] : source.isotherm_pressure_basis_) {
        if (basis != IsothermPressureBasis::Fugacity) continue;
        const auto at = std::find(components.begin(), components.end(), c);
        auto y_it = state.mole_fraction.find(c);
        if (at == components.end() || y_it == state.mole_fraction.end()) continue;
        targets.emplace_back(static_cast<size_t>(at - components.begin()), &y_it->second.var);
      }
      source.basis_targets_state_ = &state;
    }
    if (targets.empty()) return;
    const size_t n_cells = targets.front().second->size();
    const RealGasFields& f = state.real_gas_fields;
    const int lo = std::max(start_index, 0);
    const int hi = std::min({end_index, static_cast<int>(n_cells) - 1, static_cast<int>(f.P_eos.size()) - 1});
    if (hi < lo) return;
    source_ = &source;
    lo_ = lo;
    hi_ = hi;
    source.basis_scope_open_ = true;

    // phi per cell, reused while the cell state is the one it was computed at.
    const size_t nc = state.equation_of_state.cubic.n;
    const size_t key_size = nc + 3;
    auto& phi_cache = source.basis_phi_;
    auto& key_cache = source.basis_key_;
    if (phi_cache.size() != n_cells * nc || key_cache.size() != n_cells * key_size) {
      phi_cache.assign(n_cells * nc, 1.0);
      key_cache.assign(n_cells * key_size, std::numeric_limits<double>::quiet_NaN());
    }
    auto& saved = source.basis_y_;
    if (saved.size() < targets.size()) saved.resize(targets.size());
    for (size_t t = 0; t < targets.size(); ++t)
      saved[t].assign(targets[t].second->begin() + lo, targets[t].second->begin() + hi + 1);
    std::array<double, CubicEOS::kMaxComponents + 3> key{};
    for (int c = lo; c <= hi; ++c) {
      const size_t i = static_cast<size_t>(c);
      key[0] = state.fluid_temperature.var[i];
      key[1] = f.P_eos[i];
      key[2] = f.Z[i];
      state.CellMoleFractions(i, key.data() + 3);
      double* phi = phi_cache.data() + i * nc;
      double* stored = key_cache.data() + i * key_size;
      // A bitwise compare (a fresh cache holds NaN, which never matches).
      if (std::memcmp(stored, key.data(), key_size * sizeof(double)) != 0 || std::isnan(stored[0])) {
        if (!CellFugacityCoefficients(state, i, phi)) std::fill(phi, phi + nc, 1.0);
        std::copy(key.data(), key.data() + key_size, stored);
      }
      for (const auto& [k, y] : targets) (*y)[i] = phi[k] * (*y)[i];
    }
  }

  AdsorptionSource::FugacityBasisScope::~FugacityBasisScope() {
    if (!source_) return;
    const auto& targets = source_->basis_targets_;
    for (size_t t = 0; t < targets.size(); ++t)
      std::copy(source_->basis_y_[t].begin(), source_->basis_y_[t].end(), targets[t].second->begin() + lo_);
    source_->basis_scope_open_ = false;
  }

  vec& IsothermPressureArgument(Equations& state, IIsotherm* isotherm) {
    if (state.IsLiquid() && isotherm && IsothermReadsConcentrationOnLiquid(isotherm->GetIsothermType()))
      return state.concentration.var;
    return state.pressure.var;
  }

  void AdsorptionSource::UpdateIsotherm(Equations& state, AdsorbentID ads_id, const std::string& component, int start_index, int end_index, const UserVariableRegistry* registry) {
    IIsotherm* isotherm = BranchIsotherm(state, GetIsotherm(component).get());
    auto& T_for_isotherm = state.solid_temperature.var;
    // Route the isotherm's qi_sat writes to this adsorbent's own equilibrium-loading
    // map (the inner per-component map), so each adsorbent keeps a separate isotherm.
    IsothermUpdateParams params(state.mole_fraction, state.eq_ads_concentration.at(ads_id), T_for_isotherm, IsothermPressureArgument(state, isotherm), component, start_index, end_index, registry, AdsorbedLoadings(state, ads_id));
    params.eos = &state.equation_of_state;
    {
      const FugacityBasisScope basis(*this, state, start_index, end_index);
      isotherm->Update(params);
    }
    ScaleByActivity(state.Run(), ads_id, component, start_index, end_index, state.eq_ads_concentration.at(ads_id).at(component).var);
	}

  void AdsorptionSource::UpdateIsothermAll(Equations& state, AdsorbentID ads_id, const std::vector<std::string>& components, int start_index, int end_index, const UserVariableRegistry* registry) {
    // The fugacity-basis components read phi_i y_i in place of y_i (IAST
    // included: P y_i = x_i P_i° becomes f_i = x_i f_i°, exact in f).
    const FugacityBasisScope basis(*this, state, start_index, end_index);
    if (mixing_rule_ == MixingRule::IAST) {
      UpdateIsothermIast(state, ads_id, components, start_index, end_index);
      return;
    }

    // Group components by isotherm object (preserving component order) so
    // competitive isotherms can share their per-cell denominators.
    std::vector<std::pair<IIsotherm*, std::vector<std::string>>> groups;
    for (const auto& component : components) {
      IIsotherm* isotherm = BranchIsotherm(state, GetIsotherm(component).get());
      auto it = std::find_if(groups.begin(), groups.end(),
                             [isotherm](const auto& g) { return g.first == isotherm; });
      if (it == groups.end()) {
        groups.emplace_back(isotherm, std::vector<std::string>{ component });
      } else {
        it->second.push_back(component);
      }
    }

    // Route qi_sat writes to this adsorbent's own equilibrium-loading map.
    auto& T_for_isotherm = state.solid_temperature.var;
    const ComponentEquation* q_map = AdsorbedLoadings(state, ads_id);
    for (auto& [isotherm, comps] : groups) {
      IsothermUpdateParams params(state.mole_fraction, state.eq_ads_concentration.at(ads_id), T_for_isotherm, IsothermPressureArgument(state, isotherm), comps.front(), start_index, end_index, registry, q_map);
      params.eos = &state.equation_of_state;
      isotherm->UpdateAll(params, comps);
    }
    // Degradation: the capacity factor of each component, after the
    // isotherm (and after the hysteresis branch choice above).
    if (HasActivity(state.Run(), ads_id)) {
      auto& q_eq = state.eq_ads_concentration.at(ads_id);
      for (const auto& component : components)
        ScaleByActivity(state.Run(), ads_id, component, start_index, end_index, q_eq.at(component).var);
    }
  }

  void AdsorptionSource::UpdateIsothermIast(Equations& state, AdsorbentID ads_id, const std::vector<std::string>& components, int start_index, int end_index) {
    const int n = static_cast<int>(components.size());
    auto& T = state.solid_temperature.var;
    // On a liquid the solve's "pressure" is the total concentration C, so the
    // partial pressures are the concentrations c_i = x_i C.
    const bool liquid = state.IsLiquid();
    auto& P = liquid ? state.concentration.var : state.pressure.var;
    auto& q_map = state.eq_ads_concentration.at(ads_id);

    // Resolve each component's pure isotherm once per update; the cell loop
    // then only applies the temperature factors.
    iast_refs_.resize(n);
    iast_pure_.resize(n);
    iast_y_.resize(n);
    iast_q_.resize(n);
    iast_y_of_.resize(n);
    iast_q_of_.resize(n);
    for (int i = 0; i < n; ++i) {
      const auto& comp = components[i];
      iast_refs_[i] = ResolvePureIsotherm(GetIsotherm(comp).get(), comp);
      iast_y_of_[i] = &state.mole_fraction.at(comp).var;
      iast_q_of_[i] = &q_map.at(comp).var;
    }
    const State& run = state.Run();
    const bool has_activity = HasActivity(run, ads_id);
    std::vector<double>& iast_psi = state.Run().iast_psi[ads_id];
    if (iast_psi.size() != P.size()) iast_psi.assign(P.size(), 0.0);

    for (int c = start_index; c <= end_index; ++c) {
      for (int i = 0; i < n; ++i) {
        iast_pure_[i] = PreparePureIsotherm(iast_refs_[i], T[c], liquid);
        // Degradation scales each pure isotherm (loading and spreading
        // pressure) before the solve.
        if (has_activity) iast_pure_[i].scale = CapacityFactor(run, ads_id, components[i], c);
        iast_y_[i] = (*iast_y_of_[i])[c];
      }
      const IastResult r = SolveIast(iast_pure_.data(), n, P[c], iast_y_.data(), iast_q_.data(),
                                     iast_scratch_, iast_psi[c]);
      iast_psi[c] = r.converged ? r.psi : 0.0;
      for (int i = 0; i < n; ++i) (*iast_q_of_[i])[c] = iast_q_[i];
    }
  }

  void AdsorptionSource::UpdateHeatOfAdsorption(const Equations& state, AdsorbentID ads_id, int start_index, int end_index,
                                                std::unordered_map<std::string, std::vector<double>>& dH) const {
    const auto& T = state.solid_temperature.var;  // the isotherm's temperature (the gas's in LTE)
    const auto& P = state.pressure.var;
    const std::vector<double>* q_water = nullptr;
    if (const ComponentEquation* q_map = AdsorbedLoadings(state, ads_id)) {
      auto w = q_map->find(kCoadsorbedWaterComponent);
      if (w != q_map->end()) q_water = &w->second.var;
    }
    // toth_catso reads the gas relative humidity of water instead.
    auto yw_it = state.mole_fraction.find(kCoadsorbedWaterComponent);
    const std::vector<double>* y_water = yw_it == state.mole_fraction.end() ? nullptr : &yw_it->second.var;
    // The fugacity basis: the isotherm reads phi_i y_i P, so the heat is
    // q_st on that basis, q_st,f = R T^2 (d ln f_i / dT)_q (phi held, as the
    // isotherm is a function of f_i and T only).
    const auto& eos_components = state.equation_of_state.components;
    auto eos_index = [&](const std::string& c) -> int {
      if (!state.IsRealGas() || IsothermPressureBasisOf(c) != IsothermPressureBasis::Fugacity) return -1;
      const auto at = std::find(eos_components.begin(), eos_components.end(), c);
      return at == eos_components.end() ? -1 : static_cast<int>(at - eos_components.begin());
    };
    const int k_water = eos_index(kCoadsorbedWaterComponent);
    std::array<double, CubicEOS::kMaxComponents> phi{};
    for (const auto& [component, mode] : heat_of_adsorption_mode_) {
      if (mode != HeatOfAdsorptionMode::Isotherm) continue;
      IIsotherm* iso = BranchIsotherm(state, FindIsotherm(component));
      auto out = dH.find(component);
      auto y_it = state.mole_fraction.find(component);
      if (!iso || iso->GetIsothermType() == IsothermType::INERT || out == dH.end() ||
          y_it == state.mole_fraction.end())
        continue;
      auto hoa = heat_of_adsorption_.find(component);
      const double fallback = hoa != heat_of_adsorption_.end() ? static_cast<double>(hoa->second) : 0.0;
      const auto& y = y_it->second.var;
      auto& out_v = out->second;
      const int last = std::min<int>(end_index, static_cast<int>(out_v.size()) - 1);
      const bool humid = y_water && iso->GetIsothermType() == IsothermType::TOTH_CATSO;
      const int k = eos_index(component);
      for (int c = std::max(start_index, 0); c <= last; ++c) {
        const bool fugacity = (k >= 0 || (humid && k_water >= 0)) &&
                              CellFugacityCoefficients(state, static_cast<size_t>(c), phi.data());
        const double phi_i = fugacity && k >= 0 ? phi[k] : 1.0;
        const double phi_w = fugacity && humid && k_water >= 0 ? phi[k_water] : 1.0;
        const double x_water =
            humid ? P[c] * (phi_w * (*y_water)[c]) / SaturationPressure(kCoadsorbedWaterComponent, T[c]) : 0.0;
        out_v[c] = IsostericHeatAtState(iso, component, T[c], P[c], phi_i * y[c], q_water ? (*q_water)[c] : 0.0,
                                        fallback, x_water);
      }
    }
  }

  void AdsorptionSource::UpdateMassTransferCoefficient(Equations& state, AdsorbentID ads_id, const std::string& component, const Fluid& fluid, MixedAdsorbentLayer& layer, const UserVariableRegistry* registry, double solid_density) {
    auto& model = mass_transfer_models_.at(component)->mtc_model_;
    model->SetEquilibriumContext(BranchIsotherm(state, GetIsotherm(component).get()), solid_density, this);
    model->UpdateMassTransferCoefficient(state, ads_id, fluid, component, layer, registry);
  }

  void AdsorptionSource::UpdateSlowMassTransferCoefficient(Equations& state, AdsorbentID ads_id, const std::string& component, const Fluid& fluid, MixedAdsorbentLayer& layer, const UserVariableRegistry* registry, double solid_density) {
    IMassTransferCoefficientModel* model = mass_transfer_models_.at(component)->SlowCoefficientModel();
    auto slow_it = state.slow_mass_transfer_coefficient.find(ads_id);
    if (!model || slow_it == state.slow_mass_transfer_coefficient.end()) return;
    auto& k_slow = slow_it->second.at(component).var;
    // The coefficient models write the state's (fast-site) coefficient field:
    // swap the slow-site field in for the call (O(1), no copy) and back.
    auto& k_fast = state.mass_transfer_coefficient.at(ads_id).at(component).var;
    std::swap(k_fast, k_slow);
    model->SetEquilibriumContext(BranchIsotherm(state, GetIsotherm(component).get()), solid_density, this);
    model->UpdateMassTransferCoefficient(state, ads_id, fluid, component, layer, registry);
    std::swap(k_fast, k_slow);
  }

	std::unique_ptr<IIsotherm>& AdsorptionSource::GetIsotherm(const std::string& component) {
		if (isotherm_map_.find(component) == isotherm_map_.end()) {
			SetIsothermType(component, IsothermType::INERT);
		}

		auto isotherm_type = isotherm_map_.at(component);

		return GetIsotherm(isotherm_type, component);
	}

	std::unique_ptr<IIsotherm>& AdsorptionSource::GetIsotherm(IsothermType type, const std::string& component) {
		if (isotherms_.find(type) == isotherms_.end()) {
			isotherms_[type] = CreateIsotherm(type, component);
		}

		return isotherms_.at(type);
	}

	// MixedAdsorbentLayer implementations

	void MixedAdsorbentLayer::AddAdsorbent(AdsorbentID id, double mass_fraction) {
		composition_[id] = mass_fraction;
	}

	void MixedAdsorbentLayer::RemoveAdsorbent(AdsorbentID id) {
		composition_.erase(id);
	}

	std::map<AdsorbentID, double> MixedAdsorbentLayer::GetMassFractions() const {
		std::map<AdsorbentID, double> w;
		for (const auto& [id, frac] : composition_) w[id] = frac.Get();
		return w;
	}

	bool MixedAdsorbentLayer::HasCompositionExpression() const {
		for (const auto& [id, frac] : composition_)
			if (frac.HasExpression()) return true;
		return false;
	}

	bool MixedAdsorbentLayer::ValidateComposition() const {
		if (composition_.empty()) return false;
		double total = 0.0;
		for (const auto& [id, w] : composition_) {
			const double frac = w.Get();
			if (!w.LastError().empty()) return false;
			if (!(frac >= 0.0)) return false;  // also rejects NaN
			total += frac;
		}
		return std::abs(total - 1.0) <= kCompositionSumTolerance;
	}

	std::vector<LayerCompositionIssue> CheckLayerComposition(const MixedAdsorbentLayer& layer,
	                                                         const AdsorbentDirectory& dir) {
		using Severity = LayerCompositionIssue::Severity;
		std::vector<LayerCompositionIssue> issues;
		const std::string ln = "\"" + layer.name_ + "\"";
		auto number = [](double v) {
			std::ostringstream ss;
			ss << std::setprecision(8) << v;
			return ss.str();
		};
		if (layer.composition_.empty()) {
			issues.push_back({Severity::Error, "Error: Layer " + ln +
				" has no adsorbent selected. Each layer must have at least one adsorbent."});
			return issues;
		}
		double total = 0.0;
		bool skip_sum = false;
		for (const auto& [id, w] : layer.composition_) {
			const double frac = w.Get();
			total += frac;
			// A fraction whose expression did not evaluate (an unknown
			// variable, a syntax error) keeps a stale value; report it.
			if (!w.LastError().empty()) {
				issues.push_back({Severity::Error, "Error: Layer " + ln + ": the mass fraction '" + w.GetExpr() +
					"' of adsorbent id " + std::to_string(id) + " cannot be evaluated: " + w.LastError()});
				skip_sum = true;
				continue;
			}
			// A missing id would make every directory lookup during
			// initialisation throw.
			if (!dir.Contains(id)) {
				issues.push_back({Severity::Error, "Error: Layer " + ln + " references adsorbent id " + std::to_string(id) +
					", which does not exist in the adsorbent library. Remove it from the layer composition or select another adsorbent."});
				continue;
			}
			const std::string an = "\"" + dir.Get(id).name_ + "\"";
			// Isotherms that read the adsorbed water loading
			// (IsothermUsesWaterLoading: the water-coupled kinds, and a
			// dual-site Langmuir with its water factors set): no IAST form,
			// and without a water component they are only their dry isotherm.
			{
				const auto& source = dir.Get(id).adsorption_source_;
				for (const auto& [component, type] : source.IsothermMap()) {
					if (!IsothermUsesWaterLoading(source.FindIsotherm(component), component)) continue;
					const std::string kind = std::string("'") + isothermModelNames[static_cast<int>(type)] + "' (" +
						IsothermKindString(type) + ")";
					if (source.mixing_rule_ == MixingRule::IAST)
						issues.push_back({Severity::Error, "Error: adsorbent " + an + " uses the IAST mixing rule, but " +
							component + " has the isotherm " + kind + ", whose loading depends on the water in the cell"
							" and which IAST cannot mix. Set the adsorbent's mixing rule to none."});
					if (source.IsothermMap().find(kCoadsorbedWaterComponent) == source.IsothermMap().end())
						issues.push_back({Severity::Warning, "Warning: adsorbent " + an + " gives " + component +
							" the isotherm " + kind + ", which depends on the component named " +
							kCoadsorbedWaterComponent + ", but the deck has no such component: the isotherm is"
							" its dry form. Add the component " + kCoadsorbedWaterComponent + " with its own isotherm."});
				}
			}
			// Desorption-branch parameters: each must name a parameter of the
			// component's isotherm, and IAST has no branch switch.
			{
				const auto& source = dir.Get(id).adsorption_source_;
				for (const auto& [component, params] : source.desorption_params_) {
					if (params.empty()) continue;
					IIsotherm* iso = source.FindIsotherm(component);
					const auto fields = iso ? IsothermFields(iso, component)
					                        : std::vector<std::pair<std::string, ExpressionParam*>>{};
					for (const auto& [name, value] : params)
						if (std::none_of(fields.begin(), fields.end(), [&](const auto& f) { return f.first == name; }))
							issues.push_back({Severity::Error, "Error: adsorbent " + an + " gives " + component +
								" the desorption parameter '" + name + "', which its isotherm" +
								(iso ? std::string(" (") + IsothermKindString(iso->GetIsothermType()) + ")" : std::string()) +
								" does not have. Remove it or change the isotherm."});
					if (source.mixing_rule_ == MixingRule::IAST)
						issues.push_back({Severity::Error, "Error: adsorbent " + an + " uses the IAST mixing rule, but " +
							component + " has desorption-branch isotherm parameters, which IAST does not use."
							" Set the adsorbent's mixing rule to none, or remove the desorption parameters."});
				}
			}
			// A Freundlich exponent below the IAST floor (iast.h).
			{
				const auto& source = dir.Get(id).adsorption_source_;
				if (source.mixing_rule_ == MixingRule::IAST)
					for (const auto& [component, type] : source.IsothermMap()) {
						if (type != IsothermType::FREUNDLICH && type != IsothermType::FREUNDLICH_C) continue;
						double p[8] = {0, 0, 0, 0, 0, 0, 0, 0};
						const auto fields = IsothermFields(source.FindIsotherm(component), component);
						for (size_t i = 0; i < fields.size() && i < 8; ++i) p[i] = fields[i].second->Get();
						const std::string error = IastFreundlichExponentError(type, p, component);
						if (!error.empty())
							issues.push_back({Severity::Error, "Error: adsorbent " + an + " uses the IAST mixing rule, but " + error + "."});
					}
			}
			// Dual-rate LDF: the fast-site fraction must lie in (0, 1].
			for (const auto& [component, mtm] : dir.Get(id).adsorption_source_.mass_transfer_models_) {
				if (!mtm || mtm->GetModelType() != MassTransferModelType::DUAL_RATE_LDF) continue;
				const double phi = mtm->FastSiteFraction();
				if (!(phi > 0.0 && phi <= 1.0))
					issues.push_back({Severity::Error, "Error: adsorbent " + an + " gives " + component +
						" a dual-rate LDF model with the fast-site fraction (split) " + number(phi) +
						"; it must lie in (0, 1]."});
			}
			if (!(frac >= 0.0)) {
				skip_sum = true;
				issues.push_back({Severity::Error, "Error: Layer " + ln + " gives adsorbent " + an + " the mass fraction " +
					number(frac) + ". Mass fractions must be between 0 and 1."});
			} else if (frac == 0.0) {
				issues.push_back({Severity::Warning, "Warning: adsorbent " + an + " has mass fraction 0 in layer " + ln +
					", so it takes no part in the run. Remove it from the layer's composition."});
			}
		}
		// The effectiveness factors of the reactions are those of a full sphere.
		if (layer.HasCore())
			for (const auto& [id, w] : layer.composition_) {
				if (!dir.Contains(id)) continue;
				for (const auto& reaction : dir.Get(id).reaction_source_.reactions_) {
					const EffectivenessMode mode = reaction.effectiveness_.mode_;
					if (mode != EffectivenessMode::Thiele && mode != EffectivenessMode::DustyGas) continue;
					issues.push_back({Severity::Error, "Error: Layer " + ln + " has pellets with a core (core_radius_ratio = " +
						number(layer.core_radius_ratio_.Get()) + "), but adsorbent \"" + dir.Get(id).name_ + "\" has a reaction with the " +
						(mode == EffectivenessMode::Thiele ? "Thiele" : "dusty-gas") + " effectiveness factor, which is that of a full"
						" sphere. Use a constant effectiveness factor, or set core_radius_ratio to 0."});
				}
			}
		if (!skip_sum && !(std::abs(total - 1.0) <= kCompositionSumTolerance)) {
			// Formulas are shown with their values, so the user sees which
			// variable value broke the sum.
			std::string terms;
			if (layer.HasCompositionExpression()) {
				for (const auto& [id, w] : layer.composition_) {
					terms += terms.empty() ? " (" : ", ";
					terms += w.HasExpression() ? w.GetExpr() + " = " + number(w.Get()) : number(w.Get());
				}
				terms += ")";
			}
			issues.push_back({Severity::Error, "Error: Layer " + ln + ": mass fractions" + terms + " sum to " + number(total) +
				"; they must sum to 1. Change the fractions so they add up to 1 (they are not rescaled automatically)."
				" To vary one solid's share in a study, write the fractions as expressions of a deck variable: for two"
				" solids, set them to x and 1 - x with a deck variable x, and vary x."});
		}
		return issues;
	}

	double MixedAdsorbentLayer::GetPermeability() const {
		if (!IsStructured()) return GetLayerPermeability(eb_, particle_diameter_, momentum_model_);
		// Laminar channel flow: u_channel = D_h^2 / (2 fRe mu) (-dP/dz) with the
		// Fanning fRe, and the superficial velocity is OFA u_channel.
		const double dh = GetHydraulicDiameter();
		return GetOpenFraction() * dh * dh / (2.0 * GetFrictionFactorReynolds());
	}

	double MixedAdsorbentLayer::GetInertialCoefficient() const {
		if (!IsStructured()) return GetLayerInertialCoefficient(eb_, particle_diameter_, momentum_model_);
		return 0.0;  // laminar channels: the linear Darcy path
	}

	namespace {
		constexpr double kPi = 3.14159265358979323846;

		// Monolith pitch p and open channel width a = p - w - 2 t_wc [m].
		void MonolithWidths(const StructuredGeometry& g, double& p, double& a) {
			const double n = g.cell_density_.Get();
			p = n > 0.0 ? 1.0 / std::sqrt(n) : 0.0;
			a = p - g.wall_thickness_.Get() - 2.0 * g.washcoat_thickness_.Get();
		}
	}  // namespace

	double MixedAdsorbentLayer::GetOpenFraction() const {
		const StructuredGeometry& g = structured_;
		switch (kind_) {
			case LayerKind::Packed: return eb_.Get();
			case LayerKind::Monolith: {
				double p, a;
				MonolithWidths(g, p, a);
				if (!(p > 0.0)) return 0.0;
				const double square = a * a / (p * p);
				return g.channel_shape_ == ChannelShape::Circular ? 0.25 * kPi * square : square;
			}
			case LayerKind::Laminate: {
				const double period = g.gap_.Get() + g.sheet_thickness_.Get();
				return period > 0.0 ? (g.gap_.Get() - 2.0 * g.washcoat_thickness_.Get()) / period : 0.0;
			}
		}
		return 0.0;
	}

	double MixedAdsorbentLayer::GetHydraulicDiameter() const {
		const StructuredGeometry& g = structured_;
		switch (kind_) {
			case LayerKind::Packed: {
				// 4 eb / a_v; spheres keep the original expression bit for bit.
				const double e = eb_.Get();
				if (particle_shape_ == ParticleShape::Cylinder) return e * particle_diameter_.Get() / (1.0 - e);
				return (2.0 / 3.0) * e * particle_diameter_.Get() / (1.0 - e);
			}
			case LayerKind::Monolith: {
				double p, a;
				MonolithWidths(g, p, a);
				return a;  // square: 4 a^2 / (4 a); circular: the diameter
			}
			case LayerKind::Laminate:
				return 2.0 * (g.gap_.Get() - 2.0 * g.washcoat_thickness_.Get());
		}
		return 0.0;
	}

	double MixedAdsorbentLayer::GetSpecificSurfaceArea() const {
		const StructuredGeometry& g = structured_;
		switch (kind_) {
			case LayerKind::Packed: {
				const double dp = particle_diameter_.Get();
				return dp > 0.0 ? ParticleShapeSurfaceFactor(particle_shape_) * (1.0 - eb_.Get()) / dp : 0.0;
			}
			case LayerKind::Monolith: {
				double p, a;
				MonolithWidths(g, p, a);
				if (!(p > 0.0)) return 0.0;
				const double perimeter = g.channel_shape_ == ChannelShape::Circular ? kPi * a : 4.0 * a;
				return perimeter / (p * p);
			}
			case LayerKind::Laminate: {
				const double period = g.gap_.Get() + g.sheet_thickness_.Get();
				return period > 0.0 ? 2.0 / period : 0.0;
			}
		}
		return 0.0;
	}

	double MixedAdsorbentLayer::GetFrictionFactorReynolds() const {
		switch (kind_) {
			case LayerKind::Packed: return 0.0;
			case LayerKind::Monolith: return structured_.channel_shape_ == ChannelShape::Circular ? 16.0 : 14.23;
			case LayerKind::Laminate: return 24.0;
		}
		return 0.0;
	}

	double MixedAdsorbentLayer::GetDiffusionLength() const {
		const StructuredGeometry& g = structured_;
		const double t_wc = g.washcoat_thickness_.Get();
		switch (kind_) {
			case LayerKind::Packed: return 0.5 * particle_diameter_.Get();
			case LayerKind::Monolith: return t_wc > 0.0 ? t_wc : 0.5 * g.wall_thickness_.Get();
			case LayerKind::Laminate: return t_wc > 0.0 ? t_wc : 0.5 * g.sheet_thickness_.Get();
		}
		return 0.0;
	}

	double MixedAdsorbentLayer::GetWashcoatFraction() const {
		const StructuredGeometry& g = structured_;
		const double t_wc = g.washcoat_thickness_.Get();
		if (!(t_wc > 0.0)) return 0.0;
		switch (kind_) {
			case LayerKind::Packed: return 0.0;
			case LayerKind::Monolith: {
				double p, a;
				MonolithWidths(g, p, a);
				const double b = p - g.wall_thickness_.Get();  // substrate channel width
				const double k = g.channel_shape_ == ChannelShape::Circular ? 0.25 * kPi : 1.0;
				const double solid = p * p - k * a * a;
				return solid > 0.0 ? k * (b * b - a * a) / solid : 0.0;
			}
			case LayerKind::Laminate: {
				const double solid = g.sheet_thickness_.Get() + 2.0 * t_wc;
				return solid > 0.0 ? 2.0 * t_wc / solid : 0.0;
			}
		}
		return 0.0;
	}

	double MixedAdsorbentLayer::GetChannelNusselt() const {
		switch (kind_) {
			case LayerKind::Packed: return 0.0;
			case LayerKind::Monolith: return structured_.channel_shape_ == ChannelShape::Circular ? 3.657 : 2.976;
			case LayerKind::Laminate: return 7.541;
		}
		return 0.0;
	}

	double MixedAdsorbentLayer::GetTaylorArisKappa() const {
		switch (kind_) {
			case LayerKind::Packed: return 0.0;
			case LayerKind::Monolith: return structured_.channel_shape_ == ChannelShape::Circular ? 192.0 : 119.382;
			case LayerKind::Laminate: return 840.0;
		}
		return 0.0;
	}

	MixedAdsorbentLayer::DiffusionGeometry MixedAdsorbentLayer::GetDiffusionGeometry() const {
		DiffusionGeometry g;
		if (IsStructured()) {
			g.shape = Shape::Slab;
			g.c = 3.0;
			g.length = GetDiffusionLength();
			g.volume_to_surface = g.length;
		} else if (particle_shape_ == ParticleShape::Cylinder) {
			// Infinite cylinder of radius r_f: k = 8 D / r_f^2, V/S = r_f / 2.
			g.shape = Shape::Cylinder;
			g.c = 8.0;
			g.length = 0.5 * particle_diameter_.Get();
			g.volume_to_surface = 0.5 * g.length;
		} else {
			g.shape = Shape::Sphere;
			g.c = 60.0;
			g.length = particle_diameter_.Get();
			g.volume_to_surface = particle_diameter_.Get() / 6.0;
			if (HasCore()) {
				g.core = true;
				g.c = 4.0 * ShellLdfFactor(core_radius_ratio_.Get());
				g.volume_to_surface *= 1.0 - GetCoreVolumeFraction();
			}
		}
		return g;
	}

	LayerGeometry LayerGeometrySummary(const MixedAdsorbentLayer& layer, double cross_section_area) {
		LayerGeometry s;
		s.kind = layer.kind_;
		s.open_fraction = layer.GetOpenFraction();
		s.hydraulic_diameter = layer.GetHydraulicDiameter();
		s.specific_surface_area = layer.GetSpecificSurfaceArea();
		s.diffusion_length = layer.GetDiffusionLength();
		s.washcoat_fraction = layer.GetWashcoatFraction();
		s.friction_factor_reynolds = layer.GetFrictionFactorReynolds();
		if (layer.kind_ == LayerKind::Monolith)
			s.channel_count = layer.structured_.cell_density_.Get() * cross_section_area;
		return s;
	}

	std::vector<std::string> CheckLayerGeometry(const MixedAdsorbentLayer& layer) {
		std::vector<std::string> errors;
		const double kappa = layer.core_radius_ratio_.Get();
		if (!layer.IsStructured() && kappa == 0.0) return errors;
		const std::string ln = "Error: Layer \"" + layer.name_ + "\" (" + LayerKindList[static_cast<int>(layer.kind_)] + "): ";
		auto number = [](double v) {
			std::ostringstream ss;
			ss << std::setprecision(6) << v;
			return ss.str();
		};
		const StructuredGeometry& g = layer.structured_;
		auto positive = [&](const char* what, double v) {
			if (!(v > 0.0)) errors.push_back(ln + what + " must be greater than 0, not " + number(v) + ".");
		};
		// An inert core: packed spheres only.
		if (kappa != 0.0) {
			if (layer.IsStructured()) {
				errors.push_back(ln + "a pellet core (core_radius_ratio = " + number(kappa) +
				                 ") needs a packed layer of spheres. Set core_radius_ratio to 0.");
			} else {
				if (layer.particle_shape_ != ParticleShape::Sphere)
					errors.push_back(ln + "a pellet core (core_radius_ratio = " + number(kappa) +
					                 ") needs spherical particles. Set particle_shape to sphere, or core_radius_ratio to 0.");
				if (!(kappa > 0.0 && kappa < 1.0))
					errors.push_back(ln + "the core radius ratio is " + number(kappa) + "; it must be at least 0 and less than 1.");
				positive("the core density (core_density, with core_radius_ratio > 0)", layer.core_density_.Get());
				positive("the core heat capacity (core_heat_capacity, with core_radius_ratio > 0)", layer.core_heat_capacity_.Get());
			}
		}
		if (!layer.IsStructured()) return errors;
		if (!(g.washcoat_thickness_.Get() >= 0.0))
			errors.push_back(ln + "the washcoat thickness must not be negative, not " + number(g.washcoat_thickness_.Get()) + ".");
		if (layer.kind_ == LayerKind::Monolith) {
			positive("the cell density", g.cell_density_.Get());
			positive("the wall thickness", g.wall_thickness_.Get());
			double p, a;
			MonolithWidths(g, p, a);
			if (p > 0.0 && !(a > 0.0))
				errors.push_back(ln + "the walls (" + number(g.wall_thickness_.Get()) + " m) and twice the washcoat (" +
				                 number(2.0 * g.washcoat_thickness_.Get()) + " m) fill the channel pitch (" + number(p) +
				                 " m), leaving no open channel.");
		} else {
			positive("the sheet thickness", g.sheet_thickness_.Get());
			positive("the gap", g.gap_.Get());
			if (g.gap_.Get() > 0.0 && !(g.gap_.Get() - 2.0 * g.washcoat_thickness_.Get() > 0.0))
				errors.push_back(ln + "twice the washcoat (" + number(2.0 * g.washcoat_thickness_.Get()) +
				                 " m) fills the gap (" + number(g.gap_.Get()) + " m), leaving no open channel.");
		}
		if (errors.empty()) {
			const double ofa = layer.GetOpenFraction();
			if (!(ofa > 0.0 && ofa < 1.0))
				errors.push_back(ln + "the open fraction is " + number(ofa) + "; it must lie between 0 and 1.");
			if (!(layer.GetHydraulicDiameter() > 0.0))
				errors.push_back(ln + "the hydraulic diameter is " + number(layer.GetHydraulicDiameter()) + " m; it must be positive.");
			if (!(layer.GetDiffusionLength() > 0.0))
				errors.push_back(ln + "the diffusion length is " + number(layer.GetDiffusionLength()) + " m; it must be positive.");
		}
		return errors;
	}

	// Mixing rules. composition_ holds MASS fractions w_k, so the extensive
	// (per-volume) properties mix on the solid-volume basis
	//   phi_k = (w_k / rho_k) / sum_j (w_j / rho_j),   sum_k phi_k = 1,
	// giving rho_mix = sum_k phi_k rho_k = 1 / sum_k (w_k / rho_k) when sum_k w_k = 1.
	// Specific (per-mass) properties such as Cp mix on the mass basis directly.
	// Compositions are not normalised: as before, every effective property scales
	// linearly with W = sum_k w_k (W = 1 for a valid composition). For a single
	// adsorbent phi = 1 exactly, so the results are bit-for-bit w * x_k.
	std::map<AdsorbentID, double> MixedAdsorbentLayer::GetSolidVolumeFractions(const AdsorbentDirectory& dir) const {
		std::map<AdsorbentID, double> phi;
		double v_total = 0.0;
		for (const auto& [id, frac] : composition_) {
			const double rho = dir.Get(id).solid_density_;
			const double v = (frac > 0.0 && rho > 0.0) ? frac / rho : 0.0;  // specific solid volume
			phi[id] = v;
			v_total += v;
		}
		for (auto& [id, v] : phi) v = (v_total > 0.0) ? v / v_total : 0.0;
		return phi;
	}

	double MixedAdsorbentLayer::GetTotalMassFraction() const {
		double total = 0.0;
		for (const auto& [id, frac] : composition_) total += frac;
		return total;
	}

	double MixedAdsorbentLayer::GetMixtureSolidDensity(const AdsorbentDirectory& dir) const {
		double density = 0.0;
		for (const auto& [id, phi] : GetSolidVolumeFractions(dir)) {
			density += phi * dir.Get(id).solid_density_;
		}
		return density;
	}

	double MixedAdsorbentLayer::GetEffectiveParticleVoidFraction(const AdsorbentDirectory& dir) const {
		double ep = 0.0;
		for (const auto& [id, phi] : GetSolidVolumeFractions(dir)) {
			ep += phi * dir.Get(id).ep_;
		}
		if (HasCore()) return (1.0 - GetCoreVolumeFraction()) * (GetTotalMassFraction() * ep);
		return GetTotalMassFraction() * ep;
	}

	double MixedAdsorbentLayer::GetEffectiveSolidDensity(const AdsorbentDirectory& dir) const {
		const double shell = GetTotalMassFraction() * GetMixtureSolidDensity(dir);
		if (!HasCore()) return shell;
		const double phi = GetCoreVolumeFraction();
		return (1.0 - phi) * shell + phi * core_density_.Get();
	}

	std::map<AdsorbentID, double> MixedAdsorbentLayer::GetAdsorbentBulkDensities(const AdsorbentDirectory& dir) const {
		// rho_b,k = (1 - eb) * rho_mix * w_k: the mass of adsorbent k per bed volume.
		// These sum to GetAdsorbentBulkDensity() = (1 - eb) * W * rho_mix.
		const double rho_mix = GetMixtureSolidDensity(dir);
		// With a core, the shell material only: the factor (1 - phi).
		double solid_fraction = 1.0 - GetVoidFraction();
		if (HasCore()) solid_fraction *= 1.0 - GetCoreVolumeFraction();
		std::map<AdsorbentID, double> rho_b;
		for (const auto& [id, frac] : composition_) {
			rho_b[id] = solid_fraction * (rho_mix * frac);
		}
		return rho_b;
	}

	double MixedAdsorbentLayer::GetEffectiveHeatCapacity(const AdsorbentDirectory& dir) const {
		double cp = 0.0;
		for (const auto& [id, frac] : composition_) {
			cp += frac * dir.Get(id).heat_capacity_;
		}
		if (HasCore()) {
			// The mass-weighted mean of the shell and the core.
			const double phi = GetCoreVolumeFraction();
			const double shell = (1.0 - phi) * GetMixtureSolidDensity(dir);
			const double core = phi * core_density_.Get();
			if (shell + core > 0.0) cp = (shell * cp + core * core_heat_capacity_.Get()) / (shell + core);
		}
		return cp;
	}

	double MixedAdsorbentLayer::GetEffectiveThermalConductivity(const AdsorbentDirectory& dir) const {
		if (composition_.empty()) return 0.5;
		double k = 0.0;
		for (const auto& [id, phi] : GetSolidVolumeFractions(dir)) {
			k += phi * dir.Get(id).thermal_conductivity_;
		}
		return GetTotalMassFraction() * k;
	}

	void MixedAdsorbentLayer::Initialise(const AdsorbentDirectory& dir, const Fluid& fluid,
	                                      int start_index, int end_index) {
		domain_.start_index = start_index;
		domain_.end_index = end_index;
		for (auto& [ads_id, frac] : composition_) {
			auto& adsorbent = const_cast<AdsorbentDirectory&>(dir).Get(ads_id);
			adsorbent.adsorption_source_.Initialise(fluid);
		}
	}

	// AdsorbentLayers implementations

	LayerID AdsorbentLayers::Add(const std::string& layer_name) {
		++next_layer_id_;
		layers_.emplace_back(layer_name);
		layers_.back().id_ = next_layer_id_;
		return next_layer_id_;
	}

	void AdsorbentLayers::Remove(LayerID id) {
		auto it = std::remove_if(layers_.begin(), layers_.end(),
			[id](const MixedAdsorbentLayer& layer) {
			return layer.id_ == id;
		});

		if (it != layers_.end()) {
			layers_.erase(it, layers_.end());
		}
	}

	bool AdsorbentLayers::Swap(LayerID id1, LayerID id2) {
		auto it1 = std::find_if(layers_.begin(), layers_.end(),
			[id1](const MixedAdsorbentLayer& layer) {
			return layer.id_ == id1;
		});

		auto it2 = std::find_if(layers_.begin(), layers_.end(),
			[id2](const MixedAdsorbentLayer& layer) {
			return layer.id_ == id2;
		});

		if (it1 != layers_.end() && it2 != layers_.end()) {
			std::swap(*it1, *it2);
			return true;
		}

		return false;
	}

	MixedAdsorbentLayer& AdsorbentLayers::Get(LayerID id) {
		auto it = std::find_if(layers_.begin(), layers_.end(),
			[id](const MixedAdsorbentLayer& layer) {
			return layer.id_ == id;
		});

		if (it != layers_.end()) {
			return *it;
		}

		throw std::runtime_error("Layer with given ID does not exist");
	}

	const MixedAdsorbentLayer& AdsorbentLayers::Get(LayerID id) const {
		auto it = std::find_if(layers_.begin(), layers_.end(),
			[id](const MixedAdsorbentLayer& layer) {
			return layer.id_ == id;
		});

		if (it != layers_.end()) {
			return *it;
		}

		throw std::runtime_error("Layer with given ID does not exist");
	}

  double GetLayerPermeability(double eb, double dp, MomentumModel model) {
    if (model == MomentumModel::KarmenCozeny) {
      return eb * eb * eb * dp * dp / (180 * (1 - eb) * (1 - eb));
    }
    if (model == MomentumModel::Ergun || model == MomentumModel::BlakeKozeny) {
      return eb * eb * eb * dp * dp / (150 * (1 - eb) * (1 - eb));
    }

    return 0.0;
  }

  double GetLayerInertialCoefficient(double eb, double dp, MomentumModel model) {
    if (model == MomentumModel::Ergun) {
      return 1.75 * (1 - eb) / (eb * eb * eb * dp);
    }
    return 0.0;
  }

} // end adsim namespace
