/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/objects/fluid.h"
#include "adsim/objects/viscosity_coefficients.h"
#include "adsim/solver/initial_conditions.h"
#include "adsim/objects/liquid_properties.h"
#include "adsim/equations/binary_diffusion_model.h"

#include <limits>

#include <stdexcept>


namespace adsim {

	// Convenience getter: resolve the hard-coded coefficients and evaluate. Falls
	// back to a nominal dilute-gas value for an unknown component (one not in
	// kViscosityCoefficients).
	double Fluid::GetComponentViscosity(const std::string& component, double T) {
		const auto* k = ViscosityCoeffs(component);
		return k ? EvalViscosity(*k, T) : 1.0e-5;
	}

	// Convenience getter: hard-coded conductivity coefficients + eval. Falls back
	// to a nominal air-like value for an unknown component.
	double Fluid::GetComponentThermalConductivity(const std::string& component, double T) {
		const auto* k = ThermalConductivityCoeffs(component);
		return k ? EvalThermalConductivity(*k, T) : 0.024;
	}

	void Fluid::AddComponent(const std::string& component_name) {
		// A trailing '*' marks an adsorbed species in a reaction (objects/
		// reaction.h), never a component.
		if (!component_name.empty() && component_name.back() == '*')
			throw std::invalid_argument("'" + component_name +
			                            "' is not a component name: a trailing '*' marks an adsorbed species");
		assert(IsComponentValid(component_name));

		if (IsComponentInList(component_name)) 
			return;
		components_.emplace_back(component_name);
		solute_molar_volume_.try_emplace(component_name, 0.0);
		solute_diffusivity_.try_emplace(component_name, 0.0);
		component_abstol_.try_emplace(component_name, 0.0);
		SeedBinaryInteractions();
	}

	void Fluid::RemoveComponent(const std::string& component_name) {
		assert(IsComponentValid(component_name));

    if (!IsComponentInList(component_name)) 
			return;
		components_.erase(std::find(components_.begin(), components_.end(), component_name));
		wall_film_.SetEnabled(component_name, false);
		holdup_.SetEnabled(component_name, false);
		solute_molar_volume_.erase(component_name);
		solute_diffusivity_.erase(component_name);
		component_abstol_.erase(component_name);
		for (auto it = binary_interaction_.begin(); it != binary_interaction_.end();) {
			const auto bar = it->first.find('|');
			const bool of_it = bar != std::string::npos &&
			                   (it->first.substr(0, bar) == component_name || it->first.substr(bar + 1) == component_name);
			it = of_it ? binary_interaction_.erase(it) : std::next(it);
		}
		// A user component's definition goes with it.
		user_components_.erase(std::remove_if(user_components_.begin(), user_components_.end(),
		                                      [&](const UserComponent& u) { return u.name == component_name; }),
		                       user_components_.end());
	}

	const LiquidProperties* Fluid::SolventLiquidProperties() const {
		return components_.empty() ? nullptr : FindLiquidProperties(components_.front());
	}

	WeaklyCompressibleLiquidEOS Fluid::LiquidEquationOfState() const {
		WeaklyCompressibleLiquidEOS eos;
		eos.T0 = liquid_reference_temperature_.Get();
		eos.P0 = liquid_reference_pressure_.Get();
		const LiquidProperties* l = SolventLiquidProperties();
		auto pick = [](double user, double fallback) { return user != 0.0 ? user : fallback; };
		const double nan = std::numeric_limits<double>::quiet_NaN();
		eos.v0 = pick(liquid_molar_volume_.Get(), l ? LiquidMolarVolume(*l, eos.P0, eos.T0) : nan);
		eos.aP = pick(liquid_expansivity_.Get(), l ? LiquidExpansivity(*l, eos.P0, eos.T0) : nan);
		eos.bT = pick(liquid_compressibility_.Get(), l ? LiquidCompressibility(*l, eos.T0) : nan);
		return eos;
	}

	FluidEquationOfState Fluid::EquationOfStateForRun(const CubicConstants* cubic_override) const {
		FluidEquationOfState eos;
		eos.liquid = IsLiquid();
		if (eos.liquid) {
			eos.liquid_eos = LiquidEquationOfState();
			return eos;
		}
		if (!IsRealGas() && !cubic_override) return eos;
		const CubicConstants& constants =
		  cubic_override ? *cubic_override
		                 : CubicModelConstants(equation_of_state_ == GasEquationOfState::SOAVE_REDLICH_KWONG
		                                         ? CubicModel::SoaveRedlichKwong : CubicModel::PengRobinson);
		const size_t n = components_.size();
		if (n == 0 || n > CubicEOS::kMaxComponents) return eos;
		std::array<double, CubicEOS::kMaxComponents> Tc{}, Pc{}, w{};
		for (size_t i = 0; i < n; ++i) {
			const ComponentProperties* c = FindComponentProperties(components_[i]);
			if (!c) return eos;  // EquationOfStateChecks stops such a deck before a run
			Tc[i] = c->T_critical;
			Pc[i] = c->p_critical;
			w[i] = c->acentric;
		}
		eos.cubic = CubicEOS::Make(constants, n, Tc.data(), Pc.data(), w.data());
		for (size_t i = 0; i < n; ++i)
			for (size_t j = i + 1; j < n; ++j)
				eos.cubic.SetBinaryInteraction(i, j, BinaryInteraction(components_[i], components_[j]));
		eos.real_gas = eos.cubic.valid();
		if (eos.real_gas) eos.components = components_;
		return eos;
	}

	double Fluid::BinaryInteraction(const std::string& a, const std::string& b) const {
		if (a == b) return 0.0;
		auto it = binary_interaction_.find(BinaryInteractionKey(a, b));
		return it == binary_interaction_.end() ? 0.0 : it->second.Get();
	}

	bool Fluid::EquationOfStateChecks(std::string& error_message) const {
		if (equation_of_state_ == GasEquationOfState::IDEAL_GAS) return true;
		const char* name = equation_of_state_ == GasEquationOfState::PENG_ROBINSON ? "peng_robinson"
		                                                                             : "soave_redlich_kwong";
		if (IsLiquid()) {
			error_message += std::string("The equation of state ") + name +
			                 " (fluid.equation_of_state) is a gas equation of state; a liquid fluid (fluid.phase = "
			                 "liquid) takes ideal_gas there and uses its liquid equation of state. ";
			return false;
		}
		if (components_.size() > CubicEOS::kMaxComponents) {
			error_message += std::string("The equation of state ") + name + " (fluid.equation_of_state) takes at most " +
			                 std::to_string(CubicEOS::kMaxComponents) + " components. ";
			return false;
		}
		for (const auto& c : components_) {
			const ComponentProperties* p = FindComponentProperties(c);
			if (!p || !(p->T_critical > 0.0) || !(p->p_critical > 0.0) || !std::isfinite(p->acentric)) {
				error_message += std::string("The equation of state ") + name + " (fluid.equation_of_state) needs the "
				                 "critical temperature, critical pressure and acentric factor of every component, and " +
				                 c + " has none. Use ideal_gas, or remove " + c + ". ";
				return false;
			}
		}
		for (const auto& [key, k] : binary_interaction_)
			if (!(std::abs(k.Get()) < 1.0)) {
				const auto bar = key.find('|');
				error_message += "The binary interaction parameter of " + key.substr(0, bar) + " and " +
				                 key.substr(bar + 1) + " (fluid.binary_interaction) must lie between -1 and 1. ";
				return false;
			}
		return true;
	}

	double Fluid::FluidMolarEnthalpyChange(const std::string& component, double T1, double T2) const {
		const LiquidProperties* l =
		  IsLiquid() && gas_heat_capacity_mode_ != GasHeatCapacityMode::CONSTANT ? SolventLiquidProperties() : nullptr;
		if (!l) return MolarEnthalpyChange(component, T1, T2);
		static constexpr double x[5] = {-0.9061798459386640, -0.5384693101056831, 0.0, 0.5384693101056831,
		                                0.9061798459386640};
		static constexpr double w[5] = {0.2369268850561891, 0.4786286704993665, 0.5688888888888889,
		                                0.4786286704993665, 0.2369268850561891};
		const double mid = 0.5 * (T1 + T2), half = 0.5 * (T2 - T1);
		double sum = 0.0;
		for (int i = 0; i < 5; ++i) sum += w[i] * LiquidHeatCapacity(*l, mid + half * x[i]);
		return half * sum;
	}

	double Fluid::FluidMolarHeatCapacity(const std::string& component, double T) const {
		const LiquidProperties* l =
		  IsLiquid() && gas_heat_capacity_mode_ != GasHeatCapacityMode::CONSTANT ? SolventLiquidProperties() : nullptr;
		return l ? LiquidHeatCapacity(*l, T) : MolarHeatCapacity(component, T);
	}

	double Fluid::AssociationFactor() const {
		const double phi = liquid_association_factor_.Get();
		if (phi != 0.0) return phi;
		const std::string& s = Solvent();
		if (s == "Water") return kWilkeChangPhiWater;
		if (s == "Methanol") return kWilkeChangPhiMethanol;
		if (s == "Ethanol") return kWilkeChangPhiEthanol;
		return kWilkeChangPhiUnassociated;
	}

	double Fluid::SoluteMolarVolume(const std::string& component) const {
		auto it = solute_molar_volume_.find(component);
		if (it != solute_molar_volume_.end() && it->second.Get() != 0.0) return it->second.Get();
		const LiquidProperties* l = FindLiquidProperties(component);
		const ComponentProperties* c = FindComponentProperties(component);
		if (!l || !c || !c->p_sat.valid) return kDefaultSoluteMolarVolume;
		// The normal boiling point: p_sat(T) = 1 atm, by bisection on the
		// liquid window (p_sat rises with T).
		constexpr double kAtm = 101325.0;
		double lo = l->T_lo, hi = l->T_hi;
		if (!(c->p_sat.Evaluate(lo) < kAtm && c->p_sat.Evaluate(hi) > kAtm)) return kDefaultSoluteMolarVolume;
		for (int i = 0; i < 60; ++i) {
			const double mid = 0.5 * (lo + hi);
			(c->p_sat.Evaluate(mid) < kAtm ? lo : hi) = mid;
		}
		return 1.0 / LiquidMolarDensitySat(*l, 0.5 * (lo + hi));
	}

	void Fluid::Initialise(InitialConditions& ic) {
		molar_mass_.clear();
		heat_capacity_.clear();
		cp_polynomial_.clear();
		for (const std::string& component : components_) {
			molar_mass_[component] = ComponentMolarMass(component);
			auto cp_it = gas_heat_capacity_.try_emplace(component, DefaultGasHeatCapacity(component)).first;
			if (gas_heat_capacity_mode_ == GasHeatCapacityMode::CONSTANT) {
				heat_capacity_[component] = cp_it->second.Get() / molar_mass_[component];  // [J/(mol-K)] -> [J/(kg-K)]
			} else if (const NasaPolynomial* p = IdealGasCoeffs(component)) {
				// The solver evaluates C_p0(T) per cell; the cached value is for display.
				cp_polynomial_[component] = p;
				heat_capacity_[component] = EvalIdealGasHeatCapacity(*p, ic.temperature) / molar_mass_[component];
			} else {
				// Every component of Components::componentNames has a polynomial;
				// a name outside that list keeps its constant value.
				heat_capacity_[component] = cp_it->second.Get() / molar_mass_[component];
			}
			// Viscosity mu_i(T) uses hard-coded polynomial coefficients
			// (viscosity_coefficients.h).

			if (adsorbed_heat_capacity_.find(component) == adsorbed_heat_capacity_.end()) {
				adsorbed_heat_capacity_[component] = 0.0;
      }
		}
	}

	bool Fluid::PerformChecks(std::string& error_message) const {
		if (components_.empty()) {
			error_message += "Component list is empty. You need to add at least one component to the system. ";
			return false;
		}
		if (gas_heat_capacity_mode_ == GasHeatCapacityMode::CONSTANT) {
			for (const auto& c : components_) {
				auto it = gas_heat_capacity_.find(c);
				if (it != gas_heat_capacity_.end() && !(it->second.Get() > 0.0)) {
					error_message += "The constant gas heat capacity of " + c + " must be positive. ";
					return false;
				}
			}
		}
		if (viscosity_mode_ == ViscosityMode::CONSTANT && !(viscosity_.Get() > 0.0)) {
			error_message += "The constant gas viscosity must be positive. ";
			return false;
		}
		if (thermal_conductivity_mode_ == GasThermalConductivityMode::CONSTANT && !(thermal_conductivity_.Get() > 0.0)) {
			error_message += "The constant gas thermal conductivity must be positive. ";
			return false;
		}
		if (!WallFilmChecks(error_message)) return false;
		if (!HoldupChecks(error_message)) return false;
		if (!LiquidChecks(error_message)) return false;
		if (!UserComponentChecks(error_message)) return false;
		if (!EquationOfStateChecks(error_message)) return false;

		return true;
	}

	bool Fluid::LiquidChecks(std::string& error_message) const {
		if (!IsLiquid()) return true;
		const std::string& solvent = Solvent();
		if (!SolventLiquidProperties()) {
			error_message += "A liquid fluid (fluid.phase = liquid) takes its properties from its solvent, the first "
			                 "component (" + solvent + "), which has no liquid data. Put a solvent with liquid data "
			                 "first. ";
			return false;
		}
		if (wall_film_.Any() || holdup_.Any()) {
			error_message += "A liquid fluid (fluid.phase = liquid) cannot condense on the wall or the solid: turn "
			                 "off condensation.wall_film and condensation.holdup. ";
			return false;
		}
		if (heat_of_adsorption_convention_ == HeatOfAdsorptionConvention::ISOSTERIC_RT) {
			error_message += "The heat of adsorption convention isosteric_rt (q_st = -dU + R T) is an ideal-gas relation; "
			                 "a liquid fluid (fluid.phase = liquid) takes isosteric or internal_energy. ";
			return false;
		}
		if (!(liquid_reference_temperature_.Get() > 0.0) || !(liquid_reference_pressure_.Get() > 0.0)) {
			error_message += "The liquid reference temperature and pressure (fluid.liquid_reference_temperature, "
			                 "fluid.liquid_reference_pressure) must be positive. ";
			return false;
		}
		const WeaklyCompressibleLiquidEOS eos = LiquidEquationOfState();
		if (!(eos.v0 > 0.0) || !(eos.bT > 0.0) || !std::isfinite(eos.aP)) {
			error_message += "The liquid molar volume and compressibility (fluid.liquid_molar_volume, "
			                 "fluid.liquid_compressibility) must be positive (0 = from the solvent's data), and the "
			                 "expansivity finite. ";
			return false;
		}
		if (!(AssociationFactor() > 0.0)) {
			error_message += "The Wilke-Chang association factor (fluid.liquid_association_factor) must be positive "
			                 "(0 = auto). ";
			return false;
		}
		for (const auto& [c, v] : solute_molar_volume_)
			if (v.Get() < 0.0) {
				error_message += "The solute molar volume of " + c + " (fluid.solute_molar_volume) must not be negative "
				                 "(0 = auto). ";
				return false;
			}
		for (const auto& [c, v] : solute_diffusivity_)
			if (!(v.Get() >= 0.0)) {
				error_message += "The diffusivity of " + c + " (fluid.solute_diffusivity) must not be negative "
				                 "(0 = Wilke-Chang). ";
				return false;
			}
		for (const auto& [c, v] : component_abstol_)
			if (!(v.Get() >= 0.0)) {
				error_message += "The absolute tolerance of " + c + " (fluid.component_abstol) must not be negative "
				                 "(0 = auto). ";
				return false;
			}
		return true;
	}

	std::string UserComponentNameError(const std::string& name) {
		if (name.empty() || name.size() > UserComponent::kMaxNameLength)
			return "a user component name has 1 to " + std::to_string(UserComponent::kMaxNameLength) +
			       " characters, not " + std::to_string(name.size());
		if (!std::isalnum(static_cast<unsigned char>(name.front())))
			return "a user component name starts with a letter or a digit ('" + name + "')";
		for (char ch : name) {
			const bool ok = std::isalnum(static_cast<unsigned char>(ch)) ||
			                kUserComponentNameCharacters.find(ch) != std::string_view::npos;
			if (!ok)
				return std::string("a user component name has only letters, digits and the characters ") +
				       std::string(kUserComponentNameCharacters) + " ('" + name + "' has '" + ch + "')";
		}
		return "";
	}

	namespace {
		bool EqualsNoCase(std::string_view a, std::string_view b) {
			if (a.size() != b.size()) return false;
			for (size_t i = 0; i < a.size(); ++i)
				if (std::tolower(static_cast<unsigned char>(a[i])) != std::tolower(static_cast<unsigned char>(b[i])))
					return false;
			return true;
		}
	}  // namespace

	std::string TableComponentCollision(const std::string& name) {
		for (const auto& c : kComponentProperties) {
			if (EqualsNoCase(name, c.name) || EqualsNoCase(name, c.coolprop_name) || EqualsNoCase(name, c.formula))
				return std::string(c.name);
			std::string_view aliases = c.aliases;
			while (!aliases.empty()) {
				const size_t comma = aliases.find(',');
				const std::string_view alias = aliases.substr(0, comma);
				if (!alias.empty() && EqualsNoCase(name, alias)) return std::string(c.name);
				if (comma == std::string_view::npos) break;
				aliases.remove_prefix(comma + 1);
			}
		}
		for (const auto& [old_name, new_name] : Components::renamedComponents)
			if (EqualsNoCase(name, old_name)) return new_name;
		for (const auto& [old_name, why] : Components::removedComponents)
			if (EqualsNoCase(name, old_name)) return old_name;
		return "";
	}

	const UserComponent* Fluid::FindUserComponent(const std::string& name) const {
		for (const auto& u : user_components_)
			if (u.name == name) return &u;
		return nullptr;
	}

	UserComponent* Fluid::FindUserComponent(const std::string& name) {
		for (auto& u : user_components_)
			if (u.name == name) return &u;
		return nullptr;
	}

	double Fluid::ComponentMolarMass(const std::string& name) const {
		if (const ComponentProperties* c = FindComponentProperties(name)) return c->molar_mass;
		if (const UserComponent* u = FindUserComponent(name)) return u->molar_mass.Get();
		return 0.0;
	}

	double Fluid::SoluteDiffusivity(const std::string& component) const {
		auto it = solute_diffusivity_.find(component);
		return it == solute_diffusivity_.end() ? 0.0 : it->second.Get();
	}

	double Fluid::ComponentAbsoluteTolerance(const std::string& component) const {
		auto it = component_abstol_.find(component);
		return it == component_abstol_.end() ? 0.0 : it->second.Get();
	}

	double Fluid::MassConcentrationPerMoleFraction(const std::string& component) const {
		if (!IsLiquid()) return 0.0;
		const double M = ComponentMolarMass(component);
		const double v0 = LiquidEquationOfState().v0;
		if (!(M > 0.0) || !(v0 > 0.0) || !std::isfinite(v0)) return 0.0;
		return M / v0;
	}

	bool Fluid::UserComponentChecks(std::string& error_message) const {
		for (const auto& c : components_) {
			if (FindComponentProperties(c) || IsUserComponent(c)) continue;
			error_message += "The component " + c + " is not in the engine's component table and has no user "
			                 "definition (fluid.user_component). ";
			return false;
		}
		if (user_components_.empty()) return true;
		if (!IsLiquid()) {
			error_message += "User components (" + user_components_.front().name + ") are for a liquid fluid only "
			                 "(fluid.phase = liquid); a gas takes its properties from the component table. ";
			return false;
		}
		for (size_t i = 0; i < user_components_.size(); ++i) {
			const UserComponent& u = user_components_[i];
			const std::string why = UserComponentNameError(u.name);
			if (!why.empty()) {
				error_message += "Invalid user component name: " + why + ". ";
				return false;
			}
			const std::string table = TableComponentCollision(u.name);
			if (!table.empty()) {
				error_message += "The user component name " + u.name + " is the name, formula or an alias of the "
				                 "table component " + table + ". Use " + table + " or another name. ";
				return false;
			}
			for (size_t j = 0; j < i; ++j)
				if (EqualsNoCase(u.name, user_components_[j].name)) {
					error_message += "Two user components have the name " + u.name + " (names are compared without "
					                 "regard to case). ";
					return false;
				}
			if (!(u.molar_mass.Get() > 0.0) || !std::isfinite(u.molar_mass.Get())) {
				error_message += "The molar mass of the user component " + u.name +
				                 " (fluid.user_component[" + u.name + "].molar_mass) must be positive. ";
				return false;
			}
			if (!components_.empty() && components_.front() == u.name) {
				error_message += "The user component " + u.name + " is the solvent (the first component) of the "
				                 "liquid, but a user component has no liquid data. Put a solvent from the table "
				                 "(e.g. Water) first. ";
				return false;
			}
			auto va = solute_molar_volume_.find(u.name);
			auto d = solute_diffusivity_.find(u.name);
			const bool has_va = va != solute_molar_volume_.end() && va->second.Get() > 0.0;
			const bool has_d = d != solute_diffusivity_.end() && d->second.Get() > 0.0;
			if (!has_va && !has_d) {
				error_message += "The user component " + u.name + " needs its molar volume at the normal boiling "
				                 "point (fluid.solute_molar_volume[" + u.name + "], for the Wilke-Chang diffusivity) or "
				                 "a constant diffusivity (fluid.solute_diffusivity[" + u.name + "]). ";
				return false;
			}
		}
		return true;
	}

	bool Fluid::WallFilmChecks(std::string& error_message) const {
		if (!wall_film_.Any()) return true;
		if (wall_film_.components.size() > 1) {
			error_message += "Only one component can condense on the wall (condensation.wall_film.enabled), not " +
			                 std::to_string(wall_film_.components.size()) + ". ";
			return false;
		}
		const std::string& c = wall_film_.components.front();
		if (!IsComponentInList(c)) {
			error_message += "The wall film component " + c + " is not a component of the deck. ";
			return false;
		}
		const ComponentProperties* props = FindComponentProperties(c);
		if (!props || !props->p_sat.valid) {
			error_message += c + " has no saturation curve, so it cannot condense on the wall. ";
			return false;
		}
		if (!FindLiquidProperties(c)) {
			error_message += c + " has no liquid data (heat capacity), so it cannot condense on the wall. ";
			return false;
		}
		if (!(wall_film_.rate_multiplier.Get() > 0.0)) {
			error_message += "The wall film rate multiplier (condensation.wall_film.rate_multiplier) must be positive. ";
			return false;
		}
		if (!(wall_film_.evaporation_holdup.Get() > 0.0)) {
			error_message += "The wall film evaporation hold-up (condensation.wall_film.evaporation_holdup) must be "
			                 "positive. ";
			return false;
		}
		return true;
	}

	bool Fluid::HoldupChecks(std::string& error_message) const {
		if (!holdup_.Any()) return true;
		if (holdup_.components.size() > 1) {
			error_message += "Only one component can condense on the solid (condensation.holdup.enabled), not " +
			                 std::to_string(holdup_.components.size()) + ". ";
			return false;
		}
		const std::string& c = holdup_.components.front();
		if (!IsComponentInList(c)) {
			error_message += "The liquid hold-up component " + c + " is not a component of the deck. ";
			return false;
		}
		if (wall_film_.Any() && !wall_film_.Enabled(c)) {
			error_message += "The wall film (" + wall_film_.components.front() + ") and the liquid hold-up (" + c +
			                 ") must condense the same component. ";
			return false;
		}
		const ComponentProperties* props = FindComponentProperties(c);
		if (!props || !props->p_sat.valid) {
			error_message += c + " has no saturation curve, so it cannot condense on the solid. ";
			return false;
		}
		if (!FindLiquidProperties(c)) {
			error_message += c + " has no liquid data (heat capacity, density), so it cannot condense on the solid. ";
			return false;
		}
		if (!(holdup_.rate_multiplier.Get() > 0.0)) {
			error_message += "The liquid hold-up rate multiplier (condensation.holdup.rate_multiplier) must be positive. ";
			return false;
		}
		if (!(holdup_.evaporation_holdup.Get() > 0.0)) {
			error_message += "The liquid hold-up evaporation hold-up (condensation.holdup.evaporation_holdup) must be "
			                 "positive. ";
			return false;
		}
		if (!(holdup_.max_holdup.Get() >= 0.0)) {
			error_message += "The maximum liquid hold-up (condensation.holdup.max_holdup) must not be negative "
			                 "(0 = auto). ";
			return false;
		}
		return true;
	}

	bool Fluid::IsComponentValid(const std::string& component_name) const {
		for (const auto& component : Components::componentNames) {
			if (component == component_name)
				return true;
		}

		return IsUserComponent(component_name);
	}

	bool Fluid::IsComponentInList(const std::string& component_name) const {
		for (const auto& component : components_) {
			if (component == component_name)
				return true;
		}

		return false;
	}

} // end adsim namespace
