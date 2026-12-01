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
	}

	void Fluid::RemoveComponent(const std::string& component_name) {
		assert(IsComponentValid(component_name));

    if (!IsComponentInList(component_name)) 
			return;
		components_.erase(std::find(components_.begin(), components_.end(), component_name));
		wall_film_.SetEnabled(component_name, false);
		holdup_.SetEnabled(component_name, false);
		solute_molar_volume_.erase(component_name);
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

	FluidEquationOfState Fluid::EquationOfStateForRun() const {
		FluidEquationOfState eos;
		eos.liquid = IsLiquid();
		if (eos.liquid) eos.liquid_eos = LiquidEquationOfState();
		return eos;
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
			molar_mass_[component] = GetMolarMass(component);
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
		if (!WallFilmChecks(error_message)) return false;
		if (!HoldupChecks(error_message)) return false;
		if (!LiquidChecks(error_message)) return false;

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

		return false;
	}

	bool Fluid::IsComponentInList(const std::string& component_name) const {
		for (const auto& component : components_) {
			if (component == component_name)
				return true;
		}

		return false;
	}

} // end adsim namespace
