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
	}

	void Fluid::RemoveComponent(const std::string& component_name) {
		assert(IsComponentValid(component_name));

    if (!IsComponentInList(component_name)) 
			return;
		components_.erase(std::find(components_.begin(), components_.end(), component_name));
		wall_film_.SetEnabled(component_name, false);
		holdup_.SetEnabled(component_name, false);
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
