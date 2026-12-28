/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// STL includes
#include <string>
#include <string_view>
#include <vector>
#include <algorithm>
#include <array>
#include <map>
#include <unordered_map>
#include <functional>
#include <fstream>
#include <cctype>
#include <cmath>
#include <iostream>

// Eigen includes
#include <Eigen/Core>

// Cereal includes
#include <cereal/types/vector.hpp>
#include <cereal/types/unordered_map.hpp>

#include "adsim/math/constants.h"
#include "adsim/math/expression_param.h"
#include "adsim/math/sorted_map_archive.h"
#include "adsim/objects/viscosity_coefficients.h"
#include "adsim/objects/ideal_gas_heat_capacity.h"
#include "adsim/objects/thermal_conductivity_coefficients.h"
#include "adsim/objects/component_properties.h"
#include "adsim/equations/equation_of_state.h"
#include <cereal/types/memory.hpp>
#include <cereal/types/string.hpp>
#include <cereal/types/base_class.hpp>
#include <cereal/access.hpp>
#include <cereal/cereal.hpp>
#include <stdexcept>


namespace adsim {

  // Source of a Lennard-Jones (eps/k, sigma) pair.
  enum class LJSource {
    Svehla1962,        // NASA TR R-132, Table I(a), pp. 20-24
    CoolPropOctane,    // CoolProp fluid file n-Octane, viscosity fit (Huber et al. 2004)
    CoolPropToluene,   // CoolProp fluid file Toluene, viscosity fit (Avgeri et al. 2015)
    IsomerStandIn      // estimate: the n-pentane row stands in for the isomer
  };

  // Lennard-Jones parameters of a component (not in component_properties.h)
  struct ComponentData  {
    // Defaults for a name the table does not have: the air row of TR R-132.
    double eps = 78.6; // = e/k_b [=] [K]
    double sigma = 3.711; // = [Angstrom]
    // Where the (eps, sigma) pair comes from. One source per parameter set:
    // NASA TR R-132 for every component, except the three listed in LJSource.
    LJSource source = LJSource::Svehla1962;
  };

  namespace Components{
    // NOTE: these are `inline` (C++17) so the whole program shares ONE instance.
    // With `static` each translation unit got its own copy, so eps/sigma edits
    // made through the wasm contract layer never reached the copy read by
    // binary_diffusion_model.cpp.
    inline std::vector<std::string> componentNames = {
      "Ammonia", 
      "Argon", 
      "Benzene",
      "Butane", 
      "CarbonDioxide", 
      "CarbonMonoxide",
      "Cyclohexane",
      "Ethane", 
      "Ethanol",
      "Ethylene", 
      "Fluorine",
      "Helium", 
      "Hydrogen", 
      "HydrogenSulfide", 
      "Isobutane", 
      "Isopentane", 
      "Krypton",
      "Methane", 
      "Methanol", 
      "Neon", 
      "Nitrogen", 
      "NitrousOxide", 
      "Octane", 
      "Oxygen",
      "Pentane", 
      "Propane", 
      "Propylene", 
      "SulfurDioxide", 
      "SulfurHexafluoride", 
      "Toluene", 
      "Water", 
      "Xenon"
    };

    // Lennard-Jones parameters (eps/k [K], sigma [Angstrom]).
    // Source: Svehla RA. Estimated Viscosities and Thermal Conductivities of
    // Gases at High Temperatures. NASA TR R-132 (1962), Table I(a) "Force
    // constants for molecules", pp. 20-24 (public domain). Exceptions, which
    // are not in TR R-132 (see `source` and LennardJonesCitation):
    //   Octane      CoolProp viscosity-fit pair, fluid file n-Octane
    //               (Huber et al., Fluid Phase Equilib. 224, 2004)
    //   Toluene     CoolProp viscosity-fit pair, fluid file Toluene
    //               (Avgeri et al., J. Phys. Chem. Ref. Data 44, 2015)
    //   Isopentane  n-pentane row of TR R-132 (p. 21), an isomer stand-in
    //
    // These Lennard-Jones parameters are fixed physical constants, so the table
    // is `const`: it must never be mutated at runtime. Keeping it immutable is
    // what prevents per-run edits from leaking between decks (the table is
    // process-global and is not part of any deck's serialized state).
    inline const std::unordered_map<std::string, ComponentData> componentData = {

      { "Acetone",            { 560.2, 4.600 } },  // CH3COCH3
      { "Acetylene",          { 231.8, 4.033 } },  // C2H2
      { "Air",                {  78.6, 3.711 } },
      { "Ammonia",            { 558.3, 2.900 } },  // NH3
      { "Argon",              {  93.3, 3.542 } },  // Ar
      { "Arsine",             { 259.8, 4.145 } },  // AsH3

      { "Benzene",            { 412.3, 5.349 } },  // C6H6
      { "BoronChloride",      { 337.7, 5.127 } },  // BCl3
      { "BoronFluoride",      { 186.3, 4.198 } },  // BF3
      { "Bromine",            { 507.9, 4.296 } },  // Br2
      { "Butane",             { 531.4, 4.687 } },  // n-C4H10

      { "CarbonDisulfide",    { 467.0, 4.483 } },  // CS2
      { "CarbonDioxide",      { 195.2, 3.941 } },  // CO2
      { "CarbonMonoxide",     {  91.7, 3.690 } },  // CO
      { "CarbonTetrachloride",{ 322.7, 5.947 } },  // CCl4
      { "CarbonTetrafluoride",{ 134.0, 4.662 } },  // CF4
      { "CarbonylSulfide",    { 336.0, 4.130 } },  // COS
      { "Chloroform",         { 340.2, 5.389 } },  // CHCl3
      { "Chlorine",           { 316.0, 4.217 } },  // Cl2
      { "Cyclohexane",        { 297.1, 6.182 } },  // C6H12
      { "Cyclopropane",       { 248.9, 4.807 } },  // C3H6
      { "Cyanogen",           { 348.6, 4.361 } },  // C2N2

      { "DimethylPropane",    { 193.4, 6.464 } },  // 2,2-dimethylpropane, C(CH3)4

      { "Ethane",             { 215.7, 4.443 } },  // C2H6
      { "Ethanol",            { 362.6, 4.530 } },  // C2H5OH
      { "EthylAcetate",       { 521.3, 5.205 } },  // CH3COOC2H5
      { "EthylChloride",      { 300.0, 4.898 } },  // C2H5Cl
      { "EthylEther",         { 313.8, 5.678 } },  // CH3OCH2CH3
      { "Ethylene",           { 224.7, 4.163 } },  // C2H4

      { "Fluorine",           { 112.6, 3.357 } },  // F2

      { "Helium",             { 10.22, 2.551 } }, // He
      { "Hydrogen",           {  59.7, 2.827 } },  // H2
      { "HydrogenBromide",    { 449.0, 3.353 } },  // HBr
      { "HydrogenChloride",   { 344.7, 3.339 } },  // HCl
      { "HydrogenCyanide",    { 569.1, 3.630 } },  // HCN
      { "HydrogenFluoride",   { 330.0, 3.148 } },  // HF
      { "HydrogenIodide",     { 288.7, 4.211 } },  // HI
      { "HydrogenPeroxide",   { 289.3, 4.196 } },  // H2O2
      { "HydrogenSulfide",    { 301.1, 3.623 } },  // H2S

      { "Iodine",             { 474.2, 5.160 } },  // I2
      { "Isobutane",          { 330.1, 5.278 } },  // iso-C4H10
      { "Isopentane",         { 341.1, 5.784, LJSource::IsomerStandIn } },  // n-C5H12 row of TR R-132 (estimate)

      { "Krypton",            { 178.9, 3.655 } },  // Kr

      { "Mercury",            { 750.0, 2.969 } },  // Hg
      { "MercuricBromide",    { 686.2, 5.080 } },  // HgBr2
      { "MercuricChloride",   { 750.0, 4.550 } },  // HgCl2
      { "MercuricIodide",     { 695.6, 5.625 } },  // HgI2
      { "Methane",            { 148.6, 3.758 } },  // CH4
      { "Methanol",           { 481.8, 3.626 } },  // CH3OH
      { "MethylAcetate",      { 469.8, 4.936 } },  // CH3COOCH3
      { "MethylAcetylene",    { 251.8, 4.761 } },  // CH3CCH
      { "MethylBorate",       { 396.7, 5.503 } },  // B(OCH3)3
      { "MethylBromide",      { 449.2, 4.118 } },  // CH3Br
      { "MethylChloride",     { 350.0, 4.182 } },  // CH3Cl
      { "MethylEther",        { 395.0, 4.307 } },  // CH3OCH3

      { "Neon",               {  32.8, 2.820 } },  // Ne
      { "NitricOxide",        { 116.7, 3.492 } },  // NO
      { "Nitrogen",           {  71.4, 3.798 } },  // N2
      { "NitrosylChloride",   { 395.3, 4.112 } },  // NOCl
      { "NitrousOxide",       { 232.4, 3.828 } },  // N2O

      { "Octane",             { 452.09, 6.362, LJSource::CoolPropOctane } },  // CoolProp n-Octane viscosity fit
      { "Oxygen",             { 106.7, 3.467 } },  // O2

      { "Pentane",            { 341.1, 5.784 } },  // n-C5H12
      { "Phosphine",          { 251.5, 3.981 } },  // PH3
      { "Propane",            { 237.1, 5.118 } },  // C3H8
      { "PropylAlcohol",      { 576.7, 4.549 } },  // n-C3H7OH
      { "Propylene",          { 298.9, 4.678 } },  // CH3CHCH3

      { "SiliconHydride",     { 207.6, 4.084 } },  // SiH4
      { "SiliconTetrafluoride",{171.9, 4.880 } },  // SiF4
      { "StannicBromide",     { 563.7, 6.388 } },  // SnBr4

      { "SulfurDioxide",      { 335.4, 4.112 } },  // SO2
      { "SulfurHexafluoride", { 222.1, 5.128 } },  // SF6

      { "Toluene",            { 472.0, 5.240, LJSource::CoolPropToluene } },  // CoolProp Toluene viscosity fit

      { "UraniumHexafluoride",{ 236.8, 5.967 } },  // UF6

      { "Water",              { 809.1, 2.641 } },  // H2O

      { "Xenon",              { 231.0, 4.047 } }   // Xe
    };

    inline LJSource GetComponentDataSource(const std::string& name) {
      auto it = componentData.find(name);
      return it != componentData.end() ? it->second.source : LJSource::Svehla1962;
    }

    // Citation of the Lennard-Jones pair of a component.
    inline std::string LennardJonesCitation(const std::string& name) {
      switch (GetComponentDataSource(name)) {
        case LJSource::CoolPropOctane:
          return "CoolProp fluid file n-Octane viscosity fit (Huber et al., Fluid Phase Equilib. 2004)";
        case LJSource::CoolPropToluene:
          return "CoolProp fluid file Toluene viscosity fit (Avgeri et al., J. Phys. Chem. Ref. Data 2015)";
        case LJSource::IsomerStandIn:
          return "estimate (isomer stand-in): n-pentane row, Svehla 1962, NASA TR R-132 Table I(a), p. 21";
        default:
          return "Svehla 1962, NASA TR R-132 Table I(a), pp. 20-24";
      }
    }

    // Read-only lookup into the constant table. Unknown components fall back to
    // the ComponentData defaults (air), matching the previous operator[]
    // behaviour without inserting into (mutating) the table.
    inline const ComponentData& GetComponentData(const std::string& name) {
      static const ComponentData fallback{};
      auto it = componentData.find(name);
      return it != componentData.end() ? it->second : fallback;
    }

    // Element formula of each component (element symbol -> atoms per
    // molecule), used to check the element balance of a reaction
    // (Reaction::CheckElements). std::map so every listing is in a fixed
    // order.
    inline const std::map<std::string, std::map<std::string, int>> elementFormulas = {
      { "Ammonia",            { {"N", 1}, {"H", 3} } },
      { "Argon",              { {"Ar", 1} } },
      { "Benzene",            { {"C", 6}, {"H", 6} } },
      { "Butane",             { {"C", 4}, {"H", 10} } },
      { "CarbonDioxide",      { {"C", 1}, {"O", 2} } },
      { "CarbonMonoxide",     { {"C", 1}, {"O", 1} } },
      { "Cyclohexane",        { {"C", 6}, {"H", 12} } },
      { "Ethane",             { {"C", 2}, {"H", 6} } },
      { "Ethanol",            { {"C", 2}, {"H", 6}, {"O", 1} } },
      { "Ethylene",           { {"C", 2}, {"H", 4} } },
      { "Fluorine",           { {"F", 2} } },
      { "Helium",             { {"He", 1} } },
      { "Hydrogen",           { {"H", 2} } },
      { "HydrogenSulfide",    { {"H", 2}, {"S", 1} } },
      { "Isobutane",          { {"C", 4}, {"H", 10} } },
      { "Isopentane",         { {"C", 5}, {"H", 12} } },
      { "Krypton",            { {"Kr", 1} } },
      { "Methane",            { {"C", 1}, {"H", 4} } },
      { "Methanol",           { {"C", 1}, {"H", 4}, {"O", 1} } },
      { "Neon",               { {"Ne", 1} } },
      { "Nitrogen",           { {"N", 2} } },
      { "NitrousOxide",       { {"N", 2}, {"O", 1} } },
      { "Octane",             { {"C", 8}, {"H", 18} } },
      { "Oxygen",             { {"O", 2} } },
      { "Pentane",            { {"C", 5}, {"H", 12} } },
      { "Propane",            { {"C", 3}, {"H", 8} } },
      { "Propylene",          { {"C", 3}, {"H", 6} } },
      { "SulfurDioxide",      { {"S", 1}, {"O", 2} } },
      { "SulfurHexafluoride", { {"S", 1}, {"F", 6} } },
      { "Toluene",            { {"C", 7}, {"H", 8} } },
      { "Water",              { {"H", 2}, {"O", 1} } },
      { "Xenon",              { {"Xe", 1} } },
    };

    // The element formula of a component, or nullptr when it has none.
    inline const std::map<std::string, int>* GetElementFormula(const std::string& name) {
      auto it = elementFormulas.find(name);
      return it == elementFormulas.end() ? nullptr : &it->second;
    }

    // Components that earlier engines accepted and this one does not, with the
    // reason. A deck that has one fails to load (Fluid::serialize) with an
    // error that names the component.
    inline const std::map<std::string, std::string> removedComponents = {
      { "Hexane", "it had no ideal-gas heat capacity polynomial" },
    };

    // Components that earlier engines accepted and this one replaces with
    // another (old name -> new name). A deck, adsorbent or cycle that has the
    // old name loads with the new one (MigrateRenamedComponents,
    // component_migration.h).
    //   Air  a lumped pseudo-component left from CoolProp: one isotherm for
    //        N2 and O2 together, with no formula. Nitrogen is its inert stand-in.
    inline const std::map<std::string, std::string> renamedComponents = {
      { "Air", "Nitrogen" },
    };

  }

  using Component = std::string;

  enum class AdsorbedHeatCapacityMode {
    CONSTANT,   // Use constant user-defined value from adsorbed_heat_capacity_ [J/(mol-K)]
    GAS_PHASE   // Equal to the component's gas-phase molar heat capacity: Cpa = Cp,i * M_i [J/(mol-K)]
  };

  static const char* AdsorbedHeatCapacityModeList[] = {
    "Constant",
    "Gas phase"
  };

  // Selects which of the two self-consistent forms of the column energy balance
  // to use. Both keep the adsorbed-phase heat capacity in the accumulation term;
  // they differ by a single adsorption source term, paired with the definition of
  // the supplied heat of adsorption:
  //   ISOSTERIC       - heat of adsorption is the isosteric heat q_st; source is
  //                     rho_b * dH * dq/dt (Casas/Mazzotti, Ruthven). Default.
  //   INTERNAL_ENERGY - heat of adsorption is the value of the energy balance of
  //                     Haghpanah 2013 (Eq. A.8) / Ward & Pini, which writes the
  //                     adsorbed phase with the enthalpy Cpa*T - dH and the gas
  //                     with Cpg*T (both from 0 K). A mole that moves from the
  //                     fluid to the adsorbed phase at T then releases
  //                     q_st = dH + (Cpf - Cpa)*T, with Cpf the component's
  //                     fluid-phase molar heat capacity
  //                     (Fluid::FluidMolarHeatCapacity); the source is
  //                     rho_b * (dH + (Cpf - Cpa)*T) * dq/dt. With Cpa = Cpf
  //                     (the usual choice of those papers) it equals ISOSTERIC.
  //                     Before 0.19.1 the source was rho_b * (dH - Cpa*T) * dq/dt,
  //                     which took the paper's -Cpa*T*dq/dt term without the
  //                     +Cpg*T*dq/dt that its gas balance carries through dP/dt.
  // The convention must match the value stored in the adsorbent heat_of_adsorption_.
  //   ISOSTERIC_RT    - the supplied value is -dU, the internal energy of
  //                     adsorption, and the isosteric heat follows the ideal-gas
  //                     relation q_st = -dU + R*T at the local temperature of the
  //                     adsorbed phase; source is rho_b * (-dU + R*T) * dq/dt
  //                     (PEESEgroup / Yancy-Caballero 2020, whose energy balance
  //                     writes the source as -(dU - R*T)).
  //   ISOSTERIC_RT_SENSIBLE - the supplied value is -dU, and the source also
  //                     carries the sensible-heat difference between the local
  //                     gas mixture and the adsorbed component:
  //                     rho_b * (-dU + R*T + (Cpg_m - Cpa) * T) * dq/dt, with
  //                     Cpg_m the molar heat capacity of the gas mixture in the
  //                     cell (Ward & Pini 2022, Eq. A4, which writes the gas
  //                     enthalpy as omega_g C_p,g T). New in 0.19.
  enum class HeatOfAdsorptionConvention {
    ISOSTERIC,
    INTERNAL_ENERGY,
    ISOSTERIC_RT,
    ISOSTERIC_RT_SENSIBLE
  };

  static const char* HeatOfAdsorptionConventionList[] = {
    "Isosteric",
    "Internal energy",
    "Isosteric from -dU + RT",
    "-dU + RT with the gas and adsorbed sensible heats"
  };

  // Source of the pure-component gas heat capacities C_p,i.
  //   IDEAL_GAS - the ideal-gas C_p0,i(T) of the NASA 7-coefficient polynomials
  //               (ideal_gas_heat_capacity.h, one set to 1000 K), evaluated at
  //               the local gas temperature in every cell (default). Every
  //               component of Components::componentNames has a polynomial.
  //               Engines up to 0.8 held the CoolProp value for every
  //               component in this mode; COOLPROP is its old name.
  //   CONSTANT  - the user's molar value per component, gas_heat_capacity_
  //               [J/(mol-K)] (e.g. the constant 30.7 J/(mol-K) of
  //               Yancy-Caballero 2020 and Haghpanah 2013).
  enum class GasHeatCapacityMode {
    IDEAL_GAS = 0,
    COOLPROP = IDEAL_GAS,  // old name of IDEAL_GAS
    CONSTANT = 1
  };

  // Display names (front ends); the registry names are "ideal_gas,constant"
  // ("coolprop" is still accepted for ideal_gas).
  static const char* GasHeatCapacityModeList[] = {
    "Ideal gas",
    "User defined"
  };

  // Source of the gas mixture viscosity.
  //   POLYNOMIAL - mole-fraction average of the pure-component mu_i(T)
  //                polynomials (default; viscosity_coefficients.h).
  //   CONSTANT   - the user's mixture value viscosity_ [Pa-s], the same in
  //                every cell at every temperature and composition.
  enum class ViscosityMode {
    POLYNOMIAL,
    CONSTANT
  };

  // Display names (front ends); the registry names are "polynomial,constant".
  // The polynomials are fits to CoolProp's dilute-gas correlations, or to the
  // NASA CEA transport data for the components CoolProp has no viscosity model
  // for (viscosity_coefficients.h, scripts/gen_transport_coefficients.py).
  static const char* ViscosityModeList[] = {
    "Polynomial",
    "User defined"
  };

  // Source of the gas mixture thermal conductivity.
  //   POLYNOMIAL - mole-fraction average of the pure-component k_i(T)
  //                polynomials (default; thermal_conductivity_coefficients.h).
  //   CONSTANT   - the user's mixture value thermal_conductivity_ [W/(m.K)],
  //                the same in every cell at every temperature and composition.
  // The registry names are "polynomial,constant".
  enum class GasThermalConductivityMode {
    POLYNOMIAL,
    CONSTANT
  };

  // The phase of the fluid in the bed. GAS uses the ideal-gas law; LIQUID a
  // weakly compressible liquid (WeaklyCompressibleLiquidEOS) with liquid
  // properties of the solvent (the deck's first component). Never renumber.
  enum class FluidPhase {
    GAS = 0,
    LIQUID = 1
  };

  // Display names (front ends); the registry names are "gas,liquid".
  static const char* FluidPhaseList[] = {
    "Gas",
    "Liquid"
  };

  // The equation of state of a gas (FluidPhase::GAS). IDEAL_GAS is the
  // ideal-gas law C = P / (R T). The two cubics (CubicEOS,
  // equation_of_state.h) make the balances, the energy balance and the
  // closures exact for a real gas; every component then needs its critical
  // temperature, critical pressure and acentric factor
  // (component_properties.h). Never renumber.
  enum class GasEquationOfState {
    IDEAL_GAS = 0,
    PENG_ROBINSON = 1,
    SOAVE_REDLICH_KWONG = 2
  };

  // Display names (front ends); the registry names are
  // "ideal_gas,peng_robinson,soave_redlich_kwong".
  static const char* GasEquationOfStateList[] = {
    "Ideal gas",
    "Peng-Robinson",
    "Soave-Redlich-Kwong"
  };

  class InitialConditions;
  struct LiquidProperties;

  // Condensation of a vapour on the inner column wall as a static liquid film
  // (equations/wall_film.h). Off for every component by default. The film
  // has mass and heat capacity only: it does not drain, it does not reduce
  // the gas void and it does not conduct heat along the wall.
  struct WallFilmCondensation {
    static constexpr double kDefaultRateMultiplier = 1.0;
    static constexpr double kDefaultEvaporationHoldup = 1e-3;  // [mol/m2]
    // The components that condense on the wall, sorted. A deck check
    // (Fluid::PerformChecks) allows at most one.
    std::vector<std::string> components{};
    // f_c [-]: multiplies the Chilton-Colburn mass-transfer coefficient.
    ExpressionParam rate_multiplier{kDefaultRateMultiplier};
    // L_eps [mol/m2]: the hold-up below which evaporation slows down
    // smoothly, phi = L_w / (L_w + L_eps).
    ExpressionParam evaporation_holdup{kDefaultEvaporationHoldup};

    bool Enabled(const std::string& component) const {
      return std::find(components.begin(), components.end(), component) != components.end();
    }
    bool Any() const { return !components.empty(); }
    void SetEnabled(const std::string& component, bool on) {
      auto it = std::lower_bound(components.begin(), components.end(), component);
      const bool present = it != components.end() && *it == component;
      if (on && !present) components.insert(it, component);
      if (!on && present) components.erase(it);
    }
  };

  // Condensation of a vapour on the solid as an immobile bulk liquid hold-up
  // L [mol per m3 of bed] in each packed cell (UpdateLiquidHoldup; the rate
  // and switch of equations/wall_film.h). Off for every component by
  // default. L is only the condensate above saturation (capillary
  // condensation below it stays in the isotherm). It has mass, heat capacity
  // and latent heat only: it does not drain, does not reduce the gas void,
  // does not block adsorption and does not dissolve gases, and the isotherms
  // read the adsorbed loading, never L.
  struct LiquidHoldupCondensation {
    static constexpr double kDefaultRateMultiplier = 1.0;
    static constexpr double kDefaultEvaporationHoldup = 1e-3;  // [mol/m3]
    static constexpr double kDefaultMaxHoldup = 0.0;           // [mol/m3]; 0 = auto
    // The components that condense on the solid, sorted. A deck check
    // (Fluid::PerformChecks) allows at most one.
    std::vector<std::string> components{};
    // f_c [-]: multiplies the film coefficient k_c = Sh D / l.
    ExpressionParam rate_multiplier{kDefaultRateMultiplier};
    // L_eps [mol/m3]: the hold-up below which evaporation slows down
    // smoothly, phi = L / (L + L_eps).
    ExpressionParam evaporation_holdup{kDefaultEvaporationHoldup};
    // L_max [mol/m3 of bed]: the hold-up above which the LIQUID_HOLDUP
    // run-health warning fires. 0 = auto: the pore volume the adsorbed phase
    // does not fill, (1 - eb) ep rho_L,sat(T) - rho_b q, per cell. It does not
    // limit L in the equations.
    ExpressionParam max_holdup{kDefaultMaxHoldup};

    bool Enabled(const std::string& component) const {
      return std::find(components.begin(), components.end(), component) != components.end();
    }
    bool Any() const { return !components.empty(); }
    void SetEnabled(const std::string& component, bool on) {
      auto it = std::lower_bound(components.begin(), components.end(), component);
      const bool present = it != components.end() && *it == component;
      if (on && !present) components.insert(it, component);
      if (!on && present) components.erase(it);
    }
  };

  // A solute that the generated component table (component_properties.h)
  // does not have, such as a PFAS, phenol or a dye, defined by the user on a
  // liquid deck (Fluid version 8). It has a molar mass and an optional
  // formula, which is for display only. Its liquid molar volume V_A is
  // Fluid::solute_molar_volume_ and its constant diffusivity
  // Fluid::solute_diffusivity_ (one of the two must be set; Fluid::
  // UserComponentChecks). It has no saturation curve, no liquid data and no
  // ideal-gas heat capacity, so it cannot be the solvent or condense.
  struct UserComponent {
    // At most this many characters, from kUserComponentNameCharacters, the
    // first one a letter or a digit ("6:2-FTS", "PFOA", "Phenol").
    static constexpr size_t kMaxNameLength = 40;
    std::string name;
    ExpressionParam molar_mass{0.0};  // [kg/mol]
    std::string formula;              // optional, display only

    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const /*version*/) {
      ar(cereal::make_nvp("Name", name), cereal::make_nvp("Molar_Mass", molar_mass),
         cereal::make_nvp("Formula", formula));
    }
  };

  // The characters a user component name can have, besides letters and digits.
  inline constexpr std::string_view kUserComponentNameCharacters = "_.:+-";

  // "" when `name` is a valid user component name, else why it is not
  // (characters, length). Does not look for collisions.
  std::string UserComponentNameError(const std::string& name);
  // The table component (component_properties.h) whose name, formula or one
  // of whose CoolProp aliases equals `name` without regard to case, or the
  // old name of a renamed or removed component; "" when there is none.
  std::string TableComponentCollision(const std::string& name);

  class Fluid {
  public:
    // Fallback seed of a constant gas heat capacity [J/(mol-K)]: 7/2 R, the
    // ideal diatomic gas, for a component without a NASA polynomial.
    static constexpr double kDefaultGasHeatCapacity = 29.1;
    // Temperature of the seed of a constant gas heat capacity [K] (25 degC).
    static constexpr double kGasHeatCapacitySeedTemperature = 298.15;

    // Throws std::invalid_argument for a name ending in '*' (the suffix of an
    // adsorbed species key, objects/reaction.h).
    void AddComponent(const std::string& component_name);
    void RemoveComponent(const std::string& component_name);
    void Initialise(InitialConditions& ic);
    bool PerformChecks(std::string& error_message) const;
    // The wall-film part of PerformChecks: at most one condensing component,
    // with a saturation curve and liquid data, and positive f_c and L_eps.
    bool WallFilmChecks(std::string& error_message) const;
    // The hold-up part of PerformChecks: at most one component condensing on
    // the solid, with a saturation curve and liquid data, positive f_c and
    // L_eps, L_max >= 0, and the same component as the wall film when both
    // are on.
    bool HoldupChecks(std::string& error_message) const;
    // The liquid part of PerformChecks (phase_ == LIQUID): a solvent with
    // liquid data, no condensation, no ISOSTERIC_RT, positive EOS constants.
    bool LiquidChecks(std::string& error_message) const;
    // The user-component part of PerformChecks: every component is in the
    // table or defined; definitions only on a liquid deck, never the solvent,
    // a valid and unique name that is not a table name or alias, a positive
    // molar mass, and a positive V_A or diffusivity.
    bool UserComponentChecks(std::string& error_message) const;

    // ---- user components (version 8) ---------------------------------------
    // The definition of `name`, or null for a table component or an unknown name.
    const UserComponent* FindUserComponent(const std::string& name) const;
    UserComponent* FindUserComponent(const std::string& name);
    bool IsUserComponent(const std::string& name) const { return FindUserComponent(name) != nullptr; }
    // Molar mass [kg/mol] of `name`: the table's, else the user definition's,
    // else 0. The one molar-mass lookup for code that can see a liquid deck.
    double ComponentMolarMass(const std::string& name) const;
    // The constant diffusivity of `component` in the solvent [m2/s], or 0
    // when it takes the Wilke-Chang value (liquid decks only).
    double SoluteDiffusivity(const std::string& component) const;
    // The user's absolute tolerance of `component` (mole fraction), or 0
    // when it is automatic (liquid decks only).
    double ComponentAbsoluteTolerance(const std::string& component) const;
    // Mass concentration per mole fraction of `component` at the liquid
    // EOS reference state (T0, P0) [kg/m3]: M_i / v0. The conversion between
    // a mole fraction and a mass concentration of the deck's inlet and
    // initial compositions (c_m,i = x_i M_i / v0). 0 on a gas deck or when it
    // is not defined.
    double MassConcentrationPerMoleFraction(const std::string& component) const;

    // Refresh the cached value of every ExpressionParam owned by the fluid
    // (currently the per-component adsorbed heat capacities). Part of the
    // UserData::EvaluateAllExpressions cascade so the expression string stays
    // the source of truth. Defined inline (EvalContext is complete here).
    void EvaluateExpressions(const EvalContext& ctx) {
      liquid_reference_temperature_.Evaluate(ctx);
      liquid_reference_pressure_.Evaluate(ctx);
      liquid_molar_volume_.Evaluate(ctx);
      liquid_expansivity_.Evaluate(ctx);
      liquid_compressibility_.Evaluate(ctx);
      liquid_association_factor_.Evaluate(ctx);
      for (auto& [c, p] : solute_molar_volume_) p.Evaluate(ctx);
      for (auto& [c, p] : solute_diffusivity_) p.Evaluate(ctx);
      for (auto& [c, p] : component_abstol_) p.Evaluate(ctx);
      for (auto& u : user_components_) u.molar_mass.Evaluate(ctx);
      for (auto& [c, p] : binary_interaction_) p.Evaluate(ctx);
      for (auto& [c, p] : adsorbed_heat_capacity_) p.Evaluate(ctx);
      for (auto& [c, p] : gas_heat_capacity_) p.Evaluate(ctx);
      viscosity_.Evaluate(ctx);
      thermal_conductivity_.Evaluate(ctx);
      wall_film_.rate_multiplier.Evaluate(ctx);
      wall_film_.evaporation_holdup.Evaluate(ctx);
      holdup_.rate_multiplier.Evaluate(ctx);
      holdup_.evaporation_holdup.Evaluate(ctx);
      holdup_.max_holdup.Evaluate(ctx);
    }

    // ---- the liquid phase (phase_ == LIQUID) --------------------------------
    bool IsLiquid() const { return phase_ == FluidPhase::LIQUID; }
    // The solvent of a liquid deck: its first component, or "" without one.
    const std::string& Solvent() const {
      static const std::string none;
      return components_.empty() ? none : components_.front();
    }
    // The saturated-liquid data of the solvent, or null.
    const LiquidProperties* SolventLiquidProperties() const;
    // The constants of the liquid EOS: the user's values, or (for a value of
    // 0, "auto") the solvent's liquid data at (T0, P0) through the
    // liquid_properties.h accessors. Requires a solvent with liquid data when
    // a value is auto (PerformChecks).
    WeaklyCompressibleLiquidEOS LiquidEquationOfState() const;
    // The EOS of a run: the ideal gas, the cubic of equation_of_state_ (with
    // the binary interaction parameters), or the liquid of
    // LiquidEquationOfState. `cubic_override`, when not null, replaces the
    // constants of the cubic (testing only, ModelOptions).
    FluidEquationOfState EquationOfStateForRun(const CubicConstants* cubic_override = nullptr) const;
    // True when the gas takes a cubic equation of state.
    bool IsRealGas() const { return !IsLiquid() && equation_of_state_ != GasEquationOfState::IDEAL_GAS; }
    // k_ij of the components a and b (symmetric; 0 when not set or a == b).
    double BinaryInteraction(const std::string& a, const std::string& b) const;
    // The key of the pair (a, b) in binary_interaction_: the two names in
    // sorted order, separated by '|'.
    static std::string BinaryInteractionKey(const std::string& a, const std::string& b) {
      return a < b ? a + "|" + b : b + "|" + a;
    }
    // The equation-of-state part of PerformChecks: a cubic needs a gas
    // phase, the critical constants and acentric factor of every component,
    // and |k_ij| < 1.
    bool EquationOfStateChecks(std::string& error_message) const;
    // Give every pair of components a k_ij entry (0) when it has none, so
    // that the registry lists one parameter per pair.
    void SeedBinaryInteractions() {
      for (size_t i = 0; i < components_.size(); ++i)
        for (size_t j = i + 1; j < components_.size(); ++j)
          binary_interaction_.try_emplace(BinaryInteractionKey(components_[i], components_[j]), 0.0);
    }
    // The Wilke-Chang association factor of the solvent [-]: the user's value,
    // or (0, auto) 2.6 water, 1.9 methanol, 1.5 ethanol, else 1.0.
    double AssociationFactor() const;
    // The molar volume of `component` at its normal boiling point [m3/mol],
    // the solute volume of the Wilke-Chang diffusivity: the user's value, or
    // (0, auto) the saturated-liquid volume at the temperature where its
    // saturation pressure is 1 atm (kDefaultSoluteMolarVolume without data).
    double SoluteMolarVolume(const std::string& component) const;
    static constexpr double kDefaultSoluteMolarVolume = 3.0e-5;  // [m3/mol]

    // Gas mixture viscosity [Pa-s] of the CONSTANT viscosity mode, or a
    // negative value when the viscosity comes from the polynomials.
    double ConstantViscosity() const {
      return viscosity_mode_ == ViscosityMode::CONSTANT ? viscosity_.Get() : -1.0;
    }

    // Gas mixture thermal conductivity [W/(m.K)] of the CONSTANT mode, or a
    // negative value when the conductivity comes from the polynomials.
    double ConstantThermalConductivity() const {
      return thermal_conductivity_mode_ == GasThermalConductivityMode::CONSTANT ? thermal_conductivity_.Get() : -1.0;
    }

    // Pure-component gas-phase viscosity mu_i(T) [Pa-s] from a hard-coded degree-4
    // polynomial per component (see viscosity_coefficients.h — generated offline
    // by scripts/gen_transport_coefficients.py from CoolProp correlations or NASA
    // CEA transport data, NOT refit at runtime). A polynomial eval is ~1 ns, so
    // the solver evaluates it per cell per residual. Gas viscosity is
    // ~pressure-independent over PSA/TSA swings (<~1% across 0.1-10 bar), so the
    // fit is temperature-only.
    static constexpr double kViscTmin = 150.0; // [K] fit/eval window (no extrapolation)
    static constexpr double kViscTmax = 650.0; // [K]

    // Convenience getter (find + eval). For hot loops, resolve the coefficients
    // once with ViscosityCoeffs() and call EvalViscosity() so the per-cell inner
    // loop does no string hashing / map lookups.
    static double GetComponentViscosity(const std::string& component, double T);
    static const std::array<double, 5>* ViscosityCoeffs(const std::string& component) {
      auto it = kViscosityCoefficients.find(component);
      return it == kViscosityCoefficients.end() ? nullptr : &it->second;
    }
    static double EvalViscosity(const std::array<double, 5>& k, double T) {
      const double Tc = T < kViscTmin ? kViscTmin : (T > kViscTmax ? kViscTmax : T);
      double mu = k[4];                                     // Horner, rising powers
      for (int i = 3; i >= 0; --i) mu = mu * Tc + k[i];
      return mu > 0.0 ? mu : 1.0e-6;                        // guard fit undershoot at edges
    }

    // Pure-component gas-phase thermal conductivity k_i(T) [W/(m.K)], same
    // hard-coded-polynomial scheme as viscosity (see thermal_conductivity_
    // coefficients.h — CoolProp fit or NASA CEA data, the Eucken relation where
    // neither has a conductivity). Same [kViscTmin, kViscTmax] evaluation window.
    static double GetComponentThermalConductivity(const std::string& component, double T);
    static const std::array<double, 5>* ThermalConductivityCoeffs(const std::string& component) {
      auto it = kThermalConductivityCoefficients.find(component);
      return it == kThermalConductivityCoefficients.end() ? nullptr : &it->second;
    }
    static double EvalThermalConductivity(const std::array<double, 5>& k, double T) {
      const double Tc = T < kViscTmin ? kViscTmin : (T > kViscTmax ? kViscTmax : T);
      double kg = k[4];                                     // Horner, rising powers
      for (int i = 3; i >= 0; --i) kg = kg * Tc + k[i];
      return kg > 0.0 ? kg : 1.0e-4;                        // guard fit undershoot at edges
    }

    // ---- ideal-gas heat capacity polynomials (ideal_gas_heat_capacity.h) ----
    // The NASA polynomial of `component`, or null when there is none.
    static const NasaPolynomial* IdealGasCoeffs(const std::string& component) {
      auto it = kIdealGasHeatCapacity.find(component);
      return it == kIdealGasHeatCapacity.end() ? nullptr : &it->second;
    }
    // C_p0(T) [J/(mol.K)]. Outside [t_min, t_max] the value at the nearer limit
    // (no extrapolation of the polynomial).
    static double EvalIdealGasHeatCapacity(const NasaPolynomial& p, double T) {
      const double Tc = T < p.t_min ? p.t_min : (T > p.t_max ? p.t_max : T);
      const auto& a = p.a;
      return constants::kIdealGasConstant * (a[0] + Tc * (a[1] + Tc * (a[2] + Tc * (a[3] + Tc * a[4]))));
    }
    // C_p0(T) as EvalIdealGasHeatCapacity, with the same bits on every
    // platform, for values that are written into a deck (the seed of the
    // constant mode, skarstrom.ideal_gas_heat_capacity). Out of line, in
    // src/objects/ideal_gas_heat_capacity_value.cpp, which is compiled without
    // floating-point contraction (ADSIM_NO_FP_CONTRACT): an inline Horner
    // evaluation is contracted into fused multiply-adds on arm64 (Clang by
    // default, GCC in GNU mode), and the deck value then differed in the last
    // bit from x86-64. The solver keeps the inline EvalIdealGasHeatCapacity.
    static double DeckIdealGasHeatCapacity(const NasaPolynomial& p, double T);
    // Ideal-gas enthalpy H0(T) [J/mol] on the polynomial's datum (TM-4513: the
    // enthalpy of formation at 298.15 K), consistent with
    // EvalIdealGasHeatCapacity: outside [t_min, t_max] it continues linearly
    // with the clamped C_p0, so dH0/dT = C_p0 everywhere. Use differences.
    static double EvalIdealGasEnthalpy(const NasaPolynomial& p, double T) {
      auto h = [&p](double t) {
        const auto& a = p.a;
        return constants::kIdealGasConstant *
               (t * (a[0] + t * (a[1] / 2 + t * (a[2] / 3 + t * (a[3] / 4 + t * a[4] / 5)))) + a[5]);
      };
      if (T < p.t_min) return h(p.t_min) + EvalIdealGasHeatCapacity(p, p.t_min) * (T - p.t_min);
      if (T > p.t_max) return h(p.t_max) + EvalIdealGasHeatCapacity(p, p.t_max) * (T - p.t_max);
      return h(T);
    }

    // Seed of the constant gas heat capacity of `component` [J/(mol-K)]: its
    // ideal-gas C_p0 at 25 degC (kGasHeatCapacitySeedTemperature), rounded to
    // 0.01 J/(mol-K), or kDefaultGasHeatCapacity without a polynomial. The user
    // can change the value; it is only used once the CONSTANT mode is chosen.
    static double DefaultGasHeatCapacity(const std::string& component) {
      const NasaPolynomial* p = IdealGasCoeffs(component);
      if (!p) return kDefaultGasHeatCapacity;
      return std::round(DeckIdealGasHeatCapacity(*p, kGasHeatCapacitySeedTemperature) * 100.0) / 100.0;
    }

    // The polynomial the run uses for `component` (IDEAL_GAS mode), or null:
    // the component then has the constant value of heat_capacity_ (CONSTANT
    // mode). Requires Initialise().
    const NasaPolynomial* HeatCapacityPolynomial(const std::string& component) const {
      auto it = cp_polynomial_.find(component);
      return it == cp_polynomial_.end() ? nullptr : it->second;
    }

    // Gas-phase heat capacity of a pure component on a molar basis at the
    // temperature T [K], C_p,i(T) M_i [J/(mol.K)]: its polynomial, or the
    // constant per-kilogram heat_capacity_ times M_i. Requires Initialise() (a
    // fluid that was not initialised uses heat_capacity_ for every component).
    double MolarHeatCapacity(const std::string& component, double T) const {
      if (const NasaPolynomial* p = HeatCapacityPolynomial(component)) return EvalIdealGasHeatCapacity(*p, T);
      return heat_capacity_.at(component) * molar_mass_.at(component);
    }
    // integral of C_p,i M_i dT from T1 to T2 [J/mol], consistent with
    // MolarHeatCapacity (exact for the polynomial; C_p (T2 - T1) when constant).
    double MolarEnthalpyChange(const std::string& component, double T1, double T2) const {
      if (const NasaPolynomial* p = HeatCapacityPolynomial(component))
        return EvalIdealGasEnthalpy(*p, T2) - EvalIdealGasEnthalpy(*p, T1);
      return heat_capacity_.at(component) * molar_mass_.at(component) * (T2 - T1);
    }

    // integral of the molar heat capacity of `component` in the fluid phase
    // from T1 to T2 [J/mol], consistent with the energy balance: on a liquid
    // (polynomial mode) the solvent's C_p,L(T) (every component has it), by
    // 5-point Gauss-Legendre (exact for the fit inside its window); on a gas
    // MolarEnthalpyChange.
    double FluidMolarEnthalpyChange(const std::string& component, double T1, double T2) const;
    // Molar heat capacity of `component` in the fluid phase at T [J/(mol.K)],
    // the derivative of FluidMolarEnthalpyChange: on a liquid (polynomial
    // mode) the solvent's C_p,L(T); on a gas MolarHeatCapacity.
    double FluidMolarHeatCapacity(const std::string& component, double T) const;

    // Molar heat capacity Cpa of `component` in the adsorbed phase at the
    // adsorbed-phase temperature T [J/(mol.K)]: the gas-phase molar value
    // (GAS_PHASE) or the user's constant (CONSTANT, independent of T).
    double AdsorbedPhaseHeatCapacity(const std::string& component, double T) const {
      return adsorbed_heat_capacity_mode_ == AdsorbedHeatCapacityMode::GAS_PHASE
        ? MolarHeatCapacity(component, T)
        : adsorbed_heat_capacity_.at(component).Get();
    }
    // The polynomial of the adsorbed-phase heat capacity (GAS_PHASE mode with a
    // polynomial), or null when Cpa is a fixed number.
    const NasaPolynomial* AdsorbedPhaseHeatCapacityPolynomial(const std::string& component) const {
      return adsorbed_heat_capacity_mode_ == AdsorbedHeatCapacityMode::GAS_PHASE
        ? HeatCapacityPolynomial(component) : nullptr;
    }

    // Mass-specific heat capacity of a gas mixture [J/(kg.K)]:
    //   C_p,g = sum_i y_i M_i C_p,i / sum_i y_i M_i,
    // the molar mixture heat capacity divided by the mixture molar mass. Mole
    // fractions mix MOLAR heat capacities; mixing the per-kilogram C_p,i by mole
    // fraction is wrong unless every M_i is equal. Takes the two mole-fraction
    // weighted sums, sum_i y_i C_p,i M_i and sum_i y_i M_i, so the solver's hot
    // loop (UpdateHeatCapacity) and MixtureHeatCapacity below share one rule.
    // Returns 0 when the molar-mass sum is not positive (no gas).
    static double MixtureHeatCapacityFromSums(double sum_y_molar_cp, double sum_y_molar_mass) {
      return sum_y_molar_mass > 0.0 ? sum_y_molar_cp / sum_y_molar_mass : 0.0;
    }

    // C_p,g [J/(kg.K)] of the mixture with mole fractions y (component -> y_i;
    // components absent from y count as 0) at the temperature T. Requires
    // Initialise().
    double MixtureHeatCapacity(const std::unordered_map<std::string, double>& y, double T) const {
      double sum_cp = 0.0, sum_m = 0.0;
      for (const auto& [component, yi] : y) {
        sum_cp += yi * MolarHeatCapacity(component, T);
        sum_m += yi * molar_mass_.at(component);
      }
      return MixtureHeatCapacityFromSums(sum_cp, sum_m);
    }

    std::vector<std::string> components_{};
    std::unordered_map<std::string, double> molar_mass_{};
    std::unordered_map<std::string, ExpressionParam> adsorbed_heat_capacity_{}; // [J/(mol-K)] - used when mode is CONSTANT
    // [J/(kg-K)] pure-component, cached by Initialise: the value of the
    // CONSTANT mode (gas_heat_capacity_ / M_i). In the IDEAL_GAS mode, the C_p0
    // of the polynomial at the initial temperature, for display only: the
    // solver evaluates the polynomial (MolarHeatCapacity).
    std::unordered_map<std::string, double> heat_capacity_{};
    // Transient (set by Initialise): the polynomial of each component that has
    // one, in IDEAL_GAS mode. Not serialised.
    std::unordered_map<std::string, const NasaPolynomial*> cp_polynomial_{};
    AdsorbedHeatCapacityMode adsorbed_heat_capacity_mode_ = AdsorbedHeatCapacityMode::CONSTANT;
    HeatOfAdsorptionConvention heat_of_adsorption_convention_ = HeatOfAdsorptionConvention::ISOSTERIC;
    GasHeatCapacityMode gas_heat_capacity_mode_ = GasHeatCapacityMode::COOLPROP;
    std::unordered_map<std::string, ExpressionParam> gas_heat_capacity_{}; // [J/(mol-K)] - used when gas_heat_capacity_mode_ is CONSTANT
    ViscosityMode viscosity_mode_ = ViscosityMode::POLYNOMIAL;
    ExpressionParam viscosity_{1.8e-5}; // [Pa-s] - mixture value, used when viscosity_mode_ is CONSTANT
    // Deck file format version 2 only (the registry); not in serialize below.
    GasThermalConductivityMode thermal_conductivity_mode_ = GasThermalConductivityMode::POLYNOMIAL;
    ExpressionParam thermal_conductivity_{0.025}; // [W/(m-K)] - mixture value, used when thermal_conductivity_mode_ is CONSTANT
    // Condensation on the inner wall (version 5; off by default).
    WallFilmCondensation wall_film_{};
    // Condensation on the solid, the liquid hold-up (version 6; off by default).
    LiquidHoldupCondensation holdup_{};
    // The phase of the fluid (version 7; GAS by default) and the constants of
    // the liquid EOS and the Wilke-Chang diffusivity. A value of 0 is "auto"
    // (from the solvent's liquid data), except T0 and P0.
    FluidPhase phase_ = FluidPhase::GAS;
    ExpressionParam liquid_reference_temperature_{298.15};  // T0 [K]
    ExpressionParam liquid_reference_pressure_{1.0e5};      // P0 [Pa]
    ExpressionParam liquid_molar_volume_{0.0};              // v0 [m3/mol]; 0 = auto
    ExpressionParam liquid_expansivity_{0.0};               // aP [1/K]; 0 = auto
    ExpressionParam liquid_compressibility_{0.0};           // bT [1/Pa]; 0 = auto
    ExpressionParam liquid_association_factor_{0.0};        // phi [-]; 0 = auto
    std::unordered_map<std::string, ExpressionParam> solute_molar_volume_{};  // V_A [m3/mol]; 0 = auto
    // Version 8: the user components, and per component a constant
    // diffusivity in the solvent [m2/s] (0 = Wilke-Chang) and an absolute
    // tolerance of the mole fraction [-] (0 = auto, the trace scaling).
    // Read on liquid decks only.
    std::vector<UserComponent> user_components_{};
    std::unordered_map<std::string, ExpressionParam> solute_diffusivity_{};
    std::unordered_map<std::string, ExpressionParam> component_abstol_{};
    // The equation of state of the gas and the binary interaction parameters
    // k_ij of its van der Waals mixing rule, by BinaryInteractionKey (absent:
    // 0). Saved in the optional "Equation_Of_State" block (serialize).
    GasEquationOfState equation_of_state_ = GasEquationOfState::IDEAL_GAS;
    std::unordered_map<std::string, ExpressionParam> binary_interaction_{};
    // True when the deck's equation of state differs from the default (a
    // cubic, or a k_ij that is set): only then is the block written.
    bool EquationOfStateIsDefault() const {
      if (equation_of_state_ != GasEquationOfState::IDEAL_GAS) return false;
      for (const auto& [key, k] : binary_interaction_)
        if (k.Get() != 0.0) return false;
      return true;
    }


  private:
    bool IsComponentInList(const std::string& component_name) const;
    bool IsComponentValid(const std::string& component_name) const;

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("Components", components_));
      if constexpr (Archive::is_loading::value) {
        for (const auto& c : components_) {
          auto removed = Components::removedComponents.find(c);
          if (removed != Components::removedComponents.end())
            throw std::invalid_argument("The deck has the component " + c + ", which was removed from the engine (" +
                                        removed->second + "). Remove " + c + " from the deck to load it.");
        }
      }
      SerializeMap(ar, "Adsorbed_Heat_Capacity", adsorbed_heat_capacity_);
      if (version >= 2) {
        ar(cereal::make_nvp("Adsorbed_Heat_Capacity_Mode", adsorbed_heat_capacity_mode_));
      }
      // Legacy v1 files carry no mode field; the CONSTANT default is retained.
      if (version >= 3) {
        ar(cereal::make_nvp("Heat_Of_Adsorption_Convention", heat_of_adsorption_convention_));
      }
      // Legacy v1/v2 files carry no convention field; the ISOSTERIC default is retained.
      if (version >= 4) {
        ar(cereal::make_nvp("Gas_Heat_Capacity_Mode", gas_heat_capacity_mode_));
        SerializeMap(ar, "Gas_Heat_Capacity", gas_heat_capacity_);
        ar(cereal::make_nvp("Viscosity_Mode", viscosity_mode_),
           cereal::make_nvp("Viscosity", viscosity_));
      }
      // Version 5 added the wall liquid film; older decks load with it off.
      if (version >= 5) {
        ar(cereal::make_nvp("Wall_Film_Components", wall_film_.components),
           cereal::make_nvp("Wall_Film_Rate_Multiplier", wall_film_.rate_multiplier),
           cereal::make_nvp("Wall_Film_Evaporation_Holdup", wall_film_.evaporation_holdup));
        if constexpr (Archive::is_loading::value)
          std::sort(wall_film_.components.begin(), wall_film_.components.end());
      }
      // Version 6 added the liquid hold-up on the solid; older decks load with it off.
      if (version >= 6) {
        ar(cereal::make_nvp("Holdup_Components", holdup_.components),
           cereal::make_nvp("Holdup_Rate_Multiplier", holdup_.rate_multiplier),
           cereal::make_nvp("Holdup_Evaporation_Holdup", holdup_.evaporation_holdup),
           cereal::make_nvp("Holdup_Max_Holdup", holdup_.max_holdup));
        if constexpr (Archive::is_loading::value)
          std::sort(holdup_.components.begin(), holdup_.components.end());
      }
      // Version 7 added the fluid phase; older decks load as GAS.
      if (version > 6) {
        ar(cereal::make_nvp("Phase", phase_),
           cereal::make_nvp("Liquid_Reference_Temperature", liquid_reference_temperature_),
           cereal::make_nvp("Liquid_Reference_Pressure", liquid_reference_pressure_),
           cereal::make_nvp("Liquid_Molar_Volume", liquid_molar_volume_),
           cereal::make_nvp("Liquid_Expansivity", liquid_expansivity_),
           cereal::make_nvp("Liquid_Compressibility", liquid_compressibility_),
           cereal::make_nvp("Liquid_Association_Factor", liquid_association_factor_));
        SerializeMap(ar, "Solute_Molar_Volume", solute_molar_volume_);
      }
      // Version 8 added the user components, the diffusivity override and
      // the per-component tolerance; older decks load with none.
      if (version > 7) {
        ar(cereal::make_nvp("User_Components", user_components_));
        SerializeMap(ar, "Solute_Diffusivity", solute_diffusivity_);
        SerializeMap(ar, "Component_Abstol", component_abstol_);
      }
      // The optional equation-of-state block (a cubic EOS and its k_ij):
      // written only when it differs from the ideal-gas default and read only
      // when present, so an ideal-gas deck saves byte for byte as before (no
      // class-version bump, as UserData's "Lifetime" block; an older engine
      // cannot read a deck that has one). Binary archives carry it always.
      if constexpr (!cereal::traits::is_text_archive<Archive>::value) {
        ar(cereal::make_nvp("Equation_Of_State", equation_of_state_));
        SerializeMap(ar, "Binary_Interaction", binary_interaction_);
      } else if constexpr (Archive::is_saving::value) {
        if (!EquationOfStateIsDefault()) {
          ar(cereal::make_nvp("Equation_Of_State", equation_of_state_));
          SerializeMap(ar, "Binary_Interaction", binary_interaction_);
        }
      } else {
        const char* next = ar.getNodeName();
        if (next && std::string(next) == "Equation_Of_State") {
          ar(cereal::make_nvp("Equation_Of_State", equation_of_state_));
          SerializeMap(ar, "Binary_Interaction", binary_interaction_);
        } else {
          equation_of_state_ = GasEquationOfState::IDEAL_GAS;
          binary_interaction_.clear();
        }
      }
      // Legacy v1-v3 files: CoolProp heat capacities and polynomial viscosities.
      // On load, seed an editable constant heat capacity for every component
      // without one (as AddComponentToDeck does), so the map lists them all.
      if constexpr (Archive::is_loading::value) {
        for (const auto& c : components_) gas_heat_capacity_.try_emplace(c, DefaultGasHeatCapacity(c));
        for (const auto& c : components_) solute_molar_volume_.try_emplace(c, 0.0);
        for (const auto& c : components_) solute_diffusivity_.try_emplace(c, 0.0);
        for (const auto& c : components_) component_abstol_.try_emplace(c, 0.0);
        SeedBinaryInteractions();
      }
    }
  };
  
  // Molar mass [kg/mol] of a component (component_properties.h), or 0 for a
  // component the table does not have.
  inline double GetMolarMass(const std::string& component) {
    const ComponentProperties* c = FindComponentProperties(component);
    return c ? c->molar_mass : 0.0;
  }

} // end adsim namespace

// Here rather than in the .cpp, so that every archive that serialises this
// class sees the version (a translation unit without it would use 0).
CEREAL_CLASS_VERSION(adsim::Fluid, 8);
CEREAL_CLASS_VERSION(adsim::UserComponent, 1);
