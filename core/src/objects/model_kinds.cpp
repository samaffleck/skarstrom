/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "adsim/objects/model_kinds.h"

#include <algorithm>
#include <stdexcept>

#include "adsim/boundary_conditions/boundary_value.h"
#include "adsim/equations/dispersion_model.h"
#include "adsim/equations/heat_transfer_model.h"
#include "adsim/equations/mass_transfer_model.h"
#include "adsim/objects/compressor.h"
#include "adsim/objects/porous_media.h"

namespace adsim {

const KindParameter* KindDescriptor::Find(const std::string& name) const {
  for (const auto& p : parameters)
    if (p.name == name) return &p;
  return nullptr;
}

const ResistanceDescriptor* KindDescriptor::FindResistance(const std::string& t) const {
  for (const auto& r : resistances)
    if (r.tag == t) return &r;
  return nullptr;
}

const PresetDescriptor* KindDescriptor::FindPreset(const std::string& t) const {
  for (const auto& p : presets)
    if (p.tag == t) return &p;
  return nullptr;
}

namespace {

using P = KindParameter;
using K = KindDescriptor;

// A rate-coefficient parameter's tortuosity / macropore void fraction /
// molecular diffusivity, shared by the macropore kinds.
P Tortuosity() { return {"tortuosity", "-", 3.0, 1.0, 10.0}; }
P MacroporeVoid(double d) { return {"macropore_void_fraction", "-", d, 0.01, 0.8, true, "macropore void fraction"}; }
// The layer kinds a closure may be set on (KindDescriptor::layer_kinds).
const std::vector<std::string>& AnyLayer() {
  static const std::vector<std::string> k{"packed", "monolith", "laminate"};
  return k;
}
const std::vector<std::string>& PackedLayer() {
  static const std::vector<std::string> k{"packed"};
  return k;
}
const std::vector<std::string>& StructuredLayer() {
  static const std::vector<std::string> k{"monolith", "laminate"};
  return k;
}
// `kinds` with layer_kinds set from `by_tag` (tag -> layer kinds), in order.
std::vector<K> WithLayerKinds(std::vector<K> kinds,
                              const std::vector<std::pair<std::string, std::vector<std::string>>>& by_tag) {
  for (auto& k : kinds)
    for (const auto& [tag, layers] : by_tag)
      if (k.tag == tag) k.layer_kinds = layers;
  return kinds;
}

P MolecularDiffusivity() {
  return {"molecular_diffusion_coefficient", "m2/s", 0.0, 0.0, 1e-3, true, "constant molecular diffusivity"};
}

const std::vector<K>& RateModels() {
  static const std::vector<K> k{{"ldf", "Linear Driving Force (1st Order)", {}},
                                {"ldf2", "Linear Driving Force (2nd Order)", {}},
                                // Two parallel LDF sites sharing q*: the fast one holds split * q*.
                                // The slow site's coefficient is a second coefficient model of the
                                // same kind (registry leaves "slow_<name>", SlowSiteParameter).
                                {"dual_rate_ldf",
                                 "Dual-Rate Linear Driving Force",
                                 {{"split", "-", 1.0, 0.01, 1.0, true, "fast-site fraction"}}}};
  return k;
}

// The kind carrying the generic model's resistances, capacity modes and
// presets (series_resistance). Fragment placeholders: see ResistanceDescriptor.
K ResistanceModel() {
  K k{"series_resistance",
      "Mass-transfer resistances",
      {{"film_resistance_factor", "-", 1.0, 0.0, 10.0, true, "film resistance factor"}, Tortuosity(),
       MacroporeVoid(0.35), MolecularDiffusivity(),
       {"crystal_radius", "m", 1e-6, 1e-9, 1e-4, true, "micropore (crystal) radius"},
       {"micropore_diffusivity", "m2/s", 1e-13, 1e-20, 1e-8, true, "micropore diffusivity pre-exponential factor"},
       {"micropore_activation_energy", "J/mol", 0.0, 0.0, 1e5, true, "micropore diffusion activation energy"},
       {"concentration_floor", "mol/m3", 1e-3, 0.0, 10.0, true, "capacity-factor concentration floor"},
       {"k", "1/s", 0.5, 1e-4, 100.0, true, "mass transfer coefficient"},
       {"activation_energy", "J/mol", 0.0, 0.0, 1e5, true, "MTC activation energy"},
       {"pore_radius", "m", 1e-9, 1e-10, 1e-5, true, "pore radius"},
       {"surface_diffusivity", "m2/s", 1e-10, 0.0, 1e-6, true, "effective surface diffusivity pre-exponential factor"},
       {"surface_activation_energy", "J/mol", 0.0, 0.0, 1e5, true, "surface diffusion activation energy"},
       {"stagnant_fraction_floor", "-", 0.01, 1e-4, 1.0, true, "stagnant fraction floor"}}};
  using R = ResistanceDescriptor;
  R film{"film", "external film", "", true, {"film_resistance_factor"}};
  film.sphere = {R"(f_{film}\,\frac{{K}r_p}{3\,k_f})", R"(k_f = \frac{Sh\,D_{m,i}}{d_p})", ""};
  film.slab = {R"(f_{film}\,\frac{{K}\ell}{k_f})", R"(k_f = \frac{Sh\,D_{m,i}}{D_h})", ""};
  film.cylinder = {R"(f_{film}\,\frac{{K}r_f}{2\,k_f})", R"(k_f = \frac{Sh\,D_{m,i}}{d_p})", ""};
  film.source = "Haynes & Sarma (1973); Ruthven (1984); slab: Rezaei & Webley (2009)";
  R macro{"macropore", "macropore diffusion", "", true, {"tortuosity", "macropore_void_fraction"}};
  macro.needs_child = true;
  macro.sphere = {R"(\frac{{K}\tau\,r_p^{2}}{15\,\varepsilon_p\,{D}})", "", ""};
  macro.slab = {R"(\frac{{K}\tau\,\ell^{2}}{3\,\varepsilon_p\,{D}})", "", ""};
  macro.cylinder = {R"(\frac{{K}\tau\,r_f^{2}}{8\,\varepsilon_p\,{D}})", "", ""};
  macro.source = "Glueckauf (1955); Ruthven (1984); Haghpanah et al. (2013); slab: Rezaei & Webley (2009); "
                 "cylinder: Glueckauf's (1955) parabolic profile in an infinite cylinder";
  // The pore diffusivity of the macropore term: molecular, Knudsen or both
  // (the Bosanquet line is the composer's, MassTransferEquationLatex).
  R molecular{"molecular", "molecular diffusion", "macropore", false, {"molecular_diffusion_coefficient"}};
  molecular.source = "Ruthven (1984)";
  R knudsen{"knudsen", "Knudsen diffusion", "macropore", false, {"pore_radius"}};
  knudsen.sphere = knudsen.slab = knudsen.cylinder = {"", R"(D_{K,i} = \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}})", ""};
  knudsen.source = "Ruthven (1984); Do (1998)";
  // Surface diffusion of the adsorbed phase in parallel with the pore
  // diffusion: the macropore term becomes K tau r^2 / (c (eps_p D + tau K D_s)).
  R surface{"surface", "surface diffusion", "macropore", false, {"surface_diffusivity", "surface_activation_energy"}};
  const std::string surface_where = R"(D_{s,i} = D_{s0}\,e^{-E_s/RT})";
  const std::string surface_iso = R"(D_{s,i} = D_{s0})";
  surface.sphere = {"", surface_where, surface_iso,
                    R"(\frac{{K}\tau\,r_p^{2}}{15\left(\varepsilon_p\,{D} + \tau\,{K}D_{s,i}\right)})"};
  surface.slab = {"", surface_where, surface_iso,
                  R"(\frac{{K}\tau\,\ell^{2}}{3\left(\varepsilon_p\,{D} + \tau\,{K}D_{s,i}\right)})"};
  surface.cylinder = {"", surface_where, surface_iso,
                      R"(\frac{{K}\tau\,r_f^{2}}{8\left(\varepsilon_p\,{D} + \tau\,{K}D_{s,i}\right)})"};
  surface.source = "Ruthven (1984); Do (1998)";
  R micro{"micropore", "micropore diffusion", "", false,
          {"crystal_radius", "micropore_diffusivity", "micropore_activation_energy"}};
  micro.sphere = micro.slab = micro.cylinder = {R"(\frac{r_c^{2}}{15\,D_{c,i}})", R"(D_{c,i} = D_{c0}\,e^{-E_{a,c}/RT})",
                                                R"(D_{c,i} = D_{c0})"};
  micro.source = "Kärger & Ruthven (1992); Farooq & Ruthven (1991)";
  R lumped{"lumped", "lumped coefficient", "", false, {"k", "activation_energy"}};
  lumped.sphere = lumped.slab = lumped.cylinder = {R"(\frac{1}{k_{L,i}})", R"(k_{L,i} = k_0\,e^{-E_a/RT})", R"(k_{L,i} = k)"};
  lumped.source = "Glueckauf (1955)";
  k.resistances = {film, macro, molecular, knudsen, surface, micro, lumped};
  k.capacity_modes = {
      {"slope", "isotherm slope", R"(K = \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i})"},
      {"secant", "isotherm secant", R"(K = \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i})"}};
  // The pore-flux closures of the molecular part of the pore diffusivity
  // (PoreFluxClosure order); the stagnant line is S_i, its floor in the text.
  k.pore_flux_closures = {
      {"dilute", "dilute (Bosanquet)", "", {}},
      {"stagnant", "stagnant others", R"(S_i = \sum_{j \ne i} y_j)", {"stagnant_fraction_floor"}}};
  // The former coefficient kinds (PresetType); arrhenius is the lumped term
  // with a non-zero activation energy, constant the same with E_a = 0.
  k.presets = {{"constant", {"lumped"}, 0, {{"activation_energy", 0.0}}},
               {"arrhenius", {"lumped"}, 0, {}},
               {"macropore", {"macropore", "molecular"}, 0, {}},
               {"macropore_knudsen", {"macropore", "molecular", "knudsen"}, 0, {}},
               {"haynes",
                {"film", "macropore", "molecular"},
                0,
                {{"film_resistance_factor", 1.0}, {"molecular_diffusion_coefficient", 0.0}}},
               {"macropore_capacity", {"macropore", "molecular"}, 1, {}}};
  return k;
}

const std::vector<K>& RateCoefficients() {
  // The first six kinds are the former coefficient classes: kept so old decks
  // load and their tags name presets of the generic model; not offered as
  // kinds (legacy).
  static const std::vector<K> k{
      {"constant", "Constant", {{"k", "1/s", 0.5, 1e-4, 100.0, true, "mass transfer coefficient"}}, true},
      {"macropore", "Macropore Diffusion", {Tortuosity(), MacroporeVoid(0.35), MolecularDiffusivity()}, true},
      {"macropore_knudsen",
       "Macropore + Knudsen Diffusion",
       {{"pore_radius", "m", 1e-9, 1e-10, 1e-5, true, "pore radius"}, Tortuosity(), MacroporeVoid(0.2),
        MolecularDiffusivity()},
       true},
      {"haynes", "Haynes (1973)", {Tortuosity(), MacroporeVoid(0.2)}, true},
      {"arrhenius",
       "Arrhenius",
       {{"pre_exp_factor", "1/s", 120.0, 0.01, 1e4, true, "MTC pre-exponential factor"},
        {"activation_energy", "J/mol", 1e4, 0.0, 1e5, true, "MTC activation energy"}},
       true},
      {"macropore_capacity",
       "Macropore Diffusion (capacity factor)",
       {Tortuosity(), MacroporeVoid(0.35),
        {"concentration_floor", "mol/m3", 1e-3, 0.0, 10.0, true, "capacity-factor concentration floor"},
        MolecularDiffusivity()},
       true},
      // The generic model: film, macropore (+ Knudsen), micropore and lumped
      // resistances in series, each switched on or off, the gas-side ones
      // times the capacity factor K.
      ResistanceModel(),
  };
  return k;
}

const std::vector<K>& Momentum() {
  static const std::vector<K> k{{"kozeny_carman", "Darcy (Kozeny-Carman)", {}},
                                {"ergun", "Ergun", {}},
                                {"blake_kozeny", "Darcy (Blake-Kozeny)", {}}};
  return k;
}

// The closures of one kind of layer (Bed::PerformChecks, reactor.cpp): the
// packed-bed correlations read the particle diameter and are refused on a
// structured layer; Taylor-Aris dispersion and channel conduction need
// channels and are refused on a packed one.
const std::vector<K>& Dispersion() {
  static const std::vector<K> k = WithLayerKinds({
      {"constant", "Constant", {{"dispersion_coefficient", "m2/s", 0.0, 0.0, 1e-2, true, "dispersion coefficient"}}},
      // Built on each component's mixture-averaged D_m,i: no parameters.
      {"ruthven", "Ruthven (1984)", {}},
      {"taylor_aris", "Taylor-Aris (channels)", {}},
      {"edwards_richardson", "Edwards-Richardson (1968)", {}},
      {"wakao_funazkri", "Wakao-Funazkri (1978)", {}},
      // Liquid correlation; reads no molecular diffusivity.
      {"chung_wen", "Chung-Wen (1968)", {}},
  }, {{"constant", AnyLayer()}, {"ruthven", PackedLayer()}, {"taylor_aris", StructuredLayer()},
      {"edwards_richardson", PackedLayer()}, {"wakao_funazkri", PackedLayer()},
      {"chung_wen", PackedLayer()}});
  return k;
}

// The dynamic coefficient c of lambda = k0 + c k_g Pr Re. Bounds 0 to 2 span
// the literature values (0.5 to 0.75; Bauer and Schlunder's 1/K_ax).
KindParameter DynamicCoefficient(double default_value) {
  return {"dynamic_coefficient", "-", default_value, 0.0, 2.0, true, "dynamic coefficient (c in c Pr Re)"};
}

const std::vector<K>& HeatDispersion() {
  // The constant model's coefficient is the effective axial thermal
  // conductivity of the energy balance, so W/(m K), not a diffusivity.
  static const std::vector<K> k = WithLayerKinds({
      {"constant",
       "Constant",
       {{"heat_dispersion_coefficient", "W/(m-K)", 0.0, 0.0, 100.0, true, "axial thermal conductivity"}}},
      {"ruthven", "Ruthven (1984)", {}},
      // Kept so old decks load; krupiczka with dynamic_coefficient 0.75 is
      // the same model (legacy: not offered).
      {"yagi_kunii", "Yagi and Kunii (1957)", {}, true},
      {"channel", "Channel conduction", {}},
      // A stagnant term plus c k_g Pr Re. c: 0.75 Yagi and Kunii (1957),
      // 0.5 Wakao and Kaguei (1982), 1/K_ax Bauer and Schlunder (1978).
      {"krupiczka", "Krupiczka stagnant + dynamic term", {DynamicCoefficient(0.75)}},
      {"zehner_schlunder", "Zehner-Schlunder stagnant + dynamic term", {DynamicCoefficient(0.5)}},
  }, {{"constant", AnyLayer()}, {"ruthven", PackedLayer()}, {"yagi_kunii", PackedLayer()},
      {"channel", StructuredLayer()}, {"krupiczka", PackedLayer()}, {"zehner_schlunder", PackedLayer()}});
  return k;
}

const std::vector<K>& InternalHeatTransfer() {
  // Leva: Nu = eta1 Re^eta2 exp(-exp_coeff dp / D_t). The bounds span Leva's
  // canonical (0.813, 0.90) and Casas 2012's fitted (41.13, 0.32) values.
  static const std::vector<K> k = WithLayerKinds({
      {"constant",
       "Constant",
       {{"internal_htc", "W/m2-K", 0.0, 0.0, 1e4, true, "internal heat transfer coefficient"}}},
      {"dixon", "Dixon (1996)", {}},
      {"leva",
       "Leva (1947)",
       {{"leva_eta1", "-", 0.813, 0.01, 100.0, true, "Leva Re coefficient (eta1)"},
        {"leva_eta2", "-", 0.90, 0.1, 1.5, true, "Leva Re exponent (eta2)"},
        {"leva_exp_coeff", "-", 6.0, 0.0, 20.0, true, "Leva wall-decay coefficient (exp_coeff)"}}},
      // Wall coefficients of a 2-D model, lumped with a radial bed
      // conductivity into the 1-D h_i (LumpedWallHeatTransferCoefficient).
      {"li_finlayson", "Li and Finlayson (1977)", {}},
      {"martin_nilles", "Martin and Nilles (1993)", {}},
  }, {{"constant", AnyLayer()}, {"dixon", PackedLayer()}, {"leva", PackedLayer()},
      {"li_finlayson", PackedLayer()}, {"martin_nilles", PackedLayer()}});
  return k;
}

const std::vector<K>& ExternalHeatTransfer() {
  static const std::vector<K> k = WithLayerKinds({
      {"constant",
       "Constant",
       {{"external_htc", "W/m2-K", 0.0, 0.0, 1e4, true, "external heat transfer coefficient"}}},
      // Legacy: not offered. The default constants are the turbulent in-pipe form,
      // not a column in crossflow (churchill_bernstein). Kept for old decks and
      // for scripts that set their own constants.
      {"holman",
       "Holman (2008)",
       {{"holman_c", "-", 0.027, 0.001, 1.0, true, "Holman coefficient (c)"},
        {"holman_m", "-", 0.8, 0.1, 1.0, true, "Holman Re exponent (m)"},
        {"holman_n", "-", 0.3333333333, 0.1, 1.0, true, "Holman Pr exponent (n)"},
        {"external_velocity", "m/s", 0.5, 0.0, 10.0, true, "external velocity"}},
       true},
      // Natural convection to still air (Churchill and Chu 1975); no parameters.
      {"churchill_chu_vertical", "Churchill and Chu (1975), vertical column", {}},
      {"churchill_chu_horizontal", "Churchill and Chu (1975), horizontal column", {}},
      // Natural convection from a vertical cylinder at any H/d (Yang 1985); no parameters.
      {"yang_vertical_cylinder", "Yang (1985), vertical cylinder", {}},
      // Forced convection from a cylinder in crossflow (Churchill and Bernstein 1977).
      {"churchill_bernstein",
       "Churchill and Bernstein (1977), cylinder in crossflow",
       {{"external_velocity", "m/s", 0.5, 0.0, 10.0, true, "external velocity"}}},
      // Natural and forced convection together (Churchill 1977), by orientation.
      {"mixed_convection_vertical",
       "Mixed convection (Churchill 1977), vertical column",
       {{"external_velocity", "m/s", 0.5, 0.0, 10.0, true, "external velocity"},
        {"mixed_convection_exponent", "-", 3.0, 1.0, 6.0, true, "mixed convection blending exponent (n)"}}},
      {"mixed_convection_horizontal",
       "Mixed convection (Churchill 1977), horizontal column",
       {{"external_velocity", "m/s", 0.5, 0.0, 10.0, true, "external velocity"},
        {"mixed_convection_exponent", "-", 3.0, 1.0, 6.0, true, "mixed convection blending exponent (n)"}}},
  }, {{"constant", AnyLayer()}, {"holman", AnyLayer()}, {"churchill_chu_vertical", AnyLayer()},
      {"churchill_chu_horizontal", AnyLayer()}, {"yang_vertical_cylinder", AnyLayer()},
      {"churchill_bernstein", AnyLayer()}, {"mixed_convection_vertical", AnyLayer()},
      {"mixed_convection_horizontal", AnyLayer()}});
  return k;
}

const std::vector<K>& ParticleHeatTransfer() {
  static const std::vector<K> k{
      {"constant",
       "Constant",
       {{"particle_htc", "W/m2-K", 100.0, 1.0, 1e5, true, "gas-to-particle heat transfer coefficient"}}},
      {"film", "Film", {}},
  };
  return k;
}

const std::vector<K>& Boundaries() {
  static const std::vector<K> k{{"pressure", "Pressure", {}}, {"flow", "Flow", {}}, {"closed", "Closed", {}}};
  return k;
}

const std::vector<K>& Streams() {
  static const std::vector<K> k{
      {"flow", "Set flow", {}},
      {"valve",
       "Valve",
       {{"cv", "-", 100.0, 1e-3, 1e3, true, "valve flow coefficient (Cv, US gpm/psi^0.5)"},
        {"xt", "-", 0.53, 0.1, 1.0, true, "valve pressure-drop ratio factor (xT)"}}},
      {"pump", "Pump", {}},
  };
  return k;
}

const std::vector<K>& Profiles() {
  // Labels are what the registry appends to the profiled value's name:
  // "inlet temperature (linear end)".
  const char* q = kProfileQuantityUnit;
  static const std::vector<K> k{
      {"constant", "Constant", {{"value", q, 1e5, 0.0, 0.0}}},
      {"linear",
       "Linear",
       {{"start", q, 1.0, 0.0, 0.0, true, "linear start"},
        {"end", q, 1e5, 0.0, 0.0, true, "linear end"},
        {"time", "s", 1.0, 0.0, 1e4, true, "linear ramp time"}}},
      {"exponential",
       "Exponential",
       {{"start", q, 1.0, 0.0, 0.0, true, "exponential start"},
        {"end", q, 1e5, 0.0, 0.0, true, "exponential end"},
        {"time", "s", 1.0, 0.0, 1e4, true, "exponential ramp time"},
        {"factor", "-", 100.0, 1.01, 1e6, true, "exponential factor"}}},
      {"log_linear",
       "Log-linear",
       {{"start", q, 1.0, 0.0, 0.0, true, "log-linear start"},
        {"end", q, 1e5, 0.0, 0.0, true, "log-linear end"},
        {"time", "s", 1.0, 0.0, 1e4, true, "log-linear ramp time"}}},
      {"double_exponential",
       "Double exponential",
       {{"start", q, 1.0, 0.0, 0.0, true, "double-exponential start"},
        {"end", q, 1e5, 0.0, 0.0, true, "double-exponential end"},
        {"rate_1", "1/s", 0.02, 0.0, 10.0, true, "double-exponential rate 1"},
        {"rate_2", "1/s", 0.1, 0.0, 10.0, true, "double-exponential rate 2"},
        {"weight", "-", 0.5, 0.0, 1.0, true, "double-exponential weight of term 1"}}},
  };
  return k;
}

const std::vector<K>& Flows() {
  // One parameter each: the flow quantity, with the unit and bounds its
  // profile takes.
  static const std::vector<K> k{
      {"velocity", "Velocity", {{"velocity", "m/s", 0.0, 0.0, 10.0}}},
      {"volumetric_flow", "Volumetric flow", {{"volumetric_flow", "m3/s", 0.0, 0.0, 1.0, true, "volumetric flow"}}},
      {"molar_flow", "Molar flow", {{"molar_flow", "mol/s", 0.0, 0.0, 100.0, true, "molar flow"}}},
      {"mass_flow", "Mass flow", {{"mass_flow", "kg/s", 0.0, 0.0, 10.0, true, "mass flow"}}},
  };
  return k;
}

const std::vector<K>& Pumps() {
  static const std::vector<K> k{
      {"none", "None", {}},
      {"compressor",
       "Compressor",
       {{"suction_pressure", "Pa", 1e5, 1e3, 1e7, true, "compressor suction pressure"}}},
      {"vacuum_pump",
       "Vacuum Pump",
       {{"discharge_pressure", "Pa", 1e5, 1e3, 1e7, true, "vacuum pump discharge pressure"}}},
      // Liquid decks only: W = Q dp / eta. The suction pressure is the
      // source's when the pump feeds the bed (an inlet); the discharge
      // pressure is the delivery's when it draws from the bed (an outlet).
      {"liquid_pump",
       "Liquid Pump",
       {{"suction_pressure", "Pa", 1e5, 1e3, 1e7, true, "liquid pump suction pressure (an inlet's source)"},
        {"discharge_pressure", "Pa", 1e5, 1e3, 1e7, true, "liquid pump discharge pressure (an outlet's delivery)"}}},
  };
  return k;
}

const std::vector<K>& PumpEnergies() {
  static const std::vector<K> k{{"isothermal", "Isothermal", {}}, {"adiabatic", "Adiabatic", {}}};
  return k;
}

const std::vector<K>& PumpEfficiencies() {
  static const std::vector<K> k{
      {"constant", "Constant", {{"efficiency", "-", 0.7, 0.01, 1.0, true, "pump efficiency"}}},
      {"vacuum_pump",
       "Vacuum Pump",
       {{"eta_max", "-", 0.8, 0.01, 1.0, true, "vacuum pump peak efficiency"},
        {"alpha", "-", 19.55, 0.0, 100.0, true, "vacuum pump efficiency decay"}}},
      {"polynomial",
       "Polynomial",
       {{"poly_a", "-", 0.0, -1e3, 1e3, true, "pump efficiency polynomial a"},
        {"poly_b", "1/Pa", 0.0, -1e3, 1e3, true, "pump efficiency polynomial b (x P)"},
        {"poly_c", "1/Pa^2", 0.0, -1e3, 1e3, true, "pump efficiency polynomial c (x P^2)"},
        {"poly_d", "1/Pa^3", 0.0, -1e3, 1e3, true, "pump efficiency polynomial d (x P^3)"},
        {"poly_e", "1/Pa^4", 0.0, -1e3, 1e3, true, "pump efficiency polynomial e (x P^4)"},
        {"poly_f", "1/Pa^5", 0.0, -1e3, 1e3, true, "pump efficiency polynomial f (x P^5)"}}},
  };
  return k;
}

const std::vector<K>& PumpPowers() {
  static const std::vector<K> k{
      {"constant", "Constant", {{"power", "W", 0.0, 0.0, 1e6, true, "pump shaft power"}}},
      {"polynomial",
       "Polynomial",
       {{"power_poly_a", "W", 0.0, -1e6, 1e6, true, "pump power polynomial a"},
        {"power_poly_b", "W/Pa", 0.0, -1e3, 1e3, true, "pump power polynomial b (x P)"},
        {"power_poly_c", "W/Pa^2", 0.0, -1.0, 1.0, true, "pump power polynomial c (x P^2)"},
        {"power_poly_d", "W/Pa^3", 0.0, -1e-3, 1e-3, true, "pump power polynomial d (x P^3)"},
        {"power_poly_e", "W/Pa^4", 0.0, -1e-6, 1e-6, true, "pump power polynomial e (x P^4)"},
        {"power_poly_f", "W/Pa^5", 0.0, -1e-9, 1e-9, true, "pump power polynomial f (x P^5)"}}},
  };
  return k;
}

}  // namespace

const std::vector<ModelFamily>& AllModelFamilies() {
  using F = ModelFamily;
  static const std::vector<F> f{F::RateModel,           F::RateCoefficient,      F::Momentum,
                                F::Dispersion,          F::HeatDispersion,       F::InternalHeatTransfer,
                                F::ExternalHeatTransfer, F::ParticleHeatTransfer, F::Boundary,
                                F::Stream,              F::Profile,              F::Flow,
                                F::Pump,                F::PumpEnergy,           F::PumpEfficiency,
                                F::PumpPower};
  return f;
}

const char* ModelFamilyName(ModelFamily family) {
  switch (family) {
    case ModelFamily::RateModel: return "rate_model";
    case ModelFamily::RateCoefficient: return "rate_coefficient";
    case ModelFamily::Momentum: return "momentum";
    case ModelFamily::Dispersion: return "dispersion";
    case ModelFamily::HeatDispersion: return "heat_dispersion";
    case ModelFamily::InternalHeatTransfer: return "internal_heat_transfer";
    case ModelFamily::ExternalHeatTransfer: return "external_heat_transfer";
    case ModelFamily::ParticleHeatTransfer: return "particle_heat_transfer";
    case ModelFamily::Boundary: return "boundary";
    case ModelFamily::Stream: return "stream";
    case ModelFamily::Profile: return "profile";
    case ModelFamily::Flow: return "flow";
    case ModelFamily::Pump: return "pump";
    case ModelFamily::PumpEnergy: return "pump_energy";
    case ModelFamily::PumpEfficiency: return "pump_efficiency";
    case ModelFamily::PumpPower: return "pump_power";
  }
  return "unknown";
}

bool LayerClosureFamily(ModelFamily family) {
  return family == ModelFamily::Dispersion || family == ModelFamily::HeatDispersion ||
         family == ModelFamily::InternalHeatTransfer || family == ModelFamily::ExternalHeatTransfer;
}

bool KindAcceptsLayer(ModelFamily family, const std::string& kind, const std::string& layer_kind) {
  if (!LayerClosureFamily(family)) return true;
  const KindDescriptor* k = FindKind(family, kind);
  return k && std::find(k->layer_kinds.begin(), k->layer_kinds.end(), layer_kind) != k->layer_kinds.end();
}

const std::vector<KindDescriptor>& KindDescriptors(ModelFamily family) {
  switch (family) {
    case ModelFamily::RateModel: return RateModels();
    case ModelFamily::RateCoefficient: return RateCoefficients();
    case ModelFamily::Momentum: return Momentum();
    case ModelFamily::Dispersion: return Dispersion();
    case ModelFamily::HeatDispersion: return HeatDispersion();
    case ModelFamily::InternalHeatTransfer: return InternalHeatTransfer();
    case ModelFamily::ExternalHeatTransfer: return ExternalHeatTransfer();
    case ModelFamily::ParticleHeatTransfer: return ParticleHeatTransfer();
    case ModelFamily::Boundary: return Boundaries();
    case ModelFamily::Stream: return Streams();
    case ModelFamily::Profile: return Profiles();
    case ModelFamily::Flow: return Flows();
    case ModelFamily::Pump: return Pumps();
    case ModelFamily::PumpEnergy: return PumpEnergies();
    case ModelFamily::PumpEfficiency: return PumpEfficiencies();
    case ModelFamily::PumpPower: return PumpPowers();
  }
  throw std::invalid_argument("unknown model family");
}

const std::vector<std::string>& KindTags(ModelFamily family) {
  // One cached list per family (built on first use; the tables are static).
  static const std::vector<std::vector<std::string>> tags = [] {
    std::vector<std::vector<std::string>> out;
    for (ModelFamily f : AllModelFamilies()) {
      std::vector<std::string> t;
      for (const auto& d : KindDescriptors(f)) t.push_back(d.tag);
      out.push_back(std::move(t));
    }
    return out;
  }();
  return tags.at(static_cast<std::size_t>(family));
}

const KindDescriptor* FindKind(ModelFamily family, const std::string& tag) {
  for (const auto& d : KindDescriptors(family))
    if (d.tag == tag) return &d;
  return nullptr;
}

const KindDescriptor* KindAt(ModelFamily family, std::size_t index) {
  const auto& all = KindDescriptors(family);
  return index < all.size() ? &all[index] : nullptr;
}

KindParameter Ldf2RateConstant(const KindParameter& p) {
  KindParameter out = p;
  if (p.unit != "1/s") return out;
  out.unit = kLdf2RateConstantUnit;
  out.lower = p.lower / 10.0;
  out.upper = p.upper * 10.0;
  return out;
}

// ---- isotherms -----------------------------------------------------------------------

namespace {

// Builder of one isotherm descriptor.
IsothermKindDescriptor Iso(IsothermType type, const char* tag, const char* label, IastFamily iast,
                           std::vector<KindParameter> params) {
  IsothermKindDescriptor d;
  d.type = type;
  d.tag = tag;
  d.label = label;
  d.iast = iast;
  d.parameters = std::move(params);
  return d;
}

std::vector<KindParameter> LangmuirP(double b1) {
  return {{"m1", "mol/kg", 3.0, 0.01, 50.0}, {"b1", "1/Pa", b1, 1e-15, 1e-3}, {"q1", "J/mol", 4e4, 0.0, 1e5}};
}
std::vector<KindParameter> LangmuirC(double b1) {
  return {{"m1", "mol/kg", 3.0, 0.01, 50.0}, {"b1", "m3/mol", b1, 1e-10, 1e-3}, {"q1", "J/mol", 4e4, 0.0, 1e5}};
}
// The optional water factors of the dual-site Langmuir kinds (DslWaterFactors,
// isotherm.h): per-site capacity factors 1 / (1 + lambda_k q_w^lambda3) and
// the affinity factor exp(-gamma2 q_w). 0 gives the dry isotherm.
std::vector<KindParameter> WithDslWaterFactors(std::vector<KindParameter> p) {
  p.push_back({"lambda1", "(kg/mol)^lambda3", 0.0, 0.0, 100.0});
  p.push_back({"lambda2", "(kg/mol)^lambda3", 0.0, 0.0, 100.0});
  p.push_back({"lambda3", "-", 0.0, 0.0, 10.0});
  p.push_back({"gamma2", "kg/mol", 0.0, 0.0, 10.0});
  return p;
}
std::vector<KindParameter> DualP() {
  return WithDslWaterFactors(
      {{"m1", "mol/kg", 3.0, 0.01, 50.0}, {"b1", "1/Pa", 1e-12, 1e-15, 1e-3}, {"q1", "J/mol", 4.7e4, 0.0, 1e5},
       {"m2", "mol/kg", 3.0, 0.01, 50.0}, {"b2", "1/Pa", 1e-13, 1e-15, 1e-3}, {"q2", "J/mol", 4.2e4, 0.0, 1e5}});
}
std::vector<KindParameter> DualC() {
  return WithDslWaterFactors(
      {{"m1", "mol/kg", 3.0, 0.01, 50.0}, {"b1", "m3/mol", 1e-8, 1e-10, 1e-3}, {"q1", "J/mol", 4e4, 0.0, 1e5},
       {"m2", "mol/kg", 3.0, 0.01, 50.0}, {"b2", "m3/mol", 1e-7, 1e-10, 1e-3}, {"q2", "J/mol", 4e4, 0.0, 1e5}});
}
std::vector<KindParameter> Sips2() {
  // b_i = B1 exp(B2/RT) multiplies the partial pressure in Pa, so B1 is in 1/Pa
  // (3.6e-9 1/Pa = 3.6e-4 1/bar).
  return {{"A1", "mol/kg", 4.0, 0.01, 50.0}, {"A2", "-", -0.6, -5.0, 5.0},  {"B1", "1/Pa", 3.6e-9, 1e-13, 1e-5},
          {"B2", "J/mol", 15.0e3, 0.0, 1e5}, {"C1", "-", 1.0, 0.1, 5.0},    {"C2", "-", 0.0, -5.0, 5.0},
          {"T_ref", "K", 298.0, 273.0, 473.0}};
}

std::vector<KindParameter> MultiSiteP() {
  return {{"q_max", "mol/kg", 4.0, 0.01, 50.0},
          {"K0", "1/Pa", 1e-9, 1e-15, 1e-3},
          {"dH", "J/mol", 2e4, 0.0, 1e5},
          {"a", "-", 2.0, 1.0, 20.0}};
}

std::vector<IsothermKindDescriptor> BuildIsothermKinds() {
  using T = IsothermType;
  using F = IastFamily;
  std::vector<IsothermKindDescriptor> k(static_cast<std::size_t>(T::TOTH_AD) + 1);
  auto put = [&](IsothermKindDescriptor d) { k[static_cast<std::size_t>(d.type)] = std::move(d); };

  put(Iso(T::SINGLE_SITE_LANGMUIR_P, "single_site_langmuir_p", "Single Site Langmuir", F::Langmuir, LangmuirP(1e-11)));
  put(Iso(T::DUAL_SITE_LANGMUIR_P, "dual_site_langmuir_p", "Dual Site Langmuir", F::DualSiteLangmuir, DualP()));
  put(Iso(T::INERT, "inert", "Inert", F::Inert, {}));
  put(Iso(T::HENRY, "henry", "Henry", F::Henry, {{"k", "-", 1.0e-12, 1e-15, 1e-3}, {"Q", "J/mol", 4e4, 0.0, 1e5}}));
  put(Iso(T::SINGLE_SITE_LANGMUIR_C, "single_site_langmuir_c", "Single Site Langmuir (Concentration)", F::Langmuir,
          LangmuirC(1e-7)));
  put(Iso(T::DUAL_SITE_LANGMUIR_C, "dual_site_langmuir_c", "Dual Site Langmuir (Concentration)",
          F::DualSiteLangmuir, DualC()));
  put(Iso(T::EXTENDED_SINGLE_SITE_LANGMUIR_P, "extended_single_site_langmuir_p", "Extended Single Site Langmuir",
          F::Langmuir, LangmuirP(1e-11)));
  put(Iso(T::EXTENDED_DUAL_SITE_LANGMUIR_P, "extended_dual_site_langmuir_p", "Extended Dual Site Langmuir",
          F::DualSiteLangmuir, DualP()));
  put(Iso(T::EXTENDED_SINGLE_SITE_LANGMUIR_C, "extended_single_site_langmuir_c",
          "Extended Single Site Langmuir (Concentration)", F::Langmuir, LangmuirC(1e-7)));
  put(Iso(T::EXTENDED_DUAL_SITE_LANGMUIR_C, "extended_dual_site_langmuir_c",
          "Extended Dual Site Langmuir (Concentration)", F::DualSiteLangmuir, DualC()));
  put(Iso(T::ANTI_LANGMUIR, "anti_langmuir", "Anti-Langmuir", F::AntiLangmuir,
          {{"a", "-", 1.0e-6, 1e-10, 1.0}, {"b", "-", 9.0e-6, 1e-10, 1.0}}));
  put(Iso(T::FREUNDLICH, "freundlich", "Freundlich", F::Freundlich,
          {{"a", "-", 1.0, 0.01, 100.0}, {"v", "-", 2.0, 0.1, 10.0}}));
  put(Iso(T::SIPS, "sips", "Sips", F::Sips,
          {{"q_sat", "mol/kg", 2.0, 0.01, 50.0}, {"b", "1/Pa", 1.0e-5, 1e-10, 1.0}, {"v", "-", 1.0, 0.1, 5.0}}));
  put(Iso(T::SIPS_2, "sips_2", "Sips 2", F::Sips, Sips2()));
  put(Iso(T::EXTENDED_SIPS_2, "extended_sips_2", "Extended Sips 2", F::Sips, Sips2()));
  put(Iso(T::DUAL_SITE_SIPS, "dual_site_sips", "Dual Site Sips", F::DualSiteSips,
          {{"q_sat1", "mol/kg", 2.0, 0.01, 50.0},
           {"b1", "1/Pa", 1.0e-5, 1e-10, 1.0},
           {"v1", "-", 1.0, 0.1, 5.0},
           {"q_sat2", "mol/kg", 2.0, 0.01, 50.0},
           {"b2", "1/Pa", 1.0e-5, 1e-10, 1.0},
           {"v2", "-", 1.0, 0.1, 5.0}}));
  put(Iso(T::REDLICH_PETERSON, "redlich_peterson", "Redlich-Peterson", F::RedlichPeterson,
          {{"a", "-", 2.0, 0.01, 100.0}, {"b", "1/Pa", 1.0e-5, 1e-10, 1.0}, {"v", "-", 1.0, 0.1, 5.0}}));
  put(Iso(T::TOTH, "toth", "Toth", F::Toth,
          {{"q_sat", "mol/kg", 2.0, 0.01, 50.0}, {"b", "1/Pa", 1.0e-5, 1e-10, 1.0}, {"v", "-", 1.0, 0.1, 5.0}}));
  put(Iso(T::TOTH_2, "toth_2", "Toth 2", F::Toth,
          {{"q_sat", "mol/kg", 3.715, 0.01, 50.0},
           {"x", "-", 0.0, -1.0, 1.0},
           {"T_0", "K", 324.0, 273.0, 473.0},
           {"b0", "1/Pa", 0.027, 1e-6, 1.0},
           {"dH0", "J/mol", 100000.0, 0.0, 1e6},
           {"w0", "-", 0.28, 0.01, 5.0},
           {"alpha", "-", 0.446, 0.0, 2.0}}));
  put(Iso(T::ARRHENIUS_SIPS, "arrhenius_sips", "Arrhenius Sips (Schell 2012)", F::Sips,
          {{"n_inf_a", "mol/kg", 1.0, 0.01, 50.0},
           {"n_inf_b", "J/mol", 0.0, 0.0, 1e5},
           {"k_A", "1/Pa", 1.0e-8, 1e-15, 1e-3},
           {"k_B", "J/mol", 0.0, 0.0, 1e5},
           {"c_ref", "-", 1.0, 0.1, 5.0},
           {"c_amp", "-", 0.0, -1.0, 1.0},
           {"c_beta", "1/K", 0.0, 0.0, 1.0},
           {"c_Tref", "K", 298.15, 273.0, 473.0}}));
  put(Iso(T::EXTENDED_LANGMUIR_FREUNDLICH, "extended_langmuir_freundlich", "Extended Langmuir-Freundlich", F::Sips,
          {{"k1", "mol/kg", 4.0, 0.01, 50.0},
           {"k2", "mol/(kg-K)", 0.0, -0.1, 0.1},
           {"k3", "-", 1.0, 1e-8, 1e3},
           {"k4", "K", 0.0, 0.0, 1e4},
           {"k5", "-", 1.0, 0.05, 5.0},
           {"k6", "K", 0.0, -1e3, 1e3},
           {"P_ref", "Pa", 1.0e5, 1.0, 1e7}}));
  put(Iso(T::GAB, "gab", "GAB", F::Gab,
          {{"q_m0", "mol/kg", 3.0, 0.01, 50.0},
           {"dH_m", "J/mol", 0.0, -1e5, 1e5},
           {"C0", "-", 1.0, 1e-6, 1e6},
           {"dH_C", "J/mol", 5000.0, -1e5, 1e5},
           {"K0", "-", 0.7, 0.01, 2.0},
           {"dH_K", "J/mol", 0.0, -1e5, 1e5}}));
  put(Iso(T::GAB_YOUNG, "gab_young", "GAB (Young 2021 energies)", F::Gab,
          {{"q_m", "mol/kg", 3.63, 0.01, 50.0},
           {"C_E", "J/mol", 47110.0, 0.0, 2e5},
           {"D", "1/K", 0.023744, 0.0, 0.1},
           {"F", "J/mol", 57706.0, 0.0, 2e5},
           {"G", "J/(mol-K)", -47.814, -500.0, 500.0},
           {"E10_A", "J/mol", 57220.0, 0.0, 2e5},
           {"E10_B", "J/(mol-K)", -44.38, -500.0, 500.0}}));
  put(Iso(T::TOTH_WADST, "toth_wadst", "Toth WADST (CO2 with water, Young 2021)", F::None,
          {{"T_0", "K", 298.15, 273.0, 473.0},
           {"q_inf_dry", "mol/kg", 4.86, 0.01, 50.0},
           {"chi_dry", "-", 0.0, -5.0, 5.0},
           {"b0_dry", "1/Pa", 2.85e-21, 1e-30, 1.0},
           {"dH_dry", "J/mol", 117798.0, 0.0, 3e5},
           {"tau0_dry", "-", 0.209, 0.01, 5.0},
           {"alpha_dry", "-", 0.523, -5.0, 5.0},
           {"q_inf_wet", "mol/kg", 9.035, 0.01, 50.0},
           {"chi_wet", "-", 0.0, -5.0, 5.0},
           {"b0_wet", "1/Pa", 1.230e-18, 1e-30, 1.0},
           {"dH_wet", "J/mol", 203687.0, 0.0, 3e5},
           {"tau0_wet", "-", 0.053, 0.01, 5.0},
           {"alpha_wet", "-", 0.053, -5.0, 5.0},
           {"A", "mol/kg", 1.532, 0.0, 50.0}}));
  put(Iso(T::TOTH_HUMID, "toth_humid", "Toth humid (CO2 with water, Stampi-Bombelli 2020)", F::None,
          {{"q_sat", "mol/kg", 2.38, 0.01, 50.0},
           {"x", "-", 0.0, -5.0, 5.0},
           {"T_0", "K", 296.0, 273.0, 473.0},
           {"b0", "1/Pa", 0.0707, 1e-12, 10.0},
           {"dH0", "J/mol", 57047.0, 0.0, 3e5},
           {"w0", "-", 0.4148, 0.01, 5.0},
           {"alpha", "-", -1.606, -5.0, 5.0},
           {"gamma", "kg/mol", 0.0016, -5.0, 5.0},
           {"beta", "kg/mol", 59.1, -10.0, 200.0}}));
  put(Iso(T::CUBIC_LANGMUIR, "cubic_langmuir", "Cubic-Langmuir (type V water, Nguyen 2024)", F::CubicLangmuir,
          {{"q_sb", "mol/kg", 1.629, 0.0, 50.0},
           {"b0_1", "m3/mol", -2.685e-17, -1.0, 1.0},
           {"b0_2", "(m3/mol)^2", 1.158e-16, 0.0, 1.0},
           {"b0_3", "(m3/mol)^3", 5.374e-17, 0.0, 1.0},
           {"dU1", "J/mol", -97990.0, -3e5, 0.0},
           {"q_sd", "mol/kg", 5.781, 0.0, 50.0},
           {"d0", "m3/mol", 8.773e-12, 0.0, 1.0},
           {"dU2", "J/mol", -64720.0, -3e5, 0.0}}));
  // q = K_f c^n: K_f is in mol/kg per (mol/m3)^n, a unit that depends on n
  // (FreundlichCFromUserUnits converts other units).
  put(Iso(T::FREUNDLICH_C, "freundlich_c", "Freundlich (Concentration)", F::Freundlich,
          {{"K_f", "-", 1.0e-2, 1e-12, 1e3}, {"n", "-", 0.5, 0.05, 2.0}}));

  put(Iso(T::TOTH_CATSO, "toth_catso", "Toth CATSO (CO2 with water, Grossmann 2025)", F::None,
          {{"T_0_dry", "K", 308.0, 273.0, 473.0},
           {"q_s0_dry", "mol/kg", 1.17, 0.0, 50.0},
           {"chi_dry", "-", 0.49, -20.0, 20.0},
           {"b0_dry", "1/Pa", 2.96, 1e-30, 1e6},
           {"dH_dry", "J/mol", 77800.0, 0.0, 3e5},
           {"t0_dry", "-", 0.25, 0.01, 5.0},
           {"alpha_dry", "-", 0.19, -20.0, 20.0},
           {"T_0_wet", "K", 298.15, 273.0, 473.0},
           {"q_s0_wet", "mol/kg", 0.60, 0.0, 50.0},
           {"chi_wet", "-", 0.2, -20.0, 20.0},
           {"b0_wet", "1/Pa", 0.04, 1e-30, 1e6},
           {"dH_wet", "J/mol", 0.0, 0.0, 3e5},
           {"t0_wet", "-", 1.0, 0.01, 5.0},
           {"alpha_wet", "-", 6.2, -20.0, 20.0},
           {"b_H2O", "-", 0.064, 0.0, 1e3},
           {"K", "-", 2.28, 0.0, 100.0},
           {"x_m", "-", 0.43, 0.0, 1.0},
           {"S", "-", 20.0, 0.0, 1e3}}));

  put(Iso(T::MULTI_SITE_LANGMUIR_P, "multi_site_langmuir_p", "Multi-Site Langmuir (Nitta 1984)",
          F::MultiSiteLangmuir, MultiSiteP()));
  put(Iso(T::EXTENDED_MULTI_SITE_LANGMUIR_P, "extended_multi_site_langmuir_p",
          "Extended Multi-Site Langmuir (Nitta 1984)", F::MultiSiteLangmuir, MultiSiteP()));

  put(Iso(T::TOTH_AD, "toth_ad", "Toth-Aranovich-Donohue (water, Santos 2026)", F::TothAd,
          {{"q_m", "mol/kg", 13.5, 0.01, 50.0},
           {"T_0", "K", 273.15, 273.0, 473.0},
           {"b2_0", "1/Pa", 3.262e-2, 1e-12, 1e3},
           {"Q2", "J/mol", 46170.0, 0.0, 1e5},
           {"f0", "-", 0.286, 0.05, 5.0},
           {"alpha", "-", 0.0073, -2.0, 2.0},
           {"b3_0", "1/Pa", 7.1e-5, 0.0, 1e-2},
           {"Q3", "J/mol", 41370.0, 0.0, 1e5},
           {"n", "-", 23.6, 0.0, 100.0}}));

  for (T t : {T::EXTENDED_SINGLE_SITE_LANGMUIR_P, T::EXTENDED_SINGLE_SITE_LANGMUIR_C, T::EXTENDED_DUAL_SITE_LANGMUIR_P,
              T::EXTENDED_DUAL_SITE_LANGMUIR_C, T::EXTENDED_SIPS_2, T::ARRHENIUS_SIPS, T::EXTENDED_LANGMUIR_FREUNDLICH,
              T::EXTENDED_MULTI_SITE_LANGMUIR_P})
    k[static_cast<std::size_t>(t)].competitive = true;
  for (T t : {T::TOTH_WADST, T::TOTH_HUMID, T::TOTH_CATSO}) k[static_cast<std::size_t>(t)].water_coupled = true;
  // The isotherm fitter's kinds (in its list order), and those whose
  // temperature dependence it fits.
  int fit_n = 0;
  for (T t : {T::HENRY, T::SINGLE_SITE_LANGMUIR_P, T::DUAL_SITE_LANGMUIR_P, T::SINGLE_SITE_LANGMUIR_C,
              T::DUAL_SITE_LANGMUIR_C, T::EXTENDED_SINGLE_SITE_LANGMUIR_P, T::EXTENDED_DUAL_SITE_LANGMUIR_P,
              T::FREUNDLICH, T::SIPS, T::DUAL_SITE_SIPS, T::TOTH, T::SIPS_2, T::EXTENDED_SIPS_2, T::TOTH_2, T::GAB,
              T::GAB_YOUNG, T::TOTH_WADST, T::TOTH_HUMID, T::CUBIC_LANGMUIR, T::FREUNDLICH_C, T::TOTH_CATSO,
              T::MULTI_SITE_LANGMUIR_P, T::TOTH_AD})
  {
    auto& d = k[static_cast<std::size_t>(t)];
    d.fittable = true;
    d.fit_order = ++fit_n;
  }
  for (T t : {T::HENRY, T::SINGLE_SITE_LANGMUIR_P, T::DUAL_SITE_LANGMUIR_P, T::SINGLE_SITE_LANGMUIR_C,
              T::DUAL_SITE_LANGMUIR_C, T::EXTENDED_SINGLE_SITE_LANGMUIR_P, T::EXTENDED_DUAL_SITE_LANGMUIR_P,
              T::SIPS_2, T::EXTENDED_SIPS_2, T::TOTH_2, T::GAB, T::GAB_YOUNG, T::TOTH_WADST, T::TOTH_HUMID,
              T::CUBIC_LANGMUIR, T::TOTH_CATSO, T::MULTI_SITE_LANGMUIR_P, T::TOTH_AD})
    k[static_cast<std::size_t>(t)].temperature_dependent = true;
  // A pure kind and its competitive form share their parameter layout.
  const std::pair<T, T> pairs[] = {
      {T::SINGLE_SITE_LANGMUIR_P, T::EXTENDED_SINGLE_SITE_LANGMUIR_P},
      {T::SINGLE_SITE_LANGMUIR_C, T::EXTENDED_SINGLE_SITE_LANGMUIR_C},
      {T::DUAL_SITE_LANGMUIR_P, T::EXTENDED_DUAL_SITE_LANGMUIR_P},
      {T::DUAL_SITE_LANGMUIR_C, T::EXTENDED_DUAL_SITE_LANGMUIR_C},
      {T::SIPS_2, T::EXTENDED_SIPS_2},
      {T::MULTI_SITE_LANGMUIR_P, T::EXTENDED_MULTI_SITE_LANGMUIR_P},
  };
  for (const auto& [a, b] : pairs) {
    auto& da = k[static_cast<std::size_t>(a)];
    auto& db = k[static_cast<std::size_t>(b)];
    da.has_pair = db.has_pair = true;
    da.pair = b;
    db.pair = a;
  }
  return k;
}

}  // namespace

const std::vector<IsothermKindDescriptor>& IsothermKindDescriptors() {
  static const std::vector<IsothermKindDescriptor> k = BuildIsothermKinds();
  return k;
}

const IsothermKindDescriptor& IsothermKind(IsothermType type) {
  const auto& all = IsothermKindDescriptors();
  const auto i = static_cast<std::size_t>(type);
  if (i >= all.size()) throw std::invalid_argument("unknown isotherm kind " + std::to_string(i));
  return all[i];
}

// ---- field bindings ---------------------------------------------------------------------

ModelFieldList ModelFields(IMassTransferModel* m) {
  ModelFieldList out;
  if (auto* d = dynamic_cast<DualRateLinearDrivingForce*>(m)) out = {{"split", &d->split_}};
  return out;
}

KindParameter SlowSiteParameter(const KindParameter& p) {
  KindParameter out = p;
  out.name = kSlowSitePrefix + p.name;
  out.label = "slow-site " + p.Label();
  return out;
}

const KindDescriptor* SlowSiteKind(IMassTransferModel* model) {
  IMassTransferCoefficientModel* slow = model ? model->SlowCoefficientModel() : nullptr;
  if (!slow) return nullptr;
  // One renamed copy per coefficient kind, built on first use.
  static const std::vector<K> renamed = [] {
    std::vector<K> out = KindDescriptors(ModelFamily::RateCoefficient);
    for (auto& k : out)
      for (auto& p : k.parameters) p = SlowSiteParameter(p);
    return out;
  }();
  const auto i = static_cast<std::size_t>(slow->GetModelType());
  return i < renamed.size() ? &renamed[i] : nullptr;
}

ModelFieldList SlowSiteFields(IMassTransferModel* model) {
  ModelFieldList out;
  IMassTransferCoefficientModel* slow = model ? model->SlowCoefficientModel() : nullptr;
  if (!slow) return out;
  for (auto& [name, p] : ModelFields(slow)) out.emplace_back(kSlowSitePrefix + name, p);
  return out;
}

ModelFieldList ResistanceFields(MassTransferCoefficientSeriesResistance* c) {
  if (!c) return {};
  return {{"film_resistance_factor", &c->film_resistance_factor_},
          {"tortuosity", &c->tortuosity_},
          {"macropore_void_fraction", &c->macropore_void_fraction_},
          {"molecular_diffusion_coefficient", &c->molecular_diffusion_coefficient_},
          {"crystal_radius", &c->crystal_radius_},
          {"micropore_diffusivity", &c->micropore_diffusivity_},
          {"micropore_activation_energy", &c->micropore_activation_energy_},
          {"concentration_floor", &c->concentration_floor_},
          {"k", &c->k_},
          {"activation_energy", &c->activation_energy_},
          {"pore_radius", &c->pore_radius_},
          {"surface_diffusivity", &c->surface_diffusivity_},
          {"surface_activation_energy", &c->surface_activation_energy_},
          {"stagnant_fraction_floor", &c->stagnant_fraction_floor_}};
}

MassTransferCoefficientType CoefficientPreset(IMassTransferCoefficientModel* m) {
  if (!m) return MassTransferCoefficientType::CONSTANT;
  if (auto* g = dynamic_cast<MassTransferCoefficientSeriesResistance*>(m)) return g->PresetType();
  return m->GetModelType();
}

ModelFieldList PresetFields(IMassTransferCoefficientModel* m, MassTransferCoefficientType preset) {
  auto* c = dynamic_cast<MassTransferCoefficientSeriesResistance*>(m);
  if (!c) return ModelFields(m);
  // The parameters the preset shows, under its kind's names (arrhenius:
  // pre_exp_factor is the lumped k); custom: every parameter.
  ModelFieldList out;
  using T = MassTransferCoefficientType;
  switch (preset) {
    case T::CONSTANT: out = {{"k", &c->k_}}; break;
    case T::ARRHENIUS: out = {{"pre_exp_factor", &c->k_}, {"activation_energy", &c->activation_energy_}}; break;
    case T::MACROPORE:
      out = {{"tortuosity", &c->tortuosity_},
             {"macropore_void_fraction", &c->macropore_void_fraction_},
             {"molecular_diffusion_coefficient", &c->molecular_diffusion_coefficient_}};
      break;
    case T::MACROPORE_KNUDSEN:
      out = {{"pore_radius", &c->pore_radius_},
             {"tortuosity", &c->tortuosity_},
             {"macropore_void_fraction", &c->macropore_void_fraction_},
             {"molecular_diffusion_coefficient", &c->molecular_diffusion_coefficient_}};
      break;
    case T::HAYNES_1973:
      out = {{"tortuosity", &c->tortuosity_}, {"macropore_void_fraction", &c->macropore_void_fraction_}};
      break;
    case T::MACROPORE_CAPACITY:
      out = {{"tortuosity", &c->tortuosity_},
             {"macropore_void_fraction", &c->macropore_void_fraction_},
             {"concentration_floor", &c->concentration_floor_},
             {"molecular_diffusion_coefficient", &c->molecular_diffusion_coefficient_}};
      break;
    default: out = ResistanceFields(c); break;
  }
  return out;
}

ModelFieldList ModelFields(IMassTransferCoefficientModel* m) {
  ModelFieldList out;
  if (auto* c = dynamic_cast<MassTransferCoefficientConstant*>(m)) {
    out = {{"k", &c->constant_mtc_}};
  } else if (auto* c = dynamic_cast<MassTransferCoefficientMacropore*>(m)) {
    out = {{"tortuosity", &c->tortuosity_},
           {"macropore_void_fraction", &c->macropore_void_fraction_},
           {"molecular_diffusion_coefficient", &c->molecular_diffusion_coefficient_}};
  } else if (auto* c = dynamic_cast<MassTransferCoefficientMacroporeKnudsen*>(m)) {
    out = {{"pore_radius", &c->pore_radius_},
           {"tortuosity", &c->tortuosity_},
           {"macropore_void_fraction", &c->macropore_void_fraction_},
           {"molecular_diffusion_coefficient", &c->molecular_diffusion_coefficient_}};
  } else if (auto* c = dynamic_cast<MassTransferCoefficient_Haynes*>(m)) {
    out = {{"tortuosity", &c->tortuosity_}, {"macropore_void_fraction", &c->macropore_void_fraction_}};
  } else if (auto* c = dynamic_cast<MassTransferCoefficientArrhenius*>(m)) {
    out = {{"pre_exp_factor", &c->pre_exp_factor_}, {"activation_energy", &c->activation_energy_}};
  } else if (auto* c = dynamic_cast<MassTransferCoefficientMacroporeCapacity*>(m)) {
    out = {{"tortuosity", &c->tortuosity_},
           {"macropore_void_fraction", &c->macropore_void_fraction_},
           {"concentration_floor", &c->concentration_floor_},
           {"molecular_diffusion_coefficient", &c->molecular_diffusion_coefficient_}};
  } else if (auto* c = dynamic_cast<MassTransferCoefficientSeriesResistance*>(m)) {
    out = ResistanceFields(c);
  } else if (auto* c = dynamic_cast<LegacySeriesResistanceV1*>(m)) {
    out = {{"film_resistance_factor", &c->film_resistance_factor_},
           {"tortuosity", &c->tortuosity_},
           {"macropore_void_fraction", &c->macropore_void_fraction_},
           {"molecular_diffusion_coefficient", &c->molecular_diffusion_coefficient_},
           {"crystal_radius", &c->crystal_radius_},
           {"micropore_diffusivity", &c->micropore_diffusivity_},
           {"micropore_activation_energy", &c->micropore_activation_energy_},
           {"capacity_factor", &c->capacity_factor_},
           {"concentration_floor", &c->concentration_floor_}};
  }
  return out;
}

ModelFieldList ModelFields(IDispersionModel* m) {
  if (auto* d = dynamic_cast<DispersionModelConstant*>(m)) return {{"dispersion_coefficient", &d->dispersion_coefficient_}};
  return {};
}

ModelFieldList ModelFields(IHeatDispersionModel* m) {
  if (auto* d = dynamic_cast<HeatDispersionModelConstant*>(m))
    return {{"heat_dispersion_coefficient", &d->dispersion_coefficient_}};
  if (auto* d = dynamic_cast<HeatDispersionModelStagnantDynamic*>(m))
    return {{"dynamic_coefficient", &d->dynamic_coefficient_}};
  return {};
}

ModelFieldList ModelFields(IInternalHeatTransferModel* m) {
  if (auto* h = dynamic_cast<ConstantInternalHeatTransferModel*>(m))
    return {{"internal_htc", &h->heat_transfer_coefficient_}};
  if (auto* h = dynamic_cast<InternalHeatTransferModel_Leva*>(m))
    return {{"leva_eta1", &h->eta1}, {"leva_eta2", &h->eta2}, {"leva_exp_coeff", &h->exp_coeff}};
  return {};
}

ModelFieldList ModelFields(IExternalHeatTransferModel* m) {
  if (auto* h = dynamic_cast<ConstantExternalHeatTransferModel*>(m))
    return {{"external_htc", &h->heat_transfer_coefficient_}};
  if (auto* h = dynamic_cast<ExternalHeatTransferModel_Holman*>(m))
    return {{"holman_c", &h->c}, {"holman_m", &h->m}, {"holman_n", &h->n}, {"external_velocity", &h->external_velocity}};
  if (auto* h = dynamic_cast<ExternalHeatTransferModel_ChurchillBernstein*>(m))
    return {{"external_velocity", &h->external_velocity}};
  if (auto* h = dynamic_cast<ExternalHeatTransferModel_MixedConvection*>(m))
    return {{"external_velocity", &h->external_velocity}, {"mixed_convection_exponent", &h->exponent}};
  return {};
}

ModelFieldList ModelFields(IParticleHeatTransferModel* m) {
  if (auto* h = dynamic_cast<ConstantParticleHeatTransferModel*>(m))
    return {{"particle_htc", &h->heat_transfer_coefficient_}};
  return {};
}

ModelFieldList ModelFields(IBoundaryValue* m) {
  if (auto* v = dynamic_cast<ConstantBoundaryValue*>(m)) return {{"value", &v->constant_value_}};
  if (auto* v = dynamic_cast<LinearBoundaryValue*>(m))
    return {{"start", &v->start_value_}, {"end", &v->end_value_}, {"time", &v->ramp_time_}};
  if (auto* v = dynamic_cast<ExponentialBoundaryValue*>(m))
    return {{"start", &v->start_value_}, {"end", &v->end_value_}, {"time", &v->step_time_}, {"factor", &v->factor_}};
  if (auto* v = dynamic_cast<LogLinearBoundaryValue*>(m))
    return {{"start", &v->start_value_}, {"end", &v->end_value_}, {"time", &v->ramp_time_}};
  if (auto* v = dynamic_cast<DoubleExponentialBoundaryValue*>(m))
    return {{"start", &v->start_value_},
            {"end", &v->end_value_},
            {"rate_1", &v->rate_1_},
            {"rate_2", &v->rate_2_},
            {"weight", &v->weight_}};
  return {};
}

ModelFieldList ModelFields(IPumpEfficiencyModel* m) {
  if (auto* e = dynamic_cast<ConstantPumpEfficiencyModel*>(m)) return {{"efficiency", &e->efficiency_}};
  if (auto* e = dynamic_cast<VacuumPumpEfficiencyModel*>(m)) return {{"eta_max", &e->eta_max_}, {"alpha", &e->alpha_}};
  if (auto* e = dynamic_cast<PolyPumpEfficiencyModel*>(m))
    return {{"poly_a", &e->a_}, {"poly_b", &e->b_}, {"poly_c", &e->c_},
            {"poly_d", &e->d_}, {"poly_e", &e->e_}, {"poly_f", &e->f_}};
  return {};
}

ModelFieldList ModelFields(IPumpPowerModel* m) {
  if (auto* p = dynamic_cast<ConstantPumpPowerModel*>(m)) return {{"power", &p->power_}};
  if (auto* p = dynamic_cast<PolyPumpPowerModel*>(m))
    return {{"power_poly_a", &p->poly_.a}, {"power_poly_b", &p->poly_.b}, {"power_poly_c", &p->poly_.c},
            {"power_poly_d", &p->poly_.d}, {"power_poly_e", &p->poly_.e}, {"power_poly_f", &p->poly_.f}};
  return {};
}

ModelFieldList ModelFields(IPump* pump) {
  if (auto* c = dynamic_cast<Compressor*>(pump)) return {{"suction_pressure", &c->suction_pressure_}};
  if (auto* v = dynamic_cast<VacuumPump*>(pump)) return {{"discharge_pressure", &v->discharge_pressure_}};
  if (auto* l = dynamic_cast<LiquidPump*>(pump))
    return {{"suction_pressure", &l->suction_pressure_}, {"discharge_pressure", &l->discharge_pressure_}};
  return {};
}

std::vector<std::string> CarryOverParameters(const KindDescriptor& from_kind, const ModelFieldList& from,
                                             const KindDescriptor& to_kind, const ModelFieldList& to) {
  std::vector<std::string> copied;
  for (const auto& [name, dst] : to) {
    const KindParameter* tp = to_kind.Find(name);
    const KindParameter* fp = from_kind.Find(name);
    if (!tp || !fp || tp->unit != fp->unit || !dst) continue;
    for (const auto& [from_name, src] : from) {
      if (from_name != name || !src) continue;
      *dst = *src;
      copied.push_back(name);
      break;
    }
  }
  return copied;
}

const KindDescriptor& ResistanceKind() {
  return *KindAt(ModelFamily::RateCoefficient, static_cast<std::size_t>(MassTransferCoefficientType::SERIES_RESISTANCE));
}

namespace {
void ReplaceAll(std::string& s, const std::string& from, const std::string& to) {
  for (std::size_t at = s.find(from); at != std::string::npos; at = s.find(from, at + to.size()))
    s.replace(at, from.size(), to);
}
bool IsZeroNumber(const ExpressionParam& p) { return !p.HasExpression() && p.Get() == 0.0; }
}  // namespace

// The Sherwood number of a packed layer's film correlation (film_correlation.h),
// then the Reynolds and Schmidt numbers it reads.
std::vector<std::string> FilmCorrelationLatex(FilmCorrelation c) {
  std::string sh;
  switch (c) {
    case FilmCorrelation::Gunn:
      sh = R"(Sh = \left(7 - 10\,\varepsilon_b + 5\,\varepsilon_b^{2}\right)\left(1 + 0.7\,Re^{0.2}\,Sc^{1/3}\right))"
           R"( + \left(1.33 - 2.4\,\varepsilon_b + 1.2\,\varepsilon_b^{2}\right)Re^{0.7}\,Sc^{1/3})";
      break;
    case FilmCorrelation::RanzMarshall: sh = R"(Sh = 2 + 0.6\,Re^{1/2}\,Sc^{1/3})"; break;
    case FilmCorrelation::WilsonGeankoplis:
      sh = R"(Sh = \frac{1.09}{\varepsilon_b}\,Re^{1/3}\,Sc^{1/3})";
      break;
    case FilmCorrelation::WakaoFunazkri:
    default: sh = R"(Sh = 2 + 1.1\,Sc^{1/3}\,Re^{0.6})"; break;
  }
  return {sh, R"(Re = \frac{\rho_g\,u\,d_p}{\mu})", R"(Sc = \frac{\mu}{\rho_g\,D_{m,i}})"};
}

namespace {
// The definition lines of one fragment: the parts between "\\".
void AppendLines(const std::string& fragment, std::vector<std::string>& lines) {
  std::size_t at = 0;
  while (at <= fragment.size()) {
    std::size_t next = fragment.find("\\\\", at);
    std::string line = fragment.substr(at, next == std::string::npos ? std::string::npos : next - at);
    while (!line.empty() && line.front() == ' ') line.erase(0, 1);
    while (!line.empty() && line.back() == ' ') line.pop_back();
    if (!line.empty()) lines.push_back(line);
    if (next == std::string::npos) break;
    at = next + 2;
  }
}
// The line aligned on its first " = " (an aligned row).
std::string Aligned(std::string line) {
  const std::size_t eq = line.find(" = ");
  if (eq != std::string::npos) line.replace(eq, 3, " &= ");
  return line;
}
}  // namespace

std::string MassTransferEquationLatex(const MassTransferCoefficientSeriesResistance& model, DiffusionShape shape,
                                      const FilmCorrelation* film, bool core) {
  core = core && shape == DiffusionShape::Sphere;
  const KindDescriptor& kind = ResistanceKind();
  const bool molecular = model.MolecularDiffusion();
  const bool knudsen = model.KnudsenDiffusion();
  // The stagnant closure: molecular alone D_{S,i} = D_{m,i} / S_i; with
  // Knudsen S_i in the Bosanquet line.
  const auto closure = static_cast<std::size_t>(model.Closure());
  const bool stagnant = model.Closure() == PoreFluxClosure::STAGNANT;
  const char* pore_d = molecular && knudsen ? "D_{B,i}" : knudsen ? "D_{K,i}" : stagnant ? "D_{S,i}" : "D_{m,i}";
  std::vector<std::string> terms, wheres;
  for (const ResistanceDescriptor& r : kind.resistances) {
    if (!model.Enabled(r.tag)) continue;
    if (!r.parent.empty() && !model.Enabled(r.parent)) continue;
    const ResistanceDescriptor::Latex& f = r.Fragments(shape);
    if (!f.term.empty()) {
      std::string term = f.term;
      // An enabled refinement may give the term its own form (surface).
      for (const ResistanceDescriptor& child : kind.resistances)
        if (child.parent == r.tag && model.Enabled(child.tag) && !child.Fragments(shape).parent_term.empty())
          term = child.Fragments(shape).parent_term;
      if (core && r.tag == "film") ReplaceAll(term, "{K}r_p", R"(\left(1 - \kappa^{3}\right){K}r_p)");
      if (core && r.tag == "macropore") {
        ReplaceAll(term, R"({15\,)", R"({F\,)");
        ReplaceAll(term, R"({15\left()", R"({F\left()");
      }
      ReplaceAll(term, "{K}", r.scaled_by_capacity ? "K\\," : "");
      ReplaceAll(term, "{D}", pore_d);
      terms.push_back(term);
    }
    if (core && r.tag == "macropore")
      wheres.push_back(R"(F = \frac{15\left(1 + \kappa + \kappa^{2}\right)}{\left(1 - \kappa\right)^{2})"
                       R"(\left(1 + 3\,\kappa + 6\,\kappa^{2} + 5\,\kappa^{3}\right)})");
    // Both pore diffusivities: the Bosanquet mean, before the D_K line.
    if (r.tag == "knudsen" && molecular)
      wheres.push_back(stagnant ? R"(\frac{1}{D_{B,i}} = \frac{1}{D_{K,i}} + \frac{S_i}{D_{m,i}})"
                                : R"(\frac{1}{D_{B,i}} = \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}})");
    // The stagnant closure without Knudsen: D_{S,i}, after the molecular switch.
    if (r.tag == "molecular" && stagnant && !knudsen) wheres.push_back(R"(D_{S,i} = \frac{D_{m,i}}{S_i})");
    const ExpressionParam* ea = r.tag == "lumped"      ? &model.activation_energy_
                                : r.tag == "micropore" ? &model.micropore_activation_energy_
                                : r.tag == "surface"   ? &model.surface_activation_energy_
                                                       : nullptr;
    const std::string& where = (!f.where_isothermal.empty() && ea && IsZeroNumber(*ea)) ? f.where_isothermal : f.where;
    AppendLines(where, wheres);
    if (r.tag == "film" && film && shape != DiffusionShape::Slab)
      for (const std::string& line : FilmCorrelationLatex(*film)) wheres.push_back(line);
  }
  if (terms.empty()) return "";
  if (closure < kind.pore_flux_closures.size() && !kind.pore_flux_closures[closure].latex.empty())
    AppendLines(kind.pore_flux_closures[closure].latex, wheres);
  const auto m = static_cast<std::size_t>(model.CapacityMode());
  if (model.UsesCapacityFactor() && m < kind.capacity_modes.size() && !kind.capacity_modes[m].latex.empty())
    AppendLines(kind.capacity_modes[m].latex, wheres);
  std::string eq = "\\frac{1}{k_i} = ";
  for (std::size_t i = 0; i < terms.size(); ++i) eq += (i ? " + " : "") + terms[i];
  if (wheres.empty()) return eq;
  std::string out = "\\begin{aligned}" + Aligned(eq);
  for (const std::string& w : wheres) out += " \\\\ " + Aligned(w);
  return out + "\\end{aligned}";
}

DiffusionShape LayerDiffusionShape(const MixedAdsorbentLayer& layer) {
  if (layer.IsStructured()) return DiffusionShape::Slab;
  return layer.particle_shape_ == ParticleShape::Cylinder ? DiffusionShape::Cylinder : DiffusionShape::Sphere;
}

std::string MassTransferEquationLatex(const MassTransferCoefficientSeriesResistance& model,
                                      const MixedAdsorbentLayer& layer) {
  const DiffusionShape shape = LayerDiffusionShape(layer);
  return MassTransferEquationLatex(model, shape, shape == DiffusionShape::Slab ? nullptr : &layer.film_correlation_,
                                   layer.HasCore());
}

}  // namespace adsim
