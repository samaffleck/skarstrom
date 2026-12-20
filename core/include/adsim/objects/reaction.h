/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Heterogeneous reactions on a catalyst solid.
//
// Reactions live on a solid (an Adsorbent of the AdsorbentDirectory) beside its
// adsorption physics: Adsorbent::reaction_source_. A catalyst is a solid with
// reactions (usually with inert isotherms); a catalyst mixed into a layer with
// a sorbent by mass fraction makes a sorption-enhanced reactor with no further
// machinery. Rates are per kilogram of the solid that carries them
// [mol/(kg s)], in moles of reaction extent (equations/reaction_kinds.h has the
// rate laws).
//
// This header holds the data model, the checks and the evaluation of a rate,
// an effectiveness factor and a heat of reaction at a given state. The
// balances of a run take them through UpdateReactions
// (equations/adsorbent_equations.h): component i gains
// S_i = sum_k rho_b,k sum_r (nu_r,i + nu_r,i*) eta_k,r r_k,r [mol/(m3 bed s)]
// (its net chemical generation in both phases), the total balance the sum
// over i, and the energy balance (the solid's in LTNE)
// Q = sum_k rho_b,k sum_r (-dH_r(T)) eta_k,r r_k,r [W/m3 bed].
//
// Adsorbed species. A stoichiometry (and every per-species map of a rate:
// orders, LHHW exponents) is keyed by species key: the component name for the
// gas ("CarbonDioxide"), and the name with kAdsorbedSuffix for the species
// adsorbed on the reaction's own solid ("CarbonDioxide*"; AdsorbedKey). An
// adsorbed species is a source in the loading balance of that solid,
//   dq_k,C/dt = J_k,C + R_k,C,  R_k,C = sum_r nu_r,C* eta_k,r r_k,r [mol/(kg s)],
// with J the transfer flux of the pair's rate model (0 when the pair's
// isotherm is Inert: a reaction-only loading). Its activity in a rate law is
// the coverage theta_C = q_C / q_ref,C, with q_ref the solid's reference
// capacity (ReactionSource::reference_capacity_). There is no spillover: a
// species adsorbed on one solid is not seen by another.

#include <cstdint>
#include <functional>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <cereal/access.hpp>
#include <cereal/cereal.hpp>
#include <cereal/types/map.hpp>
#include <cereal/types/memory.hpp>
#include <cereal/types/string.hpp>
#include <cereal/types/vector.hpp>

#include "adsim/equations/reaction_kinds.h"
#include "adsim/math/expression_param.h"

namespace adsim {

  class Fluid;
  class AdsorbentDirectory;
  class Bed;

  using ReactionID = std::size_t;

  // Enumerator values are what the deck stores, so never renumber them.
  //   Constant:  dH_r(T) = dH_ref
  //   Kirchhoff: dH_r(T) = dH_ref + sum_i nu_i integral_{T_ref}^{T} Cp_i dT,
  //              with the molar gas heat capacities the energy balance uses
  //              (Fluid::MolarEnthalpyChange; dCp (T - T_ref) for constant
  //              Cp_i). The default.
  enum class HeatOfReactionMode {
    Constant = 0,
    Kirchhoff = 1
  };

  //   Constant:  a user effectiveness factor eta (default 1).
  //   Thiele:    eta from the generalised (Aris-Bischoff) Thiele modulus of the
  //              key reactant in an isothermal particle without film
  //              resistance, with one effective diffusivity
  //              (Reaction::Effectiveness).
  //   DustyGas:  as Thiele, with the key reactant's effective diffusivity from
  //              the dusty-gas model along the composition path inside the
  //              particle (Reaction::DustyGasModulus). An older engine reads
  //              this value as unknown and runs the constant eta.
  enum class EffectivenessMode {
    Constant = 0,
    Thiele = 1,
    DustyGas = 2
  };

  // Gas-to-catalyst film resistance of a reaction (stored in the deck; never
  // renumber).
  //   None:        the rate is evaluated at the bulk gas of the cell (the
  //                default; the behaviour before the switch existed).
  //   Correlation: the rate is evaluated at the catalyst surface, whose key
  //                reactant concentration balances the film flux
  //                k_f a_v (C_A,b - C_A,s) against the consumption of A
  //                (Reaction::FilmLimitedRate); k_f from the layer's
  //                Sherwood number. Gas only.
  enum class ExternalFilm {
    None = 0,
    Correlation = 1
  };

  // Phase of a stoichiometry entry (stored in the deck; never renumber).
  //   Gas:      the component in the gas phase.
  //   Adsorbed: the component adsorbed on the reaction's own solid (the
  //             species key "<Component>*").
  enum class Phase {
    Gas = 0,
    Adsorbed = 1
  };

  // The suffix of an adsorbed species key ("CarbonDioxide*").
  inline constexpr char kAdsorbedSuffix = '*';
  // "<component>*".
  inline std::string AdsorbedKey(const std::string& component) { return component + kAdsorbedSuffix; }
  // True when `key` names an adsorbed species.
  inline bool IsAdsorbedKey(const std::string& key) { return !key.empty() && key.back() == kAdsorbedSuffix; }
  // The component and the phase of a species key.
  inline std::pair<std::string, Phase> SplitSpeciesKey(const std::string& key) {
    if (IsAdsorbedKey(key)) return {key.substr(0, key.size() - 1), Phase::Adsorbed};
    return {key, Phase::Gas};
  }
  // The species key of a component in a phase.
  inline std::string SpeciesKey(const std::string& component, Phase phase) {
    return phase == Phase::Adsorbed ? AdsorbedKey(component) : component;
  }
  // The mean pore radius [m] that the first switch of a reaction to the
  // dusty-gas effectiveness gives a solid without one (SetReactionEffectiveness).
  inline constexpr double kDefaultDustyGasPoreRadius = 1e-8;
  // The default reference capacity q_ref of an adsorbed species [mol/kg].
  inline constexpr double kDefaultReferenceCapacity = 1.0;

  // The steps of the cycle a reaction runs in (stored in the deck; never
  // renumber). All: every step. Listed: only the steps whose ID is in
  // Reaction::steps_. Outside its scope a reaction has rate 0 (every rate
  // kind), so its generation, heat and loading source vanish there.
  enum class StepScope {
    All = 0,
    Listed = 1
  };

  const char* HeatOfReactionModeString(HeatOfReactionMode m);   // "constant", "kirchhoff"
  const char* EffectivenessModeString(EffectivenessMode m);     // "constant", "thiele", "dusty_gas"
  const char* ExternalFilmString(ExternalFilm f);               // "none", "correlation"

  class EffectivenessModel {
  public:
    EffectivenessMode mode_ = EffectivenessMode::Constant;
    ExpressionParam effectiveness_{1.0};   // eta [-] (Constant)
    std::string key_component_{};          // key reactant (Thiele, DustyGas)
    ExpressionParam tortuosity_{3.0};      // particle tortuosity [-] (Thiele; DustyGas reads the solid's)
    // DustyGas: true keeps the viscous (pressure-driven) flux with the
    // permeability of the solid's pore structure; false is the isobaric limit
    // (B0 -> infinity, grad P = 0).
    bool viscous_flow_ = true;
    // Gas-to-catalyst film resistance, in series with eta (every mode).
    ExternalFilm external_film_ = ExternalFilm::None;

    void EvaluateExpressions(const EvalContext& ctx) {
      effectiveness_.Evaluate(ctx);
      tortuosity_.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 2 adds the viscous-flow switch (absent in version 1: true).
    // Version 3 adds the external film (absent: None).
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("Mode", mode_),
         cereal::make_nvp("Effectiveness", effectiveness_),
         cereal::make_nvp("Key_Component", key_component_),
         cereal::make_nvp("Tortuosity", tortuosity_));
      if (version >= 2) ar(cereal::make_nvp("Viscous_Flow", viscous_flow_));
      else if constexpr (Archive::is_loading::value) viscous_flow_ = true;
      if (version >= 3) ar(cereal::make_nvp("External_Film", external_film_));
      else if constexpr (Archive::is_loading::value) external_film_ = ExternalFilm::None;
    }
  };

  // The particle (or washcoat) a reaction diffuses into, by its Aris length
  // L = V_p / S_x (particle volume over the external surface that the gas
  // reaches). Sphere of radius R: L = R / 3; infinite cylinder of radius R
  // (end faces excluded): L = R / 2; slab of half-thickness l (a washcoat on
  // an impermeable wall, or half a wall wetted on both faces): L = l.
  struct ParticleGeometry {
    enum class Shape { Sphere, Cylinder, Slab };
    Shape shape = Shape::Sphere;
    double length = 0.0;  // L [m]
  };

  // eta of a shape from its generalised (Aris) modulus phi:
  //   sphere    (1 / phi) (coth(3 phi) - 1 / (3 phi))   ~ 1 - 0.6 phi^2
  //   cylinder  I1(2 phi) / (phi I0(2 phi))              ~ 1 - phi^2 / 2
  //   slab      tanh(phi) / phi                          ~ 1 - phi^2 / 3
  // each -> 1 / phi at large phi. 1 for phi <= 0 or NaN.
  double ShapeEffectiveness(ParticleGeometry::Shape shape, double phi);

  // Gas transport in the pores of a solid for the dusty-gas effectiveness.
  // `D` is the dense n x n table (row-major, diagonal unused) of the
  // molecular binary diffusivities D_ij [m2/s] at `pressure` (not effective;
  // D_ij P is held constant along the path), in the order of `components`;
  // `molar_mass` [kg/mol] in the same order. The effective values are
  // (eps_p / tau) D_ij and (eps_p / tau) D_K,i with D_K,i from the pore radius.
  struct PoreTransport {
    double porosity_over_tortuosity = 0.0;  // eps_p / tau [-]
    double pore_radius = 0.0;               // mean pore radius r [m]
    // Effective permeability B0 [m2]; 0 = (eps_p / tau) r^2 / 8.
    double permeability = 0.0;
    double viscosity = 0.0;                 // gas viscosity [Pa s], fixed along the path
    bool viscous_flow = true;               // false: isobaric limit
    double pressure = 0.0;                  // pressure of the D table [Pa]
    const std::vector<std::string>* components = nullptr;
    const double* D = nullptr;
    const double* molar_mass = nullptr;
  };

  // The dusty-gas modulus of a reaction (Reaction::DustyGasModulus).
  struct DustyGasPath {
    bool ok = false;          // false: eta = 1 by a guard (see `guard`)
    bool guard = false;       // true: H_A <= 0 or the kernel refused a state
    bool ended = false;       // the path reached an end event
    int steps = 0;            // RK4 steps taken
    double C_end = 0.0;       // key reactant concentration at the end [mol/m3]
    double integral = 0.0;    // integral of D_eff,A R_A dC_A [mol^2 / (m4 s^2)]
    double phi = 0.0;         // generalised modulus [-]
    double eta = 1.0;         // effectiveness factor [-]
  };

  // The key reactant's effective diffusivity D_eff,A = 1 / H_A [m2/s] of the
  // dusty-gas flux-ratio reduction (N_j = alpha_j N_A) at partial pressures
  // p [Pa] (order of pores.components) and temperature T [K]; `key` is A's
  // index. Writes dp_i/dp_A = H_i / H_A to `slope` when given. Returns NaN
  // when the state is refused (no gas, or the kernel refuses its inputs) and
  // a value <= 0 when H_A <= 0.
  double DustyGasKeyDiffusivity(const PoreTransport& pores, const double* p, double T, const double* alpha,
                                int key, double* slope = nullptr);

  // The element balance of a reaction (Reaction::CheckElements).
  struct ElementBalance {
    // False when some component has no element formula (the balance was not
    // checked; `unknown` lists those components).
    bool checked = false;
    std::vector<std::string> unknown{};
    // sum_i nu_i * (atoms of element e in i), for every element whose sum is
    // not zero within the tolerance. Empty when balanced.
    std::map<std::string, double> imbalance{};
    bool Balanced() const { return checked && imbalance.empty(); }
  };

  class Reaction {
  public:
    Reaction() = default;
    Reaction(std::string name, ReactionID id) : name_(std::move(name)), id_(id) {}
    Reaction(Reaction&&) = default;
    Reaction& operator=(Reaction&&) = default;
    Reaction(const Reaction&) = delete;
    Reaction& operator=(const Reaction&) = delete;

    std::string name_ = "Reaction";
    ReactionID id_ = 0;                               // stable; registry path reaction[ID]
    std::map<std::string, double> nu_{};              // stoichiometry by species key; < 0 reactant, > 0 product
    std::unique_ptr<IReactionRate> rate_{};
    RateBasis basis_ = RateBasis::PartialPressure;
    ExpressionParam heat_of_reaction_{0.0};           // dH_r at T_ref [J/mol of extent], < 0 exothermic
    HeatOfReactionMode heat_mode_ = HeatOfReactionMode::Kirchhoff;
    ExpressionParam heat_reference_temperature_{298.15};  // T_ref [K]
    EffectivenessModel effectiveness_{};
    // The steps the reaction runs in. `steps_` holds Step::id_ values (stable
    // under renaming and reordering) and is used only when Listed. An older
    // engine drops both and runs the reaction in every step.
    StepScope step_scope_ = StepScope::All;
    std::vector<std::size_t> steps_{};

    // True when the reaction runs in the step with ID `step_id`: always for
    // All, else when the ID is listed.
    bool ActiveIn(std::size_t step_id) const;

    // Replace the stoichiometry. Exact-zero coefficients are dropped; the rate
    // gets default orders for components it has none for.
    void SetStoichiometry(const std::map<std::string, double>& nu);
    // A new rate of `type`; parameters whose leaf (ReactionRateFields) the
    // new layout shares keep their expression text.
    void SetRateType(ReactionRateType type);

    // Every species key the reaction names: the stoichiometry and every
    // per-species rate entry (orders, adsorption exponents), and, for the
    // expression kind, the adsorbed species whose q_<C> or theta_<C> its
    // formula names.
    std::vector<std::string> Components() const;
    // True when the species `key` matters to the reaction: a nonzero
    // coefficient, order or adsorption exponent (or the expression kind names
    // it). A component name matches its gas species; "<C>*" its adsorbed one.
    bool UsesSpecies(const std::string& key) const;
    // True when the reaction uses component C in either phase (C or C*).
    bool UsesComponent(const std::string& component) const;
    // Erase the exact-zero entries of a component (both of its species) the
    // reaction does not use. False (nothing changed) when UsesComponent.
    bool RemoveComponent(const std::string& component);
    // True when the component of every species the reaction uses is in
    // `components`.
    bool IsActive(const std::vector<std::string>& components) const;
    // A negative (positive) coefficient in either phase.
    bool HasReactant() const;
    bool HasProduct() const;
    // True when AdsorbedComponents is not empty.
    bool HasAdsorbedSpecies() const;
    // The components whose adsorbed species the reaction names (sorted): a
    // stoichiometry entry "<C>*", or a nonzero order or exponent of a rate
    // kind. The q_<C> / theta_<C> names of an expression rate do not count.
    std::vector<std::string> AdsorbedComponents() const;

    // Element balance with the element formulas of fluid.h (an adsorbed
    // species counts as its component); an element sums to zero when
    // |sum| <= tolerance.
    ElementBalance CheckElements(double tolerance = 1e-9) const;

    // Intrinsic rate per kg of solid [mol/(kg s)] at a state (cached values;
    // call EvaluateExpressions first). 0 without a rate.
    double IntrinsicRate(const ReactionState& state);
    // Effectiveness factor eta [-] at the particle surface state `surface`.
    // Constant mode: the user value. Thiele mode: the generalised modulus of
    // the key reactant A (effectiveness_.key_component_, else the first
    // reactant) for a sphere of radius `particle_radius` [m],
    //   phi = (R_p / 3) R_A(C_A,s) / sqrt(2 integral_{C_A,eq}^{C_A,s} D_eff R_A(C) dC),
    //   eta = (1 / phi) (1 / tanh(3 phi) - 1 / (3 phi))   (-> 1 as phi -> 0),
    // with R_A = |nu_A| rho_p r the consumption of A per particle volume
    // [mol/(m3 s)], rho_p = `particle_density` [kg/m3] and D_eff =
    // `effective_diffusivity` [m2/s]. Inside the particle the other components
    // follow A along the stoichiometry (equal diffusivities) at the surface P
    // and T, C_j = C_j,s + (nu_j / nu_A) (C_A - C_A,s), clipped at 0; the
    // integral is an 8-point Gauss-Legendre rule. The lower limit is where
    // the rate vanishes along that line: the equilibrium concentration of a
    // reversible rate (a 1D root, warm-started from *warm_start when given and
    // stored back there), else the concentration at which a reactant runs
    // out. A reaction running backwards at the surface (r < 0) is treated the
    // same way with A as the product. eta = 1 when the rate at the surface is
    // 0 or the integral vanishes. For a first-order irreversible rate this is
    // eta = 3 / phi1^2 (phi1 coth phi1 - 1), phi1 = R_p sqrt(k_v / D_eff).
    double Effectiveness(const ReactionState& surface, double particle_radius, double particle_density,
                         double effective_diffusivity, double* warm_start = nullptr);
    // As above for a particle of any shape (ParticleGeometry; the sphere of
    // radius R is {Sphere, R / 3}), with phi on the Aris length L in place of
    // R_p / 3 and eta = ShapeEffectiveness(shape, phi). DustyGas mode reads
    // `pores` (nullptr: eta = 1) and ignores `effective_diffusivity`
    // (DustyGasModulus).
    double Effectiveness(const ReactionState& surface, const ParticleGeometry& geometry, double particle_density,
                         double effective_diffusivity, const PoreTransport* pores = nullptr,
                         double* warm_start = nullptr);
    // The dusty-gas effectiveness, whatever the mode. With alpha_j =
    // nu_j / nu_A (alpha_A = 1, 0 for a component outside the reaction), the
    // flux-ratio coefficients H_i of the kernel (equations/dusty_gas.h) give
    // dp_i/dp_A = H_i / H_A and D_eff,A = 1 / H_A. From the surface state the
    // path dp_i/dp_A = H_i / H_A is integrated with fixed-step classical RK4
    // (`steps` steps over the stoichiometric line's range of C_A, then at
    // most `steps` more), together with integral D_eff,A R_A dC_A, at the
    // catalyst temperature (isothermal particle). The path ends where the
    // rate changes sign, a component runs out, or (guard: eta = 1) H_A <= 0;
    // the end is found by regula falsi on the step's cubic Hermite
    // interpolant, and the last step is taken again up to the end. Then
    //   phi = L R_A,s / sqrt(2 integral_{C_end}^{C_A,s} D_eff,A R_A dC_A),
    //   eta = ShapeEffectiveness(shape, phi).
    // C_end is stored in *warm_start when given.
    DustyGasPath DustyGasModulus(const ReactionState& surface, const ParticleGeometry& geometry,
                                 double particle_density, const PoreTransport& pores, int steps = 16,
                                 double* warm_start = nullptr);
    // The observed rate per kg of solid [mol/(kg s)] under a gas-to-catalyst
    // film (ExternalFilm::Correlation): eta(s) r(s) at the surface state s
    // whose key reactant concentration C_A,s solves the film balance
    //   k_f a_v (C_A,b - C_A,s) = -nu_A rho_b eta(s) r(s),
    // with `film_conductance` = k_f a_v [1/s] per bed volume, rho_b =
    // `bulk_density` [kg/m3 of bed] and A the key reactant (KeyReactant()).
    // The other components follow A on the stoichiometric line from the bulk,
    // C_j,s = C_j,b + (nu_j / nu_A) (C_A,s - C_A,b), clipped at 0 (equal film
    // coefficients), at the bulk T and P. `eta` gives the effectiveness at a
    // surface state. The root lies between the bulk and where the rate
    // vanishes on the line (Illinois regula falsi, warm-started from
    // *warm_start, the last C_A,s / C_A,b of the cell, stored back). A rate
    // that runs backwards is treated the same way with A as the product.
    // Without a key reactant or a positive finite conductance and bulk
    // density, the rate at the bulk state. For a first-order irreversible
    // rate r = k C_A at constant eta this is
    //   r_obs = C_A,b / (1 / (eta k) + rho_b / (k_f a_v)).
    double FilmLimitedRate(const ReactionState& bulk, double film_conductance, double bulk_density,
                           const std::function<double(const ReactionState&)>& eta, double* warm_start = nullptr);
    // The key reactant of the Thiele and DustyGas modes: key_component_ when
    // it is a reactant, else the first reactant ("" without one).
    std::string KeyReactant() const;
    // True when the rate reads the loading: an expression naming q_<C>,
    // theta_<C> or theta_free.
    bool RateReadsLoading() const;
    // dCp = sum_i nu_i Cp_i + sum_C nu_C* Cpa_C [J/(mol K)] from the molar
    // gas heat capacities `molar_cp` and the adsorbed-phase heat capacities
    // `adsorbed_cp` of the solid (both by component; an absent component
    // counts as 0).
    double DeltaHeatCapacity(const std::map<std::string, double>& molar_cp,
                             const std::map<std::string, double>& adsorbed_cp = {}) const;
    // dH_r(T) [J/mol] by heat_mode_. The heat of reaction is entered per mol
    // of extent with the adsorbed species in their adsorbed state:
    // dH_r(ads basis) = dH_r(gas) + sum_C nu_C* dH_ads,C.
    double HeatOfReaction(double T, const std::map<std::string, double>& molar_cp,
                          const std::map<std::string, double>& adsorbed_cp = {}) const;
    // As above with the fluid's heat capacities, integrated from T_ref to T
    // (Fluid::MolarEnthalpyChange; the fluid must be initialised). An
    // adsorbed species takes the adsorbed-phase heat capacity the energy
    // balance uses (Fluid::AdsorbedPhaseHeatCapacity: the gas polynomial,
    // integrated, or the constant value).
    double HeatOfReaction(double T, const Fluid& fluid) const;

    // `adsorbed` lists the components that have a reference capacity on the
    // solid: an expression rate may name their q_<C> and theta_<C>.
    void EvaluateExpressions(const EvalContext& ctx, const std::vector<std::string>& adsorbed = {});

  private:
    double ThieleEffectiveness(const ReactionState& surface, const ParticleGeometry& geometry,
                               double particle_density, double effective_diffusivity, double* warm_start);

    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const /*version*/);
  };

  class ReactionSource {
  public:
    ReactionSource() = default;
    ReactionSource(ReactionSource&&) = default;
    ReactionSource& operator=(ReactionSource&&) = default;
    ReactionSource(const ReactionSource&) = delete;
    ReactionSource& operator=(const ReactionSource&) = delete;

    std::vector<Reaction> reactions_{};
    // Reference capacity q_ref,C of each adsorbed species on this solid
    // [mol/kg]: the coverage of a rate is theta_C = q_C / q_ref,C. One entry
    // per component that a reaction of the solid names as C*
    // (SyncReferenceCapacities seeds and prunes them).
    std::map<std::string, ExpressionParam> reference_capacity_{};

    // A new reaction with a fresh ID (1, 2, ...) and a rate of `type`.
    ReactionID Add(const std::string& name, const std::map<std::string, double>& nu,
                   ReactionRateType type = ReactionRateType::PowerLaw);
    // False when there is no reaction `id`.
    bool Remove(ReactionID id);
    Reaction* Find(ReactionID id);
    const Reaction* Find(ReactionID id) const;
    // Throws std::out_of_range when absent.
    Reaction& Get(ReactionID id);
    const Reaction& Get(ReactionID id) const;
    bool Empty() const { return reactions_.empty(); }
    ReactionID NextId() const { return next_id_; }

    // Names of the reactions that use `component` (Reaction::UsesComponent).
    std::vector<std::string> ReactionsUsing(const std::string& component) const;
    // The components some reaction names as an adsorbed species (sorted).
    std::vector<std::string> AdsorbedComponents() const;
    // True when some reaction names component C as an adsorbed species.
    bool NamesAdsorbed(const std::string& component) const;
    // Seed a reference capacity (kDefaultReferenceCapacity) for every
    // component that a reaction names as an adsorbed species, and erase the
    // ones no reaction names any more.
    void SyncReferenceCapacities();
    // The cached reference capacity of C [mol/kg]; NaN when it has none.
    double ReferenceCapacity(const std::string& component) const;
    // Erase the exact-zero entries of `component` from every reaction.
    // Reactions that use it are left unchanged (callers refuse that case
    // first; RemoveComponentFromDeck does).
    void RemoveComponent(const std::string& component);
    // Seed default orders for every reaction (idempotent). Reactions with a
    // component the fluid lacks are kept, inactive (Reaction::IsActive).
    void Initialise(const Fluid& fluid);
    void EvaluateExpressions(const EvalContext& ctx);

  private:
    ReactionID next_id_ = 0;

    friend class cereal::access;
    // Version 2 adds the reference capacities (absent in version 1: empty).
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("Reactions", reactions_),
         cereal::make_nvp("Next_Reaction_ID", next_id_));
      if (version >= 2) ar(cereal::make_nvp("Reference_Capacities", reference_capacity_));
      else reference_capacity_.clear();
    }
  };

  // One stoichiometry entry as stored in the deck.
  struct StoichiometryEntry {
    std::string component;
    double nu = 0.0;
    Phase phase = Phase::Gas;

    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const /*version*/) {
      ar(cereal::make_nvp("Component", component),
         cereal::make_nvp("Nu", nu),
         cereal::make_nvp("Phase", phase));
    }
  };

  template <class Archive>
  void Reaction::serialize(Archive& ar, std::uint32_t const version) {
    std::vector<StoichiometryEntry> stoichiometry;
    if constexpr (!Archive::is_loading::value) {
      for (const auto& [key, v] : nu_) {
        auto [component, phase] = SplitSpeciesKey(key);
        stoichiometry.push_back({component, v, phase});
      }
    }
    ar(cereal::make_nvp("Name", name_),
       cereal::make_nvp("ID", id_),
       cereal::make_nvp("Stoichiometry", stoichiometry),
       cereal::make_nvp("Rate", rate_),
       cereal::make_nvp("Basis", basis_),
       cereal::make_nvp("Heat_Of_Reaction", heat_of_reaction_),
       cereal::make_nvp("Heat_Mode", heat_mode_),
       cereal::make_nvp("Heat_Reference_Temperature", heat_reference_temperature_),
       cereal::make_nvp("Effectiveness", effectiveness_));
    // Version 2 adds the step scope (absent in version 1: every step).
    if (version >= 2) {
      ar(cereal::make_nvp("Step_Scope", step_scope_),
         cereal::make_nvp("Steps", steps_));
    } else if constexpr (Archive::is_loading::value) {
      step_scope_ = StepScope::All;
      steps_.clear();
    }
    if constexpr (Archive::is_loading::value) {
      nu_.clear();
      for (const auto& e : stoichiometry) {
        if (e.phase != Phase::Gas && e.phase != Phase::Adsorbed)
          throw cereal::Exception("reaction '" + name_ + "': unsupported phase for " + e.component);
        nu_[SpeciesKey(e.component, e.phase)] = e.nu;
      }
    }
  }

  // ---- deck checks and warnings ------------------------------------------

  // Errors (appended to err as "Error: ...\n" lines) for the reactions of
  // every solid that a layer uses: a component that is not in the fluid, no
  // reactant or no product, an element imbalance with known formulas, a
  // non-finite or negative pre-exponential factor (a non-positive equilibrium
  // one for a reversible rate), a Thiele effectiveness without a key reactant,
  // a missing rate; and for adsorbed species: one whose component is not in
  // the fluid, one on a Thiele effectiveness, a non-positive or non-finite
  // reference capacity of a species whose coverage a rate uses, an
  // expression naming q_<C> or theta_<C> of a component with no adsorbed
  // entry on the solid. Solids in no layer are not checked (ReactionWarnings
  // reports them). Expressions must already be evaluated. False on an error.
  bool ReactionChecks(const AdsorbentDirectory& dir, const Bed& bed, const Fluid& fluid, std::string& err);

}  // namespace adsim

CEREAL_CLASS_VERSION(adsim::EffectivenessModel, 3);
CEREAL_CLASS_VERSION(adsim::StoichiometryEntry, 1);
CEREAL_CLASS_VERSION(adsim::Reaction, 2);
CEREAL_CLASS_VERSION(adsim::ReactionSource, 2);
