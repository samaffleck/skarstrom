/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Display manifests: the lists the engine defines and front ends show, each
// emitted as JSON so a front end reads them instead of keeping a copy.
//
//   KpiManifest()        the KPIs the engine reports (KPIRecord fields, in the
//                        order of sensitivity::KPINames()): key, label, unit,
//                        description, family, the direction that is
//                        better (higher, lower, none), and the reaction KPIs
//   UnitManifest()       the unit categories with their SI unit and suggested
//                        display units, each resolved by the unit parser
//                        (factor, offset) and with its display form, the
//                        parser's own symbol overrides and syntax;
//                        CheckUnit() checks any unit text
//   WarningManifest()    the advisory warnings: run-start deck warnings and
//                        end-of-run operating limits, their switch in the
//                        deck's settings, default and message template
//   ExampleDeckManifest  the example decks: file, title, family (display label)
//                        and family_key (AuthorYear), application (the label
//                        front ends group by), hidden flag, variant_of (the name
//                        of the deck it repeats with other operating
//                        conditions, "" for none: front ends list only decks
//                        without it) and summary (declared in
//                        examples/example_decks.json)
//   ComponentManifest()  the components a deck can use: formula, molar mass,
//                        CAS number, property source and whether the gas heat
//                        capacity follows the temperature
//   ModelKindManifest()  every model kind by family (objects/model_kinds.h):
//                        tag, label, legacy, parameters, and for the layer
//                        closures the layer kinds they apply to; the generic
//                        rate-coefficient kind also its resistances (tag,
//                        label, parent, scaled_by_capacity, parameters, LaTeX
//                        fragments per shape, source), capacity modes and
//                        presets
//   SeriesManifest()     the bed series variables (Simulation::Series and
//                        Profile, the solver log): key, log name pattern,
//                        unit, bulk or per component, and which are also
//                        logged per adsorbent in a bed with a mixed layer;
//                        the per-reaction series (Series / Profile with a
//                        reaction) in their own reaction_variables list
//   OptimisationProblemManifest()  the fields of an optimisation problem
//                        (ParseOptimisationProblem, optimisation_driver.h):
//                        variables, objectives, constraints, operating
//                        limits and options, with types, defaults and units,
//                        the metrics a term can name and the methods
//
// The results variables (series and profiles) are listed by
// BulkVariableNames() and its siblings in simulation.h (SeriesManifest
// describes the same list); the model kinds by
// the builder (deck_builder.h); the editable values by the parameter registry
// and the deck view (deck_view.h).

#include <string>
#include <vector>

namespace adsim {

  class Fluid;

  struct ManifestOptions {
    bool pretty = false;  // indented JSON
  };

  // ---- KPIs ------------------------------------------------------------------

  struct KpiDefinition {
    std::string key;          // KPIRecord field name
    std::string label;        // display label, e.g. "Purity"
    std::string short_label;  // table column head, e.g. "purity"
    std::string unit;         // SI unit symbol (parses with the unit parser)
    std::string family;       // purity, recovery, productivity, energy, thermal
    std::string description;
    bool display = true;      // shown in summary tables (false for a duplicate kept for compatibility)
    bool per_step = false;    // one value per step (a list), not one per cycle
    bool diagnostic = false;  // not a reported KPI: a cross-check (quadrature value, mole balance error)
    // A reaction KPI (KPIConfig::reaction): on the records with
    // KPIRecord::reaction_kpis only, absent from the others' as_dict and from
    // a kpis.csv without reactions.
    bool reaction = false;
    // A lifetime KPI (solver/lifetime.h): a key of LifetimeResult::kpis,
    // defined only after a lifetime run; not a KPIRecord field and not in a
    // per-cycle table.
    bool lifetime = false;
    // Which way is better: "higher" (purity, recovery, productivity, yield),
    // "lower" (energy per product, adsorbent use) or "none" (no preferred
    // direction: positions, times, balance terms). A diagnostic twin has the
    // direction of the KPI it cross-checks. Study plots and Pareto fronts
    // read it.
    std::string better = "none";
  };

  // Every KPI, the per-cycle scalars first, in sensitivity::KPINames() order,
  // then the per-step lists, then the reaction KPIs (reaction = true), then
  // the lifetime KPIs (lifetime = true), then the diagnostics (diagnostic = true; the quadrature values and mole
  // balance errors of KPIRecord).
  const std::vector<KpiDefinition>& KpiDefinitions();
  std::string KpiManifest(const ManifestOptions& options = {});

  // ---- units -----------------------------------------------------------------

  struct UnitCheck {
    bool ok = false;
    std::string category;   // UnitCategory as a snake_case name ("pressure", ... "custom")
    std::string dimension;  // DimensionName, e.g. "pressure"
    double factor = 1.0;    // SI = value * factor + offset
    double offset = 0.0;
    std::string message;    // why it failed; empty when ok
  };

  // Parses `text` with the engine's unit parser (ParseUnitExpression). With
  // `expected_category` (a snake_case UnitCategory name such as "pressure"),
  // a unit of another category fails too. "" and "-" are dimensionless.
  UnitCheck CheckUnit(const std::string& text, const std::string& expected_category = "");
  // The unit categories, then the parameter and KPI unit categories that are
  // not user-variable categories (variable_category false: inverse_pressure,
  // henry_coefficient, molar_volume, ldf2_rate_constant,
  // molar_heat_capacity, power, productivity_mass, productivity_volume).
  // CheckUnit places a unit of their dimension in them.
  std::string UnitManifest(const ManifestOptions& options = {});
  // A unit's display form: exponents as superscripts (m3 -> m³, s^-1 ->
  // s⁻¹), a product as a middle dot (W/(m2-K) -> W/(m²·K), Pa.s -> Pa·s),
  // degC / degF -> °C / °F and the micro prefix u -> µ (um -> µm). UTF-8.
  // For display only: the parser reads both forms, but a manifest's
  // `symbol` is the canonical text.
  std::string UnitDisplay(const std::string& text);
  // The category keys of UnitManifest(), in its order, then "" (no unit):
  // the values a deck view Value's unit_category takes.
  std::vector<std::string> UnitCategoryKeys();

  // ---- warnings --------------------------------------------------------------

  struct WarningDefinition {
    std::string key;       // stable key: the WarningSettings field, or the deck-warning family
    std::string label;
    std::string phase;     // "start" (deck checks before the run) or "end" (operating limits of the last cycle)
    std::string setting;   // registry path of its switch (settings.warn_<key>), "" when always on
    bool default_on = true;
    std::string message;   // message template; {name} placeholders
    // Run-health checks (run_health.h; phase "end", checked after every cycle
    // and reported at the end of the run): the structured warning's code, e.g.
    // "MOLE_FRACTION_SUM". Empty for the other warnings.
    std::string code = {};
  };

  const std::vector<WarningDefinition>& WarningDefinitions();
  std::string WarningManifest(const ManifestOptions& options = {});

  // ---- example decks ---------------------------------------------------------

  // Reads the example-deck manifest (examples/example_decks.json: file,
  // family label, family_key, application, hidden, summary) and adds each deck's title and description from
  // the deck in `decks_dir`. Throws std::runtime_error when the manifest is
  // malformed, a listed deck is missing, a deck in `decks_dir` is not listed,
  // or a `variant_of` does not name a listed main deck of the same application.
  std::string ExampleDeckManifest(const std::string& manifest_path, const std::string& decks_dir,
                                  const ManifestOptions& options = {});

  // ---- components ------------------------------------------------------------

  struct ComponentInfo {
    std::string name;                  // CoolProp fluid name, as decks write it
    std::string formula;               // e.g. "CO2" ("" for an unknown name)
    std::string cas;                   // CAS registry number ("" when none)
    std::vector<std::string> aliases;  // CoolProp's other names for the fluid
    double molar_mass = 0.0;           // [kg/mol]
    // An ideal-gas Cp(T) polynomial exists, so in the ideal-gas mode the gas
    // heat capacity follows the temperature (true for every component of
    // Components::componentNames).
    bool ideal_gas_heat_capacity = false;
    // Provenance of that polynomial (NasaPolynomial::species / source); both
    // empty when there is none.
    std::string cp_species;
    std::string cp_source;
    // A user component of the deck (Fluid::user_components_): the formula
    // and molar mass are the user's.
    bool user_defined = false;
  };

  // Formula, CAS, aliases and molar mass come from the generated table
  // component_properties.h (CoolProp fluid files); empty / 0 for a name the
  // table does not have.
  ComponentInfo DescribeComponent(const std::string& name);
  // As above, and for a user component of `fluid` its formula and molar mass.
  ComponentInfo DescribeComponent(const std::string& name, const Fluid& fluid);
  // Every component a deck can add (Components::componentNames): an object
  // with `cp_reference` (the source table of the polynomials) and `components`.
  std::string ComponentManifest(const ManifestOptions& options = {});

  // ---- series ----------------------------------------------------------------

  // The bed series variables, BulkVariableNames() then ComponentVariableNames()
  // in that order: an object with `variables`, each
  //   key            the name Series / Profile take ("adsorbed_concentration")
  //   label          the log's display name ("Adsorbed Concentration")
  //   name           the log name pattern: "Pressure", "{component} Adsorbed
  //                  Concentration"
  //   unit           SI unit symbol
  //   kind           "bulk" or "component"
  //   porous_only    meaningful in packed cells only
  //   per_adsorbent  also logged per adsorbent (the `adsorbent` argument)
  //   adsorbent_name the per-adsorbent log name pattern, "{component} Adsorbed
  //                  Concentration ({adsorbent})" ({adsorbent} is a label of
  //                  Simulation::SeriesAdsorbents()), "" when not per adsorbent
  // and `per_adsorbent_logged_when`, the rule for when a run logs them;
  // `reaction_variables`, the series logged per reaction and solid (key,
  // label, name pattern "{reaction} Rate ({adsorbent})", unit, kind
  // "reaction", porous_only, description; read with
  // EquationLog::GetReactionRate, not yet with Series / Profile), and
  // `reactions_logged_when`; `degradation_variables`, the series per degraded
  // solid and target (key degradation_rate, name pattern "{target}
  // Degradation Rate ({adsorbent})", unit 1/s, kind "degradation", argument
  // "target"; Simulation::Series / Profile with the target as the
  // component), and `degradation_logged_when`. reaction_heat and reaction_source (in
  // `variables`) and the reaction_variables are logged only for a deck with
  // reactions.
  std::string SeriesManifest(const ManifestOptions& options = {});

  // ---- optimisation problems -----------------------------------------------------

  // The input of the engine's optimisation driver (ParseOptimisationProblem,
  // OptimisationRun; optimisation_driver.h) as a description, not a schema
  // language: {sections: {variables | objectives | constraints | limits |
  // options: {list (true: a list of objects), required, description,
  // fields: [{key, type ("string", "number", "integer", "boolean",
  // "object", "list"), required, default (null when none), choices (for a
  // fixed set of texts), unit, description}]}}, metrics: [{key, label, unit,
  // kind ("cycle", "lifetime" or "step"), co2_only}] (a lifetime key may
  // also be written "life:<key>"), limits: [{key, sense (">=" or "<="),
  // unit, relative (the violation is a fraction of the target), description}],
  // methods: [{key, description}], row_fields: [the keys of a progress row
  // (OptimisationEvaluationJson)]}. The defaults are SimulationOptimizerSettings'.
  std::string OptimisationProblemManifest(const ManifestOptions& options = {});

  // ---- model kinds ---------------------------------------------------------------

  // {family: [{tag, label, legacy, parameters: [{name, unit, default, lower,
  // upper, tunable, label}], layer_kinds?, resistances?, capacity_modes?,
  // presets?}]} for every family of AllModelFamilies(), kinds in stored order.
  // The per-layer closure families (dispersion, heat_dispersion,
  // internal_heat_transfer, external_heat_transfer; LayerClosureFamily)
  // carry layer_kinds on every kind: the layer kinds ("packed", "monolith",
  // "laminate") the deck checks accept it on. The generic
  // rate-coefficient kind (series_resistance) carries:
  //   resistances: [{tag, label, parent (null or a tag), scaled_by_capacity,
  //                  needs_child (on only with one of its children on),
  //                  parameters (names), fragments: {sphere|slab|cylinder:
  //                  {term, where, where_isothermal}}, source}] in series order
  //   capacity_modes: [{tag, label, latex}] in CapacityFactorMode order
  //   presets: [{tag, on (tags), capacity_mode (tag), values: {name: number}}]
  // The front ends build the resistance checkboxes, their parameters and the
  // preset shortcuts from it.
  //
  // The entry `isotherm` lists the isotherm kinds in the same form, each also
  // with competitive, water_coupled, fittable, iast (bool) and paired (the
  // kind's competitive / pure pair tag, or null). `particle_shape` and
  // `film_correlation` list those layer choices.
  std::string ModelKindManifest(const ManifestOptions& options = {});

  // ---- parameter symbols -----------------------------------------------------

  // The symbol (LaTeX, without $ delimiters) of a model-kind parameter, as
  // the docs' symbol table for that kind gives it ("q_{sat}", "\Delta H_0");
  // "" when the docs give none. `family` is a ModelFamilyName or "isotherm".
  // Generated from the docs by scripts/docs/gen_parameter_symbols.py.
  std::string ParameterSymbol(const std::string& family, const std::string& kind, const std::string& parameter);
  // The same for a descriptor of KindDescriptors() or IsothermKindDescriptors().
  struct KindDescriptor;
  std::string KindParameterSymbol(const KindDescriptor& kind, const std::string& parameter);
  // Every symbol with the doc file it comes from (for the tests).
  struct ParameterSymbolSource {
    std::string family, kind, parameter, symbol, doc;
  };
  std::vector<ParameterSymbolSource> ParameterSymbolSources();

  // ---- choice labels ---------------------------------------------------------

  // The display label of one choice of an enumerated registry value: `path`
  // is the registry path (indices may be any: "layer[3].momentum_model"),
  // `choice` the choice name. Model-kind choices take their descriptor's
  // label (momentum, capacity-factor mode), the layer choices theirs
  // (particle shape, film correlation), a few others a fixed label ("lte" ->
  // "Local thermal equilibrium (LTE)"); any other is the name with
  // underscores as spaces and a capital first letter. Never empty for a
  // non-empty choice.
  std::string ChoiceLabel(const std::string& path, const std::string& choice);
  // The labels of the film correlations, in FilmCorrelationKinds() order.
  const std::vector<std::string>& FilmCorrelationLabels();

}  // namespace adsim
