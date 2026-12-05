/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// The parameter registry: the single engine-side description of every value a
// user can read or set on a deck by name.
//
// Two kinds of entry share one ParameterInfo description:
//
//   * Static fields (StaticFields()) sit at a fixed place in every deck:
//     solver settings, cyclic-steady-state settings and the deck's info block.
//     Their accessors take a UserData, so they can be listed without a deck.
//     Front ends can build their flat settings forms from this table.
//
//   * Model parameters depend on the deck's structure (steps, streams, layers,
//     adsorbents, isotherm and rate models, user variables). ParameterRegistry
//     enumerates them for one UserData and binds each to the live object. The
//     optimiser (AvailableParameters in solver/optimisation.h), the Simulation
//     facade, the Python package and the CLI all read this list.
//
// Paths. Every entry has a stable `path` built from object IDs, so renaming a
// step, stream, layer or adsorbent does not change it:
//
//   cycle.total_time                       step[2].time
//   endpoint[5].temperature                endpoint[5].y[Nitrogen]
//   endpoint[3].pressure                   endpoint[5].pump.efficiency
//   bed.diameter      wall.thickness       layer[1].bed_void_fraction
//   adsorbent[1].solid_density             adsorbent[1].isotherm[CarbonDioxide].b1
//   adsorbent[1].kinetics[CarbonDioxide].k variable[feed_flow]
//   settings.reltol   css.min_cycles       info.title
//   energy_balance.isothermal_temperature  layer[1].momentum_model
//   layer[1].cells    layer[1].mass_fraction[2]
//   endpoint[4].velocity_linear_start      endpoint[4].temperature_exponential_time
//   endpoint[6].valve.cv                   step[2].energy[1].power
//   initial.pressure  initial.y[Nitrogen]  fluid.adsorbed_heat_capacity[Nitrogen]
//   bed.particle_htc  bed.top_void.volume  cycle.step_time_mode
//   kpi[Nitrogen].tracked  cost.discount_rate  cost.compressor[1].rated_power
//   sensitivity.trajectories
//
// Together with the builder (objects/deck_builder.h), which creates the
// structure these paths address, the registry covers every value of the
// example decks, so a deck can be written entirely in code (test_registry_coverage.cpp
// checks this leaf by leaf and lists the leaves that are structure instead).
//
// An endpoint is a flow stream or a pressure boundary (the same thing the KPI
// configuration calls an endpoint). Each entry also has an `alias` that uses
// display names instead of IDs (step[Feed].bottom[Stream 1].temperature,
// layer[Layer 1].length, ...). ParameterRegistry::Find accepts either; an alias
// that matches more than one entry (two streams with the same name) is
// rejected as ambiguous. Component names are CoolProp fluid names, which never
// change, so they appear as-is.
//
// Lifetime: a bound Parameter points into the UserData as it was when the
// registry was (re)built. Structural edits (changing a model type, adding or
// removing steps, streams, layers or user variables, loading a deck) destroy
// the referenced objects; call Refresh() after them and look entries up again
// by path.

#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <string>
#include <string_view>
#include <vector>

namespace adsim {

  class UserData;
  class ExpressionParam;
  enum class UnitCategory;

  enum class ParameterKind {
    Real,        // a plain double
    Expression,  // an ExpressionParam: a number or a formula of user variables
    Integer,     // an int / enum value
    Boolean,     // a switch (read and written as 0 / 1)
    String       // free text (deck info)
  };

  const char* ParameterKindName(ParameterKind kind);

  // Description of one parameter (static or bound).
  struct ParameterInfo {
    std::string path;         // stable, ID-based address (see above)
    std::string alias;        // the same address with display names (may equal path)
    std::string category;     // coarse group: cycle, bed, layer, adsorbent, isotherm,
                              // User Parameters, settings, css, info
    std::string subcategory;  // display names of the owning objects, e.g. "Feed, Stream 1"
    std::string name;         // leaf display name, e.g. "inlet temperature"
    std::string unit;         // SI unit symbol; "-" when dimensionless, "" when not numeric
                              // (a few model constants keep their literature unit, e.g. 1/bar)
    // Whether a value given with a unit ("2 min", "25 [degC]") is checked
    // against `unit` and converted. False for user variables of a custom
    // unit category, whose unit the registry does not know.
    bool unit_checked = true;
    // "kg/m3" when the leaf, a mole fraction, also takes and gives a mass
    // concentration (Parameter::GetValueIn, SetText): the inlet and initial
    // compositions of a liquid deck, converted at the liquid EOS reference
    // state, c_m,i = x_i M_i / v0 (Fluid::MassConcentrationPerMoleFraction).
    // The stored value stays the mole fraction. "" otherwise.
    std::string mass_unit;
    // For an Integer that selects a model or mode (an enum): the name of each
    // value, in value order ("none", "molar_profile", ...). SetText accepts a
    // name as well as the number. Empty for a plain integer (a count).
    std::vector<std::string> choices;
    // Former names still accepted by SetText (name -> value), so scripts
    // written before a choice was renamed keep working. Not listed.
    std::vector<std::pair<std::string, int>> choice_aliases;
    ParameterKind kind = ParameterKind::Real;
    // A numeric model value the optimiser and parametric studies may vary.
    // False for solver settings, integers, text, and values written as a
    // formula of user variables (overwriting those with a number would drop
    // the formula).
    bool tunable = false;
    // Suggested search bounds for tunable entries (NaN when there are none).
    double lower = std::numeric_limits<double>::quiet_NaN();
    double upper = std::numeric_limits<double>::quiet_NaN();
    // The symbol (LaTeX, no $) of a model-kind parameter, from the docs'
    // symbol table of its kind (KindParameterSymbol); "" otherwise.
    std::string symbol = {};
  };

  // A fixed-position deck field, accessed through a UserData. `section` and
  // `key` are the web contract's names (document section and JSON key); the
  // registry path is "<section>.<key>". Exactly one accessor group is set,
  // matching `kind` (Expression -> expr; Integer -> get_int/set_int; Boolean
  // -> get_bool/set_bool; String -> get_str/set_str). `web_unit` is the
  // optional unit-combo category the web document attaches to an Expression
  // field (e.g. "temperature"). Static fields are never tunable.
  struct StaticField {
    const char* section;
    const char* key;
    ParameterKind kind;
    const char* unit;
    const char* name;  // display name
    ExpressionParam& (*expr)(UserData&) = nullptr;
    long long (*get_int)(const UserData&) = nullptr;
    void (*set_int)(UserData&, long long) = nullptr;
    std::string (*get_str)(const UserData&) = nullptr;
    void (*set_str)(UserData&, const std::string&) = nullptr;
    bool (*get_bool)(const UserData&) = nullptr;
    void (*set_bool)(UserData&, bool) = nullptr;
    const char* web_unit = nullptr;
    // Integer fields that select an enum value: the value names, comma
    // separated in value order (ParameterInfo::choices); nullptr otherwise.
    const char* choices = nullptr;
  };

  // Every static field, grouped by section in a fixed order (info, settings,
  // css, energy_balance). The order within a section is the web contract's
  // field order.
  const std::vector<StaticField>& StaticFields();
  // The static fields of one section, in order.
  std::vector<const StaticField*> StaticFieldsInSection(std::string_view section);

  // A parameter bound to a live UserData.
  class Parameter {
  public:
    const ParameterInfo& Info() const { return info_; }
    const std::string& Path() const { return info_.path; }

    // Numeric value (Real, Expression, Integer, Boolean as 0/1). Throws
    // std::logic_error for a String parameter.
    double GetValue() const;
    // Sets a numeric value. For an Expression parameter the expression text
    // becomes the number too, so a later re-evaluation keeps it. Integers are
    // rounded to the nearest whole number; a Boolean is true for any nonzero
    // value. Throws for a String parameter.
    void SetValue(double value);

    // The text form: the expression for an Expression parameter, the string
    // for a String parameter, the formatted number otherwise.
    std::string GetText() const;
    // Sets from text: an Expression parameter takes the expression (a number,
    // a formula of user variables, or a value with an inline [unit]); call
    // UserData::EvaluateAllExpressions afterwards to refresh its value. A
    // String parameter takes the text. A Boolean takes true/false/1/0. Real
    // and Integer parameters parse a number (std::invalid_argument when it is
    // not one).
    //
    // Units: Real and Expression parameters also take a quantity, a number
    // with a unit written "2 min" or "2 [min]" (an Expression parameter also
    // takes a formula with a trailing "[unit]"). The unit's dimension must
    // match the parameter's (std::invalid_argument naming both otherwise:
    // "2 bar" is not a time). An Expression parameter keeps the quantity as
    // its text ("2 [min]"), so a saved deck shows what was typed; a Real
    // parameter, or one whose unit is not coherent SI, stores the converted
    // number.
    void SetText(const std::string& text);

    // The value in `unit`: a unit of the parameter's dimension, or for a
    // leaf with a mass_unit a mass concentration ("mg/L", "ng/L", "kg/m3").
    // Throws std::invalid_argument for a unit of another dimension.
    double GetValueIn(const std::string& unit) const;
    // [kg/m3] per unit of the value of a leaf with a mass_unit (M_i / v0),
    // 0 for every other leaf or when it is not defined.
    double MassConcentrationFactor() const { return mass_factor_ ? mass_factor_() : 0.0; }

    // Raw access for the optimiser adapter: the backing double (Real and
    // Expression parameters; nullptr otherwise) and the ExpressionParam
    // (Expression parameters only).
    double* ValuePointer() const { return value_; }
    ExpressionParam* ExpressionPointer() const { return expr_; }

  private:
    friend class ParameterRegistry;
    friend struct ParameterBuilder;
    ParameterInfo info_;
    double* value_ = nullptr;
    ExpressionParam* expr_ = nullptr;
    int* int_value_ = nullptr;
    std::function<long long()> get_int_;
    std::function<void(long long)> set_int_;
    std::function<std::string()> get_str_;
    std::function<void(const std::string&)> set_str_;
    std::function<bool()> get_bool_;
    std::function<void(bool)> set_bool_;
    std::function<double()> mass_factor_;
  };

  class ParameterRegistry {
  public:
    explicit ParameterRegistry(UserData& data);

    // Re-enumerates against the current state of the deck.
    void Refresh();

    // Every parameter: static fields first (in StaticFields() order), then the
    // model parameters (cycle, bed, layers, adsorbents, user variables).
    const std::vector<Parameter>& All() const { return parameters_; }
    std::vector<Parameter>& All() { return parameters_; }
    size_t Size() const { return parameters_.size(); }

    // Looks a parameter up by path or alias; nullptr if absent. Throws
    // std::invalid_argument when `path` is an alias shared by several entries.
    // The former arrhenius leaf kinetics[C].pre_exp_factor (slow_pre_exp_factor)
    // resolves to the lumped coefficient kinetics[C].k (slow_k).
    Parameter* Find(std::string_view path);
    const Parameter* Find(std::string_view path) const;
    // As Find, but throws std::out_of_range naming the path when it is absent.
    Parameter& Get(std::string_view path);

    // The tunable model parameters, in enumeration order.
    std::vector<Parameter*> Tunable();

    UserData& Data() { return data_; }

  private:
    Parameter* FindExact(std::string_view path);  // path or alias, no renamed leaves
    UserData& data_;
    std::vector<Parameter> parameters_;
  };

  // SI symbol used for a user variable's unit category.
  const char* UnitCategorySymbol(UnitCategory category);

}  // namespace adsim
