# Global Variables, Expressions and Units

<!-- doc-setup
import skarstrom
sim = skarstrom.examples.Perez2019_A.load()
sim.add_variable("t_feed", 40, category="time")
sim.add_variable("P_high", 3e5, category="pressure")
sim.add_variable("y_feed", 0.15)
-->

This page describes the expressions of a deck: what an expression can contain, how the engine converts units, and when the engine evaluates expressions. It also describes the global (user) variables that expressions can use. Read [Python and the Command Line](python.md#parameter-paths) first for the parameter paths.

Almost each number in a deck is an **expression**, not only a value. Examples are step times, pressures, flows, temperatures, inlet and initial mole fractions, isotherm and kinetic parameters, layer and wall properties and solver tolerances. An expression is one of these:

- A plain number, for example `350000`.
- A number with a unit, for example `3.5 [bar]`.
- A formula that uses your named **global variables**, for example `P_high / 2`.

---

## Global variables in a deck

A deck holds a list of global variables. Each variable has these fields:

| Field | Meaning |
|---|---|
| **Name** | The identifier that expressions use, for example `P_high`. Names are case-sensitive. A name is letters, digits and `_`, and it must not start with a digit. Do not use a built-in name (refer to [What an expression can contain](#what-an-expression-can-contain)). |
| **Type** | The physical quantity: Pressure, Temperature, Time, Velocity, Molar Flow Rate, …, or Dimensionless or Custom. The type sets the SI base unit of the stored value. Python calls it `category`. |
| **Expression** | A number or a formula. It can end in a unit, for example `3.5 [bar]` or `2*P_low`. |
| **Value** | The evaluated value in SI base units. If the engine cannot evaluate the expression, the deck is not runnable. |
| **Description** | Free text for your notes. |

The deck file keeps the variables. In Python, a variable is the parameter `variable[<name>]`. You can set any other numeric parameter to a formula that uses a variable:

```python
sim["variable[t_feed]"] = "40 [s]"
sim["step[Feed].time"] = "t_feed"          # both steps now follow t_feed
sim["step[Blowdown].time"] = "t_feed"
sim["endpoint[2].pressure"] = "P_high / 2"
sim["line[Feed].y[CarbonDioxide]"] = "y_feed"        # the composition of a source
sim["line[Feed].y[Nitrogen]"] = "1 - y_feed"
```

Use the name of a variable in any numeric field. For example, use `P_high` as the final value of a pressure profile. Use `t_feed` in two step times to keep the two times equal.

To add a variable, use `sim.add_variable(name, value, category=..., formula=..., description=...)` (C++ `build::AddVariable` in `adsim/objects/deck_builder.h`).

## What an expression can contain

The engine evaluates expressions with [muparser](https://beltoforion.de/en/muparser/) (`ExpressionParam::Evaluate` in `core/src/math/expression_param.cpp`). An expression can contain these items:

| Item | Values |
|---|---|
| Numbers | Decimal or scientific notation, for example `1.5e-3`. |
| Operators | `+ - * / ^`, parentheses, the comparisons `< > <= >= == !=`, the logical operators (and `&&`, or: two vertical bars), and the ternary `cond ? a : b`. |
| Functions | `sin cos tan cot asin acos atan atan2 sinh cosh tanh coth asinh acosh atanh exp log ln log2 log10 sqrt abs sign rint min max sum avg rnd`. `log` and `ln` are both the natural logarithm. There is no `pow` function: use `^`. `rnd()` gives a different random number at each evaluation. Do not use it in a deck. |
| Constants | **`R`** = 8.31446261815324 J mol⁻¹ K⁻¹ and **`PI`** = 3.14159265358979. muparser also defines `_pi` and `_e`. |
| State variables | **`T`**, **`P`**, **`c`**, **`y`** and **`v`**. Refer to [State variables](#state-variables-t-p-c-y-v) for when they have a meaning. |
| Per-component state | `p_<C>`, `c_<C>`, `y_<C>`, `q_<C>`, `theta_<C>`, `theta_free` and `a`. Only the rate expressions of [reactions](reactions.md) and [degradation mechanisms](degradation.md) bind them. Refer to [State variables](#state-variables-t-p-c-y-v). |
| Global variables | The names of your global variables. |

**Built-in names.** These names are reserved: `T`, `P`, `c`, `y`, `v`, `R`, `PI`, `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2`, `sinh`, `cosh`, `tanh`, `exp`, `log`, `log2`, `log10`, `sqrt`, `abs`, `min`, `max`, `pow` and `sign` (`UserVariableRegistry::IsReservedName` in `core/src/math/user_variables.cpp`).

- `sim.add_variable` (`build::AddVariable`) refuses a reserved name. The optimiser refuses a reserved name for a [call-level variable](parameterisation.md#derived-decision-variables).
- The engine does not examine the names of a deck that you write by hand or that a front end writes. A variable called `T` in such a deck replaces the state variable in each expression.
- The list does not contain all muparser functions (for example `ln`, `cot` and `rnd`). Do not use any function name as a variable name.
- In a reaction or degradation rate expression, a global variable called `p_<C>`, `c_<C>`, `y_<C>`, `q_<C>` or `theta_<C>` replaces the per-component state of the same name.

## Units

### Inline units

To give a value in a unit, end the expression with the unit in square brackets:

```text
3.5 [bar]          ->  350000 Pa
25 [degC]          ->  298.15 K
100 [ccm]          ->  1.6667e-6 m³/s
15 [%]             ->  0.15
(2 + 3) [bar]      ->  500000 Pa
```

The rules (`ParseUnitSuffix` and `ParseUnitExpression` in `core/src/math/unit_parser.cpp`):

- The bracket must be the **last item** in the expression. `2 [bar] + 1` is an error.
- The unit applies to the **full** result. The engine evaluates the formula first. Then it converts the result from the unit to SI: base = value × factor + offset. Only °C and °F have an offset.
- The unit must be a known symbol. An unknown symbol is an error.
- The [parameter registry](python.md#parameter-paths) compares the dimension of the unit with the dimension of the field. A unit of a different dimension is an error, for example `300 [K]` for a pressure. For a global variable, refer to [Type checking](#type-checking).

**Which symbols the engine knows.** The engine reads each symbol, its SI prefixes and the unit arithmetic with the [LLNL units library](https://github.com/LLNL/units). It parses strictly, so a misspelt symbol is an error and not a different unit. The engine writes compound units with `/`, `*`, `·`, parentheses and `^` exponents (`m^3`, `m³`). These symbols have a process-engineering meaning that is different from the LLNL meaning:

| Symbol | Meaning in Skarstrom |
|---|---|
| `C`, `F` | Degrees Celsius and degrees Fahrenheit (not coulomb and farad) |
| `A` | Ångström (not ampere) |
| `ccm` | cm³/min |
| `SCCM`, `sccm`, `SCFM` | Standard cm³/min and standard ft³/min, as molar flows |
| `Nm^3`, `Nm3` | Normal cubic metre, as an amount of gas |
| `ppm` | 10⁻⁶ |

Normal and standard volumes use 0 °C and 1 atm (22.414 L/mol).

The engine accepts these symbols, and many more:

- Pressure: `Pa kPa MPa bar atm psi Torr`.
- Temperature: `K degC °C C degF °F F`.
- Length: `m cm mm um µm nm A in ft`.
- Time: `s ms us µs min h hr d`.
- Mass: `kg g mg t tonne lb`.
- Energy: `J kJ MJ cal kcal Btu`. Per mole: `J/mol kJ/mol …`.
- Power: `W kW MW GW mW`.
- Amount: `mol mmol kmol`.
- Volume: `m^3 m³ L l mL ml ft^3`.
- Volumetric flow: `m^3/s m^3/h L/s L/min ccm mL/min ft^3/min`.
- Mass flow: `kg/s g/s kg/h t/h …`.
- Molar flow: `mol/s mol/min mol/h mmol/s kmol/h Nm^3/h Nm^3/s SCCM SCFM …`.
- Velocity: `m/s cm/s mm/s m/min km/h ft/s mph`.
- Inverse time: `1/s 1/min 1/h`. Inverse pressure: `1/Pa 1/kPa 1/bar 1/atm …`.
- Density: `kg/m^3 g/L g/cm^3 …`. Concentration: `mol/m^3 mol/L mmol/L …`. Loading: `mol/kg mmol/g mol/g …`.
- Heat capacity: `J/(kg·K) kJ/(kg·K) cal/(g·K)`. Conductivity: `W/(m·K) mW/(m·K)`.
- Molar mass: `kg/mol g/mol kg/kmol`. Specific energy: `J/kg kJ/kg MJ/kg kWh/kg kWh/tonne`.
- Diffusivity: `m^2/s cm^2/s mm^2/s`. Area: `m^2 cm^2 mm^2`. Pressure gradient: `Pa/m kPa/m bar/m …`.
- Fractions: `- mol/mol % ppm`.

> **Variables are already in SI.** The engine keeps the value of a variable in its SI base unit. Thus, a unit after a formula that uses variables scales the variables again. Example: with `a = 5 [bar]` (500 000 Pa), `a/2 [kPa]` gives 250 000 × 1000 = 2.5 × 10⁸ Pa. Write `a/2`.

### Plain numbers are SI

A plain number without a unit is in the SI base unit of the field. A front end with a unit selector keeps a value that you type in a different unit as `number [unit]`. The engine converts that text when it evaluates it. The engine keeps a formula exactly as you write it. Thus, give a formula an inline unit, or write it in SI.

### Type checking

A variable can have a specific **Type**, for example *Pressure*. If its expression ends in a unit of a different quantity, for example `300 [K]`, the deck is not runnable. The message is *Variable '<name>': inline unit is Temperature but variable category is Pressure*. A variable of type *Dimensionless* (the default) or *Custom* accepts all units, and its type does not change.

## When expressions are evaluated

The engine evaluates each expression of the deck when it loads the deck and before each run (`UserData::EvaluateAllExpressions` in `core/src/objects/user_data.cpp`). The Python package also evaluates a parameter immediately when you set it. Thus, `sim.get(path)` gives the new value immediately.

### Global variables first, in list order

The engine evaluates the global variables first. It evaluates them **in list order, from the top of the list** (`ResolveVariableExpressions` in `core/src/objects/user_data.cpp`):

- A variable can use each variable above it in the list.
- A variable can use a variable below it in the list. But it then gets the value of that variable from the previous evaluation, so it is one edit late. Example: `A = 2*B` is above a new variable `B = 3 [bar]`. The first evaluation gives `A` = 0. `A` becomes 600 000 Pa only after the next edit.
- The engine does not find circular references (`A = B + 1`, `B = A + 1`). Their values change at each evaluation.
- A reference to a name that is not defined is an error. The deck is then not runnable.

Thus, **keep the list in dependency order**. Put the base quantities first and the derived quantities after them.

### Then each other field

After the variables, the engine evaluates all other expressions. It does this one time, before the run starts. Their values stay the same for the full run, with the exceptions in [State variables](#state-variables-t-p-c-y-v).

### State variables (T, P, c, y, v)

The names `T`, `P`, `c`, `y` and `v` are the local state:

| Symbol | Meaning | Unit |
|---|---|---|
| `T` | Temperature | K |
| `P` | Pressure | Pa |
| `c` | Total concentration | mol/m³ |
| `y` | Mole fraction of a component | – |
| `v` | Velocity | m/s |

The engine evaluates these names with the local state in only the fields of this table:

| Field | When the engine evaluates it again | Values it supplies |
|---|---|---|
| **Lumped** mass-transfer coefficient `k` and its `activation_energy` (Adsorbent → rate model, the `constant` and `arrhenius` [presets](kinetic-models.md#presets)) | In each cell, at each residual evaluation. An expression without state names is evaluated one time for the layer. | `T` = the gas temperature of the cell, `P` = the cell pressure, `y` = the mole fraction of the component of the coefficient. `c` = 0 and `v` = 0. |
| [Reaction](reactions.md) rate of the kind `expression` | In each cell, at each residual evaluation | `T`, `P`, `c` = P/(RT), and `p_<C>`, `c_<C>`, `y_<C>`, `q_<C>`, `theta_<C>` and `theta_free` |
| [Degradation](degradation.md) rate of the kind `expression` | At each evaluation of the degradation rate | `T`, `P`, `c`, `p_<C>`, `c_<C>`, `y_<C>`, `q_<C>` and `a` (the activity of the target) |

Thus, `0.05*(P/1e5)^0.5` is a valid lumped LDF coefficient that changes with pressure. But in the lumped coefficient, `c` and `v` are zero. The engine evaluates the other [resistance](kinetic-models.md#resistances) parameters one time. The lumped term is `MassTransferCoefficientSeriesResistance::UpdateLumped` in `core/src/equations/mass_transfer_model.cpp`. The reaction and degradation rates are `ExpressionRate` in `core/src/equations/reaction_kinds.cpp` and `core/src/objects/degradation.cpp`.

**All other fields**, and all global variables, get the state variables one time, with placeholder values: `T` = 298.15 K, `P` = 10⁵ Pa, `c` = 40 mol/m³, `y` = 0 and `v` = 0 (`EvalContext` in `adsim/math/expression_param.h`). The run then uses the result as a constant. Example: a variable `A = T*2` is 596.3 for all bed temperatures. For a real dependence on the state, use the applicable models: isotherms that change with temperature, the activation energy of the lumped coefficient, transport correlations and inlet temperature profiles.

## Global variables in studies

The parameter registry (`sim.parameters()`, `skarstrom params`) and the engine optimiser show each global variable as a parameter, `variable[<name>]`.

- When you set a parameter to a number, the number replaces the expression.
- When you change a variable, each field that refers to it changes too.
- When you set a field that refers to a variable to a number, the field no longer follows the variable.
- A field that is a formula is not *tunable*: `tunable_only=True` does not show it. A number would replace the formula.

To change several inputs together in a [parametric study, an optimisation or a fit](parameterisation.md), make all of them refer to one variable. Then change the variable.
