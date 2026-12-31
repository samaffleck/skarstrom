/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// AdSim includes
#include "adsim/objects/reactor.h"
#include "adsim/objects/domain.h"
#include "adsim/equations/equation.h"
#include "adsim/objects/model_options.h"
#include "adsim/solver/run_context.h"
#include "adsim/solver/ida_settings.h"
#include "adsim/solver/cycle.h"
#include "adsim/solver/experimental_data.h"
#include "adsim/solver/kpi_config.h"
#include "adsim/solver/cost_estimator.h"
#include "adsim/solver/emissions.h"
#include "adsim/solver/sensitivity_study.h"
#include "adsim/math/user_variables.h"
#include "adsim/objects/component_migration.h"

// Cereal includes
#include <cereal/types/string.hpp>
#include <cereal/types/vector.hpp>
#include <cereal/types/unordered_map.hpp>
#include <cereal/types/memory.hpp>
#include <cereal/types/polymorphic.hpp>
#include <cereal/types/base_class.hpp>
#include <cereal/archives/json.hpp>
#include <cereal/access.hpp>
#include <cereal/cereal.hpp>

// STL includes
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>


namespace adsim {

  class SimulationInfo {
  public:
    std::string title{};
    std::string description{};
    std::string author{};

  private: 
    friend class ::cereal::access;
    // A version 1 archive has a save counter ("Version") here. The engine
    // has no save counter any more: a load reads it and drops it. The v1
    // test writer (core/test/fixtures) writes kV1SaveCount, the count the
    // bundled version 1 decks hold, so their bytes stay as they are.
    static constexpr std::size_t kV1SaveCount = 3;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template<class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      std::size_t save_count = kV1SaveCount;
      ar(
        cereal::make_nvp("Title", title),
        cereal::make_nvp("Description", description),
        cereal::make_nvp("Author", author),
        cereal::make_nvp("Version", save_count)
      );
    }
  };

  // Settings of a lifetime run (solver/lifetime.h): how the sorbent's
  // activity is advanced over the plant life and when the degrading
  // adsorbents are replaced. The horizon, the operating time per year and the
  // replacement interval come from the cost estimate (cost.plant_life_years,
  // cost.operating_days_per_year, cost.adsorbent_replacement_years). The
  // deck's "Lifetime" block is written only when a value differs from the
  // default and read only when present (no class-version bump of UserData).
  enum class LifetimeReplacementRule : int {
    Interval = 0,   // every cost.adsorbent_replacement_years of operation
    Threshold = 1,  // when the bed-mean activity of any target falls below capacity_threshold
    None = 2        // never
  };
  enum class LifetimeIntegrator : int {
    Explicit = 0,  // the loss of the epoch's start (one CSS solve per epoch)
    Heun = 1       // the mean of the start and the predicted end (two)
  };

  class LifetimeSettings {
  public:
    LifetimeReplacementRule replacement_rule = LifetimeReplacementRule::Interval;
    // Threshold rule: replace when the solid-mass-weighted bed-mean activity
    // of any degradation target falls below this value [-].
    double capacity_threshold = 0.7;
    // The largest change of any cell's activity over one epoch [-].
    double max_activity_change = 0.02;
    // The longest epoch [years of operation].
    double max_epoch_years = 0.5;
    LifetimeIntegrator integrator = LifetimeIntegrator::Heun;

    bool IsDefault() const {
      const LifetimeSettings d{};
      return replacement_rule == d.replacement_rule && capacity_threshold == d.capacity_threshold &&
             max_activity_change == d.max_activity_change && max_epoch_years == d.max_epoch_years &&
             integrator == d.integrator;
    }

  private:
    friend class ::cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const /*version*/) {
      ar(cereal::make_nvp("Replacement_Rule", replacement_rule),
         cereal::make_nvp("Capacity_Threshold", capacity_threshold),
         cereal::make_nvp("Max_Activity_Change", max_activity_change),
         cereal::make_nvp("Max_Epoch_Years", max_epoch_years),
         cereal::make_nvp("Integrator", integrator));
    }
  };

  // Stores all of our simulation data.
  // This is the top level data structure which contains everything to be serialised
  class UserData {
  public:
    bool PerformChecks(std::string& err_msg);
    // Each Cubic-Langmuir isotherm's denominator stays positive for 0 <= C <=
    // C_sat(T) over the deck's temperatures (initial, wall, inlet streams).
    bool CubicLangmuirChecks(std::string& err_msg) const;
    // A liquid fluid (fluid.phase = liquid): every isotherm kind reads a
    // concentration (IsothermKindAllowedForLiquid), constant heats of
    // adsorption, the mixing rule none, no Knudsen or isotherm capacity
    // factor in the mass transfer, no reactions, and no valve, pump or
    // compressor on a stream.
    bool LiquidChecks(std::string& err_msg) const;
    // Prepares the deck for a run (fluid, bed, per-run compiled parameters)
    // and builds the run's equations into `equations`: their layout from the
    // deck and their values at the initial conditions. The deck does not keep
    // the equations: the integrator owns them (CoupledSolver), and a caller
    // that only needs the layout builds a local Equations.
    void Initialise(Equations& equations);

    // Single entry-point for refreshing every cached ExpressionParam value.
    // Resolves variable_registry dependencies (fixed-point iteration), then
    // cascades through the BC tree and other containers. Returns true on
    // success; on failure (cycle in deps, parse error) writes a message to
    // err_msg. Idempotent.
    bool EvaluateAllExpressions(std::string& err_msg);
    // Convenience overload (errors silently swallowed; for callers that don't care).
    void EvaluateAllExpressions() { std::string ignored; EvaluateAllExpressions(ignored); }

    // Every parameter (and user variable) whose CACHED value is inf/NaN, one
    // human-readable line each, e.g. `Bed geometry: "1/0" = inf`. Read-only:
    // nothing is re-evaluated, so call EvaluateAllExpressions first for fresh
    // values. Expressions that use a run-time state variable (T, P, c, y, v)
    // are skipped: they are evaluated per cell during the run, and their
    // placeholder value outside it is meaningless. PerformChecks fails when
    // this is non-empty.
    std::vector<std::string> FindNonFiniteExpressions();

    // Structural cycle edits. Each performs the Cycle operation AND remaps the
    // step-index-keyed KPI endpoint refs so they keep pointing at the same
    // logical endpoint. GUI and WASM edits must go through these rather than
    // editing cycle.step_list_ directly.
    //
    // Duplicates step `index` (see Cycle::DuplicateStep); the copy is
    // inserted at index + 1 and carries no KPI roles. Returns the new index,
    // or static_cast<size_t>(-1) if `index` is out of range.
    size_t DuplicateStep(size_t index);
    // Removes step `index` (disconnecting its partners) and drops its KPI refs.
    // No-op when out of range.
    void RemoveStep(size_t index);
    // Exchanges steps `a` and `b`; KPI refs follow their step. No-op when
    // either index is out of range.
    void SwapSteps(size_t a, size_t b);
    // Renames step `index`, rewriting KPI refs to its pressure-boundary
    // endpoint ("<step> Pressure Boundary Top|Bottom") and every buffer-tank
    // source (on any step) that names it as its source step. No-op when out
    // of range.
    void RenameStep(size_t index, const std::string& new_name);
    // Exchanges step `index`'s top and bottom boundary conditions (the "Swap
    // Boundary Conditions" button), re-stamps their location_, and remaps the
    // step's KPI refs to the other bed end (pressure names Top<->Bottom,
    // every ref's location flipped). No-op when out of range.
    void SwapStepBoundaries(size_t index);
    // Renames stream `stream_index` of the flow boundary on `side` of step
    // `step_index`, rewriting the KPI refs and buffer-tank sources (on any
    // step) that name it. No-op when the address does not name a stream.
    void RenameStream(size_t step_index, BoundaryLocation side, size_t stream_index,
                      const std::string& new_name);

    // A deep copy of the deck: a binary cereal round trip (exact for every
    // double), so the copy saves to the same bytes. The connections and
    // buffer-tank sources of the copy point into the copy (Cycle's load
    // rebuilds them). The members that are not serialised but are options of
    // the deck are copied too: model_options_, load_generation_, load_warnings_ and the
    // solver settings (IDASettings, whose run switches are not saved).
    // Run-time caches (layer cells, the fluid's molar masses, histories) are
    // not: a run builds them on its copy.
    UserData Clone() const;

    // Removes adsorbent `id` from the library AND erases it from every layer
    // composition (and its cost entry), so no reference to it dangles. A layer
    // left with an empty composition then fails Bed::PerformChecks. GUI and
    // WASM edits must remove adsorbents through this rather than calling
    // adsorbent_directory.Remove directly. No-op for an unknown id.
    void RemoveAdsorbent(AdsorbentID id);

    AdsorbentDirectory    adsorbent_directory;
    Bed                   bed;
    Fluid                 fluid;
    InitialConditions     ic;
    Cycle                 cycle;
    IDASettings           settings;
    ExperimentalData      exp_data_;
    KPIConfig             kpi_config;
    CostEstimator         cost_estimator;
    // The deck's sensitivity study set-up (empty: none). Its results are not
    // saved. See adsim/solver/sensitivity_study.h.
    sensitivity::Study    sensitivity_study;
    SimulationInfo        info;
    UserVariableRegistry  variable_registry;
    // Lifetime runs (solver/lifetime.h); the deck's optional "Lifetime" block.
    LifetimeSettings      lifetime;
    // Emission factors (solver/emissions.h); the deck's optional "Emissions"
    // block, written only when a factor is set.
    EmissionFactors       emissions;
    
    // Incremented on every load/deserialisation to invalidate cached references
    size_t load_generation_ = 0;

    // What the load of an older file changed in the results of this deck
    // (DeckLoadReport::warnings). Not saved; a run logs them at its start.
    std::vector<std::string> load_warnings_;

    // Verification and test switches of this model (not serialised, not
    // reachable from a deck, Python or the web). See
    // adsim/objects/model_options.h.
    ModelOptions model_options_;

  private: 
    friend class ::cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template<class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(
        cereal::make_nvp("Adsorbent_Directory", adsorbent_directory),
        cereal::make_nvp("Bed", bed),
        cereal::make_nvp("Fluid", fluid),
        cereal::make_nvp("Initial_Conditions", ic),
        cereal::make_nvp("Cycle", cycle),
        cereal::make_nvp("Solver_Settings", settings),
        cereal::make_nvp("Experimental_Data", exp_data_),
        cereal::make_nvp("System_Information", info)
      );
      if (version >= 1) {
        ar(cereal::make_nvp("KPI_Config", kpi_config));
      }
      if (version >= 2) {
        ar(cereal::make_nvp("Variable_Registry", variable_registry));
      }
      if (version >= 3) {
        ar(cereal::make_nvp("Cost_Estimator", cost_estimator));
      }
      if (version >= 4) {
        ar(cereal::make_nvp("Sensitivity_Study", sensitivity_study));
      }
      // The optional "Lifetime" block: written only when it differs from the
      // default, read only when present, so a deck without it saves byte for
      // byte as before (no class-version bump; an older engine cannot read a
      // deck that has one). Binary archives carry it always.
      if constexpr (!cereal::traits::is_text_archive<Archive>::value) {
        ar(cereal::make_nvp("Lifetime", lifetime));
      } else if constexpr (Archive::is_saving::value) {
        if (!lifetime.IsDefault()) ar(cereal::make_nvp("Lifetime", lifetime));
      } else {
        const char* next = ar.getNodeName();
        if (next && std::string(next) == "Lifetime") ar(cereal::make_nvp("Lifetime", lifetime));
        else lifetime = LifetimeSettings{};
      }
      // The optional "Emissions" block, the same way: written only when a
      // factor is set.
      if constexpr (!cereal::traits::is_text_archive<Archive>::value) {
        ar(cereal::make_nvp("Emissions", emissions));
      } else if constexpr (Archive::is_saving::value) {
        if (emissions.AnySet()) ar(cereal::make_nvp("Emissions", emissions));
      } else {
        const char* next = ar.getNodeName();
        if (next && std::string(next) == "Emissions") ar(cereal::make_nvp("Emissions", emissions));
        else emissions = EmissionFactors{};
      }
    }
  };

  // The fix-ups a run makes on the deck before it starts, as one edit: every
  // component gets a gas heat capacity (its default) and an adsorbed-phase
  // heat capacity (0) when it has none, and every adsorbent that a layer uses
  // drops the entries of components the fluid does not hold and gains an
  // inert isotherm, a linear driving force and a zero heat of adsorption for
  // the components it lacks (AdsorptionSource::Initialise). Idempotent. Every
  // load of a deck makes them (LoadDeck, deck_io.h), and a run makes them on
  // its model's copy of the deck (Model::Compile); call this to make them on a
  // deck built or edited in code.
  void ApplyDeckFixUps(UserData& data);

  // IDA residual callback; `user_data` is the run's RunContext (solver/run_context.h,
  // SolverData::BindRunContext). It is called from SUNDIALS C code, which an exception
  // must never unwind through (that can terminate the process or leave IDA's
  // internal state corrupt), so every exception is caught here, its message is
  // stored in the run's RunState::residual_error for the solver log, and IDA gets an
  // unrecoverable error code (-1): it then returns IDA_RES_FAIL /
  // IDA_FIRST_RES_FAIL and the run fails cleanly with that message.
  inline int UpdateResiduals(sunrealtype t, N_Vector y, N_Vector yp, N_Vector res, void* user_data) {
    RunContext& context = *static_cast<RunContext*>(user_data);
    State& run = context.State();
    auto record = [&run](const char* what) {
      if (run.residual_error.empty()) run.residual_error = what;
    };
    try {
      sunrealtype* y_data = N_VGetArrayPointer(y);
      sunrealtype* yp_data = N_VGetArrayPointer(yp);
      sunrealtype* res_data = N_VGetArrayPointer(res);
      auto& state = context.Eq();

      ProfileTimer timer(run.profile.enabled, run.profile.residual_ns);
      ++run.profile.residual_calls;

      // Update order matters!
      state.UnpackBanded(y_data, yp_data);
      run.residual_time = t;

      state.UpdateIndependentEquations(context);
      state.UpdateDifferentialEquations(context);

      double t_relative = t - run.step_start_time;
      state.UpdateBoundaryConditions(context, t_relative);

      state.PackResidualsBanded(res_data);
    } catch (const std::exception& e) {
      record(e.what());
      return -1;
    } catch (...) {
      record("unknown exception");
      return -1;
    }

    return 0;
  }

  // Defined in objects/deck_io.h (which includes this header).
  struct DeckLoadReport;
  void LoadDeck(UserData& data, const std::string& text, DeckLoadReport* report);
  std::string SaveDeck(UserData& data);

	// Writes the deck to a file in deck file format version 2 (SaveDeck,
	// deck_io.h). The deck is not modified. Throws std::runtime_error when the
	// file cannot be written.
	inline void SaveToJson(UserData& data, const std::string& file_name) {
		const std::string text = SaveDeck(data);
		std::ofstream file(file_name);
		if (!file.is_open()) throw std::runtime_error("SaveToJson: could not open file " + file_name);
		file << text;
		if (!file) throw std::runtime_error("SaveToJson: could not write file " + file_name);
	}

  // Shared tail of every UserData load. `deserialise(UserData&)` reads a deck
  // into a FRESH UserData; only once it (and the post-load fix-ups) succeed is
  // the result move-assigned into `data`. cereal deserialises in place, so
  // loading straight into `data` would leave it half-overwritten when a
  // malformed or incompatible deck throws part-way through (G-04). This gives
  // the strong exception guarantee: on throw, `data` is untouched.
  //
  // Move-assigning is safe for the self-referencing raw pointers: connection
  // `StreamData*` / BufferTankSource `summary_` point into boundary conditions
  // held by shared_ptr (heap, not moved), and std::vector move-assignment
  // steals the Step buffer without relocating Steps. The deck holds no
  // equations: the solver builds its own before every run.
  template<class Deserialise>
  inline void LoadUserDataTransactional(UserData& data, Deserialise&& deserialise) {
    UserData loaded;
    deserialise(loaded);
    loaded.kpi_config.FinaliseLegacyLoad(loaded.fluid.components_);
    // Give KPI endpoint refs saved before IDs existed their IDs (Cycle's load
    // already assigned step / endpoint IDs), and refresh cached names.
    loaded.kpi_config.ResolveIds(loaded.cycle.step_list_);
    // Keep the generation counter monotonic across loads so GUI caches keyed
    // on it are always invalidated (a fresh UserData starts at 0).
    loaded.load_generation_ = data.load_generation_ + 1;
    data = std::move(loaded);
  }

	// Reads a deck file of any supported format (LoadDeck, deck_io.h). Throws on
	// failure and leaves `data` unchanged.
	inline void LoadFromJson(UserData& data, const std::string& file_name) {
		std::ifstream ifs(file_name, std::ios::binary);
		if (!ifs.is_open()) {
			throw std::runtime_error("LoadFromJson: could not open file " + file_name);
		}
		std::string json((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
		LoadDeck(data, json, nullptr);
	}

  // The deck as text in deck file format version 2 (SaveDeck, deck_io.h): the
  // same bytes SaveToJson writes. The deck is not modified.
  inline void SaveToString(UserData& data, std::string& out_string) {
    out_string = SaveDeck(data);
  }

  // Reads deck text of any supported format (LoadDeck, deck_io.h: version 2,
  // or version 1 with either root). Throws on failure and leaves `data`
  // unchanged.
  inline void LoadFromString(UserData& data, const std::string& in_string) {
    if (in_string.empty()) {
        throw std::invalid_argument("LoadFromString: input JSON string is empty");
    }
    LoadDeck(data, in_string, nullptr);
  }

} // end adsim namespace

CEREAL_CLASS_VERSION(adsim::UserData, 4);
CEREAL_CLASS_VERSION(adsim::LifetimeSettings, 0);
