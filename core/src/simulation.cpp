/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "adsim/simulation.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iterator>
#include <set>
#include <sstream>
#include <stdexcept>
#include <utility>

#include <cereal/archives/json.hpp>

#include "adsim/objects/deck_io.h"
#include "adsim/solver/cycle_jacobian.h"
#include "adsim/solver/cyclic_steady_state.h"
#include "adsim/solver/kpis.h"
#include "adsim/solver/parameterisation.h"
#include "adsim/solver/plant_size.h"

namespace adsim {

  namespace {
    // The cycle map for the Newton-Krylov acceleration (cyclic_steady_state.h):
    // plain cycles of a scratch copy of the run's deck, started from the live
    // run's state at the cycle boundary with the unknowns replaced. The copy
    // has its CSS check and acceleration off, so it runs exactly one cycle, and
    // the live run (its solver, log and state) is never touched. `reltol` is
    // the live run's relative tolerance; the scratch cycles run at it, or at
    // the one SetEvaluationTolerance asks for, as a run override (the scratch
    // deck is not written).
    class SimulationCycleMap : public CycleMapEvaluator {
    public:
      SimulationCycleMap(UserData& live, double reltol, std::function<bool()> stop,
                         std::function<void(const std::string&)> log)
        : live_(live), reltol_(reltol), eval_reltol_(reltol), stop_(std::move(stop)), log_(std::move(log)) {}

      bool Begin(const Equations& live, const std::vector<NewtonUnknown>& unknowns) override {
        try {
          if (!scratch_) {
            // A copy of the deck as the run uses it: an in-memory cereal
            // copy, not a save, so that every member the run set (resolved
            // step times, Initialise fix-ups) is copied as it is.
            std::ostringstream oss;
            {
              cereal::JSONOutputArchive archive(oss);
              archive(cereal::make_nvp("simulation", live_));
            }
            scratch_ = std::make_unique<Simulation>(Simulation::FromJson(oss.str()));
            UserData& d = scratch_->Data();
            // Not in the version 1 archive (see UserData::Clone).
            d.fluid.thermal_conductivity_mode_ = live_.fluid.thermal_conductivity_mode_;
            d.fluid.thermal_conductivity_ = live_.fluid.thermal_conductivity_;
            d.settings.css.method_ = CSSMethod::NONE;
            d.settings.acc_css.method_ = AccelerationMethod::NONE;
          }
          base_ = CaptureCycleState(live_, live, 0);
          index_.clear();
          index_.reserve(unknowns.size());
          for (const NewtonUnknown& u : unknowns) {
            if (u.equation >= base_.fields.size()) return false;
            const CycleStateField& f = base_.fields[u.equation];
            const auto it = std::find(f.cell.begin(), f.cell.end(), u.cell);
            if (it == f.cell.end()) return false;
            index_.push_back(f.index[static_cast<size_t>(it - f.cell.begin())]);
          }
          return true;
        } catch (const std::exception& e) {
          Log(std::string("  Newton-Krylov: no cycle map (") + e.what() + ")");
          return false;
        }
      }

      bool Evaluate(const std::vector<double>& x, std::vector<double>& gx) override {
        if (!scratch_ || x.size() != (use_jacobian_ ? order_.size() : index_.size())) return false;
        if (stop_ && stop_()) return false;
        if (use_jacobian_) return EvaluateAssembled(x, gx, nullptr);
        // Every evaluation sets every unknown, so the start state is updated
        // in place rather than copied.
        for (size_t i = 0; i < x.size(); ++i) base_.y[index_[i]] = x[i];
        RunOptions options;
        options.cancel = stop_;
        options.reltol = eval_reltol_;
        try {
          const RunResult r = scratch_->RunCycle(base_, options);
          if (!r.Ok() || !scratch_->HasFinalState()) return false;
          const CycleState& end = scratch_->FinalState();
          if (end.y.size() != base_.y.size()) return false;
          gx.resize(x.size());
          for (size_t i = 0; i < x.size(); ++i) gx[i] = end.y[index_[i]];
        } catch (const std::exception&) {
          return false;
        }
        return true;
      }

      // Evaluations with the whole Jacobian run in an integrator of their own
      // (cycle_jacobian.h) on another copy of the deck. All evaluations of the
      // solve use it, so that G and its Jacobian are of the same map.
      bool BeginJacobian() override {
        use_jacobian_ = false;
        if (jacobian_refused_) return false;
        std::string error;
        try {
          if (!jacobian_) {
            jacobian_deck_ = std::make_unique<Simulation>(Simulation::FromJson(scratch_->ToJson()));
            CycleJacobianOptions options;
            options.reltol = eval_reltol_;
            jacobian_ = CycleJacobian::Create(jacobian_deck_->Data(), options, error);
          }
          if (jacobian_) {
            // The solve's unknowns are the differential entries, in another order.
            const std::vector<size_t>& entries = jacobian_->DifferentialIndex();
            order_.clear();
            for (const size_t entry : entries) {
              const auto it = std::find(index_.begin(), index_.end(), entry);
              if (it != index_.end()) order_.push_back(static_cast<size_t>(it - index_.begin()));
            }
            if (order_.size() != entries.size() || order_.size() != index_.size())
              error = "its unknowns are not those of the solve";
            else if (!jacobian_->SetRelativeTolerance(eval_reltol_))
              error = "its tolerance could not be set";
            else jacobian_->SetState(base_, error);
            // The values of the previous cycle's log come after them, in order.
            while (error.empty() && order_.size() < jacobian_->Size()) order_.push_back(order_.size());
          }
        } catch (const std::exception& e) {
          error = e.what();
        }
        if (!error.empty()) {
          jacobian_refused_ = true;
          Log("  Newton: no assembled Jacobian (" + error + "); finite differences instead");
          return false;
        }
        use_jacobian_ = true;
        return true;
      }

      bool EvaluateWithJacobian(const std::vector<double>& x, std::vector<double>& gx, Eigen::MatrixXd& j) override {
        if (!use_jacobian_ || x.size() != order_.size()) return false;
        if (stop_ && stop_()) return false;
        return EvaluateAssembled(x, gx, &j);
      }

      std::vector<LogUnknown> LogUnknowns() const override {
        return use_jacobian_ ? jacobian_->LogUnknowns() : std::vector<LogUnknown>{};
      }

      std::map<size_t, EndpointState> Logs(const std::vector<double>& values) override {
        std::map<size_t, EndpointState> logs;
        if (use_jacobian_) jacobian_->CopyLogs(values, logs);
        return logs;
      }

      double RelativeTolerance() const override { return reltol_; }

      void SetEvaluationTolerance(double reltol) override {
        if (!scratch_) return;
        eval_reltol_ = reltol > 0.0 ? reltol : reltol_;
      }

      void Log(const std::string& message) override {
        if (log_) log_(message);
      }

    private:
      bool EvaluateAssembled(const std::vector<double>& x, std::vector<double>& gx, Eigen::MatrixXd* j) {
        std::vector<double> start(order_.size()), end;
        for (size_t k = 0; k < order_.size(); ++k) start[k] = x[order_[k]];
        Eigen::MatrixXd phi;
        std::string error;
        try {
          if (!jacobian_->Evaluate(start, end, j ? &phi : nullptr, error)) {
            Log("  Newton: a cycle failed (" + error + ")");
            return false;
          }
        } catch (const std::exception& e) {
          Log(std::string("  Newton: a cycle failed (") + e.what() + ")");
          return false;
        }
        gx.resize(x.size());
        for (size_t k = 0; k < order_.size(); ++k) gx[order_[k]] = end[k];
        if (j) {
          j->resize(phi.rows(), phi.cols());
          for (Eigen::Index c = 0; c < phi.cols(); ++c)
            for (Eigen::Index r = 0; r < phi.rows(); ++r)
              (*j)(static_cast<Eigen::Index>(order_[static_cast<size_t>(r)]),
                   static_cast<Eigen::Index>(order_[static_cast<size_t>(c)])) = phi(r, c);
        }
        return true;
      }

      UserData& live_;
      double reltol_;       // the live run's relative tolerance
      double eval_reltol_;  // the scratch cycles' (SetEvaluationTolerance)
      std::function<bool()> stop_;
      std::function<void(const std::string&)> log_;
      std::unique_ptr<Simulation> scratch_;
      CycleState base_;
      std::vector<size_t> index_;  // the unknowns' entries of CycleState::y
      // BeginJacobian: the deck copy, its integrator (released first) and, for
      // each of its unknowns, the place among the solve's.
      std::unique_ptr<Simulation> jacobian_deck_;
      std::unique_ptr<CycleJacobian> jacobian_;
      std::vector<size_t> order_;
      bool use_jacobian_ = false;
      bool jacobian_refused_ = false;
    };
  }


  const char* RunStatusName(RunStatus status) {
    switch (status) {
      case RunStatus::NotRun:     return "not_run";
      case RunStatus::Running:    return "running";
      case RunStatus::Completed:  return "completed";
      case RunStatus::ReachedCSS: return "reached_css";
      case RunStatus::Failed:     return "failed";
      case RunStatus::Cancelled:  return "cancelled";
    }
    return "not_run";
  }

  // -------------------------------------------------------------------------
  // Variable names
  // -------------------------------------------------------------------------

  namespace {

    struct BulkName { const char* name; VariableType type; };
    struct ComponentName { const char* name; ComponentVariableType type; };
    struct StreamName { const char* name; BoundaryVariableType type; };
    struct StreamComponentName { const char* name; BoundaryComponentVariableType type; };

    // snake_case of VariableTypeList, in enum order.
    constexpr BulkName kBulk[] = {
      {"pressure", VariableType::PRESSURE},
      {"temperature", VariableType::TEMPERATURE},
      {"wall_temperature", VariableType::WALL_TEMPERATURE},
      {"velocity", VariableType::VELOCITY},
      {"volumetric_flow_rate", VariableType::VOLUMETRIC_FLOW_RATE},
      {"molar_flow_rate", VariableType::MOLAR_FLOW_RATE},
      {"total_mole_fraction", VariableType::TOTAL_MOLE_FRACTION},
      {"approach_to_fluidisation", VariableType::APPROACH_TO_FLUIDISATION},
      {"viscosity", VariableType::VISCOSITY},
      {"fluid_density", VariableType::FLUID_DENSITY},
      {"mass_source", VariableType::MASS_SOURCE},
      {"energy_source", VariableType::ENERGY_SOURCE},
      {"molar_concentration", VariableType::MOLAR_CONCENTRATION},
      {"heat_capacity", VariableType::HEAT_CAPACITY},
      {"molar_mass", VariableType::MOLAR_MASS},
      {"thermal_conductivity", VariableType::THERMAL_CONDUCTIVITY},
      {"heat_dispersion", VariableType::HEAT_DISPERSION},
      {"schmidt_number", VariableType::SCHMIDT_NUMBER},
      {"reynolds_number", VariableType::REYNOLDS_NUMBER},
      {"sherwood_number", VariableType::SHERWOOD_NUMBER},
      {"pressure_gradient", VariableType::PRESSURE_GRADIENT},
      {"internal_heat_transfer_coefficient", VariableType::INTERNAL_HEAT_TRANSFER_COEFFICIENT},
      {"external_heat_transfer_coefficient", VariableType::EXTERNAL_HEAT_TRANSFER_COEFFICIENT},
      {"axial_dispersion_coefficient", VariableType::AXIAL_DISPERSION_COEFFICIENT},
      {"solid_temperature", VariableType::SOLID_TEMPERATURE},
      {"particle_heat_transfer_coefficient", VariableType::PARTICLE_HEAT_TRANSFER_COEFFICIENT},
      {"reaction_heat", VariableType::REACTION_HEAT},
      {"wall_liquid_film", VariableType::WALL_LIQUID_FILM},
      {"liquid_holdup", VariableType::LIQUID_HOLDUP},
    };
    static_assert(std::size(kBulk) == std::size(VariableTypeList),
                  "kBulk must name every VariableType (keep it in VariableTypeList order)");

    constexpr ComponentName kComponent[] = {
      {"mole_fraction", ComponentVariableType::MOLE_FRACTION},
      {"adsorbed_concentration", ComponentVariableType::ADSORBED_CONCENTRATION},
      {"equilibrium_adsorbed_concentration", ComponentVariableType::EQUILIBRIUM_ADSORBED_CONCENTRATION},
      {"component_mass_source", ComponentVariableType::COMPONENT_MASS_SOURCE},
      {"component_energy_source", ComponentVariableType::COMPONENT_ENERGY_SOURCE},
      {"component_molar_concentration", ComponentVariableType::COMPONENT_MOLAR_CONCENTRATION},
      {"mass_transfer_coefficient", ComponentVariableType::MASS_TRANSFER_COEFFICIENT},
      {"molecular_diffusion", ComponentVariableType::MOLECULAR_DIFFUSION},
      {"slow_adsorbed_concentration", ComponentVariableType::SLOW_ADSORBED_CONCENTRATION},
      {"reaction_source", ComponentVariableType::REACTION_SOURCE},
      {"mass_concentration", ComponentVariableType::MASS_CONCENTRATION},
      {"mass_loading", ComponentVariableType::MASS_LOADING},
    };
    static_assert(std::size(kComponent) == std::size(ComponentVariableTypeList),
                  "kComponent must name every ComponentVariableType");

    constexpr StreamName kStream[] = {
      {"temperature", BoundaryVariableType::TEMPERATURE},
      {"molar_flow_rate", BoundaryVariableType::MOLAR_FLOW_RATE},
      {"compressor_power", BoundaryVariableType::COMPRESSOR_POWER},
      {"pressure", BoundaryVariableType::PRESSURE},
      {"heater_duty", BoundaryVariableType::HEATER_DUTY},
      {"water_ppmv", BoundaryVariableType::WATER_PPMV},
      {"dew_point", BoundaryVariableType::DEW_POINT},
      {"dew_point_atm", BoundaryVariableType::DEW_POINT_ATM},
    };
    constexpr StreamComponentName kStreamComponent[] = {
      {"mole_fraction", BoundaryComponentVariableType::MOLE_FRACTION},
      {"molar_flow", BoundaryComponentVariableType::MOLAR_FLOW},
    };

    template <class Table>
    std::vector<std::string> Names(const Table& table) {
      std::vector<std::string> out;
      for (const auto& e : table) out.emplace_back(e.name);
      return out;
    }

    template <class Table>
    auto Lookup(const Table& table, const std::string& name) -> std::optional<decltype(table[0].type)> {
      for (const auto& e : table)
        if (name == e.name) return e.type;
      return std::nullopt;
    }

    std::string Join(const std::vector<std::string>& v) {
      std::string s;
      for (size_t i = 0; i < v.size(); ++i) {
        if (i) s += ", ";
        s += v[i];
      }
      return s;
    }

    // "[Pa]" -> "Pa"
    std::string StripBrackets(const std::string& unit) {
      if (unit.size() >= 2 && unit.front() == '[' && unit.back() == ']') return unit.substr(1, unit.size() - 2);
      return unit;
    }

  }  // namespace

  std::vector<std::string> BulkVariableNames() { return Names(kBulk); }
  std::vector<std::string> ComponentVariableNames() { return Names(kComponent); }
  std::vector<std::string> StreamVariableNames() { return Names(kStream); }
  std::vector<std::string> StreamComponentVariableNames() { return Names(kStreamComponent); }
  std::vector<std::string> PerAdsorbentVariableNames() {
    std::vector<std::string> out;
    for (const auto& e : kComponent)
      if (IsPerAdsorbentVariable(e.type)) out.emplace_back(e.name);
    return out;
  }

  std::vector<std::string> ReactionVariableNames() { return {"reaction_rate"}; }

  std::vector<std::string> DegradationVariableNames() { return {"degradation_rate"}; }

  // -------------------------------------------------------------------------
  // Loading
  // -------------------------------------------------------------------------

  void LoadFromJsonText(UserData& data, const std::string& json) { LoadDeck(data, json); }

  // -------------------------------------------------------------------------
  // Simulation: deck
  // -------------------------------------------------------------------------

  Simulation::Simulation() : data_(std::make_unique<UserData>()) {}
  Simulation::~Simulation() = default;
  Simulation::Simulation(Simulation&&) noexcept = default;
  Simulation& Simulation::operator=(Simulation&&) noexcept = default;

  Simulation Simulation::FromFile(const std::string& path) {
    Simulation s;
    s.Load(path);
    return s;
  }

  Simulation Simulation::FromJson(const std::string& json) {
    Simulation s;
    s.LoadJson(json);
    return s;
  }

  void Simulation::ResetResults() {
    if (chunked_ && chunked_->IsActive()) chunked_->Stop();
    solver_.reset();
    chunked_.reset();
    model_.reset();
    registry_.reset();
    result_ = RunResult{};
    messages_.clear();
    final_state_.reset();
  }

  void Simulation::Load(const std::string& path) {
    auto fresh = std::make_unique<UserData>();
    LoadFromJson(*fresh, path);
    fresh->EvaluateAllExpressions();
    ResetResults();
    initial_state_.reset();
    fresh->load_generation_ = data_->load_generation_ + 1;
    data_ = std::move(fresh);
  }

  void Simulation::LoadJson(const std::string& json) {
    auto fresh = std::make_unique<UserData>();
    LoadFromJsonText(*fresh, json);
    fresh->EvaluateAllExpressions();
    ResetResults();
    initial_state_.reset();
    fresh->load_generation_ = data_->load_generation_ + 1;
    data_ = std::move(fresh);
  }

  void Simulation::SetData(UserData&& data) {
    if (IsRunning()) throw std::logic_error("cannot replace the deck while a run is in progress");
    // Move-assigned in place: the deck keeps its address, so a finished
    // solver (which holds a reference to it) and its results stay valid.
    *data_ = std::move(data);
    registry_.reset();
  }

  // Every save writes the deck itself in deck file format version 2
  // (SaveDeck, deck_io.h): its input only, the same before and after a run.
  // A run integrates a compiled copy of the deck (Model) and keeps its
  // results in its State, so a run changes nothing that a save writes.

  void Simulation::CompileModel() { model_ = Model::Compile(*data_); }

  void Simulation::Save(const std::string& path) {
    const std::string text = SaveText();
    std::ofstream file(path);
    if (!file.is_open()) throw std::runtime_error("cannot write " + path);
    file << text;
    if (!file) throw std::runtime_error("cannot write " + path);
  }

  std::string Simulation::ToJson() { return SaveText(); }

  std::string Simulation::SaveText() const { return SaveDeck(*data_); }

  bool Simulation::Check(std::string& error) {
    error.clear();
    if (!data_->EvaluateAllExpressions(error)) return false;
    return data_->PerformChecks(error);
  }

  // -------------------------------------------------------------------------
  // Simulation: parameters
  // -------------------------------------------------------------------------

  ParameterRegistry& Simulation::Parameters() {
    if (!registry_) registry_ = std::make_unique<ParameterRegistry>(*data_);
    return *registry_;
  }

  void Simulation::RefreshParameters() {
    if (registry_) registry_->Refresh();
    else registry_ = std::make_unique<ParameterRegistry>(*data_);
  }

  double Simulation::GetParameter(std::string_view path) {
    return Parameters().Get(path).GetValue();
  }

  std::string Simulation::GetParameterText(std::string_view path) {
    return Parameters().Get(path).GetText();
  }

  void Simulation::SetParameter(std::string_view path, double value) {
    if (IsRunning()) throw std::logic_error("cannot change parameters while a run is in progress");
    Parameter& p = Parameters().Get(path);
    p.SetValue(value);
    data_->EvaluateAllExpressions();
    // Enumeration depends on some values (e.g. a component's mole fraction
    // never does, but the step-time mode or a pump switch could); refresh so
    // later lookups see the current structure.
    registry_->Refresh();
  }

  void Simulation::SetParameterText(std::string_view path, const std::string& text) {
    if (IsRunning()) throw std::logic_error("cannot change parameters while a run is in progress");
    Parameter& p = Parameters().Get(path);
    const ParameterKind kind = p.Info().kind;
    const std::string resolved = p.Path();
    const std::string previous = p.GetText();
    p.SetText(text);
    std::string err;
    if (!data_->EvaluateAllExpressions(err)) {
      // Restore the old text so the deck stays usable.
      p.SetText(previous);
      data_->EvaluateAllExpressions();
      throw std::invalid_argument("cannot set " + resolved + " = '" + text + "': " + err);
    }
    if (kind == ParameterKind::Expression) {
      const ExpressionParam* e = p.ExpressionPointer();
      if (e && !e->LastError().empty()) {
        const std::string why = e->LastError();
        p.SetText(previous);
        data_->EvaluateAllExpressions();
        throw std::invalid_argument("cannot set " + resolved + " = '" + text + "': " + why);
      }
    }
    registry_->Refresh();
  }

  // -------------------------------------------------------------------------
  // Simulation: run
  // -------------------------------------------------------------------------

  const CycleState& Simulation::FinalState() const {
    if (!final_state_) throw std::logic_error("no final state: run the simulation first (a completed run)");
    return *final_state_;
  }

  const CycleState& Simulation::InitialState() const {
    if (!initial_state_) throw std::logic_error("no initial state is set");
    return *initial_state_;
  }

  std::string Simulation::CheckState(const CycleState& state) {
    data_->EvaluateAllExpressions();
    return CycleStateIncompatibility(state, *data_);
  }

  CycleState Simulation::PrepareState(const CycleState& state, std::string* note) {
    if (IsRunning()) throw std::logic_error("cannot prepare a state during a chunked run");
    std::string err;
    if (!data_->EvaluateAllExpressions(err)) throw std::invalid_argument("expression evaluation failed: " + err);
    return PrepareCycleState(state, *data_, note);
  }

  CycleState Simulation::RemapState(const CycleState& state) {
    if (IsRunning()) throw std::logic_error("cannot remap a state during a chunked run");
    std::string err;
    if (!data_->EvaluateAllExpressions(err)) throw std::invalid_argument("expression evaluation failed: " + err);
    return RemapCycleState(state, *data_);
  }

  void Simulation::SetInitialState(CycleState state) {
    const std::string why = CheckState(state);
    if (!why.empty()) throw std::invalid_argument("the state does not fit the deck: " + why);
    initial_state_ = std::make_unique<CycleState>(std::move(state));
  }

  RunResult Simulation::Run(const RunOptions& options) {
    return RunFrom(options, options.initial_state ? options.initial_state : initial_state_.get());
  }

  RunResult Simulation::RunCycle(const RunOptions& options) {
    if (options.initial_state) {
      const CycleState from = *options.initial_state;
      return RunCycle(from, options);
    }
    if (final_state_) {
      // RunFrom resets the results (and the final state) first.
      const CycleState from = *final_state_;
      return RunCycle(from, options);
    }
    if (initial_state_) {
      const CycleState from = *initial_state_;
      return RunCycle(from, options);
    }
    RunOptions one = options;
    one.cycles = 1;
    return RunFrom(one, nullptr);
  }

  RunResult Simulation::RunCycle(const CycleState& from, const RunOptions& options) {
    RunOptions one = options;
    one.cycles = 1;
    return RunFrom(one, &from);
  }

  RunResult Simulation::RunFrom(const RunOptions& options, const CycleState* start) {
    if (IsRunning()) throw std::logic_error("a chunked run is already in progress");
    // ResetResults clears final_state_: keep it alive when it is the start.
    std::unique_ptr<CycleState> keep_start;
    if (start && start == final_state_.get()) {
      keep_start = std::move(final_state_);
      start = keep_start.get();
    }
    ResetResults();
    // The run integrates a compiled copy of the deck (Model): the deck itself
    // is not written by the run.
    try {
      CompileModel();
    } catch (const std::invalid_argument& e) {
      result_.status = RunStatus::Failed;
      result_.return_code = -1;
      result_.message = e.what();
      return result_;
    }
    UserData& data = model_->RunDeck();
    RunOverrides overrides;
    if (options.cycles) overrides.cycles = std::max(1, *options.cycles);
    overrides.reltol = options.reltol;

    // A state on another grid or with other step times is adapted to the deck
    // first (PrepareCycleState: remap, stretched histories). One that does not
    // fit at all is left for the solver, which fails the run with the reason.
    CycleState prepared;
    if (start && CycleStateIncompatibility(*start, data).empty() &&
        (CycleStateNeedsRemap(*start, data) || CycleStateNeedsResample(*start, data))) {
      std::string note;
      prepared = PrepareCycleState(*start, data, &note);
      start = &prepared;
      if (!note.empty()) {
        const std::string text = "Initial state: " + note;
        messages_.push_back({LogLevel::LOW, text});
        if (options.on_message) options.on_message(LogLevel::LOW, text);
      }
    }

    solver_ = std::make_unique<CoupledSolver>(data);
    CoupledSolver& solver = *solver_;
    solver.SetInitialState(start);
    solver.SetProfiling(options.profile);
    solver.SetLogLevel(options.log_level);
    const LogLevel keep = options.log_level;
    auto forward = options.on_message;
    solver.SetMessageCallback([this, keep, forward](LogLevel level, const std::string& msg) {
      if (static_cast<int>(level) > static_cast<int>(keep)) return;
      messages_.push_back({level, msg});
      if (forward) forward(level, msg);
    });

    bool cancelled = false;
    if (options.progress) {
      auto progress = options.progress;
      solver.SetProgressCallback([&solver, &cancelled, progress](int c, int s, int tc, int ts) {
        RunProgress p{c, s, tc, ts, 0.0};
        const double total = static_cast<double>(tc) * static_cast<double>(ts);
        p.fraction = total > 0.0 ? (static_cast<double>(c) * ts + s + 1) / total : 0.0;
        if (!progress(p)) {
          cancelled = true;
          solver.RequestStop();
        }
      });
    }
    if (options.cancel || options.on_step) {
      auto cancel = options.cancel;
      auto on_step = options.on_step;
      solver.SetMetricsCallback([&solver, &cancelled, cancel, on_step](double t, double dt, double err, int c, int st) {
        if (on_step) on_step(t, dt, err, c, st);
        if (cancel && !cancelled && cancel()) {
          cancelled = true;
          solver.RequestStop();
        }
      });
    }

    // A warm start continues the cycles behind its state: the CSS minimum
    // number of cycles counts them (a run override; the deck keeps its own).
    if (options.min_cycles || start) {
      const int min_cycles = options.min_cycles.value_or(data.settings.css.min_cycles_);
      overrides.min_cycles = start ? std::max(1, min_cycles - start->cycles) : min_cycles;
    }
    solver.SetOverrides(overrides);

    // The solver's CSS accelerator starts the run afresh; Newton-Krylov gets
    // its cycle map (scratch cycles, cancelled with the run).
    if (data.settings.acc_css.method_ == AccelerationMethod::NEWTON_KRYLOV
        || data.settings.acc_css.method_ == AccelerationMethod::NEWTON) {
      auto cancel = options.cancel;
      solver.Accelerator().SetCycleMap(std::make_shared<SimulationCycleMap>(
          data, overrides.reltol.value_or(data.settings.reltol),
          [&solver, &cancelled, cancel]() {
            if (cancel && !cancelled && cancel()) {
              cancelled = true;
              solver.RequestStop();
            }
            return cancelled || solver.IsStopRequested();
          },
          [this, keep, forward](const std::string& msg) {
            if (static_cast<int>(LogLevel::MEDIUM) > static_cast<int>(keep)) return;
            messages_.push_back({LogLevel::MEDIUM, msg});
            if (forward) forward(LogLevel::MEDIUM, msg);
          }));
    }

    const auto t0 = std::chrono::steady_clock::now();
    int rc = -1;
    std::string exception_text;
    try {
      rc = solver.IntegrateCycle(data.cycle, false);
    } catch (const std::exception& e) {
      exception_text = e.what();
    }
    solver.Accelerator().SetCycleMap(nullptr);
    solver.SetInitialState(nullptr);
    result_.wall_time_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    // The callbacks capture locals of this call; the solver outlives it.
    solver.SetProgressCallback({});
    solver.SetMetricsCallback({});
    result_.return_code = rc;
    result_.stats = solver.GetStatistics();
    result_.health_warnings = solver.GetRunHealth().warnings;
    result_.healthy = result_.health_warnings.empty();
    result_.css_cycle = solver.GetCSSCycleIndex();
    result_.css_reached = solver.ReachedCSS();
    const auto& cycles = solver.GetLog().sys_data.cycle_index_set_;
    result_.cycles_run = cycles.empty() ? 0 : *cycles.rbegin() + 1;

    if (!exception_text.empty()) {
      result_.status = RunStatus::Failed;
      result_.message = "solver threw: " + exception_text;
    } else if (rc == 99 || cancelled || solver.IsStopRequested()) {
      result_.status = RunStatus::Cancelled;
      result_.message = "run cancelled";
    } else if (rc < 0) {
      result_.status = RunStatus::Failed;
      // The last LOW message holds the reason (checks, initialisation or the
      // failing step).
      result_.message = "run failed";
      for (auto it = messages_.rbegin(); it != messages_.rend(); ++it) {
        if (it->text.rfind("Solver failed after", 0) == 0) continue;
        result_.message = it->text;
        break;
      }
    } else if (result_.css_reached) {
      result_.status = RunStatus::ReachedCSS;
      result_.message = "cyclic steady state reached at cycle " + std::to_string(result_.css_cycle + 1);
    } else {
      result_.status = RunStatus::Completed;
      result_.message = "completed " + std::to_string(result_.cycles_run) + " cycle(s)";
    }
    if (result_.Ok() && result_.cycles_run > 0) {
      try {
        final_state_ = std::make_unique<CycleState>(
            CaptureCycleState(data, solver.GetEquations(), (start ? start->cycles : 0) + result_.cycles_run));
      } catch (const std::exception& e) {
        messages_.push_back({LogLevel::LOW, std::string("could not capture the final state: ") + e.what()});
      }
    }
    return result_;
  }

  void Simulation::RequestStop() {
    if (solver_) solver_->RequestStop();
    if (chunked_) chunked_->Stop();
  }

  bool Simulation::Start(LogLevel log_level, SolverMessageCallback on_message, const CycleState* initial_state) {
    if (IsRunning()) throw std::logic_error("a chunked run is already in progress");
    const CycleState* start = initial_state ? initial_state : initial_state_.get();
    // Copied before ResetResults, which clears final_state_ (it may be the
    // start); the copy lives as long as the run.
    std::unique_ptr<CycleState> start_copy;
    if (start) start_copy = std::make_unique<CycleState>(*start);
    ResetResults();
    chunked_start_.reset();
    chunked_start_cycles_ = 0;
    chunked_log_level_ = log_level;
    chunked_on_message_ = std::move(on_message);

    // As RunFrom: the run integrates a compiled copy of the deck.
    try {
      CompileModel();
    } catch (const std::invalid_argument& e) {
      result_.status = RunStatus::Failed;
      result_.message = e.what();
      return false;
    }
    UserData& data = model_->RunDeck();

    if (start_copy) {
      // As RunFrom: a state that does not fit is refused with the reason; one
      // on another grid or with other step times is adapted to the deck first.
      const std::string why = CycleStateIncompatibility(*start_copy, data);
      if (!why.empty()) {
        result_.status = RunStatus::Failed;
        result_.message = "the initial state does not fit the deck: " + why;
        messages_.push_back({LogLevel::LOW, result_.message});
        if (chunked_on_message_) chunked_on_message_(LogLevel::LOW, result_.message);
        return false;
      }
      if (CycleStateNeedsRemap(*start_copy, data) || CycleStateNeedsResample(*start_copy, data)) {
        std::string note;
        start_copy = std::make_unique<CycleState>(PrepareCycleState(*start_copy, data, &note));
        if (!note.empty()) {
          const std::string text = "Initial state: " + note;
          messages_.push_back({LogLevel::LOW, text});
          if (chunked_on_message_) chunked_on_message_(LogLevel::LOW, text);
        }
      }
      chunked_start_ = std::move(start_copy);
      chunked_start_cycles_ = chunked_start_->cycles;
    }

    chunked_ = std::make_unique<CoupledSolverChuncked>(data);
    chunked_->SetInitialState(chunked_start_.get());
    chunked_->SetLogLevel(log_level);
    chunked_->SetMessageCallback([this](LogLevel level, const std::string& msg) {
      messages_.push_back({level, msg});
      if (chunked_on_message_) chunked_on_message_(level, msg);
    });
    if (data.settings.acc_css.method_ == AccelerationMethod::NEWTON_KRYLOV
        || data.settings.acc_css.method_ == AccelerationMethod::NEWTON) {
      // The cycle map of a chunked run: its Newton-Krylov solve runs inside
      // one Advance call (the solve's cycles are not chunked).
      chunked_->Accelerator().SetCycleMap(std::make_shared<SimulationCycleMap>(
          data, data.settings.reltol, std::function<bool()>{},
          [this](const std::string& msg) {
            if (static_cast<int>(LogLevel::MEDIUM) > static_cast<int>(chunked_log_level_)) return;
            messages_.push_back({LogLevel::MEDIUM, msg});
            if (chunked_on_message_) chunked_on_message_(LogLevel::MEDIUM, msg);
          }));
    }
    chunked_->Start();
    const auto st = chunked_->GetStatus();
    if (st.GetStatus() == SolverStatus::FAILED) {
      result_.status = RunStatus::Failed;
      result_.message = st.GetMessage();
      return false;
    }
    result_.status = RunStatus::Running;
    return true;
  }

  RunStatus Simulation::Advance(int max_time_ms) {
    if (!chunked_) return result_.status;
    const bool was_active = chunked_->IsActive();
    if (was_active) {
      const auto t0 = std::chrono::steady_clock::now();
      chunked_->Integrate(max_time_ms);
      result_.wall_time_s += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    }
    const auto st = chunked_->GetStatus();
    const auto& cycles = chunked_->GetLog().sys_data.cycle_index_set_;
    result_.cycles_run = cycles.empty() ? 0 : *cycles.rbegin() + 1;
    result_.health_warnings = chunked_->GetRunHealth().warnings;
    result_.healthy = result_.health_warnings.empty();
    switch (st.GetStatus()) {
      case SolverStatus::IN_PROGRESS:
        result_.status = RunStatus::Running;
        break;
      case SolverStatus::COMPLETED:
        result_.status = RunStatus::Completed;
        result_.message = st.GetMessage();
        break;
      case SolverStatus::AT_CSS:
        result_.status = RunStatus::ReachedCSS;
        result_.message = st.GetMessage();
        result_.css_reached = true;
        result_.css_cycle = cycles.empty() ? -1 : *cycles.rbegin();
        break;
      case SolverStatus::FAILED:
        result_.status = RunStatus::Failed;
        result_.message = st.GetMessage();
        break;
      case SolverStatus::NOT_STARTED:
        result_.status = RunStatus::Cancelled;
        result_.message = st.GetMessage();
        break;
    }
    // The run ended in this call: keep its final state, as a blocking run does.
    if (was_active && !chunked_->IsActive()) {
      if (result_.Ok() && result_.cycles_run > 0) {
        try {
          final_state_ = std::make_unique<CycleState>(
              CaptureCycleState(model_->RunDeck(), chunked_->GetEquations(), chunked_start_cycles_ + result_.cycles_run));
        } catch (const std::exception& e) {
          messages_.push_back({LogLevel::LOW, std::string("could not capture the final state: ") + e.what()});
        }
      }
      chunked_start_.reset();
    }
    return result_.status;
  }

  void Simulation::Stop() {
    if (chunked_ && chunked_->IsActive()) {
      chunked_->Stop();
      result_.status = RunStatus::Cancelled;
      result_.message = chunked_->GetStatus().GetMessage();
    }
    if (solver_) solver_->RequestStop();
  }

  bool Simulation::IsRunning() const { return chunked_ && chunked_->IsActive(); }

  double Simulation::ProgressPercent() const {
    if (chunked_) return chunked_->GetProgressPercent();
    return result_.Ok() ? 100.0 : 0.0;
  }

  // -------------------------------------------------------------------------
  // Simulation: results
  // -------------------------------------------------------------------------

  namespace {
    const EquationLog& EmptyEquationLog() { static const EquationLog log{}; return log; }
    const BoundaryLog& EmptyBoundaryLog() { static const BoundaryLog log{}; return log; }
  }

  bool Simulation::HasResults() const { return !Log().GetSimulationLog().empty(); }

  RunLayout Simulation::RunModel() const {
    // The equation log keeps a copy of the run's domain vectors from the
    // start of the run (EquationLog::Initialise); without a solver it is the
    // empty log, whose domain is empty.
    return RunLayout(Log().GetDomain());
  }

  const Equations* Simulation::RunEquations() const {
    if (solver_) return &solver_->GetEquations();
    if (chunked_) return &chunked_->GetEquations();
    return nullptr;
  }

  const State* Simulation::LastRunState() const {
    const Equations* eq = RunEquations();
    return eq ? &eq->Run() : nullptr;
  }

  namespace {
    // The State a result reads when there is no run: no logs, no activities.
    const State& NoRunState() {
      static const State none;
      return none;
    }
  }  // namespace

  const EquationLog& Simulation::Log() const {
    if (solver_) return solver_->GetLog();
    if (chunked_) return chunked_->GetLog();
    return EmptyEquationLog();
  }

  const BoundaryLog& Simulation::Boundaries() const {
    if (solver_) return solver_->GetBoundaryLog();
    if (chunked_) return chunked_->GetBoundaryLog();
    return EmptyBoundaryLog();
  }

  std::vector<int> Simulation::Cycles() const {
    std::vector<int> out;
    for (const auto& [c, steps] : Log().GetSimulationLog()) {
      (void)steps;
      out.push_back(c);
    }
    return out;
  }

  int Simulation::LastCycle() const {
    const auto& log = Log().GetSimulationLog();
    return log.empty() ? -1 : log.rbegin()->first;
  }

  int Simulation::ResolveCycle(int cycle) const {
    const int c = cycle < 0 ? LastCycle() : cycle;
    if (c < 0) throw std::logic_error("no results: run the simulation first");
    if (Log().GetSimulationLog().find(c) == Log().GetSimulationLog().end())
      throw std::out_of_range("cycle " + std::to_string(c) + " is not in the log (logged cycles are the last " +
                              std::to_string(Log().max_cycles_to_keep_) + ")");
    return c;
  }

  std::vector<SeriesAdsorbent> Simulation::SeriesAdsorbents() const {
    std::vector<SeriesAdsorbent> out;
    if (!HasResults()) return out;
    for (const auto& [id, label] : Log().AdsorbentLabels()) {
      // Only the adsorbents packed in some cell of the bed.
      bool packed = false;
      for (const auto& cell : Log().GetDomain().cell_adsorbents)
        for (const auto& ca : cell)
          if (ca.id == id) packed = true;
      if (packed) out.push_back({id, label, Log().LogsPerAdsorbent()});
    }
    return out;
  }

  size_t Simulation::ResolveAdsorbent(const std::string& adsorbent) const {
    const auto list = SeriesAdsorbents();
    for (const auto& a : list)
      if (a.label == adsorbent) return a.id;
    if (!adsorbent.empty() && std::all_of(adsorbent.begin(), adsorbent.end(),
                                          [](unsigned char c) { return std::isdigit(c) != 0; })) {
      const size_t id = static_cast<size_t>(std::stoull(adsorbent));
      for (const auto& a : list)
        if (a.id == id) return id;
    }
    std::vector<std::string> labels;
    for (const auto& a : list) labels.push_back(a.label);
    throw std::invalid_argument("unknown adsorbent '" + adsorbent + "'. The bed holds: " +
                                (labels.empty() ? std::string("none (run the simulation first)") : Join(labels)));
  }

  std::vector<SeriesReaction> Simulation::SeriesReactions() const {
    std::vector<SeriesReaction> out;
    if (!HasResults()) return out;
    for (const auto& r : Log().Reactions())
      out.push_back({r.reaction, r.reaction_name, r.adsorbent, r.adsorbent_label,
                     ReactionRateVariableName(r.reaction_name, r.adsorbent_label)});
    return out;
  }

  SeriesReaction Simulation::ResolveReaction(const std::string& reaction, const std::string& adsorbent) const {
    const auto list = SeriesReactions();
    const bool numeric = !reaction.empty() && std::all_of(reaction.begin(), reaction.end(),
                                                          [](unsigned char c) { return std::isdigit(c) != 0; });
    std::vector<SeriesReaction> hits;
    for (const auto& r : list)
      if (r.name == reaction || (numeric && r.id == static_cast<size_t>(std::stoull(reaction)))) hits.push_back(r);
    if (!adsorbent.empty() && !hits.empty()) {
      const size_t id = ResolveAdsorbent(adsorbent);
      std::vector<SeriesReaction> on;
      for (const auto& r : hits)
        if (r.adsorbent_id == id) on.push_back(r);
      if (on.empty())
        throw std::invalid_argument("reaction '" + reaction + "' is not on adsorbent '" + adsorbent + "'");
      hits = std::move(on);
    }
    if (hits.size() == 1) return hits.front();
    std::vector<std::string> names;
    for (const auto& r : (hits.empty() ? list : hits)) names.push_back(r.name + " (" + r.adsorbent + ")");
    if (hits.empty())
      throw std::invalid_argument("unknown reaction '" + reaction + "'. The run logged: " +
                                  (names.empty() ? std::string("none (no reactions, or run the simulation first)")
                                                 : Join(names)));
    throw std::invalid_argument("reaction '" + reaction + "' is on more than one adsorbent (" + Join(names) +
                                "); pass an adsorbent");
  }

  std::vector<std::string> Simulation::Components() const { return data_->fluid.components_; }

  std::vector<std::string> Simulation::StepNames() const {
    std::vector<std::string> out;
    for (const auto& s : data_->cycle.step_list_) out.push_back(s.step_name_);
    return out;
  }

  std::vector<StreamInfo> Simulation::Streams() const {
    std::vector<StreamInfo> out;
    // Endpoints() only reads; it is non-const because its handles are mutable.
    for (const auto& h : const_cast<Cycle&>(data_->cycle).Endpoints()) {
      StreamInfo s;
      s.step = static_cast<int>(h.step_index);
      s.step_name = h.step->step_name_;
      s.name = h.log_name;
      s.endpoint_id = h.id;
      s.location = h.location;
      out.push_back(std::move(s));
    }
    return out;
  }

  std::vector<double> Simulation::Positions() const { return CellCentrePositions(Log().GetDomain()); }

  std::vector<double> Simulation::FacePositions() const { return Log().GetDomain().positions; }

  std::vector<double> Simulation::Radii() const { return CellCentreRadii(Log().GetDomain()); }

  std::vector<double> Simulation::FaceRadii() const { return Log().GetDomain().face_radius; }

  const KPIHistory& Simulation::KPIHistoryRecords() const {
    static const KPIHistory kEmpty{};
    if (solver_) return solver_->GetKPIHistory();
    if (chunked_) return chunked_->GetKPIHistory();
    return kEmpty;
  }

  std::vector<int> Simulation::KPICycles() const {
    std::vector<int> out = KPIHistoryRecords().Cycles();
    for (int c : Cycles())
      if (!KPIHistoryRecords().Has(c)) out.push_back(c);
    std::sort(out.begin(), out.end());
    return out;
  }

  std::vector<KPIRecord> Simulation::KPIs(int cycle) const {
    const auto& log = Log().GetSimulationLog();
    // A cycle the log has evicted: the record made when it completed.
    if (cycle >= 0 && log.find(cycle) == log.end() && KPIHistoryRecords().Has(cycle))
      return KPIHistoryRecords().Cycle(cycle);
    if (!HasResults()) return {};
    const int c = ResolveCycle(cycle);
    // Computed from the log with the deck's current KPI configuration.
    std::vector<KPIRecord> out = ComputeCycleKPIs(data_->kpi_config, data_->cycle.step_list_, Log(), Boundaries(), c);
    // The net CO2 removal of the deck's current emission factors.
    ApplyNetRemovalKPIs(out, *data_, Log().sys_data.adsorbent_mass, Log().sys_data.CycleTime(c));
    // The plant size of the deck's current kpi.plant.* inputs.
    ApplyPlantSizeKPIs(out, *data_, Log(), Boundaries(), c);
    return out;
  }

  std::vector<StepEndPressure> Simulation::StepEndPressures(int cycle) const {
    const auto& log = Log().GetSimulationLog();
    if (cycle >= 0 && log.find(cycle) == log.end() && KPIHistoryRecords().HasStepPressures(cycle))
      return KPIHistoryRecords().StepPressures(cycle);
    if (!HasResults()) return {};
    return ComputeStepEndPressures(data_->cycle.step_list_, Log(), Boundaries(), ResolveCycle(cycle));
  }

  std::vector<KPIRecord> Simulation::KPIs() const {
    std::vector<KPIRecord> out;
    for (int c : KPICycles()) {
      auto rows = KPIs(c);
      out.insert(out.end(), rows.begin(), rows.end());
    }
    return out;
  }

  std::vector<CSSRecord> Simulation::CSSHistory() {
    std::vector<CSSRecord> out;
    // Cycles that started from an accelerated state (a committed re-seed) are
    // left out of the distance diagnostic's window.
    static const std::set<int> kNone{};
    static const ::adsim::CSSHistory kNoCSS{};
    const std::set<int>& jumps = solver_ ? solver_->GetJumpCycles()
                               : chunked_ ? chunked_->GetJumpCycles() : kNone;
    auto started_from_jump = [&jumps](int c) { return jumps.count(c) > 0; };
    const ::adsim::CSSHistory& recorded = solver_ ? solver_->GetCSSHistory()
                               : chunked_ ? chunked_->GetCSSHistory() : kNoCSS;
    // Every cycle of the run, from the check the solver made as each completed.
    std::set<int> cycles;
    for (const auto& kv : recorded.Records()) cycles.insert(kv.first);
    for (int c : Cycles()) cycles.insert(c);
    for (int c : cycles) {
      // The check made when the cycle completed (it saw the earlier cycles the log
      // has since evicted); a cycle with no record is checked against the log.
      CSSResult r = recorded.Has(c) ? recorded.Cycle(c)
                                    : data_->settings.css.CheckCSS(Log(), c, started_from_jump);
      out.push_back({c, r.converged, r.error, r.tolerance, r.method_name, r.state_change,
                     r.state_tolerance, r.passing_cycles, r.required_cycles, r.balance_error,
                     r.distance_estimated, r.convergence_rate, r.distance, r.distance_ratio, r.distance_note});
      // The Newton-Krylov solve made after this cycle, if any.
      const auto& newton = NewtonKrylovRecords();
      if (auto it = newton.find(c); it != newton.end()) {
        CSSRecord& rec = out.back();
        rec.newton_iterations = it->second.newton_iterations;
        rec.newton_cycles = it->second.cycles;
        rec.newton_residuals = it->second.residuals;
        rec.newton_krylov_vectors = it->second.krylov_vectors;
        rec.floquet_multiplier = it->second.floquet_multiplier;
        rec.newton_outcome = it->second.outcome;
      }
    }
    return out;
  }

  const std::map<int, NewtonKrylovRecord>& Simulation::NewtonKrylovRecords() const {
    static const std::map<int, NewtonKrylovRecord> kNone{};
    if (solver_) return solver_->Accelerator().NewtonRecords();
    if (chunked_) return chunked_->Accelerator().NewtonRecords();
    return kNone;
  }

  const RunHealthReport& Simulation::RunHealth() const {
    static const RunHealthReport kEmpty{};
    if (chunked_) return chunked_->GetRunHealth();
    if (solver_) return solver_->GetRunHealth();
    return kEmpty;
  }

  SolverProfile Simulation::LastProfile() const {
    return solver_ ? solver_->GetProfile() : SolverProfile{};
  }

  OperatingLimitsReport Simulation::OperatingLimits(int cycle) const {
    if (!HasResults()) return {};
    const int c = ResolveCycle(cycle);
    const State& state = LastRunState() ? *LastRunState() : NoRunState();
    if (!model_) return CheckOperatingLimits(*data_, Log(), c, &state);
    // The run's copy for what the run built (the layer cells, the steps);
    // the deck's own warning switches and wall design limits, so that they
    // apply without a rerun, as before (read, then restored).
    UserData& run = model_->RunDeck();
    struct Restore {
      UserData& d;
      WarningSettings warnings;
      BedWall wall;
      ~Restore() {
        d.settings.warnings_ = std::move(warnings);
        d.bed.wall_ = std::move(wall);
      }
    } restore{run, run.settings.warnings_, run.bed.wall_};
    run.settings.warnings_ = data_->settings.warnings_;
    run.bed.wall_ = data_->bed.wall_;
    return CheckOperatingLimits(run, Log(), c, &state);
  }

  WallDesignResult Simulation::WallDesign() {
    data_->EvaluateAllExpressions();
    return DesignBedWall(data_->bed);
  }

  namespace {
    // The per-adsorbent check of Series / Profile.
    void CheckPerAdsorbent(const std::string& variable, ComponentVariableType type) {
      if (!IsPerAdsorbentVariable(type))
        throw std::invalid_argument("'" + variable + "' is not logged per adsorbent; pass an adsorbent only with " +
                                    Join(PerAdsorbentVariableNames()));
    }
  }  // namespace

  namespace {
    bool IsReactionVariable(const std::string& variable) {
      const auto names = ReactionVariableNames();
      return std::find(names.begin(), names.end(), variable) != names.end();
    }
  }  // namespace

  // ---- sorbent degradation ------------------------------------------------------

  namespace {
    bool IsDegradationVariable(const std::string& variable) {
      const auto names = DegradationVariableNames();
      return std::find(names.begin(), names.end(), variable) != names.end();
    }
    constexpr const char* kDegradationRateUnit = "1/s";

    std::string AdsorbentLabel(const EquationLog& log, std::size_t id) {
      const auto it = log.AdsorbentLabels().find(id);
      return it == log.AdsorbentLabels().end() ? std::to_string(id) : it->second;
    }
  }  // namespace

  std::pair<std::size_t, std::string> Simulation::ResolveDegradationTarget(const std::string& adsorbent,
                                                                          const std::string& target) const {
    const DegradationQuadratureLayout layout = DegradationQuadratureLayout::For(*this);
    if (layout.Empty())
      throw std::invalid_argument("degradation_rate: no adsorbent in the bed has degradation mechanisms");
    const bool by_id = !adsorbent.empty();
    const std::size_t id = by_id ? ResolveAdsorbent(adsorbent) : 0;
    std::vector<const DegradationQuadratureLayout::Target*> hits;
    for (const auto& t : layout.targets)
      if ((!by_id || t.adsorbent == id) && (target.empty() || t.target == target)) hits.push_back(&t);
    if (hits.size() == 1) return {hits.front()->adsorbent, hits.front()->target};
    std::vector<std::string> names;
    for (const auto& t : layout.targets) names.push_back(AdsorbentLabel(Log(), t.adsorbent) + ": " + t.target);
    if (hits.empty())
      throw std::invalid_argument("no degradation target '" + target + "'" +
                                  (by_id ? " on adsorbent '" + adsorbent + "'" : std::string()) +
                                  ". The bed has: " + Join(names));
    throw std::invalid_argument("more than one degradation target fits (" + Join(names) +
                                "); pass the target as the component (\"*\" for the whole adsorbent) and the adsorbent");
  }

  VariableLogEntry Simulation::DegradationRateEntry(int cycle, int step, std::size_t adsorbent,
                                                    const std::string& target) const {
    const EquationLog& log = Log();
    const auto& cycle_log = log.GetSimulationLog();
    const auto cit = cycle_log.find(cycle);
    if (cit == cycle_log.end() || cit->second.find(step) == cit->second.end()) return VariableLogEntry{};
    // The rate's state as the quadrature takes it: the solid temperature
    // (the gas temperature under LTE), the bulk gas and the loadings.
    VariableLogEntry T = log.GetVariable(cycle, step, log.NonLocal() ? VariableType::SOLID_TEMPERATURE
                                                                     : VariableType::TEMPERATURE);
    if (T.times.empty()) return VariableLogEntry{};
    const VariableLogEntry P = log.GetVariable(cycle, step, VariableType::PRESSURE);
    const auto& components = RunDeck().fluid.components_;
    std::vector<VariableLogEntry> Y, Q;
    for (const auto& comp : components) {
      Y.push_back(log.GetComponentVariable(cycle, step, ComponentVariableType::MOLE_FRACTION, comp));
      Q.push_back(log.GetAdsorbentComponentVariable(cycle, step, ComponentVariableType::ADSORBED_CONCENTRATION, comp,
                                                    adsorbent));
    }
    const Adsorbent& ads = RunDeck().adsorbent_directory.Get(adsorbent);
    const AdsorptionSource& src = ads.adsorption_source_;
    const State& run_state = LastRunState() ? *LastRunState() : NoRunState();
    const std::vector<double> mass = DegradationCellMasses(RunModel(), adsorbent);

    VariableLogEntry out;
    out.cycle_index = cycle;
    out.step_index = step;
    out.times = T.times;
    out.units = "[1/s]";
    out.step_name = T.step_name;
    out.variable_name = (target == kDegradationAllComponents ? std::string() : target + " ") + "Degradation Rate (" +
                        AdsorbentLabel(log, adsorbent) + ")";
    std::map<std::string, double> y, q;
    ReactionState rs;
    rs.y = &y;
    rs.q = &q;
    rs.eos = &log.GetEquationOfState();
    rs.registry = &RunDeck().variable_registry;
    out.values.reserve(T.values.size());
    for (std::size_t t = 0; t < T.values.size(); ++t) {
      const auto& Tr = T.values[t];
      const std::size_t N = std::min(Tr.size(), mass.size());
      std::vector<double> row(Tr.size(), 0.0);
      for (std::size_t n = 1; n + 1 < N; ++n) {
        if (!(mass[n] > 0.0)) continue;
        rs.T = Tr[n];
        rs.P = t < P.values.size() && n < P.values[t].size() ? P.values[t][n] : 0.0;
        for (std::size_t k = 0; k < components.size(); ++k) {
          if (t < Y[k].values.size() && n < Y[k].values[t].size()) y[components[k]] = Y[k].values[t][n];
          if (t < Q[k].values.size() && n < Q[k].values[t].size()) q[components[k]] = Q[k].values[t][n];
        }
        row[n] = ads.degradation_.Rate(target, rs, src.Activity(run_state, adsorbent, target, static_cast<int>(n)));
      }
      out.values.push_back(std::move(row));
    }
    return out;
  }

  DegradationCycleResult Simulation::Degradation(int cycle) const {
    DegradationCycleResult result;
    const int c = ResolveCycle(cycle);
    result.cycle = c;
    const DegradationQuadratureLayout layout = DegradationQuadratureLayout::For(*this);
    if (layout.Empty()) return result;
    const int n_steps = static_cast<int>(RunDeck().cycle.step_list_.size());
    const int N = layout.n_cells;

    // Each step's degradation block (the step's own integrals: the
    // quadratures restart at zero in every step).
    std::vector<const std::vector<double>*> blocks(n_steps, nullptr);
    for (int s = 0; s < n_steps; ++s) {
      const StepBalance* b = Boundaries().GetStepBalance(c, s);
      if (b && static_cast<int>(b->degradation.size()) == layout.Size()) blocks[s] = &b->degradation;
    }
    const auto& cycle_log = Log().GetSimulationLog().at(c);
    double cycle_start = 0.0;
    for (const auto& [step, step_log] : cycle_log) {
      (void)step;
      if (!step_log.step_data.times.empty()) {
        cycle_start = step_log.step_data.times.front();
        break;
      }
    }

    for (const auto& tb : layout.targets) {
      DegradationCycleResult::Target t;
      t.adsorbent = tb.adsorbent;
      t.adsorbent_label = AdsorbentLabel(Log(), tb.adsorbent);
      t.target = tb.target;
      const Adsorbent& ads = RunDeck().adsorbent_directory.Get(tb.adsorbent);
      t.activity.assign(N, 0.0);
      const State& run_state = LastRunState() ? *LastRunState() : NoRunState();
      for (int n = 0; n < N; ++n) t.activity[n] = ads.adsorption_source_.Activity(run_state, tb.adsorbent, tb.target, n);
      t.solid_mass = DegradationCellMasses(RunModel(), tb.adsorbent);
      t.solid_mass.resize(N, 0.0);
      double total_mass = 0.0;
      for (double m : t.solid_mass) total_mass += m;
      t.loss_per_cell.assign(N, 0.0);
      t.loss_by_step.assign(n_steps, std::vector<double>(N, 0.0));
      t.mean_loss_by_step.assign(n_steps, 0.0);
      t.valid = total_mass > 0.0;
      for (int s = 0; s < n_steps; ++s) {
        if (!blocks[s]) {
          t.valid = false;
          continue;
        }
        double mean = 0.0;
        for (int n = 0; n < N; ++n) {
          const double v = (*blocks[s])[tb.offset + n];
          t.loss_by_step[s][n] = v;
          t.loss_per_cell[n] += v;
          if (total_mass > 0.0) mean += t.solid_mass[n] / total_mass * v;
        }
        t.mean_loss_by_step[s] = mean;
      }
      for (int n = 0; n < N; ++n)
        if (total_mass > 0.0) t.mean_loss += t.solid_mass[n] / total_mass * t.loss_per_cell[n];

      // The mechanisms of this target, by name (made unique within the adsorbent).
      for (const auto& mb : layout.mechanisms) {
        if (mb.adsorbent != tb.adsorbent || mb.target != tb.target) continue;
        int same_name = 0;
        for (const auto& other : layout.mechanisms)
          if (other.adsorbent == mb.adsorbent && other.name == mb.name) ++same_name;
        const std::string key = same_name > 1 ? mb.name + " #" + std::to_string(mb.mechanism_id) : mb.name;
        double loss = 0.0;
        for (int s = 0; s < n_steps; ++s)
          if (blocks[s]) loss += (*blocks[s])[mb.offset];
        t.loss_by_mechanism[key] = loss;
      }

      // The peak of the logged rate.
      for (const auto& [step, step_log] : cycle_log) {
        (void)step_log;
        const VariableLogEntry e = DegradationRateEntry(c, step, tb.adsorbent, tb.target);
        for (std::size_t r = 0; r < e.values.size() && r < e.times.size(); ++r) {
          const auto& row = e.values[r];
          for (std::size_t n = 0; n < row.size() && n < t.solid_mass.size(); ++n) {
            if (!(t.solid_mass[n] > 0.0) || !std::isfinite(row[n])) continue;
            if (t.peak_cell < 0 || row[n] > t.peak_rate) {
              t.peak_rate = row[n];
              t.peak_cell = static_cast<int>(n);
              t.peak_step = step;
              t.peak_time = e.times[r] - cycle_start;
            }
          }
        }
      }
      result.targets.push_back(std::move(t));
    }
    return result;
  }

  std::vector<DegradationCycleResult> Simulation::DegradationCycles() const {
    std::vector<DegradationCycleResult> out;
    for (int c : Cycles()) out.push_back(Degradation(c));
    return out;
  }

  namespace {
    // A cell variable's series over one cycle from its per-step log entries
    // (ghost cells hold 0): the packed end cells at the bed ends, linear
    // between cell centres inside, clamped to the end cells. Appends to ts.
    void CellVariableSeries(const EquationLog& log, int c, SeriesLocation where, double z,
                            const std::function<VariableLogEntry(int)>& entry, TimeSeries& ts) {
      // A cell variable (ghost cells hold 0): the packed end cells at the bed
      // ends, linear between cell centres inside, clamped to the end cells.
      const DomainVectors& domain = log.GetDomain();
      const std::vector<double> centres = CellCentrePositions(domain);
      size_t first = 1, last = centres.size();
      if (!domain.bed_cell_indices.empty()) {
        first = static_cast<size_t>(std::max(1, domain.bed_cell_indices.front()));
        last = static_cast<size_t>(std::max(1, domain.bed_cell_indices.back()));
      }
      const auto& cycle_log = log.GetSimulationLog().at(c);
      // Logged times are absolute: re-base them on the cycle's first log.
      double cycle_start = 0.0;
      for (const auto& [step, step_log] : cycle_log) {
        (void)step;
        if (!step_log.step_data.times.empty()) {
          cycle_start = step_log.step_data.times.front();
          break;
        }
      }
      for (const auto& [step, step_log] : cycle_log) {
        (void)step_log;
        const VariableLogEntry e = entry(step);
        if (e.times.empty()) continue;
        for (size_t t = 0; t < e.times.size() && t < e.values.size(); ++t) {
          const auto& row = e.values[t];
          double v = std::numeric_limits<double>::quiet_NaN();
          if (row.size() == centres.size() + 2 && !centres.empty()) {
            if (where == SeriesLocation::Bottom) {
              v = row[first];
            } else if (where == SeriesLocation::Top) {
              v = row[last];
            } else if (z <= centres.front()) {
              v = row[1];
            } else if (z >= centres.back()) {
              v = row[centres.size()];
            } else {
              const size_t k = static_cast<size_t>(std::upper_bound(centres.begin(), centres.end(), z) -
                                                   centres.begin());  // centres[k-1] < z <= centres[k]
              const double w = (z - centres[k - 1]) / (centres[k] - centres[k - 1]);
              v = row[k] * (1.0 - w) + row[k + 1] * w;
            }
          }
          ts.time.push_back(e.times[t] - cycle_start);
          ts.values.push_back(v);
        }
      }
    }
  }  // namespace

  TimeSeries Simulation::Series(const std::string& variable, const std::string& component,
                                SeriesLocation where, double z, int cycle, const std::string& adsorbent,
                                const std::string& reaction) const {
    const int c = ResolveCycle(cycle);
    if (!reaction.empty() && !IsReactionVariable(variable))
      throw std::invalid_argument("'" + variable + "' is not a reaction variable; pass a reaction only with " +
                                  Join(ReactionVariableNames()));
    if (IsReactionVariable(variable)) {
      if (reaction.empty())
        throw std::invalid_argument("'" + variable + "' is a reaction variable; pass a reaction");
      if (!component.empty())
        throw std::invalid_argument("'" + variable + "' is a reaction variable; do not pass a component");
      const SeriesReaction r = ResolveReaction(reaction, adsorbent);
      TimeSeries ts;
      ts.variable = variable;
      ts.reaction = r.name;
      ts.adsorbent = r.adsorbent;
      ts.unit = StripBrackets(kReactionRateUnits);
      CellVariableSeries(Log(), c, where, z, [&](int step) { return Log().GetReactionRate(c, step, r.adsorbent_id, r.id); },
                         ts);
      return ts;
    }
    if (IsDegradationVariable(variable)) {
      const auto resolved = ResolveDegradationTarget(adsorbent, component);
      const std::size_t id = resolved.first;
      const std::string target = resolved.second;
      TimeSeries ts;
      ts.variable = variable;
      ts.component = target;
      ts.adsorbent = AdsorbentLabel(Log(), id);
      ts.unit = kDegradationRateUnit;
      CellVariableSeries(Log(), c, where, z, [&](int step) { return DegradationRateEntry(c, step, id, target); }, ts);
      return ts;
    }
    const ParamSpatialLoc loc = where == SeriesLocation::Top      ? ParamSpatialLoc::Top
                              : where == SeriesLocation::Bottom   ? ParamSpatialLoc::Bottom
                                                                  : ParamSpatialLoc::Position;
    TimeSeries ts;
    ts.variable = variable;
    ts.component = component;
    // The bed-end pressure, temperature and mole fraction are the endpoint
    // logs (what StreamSeries returns), not ghost-cell values.
    const BedBoundarySources sources{&Boundaries(), &RunDeck().cycle.step_list_};
    if (auto bulk = Lookup(kBulk, variable)) {
      if (!component.empty())
        throw std::invalid_argument("'" + variable + "' is a bulk variable; do not pass a component");
      if (!adsorbent.empty())
        throw std::invalid_argument("'" + variable + "' is a bulk variable; do not pass an adsorbent");
      ExtractBulkTimeSeries(Log(), *bulk, loc, z, ts.time, ts.values, c, sources);
      ts.unit = StripBrackets(GetVariableUnits(*bulk));
    } else if (auto comp = Lookup(kComponent, variable)) {
      if (component.empty())
        throw std::invalid_argument("'" + variable + "' is a component variable; pass a component");
      if (adsorbent.empty()) {
        ExtractComponentTimeSeries(Log(), *comp, component, loc, z, ts.time, ts.values, c, sources);
      } else {
        CheckPerAdsorbent(variable, *comp);
        const size_t id = ResolveAdsorbent(adsorbent);
        ExtractBedTimeSeries(Log(), BedVariable::AdsorbentComponent(*comp, component, id), loc, z, ts.time,
                             ts.values, c, sources);
        ts.adsorbent = Log().AdsorbentLabels().at(id);
      }
      ts.unit = StripBrackets(GetComponentVariableUnits(*comp));
    } else {
      throw std::invalid_argument("unknown variable '" + variable + "'. Bulk: " + Join(BulkVariableNames()) +
                                  ". Component: " + Join(ComponentVariableNames()) +
                                  ". Per reaction: " + Join(ReactionVariableNames()) +
                                  ". Per degraded adsorbent: " + Join(DegradationVariableNames()));
    }
    return ts;
  }

  AxialProfile Simulation::Profile(const std::string& variable, const std::string& component,
                                   int cycle, int step, const std::string& adsorbent,
                                   const std::string& reaction) const {
    const int c = ResolveCycle(cycle);
    VariableLogEntry e;
    AxialProfile p;
    if (!reaction.empty() && !IsReactionVariable(variable))
      throw std::invalid_argument("'" + variable + "' is not a reaction variable; pass a reaction only with " +
                                  Join(ReactionVariableNames()));
    if (IsReactionVariable(variable)) {
      if (reaction.empty())
        throw std::invalid_argument("'" + variable + "' is a reaction variable; pass a reaction");
      if (!component.empty())
        throw std::invalid_argument("'" + variable + "' is a reaction variable; do not pass a component");
      const SeriesReaction r = ResolveReaction(reaction, adsorbent);
      e = Log().GetReactionRate(c, step, r.adsorbent_id, r.id);
      p.unit = StripBrackets(kReactionRateUnits);
      p.reaction = r.name;
      p.adsorbent = r.adsorbent;
    } else if (IsDegradationVariable(variable)) {
      const auto resolved = ResolveDegradationTarget(adsorbent, component);
      const std::size_t id = resolved.first;
      const std::string target = resolved.second;
      e = DegradationRateEntry(c, step, id, target);
      p.unit = kDegradationRateUnit;
      p.component = target;
      p.adsorbent = AdsorbentLabel(Log(), id);
    } else if (auto bulk = Lookup(kBulk, variable)) {
      if (!component.empty())
        throw std::invalid_argument("'" + variable + "' is a bulk variable; do not pass a component");
      if (!adsorbent.empty())
        throw std::invalid_argument("'" + variable + "' is a bulk variable; do not pass an adsorbent");
      e = Log().GetVariable(c, step, *bulk);
      p.unit = StripBrackets(GetVariableUnits(*bulk));
    } else if (auto comp = Lookup(kComponent, variable)) {
      if (component.empty())
        throw std::invalid_argument("'" + variable + "' is a component variable; pass a component");
      if (adsorbent.empty()) {
        e = Log().GetComponentVariable(c, step, *comp, component);
      } else {
        CheckPerAdsorbent(variable, *comp);
        const size_t id = ResolveAdsorbent(adsorbent);
        e = Log().GetAdsorbentComponentVariable(c, step, *comp, component, id);
        p.adsorbent = Log().AdsorbentLabels().at(id);
      }
      p.unit = StripBrackets(GetComponentVariableUnits(*comp));
    } else {
      throw std::invalid_argument("unknown variable '" + variable + "'. Bulk: " + Join(BulkVariableNames()) +
                                  ". Component: " + Join(ComponentVariableNames()) +
                                  ". Per reaction: " + Join(ReactionVariableNames()) +
                                  ". Per degraded adsorbent: " + Join(DegradationVariableNames()));
    }
    if (e.times.empty())
      throw std::out_of_range("no log data for '" + variable + "' at cycle " + std::to_string(c) + ", step " +
                              std::to_string(step));
    p.variable = variable;
    if (p.component.empty()) p.component = component;
    p.cycle = c;
    p.step = step;
    // Face variables (velocity, flow rates) at the faces; cell variables at
    // the cell centres, without the two ghost cells (index 0 and N-1 of a
    // logged row), which hold boundary-condition values, not bed values.
    const DomainVectors& domain = Log().GetDomain();
    p.faces = !e.values.empty() && IsFaceRow(domain, e.values.front().size());
    p.z = p.faces ? domain.positions : CellCentrePositions(domain);
    p.radius = p.faces ? domain.face_radius : CellCentreRadii(domain);
    const size_t first = p.faces ? 0 : 1;
    p.time = e.times;
    p.rows = e.values.size();
    p.cols = p.z.size();
    p.values.assign(p.rows * p.cols, std::numeric_limits<double>::quiet_NaN());
    for (size_t t = 0; t < p.rows; ++t) {
      const auto& row = e.values[t];
      for (size_t i = 0; i < p.cols && first + i < row.size(); ++i) p.values[t * p.cols + i] = row[first + i];
    }
    // A radial annulus has one wall temperature, the shell's at the outermost
    // bed cell; the other cells have no wall.
    if (variable == "wall_temperature" && !p.faces)
      for (size_t i = 0; i < p.cols; ++i)
        if (domain.HasNoWall(static_cast<int>(first + i)))
          for (size_t t = 0; t < p.rows; ++t) p.values[t * p.cols + i] = std::numeric_limits<double>::quiet_NaN();
    return p;
  }

  TimeSeries Simulation::StreamSeries(int step, const std::string& stream, const std::string& variable,
                                      const std::string& component, int cycle) const {
    const int c = ResolveCycle(cycle);
    BoundaryVariableData d;
    if (component.empty()) {
      auto v = Lookup(kStream, variable);
      if (!v)
        throw std::invalid_argument("unknown stream variable '" + variable + "'. Bulk: " +
                                    Join(StreamVariableNames()) + ". Per component (pass a component): " +
                                    Join(StreamComponentVariableNames()));
      d = Boundaries().GetVariableData(c, step, stream, *v);
    } else {
      auto v = Lookup(kStreamComponent, variable);
      if (!v)
        throw std::invalid_argument("unknown per-component stream variable '" + variable + "'. Expected: " +
                                    Join(StreamComponentVariableNames()));
      d = Boundaries().GetComponentVariableData(c, step, stream, *v, component);
    }
    if (d.time.empty()) {
      std::string known;
      for (const auto& s : Streams())
        if (s.step == step) known += (known.empty() ? "" : ", ") + ("'" + s.name + "'");
      throw std::out_of_range("no log data for stream '" + stream + "' on step " + std::to_string(step) +
                              " at cycle " + std::to_string(c) + " (endpoints on this step: " + known + ")");
    }
    TimeSeries ts;
    ts.variable = variable;
    ts.component = component;
    ts.unit = StripBrackets(d.units);
    ts.time = std::move(d.time);
    ts.values = std::move(d.variable_timeseries);
    return ts;
  }

  TimeSeries Simulation::EndpointSeries(size_t endpoint_id, const std::string& variable,
                                        const std::string& component, int cycle) const {
    for (const auto& s : Streams())
      if (s.endpoint_id == endpoint_id) return StreamSeries(s.step, s.name, variable, component, cycle);
    throw std::out_of_range("no endpoint with ID " + std::to_string(endpoint_id) + " in this deck");
  }

  void Simulation::SaveLogs(const std::string& directory) const { Log().SaveToFile(directory); }

}  // namespace adsim
