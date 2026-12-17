/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Model: what a run integrates, compiled from a deck.
//
//   std::shared_ptr<const Model> model = Model::Compile(deck);
//   CoupledSolver solver(model->RunDeck());
//
// Compile copies the deck (UserData::Clone) and prepares THE COPY for a run:
// it evaluates every expression, runs the deck checks and, when they pass,
// the Initialise fix-ups (ApplyDeckFixUps) and the caches the run reads (the
// layer cells, the fluid's molar masses and heat capacities, the binary
// diffusion table). The deck passed in is never written, so a run on the
// model leaves the user's document as it was.
//
// The run keeps its run data in the solver's State (solver/state.h): the
// endpoint histories and summaries, the ramp start values, the degradation
// activities and the IAST and reaction warm starts. It still writes some
// working data into the deck objects it reads (the per-cell values of
// run-time expressions and per-step caches): RunDeck() gives the run that
// copy.
// Results that depend on the run (operating limits, degradation, the series
// of the bed) read Deck() of the run's model.

#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "adsim/objects/model_options.h"
#include "adsim/objects/user_data.h"

namespace adsim {

  // Overrides of deck values for one run. The run reads them instead of the
  // deck's value and never writes the deck (CoupledSolver::SetOverrides).
  struct RunOverrides {
    std::optional<int> cycles;      // in place of Cycle::number_of_cycles_
    std::optional<int> min_cycles;  // in place of CyclicSteadyState::min_cycles_
    std::optional<double> reltol;   // in place of IDASettings::reltol
  };

  class Model {
  public:
    // Compiles `deck` with its own ModelOptions (UserData::model_options_).
    // Throws std::invalid_argument("Expression evaluation failed: ...") when
    // an expression of the copy does not evaluate. A deck that fails its
    // checks still compiles (CheckError() says why); the solver reports the
    // same failure when it runs.
    static std::shared_ptr<const Model> Compile(const UserData& deck);
    // As above, with `options` in place of the deck's ModelOptions.
    static std::shared_ptr<const Model> Compile(const UserData& deck, const ModelOptions& options);

    Model(const Model&) = delete;
    Model& operator=(const Model&) = delete;

    // The evaluated copy of the deck.
    const UserData& Deck() const { return *deck_; }
    const ModelOptions& Options() const { return deck_->model_options_; }

    // Empty when the deck passed its checks (UserData::PerformChecks) at
    // compile time; otherwise their message, and the caches below are empty.
    const std::string& CheckError() const { return check_error_; }
    bool Checked() const { return check_error_.empty(); }

    // The cells of each layer, in bed order (Domain::start_index / end_index:
    // absolute cell indices, ghost and void cells counted).
    struct LayerCells {
      int start = 0;
      int end = -1;
    };
    const std::vector<LayerCells>& Layers() const { return layer_cells_; }
    // Cells of the column, ghost and void cells included (0 when unchecked).
    int NumberOfCells() const { return number_of_cells_; }

    // TRANSITIONAL. The copy the solver integrates: a run still writes some
    // working data (per-cell expression values, per-step caches) into the
    // deck objects it reads; its run data is in the solver's State. Only the
    // run of this model may use it, and one run at a time.
    UserData& RunDeck() const { return *deck_; }

  private:
    Model() = default;
    void Build(const UserData& deck, const ModelOptions* options);

    std::unique_ptr<UserData> deck_;
    std::string check_error_;
    std::vector<LayerCells> layer_cells_;
    int number_of_cells_ = 0;
  };

}  // namespace adsim
