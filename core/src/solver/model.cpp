/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "adsim/solver/model.h"

#include <stdexcept>

namespace adsim {

  std::shared_ptr<const Model> Model::Compile(const UserData& deck) {
    std::shared_ptr<Model> model(new Model());
    model->Build(deck, nullptr);
    return model;
  }

  std::shared_ptr<const Model> Model::Compile(const UserData& deck, const ModelOptions& options) {
    std::shared_ptr<Model> model(new Model());
    model->Build(deck, &options);
    return model;
  }

  void Model::Build(const UserData& deck, const ModelOptions* options) {
    deck_ = std::make_unique<UserData>(deck.Clone());
    UserData& d = *deck_;
    if (options) d.model_options_ = *options;

    std::string err;
    if (!d.EvaluateAllExpressions(err)) throw std::invalid_argument("Expression evaluation failed: " + err);

    // The checks first: Initialise assumes a valid deck (every layer's
    // adsorbents exist, the fluid has components). An invalid deck compiles
    // without its caches, and the run reports the failure as before.
    if (!d.PerformChecks(check_error_)) {
      if (check_error_.empty()) check_error_ = "the deck checks failed";
      return;
    }
    check_error_.clear();

    // The deck-side half of UserData::Initialise: the fix-ups (seeded
    // isotherms, rate models, heats of adsorption and heat capacities) and
    // the caches. The run repeats them (they are idempotent) when it builds
    // its equations.
    ApplyDeckFixUps(d);
    d.fluid.Initialise(d.ic);
    d.bed.Initialise(d.adsorbent_directory, d.fluid);
    number_of_cells_ = d.bed.GetNumberOfCells();
    layer_cells_.clear();
    for (const auto& layer : d.bed.layers_.layers_)
      layer_cells_.push_back({layer.domain_.start_index, layer.domain_.end_index});
  }

}  // namespace adsim
