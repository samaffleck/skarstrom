/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// The layout of the last run (Simulation::RunModel): the cells of the column
// the run integrated and its domain vectors (cell geometry, the per-cell
// packing and the void cells), read after the run without going through the
// deck. The view is served by the run's solver, not by UserData, so it stays
// the layout of that run when the deck is edited or replaced (SetData) after
// it, and it does not depend on where the solver keeps its equations.

#include <cstddef>
#include <vector>

#include "adsim/objects/domain.h"

namespace adsim {

  class RunLayout {
  public:
    // An empty layout: no run, or a run that stopped before its layout was built.
    RunLayout() = default;
    explicit RunLayout(const DomainVectors& domain) : domain_(domain.volume.empty() ? nullptr : &domain) {}

    bool Empty() const { return domain_ == nullptr; }

    // Cells of the column, the two ghost cells included (the size of a cell
    // field of the run); 0 when empty.
    int NumberOfCells() const { return domain_ ? static_cast<int>(domain_->volume.size()) : 0; }

    // The run's domain vectors (empty vectors when the layout is empty). Every
    // entry is fixed for the whole run except energy_source_power, which the
    // run sets per step: do not read it here (use the step's energy sources).
    const DomainVectors& Domain() const { return domain_ ? *domain_ : EmptyDomain(); }

    // The adsorbents packed in each cell (empty in ghost and void cells).
    const std::vector<std::vector<DomainVectors::CellAdsorbent>>& CellAdsorbents() const {
      return Domain().cell_adsorbents;
    }
    bool IsVoidCell(std::size_t cell) const { return Domain().IsVoidCell(cell); }

  private:
    static const DomainVectors& EmptyDomain() {
      static const DomainVectors empty{};
      return empty;
    }

    // Owned by the run's solver (its equation log); valid until the next run
    // or Load.
    const DomainVectors* domain_ = nullptr;
  };

}  // namespace adsim
