/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The former coefficient class (mass_transfer_legacy.h) that gives the same
// coefficient as a generic model. No generic model equals the classes
// macropore, macropore_knudsen and haynes, which had no capacity factor: the
// presets with those names take the isotherm slope, which only the version-1
// series class has.

#pragma once

#include "adsim/equations/mass_transfer_model.h"

namespace adsim::test {

inline MassTransferCoefficientType FormerKind(const MassTransferCoefficientSeriesResistance& g) {
  using T = MassTransferCoefficientType;
  const T t = g.PresetType();
  return t == T::MACROPORE || t == T::MACROPORE_KNUDSEN || t == T::HAYNES_1973 ? T::SERIES_RESISTANCE : t;
}

inline MassTransferCoefficientType FormerKind(const IMassTransferCoefficientModel* m) {
  return FormerKind(dynamic_cast<const MassTransferCoefficientSeriesResistance&>(*m));
}

}  // namespace adsim::test
