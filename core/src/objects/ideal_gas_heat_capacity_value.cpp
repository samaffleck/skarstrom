/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Compiled without floating-point contraction and without the precompiled
// header (core/CMakeLists.txt): see Fluid::DeckIdealGasHeatCapacity.
#include "adsim/objects/fluid.h"
#include "adsim/math/constants.h"

namespace adsim {

  double Fluid::DeckIdealGasHeatCapacity(const NasaPolynomial& p, double T) {
    const double Tc = T < p.t_min ? p.t_min : (T > p.t_max ? p.t_max : T);
    const auto& a = p.a;
    return constants::kIdealGasConstant * (a[0] + Tc * (a[1] + Tc * (a[2] + Tc * (a[3] + Tc * a[4]))));
  }

}  // namespace adsim
