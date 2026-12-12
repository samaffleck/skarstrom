/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// STL includes
#include <vector>
#include <string>
#include <unordered_map>


namespace adsim {

	// Defined once in outlet_conditions.cpp (not `inline`: an inline function
	// would need a definition in every translation unit that uses it).
	double InterpolateTimeSeries(const std::vector<double>& times, const std::vector<double>& values, double time);

} // end adsim namespace
