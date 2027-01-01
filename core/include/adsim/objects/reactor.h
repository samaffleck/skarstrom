/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// STL includes
#include <functional>
#include <string>

// adsim includes
#include "adsim/objects/reactor_equations.h"
#include "adsim/objects/porous_media.h"
#include "adsim/objects/bed_shape.h"
#include "adsim/objects/wall.h"
#include "adsim/objects/void_region.h"
#include "adsim/boundary_conditions/boundary_conditions.h"
#include "adsim/solver/initial_conditions.h"
#include "adsim/math/expression_param.h"

// Cereal includes
#include <cereal/types/string.hpp>
#include <cereal/types/memory.hpp>
#include <cereal/types/variant.hpp>
#include <cereal/access.hpp>


namespace adsim {

	// Forward declerations
	struct Fluid;

	class Bed {
	public:
		void Initialise(const AdsorbentDirectory& dir, Fluid& fluid);
		// Also verifies every layer composition id exists in `dir`.
		bool PerformChecks(const AdsorbentDirectory& dir, std::string& error_msg) const;
		int GetNumberOfCells() const;
		void RemoveComponent(const std::string& component, const AdsorbentDirectory& dir);

		// Area and hydraulic diameter of the cross-section; for a tapered bed the
		// mean area and the diameter of that area, for a radial annulus the mean
		// area over the radial depth and the inner diameter of the outer shell.
		double GetArea() const { return adsim::GetArea(shape_, GetLength()); }
		double GetHydraulicDiameter() const { return adsim::GetHydraulicDiameter(shape_, GetLength()); }

		// The radial annulus, or nullptr for a bed whose gas flows along its axis.
		const RadialAnnulusBed* RadialAnnulus() const { return std::get_if<RadialAnnulusBed>(&shape_); }
		// Height of the vessel's shell [m]: the packed length, or the height of a
		// radial annulus (whose packed length is its radial depth).
		double GetShellHeight() const { return RadialAnnulus() ? RadialAnnulus()->height.Get() : GetLength(); }
		// Index of the layer at the outer radius of a radial annulus: the one that
		// touches the shell. The bottom layer of an inward bed, the top one of an
		// outward bed.
		size_t GetOutermostLayerIndex() const {
			return RadialAnnulus() && RadialAnnulus()->Inward() ? 0 : layers_.layers_.size() - 1;
		}

		// The cross-section along the bed. z [m] is the path coordinate from the
		// bottom end of the bed (void regions not counted). Every volume and mass
		// of the bed goes through these, so that they agree with the cells.
		//
		// True when the shape has one area over its length: every shape but the
		// tapered one (also when its two diameters are equal) and the radial
		// annulus.
		bool HasUniformArea() const {
			return !area_profile_ && !std::holds_alternative<TaperedBed>(shape_) && !RadialAnnulus();
		}
		// Area of the cross-section at z [m2].
		double GetAreaAt(double z) const;
		// Mean area between z0 and z1 [m2] by Simpson's rule: exact for an area
		// up to third order in z (a cone, an annulus crossed radially), and
		// exactly the area where it is constant.
		double GetMeanArea(double z0, double z1) const;
		// Mean area of layer `index` [m2]: the volume of its cells over its length.
		double GetLayerMeanArea(size_t index) const;
		// The z of the bottom end of layer `index` [m].
		double GetLayerStart(size_t index) const;
		// Length of the packed bed, the sum of its layers [m].
		double GetLength() const { return GetLayerStart(layers_.layers_.size()); }
		// Volume of the packed bed, the sum of its cells [m3].
		double GetPackedVolume() const;

		// Cell-index helpers. Indices refer to positions in the global cell
		// array (size = GetNumberOfCells()). Returns -1 when the corresponding
		// void is disabled.
		int GetBottomVoidCellIndex() const { return bottom_void_.enabled_ ? 1 : -1; }
		int GetTopVoidCellIndex() const {
			return top_void_.enabled_ ? GetNumberOfCells() - 2 : -1;
		}
		// First and last bed (porous-media) cell indices. Excludes ghosts and
		// voids.
		int GetFirstBedCellIndex() const { return 1 + (bottom_void_.enabled_ ? 1 : 0); }
		int GetLastBedCellIndex() const {
			return GetNumberOfCells() - 2 - (top_void_.enabled_ ? 1 : 0);
		}

		// Returns the VoidRegion at the given global cell index, or nullptr if
		// the cell is not a void cell.
		const VoidRegion* VoidRegionAt(int cell_idx) const {
			if (bottom_void_.enabled_ && cell_idx == GetBottomVoidCellIndex()) return &bottom_void_;
			if (top_void_.enabled_    && cell_idx == GetTopVoidCellIndex())    return &top_void_;
			return nullptr;
		}

		BedShape shape_ = CylinderBed{ExpressionParam{0.1}};
		ReactorEquations equations_{};
		BedWall wall_{};
		AdsorbentLayers layers_;
		ExpressionParam ambient_temperature_{293.0};
		VoidRegion bottom_void_{};
		VoidRegion top_void_{};

		// VERIFICATION HOOK -- not a modelling feature: an area A(z) [m2] in
		// place of the area of shape_. The cross-section keeps its
		// form, so the hydraulic diameter scales with the square root of the
		// area. Unserialised, and not reachable from a deck, the parameter
		// registry or Python. Empty (the default): the area of shape_. A
		// function that returns a constant sends the bed through the code of a
		// varying area. Not for a bed with a structured layer: a straight
		// channel has one cross-section (DomainVectors::Initialise throws).
		std::function<double(double z)> area_profile_;

		void EvaluateExpressions(const EvalContext& ctx) {
			ambient_temperature_.Evaluate(ctx);
			EvaluateBedShapeExpressions(shape_, ctx);
			wall_.EvaluateExpressions(ctx);
			equations_.EvaluateExpressions(ctx);
			bottom_void_.EvaluateExpressions(ctx);
			top_void_.EvaluateExpressions(ctx);
			for (auto& layer : layers_.layers_) {
				layer.EvaluateExpressions(ctx);
			}
		}

	private:
		friend class cereal::access;
		// Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
		// deck field goes to the parameter registry and the version 2 layout, not here.
		template <class Archive>
		void serialize(Archive& ar, std::uint32_t const version) {
			ar(
				cereal::make_nvp("Shape", shape_),
				cereal::make_nvp("Wall", wall_),
				cereal::make_nvp("Layers", layers_),
				cereal::make_nvp("Equations", equations_),
				cereal::make_nvp("Ambient_Temperature", ambient_temperature_)
			);
			if (version >= 4) {
				ar(
					cereal::make_nvp("Bottom_Void", bottom_void_),
					cereal::make_nvp("Top_Void", top_void_)
				);
			}
		}
	};

  // Free functions
  inline double GetAdsorbentMass(const MixedAdsorbentLayer& layer, const AdsorbentDirectory& dir, double area) {
    const double length = layer.domain_.length;
    const double volume = length * area;
    const double bulk_density = layer.GetBulkDensity(dir);
    const double mass = volume * bulk_density;
    return mass;
  }

  inline double Bed::GetAreaAt(double z) const {
    if (area_profile_) return area_profile_(z);
    if (const auto* taper = std::get_if<TaperedBed>(&shape_)) return taper->GetAreaAt(z / GetLength());
    if (const auto* annulus = RadialAnnulus()) return annulus->GetAreaAt(z, GetLength());
    return GetArea();
  }

  inline double Bed::GetPackedVolume() const {
    double volume = 0.0;
    for (size_t i = 0; i < layers_.layers_.size(); ++i)
      volume += layers_.layers_[i].domain_.length.Get() * GetLayerMeanArea(i);
    return volume;
  }

  inline double Bed::GetMeanArea(double z0, double z1) const {
    if (HasUniformArea()) return GetArea();
    const double mid = GetAreaAt(0.5 * (z0 + z1));
    return mid + (GetAreaAt(z0) - 2.0 * mid + GetAreaAt(z1)) / 6.0;
  }

  inline double Bed::GetLayerStart(size_t index) const {
    double z = 0.0;
    for (size_t i = 0; i < index; ++i) z += layers_.layers_[i].domain_.length.Get();
    return z;
  }

  inline double Bed::GetLayerMeanArea(size_t index) const {
    if (HasUniformArea()) return GetArea();
    const Domain& domain = layers_.layers_[index].domain_;
    const double z0 = GetLayerStart(index), dz = domain.GetCellWidth();
    // The mean over the cells, as the first cell plus the mean difference, so
    // that a constant area comes back exactly.
    const double first = GetMeanArea(z0, z0 + dz);
    double difference = 0.0;
    for (int k = 1; k < domain.n_cells; ++k) difference += GetMeanArea(z0 + k * dz, z0 + (k + 1) * dz) - first;
    return first + difference / domain.n_cells;
  }

  inline double GetAdsorbentMass(const Bed& bed, const AdsorbentDirectory& dir) {
    double mass = 0.0;

    for (size_t i = 0; i < bed.layers_.layers_.size(); ++i) {
      mass += GetAdsorbentMass(bed.layers_.layers_[i], dir, bed.GetLayerMeanArea(i));
    }

    return mass;
  }

} // end adsim namespace

// Class versions live next to the inline serialize templates: every
// translation unit that saves or loads a deck must see the same numbers.
CEREAL_CLASS_VERSION(adsim::Bed, 4);
