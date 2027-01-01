/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// STL includes
#include <cassert>
#include <cmath>
#include <type_traits>
#include <variant>

// Cereal includes
#include <cereal/access.hpp>

// Adsim includes
#include "adsim/math/constants.h"
#include "adsim/math/expression_param.h"


namespace adsim {

  struct CylinderBed {
    ExpressionParam diameter{0.1}; // [m]

    double GetArea() const {
      assert(diameter.Get() > 0.0);
      return ((constants::kPI / 4.0) * diameter.Get() * diameter.Get());
    }

    double GetHydraulicDiameter() const {
      return diameter.Get();
    }

    void EvaluateExpressions(const EvalContext& ctx) {
      diameter.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("Diameter", diameter));
    }
  };

  struct SquareBed {
    ExpressionParam width{0.1}; // [m]

    double GetArea() const {
      assert(width.Get() > 0.0);
      return (width.Get() * width.Get());
    }

    double GetHydraulicDiameter() const {
      return width.Get(); // 4*A/P = 4*w^2/(4w) = w
    }

    void EvaluateExpressions(const EvalContext& ctx) {
      width.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("Width", width));
    }
  };

  struct RectangularBed {
    ExpressionParam width{0.1};  // [m]
    ExpressionParam length{0.1}; // [m]

    double GetArea() const {
      assert(width.Get() > 0.0);
      assert(length.Get() > 0.0);
      return (width.Get() * length.Get());
    }

    double GetHydraulicDiameter() const {
      const double w = width.Get();
      const double l = length.Get();
      return 2.0 * w * l / (w + l); // 4*A/P
    }

    void EvaluateExpressions(const EvalContext& ctx) {
      width.Evaluate(ctx);
      length.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(
        cereal::make_nvp("Width", width),
        cereal::make_nvp("Length", length)
      );
    }
  };

  // A circular cone: the diameter is linear in the height, from the bottom end
  // to the top end of the packed bed (all its layers; void regions not
  // counted). Bed::GetAreaAt gives the cross-section along it.
  struct TaperedBed {
    ExpressionParam bottom_diameter{0.1}; // [m]
    ExpressionParam top_diameter{0.1};    // [m]

    // At the fraction x of the bed length, from 0 (bottom) to 1 (top) [m].
    double GetDiameterAt(double x) const {
      return bottom_diameter.Get() + (top_diameter.Get() - bottom_diameter.Get()) * x;
    }

    double GetAreaAt(double x) const {
      const double d = GetDiameterAt(x);
      return (constants::kPI / 4.0) * d * d;
    }

    // Mean over the length: the volume of the frustum over its height.
    double GetArea() const {
      const double b = bottom_diameter.Get(), t = top_diameter.Get();
      assert(b > 0.0 && t > 0.0);
      return (constants::kPI / 12.0) * (b * b + b * t + t * t);
    }

    // The diameter of the mean area.
    double GetHydraulicDiameter() const {
      return std::sqrt(4.0 * GetArea() / constants::kPI);
    }

    void EvaluateExpressions(const EvalContext& ctx) {
      bottom_diameter.Evaluate(ctx);
      top_diameter.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // The variant of the version 1 archive needs it. No version 1 file has
    // this shape.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(
        cereal::make_nvp("Bottom_Diameter", bottom_diameter),
        cereal::make_nvp("Top_Diameter", top_diameter)
      );
    }
  };

  // The direction from the bottom end to the top end of a radial bed, which is
  // the direction of a positive velocity. It says which end is at the outer
  // radius; the direction of the gas in a step comes from its two ends, as in
  // every bed.
  enum class RadialFlowDirection { Inward, Outward };

  // A radial-flow bed: the packing fills the annulus between the inner radius
  // and the outer one, and the gas crosses it radially over the whole height.
  // The layers are rings, so the sum L of their lengths is the radial depth and
  // the outer radius is inner_radius + L. Hence every function takes L. The
  // wall of this bed is the outer shell, of inner radius r_o and height H.
  struct RadialAnnulusBed {
    ExpressionParam inner_radius{0.1}; // [m]
    ExpressionParam height{1.0};       // [m] the packed height
    RadialFlowDirection flow_direction = RadialFlowDirection::Inward;

    bool Inward() const { return flow_direction == RadialFlowDirection::Inward; }

    double GetOuterRadius(double bed_length) const { return inner_radius.Get() + bed_length; }

    // At the distance z from the bottom end [m].
    double GetRadiusAt(double z, double bed_length) const {
      return Inward() ? GetOuterRadius(bed_length) - z : inner_radius.Get() + z;
    }

    double GetAreaAt(double z, double bed_length) const {
      return 2.0 * constants::kPI * GetRadiusAt(z, bed_length) * height.Get();
    }

    // Mean over the radial depth: pi (r_o^2 - r_i^2) H / L.
    double GetArea(double bed_length) const {
      return constants::kPI * (2.0 * inner_radius.Get() + bed_length) * height.Get();
    }

    void EvaluateExpressions(const EvalContext& ctx) {
      inner_radius.Evaluate(ctx);
      height.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // The variant of the version 1 archive needs it. No version 1 file has
    // this shape.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(
        cereal::make_nvp("Inner_Radius", inner_radius),
        cereal::make_nvp("Height", height),
        cereal::make_nvp("Flow_Direction", flow_direction)
      );
    }
  };

  // build::BedShapeKinds() has the same order: the index is the kind. A new
  // shape goes at the end.
  using BedShape = std::variant<CylinderBed, SquareBed, RectangularBed, TaperedBed, RadialAnnulusBed>;

  // `bed_length` is the sum of the layer lengths; only the radial annulus reads
  // it (Bed::GetArea and Bed::GetHydraulicDiameter give it).
  inline double GetArea(const BedShape& shape, double bed_length) {
    if (const auto* annulus = std::get_if<RadialAnnulusBed>(&shape)) return annulus->GetArea(bed_length);
    return std::visit([](const auto& s) -> double {
      if constexpr (std::is_same_v<std::decay_t<decltype(s)>, RadialAnnulusBed>) return 0.0;  // above
      else return s.GetArea();
    }, shape);
  }

  // The hydraulic diameter of the cross-section, which for these shapes is the
  // inner diameter d_i of the wall. A radial annulus: the inner diameter of
  // its outer shell, 2 r_o.
  inline double GetHydraulicDiameter(const BedShape& shape, double bed_length) {
    if (const auto* annulus = std::get_if<RadialAnnulusBed>(&shape)) return 2.0 * annulus->GetOuterRadius(bed_length);
    return std::visit([](const auto& s) -> double {
      if constexpr (std::is_same_v<std::decay_t<decltype(s)>, RadialAnnulusBed>) return 0.0;  // above
      else return s.GetHydraulicDiameter();
    }, shape);
  }

  inline void EvaluateBedShapeExpressions(BedShape& shape, const EvalContext& ctx) {
    std::visit([&](auto& s) { s.EvaluateExpressions(ctx); }, shape);
  }

} // end adsim namespace
