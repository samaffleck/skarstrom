/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Cereal includes
#include <cereal/access.hpp>

// STL includes
#include <cassert>
#include <map>

// Adsim includes
#include "adsim/math/constants.h"
#include "adsim/math/expression_param.h"


namespace adsim {

  const double PI = adsim::constants::kPI;
  class Bed;
  class Fluid;
  class AdsorbentDirectory;
  class EnergySource;
  using AdsorbentID = std::size_t; // mirrors porous_media.h; identical typedef redeclaration is legal

  /*
  Domain for a 1D cylindrical geometry
  Stores minimal information needed to construct domain
  Diameter is now a Bed-level property (shared across all layers)
  */
  class Domain {
  public:
    int n_cells = 30;
    ExpressionParam length{1.0};
    int start_index{};
    int end_index{};

    double GetCellWidth() const {
      assert(n_cells > 0);
      assert(length.Get() > 0.0);
      return length.Get() / n_cells;
    }

    double GetCellVolume(double area) const {
      return area * GetCellWidth();
    }

    void EvaluateExpressions(const EvalContext& ctx) {
      length.Evaluate(ctx);
    }

  private:
		friend class cereal::access;
		// Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
		// deck field goes to the parameter registry and the version 2 layout, not here.
		template <class Archive>
		void serialize(Archive& ar, std::uint32_t const version) {
      ar(
        cereal::make_nvp("Number_Of_Cells", n_cells),
        cereal::make_nvp("Length", length)
      );
    }
  };


  struct DomainVectors {

    void Initialise(const Bed& bed, const AdsorbentDirectory& dir, const Fluid& fluid);
    void PopulateEnergySources(const std::map<size_t, EnergySource>& energy_sources, const Bed& bed);

    std::vector<double> positions;   // dx[i] - cell width [m]
    std::vector<double> cell_width;   // dx[i] - cell width [m]
    // A[i] - mean cross-sectional area of cell i, V[i] / dx[i] [m2]. The two
    // ghost cells hold the area of the bed's end FACES (a boundary flow is the
    // boundary velocity times this area), and a void cell the area of the bed
    // end it touches.
    std::vector<double> area;
    std::vector<double> volume;       // V[i] - cell volume [m3]
    // A_f[n] - area of face n, between cells n and n + 1 [m2] (N - 1 entries).
    std::vector<double> face_area;
    // The area ratios of cell i: its top face and its bottom face over its
    // mean area, a_e = A_f[i] / A[i] and a_w = A_f[i - 1] / A[i]. A face flux
    // density times its ratio is the flux per mean area of the cell, so the
    // two cells that share a face exchange the same amount. All 1 for a
    // constant area, where the residuals do not read them (UniformArea).
    std::vector<double> area_ratio_top;
    std::vector<double> area_ratio_bottom;
    // True when the bed has one cross-section over its length: the residuals
    // then take the compile-time ratio 1 (WithCellAreas).
    bool uniform_area = true;
    // Factor w[i] on the wall of cell i: the inner wall area is w 4 V / d_i,
    // the outer w 4 d_o V / d_i^2 and the wall volume w V (d_o^2 - d_i^2) / d_i^2.
    // 1 for a constant area; the slant of the wall for a varying one; for a
    // radial annulus pi r_o^2 H / V in the outermost bed cell, which makes the
    // three those of the outer shell, and 0 in every other cell.
    std::vector<double> wall_factor;
    // The conduction area of the wall ring at the top and the bottom face of
    // cell i over the cell's wall volume per width (1 for a constant area).
    std::vector<double> wall_ratio_top;
    std::vector<double> wall_ratio_bottom;
    // Radial annulus only: the radius of each face [m] (N - 1 entries; NaN at
    // the far face of a void region, which has no radius), the outermost bed
    // cell, whose wall temperature is that of the shell, and the height of the
    // shell [m]. Empty, -1 and 0 for every other bed.
    std::vector<double> face_radius;
    int shell_cell = -1;
    double shell_height = 0.0;
    // Outer area of the wall of cell i [m2], that of the wall balance's outer
    // flux (4 d_o V / d_i^2; pi d_o dx for a cylinder).
    std::vector<double> wall_outer_area;
    std::vector<double> permeability; // viscous permeability K [m2] (A = mu / K)
    std::vector<double> inertial_coefficient; // Ergun inertial beta [1/m] (B = beta * rho); 0 for Darcy
    std::vector<double> Cps;
    // Solid mass per bed volume [kg/m3], the cores of core-shell pellets
    // included: the weight and the thermal mass of the bed.
    std::vector<double> bulk_density;
    // Adsorbent mass per bed volume [kg/m3], what an aggregate loading
    // [mol/kg] is per: bulk_density without the cores (equal without a core).
    std::vector<double> adsorbent_bulk_density;
    std::vector<double> et;
    std::vector<double> eb;
    std::vector<double> ep;
    std::vector<double> dp;
    // Gas-solid specific surface area a_v [1/m]: 6 (1 - eb) / dp for a packed
    // bed, the channel wall area per bed volume for a structured layer.
    std::vector<double> av;
    // Length scale of the Reynolds number Re = rho |u| re_length / mu [m]: dp
    // (particle Re on the superficial velocity) for a packed bed, D_h / OFA
    // (channel Re on the channel velocity) for a structured layer.
    std::vector<double> re_length;
    // Structured cells (0 in packed and void cells): the channel hydraulic
    // diameter [m], the fully developed Nu = Sh, the Taylor-Aris kappa, and
    // the length over which Hawthorn's developing-flow correction averages
    // (the layer length; 0 = fully developed).
    std::vector<double> hydraulic_diameter;
    std::vector<double> channel_nu;
    std::vector<double> taylor_aris_kappa;
    std::vector<double> entrance_length;
    std::vector<double> ks; // Thermal conductivity of the adsorbent [W/(m-K)]
    // Axial conductivity of the solid of a structured layer per bed cross-
    // section, lambda_s = (1 - OFA) k_s [W/(m-K)]; 0 in packed and void cells,
    // whose particles touch only at points (solid axial conduction is then
    // left to the heat-dispersion model). Read by the solid energy balance
    // (LTNE) and by the channel heat-dispersion model (LTE).
    std::vector<double> solid_conductivity;
    // Share of the bed-to-wall heat flux that the gas takes under LTNE (the
    // solid takes the rest): eb in packed and void cells, 0 in a structured
    // layer, whose gas touches the column wall only across the channel walls.
    std::vector<double> wall_gas_share;
    // The bed's thermal mode: true for local thermal equilibrium (LTE).
    bool local_thermal_equilibrium = true;
    std::vector<double> kw; // Thermal conductivity of the wall [W/(m-K)]
    std::vector<double> Cpw; // Specific heat capacity of the wall
    std::vector<double> rho_w; // Density of the wall
    std::vector<double> di; // Internal diameter wall
    std::vector<double> de; // External diameter wall
    std::unordered_map<std::string, std::vector<double>> dH; // Heat of adsorption [J/mol], mass-fraction-weighted aggregate per component
    std::vector<double> energy_source_power; // External energy source [W/m^3]

    // Per-adsorbent decomposition of the packing, used by the source terms so
    // each adsorbent contributes its own (rho_b,k * dq_k/dt) without an
    // effective isotherm. For a single-adsorbent cell, the single entry's
    // bulk_density equals `adsorbent_bulk_density[i]` and dH_ads equals `dH`.
    struct CellAdsorbent {
      AdsorbentID id;
      double mass_fraction;  // w_k in this cell's layer [-]
      double bulk_density;   // (1 - eb) * rho_mix * w_k  [kg adsorbent k / m3 bed]; with a core times (1 - kappa^3)
    };
    std::vector<std::vector<CellAdsorbent>> cell_adsorbents; // per cell; empty in void/ghost cells
    // Heat of adsorption per adsorbent per component, per cell [J/mol].
    std::unordered_map<AdsorbentID, std::unordered_map<std::string, std::vector<double>>> dH_ads;

    // True at cells that represent top/bottom void space (no adsorbent).
    // PorousMediaOnly equations skip these cells; void cells receive lumped
    // 0D well-mixed treatment via the standard interior-cell residuals with
    // adsorbent-related coefficients zeroed.
    std::vector<bool> is_void_cell;

    // Plotting helpers — populated alongside `positions` in Initialise().
    // `bed_cell_indices` lists every cell index that is part of the packed
    // bed (no ghosts, no voids), in axial order.
    //
    // `bed_positions` describes the axial x-axis the plotter should use when
    // showing bed-spatial profiles: cumulative widths inside the packed
    // material, with origin at the bed inlet face (position 0 = entry of
    // porous material). It has the same length as the bed-filtered face
    // value arrays produced by `bed_face_index_begin` .. `bed_face_index_end`
    // (a contiguous subrange of `positions`). When no voids are enabled this
    // matches `positions` exactly (with the origin shift being a no-op since
    // there are no preceding void widths).
    //
    // `bed_face_index_begin` and `bed_face_index_end` give a contiguous slice
    // [begin, end) into the global face-value arrays (e.g. `positions` and
    // `VariableLogEntry::values[t]`) covering only the bed-internal and
    // bed-boundary faces. Used by the plotter to subset variable_data_list.
    std::vector<int> bed_cell_indices;
    std::vector<double> bed_positions;
    int bed_face_index_begin = 0;
    int bed_face_index_end = 0;

    // Global cell index of each enabled void cell, or -1 if disabled.
    // Used by the plotter to extract the void's single-cell time series.
    int bottom_void_cell_index = -1;
    int top_void_cell_index = -1;

    // The face areas, the area ratios and the wall factors (Initialise calls it).
    void InitialiseAreas(const Bed& bed);

    bool IsVoidCell(size_t i) const {
      return i < is_void_cell.size() && is_void_cell[i];
    }

    // True when the bed is a radial annulus and cell i has no wall: every cell
    // but the outermost one.
    bool HasNoWall(int i) const { return shell_cell >= 0 && i != shell_cell; }

    // Height of the column wall [m], the length scale of natural convection on
    // it: the sum of the bed cell widths (the lumped void regions have no
    // length), or the height of a radial annulus.
    double WallHeight() const {
      if (shell_cell >= 0) return shell_height;
      double height = 0.0;
      for (int i : bed_cell_indices) height += cell_width[i];
      return height;
    }

    // The superficial velocity of cell n that the closures read (the Reynolds
    // number, the dispersion models), from the face velocities `u` (u[n] at
    // the top face of cell n): the flow of the top face over the mean area of
    // the cell, u_n A_f,n / A_n. A closure must take this value, not u[n]:
    // where the area varies, the velocity of the face is not the cell's (they
    // differ by dr / (2 r) in a radial bed). With a constant area it is u[n].
    double CellVelocity(const std::vector<double>& u, size_t n) const {
      return uniform_area ? u[n] : area_ratio_top[n] * u[n];
    }

    // The mean superficial velocity of cell n: the mean of the flows through
    // its two faces over the mean area of the cell.
    double MeanCellVelocity(const std::vector<double>& u, size_t n) const {
      return uniform_area ? 0.5 * (u[n] + u[n - 1])
                          : 0.5 * (area_ratio_top[n] * u[n] + area_ratio_bottom[n] * u[n - 1]);
    }

    // `x`, a quantity proportional to the wall of cell n that is written with
    // the hydraulic diameter of the cell (4 V / d_i and its kin), with the
    // cell's wall factor. x itself for a constant area.
    double WithWallFactor(double x, size_t n) const { return uniform_area ? x : wall_factor[n] * x; }
  };

  // The area ratios of the face fluxes, as a policy the residuals are
  // templates on (dispatched once per call by WithCellAreas, as the equation
  // of state is by WithEquationOfState). For a constant area every function
  // returns its argument, so that instantiation is the arithmetic without
  // ratios, bit for bit. A ratio of 1.0 read at run time would not be: where
  // the compiler fuses a multiply and an add, one more factor changes which
  // operations it fuses and so the last bit.
  struct UniformArea {
    static constexpr bool kVarying = false;
    // The flux through the top / bottom face of cell n, per mean area of the cell.
    static constexpr double Top(int, double flux) { return flux; }
    static constexpr double Bottom(int, double flux) { return flux; }
    // A bed-to-wall term, and a conductive flux through the wall ring.
    static constexpr double Wall(int, double x) { return x; }
    static constexpr double WallTop(int, double flux) { return flux; }
    static constexpr double WallBottom(int, double flux) { return flux; }
    static constexpr bool UniformWall(int) { return true; }
  };

  struct VaryingArea {
    static constexpr bool kVarying = true;
    const DomainVectors& dv;
    double Top(int n, double flux) const { return dv.area_ratio_top[n] * flux; }
    double Bottom(int n, double flux) const { return dv.area_ratio_bottom[n] * flux; }
    double Wall(int n, double x) const { return dv.wall_factor[n] * x; }
    double WallTop(int n, double flux) const { return dv.wall_ratio_top[n] * flux; }
    double WallBottom(int n, double flux) const { return dv.wall_ratio_bottom[n] * flux; }
    bool UniformWall(int n) const { return dv.wall_ratio_top[n] == 1.0 && dv.wall_ratio_bottom[n] == 1.0; }
  };

  template <class F>
  decltype(auto) WithCellAreas(const DomainVectors& dv, F&& f) {
    if (dv.uniform_area) return f(UniformArea{});
    return f(VaryingArea{dv});
  }

} // end adsim namespace
