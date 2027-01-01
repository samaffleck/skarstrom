/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "adsim/equations/adsorbent_equations.h"
#include "adsim/solver/state.h"
#include "adsim/objects/user_data.h"
#include "adsim/solver/run_context.h"
#include "adsim/boundary_conditions/step.h"
#include "adsim/math/constants.h"  // kMinDenomPressure/Temperature, detail::DenomFloor
#include "adsim/equations/equation_of_state.h"
#include "adsim/equations/maxwell_stefan.h"
#include "adsim/objects/reaction.h"
#include "adsim/equations/wall_film.h"
#include "adsim/objects/liquid_properties.h"

// STL includes
#include <vector>
#include <functional>
#include <limits>
#include <algorithm>
#include <map>

// SUNDIALS includes
#include <ida/ida.h>


namespace adsim {

  // Cell-centred independent-equation coefficients (hi, ho, Lam, Dax, hp, Ki)
  // have no physical meaning in void cells (no adsorbent, no packed-bed
  // correlation). Zero them at void cells, then mirror the ghost cells from
  // the first/last *bed* cell so BC residuals reference representative bed
  // values. Bit-identical to the legacy `var[0]=var[1]; var[N-1]=var[N-2]`
  // when no voids are enabled.
  static inline void ZeroVoidCellsAndMirrorGhosts(std::vector<double>& var, const Bed& bed) {
    const int N = static_cast<int>(var.size());
    if (N < 2) return;
    if (bed.bottom_void_.enabled_) {
      const int iv = bed.GetBottomVoidCellIndex();
      if (iv >= 0 && iv < N) var[iv] = 0.0;
    }
    if (bed.top_void_.enabled_) {
      const int iv = bed.GetTopVoidCellIndex();
      if (iv >= 0 && iv < N) var[iv] = 0.0;
    }
    const int first_bed = bed.GetFirstBedCellIndex();
    const int last_bed = bed.GetLastBedCellIndex();
    if (first_bed >= 0 && first_bed < N) var[0] = var[first_bed];
    if (last_bed >= 0 && last_bed < N) var[N - 1] = var[last_bed];
  }

  // A radial annulus has one wall, the outer shell on its outermost bed cell:
  // the wall coefficients of every other cell are 0, as in a void cell.
  static inline void ZeroCellsWithoutWall(std::vector<double>& var, const DomainVectors& dv) {
    if (dv.shell_cell < 0) return;
    for (int i = 0; i < static_cast<int>(var.size()); ++i)
      if (dv.HasNoWall(i)) var[i] = 0.0;
  }

  // The running step's heating medium on the wall's outer face, or nullptr
  // when the step has none (or no step is set): the wall then exchanges heat
  // with Bed::ambient_temperature_ through each layer's external coefficient.
  static inline const HeatingMedium* ActiveHeatingMedium(const Equations& state) {
    const Step* step = state.CurrentStep();
    return step ? step->ActiveHeatingMedium() : nullptr;
  }

  // The running step's internal heat exchanger: its volumetric conductance
  // a_x h_x [W/(m3 K)] and the medium temperature at the residual time. ua is
  // 0 (and the bed balances take no exchanger term at all) without a medium
  // or with a_x h_x = 0.
  struct InternalExchanger {
    double ua = 0.0;
    double T_m = 0.0;
  };
  static inline InternalExchanger ActiveInternalExchanger(const RunContext& context) {
    const UserData* udata = &context.Data();
    const State& run = context.State();
    InternalExchanger x;
    const HeatingMedium* medium = ActiveHeatingMedium(context.Eq());
    if (!medium) return x;
    const double ua = medium->ExchangerConductance();
    if (!(ua > 0.0)) return x;
    x.ua = ua;
    x.T_m = medium->Temperature(run.residual_time - run.step_start_time);
    return x;
  }



  namespace {
    // Floor of a gas concentration in a denominator [mol/m3] (the real-gas
    // terms divide by the unknown C), as kMinDenomPressure for P.
    constexpr double kMinDenomConcentration = 1e-12;

    // Smoothed upwind face value: the left value for u >> 0, the right value
    // for u << 0, blended through stagnant flow (see kUpwindSmoothingVelocity).
    // Evaluates only the candidate(s) that carry weight.
    template <class Left, class Right>
    double UpwindFace(double u, Left left, Right right) {
      const double w = detail::UpwindWeight(u);
      if (w == 1.0) return left();
      if (w == 0.0) return right();
      return w * left() + (1.0 - w) * right();
    }

    // Danckwerts boundary faces for the fluid energy balance. The boundary
    // conditions set the fluid-temperature ghost cell so that the FACE
    // temperature is the boundary value (T_ghost + T_first = 2 T_in at an
    // inlet; T_ghost = T_first at an outlet or closed end). Across a boundary
    // face of the bed the enthalpy flux is the convective rho Cp u T_face
    // alone, with no conduction (the residuals drop Lam dT/dz there), so the
    // upstream value of a boundary face is the face temperature, not the ghost
    // value: upwinding to the ghost, 2 T_in - T_1, would add
    // rho Cp u (T_in - T_1) to the feed's enthalpy. For a face of an interior
    // cell that is not on the boundary this is the neighbour's temperature.
    // side = -1: the west face of cell i, +1: the east face.
    inline double BoundaryFaceUpstreamT(const std::vector<double>& T, int i, int side) {
      const int last = static_cast<int>(T.size()) - 1;
      const int nb = i + side;
      if (nb == 0 || nb == last) return 0.5 * (T[nb] + T[i]);
      return T[nb];
    }

    // Convective face temperatures of the energy balances, one per face
    // (face n between cells n and n + 1), reconstructed with the advection
    // scheme of the mole fractions. Defined after the reconstructions below.
    void ConvectiveFaceTemperatures(const RunContext& context, const std::vector<double>& T,
                                    std::vector<double>& T_face);

    // Axial position of the centre of cell n [m], from the bottom bed-end face
    // (the coordinate of DomainVectors::positions): where the manufactured
    // sources of the cell balances are evaluated.
    inline double CellCentre(const DomainVectors& dv, int n) {
      return dv.positions[n - 1] + 0.5 * dv.cell_width[n];
    }

    // Face value of a transport coefficient k (a conductivity, eb D) between
    // two neighbouring cells a and b of widths dx_a and dx_b: the cell-width-
    // weighted harmonic mean
    //   k_f = 1 / (w_a / k_a + w_b / k_b),  w_a = dx_a / (dx_a + dx_b),
    // so that k_f / h_f, with h_f = (dx_a + dx_b) / 2 the distance between the
    // two cell centres (FaceSpacing), is the conductance of the two half cells
    // in series,
    //   k_f / h_f = 1 / (dx_a / (2 k_a) + dx_b / (2 k_b)).
    // A face flux k_f (phi_b - phi_a) / h_f is then one value, the same for
    // both cells, and continuous across an interface where k or the cell
    // width jumps. It is k_a itself when k_a == k_b (so a uniform layer's
    // residuals are unchanged bit for bit) and 0 when either cell does not
    // conduct (k <= 0: a void cell, a layer without the model).
    inline double FaceCoefficient(double k_a, double dx_a, double k_b, double dx_b) {
      if (k_a == k_b) return k_a;
      if (!(k_a > 0.0) || !(k_b > 0.0)) return 0.0;
      const double w_b = dx_b / (dx_a + dx_b);
      return 1.0 / ((1.0 - w_b) / k_a + w_b / k_b);
    }

    // Distance between the centres of two neighbouring cells [m].
    inline double FaceSpacing(double dx_a, double dx_b) { return 0.5 * (dx_a + dx_b); }

    // The face value k_f of eb D_ax, the coefficient of the dispersive flux
    // eb D_ax C dy/dz through the face between cells a and b (a + 1 == b):
    // eb times the cell-width-weighted harmonic mean of D_ax where the two
    // cells share eb, else the half cells in series of the product eb D_ax
    // (FaceCoefficient). 0 where either cell has no dispersion (a void).
    inline double DispersionFaceCoefficient(const std::vector<double>& D, const std::vector<double>& eb,
                                            const std::vector<double>& dx, int a, int b) {
      const double f = dx[b] / (dx[a] + dx[b]);
      const double d = 1 / ((1 - f) / D[a] + f / D[b]);
      if (eb[a] == eb[b]) return eb[a] * d;
      if (!(d > 0.0)) return 0.0;
      return FaceCoefficient(eb[a] * D[a], dx[a], eb[b] * D[b], dx[b]);
    }

    // The manufactured source of `component` in `map` (verification hook,
    // see manufactured_sources.h), or null when there is none.
    inline const ManufacturedSources::Field* SourceOf(
        const std::unordered_map<std::string, ManufacturedSources::Field>& map, const std::string& component) {
      if (map.empty()) return nullptr;
      auto it = map.find(component);
      return (it != map.end() && it->second) ? &it->second : nullptr;
    }

    // Heat released per mole adsorbed, as it enters the energy balances:
    // dH for the ISOSTERIC convention (dH is the isosteric heat q_st);
    // dH + (Cpf - Cpa)*T for the INTERNAL_ENERGY convention (Haghpanah/Ward:
    // the gas and the adsorbed phase carry Cpf*T and Cpa*T - dH from 0 K, so
    // the isosteric heat is their difference; with Cpa = Cpf it is dH); dH + R*T
    // for the ISOSTERIC_RT convention (dH is -dU, q_st = -dU + R*T). T is the
    // temperature of the adsorbed phase (fluid T in LTE, solid Ts in LTNE).
    // The energy balances carry the gas in temperature form, so the moles that
    // adsorb take no gas-side term and this heat is the whole source.
    // See HeatOfAdsorptionConvention in fluid.h. Shared by the energy
    // residuals and the logged component energy source so the two agree.
    // ISOSTERIC_RT_SENSIBLE gives dH + R*T + (Cpg_m - Cpa)*T (Ward & Pini
    // 2022, Eq. A4), with Cpg_m the molar heat capacity of the local gas
    // mixture.
    // Cpa and Cpf are the component's adsorbed-phase and fluid-phase molar
    // heat capacities at T; INTERNAL_ENERGY reads Cpa and Cpf,
    // ISOSTERIC_RT_SENSIBLE reads Cpa and Cpg_molar.
    inline double AdsorptionHeat(double dH, double Cpa, double Cpf, double T, HeatOfAdsorptionConvention convention,
                                 double Cpg_molar = 0.0) {
      switch (convention) {
        case HeatOfAdsorptionConvention::INTERNAL_ENERGY: return dH + (Cpf - Cpa) * T;
        case HeatOfAdsorptionConvention::ISOSTERIC_RT: return dH + constants::kIdealGasConstant * T;
        case HeatOfAdsorptionConvention::ISOSTERIC_RT_SENSIBLE:
          return dH + constants::kIdealGasConstant * T + (Cpg_molar - Cpa) * T;
        case HeatOfAdsorptionConvention::ISOSTERIC: break;
      }
      return dH;
    }
  }

  template <class EOS>
  static void UpdateConcentrationWith(RunContext& context, const EOS& eos) {
    UserData* udata = &context.Data();
    auto& bed = udata->bed;
    auto& state = context.Eq();

    auto& concentration = state.concentration;
    auto& C = concentration.var;
    auto& res_C = concentration.res_var;
    const auto& pressure = state.pressure;
    const auto& P = pressure.var;
    const auto& temperature = state.fluid_temperature;
    const auto& T = temperature.var;

    int N = C.size();
    for (int i = 0; i < N; ++i) {
      // Floor T in the ideal-gas denominator so a transient non-positive
      // temperature cannot produce Inf/NaN (no-op for physical T).
      const double Tc = detail::DenomFloor(T[i], constants::kMinDenomTemperature);
      const double conc = eos.Concentration(P[i], Tc);
      res_C[i] = C[i] - conc;
    }
  }

  // A real gas: the pressure-explicit EOS residual (P^EOS(T, 1/C, y^) - P) / (R T),
  // with P^EOS from UpdateRealGasFields (no cubic root in a cell). Over R T
  // it is in mol/m3, and with a = b = 0 it is C - P / (R T).
  //
  // A ghost cell takes the concentration of its boundary face instead,
  // C_g = C_f: its state is the boundary condition's mirror construct
  // (T_g = 2 T_in - T_1 is below 0 K for a cold feed into a hot bed), no
  // balance reads C_g, and the face state is physical.
  static void UpdateConcentrationWith(RunContext& context, const RealGasEOS& /*eos*/) {
    auto& state = context.Eq();
    auto& res_C = state.concentration.res_var;
    const auto& C = state.concentration.var;
    const auto& P = state.pressure.var;
    const auto& T = state.fluid_temperature.var;
    const auto& P_eos = state.real_gas_fields.P_eos;
    const auto& C_face = state.real_gas_fields.face_concentration;
    const int N = static_cast<int>(res_C.size());
    for (int i = 1; i < N - 1; ++i) {
      const double Tc = detail::DenomFloor(T[i], constants::kMinDenomTemperature);
      res_C[i] = (P_eos[i] - P[i]) / (RealGasEOS::R * Tc);
    }
    if (N >= 2 && static_cast<int>(C_face.size()) >= N - 1) {
      res_C[0] = C[0] - C_face[0];
      res_C[N - 1] = C[N - 1] - C_face[N - 2];
    }
  }

  void UpdateRealGasFields(RunContext& context) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    const FluidEquationOfState& fluid_eos = state.equation_of_state;
    if (!fluid_eos.real_gas) return;
    const CubicEOS& cubic = fluid_eos.cubic;
    auto& f = state.real_gas_fields;
    const auto& P = state.pressure.var;
    const auto& T = state.fluid_temperature.var;
    const auto& C = state.concentration.var;
    const size_t nc = cubic.n;
    const size_t N = std::min(C.size(), f.T_beta.size());
    constexpr double R = constants::kIdealGasConstant;
    std::array<double, CubicEOS::kMaxComponents> y{}, y_hat{}, out{};

    // Cells: the explicit (T, v, y^) form at v = 1 / C. A ghost cell's state
    // is the boundary condition's mirror construct (P = 2 P_f - P_1), which
    // goes negative near vacuum, and a Newton iterate can take C <= 0 in a
    // cell. There the cubic is continued by its own C -> 0 limit, the ideal
    // gas P = R T C (no floor: a floored C would make the C row flat and the
    // Jacobian singular), as the ideal-gas engine evaluates such states.
    for (size_t i = 0; i < N; ++i) {
      const double Tc = detail::DenomFloor(T[i], constants::kMinDenomTemperature);
      if (!(C[i] > 0.0)) {
        f.P_eos[i] = R * Tc * C[i];
        f.T_beta[i] = 1.0;
        f.cp_R[i] = f.h_R[i] = 0.0;
        f.Z[i] = 1.0;
        f.dPdT[i] = R * C[i];
        f.dPdC[i] = R * Tc;
        for (size_t k = 0; k < nc; ++k) {
          f.Z_bar[k][i] = 1.0;
          f.h_bar_R[k][i] = 0.0;
          f.dPdy[k][i] = 0.0;
        }
        continue;
      }
      const double Cc = C[i];
      state.CellMoleFractions(i, y.data());
      NormaliseMoleFractions(y.data(), nc, y_hat.data());
      const CubicMixture m = cubic.Mix(Tc, y_hat.data());
      const double v = 1.0 / Cc;
      const CubicCellProperties p = cubic.Properties(Tc, v, m);
      f.P_eos[i] = p.P;
      f.T_beta[i] = p.T_beta;
      f.cp_R[i] = p.cp_R;
      f.h_R[i] = p.h_R;
      f.Z[i] = p.Z;
      // dP/dT at fixed C and y, dP/dC = -v^2 dP/dv, and dP/dy_j through the
      // mixing rules: dP/dy^_k = -2 psi_k / D + b_k [R T / (v - b)^2 + a D_b / D^2]
      // with D = (v + d1 b)(v + d2 b) and D_b = d1 (v + d2 b) + d2 (v + d1 b),
      // then dP/dy_j = (g_j - sum_k y^_k g_k) / sum y.
      f.dPdT[i] = p.dPdT;
      f.dPdC[i] = -p.dPdv * v * v;
      {
        const double d1 = cubic.c.delta1, d2 = cubic.c.delta2, b = m.b, a = m.a;
        const double vb = v - b;
        const double D = (v + d1 * b) * (v + d2 * b);
        const double D_b = d1 * (v + d2 * b) + d2 * (v + d1 * b);
        const double P_b = R * Tc / (vb * vb) + a * D_b / (D * D);
        double sum_y = 0.0, mean_g = 0.0;
        for (size_t k = 0; k < nc; ++k) {
          out[k] = -2.0 * m.psi[k] / D + m.b_i[k] * P_b;
          sum_y += y[k];
          mean_g += y_hat[k] * out[k];
        }
        const double inv_sum = sum_y > 0.0 ? 1.0 / sum_y : 1.0;
        for (size_t k = 0; k < nc; ++k) f.dPdy[k][i] = (out[k] - mean_g) * inv_sum;
      }
      // The partial molar quantities at the cell's own (T, P^EOS, Z), so
      // that their v = Z R T / P^EOS is the cell's v.
      const double Pe = p.P > 0.0 ? p.P : R * Tc * Cc;
      const double Z = p.P > 0.0 ? p.Z : 1.0;
      cubic.PartialMolarVolumes(Tc, Pe, Z, m, nullptr, out.data());
      for (size_t k = 0; k < nc; ++k) f.Z_bar[k][i] = out[k];
      cubic.PartialMolarResidualEnthalpies(Tc, Pe, Z, m, out.data());
      for (size_t k = 0; k < nc; ++k) f.h_bar_R[k][i] = out[k];
    }

    // Faces: one C_f on the vapour root at the mean P, T and the normalised
    // mean composition of the two cells.
    const size_t n_faces = f.face_concentration.size();
    std::array<double, CubicEOS::kMaxComponents> y_b{};
    for (size_t n = 0; n < n_faces && n + 1 < N; ++n) {
      const double Pf = 0.5 * (P[n] + P[n + 1]);
      const double Tf = detail::DenomFloor(0.5 * (T[n] + T[n + 1]), constants::kMinDenomTemperature);
      state.CellMoleFractions(n, y.data());
      state.CellMoleFractions(n + 1, y_b.data());
      for (size_t k = 0; k < nc; ++k) y[k] = 0.5 * (y[k] + y_b[k]);
      NormaliseMoleFractions(y.data(), nc, y_hat.data());
      // A non-positive face pressure (a transient iterate): the ideal-gas
      // continuation, as for the cells.
      if (!(Pf > 0.0)) {
        f.face_concentration[n] = Pf / (R * Tf);
        continue;
      }
      const CubicMixture m = cubic.Mix(Tf, y_hat.data());
      f.face_concentration[n] = Pf / (cubic.CompressibilityFactor(Tf, Pf, m) * R * Tf);
    }
  }

  void UpdateConcentration(RunContext& context) {
    UserData* udata = &context.Data();
    WithEquationOfState(context.Eq().equation_of_state,
                        [&](const auto& eos) { UpdateConcentrationWith(context, eos); });
  }

  bool ErgunFaceCoefficients(const Equations& state, const Bed* bed, int face, double& A, double& B) {
    const auto& dv = state.domain_vectors;
    const auto& dx = dv.cell_width;
    const auto& K = dv.permeability;
    const auto& beta = dv.inertial_coefficient;
    const auto& is_void = dv.is_void_cell;
    const auto& mu = state.viscosity.var;
    const auto& rho = state.fluid_density.var;
    const int i = face;
    // A state without the momentum fields (or a face outside them) has no
    // Ergun face to describe.
    const int n = static_cast<int>(beta.size());
    if (i < 0 || i + 1 >= n || (int)dx.size() < n || (int)K.size() < n
        || (int)mu.size() < n || (int)rho.size() < n) return false;
    const bool void_left  = (i     < (int)is_void.size()) && is_void[i];
    const bool void_right = (i + 1 < (int)is_void.size()) && is_void[i + 1];

    // Transport properties (viscosity, density) of each side. A ghost cell's
    // gas state is the boundary condition's mirror construct (P = 2 Pf - P1,
    // T = 2 Tin - T1), not a gas that exists: when a step switch moves the
    // boundary pressure, the ghost pressure and density jump by the full swing
    // (to ~2 bar for a 1 bar feed into an evacuated bed), and the inertial
    // coefficient's 1 / sqrt(rho) sensitivity to that jump made IDA's Newton
    // corrector diverge at the start of every pressurisation step (the
    // Jacobian is evaluated at the predicted, pre-switch state). The two
    // boundary faces therefore take their transport properties from the
    // interior neighbour, whose state is continuous through the switch. At
    // steady flow the difference from the ghost-averaged value is the
    // density change over half a cell (well below 0.1 %).
    const int n_cells = static_cast<int>(is_void.size());
    const int tl = (i == 0) ? 1 : i;
    const int tr = (i + 1 == n_cells - 1) ? n_cells - 2 : i + 1;

    if (!void_left && !void_right) {
      if (beta[i] == 0.0 && beta[i + 1] == 0.0) return false;
      // The two half-cells between the cell centres act in series, each with
      // its own viscous (mu dx / 2K) and inertial (beta rho dx / 2)
      // resistance. With beta = 0 this is exactly the harmonic-K Darcy face,
      // so a Darcy layer next to an Ergun layer is treated consistently.
      A = 0.5 * (mu[tl] * dx[i] / K[i] + mu[tr] * dx[i + 1] / K[i + 1]);
      B = 0.5 * (beta[i] * rho[tl] * dx[i] + beta[i + 1] * rho[tr] * dx[i + 1]);
      return true;
    }

    // Exactly one side is a void cell: the bed-side cell's resistance over its
    // full width (Darcy's law does not apply inside a lumped tank).
    const int bed_idx = void_left ? (i + 1) : i;
    if (beta[bed_idx] == 0.0) return false;
    const int t_idx = void_left ? tr : tl;  // the bed side, or its interior neighbour at a boundary face
    double R_face = mu[t_idx] * dx[bed_idx] / K[bed_idx];
    // Optional user-specified void resistance: applied ONLY at the void-bed
    // interface (where a screen or distributor would sit), not at the
    // ghost-void face (the BC face, where the boundary condition controls the
    // flow). It is a linear Pa.s/m term, so it adds no inertial resistance.
    const int void_idx = void_left ? i : (i + 1);
    const int N_cells = (int)is_void.size();
    const bool bed_is_ghost = (bed_idx == 0) || (bed_idx == N_cells - 1);
    if (!bed_is_ghost && bed) {
      if (const VoidRegion* vr = bed->VoidRegionAt(void_idx)) {
        const double R_user = vr->resistance_coefficient_.Get();
        if (R_user > 0.0) R_face += R_user;
      }
    }
    A = R_face;
    B = beta[bed_idx] * rho[t_idx] * dx[bed_idx];
    return true;
  }

  void UpdateVelocity(RunContext& context) {
    UserData* udata = &context.Data();
    auto& bed = udata->bed;
    auto& state = context.Eq();
    auto& domain_vectors = state.domain_vectors;

    auto& velocity = state.velocity;
    auto& u = velocity.var;
    auto& res_u = velocity.res_var;
    auto& pressure = state.pressure;
    auto& P = pressure.var;

    const auto& dx = domain_vectors.cell_width;
    auto& K = domain_vectors.permeability;
    const auto& mu = state.viscosity.var;
    const auto& is_void = domain_vectors.is_void_cell;

    // Manufactured momentum source [Pa/m] (verification hook; empty in a
    // run): -dP/dz = (mu/K) u + beta rho |u| u - S, i.e. S times the distance
    // between the two cell centres is added to the face's pressure drop.
    const auto& mms_momentum = udata->model_options_.manufactured_sources.momentum;
    const double t_mms = context.State().residual_time;
    auto mms_face_drop = [&](int i) {
      return mms_momentum(domain_vectors.positions[i], t_mms) * 0.5 * (dx[i] + dx[i + 1]);
    };

    int N = u.size();
    for (int i = 0; i < N; ++i) {
      // Ergun faces (an inertial resistance on either side) carry the implicit
      // residual u - (g - B|u|u)/A (see ErgunMomentumResidual). A pressure or
      // closed boundary condition replaces it on its own boundary face (see
      // PressureBoundaryCondition / ClosedBoundaryCondition::Apply).
      double A = 0.0;
      double B = 0.0;
      if (ErgunFaceCoefficients(state, &bed, i, A, B)) {
        double g = P[i] - P[i + 1];
        if (mms_momentum) g += mms_face_drop(i);
        res_u[i] = ErgunMomentumResidual(u[i], g, A, B);
        continue;
      }

      // Darcy faces (Kozeny-Carman or Blake-Kozeny, no inertial term): the
      // legacy closed forms, verbatim, so Kozeny-Carman decks reproduce their
      // previous results bit for bit.
      const bool void_left  = (i     < (int)is_void.size()) && is_void[i];
      const bool void_right = (i + 1 < (int)is_void.size()) && is_void[i + 1];

      if (!void_left && !void_right) {
        // Standard porous-media face: harmonic-K averaging.
        double dP_face = P[i + 1] - P[i];
        if (mms_momentum) dP_face -= mms_face_drop(i);
        const double vel = -2 * K[i] * K[i + 1] * dP_face
              / (K[i] * mu[i + 1] * dx[i + 1] + K[i + 1] * mu[i] * dx[i]);
        res_u[i] = u[i] - vel;
      } else {
        // Exactly one side is a void cell. Darcy's law does not apply inside
        // a lumped tank — use the bed-side cell's one-sided Darcy as the
        // resistance at the face. The void contributes no resistance by
        // default.
        const int bed_idx = void_left ? (i + 1) : i;
        const int void_idx = void_left ? i : (i + 1);
        double R_face = mu[bed_idx] * dx[bed_idx] / K[bed_idx];

        // Optional user-specified void resistance: applied ONLY at the
        // void↔bed interface (the manifold-to-bed face, where a screen or
        // distributor would physically sit), not at the ghost↔void interface
        // (the BC face, where the FlowBC already controls the inlet flow).
        const int N_cells = (int)is_void.size();
        const bool bed_is_ghost = (bed_idx == 0) || (bed_idx == N_cells - 1);
        if (!bed_is_ghost) {
          if (const VoidRegion* vr = bed.VoidRegionAt(void_idx)) {
            const double R_user = vr->resistance_coefficient_.Get();
            if (R_user > 0.0) R_face += R_user;
          }
        }

        const double vel = -(P[i + 1] - P[i]) / R_face;
        res_u[i] = u[i] - vel;
      }
    }
  }

  // The condensation sink of gas per unit bed volume [mol/(m3 s)], or null
  // when nothing condenses (for `component`, or for any component when it is
  // null): the wall liquid film's S_w = (4 / d_i) dL_w/dt (the inner wall
  // area per bed volume times the film's rate) plus the liquid hold-up's
  // S_L = dL/dt (already per bed volume; 0 in void cells). The two add when
  // both are on (a deck check makes them condense the same component).
  // Filled per call into a reused buffer.
  static const std::vector<double>* CondensationSink(const Equations& state, const std::string* component = nullptr) {
    const bool film = state.HasWallFilm() && (!component || state.WallFilmComponent() == *component);
    const bool holdup = state.HasLiquidHoldup() && (!component || state.LiquidHoldupComponent() == *component);
    if (!film && !holdup) return nullptr;
    static thread_local std::vector<double> sink;
    const size_t N = film ? state.wall_liquid_film.ddt_var.size() : state.liquid_holdup.ddt_var.size();
    sink.assign(N, 0.0);
    if (film) {
      const auto& dL = state.wall_liquid_film.ddt_var;
      const auto& dv = state.domain_vectors;
      for (size_t i = 1; i + 1 < dL.size(); ++i) sink[i] = dv.WithWallFactor(4.0 * dL[i] / dv.di[i], i);
    }
    if (holdup) {
      const auto& dL = state.liquid_holdup.ddt_var;
      const auto& dv = state.domain_vectors;
      for (size_t i = 1; i + 1 < dL.size() && i < N; ++i)
        if (!dv.IsVoidCell(i)) sink[i] += dL[i];
    }
    return &sink;
  }

  // The balances below are templates on the area policy too (UniformArea or
  // VaryingArea, domain.h). Each is the balance over the cell volume divided by
  // the cell's mean area, so the flux density of a face enters times the ratio
  // of the face area to the mean area (areas.Top, areas.Bottom): the two cells
  // that share the face then exchange the same amount.
  template <class EOS, class Areas>
  static void UpdatePressureWith(RunContext& context, const EOS& eos, const Areas& areas) {
    UserData* udata = &context.Data();
    auto& fluid = udata->fluid;
    auto& bed = udata->bed;
    auto& state = context.Eq();
    auto& domain_vectors = state.domain_vectors;

    auto& pressure = state.pressure;
    auto& P = pressure.var;
    auto& ddt_P = pressure.ddt_var;
    auto& res_P = pressure.res_var;
    const auto& concentration = state.concentration;
    const auto& C = concentration.var;
    const auto& ddt_C = concentration.ddt_var;
    const auto& res_C = concentration.res_var;
    const auto& velocity = state.velocity;
    const auto& u = velocity.var;
    const auto& temperature = state.fluid_temperature;
    const auto& T = temperature.var;
    const auto& ddt_T = temperature.ddt_var;
    const auto& vis = state.viscosity.var;
    
    const auto& dx = domain_vectors.cell_width;
    const auto& A = domain_vectors.area;
    const auto& dV = domain_vectors.volume;
    const auto& K = domain_vectors.permeability;
    const auto& rho_b = domain_vectors.bulk_density;
    const auto& et = domain_vectors.et;

    // Manufactured overall-balance source [mol/(m3 s)] (verification hook).
    const auto& mms_total = udata->model_options_.manufactured_sources.total;
    const std::vector<double>* S_tot = state.HasReactions() ? &state.reaction_total_source : nullptr;
    const std::vector<double>* S_film = CondensationSink(state);

    int N = P.size(); // Includes ghost cells
    for (int n = 1; n < N - 1; ++n) { // Interior
      // Floor every pressure/temperature that appears as a denominator so a
      // transient non-positive state the BDF solver iterates through cannot
      // spawn Inf/NaN. No-op for physical states (floor << any real P,T).
      const double Pc = detail::DenomFloor(P[n], constants::kMinDenomPressure);
      const double Tc = detail::DenomFloor(T[n], constants::kMinDenomTemperature);

      double Te = 0.5 * (T[n] + T[n + 1]);
      double Tw = 0.5 * (T[n] + T[n - 1]);
      Te = detail::DenomFloor(Te, constants::kMinDenomTemperature);
      Tw = detail::DenomFloor(Tw, constants::kMinDenomTemperature);
      double dT = eos.ApplyMinusDlnCdT(dx[n] * et[n] * ddt_T[n], Tc, Pc);

      double Pe = 0.5 * (P[n] + P[n + 1]);
      double Pw = 0.5 * (P[n] + P[n - 1]);
      double dP = eos.ApplyDlnCdP(dx[n] * et[n] * ddt_P[n], Pc, Tc);

      double u_e = u[n];
      double u_w = u[n - 1];

      double F_e = areas.Top(n, eos.ConvectiveFlux(Pc, Tc, Pe, Te, u_e));
      double F_w = areas.Bottom(n, eos.ConvectiveFlux(Pc, Tc, Pw, Tw, u_w));

      // Total adsorption source: sum over every adsorbent present and every
      // component, each loading rate weighted by that adsorbent's bulk density.
      double rho_b_ddt_q = 0.0;
      for (const auto& ca : domain_vectors.cell_adsorbents[n]) {
        for (const auto* ddt_q : state.GetLoadingRateTerms(ca.id)) {
          rho_b_ddt_q += ca.bulk_density * (*ddt_q)[n];
        }
      }

      double S = eos.SourceOverConcentration(T[n], Pc, dx[n], rho_b_ddt_q);

      res_P[n] = 
        dP - dT 
        + (F_e - F_w) 
        + S;

      // The residual is the balance times dx / C (R T dx / P for a gas), as S above.
      if (mms_total)
        res_P[n] -= eos.SourceOverConcentration(
          T[n], Pc, dx[n], mms_total(CellCentre(domain_vectors, n), context.State().residual_time));

      // Net moles made by the reactions, S_tot = sum_i S_i [mol/(m3 s)]: a
      // mole-changing reaction drives the velocity field as adsorption does.
      if (S_tot)
        res_P[n] -= eos.SourceOverConcentration(T[n], Pc, dx[n], (*S_tot)[n]);

      // Moles the wall film and the liquid hold-up take from the gas,
      // S_w + S_L [mol/(m3 s)]: a sink of gas, as adsorption is.
      if (S_film)
        res_P[n] += eos.SourceOverConcentration(T[n], Pc, dx[n], (*S_film)[n]);
    }
  }

  // A real gas (RealGasEOS): the overall balance divided by the unknown C,
  //   et dC/dt / C + (u_e C_e - u_w C_w) / (dx C) + sum rho_b dq/dt / C - S / C = 0,
  // times dx, with the one face concentration of each face (RealGasFields).
  // This is exact for any EOS: it needs no derivative of C with respect to
  // P, T or y. The ideal-gas template above expands dC/dt / C into
  // dP/dt / P - dT/dt / T instead, which is equal once C = P / (R T).
  template <class Areas>
  static void UpdatePressureWith(RunContext& context, const RealGasEOS& /*eos*/, const Areas& areas) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& domain_vectors = state.domain_vectors;
    auto& res_P = state.pressure.res_var;
    const auto& C = state.concentration.var;
    const auto& ddt_C = state.concentration.ddt_var;
    const auto& u = state.velocity.var;
    const auto& C_face = state.real_gas_fields.face_concentration;
    const auto& dx = domain_vectors.cell_width;
    const auto& et = domain_vectors.et;

    const auto& mms_total = udata->model_options_.manufactured_sources.total;
    const std::vector<double>* S_tot = state.HasReactions() ? &state.reaction_total_source : nullptr;
    const std::vector<double>* S_film = CondensationSink(state);

    const int N = static_cast<int>(state.pressure.var.size());
    for (int n = 1; n < N - 1; ++n) {
      const double Cc = detail::DenomFloor(C[n], kMinDenomConcentration);
      auto over_C = [&](double S) { return dx[n] * S / Cc; };
      const double acc = dx[n] * et[n] * ddt_C[n] / Cc;
      const double F_e = areas.Top(n, u[n] * C_face[n] / Cc);
      const double F_w = areas.Bottom(n, u[n - 1] * C_face[n - 1] / Cc);
      double rho_b_ddt_q = 0.0;
      for (const auto& ca : domain_vectors.cell_adsorbents[n])
        for (const auto* ddt_q : state.GetLoadingRateTerms(ca.id)) rho_b_ddt_q += ca.bulk_density * (*ddt_q)[n];
      res_P[n] = acc + (F_e - F_w) + over_C(rho_b_ddt_q);
      if (mms_total) res_P[n] -= over_C(mms_total(CellCentre(domain_vectors, n), context.State().residual_time));
      if (S_tot) res_P[n] -= over_C((*S_tot)[n]);
      if (S_film) res_P[n] += over_C((*S_film)[n]);
    }
  }

  void UpdatePressure(RunContext& context) {
    UserData* udata = &context.Data();
    WithEquationOfState(context.Eq().equation_of_state,
                        [&](const auto& eos) {
                          WithCellAreas(context.Eq().domain_vectors,
                                        [&](const auto& areas) { UpdatePressureWith(context, eos, areas); });
                        });
  }

  // The real-gas terms of the energy balances (a cubic EOS; off otherwise),
  // from RealGasFields. With the gas energy U_g = H_g - P and
  // sum_i c_i dh_bar_i = C c~_p dT + (1 - T beta) dP, the temperature form
  // of the gas energy balance takes
  //   * the gas heat capacity C c~_p = rho Cp0 + C c_p^R;
  //   * the pressure work et T beta dP/dt (T beta = 1 for an ideal gas), with
  //     dP/dt from the EOS chain rule (PressureRate): the pressure of a real
  //     gas is an algebraic unknown;
  //   * the flow work u (1 - T beta) dP/dz: the Joule-Thomson term
  //     -u T beta dP/dz plus the frictional heating u dP/dz, which cancel
  //     for an ideal gas;
  // and the heat of adsorption is released as h_bar_i - h~_a,i: Z_bar_i q_st,p
  // on the partial-pressure basis and q_st,f + h_bar_i^R on the fugacity basis
  // (IsothermPressureBasis; see energy-balance.md).
  struct RealGasEnergyTerms {
    bool on = false;
    const RealGasFields* f = nullptr;
    const std::vector<double>* C = nullptr;
    const std::vector<std::string>* components = nullptr;

    const std::vector<double>* dT = nullptr;
    const std::vector<double>* dC = nullptr;
    std::vector<const std::vector<double>*> dy;
    // The adsorption sources with a fugacity-basis component (empty when
    // every isotherm is on the partial-pressure basis).
    std::vector<std::pair<AdsorbentID, const AdsorptionSource*>> fugacity_sources;

    RealGasEnergyTerms(const Equations& state, const Fluid& fluid, const AdsorbentDirectory* adsorbents = nullptr) {
      if (!state.IsRealGas()) return;
      on = true;
      f = &state.real_gas_fields;
      C = &state.concentration.var;
      components = &fluid.components_;
      dT = &state.fluid_temperature.ddt_var;
      dC = &state.concentration.ddt_var;
      for (const auto* eq : state.MoleFractionsInFluidOrder()) dy.push_back(&eq->ddt_var);
      if (adsorbents)
        for (AdsorbentID id : state.GetAdsorbentIDs())
          if (adsorbents->Contains(id) && adsorbents->Get(id).adsorption_source_.HasFugacityBasis())
            fugacity_sources.emplace_back(id, &adsorbents->Get(id).adsorption_source_);
    }
    // True when adsorbent `id` evaluates the isotherm of `component` on the
    // fugacity basis.
    bool FugacityBasis(AdsorbentID id, const std::string& component) const {
      for (const auto& [sid, source] : fugacity_sources)
        if (sid == id) return source->IsothermPressureBasisOf(component) == IsothermPressureBasis::Fugacity;
      return false;
    }
    // The heat released per mole of `component` adsorbed on adsorbent `id` in
    // cell i, h_bar_i - h~_a,i, from the heat q on the isotherm's own basis
    // (after the convention): Z_bar_i q (partial pressure) or q + h_bar_i^R
    // (fugacity).
    double HeatReleased(AdsorbentID id, const std::string& component, int i, double q) const {
      if (!fugacity_sources.empty() && FugacityBasis(id, component)) return q + PartialResidualEnthalpy(component, i);
      return q * PartialCompressibility(component, i);
    }
    // C c~_p [J/(m3 K)] from the ideal-gas part rho Cp0.
    double GasHeatCapacity(int i, double rho_cp0) const { return rho_cp0 + (*C)[i] * f->cp_R[i]; }
    // dP/dt of cell i by the chain rule of the EOS from the time derivatives
    // of the differential unknowns (RealGasFields::dPdT).
    double PressureRate(int i) const {
      double dP = f->dPdT[i] * (*dT)[i] + f->dPdC[i] * (*dC)[i];
      for (size_t k = 0; k < dy.size(); ++k) dP += f->dPdy[k][i] * (*dy[k])[i];
      return dP;
    }
    // The pressure work of cell i, dV et T beta dP/dt.
    double PressureWork(int i, double dV_et) const { return dV_et * PressureRate(i) * f->T_beta[i]; }
    // The flow work u (1 - T beta) dP/dz times the cell volume, from
    // Au = A u_avr and the face pressures (the means of the neighbours, as
    // the face concentrations), so that dV dP/dz = A (P_e - P_w).
    double FlowWork(int i, double Au, const std::vector<double>& P) const {
      const double Pe = 0.5 * (P[i] + P[i + 1]);
      const double Pw = 0.5 * (P[i - 1] + P[i]);
      return Au * (1.0 - f->T_beta[i]) * (Pe - Pw);
    }
    // Z_bar of `component` in cell i (1 when it is not a fluid component).
    double PartialCompressibility(const std::string& component, int i) const {
      for (size_t k = 0; k < components->size(); ++k)
        if ((*components)[k] == component) return f->Z_bar[k][i];
      return 1.0;
    }
    // h_bar_i^R of `component` in cell i [J/mol] (0 when it is not a fluid component).
    double PartialResidualEnthalpy(const std::string& component, int i) const {
      for (size_t k = 0; k < components->size(); ++k)
        if ((*components)[k] == component) return f->h_bar_R[k][i];
      return 0.0;
    }
  };

  // The liquid hold-up's terms in the bed (LTE) or solid (LTNE) energy
  // balance, or off (Equations::HasLiquidHoldup). The liquid has the wall
  // film's enthalpy, h_v(T_s) - Dh_v(T_s): condensation at T_s releases
  // Dh_v(T_s) (plus, in LTNE, the vapour's sensible heat from the gas
  // temperature to T_s), and the liquid adds L Cp_L(T_s) to the heat capacity.
  struct HoldupEnergy {
    bool on = false;
    std::string component;
    const ComponentProperties* curve = nullptr;
    const LiquidProperties* liquid = nullptr;
    const std::vector<double>* L = nullptr;
    const std::vector<double>* dL = nullptr;

    explicit HoldupEnergy(const Equations& state) {
      if (!state.HasLiquidHoldup()) return;
      component = state.LiquidHoldupComponent();
      curve = FindComponentProperties(component);
      liquid = FindLiquidProperties(component);
      L = &state.liquid_holdup.var;
      dL = &state.liquid_holdup.ddt_var;
      on = liquid != nullptr;  // the deck check requires liquid data
    }
    // Dh_v(T) [J/mol]; 0 at or above T_c or where the curve gives no value.
    double LatentHeat(double T) const {
      double heat = curve && T < curve->T_critical ? LatentHeatOfVaporisation(*curve, T) : 0.0;
      return std::isfinite(heat) ? heat : 0.0;
    }
    // L Cp_L(T) [J/(m3 K)].
    double HeatCapacity(int i, double T) const { return (*L)[i] * LiquidHeatCapacity(*liquid, T); }
  };

  template <class EOS, class Areas>
  static void UpdateTemperatureWith(RunContext& context, const EOS& eos, const Areas& areas) {
    UserData* udata = &context.Data();
    if (udata->bed.equations_.thermal_equilibrium_mode_ == ThermalEquilibriumMode::NON_LOCAL) {
      UpdateFluidTemperature(context);
      return;
    }

    auto& state = context.Eq();
    const auto& bed = udata->bed;
    const auto& fluid = udata->fluid;

    auto& temperature = state.fluid_temperature;
    auto& res_T = temperature.res_var;
    const auto& T = temperature.var;
    const auto& ddt_T = temperature.ddt_var;

    const auto& wall_temperature = state.wall_temperature;
    const auto& Tw = wall_temperature.var;

    const auto& pressure = state.pressure;
    const auto& P = pressure.var;
    const auto& ddt_P = pressure.ddt_var;

    const auto& velocity = state.velocity;
    const auto& u = velocity.var;

    const auto& density = state.fluid_density;
    const auto& rho = density.var;
    
    const auto& heat_capacity = state.heat_capacity;
    const auto& Cpg = heat_capacity.var;

    const auto& axial_thermal_conductivity = state.axial_thermal_conductivity;
    const auto& Lam = axial_thermal_conductivity.var;

    const auto& internal_htc = state.internal_heat_transfer_coefficient;
    const auto& hi = internal_htc.var;

    const auto& Cps = state.domain_vectors.Cps;
    const auto& et = state.domain_vectors.et;
    const auto& dV = state.domain_vectors.volume;
    const auto& dx = state.domain_vectors.cell_width;
    const auto& rho_b = state.domain_vectors.bulk_density;
    const auto& A = state.domain_vectors.area;

    const auto& cell_ads = state.domain_vectors.cell_adsorbents;
    const auto& di = state.domain_vectors.di;
    const auto& Qe = state.domain_vectors.energy_source_power;

    int N = T.size();

    // Convective face temperatures (the advection scheme's reconstruction).
    thread_local std::vector<double> T_face;
    ConvectiveFaceTemperatures(context, T, T_face);

    // heat = dH (ISOSTERIC) or dH + (Cpf - Cpa)*T (INTERNAL_ENERGY); see AdsorptionHeat.
    const HeatOfAdsorptionConvention hoa_convention = fluid.heat_of_adsorption_convention_;
    const auto& Mr = state.molar_mass.var;  // [kg/mol]; Cpg * Mr is the molar gas heat capacity
    const bool internal_energy = hoa_convention == HeatOfAdsorptionConvention::INTERNAL_ENERGY;

    // Manufactured energy source [W/m3] (verification hook).
    const auto& mms_energy = udata->model_options_.manufactured_sources.energy;
    const std::vector<double>* Q_rxn = state.HasReactions() ? &state.reaction_heat.var : nullptr;

    // The step's internal heat exchanger (medium -> bed), in bed cells only.
    const InternalExchanger exchanger = ActiveInternalExchanger(context);
    const auto& is_void = state.domain_vectors.is_void_cell;
    // The liquid hold-up on the solid (or off).
    const HoldupEnergy holdup(state);
    // A real gas (RealGasEnergyTerms): C c_p^R, T beta, the flow work and the
    // partial molar compressibility of the heat of adsorption.
    [[maybe_unused]] const RealGasEnergyTerms real_gas(state, fluid, &udata->adsorbent_directory);

    for (int i = 1; i < N - 1; ++i) {
      // Adsorbed-phase heat capacity contribution, per adsorbent:
      // sum_k rho_b,k * sum_comp Cpa_comp * q_{k,comp}.
      double ads_heat_cap = 0.0;
      for (const auto& ca : cell_ads[i]) {
        for (const auto& t : state.GetEnergyTerms(ca.id)) {
          ads_heat_cap += ca.bulk_density * t.HeatCapacity(T[i]) * (*t.loading)[i];
        }
      }
      double Cbed = et[i] * rho[i] * Cpg[i] + rho_b[i] * Cps[i] + ads_heat_cap;
      // A real gas: the gas heat capacity is C c~_p = rho Cp0 + C c_p^R.
      [[maybe_unused]] double rho_cp = 0.0;
      if constexpr (EOS::kRealGas) {
        rho_cp = real_gas.GasHeatCapacity(i, rho[i] * Cpg[i]);
        Cbed = et[i] * rho_cp + rho_b[i] * Cps[i] + ads_heat_cap;
      }
      // The liquid hold-up's heat capacity L Cp_L(T) (0 in void cells).
      const bool holdup_cell = holdup.on && !(i < (int)is_void.size() && is_void[i]);
      if (holdup_cell) Cbed += holdup.HeatCapacity(i, T[i]);

      double u_e = u[i];
      double u_w = u[i - 1];

      double T_e = T_face[i];
      double T_w = T_face[i - 1];

      // The mean flow of the cell over its mean area.
      double u_avr = 0.5 * (areas.Top(i, u_e) + areas.Bottom(i, u_w));

      double F_e = rho[i] * Cpg[i] * u_avr * T_e;
      double F_w = rho[i] * Cpg[i] * u_avr * T_w;

      double work;
      if constexpr (EOS::kRealGas) {
        F_e = rho_cp * u_avr * T_e;
        F_w = rho_cp * u_avr * T_w;
        work = real_gas.PressureWork(i, dV[i] * et[i]) - real_gas.FlowWork(i, A[i] * u_avr, P);
      } else {
        work = eos.ApplyPressureWork(dV[i] * ddt_P[i] * et[i], T[i], P[i]);
      }

      // Adsorption energy source: sum_k sum_comp heat_{k,comp} * rho_b,k * dq/dt.
      double Se = 0.0;
      for (const auto& ca : cell_ads[i]) {
        for (const auto& t : state.GetEnergyTerms(ca.id)) {
          const double Cpf = internal_energy ? fluid.FluidMolarHeatCapacity(*t.component, T[i]) : 0.0;
          double heat = AdsorptionHeat((*t.heat_of_adsorption)[i], t.HeatCapacity(T[i]), Cpf, T[i], hoa_convention,
                                       Cpg[i] * Mr[i]);
          if constexpr (EOS::kRealGas) heat = real_gas.HeatReleased(ca.id, *t.component, i, heat);
          Se += heat * ca.bulk_density * (*t.loading_rate)[i];
        }
      }
      // Latent heat of the liquid hold-up, Dh_v(T) dL/dt (T_s = T in LTE);
      // evaporation (dL/dt < 0) cools the bed.
      if (holdup_cell) Se += holdup.LatentHeat(T[i]) * (*holdup.dL)[i];
      Se *= dV[i];
      double Acc = dV[i] * Cbed * ddt_T[i];

      double Hi = areas.Wall(i, 4 * hi[i] * dV[i] / di[i]);

      // Conductive face fluxes [W/m2]: the half cells in series, over the
      // distance between the cell centres (FaceCoefficient), so the flux
      // through a face is the same for the two cells that share it, also
      // where the cell width or the conductivity jumps (a layer interface).
      // No conduction through the bed's boundary faces (Danckwerts; see
      // BoundaryFaceUpstreamT).
      double D_e = (i == N - 2) ? 0.0
        : FaceCoefficient(Lam[i], dx[i], Lam[i + 1], dx[i + 1]) * (T[i + 1] - T[i]) / FaceSpacing(dx[i], dx[i + 1]);
      double D_w = (i == 1) ? 0.0
        : FaceCoefficient(Lam[i - 1], dx[i - 1], Lam[i], dx[i]) * (T[i] - T[i - 1]) / FaceSpacing(dx[i - 1], dx[i]);

      res_T[i] =
        Acc
        + (F_e - F_w) * A[i]
        - (areas.Top(i, D_e) - areas.Bottom(i, D_w)) * A[i]
        + Hi * (T[i] - Tw[i])
        - work
        - Se
        - Qe[i] * dV[i];

      // A volumetric source, as the heater's power.
      if (mms_energy)
        res_T[i] -= dV[i] * mms_energy(CellCentre(state.domain_vectors, i), context.State().residual_time);

      // Heat of reaction [W/m3] (0 in void cells; no energy balance when isothermal).
      if (Q_rxn)
        res_T[i] -= dV[i] * (*Q_rxn)[i];

      // Internal exchanger: a_x h_x (T_m - T) per bed volume.
      if (exchanger.ua > 0.0 && !(i < (int)is_void.size() && is_void[i]))
        res_T[i] -= exchanger.ua * dV[i] * (exchanger.T_m - T[i]);
    }
  }

  void UpdateTemperature(RunContext& context) {
    UserData* udata = &context.Data();
    WithEquationOfState(context.Eq().equation_of_state,
                        [&](const auto& eos) {
                          WithCellAreas(context.Eq().domain_vectors,
                                        [&](const auto& areas) { UpdateTemperatureWith(context, eos, areas); });
                        });
  }

  template <class EOS, class Areas>
  static void UpdateFluidTemperatureWith(RunContext& context, const EOS& eos, const Areas& areas) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    const auto& fluid = udata->fluid;

    auto& temperature = state.fluid_temperature;
    auto& res_T = temperature.res_var;
    const auto& T = temperature.var;
    const auto& ddt_T = temperature.ddt_var;

    const auto& Ts = state.solid_temperature.var;

    const auto& wall_temperature = state.wall_temperature;
    const auto& Tw = wall_temperature.var;

    const auto& pressure = state.pressure;
    const auto& P = pressure.var;
    const auto& ddt_P = pressure.ddt_var;

    const auto& velocity = state.velocity;
    const auto& u = velocity.var;

    const auto& density = state.fluid_density;
    const auto& rho = density.var;

    const auto& heat_capacity = state.heat_capacity;
    const auto& Cpg = heat_capacity.var;

    const auto& axial_thermal_conductivity = state.axial_thermal_conductivity;
    const auto& Lam = axial_thermal_conductivity.var;

    const auto& internal_htc = state.internal_heat_transfer_coefficient;
    const auto& hi = internal_htc.var;

    const auto& particle_htc = state.particle_heat_transfer_coefficient;
    const auto& hp = particle_htc.var;

    const auto& et = state.domain_vectors.et;
    const auto& eb = state.domain_vectors.eb;
    const auto& wall_gas_share = state.domain_vectors.wall_gas_share;
    const auto& dV = state.domain_vectors.volume;
    const auto& dx = state.domain_vectors.cell_width;
    const auto& A = state.domain_vectors.area;
    const auto& di = state.domain_vectors.di;
    const auto& Qe = state.domain_vectors.energy_source_power;

    int N = T.size();

    // Convective face temperatures (the advection scheme's reconstruction).
    thread_local std::vector<double> T_face;
    ConvectiveFaceTemperatures(context, T, T_face);

    // The step's internal heat exchanger: the gas takes the wall_gas_share of
    // its heat, the solid the rest (UpdateSolidTemperature), as for the wall:
    // eb in a packed bed, 0 in a structured layer, whose exchanger surface is
    // part of the channel walls. Bed cells only.
    const InternalExchanger exchanger = ActiveInternalExchanger(context);
    const auto& is_void = state.domain_vectors.is_void_cell;
    // A real gas: C c_p^R, T beta and the flow work (RealGasEnergyTerms).
    [[maybe_unused]] const RealGasEnergyTerms real_gas(state, fluid);

    for (int i = 1; i < N - 1; ++i) {
      // Fluid-only heat capacity (no solid contribution)
      double Cfluid = et[i] * rho[i] * Cpg[i];

      double u_e = u[i];
      double u_w = u[i - 1];
      double T_e = T_face[i];
      double T_w = T_face[i - 1];
      // The mean flow of the cell over its mean area.
      double u_avr = 0.5 * (areas.Top(i, u_e) + areas.Bottom(i, u_w));

      double F_e = rho[i] * Cpg[i] * u_avr * T_e;
      double F_w = rho[i] * Cpg[i] * u_avr * T_w;

      double work;
      if constexpr (EOS::kRealGas) {
        const double rho_cp = real_gas.GasHeatCapacity(i, rho[i] * Cpg[i]);
        Cfluid = et[i] * rho_cp;
        F_e = rho_cp * u_avr * T_e;
        F_w = rho_cp * u_avr * T_w;
        work = real_gas.PressureWork(i, dV[i] * et[i]) - real_gas.FlowWork(i, A[i] * u_avr, P);
      } else {
        work = eos.ApplyPressureWork(dV[i] * ddt_P[i] * et[i], T[i], P[i]);
      }
      double Acc = dV[i] * Cfluid * ddt_T[i];

      // Bed-to-wall exchange over the internal wall area pi*di*dx (= 4*dV/di).
      // In LTNE the wall contact is split: the gas carries the share
      // wall_gas_share (eb in a packed bed, 0 in a structured layer, whose gas
      // reaches the column wall only through the channel walls), the solid the
      // rest (see UpdateSolidTemperature and the NON_LOCAL branch of
      // UpdateWallTemperature, which absorbs the sum).
      double Hi = areas.Wall(i, 4 * hi[i] * dV[i] / di[i]);
      double Hw = wall_gas_share[i] * Hi * (T[i] - Tw[i]);

      // Gas-to-solid heat transfer (hp is volumetric: W/(m3.K))
      double Hp = hp[i] * dV[i] * (T[i] - Ts[i]);

      // Conductive face fluxes, as in UpdateTemperature: the half cells in
      // series, one flux per face. No conduction through the bed's boundary
      // faces (Danckwerts; see BoundaryFaceUpstreamT).
      double D_e = (i == N - 2) ? 0.0
        : FaceCoefficient(Lam[i], dx[i], Lam[i + 1], dx[i + 1]) * (T[i + 1] - T[i]) / FaceSpacing(dx[i], dx[i + 1]);
      double D_w = (i == 1) ? 0.0
        : FaceCoefficient(Lam[i - 1], dx[i - 1], Lam[i], dx[i]) * (T[i] - T[i - 1]) / FaceSpacing(dx[i - 1], dx[i]);

      res_T[i] =
        Acc
        + (F_e - F_w) * A[i]
        - (areas.Top(i, D_e) - areas.Bottom(i, D_w)) * A[i]
        + Hw
        + Hp
        - work
        - Qe[i] * dV[i];

      if (exchanger.ua > 0.0 && !(i < (int)is_void.size() && is_void[i]))
        res_T[i] -= wall_gas_share[i] * exchanger.ua * dV[i] * (exchanger.T_m - T[i]);
    }
  }

  void UpdateFluidTemperature(RunContext& context) {
    UserData* udata = &context.Data();
    WithEquationOfState(context.Eq().equation_of_state,
                        [&](const auto& eos) {
                          WithCellAreas(context.Eq().domain_vectors,
                                        [&](const auto& areas) { UpdateFluidTemperatureWith(context, eos, areas); });
                        });
  }

  template <class Areas>
  static void UpdateSolidTemperatureWith(RunContext& context, const Areas& areas) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    const auto& bed = udata->bed;
    const auto& fluid = udata->fluid;
    const auto thermal_mode = bed.equations_.thermal_equilibrium_mode_;

    auto& solid_temperature = state.solid_temperature;
    auto& res_Ts = solid_temperature.res_var;
    const auto& Ts = solid_temperature.var;
    const auto& Tf = state.fluid_temperature.var;

    int N = Ts.size();

    // LTE mode: algebraic constraint Ts = Tf
    if (thermal_mode == ThermalEquilibriumMode::LOCAL) {
      for (int i = 0; i < N; ++i) {
        res_Ts[i] = Ts[i] - Tf[i];
      }
      return;
    }

    // LTNE mode: full solid energy balance
    const auto& ddt_Ts = solid_temperature.ddt_var;
    const auto& particle_htc = state.particle_heat_transfer_coefficient;
    const auto& hp = particle_htc.var;

    const auto& internal_htc = state.internal_heat_transfer_coefficient;
    const auto& hi = internal_htc.var;

    const auto& Tw = state.wall_temperature.var;

    const auto& Cps = state.domain_vectors.Cps;
    const auto& ks = state.domain_vectors.ks;
    const auto& dV = state.domain_vectors.volume;
    const auto& dx = state.domain_vectors.cell_width;
    const auto& A = state.domain_vectors.area;
    const auto& rho_b = state.domain_vectors.bulk_density;
    const auto& eb = state.domain_vectors.eb;
    const auto& wall_gas_share = state.domain_vectors.wall_gas_share;
    const auto& lambda_s = state.domain_vectors.solid_conductivity;
    const auto& di = state.domain_vectors.di;
    const auto& cell_ads = state.domain_vectors.cell_adsorbents;

    // Adsorption energy source: heat = dH (ISOSTERIC) or dH + (Cpf - Cpa)*Ts
    // (INTERNAL_ENERGY, Haghpanah/Ward). See AdsorptionHeat and
    // HeatOfAdsorptionConvention in fluid.h. In LTNE the adsorbed phase is at
    // the solid temperature Ts.
    const HeatOfAdsorptionConvention hoa_convention = fluid.heat_of_adsorption_convention_;
    const bool internal_energy = hoa_convention == HeatOfAdsorptionConvention::INTERNAL_ENERGY;

    // Solid share (1 - wall_gas_share: 1 - eb packed, 1 structured) of the
    // step's internal heat exchanger; the gas takes the rest in
    // UpdateFluidTemperature.
    const InternalExchanger exchanger = ActiveInternalExchanger(context);
    const std::vector<double>* Q_rxn = state.HasReactions() ? &state.reaction_heat.var : nullptr;

    const auto& is_void = state.domain_vectors.is_void_cell;
    const int first_bed = bed.GetFirstBedCellIndex();
    const int last_bed = bed.GetLastBedCellIndex();
    // The liquid hold-up on the solid (or off).
    const HoldupEnergy holdup(state);
    // A real gas: the heat on the isotherm's basis (RealGasEnergyTerms::HeatReleased).
    const RealGasEnergyTerms real_gas(state, fluid, &udata->adsorbent_directory);

    // Axial conduction through the solid of a structured layer, whose channel
    // walls are continuous along the column (packed and void cells have
    // lambda_s = 0). No area ratio: a bed with a structured layer has a
    // constant area (DomainVectors::Initialise). The conductance of the face between cells j and j + 1 is
    // that of the two half cells in series,
    //   G = 1 / (dx_j / (2 lambda_j) + dx_{j+1} / (2 lambda_{j+1})),
    // which on a uniform grid is the harmonic face mean of lambda over dx; it
    // is 0 on any face touching a packed or void cell, and the bed-end faces
    // carry no flux. A bed without a structured layer skips the term, so its
    // residual is unchanged.
    bool any_solid_conduction = false;
    for (int i = first_bed; i <= last_bed && i < N; ++i) any_solid_conduction = any_solid_conduction || lambda_s[i] > 0.0;
    auto solid_face_conductance = [&](int j) {  // face between cells j and j + 1 [W/(m2-K)]
      if (j < first_bed || j + 1 > last_bed) return 0.0;
      const double lw = lambda_s[j], le = lambda_s[j + 1];
      if (!(lw > 0.0) || !(le > 0.0)) return 0.0;
      return 1.0 / (0.5 * dx[j] / lw + 0.5 * dx[j + 1] / le);
    };

    for (int i = 1; i < N - 1; ++i) {
      if (i < (int)is_void.size() && is_void[i]) continue;  // void cells: Ts is not part of the state vector

      // Solid heat capacity: rho_b*Cps plus the adsorbed-phase contribution,
      // summed per adsorbent: sum_k rho_b,k * sum_comp Cpa_comp * q_{k,comp}.
      double ads_heat_cap = 0.0;
      double Se = 0.0;
      for (const auto& ca : cell_ads[i]) {
        for (const auto& t : state.GetEnergyTerms(ca.id)) {
          const double Cpa = t.HeatCapacity(Ts[i]);
          ads_heat_cap += ca.bulk_density * Cpa * (*t.loading)[i];
          const double Cpf = internal_energy ? fluid.FluidMolarHeatCapacity(*t.component, Ts[i]) : 0.0;
          double heat = AdsorptionHeat((*t.heat_of_adsorption)[i], Cpa, Cpf, Ts[i], hoa_convention,
                                       state.heat_capacity.var[i] * state.molar_mass.var[i]);
          if (real_gas.on) heat = real_gas.HeatReleased(ca.id, *t.component, i, heat);
          Se += heat * ca.bulk_density * (*t.loading_rate)[i];
        }
      }
      double Csolid = rho_b[i] * Cps[i] + ads_heat_cap;
      // The liquid hold-up is at the solid temperature: its heat capacity
      // L Cp_L(Ts), and the heat released on condensation, [Dh_v(Ts) +
      // int_{Ts}^{Tg} Cp_v dT] dL/dt (the vapour leaves the gas at Tg and
      // condenses at Ts). The gas balance, in temperature form, takes no term.
      if (holdup.on) {
        Csolid += holdup.HeatCapacity(i, Ts[i]);
        Se += (holdup.LatentHeat(Ts[i]) + fluid.MolarEnthalpyChange(holdup.component, Ts[i], Tf[i])) * (*holdup.dL)[i];
      }
      Se *= dV[i];

      // Gas-to-solid heat transfer (hp is volumetric: W/(m3.K))
      double Hp = hp[i] * dV[i] * (Tf[i] - Ts[i]);

      double Acc = dV[i] * Csolid * ddt_Ts[i];

      // Solid share of the bed-to-wall exchange (1 - eb packed, all of it in a
      // structured layer); the gas carries the rest in UpdateFluidTemperature,
      // and the wall absorbs the sum.
      double Hi = areas.Wall(i, 4 * hi[i] * dV[i] / di[i]);
      double Hw = (1.0 - wall_gas_share[i]) * Hi * (Ts[i] - Tw[i]);

      res_Ts[i] =
        Acc
        - Hp
        + Hw
        - Se;

      if (any_solid_conduction) {
        const double q_e = solid_face_conductance(i) * (Ts[i + 1] - Ts[i]);      // [W/m2], into cell i
        const double q_w = solid_face_conductance(i - 1) * (Ts[i] - Ts[i - 1]);  // [W/m2], out of cell i
        res_Ts[i] -= (q_e - q_w) * A[i];
      }

      if (exchanger.ua > 0.0)
        res_Ts[i] -= (1.0 - wall_gas_share[i]) * exchanger.ua * dV[i] * (exchanger.T_m - Ts[i]);

      // The heat of reaction is released on the catalyst [W/m3].
      if (Q_rxn)
        res_Ts[i] -= dV[i] * (*Q_rxn)[i];
    }

    // Ghost cells mirror the first/last *bed* cell. When voids are disabled
    // first_bed = 1 and last_bed = N-2 so this matches the legacy behaviour.
    res_Ts[0] = Ts[0] - Ts[first_bed];
    res_Ts[N - 1] = Ts[N - 1] - Ts[last_bed];
  }

  void UpdateSolidTemperature(RunContext& context) {
    WithCellAreas(context.Eq().domain_vectors,
                  [&](const auto& areas) { UpdateSolidTemperatureWith(context, areas); });
  }

  void UpdateParticleHeatTransferCoefficient(RunContext& context) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& bed = udata->bed;

    auto& model = bed.equations_.particle_heat_transfer_model_;
    if (model) {
      for (auto& layer : bed.layers_.layers_) {
        model->Update(state, layer);
      }
    }

    ZeroVoidCellsAndMirrorGhosts(state.particle_heat_transfer_coefficient.var, bed);
  }

  template <class Areas>
  static void UpdateWallTemperatureWith(RunContext& context, const Areas& areas) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    const auto& bed = udata->bed;
    const auto thermal_mode = bed.equations_.thermal_equilibrium_mode_;

    const auto& Tf = state.fluid_temperature.var;
    const auto& Ts = state.solid_temperature.var;

    auto& wall_temperature = state.wall_temperature;
    auto& res_Tw = wall_temperature.res_var;
    const auto& Tw = wall_temperature.var;
    const auto& ddt_Tw = wall_temperature.ddt_var;

    const auto& internal_htc = state.internal_heat_transfer_coefficient;
    const auto& hi = internal_htc.var;

    const auto& external_htc = state.external_heat_transfer_coefficient;
    const auto& ho = external_htc.var;

    const auto& dV = state.domain_vectors.volume;
    const auto& dx = state.domain_vectors.cell_width;
    const auto& A = state.domain_vectors.area;
    const auto& wall_gas_share = state.domain_vectors.wall_gas_share;
    const auto& kw = state.domain_vectors.kw;
    const auto& Cpw = state.domain_vectors.Cpw;
    const auto& rho_w = state.domain_vectors.rho_w;

    const auto& d_i = state.domain_vectors.di;
    const auto& d_o = state.domain_vectors.de;
    // Outer-face sink: the step's heating medium (jacket) when it has one,
    // else the surroundings. The medium's h_m is already in ho (see
    // UpdateExternalHeatTransferCoefficient).
    double Tamb = bed.ambient_temperature_;
    if (const HeatingMedium* medium = ActiveHeatingMedium(state)) {
      Tamb = medium->Temperature(context.State().residual_time - context.State().step_start_time);
    }

    // The wall liquid film (Equations::HasWallFilm), or off.
    struct {
      bool on = false;
      std::string component;
      const ComponentProperties* curve = nullptr;
      const LiquidProperties* liquid = nullptr;
      const std::vector<double>* L = nullptr;
      const std::vector<double>* dL = nullptr;
    } film;
    if (state.HasWallFilm()) {
      film.component = state.WallFilmComponent();
      film.curve = FindComponentProperties(film.component);
      film.liquid = FindLiquidProperties(film.component);
      film.L = &state.wall_liquid_film.var;
      film.dL = &state.wall_liquid_film.ddt_var;
      film.on = film.liquid != nullptr;  // the deck check requires liquid data
    }

    int N = Tw.size();

    // Interior cells only (exclude ghost cells)
    for (int i = 1; i < N - 1; ++i) {
      const double Acc = rho_w[i] * Cpw[i] * ddt_Tw[i]; // [W/m3]

      // Every term in this residual is per unit WALL volume, so the flux terms
      // are (transfer area / wall cross-sectional area) * h * dT. For an annulus
      // of length dx the wall volume is (pi/4)(do^2 - di^2)dx, so
      //   inside:  (pi di dx) hi dT / ((pi/4)(do^2 - di^2) dx) = 4 di hi dT / (do^2 - di^2)
      //   outside: (pi do dx) ho dT / ((pi/4)(do^2 - di^2) dx) = 4 do ho dT / (do^2 - di^2)
      // Both fluxes must share this denominator, otherwise the heat the wall
      // absorbs does not equal the heat the bed gives up (see
      // ClosedBedWallAndAmbientEnergyBalanceCloses in test/validation).
      // The wall factor of a varying area scales both areas and the wall
      // volume, so it cancels here.
      // Floor the annulus cross-section so a vanishingly thin wall (d_o -> d_i)
      // cannot drive this denominator to zero and spawn Inf/NaN. No-op for any
      // physical wall thickness (floor << real d_o^2 - d_i^2). See constants.h.
      const double denominator =
          detail::DenomFloor(d_o[i] * d_o[i] - d_i[i] * d_i[i],
                             constants::kMinDenomWallArea);

      // Internal heat flux: in LTNE (local thermal non-equilibrium), split between fluid (eb) and solid (1-eb)
      double flux_i;
      if (thermal_mode == ThermalEquilibriumMode::NON_LOCAL) {
        const double g = wall_gas_share[i];  // eb packed, 0 structured (UpdateFluidTemperature)
        flux_i = 4 * d_i[i] * hi[i] * (g * (Tf[i] - Tw[i]) + (1.0 - g) * (Ts[i] - Tw[i])) / denominator;
      } else {
        flux_i = 4 * d_i[i] * hi[i] * (Tf[i] - Tw[i]) / denominator;
      }

      const double flux_o = 4 * d_o[i] * ho[i] * (Tw[i] - Tamb) / denominator;

      // Axial conduction along the wall [W/m3]: the difference of the two face
      // fluxes over the cell width, each face flux the half cells in series
      // over the distance between the cell centres (FaceCoefficient), so what
      // one cell loses through a face its neighbour gains, also where the
      // cell width changes (a layer interface, a void region). The ghost
      // cells mirror the end cells, so a bed-end face spans the end cell's
      // own width. On a uniform wall this is the three-point Laplacian, kept
      // in that form so the residual is unchanged bit for bit.
      const double kw_e = (i == N - 2) ? kw[i] : FaceCoefficient(kw[i], dx[i], kw[i + 1], dx[i + 1]);
      const double kw_w = (i == 1) ? kw[i] : FaceCoefficient(kw[i - 1], dx[i - 1], kw[i], dx[i]);
      const double h_e = (i == N - 2) ? dx[i] : FaceSpacing(dx[i], dx[i + 1]);
      const double h_w = (i == 1) ? dx[i] : FaceSpacing(dx[i - 1], dx[i]);
      const double conduction = (h_e == dx[i] && h_w == dx[i] && kw_e == kw[i] && kw_w == kw[i] && areas.UniformWall(i))
        ? kw[i] / (dx[i] * dx[i]) * (Tw[i + 1] - 2 * Tw[i] + Tw[i - 1])
        : (areas.WallTop(i, kw_e * (Tw[i + 1] - Tw[i]) / h_e)
           - areas.WallBottom(i, kw_w * (Tw[i] - Tw[i - 1]) / h_w)) / dx[i];

      res_Tw[i] = Acc - flux_i + flux_o - conduction;

      // Wall liquid film: the heat released on the inner face per m2 of wall,
      // [Dh_v(T_w) + int_{T_w}^{T} Cp_v dT] dL_w/dt (the vapour leaves the gas
      // at T and condenses at T_w), and the film's heat capacity L_w Cp_L,
      // both over the wall cross-section as the inner flux above.
      if (film.on) {
        const double area = 4 * d_i[i] / denominator;  // [1/m]: inner wall area per wall volume
        const double Tw_i = Tw[i];
        double heat = film.curve && Tw_i < film.curve->T_critical ? LatentHeatOfVaporisation(*film.curve, Tw_i) : 0.0;
        if (!std::isfinite(heat)) heat = 0.0;
        heat += udata->fluid.MolarEnthalpyChange(film.component, Tw_i, Tf[i]);
        res_Tw[i] += area * ((*film.L)[i] * LiquidHeatCapacity(*film.liquid, Tw_i) * ddt_Tw[i] - heat * (*film.dL)[i]);
      }
    }

    bed.equations_.wall_temperature_boundary_condition_->Update(state);
  }

  void UpdateWallTemperature(RunContext& context) {
    WithCellAreas(context.Eq().domain_vectors,
                  [&](const auto& areas) { UpdateWallTemperatureWith(context, areas); });
  }

  void UpdateWallLiquidFilm(RunContext& context) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    const auto& fluid = udata->fluid;
    auto& film = state.wall_liquid_film;
    auto& res_L = film.res_var;
    const auto& L = film.var;
    const auto& ddt_L = film.ddt_var;
    const int N = static_cast<int>(L.size());
    if (N < 2) return;

    const std::string& component = state.WallFilmComponent();
    const auto& y = state.mole_fraction.at(component).var;
    const auto& D = state.molecular_diffusion.at(component).var;
    const auto& P = state.pressure.var;
    const auto& T = state.fluid_temperature.var;
    const auto& Tw = state.wall_temperature.var;
    const auto& hi = state.internal_heat_transfer_coefficient.var;
    const auto& rho = state.fluid_density.var;
    const auto& Cpg = state.heat_capacity.var;
    const auto& kg = state.fluid_thermal_conductivity.var;

    const double f_c = fluid.wall_film_.rate_multiplier.Get();
    const double L_eps = fluid.wall_film_.evaporation_holdup.Get();
    constexpr double D_min = 1e-9;  // [m2/s], as UpdateSchmidtNumber

    for (int i = 1; i < N - 1; ++i) {
      const double Pc = detail::DenomFloor(P[i], constants::kMinDenomPressure);
      const double Tc = detail::DenomFloor(T[i], constants::kMinDenomTemperature);
      // c_sat on the gas temperature's basis: p_sat(T_w) / (R T), the curve
      // of SaturationPressure (p_c above T_c, held below 0.75 T_triple).
      const double p_sat = SaturationPressure(component, Tw[i]);
      const double c_sat = std::isfinite(p_sat) ? p_sat / (R * Tc) : std::numeric_limits<double>::infinity();
      const double c_w = EquationOfState::ConcentrationOf(Pc, Tc, y[i]);
      // k_w [m/s]: Chilton-Colburn on the bed-to-wall coefficient, with
      // Le = Sc / Pr = k_g / (rho Cp_g D) of the condensing component.
      const double rho_cp = rho[i] * Cpg[i];
      const double Le = rho_cp > 0.0 ? kg[i] / (rho_cp * std::max(D[i], D_min)) : 0.0;
      const double k_w = wall_film::MassTransferCoefficient(hi[i], rho_cp, Le, f_c);
      double rate = 0.0;
      if (k_w > 0.0 && std::isfinite(c_sat)) {
        const double eps = std::max(wall_film::kSwitchWidth * c_sat, 1e-12);
        rate = k_w * wall_film::DrivingForce(c_w - c_sat, L[i], L_eps, eps);
      }
      res_L[i] = ddt_L[i] - rate;
    }
    // Ghost cells mirror the end cells (they carry no film).
    res_L[0] = L[0] - L[1];
    res_L[N - 1] = L[N - 1] - L[N - 2];
  }

  void UpdateLiquidHoldup(RunContext& context) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    const auto& fluid = udata->fluid;
    const auto& bed = udata->bed;
    auto& holdup = state.liquid_holdup;
    auto& res_L = holdup.res_var;
    const auto& L = holdup.var;
    const auto& ddt_L = holdup.ddt_var;
    const int N = static_cast<int>(L.size());
    if (N < 2) return;

    const std::string& component = state.LiquidHoldupComponent();
    const auto& y = state.mole_fraction.at(component).var;
    const auto& D = state.molecular_diffusion.at(component).var;
    const auto& Sh = state.sherwood_number.var;
    const auto& P = state.pressure.var;
    const auto& T = state.fluid_temperature.var;
    // The condensate is at the solid temperature: T in LTE, Ts in LTNE (in
    // LTE solid_temperature holds T, aliased or by the constraint Ts = T).
    const bool ltne = bed.equations_.thermal_equilibrium_mode_ == ThermalEquilibriumMode::NON_LOCAL;
    const auto& Ts = ltne ? state.solid_temperature.var : T;
    const auto& dv = state.domain_vectors;

    const double f_c = fluid.holdup_.rate_multiplier.Get();
    const double L_eps = fluid.holdup_.evaporation_holdup.Get();
    constexpr double D_min = 1e-9;  // [m2/s], as UpdateSchmidtNumber

    for (int i = 1; i < N - 1; ++i) {
      if (dv.IsVoidCell(i)) continue;  // void cells: L is not part of the state vector
      const double Pc = detail::DenomFloor(P[i], constants::kMinDenomPressure);
      const double Tc = detail::DenomFloor(T[i], constants::kMinDenomTemperature);
      // c_sat on the gas temperature's basis: p_sat(T_s) / (R T), the curve
      // of SaturationPressure (p_c above T_c, held below 0.75 T_triple).
      const double p_sat = SaturationPressure(component, Ts[i]);
      const double c_sat = std::isfinite(p_sat) ? p_sat / (R * Tc) : std::numeric_limits<double>::infinity();
      const double c_w = EquationOfState::ConcentrationOf(Pc, Tc, y[i]);
      // k_c a_v [1/s]: the film coefficient Sh D / l of the layer (l = d_p
      // packed, the hydraulic diameter structured, as the film term of the
      // mass-transfer models) over the gas-solid area per bed volume a_v.
      const double l = (i < (int)dv.hydraulic_diameter.size() && dv.hydraulic_diameter[i] > 0.0)
                           ? dv.hydraulic_diameter[i] : dv.dp[i];
      const double k_c = l > 0.0 ? f_c * Sh[i] * std::max(D[i], D_min) / l : 0.0;
      const double ka = k_c * dv.av[i];
      double rate = 0.0;
      if (ka > 0.0 && std::isfinite(c_sat)) {
        const double eps = std::max(wall_film::kSwitchWidth * c_sat, 1e-12);
        rate = ka * wall_film::DrivingForce(c_w - c_sat, L[i], L_eps, eps);
      }
      res_L[i] = ddt_L[i] - rate;
    }
    // Ghost cells mirror the first/last packed cell, as
    // ZeroVoidCellsAndMirrorGhosts does for the coefficients.
    const int first_bed = bed.GetFirstBedCellIndex();
    const int last_bed = bed.GetLastBedCellIndex();
    res_L[0] = L[0] - L[std::clamp(first_bed, 0, N - 1)];
    res_L[N - 1] = L[N - 1] - L[std::clamp(last_bed, 0, N - 1)];
  }

  void UpdateMolarConcentration(RunContext& context, Component component) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& bed = udata->bed;
    auto& fluid = udata->fluid;
    
    auto& C = state.concentration.var;

    auto& yi = state.mole_fraction.at(component).var;

    auto& molar_conc_eq = state.molar_concentration.at(component);
    auto& Ci = molar_conc_eq.var;
    
    int N = Ci.size();
    for (int i = 0; i < N; ++i) { // Interior cells
      double ci = C[i] * yi[i];
      Ci[i] = ci;
    }
  }

  void UpdateAdsorbedConcentration(RunContext& context, AdsorbentID ads_id, Component component) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    const auto& bed = udata->bed;

    auto& qi = state.ads_concentration.at(ads_id).at(component).var;
    auto& ddt_qi = state.ads_concentration.at(ads_id).at(component).ddt_var;
    auto& res_qi = state.ads_concentration.at(ads_id).at(component).res_var;

    auto& qi_sat = state.eq_ads_concentration.at(ads_id).at(component).var;
    auto& Ki = state.mass_transfer_coefficient.at(ads_id).at(component).var;

    auto& domain = state.domain_vectors;
    auto& dx = domain.cell_width;
    const auto& is_void = domain.is_void_cell;
    const auto* mask = state.GetAdsorbentMask(ads_id);  // cells where this adsorbent is present

    // Kinetic rate model (LDF, LDF2, ...) for this adsorbent/component, resolved
    // once per call rather than per cell. AdsorptionSource::Initialise fills a
    // first-order LDF for every component, so a missing entry only happens for
    // an uninitialised source; fall back to first-order LDF in that case.
    const IMassTransferModel* rate_model = nullptr;
    {
      const auto& models = udata->adsorbent_directory.Get(ads_id).adsorption_source_.mass_transfer_models_;
      auto it = models.find(component);
      if (it != models.end()) rate_model = it->second.get();
    }

    // Manufactured rate source [mol/(kg s)] (verification hook).
    const auto* mms_loading = SourceOf(udata->model_options_.manufactured_sources.loading, component);

    // Reaction source of the loading, R [mol/(kg s)] (UpdateReactions), when a
    // reaction of this solid names the adsorbed species. A reaction-only pair
    // (Inert isotherm) has no transfer flux: J = 0.
    const std::vector<double>* R_rxn = nullptr;
    bool reaction_only = false;
    if (state.HasReactions()) {
      if (const auto* rl = state.FindReactionLoading(ads_id, component)) {
        R_rxn = &rl->source.var;
        reaction_only = rl->reaction_only;
      }
    }

    // Dual-rate LDF with a slow site: the total loading's rate is the sum of
    // the two sites' (DualRateLinearDrivingForce), the slow-site loading q2
    // and its coefficient k2 being state fields of their own.
    const std::vector<double>* q2 = nullptr;
    const std::vector<double>* K2 = nullptr;
    double phi = 1.0;
    if (state.HasSlowSites()) {
      auto a = state.ads_concentration_slow.find(ads_id);
      if (a != state.ads_concentration_slow.end()) {
        auto c = a->second.find(component);
        if (c != a->second.end()) {
          q2 = &c->second.var;
          K2 = &state.slow_mass_transfer_coefficient.at(ads_id).at(component).var;
          phi = state.FastSiteFraction(ads_id, component);
        }
      }
    }

    int N = qi.size(); // Includes ghost cells
    for (int i = 1; i < N - 1; ++i) { // Interior cells
      if (i < (int)is_void.size() && is_void[i]) continue;  // void cells: qi is not part of the state vector
      if (mask && !(*mask)[i]) continue;  // adsorbent absent here: loading DOF is inactive
      double rate;
      if (reaction_only) {
        rate = 0.0;
      } else if (q2) {
        rate = DualRateLinearDrivingForce::FastRate(phi, qi_sat[i], qi[i], (*q2)[i], Ki[i])
               + DualRateLinearDrivingForce::SlowRate(phi, qi_sat[i], (*q2)[i], (*K2)[i]);
      } else {
        rate = rate_model ? rate_model->Rate(qi_sat[i], qi[i], Ki[i]) : Ki[i] * (qi_sat[i] - qi[i]);
      }
      res_qi[i] = ddt_qi[i] * dx[i] - dx[i] * rate;
      if (R_rxn)
        res_qi[i] -= dx[i] * (*R_rxn)[i];
      if (mms_loading)
        res_qi[i] -= dx[i] * (*mms_loading)(CellCentre(domain, i), context.State().residual_time);
    }

    // Ghost cells mirror the first/last *bed* cell.
    const int first_bed = bed.GetFirstBedCellIndex();
    const int last_bed = bed.GetLastBedCellIndex();
    res_qi[0] = qi[0] - qi[first_bed];
    res_qi[N - 1] = qi[N - 1] - qi[last_bed];
  }

  // Slow-site loading q2 of a dual-rate LDF component:
  //   dq2/dt = k2 ((1 - phi) q* - q2).
  void UpdateSlowAdsorbedConcentration(RunContext& context, AdsorbentID ads_id, Component component) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    const auto& bed = udata->bed;

    auto& eq = state.ads_concentration_slow.at(ads_id).at(component);
    auto& q2 = eq.var;
    auto& ddt_q2 = eq.ddt_var;
    auto& res_q2 = eq.res_var;
    const auto& qi_sat = state.eq_ads_concentration.at(ads_id).at(component).var;
    const auto& K2 = state.slow_mass_transfer_coefficient.at(ads_id).at(component).var;
    const double phi = state.FastSiteFraction(ads_id, component);

    const auto& domain = state.domain_vectors;
    const auto& dx = domain.cell_width;
    const auto& is_void = domain.is_void_cell;
    const auto* mask = state.GetAdsorbentMask(ads_id);

    const int N = (int)q2.size();
    for (int i = 1; i < N - 1; ++i) {
      if (i < (int)is_void.size() && is_void[i]) continue;
      if (mask && !(*mask)[i]) continue;
      res_q2[i] = ddt_q2[i] * dx[i] - dx[i] * DualRateLinearDrivingForce::SlowRate(phi, qi_sat[i], q2[i], K2[i]);
    }

    // Ghost cells mirror the first/last *bed* cell.
    const int first_bed = bed.GetFirstBedCellIndex();
    const int last_bed = bed.GetLastBedCellIndex();
    res_q2[0] = q2[0] - q2[first_bed];
    res_q2[N - 1] = q2[N - 1] - q2[last_bed];
  }

  void UpdateEquilibriumAdsorbedConcentration(RunContext& context, AdsorbentID ads_id, Component component) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& bed = udata->bed;
    auto& fluid = udata->fluid;
    auto& layers = bed.layers_.layers_;

    // Registered once per (adsorbent, component), but all of this adsorbent's
    // components are computed together on the first component's call (so
    // competitive/extended isotherms share their per-cell denominator); the
    // remaining per-component calls for this adsorbent are no-ops.
    if (component != fluid.components_.front())
      return;

    auto& adsorbent = udata->adsorbent_directory.Get(ads_id);
    auto& source = adsorbent.adsorption_source_;
    // Heats of adsorption from the isotherm (HeatOfAdsorptionMode::Isotherm):
    // the isosteric heat at each cell's state, written into the per-cell
    // vector that the energy residuals and the logged energy sources read, so
    // it is current before either uses it. An isothermal run has no energy
    // balance, so it skips them.
    const bool isotherm_heat = !state.IsIsothermal() && source.HasIsothermHeatOfAdsorption();
    auto* dH = isotherm_heat ? &state.domain_vectors.dH_ads.at(ads_id) : nullptr;
    for (auto& layer : layers) {
      if (layer.composition_.find(ads_id) == layer.composition_.end()) continue;
      source.UpdateIsothermAll(state, ads_id, fluid.components_, layer.domain_.start_index, layer.domain_.end_index, &udata->variable_registry);
      if (dH) source.UpdateHeatOfAdsorption(state, ads_id, layer.domain_.start_index, layer.domain_.end_index, *dH);
    }

    // Ghost cells mirror the first/last *bed* cell for this adsorbent's
    // components (skip voids if present).
    const int first_bed = bed.GetFirstBedCellIndex();
    const int last_bed = bed.GetLastBedCellIndex();
    for (auto& [comp, eq] : state.eq_ads_concentration.at(ads_id)) {
      auto& qi_sat = eq.var;
      const int N = (int)qi_sat.size();
      if (first_bed >= 0 && first_bed < N) qi_sat[0] = qi_sat[first_bed];
      if (last_bed >= 0 && last_bed < N) qi_sat[N - 1] = qi_sat[last_bed];
    }
  }

  template <class EOS, class Areas>
  static void UpdateMoleFractionWith(RunContext& context, Component component, const EOS& eos, const Areas& areas) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& bed = udata->bed;
    auto& fluid = udata->fluid;
    auto& domain_vectors = state.domain_vectors;
    
    auto& mole_fraction = state.mole_fraction.at(component);
    auto& yi = mole_fraction.var;
    auto& ddt_yi = mole_fraction.ddt_var;
    auto& res_yi = mole_fraction.res_var;

    const auto& mole_fraction_face = state.mole_fraction_face.at(component);
    const auto& yi_face = mole_fraction_face.var;

    const auto& ads_conc = state.ads_concentration;  // nested: ads_id -> component -> equation
    const auto& cell_ads = domain_vectors.cell_adsorbents;

    const auto& pressure = state.pressure;
    const auto& P = pressure.var;
    const auto& ddt_P = pressure.ddt_var;

    const auto& temperature = state.fluid_temperature;
    const auto& T = temperature.var;
    const auto& ddt_T = temperature.ddt_var;

    auto& velocity = state.velocity;
    auto& u = velocity.var;

    auto& Dax = state.axial_dispersion_coefficient.var;

    // A real gas: the unknown C, its time derivative and the face
    // concentrations (RealGasFields).
    const auto& C_cell = state.concentration.var;
    const auto& ddt_C = state.concentration.ddt_var;
    const auto& C_face = state.real_gas_fields.face_concentration;

    // Per-component dispersion (Equations::PerComponentDispersion): this
    // component's D_ax,i and the face drift sums of UpdateDispersionDrift.
    const bool per_component_dispersion = state.PerComponentDispersion();
    const std::vector<double>* Dax_i =
      per_component_dispersion ? &state.component_axial_dispersion.at(component).var : nullptr;
    const std::vector<double>* drift = per_component_dispersion ? &state.dispersion_drift.var : nullptr;
    const std::vector<double>* face_mole_sum = per_component_dispersion ? &state.dispersion_face_mole_sum : nullptr;
    const DispersionClosure closure = udata->model_options_.dispersion_closure;
    const bool drift_correction = closure == DispersionClosure::kRamshaw;
    // The Maxwell-Stefan closure: this component's face fluxes, which
    // UpdateDispersionDrift has computed for every component.
    const std::vector<double>* closure_flux = nullptr;
    if (per_component_dispersion && closure == DispersionClosure::kMaxwellStefan) {
      const auto& comps = fluid.components_;
      const auto at = std::find(comps.begin(), comps.end(), component);
      closure_flux = &state.dispersion_closure_flux.at(static_cast<size_t>(at - comps.begin()));
    }

    const auto& dx = domain_vectors.cell_width;
    const auto& dV = domain_vectors.volume;
    const auto& A = domain_vectors.area;
    const auto& rho_b = domain_vectors.bulk_density;
    const auto& et = domain_vectors.et;
    const auto& eb = domain_vectors.eb;
    
    // Hoist the per-adsorbent lookup for THIS component out of the cell loop:
    // resolve &(dq/dt) once per adsorbent id (the map is the same object every
    // cell). A bed holds only a few adsorbents, so the per-cell lookup is a short
    // linear scan over a reused buffer (no hashing, no per-call allocation).
    static thread_local std::vector<std::pair<AdsorbentID, const std::vector<double>*>> ddt_q;
    ddt_q.clear();
    for (const auto& [ads_id, comp_map] : ads_conc) {
      auto it = comp_map.find(component);
      if (it != comp_map.end()) ddt_q.emplace_back(ads_id, &it->second.ddt_var);
    }
    auto ddt_q_of = [](AdsorbentID id) -> const std::vector<double>& {
      for (const auto& [ads_id, v] : ddt_q) if (ads_id == id) return *v;
      throw std::out_of_range("UpdateMoleFraction: unknown adsorbent");
    };

    // Manufactured component-balance source [mol/(m3 s)] (verification hook).
    const auto* mms_species = SourceOf(udata->model_options_.manufactured_sources.species, component);

    // Reaction source of this component (null without reactions).
    const std::vector<double>* S_rxn = state.HasReactions() ? &state.component_reaction_source.at(component).var : nullptr;
    // The condensation sink of this component (wall film and liquid hold-up;
    // null when it does not condense).
    const std::vector<double>* S_film = CondensationSink(state, &component);

    // Bed voidage at the face between cells a and b whose harmonic face
    // dispersion coefficient is d_f. Where the two cells share eb it is that
    // eb, so eb_f d_f is the common eb times the face D (and a uniform bed is
    // unchanged bit for bit). Where eb jumps it is the value that makes
    // eb_f d_f the half cells in series of the product eb D, the coefficient
    // of the dispersive flux eb D C dy/dz whose continuity the interface
    // imposes (FaceCoefficient).
    auto face_eb = [&](int a, int b, double d_f) {
      if (eb[a] == eb[b]) return eb[a];
      if (!(d_f > 0.0)) return 0.0;
      return FaceCoefficient(eb[a] * Dax[a], dx[a], eb[b] * Dax[b], dx[b]) / d_f;
    };

    int N = yi.size();
    for (int n = 1; n < N - 1; ++n) { // Interior cells
      // Floor pressure/temperature denominators against a transient non-positive
      // state (no-op for physical P,T; floor << any real value). See constants.h.
      const double Pc = detail::DenomFloor(P[n], constants::kMinDenomPressure);
      const double Tc = detail::DenomFloor(T[n], constants::kMinDenomTemperature);

      double Pe = 0.5 * (P[n] + P[n + 1]);
      double Pw = 0.5 * (P[n] + P[n - 1]);
      double Te = 0.5 * (T[n] + T[n + 1]);
      double Tw = 0.5 * (T[n] + T[n - 1]);
      Te = detail::DenomFloor(Te, constants::kMinDenomTemperature);
      Tw = detail::DenomFloor(Tw, constants::kMinDenomTemperature);

      double u_e = u[n];
      double u_w = u[n - 1];

      double yie = yi_face[n];
      double yiw = yi_face[n - 1];

      // The component balance divided by C, times -dx: the accumulation
      // et d(C y_i)/dt / C = et (dy_i/dt + y_i dC/dt / C). A real gas takes
      // the unknown's own dC/dt (exact for any EOS); the ideal gas expands
      // dC/dt / C = dP/dt / P - dT/dt / T. Every flux and source of a real
      // gas is over the cell's C (Cc), every face flux has the face's C_f.
      double acc;
      [[maybe_unused]] double Cc = 0.0;
      if constexpr (EOS::kRealGas) {
        Cc = detail::DenomFloor(C_cell[n], kMinDenomConcentration);
        acc = dx[n] * et[n] * (-ddt_yi[n] - yi[n] * ddt_C[n] / Cc);
      } else {
        acc = dx[n] * et[n] * (-ddt_yi[n] - eos.ApplyDlnCdP(yi[n], Pc, Tc) * ddt_P[n]
                               + eos.ApplyMinusDlnCdT(yi[n], Tc, Pc) * ddt_T[n]);
      }
      // A face flux k (C_f / C_c) / h and a volumetric source dx S / C_c.
      auto dispersive = [&](double Pf, double Tf, int face, double a, double k, double h, double dy) {
        if constexpr (EOS::kRealGas) return (a * k / h) * (C_face[face] / Cc) * dy;
        else return eos.DispersiveFlux(Pc, Tc, Pf, Tf, a, k, h, dy);
      };
      auto dispersive_flux = [&](double Pf, double Tf, int face, double h, double J_f) {
        if constexpr (EOS::kRealGas) return (C_face[face] / Cc) * J_f / h;
        else return eos.DispersiveFlux(Pc, Tc, Pf, Tf, h, J_f);
      };
      auto convective = [&](double Pf, double Tf, int face, double y_f, double u_f) {
        if constexpr (EOS::kRealGas) return (C_face[face] / Cc) * (y_f * u_f);
        else return eos.ConvectiveFlux(Pc, Tc, Pf, Tf, y_f, u_f);
      };
      auto over_C = [&](double S) {
        if constexpr (EOS::kRealGas) return dx[n] * S / Cc;
        else return eos.SourceOverConcentration(Tc, Pc, dx[n], S);
      };

      double fe = dx[n + 1] / (dx[n] + dx[n + 1]);
      double fw = dx[n] / (dx[n - 1] + dx[n]);

      double d_e = 1 / ((1 - fe) / Dax[n] + fe / Dax[n + 1]);
      double d_w = 1 / ((1 - fw) / Dax[n - 1] + fw / Dax[n]);

      // Danckwerts boundary faces: no dispersive flux crosses the two faces
      // of the bed (n == 1 west, n == N - 2 east), so the species flux through
      // a boundary face is the convective u C y_f alone, with y_f the boundary
      // value (the ghost cell the boundary condition sets). At an outlet or a
      // closed end the ghost mirrors the first cell and the term was zero
      // anyway; at an inlet the ghost holds the feed composition, and a
      // dispersive eb D C (y_1 - y_in) / dx would otherwise carry species into
      // the bed on top of the feed u C y_in, unseen by the stream logs (the
      // component balance then fails to close by an amount proportional to D).
      //
      // An interior face carries the flux eb_f d_f C_f (y_b - y_a) / h_f, with
      // h_f the distance between the two cell centres and one face value of
      // each coefficient (face_eb), times this cell's residual scaling
      // R T_n / P_n. The flux is then the same for the two cells that share
      // the face, so what one loses the other gains, also where the cell
      // width or the bed voidage jumps (a layer interface).
      double D_e, D_w;
      if (!per_component_dispersion) {
        D_e = (n == N - 2) ? 0.0
          : dispersive(Pe, Te, n, face_eb(n, n + 1, d_e), d_e, FaceSpacing(dx[n], dx[n + 1]), yi[n + 1] - yi[n]);
        D_w = (n == 1) ? 0.0
          : dispersive(Pw, Tw, n - 1, face_eb(n - 1, n, d_w), d_w, FaceSpacing(dx[n - 1], dx[n]),
                       yi[n] - yi[n - 1]);
      } else {
        // Each component its own D_ax,i, with the drift correction that keeps
        // the dispersive molar fluxes summing to zero (Ramshaw 1990, molar
        // frame): through the face between cells a and b the flux is
        //   (C_f / h_f) [k_i,f (y_i,b - y_i,a) - y^_i,f S_f],
        // with k_i,f the face eb D_ax,i, S_f = sum_j k_j,f (y_j,b - y_j,a) and
        // y^_i,f the mean face mole fraction normalised over the components,
        // so that the fluxes of all components sum to zero to round-off even
        // where the solver's sum of y is not exactly 1. With equal D_ax,i the
        // correction is k_f y^_i,f sum_j (y_j,b - y_j,a), zero to within the
        // solver tolerance. Under the Maxwell-Stefan closure (testing only)
        // the face fluxes come from UpdateDispersionDrift instead.
        const auto& Di = *Dax_i;
        auto face_flux = [&](int a, int b) {
          if (closure_flux) return (*closure_flux)[a];
          const double y_sum = (*face_mole_sum)[a];
          const double y_hat = y_sum > 0.0 ? 0.5 * (yi[a] + yi[b]) / y_sum : 0.0;
          const double correction = drift_correction ? y_hat * (*drift)[a] : 0.0;
          return DispersionFaceCoefficient(Di, eb, dx, a, b) * (yi[b] - yi[a]) - correction;
        };
        D_e = (n == N - 2) ? 0.0
          : dispersive_flux(Pe, Te, n, FaceSpacing(dx[n], dx[n + 1]), face_flux(n, n + 1));
        D_w = (n == 1) ? 0.0
          : dispersive_flux(Pw, Tw, n - 1, FaceSpacing(dx[n - 1], dx[n]), face_flux(n - 1, n));
      }

      double F_e = convective(Pe, Te, n, yie, u_e);
      double F_w = convective(Pw, Tw, n - 1, yiw, u_w);

      // Adsorption source for this component, summed over the adsorbents present
      // in this cell, each weighted by its own bulk density: sum_k rho_b,k * dq_k/dt.
      double rho_b_ddt_q = 0.0;
      for (const auto& ca : cell_ads[n]) {
        rho_b_ddt_q += ca.bulk_density * ddt_q_of(ca.id)[n];
      }
      double adsorption_source = over_C(rho_b_ddt_q);

      res_yi[n] =
        acc                                           // Accumulation
        + (areas.Top(n, D_e) - areas.Bottom(n, D_w))  // Diffusion
        - (areas.Top(n, F_e) - areas.Bottom(n, F_w))  // Convection
        - adsorption_source;                          // Source

      // The residual is minus the balance times R T dx / P, as the
      // adsorption source above.
      if (mms_species)
        res_yi[n] += over_C((*mms_species)(CellCentre(domain_vectors, n), context.State().residual_time));

      // Reaction source S_i [mol/(m3 s)] (UpdateReactions), the same scaling.
      if (S_rxn)
        res_yi[n] += over_C((*S_rxn)[n]);

      // Condensation sink S_w + S_L [mol/(m3 s)], the same scaling.
      if (S_film)
        res_yi[n] -= over_C((*S_film)[n]);
    }
  }

  void UpdateMoleFraction(RunContext& context, Component component) {
    UserData* udata = &context.Data();
    WithEquationOfState(context.Eq().equation_of_state,
                        [&](const auto& eos) {
                          WithCellAreas(context.Eq().domain_vectors, [&](const auto& areas) {
                            UpdateMoleFractionWith(context, component, eos, areas);
                          });
                        });
  }

  void UpdateMoleFractionFaceUpwind(RunContext& context, Component component) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& yi_face = state.mole_fraction_face.at(component).var;
    const auto& yi = state.mole_fraction.at(component).var;
    const auto& u = state.velocity.var;

    int N = yi_face.size();
    for (int n = 0; n < N; ++n) { 
      double yi_f = UpwindFace(u[n], [&] { return yi[n]; }, [&] { return yi[n + 1]; });
      yi_face[n] = yi_f;
    }
  }

  namespace {
    // A cell whose value sits on a face rather than at a cell centre: the
    // ghost cells (Dirichlet inlet composition, or a copy of the end cell at
    // an outlet; either way the value at the bed-end face) and the lumped,
    // well-mixed void cells. A reconstruction may not interpolate through
    // such a cell as if it held a linear profile.
    inline bool IsLumpedCell(const DomainVectors& dv, int cell, int last_cell) {
      return cell <= 0 || cell >= last_cell || dv.IsVoidCell(static_cast<size_t>(cell));
    }

    // Bound a reconstructed interior face value y_f between the two cells
    // y_a, y_b that share the face: to [0, 1], widened to take in the two
    // cells' own values. A reconstruction can overshoot where a cell is a
    // local extremum (WENO's upwind extrapolation 3/2 y_c - 1/2 y_cu gives
    // -0.17 on the cells 0.45, 0, 1), and the bound stops that from carrying
    // a negative or > 1 composition. It must not be tighter than the cells
    // themselves, though: a component absent from the feed and the bed sits
    // at round-off around zero (and a pure one around one), and a plain
    // [0, 1] clamp zeroed the face of every cell whose value or stencil had
    // drifted marginally negative. Those cells could then not pass their
    // content on (the face, and its derivative, were zero), so negative
    // round-off was trapped while positive round-off left the bed, the
    // component drifted to -6e-10 (a few percent of its absolute tolerance),
    // and the face switching between clamped and free as Newton iterated
    // stalled the iteration: up to 25 times more steps than upwind, nearly
    // all after convergence failures (WP20-4). A face value between the two
    // cells it separates is never an overshoot, so allowing it keeps the
    // upwind behaviour of round-off (carried along and out) and leaves every
    // in-range profile exactly as [0, 1] did.
    inline double BoundFace(double y_f, double y_a, double y_b) {
      return std::clamp(y_f, std::min({0.0, y_a, y_b}), std::max({1.0, y_a, y_b}));
    }

    // Third-order WENO face value (Jiang and Shu 1996, k = 2; the scheme of
    // Haghpanah et al. 2013 and Yancy-Caballero et al. 2020, PEESEgroup/PSA
    // CycleSteps/WENO.m) at the face between cell c and its downwind
    // neighbour cd, reconstructed from the upwind side. cu is the cell
    // upwind of c. Two candidate face values, both linear in y:
    //   stencil {c, cd}: interpolation, y_c + (y_cd - y_c) dx_c / (dx_c + dx_cd)
    //   stencil {cu, c}: extrapolation, y_c + (y_c - y_cu) dx_c / (dx_cu + dx_c)
    // (uniform grid: (y_c + y_cd)/2 and 3/2 y_c - 1/2 y_cu), with linear
    // weights 2/3 and 1/3 and smoothness indicators beta = (slope * dx_c)^2
    // (uniform grid: (y_cd - y_c)^2 and (y_c - y_cu)^2). When cu is a lumped
    // cell its value sits on the face of c, half a cell away, so the
    // extrapolation becomes 2 y_c - y_cu with beta = (2 (y_c - y_cu))^2,
    // exactly the reference's first interior face.
    //
    // eps_rel > 0 selects the scaled-epsilon variant (AdvectionScheme::
    // WENOScaled): epsilon = 1e-12 + eps_rel s^2, with s the stencil's scale
    // min(max y, 1 - min y) (the distance of the stencil from the nearer bound
    // of [0, 1], so that y and 1 - y get the same weights). Where the profile
    // varies by less than about sqrt(eps_rel) s per cell the weights stay
    // near the linear ones (2/3, 1/3), the dissipative third-order
    // upwind-biased reconstruction; a front steeper than that still gets the
    // nonlinear weights. With the absolute epsilon of WENO, a nearly flat
    // profile of any size gets fully nonlinear weights that can lean on the
    // central stencil, and behind a steep reaction front the product then
    // carries undamped ripples that IDA has to resolve (issue #356). eps_rel =
    // 0 is WENO itself, with the same arithmetic.
    inline double WenoFace(double y_cu, double y_c, double y_cd,
                           double dx_cu, double dx_c, double dx_cd, bool cu_lumped,
                           double eps_rel = 0.0) {
      constexpr double kEps = 1e-12;
      double eps = kEps;
      if (eps_rel > 0.0) {
        const double s = std::max(0.0, std::min(std::max({y_cu, y_c, y_cd}), 1.0 - std::min({y_cu, y_c, y_cd})));
        eps = kEps + eps_rel * s * s;
      }
      const double h_up = cu_lumped ? 0.5 * dx_c : 0.5 * (dx_cu + dx_c);
      const double h_dn = 0.5 * (dx_c + dx_cd);
      const double s_up = (y_c - y_cu) / h_up;   // slope on the upwind stencil
      const double s_dn = (y_cd - y_c) / h_dn;   // slope on the central stencil
      const double cand_up = y_c + 0.5 * dx_c * s_up;
      const double cand_dn = y_c + 0.5 * dx_c * s_dn;
      const double beta_up = (s_up * dx_c) * (s_up * dx_c);
      const double beta_dn = (s_dn * dx_c) * (s_dn * dx_c);
      const double alpha_up = (1.0 / 3.0) / ((beta_up + eps) * (beta_up + eps));
      const double alpha_dn = (2.0 / 3.0) / ((beta_dn + eps) * (beta_dn + eps));
      return (alpha_up * cand_up + alpha_dn * cand_dn) / (alpha_up + alpha_dn);
    }
  }

  void UpdateMoleFractionFaceWENO(RunContext& context, Component component) {
    UserData* udata = &context.Data();
    // The scaled-epsilon variant shares everything but the weights' epsilon.
    const double eps_rel =
        udata->settings.advection_scheme_ == AdvectionScheme::WENOScaled ? kWenoScaledRelativeEpsilon : 0.0;
    auto& state = context.Eq();
    auto& yi_face = state.mole_fraction_face.at(component).var;
    const auto& yi = state.mole_fraction.at(component).var;
    const auto& u = state.velocity.var;
    const auto& dv = state.domain_vectors;
    const auto& dx = dv.cell_width;

    // Face n lies between cells n and n + 1; cells 0 and N are the ghosts.
    const int N = static_cast<int>(yi_face.size());
    for (int n = 0; n < N; ++n) {
      // Positive velocity: reconstruct from the left (cells n - 1, n, n + 1).
      // A reconstruction can overshoot where a cell is a local extremum and
      // produce a face mole fraction outside [0, 1]: the reconstructed value
      // is bounded to [0, 1], widened to the two cells' own values (see
      // BoundFace), so an overshoot cannot inject a negative or > 1
      // composition while round-off in the cells is still carried along as
      // under Upwind. Each face is single-valued, so every species stays
      // conserved. The upwind faces below are NOT bounded, as under Upwind:
      // the bed-end faces are not rescaled to the upwind cell's sum (see
      // RescaleInteriorMoleFractionFaces), and clamping an end cell's value
      // (a pure-N2 outlet at y = 1 + 1e-9) made the outlet face sum to one
      // instead of the cell's sum, so the cell's departure from one was no
      // longer carried out of the bed but grew with the outflow (WP20-1).
      auto left_biased = [&]() {
        // Upwind cell lumped (ghost: the inlet face value; void: well mixed,
        // its outflow has its composition) or downwind cell lumped (the
        // outlet face, or the inlet of a void): the upwind value, as the
        // reference's boundary faces. This keeps the boundary fluxes equal to
        // the stream integrals the cycle balance and KPIs are built from.
        if (IsLumpedCell(dv, n, N) || IsLumpedCell(dv, n + 1, N)) return yi[n];
        return BoundFace(WenoFace(yi[n - 1], yi[n], yi[n + 1], dx[n - 1], dx[n], dx[n + 1],
                                  IsLumpedCell(dv, n - 1, N), eps_rel), yi[n], yi[n + 1]);
      };
      // Negative velocity: mirror image (cells n + 2, n + 1, n).
      auto right_biased = [&]() {
        if (IsLumpedCell(dv, n + 1, N) || IsLumpedCell(dv, n, N)) return yi[n + 1];
        return BoundFace(WenoFace(yi[n + 2], yi[n + 1], yi[n], dx[n + 2], dx[n + 1], dx[n],
                                  IsLumpedCell(dv, n + 2, N), eps_rel), yi[n], yi[n + 1]);
      };
      yi_face[n] = UpwindFace(u[n], left_biased, right_biased);
    }
  }

  namespace {
    // Van Leer face value at the face between cell c and its downwind
    // neighbour cd, from the upwind side (cu upwind of c):
    // y_c + phi(r)/2 (y_cd - y_c), r = upwind slope / downwind slope,
    // phi(r) = (r + |r|)/(1 + |r|). r = a b / (b^2 + delta) is the ratio a/b
    // written so that it is the same for y and 1 - y (a two-component face
    // pair sums to one) and goes smoothly to 0 when b vanishes. A lumped cu
    // (ghost or void) sits on the face of c, half a cell away, which doubles
    // its slope.
    //
    // delta sets the scale of differences below which the limiter is smooth:
    // |a|, |b| ~ sqrt(delta) = 1e-6, a hundred times the absolute tolerance of
    // a mole fraction (1e-8). The limiter has a kink at r = 0 (a local
    // extremum), and with delta = 1e-24 it switched on differences down to
    // 1e-12: trace components (a 1 ppm product, a 1e-7 reactant slip behind a
    // fast reaction front, round-off wiggles of an absent component) toggled
    // it between Newton iterations, far below anything the error test sees.
    // A reverse-flow catalytic combustor took 730 Newton convergence failures
    // in 6 cycles (Upwind: 3); with 1e-12 it took 6. Differences of profiles
    // that matter (>= 1e-5) see r change by at most 1 % (GitHub issue #348).
    inline double VanLeerFace(double y_cu, double y_c, double y_cd, bool cu_lumped) {
      constexpr double delta = 1e-12;
      const double a = (cu_lumped ? 2.0 : 1.0) * (y_c - y_cu);
      const double b = y_cd - y_c;
      const double r = a * b / (b * b + delta);
      const double phi = (r + std::abs(r)) / (1.0 + std::abs(r));
      return y_c + 0.5 * phi * b;
    }

    // The convective face temperature of the energy balances, reconstructed
    // with the scheme the mole fractions use, so that T has the scheme's order
    // of accuracy too. Same stencils and the same faces left upwind: a face of
    // a lumped cell (a ghost or a void cell) takes the upwind value, and so
    // does every face under Upwind. Two differences from the mole fractions:
    //   * the temperature ghost cell does not hold the face value (it is set
    //     so that the mean of the ghost and the first cell is the boundary
    //     temperature), so the upstream value of a bed-end face, and the value
    //     a ghost contributes as the far cell of a reconstruction, is that
    //     mean (see BoundaryFaceUpstreamT);
    //   * the face value is not bounded: a temperature has no [0, 1] range,
    //     and the van Leer face lies between its two cells anyway;
    //   * the reconstruction acts on T / T_c, T_c the upwind cell's
    //     temperature, and the face value is scaled back. WENO's epsilon and
    //     van Leer's delta are absolute and sized for mole fractions of order
    //     one; on kelvin they put the noise-level differences of a nearly
    //     flat profile in the range where the weights switch, which made the
    //     residual noisy (more steps, run-to-run scatter). Relative to T_c a
    //     temperature has the scale of a mole fraction, and both
    //     reconstructions are otherwise homogeneous of degree one;
    //   * WENOScaled reconstructs the temperature with plain WENO: its scaled
    //     epsilon is for the product ripples of the species balances behind a
    //     reaction front (see WenoFace), and its bound-relative scale has no
    //     meaning for T / T_c.
    // T_face[i] and T_face[i - 1] are the east and west faces of cell i, so
    // both cells of a face see the same value. The stencil reaches two cells
    // on either side, as the mole fractions' do, which the Jacobian band of
    // the high-order schemes already covers (BandReach in coupled_solver.cpp).
    void ConvectiveFaceTemperatures(const RunContext& context, const std::vector<double>& T,
                                    std::vector<double>& T_face) {
      const UserData* udata = &context.Data();
      const auto& u = context.Eq().velocity.var;
      const auto& dv = context.Eq().domain_vectors;
      const auto& dx = dv.cell_width;
      const AdvectionScheme scheme = udata->settings.advection_scheme_;
      const int last = static_cast<int>(T.size()) - 1;  // the second ghost; faces 0 .. last - 1
      T_face.resize(static_cast<size_t>(std::max(last, 0)));
      // Value of a lumped far cell at the face it shares with its bed neighbour.
      auto lumped_value = [&](int cell, int neighbour) {
        return (cell == 0 || cell == last) ? 0.5 * (T[cell] + T[neighbour]) : T[cell];
      };
      for (int n = 0; n < last; ++n) {
        // Positive velocity: from the left (cells n - 1, n, n + 1).
        auto left_biased = [&]() {
          const double upwind = (n == 0) ? 0.5 * (T[0] + T[1]) : T[n];
          if (scheme == AdvectionScheme::Upwind || IsLumpedCell(dv, n, last) || IsLumpedCell(dv, n + 1, last))
            return upwind;
          const bool cu_lumped = IsLumpedCell(dv, n - 1, last);
          const double T_cu = cu_lumped ? lumped_value(n - 1, n) : T[n - 1];
          const double s = T[n];
          return s * ((scheme == AdvectionScheme::WENO || scheme == AdvectionScheme::WENOScaled)
                          ? WenoFace(T_cu / s, 1.0, T[n + 1] / s, dx[n - 1], dx[n], dx[n + 1], cu_lumped)
                          : VanLeerFace(T_cu / s, 1.0, T[n + 1] / s, cu_lumped));
        };
        // Negative velocity: mirror image (cells n + 2, n + 1, n).
        auto right_biased = [&]() {
          const double upwind = (n + 1 == last) ? 0.5 * (T[n] + T[last]) : T[n + 1];
          if (scheme == AdvectionScheme::Upwind || IsLumpedCell(dv, n + 1, last) || IsLumpedCell(dv, n, last))
            return upwind;
          const bool cu_lumped = IsLumpedCell(dv, n + 2, last);
          const double T_cu = cu_lumped ? lumped_value(n + 2, n + 1) : T[n + 2];
          const double s = T[n + 1];
          return s * ((scheme == AdvectionScheme::WENO || scheme == AdvectionScheme::WENOScaled)
                          ? WenoFace(T_cu / s, 1.0, T[n] / s, dx[n + 2], dx[n + 1], dx[n], cu_lumped)
                          : VanLeerFace(T_cu / s, 1.0, T[n] / s, cu_lumped));
        };
        T_face[static_cast<size_t>(n)] = UpwindFace(u[static_cast<size_t>(n)], left_biased, right_biased);
      }
    }

    // The species fluxes add up to the total-mass flux only if the face mole
    // fractions sum to what the total balance carries. Upwind faces sum to the
    // upwind cell's sum, so a departure of the cell sum from one (which no
    // equation restores: every species and the total have their own balance)
    // is simply carried along and out of the bed. The nonlinear
    // reconstructions (WENO, van Leer), built component by component, do not
    // keep that sum, and worse, their linearisation about a steep front
    // weights the downwind cell, so a departure of the cell sum grows instead
    // of being carried: van Leer drove the cell sum to 90 in a CO2/N2
    // breakthrough. Rescaling each interior face so that its mole fractions
    // sum to the (smoothed) upwind cell's sum restores the upwind behaviour of
    // the sum while keeping the high-order profile of each component. Each
    // face stays single-valued, so every species stays conserved; the bed-end
    // faces are upwind already (and unclamped, so they keep the upwind cell's
    // sum exactly). Called after the last component's faces are
    // computed (the face equations run in the fluid's component order, see
    // Equations::Initialise); the coupling of each face to every component
    // over the stencil is why the high-order schemes widen the Jacobian band
    // (see BandReach in coupled_solver.cpp).
    void RescaleInteriorMoleFractionFaces(RunContext& context) {
      UserData* udata = &context.Data();
      auto& state = context.Eq();
      auto& faces = state.mole_fraction_face;
      if (faces.size() < 2) return;
      const auto& u = state.velocity.var;
      const int N = static_cast<int>(faces.begin()->second.var.size());
      for (int n = 1; n < N - 1; ++n) {
        double face_sum = 0.0, left_sum = 0.0, right_sum = 0.0;
        for (const auto& [comp, eq] : faces) {
          face_sum += eq.var[n];
          const auto& y = state.mole_fraction.at(comp).var;
          left_sum += y[n];
          right_sum += y[n + 1];
        }
        if (!(face_sum > 0.0)) continue;
        const double target = UpwindFace(u[n], [&] { return left_sum; }, [&] { return right_sum; });
        const double scale = target / face_sum;
        for (auto& [comp, eq] : faces) { (void)comp; eq.var[n] *= scale; }
      }
    }
  }

  void UpdateMoleFractionFaceVanLeer(RunContext& context, Component component) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& yi_face = state.mole_fraction_face.at(component).var;
    const auto& yi = state.mole_fraction.at(component).var;
    const auto& u = state.velocity.var;
    const auto& dv = state.domain_vectors;

    // Same stencil and boundary treatment as UpdateMoleFractionFaceWENO: the
    // bed-end faces and the faces of void cells take the upwind value,
    // unbounded. The limited face value lies between its two cells, so
    // BoundFace leaves it unchanged; a plain [0, 1] clamp acted only on
    // round-off in a cell marginally outside [0, 1], where it trapped that
    // round-off (a 4 to 15 times slower run with an absent component,
    // WP20-4).
    const int N = static_cast<int>(yi_face.size());
    for (int n = 0; n < N; ++n) {
      auto left_biased = [&]() {
        if (IsLumpedCell(dv, n, N) || IsLumpedCell(dv, n + 1, N)) return yi[n];
        return BoundFace(VanLeerFace(yi[n - 1], yi[n], yi[n + 1], IsLumpedCell(dv, n - 1, N)), yi[n], yi[n + 1]);
      };
      auto right_biased = [&]() {
        if (IsLumpedCell(dv, n + 1, N) || IsLumpedCell(dv, n, N)) return yi[n + 1];
        return BoundFace(VanLeerFace(yi[n + 2], yi[n + 1], yi[n], IsLumpedCell(dv, n + 2, N)), yi[n], yi[n + 1]);
      };
      yi_face[n] = UpwindFace(u[n], left_biased, right_biased);
    }
  }

  // Dispatch the convective face reconstruction to the scheme selected in the
  // solver settings. Upwind is the default; WENO and van Leer are higher-order
  // interior reconstructions. All three write the same face variable, so the
  // choice is a drop-in swap that leaves the conserved cell state untouched.
  // The high-order interior faces are rescaled to the upwind cell's sum of
  // mole fractions once the last component's are computed (see
  // RescaleInteriorMoleFractionFaces).
  void UpdateMoleFractionFace(RunContext& context, Component component) {
    UserData* udata = &context.Data();
    switch (udata->settings.advection_scheme_) {
      case AdvectionScheme::WENO:
      case AdvectionScheme::WENOScaled:
        UpdateMoleFractionFaceWENO(context, component);
        break;
      case AdvectionScheme::VanLeer:
        UpdateMoleFractionFaceVanLeer(context, component);
        break;
      case AdvectionScheme::Upwind:
      default:
        UpdateMoleFractionFaceUpwind(context, component);
        return;
    }
    const auto& components = udata->fluid.components_;
    if (!components.empty() && component == components.back())
      RescaleInteriorMoleFractionFaces(context);
  }

  void UpdateMassTransferCoefficient(RunContext& context, AdsorbentID ads_id, Component component){
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& bed = udata->bed;
    auto& fluid = udata->fluid;

    auto& adsorbent = udata->adsorbent_directory.Get(ads_id);
    auto& source = adsorbent.adsorption_source_;
    for (auto& layer : bed.layers_.layers_) {
      if (layer.composition_.find(ads_id) == layer.composition_.end()) continue;
      source.UpdateMassTransferCoefficient(state, ads_id, component, fluid, layer, &udata->variable_registry,
                                          adsorbent.solid_density_.Get());
    }

    ZeroVoidCellsAndMirrorGhosts(state.mass_transfer_coefficient.at(ads_id).at(component).var, bed);
  }

  void UpdateSlowMassTransferCoefficient(RunContext& context, AdsorbentID ads_id, Component component) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& bed = udata->bed;
    auto& adsorbent = udata->adsorbent_directory.Get(ads_id);
    auto& source = adsorbent.adsorption_source_;
    for (auto& layer : bed.layers_.layers_) {
      if (layer.composition_.find(ads_id) == layer.composition_.end()) continue;
      source.UpdateSlowMassTransferCoefficient(state, ads_id, component, udata->fluid, layer,
                                               &udata->variable_registry, adsorbent.solid_density_.Get());
    }
    ZeroVoidCellsAndMirrorGhosts(state.slow_mass_transfer_coefficient.at(ads_id).at(component).var, bed);
  }

  // D_m,i of each component of a fluid of three or more components: Wilke's
  // equation over the binary D_ij (Wilke 1950; Blanc's law in the trace limit),
  // with a smooth floor on the partner mole fractions (WilkeMixtureDiffusivity
  // in binary_diffusion_model.h). The floor keeps D_m,i finite and > 0 in a
  // cell of pure i, where the plain formula is 0 / 0.
  static void UpdateWilkeMixtureDiffusivity(RunContext& context, Component component) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& fluid = udata->fluid;

    const auto& P = state.pressure.var;
    auto& Dm = state.molecular_diffusion;

    auto& bed = udata->bed;
    // The pair table is already refreshed once by the caller
    // (UpdateMolecularDiffusionCoefficient) before this loop runs, so do NOT
    // recompute it here — that would repeat the expensive Neufeld pow/exp pass
    // once per component per residual evaluation.
    auto& diffusion_coefficients = bed.equations_.binary_diffusion_model_.m_DiffusionCoefficients;

    // Hoist the per-partner string-keyed lookups out of the cell loop: for this
    // component, resolve each partner's mole-fraction vector and binary-Dij
    // vector once (fluid.components_ order preserved → bit-identical sums).
    struct Partner { const std::vector<double>* yj; const std::vector<double>* Dij; };
    static thread_local std::vector<Partner> partners;
    static thread_local std::vector<double> y_cell, D_cell;
    partners.clear();
    partners.reserve(fluid.components_.size());
    for (const std::string& comp_j : fluid.components_) {
      if (comp_j == component) continue;
      partners.push_back({ &state.mole_fraction.at(comp_j).var,
                           &diffusion_coefficients[{component, comp_j}].Dm_ij });
    }
    const size_t n_partners = partners.size();
    y_cell.resize(n_partners);
    D_cell.resize(n_partners);
    auto& Dmi = Dm.at(component).var;

    for (size_t n = 0; n < P.size(); ++n) {
      for (size_t j = 0; j < n_partners; ++j) {
        y_cell[j] = (*partners[j].yj)[n];
        D_cell[j] = (*partners[j].Dij)[n];
      }
      Dmi[n] = WilkeMixtureDiffusivity(y_cell.data(), D_cell.data(), n_partners);
    }
  }

  void UpdateMolecularDiffusionCoefficient(RunContext& context, Component component){
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& fluid = udata->fluid;
    auto& bed = udata->bed;

    size_t number_of_components = fluid.components_.size();

    const auto& P = state.pressure.var;
    const auto& T = state.fluid_temperature.var;
    auto& Dm = state.molecular_diffusion;
    
    if (number_of_components == 0)
      return;

    // This update is registered once per component, but a single evaluation
    // fills every component's coefficients (binary_diffusion_model_.Update
    // recomputes the whole pair table over all cells, with a pow + 3 exp per
    // cell). Do all the work on the first component's call and make the
    // remaining per-component calls no-ops — otherwise the expensive Neufeld
    // omega recompute runs once per component per residual evaluation.
    if (component != fluid.components_.front())
      return;

    // A liquid: the Wilke-Chang diffusivity of each component in the solvent
    // (the first component), D_i = 7.4e-8 (phi M_B)^0.5 T / (mu_B V_A,i^0.6),
    // or the user's constant D_i (fluid.solute_diffusivity, > 0).
    if (state.IsLiquid()) {
      const LiquidProperties& solvent = *fluid.SolventLiquidProperties();
      const double phi = fluid.AssociationFactor();
      const double M_B = fluid.molar_mass_.at(fluid.Solvent());
      for (const auto& comp : fluid.components_) {
        auto& Dmi = Dm.at(comp).var;
        const double D_user = fluid.SoluteDiffusivity(comp);
        if (D_user > 0.0) {
          std::fill(Dmi.begin(), Dmi.end(), D_user);
          continue;
        }
        const double V_A = fluid.SoluteMolarVolume(comp);
        for (size_t n = 0; n < Dmi.size(); ++n)
          Dmi[n] = WilkeChangDiffusivity(phi, M_B, T[n], LiquidViscosity(solvent, T[n]), V_A);
      }
      return;
    }

    bed.equations_.binary_diffusion_model_.Update(T, P);
    auto& diffusion_coefficients = bed.equations_.binary_diffusion_model_.m_DiffusionCoefficients;

    if (number_of_components == 1) {
      // Pure fluid: D_m is the self-diffusion coefficient from the {i, i} pair
      // stored by BinaryDiffusionCoefficientModel::Initialise.
      const auto& component1 = fluid.components_[0];
      const auto& Dm_ii = diffusion_coefficients[{component1, component1}].Dm_ij;
      auto& Dm1 = Dm.at(component1).var;
      const int N = (int)P.size();
      for (int n = 0; n < N; ++n) {
        Dm1[n] = Dm_ii[n];
      }

      return;
    }

    if (number_of_components == 2) {
      const auto& component1 = fluid.components_[0];
      const auto& component2 = fluid.components_[1];
      // Hoist the string-pair map lookup and the destination vectors out of the
      // per-cell loop; the inner loop is then a plain copy.
      const auto& Dm_ij = diffusion_coefficients[{component1, component2}].Dm_ij;
      auto& Dm1 = Dm.at(component1).var;
      auto& Dm2 = Dm.at(component2).var;
      const int N = (int)P.size();
      for (int n = 0; n < N; ++n) {
        Dm1[n] = Dm_ij[n];
        Dm2[n] = Dm_ij[n];
      }

      return;
    }

    // Three or more components
    for (const auto& comp : fluid.components_) {
      UpdateWilkeMixtureDiffusivity(context, comp);
    }
  }

  void UpdateTotalMoleFraction(RunContext& context) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& y_total = state.total_mole_fraction.var;
    
    size_t N = y_total.size();
    for (size_t i = 0; i < N; ++i) {
      y_total[i] = 0.0;
    }
    
    for (const auto& [component, yi_eq] : state.mole_fraction) {
      const auto& yi = yi_eq.var;
      for (size_t i = 0; i < N; ++i) {
        y_total[i] += yi[i];
      }
    }
  }


  void UpdateFluidDensity(RunContext& context) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& fluid = udata->fluid;
    auto& rho = state.fluid_density.var;
    auto& molar_concentration = state.molar_concentration;

    // Resolve (C_i, M_i) once per component, in map order (bit-identical sum).
    static thread_local std::vector<std::pair<const std::vector<double>*, double>> terms;
    terms.clear();
    for (const auto& [component, Ci] : molar_concentration)
      terms.emplace_back(&Ci.var, fluid.molar_mass_.at(component));

    for (int n = 0; n < rho.size(); ++n) {
      rho[n] = 0;
      for (const auto& [ci, Mi] : terms) {
        rho[n] += (*ci)[n] * Mi;
      }
    }
  }
  
  void UpdateViscosity(RunContext& context) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& viscosity = state.viscosity.var;
    auto& temperature = state.fluid_temperature.var;
    auto& mole_fraction_map = state.mole_fraction;

    // CONSTANT viscosity mode: the user's mixture value everywhere.
    const double mu_const = udata->fluid.ConstantViscosity();
    if (mu_const > 0.0) {
      std::fill(viscosity.begin(), viscosity.end(), mu_const);
      return;
    }

    // A liquid: the solvent's viscosity at the cell temperature (a dilute
    // solution; LiquidViscosity, Vogel).
    if (context.Eq().IsLiquid()) {
      const LiquidProperties& solvent = *udata->fluid.SolventLiquidProperties();
      for (size_t n = 0; n < viscosity.size(); ++n) viscosity[n] = LiquidViscosity(solvent, temperature[n]);
      return;
    }

    // Mole-fraction weighted mixing rule mu = sum_i y_i * mu_i(T). Resolve each
    // component's mole-fraction vector and its hard-coded mu_i(T) coefficients
    // ONCE (out of the cell loop) so the per-cell inner loop is pure arithmetic —
    // no CoolProp calls and no string/map lookups on the solver hot path.
    static thread_local std::vector<std::pair<const std::vector<double>*, const std::array<double, 5>*>> comps;
    comps.clear();
    for (auto& [component, mole_fraction] : mole_fraction_map)
      comps.emplace_back(&mole_fraction.var, Fluid::ViscosityCoeffs(component));

    for (int n = 0; n < viscosity.size(); ++n) {
      const double T = temperature[n];
      double mu = 0.0;
      for (const auto& [yi, coeffs] : comps)
        mu += (*yi)[n] * (coeffs ? Fluid::EvalViscosity(*coeffs, T) : 1.0e-5);
      viscosity[n] = mu;
    }
  }

  void UpdateHeatCapacity(RunContext& context) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& Cp = state.heat_capacity.var;
    auto& mole_fraction_map = state.mole_fraction;
    const auto& fluid = udata->fluid;

    // Gas temperature of each cell (the fluid temperature, also in LTNE).
    const auto& T = state.fluid_temperature.var;

    // Mass-specific mixture heat capacity [J/(kg.K)], mixed on the molar basis:
    // Cp = sum_i y_i M_i Cp_i(T) / sum_i y_i M_i (Fluid::MixtureHeatCapacityFromSums),
    // with each component's ideal-gas polynomial at the cell's temperature, or
    // its held value (Fluid::MolarHeatCapacity). Hoist the string-keyed lookups
    // out of the cell loop: resolve (mole-fraction vector, polynomial, held
    // M_i Cp_i, M_i) once per component (map iteration order preserved →
    // deterministic sums).
    // A liquid: every component has the solvent's molar heat capacity
    // C_p,L(T) (a dilute solution), unless the user's constants are on.
    const LiquidProperties* liquid_cp =
      state.IsLiquid() && fluid.gas_heat_capacity_mode_ != GasHeatCapacityMode::CONSTANT
        ? fluid.SolventLiquidProperties() : nullptr;
    if (liquid_cp) {
      static thread_local std::vector<std::pair<const std::vector<double>*, double>> lterms;
      lterms.clear();
      for (auto& [component, mole_fraction] : mole_fraction_map)
        lterms.emplace_back(&mole_fraction.var, fluid.molar_mass_.at(component));
      for (size_t n = 1; n + 1 < Cp.size(); ++n) {
        const double cp_L = LiquidHeatCapacity(*liquid_cp, T[n]);
        double sum_cp = 0.0, sum_m = 0.0;
        for (const auto& [yi, Mi] : lterms) {
          sum_cp += (*yi)[n] * cp_L;
          sum_m += (*yi)[n] * Mi;
        }
        Cp[n] = Fluid::MixtureHeatCapacityFromSums(sum_cp, sum_m);
      }
      Cp[0] = Cp[1];
      Cp[Cp.size() - 1] = Cp[Cp.size() - 2];
      return;
    }

    struct CpTerm { const std::vector<double>* yi; const NasaPolynomial* poly; double molar_cp; double molar_mass; };
    static thread_local std::vector<CpTerm> terms;
    terms.clear();
    terms.reserve(mole_fraction_map.size());
    for (auto& [component, mole_fraction] : mole_fraction_map) {
      const NasaPolynomial* poly = fluid.HeatCapacityPolynomial(component);
      const double held = poly ? 0.0 : fluid.MolarHeatCapacity(component, 0.0);
      terms.push_back({ &mole_fraction.var, poly, held, fluid.molar_mass_.at(component) });
    }

    // Compute mixture heat capacity for each cell
    for (int n = 1; n < Cp.size() - 1; ++n) {
      double sum_cp = 0.0, sum_m = 0.0;
      for (const auto& t : terms) {
        const double y = (*t.yi)[n];
        sum_cp += y * (t.poly ? Fluid::EvalIdealGasHeatCapacity(*t.poly, T[n]) : t.molar_cp);
        sum_m += y * t.molar_mass;
      }
      Cp[n] = Fluid::MixtureHeatCapacityFromSums(sum_cp, sum_m);
    }

    Cp[0] = Cp[1];
    Cp[Cp.size() - 1] = Cp[Cp.size() - 2];
  }

  void UpdateSherwoodNumber(RunContext& context) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& Sh = state.sherwood_number.var;
    auto& Sc = state.schmidt_number.var;
    auto& Re = state.reynolds_number.var;
    const auto& dv = state.domain_vectors;

    size_t N = Sh.size();
    for (size_t n = 0; n < N; ++n) {
      if (n < dv.channel_nu.size() && dv.channel_nu[n] > 0.0) {
        // A structured channel: the fully developed laminar Sh (= Nu_T by the
        // heat-mass analogy; Shah and London 1978), or with entrance effects
        // Hawthorn's (1974) length-averaged developing-flow form
        //   Sh = Sh_inf (1 + 0.095 Re Sc D_h / L)^0.45.
        Sh[n] = ChannelFilmNumber(dv.channel_nu[n], std::max(Re[n], 0.0), std::max(Sc[n], 0.0),
                                  dv.hydraulic_diameter[n], dv.entrance_length[n]);
        continue;
      }
      // Packed bed (and the cells outside the layers): the default film
      // correlation, Wakao and Funazkri (1978), Sh = 2 + 1.1 Sc^(1/3) Re^0.6.
      Sh[n] = WakaoFunazkriNumber(Re[n], Sc[n]);
    }
    // Packed layers that select another film correlation (film_correlation.h).
    for (const auto& layer : udata->bed.layers_.layers_) {
      if (layer.IsStructured() || layer.film_correlation_ == FilmCorrelation::WakaoFunazkri) continue;
      const double eps = layer.GetVoidFraction();
      const size_t end = std::min(static_cast<size_t>(layer.domain_.end_index) + 1, N);
      for (size_t n = static_cast<size_t>(std::max(layer.domain_.start_index, 0)); n < end; ++n)
        Sh[n] = PackedFilmNumber(layer.film_correlation_, std::max(Re[n], 0.0), std::max(Sc[n], 0.0), eps);
    }
  }

  void UpdateReynoldsNumber(RunContext& context) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& domain = state.domain_vectors;
    // dp for a packed bed (particle Re on the superficial velocity); D_h / OFA
    // for a structured layer (channel Re on the channel velocity u / OFA).
    auto& dp = domain.re_length;

    auto& Re = state.reynolds_number.var;
    auto& rho = state.fluid_density.var;
    auto& u = state.velocity.var;
    auto& vis = state.viscosity.var;

    size_t N = Re.size();
    for (size_t n = 1; n < N - 1; ++n) {
      Re[n] = rho[n] * std::abs(domain.CellVelocity(u, n)) * dp[n] / vis[n];
    }

    Re[0] = Re[1];
    Re[N - 1] = Re[N - 2];
  }

  void UpdateSchmidtNumber(RunContext& context) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& Sc = state.schmidt_number.var;
    auto& vis = state.viscosity.var;
    auto& rho = state.fluid_density.var;
    auto& Dm = state.molecular_diffusion;
    auto& mole_frac = state.mole_fraction;
    
    constexpr double D_min = 1e-9;   // [m^2/s] choose something small but > 0

    // Resolve (y_i, Dm_i) once per component, in map order (bit-identical sum).
    static thread_local std::vector<std::pair<const std::vector<double>*, const std::vector<double>*>> terms;
    terms.clear();
    for (const auto& [component, yi] : mole_frac)
      terms.emplace_back(&yi.var, &Dm.at(component).var);

    size_t N = Sc.size();
    for (size_t n = 1; n < N - 1; ++n) {
      double D = 0;
      for (const auto& [yi, Dmi] : terms) {
        D += (*yi)[n] * (*Dmi)[n];
      }
      D = std::max(D, D_min);
      Sc[n] = vis[n] / (rho[n] * D);
    }

    Sc[0] = Sc[1];
    Sc[N - 1] = Sc[N - 2];
  }

  void UpdateFluidThermalConductivity(RunContext& context) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& kg = state.fluid_thermal_conductivity.var;
    auto& temperature = state.fluid_temperature.var;
    auto& mole_fraction_map = state.mole_fraction;

    // CONSTANT conductivity mode: the user's mixture value everywhere.
    const double kg_const = udata->fluid.ConstantThermalConductivity();
    if (kg_const > 0.0) {
      std::fill(kg.begin(), kg.end(), kg_const);
      return;
    }

    // A liquid: the solvent's conductivity at the cell temperature.
    if (context.Eq().IsLiquid()) {
      const LiquidProperties& solvent = *udata->fluid.SolventLiquidProperties();
      for (size_t n = 0; n < kg.size(); ++n) kg[n] = LiquidThermalConductivity(solvent, temperature[n]);
      return;
    }

    // Mole-fraction weighted mixing rule k = sum_i y_i * k_i(T), using the hard-
    // coded per-component conductivity polynomials. Coefficient pointers are
    // resolved ONCE (out of the cell loop) so the per-cell inner loop is pure
    // arithmetic — no CoolProp calls / map lookups on the solver hot path.
    static thread_local std::vector<std::pair<const std::vector<double>*, const std::array<double, 5>*>> comps;
    comps.clear();
    for (auto& [component, mole_fraction] : mole_fraction_map)
      comps.emplace_back(&mole_fraction.var, Fluid::ThermalConductivityCoeffs(component));

    for (int n = 0; n < kg.size(); ++n) {
      const double T = temperature[n];
      double k = 0.0;
      for (const auto& [yi, coeffs] : comps)
        k += (*yi)[n] * (coeffs ? Fluid::EvalThermalConductivity(*coeffs, T) : 0.024);
      kg[n] = k;
    }
  }

  void UpdateInternalHeatTransferCoefficient(RunContext& context) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& bed = udata->bed;

    for (auto& layer : bed.layers_.layers_) {
      auto& eq = layer.equations_.internal_heat_transfer_model_;
      eq->Update(state, layer, bed.wall_);
    }

    ZeroCellsWithoutWall(state.internal_heat_transfer_coefficient.var, state.domain_vectors);
    ZeroVoidCellsAndMirrorGhosts(state.internal_heat_transfer_coefficient.var, bed);
  }

  void UpdateExternalHeatTransferCoefficient(RunContext& context) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& bed = udata->bed;

    // A step with a heating medium replaces every layer's outer-face
    // coefficient with the medium's h_m (one jacket around the whole bed).
    const HeatingMedium* medium = ActiveHeatingMedium(state);
    auto& ho = state.external_heat_transfer_coefficient.var;
    for (auto& layer : bed.layers_.layers_) {
      if (medium) {
        const double h_m = medium->heat_transfer_coefficient_;
        for (int n = layer.domain_.start_index; n <= layer.domain_.end_index; ++n) ho[n] = h_m;
      } else {
        auto& eq = layer.equations_.external_heat_transfer_model_;
        eq->Update(state, layer, bed.wall_, bed.ambient_temperature_);
      }
    }

    ZeroCellsWithoutWall(state.external_heat_transfer_coefficient.var, state.domain_vectors);
    ZeroVoidCellsAndMirrorGhosts(state.external_heat_transfer_coefficient.var, bed);
  }

  void UpdateAxialThermalConductivity(RunContext& context) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& bed = udata->bed;

    for (auto& layer : bed.layers_.layers_) {
      auto& eq = layer.equations_.heat_dispersion_model_;
      eq->Update(state, layer);
    }

    ZeroVoidCellsAndMirrorGhosts(state.axial_thermal_conductivity.var, bed);
  }

  void UpdateAxialDispersionCoefficient(RunContext& context) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& bed = udata->bed;

    for (auto& layer : bed.layers_.layers_) {
      auto& eq = layer.equations_.dispersion_model_;
      eq->Update(state, layer);
    }

    ZeroVoidCellsAndMirrorGhosts(state.axial_dispersion_coefficient.var, bed);
  }

  void UpdateComponentAxialDispersion(RunContext& context, Component component) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& bed = udata->bed;
    auto& Dxi = state.component_axial_dispersion.at(component).var;
    const auto& Dx = state.axial_dispersion_coefficient.var;

    for (auto& layer : bed.layers_.layers_) {
      auto& model = layer.equations_.dispersion_model_;
      if (model->PerComponent()) {
        model->UpdateComponent(state, layer, component, Dxi);
      } else {
        // One coefficient for every component in this layer.
        for (int n = layer.domain_.start_index; n <= layer.domain_.end_index; ++n) Dxi[n] = Dx[n];
      }
    }

    ZeroVoidCellsAndMirrorGhosts(Dxi, bed);
  }

  namespace {
    // The Maxwell-Stefan closure of the per-component dispersive flux
    // (SetDispersionClosureForTesting, kMaxwellStefan): the face fluxes of
    // every component into Equations::dispersion_closure_flux, in the form
    // k (y_b - y_a) of the other closures. Reads the mole fractions, the
    // binary D_ij of each cell (refreshed by UpdateMolecularDiffusionCoefficient),
    // the face mole-fraction sums of UpdateDispersionDrift and each layer's
    // dispersion correlation (IDispersionModel::Form).
    void UpdateMaxwellStefanDispersion(RunContext& context) {
      UserData* udata = &context.Data();
      auto& state = context.Eq();
      const auto& fluid = udata->fluid;
      const auto& bed = udata->bed;
      const auto& eb = state.domain_vectors.eb;
      const auto& dx = state.domain_vectors.cell_width;
      const auto& y_sum = state.dispersion_face_mole_sum;
      auto& flux = state.dispersion_closure_flux;
      for (auto& v : flux) std::fill(v.begin(), v.end(), 0.0);

      const auto& comps = fluid.components_;
      const int nc = static_cast<int>(comps.size());
      if (nc < 2 || flux.size() != comps.size()) return;
      const int m = nc - 1;
      const int mm = m * m;
      const int N = static_cast<int>(state.pressure.var.size());
      const int F = N - 1;

      // Per-component and per-pair vectors, resolved once.
      static thread_local std::vector<const std::vector<double>*> y_of, dij_of;
      y_of.assign(nc, nullptr);
      dij_of.assign(static_cast<size_t>(nc) * nc, nullptr);
      const auto& pairs = bed.equations_.binary_diffusion_model_.m_DiffusionCoefficients;
      for (int i = 0; i < nc; ++i) {
        y_of[i] = &state.mole_fraction.at(comps[i]).var;
        for (int j = 0; j < nc; ++j) {
          if (j == i) continue;
          const auto it = pairs.find(ComponentPair{comps[i], comps[j]});
          if (it == pairs.end()) throw std::runtime_error("Maxwell-Stefan dispersion: no binary diffusivity " + comps[i] + "-" + comps[j]);
          dij_of[i * nc + j] = &it->second.Dm_ij;
        }
      }
      // A cell disperses when its D_ax is > 0 (ZeroVoidCellsAndMirrorGhosts
      // zeroes the voids).
      const auto& dax_any = state.component_axial_dispersion.at(comps.front()).var;

      // eb [D_ax] of each cell (m x m).
      static thread_local std::vector<double> K, y_cell, d_cell, dm, dax, kf, dy;
      static thread_local std::vector<char> disperses;
      K.assign(static_cast<size_t>(N) * mm, 0.0);
      disperses.assign(N, 0);
      y_cell.resize(nc);
      d_cell.assign(static_cast<size_t>(nc) * nc, 1.0);
      dm.resize(mm);
      dax.resize(mm);
      for (const auto& layer : bed.layers_.layers_) {
        const auto& model = layer.equations_.dispersion_model_;
        for (int n = layer.domain_.start_index; n <= layer.domain_.end_index; ++n) {
          if (n <= 0 || n >= N - 1 || !(dax_any[n] > 0.0)) continue;
          double sum = 0.0;
          for (int i = 0; i < nc; ++i) sum += (*y_of[i])[n];
          if (!(sum > 0.0)) continue;
          for (int i = 0; i < nc; ++i) {
            y_cell[i] = (*y_of[i])[n] / sum;
            for (int j = 0; j < nc; ++j)
              if (j != i) d_cell[i * nc + j] = std::abs((*dij_of[i * nc + j])[n]);  // a P < 0 probe makes D_ij < 0
          }
          MaxwellStefanFickMatrix(y_cell.data(), d_cell.data(), nc, dm.data());
          DispersionMatrix(model->Form(state, n), dm.data(), m, dax.data());
          for (int k = 0; k < mm; ++k) K[static_cast<size_t>(n) * mm + k] = eb[n] * dax[k];
          disperses[n] = 1;
        }
      }

      // The interior faces (the two bed-end faces carry no dispersive flux).
      kf.resize(mm);
      dy.resize(nc);
      for (int f = 1; f < F - 1; ++f) {
        const int a = f, b = f + 1;
        if (!disperses[a] || !disperses[b]) continue;
        const double w_b = dx[b] / (dx[a] + dx[b]);
        if (!FaceMatrix(&K[static_cast<size_t>(a) * mm], 1.0 - w_b, &K[static_cast<size_t>(b) * mm], w_b, m, kf.data())) {
          // A singular or non-finite cell matrix (a Newton probe with a
          // non-physical T or P) must not read as "no dispersion": a NaN
          // residual makes the integrator reject the iterate, as a NaN in
          // the Ramshaw closure's coefficients does.
          for (int i = 0; i < nc; ++i) flux[i][f] = std::numeric_limits<double>::quiet_NaN();
          continue;
        }
        // Face differences made to sum to zero, with the normalised mean face
        // mole fractions as weights (as the drift correction's y^_i,f).
        double dy_sum = 0.0;
        for (int i = 0; i < nc; ++i) {
          dy[i] = (*y_of[i])[b] - (*y_of[i])[a];
          dy_sum += dy[i];
        }
        if (y_sum[f] > 0.0)
          for (int i = 0; i < nc; ++i) dy[i] -= 0.5 * ((*y_of[i])[a] + (*y_of[i])[b]) / y_sum[f] * dy_sum;
        double rest = 0.0;
        for (int i = 0; i < m; ++i) {
          double g = 0.0;
          for (int j = 0; j < m; ++j) g += kf[i * m + j] * dy[j];
          flux[i][f] = g;
          rest += g;
        }
        flux[m][f] = -rest;
      }
    }
  } // namespace

  void UpdateDispersionDrift(RunContext& context) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& fluid = udata->fluid;
    const auto& eb = state.domain_vectors.eb;
    const auto& dx = state.domain_vectors.cell_width;
    auto& S = state.dispersion_drift.var;
    auto& y_sum = state.dispersion_face_mole_sum;

    const int F = static_cast<int>(S.size());
    std::fill(S.begin(), S.end(), 0.0);
    std::fill(y_sum.begin(), y_sum.end(), 0.0);
    // Components in the fluid's order, so the sums are reproducible.
    for (const auto& component : fluid.components_) {
      const auto& y = state.mole_fraction.at(component).var;
      const auto& D = state.component_axial_dispersion.at(component).var;
      for (int f = 0; f < F; ++f) {
        S[f] += DispersionFaceCoefficient(D, eb, dx, f, f + 1) * (y[f + 1] - y[f]);
        y_sum[f] += 0.5 * (y[f] + y[f + 1]);
      }
    }
    if (udata->model_options_.dispersion_closure == DispersionClosure::kMaxwellStefan) UpdateMaxwellStefanDispersion(context);
  }

  void UpdateMolarMass(RunContext& context) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& fluid = udata->fluid;
    auto& Mr = state.molar_mass.var;
    auto& mole_fraction_map = state.mole_fraction;

    // Resolve (y_i, M_i) once per component, in map order (bit-identical sum).
    static thread_local std::vector<std::pair<const std::vector<double>*, double>> terms;
    terms.clear();
    for (auto& [component, mole_fraction] : mole_fraction_map)
      terms.emplace_back(&mole_fraction.var, fluid.molar_mass_.at(component));

    for (int n = 0; n < Mr.size(); ++n) {
      Mr[n] = 0;
      for (const auto& [yi, Mi] : terms) {
        Mr[n] += (*yi)[n] * Mi;
      }
    }
  }

  void UpdateVolumetricFlowRate(RunContext& context) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& bed = udata->bed;
    auto& domain_vectors = state.domain_vectors;

    auto& volumetric_flow_rate = state.volumetric_flow_rate.var;
    const auto& velocity = state.velocity.var;
    const auto& A = domain_vectors.face_area;

    int N = volumetric_flow_rate.size();
    for (int n = 0; n < N; ++n) {
      volumetric_flow_rate[n] = velocity[n] * A[n];
    }
  }

  template <class EOS>
  static void UpdateMolarFlowRateWith(RunContext& context, const EOS& eos) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& domain_vectors = state.domain_vectors;

    auto& molar_flow_rate = state.molar_flow_rate.var;
    const auto& volumetric_flow_rate = state.volumetric_flow_rate.var;
    const auto& pressure = state.pressure.var;
    const auto& temperature = state.fluid_temperature.var;

    int N = molar_flow_rate.size();
    for (int n = 0; n < N; ++n) {
      // Pressure and temperature at face (average of adjacent cells)
      double Pf = 0.5 * (pressure[n] + pressure[n + 1]);
      double Tf = 0.5 * (temperature[n] + temperature[n + 1]);
      double Cf = eos.Concentration(Pf, Tf); // Face concentration
      molar_flow_rate[n] = volumetric_flow_rate[n] * Cf;
    }
  }

  // A real gas: the face concentration of the balances (RealGasFields).
  static void UpdateMolarFlowRateWith(RunContext& context, const RealGasEOS& /*eos*/) {
    auto& state = context.Eq();
    auto& molar_flow_rate = state.molar_flow_rate.var;
    const auto& volumetric_flow_rate = state.volumetric_flow_rate.var;
    const auto& C_face = state.real_gas_fields.face_concentration;
    const size_t N = std::min(molar_flow_rate.size(), C_face.size());
    for (size_t n = 0; n < N; ++n) molar_flow_rate[n] = volumetric_flow_rate[n] * C_face[n];
  }

  void UpdateMolarFlowRate(RunContext& context) {
    UserData* udata = &context.Data();
    WithEquationOfState(context.Eq().equation_of_state,
                        [&](const auto& eos) { UpdateMolarFlowRateWith(context, eos); });
  }

  void UpdateMassSource(RunContext& context) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& mass_source = state.mass_source.var;
    const auto& component_mass_source = state.component_mass_source;

    int N = mass_source.size();
    for (int n = 0; n < N; ++n) {
      mass_source[n] = 0.0;
      for (const auto& [component, Smi] : component_mass_source) {
        mass_source[n] += Smi.var[n];
      }
    }
  }

  void UpdateEnergySource(RunContext& context) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& energy_source = state.energy_source.var;
    // Isothermal run: electric sources and heat of adsorption are inactive.
    if (state.IsIsothermal()) { std::fill(energy_source.begin(), energy_source.end(), 0.0); return; }
    const auto& component_energy_source = state.component_energy_source;
    const auto& Qe = state.domain_vectors.energy_source_power;

    int N = energy_source.size();
    for (int n = 0; n < N; ++n) {
      energy_source[n] = Qe[n];
      for (const auto& [component, Sei] : component_energy_source) {
        energy_source[n] += Sei.var[n];
      }
    }
  }

  void UpdateApproachToFluidisation(RunContext& context) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& bed = udata->bed;
    auto& domain_vectors = state.domain_vectors;
    auto& approach_to_fluidisation = state.approach_to_fluidisation.var;
    const auto& velocity = state.velocity.var;
    const auto& dp = domain_vectors.dp;
    const auto& rho = state.fluid_density.var;
    const auto& vis = state.viscosity.var;
    const auto& dPdx = state.pressure_gradient.var;

    const double g = constants::kGravity; 
    const auto& rho_b = domain_vectors.bulk_density;
    const auto& epsilon = domain_vectors.eb;
    const auto& dx = domain_vectors.cell_width;
    
    int N = approach_to_fluidisation.size();
    // Radial flow is normal to gravity: no gas velocity lifts the bed against
    // its weight, and the ratio has no meaning.
    if (bed.RadialAnnulus()) {
      std::fill(approach_to_fluidisation.begin(), approach_to_fluidisation.end(), std::numeric_limits<double>::quiet_NaN());
      return;
    }
    for (int n = 0; n < N; ++n) {
      double dPdx_max = -(rho_b[n] - rho[n]) * g;
      approach_to_fluidisation[n] = dPdx[n] / dPdx_max;    
    }
  }

  void UpdatePressureGradient(RunContext& context) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& domain_vectors = state.domain_vectors;
    auto& pressure_gradient = state.pressure_gradient.var;
    const auto& pressure = state.pressure.var;
    const auto& dx = domain_vectors.cell_width;

    int N = pressure_gradient.size();
    for (int n = 1; n < N - 1; ++n) {
      // Central difference for pressure gradient
      pressure_gradient[n] = (pressure[n + 1] - pressure[n]) / (dx[n]);
    }
    
    // Boundary conditions: extrapolate from interior
    if (N > 1) {
      pressure_gradient[0] = pressure_gradient[1];
      pressure_gradient[N - 1] = pressure_gradient[N - 2];
    }
  }

  void UpdateComponentMassSource(RunContext& context, Component component) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& Smi = state.component_mass_source.at(component).var;
    const auto& ads_conc = state.ads_concentration;
    const auto& cell_ads = state.domain_vectors.cell_adsorbents;

    // Resolve this component's dq/dt per adsorbent once (a bed holds only a
    // few adsorbents, so the per-cell lookup is a short linear scan).
    static thread_local std::vector<std::pair<AdsorbentID, const std::vector<double>*>> ddt_q;
    ddt_q.clear();
    // A pair a reaction changes reads its transfer flux J = dq/dt - R.
    for (const auto& [ads_id, comp_map] : ads_conc) {
      const auto* rl = state.HasReactions() ? state.FindReactionLoading(ads_id, component) : nullptr;
      ddt_q.emplace_back(ads_id, rl ? &rl->transfer_rate : &comp_map.at(component).ddt_var);
    }
    auto ddt_q_of = [](AdsorbentID id) -> const std::vector<double>& {
      for (const auto& [ads_id, v] : ddt_q) if (ads_id == id) return *v;
      throw std::out_of_range("UpdateComponentMassSource: unknown adsorbent");
    };

    // Component mass source from adsorption, summed per adsorbent: sum_k rho_b,k * dq_{k,comp}/dt
    int N = Smi.size();
    for (int n = 0; n < N; ++n) {
      double s = 0.0;
      for (const auto& ca : cell_ads[n]) {
        s += ca.bulk_density * ddt_q_of(ca.id)[n];
      }
      Smi[n] = s;
    }
  }

  void UpdateComponentEnergySource(RunContext& context, Component component) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    auto& Sei = state.component_energy_source.at(component).var;
    // Isothermal run: heat of adsorption is inactive (no energy balance).
    if (state.IsIsothermal()) { std::fill(Sei.begin(), Sei.end(), 0.0); return; }
    const auto& ads_conc = state.ads_concentration;
    const auto& cell_ads = state.domain_vectors.cell_adsorbents;
    const auto& dH_ads = state.domain_vectors.dH_ads;

    // Use the same heat per mole adsorbed as the energy residuals
    // (AdsorptionHeat), so the logged source is the term the residual actually
    // uses: at the fluid temperature in LTE (UpdateTemperature) and at the
    // solid temperature in LTNE (UpdateSolidTemperature).
    const auto& fluid = udata->fluid;
    const HeatOfAdsorptionConvention hoa_convention = fluid.heat_of_adsorption_convention_;
    const bool internal_energy = hoa_convention == HeatOfAdsorptionConvention::INTERNAL_ENERGY;
    const bool needs_cpa = internal_energy || hoa_convention == HeatOfAdsorptionConvention::ISOSTERIC_RT_SENSIBLE;
    const auto& Cpg = state.heat_capacity.var;
    const auto& Mr = state.molar_mass.var;
    const auto& T_ads =
      (udata->bed.equations_.thermal_equilibrium_mode_ == ThermalEquilibriumMode::NON_LOCAL)
        ? state.solid_temperature.var
        : state.fluid_temperature.var;

    // Resolve this component's (dH, dq/dt) per adsorbent once (a bed holds only
    // a few adsorbents, so the per-cell lookup is a short linear scan).
    struct Term { AdsorbentID id; const std::vector<double>* dH; const std::vector<double>* ddt_q; };
    static thread_local std::vector<Term> terms;
    terms.clear();
    for (const auto& [ads_id, comp_map] : ads_conc) {
      // The heat of adsorption multiplies the transfer flux J only.
      const auto* rl = state.HasReactions() ? state.FindReactionLoading(ads_id, component) : nullptr;
      terms.push_back({ ads_id, &dH_ads.at(ads_id).at(component),
                        rl ? &rl->transfer_rate : &comp_map.at(component).ddt_var });
    }
    auto term_of = [](AdsorbentID id) -> const Term& {
      for (const auto& t : terms) if (t.id == id) return t;
      throw std::out_of_range("UpdateComponentEnergySource: unknown adsorbent");
    };

    // A real gas: the heat on the isotherm's basis, as in the residuals.
    const RealGasEnergyTerms real_gas(state, fluid, &udata->adsorbent_directory);

    // Component energy source from adsorption, summed per adsorbent:
    // sum_k heat_{k,comp} * rho_b,k * dq_{k,comp}/dt
    int N = Sei.size();
    for (int n = 0; n < N; ++n) {
      double s = 0.0;
      for (const auto& ca : cell_ads[n]) {
        const Term& t = term_of(ca.id);
        const double Cpa = needs_cpa ? fluid.AdsorbedPhaseHeatCapacity(component, T_ads[n]) : 0.0;
        const double Cpf = internal_energy ? fluid.FluidMolarHeatCapacity(component, T_ads[n]) : 0.0;
        double heat = AdsorptionHeat((*t.dH)[n], Cpa, Cpf, T_ads[n], hoa_convention, Cpg[n] * Mr[n]);
        if (real_gas.on) heat = real_gas.HeatReleased(ca.id, component, n, heat);
        s += heat * ca.bulk_density * (*t.ddt_q)[n];
      }
      Sei[n] = s;
    }
  }

  void UpdateReactions(RunContext& context) {
    UserData* udata = &context.Data();
    auto& state = context.Eq();
    if (!state.HasReactions()) return;
    const auto& fluid = udata->fluid;
    const auto& dv = state.domain_vectors;
    const auto& P = state.pressure.var;
    const bool isothermal = state.IsIsothermal();
    // The catalyst temperature: the solid's in LTNE, the gas's otherwise
    // (an isothermal run holds both at T_iso).
    const bool ltne = !isothermal && udata->bed.equations_.thermal_equilibrium_mode_ == ThermalEquilibriumMode::NON_LOCAL;
    const auto& T_cat = ltne ? state.solid_temperature.var : state.fluid_temperature.var;

    auto& Q = state.reaction_heat.var;
    auto& S_tot = state.reaction_total_source;
    const RealGasEnergyTerms real_gas(state, fluid);
    std::fill(Q.begin(), Q.end(), 0.0);
    std::fill(S_tot.begin(), S_tot.end(), 0.0);
    for (auto& [component, eq] : state.component_reaction_source) std::fill(eq.var.begin(), eq.var.end(), 0.0);
    for (auto& f : state.reaction_loading_fields) std::fill(f->source.var.begin(), f->source.var.end(), 0.0);

    // The cell's gas composition, in the map the rate laws read.
    static thread_local std::map<std::string, double> y;
    static thread_local std::vector<std::pair<double*, const std::vector<double>*>> y_slots;
    y.clear();
    y_slots.clear();
    for (const auto& component : fluid.components_)
      y_slots.emplace_back(&y[component], &state.mole_fraction.at(component).var);

    // The loadings and coverages of the solid's adsorbed species (those with
    // a reference capacity), for the rates that read them.
    static thread_local std::map<std::string, double> q_map;
    static thread_local std::map<std::string, double> theta_map;
    struct Coverage { double* q; double* theta; const std::vector<double>* var; double q_ref; };
    static thread_local std::vector<Coverage> coverages;

    // Each stoichiometry entry's targets: the component's total source S_i
    // (both phases) and, for an adsorbed species, the loading source R.
    struct Target { std::vector<double>* S; std::vector<double>* R; double nu; };
    static thread_local std::vector<Target> targets;

    const int N = static_cast<int>(Q.size());

    // The particle geometry of each cell's layer (Thiele and dusty-gas), on
    // the Aris length L = V_p / S_x: a sphere R / 3 (R = d_p / 2, written as
    // the sphere formula always had it), a cylinder R / 2, a slab its
    // diffusion length.
    static thread_local std::vector<ParticleGeometry> cell_geometry;
    bool geometry_ready = false;
    auto ensure_geometry = [&] {
      if (geometry_ready) return;
      geometry_ready = true;
      cell_geometry.assign(static_cast<size_t>(N), ParticleGeometry{});
      for (const auto& layer : udata->bed.layers_.layers_) {
        const auto g = layer.GetDiffusionGeometry();
        ParticleGeometry pg;
        switch (g.shape) {
          case MixedAdsorbentLayer::Shape::Cylinder:
            pg = {ParticleGeometry::Shape::Cylinder, 0.5 * g.length};
            break;
          case MixedAdsorbentLayer::Shape::Slab:
            pg = {ParticleGeometry::Shape::Slab, g.length};
            break;
          default:
            pg = {ParticleGeometry::Shape::Sphere, (0.5 * g.length) / 3.0};
            break;
        }
        for (int i = std::max(layer.domain_.start_index, 0); i <= layer.domain_.end_index && i < N; ++i)
          cell_geometry[static_cast<size_t>(i)] = pg;
      }
    };

    // Dusty-gas: the binary diffusivity vector of each pair and the molar
    // masses, resolved once per call (string-keyed lookups out of the cell
    // loop), and the dense D_ij table each cell fills.
    const int nc = static_cast<int>(fluid.components_.size());
    static thread_local std::vector<const std::vector<double>*> dij_of;
    static thread_local std::vector<double> dij_cell, molar_masses;
    bool pairs_ready = false;
    auto ensure_pairs = [&] {
      if (pairs_ready) return;
      pairs_ready = true;
      dij_of.assign(static_cast<size_t>(nc) * nc, nullptr);
      dij_cell.assign(static_cast<size_t>(nc) * nc, 0.0);
      molar_masses.assign(static_cast<size_t>(nc), 0.0);
      const auto& pairs = udata->bed.equations_.binary_diffusion_model_.m_DiffusionCoefficients;
      for (int i = 0; i < nc; ++i) {
        const auto& ci = fluid.components_[i];
        auto mm = fluid.molar_mass_.find(ci);
        molar_masses[i] = mm != fluid.molar_mass_.end() ? mm->second : fluid.ComponentMolarMass(ci);
        for (int j = 0; j < nc; ++j) {
          if (j == i) continue;
          const auto it = pairs.find(ComponentPair{ci, fluid.components_[j]});
          if (it != pairs.end()) dij_of[i * nc + j] = &it->second.Dm_ij;
        }
      }
    };
    const auto& viscosity = state.viscosity.var;

    auto& warm_starts = context.State().reactions;
    for (std::size_t field_index = 0; field_index < state.reaction_fields.size(); ++field_index) {
      auto& field = state.reaction_fields[field_index];
      ReactionWarmStart& warm = warm_starts[field_index];
      auto& rate = field->rate.var;
      auto& extent = field->extent_rate.var;
      std::fill(rate.begin(), rate.end(), 0.0);
      std::fill(extent.begin(), extent.end(), 0.0);
      Adsorbent& ads = udata->adsorbent_directory.Get(field->adsorbent);
      Reaction* r = ads.reaction_source_.Find(field->reaction);
      if (!r) continue;
      // Outside its step scope a reaction has rate 0 (the fields above are
      // already zero), whatever its rate kind. Steps are told apart by their
      // stable ID; IDA restarts at a step boundary, so the switch is no
      // discontinuity inside an integration.
      if (r->step_scope_ != StepScope::All) {
        const Step* step = state.CurrentStep();
        if (!step || !r->ActiveIn(step->id_)) continue;
      }

      targets.clear();
      double sum_nu = 0.0;
      for (const auto& [key, nu] : r->nu_) {
        const auto [component, phase] = SplitSpeciesKey(key);
        auto it = state.component_reaction_source.find(component);
        if (it == state.component_reaction_source.end()) continue;
        std::vector<double>* R = nullptr;
        if (phase == Phase::Adsorbed) {
          for (auto& f : state.reaction_loading_fields)
            if (f->adsorbent == field->adsorbent && f->component == component) { R = &f->source.var; break; }
          if (!R) continue;  // the solid is in no layer
        }
        targets.push_back({&it->second.var, R, nu});
        sum_nu += nu;
      }

      // The coverages: only for a solid whose reactions name adsorbed species.
      q_map.clear();
      theta_map.clear();
      coverages.clear();
      const bool surface = !ads.reaction_source_.reference_capacity_.empty();
      if (surface) {
        const auto ads_q = state.ads_concentration.find(field->adsorbent);
        for (const auto& [component, q_ref] : ads.reaction_source_.reference_capacity_) {
          if (ads_q == state.ads_concentration.end()) break;
          const auto c = ads_q->second.find(component);
          if (c == ads_q->second.end()) continue;
          coverages.push_back({&q_map[component], &theta_map[component], &c->second.var, q_ref.Get()});
        }
      }

      // Thiele: the key reactant's effective diffusivity in the particle,
      // D_eff = (eps_p / tau) D_m,A, with the cell's molecular diffusivity.
      const bool thiele = r->effectiveness_.mode_ == EffectivenessMode::Thiele;
      const bool dusty_gas = r->effectiveness_.mode_ == EffectivenessMode::DustyGas;
      if (thiele || dusty_gas) ensure_geometry();
      // Dusty-gas: the solid's pore structure (its tortuosity, not the
      // reaction's) and the cell's binary diffusivities and viscosity.
      PoreTransport pores;
      bool pairs_complete = true;
      if (dusty_gas) {
        ensure_pairs();
        const double tau = ads.pore_structure_.tortuosity_.Get();
        pores.porosity_over_tortuosity = tau > 0.0 ? ads.ep_.Get() / tau : 0.0;
        pores.pore_radius = ads.pore_structure_.pore_radius_.Get();
        pores.permeability = ads.pore_structure_.permeability_.Get();
        pores.viscous_flow = r->effectiveness_.viscous_flow_;
        pores.components = &fluid.components_;
        pores.D = dij_cell.data();
        pores.molar_mass = molar_masses.data();
        for (int i = 0; i < nc; ++i)
          for (int j = 0; j < nc; ++j)
            if (i != j && !dij_of[i * nc + j]) pairs_complete = false;
      }
      const std::vector<double>* Dm = nullptr;
      double diffusivity_factor = 0.0;
      double pore_radius = 0.0;  // [m]; 0 = molecular diffusivity only
      double molar_mass = 0.0;   // key reactant [kg/mol]
      if (thiele) {
        const std::string key = r->KeyReactant();
        auto it = state.molecular_diffusion.find(key);
        if (it != state.molecular_diffusion.end()) Dm = &it->second.var;
        const double tau = r->effectiveness_.tortuosity_.Get();
        diffusivity_factor = tau > 0.0 ? ads.ep_.Get() / tau : 0.0;
        pore_radius = ads.pore_structure_.pore_radius_.Get();
        if (pore_radius > 0.0 && !key.empty()) {
          auto mm = fluid.molar_mass_.find(key);
          if (mm != fluid.molar_mass_.end()) molar_mass = mm->second;
        }
      }
      const double particle_density = ads.solid_density_.Get();
      // External film: the key reactant's molecular diffusivity and the
      // film Sherwood number of the cell (gas decks only; ReactionChecks).
      const bool film = r->effectiveness_.external_film_ == ExternalFilm::Correlation && !state.IsLiquid();
      const std::vector<double>* film_D = nullptr;
      if (film) {
        auto it = state.molecular_diffusion.find(r->KeyReactant());
        if (it != state.molecular_diffusion.end()) film_D = &it->second.var;
      }
      const auto& Sh = state.sherwood_number.var;

      ReactionState rs;
      rs.y = &y;
      rs.eos = &state.equation_of_state;
      rs.registry = &udata->variable_registry;
      if (surface) {
        rs.q = &q_map;
        rs.theta = &theta_map;
      }
      for (int n = 1; n < N - 1; ++n) {
        if (dv.IsVoidCell(n)) continue;
        double rho_b = -1.0;
        for (const auto& ca : dv.cell_adsorbents[n])
          if (ca.id == field->adsorbent) { rho_b = ca.bulk_density; break; }
        if (rho_b < 0.0) continue;  // solid absent here

        for (auto& [slot, yi] : y_slots) *slot = (*yi)[n];
        if (surface) {
          double sum_theta = 0.0;
          for (auto& cv : coverages) {
            const double qn = (*cv.var)[n];
            *cv.q = qn;
            *cv.theta = qn / cv.q_ref;
            sum_theta += *cv.theta;
          }
          rs.theta_free = std::max(0.0, 1.0 - sum_theta);
        }
        rs.T = T_cat[n];
        rs.P = P[n];
        // eta at a particle surface state `s` (the cell's gas, or the
        // catalyst surface under an external film).
        double d_eff = 0.0;
        if (thiele) {
          double d = Dm ? (*Dm)[n] : 0.0;
          // No Knudsen diffusion in a liquid-filled pore.
          if (pore_radius > 0.0 && molar_mass > 0.0 && d > 0.0 && T_cat[n] > 0.0 && !state.IsLiquid()) {
            // Bosanquet mean of the Knudsen and molecular diffusivities.
            const double dk = (2.0 / 3.0) * pore_radius *
                std::sqrt(8.0 * constants::kIdealGasConstant * T_cat[n] / (constants::kPI * molar_mass));
            d = 1.0 / (1.0 / dk + 1.0 / d);
          }
          d_eff = diffusivity_factor * d;
        } else if (dusty_gas && pairs_complete) {
          for (int i = 0; i < nc; ++i)
            for (int j = 0; j < nc; ++j)
              if (i != j) dij_cell[i * nc + j] = (*dij_of[i * nc + j])[n];
          pores.pressure = P[n];
          pores.viscosity = viscosity[n];
        }
        auto eta_at = [&](const ReactionState& s) {
          if (thiele) return r->Effectiveness(s, cell_geometry[n], particle_density, d_eff, nullptr,
                                              &warm.equilibrium_guess[n]);
          if (dusty_gas) {
            if (!pairs_complete) return 1.0;
            return r->Effectiveness(s, cell_geometry[n], particle_density, 0.0, &pores, &warm.equilibrium_guess[n]);
          }
          return r->effectiveness_.effectiveness_.Get();
        };
        double rate_n;  // [mol/(kg s)]
        if (film) {
          // k_f a_v [1/s]: the film coefficient Sh D_A / l of the layer (l =
          // d_p packed, the hydraulic diameter structured, as the film term
          // of the mass-transfer models) over this solid's share of the
          // gas-solid area per bed volume (its volume share of the cell's
          // solids).
          const double l = (n < static_cast<int>(dv.hydraulic_diameter.size()) && dv.hydraulic_diameter[n] > 0.0)
                               ? dv.hydraulic_diameter[n] : dv.dp[n];
          double share = 1.0, total = 0.0, own = 0.0;
          for (const auto& ca : dv.cell_adsorbents[n]) {
            const double rho_p = udata->adsorbent_directory.Get(ca.id).solid_density_.Get();
            if (!(rho_p > 0.0)) { total = 0.0; break; }
            total += ca.bulk_density / rho_p;
            if (ca.id == field->adsorbent) own = ca.bulk_density / rho_p;
          }
          if (total > 0.0) share = own / total;
          const double d_A = film_D ? std::max((*film_D)[n], 1e-9) : 0.0;
          const double kfa = l > 0.0 ? Sh[n] * d_A / l * dv.av[n] * share : 0.0;
          rate_n = r->FilmLimitedRate(rs, kfa, rho_b, eta_at, &warm.film_guess[n]);
        } else {
          const double eta = eta_at(rs);
          rate_n = eta * r->IntrinsicRate(rs);
        }
        const double ext = rho_b * rate_n;                 // [mol/(m3 s)]
        rate[n] = rate_n;
        extent[n] = ext;
        for (const auto& t : targets) {
          (*t.S)[n] += t.nu * ext;
          if (t.R) (*t.R)[n] += t.nu * rate_n;
        }
        S_tot[n] += sum_nu * ext;
        if (!isothermal) {
          // A real gas: the gas species react with their real partial molar
          // enthalpies, dH_r = dH_r^ig + sum_i nu_i h_bar_i^R (the adsorbed
          // species carry no departure).
          double dH = r->HeatOfReaction(T_cat[n], fluid);
          if (real_gas.on)
            for (const auto& [key, v] : r->nu_) {
              const auto [c, phase] = SplitSpeciesKey(key);
              if (phase != Phase::Adsorbed) dH += v * real_gas.PartialResidualEnthalpy(c, n);
            }
          Q[n] -= dH * ext;
        }
      }
    }

    // The transfer flux of each pair a reaction changes, J = dq/dt - R (0 for
    // a reaction-only pair), which the heat of adsorption multiplies.
    for (auto& f : state.reaction_loading_fields) {
      auto& J = f->transfer_rate;
      std::fill(J.begin(), J.end(), 0.0);
      if (f->reaction_only) continue;
      const auto a = state.ads_concentration.find(f->adsorbent);
      if (a == state.ads_concentration.end()) continue;
      const auto c = a->second.find(f->component);
      if (c == a->second.end()) continue;
      const auto& dq = c->second.ddt_var;
      const auto& R = f->source.var;
      const int M = std::min({static_cast<int>(J.size()), static_cast<int>(dq.size()), static_cast<int>(R.size())});
      for (int n = 1; n < M - 1; ++n) J[n] = dq[n] - R[n];
    }
  }

} // end adsim namespace
