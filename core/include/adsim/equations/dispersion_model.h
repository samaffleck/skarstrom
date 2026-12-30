/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// STL includes
#include <memory>
#include <string>
#include <vector>

// Cereal includes
#include <cereal/types/memory.hpp>
#include <cereal/types/base_class.hpp>
#include <cereal/access.hpp>
#include <cereal/cereal.hpp>

#include "adsim/equations/maxwell_stefan.h"
#include "adsim/equations/transport_properties.h"
#include "adsim/math/expression_param.h"


namespace adsim {

	// forward declarations
	class PorousMedia;
	class Equations;
	class Adsorbent;
	class MixedAdsorbentLayer;
	struct DomainVectors;

	static const char* AxialDispersionModeList[] = {
		"Constant",						// 0 
		"Ruthven (1984)",				// 1
		"Taylor-Aris (channels)",		// 2
		"Edwards-Richardson (1968)",	// 3
		"Wakao-Funazkri (1978)",		// 4
		"Chung-Wen (1968)"				// 5
	};

	// Stored values; never renumber.
	enum class AxialDispersionType {
		CONSTANT = 0,
		RUTHVEN = 1,
		TAYLOR_ARIS = 2,
		EDWARDS_RICHARDSON = 3,
		WAKAO_FUNAZKRI = 4,
		CHUNG_WEN = 5
	};

	static const char* AxialHeatDispersionModeList[] = {
		"Constant",                 // 0
		"Ruthven (1984)",           // 1
		"Yagi and Kunii (1957)",    // 2
		"Channel conduction",       // 3
		"Krupiczka + dynamic term", // 4
		"Zehner-Schlunder + dynamic term" // 5
	};

	// Stored values; never renumber.
	enum class AxialHeatDispersionType {
		CONSTANT = 0,
		RUTHVEN = 1,
		YAGI_AND_KUNII = 2,  // legacy: loads old decks; KRUPICZKA with c = 0.75 is the same model
		CHANNEL = 3,
		KRUPICZKA = 4,
		ZEHNER_SCHLUNDER = 5
	};

	// ---- stagnant (no-flow) effective conductivity of a packed bed ----------------

	// Shape factor C of the Zehner-Schlunder deformation parameter
	// B = C ((1 - eps) / eps)^(10/9) for spheres (Zehner and Schlunder 1970).
	inline constexpr double kZehnerSchlunderShapeFactorSphere = 1.25;

	// Zehner-Schlunder stagnant conductivity ratio k0 / k_g of a packed bed of
	// void fraction eps and solid-to-gas conductivity ratio kappa = k_s / k_g
	// (Zehner and Schlunder, Chem. Ing. Tech. 42 (1970) 933-941; the
	// deformation parameter B as Bauer and Schlunder 1978 use it):
	//   k0/k_g = 1 - sqrt(1-eps) + (2 sqrt(1-eps) / N)
	//            [ ((kappa-1) B / (kappa N^2)) ln(kappa/B) - (B+1)/2 - (B-1)/N ],
	//   N = 1 - B/kappa,  B = C ((1-eps)/eps)^(10/9).
	// No radiation, Smoluchowski (gas rarefaction) or contact-flattening
	// terms. kappa -> B (N -> 0) is a removable singularity: there the
	// bracket is summed as its series in N,
	//   [ . ] / N = sum_{k>=1} N^(k-1) [ (B-1)/(k+2) + 1/(k+1) ],
	// which the closed form equals. Needs 0 < eps <= 1 and kappa > 0; eps = 1
	// gives 1 (gas only). Reusable by other packed-bed correlations (the
	// bed-to-wall ones build on k0).
	double ZehnerSchlunderConductivityRatio(double eps, double kappa,
	                                        double shape_factor = kZehnerSchlunderShapeFactorSphere);

	// The Krupiczka-type stagnant conductivity ratio of the Yagi and Kunii
	// heat dispersion, k0/k_g = kappa^(0.28 - 0.757 log10(eps) - 0.057 log10(kappa))
	// (a Krupiczka-type correlation; the exact source reference is to be
	// confirmed). It is the stagnant term of the existing yagi_kunii kind,
	// evaluated in the same order so that results stay bitwise equal.
	double KrupiczkaConductivityRatio(double eps, double kappa);

	// The effective axial conductivity of one cell of the stagnant + dynamic
	// kinds: lambda = k_g (k0/k_g) + c k_g Pr Re with Pr = cp mu / k_g. The
	// statements are those of the yagi_kunii model's Update (same operation
	// order, so no rounding difference).
	inline double StagnantDynamicConductivity(double kg, double stagnant_ratio, double c, double cp, double mu,
	                                          double re) {
		const double k0 = kg * stagnant_ratio;
		const double pr = cp * mu / kg;
		return k0 + c * kg * pr * re;
	}

	class IDispersionModel {
	public:
		virtual ~IDispersionModel() = default;
		virtual void Update(Equations& state, const MixedAdsorbentLayer& layer) = 0;
		virtual AxialDispersionType GetModelType() = 0;
		virtual unsigned ReadsTransportProperties() const { return kAllTransportProperties; }
		virtual void EvaluateExpressions(const EvalContext& ctx) {}
		// True when the model gives each component its own coefficient
		// D_ax,i (UpdateComponent), built on the component's mixture-averaged
		// molecular diffusivity D_m,i (Equations::molecular_diffusion:
		// Chapman-Enskog binary D_ij with Wilke's equation). The component balance
		// then adds the drift correction that keeps the dispersive molar
		// fluxes summing to zero (Ramshaw, J. Non-Equilib. Thermodyn. 15
		// (1990) 295, in the molar-average frame; UpdateDispersionDrift).
		// Update writes the mole-fraction-weighted mean sum_i y_i D_ax,i, for
		// the log only.
		virtual bool PerComponent() const { return false; }
		// D_ax,i of `component` over the layer's cells, into Dxi. Only called
		// when PerComponent().
		virtual void UpdateComponent(Equations& state, const MixedAdsorbentLayer& layer,
		                             const std::string& component, std::vector<double>& Dxi) {}
		// The model in cell n as a function of the molecular diffusivity,
		// D_ax = alpha D + beta + gamma / (delta + epsilon D) (DispersionForm),
		// with the cell's velocity, voidage and geometry. Its Scalar(D_m,i) is
		// the D_ax,i that UpdateComponent writes. The Maxwell-Stefan closure
		// (SetDispersionClosureForTesting) evaluates it on the matrix of
		// molecular diffusivities. The default is the cell's one coefficient
		// (beta = state.axial_dispersion_coefficient), which Update has written.
		virtual DispersionForm Form(const Equations& state, int n) const;

	private:
		friend class cereal::access;
		// Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
		// deck field goes to the parameter registry and the version 2 layout, not here.
		template <class Archive>
		void serialize(Archive& ar, std::uint32_t const version) {}
	};

	class IHeatDispersionModel {
	public:
		virtual ~IHeatDispersionModel() = default;
    virtual void Update(Equations& state, const MixedAdsorbentLayer& layer) = 0;
		virtual AxialHeatDispersionType GetModelType() = 0;
		virtual unsigned ReadsTransportProperties() const { return kAllTransportProperties; }
		virtual void EvaluateExpressions(const EvalContext& ctx) {}

	private:
		friend class cereal::access;
		// Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
		// deck field goes to the parameter registry and the version 2 layout, not here.
		template <class Archive>
		void serialize(Archive& ar, std::uint32_t const version) {}
	};

	class DispersionModelConstant : public IDispersionModel {
	public:
    void Update(Equations& state, const MixedAdsorbentLayer& layer) override;
		AxialDispersionType GetModelType() override { return AxialDispersionType::CONSTANT; }
		unsigned ReadsTransportProperties() const override { return kNoTransportProperties; }
		void EvaluateExpressions(const EvalContext& ctx) override { dispersion_coefficient_.Evaluate(ctx); }

		ExpressionParam dispersion_coefficient_{0.0}; // [m2/s]

	private:
		friend class cereal::access;
		// Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
		// deck field goes to the parameter registry and the version 2 layout, not here.
		template <class Archive>
		void serialize(Archive& ar, std::uint32_t const version) {
			ar(
				cereal::virtual_base_class<IDispersionModel>(this),
				cereal::make_nvp("Constant_Longitudinal_Dispersion", dispersion_coefficient_)
			);
		}
	};

	// Ruthven (1984): D_ax,i = 0.7 D_m,i + 0.5 d_p |u| / eb for each
	// component, with D_m,i its mixture-averaged molecular diffusivity.
	class DispersionModelRuthven : public IDispersionModel {
	public:
		void Update(Equations& state, const MixedAdsorbentLayer& layer) override;
		AxialDispersionType GetModelType() override { return AxialDispersionType::RUTHVEN; } // Ruthven (1984, Principles of adsorption and adsorption processes)
		unsigned ReadsTransportProperties() const override { return kMolecularDiffusion; }
		bool PerComponent() const override { return true; }
		void UpdateComponent(Equations& state, const MixedAdsorbentLayer& layer,
		                     const std::string& component, std::vector<double>& Dxi) override;
		DispersionForm Form(const Equations& state, int n) const override;

	private:
		friend class cereal::access;
		// Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
		// deck field goes to the parameter registry and the version 2 layout, not here.
		template <class Archive>
		void serialize(Archive& ar, std::uint32_t const version) {
			ar(cereal::virtual_base_class<IDispersionModel>(this));
			LoadLegacyDiffusivity(ar, version);
		}
		// Versions 1 and 2 stored one molecular diffusivity for every
		// component (and version 2 a switch to the per-component values).
		// Both are read and dropped: D_m,i now comes from the gas.
		template <class Archive>
		static void LoadLegacyDiffusivity(Archive& ar, std::uint32_t version) {
			if (version >= 3) return;
			ExpressionParam legacy_dm{0.0};
			ar(cereal::make_nvp("Molecular_Diffusion", legacy_dm));
			if (version == 2) {
				int legacy_choice = 0;
				ar(cereal::make_nvp("Component_Diffusivity", legacy_choice));
			}
		}
		friend class DispersionModelTaylorAris;
	};

	// Taylor-Aris dispersion in laminar channels (structured layers), for each
	// component:
	//   D_ax,i = D_m,i + u_ch^2 D_h^2 / (kappa D_m,i),  u_ch = |u| / OFA,
	// with kappa = 192 for a circular tube (Taylor 1953, Aris 1956), 119.382
	// for a square channel (Aris's theory on the square duct's laminar
	// profile) and 840 for parallel plates on D_h = 2 x gap (Aris 1956: 210
	// on the gap width). D_m,i is the
	// component's mixture-averaged molecular diffusivity. A packed layer
	// cannot use it (deck checks).
	class DispersionModelTaylorAris : public IDispersionModel {
	public:
		void Update(Equations& state, const MixedAdsorbentLayer& layer) override;
		AxialDispersionType GetModelType() override { return AxialDispersionType::TAYLOR_ARIS; }
		unsigned ReadsTransportProperties() const override { return kMolecularDiffusion; }
		bool PerComponent() const override { return true; }
		void UpdateComponent(Equations& state, const MixedAdsorbentLayer& layer,
		                     const std::string& component, std::vector<double>& Dxi) override;
		DispersionForm Form(const Equations& state, int n) const override;

	private:
		static double TaylorAris(int n, double dm, const DomainVectors& dv, const std::vector<double>& u,
		                         const std::vector<double>& eb, const std::vector<double>& dh, const std::vector<double>& kappa);

		friend class cereal::access;
		// Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
		// deck field goes to the parameter registry and the version 2 layout, not here.
		template <class Archive>
		void serialize(Archive& ar, std::uint32_t const version) {
			ar(cereal::virtual_base_class<IDispersionModel>(this));
			DispersionModelRuthven::LoadLegacyDiffusivity(ar, version);
		}
	};

	// Packed-bed correlations on the particle Peclet number Pe = u_i d_p / D_ax,
	// with u_i = |u| / eb the interstitial velocity and, for each component,
	// Re Sc = |u| d_p / D_m,i (u superficial), so eb / (Re Sc) = D_m,i / (u_i d_p).
	// Both tend to Pe = 2 at high flow, as Ruthven's form. A structured layer
	// cannot use them (deck checks).
	//
	// Edwards and Richardson (1968):
	//   1/Pe = 0.73 eb / (Re Sc) + 0.5 / (1 + 13 * 0.73 eb / (Re Sc)), i.e.
	//   D_ax,i = 0.73 D_m,i + 0.5 u_i d_p / (1 + 9.49 D_m,i / (u_i d_p)).
	// At u -> 0 it gives 0.73 D_m,i (the bed's tortuosity factor on molecular
	// diffusion); the second term blends smoothly to 0.5 u_i d_p.
	class DispersionModelEdwardsRichardson : public IDispersionModel {
	public:
		void Update(Equations& state, const MixedAdsorbentLayer& layer) override;
		AxialDispersionType GetModelType() override { return AxialDispersionType::EDWARDS_RICHARDSON; }
		unsigned ReadsTransportProperties() const override { return kMolecularDiffusion; }
		bool PerComponent() const override { return true; }
		void UpdateComponent(Equations& state, const MixedAdsorbentLayer& layer,
		                     const std::string& component, std::vector<double>& Dxi) override;
		DispersionForm Form(const Equations& state, int n) const override;
		// D_ax for a molecular diffusivity dm, interstitial velocity ui and
		// particle diameter dp.
		static double Coefficient(double dm, double ui, double dp);

	private:
		friend class cereal::access;
		// Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
		// deck field goes to the parameter registry and the version 2 layout, not here.
		template <class Archive>
		void serialize(Archive& ar, std::uint32_t const version) {
			(void)version;
			ar(cereal::virtual_base_class<IDispersionModel>(this));
		}
	};

	// Wakao and Funazkri (1978): eb D_ax,i / D_m,i = 20 + 0.5 Sc Re, i.e.
	//   D_ax,i = 20 D_m,i / eb + 0.5 u_i d_p.
	// The dispersion with which they re-reduced the packed-bed Sherwood data
	// (the default film correlation's), so the consistent pairing. Its u -> 0
	// limit, 20 D_m,i / eb, is about 70 times the 0.73 D_m,i of Edwards and
	// Richardson at eb = 0.4.
	class DispersionModelWakaoFunazkri : public IDispersionModel {
	public:
		void Update(Equations& state, const MixedAdsorbentLayer& layer) override;
		AxialDispersionType GetModelType() override { return AxialDispersionType::WAKAO_FUNAZKRI; }
		unsigned ReadsTransportProperties() const override { return kMolecularDiffusion; }
		bool PerComponent() const override { return true; }
		void UpdateComponent(Equations& state, const MixedAdsorbentLayer& layer,
		                     const std::string& component, std::vector<double>& Dxi) override;
		DispersionForm Form(const Equations& state, int n) const override;
		static double Coefficient(double dm, double eb, double ui, double dp);

	private:
		friend class cereal::access;
		// Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
		// deck field goes to the parameter registry and the version 2 layout, not here.
		template <class Archive>
		void serialize(Archive& ar, std::uint32_t const version) {
			(void)version;
			ar(cereal::virtual_base_class<IDispersionModel>(this));
		}
	};

	// Chung and Wen (1968), AIChE J. 14, 857-866: a LIQUID correlation,
	//   eb Pe = 0.2 + 0.011 Re^0.48,  Pe = u_i d_p / D_ax,
	// with u_i = u / eb the interstitial velocity and Re = rho u d_p / mu on
	// the superficial velocity u (the engine's Re); so
	//   D_ax = u d_p / (0.2 + 0.011 Re^0.48).
	// Fitted for fixed beds at 0.001 < Re < 10 (outside it an extrapolation).
	// It reads no molecular diffusivity (so it is not per component) and its
	// u -> 0 limit is 0 (Re^0.48 -> 0, D_ax -> 5 u d_p).
	class DispersionModelChungWen : public IDispersionModel {
	public:
		void Update(Equations& state, const MixedAdsorbentLayer& layer) override;
		AxialDispersionType GetModelType() override { return AxialDispersionType::CHUNG_WEN; }
		unsigned ReadsTransportProperties() const override { return kReynoldsNumber; }
		static double Coefficient(double re, double u, double dp);

	private:
		friend class cereal::access;
		// Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
		// deck field goes to the parameter registry and the version 2 layout, not here.
		template <class Archive>
		void serialize(Archive& ar, std::uint32_t const version) {
			(void)version;
			ar(cereal::virtual_base_class<IDispersionModel>(this));
		}
	};

	class HeatDispersionModelConstant : public IHeatDispersionModel {
	public:
    void Update(Equations& state, const MixedAdsorbentLayer& layer) override;
		AxialHeatDispersionType GetModelType() override { return AxialHeatDispersionType::CONSTANT; }
		unsigned ReadsTransportProperties() const override { return kNoTransportProperties; }
		void EvaluateExpressions(const EvalContext& ctx) override { dispersion_coefficient_.Evaluate(ctx); }

		ExpressionParam dispersion_coefficient_{0.0};

	private:
		friend class cereal::access;
		// Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
		// deck field goes to the parameter registry and the version 2 layout, not here.
		template <class Archive>
		void serialize(Archive& ar, std::uint32_t const version) {
			ar(
				cereal::virtual_base_class<IHeatDispersionModel>(this),
				cereal::make_nvp("Constant_Longitudinal_Heat_Dispersion", dispersion_coefficient_)
			);
		}
	};

	class HeatDispersionModelRuthven : public IHeatDispersionModel {
	public:
    void Update(Equations& state, const MixedAdsorbentLayer& layer) override;
		AxialHeatDispersionType GetModelType() override { return AxialHeatDispersionType::RUTHVEN; } // Ruthven (1984, Principles of adsorption and adsorption processes)
		unsigned ReadsTransportProperties() const override { return kNoTransportProperties; }

	private:
		friend class cereal::access;
		// Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
		// deck field goes to the parameter registry and the version 2 layout, not here.
		template <class Archive>
		void serialize(Archive& ar, std::uint32_t const version) {
			ar(cereal::virtual_base_class<IHeatDispersionModel>(this));

			if (version >= 2) {
				// Future expansion
			}
		}
	};

	class HeatDispersionModelYagiandKunii : public IHeatDispersionModel {
	public:
    void Update(Equations& state, const MixedAdsorbentLayer& layer) override;
		AxialHeatDispersionType GetModelType() override { return AxialHeatDispersionType::YAGI_AND_KUNII; } // (1957, Studies on effective thermal conductivities in packed beds)
		unsigned ReadsTransportProperties() const override { return kReynoldsNumber | kGasThermalConductivity; }

	private:
		friend class cereal::access;
		// Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
		// deck field goes to the parameter registry and the version 2 layout, not here.
		template <class Archive>
		void serialize(Archive& ar, std::uint32_t const version) {
			ar(cereal::virtual_base_class<IHeatDispersionModel>(this));

			if (version >= 2) {
				// Future expansion
			}
		}
	};

	// Packed-bed axial heat dispersion as a stagnant term plus a dynamic term:
	//   lambda = k0 + c k_g Pr Re,  Pr = cp mu / k_g,  Re = rho |u| d_p / mu
	// (u superficial). The dynamic coefficient c is a parameter. Literature
	// values: 0.75 (Yagi and Kunii 1957), 0.5 (Wakao and Kaguei 1982) and
	// 1/K_ax with K_ax about 2 (Bauer and Schlunder 1978; the form and the
	// constant are to be confirmed). The stagnant term k0 is the kind's: the
	// Krupiczka-type ratio (KrupiczkaConductivityRatio) or Zehner-Schlunder
	// (ZehnerSchlunderConductivityRatio). k_s is the layer's effective solid
	// conductivity. A structured layer cannot use them (deck checks).
	class HeatDispersionModelStagnantDynamic : public IHeatDispersionModel {
	public:
		explicit HeatDispersionModelStagnantDynamic(double dynamic_coefficient)
		    : dynamic_coefficient_(dynamic_coefficient) {}
		unsigned ReadsTransportProperties() const override { return kReynoldsNumber | kGasThermalConductivity; }
		void EvaluateExpressions(const EvalContext& ctx) override { dynamic_coefficient_.Evaluate(ctx); }

		ExpressionParam dynamic_coefficient_;  // c [-]

	protected:
		template <class Stagnant>
		void UpdateWith(Equations& state, const MixedAdsorbentLayer& layer, Stagnant stagnant_ratio);

	private:
		friend class cereal::access;
		// Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
		// deck field goes to the parameter registry and the version 2 layout, not here.
		template <class Archive>
		void serialize(Archive& ar, std::uint32_t const version) {
			(void)version;
			ar(cereal::virtual_base_class<IHeatDispersionModel>(this),
			   cereal::make_nvp("Dynamic_Coefficient", dynamic_coefficient_));
		}
	};

	// Krupiczka-type stagnant term plus c k_g Pr Re. With c = 0.75 (the
	// default) it is the yagi_kunii model, bitwise.
	class HeatDispersionModelKrupiczka : public HeatDispersionModelStagnantDynamic {
	public:
		HeatDispersionModelKrupiczka() : HeatDispersionModelStagnantDynamic(0.75) {}
		void Update(Equations& state, const MixedAdsorbentLayer& layer) override;
		AxialHeatDispersionType GetModelType() override { return AxialHeatDispersionType::KRUPICZKA; }

	private:
		friend class cereal::access;
		// Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
		// deck field goes to the parameter registry and the version 2 layout, not here.
		template <class Archive>
		void serialize(Archive& ar, std::uint32_t const version) {
			(void)version;
			ar(cereal::base_class<HeatDispersionModelStagnantDynamic>(this));
		}
	};

	// Zehner-Schlunder stagnant term (sphere shape factor C = 1.25, also used
	// for other particle shapes) plus c k_g Pr Re. Default c = 0.5 (Wakao and
	// Kaguei; Bauer and Schlunder at K_ax = 2).
	class HeatDispersionModelZehnerSchlunder : public HeatDispersionModelStagnantDynamic {
	public:
		HeatDispersionModelZehnerSchlunder() : HeatDispersionModelStagnantDynamic(0.5) {}
		void Update(Equations& state, const MixedAdsorbentLayer& layer) override;
		AxialHeatDispersionType GetModelType() override { return AxialHeatDispersionType::ZEHNER_SCHLUNDER; }

	private:
		friend class cereal::access;
		// Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
		// deck field goes to the parameter registry and the version 2 layout, not here.
		template <class Archive>
		void serialize(Archive& ar, std::uint32_t const version) {
			(void)version;
			ar(cereal::base_class<HeatDispersionModelStagnantDynamic>(this));
		}
	};

	// Axial conduction in a structured layer (monolith, laminate), on the
	// cross-sections the gas and the solid occupy in parallel (the parallel
	// bound of the effective conductivity of a two-phase medium; for straight
	// channels with walls continuous along the flow it is exact, see e.g.
	// Kaviany, Principles of Heat Transfer in Porous Media, 2nd ed., 1995):
	//   LTNE: lambda = OFA k_g, the gas's alone; the solid conducts in its own
	//         energy balance (DomainVectors::solid_conductivity, (1 - OFA) k_s).
	//   LTE:  lambda = OFA k_g + (1 - OFA) k_s, one temperature for both.
	// k_s is the layer's effective solid conductivity (the composition-weighted
	// value, MixedAdsorbentLayer::GetEffectiveThermalConductivity). Thermal
	// Taylor dispersion in the channels is neglected, as it is small at the
	// channel Peclet numbers of adsorption contactors. A packed layer cannot use
	// it (deck checks).
	class HeatDispersionModelChannel : public IHeatDispersionModel {
	public:
		void Update(Equations& state, const MixedAdsorbentLayer& layer) override;
		AxialHeatDispersionType GetModelType() override { return AxialHeatDispersionType::CHANNEL; }
		unsigned ReadsTransportProperties() const override { return kGasThermalConductivity; }

	private:
		friend class cereal::access;
		// Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
		// deck field goes to the parameter registry and the version 2 layout, not here.
		template <class Archive>
		void serialize(Archive& ar, std::uint32_t const version) {
			(void)version;
			ar(cereal::virtual_base_class<IHeatDispersionModel>(this));
		}
	};

	// Factory Functions
	inline std::unique_ptr<IDispersionModel> CreateAxialDispersionModel(AxialDispersionType type) {
		switch (type) {
		case AxialDispersionType::CONSTANT: return std::make_unique<DispersionModelConstant>();
		case AxialDispersionType::RUTHVEN: return std::make_unique<DispersionModelRuthven>();
		case AxialDispersionType::TAYLOR_ARIS: return std::make_unique<DispersionModelTaylorAris>();
		case AxialDispersionType::EDWARDS_RICHARDSON: return std::make_unique<DispersionModelEdwardsRichardson>();
		case AxialDispersionType::WAKAO_FUNAZKRI: return std::make_unique<DispersionModelWakaoFunazkri>();
		case AxialDispersionType::CHUNG_WEN: return std::make_unique<DispersionModelChungWen>();
		default: return nullptr;
		}
	}

	inline std::unique_ptr<IHeatDispersionModel> CreateAxialHeatDispersionModel(AxialHeatDispersionType type) {
		switch (type) {
		case AxialHeatDispersionType::CONSTANT: return std::make_unique<HeatDispersionModelConstant>();
		case AxialHeatDispersionType::RUTHVEN: return std::make_unique<HeatDispersionModelRuthven>();
		case AxialHeatDispersionType::YAGI_AND_KUNII: return std::make_unique<HeatDispersionModelYagiandKunii>();
		case AxialHeatDispersionType::CHANNEL: return std::make_unique<HeatDispersionModelChannel>();
		case AxialHeatDispersionType::KRUPICZKA: return std::make_unique<HeatDispersionModelKrupiczka>();
		case AxialHeatDispersionType::ZEHNER_SCHLUNDER: return std::make_unique<HeatDispersionModelZehnerSchlunder>();
		default: return nullptr;
		}
	}

} // end adsim namespace

// Class versions live next to the inline serialize templates: every
// translation unit that saves or loads a deck must see the same numbers.
CEREAL_CLASS_VERSION(adsim::DispersionModelConstant, 1);
CEREAL_CLASS_VERSION(adsim::HeatDispersionModelConstant, 1);
CEREAL_CLASS_VERSION(adsim::DispersionModelRuthven, 3);
CEREAL_CLASS_VERSION(adsim::DispersionModelTaylorAris, 3);
CEREAL_CLASS_VERSION(adsim::DispersionModelEdwardsRichardson, 1);
CEREAL_CLASS_VERSION(adsim::DispersionModelWakaoFunazkri, 1);
CEREAL_CLASS_VERSION(adsim::DispersionModelChungWen, 1);
CEREAL_CLASS_VERSION(adsim::HeatDispersionModelRuthven, 1);
CEREAL_CLASS_VERSION(adsim::HeatDispersionModelYagiandKunii, 1);
CEREAL_CLASS_VERSION(adsim::HeatDispersionModelChannel, 1);
CEREAL_CLASS_VERSION(adsim::HeatDispersionModelStagnantDynamic, 1);
CEREAL_CLASS_VERSION(adsim::HeatDispersionModelKrupiczka, 1);
CEREAL_CLASS_VERSION(adsim::HeatDispersionModelZehnerSchlunder, 1);
