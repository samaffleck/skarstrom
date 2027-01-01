/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/objects/reactor.h"
#include "adsim/equations/dispersion_model.h"
#include "adsim/equations/heat_transfer_model.h"
#include "adsim/equations/mass_transfer_model.h"
#include "adsim/equations/wall_temperature_boundary_condition.h"

#include <set>
#include <sstream>
#include <utility>


namespace adsim {

  bool Bed::PerformChecks(const AdsorbentDirectory& dir, std::string& errorMsg) const {
    if (layers_.layers_.empty()) {
      errorMsg += "Error: Adsorbent layers are empty. You need to add at least one layer to the column.\n";
      return false;
    }

    // Each layer's composition (CheckLayerComposition, porous_media.h): every
    // error of every layer is reported; warnings are left to the run-start
    // deck warnings (LayerCompositionWarnings).
    bool compositions_ok = true;
    for (const auto& layer : layers_.layers_) {
      for (const auto& issue : CheckLayerComposition(layer, dir)) {
        if (issue.severity != LayerCompositionIssue::Severity::Error) continue;
        errorMsg += issue.message + "\n";
        compositions_ok = false;
      }
    }
    if (!compositions_ok) return false;

    // Structured layers: a geometry that leaves an open channel (porous_media.h).
    bool geometry_ok = true;
    for (const auto& layer : layers_.layers_) {
      for (const auto& e : CheckLayerGeometry(layer)) {
        errorMsg += e + "\n";
        geometry_ok = false;
      }
    }
    if (!geometry_ok) return false;

    // A tapered bed: both diameters positive, and no structured layer (a
    // straight channel has one cross-section over its length).
    if (const auto* taper = std::get_if<TaperedBed>(&shape_)) {
      bool taper_ok = true;
      for (const auto& [name, value] : {std::pair{"bottom", taper->bottom_diameter.Get()}, std::pair{"top", taper->top_diameter.Get()}})
        if (!(value > 0.0)) {
          std::ostringstream os;
          os << "Error: The " << name << " diameter of the tapered bed is " << value << " m; it must be positive.\n";
          errorMsg += os.str();
          taper_ok = false;
        }
      for (const auto& layer : layers_.layers_)
        if (layer.IsStructured()) {
          errorMsg += "Error: Layer \"" + layer.name_ + "\" is a " + LayerKindList[static_cast<int>(layer.kind_)] +
                      ", whose channels have one cross-section over their length; a tapered bed holds packed layers only.\n";
          taper_ok = false;
        }
      if (!taper_ok) return false;
    }

    // A radial annulus: the same, and a wall that is the outer shell only. It
    // has one wall temperature, so no end to hold at a temperature, and it is
    // the side of no tube, so the tube correlations for h_i do not apply.
    if (const auto* annulus = RadialAnnulus()) {
      bool annulus_ok = true;
      auto fail = [&](const std::string& message) {
        errorMsg += "Error: " + message + "\n";
        annulus_ok = false;
      };
      for (const auto& [name, value] : {std::pair{"inner radius", annulus->inner_radius.Get()}, std::pair{"height", annulus->height.Get()}})
        if (!(value > 0.0)) {
          std::ostringstream os;
          os << "The " << name << " of the radial annulus bed is " << value << " m; it must be positive.";
          fail(os.str());
        }
      for (const auto& layer : layers_.layers_)
        if (layer.IsStructured())
          fail("Layer \"" + layer.name_ + "\" is a " + LayerKindList[static_cast<int>(layer.kind_)] +
               ", whose channels have one cross-section over their length; a radial annulus bed holds packed layers only.");
      const auto& outermost = layers_.layers_[GetOutermostLayerIndex()];
      const auto* hi = outermost.equations_.internal_heat_transfer_model_.get();
      if (!dynamic_cast<const ConstantInternalHeatTransferModel*>(hi)) {
        const char* used = dynamic_cast<const InternalHeatTransferModel_Dixon*>(hi)          ? "Dixon's coefficient"
                           : dynamic_cast<const InternalHeatTransferModel_Leva*>(hi)         ? "Leva's coefficient"
                           : dynamic_cast<const InternalHeatTransferModel_LiFinlayson*>(hi)  ? "Li and Finlayson's coefficient"
                           : dynamic_cast<const InternalHeatTransferModel_MartinNilles*>(hi) ? "Martin and Nilles's coefficient"
                                                                                             : "no constant coefficient";
        fail("Layer \"" + outermost.name_ + "\", the outermost layer of the radial annulus bed, uses " + used +
             " for the bed-to-wall heat transfer. The packed-bed correlations are for a tube with flow along its wall;"
             " use a constant coefficient (constant).");
      }
      if (dynamic_cast<const WallTemperatureBoundaryConditionFixed*>(equations_.wall_temperature_boundary_condition_.get()))
        fail("The wall of a radial annulus bed is its outer shell, at one temperature, and has no end to hold at a fixed"
             " temperature; use the zero-flux wall boundary (zero_flux).");
      if (!annulus_ok) return false;
    }

    // Closures that belong to one kind of layer. On a structured layer:
    // Ruthven's packed-bed dispersion (Taylor-Aris replaces it), the packed-bed
    // heat dispersion kinds (Ruthven, Yagi-Kunii, Krupiczka, Zehner-Schlunder;
    // channel conduction replaces them) and the packed-bed wall coefficients
    // (Dixon, Leva, Li-Finlayson, Martin-Nilles; a constant h_i replaces them). On a packed bed: Taylor-Aris dispersion and channel
    // conduction (they need channels).
    for (const auto& layer : layers_.layers_) {
      const std::string kind = LayerKindList[static_cast<int>(layer.kind_)];
      const auto* heat = layer.equations_.heat_dispersion_model_.get();
      const auto* wall = layer.equations_.internal_heat_transfer_model_.get();
      if (layer.IsStructured()) {
        const char* packed_closure = nullptr;
        const char* replacement = nullptr;
        if (dynamic_cast<const HeatDispersionModelRuthven*>(heat)) {
          packed_closure = "Ruthven's packed-bed heat dispersion";
          replacement = "use channel conduction (channel) or a constant axial conductivity";
        } else if (dynamic_cast<const HeatDispersionModelYagiandKunii*>(heat)) {
          packed_closure = "Yagi and Kunii's packed-bed heat dispersion";
          replacement = "use channel conduction (channel) or a constant axial conductivity";
        } else if (dynamic_cast<const HeatDispersionModelKrupiczka*>(heat)) {
          packed_closure = "the Krupiczka packed-bed heat dispersion";
          replacement = "use channel conduction (channel) or a constant axial conductivity";
        } else if (dynamic_cast<const HeatDispersionModelZehnerSchlunder*>(heat)) {
          packed_closure = "the Zehner-Schlunder packed-bed heat dispersion";
          replacement = "use channel conduction (channel) or a constant axial conductivity";
        } else if (dynamic_cast<const InternalHeatTransferModel_Dixon*>(wall)) {
          packed_closure = "Dixon's packed-bed wall heat transfer coefficient";
          replacement = "use a constant coefficient";
        } else if (dynamic_cast<const InternalHeatTransferModel_Leva*>(wall)) {
          packed_closure = "Leva's packed-bed wall heat transfer coefficient";
          replacement = "use a constant coefficient";
        } else if (dynamic_cast<const InternalHeatTransferModel_LiFinlayson*>(wall)) {
          packed_closure = "Li and Finlayson's packed-bed wall heat transfer coefficient";
          replacement = "use a constant coefficient";
        } else if (dynamic_cast<const InternalHeatTransferModel_MartinNilles*>(wall)) {
          packed_closure = "Martin and Nilles's packed-bed wall heat transfer coefficient";
          replacement = "use a constant coefficient";
        }
        if (packed_closure) {
          errorMsg += "Error: Layer \"" + layer.name_ + "\" is a " + kind + " but uses " + packed_closure +
                      ", which reads the particle diameter; " + replacement + ".\n";
          return false;
        }
      } else if (dynamic_cast<const HeatDispersionModelChannel*>(heat)) {
        errorMsg += "Error: Layer \"" + layer.name_ + "\" is a packed bed but uses channel heat conduction, which is"
                    " for monoliths and laminates; use Ruthven, Krupiczka (krupiczka) or Zehner-Schlunder"
                    " (zehner_schlunder) heat dispersion or a constant axial conductivity.\n";
        return false;
      }
    }
    for (const auto& layer : layers_.layers_) {
      const auto* disp = layer.equations_.dispersion_model_.get();
      const char* packed_dispersion = dynamic_cast<const DispersionModelRuthven*>(disp)              ? "Ruthven's"
                                      : dynamic_cast<const DispersionModelEdwardsRichardson*>(disp) ? "Edwards and Richardson's"
                                      : dynamic_cast<const DispersionModelWakaoFunazkri*>(disp)     ? "Wakao and Funazkri's"
                                      : dynamic_cast<const DispersionModelChungWen*>(disp)          ? "Chung and Wen's"
                                                                                                     : nullptr;
      if (layer.IsStructured() && packed_dispersion) {
        errorMsg += "Error: Layer \"" + layer.name_ + "\" is a " + LayerKindList[static_cast<int>(layer.kind_)] +
                    " but uses " + packed_dispersion +
                    " packed-bed dispersion; use Taylor-Aris dispersion (taylor_aris) or a constant coefficient.\n";
        return false;
      }
      if (!layer.IsStructured() && dynamic_cast<const DispersionModelTaylorAris*>(disp)) {
        errorMsg += "Error: Layer \"" + layer.name_ + "\" is a packed bed but uses Taylor-Aris dispersion, which is for"
                    " channels; use Ruthven dispersion or a constant coefficient.\n";
        return false;
      }
    }

    // The mass-transfer resistances of every solid a layer uses
    // (CheckMassTransferModel, mass_transfer_model.h): every error reported;
    // the warnings are run-start deck warnings (MassTransferWarnings).
    {
      std::set<AdsorbentID> in_layer;
      for (const auto& layer : layers_.layers_)
        for (const auto& [id, frac] : layer.composition_) in_layer.insert(id);
      std::vector<std::string> errors, warnings;
      for (AdsorbentID id : in_layer) {
        if (!dir.Contains(id)) continue;
        const Adsorbent& ads = dir.Get(id);
        for (const auto& [component, model] : ads.adsorption_source_.mass_transfer_models_)
          if (model) CheckMassTransferModel(*model, "the " + component + " kinetics of " + ads.name_, errors, warnings);
      }
      for (const auto& e : errors) errorMsg += e + "\n";
      if (!errors.empty()) return false;
    }

    // Check that LTNE mode has a valid particle heat transfer model
    if (equations_.thermal_equilibrium_mode_ == ThermalEquilibriumMode::NON_LOCAL) {
      if (!equations_.particle_heat_transfer_model_) {
        errorMsg += "Error: Local thermal non-equilibrium (LTNE) mode requires a particle heat transfer model.\n";
        return false;
      }
    }

    // A user-set isothermal temperature must be a physical (positive) absolute
    // temperature; the initial-condition temperature is checked with the ICs.
    if (equations_.IsIsothermal() && !equations_.isothermal_use_initial_temperature_
        && !(equations_.isothermal_temperature_.Get() > 0.0)) {
      errorMsg += "Error: The isothermal temperature must be greater than 0 K.\n";
      return false;
    }

    return true;
  }

  void Bed::Initialise(const AdsorbentDirectory& dir, Fluid& fluid) {
    auto& layers = layers_.layers_;

    int start_index = 1 + (bottom_void_.enabled_ ? 1 : 0);
    for (auto& layer : layers) {
      int end_index = start_index + layer.domain_.n_cells - 1;
      layer.Initialise(dir, fluid, start_index, end_index);
      start_index = end_index + 1;
    }

    equations_.binary_diffusion_model_.Initialise(GetNumberOfCells(), fluid.components_);
  }

  int Bed::GetNumberOfCells() const {
    auto& layers = layers_.layers_;
    int number_of_cells = 2;
    for (const auto& layer : layers) {
      number_of_cells += layer.domain_.n_cells;
    }
    if (bottom_void_.enabled_) ++number_of_cells;
    if (top_void_.enabled_) ++number_of_cells;
    return number_of_cells;
  }

  void Bed::RemoveComponent(const std::string& component, const AdsorbentDirectory& dir) {
    // Visit every adsorbent in the library, not only those currently in a layer:
    // one assigned to a layer later must not carry params for the removed component.
    for (auto& [ads_id, adsorbent] : dir.GetAll()) {
      const_cast<Adsorbent&>(adsorbent).adsorption_source_.RemoveComponent(component);
    }
  }

} // end adsim namespace
