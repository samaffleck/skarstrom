/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/solver/plant_size.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>

#include "adsim/objects/user_data.h"
#include "adsim/solver/kpi_history.h"
#include "adsim/solver/kpis.h"
#include "adsim/solver/log.h"

namespace adsim {

  namespace {

    constexpr double kPi = 3.14159265358979323846;

    // A solid with no reaction and no isotherm but Inert.
    bool IsInertSolid(const AdsorbentDirectory& dir, AdsorbentID id) {
      const auto it = dir.GetAll().find(id);
      if (it == dir.GetAll().end() || !it->second.reaction_source_.Empty()) return false;
      const auto& kinds = it->second.adsorption_source_.IsothermMap();
      return std::all_of(kinds.begin(), kinds.end(), [](const auto& k) { return k.second == IsothermType::INERT; });
    }

  }  // namespace

  PlantSize ComputePlantSize(const PlantSizeConfig& config, const PlantSizeColumn& column, int default_beds) {
    PlantSize out;
    auto positive = [](double v) { return std::isfinite(v) && v > 0.0; };
    if (!config.IsSet() || !positive(config.feed_flow)) return out;
    if (!positive(column.feed_rate) || !positive(column.area) || !positive(column.length)) return out;

    double diameter = std::numeric_limits<double>::infinity();
    if (!std::isnan(config.max_diameter)) {
      if (!positive(config.max_diameter)) return out;
      diameter = config.max_diameter;
    }
    if (!std::isnan(config.min_length_to_diameter)) {
      if (!positive(config.min_length_to_diameter)) return out;
      diameter = std::min(diameter, column.length / config.min_length_to_diameter);
    }
    const double beds = std::isnan(config.beds_per_train) ? default_beds : std::round(config.beds_per_train);
    if (!positive(beds)) return out;

    const double vessel_area = 0.25 * kPi * diameter * diameter;
    const double scale = vessel_area / column.area;
    const double trains = config.feed_flow / (beds * column.feed_rate * scale);
    if (!positive(trains)) return out;

    out.trains = trains;
    // A whole number of trains stays whole through the round-off.
    out.trains_installed = std::max(1.0, std::ceil(trains * (1.0 - 1e-9)));
    out.vessel_diameter = diameter;
    out.vessels = beds * out.trains_installed;
    out.bed_volume = out.vessels * scale * column.bed_volume;
    out.adsorbent_mass = out.vessels * scale * column.adsorbent_mass;
    out.inert_mass = out.vessels * scale * column.inert_mass;
    out.footprint = out.vessels * vessel_area;
    return out;
  }

  PlantSizeColumn PlantSizeColumnOf(const UserData& data, const EquationLog& eq_log, const BoundaryLog& b_log,
                                    int cycle, const std::vector<KPIEndpointRef>& feed_endpoints) {
    PlantSizeColumn out;
    double moles = 0.0;
    for (const auto& ep : feed_endpoints) moles += EndpointMolesIn(b_log, cycle, ep);
    out.feed_rate = moles / eq_log.sys_data.CycleTime(cycle);

    const DomainVectors& domain = eq_log.GetDomain();
    out.bed_volume = PackedBedVolume(domain);
    if (!domain.bed_positions.empty()) out.length = domain.bed_positions.back() - domain.bed_positions.front();
    const int first = domain.bed_face_index_begin, last = domain.bed_face_index_end - 1;
    const bool radial = !domain.face_radius.empty();
    if (radial || last < first || static_cast<size_t>(last) >= domain.face_area.size())
      out.area = std::numeric_limits<double>::quiet_NaN();
    else
      out.area = std::max(domain.face_area[static_cast<size_t>(first)], domain.face_area[static_cast<size_t>(last)]);

    std::map<AdsorbentID, double> masses;
    for (size_t i = 0; i < domain.cell_adsorbents.size() && i < domain.volume.size(); ++i)
      for (const auto& a : domain.cell_adsorbents[i]) masses[a.id] += a.bulk_density * domain.volume[i];
    for (const auto& [id, mass] : masses)
      (IsInertSolid(data.adsorbent_directory, id) ? out.inert_mass : out.adsorbent_mass) += mass;
    return out;
  }

  void ApplyPlantSizeKPIs(std::vector<KPIRecord>& records, const UserData& data, const EquationLog& eq_log,
                          const BoundaryLog& b_log, int cycle) {
    if (!data.kpi_config.plant.IsSet()) return;
    KPIConfig config = data.kpi_config;
    config.ResolveIds(data.cycle.step_list_);
    for (auto& r : records) {
      const ComponentKPIConfig* c = config.FindByComponent(r.component);
      if (!r.valid || !c) continue;
      const PlantSizeColumn column = PlantSizeColumnOf(data, eq_log, b_log, cycle, c->feed_endpoints);
      const PlantSize p = ComputePlantSize(config.plant, column, data.cost_estimator.vessel_count);
      r.plant_kpis = true;
      r.plant_trains = p.trains;
      r.plant_trains_installed = p.trains_installed;
      r.plant_vessel_diameter = p.vessel_diameter;
      r.plant_vessels = p.vessels;
      r.plant_bed_volume = p.bed_volume;
      r.plant_adsorbent_mass = p.adsorbent_mass;
      r.plant_inert_mass = p.inert_mass;
      r.plant_footprint = p.footprint;
    }
  }

}  // namespace adsim
