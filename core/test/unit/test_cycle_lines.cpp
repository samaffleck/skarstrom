/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Lines: the named sources and sinks of a cycle (boundary_conditions/line.h),
// their cascades (deck_edit.h), registry entries, checks, deck file and view.

#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_edit.h"
#include "adsim/objects/deck_format_v2.h"
#include "adsim/objects/deck_io.h"
#include "adsim/objects/deck_view.h"
#include "adsim/objects/user_data.h"
#include "adsim/parameters/parameter_registry.h"
#include "../fixtures/atomic_write.h"

namespace adsim {
namespace {

namespace fs = std::filesystem;
const fs::path kExamples = fs::current_path() / ".." / "examples" / "decks";

std::string ReadText(const fs::path& p) {
  std::ifstream in(p, std::ios::binary);
  std::ostringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

UserData LoadExample(const std::string& name) {
  UserData d;
  LoadDeck(d, ReadText(kExamples / name));
  return d;
}

// Two components, and one endpoint of each kind that a line serves.
struct Ends {
  size_t boundary, set_flow, pumped, valve, vacuum, vent;
};
UserData Deck(Ends& e) {
  UserData d;
  for (const char* c : {"Nitrogen", "Oxygen"}) build::AddComponent(d, c);
  const size_t a = build::AddStep(d, "A");
  e.boundary = build::SetPressureBoundary(d, a, "bottom", "inlet", "linear");
  build::SetPump(d, e.boundary, "compressor", "isothermal", "constant");
  build::SetFlowBoundary(d, a, "top", "outlet");
  e.vent = build::AddValveStream(d, a, "top", "Vent", "constant");
  const size_t b = build::AddStep(d, "B");
  build::SetFlowBoundary(d, b, "bottom", "inlet");
  e.set_flow = build::AddStream(d, b, "bottom", "Set flow", "molar_flow", "constant");
  e.pumped = build::AddPumpStream(d, b, "bottom", "Pumped", "constant", "isothermal", "constant");
  e.valve = build::AddValveStream(d, b, "bottom", "Valve", "exponential");
  build::SetTemperatureProfile(d, e.valve, "linear");
  build::SetFlowBoundary(d, b, "top", "outlet");
  e.vacuum = build::AddPumpStream(d, b, "top", "Vacuum", "constant", "isothermal", "constant");
  d.EvaluateAllExpressions();
  return d;
}

std::string EndpointPath(size_t id, const std::string& leaf) { return "endpoint[" + std::to_string(id) + "]." + leaf; }

// A source at p_feed, 40 degC, air.
size_t AddFeed(UserData& d) {
  const size_t id = AddLine(d, LineKind::SOURCE, "Feed");
  ParameterRegistry reg(d);
  const std::string line = "line[" + std::to_string(id) + "].";
  reg.Get(line + "pressure").SetText("2 [bar]");
  reg.Get(line + "temperature").SetText("313.15");
  reg.Get(line + "y[Nitrogen]").SetText("1 - 0.21");
  reg.Get(line + "y[Oxygen]").SetText("0.21");
  d.EvaluateAllExpressions();
  return id;
}

TEST(CycleLines, GivesTheOutsideValuesOfEveryEndpointKind) {
  Ends e{};
  UserData d = Deck(e);
  std::string err;
  const size_t feed = AddFeed(d);
  for (size_t id : {e.boundary, e.set_flow, e.pumped, e.valve}) ASSERT_TRUE(SetEndpointLine(d, id, feed, err)) << err;
  ParameterRegistry(d).Get(EndpointPath(e.boundary, "pressure_linear_end")).SetValue(5e5);
  const size_t vac = AddLine(d, LineKind::SINK, "Vacuum header");
  ParameterRegistry(d).Get("line[" + std::to_string(vac) + "].pressure").SetValue(1.1e5);
  for (size_t id : {e.vacuum, e.vent}) ASSERT_TRUE(SetEndpointLine(d, id, vac, err)) << err;
  ASSERT_TRUE(d.EvaluateAllExpressions(err)) << err;

  for (size_t id : {e.boundary, e.set_flow, e.pumped, e.valve}) {
    auto h = *d.cycle.FindEndpoint(id);
    const auto& y = h.stream ? h.stream->mole_fraction : h.pressure->mole_fraction_;
    EXPECT_DOUBLE_EQ(y.at("Nitrogen").Get(), 0.79);
    EXPECT_DOUBLE_EQ(y.at("Oxygen").Get(), 0.21);
  }
  auto* boundary = d.cycle.FindEndpoint(e.boundary)->pressure;
  EXPECT_DOUBLE_EQ(boundary->temperature_.Get(), 313.15);
  // The suction pressure is the line's; the pressure at the bed end is not.
  EXPECT_DOUBLE_EQ(dynamic_cast<Compressor&>(*boundary->pump_).suction_pressure_.Get(), 2e5);
  EXPECT_DOUBLE_EQ(dynamic_cast<LinearBoundaryValue&>(*boundary->pressure_).end_value_.Get(), 5e5);
  auto* pumped = dynamic_cast<PumpBoundaryStream*>(d.cycle.FindEndpoint(e.pumped)->stream);
  EXPECT_DOUBLE_EQ(dynamic_cast<Compressor&>(*pumped->pump_).suction_pressure_.Get(), 2e5);
  // A ramp keeps its shape and ends at the line's value.
  auto* valve = dynamic_cast<ValveBoundaryStream*>(d.cycle.FindEndpoint(e.valve)->stream);
  EXPECT_DOUBLE_EQ(dynamic_cast<ExponentialBoundaryValue&>(*valve->boundary_value_).end_value_.Get(), 2e5);
  EXPECT_DOUBLE_EQ(dynamic_cast<LinearBoundaryValue&>(*valve->temperature_profile_).end_value_.Get(), 313.15);
  auto* vacuum = dynamic_cast<PumpBoundaryStream*>(d.cycle.FindEndpoint(e.vacuum)->stream);
  EXPECT_DOUBLE_EQ(dynamic_cast<VacuumPump&>(*vacuum->pump_).discharge_pressure_.Get(), 1.1e5);
  auto* vent = dynamic_cast<ValveBoundaryStream*>(d.cycle.FindEndpoint(e.vent)->stream);
  EXPECT_DOUBLE_EQ(dynamic_cast<ConstantBoundaryValue&>(*vent->boundary_value_).constant_value_.Get(), 1.1e5);

  // The registry lists each given value once: at the line.
  ParameterRegistry reg(d);
  EXPECT_NE(reg.Find("line[Feed].pressure"), nullptr);
  for (const char* leaf : {"temperature", "y[Nitrogen]", "pump.suction_pressure"})
    EXPECT_EQ(reg.Find(EndpointPath(e.boundary, leaf)), nullptr) << leaf;
  for (const char* leaf : {"pressure_exponential_end", "temperature_linear_end"})
    EXPECT_EQ(reg.Find(EndpointPath(e.valve, leaf)), nullptr) << leaf;
  for (const char* leaf : {"pressure_exponential_factor", "temperature_linear_start", "valve.cv"})
    EXPECT_NE(reg.Find(EndpointPath(e.valve, leaf)), nullptr) << leaf;
  EXPECT_NE(reg.Find(EndpointPath(e.boundary, "pressure_linear_end")), nullptr);
  EXPECT_NE(reg.Find(EndpointPath(e.set_flow, "molar_flow")), nullptr);
}

TEST(CycleLines, ALineFollowsUserVariables) {
  Ends e{};
  UserData d = Deck(e);
  std::string err;
  const size_t feed = AddFeed(d);
  ASSERT_TRUE(SetEndpointLine(d, e.valve, feed, err)) << err;
  build::AddVariable(d, "p_feed", "pressure", "", "");
  {
    ParameterRegistry reg(d);
    reg.Get("variable[p_feed]").SetValue(3e5);
    reg.Get("line[1].pressure").SetText("2 * p_feed");
  }
  ASSERT_TRUE(d.EvaluateAllExpressions(err)) << err;
  auto* valve = dynamic_cast<ValveBoundaryStream*>(d.cycle.FindEndpoint(e.valve)->stream);
  EXPECT_DOUBLE_EQ(dynamic_cast<ExponentialBoundaryValue&>(*valve->boundary_value_).end_value_.Get(), 6e5);
}

TEST(CycleLines, Cascades) {
  Ends e{};
  UserData d = Deck(e);
  std::string err;
  const size_t feed = AddFeed(d);
  EXPECT_EQ(d.cycle.FindLine(AddLine(d, LineKind::SOURCE))->name_, "Source 1");
  EXPECT_EQ(d.cycle.FindLine(AddLine(d, LineKind::SOURCE, "Feed"))->name_, "Feed 2");
  EXPECT_FALSE(RenameLine(d, feed, "Source 1", err));
  EXPECT_FALSE(RenameLine(d, feed, "", err));
  EXPECT_TRUE(RenameLine(d, feed, "Feed gas", err)) << err;

  // A source is for inlets only.
  EXPECT_FALSE(SetEndpointLine(d, e.vent, feed, err));
  EXPECT_FALSE(SetEndpointLine(d, e.valve, 99, err));

  // A line replaces a connection and a buffer tank, and they replace a line.
  auto line_of = [&](size_t id) { return d.cycle.FindEndpoint(id)->LineId(); };
  ASSERT_TRUE(ConnectEndpoints(d, e.vent, e.set_flow, err)) << err;
  ASSERT_TRUE(SetEndpointLine(d, e.set_flow, feed, err)) << err;
  EXPECT_FALSE(d.cycle.FindEndpoint(e.vent)->stream->connection_.IsConnected());
  build::SetBufferTank(d, e.set_flow, e.vent);
  EXPECT_EQ(line_of(e.set_flow), 0u);
  EXPECT_DOUBLE_EQ(d.cycle.FindEndpoint(e.set_flow)->stream->mole_fraction.at("Oxygen").Get(), 0.21);
  ASSERT_TRUE(SetEndpointLine(d, e.set_flow, feed, err)) << err;
  EXPECT_FALSE(d.cycle.FindEndpoint(e.set_flow)->stream->buffer_tank_.IsActive());
  ASSERT_TRUE(ConnectEndpoints(d, e.vent, e.set_flow, err)) << err;
  EXPECT_EQ(line_of(e.set_flow), 0u);

  // The line follows a change of the stream and of the end, and a copy.
  ASSERT_TRUE(SetEndpointLine(d, e.set_flow, feed, err)) << err;
  ASSERT_TRUE(SetStreamKind(d, 2, BoundaryLocation::BOTTOM, 0, BoundaryStreamType::VALVE, err)) << err;
  EXPECT_EQ(line_of(e.set_flow), feed);
  size_t copy = 0;
  ASSERT_TRUE(DuplicateStep(d, 2, copy, err)) << err;
  auto* copied = dynamic_cast<FlowBoundaryCondition*>(d.cycle.FindStepById(copy)->bottom_boundary_condition_.get());
  EXPECT_EQ(copied->streams_.at(0)->line_id_, feed);
  ASSERT_TRUE(SetBoundaryConditionKind(d, 2, BoundaryLocation::BOTTOM, BoundaryType::PRESSURE, err)) << err;
  EXPECT_EQ(dynamic_cast<PressureBoundaryCondition&>(*d.cycle.FindStepById(2)->bottom_boundary_condition_).line_id_, feed);
  EXPECT_EQ(d.Clone().cycle.lines_.size(), d.cycle.lines_.size());

  // Components.
  ASSERT_TRUE(AddComponentToDeck(d, "Argon", err)) << err;
  EXPECT_EQ(d.cycle.FindLine(feed)->mole_fraction_.count("Argon"), 1u);
  ASSERT_TRUE(RemoveComponentFromDeck(d, "Argon", err)) << err;
  EXPECT_EQ(d.cycle.FindLine(feed)->mole_fraction_.count("Argon"), 0u);

  // A removed line leaves its values on the endpoints.
  ASSERT_TRUE(RemoveLine(d, feed, err)) << err;
  for (const auto& h : d.cycle.Endpoints()) EXPECT_NE(h.LineId(), feed);
  EXPECT_DOUBLE_EQ(copied->streams_.at(0)->temperature_.Get(), 313.15);
  EXPECT_NE(ParameterRegistry(d).Find(EndpointPath(copied->streams_.at(0)->endpoint_id_, "temperature")), nullptr);
}

TEST(CycleLines, ChecksRefuseABadReference) {
  UserData d = LoadExample("Perez2019_A.json");
  std::string err;
  ASSERT_FALSE(d.cycle.lines_.empty());
  ASSERT_TRUE(d.PerformChecks(err)) << err;
  auto endpoints = d.cycle.Endpoints();
  const auto it = std::find_if(endpoints.begin(), endpoints.end(), [](const auto& h) { return h.LineId() != 0; });
  ASSERT_NE(it, endpoints.end());
  const size_t line = it->LineId();

  it->LineId() = 99;
  err.clear();
  EXPECT_FALSE(d.PerformChecks(err));
  EXPECT_NE(err.find("does not exist"), std::string::npos) << err;
  EXPECT_EQ(PruneLines(d), 1u);

  it->LineId() = line;
  Line& l = *d.cycle.FindLine(line);
  l.kind_ = l.kind_ == LineKind::SOURCE ? LineKind::SINK : LineKind::SOURCE;
  err.clear();
  EXPECT_FALSE(d.PerformChecks(err));
  EXPECT_NE(err.find("An inlet needs a source"), std::string::npos) << err;
  EXPECT_GE(PruneLines(d), 1u);
  err.clear();
  EXPECT_TRUE(d.PerformChecks(err)) << err;
}

// Each endpoint's own values, as the solver reads them.
std::string EndpointValues(UserData d) {
  std::string err;
  for (const auto& h : d.cycle.Endpoints()) h.LineId() = 0;
  d.cycle.lines_.clear();
  ParameterRegistry reg(d);
  std::string out;
  for (const auto& p : reg.All()) {
    if (p.Path().rfind("endpoint[", 0) != 0) continue;
    char buf[40];
    std::snprintf(buf, sizeof(buf), "\t%.17g\n", p.GetValue());
    out += p.Path() + "\t" + p.GetText() + buf;
  }
  return out;
}

TEST(CycleLines, MakeLinesKeepsEveryValueOfTheExampleDecks) {
  for (const auto& entry : fs::directory_iterator(kExamples)) {
    if (entry.path().extension() != ".json") continue;
    SCOPED_TRACE(entry.path().string());
    UserData file, d;
    LoadDeck(file, ReadText(entry.path()));
    test::RemoveAllLines(file);
    LoadDeck(d, SaveDeck(file));  // numbers in the text form of a save
    EXPECT_TRUE(d.cycle.lines_.empty());
    const std::string before = EndpointValues(d.Clone());
    const size_t made = MakeLinesFromDeck(d);
    EXPECT_EQ(made, d.cycle.lines_.size());
    d.EvaluateAllExpressions();
    EXPECT_EQ(EndpointValues(d.Clone()), before);
    // Every free endpoint has a line now, so a second call adds none.
    for (const auto& h : d.cycle.Endpoints()) {
      const bool connected = (h.stream ? h.stream->connection_ : h.pressure->connection_).IsConnected();
      const bool tank = (h.stream ? h.stream->buffer_tank_ : h.pressure->buffer_tank_).IsActive();
      EXPECT_EQ(h.LineId() != 0, !connected && !tank);
    }
    EXPECT_EQ(MakeLinesFromDeck(d), 0u);

    // The deck file gives the lines back, byte for byte.
    const std::string text = SaveDeck(d);
    UserData read;
    ASSERT_NO_THROW(LoadDeck(read, text));
    EXPECT_EQ(SaveDeck(read), text);
    EXPECT_EQ(EndpointValues(read.Clone()), before);
  }
}

TEST(CycleLines, MakeLinesNamesAndGroups) {
  Ends e{};
  UserData d = Deck(e);
  for (size_t id : {e.boundary, e.set_flow, e.pumped, e.valve}) {
    auto h = *d.cycle.FindEndpoint(id);
    (h.stream ? h.stream->mole_fraction : h.pressure->mole_fraction_)["Nitrogen"] = 1.0;
  }
  // The compressors draw at 1 bar; the valve is at another pressure; the set
  // flow has no pressure and joins the first line with its gas.
  auto* valve = dynamic_cast<ValveBoundaryStream*>(d.cycle.FindEndpoint(e.valve)->stream);
  dynamic_cast<ExponentialBoundaryValue&>(*valve->boundary_value_).end_value_ = 4e5;
  dynamic_cast<LinearBoundaryValue&>(*valve->temperature_profile_).end_value_ = 293.0;
  // Another text of the same number.
  dynamic_cast<ConstantBoundaryValue&>(*dynamic_cast<ValveBoundaryStream*>(d.cycle.FindEndpoint(e.vent)->stream)->boundary_value_)
      .constant_value_.SetExpr("100000");
  ASSERT_EQ(MakeLinesFromDeck(d), 3u);
  auto line = [&](size_t id) { return d.cycle.FindEndpoint(id)->LineId(); };
  EXPECT_EQ(line(e.boundary), line(e.pumped));
  EXPECT_EQ(line(e.boundary), line(e.set_flow));
  EXPECT_NE(line(e.boundary), line(e.valve));
  EXPECT_EQ(line(e.vent), line(e.vacuum));
  EXPECT_EQ(d.cycle.FindLine(line(e.boundary))->name_, "Pumped");
  EXPECT_EQ(d.cycle.FindLine(line(e.valve))->name_, "Valve");
  EXPECT_EQ(d.cycle.FindLine(line(e.vent))->name_, "Vent");
}

std::string LoadError(const std::string& text) {
  UserData d;
  try {
    LoadDeck(d, text);
  } catch (const std::exception& e) {
    return e.what();
  }
  return "";
}

std::string Replaced(std::string text, const std::string& from, const std::string& to) {
  const size_t at = text.find(from);
  EXPECT_NE(at, std::string::npos) << from;
  return at == std::string::npos ? text : text.replace(at, from.size(), to);
}

TEST(CycleLines, DeckFile) {
  UserData d = LoadExample("Perez2019_A.json");
  std::string err;
  test::RemoveAllLines(d);
  EXPECT_EQ(SaveDeck(d).find("\"lines\""), std::string::npos);  // no key without lines
  MakeLinesFromDeck(d);
  size_t boundary = 0;
  for (const auto& h : d.cycle.Endpoints())
    if (h.pressure) boundary = h.id;
  ASSERT_NE(boundary, 0u);
  ASSERT_TRUE(SetPressureBoundaryName(d, boundary, "Product end", err)) << err;
  const std::string text = SaveDeck(d);
  UserData read;
  LoadDeck(read, text);
  EXPECT_EQ(SaveDeck(read), text);
  EXPECT_EQ(read.cycle.FindEndpoint(boundary)->label, "Product end");
  EXPECT_EQ(read.cycle.FindEndpoint(boundary)->summary_name, kPressureBoundaryEndpointName);

  EXPECT_NE(LoadError(Replaced(text, "\"line\": 1,", "\"line\": 99,")).find("no line with id 99"), std::string::npos);
  EXPECT_NE(LoadError(Replaced(text, "\"line\": 1,", "\"line\": 1, \"temperature\": \"300\",")).find("gives its temperature"),
            std::string::npos);
  EXPECT_NE(LoadError(Replaced(text, "\"kind\": \"source\"", "\"kind\": \"tank\"")).find("unknown line kind 'tank'"),
            std::string::npos);
}

TEST(CycleLines, DeckView) {
  UserData d = LoadExample("Perez2019_A.json");
  const std::string view = DeckView(d);
  EXPECT_NE(view.find("\"lines\""), std::string::npos);
  EXPECT_NE(view.find("line[1].pressure"), std::string::npos);
}

}  // namespace
}  // namespace adsim
