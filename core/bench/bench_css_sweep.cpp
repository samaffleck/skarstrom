// Full runs to cyclic steady state for one deck and one solver variant.
//
// bench_step_start compares variants over one cycle at CSS. This tool makes the
// whole run, from the initial conditions of the deck to the cycle where the CSS
// rule stops it, and writes one JSON file with what a comparison of variants
// needs: status, cycles to CSS, IDA counters, wall time, run-health codes, the
// KPIs of every cycle, and the end state and stream integrals of the last cycle.
// To run many decks, start one process for each (deck, variant);
// css_sweep_report.py compares the files.
//
// Usage:
//   bench_css_sweep [--variant SPEC] [--cycles N] [--css] [--name NAME]
//                   --out DIR deck.json
//
//   --variant SPEC  "plain" (default) or options joined with '+':
//                     fx=R      IDASettings::step_growth_threshold_
//                     h=H       settings.init_step [s]; 0 is IDA's own estimate
//                     reltol=R  relative tolerance (for reference runs)
//                     acc=N     acceleration: 0 none, 1 Aitken, 2 Anderson,
//                               3 Newton-Krylov, 4 Newton with the assembled
//                               cycle Jacobian (NewtonJacobian::Assembled)
//   --cycles N      at most N cycles (default: the deck's own number)
//   --css           use the end-of-cycle state test on a deck that has no CSS
//                   method (css.method none)
//   --name NAME     variant name in the file and its name (default: SPEC)
//
// Writes DIR/<deck>__<name>.json. The exit code is 1 if the run failed; the
// file is written then too.

#include "adsim/simulation.h"
#include "adsim/solver/cyclic_steady_state.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

  struct Options {
    std::string deck, out, spec = "plain", name;
    int cycles = 0;
    bool css = false;
    double threshold = 0.0, init_step = -1.0, reltol = 0.0;
    int acceleration = -1;
  };

  void ParseVariant(Options& o) {
    if (o.spec == "plain") return;
    size_t begin = 0;
    while (begin <= o.spec.size()) {
      const size_t end = std::min(o.spec.find('+', begin), o.spec.size());
      const std::string item = o.spec.substr(begin, end - begin);
      begin = end + 1;
      const size_t eq = item.find('=');
      if (eq == std::string::npos) throw std::invalid_argument("bad --variant item: " + item);
      const std::string key = item.substr(0, eq);
      const double value = std::stod(item.substr(eq + 1));
      if (key == "fx") o.threshold = value;
      else if (key == "h") o.init_step = value;
      else if (key == "reltol") o.reltol = value;
      else if (key == "acc" && value >= 0 && value <= 4) o.acceleration = static_cast<int>(value);
      else throw std::invalid_argument("unknown --variant item: " + item);
    }
  }

  Options Parse(int argc, char** argv) {
    Options o;
    for (int i = 1; i < argc; ++i) {
      const std::string arg = argv[i];
      const bool has_value = i + 1 < argc;
      if (arg == "--variant" && has_value) o.spec = argv[++i];
      else if (arg == "--cycles" && has_value) o.cycles = std::atoi(argv[++i]);
      else if (arg == "--name" && has_value) o.name = argv[++i];
      else if (arg == "--out" && has_value) o.out = argv[++i];
      else if (arg == "--css") o.css = true;
      else if (arg.rfind("--", 0) == 0) throw std::invalid_argument("unknown option " + arg);
      else o.deck = arg;
    }
    if (o.deck.empty() || o.out.empty()) throw std::invalid_argument("give a deck and --out DIR");
    ParseVariant(o);
    if (o.name.empty()) o.name = o.spec;
    return o;
  }

  std::string Quote(const std::string& s) {
    std::string r = "\"";
    for (const char c : s) {
      if (c == '"' || c == '\\') r += '\\';
      if (static_cast<unsigned char>(c) < 0x20) r += ' ';
      else r += c;
    }
    return r + '"';
  }

  std::string Number(double x) {
    if (!std::isfinite(x)) return "null";
    char buffer[40];
    std::snprintf(buffer, sizeof buffer, "%.15g", x);
    return buffer;
  }

  std::string Array(const std::vector<double>& v) {
    std::string r = "[";
    for (size_t i = 0; i < v.size(); ++i) r += (i ? "," : "") + Number(v[i]);
    return r + "]";
  }

  void WriteKpis(std::FILE* f, const std::vector<adsim::KPIRecord>& kpis) {
    std::fputs("\"kpis\": [", f);
    bool first = true;
    for (const auto& k : kpis) {
      if (!k.valid) continue;
      std::fprintf(f, "%s\n  {\"cycle\": %d, \"component\": %s, \"purity\": %s, \"recovery\": %s, "
                      "\"productivity_mass\": %s, \"productivity_volume\": %s, \"electrical_energy\": %s, "
                      "\"thermal_energy\": %s, \"cooling_duty\": %s, \"production_rate\": %s}",
                   first ? "" : ",", k.cycle, Quote(k.component).c_str(), Number(k.purity).c_str(),
                   Number(k.recovery).c_str(), Number(k.productivity_mass).c_str(), Number(k.productivity_volume).c_str(),
                   Number(k.electrical_energy).c_str(), Number(k.thermal_energy).c_str(), Number(k.cooling_duty).c_str(),
                   Number(k.production_rate).c_str());
      first = false;
    }
    std::fputs("],\n", f);
  }

  // The differential unknowns at the end of the last cycle, by field, and the
  // moles through each endpoint over its last run (the KPI quadratures).
  void WriteState(std::FILE* f, const adsim::CycleState& state) {
    std::fputs("\"fields\": [", f);
    bool first = true;
    for (const auto& field : state.fields) {
      if (!field.differential) continue;
      std::vector<double> values;
      for (const size_t i : field.index) values.push_back(state.y[i]);
      std::fprintf(f, "%s\n  {\"name\": %s, \"adsorbent\": %zu, \"values\": %s}", first ? "" : ",",
                   Quote(field.name).c_str(), field.adsorbent, Array(values).c_str());
      first = false;
    }
    std::fputs("],\n\"streams\": [", f);
    first = true;
    for (const auto& e : state.endpoints) {
      const adsim::EndpointIntegrals& integrals = e.history.integrals_;
      if (!integrals.valid) continue;
      std::fprintf(f, "%s\n  {\"endpoint\": %zu, \"name\": %s, \"moles_in\": %s, \"moles_out\": %s, \"energy\": %s, \"components\": {",
                   first ? "" : ",", e.endpoint_id, Quote(e.name).c_str(), Number(integrals.moles_in).c_str(),
                   Number(integrals.moles_out).c_str(), Number(integrals.energy).c_str());
      const std::map<std::string, double> in(integrals.component_in.begin(), integrals.component_in.end());
      bool first_component = true;
      for (const auto& entry : in) {
        std::fprintf(f, "%s%s: %s", first_component ? "" : ", ", Quote(entry.first).c_str(),
                     Number(integrals.NetComponentMolesIn(entry.first)).c_str());
        first_component = false;
      }
      std::fputs("}}", f);
      first = false;
    }
    std::fputs("],\n", f);
  }

}  // namespace

int main(int argc, char** argv) {
  Options o;
  try {
    o = Parse(argc, argv);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "%s\nusage: %s [--variant SPEC] [--cycles N] [--css] [--name NAME] --out DIR deck.json\n", e.what(), argv[0]);
    return 2;
  }
  adsim::Simulation sim = adsim::Simulation::FromFile(o.deck);
  adsim::UserData& data = sim.Data();
  if (o.threshold > 0.0) data.settings.step_growth_threshold_ = o.threshold;
  if (o.init_step >= 0.0) data.settings.init_step = o.init_step;
  constexpr double kEndOfCycleState = 4;
  if (o.css && sim.GetParameter("css.method") == 0) sim.SetParameter("css.method", kEndOfCycleState);
  if (o.acceleration >= 0) {
    using adsim::AccelerationMethod;
    constexpr AccelerationMethod kMethods[] = {AccelerationMethod::NONE, AccelerationMethod::AITKEN,
                                               AccelerationMethod::ANDERSON, AccelerationMethod::NEWTON_KRYLOV,
                                               AccelerationMethod::NEWTON_KRYLOV};
    data.settings.acc_css.method_ = kMethods[o.acceleration];
    data.settings.acc_css.newton_jacobian_ =
        o.acceleration == 4 ? adsim::NewtonJacobian::Assembled : adsim::NewtonJacobian::FiniteDifference;
  }

  adsim::RunOptions run;
  if (o.cycles > 0) run.cycles = o.cycles;
  if (o.reltol > 0.0) run.reltol = o.reltol;
  const adsim::RunResult r = sim.Run(run);

  std::filesystem::create_directories(o.out);
  const std::string deck = std::filesystem::path(o.deck).stem().string();
  const std::string path = (std::filesystem::path(o.out) / (deck + "__" + o.name + ".json")).string();
  std::FILE* f = std::fopen(path.c_str(), "w");
  if (!f) {
    std::fprintf(stderr, "cannot write %s\n", path.c_str());
    return 2;
  }
  const auto& s = r.stats;
  std::fprintf(f, "{\"deck\": %s, \"variant\": %s,\n\"status\": %s, \"message\": %s,\n", Quote(deck).c_str(),
               Quote(o.name).c_str(), Quote(adsim::RunStatusName(r.status)).c_str(), Quote(r.message).c_str());
  std::fprintf(f, "\"css_method\": %s, \"css_reached\": %s, \"cycles_run\": %d, \"reltol\": %s,\n",
               Number(sim.GetParameter("css.method")).c_str(), r.css_reached ? "true" : "false", r.cycles_run,
               Number(o.reltol > 0.0 ? o.reltol : sim.GetParameter("settings.reltol")).c_str());
  std::fprintf(f, "\"steps\": %ld, \"error_test_failures\": %ld, \"newton_failures\": %ld, \"newton_iterations\": %ld, "
                  "\"residuals\": %ld, \"setups\": %ld, \"retries\": %ld,\n\"wall_s\": %s,\n",
               s.num_steps, s.num_err_test_fails, s.num_conv_fails, s.num_nonlin_iters, s.num_res_evals,
               s.num_lin_setups, s.recovered_steps, Number(r.wall_time_s).c_str());
  WriteKpis(f, sim.KPIs());
  if (sim.HasFinalState()) WriteState(f, sim.FinalState());
  const auto history = sim.CSSHistory();
  std::fputs("\"css_errors\": [", f);
  for (size_t i = 0; i < history.size(); ++i) std::fprintf(f, "%s%s", i ? "," : "", Number(history[i].error).c_str());
  std::fprintf(f, "],\n\"css_distance\": %s, \"css_tolerance\": %s,\n",
               history.empty() ? "null" : Number(history.back().distance).c_str(),
               history.empty() ? "null" : Number(history.back().tolerance).c_str());
  std::fputs("\"health\": [", f);
  for (size_t i = 0; i < r.health_warnings.size(); ++i)
    std::fprintf(f, "%s%s", i ? ", " : "", Quote(adsim::RunHealthCode(r.health_warnings[i].check)).c_str());
  std::fputs("]}\n", f);
  std::fclose(f);
  std::printf("%s %s: %s, %d cycles, %ld steps, %.1f s\n", deck.c_str(), o.name.c_str(),
              adsim::RunStatusName(r.status), r.cycles_run, s.num_steps, r.wall_time_s);
  return r.Ok() ? 0 : 1;
}
