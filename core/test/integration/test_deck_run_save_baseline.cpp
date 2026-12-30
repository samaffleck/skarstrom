// test_deck_run_save_baseline.cpp
//
// What a save after a run writes, pinned per example deck.
//
// Every save writes the current deck file format (SaveDeck): the deck's input
// only. A run integrates a compiled copy of the deck and keeps its results in
// its State, so a save after a run gives the same bytes as a save before it.
// (While saves wrote version 1, a save after a run wrote the run's copy: its
// endpoint summaries, resolved step times and Initialise fix-ups.) This test
// records, for every deck in examples/decks/, the bytes that a load, a short
// run and a save give, so that a change to the engine that is meant to leave
// saved decks alone must give the same bytes.
//
// For each deck:
//   1. the version 1 reader -> version 1 archive (without the fix-ups that
//      LoadDeck then makes) gives the bytes of the file, for every deck
//      whose baseline says "load_save_is_file": true. (A file of the current format: a
//      load and a save give its bytes.) Most example decks are version 1
//      files, written by the test suite's version 1 writer
//      (fixtures/atomic_write.h). A deck written by no test can be in an older
//      schema, which a load migrates; its baseline says false, and the test
//      checks that it still differs (so a re-save of the deck must update the
//      baseline too).
//   2. load -> shorten -> run -> save is compared with the baseline file
//      test/fixtures/run_save_baseline/<deck>.json:
//        - "run_writes": the JSON paths (array indices as "*") at which the
//          save after the run differs from load -> shorten -> save in its
//          structure (keys, array lengths, types, strings, booleans): what
//          the run writes into the deck apart from numbers. Empty for every
//          deck since saves write version 2 and later. Checked on every platform.
//        - "run_writes_numbers": the paths at which only a number differs.
//          Empty too; checked with the hash.
//        - "fnv1a64" and "bytes": the hash and length of the save after the
//          run. Checked on Linux x86-64 only (the same rule as the CI check
//          that the tests leave examples/ unchanged).
//      The save after the run also reads back (LoadDeck) to the registry
//      values of the deck that was saved, and a second load and save gives
//      the same bytes.
//      "shorten" keeps the test in the fast tier: one cycle (RunOptions), and
//      every layer on at most kMaxCells cells. Both saves have it, so the
//      difference is the run's alone. Every deck then runs in under 0.3 s,
//      except Dolat 2025 (about 20 s: its reaction steps), which is in the
//      slow tier (ADSIM_SLOW_TESTS).
//
// After an intended change of what a run writes, regenerate the baseline
// (from core/, the ctest working directory) and commit it with the change:
//   ADSIM_WRITE_RUN_SAVE_BASELINE=1 ./build/<preset>/core/test/AdsorptionSimulatorTests
//       --gtest_filter='ExampleDecks/RunSaveBaseline.*'
// On a platform other than Linux x86-64 the hash and "run_writes_numbers" are
// left as they are.

#include <algorithm>
#include <cctype>
#include <iterator>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include <cereal/archives/json.hpp>
#include <cereal/external/rapidjson/document.h>
#include <cereal/external/rapidjson/prettywriter.h>
#include <cereal/external/rapidjson/stringbuffer.h>
#include <gtest/gtest.h>

#include "adsim/objects/deck_io.h"
#include "adsim/objects/user_data.h"
#include "adsim/simulation.h"

namespace adsim {
namespace {

#if defined(__linux__) && defined(__x86_64__)
constexpr bool kExactBytes = true;
#else
constexpr bool kExactBytes = false;
#endif

constexpr int kMaxCells = 10;

const std::filesystem::path kDecks = std::filesystem::path("..") / "examples" / "decks";
const std::filesystem::path kBaseline = std::filesystem::path("test") / "fixtures" / "run_save_baseline";

std::string ReadFile(const std::filesystem::path& p) {
  std::ifstream ifs(p, std::ios::binary);
  std::stringstream ss;
  ss << ifs.rdbuf();
  return ss.str();
}

// The version 1 archive (cereal's JSON with the root "value0"): the bytes of
// a committed example deck.
std::string Snapshot(UserData& data) {
  std::ostringstream oss;
  {
    cereal::JSONOutputArchive ar(oss);
    ar(data);
  }
  return oss.str();
}

// Reads a version 1 archive (root "value0") as it is, without the fix-ups
// LoadDeck then makes.
void ReadArchive(UserData& data, const std::string& text) {
  LoadUserDataTransactional(data, [&](UserData& fresh) {
    std::istringstream in(text);
    cereal::JSONInputArchive ar(in);
    ar(fresh);
  });
}

std::uint64_t Fnv1a64(const std::string& s) {
  std::uint64_t h = 1469598103934665603ull;
  for (unsigned char c : s) {
    h ^= c;
    h *= 1099511628211ull;
  }
  return h;
}

std::string Hex(std::uint64_t v) {
  char buf[17];
  std::snprintf(buf, sizeof buf, "%016llx", static_cast<unsigned long long>(v));
  return buf;
}

// The first byte at which a and b differ, with some context; empty if equal.
std::string FirstDifference(const std::string& a, const std::string& b) {
  if (a == b) return "";
  size_t i = 0;
  while (i < a.size() && i < b.size() && a[i] == b[i]) ++i;
  const size_t from = i < 80 ? 0 : i - 80;
  return "byte " + std::to_string(i) + ":\n  " + a.substr(from, 160) + "\nvs\n  " + b.substr(from, 160);
}

struct Writes {
  std::set<std::string> structure;  // keys, lengths, types, strings, booleans
  std::set<std::string> numbers;    // a number differs
};

// Collects the paths at which two JSON values differ, array indices as "*".
void Diff(const rapidjson::Value& a, const rapidjson::Value& b, const std::string& path, Writes& w) {
  std::set<std::string>& out = w.structure;
  if (a.IsNumber() && b.IsNumber()) {
    if (a != b) w.numbers.insert(path);
    return;
  }
  if (a.GetType() != b.GetType()) {
    out.insert(path);
    return;
  }
  if (a.IsObject()) {
    for (auto m = a.MemberBegin(); m != a.MemberEnd(); ++m) {
      const std::string p = path + "/" + m->name.GetString();
      auto n = b.FindMember(m->name);
      if (n == b.MemberEnd()) out.insert(p);
      else Diff(m->value, n->value, p, w);
    }
    for (auto n = b.MemberBegin(); n != b.MemberEnd(); ++n)
      if (!a.HasMember(n->name)) out.insert(path + "/" + n->name.GetString());
    return;
  }
  if (a.IsArray()) {
    if (a.Size() != b.Size()) {
      out.insert(path + "/#");  // the length
    }
    const rapidjson::SizeType n = std::min(a.Size(), b.Size());
    for (rapidjson::SizeType i = 0; i < n; ++i) Diff(a[i], b[i], path + "/*", w);
    return;
  }
  if (a != b) out.insert(path);
}

Writes RunWrites(const std::string& before, const std::string& after) {
  rapidjson::Document a, b;
  a.Parse<rapidjson::kParseFullPrecisionFlag | rapidjson::kParseNanAndInfFlag>(before.c_str());
  b.Parse<rapidjson::kParseFullPrecisionFlag | rapidjson::kParseNanAndInfFlag>(after.c_str());
  EXPECT_FALSE(a.HasParseError());
  EXPECT_FALSE(b.HasParseError());
  Writes out;
  if (!a.HasParseError() && !b.HasParseError()) Diff(a, b, "", out);
  return out;
}

// Fewer cells, so a cycle of every deck is quick. The run's cycle count comes
// from RunOptions (which also writes it into the deck).
void Shorten(UserData& data) {
  for (auto& layer : data.bed.layers_.layers_) layer.domain_.n_cells = std::min(layer.domain_.n_cells, kMaxCells);
  data.cycle.number_of_cycles_ = 1;
}

std::vector<std::string> DeckNames() {
  std::vector<std::string> names;
  std::error_code ec;
  for (const auto& e : std::filesystem::directory_iterator(kDecks, ec))
    if (e.path().extension() == ".json") names.push_back(e.path().stem().string());
  std::sort(names.begin(), names.end());
  return names;
}

struct Baseline {
  bool found = false;
  bool load_save_is_file = true;
  std::string hash;
  std::uint64_t bytes = 0;
  Writes run_writes;
};

Baseline ReadBaseline(const std::string& deck) {
  Baseline b;
  const std::filesystem::path path = kBaseline / (deck + ".json");
  if (!std::filesystem::exists(path)) return b;
  rapidjson::Document doc;
  const std::string text = ReadFile(path);
  doc.Parse(text.c_str());
  if (doc.HasParseError() || !doc.IsObject()) return b;
  b.found = true;
  if (doc.HasMember("load_save_is_file")) b.load_save_is_file = doc["load_save_is_file"].GetBool();
  if (doc.HasMember("fnv1a64")) b.hash = doc["fnv1a64"].GetString();
  if (doc.HasMember("bytes")) b.bytes = doc["bytes"].GetUint64();
  if (doc.HasMember("run_writes"))
    for (const auto& p : doc["run_writes"].GetArray()) b.run_writes.structure.insert(p.GetString());
  if (doc.HasMember("run_writes_numbers"))
    for (const auto& p : doc["run_writes_numbers"].GetArray()) b.run_writes.numbers.insert(p.GetString());
  return b;
}

void WriteBaseline(const std::string& deck, const Baseline& b) {
  rapidjson::StringBuffer buf;
  rapidjson::PrettyWriter<rapidjson::StringBuffer> w(buf);
  w.SetIndent(' ', 2);
  w.StartObject();
  w.Key("deck");
  w.String((deck + ".json").c_str());
  w.Key("load_save_is_file");
  w.Bool(b.load_save_is_file);
  w.Key("fnv1a64");
  w.String(b.hash.c_str());
  w.Key("bytes");
  w.Uint64(b.bytes);
  w.Key("run_writes");
  w.StartArray();
  for (const auto& p : b.run_writes.structure) w.String(p.c_str());
  w.EndArray();
  w.Key("run_writes_numbers");
  w.StartArray();
  for (const auto& p : b.run_writes.numbers) w.String(p.c_str());
  w.EndArray();
  w.EndObject();
  std::filesystem::create_directories(kBaseline);
  std::ofstream out(kBaseline / (deck + ".json"), std::ios::binary);
  out << buf.GetString() << "\n";
}

class RunSaveBaseline : public ::testing::TestWithParam<std::string> {};

TEST_P(RunSaveBaseline, RunThenSaveGivesTheBaselineBytes) {
  const std::string deck = GetParam();
  const std::filesystem::path path = kDecks / (deck + ".json");
  // A Windows checkout can have CRLF line ends (core.autocrlf); the engine
  // writes LF.
  std::string file_text = ReadFile(path);
  file_text.erase(std::remove(file_text.begin(), file_text.end(), '\r'), file_text.end());

  const bool write = std::getenv("ADSIM_WRITE_RUN_SAVE_BASELINE") != nullptr;
  const Baseline stored = ReadBaseline(deck);
  ASSERT_TRUE(write || stored.found) << "no baseline " << (kBaseline / (deck + ".json")).string()
                                     << " (set ADSIM_WRITE_RUN_SAVE_BASELINE=1 to write it)";

  // 1. load -> save gives the file (or, for a deck in an older schema, not).
  bool load_save_is_file = false;
  {
    std::string saved;
    if (file_text.find("\"format_version\"") != std::string::npos) {  // a version 2 file: the normal load and save
      Simulation v2;
      ASSERT_NO_THROW(v2.Load(path.string()));
      saved = v2.SaveText();
    } else {
      UserData archive;
      ASSERT_NO_THROW(ReadArchive(archive, file_text));
      archive.EvaluateAllExpressions();
      saved = Snapshot(archive);
    }
    load_save_is_file = saved == file_text;
    if (!write) {
      if (stored.load_save_is_file)
        EXPECT_EQ(FirstDifference(saved, file_text), "") << "load -> save does not give the file"
            << " (a last-digit difference on one platform only usually means fused multiply-add:"
            << " see ADSIM_NO_FP_CONTRACT in the root CMakeLists.txt)";
      else
        EXPECT_FALSE(load_save_is_file) << "load -> save now gives the file: set load_save_is_file in the baseline";
    }
  }

  // 2. load -> shorten -> save, and the same with a run before the save.
  std::string before;
  {
    Simulation sim;
    sim.Load(path.string());
    Shorten(sim.Data());
    before = sim.SaveText();
  }
  Simulation sim;
  sim.Load(path.string());
  Shorten(sim.Data());
  RunOptions options;
  options.cycles = 1;
  options.on_message = [](LogLevel, const std::string&) {};
  const RunResult result = sim.Run(options);
  const std::string after = sim.SaveText();
  EXPECT_EQ(FirstDifference(after, before), "") << "a run changes what a save writes";
  {
    // The save reads back to the deck that was saved: the version 1 file,
    // loaded and shortened. Equal version 2 texts mean equal registry values
    // and texts.
    UserData reread;
    ASSERT_NO_THROW(LoadDeck(reread, after));
    Simulation ref;
    ref.Load(path.string());
    Shorten(ref.Data());
    const std::string reread_text = SaveDeck(reread);
    EXPECT_EQ(FirstDifference(reread_text, ref.SaveText()), "") << "the save does not read back to the deck";
    // A second load and save changes nothing.
    UserData again;
    LoadDeck(again, reread_text);
    EXPECT_EQ(FirstDifference(SaveDeck(again), reread_text), "") << "a second load and save changes the bytes";
  }
  std::printf("[run-save] %-40s %-10s %6.2f s, %zu bytes\n", deck.c_str(), RunStatusName(result.status),
              result.wall_time_s, after.size());

  Baseline now;
  now.load_save_is_file = load_save_is_file;
  now.hash = Hex(Fnv1a64(after));
  now.bytes = after.size();
  now.run_writes = RunWrites(before, after);

  if (write) {
    Baseline out = now;
    if (!kExactBytes && stored.found) {  // keep what only Linux x86-64 checks
      out.hash = stored.hash;
      out.bytes = stored.bytes;
      out.run_writes.numbers = stored.run_writes.numbers;
    }
    WriteBaseline(deck, out);
    return;
  }
  // What differs between two path lists, for the failure message.
  auto compare = [](const std::set<std::string>& now_paths, const std::set<std::string>& stored_paths) {
    std::vector<std::string> added, removed;
    std::set_difference(now_paths.begin(), now_paths.end(), stored_paths.begin(), stored_paths.end(),
                        std::back_inserter(added));
    std::set_difference(stored_paths.begin(), stored_paths.end(), now_paths.begin(), now_paths.end(),
                        std::back_inserter(removed));
    std::string what;
    for (const auto& p : added) what += "\n  now also written: " + p;
    for (const auto& p : removed) what += "\n  no longer written: " + p;
    return what;
  };
  EXPECT_EQ(compare(now.run_writes.structure, stored.run_writes.structure), "")
    << "the run writes other parts of the deck";
  if (kExactBytes) {
    EXPECT_EQ(compare(now.run_writes.numbers, stored.run_writes.numbers), "")
      << "the run writes other numbers of the deck";
    EXPECT_EQ(now.hash, stored.hash) << "load -> run -> save gives other bytes (" << now.bytes << " bytes, baseline "
                                     << stored.bytes << ")";
    EXPECT_EQ(now.bytes, stored.bytes);
  }
}

INSTANTIATE_TEST_SUITE_P(ExampleDecks, RunSaveBaseline, ::testing::ValuesIn(DeckNames()),
                         [](const ::testing::TestParamInfo<std::string>& info) {
                           std::string name = info.param;
                           for (char& c : name)
                             if (!std::isalnum(static_cast<unsigned char>(c))) c = '_';
                           return name;
                         });

// The suite above is generated from the directory listing: an empty listing
// (a wrong working directory) would run nothing and pass.
TEST(RunSaveBaselineDecks, EveryExampleDeckHasABaseline) {
  const auto names = DeckNames();
  ASSERT_GE(names.size(), 60u) << "examples/decks not found from " << std::filesystem::current_path().string();
  std::set<std::string> baselines;
  for (const auto& e : std::filesystem::directory_iterator(kBaseline))
    if (e.path().extension() == ".json") baselines.insert(e.path().stem().string());
  for (const auto& n : names) EXPECT_TRUE(baselines.count(n)) << "no baseline for " << n;
  for (const auto& b : baselines)
    EXPECT_TRUE(std::binary_search(names.begin(), names.end(), b)) << "a baseline for no deck: " << b;
}

}  // namespace
}  // namespace adsim
