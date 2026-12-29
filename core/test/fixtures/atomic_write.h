#pragma once

// Atomic file replacement for files the test suite rewrites while other tests
// may be reading them (the example decks in examples/decks/, re-saved by the
// paper tests, and the adsorbent library files in data/adsorbents/). Under `ctest --parallel` a reader that opens a deck while a
// plain std::ofstream is rewriting it sees truncated JSON. Writing to a
// temporary file in the same directory and renaming it over the target means a
// reader opens either the old or the new complete file, never a partial one.

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <functional>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <thread>
#include <utility>

#include <cereal/archives/json.hpp>

#include "adsim/objects/porous_media.h"
#include "adsim/objects/user_data.h"
#include "adsim/solver/state.h"

namespace adsim::test {

  namespace detail {
    // A temporary name next to `target`: ".<name>.tmp-<16 hex digits>". It is
    // shell-safe (cmake/check_data_names.cmake) and does not end in ".json",
    // so tools that glob the decks never pick it up.
    inline std::filesystem::path AtomicTempPath(const std::filesystem::path& target) {
      static std::atomic<std::uint64_t> counter{0};
      std::random_device rd;
      std::uint64_t r = (static_cast<std::uint64_t>(rd()) << 32) ^ rd();
      r ^= std::hash<std::thread::id>{}(std::this_thread::get_id());
      r ^= static_cast<std::uint64_t>(
          std::chrono::steady_clock::now().time_since_epoch().count());
      r += counter.fetch_add(1) * 0x9E3779B97F4A7C15ull;
      std::ostringstream name;
      name << '.' << target.filename().string() << ".tmp-" << std::hex;
      name.width(16);
      name.fill('0');
      name << r;
      return target.parent_path() / name.str();
    }
  }  // namespace detail

  // Writes `target` atomically: `write` fills a temporary file in the same
  // directory, which is flushed, closed and renamed over `target`.
  //
  // Throws std::runtime_error (temporary file cannot be created or written,
  // e.g. the directory is missing or not writable), std::filesystem_error (the
  // rename keeps failing) or whatever `write` throws. On any failure the
  // temporary file is removed and `target` is left as it was.
  //
  // POSIX rename() replaces the target atomically even while readers hold it
  // open. On Windows the replace (MoveFileExW) fails with a sharing violation
  // while another process has the target open without FILE_SHARE_DELETE, which
  // is how std::ifstream opens it; that window is short (a test reading a
  // deck), so the rename is retried with a back-off growing from 5 ms to
  // 50 ms (about 100 attempts) for about 5 s before giving up with the last
  // error.
  inline void WriteFileAtomically(const std::filesystem::path& target,
                                  const std::function<void(std::ostream&)>& write) {
    namespace fs = std::filesystem;
    const fs::path tmp = detail::AtomicTempPath(target);
    auto remove_tmp = [&tmp] {
      std::error_code ignored;
      fs::remove(tmp, ignored);
    };

    try {
      {
        // Text mode, like SaveToJson, so the bytes match it on every platform.
        std::ofstream out(tmp, std::ios::out | std::ios::trunc);
        if (!out.is_open())
          throw std::runtime_error("cannot create temporary file '" + tmp.string() +
                                   "' to write '" + target.string() + "'");
        write(out);
        out.flush();
        if (!out)
          throw std::runtime_error("failed writing temporary file '" + tmp.string() + "'");
        out.close();
        if (out.fail())
          throw std::runtime_error("failed closing temporary file '" + tmp.string() + "'");
      }

      std::error_code ec;
      auto delay = std::chrono::milliseconds(5);
      const auto give_up = std::chrono::steady_clock::now() + std::chrono::seconds(5);
      for (;;) {
        fs::rename(tmp, target, ec);
        if (!ec) break;
        if (std::chrono::steady_clock::now() >= give_up)
          throw fs::filesystem_error("cannot replace file (still failing after retries)",
                                     tmp, target, ec);
        std::this_thread::sleep_for(delay);
        delay = std::min(delay * 2, std::chrono::milliseconds(50));
      }
    } catch (...) {
      remove_tmp();
      throw;
    }
  }

  // ---- the version 1 deck writer of the test suite ---------------------------
  //
  // The engine saves deck file format version 2 only (SaveDeck, deck_io.h).
  // The bundled example decks (examples/decks/*.json) are version 1 files
  // until they are converted, and the tests that write them write version 1:
  // cereal's archive of the deck with the root "value0", the bytes the
  // engine's SaveToJson wrote before every save wrote version 2. The save
  // counter (System_Information.Version) is the constant 3 that
  // SimulationInfo writes.

  // The deck as a version 1 archive: root "value0" (the file form) or
  // "simulation" (the string form earlier engines' SaveToString wrote).
  inline std::string V1DeckText(const UserData& data, const char* root = nullptr) {
    std::ostringstream text;
    {
      cereal::JSONOutputArchive archive(text);  // flushes the closing braces on destruction
      if (root) archive(cereal::make_nvp(root, data));
      else archive(data);
    }
    return text.str();
  }

  // A version 1 archive of `data`, written atomically: a concurrent reader
  // never sees a partly written file, and failures throw.
  inline void SaveToJsonAtomically(const UserData& data, const std::filesystem::path& file_name) {
    WriteFileAtomically(file_name, [&data](std::ostream& out) {
      cereal::JSONOutputArchive archive(out);  // flushes the closing braces on destruction
      archive(data);
    });
  }

  // Saves a deck in the form every load gives it, atomically, as a version 1
  // archive. A deck that a test builds in code lacks what a load adds:
  // resolved KPI endpoint IDs, the per-component KPI entries and the default
  // gas heat capacities. The committed example decks are in the loaded form,
  // so the tests that write them write that form too: the deck is saved to
  // text, loaded into a fresh deck (the version 1 path), evaluated as
  // Simulation::Load does, and saved. `data` is left as it was. The result is
  // the same on every run. SaveDeckTextAtomically does the same from a
  // version 1 text.
  inline void SaveDeckTextAtomically(const std::string& text, const std::filesystem::path& file_name) {
    UserData loaded;
    LoadUserDataTransactional(loaded, [&](UserData& fresh) {
      std::istringstream in(text);
      cereal::JSONInputArchive archive(in);
      archive(fresh);
    });
    loaded.EvaluateAllExpressions();
    SaveToJsonAtomically(loaded, file_name);
  }

  inline void SaveDeckAtomically(const UserData& data, const std::filesystem::path& file_name) {
    SaveDeckTextAtomically(V1DeckText(data), file_name);
  }

  // As above, for a Simulation right after its run, with the deck unchanged
  // since the run: the run's copy of the deck (its resolved step times,
  // evaluated run-time expressions and Initialise fix-ups) with the deck's
  // SimulationInfo and the endpoint summaries the run left in its State. This
  // is what a save after a run wrote while saves wrote version 1, so the
  // example decks that the paper tests write keep their bytes. Without a run
  // it is the deck. A template, so this header need not include simulation.h
  // (whose names would clash with the helpers of the tests that include it).
  template <class Sim, class = decltype(std::declval<const Sim&>().LastModel())>
  void SaveDeckAtomically(const Sim& sim, const std::filesystem::path& file_name) {
    const auto model = sim.LastModel();
    if (!model) {
      SaveDeckTextAtomically(V1DeckText(sim.Data()), file_name);
      return;
    }
    UserData& run = model->RunDeck();
    struct Restore {
      UserData& d;
      SimulationInfo info;
      std::vector<std::pair<CycleEndpointSummary*, CycleEndpointSummary>> summaries;
      ~Restore() {
        d.info = std::move(info);
        for (auto& [target, value] : summaries) *target = std::move(value);
      }
    } restore{run, run.info, {}};
    run.info = sim.Data().info;
    if (const auto* state = sim.LastRunState()) restore.summaries = WriteRunSummaries(*state, run.cycle);
    SaveDeckTextAtomically(V1DeckText(run), file_name);
  }

  // SaveAdsorbentToJSON (adsim/objects/porous_media.h) through
  // WriteFileAtomically: the same bytes, but the rename is retried while a
  // reader holds the file open (Windows) and failures throw. The engine
  // function gives up silently on either, which would let a test reload the
  // old library file without noticing.
  inline void SaveAdsorbentToJsonAtomically(const Adsorbent& adsorbent,
                                            const std::filesystem::path& file_name) {
    WriteFileAtomically(file_name, [&adsorbent](std::ostream& out) {
      cereal::JSONOutputArchive archive(out);  // flushes the closing braces on destruction
      archive(adsorbent);
    });
  }

}  // namespace adsim::test
