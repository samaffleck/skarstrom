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

#include "adsim/objects/deck_edit.h"
#include "adsim/objects/deck_io.h"
#include "adsim/objects/porous_media.h"
#include "adsim/objects/user_data.h"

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
  // The engine saves the current deck file format only (SaveDeck, deck_io.h).
  // The tests of the version 1 reader need version 1 texts: cereal's archive of
  // the deck with the root "value0", the bytes the engine's SaveToJson wrote
  // before every save wrote version 2. The save counter
  // (System_Information.Version) is the constant 3 that SimulationInfo writes.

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

  // ---- the example decks -----------------------------------------------------

  // Removes the named sources and sinks of a deck: each endpoint keeps the
  // values that its line gave it. For the tests of an endpoint's own values.
  inline void RemoveAllLines(UserData& deck) {
    std::string err;
    while (!deck.cycle.lines_.empty())
      if (!RemoveLine(deck, deck.cycle.lines_.back().id_, err)) throw std::runtime_error(err);
  }

  // Gives `deck` the named sources and sinks (lines) of the deck file `file`.
  // The tests build a deck without them: the names of an example deck are in
  // its file only. Nothing happens if the deck has lines or the file has none.
  //
  // A line must hold the values that its endpoints have in `deck`, so that the
  // file is the deck that the test runs. If they differ (the test has changed a
  // feed, say), this throws: change the line in the file too.
  inline void KeepLinesOfFile(UserData& deck, const std::filesystem::path& file) {
    if (!deck.cycle.lines_.empty() || !std::filesystem::exists(file)) return;
    UserData old;
    LoadFromJson(old, file.string());
    if (old.cycle.lines_.empty()) return;
    const std::string before = SaveDeck(deck);
    deck.cycle.lines_ = old.cycle.lines_;
    deck.cycle.EnsureIds();
    std::string err;
    for (const auto& h : old.cycle.Endpoints())
      if (h.LineId() != 0 && !SetEndpointLine(deck, h.id, h.LineId(), err))
        throw std::runtime_error(file.filename().string() + ": " + err);
    // Without the lines again, the endpoints have the values of the lines.
    UserData check;
    LoadDeck(check, SaveDeck(deck), nullptr);
    RemoveAllLines(check);
    const std::string after = SaveDeck(check);
    if (after == before) return;
    size_t at = 0;
    while (at < after.size() && at < before.size() && after[at] == before[at]) ++at;
    at = at < 60 ? 0 : at - 60;
    throw std::runtime_error("the sources and sinks (cycle.lines) of " + file.string() +
                             " do not have the values of the deck that the test writes; change them there too.\nfile: " +
                             after.substr(at, 160) + "\ntest: " + before.substr(at, 160));
  }

  // Gives `deck` the title of the deck file `file`. The title that users see (the
  // example menus, skarstrom.examples) is in the file only, so a test that saves
  // an example deck does not change it. Nothing happens if there is no file.
  inline void KeepTitleOfFile(UserData& deck, const std::filesystem::path& file) {
    if (!std::filesystem::exists(file)) return;
    UserData old;
    LoadFromJson(old, file.string());
    if (!old.info.title.empty()) deck.info.title = old.info.title;
  }

  // Saves an example deck (examples/decks/) atomically: a concurrent reader
  // never sees a partly written file, and failures throw. The deck is saved in
  // the form that a load gives (a deck built in code lacks what a load adds,
  // such as the per-component KPI entries and the mode of each heat of
  // adsorption) and with the title and the named sources and sinks of the file. The result is
  // the same on every run.
  inline void SaveDeckAtomically(const UserData& data, const std::filesystem::path& file_name) {
    UserData deck;
    LoadDeck(deck, SaveDeck(const_cast<UserData&>(data)), nullptr);  // at most gives missing ids
    for (auto& [id, ads] : deck.adsorbent_directory.GetAll()) {
      auto& source = deck.adsorbent_directory.Get(id).adsorption_source_;
      for (const auto& [c, heat] : source.heat_of_adsorption_)
        source.heat_of_adsorption_mode_.try_emplace(c, HeatOfAdsorptionMode::Constant);
    }
    KeepLinesOfFile(deck, file_name);
    KeepTitleOfFile(deck, file_name);
    const std::string text = SaveDeck(deck);
    WriteFileAtomically(file_name, [&text](std::ostream& out) { out << text; });
  }

  // As above, for a Simulation: the file holds the input of the deck, the same
  // before and after a run. A template, so this header need not include
  // simulation.h (whose names would clash with the helpers of the tests that
  // include it).
  template <class Sim, class = decltype(std::declval<const Sim&>().LastModel())>
  void SaveDeckAtomically(const Sim& sim, const std::filesystem::path& file_name) {
    SaveDeckAtomically(sim.Data(), file_name);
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
