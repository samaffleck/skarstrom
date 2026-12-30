/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The CSS acceleration gives the same bits wherever its fields are allocated
// (issue #584). Its loading scale adds the loadings of every component; added
// in the order of their addresses, three or more loadings gave a sum whose
// last bit depended on the memory layout, so two runs of one binary differed.
//
// The test builds the same state many times on a heap whose free blocks are
// shuffled, so that the loading fields lie in different address orders, and
// makes the same jumps from the same end-of-cycle states each time.

#include <algorithm>
#include <functional>
#include <memory>
#include <numeric>
#include <random>
#include <set>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/objects/user_data.h"
#include "adsim/parameters/parameter_registry.h"
#include "adsim/solver/cyclic_steady_state.h"

namespace adsim {

  namespace {
    constexpr int kLayouts = 40;
    constexpr int kJumps = 25;  // per layout: a single jump can round the difference away

    // Frees blocks of the size of a component field in a random order: the
    // allocator hands them out again in an order unrelated to the addresses.
    void ShuffleFreeBlocks(std::mt19937& rng) {
      std::vector<std::unique_ptr<ComponentEquation>> blocks;
      for (int i = 0; i < 64; ++i) {
        blocks.push_back(std::make_unique<ComponentEquation>());
        blocks.back()->try_emplace("block", "block", CellType::CellCentre, EquationType::Differential, update_fun{});
      }
      std::shuffle(blocks.begin(), blocks.end(), rng);
      for (auto& b : blocks) b.reset();
    }

    // The loading fields' positions in GetEquations(), by ascending address.
    std::vector<size_t> AddressOrder(const Equations& state) {
      std::vector<size_t> order;
      const auto& equations = state.GetEquations();
      for (size_t k = 0; k < equations.size(); ++k)
        for (const auto& [ads, fields] : state.ads_concentration)
          for (const auto& [component, eq] : fields)
            if (equations[k] == &eq) order.push_back(k);
      std::sort(order.begin(), order.end(),
                [&](size_t a, size_t b) { return std::less<const Equation*>{}(equations[a], equations[b]); });
      return order;
    }

    // The state after one jump from three end-of-cycle states that approach
    // their limit with the ratio 0.6, with irregular values in every cell.
    std::vector<double> Jump(Equations& state, AccelerationMethod method, unsigned seed, bool& jumped) {
      CSSAccelerator acc;
      acc.method_ = method;
      jumped = false;
      double error = 1.0;
      for (int cycle = 2; cycle < 5; ++cycle, error *= 0.6) {
        std::mt19937 values(seed);
        for (Equation* eq : state.GetEquations())
          for (double& v : eq->var) {
            const double base = 0.1 + static_cast<double>(values() % 100003) / 100003.0;
            const double slope = static_cast<double>(values() % 100003) / 100003.0;
            v = base * (1.0 + 0.05 * error * slope);
          }
        jumped = acc.Accelerate(state, cycle);
        if (jumped) break;
      }
      std::vector<double> out;
      for (const Equation* eq : state.GetEquations()) out.insert(out.end(), eq->var.begin(), eq->var.end());
      return out;
    }

    class CSSAccelerationOrder : public ::testing::TestWithParam<AccelerationMethod> {};
  }

  TEST_P(CSSAccelerationOrder, TheJumpDoesNotDependOnTheAddressesOfTheFields) {
    UserData data;
    LoadFromJson(data, "../examples/decks/Ferreira2015_O2_VPSA_run31.json");
    std::string error;
    ASSERT_TRUE(data.PerformChecks(error)) << error;

    std::mt19937 rng(1);
    std::set<std::vector<size_t>> orders;
    std::vector<std::unique_ptr<Equations>> states;  // kept, so that no layout repeats
    std::vector<double> reference;
    for (int i = 0; i < kLayouts; ++i) {
      ShuffleFreeBlocks(rng);
      states.push_back(std::make_unique<Equations>());
      data.Initialise(*states.back());
      const std::vector<size_t> order = AddressOrder(*states.back());
      ASSERT_GE(order.size(), 3u);  // GUARD: two terms commute
      orders.insert(order);

      std::vector<double> x;
      for (unsigned seed = 0; seed < kJumps; ++seed) {
        bool jumped = false;
        const std::vector<double> after = Jump(*states.back(), GetParam(), seed, jumped);
        ASSERT_TRUE(jumped) << "seed " << seed;
        x.insert(x.end(), after.begin(), after.end());
      }
      if (i == 0) reference = x;
      ASSERT_EQ(x.size(), reference.size());
      EXPECT_TRUE(x == reference) << "layout " << i << " gives a different jump";  // bit for bit
    }
#ifdef __GLIBC__
    // GUARD: the layouts did differ (other allocators may not reorder).
    EXPECT_GE(orders.size(), 3u);
#endif
  }

  INSTANTIATE_TEST_SUITE_P(Methods, CSSAccelerationOrder,
                           ::testing::Values(AccelerationMethod::AITKEN, AccelerationMethod::ANDERSON),
                           [](const auto& info) {
                             return info.param == AccelerationMethod::AITKEN ? "Aitken" : "Anderson";
                           });

} // end adsim namespace
