# CONFIGURE_DEPENDS so a newly added test file is picked up by the next build
# rather than being silently left out until someone re-runs cmake by hand.
file(GLOB_RECURSE TEST_SOURCES CONFIGURE_DEPENDS "*.cpp")

# Add the test executable
add_executable(AdsorptionSimulatorTests ${TEST_SOURCES})

# Link the adsim library (includes are inherited from the target)
target_link_libraries(AdsorptionSimulatorTests PRIVATE adsim gtest_main)

# Precompiled header: the test sources include ../src/pch.h (cereal, Eigen,
# CoolProp, SUNDIALS, the STL) and GoogleTest, which every translation unit
# otherwise parses from scratch. The PCH is the test target's own rather than
# REUSE_FROM adsim, because adsim compiles with private definitions the tests
# do not share. A PCH is included before anything in a source file, so a
# #define placed above <cmath> no longer reaches it; _USE_MATH_DEFINES (M_PI on
# MSVC) is therefore a target definition. It is defined empty, exactly as the
# test files' own `#define _USE_MATH_DEFINES` lines define it, so those lines
# are identical redefinitions and raise no warning.
target_compile_definitions(AdsorptionSimulatorTests PRIVATE _USE_MATH_DEFINES=)
target_precompile_headers(AdsorptionSimulatorTests PRIVATE
    ${ADSIM_SOURCE_DIR}/core/src/pch.h
    <gtest/gtest.h>)
# As for adsim (core/CMakeLists.txt): no timestamp in a Clang PCH, so a
# compiler cache can reuse it on a fresh checkout.
if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
  target_compile_options(AdsorptionSimulatorTests PRIVATE "SHELL:-Xclang -fno-pch-timestamp")
endif()

# Auto-register tests with CTest.
# The working directory is core/, so relative paths resolve as follows:
#   data/...                digitised experimental curves (core/data/)
#   Results/...             test output, ~4 GB on a full run (git-ignored)
#   ../examples/decks/...   the example decks
#   ../data/adsorbents/...  the curated adsorbent library
#   ../data/cycles/...      cycle templates (written by test_cycle_designs.cpp)
include(GoogleTest)
# Paper-validation tests write one metrics JSON per case into
# <build>/validation (see test/fixtures/validation_metrics.h);
# scripts/docs/gen_validation_page.py merges them into
# core/test/papers/validation_summary.json and renders docs/validation.md.
#
# Test tiers (ctest labels). The per-PR CI jobs run everything except the
# labels `paper` and `slow` (`ctest -LE "paper|slow"`); main, the nightly run
# and manual runs run everything.
#   paper  the paper replications (core/test/papers/): agreement with
#          published results. A new paper suite goes in this list.
#   slow   verification that cannot be made cheap without losing its point
#          (a convergence order on fine grids, a long approach to CSS, a
#          regression that only shows on a fine grid or after many cycles).
#          Everything else should answer "does it run / does the feature
#          work" on a small grid and a few cycles (AGENTS.md, "Keep the
#          fast tier fast").
# Entries are GoogleTest filter patterns (Suite.Name, '*' wildcards).
set(ADSIM_PAPER_TESTS
    "Arora2021Test.*" "Casas2012Test.*" "Ferre2026Test.*" "Haghpanah2013Test.*" "Nguyen2022Test.*"
    "Nguyen2023Test.*" "Perez2019Test.*" "Streb2021Test.*" "Vysyaraju2024Test.*"
    "Ward2022Test.*" "WardPini2022Test.*" "WardPini2024Test.*" "Halabi2011Test.*" "Nguyen2024Test.*"
    "Fernandez2015Test.*" "*Fernandez2015StabilityDry*" "StampiBombelli2020Test.*" "Dolat2025Test.*" "Ferru2026Test.*" "*Luberti2026Test.*" "Luberti2026Deck.*" "Luberti2026Probe.*"
    "Henrotin2024Test.*"
    "Ganesan2026Test.*"
    "*Schell2013Test*" "*Yanez2020Test*" "*Ferreira2015Test*")
set(ADSIM_SLOW_TESTS
    # One cycle of the Dolat 2025 deck takes about 20 s even on 10 cells (the
    # other decks of the run-save baseline take under 0.3 s each).
    "ExampleDecks/RunSaveBaseline.RunThenSaveGivesTheBaselineBytes/Dolat2025_DFM_Cycle"
    # Lifetime runs at the size of the design: the adaptive driver against
    # 200 one-cycle epochs, the epoch-refinement orders and four interval
    # lives against their copies (~15-20 s each; Lifetime.* has quick versions).
    "LifetimeSlow.*"
    # The cycle energy balance of every shipped deck over two cycles against
    # its regression table (~5 min).
    "CycleEnergyBalanceDecks.ShortRunMatchesTheRegressionTable"
    # Cycles to CSS with and without Aitken acceleration on a slow cycle, and
    # on the thermal four-step LPP deck (87 vs 39 cycles, ~10 s).
    "CSSAcceleration.ReducesCyclesToCSS*"
    "FourStepLPPTest.FourStepLPP_ThermalCSS_AccelerationReducesCycles"
    "CSSAcceleration.SlowGeometricModeReachesCssSooner"
    # Anderson acceleration on Perez 2019 A and E as shipped (~50 s).
    "CSSAndersonDecks.*"
    # Every acceleration method against the plain run on
    # Haghpanah2013_Fig5Benchmark as shipped: none may cost cycles (four runs
    # to CSS, ~30 s).
    "CSSAccelerationDecks.*"
    # The step durations in the CSS test on Haghpanah2013_Fig5Benchmark with
    # its evacuation ending on a pressure: one run to CSS (~9 s), and every
    # acceleration method against the plain run (four runs, ~20 s).
    "CSSStepDurations.DurationChangeIsPartOfTheStateTest"
    "CSSStepDurations.AccelerationMethodsReachTheCSS"
    # The CSS remaining-distance estimate at the plain stop of Perez 2019 E
    # (206 cycles, ~70 s).
    "CSSDistanceDecks.Perez2019EReportsTheRemainingDistance"
    # CSS stops (plain, Aitken, Anderson) and a perturbed warm start against a
    # long reference run, full state and KPIs, on eight example decks at half
    # their cells (0.5-6 min each); with NewtonKrylovCSSReference.*.
    "*CSSReference.*"
    # The same decks from a clean, a feed-saturated, a hot and a cold bed and
    # from a neighbouring deck's CSS: all must reach the same CSS (half the
    # cells; 0.2-6.5 min each).
    "*CSSStartIndependence.*"
    # Grid sequencing: coarse-to-fine warm starts against a cold fine grid on
    # six decks, three paths each (fine grid half the deck's; 0.1-3 min per deck).
    "*GridSequencing.*"
    # Core-shell pellets on Haghpanah2013_Fig5Benchmark at 15 cells: the
    # balances at CSS, and a Newton-Krylov run against the plain run (two runs
    # to CSS, ~35 s).
    "CoreShellRuns.BalancesCloseAtCssAndNewtonKrylovAgrees"
    # An inert trace in Nguyen2023_Exp_VII stays at round-off: 20 cycles of the
    # shipped deck, the growth it guards against shows from cycle ~10 (~15 s).
    "LppTrace.*"
    # The per-component balance with an absent component under IAST: two runs
    # of Nguyen2023_Exp_VII to CSS at the shipped grid, side by side (275
    # cycles each, ~10 min on two cores; a coarser grid hides the defect).
    "CSSAbsentComponent.*"
    # A humid CALF-20 VSA cycle to CSS on the per-component balance: the water
    # profile settles over 161 cycles (~11 s).
    "HumidCalf20.SmallHumidCycleReachesCss"
    # The humid DAC TVSA deck with a wall film to CSS on the per-component
    # balance, checking the water balance (~15 s).
    "HumidDacTvsaWallFilm.ReachesCssWithTheWaterBalanceClosed"
    # The humid DAC TVSA deck with a liquid hold-up on the solid to CSS on the
    # per-component balance, checking the water balance; and the deck with the
    # wall film and the hold-up both on.
    "HumidDacTvsaHoldup.ReachesCssWithTheWaterBalanceClosed"
    "HumidDacTvsaHoldup.FilmAndHoldupTogetherCloseTheWaterBalance"
    # The two decks with condensed water to CSS with weno_scaled (issue #576;
    # ~8 s each). CSSCondensedWater.* has the quick checks of the norm.
    "CSSCondensedWaterDecks.*"
    # A lower step-growth threshold (IDASettings::step_growth_threshold_): fewer
    # steps, the same result (four runs of five cycles, a check of an opt-in).
    "StepGrowthThreshold.*"
    # CSS behaviour on a slow (rate 0.97) cycle: needs 100+ cycles.
    "CSSConvergence.SlowCycleFollowsTheGeometricModel"
    "CSSConvergence.AitkenAccelerationReachesTheSameKpis"
    # The stopping rule on Perez2019_A against its 1000-cycle KPIs (stops after
    # cycle 50; the old rule's early stop is at cycle 43).
    "CSSRobustDeck.*"
    # Four-grid KPI studies of three schemes on 10-80 cells (the upwind study,
    # CycleKpiGridConvergence.UpwindConvergesMonotonicallyAtFirstOrder, stays
    # in the fast tier; WENO's order is also ManufacturedSolutions.WenoOrder).
    "CycleKpiGridConvergence.HigherOrderSchemesConvergeFasterToTheSameKpis"
    # Regressions that only show on a fine grid or after many cycles: the
    # 320-cell stall, the stall at cycle 112, CSS without a max-step cap (83
    # cycles), a pressurisation pulse stepped over at cycle 47.
    "FineGridBreakthrough.Ward2022Q50ccmConvergesTo320Cells"
    "FourStepLPPTest.FourStepLPP_LongRunDoesNotStall"
    "FourStepLPPTest.FourStepLPP_NoMaxStepReachesCSS"
    "StepBoundaryRestart.VysyarajuPressurisationApproachesCSSSmoothly"
    # Cross-code regressions: frozen outlet curves of two other simulators,
    # replayed at the reference's grid with bounds set from the measured
    # difference (like the paper suites, an agreement check, not a smoke test).
    "CrossCodePeese.*"
    "CrossCodeToPSAil.*"
    # Cost and accuracy of the cycle-map Jacobian by forward sensitivities
    # (the measurement docs/cyclic-steady-state.md reports): 1-16 directions,
    # both correctors, finite differences at reltol 1e-10 (~1-2 min; one
    # timing run per case, ADSIM_SENSITIVITY_TIMING_REPEATS for the documented
    # best-of timings).
    "CycleSensitivity.MeasureCostAndAccuracy"
    # Knaebel-Hill Skarstrom cycle refined to 400 cells (the gap halves per
    # level and extrapolates to the theory): ~16 s.
    "SkarstromCycleEquilibriumTheory.GapVanishesUnderRefinement"
    # The effectiveness models against the steady dusty-gas pellet reference
    # on the full grid of docs/reactions.md (6300 points, two grids each,
    # ~40 s on two cores).
    "PelletReferenceMap.*"
    # The illustrative DAC TVSA degradation deck: two lifetime runs of 2.5
    # years at the cooling end temperatures 85 and 47 C (~52 s; the per-cycle
    # comparison, DacTvsaDegradation.*, stays in the fast tier).
    "DacTvsaDegradationSlow.*"
    # The cooling end temperature of the same deck that minimises the lifetime
    # cost, with and without ageing: two 1-D optimiser searches of eight
    # lifetime runs each (~95 s; the fast tier has LifetimeOptimisation.* on a
    # small deck).
    "DacTvsaLifetimeOptimisationSlow.*"
    # The ideal gas through the real-gas code path (a cubic with Omega_a =
    # Omega_b = 0) against the ideal-gas path on every example deck: two
    # runs of two cycles per deck (~minutes; RealGasEquivalence.* runs three
    # decks in the fast tier).
    "AllExampleDecks/RealGasEquivalenceDecks.*"
)
set(_adsim_test_props ENVIRONMENT "ADSIM_VALIDATION_DIR=${ADSIM_BINARY_DIR}/validation")
# NO_PRETTY_VALUES: a value-parameterized test whose suite has its own name
# generator (".../Ward2024") is listed by GoogleTest with a trailing
# "  # GetParam() = ..." comment, which CMake's pretty-value rewrite keeps in
# the ctest name. ctest cannot then store the test's duration in
# CTestCostData.txt (the names have spaces), so the slowest tests of the suite
# were scheduled last instead of first. Without the rewrite the comment is
# stripped; tests without a name generator keep their index (".../0").
if(CMAKE_VERSION VERSION_GREATER_EQUAL 3.22)  # TEST_FILTER
  list(JOIN ADSIM_PAPER_TESTS ":" _adsim_paper_filter)
  list(JOIN ADSIM_SLOW_TESTS ":" _adsim_slow_filter)
  gtest_discover_tests(AdsorptionSimulatorTests
      WORKING_DIRECTORY ${ADSIM_SOURCE_DIR}/core
      TEST_FILTER "-${_adsim_paper_filter}:${_adsim_slow_filter}"
      PROPERTIES ${_adsim_test_props}
      NO_PRETTY_VALUES
      DISCOVERY_TIMEOUT 120)
  # The Fernandez 2015 stability map runs one test per point; the aggregate
  # test reads their result files, so the points are a ctest fixture it needs.
  gtest_discover_tests(AdsorptionSimulatorTests
      WORKING_DIRECTORY ${ADSIM_SOURCE_DIR}/core
      TEST_FILTER "${_adsim_paper_filter}:-*Fernandez2015StabilityDry*"
      PROPERTIES ${_adsim_test_props} LABELS paper
      NO_PRETTY_VALUES
      DISCOVERY_TIMEOUT 120)
  gtest_discover_tests(AdsorptionSimulatorTests
      WORKING_DIRECTORY ${ADSIM_SOURCE_DIR}/core
      TEST_FILTER "*Fernandez2015StabilityDryPoint*"
      PROPERTIES ${_adsim_test_props} LABELS paper FIXTURES_SETUP Fernandez2015StabilityDry
      NO_PRETTY_VALUES
      DISCOVERY_TIMEOUT 120)
  gtest_discover_tests(AdsorptionSimulatorTests
      WORKING_DIRECTORY ${ADSIM_SOURCE_DIR}/core
      TEST_FILTER "Fernandez2015StabilityDry.*"
      PROPERTIES ${_adsim_test_props} LABELS paper FIXTURES_REQUIRED Fernandez2015StabilityDry
      NO_PRETTY_VALUES
      DISCOVERY_TIMEOUT 120)
  gtest_discover_tests(AdsorptionSimulatorTests
      WORKING_DIRECTORY ${ADSIM_SOURCE_DIR}/core
      TEST_FILTER "${_adsim_slow_filter}"
      PROPERTIES ${_adsim_test_props} LABELS slow
      NO_PRETTY_VALUES
      DISCOVERY_TIMEOUT 120)
else()  # no labels: every test in one tier
  gtest_discover_tests(AdsorptionSimulatorTests
      WORKING_DIRECTORY ${ADSIM_SOURCE_DIR}/core
      PROPERTIES ${_adsim_test_props}
      DISCOVERY_TIMEOUT 120)
endif()

# Data file names (examples/decks, data/adsorbents, data/cycles) must be shell-safe (letters, digits and . _ - , = + @):
# downstream front ends copy the decks and adsorbent files as build assets with
# unquoted shell commands, and the Python wheel ships them as package data.
add_test(NAME DataFileNamesAreShellSafe
    COMMAND ${CMAKE_COMMAND}
            "-DASSET_DIRS=${ADSIM_SOURCE_DIR}/examples/decks;${ADSIM_SOURCE_DIR}/data/adsorbents;${ADSIM_SOURCE_DIR}/data/cycles"
            -P ${ADSIM_SOURCE_DIR}/cmake/check_data_names.cmake)
