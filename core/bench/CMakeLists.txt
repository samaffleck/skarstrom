# Solver benchmark runner (see bench_solver.cpp). Not registered with CTest.
add_executable(bench_solver bench_solver.cpp)
target_link_libraries(bench_solver PRIVATE adsim)

# Step-start profiler and restart experiments (see bench_step_start.cpp).
add_executable(bench_step_start bench_step_start.cpp)
target_link_libraries(bench_step_start PRIVATE adsim)

# Full runs to CSS of one deck and one solver variant (see bench_css_sweep.cpp);
# css_sweep_report.py compares its files.
add_executable(bench_css_sweep bench_css_sweep.cpp)
target_link_libraries(bench_css_sweep PRIVATE adsim)
