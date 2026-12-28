# Solver benchmark runner (see bench_solver.cpp). Not registered with CTest.
add_executable(bench_solver bench_solver.cpp)
target_link_libraries(bench_solver PRIVATE adsim)

# Step-start profiler and restart experiments (see bench_step_start.cpp).
add_executable(bench_step_start bench_step_start.cpp)
target_link_libraries(bench_step_start PRIVATE adsim)
