# Solver benchmark runner (see bench_solver.cpp). Not registered with CTest.
add_executable(bench_solver bench_solver.cpp)
target_link_libraries(bench_solver PRIVATE adsim)

# AD slice benchmark (see bench_ad_slice.cpp): accuracy and cost of a
# forward-mode AD Jacobian of one slice of the residual. Not registered with CTest.
add_executable(bench_ad_slice bench_ad_slice.cpp)
target_link_libraries(bench_ad_slice PRIVATE adsim)
