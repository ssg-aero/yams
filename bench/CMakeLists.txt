# Benchmarks of the solver (-DBUILD_BENCH=ON): run by hand, not by ctest.
# yams::api only (no VTK), as an application of the solver is built, plus the
# cases of the tests.
add_executable(bench_solver bench_solver.cpp)
target_link_libraries(bench_solver PRIVATE yams::api TBB::tbb)
if(MSVC)
    target_compile_options(bench_solver PRIVATE /bigobj)
endif()
# (a multi-configuration generator has no CMAKE_BUILD_TYPE: build it --config Release)
if(NOT CMAKE_CONFIGURATION_TYPES AND NOT CMAKE_BUILD_TYPE STREQUAL "Release")
    message(WARNING "bench_solver: CMAKE_BUILD_TYPE is '${CMAKE_BUILD_TYPE}', not Release: its times will not be the solver's")
endif()
