# Input grids of the C++ tests

Meridional grids read by `tests_curvaturesolver`. They are outputs of the tbs
tests (`tbs/tests/tests_merid_mesh.cpp`, cases `for_test005` to `for_test007`,
inputs in `tbs/tests/in`), generated with tbs f7d1953:

| File | tbs test |
|---|---|
| test_005.vts | merid_mesh.for_test005 |
| test_006.vts | merid_mesh.for_test006 |
| test_007.vts | merid_mesh.for_test007 |

They are versioned (13.3 KB in all; `.gitignore` excludes the other `*.vts`).
`tests_curvature_solver.vtk_non_otrtho_channel_*_dir` check on them that the run
converges, keeps the total temperature along each stream line and the mass flow
along the channel. Only `test_007` converges. `test_005` keeps its mass flow
(3e-5) without converging; `test_006` neither converges nor keeps it, some of its
stations carrying up to ten times the inlet's mass flow. Those known faults are
warnings, not failures (see the test file). A warning prints only the day its
fault is gone, and ctest does not show it: run
`tests_curvaturesolver -tc="*non_otrtho*"` itself to see it.

The other grids the tests refer to (`test_001*`, `test_002` to `test_004`,
`test_008`, `test_009`, `alpx001`, `turbine_grid`) came from the former tbslib
and cannot be regenerated: their inputs are private data that could not be found.
The test cases that need them are skipped (`yams_tests::data_missing`).
