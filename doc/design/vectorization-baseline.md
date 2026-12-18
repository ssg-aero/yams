# Vectorizing the meridional solver: the baseline

Where the solver spends its time before any change, measured with
`bench/bench_solver` (`-DBUILD_BENCH=ON`). It is the reference a vectorized
variant will be measured against, and it says which loops are worth one.

## 1. How it was measured

- Machine: AMD EPYC 7702 (AVX2, no AVX-512), shared, load average about 40 of
  64 cores during the runs. Release build, GCC 15.3, no `-march=native`.
- One thread (`--threads=1`), at most 100 iterations, best of 5 runs:
  `YAMS_BLADE_MODELS= bench_solver --csv=times.csv`.
- Cases: NASA Rotor 37, the centrifugal impeller with its vaneless diffuser,
  the propeller (metal angles in yams' sign); the headers of `tests/`. No
  blade models plugin (`YAMS_BLADE_MODELS=`): no loss or slip model runs.
  The fan with its OGV is not measured: its grid is a data file of the tests.
- Phases: three iterations of each run are played again by the bench from a
  copy of the case, each phase timed. The replay ends on the run's grid
  exactly (no value differs on any case: every value of the points, the
  metrics, the stations' parameters, the losses held), and its phases sum to 95 to 101 % of the measured iteration: the
  rest is what the loop does between them (the copy of the positions, the
  residuals, the check of the stations' crossing) and the solver's set-up.
- Profile: callgrind on Rotor 37, 61 x 21, 40 iterations. It counts
  instructions, not time, and those of the whole bench (the making of the
  case, 8 %, the copies and the replays with the solver's runs): its shares
  say where to look, the times of section 2 say how much. `perf` is not
  available to users on this machine.

## 2. Time of an iteration

Per case and grid (stations x stream lines): the time of one iteration, the
same per grid point, and the phases' shares.

| Case | Grid | Iteration | Per point | Stations | Relocation | Metrics | Gradients | Gas properties |
|---|---|---|---|---|---|---|---|---|
| Rotor 37 | 31 x 11 | 0.50 ms | 1.5 us | 61 % | 31 % | 8 % | - | 28 % |
| Rotor 37 | 61 x 21 | 2.15 ms | 1.7 us | 66 % | 25 % | 7 % | - | 31 % |
| Rotor 37 | 121 x 41 | 8.56 ms | 1.7 us | 63 % | 28 % | 7 % | - | 30 % |
| Rotor 37 | 241 x 81 | 32.6 ms | 1.7 us | 57 % | 33 % | 7 % | - | 27 % |
| Centrifugal | 30 x 11 | 0.52 ms | 1.6 us | 51 % | 29 % | 7 % | 7 % | 23 % |
| Centrifugal | 62 x 21 | 2.00 ms | 1.5 us | 55 % | 28 % | 7 % | 7 % | 25 % |
| Centrifugal | 121 x 41 | 8.63 ms | 1.7 us | 57 % | 27 % | 6 % | 6 % | 26 % |
| Centrifugal | 241 x 81 | 36.3 ms | 1.9 us | 55 % | 30 % | 6 % | 6 % | 26 % |
| Propeller | 31 x 11 | 0.55 ms | 1.6 us | 64 % | 30 % | 7 % | - | 31 % |
| Propeller | 61 x 21 | 2.03 ms | 1.6 us | 61 % | 31 % | 7 % | - | 30 % |
| Propeller | 121 x 41 | 7.92 ms | 1.6 us | 57 % | 33 % | 7 % | - | 28 % |
| Propeller | 241 x 81 | 31.2 ms | 1.6 us | 56 % | 38 % | 7 % | - | 28 % |

- The cost is linear in the number of points: 1.5 to 1.9 us per point and
  iteration, about 5 000 cycles. The cases differ little.
- Stations: the march of `compute_vm_distribution`. Each station evaluates
  its mass flow (`eq_massflow`) about 2.6 to 3.9 times per iteration, the
  secant being already near its solution.
- Gas properties: `compute_gas_properties`, inside the stations' share. An
  evaluation of the mass flow computes them twice, before the integration
  across the span ("needed for span grad") and after it: together 45 to 54 %
  of an evaluation, 23 to 31 % of the iteration. The integral of the mass
  flow is 1 to 2 % of an evaluation.
- Relocation: `balance_massflow` at every station.
- The blade info and the models' hold are under 0.5 %.

## 3. What the instructions are

Shares of the instructions of the bench on Rotor 37, 61 x 21:

- **Elementary functions of libm, about 44 %**: `pow` 13 %, `atan2` 9 %,
  `tan` 8 %, `log` 6 %, `sin` and `cos` 7 %, `hypot` 1 %. By what calls them:
  - `pow` and `log`, 18 %: `compute_gas_properties` (the isentropic
    relations and the entropy), 27 % with its own code; 1 % of `pow` is the
    curvature's.
  - In the integration across the span, from the Vm being integrated, 8 %:
    on the stations outside the blade rows the right-hand side (`eq_vu`, its
    term `K`) takes `atan2(Vu, Vm)` and its sine and cosine at each of its
    two evaluations per point. They are part of the recurrence.
  - Of angles that the integration does not change, about 16 %: `tan(beta)`
    in `eval_span_grad` (3.5 %), `atan2` for beta before the integration
    (`eq_massflow_no_blade`, 2.5 %; the blade modes, 1 %), the sines, cosines
    and tangents of beta and eps in the rows' right-hand side (`eq_bet`: `D`,
    `E`, `F`, 3 %) and of eps in `eq_vu` (1.5 %), the grid's angles
    (`compute_angles`, 3 %). eps, phi and gamma do not change during an
    iteration; `eqcurvaturesolver.h` asks in a comment whether to cache them.
- **B-splines of gbs, about 15 % in the iterations**: `balance_massflow`
  interpolates a curve through each station's points and its cumulated mass
  flow at every iteration (`gbs::interpolate`, `basis_funcs`,
  `ders_basis_funs`, `find_span`), with their allocations.
- The solver's own arithmetic is the rest: no loop of it stands out.

## 4. What it says for a vectorized variant

- The time is not in the memory layout nor in arithmetic a compiler would
  vectorize by itself: it is in elementary functions called one point at a
  time. A SIMD variant gains where it calls them four points at a time
  (AVX2), which needs the points of a station in contiguous arrays and a
  vectorized math library (xsimd).
- What qualifies, the points of a station being independent there:
  - the gas properties: 23 to 31 % of the iteration, measured;
  - the functions of the angles that the integration does not change: about
    16 % of the instructions, their share of the time not measured.
- What does not: the RK2 recurrence along the span with the functions of
  the flow angle it carries (8 % of the instructions) and the secant; the
  relocation (25 to 38 % of the iteration), whose cost is the B-spline
  interpolation, an algorithmic matter.
- Two gains are not a matter of SIMD and must be measured apart, in scalar
  code, or they would be counted as gains of the vectorization: the
  functions of eps, phi and gamma computed once per iteration, and the gas
  properties computed once per evaluation instead of twice if the first
  computation can be cut down to what the span's gradients need.
- An upper bound of the SIMD gain, by Amdahl's law on the one share that is
  timed: the gas properties, 23 to 31 % of the iteration, four wide at an
  ideal speedup of 4, make the iteration 1.2 to 1.3 times faster. The
  functions of xsimd are not four times faster than libm's, and the
  stations' points must be copied to arrays and back: 1.1 to 1.2 is the
  expectation from the gas properties, to be measured.
- The functions of the angles add to it what is left of them once those of
  eps, phi and gamma are computed once per iteration in scalar code. Their
  16 % is a share of the instructions of the whole bench, not of the time of
  an iteration: it is not in the bound above, and has to be timed first.

## 5. The scalar variant: `SolverKernels::Cached`

The scalar gains of section 4, measured apart before any SIMD. A solver
option, `GridInfo::kernels` (`Options::kernels` in the API), `Reference` by
default: the solver as it was. `Cached` computes once per evaluation of a
station's mass flow what `Reference` computes again at each use:

- the tangents, sines and cosines of beta, eps, phi and gamma of the
  station's points, which the integration across the span does not change:
  the right-hand side of the equilibrium reads them twice per point and RK2
  step, the span's gradients twice more;
- the flow angle of the stations outside the blade rows (`atan2`, sine,
  cosine, in the recurrence): only where its term is not null, that is where
  the entropy has a gradient along the stream line (`ds_dm`, computed with
  the meridional gradient's terms only);
- the total conditions, once instead of twice, when the station's swirl has
  not been set again since they were computed (outside the rows, at a
  leading edge, in a row designed by its work coefficient).

Nothing outlives an evaluation: no state can be out of date. The operations
are the same on the same values, and the results are `Reference`'s to the
last bit: the same iterations and no value of the grid that differs, on the
12 runs below and on the 9 cases of `tests/tests_kernels.cpp`, taken to
their end (seven converge, one ends with a flow reversal, one diverges): a
row in direct mode and designed by its work coefficient or its outlet angle,
a slip, a loss coefficient, the meridional gradient's terms, an
incompressible flow. Not covered: a row designed by its absolute outlet
angle, which `Cached` leaves as it is, the models of a plugin, several rows.

`bench_solver --kernels=reference,cached --reps=7`, one thread, the two
kernels run in turn at each repetition (the machine's load went from 64 to
48 during the runs: the times are higher than those of section 2, their
ratios hold from one run of the bench to another within 0.03):

| Case | Grid | Reference | Cached | Times faster |
|---|---|---|---|---|
| Rotor 37 | 31 x 11 | 0.63 ms | 0.53 ms | 1.19 |
| Rotor 37 | 61 x 21 | 2.70 ms | 2.26 ms | 1.20 |
| Rotor 37 | 121 x 41 | 11.2 ms | 9.21 ms | 1.22 |
| Rotor 37 | 241 x 81 | 40.1 ms | 34.3 ms | 1.17 |
| Centrifugal | 30 x 11 | 0.53 ms | 0.49 ms | 1.08 |
| Centrifugal | 62 x 21 | 2.05 ms | 1.92 ms | 1.07 |
| Centrifugal | 121 x 41 | 9.63 ms | 8.58 ms | 1.12 |
| Centrifugal | 241 x 81 | 38.1 ms | 34.7 ms | 1.10 |
| Propeller | 31 x 11 | 0.59 ms | 0.48 ms | 1.22 |
| Propeller | 61 x 21 | 2.10 ms | 1.73 ms | 1.21 |
| Propeller | 121 x 41 | 8.12 ms | 6.71 ms | 1.21 |
| Propeller | 241 x 81 | 32.2 ms | 26.9 ms | 1.20 |

- The iteration is 1.2 times faster on the axial cases, 1.1 on the
  centrifugal one, whose run has the meridional gradient's terms: the flow
  angle is still computed in the recurrence there, and its gradients are a
  phase the kernels do not touch.
- What is left for a SIMD variant, which is to be measured against `Cached`
  and not against `Reference`: the gas properties (their `pow` and `log` are
  computed as before, less one `pow` in four outside the rows; the bench's
  "gas properties (twice)" times two whole calls and overstates them with
  `Cached`), and the angles' functions that `Cached` still
  computes once per point and evaluation.
- Not done here, because the results would no longer be the same to the
  last bit: the sine, cosine and tangent of an angle that is itself an
  `atan2` taken from the two velocities, without the angle; the logarithms
  of the entropy from those of the total conditions.

## 6. On 16 threads

`bench_solver --threads=16 --kernels=reference,cached --reps=7`, the
machine's load at 34 to 38 of 64 cores:

| Case | Grid | Reference | Stations | Relocation | Metrics | Cached | Times faster |
|---|---|---|---|---|---|---|---|
| Rotor 37 | 31 x 11 | 0.46 ms | 66 % | 13 % | 12 % | 0.38 ms | 1.24 |
| Rotor 37 | 61 x 21 | 1.90 ms | 79 % | 6 % | 11 % | 1.49 ms | 1.28 |
| Rotor 37 | 121 x 41 | 7.46 ms | 78 % | 7 % | 12 % | 5.94 ms | 1.25 |
| Rotor 37 | 241 x 81 | 26.3 ms | 71 % | 7 % | 13 % | 20.6 ms | 1.27 |
| Centrifugal | 30 x 11 | 0.47 ms | 64 % | 12 % | 12 % | 0.42 ms | 1.11 |
| Centrifugal | 62 x 21 | 1.67 ms | 72 % | 6 % | 13 % | 1.49 ms | 1.12 |
| Centrifugal | 121 x 41 | 7.37 ms | 79 % | 7 % | 12 % | 6.58 ms | 1.12 |
| Centrifugal | 241 x 81 | 28.8 ms | 77 % | 7 % | 11 % | 25.7 ms | 1.12 |
| Propeller | 31 x 11 | 0.51 ms | 69 % | 11 % | 11 % | 0.41 ms | 1.26 |
| Propeller | 61 x 21 | 1.72 ms | 77 % | 6 % | 12 % | 1.35 ms | 1.27 |
| Propeller | 121 x 41 | 6.84 ms | 72 % | 7 % | 12 % | 5.31 ms | 1.29 |
| Propeller | 241 x 81 | 23.8 ms | 72 % | 10 % | 12 % | 18.7 ms | 1.28 |

- Sixteen threads make the iteration 1.1 to 1.3 times faster than one (the
  times of section 2, taken under another load): only the relocation runs in
  parallel, and it falls from about 30 % of the iteration to 6 to 13 %.
- The stations' march, which goes from one station to the next, is then 64
  to 79 % of the iteration, and the metrics, not parallel either, 11 to
  13 %: what the kernels gain weighs more, 1.24 to 1.29 on the axial cases.
- The results of `Cached` are `Reference`'s to the last bit on several
  threads too.

## 7. The same quantities with fewer functions: `SolverKernels::Algebraic`

A micro-benchmark of one station's kernels on contiguous arrays (11 to 81
points, xsimd 14 against libm, this machine) before writing a SIMD variant:

| Kernel | Scalar, rewritten | xsimd, SSE2 | xsimd, AVX2 |
|---|---|---|---|
| Gas, as written (`pow`, two `log`) | - | 0.85 | 1.6 |
| Gas, one `log` and one `exp` | 1.9 | 1.8 | 3.5 |
| Angles (`atan2`, `tan`, `sin`, `cos`) | not tried | 2.5 to 2.8 | 7 |

(times faster than the scalar code as written.) The `pow` of xsimd is slow:
the gas' state gains nothing from SIMD as it is written, and first from
being written otherwise, in scalar code. SIMD pays with AVX2 only, but for
the angles. Hence a third kernels option before the SIMD one, `Algebraic`:
`Cached`, and

- x^k as exp(k log(x)), and 1 where x is 1 (no work between two stations);
- the entropy from the total conditions, cp log(Tt / Tref) - R log(Pt / Pref):
  it is the same quantity as from the static ones (gamma / (gamma - 1) is
  cp / R), and no longer computed at each evaluation of the static state;
  the upstream point's where the total conditions are its;
- the tangent of a beta that is the `atan2` of two velocities, and the sine
  and cosine of the flow angle, from the velocities; tan(beta) as sin(beta) /
  cos(beta) in the rows; no function of a null lean angle.

Each rewriting is exact in real numbers: the results are `Reference`'s but
for the rounding. `tests/tests_kernels.cpp`, on the 8 cases of section 5
that do not diverge, taken to their end: the same iterations, and Vm, the
static and total pressures, the static temperature, the swirl, the entropy
and the positions within 1.3e-11 (relative; 1e-8 is required). The run that
diverges ends diverged, its values not compared.

Two places where the entropy is kept as `Reference` has it, found by the
review and tested:

- the inlet station: with an inlet given by its velocity and static
  conditions (the solver's own case; the API gives the total ones), its
  total pressure is set once with the points' default gamma, 1.4, and the
  entropy of those totals is not that of the static conditions; the terms of
  the meridional gradient carried the difference into the flow (3e-7 on Vm);
- a point whose static temperature is not positive: its entropy is not a
  number, as `Reference`'s. An incompressible run, where nothing reads the
  pressure, stops on it; with an entropy taken from the totals alone it went
  on to its last iteration.

`bench_solver --kernels=reference,cached,algebraic --reps=5`, at most 100
iterations, the load at 35 to 38; times faster than `Reference`:

| Case | Grid | Cached, 1 thread | Algebraic, 1 thread | Cached, 16 threads | Algebraic, 16 threads |
|---|---|---|---|---|---|
| Rotor 37 | 31 x 11 | 1.21 | 1.45 | 1.24 | 1.52 |
| Rotor 37 | 61 x 21 | 1.23 | 1.51 | 1.27 | 1.64 |
| Rotor 37 | 121 x 41 | 1.22 | 1.49 | 1.26 | 1.63 |
| Rotor 37 | 241 x 81 | 1.20 | 1.43 | 1.27 | 1.63 |
| Centrifugal | 30 x 11 | 1.08 | 1.26 | 1.13 | 1.35 |
| Centrifugal | 62 x 21 | 1.09 | 1.27 | 1.12 | 1.38 |
| Centrifugal | 121 x 41 | 1.10 | 1.28 | 1.13 | 1.37 |
| Centrifugal | 241 x 81 | 1.10 | 1.27 | 1.12 | 1.38 |
| Propeller | 31 x 11 | 1.23 | 1.52 | 1.27 | 1.64 |
| Propeller | 61 x 21 | 1.21 | 1.50 | 1.27 | 1.68 |
| Propeller | 121 x 41 | 1.21 | 1.49 | 1.27 | 1.66 |
| Propeller | 241 x 81 | 1.20 | 1.44 | 1.28 | 1.69 |

- With `Algebraic` the iteration is 1.4 to 1.5 times faster than
  `Reference` on one thread on the axial cases, 1.3 on the centrifugal one;
  1.5 to 1.7 and 1.4 on 16 threads. Rotor 37, 241 x 81: 32.6 ms to 22.8 ms on
  one thread, 26.1 ms to 16.0 ms on 16.
- The same iterations as `Reference` on the 24 runs. After these 100
  iterations, not converged, the flow is within 2e-11 of `Reference`'s (Vm,
  Ps, relative) but on the propeller at 241 x 81, 2e-9.
- What is left for SIMD, to be measured against `Algebraic` with AVX2: per
  point and evaluation, a logarithm and an exponential for each static
  state, the `atan2` of beta, and in the rows the functions of beta, phi and
  gamma.
