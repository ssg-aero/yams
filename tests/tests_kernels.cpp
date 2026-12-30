#include "yams_doctest.h"
#include <meridionalapi.h>
#include "centrifugal_case.h"
#include "propeller_case.h"
#include "rotor37_case.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <functional>
#include <string>
#include <utility>
#include <vector>

namespace
{
    /// How many points of the two grids are not the same, to the last bit
    size_t differences(const yams::MeridionalGrid<double> &a, const yams::MeridionalGrid<double> &b)
    {
        // (no padding: iB, an int, is followed by 4 bytes that are compared apart)
        using P = yams::MeridionalGridPoint<double>;
        size_t n = 0;
        for (size_t i = 0; i < a.nRows(); i++)
            for (size_t j = 0; j < a.nCols(); j++)
            {
                const P &p = a(i, j), &q = b(i, j);
                n += p.iB != q.iB || std::memcmp(&p.x, &q.x, offsetof(P, iB)) != 0 ||
                     std::memcmp(&p.k, &q.k, sizeof(P) - offsetof(P, k)) != 0;
            }
        return n;
    }
}

namespace
{
    struct Case
    {
        std::string name;
        yams::api::Status status; // of the run at its end
        std::function<yams::api::Problem()> make;
    };

    /// Runs taken to their end (converged, with a flow reversal, diverged; the
    /// designed rows turned to their direct mode). The paths of the stations'
    /// march they take: free flow, a row in direct mode and designed by its
    /// work coefficient or its outlet angle, a slip, a loss coefficient, the
    /// meridional gradient's terms, an incompressible flow. Not taken: a row
    /// designed by its absolute outlet angle (DESIGN_ALPHA_OUT, which the API
    /// does not give and the kernels leave as it is), the models of a plugin,
    /// several rows.
    std::vector<Case> kernels_cases()
    {
        using yams::api::Problem;
        using yams::api::Status;
        return {
            {"rotor 37", Status::Converged, [] { return yams::tests::rotor37(); }},
            {"rotor 37, loss and swirl", Status::Converged, []
             {
                 auto pb = yams::tests::rotor37();
                 pb.inlet.Vu = [](double l) { return 20. + 10. * l; };
                 pb.rows[0].loss = yams::api::Loss{[](double l) { return 0.05 + 0.05 * l; }};
                 return pb;
             }},
            {"rotor 37, incompressible", Status::Converged, []
             {
                 auto pb = yams::tests::rotor37(60.);
                 pb.options.compressible = false;
                 return pb;
             }},
            {"rotor 37, designed by its work coefficient", Status::Converged, []
             {
                 auto pb = yams::tests::rotor37();
                 yams::api::Design design;
                 design.work_coefficient = [](double) { return 0.3; };
                 pb.rows[0].design = design;
                 return pb;
             }},
            {"rotor 37, designed by its outlet angle", Status::Converged, []
             {
                 auto pb = yams::tests::rotor37();
                 yams::api::Design design;
                 design.beta_out = [](double l) { return -0.4 - 0.3 * l; };
                 pb.rows[0].design = design;
                 return pb;
             }},
            {"centrifugal, slip and loss", Status::Converged, []
             {
                 auto pb = yams::tests::centrifugal_problem();
                 pb.rows[0].slip = yams::api::Slip{[](double) { return 0.85; }};
                 pb.rows[0].loss = yams::api::Loss{[](double) { return 0.1; }};
                 return pb;
             }},
            {"centrifugal", Status::FlowReversal, [] { return yams::tests::centrifugal_problem(); }},
            {"propeller", Status::Converged, [] { return yams::tests::propeller_problem_yams_sign(); }},
            {"propeller, diverging", Status::Diverged, [] { return yams::tests::propeller_problem(); }},
        };
    }
}

TEST_CASE("kernels.cached_is_reference")
{
    // SolverKernels::Cached computes the same operations on the same values as
    // Reference, fewer times: the same iterations, the same grid to the last
    // bit.
    for (const auto &[name, status, make] : kernels_cases())
    {
        CAPTURE(name);
        auto pb = make();
        const auto reference = yams::api::solve(pb);
        pb.options.kernels = yams::SolverKernels::Cached;
        const auto cached = yams::api::solve(pb);
        REQUIRE(reference.status == status);
        REQUIRE(cached.status == reference.status);
        REQUIRE(cached.iterations == reference.iterations);
        REQUIRE(cached.residual_max == reference.residual_max);
        REQUIRE(cached.warnings == reference.warnings);
        REQUIRE(differences(*cached.solver_case.gi->g, *reference.solver_case.gi->g) == 0);
    }
}

TEST_CASE("kernels.cached_totals_on_a_new_station")
{
    // A point's gamma is its default until its station's gas state is computed
    // once: the first evaluation of a station's mass flow computes the total
    // pressure with it, then sets it from cp. Cached must not keep those
    // totals for the evaluation's end, as it does when gamma has not moved
    // (compute_gas_properties's return): the state after one evaluation of
    // every station of a new case is Reference's. In a row designed by its work
    // coefficient: there Cached keeps the totals (the swirl is not set again
    // after the integration) and the total temperature changes, so that gamma
    // weighs in the total pressure.
    auto evaluated = [](yams::SolverKernels kernels)
    {
        auto pb = yams::tests::rotor37();
        yams::api::Design design;
        design.work_coefficient = [](double) { return 0.3; };
        pb.rows[0].design = design;
        pb.options.kernels = kernels;
        auto sc = yams::api::make_case(pb);
        yams::apply_bc(sc);
        yams::apply_mf(sc);
        yams::apply_blade_info(sc);
        yams::apply_rotation_speeds(sc);
        const auto &g = *sc.gi->g;
        for (size_t i = 1; i < g.nRows(); i++)
            yams::eq_massflow(150., sc, static_cast<int>(i), true);
        return sc;
    };
    const auto reference = evaluated(yams::SolverKernels::Reference);
    const auto cached = evaluated(yams::SolverKernels::Cached);
    // (the case does have a gamma that is not the points' default)
    const auto &g = *reference.gi->g;
    REQUIRE(g(g.nRows() - 1, 0).ga != yams::MeridionalGridPoint<double>{}.ga);
    REQUIRE(std::isfinite(g(g.nRows() - 1, 0).Pt));
    REQUIRE(differences(*cached.gi->g, g) == 0);
}

TEST_CASE("kernels.algebraic_is_reference_but_for_rounding")
{
    // SolverKernels::Algebraic writes the same quantities with fewer
    // elementary functions: the results are Reference's but for the rounding.
    // On runs taken to convergence: the same iterations, Vm, the static
    // pressure and temperature and the positions within 1e-8 (measured: 1e-11
    // at most on these cases; a rounding error of 1e-16 per operation grows
    // along the iterations). A run that diverges ends diverged: not at the same
    // iteration, its values not compared (the entropy of a point whose static
    // temperature is not positive is a number with Algebraic, not with
    // Reference).
    // SolverKernels::Simd is held to the same: Algebraic with the elementary
    // functions on the arrays of a station, xsimd's when built with YAMS_SIMD.
    using yams::api::Status;
    for (const auto kernels : {yams::SolverKernels::Algebraic, yams::SolverKernels::Simd})
    for (const auto &[name, status, make] : kernels_cases())
    {
        CAPTURE(name);
        CAPTURE(int(kernels));
        auto pb = make();
        const auto reference = yams::api::solve(pb);
        pb.options.kernels = kernels;
        const auto algebraic = yams::api::solve(pb);
        REQUIRE(algebraic.status == status);
        if (status == Status::Diverged)
            continue;
        REQUIRE(algebraic.iterations == reference.iterations);
        REQUIRE(algebraic.warnings.size() == reference.warnings.size());
        const auto &a = *algebraic.solver_case.gi->g, &r = *reference.solver_case.gi->g;
        double r_max = 0., worst = 0.;
        for (size_t i = 0; i < r.nRows(); i++)
            for (size_t j = 0; j < r.nCols(); j++)
                r_max = std::max(r_max, std::abs(r(i, j).y));
        for (size_t i = 0; i < r.nRows(); i++)
            for (size_t j = 0; j < r.nCols(); j++)
            {
                const auto &p = a(i, j), &q = r(i, j);
                for (double d : {(p.Vm - q.Vm) / q.Vm, (p.Ps - q.Ps) / q.Ps, (p.Ts - q.Ts) / q.Ts, (p.Pt - q.Pt) / q.Pt,
                                 (p.x - q.x) / r_max, (p.y - q.y) / r_max, (p.s - q.s) / q.Cp, (p.Vu - q.Vu) / q.Vm})
                {
                    REQUIRE(std::isfinite(d));
                    worst = std::max(worst, std::abs(d));
                }
            }
        MESSAGE(std::string(kernels == yams::SolverKernels::Simd ? "simd, " : "algebraic, ") << name << ": largest relative difference " << worst);
        REQUIRE(worst < 1e-8);
    }
}

TEST_CASE("kernels.algebraic_inlet_static_conditions")
{
    // An inlet given by its velocity and static conditions (the solver's own
    // case, not the API's): its total pressure is set once, with the points'
    // default gamma, and its station is not evaluated again. Algebraic keeps
    // the inlet's entropy as Reference has it, from the static conditions (from
    // those totals it would be off by (cp - 3.5 R) log(Tt / Ts), which the
    // meridional gradient's terms carry into the flow: 3e-7 on Vm).
    auto solved = [](yams::SolverKernels kernels)
    {
        auto pb = yams::tests::rotor37();
        pb.options.kernels = kernels;
        auto sc = yams::api::make_case(pb);
        sc.inlet.mode = yams::MeridionalBC::INLET_Vm_Ts_Ps_Vu;
        sc.inlet.Vm = [](double l) { return 120. + 60. * l; };
        sc.use_meridional_grad = true;
        sc.max_geom = 400;
        yams::curvature_solver(sc);
        return sc;
    };
    const auto reference = solved(yams::SolverKernels::Reference);
    REQUIRE(reference.log.delta_pos_max.size() > 10);
    for (const auto kernels : {yams::SolverKernels::Algebraic, yams::SolverKernels::Simd})
    {
    CAPTURE(int(kernels));
    const auto algebraic = solved(kernels);
    REQUIRE(algebraic.log.delta_pos_max.size() == reference.log.delta_pos_max.size());
    const auto &a = *algebraic.gi->g, &r = *reference.gi->g;
    for (size_t i = 0; i < r.nRows(); i++)
        for (size_t j = 0; j < r.nCols(); j++)
        {
            REQUIRE(a(i, j).s == doctest::Approx(r(i, j).s).epsilon(1e-9).scale(r(i, j).Cp));
            REQUIRE(a(i, j).Vm == doctest::Approx(r(i, j).Vm).epsilon(1e-9));
            REQUIRE(a(i, j).Ps == doctest::Approx(r(i, j).Ps).epsilon(1e-9));
        }
    }
}

TEST_CASE("kernels.algebraic_stops_on_a_flow_that_is_not_physical")
{
    // An incompressible run whose work takes the static temperature under 0:
    // nothing reads the pressure there, and the run stops on the entropy, not a
    // number. Algebraic, whose entropy comes from the total conditions, makes
    // it not a number there too: it stops as Reference does, and does not go
    // on to the last iteration.
    auto solved = [](yams::SolverKernels kernels)
    {
        auto pb = yams::tests::rotor37(60.);
        yams::api::Design design;
        design.work_coefficient = [](double) { return 4.; };
        pb.rows[0].design = design;
        pb.options.compressible = false;
        pb.options.max_geom = 150;
        pb.options.kernels = kernels;
        auto sc = yams::api::make_case(pb);
        sc.max_geom = 150;
        yams::curvature_solver(sc);
        return sc;
    };
    const auto reference = solved(yams::SolverKernels::Reference);
    const auto algebraic = solved(yams::SolverKernels::Algebraic);
    REQUIRE(reference.diverged);
    REQUIRE(reference.log.delta_pos_max.size() < 100);
    REQUIRE(algebraic.diverged);
    REQUIRE(!algebraic.divergence.empty());
    REQUIRE(algebraic.log.delta_pos_max.size() < 100);
}

TEST_CASE("kernels.simd_without_xsimd_is_algebraic")
{
    // Built without YAMS_SIMD the kernels of simdkernels.h are scalar loops of
    // the standard library's functions, in Algebraic's order: the same results
    // to the last bit. (With xsimd the functions are its own: the test above;
    // this one then has nothing to compare. The CI builds without on Windows,
    // and this test alone on macOS, where it failed: a sine and a cosine in one
    // loop were taken from __sincos_stret, whose sine is not always sin's.)
    MESSAGE("simd kernels: " << std::string(yams::simd::arch()) << ", " << yams::simd::width << " at a time");
    if (yams::simd::width != 1)
        return;
    for (const auto &[name, status, make] : kernels_cases())
    {
        CAPTURE(name);
        auto pb = make();
        pb.options.kernels = yams::SolverKernels::Algebraic;
        const auto algebraic = yams::api::solve(pb);
        pb.options.kernels = yams::SolverKernels::Simd;
        const auto simd = yams::api::solve(pb);
        REQUIRE(simd.status == algebraic.status);
        REQUIRE(simd.iterations == algebraic.iterations);
        if (status == yams::api::Status::Diverged)
            continue;
        REQUIRE(differences(*simd.solver_case.gi->g, *algebraic.solver_case.gi->g) == 0);
    }
}

TEST_CASE("kernels.simd_stops_on_a_flow_that_is_not_physical")
{
    // (as Algebraic's, above: the entropy not a number where Ts is not positive)
    auto pb = yams::tests::rotor37(60.);
    yams::api::Design design;
    design.work_coefficient = [](double) { return 4.; };
    pb.rows[0].design = design;
    pb.options.compressible = false;
    pb.options.kernels = yams::SolverKernels::Simd;
    auto sc = yams::api::make_case(pb);
    sc.max_geom = 150;
    yams::curvature_solver(sc);
    REQUIRE(sc.diverged);
    REQUIRE(!sc.divergence.empty());
    REQUIRE(sc.log.delta_pos_max.size() < 100);
}

TEST_CASE("kernels.simd_functions")
{
    // The kernels of simdkernels.h against the standard library's functions,
    // on values that fill several batches and one in part, and on the values
    // the solver gives them at a station that has no velocity yet: a ratio of
    // 1, and atan2(+-0, +-0), which is 0 or pi of y's sign.
    const std::vector<double> xs{1., 0.5, 2., 1.2345, 1., 0.999999, 3.7, 1.0000001, 0.25, 1., 1.5};
    const size_t nj = xs.size(), n = yams::simd::padded_size(nj);
    std::vector<double> x(n, 1.), k(n, 3.5), cp(n, 1004.), pt(n, 1e5), vm(n, 1.), vu(n, 1.), out(n), out2(n);
    for (size_t j = 0; j < nj; j++)
        x[j] = xs[j], k[j] = 3.5 + 0.1 * j, pt[j] = 1e5 * (1 + 0.3 * j), vm[j] = 30. * j, vu[j] = 100. - 25. * j;
    auto close = [](double a, double b) { return std::abs(a - b) <= 4e-16 * std::max(1., std::abs(b)); };

    yams::simd::power(nj, x.data(), k.data(), out.data());
    for (size_t j = 0; j < nj; j++)
    {
        CAPTURE(j);
        REQUIRE(close(out[j], std::pow(x[j], k[j])));
        if (x[j] == 1.)
            REQUIRE(out[j] == 1.);
    }

    std::vector<double> tt(n, 1.);
    for (size_t j = 0; j < nj; j++)
        tt[j] = 288.15 * (0.8 + x[j]);
    yams::simd::static_state(nj, tt.data(), pt.data(), vm.data(), vu.data(), cp.data(), k.data(), out.data(), out2.data());
    for (size_t j = 0; j < nj; j++)
    {
        CAPTURE(j);
        const double ts = tt[j] - (vm[j] * vm[j] + vu[j] * vu[j]) / 2. / cp[j];
        REQUIRE(close(out[j], ts));
        REQUIRE(std::abs(out2[j] - pt[j] * std::pow(ts / tt[j], k[j])) <= 1e-14 * pt[j]);
    }
    // (no velocity: the static state is the total one, to the last bit)
    std::vector<double> zero(n, 0.);
    yams::simd::static_state(nj, tt.data(), pt.data(), zero.data(), zero.data(), cp.data(), k.data(), out.data(), out2.data());
    for (size_t j = 0; j < nj; j++)
    {
        REQUIRE(out[j] == tt[j]);
        REQUIRE(out2[j] == pt[j]);
    }

    yams::simd::entropy(nj, tt.data(), pt.data(), cp.data(), 288.15, 101325., 287.04, out.data());
    for (size_t j = 0; j < nj; j++)
    {
        const double s = cp[j] * std::log(tt[j] / 288.15) - 287.04 * std::log(pt[j] / 101325.);
        REQUIRE(std::abs(out[j] - s) <= 1e-12 * cp[j]);
    }

    const std::vector<std::array<double, 2>> yx{{0., 0.}, {-0., 0.}, {0., -0.}, {-0., -0.}, {1., 0.}, {-1., 0.}, {0., 1.}, {0., -1.},
                                                {30., 120.}, {-200., 150.}, {5., -3.}};
    std::vector<double> y(n, 1.), xx(n, 1.);
    for (size_t j = 0; j < yx.size(); j++)
        y[j] = yx[j][0], xx[j] = yx[j][1];
    yams::simd::atan2(yx.size(), y.data(), xx.data(), out.data());
    for (size_t j = 0; j < yx.size(); j++)
    {
        CAPTURE(j);
        const double a = std::atan2(y[j], xx[j]);
        REQUIRE(close(out[j], a));
        REQUIRE(std::signbit(out[j]) == std::signbit(a));
    }

    std::vector<double> an(n, 1.);
    for (size_t j = 0; j < nj; j++)
        an[j] = -1.5 + 0.3 * j;
    an[0] = 0.;
    yams::simd::sincos(nj, an.data(), out.data(), out2.data());
    for (size_t j = 0; j < nj; j++)
    {
        REQUIRE(close(out[j], std::sin(an[j])));
        REQUIRE(close(out2[j], std::cos(an[j])));
    }
    std::vector<double> only(n, 7.);
    yams::simd::sincos(nj, an.data(), nullptr, only.data());
    for (size_t j = 0; j < nj; j++)
        REQUIRE(only[j] == out2[j]);
}
