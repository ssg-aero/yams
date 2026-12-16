#include "yams_doctest.h"
#include <correlationscax.h>
#include "rotor37_case.h"
#include <curvaturesolver.h>
#include <cmath>
#include <numbers>

// Deviation correlations of axial compressor cascades (Lieblein, as given by Aungier).
TEST_CASE("correlations.m10_naca65")
{
    // m = 0.17 - 0.0333 x + 0.333 x^2, x = beta1 / 100, beta1 in degrees
    REQUIRE(yams::m10_naca65(0.) == doctest::Approx(0.17));
    REQUIRE(yams::m10_naca65(50.) == doctest::Approx(0.17 - 0.0333 * 0.5 + 0.333 * 0.25));
    REQUIRE(yams::m10_naca65(-50.) == doctest::Approx(0.17 + 0.0333 * 0.5 + 0.333 * 0.25));
}

// Slope of the reference deviation against the camber, NASA SP-36 eq. 269 and 280:
// m = m_sigma=1 / sigma^b, b(beta1) of Fig. 164 (Aungier's fit).
TEST_CASE("correlations.slope_param")
{
    auto b = [](double b1)
    {
        auto x = b1 / 100;
        return 0.9625 - 0.17 * x - 0.85 * x * x * x;
    };
    // Fig. 164: b = 0.965 at 0 deg, 0.555 at 70 deg (chart reading)
    REQUIRE(b(0.) == doctest::Approx(0.965).epsilon(0.01));
    REQUIRE(b(70.) == doctest::Approx(0.555).epsilon(0.01));

    for (auto b1 : {0., 30., 45., 70.})
    {
        auto m10 = yams::m10_naca65(b1);
        // unit solidity: the chart value
        REQUIRE(yams::slope_param(yams::m10_naca65, b1, 1.) == doctest::Approx(m10));
        // the slope decreases with the solidity (it was multiplied by sigma^b)
        REQUIRE(yams::slope_param(yams::m10_naca65, b1, 1.5) == doctest::Approx(m10 / std::pow(1.5, b(b1))));
        REQUIRE(yams::slope_param(yams::m10_naca65, b1, 2.) < m10);
        REQUIRE(yams::slope_param(yams::m10_naca65, b1, 0.5) > m10);
    }
}

// The optimal incidence is the root of i_opt(b1) = b1 - k1; at that inlet angle and
// with no change of the meridional velocity, the deviation is the reference one.
TEST_CASE("correlations.dev_cmp_ax")
{
    const double sig = 1., th = 30., k1 = 50., c = 1., tb = 0.1;
    const double g = k1 - th / 2, a = 0.5;
    // the reference deviation is a few degrees (Lieblein, sigma = 1, beta1 near 50 deg,
    // 30 deg of camber: 0.24 * 30 + 1.2 = 8.3 deg)
    double b1_opt = 0.;
    {
        // bisection on i_opt(b1) - (b1 - k1), decreasing
        double lo = 0., hi = 85.;
        auto f = [&](double x) { return yams::i_opt_lieblein(th, x, sig, yams::Kti(tb, c), 1.) - (x - k1); };
        REQUIRE(f(lo) > 0.);
        REQUIRE(f(hi) < 0.);
        for (int it = 0; it < 60; it++)
        {
            const double mid = 0.5 * (lo + hi);
            (f(mid) > 0. ? lo : hi) = mid;
        }
        b1_opt = 0.5 * (lo + hi);
    }
    const double d_ref = yams::d_opt(sig, b1_opt, th, yams::Ktd(tb, c), 1., yams::m10_naca65);
    CHECK(d_ref > 6.);
    CHECK(d_ref < 11.);
    CHECK(yams::dev_cmp_ax(b1_opt, k1, sig, th, g, a, c, tb, 100., 100.) == doctest::Approx(d_ref).epsilon(1e-6));
    // more incidence, more deviation, by the slope d(delta)/di taken at the reference
    // inlet angle (Aungier eq. 6-76 and 6-77): linear in the incidence, on both sides
    const double slope = yams::d_d_opt_q_d_i(sig, b1_opt);
    // eq. 6-76 at sigma = 1 and beta1 = 53 deg: (1 + 1.25) / exp(3.1)
    CHECK(yams::d_d_opt_q_d_i(1., 53.) == doctest::Approx(2.25 / std::exp(3.1)).epsilon(1e-12));
    CHECK(yams::dev_cmp_ax(b1_opt + 5., k1, sig, th, g, a, c, tb, 100., 100.) == doctest::Approx(d_ref + 5. * slope).epsilon(1e-6));
    CHECK(yams::dev_cmp_ax(b1_opt - 5., k1, sig, th, g, a, c, tb, 100., 100.) == doctest::Approx(d_ref - 5. * slope).epsilon(1e-6));
    CHECK(yams::dev_cmp_ax(b1_opt + 10., k1, sig, th, g, a, c, tb, 100., 100.) == doctest::Approx(d_ref + 10. * slope).epsilon(1e-6));
    // a meridional velocity that decreases through the row: 10 (1 - Vm2 / Vm1)
    CHECK(yams::dev_cmp_ax(b1_opt, k1, sig, th, g, a, c, tb, 100., 90.) == doctest::Approx(d_ref + 1.).epsilon(1e-6));
    // no meridional velocity yet (the solver's first call): no such term
    CHECK(yams::dev_cmp_ax(b1_opt, k1, sig, th, g, a, c, tb, 0., 0.) == doctest::Approx(d_ref).epsilon(1e-6));
    // a small inlet metal angle with a large camber: the optimal inlet angle is at
    // the lower bound, the deviation is finite
    for (double k1_ : {0., 0.5, 2., 10., 80.})
        for (double th_ : {0., 10., 40., 60.})
            for (double sig_ : {0.4, 1., 2.2})
                for (double b1_ : {0., 20., 70., 85.})
                {
                    const double d = yams::dev_cmp_ax(b1_, k1_, sig_, th_, k1_ - th_ / 2, a, c, tb, 100., 100.);
                    INFO(k1_, " ", th_, " ", sig_, " ", b1_, " ", d);
                    CHECK(std::isfinite(d));
                }
}

// NASA Rotor 37 with the deviation correlation: the flow leaves the row less turned
// than the blade (a larger relative angle, in magnitude, than the metal's), and the
// rotor does less work. The same with the rotor mirrored (rotation speed and metal
// angles of opposite signs).
TEST_CASE("correlations.rotor37_deviation")
{
    auto run = [](bool deviation, bool mirrored)
    {
        auto pb = yams::tests::rotor37();
        if (mirrored)
        {
            auto &row = pb.rows.front();
            row.rpm = -row.rpm;
            row.metal_angle = [k = row.metal_angle](double m, double l) { return -k(m, l); };
        }
        auto sc = yams::api::make_case(pb);
        sc.bld_info_lst.front().compute_dev = deviation;
        yams::curvature_solver(sc);
        return sc;
    };
    const auto deg = std::numbers::pi / 180.;
    const auto ref = run(false, false);
    REQUIRE(ref.converged);
    for (bool mirrored : {false, true})
    {
        CAPTURE(mirrored);
        const auto dev = run(true, mirrored);
        REQUIRE(dev.converged);
        // as many iterations as without (117 and 118)
        CHECK(dev.log.delta_pos_max.size() < 1.3 * ref.log.delta_pos_max.size());
        const auto &bld = dev.bld_info_lst.front();
        const auto &g = *dev.gi->g, &g0 = *ref.gi->g;
        const double sign = mirrored ? 1. : -1.;
        for (size_t j = 0; j < g.nCols(); j++)
        {
            CAPTURE(j);
            const auto &te = g(bld.i2, j), &out = g(g.nRows() - 1, j), &out0 = g0(g0.nRows() - 1, j);
            // the relative angles have the sign of the stagger
            CHECK(sign * te.k > 0.);
            // 9.5 to 10.7 deg: the flow is off design here (the inlet angle is 5 to
            // 17 deg over the metal's) and slows down through the row
            const auto d = sign * (te.bet - te.k);
            CHECK(d > 7. * deg);
            CHECK(d < 13. * deg);
            // less work: 8 K less at the hub, 24 K less at the shroud
            CHECK(out.Tt < out0.Tt - 3.);
            CHECK(out.Tt > g(0, j).Tt + 30.);
        }
    }
}

// A deviation is less turning than the blade's, whatever the signs of its angles
TEST_CASE("correlations.deviation_sign")
{
    // compressor rows: |beta2| over |k2|
    CHECK(yams::deviation_sign(50., 20.) == 1.);
    CHECK(yams::deviation_sign(-50., -20.) == -1.);
    // turbine rows: |beta2| under |k2|
    CHECK(yams::deviation_sign(0., 60.) == -1.);
    CHECK(yams::deviation_sign(0., -60.) == 1.);
    CHECK(yams::deviation_sign(30., -60.) == 1.);
    // no camber: as a compressor's
    CHECK(yams::deviation_sign(-30., -30.) == -1.);
    CHECK(yams::deviation_sign(30., 30.) == 1.);
    CHECK(yams::deviation_sign(0., 0.) == 1.);
}

// A given deviation (BladeInfo::dev) on Rotor 37 and on its mirror, of either sign:
// the trailing edge's flow angle is the metal's, less (or more) turned by it.
TEST_CASE("correlations.rotor37_given_deviation")
{
    const auto deg = std::numbers::pi / 180.;
    for (bool mirrored : {false, true})
        for (double d : {5. * deg, -2. * deg})
        {
            CAPTURE(mirrored);
            CAPTURE(d);
            auto pb = yams::tests::rotor37();
            if (mirrored)
            {
                auto &row = pb.rows.front();
                row.rpm = -row.rpm;
                row.metal_angle = [k = row.metal_angle](double m, double l) { return -k(m, l); };
            }
            auto sc = yams::api::make_case(pb);
            sc.bld_info_lst.front().dev = [d](double) { return d; };
            yams::curvature_solver(sc);
            REQUIRE(sc.converged);
            const auto &bld = sc.bld_info_lst.front();
            const auto &g = *sc.gi->g;
            // Rotor 37's angles are negative, its mirror's positive, |k1| > |k2|
            const double sign = mirrored ? 1. : -1.;
            for (size_t j = 0; j < g.nCols(); j++)
            {
                const auto &te = g(bld.i2, j);
                // (the metal angle is the moved stream line's, the flow angle that of
                // the iteration before: 1e-5 apart at convergence)
                CHECK(te.bet - te.k == doctest::Approx(sign * d).epsilon(1e-3));
                // its share at mid row
                const auto &le = g(bld.i1, j);
                const auto &mid = g((bld.i1 + bld.i2) / 2, j);
                const auto w = (mid.m - le.m) / (te.m - le.m);
                CHECK(mid.bet - mid.k == doctest::Approx(w * sign * d).epsilon(1e-3));
            }
        }
}
// The correlation's deviation on sections that are not a compressor's: a stator
// in Rotor 37's channel with a metal angle linear along the row.
TEST_CASE("correlations.deviation_camber_sign")
{
    const auto deg = std::numbers::pi / 180.;
    // the flow's angle less the metal's at the trailing edge, at mid span (deg)
    auto run = [deg](double k1, double k2)
    {
        auto pb = yams::tests::rotor37();
        auto &row = pb.rows.front();
        row.rpm = 0.;
        row.metal_angle = [=](double m, double) { return (k1 + (k2 - k1) * m) * deg; };
        auto sc = yams::api::make_case(pb);
        sc.bld_info_lst.front().compute_dev = true;
        yams::curvature_solver(sc);
        REQUIRE(sc.converged);
        const auto &bld = sc.bld_info_lst.front();
        const auto &g = *sc.gi->g;
        const size_t j = g.nCols() / 2;
        // the solver's relation (the deviation is the correlation's for the flow
        // of the last iteration: 0.07 deg from the one applied)
        const double l = g(bld.i2, j).l / g(bld.i2, g.nCols() - 1).l;
        CHECK(g(bld.i2, j).bet - g(bld.i2, j).k == doctest::Approx(yams::deviation_sign(g(bld.i1, j).k, g(bld.i2, j).k) * bld.dev(l)).epsilon(2e-2));
        return (g(bld.i2, j).bet - g(bld.i2, j).k) / deg;
    };
    // No jump across no camber: -7.49 deg on both sides (the channel accelerates,
    // Vm2 / Vm1 = 1.7, and Aungier's term takes 7 deg off). It was of opposite signs,
    // the solver's sign changing with the camber's and the correlation's not.
    const double d_plus = run(15.00000001, 15.), d_minus = run(15., 15.00000001);
    CHECK(d_plus == doctest::Approx(d_minus).epsilon(1e-5));
    CHECK(d_plus < -5.);
    // either camber, and their mirrors: the opposite deviation
    for (auto [k1, k2] : {std::pair{10., 20.}, std::pair{20., 10.}})
    {
        CAPTURE(k1);
        const double d = run(k1, k2);
        CHECK(run(-k1, -k2) == doctest::Approx(-d).epsilon(1e-6));
        // the angle turns one way with the camber: -9.9 deg at 10 to 20 deg (the
        // blade asks for more swirl, the flow gives less), -5.2 deg at 20 to 10 deg
        CHECK(d < 0.);
    }
    CHECK(run(10., 20.) < run(20., 10.) - 2.);
    // no stagger (the angles were lost: sgn(0) = 0), 40 deg of camber: -0.94 deg
    {
        const double d = run(20., -20.);
        CHECK(std::abs(d) > 0.3);
        CHECK(std::abs(d) < 3.);
    }
}
