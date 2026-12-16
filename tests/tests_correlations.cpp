#include "yams_doctest.h"
#include "rotor37_case.h"
#include <curvaturesolver.h>
#include <cmath>
#include <numbers>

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

