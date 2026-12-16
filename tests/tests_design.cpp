#include "yams_doctest.h"
#include "centrifugal_case.h"
#include <solvercasetools.h>

#include <algorithm>
#include <cmath>
#include <numbers>
#include <optional>
#include <vector>

// A centrifugal impeller designed for its work (DESIGN_PSI: Vu2 = Vu1 + psi U2), with
// a slip factor and a deviation: switch_to_direct gives the metal angle that does the
// same work in DIRECT mode, where the flow leaves under the blade's angle.
TEST_CASE("design.switch_to_direct_slip")
{
    const auto deg = std::numbers::pi / 180.;
    const double omega = 80000. * std::numbers::pi / 30.;
    struct Variant
    {
        bool slip;
        double dev;
    };
    for (const auto &[slip, dev] : {Variant{false, 0.}, Variant{true, 0.}, Variant{true, 3. * deg}, Variant{false, 3. * deg}})
    {
        CAPTURE(slip);
        CAPTURE(dev);
        auto pb = yams::tests::centrifugal_problem();
        pb.rows[0].rpm = 80000.;
        pb.inlet.vm_mean = 85.;
        pb.options.compressible = false;
        auto sc = yams::api::make_case(pb);
        auto &bld = sc.bld_info_lst.front();
        bld.mode = yams::MeridionalBladeMode::DESIGN_PSI;
        bld.psi = [](double l) { return 0.7 - 0.05 * l; };
        if (slip)
            bld.slip = [](double l) { return 0.85 + 0.05 * l; };
        if (dev != 0.)
            bld.dev = [dev](double) { return dev; };
        yams::curvature_solver(sc);
        REQUIRE(sc.converged);

        const auto &g = *sc.gi->g;
        const size_t nj = g.nCols();
        const auto i1 = bld.i1, i2 = bld.i2;
        std::vector<double> work, bet2, vm2;
        for (size_t j = 0; j < nj; j++)
        {
            const double l = g(i2, j).l / g(i2, nj - 1).l;
            // the design's work
            CHECK(g(i2, j).Vu - g(i1, j).Vu == doctest::Approx((0.7 - 0.05 * l) * omega * g(i2, j).y).epsilon(1e-6));
            work.push_back(g(i2, j).H - g(i1 - 1, j).H);
            bet2.push_back(g(i2, j).bet);
            vm2.push_back(g(i2, j).Vm);
        }

        yams::switch_to_direct(sc);
        CHECK(bld.mode == yams::MeridionalBladeMode::DIRECT);
        for (size_t j = 0; j < nj; j++)
        {
            CAPTURE(j);
            const auto &te = g(i2, j);
            const double l = te.l / g(i2, nj - 1).l;
            // backswept blades: the deviation and the slip both take the flow further
            // back than the blade, which is then less backswept than the flow (at the
            // hub with the slip alone: -21.0 deg for a flow at -37.5 deg)
            CHECK(te.bet < 0.);
            if (!slip && dev == 0.)
                CHECK(te.k == te.bet);
            else
                CHECK(te.k > te.bet);
            const double sigma = slip ? 0.85 + 0.05 * l : 1.;
            // Vu2 = sigma U2 + Vm2 tan(k2), the flow then deviated
            CHECK(std::tan(te.bet + dev) == doctest::Approx(std::tan(te.k) - (1. - sigma) * omega * te.y / te.Vm).epsilon(1e-9));
        }

        yams::curvature_solver(sc);
        REQUIRE(sc.converged);
        for (size_t j = 0; j < nj; j++)
        {
            CAPTURE(j);
            // (1.8e-4 on the work, 1.7e-4 on the angle and 4.5e-4 on Vm at most, all
            // variants)
            CHECK(g(i2, j).H - g(i1 - 1, j).H == doctest::Approx(work[j]).epsilon(1e-3));
            CHECK(g(i2, j).bet == doctest::Approx(bet2[j]).epsilon(1e-3));
            CHECK(g(i2, j).Vm == doctest::Approx(vm2[j]).epsilon(2e-3));
        }
    }
}

namespace
{
    // the centrifugal impeller at its design speed, incompressible, its row designed
    yams::api::Problem designed_impeller(yams::api::Design design, std::optional<yams::api::Slip> slip, size_t splitters = 0,
                                         double splitter_length = 1.)
    {
        auto pb = yams::tests::centrifugal_problem();
        auto &row = pb.rows[0];
        row.rpm = 80000.;
        row.metal_angle = nullptr;
        row.design = std::move(design);
        row.slip = std::move(slip);
        row.splitter_count = splitters;
        row.splitter_length = splitter_length;
        pb.inlet.vm_mean = 85.;
        pb.options.compressible = false;
        return pb;
    }
}

