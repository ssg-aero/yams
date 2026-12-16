#include "yams_doctest.h"
#include "centrifugal_case.h"
#include "blade_models_case.h"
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

// The API's designed row: the work coefficient imposed, a given slip factor or
// Wiesner's. solve gives the row in DIRECT mode with its metal angle, and the case
// run again does the design's work.
TEST_CASE("design.api_work_coefficient")
{
    YAMS_NEEDS_BLADE_MODELS();
    const auto deg = std::numbers::pi / 180.;
    const double omega = 80000. * std::numbers::pi / 30.;
    auto psi = [](double l) { return 0.7 - 0.05 * l; };
    struct Variant
    {
        std::optional<yams::api::Slip> slip;
        size_t splitters;
        double splitter_length;
        double z; // Wiesner's blade count, 0 without Wiesner
    };
    std::vector<double> k2_hub;
    for (const auto &v : {Variant{std::nullopt, 0, 1., 0.}, Variant{yams::api::Slip{[](double l) { return 0.85 + 0.05 * l; }}, 0, 1., 0.},
                          Variant{yams::api::Slip{}, 0, 1., 12.}, Variant{yams::api::Slip{}, 12, 0.5, 18.}})
    {
        CAPTURE(v.z);
        CAPTURE(bool(v.slip));
        const auto pb = designed_impeller({.work_coefficient = psi}, v.slip, v.splitters, v.splitter_length);
        auto res = yams::api::solve(pb);
        REQUIRE(res.status == yams::api::Status::Converged);
        auto &sc = res.solver_case;
        const auto &bld = sc.bld_info_lst.front();
        CHECK(bld.mode == yams::MeridionalBladeMode::DIRECT);
        const auto &g = *sc.gi->g;
        const size_t nj = g.nCols();
        const auto [i_le, i_te] = res.rows[0];
        auto rms = [&g, nj](size_t i) { return std::sqrt(0.5 * (g(i, 0).y * g(i, 0).y + g(i, nj - 1).y * g(i, nj - 1).y)); };
        const double r1 = rms(i_le), r2 = rms(i_te);
        std::vector<double> work;
        for (size_t j = 0; j < nj; j++)
        {
            CAPTURE(j);
            const auto &te = g(i_te, j);
            const double l = te.l / g(i_te, nj - 1).l;
            CHECK(te.Vu - g(i_le, j).Vu == doctest::Approx(psi(l) * omega * te.y).epsilon(1e-6));
            work.push_back(te.H - g(i_le - 1, j).H);
            // the row's slip factor: none, the given one, or Wiesner's at the metal
            // angle found
            double sigma = 1.;
            if (v.slip)
            {
                REQUIRE(bld.slip);
                sigma = bld.slip(l);
                if (v.z > 0.)
                    CHECK(sigma == doctest::Approx(yams::tests::wiesner_slip(std::abs(te.k), v.z, r1, r2)).epsilon(1e-9));
                else
                    CHECK(sigma == doctest::Approx(0.85 + 0.05 * l).epsilon(1e-12));
                CHECK(te.k > te.bet + 5. * deg);
            }
            else
                CHECK(te.k == te.bet);
            // Vu2 = sigma U2 + Vm2 tan(k2)
            CHECK(te.Vu == doctest::Approx(sigma * omega * te.y + te.Vm * std::tan(te.k)).epsilon(1e-9));
        }
        k2_hub.push_back(g(i_te, 0).k);

        // the metal angle's surface against the grid's values at the grid's points
        REQUIRE(res.metal_angles.size() == 1);
        const auto &k = res.metal_angles[0];
        REQUIRE(k);
        double err = 0.;
        for (size_t i = i_le; i <= i_te; i++)
            for (size_t j = 0; j < nj; j++)
            {
                const double m = (g(i, j).m - g(i_le, j).m) / (g(i_te, j).m - g(i_le, j).m);
                const double l = (g(i, j).l - g(i, 0).l) / (g(i, nj - 1).l - g(i, 0).l);
                err = std::max(err, std::abs(k(m, l) - g(i, j).k));
            }
        // 3.0e-3 rad (0.17 deg) at most, near the hub at a fifth of the row, where
        // the stream lines' relative span changes the most along the row
        CHECK(err < 5e-3);
        // smooth: between two stream lines at the trailing edge, about their mean
        {
            const double l = 0.5 * (g(i_te, 3).l + g(i_te, 4).l) / g(i_te, nj - 1).l;
            CHECK(k(1., l) == doctest::Approx(0.5 * (g(i_te, 3).k + g(i_te, 4).k)).epsilon(1e-2));
        }

        // the surface given back as the metal angle of the row, not designed, with
        // the same slip: the same work
        {
            auto direct = pb;
            direct.rows[0].design.reset();
            direct.rows[0].metal_angle = k;
            const auto res_d = yams::api::solve(direct);
            REQUIRE(res_d.status == yams::api::Status::Converged);
            const auto &gd = *res_d.solver_case.gi->g;
            for (size_t j = 0; j < nj; j++)
                CHECK(gd(i_te, j).H - gd(i_le - 1, j).H == doctest::Approx(work[j]).epsilon(1e-3));
        }

        // the same case again, now in DIRECT mode
        yams::curvature_solver(sc);
        REQUIRE(sc.converged);
        for (size_t j = 0; j < nj; j++)
            CHECK(g(i_te, j).H - g(i_le - 1, j).H == doctest::Approx(work[j]).epsilon(1e-3));
    }
    // the less slip, the nearer the blade to the flow: 12 blades, then with 12 half
    // splitters, then no slip (angles negative: backswept). At the hub: -18.2, -23.9
    // and -37.5 deg (-21.0 deg with the given factor)
    CHECK(k2_hub[2] > k2_hub[3]);
    CHECK(k2_hub[3] > k2_hub[0]);
}

// The exit relative flow angle imposed
// Qiu's slip on a designed row: sigma depends on the metal angle found and on its
// slope at the trailing edge; the angle given back makes the design's flow again.
TEST_CASE("design.api_qiu_slip")
{
    YAMS_NEEDS_BLADE_MODELS();
    using namespace yams::api;
    const double omega = 80000. * std::numbers::pi / 30.;
    auto psi = [](double l) { return 0.7 - 0.05 * l; };
    // with the slip set in near the trailing edge the metal angle's slope there is
    // the inversion's own, and sigma has no single solution: refused
    CHECK_THROWS_AS(make_case(designed_impeller({.work_coefficient = psi}, Slip{.model = "qiu"})), std::invalid_argument);
    CHECK_THROWS_AS(make_case(designed_impeller({.work_coefficient = psi}, Slip{.distribution = "stanitz_prian", .model = "qiu"})),
                    std::invalid_argument);
    const auto distribution = "linear";
    {
        const auto pb = designed_impeller({.work_coefficient = psi}, Slip{.distribution = distribution, .model = "qiu"});
        auto res = solve(pb);
        REQUIRE(res.status == Status::Converged);
        const auto &bld = res.solver_case.bld_info_lst.front();
        CHECK(bld.mode == yams::MeridionalBladeMode::DIRECT);
        REQUIRE(bld.slip);
        const auto &g = *res.solver_case.gi->g;
        const size_t nj = g.nCols();
        const auto [i_le, i_te] = res.rows[0];
        std::vector<double> work;
        for (size_t j = 0; j < nj; j++)
        {
            CAPTURE(j);
            const auto &te = g(i_te, j), &b = g(i_te - 1, j);
            const double l = te.l / g(i_te, nj - 1).l, dm = te.m - b.m, u = omega * te.y;
            work.push_back(te.H - g(i_le - 1, j).H);
            // the model at the angle found, and the slip's relation
            const double sigma = bld.slip(l);
            CHECK(sigma == doctest::Approx(yams::tests::qiu_slip(-te.k, 12., (te.y - b.y) / dm, te.y, te.Vm / u, (te.k - b.k) / dm)).epsilon(1e-9));
            CHECK(te.Vu == doctest::Approx(sigma * u + te.Vm * std::tan(te.k)).epsilon(1e-9));
            // 0.908 at the hub, 0.913 at mid span, 0.969 at the shroud
            CHECK(sigma > 0.88);
            CHECK(sigma < 0.99);
        }
        CHECK(res.warnings.empty());
        REQUIRE(res.metal_angles.size() == 1);
        auto direct = pb;
        direct.rows[0].design.reset();
        direct.rows[0].metal_angle = res.metal_angles[0];
        const auto res_d = solve(direct);
        REQUIRE(res_d.status == Status::Converged);
        const auto &gd = *res_d.solver_case.gi->g;
        for (size_t j = 0; j < nj; j++)
        {
            CAPTURE(j);
            // (1.4e-3 at most: the surface's angle differs a little from the grid's,
            // and so does its slope at the trailing edge)
            CHECK(gd(i_te, j).H - gd(i_le - 1, j).H == doctest::Approx(work[j]).epsilon(3e-3));
        }
    }
}

// Aungier's slip on a designed row: sigma from the angle found and the slope of
// the design's stream line; the angle given back makes the design's flow again.
TEST_CASE("design.api_aungier_slip")
{
    YAMS_NEEDS_BLADE_MODELS();
    using namespace yams::api;
    const double omega = 80000. * std::numbers::pi / 30.;
    auto psi = [](double l) { return 0.7 - 0.05 * l; };
    const auto pb = designed_impeller({.work_coefficient = psi}, Slip{.model = "aungier"});
    auto res = solve(pb);
    REQUIRE(res.status == Status::Converged);
    const auto &bld = res.solver_case.bld_info_lst.front();
    CHECK(bld.mode == yams::MeridionalBladeMode::DIRECT);
    REQUIRE(bld.slip);
    const auto &g = *res.solver_case.gi->g;
    const size_t nj = g.nCols();
    const auto [i_le, i_te] = res.rows[0];
    auto rms = [&g, nj](size_t i) { return std::sqrt(0.5 * (g(i, 0).y * g(i, 0).y + g(i, nj - 1).y * g(i, nj - 1).y)); };
    std::vector<double> work;
    for (size_t j = 0; j < nj; j++)
    {
        CAPTURE(j);
        const auto &te = g(i_te, j), &b = g(i_te - 1, j);
        const double l = te.l / g(i_te, nj - 1).l, u = omega * te.y;
        work.push_back(te.H - g(i_le - 1, j).H);
        const double sigma = bld.slip(l);
        CHECK(sigma == doctest::Approx(yams::tests::aungier_slip(std::abs(te.k), 12., (te.y - b.y) / (te.m - b.m), rms(i_le), rms(i_te))).epsilon(1e-9));
        CHECK(te.Vu == doctest::Approx(sigma * u + te.Vm * std::tan(te.k)).epsilon(1e-9));
        CHECK(te.H - g(i_le - 1, j).H == doctest::Approx(psi(l) * u * u).epsilon(1e-6));
    }
    CHECK(res.warnings.empty());
    REQUIRE(res.metal_angles.size() == 1);
    auto direct = pb;
    direct.rows[0].design.reset();
    direct.rows[0].metal_angle = res.metal_angles[0];
    const auto res_d = solve(direct);
    REQUIRE(res_d.status == Status::Converged);
    const auto &gd = *res_d.solver_case.gi->g;
    for (size_t j = 0; j < nj; j++)
    {
        CAPTURE(j);
        // (2.4e-4 at most)
        CHECK(gd(i_te, j).H - gd(i_le - 1, j).H == doctest::Approx(work[j]).epsilon(1e-3));
    }
}

TEST_CASE("design.api_beta_out")
{
    YAMS_NEEDS_BLADE_MODELS();
    const auto deg = std::numbers::pi / 180.;
    const double omega = 80000. * std::numbers::pi / 30.;
    auto res = yams::api::solve(designed_impeller({.beta_out = [deg](double) { return -45. * deg; }}, yams::api::Slip{}));
    REQUIRE(res.status == yams::api::Status::Converged);
    const auto &g = *res.solver_case.gi->g;
    const auto &bld = res.solver_case.bld_info_lst.front();
    CHECK(bld.mode == yams::MeridionalBladeMode::DIRECT);
    const auto i_te = res.rows[0].i_te;
    for (size_t j = 0; j < g.nCols(); j++)
    {
        const auto &te = g(i_te, j);
        CHECK(te.bet == doctest::Approx(-45. * deg).epsilon(1e-9));
        const double sigma = bld.slip(te.l / g(i_te, g.nCols() - 1).l);
        CHECK(sigma > 0.8);
        CHECK(sigma < 0.9);
        CHECK(te.Vu == doctest::Approx(sigma * omega * te.y + te.Vm * std::tan(te.k)).epsilon(1e-9));
        CHECK(te.k > -40. * deg);
    }
}

// The designed row's angle given back as a metal angle: the same flow all through
// the row, not only the same work at its trailing edge.
TEST_CASE("design.round_trip_in_row")
{
    YAMS_NEEDS_BLADE_MODELS();
    using namespace yams::api;
    const auto deg = std::numbers::pi / 180.;
    auto psi = [](double l) { return 0.7 - 0.05 * l; };
    struct Variant
    {
        std::string name;
        Problem pb;
        bool psi{true};
    };
    std::vector<Variant> variants;
    variants.push_back({"psi, Wiesner, slip near the trailing edge", designed_impeller({.work_coefficient = psi}, Slip{})});
    variants.push_back({"psi, Wiesner, Stanitz and Prian", designed_impeller({.work_coefficient = psi}, Slip{.distribution = "stanitz_prian"})});
    variants.push_back({"psi, Wiesner, linear slip", designed_impeller({.work_coefficient = psi}, Slip{.distribution = "linear"})});
    variants.push_back({"beta out", designed_impeller({.beta_out = [deg](double) { return -45. * deg; }}, Slip{}), false});
    {
        auto pb = designed_impeller({.work_coefficient = psi}, Slip{});
        pb.options.incidence_blending = "default";
        variants.push_back({"psi, incidence blending", pb});
    }
    {
        auto pb = designed_impeller({.work_coefficient = psi}, Slip{});
        pb.rows[0].rpm = -80000.;
        variants.push_back({"psi, the other rotation", pb});
    }
    for (const auto &v : variants)
    {
        CAPTURE(v.name);
        const auto res = solve(v.pb);
        REQUIRE(res.status == Status::Converged);
        REQUIRE(res.metal_angles.size() == 1);
        REQUIRE(res.metal_angles[0]);
        const auto &g = *res.solver_case.gi->g;
        const auto [i_le, i_te] = res.rows[0];
        auto direct = v.pb;
        direct.rows[0].design.reset();
        direct.rows[0].metal_angle = res.metal_angles[0];
        const auto res_d = solve(direct);
        REQUIRE(res_d.status == Status::Converged);
        const auto &gd = *res_d.solver_case.gi->g;
        double d_bet = 0., d_vu = 0., d_vm = 0., d_work = 0.;
        for (size_t j = 0; j < g.nCols(); j++)
        {
            const double u2 = std::abs(g(i_te, j).y * g(i_te, j).omg);
            d_work = std::max(d_work, std::abs((gd(i_te, j).H - gd(i_le - 1, j).H) / (g(i_te, j).H - g(i_le - 1, j).H) - 1.));
            for (size_t i = i_le; i <= i_te; i++)
            {
                d_bet = std::max(d_bet, std::abs(gd(i, j).bet - g(i, j).bet));
                d_vu = std::max(d_vu, std::abs(gd(i, j).Vu - g(i, j).Vu) / u2);
                d_vm = std::max(d_vm, std::abs(gd(i, j).Vm - g(i, j).Vm) / u2);
            }
        }
        CHECK(d_work < 1e-3); // 2.4e-4 at most
        if (!v.psi)
        {
            // the exit angle reached linearly: 0.10 deg, 1.0e-3 U2 on Vu
            CHECK(d_bet < 0.3 * deg);
            CHECK(d_vu < 3e-3);
            CHECK(d_vm < 2e-3);
        }
        else
        {
            // The work coefficient, r Vu linear along the row: 2.6 deg and 3.7 %
            // of U2 on Vu, near the hub in the first half of the row, whatever the
            // slip's distribution. The surface is within 0.17 deg of the design's
            // angles at the design's points; the design's angle goes from 72 deg at
            // the hub to -21 deg at mid span there (the hub loaded early, its Vm
            // low), so that the stream lines of the rerun, 1 % of the span away,
            // read an angle 1.5 deg off. The design law's sensitivity, not the
            // inversion's.
            CHECK(d_bet < 4. * deg);
            CHECK(d_vu < 0.05);
            CHECK(d_vm < 0.02);
        }
    }
}

TEST_CASE("design.api_invalid")
{
    YAMS_NEEDS_BLADE_MODELS();
    auto psi = [](double) { return 0.6; };
    auto beta = [](double) { return -0.5; };
    // one of the two
    CHECK_THROWS_AS(yams::api::make_case(designed_impeller({}, std::nullopt)), std::invalid_argument);
    CHECK_THROWS_AS(yams::api::make_case(designed_impeller({psi, beta}, std::nullopt)), std::invalid_argument);
    // no work coefficient for a stator
    auto pb = designed_impeller({.work_coefficient = psi}, std::nullopt);
    pb.rows[0].rpm = 0.;
    CHECK_THROWS_AS(yams::api::make_case(pb), std::invalid_argument);
    // neither a metal angle nor a design
    pb.rows[0].design.reset();
    CHECK_THROWS_AS(yams::api::make_case(pb), std::invalid_argument);
    // a slip model without blades: refused before the run
    {
        auto none = designed_impeller({.work_coefficient = psi}, yams::api::Slip{});
        none.rows[0].blade_count = 0;
        CHECK_THROWS_AS(yams::api::make_case(none), std::invalid_argument);
    }
    // switch_to_direct with a slip that depends on the flow and no slip factor for
    // the design's flow: refused, where it would give the flow's angle as the metal's
    {
        auto sc = yams::api::make_case(designed_impeller({.work_coefficient = psi}, std::nullopt));
        sc.bld_info_lst[0].slip_flow = yams::tests::qiu_slip_flow(12., 80000.);
        CHECK_THROWS_AS(yams::switch_to_direct(sc), std::invalid_argument);
    }
    // Qiu's slip on the axis: none (U2 = 0), and no exception from the solver's loop
    CHECK(yams::tests::qiu_slip_flow(12., 80000.)(0., 0.3, 0., 0., 1., 0.) == 1.);
}
