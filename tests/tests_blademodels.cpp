#include "yams_doctest.h"
#include <meridionalapi.h>
#include "centrifugal_case.h"
#include "rotor37_case.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <format>
#include <iterator>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>

// The blade models' registry (blademodels.h) with models made here: yams carries
// none, a plugin gives them. These stand in for one.
namespace
{
    double stub_sigma(const yams_slip_input *in) { return 0.9 - 0.05 * in->l; }
    // sigma falling with the flow coefficient, per stream line
    double stub_sigma_flow(const yams_slip_input *in) { return 0.95 - 0.2 * in->phi2; }
    // sigma moving with the metal angle of the trailing edge and its slope
    double stub_sigma_angle(const yams_slip_input *in) { return 0.85 + 0.1 * std::sin(in->k2) + 0.03 * std::tanh(0.02 * in->dk_dm); }
    double stub_sigma_nan(const yams_slip_input *) { return std::nan(""); }
    // a model that has something to say over mid span, with the flow it was given
    int stub_warning(const yams_slip_input *in, char *text, int size)
    {
        if (!(in->l > 0.5))
            return 0;
        return std::snprintf(text, size_t(size), "span over 0.5 (phi2 %s, r2 %s)", in->phi2 > 0. ? "known" : "unknown", in->r2 > 0. ? "known" : "unknown");
    }
    // the same on every stream line
    int stub_warning_row(const yams_slip_input *in, char *text, int size) { return std::snprintf(text, size_t(size), "%.0f blades", in->z_exit); }
    // functions that break the contract: no end of text, an exception
    int stub_warning_unended(const yams_slip_input *, char *text, int)
    {
        text[0] = 'a', text[1] = 'b', text[2] = 'c';
        return 3;
    }
    int stub_warning_throws(const yams_slip_input *, char *, int) { throw std::runtime_error("no"); }
    // the input a designed row's model is asked with
    int stub_warning_turning(const yams_slip_input *in, char *text, int size)
    {
        return std::snprintf(text, size_t(size), "k2 %.6f dk_dm %.4f", in->k2, in->dk_dm);
    }
    int stub_deviation_warning(const yams_deviation_input *in, char *text, int size)
    {
        return in->solidity > 2. ? std::snprintf(text, size_t(size), "solidity %.1f over 2", in->solidity) : 0;
    }
    // the slip over the second half of the row's length, the incidence over the first
    double stub_late(const double *m, const double *, int n, int i, double)
    {
        const double t = 2. * (m[i] - m[0]) / (m[n - 1] - m[0]) - 1.;
        return t > 0. ? t : 0.;
    }
    double stub_early(const double *m, const double *, int n, int i, double)
    {
        const double t = 1. - 2. * (m[i] - m[0]) / (m[n - 1] - m[0]);
        return t > 0. ? t : 0.;
    }
    double stub_deviation(const yams_deviation_input *in) { return 2. + 0.1 * in->camber; }

    // Loss models: a coefficient growing with the span, keeping the last input it
    // was given; one with no answer; one that warns
    yams_loss_input last_loss_input{};
    // (its metal angles at the leading and trailing edges: the arrays do not outlive the call)
    std::array<double, 2> last_loss_k{};
    double stub_loss(const yams_loss_input *in)
    {
        last_loss_input = *in;
        last_loss_k = {in->k[0], in->k[in->n - 1]};
        return 0.05 + 0.1 * in->l;
    }
    double stub_loss_nan(const yams_loss_input *) { return std::nan(""); }
    // One whose two first answers are beyond any pressure, keeping the edges'
    // densities of the first flow it was asked of
    int wild_calls = 0;
    std::array<double, 2> wild_first_rho{};
    double stub_loss_wild(const yams_loss_input *in)
    {
        if (wild_calls++ == 0)
            wild_first_rho = {in->rho[0], in->rho[in->n - 1]};
        return wild_calls <= 2 ? 1e6 : 0.1;
    }
    int stub_loss_warning(const yams_loss_input *in, char *text, int size)
    {
        return std::snprintf(text, size_t(size), "%d points, clearance %.4f", in->n, in->tip_clearance);
    }

    // Models of spans without blades: loss and angular momentum left moving with
    // the span, keeping the last input; one with no answer
    yams_loss_input last_span_input{};
    std::array<double, 2> last_span_k{}, last_span_flow{};
    void stub_span(const yams_loss_input *in, yams_vaneless_output *out)
    {
        last_span_input = *in;
        last_span_k = {in->k[0], in->k[in->n - 1]};
        last_span_flow = {std::atan2(in->wu[0], in->vm[0]), std::atan2(in->wu[in->n - 1], in->vm[in->n - 1])};
        out->loss = 0.05 + 0.1 * in->l;
        out->swirl = 0.95 - 0.1 * in->l;
    }
    void stub_span_nan(const yams_loss_input *, yams_vaneless_output *out) { out->loss = 0.1, out->swirl = std::nan(""); }
    int stub_span_warning(const yams_loss_input *in, char *text, int size)
    {
        return std::snprintf(text, size_t(size), "%d points, %.0f blades", in->n, in->z_full);
    }

    void register_stubs()
    {
        static const yams_vaneless_model spans[] = {
            {"stub_span", stub_span, 0, nullptr},
            {"stub_span_mean", stub_span, YAMS_LOSS_MEAN_LINE, stub_span_warning},
            {"stub_span_nan", stub_span_nan, 0, nullptr},
        };
        static const yams_vaneless_models span_table = {YAMS_VANELESS_MODELS_ABI, spans, unsigned(std::size(spans)), nullptr};
        static const bool spans_done = (yams::blade_models::register_vaneless_models(span_table), true);
        (void)spans_done;
        static const yams_slip_model slip[] = {
            {"stub", stub_sigma, 0},
            {"stub_flow", stub_sigma_flow, YAMS_SLIP_FLOW},
            {"stub_impeller", stub_sigma, YAMS_SLIP_CENTRIFUGAL},
            {"stub_rotor", stub_sigma, YAMS_SLIP_ROTOR},
            {"stub_turning", stub_sigma, YAMS_SLIP_TURNING},
            {"stub_angle", stub_sigma_angle, YAMS_SLIP_TURNING},
            {"stub_nan", stub_sigma_nan, 0},
            {"stub_warns", stub_sigma, 0, stub_warning},
            {"stub_flow_warns", stub_sigma_flow, YAMS_SLIP_FLOW, stub_warning},
            {"stub_warns_row", stub_sigma, 0, stub_warning_row},
            {"stub_unended", stub_sigma, 0, stub_warning_unended},
            {"stub_throws", stub_sigma, 0, stub_warning_throws},
            {"stub_turning_warns", stub_sigma, YAMS_SLIP_TURNING, stub_warning_turning},
        };
        static const yams_weight_model late[] = {{"stub_late", stub_late}};
        static const yams_weight_model early[] = {{"stub_early", stub_early}};
        static const yams_deviation_model deviation[] = {{"stub_deviation", stub_deviation, stub_deviation_warning}};
        // (no default: the tests name their models, whatever plugin is loaded too)
        static const yams_loss_model loss[] = {
            {"stub_loss", stub_loss, 0, nullptr},
            {"stub_loss_mean", stub_loss, YAMS_LOSS_MEAN_LINE, nullptr},
            {"stub_loss_rotor", stub_loss, YAMS_LOSS_ROTOR, nullptr},
            {"stub_loss_impeller", stub_loss, YAMS_LOSS_CENTRIFUGAL, nullptr},
            {"stub_loss_nan", stub_loss_nan, 0, nullptr},
            {"stub_loss_wild", stub_loss_wild, YAMS_LOSS_MEAN_LINE, nullptr},
            {"stub_loss_warns", stub_loss, YAMS_LOSS_MEAN_LINE, stub_loss_warning},
        };
        static const yams_blade_models table = {YAMS_BLADE_MODELS_ABI, "stubs", "1", slip, std::size(slip), late, 1, early, 1, deviation, 1,
                                                nullptr, nullptr, nullptr, nullptr, loss, unsigned(std::size(loss)), nullptr};
        static const bool done = (yams::blade_models::register_models(table), true);
        (void)done;
    }

    yams::api::Problem impeller()
    {
        auto pb = yams::tests::centrifugal_problem();
        pb.rows[0].rpm = 80000.;
        pb.inlet.vm_mean = 85.;
        pb.options.compressible = false;
        return pb;
    }
}

TEST_CASE("blademodels.registry")
{
    namespace bm = yams::blade_models;
    register_stubs();
    REQUIRE(bm::loaded());
    CHECK(bm::slip("stub").sigma == &stub_sigma);
    CHECK(bm::slip("stub_flow").flags == unsigned(YAMS_SLIP_FLOW));
    CHECK(bm::slip_distribution("stub_late").weight == &stub_late);
    CHECK(bm::incidence("stub_early").weight == &stub_early);
    CHECK(bm::deviation("stub_deviation").deviation == &stub_deviation);
    // yams' own distribution: no function
    CHECK(bm::slip_distribution("linear").weight == nullptr);
    CHECK_THROWS_AS(bm::slip("nobody"), std::invalid_argument);
    CHECK_THROWS_AS(bm::slip_distribution("nobody"), std::invalid_argument);
    CHECK_THROWS_AS(bm::incidence("nobody"), std::invalid_argument);
    CHECK_THROWS_AS(bm::deviation("nobody"), std::invalid_argument);
    CHECK(bm::loss("stub_loss").loss == &stub_loss);
    CHECK(bm::loss("stub_loss_mean").flags == unsigned(YAMS_LOSS_MEAN_LINE));
    CHECK(std::ranges::count(bm::loss_names(), "stub_loss_nan") == 1);
    CHECK_THROWS_AS(bm::loss("nobody"), std::invalid_argument);
    // (the stubs give no default)
    CHECK_THROWS_AS(bm::loss(), std::invalid_argument);
    CHECK_THROWS_AS(bm::load("/nonexistent/blade_models.so"), std::runtime_error);
    // another interface version: refused
    yams_blade_models other{};
    other.abi = YAMS_BLADE_MODELS_ABI + 1;
    other.name = "other";
    CHECK_THROWS_AS(bm::register_models(other), std::runtime_error);
    // a model registered again replaces the one of the same name
    const auto count = bm::slip_names().size();
    static const yams_slip_model again[] = {{"stub_nan", stub_sigma_nan, YAMS_SLIP_ROTOR}};
    yams_blade_models t{};
    t.abi = YAMS_BLADE_MODELS_ABI;
    t.name = "again";
    t.slip = again;
    t.n_slip = 1;
    bm::register_models(t);
    CHECK(bm::slip_names().size() == count);
    CHECK(bm::slip("stub_nan").flags == unsigned(YAMS_SLIP_ROTOR));
}

// A slip model of the registry on the centrifugal impeller, in DIRECT mode
TEST_CASE("blademodels.slip_model")
{
    using namespace yams::api;
    register_stubs();
    for (const char *name : {"stub", "stub_flow"})
    {
        CAPTURE(name);
        auto pb = impeller();
        pb.rows[0].slip = Slip{.distribution = "linear", .model = name};
        const auto res = solve(pb);
        REQUIRE(res.status == Status::Converged);
        const auto &g = *res.solver_case.gi->g;
        const size_t nj = g.nCols();
        const auto [i_le, i_te] = res.rows[0];
        for (size_t j = 0; j < nj; j++)
        {
            CAPTURE(j);
            const auto &te = g(i_te, j);
            const double u = te.y * te.omg, l = te.l / g(i_te, nj - 1).l;
            const double sigma = std::string(name) == "stub" ? 0.9 - 0.05 * l : 0.95 - 0.2 * te.Vm / u;
            CHECK(te.Vu == doctest::Approx(sigma * u + te.Vm * std::tan(te.k)).epsilon(1e-4));
        }
    }
    // what make_case refuses, from the models' flags
    {
        auto pb = impeller();
        pb.rows[0].slip = Slip{.model = "nobody"};
        CHECK_THROWS_AS(make_case(pb), std::invalid_argument);
        pb.rows[0].slip = Slip{.distribution = "nobody", .model = "stub"};
        CHECK_THROWS_AS(make_case(pb), std::invalid_argument);
        pb.rows[0].slip = Slip{.distribution = "linear", .model = "stub_rotor"};
        CHECK_NOTHROW(make_case(pb));
        pb.rows[0].rpm = 0.;
        CHECK_THROWS_AS(make_case(pb), std::invalid_argument);
        // a model of centrifugal impellers on an axial rotor
        auto axial = yams::tests::rotor37();
        axial.rows[0].slip = Slip{.distribution = "linear", .model = "stub_impeller"};
        CHECK_THROWS_AS(make_case(axial), std::invalid_argument);
        axial.rows[0].slip = Slip{.distribution = "linear", .model = "stub"};
        CHECK_NOTHROW(make_case(axial));
        // outside a model's domain: at the first evaluation
        auto nan = impeller();
        nan.rows[0].slip = Slip{.distribution = "linear", .model = "stub_nan"};
        const auto sc = make_case(nan);
        REQUIRE(sc.bld_info_lst[0].slip);
        CHECK_THROWS_AS(sc.bld_info_lst[0].slip(0.5), std::invalid_argument);
    }
}

// What a model says of its input (yams_slip_model::warning) comes out in the
// result's warnings, once per row: in DIRECT mode and for a designed row
TEST_CASE("blademodels.warnings")
{
    using namespace yams::api;
    namespace bm = yams::blade_models;
    register_stubs();
    // the registry's side
    yams_slip_input in{};
    in.l = 0.25;
    CHECK(bm::slip("stub_warns").warn(in).empty());
    in.l = 0.75;
    CHECK(bm::slip("stub_warns").warn(in) == "span over 0.5 (phi2 unknown, r2 unknown)");
    CHECK(bm::slip("stub").warn(in).empty()); // a model without the function
    // a function that does not end its text, one that throws: harmless
    CHECK(bm::slip("stub_unended").warn(in) == "abc");
    CHECK(bm::slip("stub_throws").warn(in).empty());
    yams_deviation_input cascade{};
    cascade.solidity = 2.5;
    CHECK(bm::deviation("stub_deviation").warn(cascade) == "solidity 2.5 over 2");
    cascade.solidity = 1.;
    CHECK(bm::deviation("stub_deviation").warn(cascade).empty());

    auto said = [](const Result &res) {
        std::vector<std::string> w;
        for (const auto &s : res.warnings)
            if (s.find("slip model '") != std::string::npos)
                w.push_back(s);
        return w;
    };
    for (const char *name : {"stub_warns", "stub_flow_warns"})
    {
        CAPTURE(name);
        auto pb = impeller();
        pb.rows[0].slip = Slip{.distribution = "linear", .model = name};
        const auto res = solve(pb);
        REQUIRE(res.status == Status::Converged);
        const size_t nj = res.solver_case.gi->g->nCols();
        const auto w = said(res);
        REQUIRE(w.size() == 1);
        INFO(w[0]);
        // the stream lines over mid span, the first of them, the solved flow given
        size_t over = 0, first = nj;
        const auto &g = *res.solver_case.gi->g;
        for (size_t j = 0; j < nj; j++)
            if (g(res.rows[0].i_te, j).l / g(res.rows[0].i_te, nj - 1).l > 0.5)
            {
                over++;
                first = std::min(first, j);
            }
        CHECK(w[0] == std::format("blade row {}, slip model '{}', {} of {} stream line(s), stream line {}: span over 0.5 (phi2 known, r2 known)",
                                  pb.rows[0].name, name, over, nj, first));
        // the same sentence on every stream line: said for the row
        pb.rows[0].slip->model = "stub_warns_row";
        const auto row = said(solve(pb));
        REQUIRE(row.size() == 1);
        CHECK(row[0] == std::format("blade row {}, slip model 'stub_warns_row': {} blades", pb.rows[0].name, pb.rows[0].blade_count));
        // a model without the function: nothing
        pb.rows[0].slip->model = "stub";
        CHECK(said(solve(pb)).empty());
        // a designed row: said once, by the inversion
        auto design = impeller();
        design.rows[0].metal_angle = nullptr;
        design.rows[0].design = Design{.work_coefficient = [](double l) { return 0.7 - 0.05 * l; }};
        design.rows[0].slip = Slip{.distribution = "linear", .model = name};
        const auto res_design = solve(design);
        REQUIRE(res_design.status == Status::Converged);
        const auto wd = said(res_design);
        REQUIRE(wd.size() == 1);
        CHECK(wd[0].ends_with("span over 0.5 (phi2 known, r2 known)"));
    }
    // a designed row and a model taking the metal angle's slope: asked with the
    // angle found and its slope as DIRECT reads them, per stream line
    {
        auto design = impeller();
        design.rows[0].metal_angle = nullptr;
        design.rows[0].design = Design{.work_coefficient = [](double l) { return 0.7 - 0.05 * l; }};
        design.rows[0].slip = Slip{.distribution = "linear", .model = "stub_turning_warns"};
        const auto res = solve(design);
        REQUIRE(res.status == Status::Converged);
        const auto w = said(res);
        REQUIRE(w.size() == 1);
        INFO(w[0]);
        const auto &g = *res.solver_case.gi->g;
        const size_t nj = g.nCols(), i2 = res.rows[0].i_te;
        // (the grid carries the angle found: switch_to_direct)
        const auto &te = g(i2, 0), &b = g(i2 - 1, 0);
        CHECK(w[0] == std::format("blade row {}, slip model 'stub_turning_warns', {} of {} stream line(s), stream line 0: k2 {:.6f} dk_dm {:.4f}",
                                  design.rows[0].name, nj, nj, te.k, (te.k - b.k) / (te.m - b.m)));
    }
}

// A slip distribution and an incidence blending of the registry: the slip's angle
// over the second half of the row only, the incidence over the first
TEST_CASE("blademodels.weights")
{
    using namespace yams::api;
    register_stubs();
    auto pb = impeller();
    auto sigma = [](double l) { return 0.9 - 0.05 * l; };
    pb.rows[0].slip = Slip{.factor = sigma, .distribution = "linear"};
    const auto lin = solve(pb);
    pb.rows[0].slip = Slip{.factor = sigma, .distribution = "stub_late"};
    pb.options.incidence_blending = "stub_early";
    const auto res = solve(pb);
    REQUIRE(lin.status == Status::Converged);
    REQUIRE(res.status == Status::Converged);
    const auto &bld = res.solver_case.bld_info_lst[0];
    CHECK(bld.slip_pitch == doctest::Approx(2. * std::numbers::pi / 12.));
    CHECK(bld.incidence_pitch == doctest::Approx(2. * std::numbers::pi / 12.));
    CHECK(!lin.solver_case.bld_info_lst[0].slip_distribution);
    CHECK(lin.solver_case.bld_info_lst[0].slip_pitch == 0.);
    const auto &g = *res.solver_case.gi->g, &gl = *lin.solver_case.gi->g;
    const size_t nj = g.nCols();
    const auto [i_le, i_te] = res.rows[0];
    for (size_t j = 0; j < nj; j++)
    {
        CAPTURE(j);
        const auto &le = g(i_le, j), &te = g(i_te, j);
        // the same exit as with the linear distribution
        CHECK(te.Vu == doctest::Approx(sigma(te.l / g(i_te, nj - 1).l) * te.y * te.omg + te.Vm * std::tan(te.k)).epsilon(1e-4));
        CHECK(te.H - g(i_le - 1, j).H == doctest::Approx(gl(i_te, j).H - gl(i_le - 1, j).H).epsilon(2e-2));
        const double incidence = le.bet - le.k, slip = te.bet - te.k;
        for (size_t i = i_le + 1; i < i_te; i++)
        {
            CAPTURE(i);
            const double t = (g(i, j).m - le.m) / (te.m - le.m);
            const double expected = std::max(0., 1. - 2. * t) * incidence + std::max(0., 2. * t - 1.) * slip;
            // (within the convergence: the angles are the moved stream line's)
            CHECK(g(i, j).bet - g(i, j).k == doctest::Approx(expected).epsilon(2e-3));
            CHECK(yams::slip_weight(g, bld, int(i), int(j)) == doctest::Approx(std::max(0., 2. * t - 1.)));
            CHECK(yams::incidence_weight(g, bld, int(i), int(j)) == doctest::Approx(std::max(0., 1. - 2. * t)));
        }
    }

    // a designed row: the metal angle undoes the model's slip and its distribution
    auto design = impeller();
    design.rows[0].metal_angle = nullptr;
    design.rows[0].design = Design{.work_coefficient = [](double l) { return 0.7 - 0.05 * l; }};
    design.rows[0].slip = Slip{.distribution = "stub_late", .model = "stub_flow"};
    const auto res_design = solve(design);
    REQUIRE(res_design.status == Status::Converged);
    auto direct = design;
    direct.rows[0].design.reset();
    direct.rows[0].metal_angle = res_design.metal_angles[0];
    const auto res_direct = solve(direct);
    REQUIRE(res_direct.status == Status::Converged);
    const auto &gd = *res_direct.solver_case.gi->g, &gr = *res_design.solver_case.gi->g;
    for (size_t j = 0; j < nj; j++)
    {
        CAPTURE(j);
        CHECK(gd(i_te, j).H - gd(i_le - 1, j).H == doctest::Approx(gr(i_te, j).H - gr(i_le - 1, j).H).epsilon(3e-3));
    }
    // a model that takes the metal angle's slope: designed with the linear distribution only
    design.rows[0].slip = Slip{.distribution = "stub_late", .model = "stub_turning"};
    CHECK_THROWS_AS(make_case(design), std::invalid_argument);
    design.rows[0].slip = Slip{.distribution = "linear", .model = "stub_turning"};
    CHECK_NOTHROW(make_case(design));
}

// A deviation model of the registry on Rotor 37 (BladeInfo::compute_dev)
TEST_CASE("blademodels.deviation")
{
    register_stubs();
    auto sc = yams::api::make_case(yams::tests::rotor37());
    auto &bld = sc.bld_info_lst.front();
    bld.compute_dev = true;
    bld.deviation_model = yams::blade_models::deviation("stub_deviation").deviation;
    yams::curvature_solver(sc);
    REQUIRE(sc.converged);
    const auto &g = *sc.gi->g;
    const auto deg = std::numbers::pi / 180.;
    for (size_t j = 0; j < g.nCols(); j++)
    {
        CAPTURE(j);
        const auto &le = g(bld.i1, j), &te = g(bld.i2, j);
        // Rotor 37's angles are negative: the flow less turned than the blade, by
        // 2 deg + a tenth of the camber
        const double camber = std::abs(le.k - te.k) / deg;
        CHECK(te.k - te.bet == doctest::Approx((2. + 0.1 * camber) * deg).epsilon(2e-2));
    }
}

// The loss of a row (yams::api::Loss): a given coefficient, and a model of the
// registry asked of the flow at each iteration
TEST_CASE("blademodels.loss")
{
    using namespace yams::api;
    register_stubs();
    // the trailing edge's total pressure over the one without loss, against the
    // coefficient's definition: 1 - w (pt1_rel - p1) / pt1_rel
    auto check = [](const Result &res, auto &&coefficient)
    {
        const auto &g = *res.solver_case.gi->g;
        const size_t nj = g.nCols();
        const auto [i_le, i_te] = res.rows[0];
        REQUIRE(res.loss_coefficients.size() == 1);
        REQUIRE(res.loss_coefficients[0].size() == nj);
        for (size_t j = 0; j < nj; j++)
        {
            CAPTURE(j);
            const auto &le = g(i_le, j), &te = g(i_te, j);
            const double w = coefficient(te.l / g(i_te, nj - 1).l);
            CHECK(res.loss_coefficients[0][j] == doctest::Approx(w).epsilon(1e-6));
            const double wu = le.Vu - le.omg * le.y, ex = le.ga / (le.ga - 1.);
            const double ptr = le.Ps * std::pow(1. + (le.Vm * le.Vm + wu * wu) / (2. * le.Cp * le.Ts), ex);
            const double ideal = le.Pt * std::pow(te.Tt / le.Tt, ex);
            CHECK(1. - te.Pt / ideal == doctest::Approx(w * (ptr - le.Ps) / ptr).epsilon(1e-3));
            // the same from the static states alone (compressible): the relative
            // total pressure at the trailing edge against the one the rothalpy
            // gives without loss
            if (res.solver_case.gi->rho_cst)
                continue;
            auto relative = [](const auto &p)
            {
                const double wu = p.Vu - p.omg * p.y, ttr = p.Ts + (p.Vm * p.Vm + wu * wu) / (2. * p.Cp);
                return std::pair{ttr, p.Ps * std::pow(ttr / p.Ts, p.ga / (p.ga - 1.))};
            };
            const auto [tt1, pt1] = relative(le);
            const auto [tt2, pt2] = relative(te);
            CHECK(1. - pt2 / (pt1 * std::pow(tt2 / tt1, ex)) == doctest::Approx(w * (pt1 - le.Ps) / pt1).epsilon(2e-3));
        }
    };
    double pt_free{};
    {
        const auto res = solve(impeller());
        REQUIRE(res.status == Status::Converged);
        CHECK(res.loss_coefficients.size() == 1);
        CHECK(res.loss_coefficients[0].empty());
        pt_free = (*res.solver_case.gi->g)(res.rows[0].i_te, 5).Pt;
    }
    // given, incompressible and compressible
    for (bool compressible : {false, true})
    {
        CAPTURE(compressible);
        auto pb = impeller();
        pb.options.compressible = compressible;
        if (compressible)
        {
            // (at half speed: compressible, the template at 80 000 rpm without
            // slip does not converge, with or without loss)
            pb.rows[0].rpm = 40000.;
            pb.inlet.vm_mean = 42.5;
        }
        pb.rows[0].loss = Loss{.coefficient = [](double l) { return 0.1 + 0.2 * l; }};
        const auto res = solve(pb);
        REQUIRE(res.status == Status::Converged);
        check(res, [](double l) { return 0.1 + 0.2 * l; });
        if (!compressible)
            CHECK((*res.solver_case.gi->g)(res.rows[0].i_te, 5).Pt < pt_free);
    }
    // a model, per stream line: its coefficient of the solved flow, and what it
    // was given
    {
        auto pb = impeller();
        pb.rows[0].splitter_count = 12;
        pb.rows[0].splitter_length = 0.5;
        pb.rows[0].loss = Loss{.model = "stub_loss", .tip_clearance = 3e-4, .roughness = 2e-6,
                               .leading_edge_thickness = 4e-4, .trailing_edge_thickness = 5e-4, .max_thickness = 1e-3,
                               .max_camber_position = 0.4, .shape_factor = 0.7, .viscosity = 1.7e-5};
        const auto res = solve(pb);
        REQUIRE(res.status == Status::Converged);
        check(res, [](double l) { return 0.05 + 0.1 * l; });
        CHECK(res.warnings.empty());
        const auto &g = *res.solver_case.gi->g;
        const size_t nj = g.nCols();
        const auto [i_le, i_te] = res.rows[0];
        // (the last stream line asked, the shroud's, once the run is solved)
        const auto &in = last_loss_input;
        CHECK(in.n == int(i_te - i_le + 1));
        CHECK(in.l == doctest::Approx(1.));
        CHECK(in.omega == doctest::Approx(80000. * std::numbers::pi / 30.));
        CHECK(in.gamma == doctest::Approx(g(i_le, 0).ga));
        CHECK(in.r_gas == doctest::Approx(res.solver_case.gi->R));
        CHECK(in.mass_flow == doctest::Approx(res.solver_case.inlet.Mf));
        CHECK(in.hub_r1 == doctest::Approx(g(i_le, 0).y));
        CHECK(in.shroud_r1 == doctest::Approx(g(i_le, nj - 1).y));
        CHECK(in.hub_vm1 == doctest::Approx(g(i_le, 0).Vm));
        CHECK(in.shroud_wu1 == doctest::Approx(g(i_le, nj - 1).Vu - in.omega * g(i_le, nj - 1).y));
        CHECK(in.hub_k1 == doctest::Approx(g(i_le, 0).k));
        CHECK(in.z_full == 12.);
        CHECK(in.z_splitter == 12.);
        CHECK(in.z_effective == doctest::Approx(18.));
        CHECK(in.tip_clearance == 3e-4);
        CHECK(in.roughness == 2e-6);
        CHECK(in.throat_width == 0.);
        CHECK(in.throat_m == 0.);
        CHECK(in.throat_area == 0.);
        CHECK(in.le_thickness == 4e-4);
        CHECK(in.te_thickness == 5e-4);
        CHECK(in.max_thickness == 1e-3);
        CHECK(in.max_camber_position == 0.4);
        CHECK(in.shape_factor == 0.7);
        CHECK(in.viscosity == 1.7e-5);
    }
    // the throat: its width on the stream line, where it is, and the row's area
    {
        auto pb = impeller();
        pb.rows[0].loss = Loss{.model = "stub_loss", .throat_width = [](double l) { return 4e-3 + 2e-3 * l; }};
        auto res = solve(pb);
        REQUIRE(res.status == Status::Converged);
        const auto &g = *res.solver_case.gi->g;
        const size_t nj = g.nCols();
        const auto [i_le, i_te] = res.rows[0];
        // (the shroud's stream line) at the leading edge when its place is not given
        CHECK(last_loss_input.throat_width == doctest::Approx(6e-3));
        CHECK(last_loss_input.throat_m == doctest::Approx(g(i_le, nj - 1).m));
        // blades x the widths across the leading edge, normal to the stream lines
        {
            double area = 0.;
            for (size_t j = 0; j + 1 < nj; j++)
            {
                auto width = [&](size_t jj) { return 4e-3 + 2e-3 * g(i_te, jj).l / g(i_te, nj - 1).l; };
                auto tangent = [&](size_t jj)
                {
                    const double dx = g(i_le + 1, jj).x - g(i_le, jj).x, dy = g(i_le + 1, jj).y - g(i_le, jj).y, d = std::hypot(dx, dy);
                    return std::array{dx / d, dy / d};
                };
                const auto ta = tangent(j), tb = tangent(j + 1);
                const double tx = 0.5 * (ta[0] + tb[0]), ty = 0.5 * (ta[1] + tb[1]);
                const double dx = g(i_le, j + 1).x - g(i_le, j).x, dy = g(i_le, j + 1).y - g(i_le, j).y;
                area += 0.5 * (width(j) + width(j + 1)) * std::abs(dx * ty - dy * tx) / std::hypot(tx, ty);
            }
            CHECK(last_loss_input.throat_area == doctest::Approx(12. * area).epsilon(1e-9));
            // (about the mean width times the leading edge's length: the stations are close to normal there)
            const double length = g(i_le, nj - 1).l;
            CHECK(last_loss_input.throat_area == doctest::Approx(12. * 5e-3 * length).epsilon(0.1));
        }
        // further in the row
        pb.rows[0].loss->throat_position = [](double l) { return 0.2 + 0.1 * l; };
        res = solve(pb);
        REQUIRE(res.status == Status::Converged);
        {
            const auto &g2 = *res.solver_case.gi->g;
            const double m1 = g2(i_le, nj - 1).m, m2 = g2(i_te, nj - 1).m;
            CHECK(last_loss_input.throat_m == doctest::Approx(m1 + 0.3 * (m2 - m1)));
            CHECK(last_loss_input.throat_area > 0.);
        }
    }
    // a designed row: no metal angle yet, the model is given those its design
    // returns (the flow's at the leading edge, less the slip's share after),
    // without slip, with a model of the flow, and with one that takes the metal
    // angle it sets (found with it)
    for (const char *slip_model : {"", "stub_flow", "stub_angle"})
    {
        const std::string slip_name = slip_model;
        CAPTURE(slip_name);
        const bool slip = !slip_name.empty();
        auto pb = impeller();
        pb.rows[0].metal_angle = nullptr;
        pb.rows[0].design = Design{.work_coefficient = [](double l) { return 0.7 - 0.05 * l; }};
        if (slip)
            pb.rows[0].slip = Slip{.distribution = slip_name == "stub_angle" ? "linear" : "stub_late", .model = slip_model};
        pb.rows[0].loss = Loss{.model = "stub_loss"};
        last_loss_k = {};
        last_loss_input = {};
        const auto res = solve(pb);
        REQUIRE(res.status == Status::Converged);
        check(res, [](double l) { return 0.05 + 0.1 * l; });
        // (the last stream line asked, the shroud's; the case is now DIRECT,
        // with the metal angles of the design)
        const auto &g = *res.solver_case.gi->g;
        const auto [i_le, i_te] = res.rows[0];
        const auto &le = g(i_le, g.nCols() - 1), &te = g(i_te, g.nCols() - 1);
        CHECK(le.k < -0.5); // against the rotation, as the relative flow
        CHECK(last_loss_k[0] == doctest::Approx(le.k).epsilon(1e-4));
        CHECK(last_loss_k[1] == doctest::Approx(te.k).epsilon(2e-3));
        // (with the slip the blade is less backswept than the flow)
        if (slip)
            CHECK(std::abs(te.k - te.bet) > 0.02);
        else
            CHECK(te.k == doctest::Approx(te.bet).epsilon(1e-9));
    }
    // a loss the solver cannot take whole: it says so
    {
        auto pb = impeller();
        pb.rows[0].loss = Loss{.coefficient = [](double) { return 40.; }};
        const auto res = solve(pb);
        auto limit = [](const std::string &w) { return w.find("is not applied whole") != std::string::npos; };
        CHECK(std::ranges::any_of(res.warnings, limit));
        // (and not of a loss it takes)
        pb.rows[0].loss = Loss{.coefficient = [](double) { return 0.3; }};
        CHECK(std::ranges::none_of(solve(pb).warnings, limit));
    }
    // a mean line model: the middle stream line's coefficient on all
    {
        auto pb = impeller();
        pb.rows[0].loss = Loss{.model = "stub_loss_mean"};
        const auto res = solve(pb);
        REQUIRE(res.status == Status::Converged);
        const auto &g = *res.solver_case.gi->g;
        const size_t nj = g.nCols(), i_te = res.rows[0].i_te;
        const double l_mid = g(i_te, nj / 2).l / g(i_te, nj - 1).l;
        check(res, [l_mid](double) { return 0.05 + 0.1 * l_mid; });
    }
    // what a model says, once for the row (a mean line model: one stream line asked)
    {
        auto pb = impeller();
        pb.rows[0].loss = Loss{.model = "stub_loss_warns", .tip_clearance = 2e-4};
        const auto res = solve(pb);
        REQUIRE(res.status == Status::Converged);
        REQUIRE(res.warnings.size() == 1);
        const auto [i_le, i_te] = res.rows[0];
        CHECK(res.warnings[0] == std::format("blade row Impeller, loss model 'stub_loss_warns': {} points, clearance 0.0002", i_te - i_le + 1));
    }
    // a model without answer: no loss, and the result says so
    {
        auto pb = impeller();
        pb.rows[0].loss = Loss{.model = "stub_loss_nan"};
        const auto res = solve(pb);
        REQUIRE(res.status == Status::Converged);
        check(res, [](double) { return 0.; });
        REQUIRE(res.warnings.size() == 1);
        CHECK(res.warnings[0].find("loss model 'stub_loss_nan'") != std::string::npos);
        CHECK(res.warnings[0].find("outside the model's domain") != std::string::npos);
    }
    // a model is not asked of the initial flow, nor of the first iteration's,
    // made with the initial density; and an answer beyond any pressure moves
    // the coefficient by a share of the total pressure at a time, no more: the
    // run goes on, to what the model answers of the solved flow, as if that
    // coefficient had been given
    {
        auto pb = impeller();
        pb.options.compressible = true;
        pb.rows[0].loss = Loss{.coefficient = [](double) { return 0.1; }};
        const auto given = solve(pb);
        pb.rows[0].loss = Loss{.model = "stub_loss_wild"};
        wild_calls = 0;
        const auto res = solve(pb);
        CHECK(wild_calls > 3);
        // (the impeller compresses: the first flow asked has its density)
        CHECK(wild_first_rho[1] > 1.2 * wild_first_rho[0]);
        CHECK(given.status != Status::Diverged);
        CHECK(res.status == given.status);
        REQUIRE(res.loss_coefficients.size() == 1);
        for (double w : res.loss_coefficients[0])
            CHECK(w == doctest::Approx(0.1).epsilon(1e-3));
        const auto &g = *res.solver_case.gi->g, &g0 = *given.solver_case.gi->g;
        const size_t i_te = res.rows[0].i_te;
        for (size_t j = 0; j < g.nCols(); j++)
        {
            CHECK(g(i_te, j).Pt == doctest::Approx(g0(i_te, j).Pt).epsilon(1e-3));
            CHECK(g(i_te, j).Vm == doctest::Approx(g0(i_te, j).Vm).epsilon(1e-2));
        }
        // the step and the start are the case's
        CHECK(res.solver_case.loss_start == 2);
        CHECK(res.solver_case.loss_step == doctest::Approx(0.1));
        // the step itself, on the solved case: two answers beyond any pressure
        // move the coefficient by a tenth of the leading edge's relative total
        // pressure each
        {
            auto sc = res.solver_case;
            const auto &le = g(res.rows[0].i_le, g.nCols() / 2);
            const double wu = le.Vu - le.omg * le.y;
            const double ptr = le.Ps * std::pow(1. + (le.Vm * le.Vm + wu * wu) / (2. * le.Cp * le.Ts), le.ga / (le.ga - 1.));
            wild_calls = 0;
            for (int it = 1; it <= 2; it++)
            {
                const double before = sc.loss_held[0][0];
                yams::hold_losses(sc);
                CHECK((sc.loss_held[0][0] - before) * (ptr - le.Ps) / ptr == doctest::Approx(0.1).epsilon(1e-9));
                CHECK(double(sc.loss_change) == doctest::Approx(sc.loss_held[0][0] - before).epsilon(1e-12));
            }
            // and no further than the whole of it, however long the answer stays
            for (int it = 0; it < 40; it++)
                wild_calls = 0, yams::hold_losses(sc);
            CHECK(sc.loss_held[0][0] * (ptr - le.Ps) / ptr == doctest::Approx(1.).epsilon(1e-6));
            CHECK(double(sc.loss_change) < 1e-4);
        }
    }
    // what make_case refuses
    {
        auto pb = impeller();
        pb.rows[0].loss = Loss{.model = "nobody"};
        CHECK_THROWS_AS(make_case(pb), std::invalid_argument);
        pb.rows[0].loss = Loss{}; // (the stubs give no default model)
        CHECK_THROWS_AS(make_case(pb), std::invalid_argument);
        pb.rows[0].loss = Loss{.coefficient = [](double l) { return 0.1 - 0.2 * l; }};
        CHECK_THROWS_AS(make_case(pb), std::invalid_argument);
        pb.rows[0].loss = Loss{.model = "stub_loss", .tip_clearance = -1e-4};
        CHECK_THROWS_AS(make_case(pb), std::invalid_argument);
        pb.rows[0].loss = Loss{.model = "stub_loss", .throat_width = [](double l) { return 1e-3 * (0.5 - l); }};
        CHECK_THROWS_AS(make_case(pb), std::invalid_argument);
        pb.rows[0].loss = Loss{.model = "stub_loss", .throat_position = [](double) { return 0.1; }};
        CHECK_THROWS_AS(make_case(pb), std::invalid_argument);
        pb.rows[0].loss = Loss{.model = "stub_loss", .throat_width = [](double) { return 1e-3; }, .throat_position = [](double) { return 1.1; }};
        CHECK_THROWS_AS(make_case(pb), std::invalid_argument);
        pb.rows[0].loss = Loss{.model = "stub_loss"};
        pb.rows[0].blade_count = 0;
        CHECK_THROWS_AS(make_case(pb), std::invalid_argument);
        pb.rows[0].blade_count = 12;
        pb.rows[0].loss = Loss{.model = "stub_loss_rotor"};
        CHECK_NOTHROW(make_case(pb));
        pb.rows[0].rpm = 0.;
        CHECK_THROWS_AS(make_case(pb), std::invalid_argument);
        auto axial = yams::tests::rotor37();
        axial.rows[0].loss = Loss{.model = "stub_loss_impeller"};
        CHECK_THROWS_AS(make_case(axial), std::invalid_argument);
        axial.rows[0].loss = Loss{.model = "stub_loss"};
        CHECK_NOTHROW(make_case(axial));
    }
}

// A span of the channel without blades (BladeRow::vaneless): the flow keeps its
// angular momentum but for what the span's loss takes of it
TEST_CASE("blademodels.vaneless")
{
    using namespace yams::api;
    namespace bm = yams::blade_models;
    register_stubs();
    CHECK(std::ranges::count(bm::vaneless_names(), "stub_span") == 1);
    CHECK(bm::vaneless("stub_span_mean").flags == YAMS_LOSS_MEAN_LINE);
    CHECK_THROWS_AS(bm::vaneless("no such span"), std::invalid_argument);
    CHECK_THROWS_AS(bm::vaneless(), std::invalid_argument); // no default
    {
        static const yams_vaneless_models other = {YAMS_VANELESS_MODELS_ABI + 1, nullptr, 0, nullptr};
        CHECK_THROWS_AS(bm::register_vaneless_models(other), std::runtime_error);
    }

    using yams::tests::centrifugal_r2;
    const double r3 = 1.1 * centrifugal_r2, r4 = 1.4 * centrifugal_r2;
    auto stage = [&](std::optional<Loss> loss)
    {
        auto pb = impeller();
        pb.rows.push_back({
            .name = "Span",
            .le_trace = Curve2d{{{0.035, r3}, {0.030, r3}}, {0., 0., 1., 1.}, 1},
            .te_trace = Curve2d{{{0.035, r4}, {0.030, r4}}, {0., 0., 1., 1.}, 1},
        });
        pb.rows[1].vaneless = true;
        pb.rows[1].loss = std::move(loss);
        return pb;
    };
    // what a solved span did, against the loss coefficients and the angular
    // momentum it was to leave, of the relative span
    auto check = [](const Result &res, auto &&coefficient, auto &&left)
    {
        const auto &g = *res.solver_case.gi->g;
        const size_t nj = g.nCols();
        const auto [i_le, i_te] = res.rows[1];
        REQUIRE(i_te > i_le + 1);
        for (size_t j = 0; j < nj; j++)
        {
            CAPTURE(j);
            const auto &le = g(i_le, j), &te = g(i_te, j);
            const double l = te.l / g(i_te, nj - 1).l, w = coefficient(l), s = left(l);
            CHECK(te.y * te.Vu == doctest::Approx(s * le.y * le.Vu).epsilon(1e-5));
            // what is taken sets in linearly, and nothing more behind the span
            for (size_t i = i_le; i <= i_te; i++)
            {
                const double share = (g(i, j).m - le.m) / (te.m - le.m);
                CHECK(g(i, j).y * g(i, j).Vu == doctest::Approx((1. - (1. - s) * share) * le.y * le.Vu).epsilon(1e-5));
            }
            const auto &out = g(g.nRows() - 1, j);
            CHECK(out.y * out.Vu == doctest::Approx(te.y * te.Vu).epsilon(1e-5));
            // no work: the total temperature stays, the total pressure loses the
            // coefficient's share of the start's dynamic pressure
            CHECK(te.Tt == doctest::Approx(le.Tt).epsilon(1e-5));
            const double pt = le.Ps * std::pow(1. + (le.Vm * le.Vm + le.Vu * le.Vu) / (2. * le.Cp * le.Ts), le.ga / (le.ga - 1.));
            CHECK(1. - te.Pt / le.Pt == doctest::Approx(w * (pt - le.Ps) / pt).epsilon(1e-3).scale(1e-9));
        }
    };
    auto none = [](double) { return 0.; };
    auto all = [](double) { return 1.; };

    // without loss: as the channel without the row
    {
        const auto res = solve(stage(std::nullopt));
        REQUIRE(res.status == Status::Converged);
        check(res, none, all);
        REQUIRE(res.swirl_left.size() == 2);
        CHECK(res.swirl_left[1].empty());
        CHECK(res.loss_coefficients[1].empty());
        CHECK(res.metal_angles[1] == nullptr);
        const auto free = solve(impeller());
        REQUIRE(free.status == Status::Converged);
        const auto &g = *res.solver_case.gi->g, &g0 = *free.solver_case.gi->g;
        const size_t j = g.nCols() / 2;
        CHECK(g(g.nRows() - 1, j).Ps == doctest::Approx(g0(g0.nRows() - 1, j).Ps).epsilon(1e-3));
    }
    // given: a loss alone, then with the angular momentum it leaves
    {
        const auto res = solve(stage(Loss{.coefficient = [](double) { return 0.1; }}));
        REQUIRE(res.status == Status::Converged);
        check(res, [](double) { return 0.1; }, all);
        CHECK(res.swirl_left[1].empty());
    }
    {
        auto w = [](double l) { return 0.08 + 0.04 * l; };
        auto s = [](double l) { return 0.9 - 0.05 * l; };
        const auto res = solve(stage(Loss{.coefficient = w, .swirl = s}));
        REQUIRE(res.status == Status::Converged);
        check(res, w, s);
        const size_t nj = res.solver_case.gi->g->nCols();
        REQUIRE(res.swirl_left[1].size() == nj);
        CHECK(res.swirl_left[1][0] == doctest::Approx(0.9));
        CHECK(res.swirl_left[1][nj - 1] == doctest::Approx(0.85));
        CHECK(res.swirl_left[0].empty());
        // less angular momentum left than by the loss alone
        const auto kept = solve(stage(Loss{.coefficient = w}));
        const auto &g = *res.solver_case.gi->g, &g1 = *kept.solver_case.gi->g;
        const size_t i = res.rows[1].i_te, j = nj / 2;
        CHECK(std::abs(g(i, j).Vu) < std::abs(g1(i, j).Vu));
    }
    // angular momentum taken without loss: the coefficient given as none
    {
        auto s = [](double) { return 0.9; };
        const auto res = solve(stage(Loss{.coefficient = none, .swirl = s}));
        REQUIRE(res.status == Status::Converged);
        check(res, none, s);
    }
    // a span's model on a row that is not one (a case made by hand): not asked
    {
        auto sc = make_case(stage(Loss{.model = "stub_span"}));
        auto &bld = sc.bld_info_lst[1];
        REQUIRE(bld.has_vaneless_model());
        CHECK(bld.has_loss());
        bld.mode = yams::MeridionalBladeMode::DIRECT;
        CHECK(!bld.has_vaneless_model());
        CHECK(!bld.has_loss());
        yams::hold_losses(sc);
        CHECK(sc.swirl_held[1].empty());
        CHECK(sc.loss_held[1].empty());
    }
    // the radial equilibrium along a span (eq_vu_vaneless): the walls' meridional
    // force is the dissipation's and the angular momentum's together
    {
        yams::MeridionalGrid<double> g(1, 1);
        auto &p = g(0, 0);
        p.Vm = 60., p.Vu = 130., p.y = 0.1, p.sgp = 0.4, p.cgp = std::sqrt(1. - 0.16), p.Ts = 320.;
        p.ds_dm = 35.;
        const double v2 = p.Vm * p.Vm + p.Vu * p.Vu, sin2 = p.Vu * p.Vu / v2;
        auto gap = [&] { return yams::eq_vu_vaneless(g, 0, 0, 0, 0., 0.) - yams::eq_vu(g, 0, 0, 0, 0., 0.); };
        // no angular momentum taken: the whole of T ds/dm, where a force along -V
        // has cos^2(beta) of it
        p.drVu_dm = 0.;
        CHECK(gap() == doctest::Approx(p.sgp * sin2 * p.Ts * p.ds_dm).epsilon(1e-12));
        // what a force along -V takes of it: the same equation
        p.drVu_dm = -p.y * p.Vu * p.Ts * p.ds_dm / v2;
        CHECK(gap() == doctest::Approx(0.).scale(p.Ts * p.ds_dm));
        // along a station normal to the stream lines: nothing of it
        p.sgp = 0., p.drVu_dm = -3.;
        CHECK(gap() == 0.);
    }
    // a model, per stream line: given the span as a loss model is a row, without blades
    {
        last_span_input = {};
        const auto res = solve(stage(Loss{.model = "stub_span", .roughness = 2e-6, .viscosity = 1.7e-5}));
        REQUIRE(res.status == Status::Converged);
        check(res, [](double l) { return 0.05 + 0.1 * l; }, [](double l) { return 0.95 - 0.1 * l; });
        const auto [i_le, i_te] = res.rows[1];
        CHECK(last_span_input.n == int(i_te - i_le + 1));
        CHECK(last_span_input.omega == 0.);
        CHECK(last_span_input.z_full == 0.);
        CHECK(last_span_input.z_effective == 0.);
        CHECK(last_span_input.throat_area == 0.);
        CHECK(last_span_input.roughness == 2e-6);
        CHECK(last_span_input.viscosity == 1.7e-5);
        CHECK(last_span_input.l == doctest::Approx(1.));
        // no blade: the angles are the flow's
        CHECK(last_span_k[0] == doctest::Approx(last_span_flow[0]));
        CHECK(last_span_k[1] == doctest::Approx(last_span_flow[1]));
        CHECK(last_span_input.shroud_k1 == doctest::Approx(std::atan2(last_span_input.shroud_wu1, last_span_input.shroud_vm1)));
        CHECK(std::ranges::none_of(res.warnings, [](const std::string &w) { return w.contains("Span"); }));
    }
    // a mean line model: the middle stream line's on all, and what it says
    {
        const auto res = solve(stage(Loss{.model = "stub_span_mean"}));
        REQUIRE(res.status == Status::Converged);
        const auto &g = *res.solver_case.gi->g;
        const size_t nj = g.nCols(), i_te = res.rows[1].i_te;
        const double l = g(i_te, nj / 2).l / g(i_te, nj - 1).l;
        check(res, [l](double) { return 0.05 + 0.1 * l; }, [l](double) { return 0.95 - 0.1 * l; });
        const auto [i_le, i_te2] = res.rows[1];
        const std::string said = std::format("blade row Span, vaneless span model 'stub_span_mean': {} points, 0 blades", i_te2 - i_le + 1);
        CHECK(std::ranges::count(res.warnings, said) == 1);
    }
    // a model without answer: nothing taken, and said
    {
        const auto res = solve(stage(Loss{.model = "stub_span_nan"}));
        REQUIRE(res.status == Status::Converged);
        check(res, none, all);
        CHECK(std::ranges::count_if(res.warnings, [](const std::string &w)
                                    { return w.contains("row Span, vaneless span model 'stub_span_nan'") && w.contains("outside the model's domain"); }) == 1);
    }
    // refused
    {
        auto refused = [&](auto &&change, std::string_view why)
        {
            auto pb = stage(Loss{.coefficient = [](double) { return 0.1; }});
            change(pb);
            try
            {
                make_case(pb);
                FAIL("not refused: " << why);
            }
            catch (const std::invalid_argument &e)
            {
                CHECK_MESSAGE(std::string(e.what()).contains(why), e.what());
            }
        };
        refused([](Problem &pb) { pb.rows[1].rpm = 1000.; }, "without blades");
        refused([](Problem &pb) { pb.rows[1].slip = Slip{.factor = [](double) { return 0.9; }}; }, "without blades");
        refused([](Problem &pb) { pb.rows[1].design = Design{.beta_out = [](double) { return 0.5; }}; }, "without blades");
        refused([](Problem &pb) { pb.rows[1].loss->swirl = [](double) { return 1.2; }; }, "outside [0, 1]");
        // (with a model, which gives its own: not read, so not taken)
        refused([](Problem &pb) { pb.rows[1].loss = Loss{.model = "stub_span", .swirl = [](double) { return 0.9; }}; }, "given with the loss coefficient");
        refused([](Problem &pb) { pb.rows[0].loss = Loss{.coefficient = [](double) { return 0.1; }, .swirl = [](double) { return 0.9; }}; },
                "for a row without blades");
        refused([](Problem &pb) { pb.rows[1].loss = Loss{.model = "stub_loss"}; }, "vaneless span model 'stub_loss' not found");
        // a span's model is not a blade row's
        refused([](Problem &pb) { pb.rows[0].loss = Loss{.model = "stub_span"}; }, "loss model 'stub_span' not found");
    }
}
