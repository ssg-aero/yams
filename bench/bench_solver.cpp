// Where the meridional solver spends its time, on the cases of the tests at
// several grid sizes: the reference any faster variant of the solver is
// measured against. Not a test: built with -DBUILD_BENCH=ON, run by hand.
//
//   bench_solver [--threads=n] [--iters=n] [--reps=n] [--case=name] [--sizes=31x11,61x21,...]
//                [--kernels=reference,cached,algebraic,simd] [--csv=file]
//
// --kernels: the solver's kernels to measure (yams::SolverKernels), the
// reference alone by default. The others are compared with the first: how
// many times faster their iteration is, and how many values of the case
// their run ends on are not the first's (0: the same results to the last
// bit, which "cached" must give the reference: otherwise the bench ends with
// code 1), and how apart the flow and the grid are from the first's ("algebraic"
// gives the same results but for the rounding).
//
// For each case and size (stations x stream lines):
// - the run: curvature_solver on a new case, stopped after --iters iterations
//   (or converged before), the best of --reps; the time of an iteration is
//   its time over its iterations. The kernels are run in turn at each
//   repetition;
// - the phases of an iteration: three iterations of the run (at a quarter, a
//   half and three quarters of it) are played again from a copy of the case
//   taken when the iteration before ended, each phase timed, the best of
//   --reps. The replay follows the loop of curvature_solver, which is not
//   instrumented; it is checked against the run: the case it ends on must be
//   the run's ("replay differences": how many values of the grid's points,
//   of the metrics and of the case's state are not the run's; 0 when the
//   replay is the run's iteration, otherwise the bench ends with code 1). What the loop does between its phases (the copy of the
//   positions before the relocation, the residuals, the check of the
//   stations' crossing) is in no phase: the phases sum to a little less than
//   the iteration;
// - inside the stations' march, on the same three iterations: the time of
//   one evaluation of the mass flow at every station but the inlet
//   (eq_massflow, what the secant on Vm calls twice a step), and in it of
//   the gas properties (computed twice by an evaluation) and of the mass
//   flow's integral. The march's time over an evaluation's is about the
//   number of evaluations per station (about: the march has the inlet too).
//
// The run's time has the solver's set-up (two marches) with its iterations:
// the time of an iteration is a little high on a run of few iterations.
//
// Times are wall-clock: on a loaded machine take the best of several
// repetitions, as done here, and compare runs made under the same load.
#include <meridionalapi.h>

#include "../tests/centrifugal_case.h"
#include "../tests/propeller_case.h"
#include "../tests/rotor37_case.h"

#include <tbb/global_control.h>

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
    using Case = yams::SolverCase<double>;
    using Clock = std::chrono::steady_clock;

    double seconds_since(Clock::time_point t0) { return std::chrono::duration<double>(Clock::now() - t0).count(); }

    /// A copy that shares nothing with the case: its grid and metrics too
    Case clone(const Case &sc)
    {
        Case c = sc;
        c.gi = std::make_shared<yams::GridInfo<double>>(*sc.gi);
        c.gi->g = std::make_shared<yams::MeridionalGrid<double>>(*sc.gi->g);
        c.gi->g_metrics = std::make_shared<yams::Grid2dMetrics<double>>(*sc.gi->g_metrics);
        c.on_iteration = nullptr;
        return c;
    }

    /// How many values of the case `a` are not those of `b`, among what an
    /// iteration writes: every value of the grid's points, the metrics, the
    /// stations' parameters, the losses held, the points at the Vm floor
    size_t differences(const Case &a, const Case &b)
    {
        using P = yams::MeridionalGridPoint<double>;
        constexpr std::array fields{&P::x, &P::y, &P::l, &P::m, &P::k, &P::th_, &P::phi, &P::gam, &P::eps, &P::bet,
                                    &P::cur, &P::cgp, &P::sgp, &P::Vm, &P::dlnVm_dm, &P::ds_dm, &P::drtb_dm, &P::drVu_dm,
                                    &P::domgr2_dm, &P::dH_dl, &P::dI_dl, &P::dS_dl, &P::drVu_dl, &P::drTb_dl, &P::Vu,
                                    &P::rho, &P::Pt, &P::Tt, &P::Ps, &P::Ts, &P::Cp, &P::ga, &P::q, &P::omg, &P::omg_,
                                    &P::H, &P::I, &P::s};
        // every member is listed: the doubles above and iB
        static_assert(sizeof(P) == (fields.size() + 1) * sizeof(double));
        using M = yams::Grid2dMetricsPoint<double>;
        constexpr std::array metrics{&M::x1_ksi, &M::x1_eth, &M::x2_ksi, &M::x2_eth, &M::J};
        // (to the last bit: a value that is not a number in both is the same)
        auto bits = [](double v) { return std::bit_cast<std::uint64_t>(v); };
        const auto &ga = *a.gi->g, &gb = *b.gi->g;
        const auto &ma = *a.gi->g_metrics, &mb = *b.gi->g_metrics;
        size_t n = 0;
        for (size_t i = 0; i < ga.nRows(); i++)
            for (size_t j = 0; j < ga.nCols(); j++)
            {
                for (auto f : fields)
                    n += bits(ga(i, j).*f) != bits(gb(i, j).*f);
                n += ga(i, j).iB != gb(i, j).iB;
                for (auto f : metrics)
                    n += bits(ma(i, j).*f) != bits(mb(i, j).*f);
            }
        n += a.station_params != b.station_params;
        n += a.loss_held != b.loss_held;
        n += a.gi->vm_floor != b.gi->vm_floor;
        return n;
    }

    /// How apart the flow and the grid of `a` are from those of `b`: the largest
    /// relative difference of Vm, of Ps, and of the points' positions over
    /// the largest radius (not a number when a value is not finite)
    struct Deviation
    {
        double vm{}, ps{}, position{};
    };
    Deviation deviation(const Case &a, const Case &b)
    {
        const auto &ga = *a.gi->g, &gb = *b.gi->g;
        Deviation d;
        double r_max = 0.;
        auto worst = [](double &m, double v) { m = v > m || v != v ? v : m; };
        for (size_t i = 0; i < ga.nRows(); i++)
            for (size_t j = 0; j < ga.nCols(); j++)
            {
                const auto &p = ga(i, j), &q = gb(i, j);
                worst(d.vm, std::abs(p.Vm - q.Vm) / std::abs(q.Vm));
                worst(d.ps, std::abs(p.Ps - q.Ps) / std::abs(q.Ps));
                worst(d.position, std::abs(p.x - q.x));
                worst(d.position, std::abs(p.y - q.y));
                r_max = std::max(r_max, std::abs(q.y));
            }
        d.position /= r_max;
        return d;
    }

    constexpr std::array phase_names{"models", "gradients", "stations", "relocation", "blade_info", "metrics"};
    using Phases = std::array<double, phase_names.size()>;

    /// One iteration of curvature_solver on `sc` (the body of its loop, in its
    /// order), `residual_mean` being the mean displacement of the iteration
    /// before; the time of each phase is added to `t`.
    void iteration(Case &sc, double residual_mean, Phases &t)
    {
        auto &gi = *sc.gi;
        auto &g = *gi.g;
        const size_t ni = g.nRows(), nj = g.nCols();
        auto t0 = Clock::now();
        auto lap = [&t0, &t](size_t phase)
        {
            t[phase] += seconds_since(t0);
            t0 = Clock::now();
        };
        sc.slip_vm.assign(sc.bld_info_lst.size(), {});
        for (size_t b = 0; b < sc.bld_info_lst.size(); b++)
            if (const auto &bld = sc.bld_info_lst[b]; bld.has_slip())
                for (size_t j = 0; j < nj; j++)
                    sc.slip_vm[b].push_back(g(bld.i2, j).Vm);
        yams::hold_losses(sc);
        lap(0);
        if (sc.use_meridional_grad)
            yams::compute_meridional_gradients(sc);
        lap(1);
        yams::compute_vm_distribution(sc, sc.tol_rel_mf, sc.eps, true, 0);
        lap(2);
        if (!gi.rho_cst && residual_mean < gi.rho_update_residual)
            yams::detail::par_for(ni, [&](const auto &i)
            {
                for (size_t j{}; j < nj; j++)
                    g(i, j).rho = g(i, j).Ps / gi.R / g(i, j).Ts;
            });
        yams::detail::par_for(ni, [&](const auto &i) { yams::compute_massflow_distribution(g.begin(i), g.end(i)); });
        yams::detail::par_for(ni, [&](const auto &i) { yams::balance_massflow(sc, i); });
        lap(3);
        yams::apply_blade_info(sc);
        lap(4);
        yams::compute_grid_metrics(g, *gi.g_metrics, yams::f_m, yams::f_l, gi.curvature, gi.curvature_blend);
        lap(5);
    }

    /// The time of `f(i)` over the stations 1 to ni - 1, the best of `reps`
    /// sweeps, each on a new copy of `sc` whose meridional gradients are computed
    double stations_sweep(const Case &sc, size_t reps, const std::function<void(Case &, int)> &f)
    {
        double best = std::numeric_limits<double>::infinity();
        for (size_t r = 0; r < reps; r++)
        {
            auto c = clone(sc);
            if (c.use_meridional_grad)
                yams::compute_meridional_gradients(c);
            const int ni = static_cast<int>(c.gi->g->nRows());
            const auto t0 = Clock::now();
            for (int i = 1; i < ni; i++)
                f(c, i);
            best = std::min(best, seconds_since(t0));
        }
        return best;
    }

    struct Measure
    {
        std::string name;
        std::shared_ptr<Case> last; ///< the case the measured run ends on
        size_t ni{}, nj{};
        size_t iterations{};
        bool converged{}, diverged{};
        double t_make{}, t_run{};
        Phases phases{};          ///< mean of the replayed iterations, s
        bool replayed{};          ///< the phases and what follows are measured
        size_t replay_differences{}; ///< values of the grid that are not the run's
        double t_eq_massflow{};   ///< one eq_massflow at every station but the inlet, s
        double t_gas{};           ///< compute_gas_properties there, twice (as eq_massflow does), s
        double t_massflow{};      ///< compute_massflow there, s
    };

    /// One run of `pb`, kept in `m` when its iteration is the fastest so apart,
    /// with its own count of iterations (on several threads the runs may not
    /// end on the same one); the making of the case, the fastest too.
    void timed_run(Measure &m, const yams::api::Problem &pb, size_t iters)
    {
        auto t0 = Clock::now();
        auto sc = yams::api::make_case(pb);
        const double t_make = seconds_since(t0);
        m.t_make = m.last ? std::min(m.t_make, t_make) : t_make;
        sc.max_geom = iters;
        t0 = Clock::now();
        yams::curvature_solver(sc);
        const double t_run = seconds_since(t0);
        const size_t iterations = sc.log.delta_pos_moy.size();
        if (!m.last || t_run / std::max<size_t>(iterations, 1) < m.t_run / std::max<size_t>(m.iterations, 1))
        {
            m.t_run = t_run;
            m.ni = sc.gi->g->nRows(), m.nj = sc.gi->g->nCols();
            m.iterations = iterations;
            m.converged = sc.converged, m.diverged = sc.diverged;
            m.last = std::make_shared<Case>(clone(sc));
        }
    }

    /// The phases of the iterations of `pb`, whose run is measured in `m`
    Measure measure(Measure m, const yams::api::Problem &pb, size_t iters, size_t reps)
    {
        if (m.iterations < 8 || m.diverged)
            return m;
        // the case as the iterations k end, and as the next ones end (another
        // run: on several threads its residuals, summed in parallel, may not be
        // the timed run's to the last bit, and it may end on another iteration)
        const std::array<size_t, 3> at{m.iterations / 4, m.iterations / 2, 3 * m.iterations / 4};
        std::map<size_t, Case> snapshots;
        std::map<size_t, double> residuals;
        {
            auto sc = yams::api::make_case(pb);
            sc.max_geom = iters;
            sc.on_iteration = [&](size_t it, double, double r_mean)
            {
                for (size_t k : at)
                    if (it == k || it == k + 1)
                        snapshots.insert_or_assign(it, clone(sc)), residuals[it] = r_mean;
                return true;
            };
            yams::curvature_solver(sc);
        }
        for (size_t k : at)
            if (!snapshots.contains(k) || !snapshots.contains(k + 1))
                throw std::runtime_error("the run played again ended before iteration " + std::to_string(k + 1) +
                                         ", which the timed run reached");
        for (size_t k : at)
        {
            Phases best;
            best.fill(std::numeric_limits<double>::infinity());
            for (size_t r = 0; r < reps; r++)
            {
                auto sc = clone(snapshots.at(k));
                Phases t{};
                iteration(sc, residuals.at(k), t);
                for (size_t p = 0; p < t.size(); p++)
                    best[p] = std::min(best[p], t[p]);
                m.replay_differences = std::max(m.replay_differences, differences(sc, snapshots.at(k + 1)));
            }
            for (size_t p = 0; p < best.size(); p++)
                m.phases[p] += best[p] / at.size();
        }
        // inside the stations' march, on the same iterations
        for (size_t k : at)
        {
            const auto &sc = snapshots.at(k);
            const size_t j0 = static_cast<size_t>(std::round((m.nj - 1) * sc.gi->j_0));
            m.t_eq_massflow += stations_sweep(sc, reps, [j0](Case &c, int i) { yams::eq_massflow((*c.gi->g)(i, j0).Vm, c, i, true); }) / at.size();
            m.t_gas += stations_sweep(sc, reps, [](Case &c, int i)
            {
                yams::compute_gas_properties(c, i);
                yams::compute_gas_properties(c, i);
            }) / at.size();
            m.t_massflow += stations_sweep(sc, reps, [](Case &c, int i) { yams::compute_massflow(*c.gi, i); }) / at.size();
        }
        m.replayed = true;
        return m;
    }

    std::string option(int argc, char **argv, const std::string &key, const std::string &fallback)
    {
        const std::string prefix = "--" + key + "=";
        for (int a = 1; a < argc; a++)
            if (std::string arg = argv[a]; arg.rfind(prefix, 0) == 0)
                return arg.substr(prefix.size());
        return fallback;
    }

    /// A whole number of at least 1
    /// @throw std::invalid_argument otherwise
    size_t count(const std::string &text, const std::string &what)
    {
        size_t end = 0;
        unsigned long n = 0;
        try
        {
            n = std::stoul(text, &end);
        }
        catch (const std::exception &)
        {
        }
        if (text.empty() || end != text.size() || n < 1 || text[0] == '-')
            throw std::invalid_argument(what + ": '" + text + "' is not a number of at least 1");
        return n;
    }

    constexpr auto usage = "bench_solver [--threads=n] [--iters=n] [--reps=n] [--case=name] [--sizes=31x11,61x21,...] "
                           "[--kernels=reference,cached,algebraic,simd] [--csv=file]";
    constexpr std::array option_names{"threads", "iters", "reps", "case", "sizes", "kernels", "csv"};

    int run(int argc, char **argv);
}

int main(int argc, char **argv)
{
    try
    {
        return run(argc, argv);
    }
    catch (const std::invalid_argument &e)
    {
        std::fprintf(stderr, "%s\n%s\n", e.what(), usage);
        return 2;
    }
}

namespace
{

int run(int argc, char **argv)
{
    for (int a = 1; a < argc; a++)
    {
        const std::string arg = argv[a];
        if (std::none_of(option_names.begin(), option_names.end(),
                         [&arg](const char *name) { return arg.rfind("--" + std::string(name) + "=", 0) == 0; }))
            throw std::invalid_argument("unknown option '" + arg + "'");
    }
    const int threads = static_cast<int>(count(option(argc, argv, "threads", "1"), "--threads"));
    const size_t iters = count(option(argc, argv, "iters", "100"), "--iters");
    const size_t reps = count(option(argc, argv, "reps", "5"), "--reps");
    const std::string only = option(argc, argv, "case", "");
    std::vector<std::pair<std::string, yams::SolverKernels>> kernels;
    {
        std::stringstream list(option(argc, argv, "kernels", "reference"));
        for (std::string s; std::getline(list, s, ',');)
            if (s == "reference")
                kernels.emplace_back(s, yams::SolverKernels::Reference);
            else if (s == "cached")
                kernels.emplace_back(s, yams::SolverKernels::Cached);
            else if (s == "algebraic")
                kernels.emplace_back(s, yams::SolverKernels::Algebraic);
            else if (s == "simd")
                kernels.emplace_back(s, yams::SolverKernels::Simd);
            else
                throw std::invalid_argument("--kernels: no kernels '" + s + "' (reference, cached, algebraic, simd)");
        if (kernels.empty())
            throw std::invalid_argument("--kernels: none given");
    }
    const std::string csv_path = option(argc, argv, "csv", "");
    std::vector<std::array<size_t, 2>> sizes;
    {
        std::stringstream list(option(argc, argv, "sizes", "31x11,61x21,121x41,241x81"));
        for (std::string s; std::getline(list, s, ',');)
        {
            const auto x = s.find('x');
            if (x == std::string::npos)
                throw std::invalid_argument("--sizes: '" + s + "' is not <stations>x<stream lines>");
            sizes.push_back({count(s.substr(0, x), "--sizes"), count(s.substr(x + 1), "--sizes")});
        }
    }
    tbb::global_control limit(tbb::global_control::max_allowed_parallelism, threads);

    const std::vector<std::pair<std::string, std::function<yams::api::Problem()>>> cases{
        {"rotor37", [] { return yams::tests::rotor37(); }},
        {"centrifugal", [] { return yams::tests::centrifugal_problem(); }},
        {"propeller", [] { return yams::tests::propeller_problem_yams_sign(); }},
    };

    if (!only.empty() && std::none_of(cases.begin(), cases.end(), [&only](const auto &c) { return c.first == only; }))
        throw std::invalid_argument("--case: no case '" + only + "' (rotor37, centrifugal, propeller)");
    std::ofstream csv;
    if (!csv_path.empty())
    {
        csv.open(csv_path);
        if (!csv)
            throw std::invalid_argument("--csv: cannot write '" + csv_path + "'");
        // the phases and what follows are empty when not measured (replayed 0)
        csv << "case,kernels,ni,nj,threads,iterations,converged,diverged,t_make_s,t_iteration_s,replayed";
        for (const auto *p : phase_names)
            csv << ",t_" << p << "_s";
        csv << ",replay_differences,t_eq_massflow_sweep_s,t_gas_sweep_s,t_massflow_sweep_s"
               ",speedup_on_first_kernels,differences_with_first_kernels,iterations_more_than_first,"
               "vm_relative_difference,ps_relative_difference,position_difference\n";
    }
    bool failed = false; // a case that threw, or whose replay is not the run
    std::printf("simd kernels: %s, %zu doubles at a time\n", yams::simd::arch(), yams::simd::width);
    std::printf("threads %d, at most %zu iterations, best of %zu\n", threads, iters, reps);
    for (const auto &[name, make] : cases)
    {
        if (!only.empty() && only != name)
            continue;
        for (const auto &[n_stations, n_streams] : sizes)
        {
            // the runs: the kernels in turn at each repetition, so that a change
            // of the machine's load weighs on all of them alike
            std::vector<yams::api::Problem> problems;
            std::vector<Measure> runs(kernels.size());
            for (const auto &[kernel_name, kernel] : kernels)
            {
                auto pb = make();
                pb.options.n_stations = n_stations;
                pb.options.n_streams = n_streams;
                pb.options.kernels = kernel;
                problems.push_back(std::move(pb));
            }
            try
            {
                for (size_t r = 0; r < reps; r++)
                    for (size_t k = 0; k < kernels.size(); k++)
                        timed_run(runs[k], problems[k], iters);
            }
            catch (const std::exception &e)
            {
                std::printf("\n%s %zux%zu: %s\n", name.c_str(), n_stations, n_streams, e.what());
                std::fprintf(stderr, "bench_solver: %s %zux%zu is not measured: %s\n", name.c_str(), n_stations, n_streams, e.what());
                failed = true;
                continue;
            }
            Measure first; // the first kernels' measure, for the others
            for (size_t k = 0; k < kernels.size(); k++)
            {
                const auto &[kernel_name, kernel] = kernels[k];
                const auto &pb = problems[k];
                Measure m = runs[k];
                m.name = name;
                try
                {
                    m = measure(m, pb, iters, reps);
                }
                catch (const std::exception &e)
                {
                    std::printf("\n%s %zux%zu: %s\n", name.c_str(), n_stations, n_streams, e.what());
                    std::fprintf(stderr, "bench_solver: %s %zux%zu is not measured: %s\n", name.c_str(), n_stations, n_streams, e.what());
                    failed = true;
                    continue;
                }
                const double t_it = m.t_run / std::max<size_t>(m.iterations, 1);
                std::printf("\n%s %zux%zu (asked %zux%zu), %s: %zu iterations%s, case made in %.1f ms\n", name.c_str(), m.ni, m.nj, n_stations,
                            n_streams, kernel_name.c_str(), m.iterations, m.diverged ? " (diverged)" : m.converged ? " (converged)" : "", 1e3 * m.t_make);
                std::printf("  iteration            %10.1f us  %8.1f ns/point\n", 1e6 * t_it, 1e9 * t_it / (m.ni * m.nj));
                double sum = 0.;
                for (double p : m.phases)
                    sum += p;
                if (m.replayed)
                {
                    for (size_t p = 0; p < m.phases.size(); p++)
                        std::printf("    %-18s %10.1f us  %5.1f %% of the iteration\n", phase_names[p], 1e6 * m.phases[p], 100. * m.phases[p] / t_it);
                    std::printf("    their sum          %10.1f us  %5.1f %% (replay differences: %zu)\n", 1e6 * sum, 100. * sum / t_it,
                                m.replay_differences);
                    std::printf("  stations: one eq_massflow at each %8.1f us, about %.1f evaluations per station and iteration\n",
                                1e6 * m.t_eq_massflow, m.phases[2] / m.t_eq_massflow);
                    std::printf("    gas properties (twice) %6.1f us  %5.1f %% of it, about %.1f %% of the iteration\n", 1e6 * m.t_gas,
                                100. * m.t_gas / m.t_eq_massflow, 100. * m.t_gas / m.t_eq_massflow * m.phases[2] / t_it);
                    std::printf("    mass flow integral %10.1f us  %5.1f %% of it\n", 1e6 * m.t_massflow, 100. * m.t_massflow / m.t_eq_massflow);
                }
                // against the first kernels of the list
                double speedup = 1.;
                size_t differences_with_first = 0;
                Deviation apart;
                long iterations_more = 0;
                if (first.last)
                {
                    speedup = first.t_run / std::max<size_t>(first.iterations, 1) / t_it;
                    differences_with_first = (m.iterations != first.iterations) + differences(*m.last, *first.last);
                    apart = deviation(*m.last, *first.last);
                    iterations_more = static_cast<long>(m.iterations) - static_cast<long>(first.iterations);
                    std::printf("  %.2f times faster than %s; %zu values of its results differ\n", speedup, kernels.front().first.c_str(),
                                differences_with_first);
                    if (differences_with_first > 0)
                        std::printf("    %+ld iterations; largest relative difference: Vm %.1e, Ps %.1e, positions %.1e of the largest radius\n",
                                    iterations_more, apart.vm, apart.ps, apart.position);
                    // (Reference and Cached are the same to the last bit)
                    auto exact = [](yams::SolverKernels k) { return k == yams::SolverKernels::Reference || k == yams::SolverKernels::Cached; };
                    if (differences_with_first > 0 && exact(kernel) && exact(kernels.front().second))
                    {
                        std::fprintf(stderr, "bench_solver: %s %zux%zu: the results of %s are not those of %s (%zu values differ)\n",
                                     name.c_str(), m.ni, m.nj, kernel_name.c_str(), kernels.front().first.c_str(), differences_with_first);
                        failed = true;
                    }
                }
                if (m.replay_differences > 0)
                {
                    std::fprintf(stderr, "bench_solver: %s %zux%zu: the replay is not the solver's iteration (%zu values differ), "
                                         "its phases are not the solver's\n", name.c_str(), m.ni, m.nj, m.replay_differences);
                    failed = true;
                }
                if (!m.replayed)
                    std::printf("  phases not measured: %s\n", m.diverged ? "the run diverged" : "under 8 iterations");
                if (csv.is_open())
                {
                    csv << m.name << ',' << kernel_name << ',' << m.ni << ',' << m.nj << ',' << threads << ',' << m.iterations << ',' << m.converged << ','
                        << m.diverged << ',' << m.t_make << ',' << t_it << ',' << m.replayed;
                    if (m.replayed)
                    {
                        for (double p : m.phases)
                            csv << ',' << p;
                        csv << ',' << m.replay_differences << ',' << m.t_eq_massflow << ',' << m.t_gas << ',' << m.t_massflow;
                    }
                    else
                        csv << std::string(phase_names.size() + 4, ',');
                    if (first.last && &kernel != &kernels.front().second)
                        csv << ',' << speedup << ',' << differences_with_first << ',' << iterations_more << ',' << apart.vm << ','
                            << apart.ps << ',' << apart.position;
                    else
                        csv << ",,,,,,";
                    csv << '\n';
                }
                if (!first.last)
                    first = m;
            }
            std::fflush(stdout);
        }
    }
    return failed ? 1 : 0;
}
}
