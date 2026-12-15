#pragma once
#include <curvaturesolver.h>
#include <gbs/bscinterp.h>
#include <gbs/bssinterp.h>

#include <algorithm>
#include <functional>
#include <array>
#include <stdexcept>
#include <utility>
#include <vector>

namespace yams
{
    /**
     * @brief The metal angle of a blade row as a surface k(u, v), from its values on
     * the grid (GridPoint::k between the row's edge stations): u in [0, 1] the share
     * of the row from its leading edge along a stream line, v in [0, 1] the relative
     * span of the station from hub to shroud, as BladeInfo::k is read
     * (apply_blade_info).
     *
     * A B-spline surface interpolated with gbs (degree 3, or less with fewer points),
     * smooth, through the metal angles at the points (u_i, v_j) of a regular lattice:
     * the grid's points are not on one (a stream line's stations are not at the same
     * u as its neighbours', nor at the same v along it), so the angles are first
     * interpolated along each stream line to the stations' mean u, then across the
     * stream lines to their mean v. The surface gives the grid's values back within
     * these interpolations (3e-3 rad, 0.17 deg, on the centrifugal test impeller).
     *
     * @param solver_case the case
     * @param bld_info one of its blade rows, of 2 stations at least
     */
    template <typename T>
    gbs::BSSfunction<T> metal_angle_surface(const SolverCase<T> &solver_case, const BladeInfo<T> &bld_info)
    {
        const auto &g = *(solver_case.gi->g);
        const size_t nj = g.nCols();
        const auto i1 = bld_info.i1, i2 = bld_info.i2;
        if (i1 < 0 || i2 <= i1 || size_t(i2) >= g.nRows() || nj < 2)
            throw std::invalid_argument("yams: metal_angle_surface needs a blade row of 2 stations at least on the grid");
        const size_t ni = size_t(i2 - i1 + 1);
        const size_t p = std::min<size_t>(3, ni - 1), q = std::min<size_t>(3, nj - 1);
        // the lattice: the mean u of each station, the mean v of each stream line
        std::vector<T> u(ni, T{}), v(nj, T{});
        std::vector<std::vector<T>> u_line(nj, std::vector<T>(ni)), v_line = u_line, k_line = u_line;
        for (size_t j = 0; j < nj; j++)
            for (size_t n = 0; n < ni; n++)
            {
                const auto i = i1 + int(n);
                u_line[j][n] = (g(i, j).m - g(i1, j).m) / (g(i2, j).m - g(i1, j).m);
                v_line[j][n] = (g(i, j).l - g(i, 0).l) / (g(i, nj - 1).l - g(i, 0).l);
                k_line[j][n] = g(i, j).k;
                u[n] += u_line[j][n] / nj;
                v[j] += v_line[j][n] / ni;
            }
        // exact ends, whatever the rounding
        for (size_t j = 0; j < nj; j++)
            u_line[j].front() = 0, u_line[j].back() = 1;
        u.front() = 0, u.back() = 1;
        v.front() = 0, v.back() = 1;
        // along each stream line, to the lattice's u
        std::vector<std::vector<T>> v_station(ni, std::vector<T>(nj)), k_station = v_station;
        for (size_t j = 0; j < nj; j++)
        {
            const auto f_v = gbs::interpolate(v_line[j], u_line[j], p);
            const auto f_k = gbs::interpolate(k_line[j], u_line[j], p);
            for (size_t n = 0; n < ni; n++)
            {
                v_station[n][j] = f_v(u[n]);
                k_station[n][j] = f_k(u[n]);
            }
        }
        // across the stream lines, to the lattice's v (U first: n + ni * j)
        std::vector<std::array<T, 1>> Q(ni * nj);
        for (size_t n = 0; n < ni; n++)
        {
            v_station[n].front() = 0, v_station[n].back() = 1;
            const auto f_k = gbs::interpolate(k_station[n], v_station[n], q);
            for (size_t j = 0; j < nj; j++)
                Q[n + ni * j][0] = f_k(v[j]);
        }
        const auto ku = gbs::build_simple_mult_flat_knots<T>(u, p), kv = gbs::build_simple_mult_flat_knots<T>(v, q);
        return gbs::BSSfunction<T>{gbs::BSSurface<T, 1>(gbs::build_poles<T, 1>(Q, ku, kv, u, v, p, q), ku, kv, p, q)};
    }

    /**
     * @brief Set all blades in direct mode: the metal angle that gives, in DIRECT mode,
     * the relative flow angle of the design run.
     *
     * The solver's DIRECT mode adds to the metal angle k the row's deviation
     * (BladeInfo::dev, given), growing linearly with w, the share of the row from its
     * leading edge along the stream line, and its slip (BladeInfo::slip), by its
     * share ws along the row (slip_weight):
     *   bet = k + w s dev + ws (bet2s - k2),  tan(bet2s) = tan(k2) - (1 - sigma) U2 / Vm2
     * (s: deviation_sign, k2 and Vm2 at the trailing edge). Solved here for k from the
     * flow angles bet of the design run:
     *   bet2s = bet2 - s dev,  tan(k2) = tan(bet2s) + (1 - sigma) U2 / Vm2,
     *   k = bet - w s dev - ws (bet2s - k2).
     * Without deviation nor slip, k = bet.
     *
     * The metal angle is on the grid (GridPoint::k) and BladeInfo::k is its surface
     * (metal_angle_surface): the blade stays where it is when the stream lines move
     * in another run.
     * Not accounted for: the deviation of the correlation (BladeInfo::compute_dev,
     * which the solver computes from the metal angles, in DIRECT mode only: a run of
     * the switched case adds it), and the 80 deg cap of the DIRECT mode's slip angle.
     * A given deviation that is negative (more turning than the blade) and larger
     * than the flow's own turning has no metal angle consistent with its sign
     * (deviation_sign changes with the camber it gives): the positive sign is kept,
     * and a run of the switched case is then off by twice that deviation.
     *
     * @tparam T
     * @param solver_case a solved case
     */
    template <typename T>
    void switch_to_direct(SolverCase<T> &solver_case)
    {
        auto &g = *(solver_case.gi->g);
        const auto nj = g.nCols();
        for(auto & bld_info: solver_case.bld_info_lst)
        {
            if( bld_info.mode != MeridionalBladeMode::DIRECT)
            {
                // a slip that depends on the flow also depends on the angle sought
                // here: its caller finds both and gives `slip` for the design's flow
                // (yams::api::design_to_direct)
                if (bld_info.slip_flow && !bld_info.slip)
                    throw std::invalid_argument("yams: switch_to_direct needs BladeInfo::slip, the slip factor of the design's flow, for a row with BladeInfo::slip_flow");
                bld_info.mode = MeridionalBladeMode::DIRECT;
                auto i1 = bld_info.i1;
                auto i2 = bld_info.i2;
                for (size_t j = 0; j < nj; j++)
                {
                    const auto &le = g(i1, j);
                    const auto &te = g(i2, j);
                    auto dev = [&](int i) { return bld_info.dev ? bld_info.dev(g(i, j).l / g(i, nj - 1).l) : T{}; };
                    // the trailing edge's metal angle for a sign s of the deviation
                    auto trailing_edge = [&](T s)
                    {
                        const T bet2s = te.bet - s * dev(i2);
                        T k2 = bet2s;
                        if (bld_info.slip && te.Vm > 0.)
                        {
                            const T sigma = bld_info.slip(te.l / g(i2, nj - 1).l);
                            k2 = std::atan(std::tan(bet2s) + (1. - sigma) * te.y * te.omg / te.Vm);
                        }
                        return std::pair{bet2s, k2};
                    };
                    // the deviation's sign is that of the camber it gives (k1 is the
                    // leading edge's flow angle): the one consistent with its result
                    T s = 1;
                    auto [bet2s, k2] = trailing_edge(s);
                    if (bld_info.dev && deviation_sign(le.bet, k2) != s)
                    {
                        const auto [bet2s_, k2_] = trailing_edge(-s);
                        if (deviation_sign(le.bet, k2_) == -s)
                        {
                            s = -s;
                            bet2s = bet2s_;
                            k2 = k2_;
                        }
                    }
                    for( auto i = i1; i <= i2; i++ )
                    {
                        auto &gp = g(i, j);
                        const T w = (gp.m - le.m) / (te.m - le.m);
                        const T w_slip = slip_weight(g, i, i1, i2, int(j), bld_info.slip_pitch, bld_info.slip_distribution);
                        gp.k = gp.bet - w * s * dev(i) - w_slip * (bet2s - k2);
                    }
                }
                // (held at the bounds: apply_blade_info's u and v can round out of them)
                bld_info.k = [f = metal_angle_surface(solver_case, bld_info)](T u, T v)
                { return f(std::clamp<T>(u, 0, 1), std::clamp<T>(v, 0, 1)); };
            }
        }
    }
}
