#pragma once
#include <curvaturesolver.h>

#include <algorithm>
#include <functional>
#include <memory>
#include <utility>
#include <vector>

namespace yams
{
    /**
     * @brief The metal angle of a blade row as a surface k(u, v), from its values on
     * the grid (GridPoint::k between the row's edge stations): u in [0, 1] the share
     * of the row from its leading edge along a stream line, v in [0, 1] the relative
     * span of the station from hub to shroud, as BladeInfo::k is read
     * (apply_blade_info). It gives the grid's values back at the grid's points.
     *
     * Linear along each stream line, then between the stream lines at the heights
     * they have at that u; held at the ends outside [0, 1].
     *
     * @param solver_case the case, whose grid is copied (the surface outlives it)
     * @param bld_info one of its blade rows
     */
    template <typename T>
    std::function<T(T, T)> metal_angle_surface(const SolverCase<T> &solver_case, const BladeInfo<T> &bld_info)
    {
        const auto &g = *(solver_case.gi->g);
        const size_t nj = g.nCols();
        const auto i1 = bld_info.i1, i2 = bld_info.i2;
        const size_t ni = size_t(i2 - i1 + 1);
        // per stream line: u, v and k at the row's stations
        struct Line
        {
            std::vector<T> u, v, k;
        };
        auto lines = std::make_shared<std::vector<Line>>(nj);
        for (size_t j = 0; j < nj; j++)
        {
            auto &line = (*lines)[j];
            for (auto i = i1; i <= i2; i++)
            {
                line.u.push_back((g(i, j).m - g(i1, j).m) / (g(i2, j).m - g(i1, j).m));
                line.v.push_back((g(i, j).l - g(i, 0).l) / (g(i, nj - 1).l - g(i, 0).l));
                line.k.push_back(g(i, j).k);
            }
            // exact ends, whatever the rounding
            line.u.front() = 0;
            line.u.back() = 1;
        }
        return [lines, ni, nj](T u, T v)
        {
            u = std::clamp<T>(u, 0, 1);
            // v and k of stream line j at u
            auto at = [&](size_t j)
            {
                const auto &line = (*lines)[j];
                size_t n = std::upper_bound(line.u.begin(), line.u.end(), u) - line.u.begin();
                n = std::clamp<size_t>(n, 1, ni - 1);
                const T t = (u - line.u[n - 1]) / (line.u[n] - line.u[n - 1]);
                return std::pair{(1 - t) * line.v[n - 1] + t * line.v[n], (1 - t) * line.k[n - 1] + t * line.k[n]};
            };
            auto [v0, k0] = at(0);
            if (v <= v0)
                return k0;
            for (size_t j = 1; j < nj; j++)
            {
                const auto [v1, k1] = at(j);
                if (v <= v1)
                    return v1 > v0 ? k0 + (v - v0) / (v1 - v0) * (k1 - k0) : k1;
                v0 = v1;
                k0 = k1;
            }
            return k0;
        };
    }

    /**
     * @brief Set all blades in direct mode: the metal angle that gives, in DIRECT mode,
     * the relative flow angle of the design run.
     *
     * The solver's DIRECT mode adds to the metal angle k the row's deviation
     * (BladeInfo::dev, given) and its slip (BladeInfo::slip), both growing linearly
     * with w, the share of the row from its leading edge along the stream line:
     *   bet = k + w s dev + w (bet2s - k2),  tan(bet2s) = tan(k2) - (1 - sigma) U2 / Vm2
     * (s: deviation_sign, k2 and Vm2 at the trailing edge). Solved here for k from the
     * flow angles bet of the design run:
     *   bet2s = bet2 - s dev,  tan(k2) = tan(bet2s) + (1 - sigma) U2 / Vm2,
     *   k = bet - w s dev - w (bet2s - k2).
     * Without deviation nor slip, k = bet.
     *
     * The metal angle is on the grid (GridPoint::k) and BladeInfo::k is its surface
     * (metal_angle_surface): the blade stays where it is when the stream lines move
     * in another run.
     * Not accounted for: the deviation of the correlation (BladeInfo::compute_dev,
     * which the solver computes from the metal angles), and the 80 deg cap of the
     * DIRECT mode's slip angle.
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
                        gp.k = gp.bet - w * s * dev(i) - w * (bet2s - k2);
                    }
                }
                bld_info.k = metal_angle_surface(solver_case, bld_info);
            }
        }
    }
}
