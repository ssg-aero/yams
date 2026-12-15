#pragma once
#include <curvaturesolver.h>

namespace yams
{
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
     * The metal angle is left on the grid (GridPoint::k, following the stream lines)
     * and BladeInfo::k is emptied: apply_blade_info would write it over the grid's.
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
                bld_info.k = nullptr;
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
            }
        }
    }
}
