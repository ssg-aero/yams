#pragma once
#include <gbs/math.ixx>
#include <boost/math/tools/toms748_solve.hpp>
#include <cmath>
#include <cstdint>
#include <limits>
namespace yams
{
    auto Kti(auto tb, auto c)
    {
        auto q = 0.28 / (0.1 + std::pow(tb / c, 0.3));
        return std::pow(10 * tb / c, q);
    }

    auto Ktd(auto tb, auto c)
    {
        return 6.25 * (tb / c) + 37.5 * std::pow(tb / c, 2);
    }

    auto design_angle_of_attack_herrig(auto sig, auto th, auto a, auto c, auto Kti, auto Ksh = 1.0)
    {
        auto e = 0.65 - 0.002 * th;
        return 3.6 * Ksh * Kti + 0.3532 * th * std::pow(a / c, 0.25) * std::pow(sig, e);
    }

    auto i0_opt_10(auto b1, auto sig)
    {
        auto p = 0.914 + std::pow(sig, 3) / 160;
        return std::pow(b1, p) / (5 + 46 * std::exp(-2.3 * sig)) - (0.1 * std::pow(sig, 3)) * std::exp((b1 - 70) / 4);
    }

    auto i_opt_lieblein(auto th, auto b1, auto sig, auto Kti, auto Ksh = 1.0)
    {
        auto n = 0.025 * sig - 0.06 - (std::pow((b1 / 90), (1 + 1.2 * sig))) / (1.5 + 0.43 * sig);
        auto i = i0_opt_10(b1, sig);
        return Ksh * Kti * i + n * th;
    }

    inline auto m10_naca65 = [](auto b1)
    {
        auto x = b1 / 100;
        return 0.17 - 0.0333 * x + 0.333 * x * x;
    };

    auto slope_param(const auto m10, auto b1, auto sig)
    {
        auto x = b1 / 100;
        auto b = 0.9625 - 0.17 * x - 0.85 * x * x * x;
        // NASA SP-36 eq. 269 and 280, Aungier: m = m_sigma=1 / sigma^b
        return m10(b1) / std::pow(sig, b);
    }

    auto d_opt_10(auto sig, auto b1)
    {
        return 0.01 * sig * b1 + (0.74 * std::pow(sig, 1.9) + 3 * sig) * std::pow((b1 / 90), (1.67 + 1.09 * sig));
    }

    auto d_opt(auto sig, auto b1, auto th, auto Ktd, auto Ksh = 1.0, auto m10 = m10_naca65)
    {
        return Ksh * Ktd * d_opt_10(sig, b1) + slope_param(m10, b1, sig) * th;
    }

    /// Slope of the deviation with the incidence at the reference incidence (Aungier
    /// eq. 6-76, NASA SP-36 fig. 177). b1 (deg) is the inlet angle of that reference
    /// incidence, not the actual one: the deviation is then linear in the incidence.
    auto d_d_opt_q_d_i(auto sig, auto b1)
    {
        return (1 + (sig + 0.25 * std::pow(sig, 4)) * std::pow((b1 / 53), 2.5)) / std::exp(3.1 * sig);
    }

    /// Deviation off design (deg): the reference one, the incidence's effect and that
    /// of the meridional velocity ratio (Aungier), 10 (1 - Vm2 / Vm1). Without an
    /// inlet meridional velocity (a case not initialised yet) that last term is left out.
    /// b1_opt (deg) is the inlet angle of the reference incidence (Aungier eq. 6-77).
    auto d(auto d_opt, auto sig, auto b1_opt, auto i, auto i_opt, auto Vm1, auto Vm2)
    {
        auto slope_ = d_d_opt_q_d_i(sig, b1_opt);
        auto d_ = d_opt + slope_ * (i - i_opt);
        if (Vm1 > 0 && std::isfinite(Vm2 / Vm1))
            d_ += 10 * (1 - Vm2 / Vm1);
        return d_;
    }

    template <typename T>
    T dev_cmp_ax(T b1, T k1, T sig12, T th12, T g12, T a12, T c12, T tb12, T Vm1, T Vm2, T Ksh = 1.0)
    {
        // b1_opt (deg), the inlet angle of optimal incidence: the root of
        // i_opt_lieblein(b1) = b1 - k1 in [0, 85] (the correlations take positive
        // angles; the difference decreases with b1), or the bound it is nearest to
        auto eq_i_opt_lieblein = [=](T x)
        {
            return i_opt_lieblein(th12, x, sig12, Kti(tb12, c12), Ksh) - (x - k1);
        };
        const T lo{0}, hi{85};
        T b1_opt{};
        if (!(eq_i_opt_lieblein(lo) > 0))
            b1_opt = lo;
        else if (!(eq_i_opt_lieblein(hi) < 0))
            b1_opt = hi;
        else
        {
            std::uintmax_t max_iter{200};
            auto [x1, x2] = boost::math::tools::toms748_solve(
                eq_i_opt_lieblein, lo, hi,
                boost::math::tools::eps_tolerance<T>(std::numeric_limits<T>::digits - 4),
                max_iter);
            b1_opt = (x1 + x2) / 2;
        }
        auto i1_opt_lieblein = b1_opt - k1;

        auto d2_opt = d_opt(sig12, b1_opt, th12, Ktd(tb12, c12), Ksh, m10_naca65);
        auto d2 = d(d2_opt, sig12, b1_opt, b1 - k1, i1_opt_lieblein, Vm1, Vm2);

        return d2;
    }
}
