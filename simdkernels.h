#pragma once
// The kernels of SolverKernels::Simd: elementary functions of the points of a
// station, on contiguous arrays.
//
// With YAMS_SIMD defined (CMake: -DYAMS_SIMD=ON, which needs xsimd) they are
// computed several points at a time, as many as the instruction set the
// translation unit is compiled for holds doubles (2 with SSE2, the baseline
// of x86-64, or NEON; 4 with AVX2: -DYAMS_SIMD_AVX2=ON). Without it they are
// the scalar loops of SolverKernels::Algebraic, with the standard library's
// functions: the same results as Algebraic, to the last bit, as long as the
// compiler calls the same functions in both (tests/tests_kernels.cpp checks
// it; see sincos).
//
// The arrays are read and written whole batches at a time: their size must be
// padded_size(n), the values past n being any the functions take (1 is fine)
// and their results not used.
//
// YAMS_SIMD and the instruction set must be the same in all the translation
// units of a program. What is here is in an inline namespace named after
// them, so that two units that differ do not share a function: each keeps
// its own kernels, with the array sizes they go with.
#include <cmath>
#include <cstddef>

#ifdef YAMS_SIMD
#include <xsimd/xsimd.hpp>
#endif

#ifndef YAMS_SIMD
#define YAMS_SIMD_ABI scalar
#elif defined(__AVX512F__)
#define YAMS_SIMD_ABI xsimd_avx512
#elif defined(__AVX2__) && defined(__FMA__)
#define YAMS_SIMD_ABI xsimd_avx2_fma
#elif defined(__AVX2__)
#define YAMS_SIMD_ABI xsimd_avx2
#elif defined(__AVX__)
#define YAMS_SIMD_ABI xsimd_avx
#else
#define YAMS_SIMD_ABI xsimd_base
#endif

namespace yams::simd
{
inline namespace YAMS_SIMD_ABI
{
#ifdef YAMS_SIMD
    using batch = xsimd::batch<double>;
    /// Doubles per batch
    inline constexpr std::size_t width = batch::size;
    /// The instruction set the kernels are compiled for
    inline const char *arch() { return xsimd::default_arch::name(); }
#else
    inline constexpr std::size_t width = 1;
    inline const char *arch() { return "scalar"; }
#endif

    /// The size of an array of n points: n rounded up to whole batches
    inline constexpr std::size_t padded_size(std::size_t n) { return (n + width - 1) / width * width; }

    /// out = x^k, as exp(k log(x)), and 1 where x is 1
    inline void power(std::size_t n, const double *x, const double *k, double *out)
    {
#ifdef YAMS_SIMD
        for (std::size_t j = 0; j < n; j += width)
        {
            const batch b = batch::load_unaligned(x + j);
            const auto one = b == batch(1.);
            if (xsimd::all(one)) // no work between two stations: nothing to compute
                batch(1.).store_unaligned(out + j);
            else
                xsimd::select(one, batch(1.), xsimd::exp(batch::load_unaligned(k + j) * xsimd::log(b))).store_unaligned(out + j);
        }
#else
        for (std::size_t j = 0; j < n; j++)
            out[j] = x[j] == 1. ? 1. : std::exp(k[j] * std::log(x[j]));
#endif
    }

    /// The static state of a perfect gas from its total one and its velocity:
    /// Ts = Tt - (Vm^2 + Vu^2) / (2 cp), Ps = Pt (Ts / Tt)^k, k = gamma /
    /// (gamma - 1) (given: the caller's gamma)
    inline void static_state(std::size_t n, const double *Tt, const double *Pt, const double *Vm, const double *Vu, const double *Cp,
                             const double *k, double *Ts, double *Ps)
    {
#ifdef YAMS_SIMD
        for (std::size_t j = 0; j < n; j += width)
        {
            const batch tt = batch::load_unaligned(Tt + j), vm = batch::load_unaligned(Vm + j), vu = batch::load_unaligned(Vu + j);
            const batch ts = tt - (vm * vm + vu * vu) / 2. / batch::load_unaligned(Cp + j);
            const batch x = ts / tt;
            const batch p = xsimd::select(x == batch(1.), batch(1.), xsimd::exp(batch::load_unaligned(k + j) * xsimd::log(x)));
            ts.store_unaligned(Ts + j);
            (batch::load_unaligned(Pt + j) * p).store_unaligned(Ps + j);
        }
#else
        for (std::size_t j = 0; j < n; j++)
        {
            Ts[j] = Tt[j] - (Vm[j] * Vm[j] + Vu[j] * Vu[j]) / 2. / Cp[j];
            const double x = Ts[j] / Tt[j];
            Ps[j] = Pt[j] * (x == 1. ? 1. : std::exp(k[j] * std::log(x)));
        }
#endif
    }

    /// The entropy of total conditions: cp log(Tt / Tref) - R log(Pt / Pref)
    inline void entropy(std::size_t n, const double *Tt, const double *Pt, const double *Cp, double Tref, double Pref, double R, double *s)
    {
#ifdef YAMS_SIMD
        for (std::size_t j = 0; j < n; j += width)
            (batch::load_unaligned(Cp + j) * xsimd::log(batch::load_unaligned(Tt + j) / Tref) -
             R * xsimd::log(batch::load_unaligned(Pt + j) / Pref))
                .store_unaligned(s + j);
#else
        for (std::size_t j = 0; j < n; j++)
            s[j] = Cp[j] * std::log(Tt[j] / Tref) - R * std::log(Pt[j] / Pref);
#endif
    }

    /// out = atan2(y, x), the standard library's at (+-0, +-0) too (0 or pi,
    /// of y's sign: xsimd's is not a number there, and a station that has no
    /// velocity yet is there). Not at two infinite values (not a number).
    inline void atan2(std::size_t n, const double *y, const double *x, double *out)
    {
#ifdef YAMS_SIMD
        for (std::size_t j = 0; j < n; j += width)
        {
            const batch by = batch::load_unaligned(y + j), bx = batch::load_unaligned(x + j);
            batch r = xsimd::atan2(by, bx);
            const auto zero = (bx == batch(0.)) && (by == batch(0.));
            if (xsimd::any(zero))
                r = xsimd::select(zero,
                                  xsimd::select(batch(1.) / bx < batch(0.), xsimd::copysign(batch(3.141592653589793238462643383279502884), by),
                                                xsimd::copysign(batch(0.), by)),
                                  r);
            r.store_unaligned(out + j);
        }
#else
        for (std::size_t j = 0; j < n; j++)
            out[j] = std::atan2(y[j], x[j]);
#endif
    }

    /// s = sin(a), c = cos(a) (either may be null: not computed)
    inline void sincos(std::size_t n, const double *a, double *s, double *c)
    {
#ifdef YAMS_SIMD
        for (std::size_t j = 0; j < n; j += width)
        {
            const auto [sn, cs] = xsimd::sincos(batch::load_unaligned(a + j));
            if (s)
                sn.store_unaligned(s + j);
            if (c)
                cs.store_unaligned(c + j);
        }
#else
        // (two loops: in one, clang on macOS takes both from __sincos_stret,
        // whose sine is not always std::sin's to the last bit (1 ulp, 4 in a
        // thousand), where Algebraic's loop, as clang compiles it today, calls
        // sin and cos. Nothing here ensures that a compiler does the same in
        // both: kernels.simd_without_xsimd_is_algebraic checks it, on macOS
        // too in the CI)
        if (s)
            for (std::size_t j = 0; j < n; j++)
                s[j] = std::sin(a[j]);
        if (c)
            for (std::size_t j = 0; j < n; j++)
                c[j] = std::cos(a[j]);
#endif
    }
}
}
