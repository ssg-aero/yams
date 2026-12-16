#pragma once
#include <datastorage.h>
#include <meridionalsolvercase.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <numbers>
#include <vector>
#include <diffop.h>
namespace yams
{
    template <typename T>
    inline auto distance(const MeridionalGridPoint<T> &gp1, const MeridionalGridPoint<T> &gp2) -> T
    {
        return sqrt((gp1.y - gp2.y) * (gp1.y - gp2.y) + (gp1.x - gp2.x) * (gp1.x - gp2.x));
    }

    template <typename T>
    inline auto compute_abscissas(MeridionalGrid<T> &g)
    {
        size_t ni = g.nRows();
        size_t nj = g.nCols();
        for (auto i = 0; i < ni; i++)
        {
            for (auto j = 0; j < nj; j++)
            {
                g(i, j).m = i == 0 ? 0. : g(i - 1, j).m + distance(g(i, j), g(i - 1, j));
                g(i, j).l = j == 0 ? 0. : g(i, j - 1).l + distance(g(i, j), g(i, j - 1));
            }
        }
    }

    /// Smallest distance from station i to its neighbouring stations, along any
    /// stream line (from the abscissas m of compute_abscissas). The solver no longer
    /// uses it (Wilkinson's factor takes station_curvature_spacing): kept to
    /// describe a grid, the old measure of Result::station_spacing, smaller at a
    /// station between a fine and a coarse block.
    template <typename T>
    inline T station_min_spacing(const MeridionalGrid<T> &g, size_t i)
    {
        const size_t ni = g.nRows(), nj = g.nCols();
        T dm = std::numeric_limits<T>::max();
        for (size_t j = 0; j < nj; j++)
        {
            if (i > 0)
                dm = std::min(dm, g(i, j).m - g(i - 1, j).m);
            if (i + 1 < ni)
                dm = std::min(dm, g(i + 1, j).m - g(i, j).m);
        }
        return dm;
    }

    /// Spacing of station i as its stream lines' curvature sees it: the smallest,
    /// over the stream lines, of the geometric mean sqrt(dm- dm+) of the distances
    /// to the stations before and after it (the one distance at the first and the
    /// last station), from the abscissas m of compute_abscissas. The curvature, a
    /// second derivative along the stream line, turns a station's error in
    /// position into an error of about 1 / (dm- dm+) times it: where a close
    /// station meets a distant one (a blade edge between a fine block and a coarse
    /// one), this is the geometric mean, not the smaller distance.
    /// 0 when the station touches a neighbour on a stream line.
    template <typename T>
    inline T station_curvature_spacing(const MeridionalGrid<T> &g, size_t i)
    {
        const size_t ni = g.nRows(), nj = g.nCols();
        if (ni < 2)
            return std::numeric_limits<T>::max();
        T d2 = std::numeric_limits<T>::max();
        for (size_t j = 0; j < nj; j++)
        {
            const T before = i > 0 ? g(i, j).m - g(i - 1, j).m : g(i + 1, j).m - g(i, j).m;
            const T after = i + 1 < ni ? g(i + 1, j).m - g(i, j).m : before;
            d2 = std::min(d2, before * after);
        }
        return std::sqrt(std::max(d2, T{}));
    }


    inline auto fz = [](const auto &gp) { return gp.x; };

    inline auto fr = [](const auto &gp) { return gp.y; };

    inline auto fm = [](const auto &gp) { return gp.m; };
    
    inline auto fl = [](const auto &gp) { return gp.l; };
    
    inline auto fphi = [](const auto &gp) { return gp.phi; };

    template <typename T>
    inline auto compute_angles(MeridionalGrid<T> &g)
    {
        size_t ni = g.nRows();
        size_t nj = g.nCols();

        T drqdm, dzqdm, drqdl, dzqdl;
        for (auto i = 0; i < ni; i++)
        {
            for (auto j = 0; j < nj; j++)
            {
                drqdm = D1_O2_i(g, i, j, fr, fm);
                dzqdm = D1_O2_i(g, i, j, fz, fm);
                g(i,j).phi = atan2(drqdm, dzqdm); // Stream line angle
                // continuous along the stream line: no 2 pi jump where it crosses
                // +-180 deg (a return channel), the curvature being its derivative in
                // m. Unwrapped stream line by stream line, from its first station: two
                // neighbouring stream lines may differ by 2 pi when their first angles
                // are on either side of +-180 deg, which nothing sees (no derivative
                // of phi along the stations; cos and sin are periodic).
                if (i > 0)
                {
                    // only on a jump: below pi apart, phi stays as atan2 gives it
                    const T d = g(i, j).phi - g(i - 1, j).phi;
                    if (std::abs(d) > std::numbers::pi_v<T>)
                        g(i, j).phi = g(i - 1, j).phi + std::remainder(d, 2. * std::numbers::pi_v<T>);
                }
                drqdl = D1_O2_j(g, i, j, fr, fl);
                dzqdl = D1_O2_j(g, i, j, fz, fl);
                g(i,j).gam = atan2(dzqdl, drqdl); // Span line angle
                if (j > 0) // continuous along the station
                {
                    const T d = g(i, j).gam - g(i, j - 1).gam;
                    if (std::abs(d) > std::numbers::pi_v<T>)
                        g(i, j).gam = g(i, j - 1).gam + std::remainder(d, 2. * std::numbers::pi_v<T>);
                }
                // if(i==0)
                // {
                //     g(i,j).phi = atan2( (g(i+1,j).y-g(i,j).y) , (g(i+1,j).x-g(i,j).x) );
                // }
                // else if(i==ni-1)
                // {
                //     g(i,j).phi = atan2( (g(i,j).y-g(i-1,j).y) , (g(i,j).x-g(i-1,j).x) );
                // }
                // else
                // {
                //     g(i,j).phi = 0.5 * ( atan2( (g(i+1,j).y-g(i,j).y) , (g(i+1,j).x-g(i,j).x) ) +
                //                          atan2( (g(i,j).y-g(i-1,j).y) , (g(i,j).x-g(i-1,j).x) ));
                // }
                // if(j==0)
                // {
                //     g(i,j).gam = atan2( (g(i,j+1).x-g(i,j).x) , (g(i,j+1).y-g(i,j).y) );
                // }
                // else if(j==nj-1)
                // {
                //     g(i,j).gam = atan2( (g(i,j).x-g(i,j-1).x) , (g(i,j).y-g(i,j-1).y) );
                // }
                // else
                // {
                //     g(i,j).gam = 0.5 * ( atan2( (g(i,j+1).x-g(i,j).x) , (g(i,j+1).y-g(i,j).y) ) +
                //                          atan2( (g(i,j).x-g(i,j-1).x) , (g(i,j).y-g(i,j-1).y) ));
                // }

                g(i,j).cgp = std::cos( g(i,j).gam + g(i,j).phi);
                g(i,j).sgp = std::sin( g(i,j).gam + g(i,j).phi);
            }
        }
    }
    
    /// Curvature of the circle through three points (z = x, r = y), positive
    /// when the path a, b, c turns counterclockwise in the (z, r) plane, as the
    /// derivative of the angle atan2(dr, dz) along it. 0 when two of the points
    /// coincide (no circle), rather than a value that is not finite.
    template <typename T>
    inline T three_point_curvature(const MeridionalGridPoint<T> &a, const MeridionalGridPoint<T> &b, const MeridionalGridPoint<T> &c)
    {
        const T ux = b.x - a.x, uy = b.y - a.y, vx = c.x - b.x, vy = c.y - b.y;
        const T den = std::hypot(ux, uy) * std::hypot(vx, vy) * std::hypot(c.x - a.x, c.y - a.y);
        return den > 0. ? 2. * (ux * vy - uy * vx) / den : T{};
    }

    /// Stream lines' curvature, by method (CurvatureMethod; DoubleDifferentiation
    /// and Blended need the angles phi of compute_angles). blend is the share of
    /// the three-point curvature in Blended (GridInfo::curvature_blend).
    /// At the first and last stations, when interpolate (else 0 there): the double
    /// differentiation is extrapolated linearly from the two stations next to
    /// them, as it always was; the three-point curvature is taken from the station
    /// next to them. Extrapolating it would triple a zigzag from one station to
    /// the next, which the double differentiation does not see.
    /// @throw std::invalid_argument for Blended with a share outside [0, 1]
    template <typename T>
    inline auto compute_curvature(MeridionalGrid<T> &g, bool interpolate = true,
                                  CurvatureMethod method = CurvatureMethod::DoubleDifferentiation,
                                  std::type_identity_t<T> blend = 0.5)
    {
        size_t nim = g.nRows()-1;
        size_t nj = g.nCols();
        // the weights of the double differentiation and of the three-point curvature
        const T w3 = three_point_share(method, blend);
        const T wd = 1. - w3;
        auto kd = [&g, wd](size_t i, size_t j) -> T
        { return wd > 0. ? wd * D1_O2_i(g, i, j, fphi, fm) : T{}; }; // TODO check why Aungier put -DphiDm
        auto k3 = [&g, w3](size_t i, size_t j) -> T
        { return w3 > 0. ? w3 * three_point_curvature(g(i - 1, j), g(i, j), g(i + 1, j)) : T{}; };

        for (size_t i = 1; i < nim; i++)
            for (size_t j = 0; j < nj; j++)
                g(i, j).cur = kd(i, j) + k3(i, j);
        for (size_t j = 0; j < nj; j++)
        {
            if( interpolate )
            {
                g(0, j).cur = 2. * kd(1, j) - kd(2, j) + k3(1, j);
                g(nim, j).cur = 2. * kd(nim - 1, j) - kd(nim - 2, j) + k3(nim - 1, j);
            }
            else
            {
                g(0, j).cur  =  0.;
                g(nim, j).cur =  0.;
            }
        }
    }

    template <typename T>
    inline auto compute_geom_values(MeridionalGrid<T> &g)
    {
        compute_abscissas(g);
        compute_angles(g);
        compute_curvature(g);
    }
    
    template <typename T>
    inline auto compute_curvature(MeridionalGrid<T> &g,const Array2d<Grid2dMetricsPoint<T>> &g_metrics)
    {
        size_t ni = g.nRows();
        size_t nj = g.nCols();
        T d_ksi = 1. / (ni - 1.);
        T d_eth = 1. / (nj - 1.);

        // for (auto i = 1; i < ni-1; i++)
        // {
        //     for (auto j = 0; j < nj; j++)
        //     {
        //         // g(i,j).cur = D1_O2_i(g, i, j, fphi, fm);// TODO check why Aungier put -DphiDm
        //         g(i,j).cur = D1_O2_dx1(g,g_metrics, i, j, d_ksi, d_eth, fphi);// TODO check why Aungier put -DphiDm
        //     }
        // }
        // for (auto j = 0; j < nj; j++) // extrapolate on bounds
        // {
        //     g(0, j).cur = 2. * g(1, j).cur - g(2, j).cur;
        //     g(ni-1, j).cur = 2. * g(ni - 2, j).cur - g(ni - 3, j).cur;
        // }
        for (auto i = 0; i < ni; i++)
        {
            for (auto j = 0; j < nj; j++)
            {
                g(i,j).cur = D1_O2_dx1(g,g_metrics, i, j, d_ksi, d_eth, fphi);// TODO check why Aungier put -DphiDm
            }
        }
    }

    template <typename T>
    inline auto compute_grid_metrics(MeridionalGrid<T> &g, Array2d<Grid2dMetricsPoint<T>> &g_metrics, const auto &f_m, const auto &f_l,
                                     CurvatureMethod method = CurvatureMethod::DoubleDifferentiation, std::type_identity_t<T> blend = 0.5)
    {
        compute_abscissas(g);
        compute_metrics(g,f_m,f_l,g_metrics);
        compute_angles(g);
        // compute_curvature(g,g_metrics);
        compute_curvature(g, true, method, blend);
    }

    /**
     * @brief Make the grid info of a meridional grid: abscissas, metrics, angles and curvature.
     *
     * @param g grid, g(i, j): i station from inlet to outlet, j stream line from hub to shroud
     * @throw std::invalid_argument if the grid has less than 3 stations or 3 stream lines
     */
    template <typename T>
    auto make_grid_info(MeridionalGrid<T> g)
    {
        // nRows() divides by the number of columns: an empty grid must not reach it
        size_t nj = g.size() ? g.nCols() : 0;
        size_t ni = nj ? g.nRows() : 0;
        if (ni < 3 || nj < 3)
            throw std::invalid_argument("yams: the meridional grid must have at least 3 x 3 points");
        auto g_metrics = Grid2dMetrics<T>{ni,nj};
        compute_grid_metrics(g,g_metrics,fm,fl);

        auto gi = GridInfo<T>{
                .g = std::make_shared<  MeridionalGrid<T> >(std::move(g)),
                .g_metrics = std::make_shared< Grid2dMetrics<T> >( g_metrics ),
                .d_ksi = 1. / (ni-1.),
                .d_eth = 1. / (nj-1.),
                .ni = ni,
                .nj = nj,
            };

        return std::make_shared<GridInfo<T>>( gi );
    }

    /**
     * @brief Make a meridional grid from (z, r) points, i (station) varying fastest.
     *
     * Same point order as a VTK structured grid of dimensions (ni, nj).
     */
    template <typename T, typename Point>
    auto make_meridional_grid(const std::vector<Point> &pts, size_t ni, size_t nj) -> MeridionalGrid<T>
    {
        if (pts.size() != ni * nj)
            throw std::invalid_argument("yams: the number of points is not ni x nj");
        MeridionalGrid<T> g(ni, nj);
        for (size_t j{}; j < nj; j++)
            for (size_t i{}; i < ni; i++)
            {
                g(i, j).x = pts[i + ni * j][0];
                g(i, j).y = pts[i + ni * j][1];
            }
        return g;
    }

    /**
     * @brief Make a solver case on a grid, with the metal angle of each blade row given by k(m, l).
     */
    template <typename T, typename F>
    auto make_solver_case( MeridionalGrid<T> grid,  const std::vector< std::tuple< BladeInfo<T> , F > > &bld_info_lst )
    {
        SolverCase<T> solver_case{};
        solver_case.gi = make_grid_info<T>(std::move(grid));
        size_t iB{};
        auto &g = *(solver_case.gi->g);
        for(const auto &[ bld_info, f_k] : bld_info_lst)
        {
            solver_case.bld_info_lst.push_back(bld_info);

            for( auto i{bld_info.i1} ; i <= bld_info.i2; i++  )
            {
                auto m = ( i - bld_info.i1 ) / T( bld_info.i2 - bld_info.i1 );
                for( size_t j{}; j < solver_case.gi->nj; j++ )
                {
                    auto l = j / T(solver_case.gi->nj -1 );
                    g(i,j).k = f_k(m,l);
                    g(i,j).iB = iB;
                }
            }
            iB++;
        }
        return solver_case;
    }

    template <typename T>
    auto apply_blade_info(SolverCase<T> &solver_case, bool correlation = true)
    {
        auto nj = solver_case.gi->nj;
        auto &g = *(solver_case.gi->g);
        size_t iB{};
        const auto deg= 180 / std::numbers::pi_v<T>;
        for(auto &bld_info : solver_case.bld_info_lst)
        {
            for( auto i{bld_info.i1} ; i <= bld_info.i2; i++  )
            {
                for( size_t j{}; j < nj; j++ )
                {
                    auto u = ( g(i,j).m - g(bld_info.i1,j).m ) / ( g(bld_info.i2,j).m - g(bld_info.i1,j).m );
                    auto v = ( g(i,j).l - g(i,0).l ) / ( g(i,nj-1).l - g(i,0).l );
                    if(bld_info.k)
                        g(i,j).k = bld_info.k(u,v);
                    if(bld_info.tb)
                    {
                        auto r  = g(i, j).y;
                        auto tb_= bld_info.z_ * bld_info.tb(u, v) / std::cos( g(i,j).k ); // projected total thickness
                        g(i, j).th_ = tb_ / r; // effective tangential span
                    }
                    if(bld_info.eps)
                    {
                        g(i, j).eps = bld_info.eps(u, v);
                    }
                    g(i,j).iB = iB;
                }
            }
            // compute effective deviation
            // (in DIRECT mode only: a designed row has no metal angle yet)
            if(bld_info.compute_dev && correlation && bld_info.mode == MeridionalBladeMode::DIRECT)
            {
                auto i1 = bld_info.i1;
                auto i2 = bld_info.i2;
                std::vector<T> dev(nj), v(nj);
                // the row's deviation model, or the plugins' default one (throws
                // without any: blademodels.h)
                const auto model = bld_info.deviation_model ? bld_info.deviation_model
                                                            : std::function<double(const yams_deviation_input *)>(blade_models::deviation().deviation);
                for (size_t j{}; j < nj; j++)
                {
                    auto v_ = (g(i2, j).l - g(i2, 0).l) / (g(i2, nj - 1).l - g(i2, 0).l);
                    auto k1 = g(i1, j).k * deg;
                    auto k2 = g(i2, j).k * deg;
                    auto gam = bld_info.gauge ? bld_info.gauge(v_) : 0.5 * (k1 + k2);
                    // (not sgn: a blade without stagger would lose its angles)
                    const T sng = gam < 0 ? -1 : 1;
                    k1 *= sng;
                    k2 *= sng;
                    gam*= sng;
                    auto b1 = std::max<T>(0,g(i1, j).bet * deg * sng);
                    auto th = k1 - k2;
                    auto cax = g(i2, j).m - g(i1, j).m;
                    auto c = cax / std::cos(gam / deg); // gam is in degrees, as k1 and k2 here
                    auto s = g(i2, j).y * 2 * std::numbers::pi_v<T> / bld_info.z_;
                    auto sig = c / s;
                    auto a = bld_info.max_cam_pos ? bld_info.max_cam_pos(v_) : 0.44;
                    auto tb = bld_info.max_thickness ? bld_info.max_thickness(v_) : 0.1 * c;
                    auto Vm1 = g(i1, j).Vm;
                    auto Vm2 = g(i2, j).Vm;
                    auto Ksh = bld_info.Ksh;
                    v[j] = v_;
                    // The model's deviation adds to the trailing edge's angle
                    // counted with the stagger: beta2 = k2 + sng d. The solver adds
                    // deviation_sign(k1, k2) dev (BladeInfo::dev, positive for less
                    // turning): the same for a camber of the stagger's sign, a
                    // compressor's section; for the other sign and across no camber,
                    // dev takes the sign that keeps the model's angle.
                    const yams_deviation_input in{double(b1), double(k1), double(sig), double(th), double(gam), double(a),
                                                  double(c), double(tb), double(Vm1), double(Vm2), double(Ksh)};
                    const double d = model(&in);
                    if (!std::isfinite(d))
                        throw std::invalid_argument("yams: blade row " + bld_info.name + "'s deviation model gave no deviation");
                    dev[j] = sng * deviation_sign(g(i1, j).k, g(i2, j).k) * T(d) / deg;
                }
                gbs::BSCfunction<T> f_dev = gbs::interpolate(dev, v, 1);
                bld_info.dev = f_dev;
            }
            iB++;
        }
    }

    /**
     * @brief Make a solver case on a grid, the blade rows being fully described by their BladeInfo.
     */
    template <typename T>
    auto make_solver_case( MeridionalGrid<T> grid,  const std::vector< BladeInfo<T> > &bld_info_lst )
    {
        SolverCase<T> solver_case{};
        solver_case.gi = make_grid_info<T>(std::move(grid));
        for(const auto &bld_info : bld_info_lst)
        {
            solver_case.bld_info_lst.push_back(bld_info);
        }
        apply_blade_info(solver_case,false);
        return solver_case;
    }
}
