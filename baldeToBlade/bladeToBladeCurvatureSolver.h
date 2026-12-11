#pragma once
#include <gbs/curves>
#include <gbs/bscapprox.h>
#include <gbs/bscanalysis.h>
#include <matrix/tridiagonal.h>
#include <numbers>
#include <gbs/execution.h>
#include <parallel.h>
#include <gas/gasModel.h>
#include <curvaturemethod.h>

namespace yams
{

    template <typename T>
    using vector = std::vector<T>;

    template <typename T>
    struct BladeToBladeCurvatureSolverData
    {
        size_t ni,nj;
        vector<T> W;  // Relative velocity
        vector<T> V;  // Absolute velocity
        vector<T> U;  // Blade tangential velocity
        vector<T> M;  // Absolute Mach number
        vector<T> MW; // Relative Mach number
        vector<T> Vm; // Meridional velocity
        vector<T> Vu; // Tangential absolute velocity
        vector<T> Wu; // Tangential relative velocity
        vector<T> TS; // Static temp
        vector<T> TT; // Total temp
        vector<T> PS; // Total press
        vector<T> PT; // Total press
        vector<T> H;  // Enthalpy
        vector<T> S;  // Entropy
        vector<T> R;  // Density
        vector<T> Q;  // Accumulated mass flow
        vector<T> W1; // W + d_theta * d_W / d_th
        vector<T> W2; // W + d_theta * d_W1 / d_th
        vector<T> G1; // d_Vm / d_m
        vector<T> G2; // d_S_ / d_m
        vector<T> G3; // d_r^2Vm / d_m
        BladeToBladeCurvatureSolverData() = default;
        BladeToBladeCurvatureSolverData(size_t ni, size_t nj) : ni{ni}, nj{nj}
        {
            auto n = ni * nj;
            M.resize(n);
            MW.resize(n);
            W.resize(n);
            V.resize(n);
            U.resize(n);
            Vm.resize(n);
            Vu.resize(n);
            Wu.resize(n);
            TS.resize(n);
            TT.resize(n);
            PS.resize(n);
            PT.resize(n);
            H.resize(n);
            S.resize(n);
            R.resize(n);
            Q.resize(n);
            W1.resize(n);
            W2.resize(n);
            G1.resize(n);
            G2.resize(n);
            G3.resize(n);
        }
    };

    template <typename T>
    struct BladeToBladeCurvatureSolverMesh
    {
        size_t ni, nj;
        vector<T> U;
        vector<T> M;
        vector<T> TH;
        vector<T> DTH;
        vector<T> R;
        vector<T> Z;
        /// stream sheet thickness: radial (setDr), or normal to the stream line
        /// (setThickness, BladeToBladeCurvatureSolver::tau_normal)
        vector<T> TAU;
        vector<T> BT;  // beta = atan(Wu,Vm)
        vector<T> RTB; // r * tan( beta )
        vector<T> CB;  // Cos( beta )
        vector<T> SB;  // Sin( beta )
        vector<T> PH;  // atan( d_r / d_z )
        vector<T> SP;  // Sin( phi )
        vector<T> CP;  // Cos( phi )
        vector<T> G1;  // d_th / d_m
        vector<T> G2;  // d_(r*tan(beta)) / d_m
        // vector<T> G2; // d_r / d_m
        // vector<T> G3; // d2_th / d_m2
        vector<T> G4; // dr / dm
        BladeToBladeCurvatureSolverMesh() = default;
        BladeToBladeCurvatureSolverMesh(size_t ni, size_t nj) : ni{ni}, nj{nj}
        {
            auto n = ni * nj;
            R.resize(n);
            Z.resize(n);
            TH.resize(n);
            DTH.resize(n);
            TAU.resize(n);
            M.resize(n);
            U.resize(n);
            BT.resize(n);
            RTB.resize(n);
            CB.resize(n);
            SB.resize(n);
            PH.resize(n);
            SP.resize(n);
            CP.resize(n);
            G1.resize(n);
            G2.resize(n);
            // G3.resize(n);
            G4.resize(n);
        }
    };

    template <typename T>
    class BladeToBladeCurvatureSolver
    {
    private:
        // Geom info
        BladeToBladeCurvatureSolverData<T> dat;
        BladeToBladeCurvatureSolverMesh<T> msh;
        size_t ni{}, nj{}, jLe{}, jTe{}, i0{};
        vector<size_t> computational_planes_offsets;
        vector<size_t> stream_lines_indices;
        std::shared_ptr<gbs::Curve<T, 2>> stream_line;
        gbs::BSCfunction<T> abs_cur;
        // Stage info
        size_t z_;
        // the mass flow and the rotation speed: a stator with no flow until set (left
        // uninitialised, a solver without setRotationSpeed turned at whatever speed
        // the memory held)
        T Mf{};
        T omg{};
        // Gas: the meridional solver's model (R and cp, gamma follows)
        PerfectGas<T> gas_;
        // Stagnation line fix
        bool fix_stag_le{true};
        /// whether TAU is the thickness normal to the stream line (setThickness) rather
        /// than radial (setDr): the mass flow takes TAU itself rather than TAU cos(phi)
        bool tau_normal{false};
        bool fix_stag_te{true};
        // Blockage
        // Iteration budget of computeW, mass flow reductions included
        size_t max_compressibility_iterations{5000};
        // Outcome of the last computeW
        size_t iterations_{};
        bool converged_{false};
        T blockage_mass_flow_reduction_factor{0.999};
        vector<T> compressibility_residual;
        vector<T> compressibility_residual_avg;
        std::vector<T> residual_per_le_max;
        std::vector<T> residual_per_te_max;
        std::vector<T> residual_geom_max;
        // W newton solve on computation plane
        T eps_newton = 1e-3;
        T tol_rel_mf = 1e-4;
        // At 1e-3 the peak relative speed still depends on the relaxation (299 m/s
        // with 0.02, 316 with 0.01 on solver.base_novak); at 1e-4 it is within 0.5 %.
        // The geometric residual floors at about 3e-5 (fraction of the pitch).
        T tol_th     = 1e-4;
        T tol_rho    = 1e-4;
        size_t max_iter_newton{100};
        // Geometric relaxation of the stream lines, on solver.base_novak: 0.03 and
        // above diverge; to the 1e-4 tolerances 0.02 takes 4075 iterations, 0.015
        // 3001, 0.01 2377, 0.0075 2096.
        T RF{0.01};
        // The stream lines' curvature term d(r tan beta)/dm, r tan beta = r^2 dtheta/dm
        // (CurvatureMethod, as the meridional solver's): the double differentiation,
        // two centred derivatives, is blind to a zigzag from one plane to the next
        // (its stencil joins j - 2, j and j + 2), which then stays in a converged
        // solution; the three-point second derivative sees it. DoubleDifferentiation
        // by default, as it always was: on solver.base_novak, near choke (relative
        // Mach 0.98), Blended and ThreePoint do not converge whatever the relaxation
        // (0.01 to 0.004: mass flow reduced, relative Mach above 1.5).
        CurvatureMethod curvature{CurvatureMethod::DoubleDifferentiation};
        T curvature_blend{0.2};
        T RF_per{0.3};
        T RF_rho{0.01};
        std::vector<T> residual_geom;
        //**************
        void f_grad(vector<T> &G, const vector<T> &Y, const vector<T> &X);
        
        void computeFlowData();
        void computeFlowGrads();
        void computeVm();
        void computeW(size_t id_start);
        void computeW(size_t id_start, T Wi);
        T evalMassFlow(size_t id_start);
        auto fixFlowPeriodicity(const vector<size_t> &j_stations);
        void balanceMassFlow(size_t id_start);

    public:
        // getters
        std::array<size_t,2> dimensions() const {return {ni,nj};}
        const auto &mesh() const { return msh; }
        const auto &data() const { return dat; }
        size_t periodicity() const { return z_; }
        const PerfectGas<T> &gas() const { return gas_; }
        T fullBladePassageMassFlow() const { return Mf * z_;}
        T rotationSpeed() { return omg;}
        size_t leadingEdgeIndex() const {return jLe;}
        size_t trailingEdgeIndex() const {return jTe;}
        const auto & meridionalStreamLine() const {return *stream_line;}
        T compressibilityRelTol() const {return tol_rho;}
        T geomRelTol() const {return tol_th;}
        T massFlowRelTol() const {return tol_rel_mf;}
        T relaxFactorGeom() const {return RF;}
        T relaxFactorPeriodic() const {return RF_per;}
        T relaxFactorCompressibility() const {return RF_rho;}
        bool fixUpStreamFlowPeriodicity() const {return fix_stag_le;}
        bool fixDownStreamFlowPeriodicity() const {return fix_stag_te;}
        size_t maxConvergenceIterations() const {return max_compressibility_iterations;}
        /// Iterations of the last computeW, mass flow reductions included
        size_t iterations() const {return iterations_;}
        /// Whether the last computeW stopped on its tolerances, with finite
        /// residuals, rather than on maxConvergenceIterations
        bool converged() const {return converged_;}
        const auto & compressibilityResidualAverage() const {return compressibility_residual_avg;}
        const auto & periodicityUpStreamResidual() const {return residual_per_le_max;}
        const auto & periodicityDownStreamResidual() const {return residual_per_te_max;}
        const auto & geomResidualMax() const {return residual_geom_max;}
        // setters
        void setFullBladePassageMassFlow(T mf) { Mf = mf / z_; }
        void setPeriodicity(size_t n)
        {
            auto mf =fullBladePassageMassFlow();
            z_ = n;
            setFullBladePassageMassFlow(mf);
        }
        void setRotationSpeed(T rdPerSec) { omg = rdPerSec; }
        /// The curvature method of the stream lines and, for Blended, the share of the
        /// three-point second derivative (as the meridional solver's GridInfo::curvature).
        /// Here ThreePoint is the second derivative of theta along each stream line over
        /// a plane and its neighbours, d(r tan beta)/dm = 2 r r' theta' + r^2 theta'';
        /// the meridional stability analysis (max_relax_constant) is not this solver's.
        /// @throw std::invalid_argument for Blended with a share outside [0, 1]
        void setCurvature(CurvatureMethod method, T blend = 0.2)
        {
            three_point_share(method, blend);
            curvature = method;
            curvature_blend = blend;
        }
        CurvatureMethod curvatureMethod() const { return curvature; }
        T curvatureBlend() const { return curvature_blend; }
        /// The fluid of the meridional run (MeridionalProblem::gas)
        /// @throw std::invalid_argument for a gas that is not one (PerfectGas::validate);
        /// the solver keeps its gas then
        void setGas(const PerfectGas<T> &gas) { gas.validate(); gas_ = gas; }
        void setCp(T cp) { auto g = gas_; g.cp = cp; setGas(g); }
        void setGasConstant(T RG) { auto g = gas_; g.R = RG; setGas(g); }
        /// gamma follows from R and cp: sets cp = gamma R / (gamma - 1) with the current R
        /// (so setCp after setGamma changes gamma again)
        /// @throw std::invalid_argument unless Gamma > 1
        void setGamma(T Gamma)
        {
            if (!(Gamma > 1))
                throw std::invalid_argument("yams: gamma must be above 1");
            auto g = gas_;
            g.cp = Gamma * g.R / (Gamma - 1);
            setGas(g);
        }
        void setPtIn(T Pt){for( size_t i {}; i <ni; i++) dat.PT[i]=Pt;}
        void setTtIn(T Tt){for( size_t i {}; i <ni; i++) dat.TT[i]=Tt;}
        void setFixUpStreamFlowPeriodicity(bool tog) { fix_stag_le = tog;}
        void setFixDownStreamFlowPeriodicity(bool tog) { fix_stag_te = tog;}
        void setMaxConvergenceIterations(size_t m){max_compressibility_iterations=m;}
        void setCompressibilityRelTol( T tol ) {tol_rho=tol;}
        void setGeomRelTol( T tol ) {tol_th=tol;}
        void setMassFlowRelTol( T tol ) {tol_rel_mf=tol;}
        void setRelaxFactorGeom(T r) {RF = r;}
        void setRelaxFactorPeriodic(T r) {RF_per = r;}
        void setRelaxFactorCompressibility(T r){RF_rho = r;}

        void computeMeshData();
        void computeW();
        auto applyDeltaStagnationLineDownStream(const vector<T> &DELTA_TH);
        auto applyDeltaStagnationLineUpStream(const vector<T> &DELTA_TH);
        /// The stream sheet thickness of each plane, radial: the thickness normal to the
        /// stream line over |cos(phi)|, not defined where the stream line is radial
        /// (setThickness then)
        void setDr(const std::vector<T> &dr)
        {
            tau_normal = false;
            for (size_t j{}; j < nj; j++)
            {
                auto tau = dr[j];
                for (size_t i{}; i < ni; i++)
                {
                    msh.TAU[i + ni * j] = tau;
                }
            }
        }
        /// The stream sheet thickness of each plane, normal to the stream line: any
        /// stream line, axial, mixed or radial
        void setThickness(const std::vector<T> &b)
        {
            setDr(b);
            tau_normal = true;
        }

        BladeToBladeCurvatureSolver() = default;
        BladeToBladeCurvatureSolver(
            const gbs::points_vector<T,2> &pts, size_t n_computation_planes,
            const std::shared_ptr<gbs::Curve<T, 2>> &stream_line,
            size_t n_blades,
            size_t j_le,
            size_t j_te
            );
    };

    template <typename T>
    BladeToBladeCurvatureSolver<T>::BladeToBladeCurvatureSolver(
        const gbs::points_vector<T,2> &pts, size_t n_computation_planes,
        const std::shared_ptr<gbs::Curve<T, 2>> &stream_line,
        size_t n_blades, size_t j_le, size_t j_te) : stream_line{stream_line}, z_{n_blades}, jLe{j_le}, jTe{j_te}
    {
        auto n = pts.size();
        if (n % n_computation_planes != 0)
        {
            throw std::invalid_argument("Wrong array size.");
        }
        nj = n_computation_planes;
        ni = n / n_computation_planes;
        // i0 = (ni-1)/2+1;
        dat = BladeToBladeCurvatureSolverData<T>{ni, nj};
        std::fill(dat.W.begin(), dat.W.end(), 10.);
        msh = BladeToBladeCurvatureSolverMesh<T>{ni, nj};
        std::fill(msh.TAU.begin(), msh.TAU.end(), .1);
        std::fill(dat.R.begin(), dat.R.end(), 1.255);
        std::fill(dat.TS.begin(), dat.TS.end(), 288.15);
        std::fill(dat.TT.begin(), dat.TT.end(), 288.15);
        std::fill(dat.PT.begin(), dat.PT.end(), 1e5);
        std::fill(dat.H.begin(), dat.H.end(), 288.15 * gas_.cp); // inlet plane: computeFlowData

        residual_geom = std::vector(nj, 0.);

        abs_cur = gbs::abs_curv(*stream_line);

        auto [u1, u2] = stream_line->bounds();
        // #pragma omp parallel for
        for (int i{}; i <n; i++)
        {
            auto [u, th] = pts[i];
            auto [z, r] = stream_line->value(u);
            auto m = gbs::length(*stream_line, u1, u);
            msh.U[i] = u;
            msh.M[i] = m;
            msh.R[i] = r;
            msh.Z[i] = z;
            msh.TH[i] = th;
        }


        for (size_t j{}; j < nj; j++)
        {
            computational_planes_offsets.push_back(j * ni);
        }
        for(size_t i{}; i < ni; i++)
        {
            stream_lines_indices.push_back(i);
        }
        computeMeshData();
    }

    template <typename T>
    void BladeToBladeCurvatureSolver<T>::f_grad(vector<T> & G, const vector<T> &Y, const vector<T> &X)
    {
        int nm = Y.size();

        for (int j{}; j < nj; j++)
        {
            int jOffset = j * ni;
            int jOffset1 = std::max<int>(0, jOffset - ni);
            int jOffset2 = std::min<int>(nm - ni, jOffset + ni);
            // #pragma omp parallel for
            for (int i{}; i < ni; i++)
            {
                G[i + jOffset] = (Y[i + jOffset2] - Y[i + jOffset1]) / (X[i + jOffset2] - X[i + jOffset1]);
            }
        }
    }

    template <typename T>
    void BladeToBladeCurvatureSolver<T>::computeMeshData()
    {
        // abs_cur, the inverse of the arc length, is a fit: it overshoots the curve
        // bounds at its ends (1.000045 on a unit segment), hence the clamp on the
        // parameter. The mass flow balance moves the nodes along m: they are kept on
        // the stream line, so that m, used by the gradients, stays the length at
        // their (z, r).
        auto [u1, u2] = stream_line->bounds();
        auto [m1, m2] = abs_cur.bounds();
        auto n = ni * nj;
        for (size_t i{}; i < n; i++)
        {
            msh.M[i] = std::clamp<T>(msh.M[i], m1, m2);
            auto u = std::clamp<T>(abs_cur(msh.M[i]), u1, u2);
            auto [z, r] = stream_line->value(u);
            msh.U[i] = u;
            msh.R[i] = r;
            msh.Z[i] = z;
        }
        // compute beta
        f_grad(msh.G1, msh.TH, msh.M);
        transform(
            GBS_PAR_EXEC
            msh.G1.begin(), msh.G1.end(),
            msh.R.begin(),
            msh.BT.begin(),
            [](auto g, auto r)
            { return atan(r * g); });
        transform(
            GBS_PAR_EXEC
            msh.BT.begin(), msh.BT.end(),
            msh.R.begin(),
            msh.RTB.begin(),
            [](auto beta, auto r)
            { return r * tan(beta); });
        // eval geom grads: d(r tan beta)/dm by the curvature method
        f_grad(msh.G2, msh.RTB, msh.M);
        if (const T w3 = three_point_share(curvature, curvature_blend); w3 > 0.)
        {
            // three-point: d(r^2 theta')/dm = 2 r r' theta' + r^2 theta'', theta'' over the
            // plane and its neighbours (spacing not uniform); at the end planes, the
            // neighbour's second derivative (as compute_curvature)
            auto d2 = [this](size_t i, size_t j)
            {
                const auto a = i + ni * (j - 1), b = i + ni * j, c = i + ni * (j + 1);
                const T hm = msh.M[b] - msh.M[a], hp = msh.M[c] - msh.M[b];
                return 2. * ((msh.TH[c] - msh.TH[b]) / hp - (msh.TH[b] - msh.TH[a]) / hm) / (hm + hp);
            };
            for (size_t j = 0; j < nj; j++)
                for (size_t i = 0; i < ni; i++)
                {
                    const auto id = i + ni * j;
                    const size_t jc = std::clamp<size_t>(j, 1, nj - 2);
                    const auto ja = j > 0 ? id - ni : id, jb = j + 1 < nj ? id + ni : id;
                    const T dr = (msh.R[jb] - msh.R[ja]) / (msh.M[jb] - msh.M[ja]);
                    const T r = msh.R[id];
                    const T k3 = 2. * r * dr * msh.G1[id] + r * r * d2(i, jc);
                    msh.G2[id] = (1. - w3) * msh.G2[id] + w3 * k3;
                }
        }
        // the stream line's slope phi = atan2(dr/dm, dz/dm): any direction, radial
        // or z decreasing (atan(dr/dz) is neither)
        f_grad(msh.G4, msh.R, msh.M);
        {
            vector<T> dz_dm(msh.G4.size());
            f_grad(dz_dm, msh.Z, msh.M);
            transform(
                GBS_PAR_EXEC
                msh.G4.begin(), msh.G4.end(),
                dz_dm.begin(),
                msh.PH.begin(),
                [](auto d_r_d_m, auto d_z_d_m)
                { return atan2(d_r_d_m, d_z_d_m); });
        }
        // angles trigonometry
        transform(
            GBS_PAR_EXEC
            msh.PH.begin(), msh.PH.end(),
            msh.SP.begin(),
            [](auto phi)
            { return sin(phi); });
        transform(
            GBS_PAR_EXEC
            msh.PH.begin(), msh.PH.end(),
            msh.CP.begin(),
            [](auto phi)
            { return cos(phi); });
        transform(
            GBS_PAR_EXEC
            msh.BT.begin(), msh.BT.end(),
            msh.CB.begin(),
            [](auto beta)
            { return cos(beta); });
        transform(
            GBS_PAR_EXEC
            msh.BT.begin(), msh.BT.end(),
            msh.SB.begin(),
            [](auto beta)
            { return sin(beta); });
        std::for_each(
            GBS_PAR_EXEC
            computational_planes_offsets.begin(),
            computational_planes_offsets.end(),
            [ni=ni, &DTH=msh.DTH, &TH=msh.TH](auto id_start)
                { 
                    auto id_end = id_start + ni - 1;
                    for(size_t id{id_start+1}; id <= id_end; id++)
                        DTH[id] = TH[id] - TH[id-1];
                }
        );
    }

    template <typename T>
    void BladeToBladeCurvatureSolver<T>::computeFlowData()
    {
        computeVm();

        const auto Cp = gas_.cp;
        const auto ga = gas_.gamma();
        const auto ga_ = ga / (ga - 1);
        // the inlet plane's total enthalpy follows its total temperature and the
        // gas (both set after the construction: setTtIn, setGas)
        for (size_t i{}; i < ni; i++)
            dat.H[i] = Cp * dat.TT[i];
        for (int j{0}; j < nj; j++)
        {
            int jOffset = j * ni;
            int jOffset2 = jOffset + ni;
            for (int id{jOffset}; id < jOffset2; id++)
            {
                auto U = msh.R[id] * omg;
                auto Wu = msh.SB[id] * dat.W[id];
                auto Vu = Wu + U;
                dat.V[id] = std::sqrt(Vu * Vu + dat.Vm[id] * dat.Vm[id]);
                dat.Vu[id] = Vu;
                dat.Wu[id] = Wu;
                dat.U[id] = U;
            }
        }
        for (int j{1}; j < nj; j++)
        {
            int jOffset = j * ni;
            int jOffset2 = jOffset + ni;
            for (int id{jOffset}; id < jOffset2; id++)
            {
                T DH = 0;
                // if(j > jLe && j <= jTe)
                // if(j > jLe )
                {
                    DH = dat.U[id] * dat.Vu[id] - dat.U[id - ni] * dat.Vu[id - ni];
                }
                dat.H[id] = dat.H[id - ni] + DH;
                dat.TT[id] = dat.TT[id - ni] + DH / Cp;
                dat.PT[id] = dat.PT[id - ni] * std::pow(dat.TT[id] / dat.TT[id - ni], ga_); // when applying losses use leading edge
            }
        }
        for (int j{0}; j < nj; j++)
        {
            int jOffset = j * ni;
            int jOffset2 = jOffset + ni;
            for (int id{jOffset}; id < jOffset2; id++)
            {
                dat.TS[id] = dat.TT[id] - dat.V[id] * dat.V[id] / 2 / Cp;
                // Mach numbers at the static temperature of this iteration
                auto a = gas_.sound_speed(dat.TS[id]);
                dat.M[id] = dat.V[id] / a;
                dat.MW[id] = dat.W[id] / a;
                dat.PS[id] = dat.PT[id] * std::pow(dat.TS[id] / dat.TT[id], ga_);
                auto rho_new = gas_.rho(dat.TS[id], dat.PS[id]);
                dat.R[id] = dat.R[id] + RF_rho * (rho_new-dat.R[id]);
                dat.S[id] = gas_.entropy(dat.TS[id], dat.PS[id]);
            }
        }

    }

    template <typename T>
    void BladeToBladeCurvatureSolver<T>::computeFlowGrads()
    {
        f_grad(dat.G1, dat.Vm, msh.M);
        f_grad(dat.G2, dat.S, msh.M);
        vector<T> Vec(ni*nj);
        std::transform(
            msh.R.begin(), msh.R.end(),
            dat.Vm.begin(),
            Vec.begin(),
            [](T r, T Vm){return r*r*Vm;}
        );
        f_grad(dat.G3, Vec, msh.M);
    }

    template <typename T>
    void BladeToBladeCurvatureSolver<T>::computeVm()
    {
        std::transform(
            GBS_PAR_EXEC
            dat.W.begin(), dat.W.end(),
            msh.BT.begin(),
            dat.Vm.begin(),
            [](auto W, auto beta)
            { return W * cos(beta); });
    }

    template <typename T>
    void BladeToBladeCurvatureSolver<T>::computeW()
    {
        auto Mf_min = Mf*0.3;
        auto d_Mf   = Mf*0.01;
        T residual_per_le{1}, residual_per_te{1}, residual_rho{1}, residual_geom_{1};
        // One budget for the whole call: a mass flow reduction does not restart
        // it, or a case that gives NaN again after each reduction would run up
        // to 70 times max_compressibility_iterations.
        size_t i{};
        for (
            ; 
            i < max_compressibility_iterations && (
                residual_rho > tol_rho ||
                residual_per_le>tol_th ||
                residual_per_te>tol_th ||
                residual_geom_  >tol_th
            );
            i++
            )
        {
            // Compute W profile on each plane
            // (detail::par_for: an exception must not escape a parallel algorithm)
            detail::par_for(computational_planes_offsets.size(),
                [this](size_t k)
                { this->computeW(computational_planes_offsets[k]); });
            // Update energy and compressibility
            compressibility_residual = {dat.R};
            computeFlowData();
            // compressibility_residual = {dat.G1};
            computeFlowGrads();
            // Eval flow convergence
            std::transform(
                GBS_PAR_EXEC
                compressibility_residual.begin(), compressibility_residual.end(),
                dat.R.begin(),
                // dat.G1.begin(),
                compressibility_residual.begin(),
                [](auto rho_prev, auto rho)
                { return std::abs((rho_prev - rho) / rho); });
            residual_rho = std::reduce(
                                GBS_PAR_EXEC compressibility_residual.begin(), compressibility_residual.end()) /
                            compressibility_residual.size();
            // std::cout << residual_rho << std::endl;
            compressibility_residual_avg.push_back( residual_rho );

            if (std::isnan(residual_rho) && Mf >= Mf_min )
            {
                std::fill(dat.W.begin(), dat.W.end(), 10.);
                // computeFlowData();
                std::fill(dat.Vm.begin(), dat.Vm.end(), 0.);
                std::fill(dat.TS.begin(), dat.TS.end(), 0.);
                std::fill(dat.G1.begin(), dat.G1.end(), 0.);
                std::fill(dat.G2.begin(), dat.G2.end(), 0.);
                std::fill(dat.G3.begin(), dat.G3.end(), 0.);
                std::fill(dat.R.begin(), dat.R.end(), dat.R.front()); // TODO improve reset
                std::cout << "Reducing Mass-Flow from " << Mf * z_ << " to ";
                // Mf *= blockage_mass_flow_reduction_factor;
                Mf -= d_Mf;
                std::cout << Mf * z_ << std::endl;
            }
            else{

                // Fix periodicity

                if(fix_stag_le)
                {
                    vector<size_t> j_stations_le;
                    for (auto j{jLe}; --j > 0;)
                        j_stations_le.push_back(j);
                    residual_per_le = fixFlowPeriodicity(j_stations_le);
                    residual_per_le_max.push_back(residual_per_le);
                }
                else{
                    residual_per_le = 0;
                }
                if(fix_stag_te)
                {
                    vector<size_t> j_stations_te;
                    for (auto j{jTe + 1}; j < nj - 1; j++)
                        j_stations_te.push_back(j);
                    residual_per_te = fixFlowPeriodicity(j_stations_te);
                    residual_per_te_max.push_back(residual_per_te);
                }
                else{
                    residual_per_te = 0;
                }

                // std::cout << "residual_per_le: " << residual_per_te << " residual_per_te: " << residual_per_te << std::endl;

                detail::par_for(computational_planes_offsets.size() - 1,
                    [this](size_t k){
                        this->balanceMassFlow(computational_planes_offsets[k + 1]);
                    }
                );
                // residual_geom_ = *std::max_element(residual_geom.begin(), residual_geom.end());
                residual_geom_ =  std::reduce(residual_geom.begin(), residual_geom.end(), T{}, [](auto a, auto b) { return std::abs(a) + std::abs(b);}) / residual_geom.size();
                residual_geom_max.push_back( residual_geom_ );
                // std::cout << "residual_geom: " << *std::max_element(residual_geom.begin(), residual_geom.end()) << std::endl;
                
                computeMeshData();
            }
        }
        iterations_ = i;
        // a NaN residual compares false with its tolerance: check it is finite
        auto within = [](T r, T tol) { return std::isfinite(r) && r <= tol; };
        converged_ = within(residual_rho, tol_rho) && within(residual_per_le, tol_th) &&
                     within(residual_per_te, tol_th) && within(residual_geom_, tol_th);
    }

    template <typename T>
    T BladeToBladeCurvatureSolver<T>::evalMassFlow(size_t id_start)
    {
        auto id_end = id_start + ni - 1;
        dat.Q[id_start] = 0.; // origin of this plane (planes run in parallel)
        vector<T> q(ni);
        for (size_t id{id_start}; id <= id_end; id++)
        {
            const T b = tau_normal ? msh.TAU[id] : msh.CP[id] * msh.TAU[id]; // normal to the stream line
            q[id - id_start] = dat.R[id] * dat.W[id] * msh.CB[id] * b * msh.R[id];
        }
        
        for (size_t i{1}; i < ni; i++)
        {
            dat.Q[id_start + i] = dat.Q[id_start + i -1] + (msh.TH[id_start + i] - msh.TH[id_start + i - 1]) * (q[i] + q[i - 1]) / 2;
        }
        return dat.Q[id_end];
    }

    template <typename T>
    void BladeToBladeCurvatureSolver<T>::computeW(size_t id_start)
    {
        auto err_mf = tol_rel_mf * 10.;
        size_t id0_integration = id_start;
        T Wi = dat.W[id0_integration];
        size_t count{};
        // T Wmin{1.};
        while (err_mf > tol_rel_mf && count < max_iter_newton)
        {
            computeW(id_start, Wi - eps_newton);
            // computeFlowData();
            auto mf_pre = evalMassFlow(id_start);
            computeW(id_start, Wi);
            auto mf_ = evalMassFlow(id_start);
            // Wi = std::max(
            //     Wi - eps_newton * (mf_ - Mf) / (mf_ - mf_pre),
            //     Wmin
            // );
            Wi = Wi - eps_newton * (mf_ - Mf) / (mf_ - mf_pre),
            err_mf = fabs(mf_ - Mf) / Mf;
            count++;
        }
    }

    template <typename T>
    void BladeToBladeCurvatureSolver<T>::computeW(size_t id_start, T Wi)
    {

        auto id_end = id_start + ni - 1;
        dat.W[id_start + i0] = Wi;
//*************** successful aggressive vectorization *****************//
        // const auto &W   = dat.W;
        // const auto &CB  = msh.CB;
        // const auto &SB  = msh.SB;
        // const auto &SP  = msh.SP;
        // const auto &MG2 = msh.G2;
        // const auto &DG1 = dat.G1;
        // const auto &DG2 = dat.G2;
        // const auto &TS  = dat.TS;
        // const auto &R   = msh.R;

        // for (size_t id{id_start + 1}; id <= id_end; id++)
        // {
        //     auto dth = msh.DTH[id];

        //     auto W = dat.W[id - 1];
        //     auto P_ = CB[id - 1] * CB[id - 1] * MG2[id - 1];
        //     auto Q_ = SB[id - 1] * DG1[id - 1] * R[id - 1] + 2 * omg * R[id - 1] * SP[id - 1] * CB[id - 1];
        //     auto R_ = TS[id - 1] * R[id - 1] * SB[id - 1] * CB[id - 1] * DG2[id - 1];

        //     auto R = W * P_ + Q_ + R_ / W;
        //     dat.W1[id] = W + dth *R;

        // }
        // for (size_t id{id_start + 1}; id <= id_end; id++)
        // {
        //     auto dth = msh.DTH[id];
            
        //     auto W1 = dat.W1[id];
        //     auto W = dat.W[id - 1];
        //     auto P_ = CB[id] * CB[id] * MG2[id];
        //     auto Q_ = SB[id] * DG1[id] * R[id] + 2 * omg * R[id] * SP[id] * CB[id];
        //     auto R_ = TS[id] * R[id] * SB[id] * CB[id] * DG2[id];

        //     auto R = W1 * P_ + Q_ + R_ / W1;

        //     dat.W2[id] = W + dth *R;
        // }

        // for (size_t id{id_start + 1}; id <= id_end; id++)
        // {
        //     dat.W[id] = ( dat.W1[id] + dat.W2[id] ) /2;
        // }
//**********************************************//
        auto f = [omg = omg,
                  &CB = msh.CB,
                  &SB = msh.SB,
                  &SP = msh.SP,
                  &MG2 = msh.G2,
                  &DG1 = dat.G1,
                  &DG2 = dat.G2,
                  &TS = dat.TS,
                  &R = msh.R
                ](auto W, auto id) // <- lambda to enable vectorization
        {
            auto P_ = CB[id] * CB[id] * MG2[id];
            auto Q_ = SB[id] * DG1[id] * R[id] + 2 * omg * R[id] * SP[id] * CB[id];
            auto R_ = TS[id] * R[id] * SB[id] * CB[id] * DG2[id];

            return W * P_ + Q_ + R_ / W;
        };

        for (size_t id{id_start + i0 + 1}; id <= id_end; id++)
        {
            auto dth = msh.DTH[id];
            dat.W1[id] = dat.W[id - 1] + dth * f(dat.W[id - 1], id - 1);
            dat.W[id] = (dat.W1[id] + (dat.W[id - 1] + dth * f(dat.W1[id], id))) / 2;
        }

        if(i0>0)
        {
            int id_min = id_start;
            for (int id = id_start + i0 - 1; id >= id_min; id--)
            {
                auto dth = msh.DTH[id];
                dat.W1[id] = dat.W[id + 1] - dth * f(dat.W[id + 1], id + 1);
                dat.W[id] = (dat.W1[id] + (dat.W[id + 1] - dth * f(dat.W1[id], id))) / 2;
            }
        }

        // std::transform(
        //     std::next(stream_lines_indices.begin()), stream_lines_indices.end(),
        //     std::next(dat.W.begin(),id_start + 1),
        //     [Wmin = T{1.},id_start, &msh = this->msh, &dat = this->dat, &f](size_t i)
        //     {
        //         auto id = id_start + i;
        //         auto dth = msh.DTH[id];
        //         dat.W1[id] = dat.W[id - 1] + dth * f(dat.W[id - 1], id - 1);
        //         return  std::max(
        //             (dat.W1[id] + (dat.W[id - 1] + dth * f(dat.W1[id], id))) / 2,
        //             Wmin
        //         );
        //     }
        // );

    }

    template<typename T>
    auto BladeToBladeCurvatureSolver<T>::applyDeltaStagnationLineDownStream(const vector<T> &DELTA_TH)
    {
        // DELTA_TH[k] belongs to the plane jTe + 1 + k; the planes past the last
        // station follow it (the bound excluded the last station).
        auto j_end = std::min(DELTA_TH.size() + jTe + 1, nj);
        auto delta_th{DELTA_TH.front()};
        for(auto j{jTe+1}; j < j_end; j++)
        {
            delta_th = DELTA_TH[j-jTe-1];
            for(size_t i{}; i < ni; i++)
            {
                msh.TH[i+ni*j] +=  delta_th*RF_per;
            }
        }
        for(auto j{j_end}; j < nj; j++)
        {
            for(size_t i{}; i < ni; i++)
            {
                msh.TH[i+ni*j] +=  delta_th*RF_per;
            }
        }

        // return std::abs(*std::max_element(DELTA_TH.begin(), DELTA_TH.end(),[](auto a, auto b) { return std::abs(a) < std::abs(b);}));
        return std::reduce(DELTA_TH.begin(), DELTA_TH.end(), T{}, [](auto a, auto b) { return std::abs(a) + std::abs(b);}) / DELTA_TH.size() / ( 2 * std::numbers::pi_v<T> / z_);

    }

    template<typename T>
    auto BladeToBladeCurvatureSolver<T>::applyDeltaStagnationLineUpStream(const vector<T> &DELTA_TH)
    {
        auto j_end = std::max<size_t>(jLe - DELTA_TH.size(), 1);
        auto delta_th{DELTA_TH.front()};
        for(auto j{jLe-1}; j >= j_end; j--)
        {
            delta_th = DELTA_TH[jLe-1-j];
            for(size_t i{}; i < ni; i++)
            {
                msh.TH[i+ni*j] +=  delta_th*RF_per;
            }
        }

        for(auto j{j_end}; j-- > 0; )
        {
            for(size_t i{}; i < ni; i++)
            {
                msh.TH[i+ni*j] +=  delta_th*RF_per;
            }
        }

        // return std::abs(*std::max_element(DELTA_TH.begin(), DELTA_TH.end(),[](auto a, auto b) { return std::abs(a) < std::abs(b);}));
        return std::reduce(DELTA_TH.begin(), DELTA_TH.end(), T{}, [](auto a, auto b) { return std::abs(a) + std::abs(b);}) / DELTA_TH.size() / ( 2 * std::numbers::pi_v<T> / z_);

    }

    template <typename T>
    auto BladeToBladeCurvatureSolver<T>::fixFlowPeriodicity(const vector<size_t> &j_stations)
    {
        // no station between the edge and the domain's end (an edge on the first
        // or last-but-one plane): nothing to shift
        if (j_stations.empty())
            return T{};

        size_t i_mid = (ni - 1) / 2 + 1;
        auto f_A = [i_mid, ni=this->ni, &VM = dat.Vm, &R = msh.R](size_t j)
        {
            auto rVm = R[i_mid + ni * j] * VM[i_mid + ni * j];
            return 2 * rVm * rVm;
        };
        auto f_B = [i_mid, ni=this->ni, &VM = dat.Vm, &DG3 = dat.G3](size_t j)
        {
            return 2 * VM[i_mid + ni * j] * DG3[i_mid + ni * j];
        };

        auto f_a = [i_mid, ni=this->ni, &m = msh.M](size_t j, vector<T> &A, vector<T> &B)
        {
            auto id1 = i_mid + ni * (j - 1);
            auto id2 = i_mid + ni * (j);
            auto id3 = i_mid + ni * (j + 1);
            return 2 * A[j] / (m[id3] - m[id1]) / (m[id2] - m[id1]) + B[j] / 2 / (m[id2] - m[id1]);
        };

        auto f_c = [i_mid, ni=this->ni, &m = msh.M](size_t j, vector<T> &A, vector<T> &B)
        {
            auto id1 = i_mid + ni * (j - 1);
            auto id2 = i_mid + ni * (j);
            auto id3 = i_mid + ni * (j + 1);
            return 2 * A[j] / (m[id3] - m[id1]) / (m[id3] - m[id2]) + B[j] / 2 / (m[id3] - m[id2]);
        };

        auto f_b = [i_mid, ni=this->ni, &m = msh.M](size_t j, vector<T> &A, vector<T> &B)
        {
            auto id1 = i_mid + ni * (j - 1);
            auto id2 = i_mid + ni * (j);
            auto id3 = i_mid + ni * (j + 1);
            return -2 * A[j] / (m[id3] - m[id1]) * (1 / (m[id3] - m[id2]) + 1 / (m[id2] - m[id1])) - B[j] / 2 * (1 / (m[id3] - m[id2]) + 1 / (m[id2] - m[id1]));
        };

        auto f_d = [ni=this->ni, &W = dat.W, &TH = msh.TH](size_t j)
        {
            auto id1 = ni * j;
            auto id2 = ni - 1 + ni * j;
            return (W[id2] * W[id2] - W[id1] * W[id1]) / (TH[id2] - TH[id1]);
        };

        // not optimal for storage but ease implementation
        vector<T> A(nj), B(nj);
        for (auto j : j_stations)
        {
            A[j] = f_A(j);
            B[j] = f_B(j);
        }
        vector<T> a, b, c, d;
        for (auto j : j_stations)
        {
            if (j == j_stations.front())
            {
                a.push_back(0);
                b.push_back(f_b(j, A, B));
                c.push_back(f_c(j, A, B));
            }
            else if (j == j_stations.back())
            {
                a.push_back(f_a(j, A, B));
                b.push_back(f_b(j, A, B));
                c.push_back(0);
            }
            else
            {
                a.push_back(f_a(j, A, B));
                b.push_back(f_b(j, A, B));
                c.push_back(f_c(j, A, B));
            }
            d.push_back(-f_d(j) );
        }

        thomas_algorithm(a, b, c, d);

        if (j_stations.back() > j_stations.front())
            return applyDeltaStagnationLineDownStream(d);
        else if (j_stations.front() > j_stations.back())
            return applyDeltaStagnationLineUpStream(d);

        return T{};
    }

    template <typename T>
    void BladeToBladeCurvatureSolver<T>::balanceMassFlow(size_t id_start)
    {
 
        auto Q_start = std::next(dat.Q.begin(), id_start);
        auto Q_end   = std::next(dat.Q.begin(), id_start + ni-1);

        // Fix end value for search
        *(Q_end) = dat.Q[ni-1];

        std::vector<T> new_M(ni), new_TH(ni);
        T residual{}, residual_avg{};

        for(size_t i{1}; i < ni-1; i++)
        {
            auto Q = dat.Q[i];
            auto it = std::lower_bound(
                Q_start,
                Q_end,
                Q
            );

            auto i1 = std::distance(Q_start,it)-1;
            auto i2 = std::min<size_t>(i1+1, ni-1);
            // if(i1==i2) // 
            // {
            //     i1--;
            // }

            gbs::point<T,2> pt1{msh.M[i1+id_start], msh.TH[i1+id_start]};
            gbs::point<T,2> pt2{msh.M[i2+id_start], msh.TH[i2+id_start]};
            auto Q1 = dat.Q[i1+id_start];
            auto Q2 = dat.Q[i2+id_start];
            new_M[i] = pt1[0] + (Q-Q1)/(Q2-Q1)*(pt2[0]-pt1[0]);
            new_TH[i]= pt1[1] + (Q-Q1)/(Q2-Q1)*(pt2[1]-pt1[1]);

        }

        for(size_t i{1}; i < ni-1; i++)
        {
            auto dm = new_M[i] - msh.M[i+id_start] ;
            auto dth= new_TH[i]-msh.TH[i+id_start] ;
            // residual = std::max<T>(residual, std::sqrt(dm*dm + dth*dth));
            // residual = std::max<T>(residual, std::abs(dth));
            // auto r = std::sqrt(dm*dm + dth*dth);
            auto r = std::abs(dth);
            residual = std::max<T>(residual, r);
            residual_avg += r;
            msh.M[i+id_start]  = msh.M[i+id_start] + RF*dm ;
            msh.TH[i+id_start] = msh.TH[i+id_start]+ RF*dth;
        }
        residual_geom[id_start/ni] = residual_avg / ( ni - 2) / ( 2 * std::numbers::pi_v<T> / z_) ;
    }

}