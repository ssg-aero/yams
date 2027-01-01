#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/functional.h>

namespace py = pybind11;

#include <meshtools.h>
#include <gridreader.h>
#include <meridionalsolvercase.h>
#include <solvercasetools.h>
#include <gridmetrics.h>
#include <eqcurvaturesolver.h>
#include <gridrender.h>
#include <curvaturesolver.h>
#include <blademodels.h>
#include <plots.h>
#include <vtk_bind.h>
#include <gbs-render/vtkgridrender.h>

#include <baldeToBlade/bladeToBladeCurvatureSolver.h>
#include <baldeToBlade/gridReader.h>
#include <baldeToBlade/bladeToBladeCurvatureSolverPost.h>

// #include <meridionalsolvercase_experiemental.h>
// #include <curvaturesolver_experimental.h>

PYBIND11_MODULE(yams, m)
{
    using namespace yams;
    using T = double;

    py::class_< MeridionalGridPoint<T> >(m, "MeridionalGridPoint")
    .def(py::init<>())
    .def_readwrite("x", &MeridionalGridPoint<T>::x)
    .def_readwrite("y", &MeridionalGridPoint<T>::y)
    .def_readwrite("m", &MeridionalGridPoint<T>::m)
    .def_readwrite("l", &MeridionalGridPoint<T>::l)
    .def_readwrite("cur", &MeridionalGridPoint<T>::cur)

    .def_readwrite("Vm", &MeridionalGridPoint<T>::Vm)
    .def_readwrite("Vu", &MeridionalGridPoint<T>::Vu)
    .def_readwrite("rho", &MeridionalGridPoint<T>::rho)
    .def_readwrite("Ps", &MeridionalGridPoint<T>::Ps)
    .def_readwrite("Ts", &MeridionalGridPoint<T>::Ts)
    .def_readwrite("Pt", &MeridionalGridPoint<T>::Pt)
    .def_readwrite("Tt", &MeridionalGridPoint<T>::Tt)
    .def_readwrite("Cp", &MeridionalGridPoint<T>::Cp)
    .def_readwrite("ga", &MeridionalGridPoint<T>::ga)
    .def_readwrite("s", &MeridionalGridPoint<T>::s)
    .def_readwrite("iB", &MeridionalGridPoint<T>::iB)
    .def_readwrite("k", &MeridionalGridPoint<T>::k)
    .def_readwrite("th_", &MeridionalGridPoint<T>::th_)
    .def_readwrite("bet", &MeridionalGridPoint<T>::bet)
    .def_readwrite("omg", &MeridionalGridPoint<T>::omg)
    .def_readwrite("omg_", &MeridionalGridPoint<T>::omg_)
    .def_readwrite("gam", &MeridionalGridPoint<T>::gam)
    .def_readwrite("phi", &MeridionalGridPoint<T>::phi)
    .def_readwrite("H", &MeridionalGridPoint<T>::H)
    .def_readwrite("I", &MeridionalGridPoint<T>::I)
    .def_readwrite("s", &MeridionalGridPoint<T>::s)
    .def_readwrite("q", &MeridionalGridPoint<T>::q)
    ;

    py::class_< MeridionalGrid<T>, std::shared_ptr<MeridionalGrid<T>> >(m, "MeridionalGrid")
    .def(py::init<>())
    .def(py::init<size_t, size_t>())
    .def(
        "__call__", 
        py::overload_cast<size_t, size_t>(&MeridionalGrid<T>::operator()), 
        py::arg("i"), py::arg("j"),
        py::return_value_policy::reference
    )
    .def(
        "nCols",
        &MeridionalGrid<T>::nCols
    )
    .def(
        "nRows",
        &MeridionalGrid<T>::nRows
    )
    .def(
        "resize",
        &MeridionalGrid<T>::resize
    )
    .def(
        "init",
        &MeridionalGrid<T>::init
    )
    ;

    py::class_< Grid2dMetricsPoint<T> >(m, "Grid2dMetricsPoint")
    .def(py::init<>())
    .def_readwrite("x1_ksi", &Grid2dMetricsPoint<T>::x1_ksi)
    .def_readwrite("x1_eth", &Grid2dMetricsPoint<T>::x1_eth)
    .def_readwrite("x2_ksi", &Grid2dMetricsPoint<T>::x2_ksi)
    .def_readwrite("x2_eth", &Grid2dMetricsPoint<T>::x2_eth)
    .def_readwrite("J", &Grid2dMetricsPoint<T>::J)
    ;

    py::class_< Grid2dMetrics<T>, std::shared_ptr<Grid2dMetrics<T>> >(m, "Grid2dMetrics")
    .def(py::init<size_t, size_t>())
    ;

    py::class_< GridInfo<T>, std::shared_ptr<GridInfo<T>> >( m, "GridInfo" )
    .def(py::init<>())
    .def_readwrite("g", &GridInfo<T>::g)
    .def_readwrite("g_metrics", &GridInfo<T>::g_metrics)
    .def_readwrite("rho_cst", &GridInfo<T>::rho_cst)
    .def_readwrite("R", &GridInfo<T>::R)
    .def_readwrite("RF", &GridInfo<T>::RF)
    .def_readwrite("RF_local", &GridInfo<T>::RF_local)
    .def_readwrite("RF_B", &GridInfo<T>::RF_B)
    .def_readwrite("RF_Mm2_max", &GridInfo<T>::RF_Mm2_max)
    .def_readwrite("curvature", &GridInfo<T>::curvature)
    .def_readwrite("curvature_blend", &GridInfo<T>::curvature_blend)
    .def_readwrite("rho_update_residual", &GridInfo<T>::rho_update_residual)
    .def_readonly("vm_floor", &GridInfo<T>::vm_floor, "Points (i, j at i * nj + j) where the last run found no positive Vm from the radial equilibrium: stagnating or reversing stream tubes")
    .def_readwrite("Pref", &GridInfo<T>::Pref)
    .def_readwrite("Tref", &GridInfo<T>::Tref)
    .def_readwrite("tol_newtow_mf_f", &GridInfo<T>::tol_newtow_mf_f)
    .def_readwrite("tol_newtow_mf_u", &GridInfo<T>::tol_newtow_mf_u)
    .def_readwrite("vm_distribution_max_count", &GridInfo<T>::vm_distribution_max_count)
    .def_readwrite("ni", &GridInfo<T>::ni)
    .def_readwrite("nj", &GridInfo<T>::nj)
    .def_readwrite("d_ksi", &GridInfo<T>::d_ksi)
    .def_readwrite("d_eth", &GridInfo<T>::d_eth)
    .def_readwrite("j_0", &GridInfo<T>::j_0)
    .def_readwrite("KD",&GridInfo<T>::KD)
    ;

    py::enum_<CurvatureMethod>(m, "CurvatureMethod")
    .value("DoubleDifferentiation", CurvatureMethod::DoubleDifferentiation)
    .value("Blended", CurvatureMethod::Blended)
    .value("ThreePoint", CurvatureMethod::ThreePoint);
    m.def("default_relax_constant", &default_relax_constant,
          "The relaxation constant (GridInfo.RF_B) to use with a curvature method; blend is the share of ThreePoint in Blended (GridInfo.curvature_blend)",
          py::arg("method"), py::arg("blend") = 0.5);
    m.def("max_relax_constant", &max_relax_constant,
          "The largest relaxation constant (GridInfo.RF_B) a curvature method is stable with; blend is the share of ThreePoint in Blended (GridInfo.curvature_blend)",
          py::arg("method"), py::arg("blend") = 0.5);

    py::enum_<MeridionalBladeMode>(m, "MeridionalBladeMode", py::arithmetic())
    .value("DESIGN_BETA_OUT", MeridionalBladeMode::DESIGN_BETA_OUT)
    .value("DESIGN_ALPHA_OUT", MeridionalBladeMode::DESIGN_ALPHA_OUT)
    .value("DESIGN_PSI", MeridionalBladeMode::DESIGN_PSI)
    .value("DIRECT", MeridionalBladeMode::DIRECT)
    .value("VANELESS", MeridionalBladeMode::VANELESS)
    ;

    // The blade models (blademodels.h): slip models, slip distributions, incidence
    // blendings and deviation models come from a plugin, a shared library
    m.def("load_blade_models", &blade_models::load,
          "Load a blade models plugin (a shared library); the YAMS_BLADE_MODELS environment variable names one loaded at first use",
          py::arg("path"));
    m.def("blade_models", []()
          {
              py::dict d;
              d["plugins"] = blade_models::plugins();
              d["slip"] = blade_models::slip_names();
              d["slip_distribution"] = blade_models::slip_distribution_names();
              d["incidence"] = blade_models::incidence_names();
              d["deviation"] = blade_models::deviation_names();
              d["loss"] = blade_models::loss_names();
              d["vaneless"] = blade_models::vaneless_names();
              return d;
          },
          "The plugins loaded and the names of their models, by kind");
    // angles in rad, signed as yams' beta; sigma in [0, 1] multiplies the slip
    // velocity over U2: Vu2 = sigma U2 + Vm2 tan(k2)
    auto slip_input = [](T l, T phi2, T k2, T dk_dm, T sin_gamma, T r2, T row_r1, T row_r2, T z_effective, T z_exit, T rotation, T te_thickness)
    {
        yams_slip_input in{};
        in.l = l;
        in.phi2 = phi2;
        in.k2 = k2;
        in.dk_dm = dk_dm;
        in.sin_gamma = sin_gamma;
        in.r2 = r2;
        in.row_r1 = row_r1;
        in.row_r2 = row_r2;
        in.z_effective = z_effective;
        in.z_exit = z_exit > 0 ? z_exit : z_effective;
        in.rotation = rotation;
        in.te_thickness = te_thickness;
        return in;
    };
    m.def("slip_factor",
          [slip_input](const std::string &model, T k2, T z_effective, T row_r1, T row_r2, T sin_gamma, T r2, T phi2, T dk_dm, T z_exit,
                       T rotation, T te_thickness, T l)
          {
              const auto in = slip_input(l, phi2, k2, dk_dm, sin_gamma, r2 > 0 ? r2 : row_r2, row_r1, row_r2, z_effective, z_exit, rotation, te_thickness);
              return blade_models::slip(model).sigma(&in);
          },
          "The slip factor of a plugin's slip model ('' for the default one) at a trailing edge: k2 its metal angle (rad), z_effective "
          "the blade count with the splitters weighted by their length (z_exit, counted whole, when it differs), row_r1 and row_r2 the "
          "row's radii, sin_gamma = dr/dm of the stream line, r2 its radius there (row_r2 by default), phi2 = Vm2 / U2, dk_dm the metal "
          "angle's slope (rad/m), rotation the sign of the rotation speed. Not a number outside the model's domain.",
          py::arg("model"), py::arg("k2"), py::arg("z_effective"), py::arg("row_r1"), py::arg("row_r2"), py::arg("sin_gamma") = 1.,
          py::arg("r2") = 0., py::arg("phi2") = 0., py::arg("dk_dm") = 0., py::arg("z_exit") = 0., py::arg("rotation") = 1.,
          py::arg("te_thickness") = 0., py::arg("l") = 0.5);
    m.def("effective_blade_count",
          [](size_t blades, size_t splitters, T splitter_length) { return T(blades) + T(splitters) * splitter_length; },
          "The blade count of a slip model with splitters: blades + splitters * splitter_length (their meridional length over the blades')",
          py::arg("blades"), py::arg("splitters"), py::arg("splitter_length"));

    py::class_<BladeInfo<T>>(m,"BladeInfo")
    .def(py::init<>())
    .def_readwrite("name",&BladeInfo<T>::name)
    .def_readwrite("i1",&BladeInfo<T>::i1)
    .def_readwrite("i_s",&BladeInfo<T>::is)
    .def_readwrite("i2",&BladeInfo<T>::i2)
    .def_readwrite("omg",&BladeInfo<T>::omg)
    .def_readwrite("Ksh",&BladeInfo<T>::Ksh)
    .def_readwrite("z_",&BladeInfo<T>::z_)
    .def_readwrite("omg_",&BladeInfo<T>::omg_)
    .def_readwrite("dev",&BladeInfo<T>::dev)
    .def_readwrite("mu",&BladeInfo<T>::mu)
    .def_readwrite("mode",&BladeInfo<T>::mode)
    .def_readwrite("beta_out",&BladeInfo<T>::beta_out)
    .def_readwrite("alpha_out",&BladeInfo<T>::alpha_out)
    .def_readwrite("psi",&BladeInfo<T>::psi)
    .def_readwrite("k",&BladeInfo<T>::k)
    .def_readwrite("tb",&BladeInfo<T>::tb)
    .def_readwrite("eps",&BladeInfo<T>::eps)
    .def_readwrite("gauge",&BladeInfo<T>::gauge)
    .def_readwrite("max_thickness",&BladeInfo<T>::max_thickness)
    .def_readwrite("max_cam_pos",&BladeInfo<T>::max_cam_pos)
    .def_readwrite("compute_dev",&BladeInfo<T>::compute_dev)
    // slip at the trailing edge (DIRECT mode): slip(l), or slip_flow(l, phi2, k2,
    // dk_dm, sin_gamma, r2) for a model that follows the flow
    .def_readwrite("slip",&BladeInfo<T>::slip)
    .def_readwrite("slip_flow",&BladeInfo<T>::slip_flow)
    .def("has_slip",&BladeInfo<T>::has_slip)
    .def_readwrite("slip_pitch",&BladeInfo<T>::slip_pitch)
    .def_readwrite("incidence_pitch",&BladeInfo<T>::incidence_pitch)
    // the models of a blade models plugin, by name ('' for the default one)
    .def("set_slip_model",
        [slip_input](BladeInfo<T> &self, const std::string &name, T z_effective, T row_r1, T row_r2, T z_exit, T te_thickness)
        {
            const auto model = blade_models::slip(name);
            const T rotation = self.omg < 0 ? -1. : self.omg > 0 ? 1. : 0.;
            self.slip = nullptr;
            self.slip_flow = [model, slip_input, z_effective, row_r1, row_r2, z_exit, rotation, te_thickness](T l, T phi2, T k2, T dk_dm, T sin_gamma, T r2)
            {
                const auto in = slip_input(l, phi2, k2, dk_dm, sin_gamma, r2, row_r1, row_r2, z_effective, z_exit, rotation, te_thickness);
                const double sigma = model.sigma(&in);
                if (!(sigma >= 0. && sigma <= 1.))
                    throw std::invalid_argument("yams: the row is outside the domain of the slip model '" + model.name + "'");
                return sigma;
            };
        },
        "The slip factor from a plugin's slip model (slip_flow is set; omg, the rotation speed, must be set before): z_effective the "
        "blade count with the splitters weighted by their length, row_r1 and row_r2 the row's radii",
        py::arg("name"), py::arg("z_effective"), py::arg("row_r1"), py::arg("row_r2"), py::arg("z_exit") = 0., py::arg("te_thickness") = 0.)
    .def("set_slip_distribution",
        [](BladeInfo<T> &self, const std::string &name) { self.slip_distribution = blade_models::slip_distribution(name).weight; },
        "How the slip sets in along the row: a plugin's slip distribution, or 'linear' (with slip_pitch, the passage's angular width "
        "at the trailing edge)", py::arg("name") = "")
    .def("set_incidence_blending",
        [](BladeInfo<T> &self, const std::string &name) { self.incidence_blending = blade_models::incidence(name).weight; },
        "How the incidence fades after the leading edge: a plugin's incidence blending (with incidence_pitch, the passage's angular "
        "width at the leading edge)", py::arg("name") = "")
    .def("set_deviation_model",
        [](BladeInfo<T> &self, const std::string &name) { self.deviation_model = blade_models::deviation(name).deviation; },
        "The deviation model of compute_dev: a plugin's (the default one when not set)", py::arg("name") = "")
    ;

    py::enum_<MeridionalBC>(m, "MeridionalBC", py::arithmetic())
    .value("INLET_Mf_Tt_Pt_Vu", MeridionalBC::INLET_Mf_Tt_Pt_Vu)
    .value("INLET_Mf_Ts_Ps_Vu", MeridionalBC::INLET_Mf_Ts_Ps_Vu)
    .value("INLET_VmMoy_Ts_Ps_Vu", MeridionalBC::INLET_VmMoy_Ts_Ps_Vu)
    .value("INLET_Vm_Ts_Ps_Vu", MeridionalBC::INLET_Vm_Ts_Ps_Vu)
    ;

    py::class_<InletBC<T>>(m,"InletBC")
    .def(py::init<>())
    .def_readwrite("mode",&InletBC<T>::mode)
    .def_readwrite("Ps",&InletBC<T>::Ps)
    .def_readwrite("Ts",&InletBC<T>::Ts)
    .def_readwrite("Vm",&InletBC<T>::Vm)
    .def_readwrite("Vu",&InletBC<T>::Vu)
    .def_readwrite("Pt",&InletBC<T>::Pt)
    .def_readwrite("Tt",&InletBC<T>::Tt)
    .def_readwrite("Mf",&InletBC<T>::Mf)
    .def_readwrite("Vm_moy",&InletBC<T>::Vm_moy)
    ;

    py::class_<SolverLog<T>>(m,"SolverLog")
    .def(py::init<>())
    .def_readonly("delta_pos_max",&SolverLog<T>::delta_pos_max)
    .def_readonly("delta_pos_moy",&SolverLog<T>::delta_pos_moy)
    .def_readonly("delta_pos",&SolverLog<T>::delta_pos)
    .def("clear",&SolverLog<T>::clear)
    ;

    py::class_<SolverCase<T>>(m,"SolverCase")
    .def(py::init<>())
    .def_readwrite("gi",&SolverCase<T>::gi)
    .def_readwrite("bld_info_lst",&SolverCase<T>::bld_info_lst)
    .def_readwrite("inlet",&SolverCase<T>::inlet)
    .def_readwrite("mf",&SolverCase<T>::mf)
    .def_readwrite("log",&SolverCase<T>::log)
    .def_readwrite("max_geom",&SolverCase<T>::max_geom)
    .def_readwrite("eps",&SolverCase<T>::eps)
    .def_readwrite("tol_rel_mf",&SolverCase<T>::tol_rel_mf)
    .def_readwrite("tol_rel_pos",&SolverCase<T>::tol_rel_pos)
    .def_readwrite("relocate",&SolverCase<T>::relocate)
    .def_readwrite("mf_ref_span",&SolverCase<T>::mf_ref_span)
    .def_readwrite("mf_uniform",&SolverCase<T>::mf_uniform)
    .def_readwrite("use_meridional_grad",&SolverCase<T>::use_meridional_grad)
    // on_iteration(iteration, delta_pos_max, delta_pos_moy): a callback returning
    // None (a plain function) lets the run go on, only a false value stops it;
    // None as the callback removes it
    .def_property("on_iteration",
        [](const SolverCase<T> &self) -> py::object
        {
            if (!self.on_iteration)
                return py::none();
            return py::cast(self.on_iteration);
        },
        [](SolverCase<T> &self, py::object f)
        {
            if (f.is_none())
            {
                self.on_iteration = nullptr;
                return;
            }
            if (!PyCallable_Check(f.ptr()))
                throw py::type_error("on_iteration must be callable or None");
            self.on_iteration = [f = std::move(f)](size_t it, T r_max, T r_moy)
            {
                py::gil_scoped_acquire gil;
                const py::object r = f(it, r_max, r_moy);
                return r.is_none() || r.cast<bool>();
            };
        })
    .def_readonly("converged",&SolverCase<T>::converged)
    .def_readonly("cancelled",&SolverCase<T>::cancelled)
    .def_readonly("diverged",&SolverCase<T>::diverged)
    .def_readonly("divergence",&SolverCase<T>::divergence)
    .def("__copy__",  [](const  SolverCase<T> &self) {
        return  SolverCase<T>(self);
    })
    ;


    m.def( "mesh_channel",
        py::overload_cast<const crv_vector<T> &, const std::vector<T> &, size_t, size_t, size_t>(
            &mesh_channel<T>
        ),
        "Mesh channel defined by a set of stream line curves",
        py::arg("iso_eth"), py::arg("ksi_i"), py::arg("n_iso_ksi"), py::arg("n_iso_eth"), py::arg("max_deg") = 3
    );

    m.def( "mesh_channel",
        py::overload_cast<
            const crv_vector<T> &, 
            const std::vector<gbs::points_vector<T,2>> &,
            // const std::vector<std::vector<std::array<T,2>>> &,
            size_t, 
            size_t, 
            T,
            size_t>
        (&mesh_channel<T>),
        "Mesh channel defined by a set of stream line curves and hard points",
        py::arg("master_streams"), 
        py::arg("hard_points"), 
        py::arg("n_streams"), 
        py::arg("n_spans"), 
        py::arg("tol"), 
        py::arg("max_deg") = 3
    );

    m.def("smooth_mesh",
        py::overload_cast<
            gbs::points_vector<T,2> &,
            size_t,
            const std::vector<size_t> &,
            size_t,
            T>(&smooth_mesh<T>),
            "Smooth mesh blocs",
            py::arg("pts"),
            py::arg("n_streams"),
            py::arg("n_span_per_bloc"),
            py::arg("max_it") = 100,
            py::arg("tol") = 1.e-5
    );

    m.def( "read_vtk_grid",
        py::overload_cast<const std::string&>( &read_vtk_grid<T> ),
        "Read Channel Grid containing meridional mesh and blades informations",
        py::arg("fname")
    );

    m.def( "read_vtk_grid",
        py::overload_cast<const vtkSmartPointer<vtkStructuredGrid> &>( &read_vtk_grid<T> ),
        "Read Channel Grid containing meridional mesh and blades informations",
        py::arg("fname")
    );

    m.def( "make_vtk_grid",
        py::overload_cast<const MeridionalGrid<T> &>(&make_vtk_grid<T>),
        "Convert grid to vtk strutured grid",
        py::arg("g")
    );

    m.def( "make_grid_info",
        py::overload_cast<vtkStructuredGrid*>(&make_grid_info<T>),
        "Make and init GridInfo",
        py::arg( "sgrid" )
    );

    m.def( "make_grid_info",
        py::overload_cast<const std::string&>(&make_grid_info<T>),
        "Make and init GridInfo metrics",
        py::arg( "fname" )
    );

    m.def("make_solver_case",
        py::overload_cast<
            vtkStructuredGrid* , 
            const std::vector< BladeInfo<T> > &
        >(&make_solver_case<T>),
        "Make solver case and init GridInfo metrics",
        py::arg("sgrid"), py::arg("bld_info_lst")
    );

    m.def("make_solver_case",
        [](gbs::points_vector<T,2> &pts, size_t  n_span,size_t n_stream, const std::vector< BladeInfo<T> > &bld_info_lst)
        {
            auto sgrid = gbs::make_structuredgrid(pts, n_span, n_stream);
            return make_solver_case(sgrid, bld_info_lst);
        },
        "Make solver case and init GridInfo metrics",
        py::arg("pts"), py::arg("n_span"), py::arg("n_stream"), py::arg("bld_info_lst")
    );

    m.def("make_solver_case",
        py::overload_cast<
            vtkStructuredGrid* , 
            const std::vector< std::tuple< BladeInfo<T> , gbs::BSSfunction<T> > > &
        >(&make_solver_case<T,gbs::BSSfunction<T>>),
        "Make solver case and init GridInfo metrics",
        py::arg("sgrid"), py::arg("bld_info_lst")
    );

    m.def("make_solver_case",
        py::overload_cast<
            vtkStructuredGrid* , 
            const std::vector< std::tuple< BladeInfo<T> , std::function<T(T,T)> > > &
        >(&make_solver_case<T,std::function<T(T,T)>>),
        "Make solver case and init GridInfo metrics",
        py::arg("sgrid"), py::arg("bld_info_lst")
    );



    m.def("curvature_solver",
        py::overload_cast<SolverCase<T> &>( &curvature_solver<T> ),
        "Solve case with curvature solver",
        py::arg( "solver_case" )
    );
    // m.def("curvature_solver",
    //     py::overload_cast<SolverCaseSet<T> &>( &curvature_solver<T> ),
    //     "Solve case with curvature solver",
    //     py::arg( "set" )
    // );
    m.def("apply_bc", py::overload_cast<SolverCase<T> &>( &apply_bc<T> ), "Apply the Boundary conditions", py::arg( "solver_case" ));
    m.def("apply_mf", py::overload_cast<SolverCase<T> &>( &apply_mf<T> ), "Apply MassFlow", py::arg( "solver_case" ));
    m.def("init_values",
        py::overload_cast<SolverCase<T> &, T, T>(&init_values<T>),
        "Mean Line Computation",
        py::arg( "solver_case" ), py::arg("tol_rel_mf"), py::arg("eps")
    );

    m.def("eq_vu",
        [](const MeridionalGrid<T> &g, const Grid2dMetrics<T> &g_metrics, size_t i, size_t j, T d_ksi, T d_eth)
        {
            return eq_vu(g,g_metrics, i,j,d_ksi,d_eth);
        }
    );
    m.def("G",
        [](const MeridionalGridPoint<T> &gp)
        {
            return G(gp);
        }
    );
    m.def("eq_bet",
        [](const MeridionalGrid<T> &g, const Grid2dMetrics<T> &g_metrics, size_t i, size_t j, T d_ksi, T d_eth)
        {
            return eq_bet(g,g_metrics, i,j,d_ksi,d_eth);
        }
    );
    m.def("D",
        [](const MeridionalGrid<T> &g, const Grid2dMetrics<T> &g_metrics, size_t i, size_t j, T d_ksi, T d_eth)
        {
            return D(g,g_metrics, i,j,d_ksi,d_eth);
        }
    );


    m.def( "plot",
        [](const MeridionalGrid<T> &g, const std::string &value , bool edges_on, bool countour_on)
        {
            plot_vtkStructuredGrid(make_vtk_grid<T>(g), value.c_str(), edges_on, countour_on);
        },
        "Plot grid results",
        py::arg("g"), py::arg("value") = "Vm", py::arg("edges_on") = false, py::arg("countour_on") = false
    );

    m.def( "plot",
        [](const SolverCase<T> &solver_case, const std::string &value , bool edges_on, bool countour_on)
        {
            plot_vtkStructuredGrid(solver_case, value.c_str(), edges_on, countour_on);
        },
        "Plot grid results",
        py::arg("solver_case"), py::arg("value") = "Vm", py::arg("edges_on") = false, py::arg("countour_on") = false
    );

    m.def( "plot",
        [](vtkStructuredGrid* sgrid, const std::string &value , bool edges_on, bool countour_on)
        {
            plot_vtkStructuredGrid(sgrid, value.c_str(), edges_on, countour_on);
        },
        "Plot grid results",
        py::arg("g"), py::arg("value") = "Vm", py::arg("edges_on") = false, py::arg("countour_on") = false
    );

    m.def( "plot_residual",&plot_residual<T>,py::arg("log"));

    m.def( "switch_to_direct",&switch_to_direct<T>,py::arg("solver_case"));

    py::class_< BladeToBladeCurvatureSolverData<T>, std::shared_ptr<BladeToBladeCurvatureSolverData<T>> >(m, "BladeToBladeCurvatureSolverData")
    .def(py::init<>())
    .def(py::init<size_t, size_t>())
    .def_readonly("ni", &BladeToBladeCurvatureSolverData<T>::ni,"Stream line number")
    .def_readonly("nj", &BladeToBladeCurvatureSolverData<T>::nj,"Computation plane number")
    .def_readonly("W", &BladeToBladeCurvatureSolverData<T>::W,"Relative velocity")
    .def_readonly("V", &BladeToBladeCurvatureSolverData<T>::V,"Absolute velocity")
    .def_readonly("Vm", &BladeToBladeCurvatureSolverData<T>::Vm,"Meridional velocity")
    .def_readonly("Vu", &BladeToBladeCurvatureSolverData<T>::Vu,"Absolute tangential velocity")
    .def_readonly("Wu", &BladeToBladeCurvatureSolverData<T>::Wu,"Relative tangential velocity")
    .def_readonly("M", &BladeToBladeCurvatureSolverData<T>::M,"Absolute Mach number")
    .def_readonly("MW", &BladeToBladeCurvatureSolverData<T>::MW,"Relative Mach number")
    .def_readonly("R", &BladeToBladeCurvatureSolverData<T>::R,"Density")
    .def_readonly("PS", &BladeToBladeCurvatureSolverData<T>::PS,"Static Pressure")
    .def_readonly("TS", &BladeToBladeCurvatureSolverData<T>::TS,"Static Temperature")
    .def_readonly("PT", &BladeToBladeCurvatureSolverData<T>::PT,"Total Pressure")
    .def_readonly("TT", &BladeToBladeCurvatureSolverData<T>::TT,"Total Temperature")
    .def_readonly("H", &BladeToBladeCurvatureSolverData<T>::H,"Enthalpy")
    .def_readonly("S", &BladeToBladeCurvatureSolverData<T>::S,"Entropy")
    .def_readonly("Q", &BladeToBladeCurvatureSolverData<T>::Q,"Accumulated mass flow")
    ;

    py::class_< BladeToBladeCurvatureSolverMesh<T>, std::shared_ptr<BladeToBladeCurvatureSolverMesh<T>> >(m, "BladeToBladeCurvatureSolverMesh")
    .def(py::init<>())
    .def(py::init<size_t, size_t>())
    .def_readonly("ni", &BladeToBladeCurvatureSolverMesh<T>::ni,"Stream line number")
    .def_readonly("nj", &BladeToBladeCurvatureSolverMesh<T>::nj,"Computation plane number")
    .def_readonly("M", &BladeToBladeCurvatureSolverMesh<T>::M,"Curvilinear abscissa on stream line")
    .def_readonly("U", &BladeToBladeCurvatureSolverMesh<T>::U,"Stream line parameter")
    .def_readonly("TH", &BladeToBladeCurvatureSolverMesh<T>::TH,"Tangential coordinate")
    .def_readonly("PH", &BladeToBladeCurvatureSolverMesh<T>::PH,"Stream slope")
    .def_readonly("R", &BladeToBladeCurvatureSolverMesh<T>::R,"Radial position on stream line")
    .def_readonly("BT", &BladeToBladeCurvatureSolverMesh<T>::BT,"Relative speed flow angle")
    .def_readonly("TAU", &BladeToBladeCurvatureSolverMesh<T>::TAU,"Stream tube thickness")
    ;

    py::class_<PerfectGas<T>>(m, "PerfectGas", "Perfect gas shared by the meridional and blade-to-blade solvers")
    .def(py::init<>())
    .def(py::init([](T R, T cp, T Tref, T Pref) { PerfectGas<T> g{R, cp, Tref, Pref}; g.validate(); return g; }),
         py::arg("R") = 287.04, py::arg("cp") = 1004.5, py::arg("Tref") = 288., py::arg("Pref") = 1.01325e5)
    .def_readwrite("R", &PerfectGas<T>::R, "Gas constant, J/(kg K)")
    .def_readwrite("cp", &PerfectGas<T>::cp, "Specific heat at constant pressure, J/(kg K)")
    .def_readwrite("Tref", &PerfectGas<T>::Tref, "Entropy origin, K")
    .def_readwrite("Pref", &PerfectGas<T>::Pref, "Entropy origin, Pa")
    .def_property_readonly("gamma", &PerfectGas<T>::gamma)
    .def("rho", &PerfectGas<T>::rho, py::arg("Ts"), py::arg("Ps"))
    .def("sound_speed", &PerfectGas<T>::sound_speed, py::arg("Ts"))
    .def("entropy", &PerfectGas<T>::entropy, py::arg("Ts"), py::arg("Ps"));

    py::class_< BladeToBladeCurvatureSolver<T>, std::shared_ptr<BladeToBladeCurvatureSolver<T>> >(m, "BladeToBladeCurvatureSolver")
    .def(py::init<>())
    // a copy: changing a field of solver.gas must go through setGas (validation)
    .def_property("gas", [](const BladeToBladeCurvatureSolver<T> &s) { return PerfectGas<T>{s.gas()}; },
                  &BladeToBladeCurvatureSolver<T>::setGas,
                  "Gas (PerfectGas, a copy): set the meridional run's, e.g. with the same R and cp")
    .def(
        py::init<
            const gbs::points_vector<T,2> &,
            size_t,
            const std::shared_ptr<gbs::Curve<T, 2>> &,
            size_t,
            size_t,
            size_t
        >(),
        py::arg("points"),
        py::arg("n_computation_planes"),
        py::arg("stream_line"),
        py::arg("n_blades"),
        py::arg("j_le"),
        py::arg("j_te")
    )
    .def_property(
        "compressibility_rel_tol",
        &BladeToBladeCurvatureSolver<T>::compressibilityRelTol,
        &BladeToBladeCurvatureSolver<T>::setCompressibilityRelTol
    )
    .def_property(
        "geom_rel_tol",
        &BladeToBladeCurvatureSolver<T>::geomRelTol,
        &BladeToBladeCurvatureSolver<T>::setGeomRelTol
    )
    .def_property(
        "mass_flow_rel_tol",
        &BladeToBladeCurvatureSolver<T>::massFlowRelTol,
        &BladeToBladeCurvatureSolver<T>::setMassFlowRelTol
    )
    .def_property(
        "relax_factor_geom",
        &BladeToBladeCurvatureSolver<T>::relaxFactorGeom,
        &BladeToBladeCurvatureSolver<T>::setRelaxFactorGeom
    )
    .def_property(
        "relax_factor_per",
        &BladeToBladeCurvatureSolver<T>::relaxFactorPeriodic,
        &BladeToBladeCurvatureSolver<T>::setRelaxFactorPeriodic
    )
    .def_property(
        "relax_factor_compress",
        &BladeToBladeCurvatureSolver<T>::relaxFactorCompressibility,
        &BladeToBladeCurvatureSolver<T>::setRelaxFactorCompressibility
    )
    .def_property(
        "periodicity",
        &BladeToBladeCurvatureSolver<T>::periodicity,
        &BladeToBladeCurvatureSolver<T>::setPeriodicity
    )
    .def_property(
        "full_passage_mass_flow",
        &BladeToBladeCurvatureSolver<T>::fullBladePassageMassFlow,
        &BladeToBladeCurvatureSolver<T>::setFullBladePassageMassFlow
    )
    .def_property(
        "rotation_speed",
        &BladeToBladeCurvatureSolver<T>::rotationSpeed,
        &BladeToBladeCurvatureSolver<T>::setRotationSpeed
    )
    // .def_property(
    //     "jLe",
    //     &BladeToBladeCurvatureSolver<T>::leadingEdgeIndex,
    //     &BladeToBladeCurvatureSolver<T>::setLeadingEdgeIndex
    // )
    // .def_property(
    //     "jTe",
    //     &BladeToBladeCurvatureSolver<T>::trailingEdgeIndex,
    //     &BladeToBladeCurvatureSolver<T>::setTrailingEdgeIndex
    // )
    .def_property(
        "fix_upstream_flow_periodicity",
        &BladeToBladeCurvatureSolver<T>::fixUpStreamFlowPeriodicity,
        &BladeToBladeCurvatureSolver<T>::setFixUpStreamFlowPeriodicity
    )
    .def_property(
        "fix_downstream_flow_periodicity",
        &BladeToBladeCurvatureSolver<T>::fixDownStreamFlowPeriodicity,
        &BladeToBladeCurvatureSolver<T>::setFixDownStreamFlowPeriodicity
    )
    .def_property(
        "max_convergence_iterations",
        &BladeToBladeCurvatureSolver<T>::maxConvergenceIterations,
        &BladeToBladeCurvatureSolver<T>::setMaxConvergenceIterations
    )
    .def_property_readonly(
        "jLe", &BladeToBladeCurvatureSolver<T>::leadingEdgeIndex )
    .def_property_readonly(
        "jTe", &BladeToBladeCurvatureSolver<T>::trailingEdgeIndex )
    .def_property_readonly(
        "dimensions",&BladeToBladeCurvatureSolver<T>::dimensions
    )
    .def_property_readonly(
        "mesh",&BladeToBladeCurvatureSolver<T>::mesh
    )
    .def_property_readonly(
        "data",&BladeToBladeCurvatureSolver<T>::data
    )
    .def_property_readonly(
        "meridionalStreamLine", &BladeToBladeCurvatureSolver<T>::meridionalStreamLine
    )
    .def_property_readonly(
        "compressibilityResidual",&BladeToBladeCurvatureSolver<T>::compressibilityResidualAverage
    )
    .def_property_readonly(
        "periodicityUpStreamResidual",&BladeToBladeCurvatureSolver<T>::periodicityUpStreamResidual
    )
    .def_property_readonly(
        "periodicityDownStreamResidual",&BladeToBladeCurvatureSolver<T>::periodicityDownStreamResidual
    )
    .def_property_readonly(
        "geomResidualMax",&BladeToBladeCurvatureSolver<T>::geomResidualMax
    )
    .def("setCurvature", &BladeToBladeCurvatureSolver<T>::setCurvature,
         "Stream lines' curvature method (CurvatureMethod) and, for Blended, the share of the three-point second derivative",
         py::arg("method"), py::arg("blend") = 0.2)
    .def_property_readonly("curvature", &BladeToBladeCurvatureSolver<T>::curvatureMethod)
    .def_property_readonly("curvature_blend", &BladeToBladeCurvatureSolver<T>::curvatureBlend)
    .def_property_readonly(
        "iterations",&BladeToBladeCurvatureSolver<T>::iterations,
        "Iterations of the last computeW, mass flow reductions included"
    )
    .def_property_readonly(
        "converged",&BladeToBladeCurvatureSolver<T>::converged,
        "Whether the last computeW stopped on its tolerances rather than on maxConvergenceIterations"
    )
    .def("setPtIn",&BladeToBladeCurvatureSolver<T>::setPtIn)
    .def("setTtIn",&BladeToBladeCurvatureSolver<T>::setTtIn)
    .def("setDr",&BladeToBladeCurvatureSolver<T>::setDr, "Stream sheet thickness of each plane, radial (b / |cos(phi)|)")
    .def("setThickness",&BladeToBladeCurvatureSolver<T>::setThickness, "Stream sheet thickness of each plane, normal to the stream line (any stream line, radial too)")
    .def(
        "computeW", 
        py::overload_cast<>(&BladeToBladeCurvatureSolver<T>::computeW)
    )
    ;

    m.def(
        "plot",
        py::overload_cast<
            const BladeToBladeCurvatureSolverMesh<T> &,
            const vector<T> &,
            const char *,
            bool,
            bool,
            T
        > ( &plot<T> ),
        "Plot Blade to blade flow",
        py::arg("msh"),
        py::arg("value"),
        py::arg("name"),
        py::arg("edges_on")=true,
        py::arg("contour_on")=true,
        py::arg("scale")=1.
    );

    m.def(
        "getPsSide1",&getPsSide1<T>,
        "Get static pressure on blade side 1",
        py::arg("solver")
    );

    m.def(
        "getPsSide2",&getPsSide2<T>,
        "Get static pressure on blade side 2",
        py::arg("solver")
    );

    m.def(
        "getValuesSide1",&getValuesSide1<T>,
        "Get values on blade side 1",
        py::arg("solver"),
        py::arg("val")
    );

    m.def(
        "getValuesSide2",&getValuesSide2<T>,
        "Get values on blade side 2",
        py::arg("solver"),
        py::arg("val")
    );

    m.def(
        "getXYZSide1",&getXYZSide1<T>,
        "Get blade side 1 cut 3d coordinates",
        py::arg("solver")
    );

    m.def(
        "getXYZSide2",&getXYZSide2<T>,
        "Get blade side 2 cut 3d coordinates",
        py::arg("solver")
    );
}

