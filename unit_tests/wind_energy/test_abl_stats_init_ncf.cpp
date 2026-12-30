#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "abl_test_utils.H"
#include "ks_test_utils/test_utils.H"
#include "src/wind_energy/ABL.H"
#include "src/equation_systems/icns/source_terms/ABLMesoForcingMom.H"
#include "src/equation_systems/temperature/source_terms/ABLMesoForcingTemp.H"
#include "src/utilities/ncutils/nc_interface.H"

#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace kynema_sgf_tests {

namespace {

// Linear profiles of the flow and of the mesoscale file. The plane averages
// are then linear in z at every statistics height, and so is the direct
// forcing, (file - plane average) * gain / dt
constexpr amrex::Real u_0{4.0_rt};
constexpr amrex::Real u_z{0.010_rt};
constexpr amrex::Real v_0{-1.0_rt};
constexpr amrex::Real v_z{0.004_rt};
constexpr amrex::Real t_0{300.0_rt};
constexpr amrex::Real t_z{0.003_rt};
constexpr amrex::Real meso_u_0{6.0_rt};
constexpr amrex::Real meso_u_z{0.006_rt};
constexpr amrex::Real meso_v_0{1.0_rt};
constexpr amrex::Real meso_v_z{-0.002_rt};
constexpr amrex::Real meso_t_0{299.0_rt};
constexpr amrex::Real meso_t_z{0.005_rt};
constexpr amrex::Real gain{0.2_rt};
constexpr amrex::Real z_top{1000.0_rt};

// Meso forcing file: the same linear profiles at two times, every 100 m
// from 0 to 1000 m (the domain height of ABLMeshTest)
void write_meso_ncf(const std::string& fname)
{
    if (amrex::ParallelDescriptor::IOProcessor()) {
        constexpr int nheight = 11;
        constexpr int ntime = 2;
        std::vector<amrex::Real> heights(nheight);
        std::vector<amrex::Real> times{0.0_rt, 1.0e4_rt};
        std::vector<amrex::Real> uu(nheight * ntime);
        std::vector<amrex::Real> vv(nheight * ntime);
        std::vector<amrex::Real> tt(nheight * ntime);
        std::vector<amrex::Real> tflux(ntime, 0.0_rt);
        for (int ih = 0; ih < nheight; ++ih) {
            heights[ih] = 100.0_rt * ih;
            for (int it = 0; it < ntime; ++it) {
                uu[(it * nheight) + ih] = meso_u_0 + (meso_u_z * heights[ih]);
                vv[(it * nheight) + ih] = meso_v_0 + (meso_v_z * heights[ih]);
                tt[(it * nheight) + ih] = meso_t_0 + (meso_t_z * heights[ih]);
            }
        }

        auto ncf = ncutils::NCFile::create(fname, NC_CLOBBER | NC_NETCDF4);
        ncf.def_dim("nheight", nheight);
        ncf.def_dim("ntime", ntime);
        const std::vector<std::string> two_dim{"ntime", "nheight"};
        auto hvar = ncf.def_var("heights", NC_DOUBLE, {"nheight"});
        auto tvar = ncf.def_var("times", NC_DOUBLE, {"ntime"});
        auto uvar = ncf.def_var("momentum_u", NC_DOUBLE, two_dim);
        auto vvar = ncf.def_var("momentum_v", NC_DOUBLE, two_dim);
        auto thvar = ncf.def_var("temperature", NC_DOUBLE, two_dim);
        auto qvar = ncf.def_var("tflux", NC_DOUBLE, {"ntime"});
        ncf.exit_def_mode();
        hvar.put(heights.data(), {0}, {nheight});
        tvar.put(times.data(), {0}, {ntime});
        uvar.put(uu.data(), {0, 0}, {ntime, nheight});
        vvar.put(vv.data(), {0, 0}, {ntime, nheight});
        thvar.put(tt.data(), {0, 0}, {ntime, nheight});
        qvar.put(tflux.data(), {0}, {ntime});
    }
    amrex::ParallelDescriptor::Barrier();
}

// Linear velocity and temperature profiles in the valid cells of every
// level; the ghost cells are zero, as they are before the first fillpatch
void init_linear_profiles_valid(
    kynema_sgf::Field& velocity, kynema_sgf::Field& temperature)
{
    const auto& mesh = velocity.repo().mesh();
    for (int lev = 0; lev < velocity.repo().num_active_levels(); ++lev) {
        velocity(lev).setVal(0.0_rt);
        temperature(lev).setVal(0.0_rt);
        const auto& problo = mesh.Geom(lev).ProbLoArray();
        const auto& dx = mesh.Geom(lev).CellSizeArray();
        const auto& varrs = velocity(lev).arrays();
        const auto& tarrs = temperature(lev).arrays();
        amrex::ParallelFor(
            velocity(lev), amrex::IntVect(0),
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                const amrex::Real z = problo[2] + ((k + 0.5_rt) * dx[2]);
                varrs[nbx](i, j, k, 0) = u_0 + (u_z * z);
                varrs[nbx](i, j, k, 1) = v_0 + (v_z * z);
                varrs[nbx](i, j, k, 2) = 0.0_rt;
                tarrs[nbx](i, j, k) = t_0 + (t_z * z);
            });
    }
    amrex::Gpu::streamSynchronize();
}

} // namespace

/* Plane averages and meso forcing right after initialization, two levels
 *
 *  ABLStats computes the first plane averages in post_init_actions, before
 *  incflo fills the ghost cells of the state fields, and the meso forcing of
 *  the first time step uses them. On the 128 statistics heights of level 1,
 *  every height in a level-0 cell is interpolated between that cell and its
 *  z neighbour, which is a ghost cell at a level-0 box face. The level-1
 *  region (refined up to 150 m) is below the level-0 box faces at 250, 500
 *  and 750 m (four boxes of 16 cells in z). At the walls the averages use
 *  the interior neighbour, so the wall values (set to the linear profiles)
 *  do not enter. The plane averages and the forcing must be exact at every
 *  height.
 */
TEST_F(ABLMeshTest, abl_stats_init_averages_two_levels)
{
    constexpr amrex::Real tol =
        std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt;
    const std::string meso_file{"abl_stats_init_meso_forcing.nc"};

    populate_parameters();
    {
        amrex::ParmParse pp("geometry");
        amrex::Vector<int> periodic{{1, 1, 0}};
        pp.addarr("is_periodic", periodic);
    }
    {
        amrex::ParmParse pp("zlo");
        pp.add("type", std::string("no_slip_wall"));
        pp.addarr("velocity", amrex::Vector<amrex::Real>{{u_0, v_0, 0.0_rt}});
        pp.add("temperature", t_0);
    }
    {
        amrex::ParmParse pp("zhi");
        pp.add("type", std::string("no_slip_wall"));
        pp.addarr(
            "velocity",
            amrex::Vector<amrex::Real>{
                {u_0 + (u_z * z_top), v_0 + (v_z * z_top), 0.0_rt}});
        pp.add("temperature", t_0 + (t_z * z_top));
    }
    {
        amrex::ParmParse pp("ABL");
        pp.add("mesoscale_forcing", meso_file);
        pp.add("stats_max_level", 1);
    }
    {
        amrex::ParmParse pp("ABLMesoForcingMom");
        pp.add("forcing_scheme", std::string("direct"));
        pp.add("control_gain", gain);
    }
    {
        amrex::ParmParse pp("ABLMesoForcingTemp");
        pp.add("forcing_scheme", std::string("direct"));
        pp.add("control_gain", gain);
    }
    write_meso_ncf(meso_file);

    {
        amrex::ParmParse pp("amr");
        pp.add("max_level", 1);
        pp.add("blocking_factor", 2);
        pp.add("max_grid_size", 16);
        std::stringstream ss;
        ss << "1 // Number of levels" << std::endl;
        ss << "1 // Number of boxes at this level" << std::endl;
        ss << "0 0 0 120 120 150" << std::endl;
        create_mesh_instance<RefineMesh>();
        std::unique_ptr<kynema_sgf::CartBoxRefinement> box_refine(
            new kynema_sgf::CartBoxRefinement(sim()));
        box_refine->read_inputs(mesh(), ss);
        if (mesh<RefineMesh>() != nullptr) {
            mesh<RefineMesh>()->refine_criteria_vec().push_back(
                std::move(box_refine));
        }
    }
    initialize_mesh();
    ASSERT_EQ(mesh().num_levels(), 2);
    ASSERT_EQ(mesh().boxArray(0).size(), 4);
    ASSERT_LT(mesh().boxArray(1).minimalBox().bigEnd(2), 2 * 16);

    // Same order as incflo: physics, then the source terms
    auto& pde_mgr = sim().pde_manager();
    pde_mgr.register_icns();
    pde_mgr.register_transport_pde("Temperature");
    sim().create_transport_model();
    sim().init_physics();
    sim().create_turbulence_model();
    for (auto& pp : sim().physics()) {
        pp->pre_init_actions();
        for (int lev = 0; lev < mesh().num_levels(); ++lev) {
            pp->initialize_fields(lev, mesh().Geom(lev));
        }
    }
    init_linear_profiles_valid(
        sim().repo().get_field("velocity"),
        sim().repo().get_field("temperature"));
    for (auto& pp : sim().physics()) {
        pp->post_init_actions();
    }

    // Plane averages of the first time step, computed in post_init_actions
    auto& abl = sim().physics_manager().get<kynema_sgf::ABL>();
    const auto& stats = abl.abl_statistics();
    const auto& tavg = stats.theta_profile_fine();
    const auto& vavg = stats.vel_profile();
    ASSERT_EQ(tavg.ncell_line(), 128);
    ASSERT_EQ(vavg.ncell_line(), 128);
    for (int i = 0; i < tavg.ncell_line(); ++i) {
        const amrex::Real z = tavg.line_centroids()[i];
        EXPECT_NEAR(tavg.line_average()[i], t_0 + (t_z * z), tol)
            << "z = " << z;
        EXPECT_NEAR(vavg.line_average()[3 * i], u_0 + (u_z * z), tol)
            << "z = " << z;
        EXPECT_NEAR(vavg.line_average()[(3 * i) + 1], v_0 + (v_z * z), tol)
            << "z = " << z;
    }

    // Meso forcing of the first time step
    kynema_sgf::pde::icns::ABLMesoForcingMom meso_mom(sim());
    kynema_sgf::pde::temperature::ABLMesoForcingTemp meso_temp(sim());
    auto& time = sim().time();
    time.new_timestep();
    time.set_current_cfl(2.0_rt, 0.0_rt, 0.0_rt);
    const amrex::Real dt = time.delta_t();
    ASSERT_GT(dt, 0.0_rt);
    abl.pre_advance_work();

    const amrex::Real fac = gain / dt;
    // The forcing is the error of the plane average times gain / dt, so its
    // round-off scales with that factor
    const amrex::Real ftol = tol * amrex::max<amrex::Real>(1.0_rt, fac);
    for (int i = 0; i < tavg.ncell_line(); ++i) {
        const amrex::Real z = tavg.line_centroids()[i];
        const amrex::Real fu =
            (meso_u_0 + (meso_u_z * z) - (u_0 + (u_z * z))) * fac;
        const amrex::Real fv =
            (meso_v_0 + (meso_v_z * z) - (v_0 + (v_z * z))) * fac;
        const amrex::Real ft =
            (meso_t_0 + (meso_t_z * z) - (t_0 + (t_z * z))) * fac;
        EXPECT_NEAR(meso_mom.mom_u_error()[i], fu, ftol) << "z = " << z;
        EXPECT_NEAR(meso_mom.mom_v_error()[i], fv, ftol) << "z = " << z;
        EXPECT_NEAR(meso_temp.theta_error()[i], ft, ftol) << "z = " << z;
    }
}

} // namespace kynema_sgf_tests
