#include <sstream>

#include "abl_test_utils.H"
#include "ks_test_utils/iter_tools.H"
#include "ks_test_utils/test_utils.H"
#include "src/wind_energy/ABL.H"
#include "src/utilities/IOManager.H"
#include "src/utilities/ncutils/nc_interface.H"

#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace kynema_sgf_tests {

namespace {

// Linear profiles of the flow and of the meso target: the direct forcing,
// (target - plane average) * gain / dt, is then linear in z, and its linear
// interpolation onto any height inside the profile is exact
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

// Linear velocity and temperature profiles on every level, ghosts included
void init_linear_profiles(
    kynema_sgf::Field& velocity, kynema_sgf::Field& temperature)
{
    const auto& mesh = velocity.repo().mesh();
    for (int lev = 0; lev < velocity.repo().num_active_levels(); ++lev) {
        const auto& problo = mesh.Geom(lev).ProbLoArray();
        const auto& dx = mesh.Geom(lev).CellSizeArray();
        const auto& varrs = velocity(lev).arrays();
        const auto& tarrs = temperature(lev).arrays();
        amrex::ParallelFor(
            velocity(lev), velocity.num_grow(),
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                const amrex::Real z = problo[2] + ((k + 0.5_rt) * dx[2]);
                varrs[nbx](i, j, k, 0) = u_0 + (u_z * z);
                varrs[nbx](i, j, k, 1) = v_0 + (v_z * z);
                varrs[nbx](i, j, k, 2) = 0.0_rt;
            });
        amrex::ParallelFor(
            temperature(lev), temperature.num_grow(),
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                const amrex::Real z = problo[2] + ((k + 0.5_rt) * dx[2]);
                tarrs[nbx](i, j, k) = t_0 + (t_z * z);
            });
    }
    amrex::Gpu::streamSynchronize();
}

} // namespace

class ABLStatsMesoTest : public ABLMeshTest
{
protected:
    void check_meso_forcing_output(const int stats_max_level);
};

/* Meso forcing profiles in the ABLStats NetCDF output
 *
 *  Two levels, the fine one over the whole domain: the forcing is computed on
 *  the 128 plane averages of level 1, while the statistics use the 64 heights
 *  of level 0 with ABL.stats_max_level = 0, or the same 128 heights with
 *  ABL.stats_max_level = 1. The written profiles must match the exact forcing
 *  at the heights written in the file.
 */
void ABLStatsMesoTest::check_meso_forcing_output(const int stats_max_level)
{
    constexpr amrex::Real tol = 1.0e-10_rt;
    const std::string meso_file{"abl_stats_meso_forcing.nc"};

    populate_parameters();
    {
        amrex::ParmParse pp("ABL");
        pp.add("mesoscale_forcing", meso_file);
        pp.add("stats_output_format", std::string("netcdf"));
        pp.add("stats_output_frequency", 1);
        pp.add("stats_max_level", stats_max_level);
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
    {
        amrex::ParmParse pp("ICNS");
        pp.addarr(
            "source_terms", amrex::Vector<std::string>{"ABLMesoForcingMom"});
    }
    {
        amrex::ParmParse pp("Temperature");
        pp.addarr(
            "source_terms", amrex::Vector<std::string>{"ABLMesoForcingTemp"});
    }
    write_meso_ncf(meso_file);

    {
        amrex::ParmParse pp("amr");
        pp.add("max_level", 1);
        pp.add("blocking_factor", 2);
        std::stringstream ss;
        ss << "1 // Number of levels" << std::endl;
        ss << "1 // Number of boxes at this level" << std::endl;
        ss << "0 0 0 120 120 1000" << std::endl;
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

    // Same order as incflo: physics and turbulence model, then the PDEs and
    // their source terms (PDESystem::initialize uses the turbulence model)
    auto& pde_mgr = sim().pde_manager();
    auto& icns = pde_mgr.register_icns();
    auto& teqn = pde_mgr.register_transport_pde("Temperature");
    sim().create_transport_model();
    sim().init_physics();
    sim().create_turbulence_model();
    for (auto& pp : sim().physics()) {
        pp->pre_init_actions();
        for (int lev = 0; lev < mesh().num_levels(); ++lev) {
            pp->initialize_fields(lev, mesh().Geom(lev));
        }
    }
    init_linear_profiles(
        sim().repo().get_field("velocity"),
        sim().repo().get_field("temperature"));
    for (auto& pp : sim().physics()) {
        pp->post_init_actions();
    }
    icns.initialize();
    teqn.initialize();

    // One step: the forcing is computed in pre_advance_work and written by
    // the statistics in post_advance_work
    auto& time = sim().time();
    time.new_timestep();
    time.set_current_cfl(2.0_rt, 0.0_rt, 0.0_rt);
    const amrex::Real dt = time.delta_t();
    auto& abl = sim().physics_manager().get<kynema_sgf::ABL>();
    abl.pre_advance_work();
    abl.post_advance_work();

    if (!amrex::ParallelDescriptor::IOProcessor()) {
        return;
    }
    const std::string stats_file =
        sim().io_manager().post_processing_directory() +
        "/abl_statistics00000.nc";
    auto ncf = ncutils::NCFile::open(stats_file, NC_NOWRITE);
    auto grp = ncf.group("mean_profiles");
    const size_t nlevels = grp.dim("nlevels").len();
    const int stats_level = amrex::min(stats_max_level, 1);
    const amrex::Real dz = mesh().Geom(stats_level).CellSize(2);
    EXPECT_EQ(nlevels, static_cast<size_t>(64 * (1 << stats_level)));

    std::vector<amrex::Real> hh(nlevels);
    std::vector<amrex::Real> fu(nlevels);
    std::vector<amrex::Real> fv(nlevels);
    std::vector<amrex::Real> ft(nlevels);
    grp.var("h").get(hh.data());
    grp.var("abl_meso_forcing_mom_x").get(fu.data(), {0, 0}, {1, nlevels});
    grp.var("abl_meso_forcing_mom_y").get(fv.data(), {0, 0}, {1, nlevels});
    grp.var("abl_meso_forcing_theta").get(ft.data(), {0, 0}, {1, nlevels});
    for (size_t i = 0; i < nlevels; ++i) {
        const amrex::Real z = hh[i];
        EXPECT_NEAR(z, (static_cast<amrex::Real>(i) + 0.5_rt) * dz, tol);
        const amrex::Real fu_gold =
            (meso_u_0 + (meso_u_z * z) - (u_0 + (u_z * z))) * gain / dt;
        const amrex::Real fv_gold =
            (meso_v_0 + (meso_v_z * z) - (v_0 + (v_z * z))) * gain / dt;
        const amrex::Real ft_gold =
            (meso_t_0 + (meso_t_z * z) - (t_0 + (t_z * z))) * gain / dt;
        EXPECT_NEAR(fu[i], fu_gold, tol) << "z = " << z;
        EXPECT_NEAR(fv[i], fv_gold, tol) << "z = " << z;
        EXPECT_NEAR(ft[i], ft_gold, tol) << "z = " << z;
    }
}

TEST_F(ABLStatsMesoTest, stats_meso_forcing_below_forcing_level)
{
    check_meso_forcing_output(0);
}

TEST_F(ABLStatsMesoTest, stats_meso_forcing_at_forcing_level)
{
    check_meso_forcing_output(1);
}

} // namespace kynema_sgf_tests
