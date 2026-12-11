#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include "abl_test_utils.H"
#include "ks_test_utils/test_utils.H"
#include "src/wind_energy/ABL.H"
#include "src/equation_systems/icns/source_terms/ABLMesoForcingMom.H"
#include "src/equation_systems/temperature/source_terms/ABLMesoForcingTemp.H"
#include "src/utilities/ncutils/nc_interface.H"

#include "AMReX_ParReduce.H"
#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace kynema_sgf_tests {

namespace {

// Linear profiles of the flow and of the mesoscale file. The forcing is then
// linear in z in both modes, and its linear interpolation onto the cell
// centers is exact:
// - profile assimilation (direct): (file - plane average) * gain / dt
// - tendency forcing: the file values themselves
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

// Largest difference between one component of a level-0 source term and
// the linear profile a_0 + a_z * z
amrex::Real max_error_from_linear(
    const kynema_sgf::Field& src,
    const int icomp,
    const amrex::Real a_0,
    const amrex::Real a_z)
{
    const auto& geom = src.repo().mesh().Geom(0);
    const auto& problo = geom.ProbLoArray();
    const auto& dx = geom.CellSizeArray();
    const auto& arrs = src(0).const_arrays();
    amrex::Real err = amrex::ParReduce(
        amrex::TypeList<amrex::ReduceOpMax>{}, amrex::TypeList<amrex::Real>{},
        src(0), amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) noexcept
            -> amrex::GpuTuple<amrex::Real> {
            const amrex::Real z = problo[2] + ((k + 0.5_rt) * dx[2]);
            return {std::abs(arrs[nbx](i, j, k, icomp) - (a_0 + (a_z * z)))};
        });
    amrex::ParallelDescriptor::ReduceRealMax(err);
    return err;
}

} // namespace

class ABLMesoForcingTest : public ABLMeshTest
{
protected:
    void check_meso_forcing(const bool tendency);
};

/* Mesoscale forcing source terms before and after their first update
 *
 *  The forcing profiles are computed in ABL::pre_advance_work, at the start
 *  of a time step. The initial pressure iterations
 *  (incflo.initial_iterations > 0) apply the source terms before that, so
 *  the source terms must be exactly zero until the first update, and must
 *  not contain whatever the memory of the profiles held. After the first
 *  update they must match the exact forcing.
 */
void ABLMesoForcingTest::check_meso_forcing(const bool tendency)
{
    constexpr amrex::Real tol =
        std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt;
    const std::string meso_file{"abl_meso_forcing.nc"};

    populate_parameters();
    {
        amrex::ParmParse pp("ABL");
        pp.add("mesoscale_forcing", meso_file);
        pp.add("tendency_forcing", static_cast<int>(tendency));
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
    initialize_mesh();

    // Same order as incflo: physics, then the source terms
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

    // With amrex.init_snan (the default of debug builds), every element of
    // an AMReX vector that is resized without a value is a signaling NaN
    const bool init_snan = amrex::InitSNaN();
    amrex::SetInitSNaN(true);
    kynema_sgf::pde::icns::ABLMesoForcingMom meso_mom(sim());
    kynema_sgf::pde::temperature::ABLMesoForcingTemp meso_temp(sim());
    amrex::SetInitSNaN(init_snan);

    auto& src_icns = icns.fields().src_term;
    auto& src_temp = teqn.fields().src_term;

    // Before the first update (as in the initial iterations): no forcing
    src_icns.setVal(0.0_rt);
    src_temp.setVal(0.0_rt);
    meso_mom(0, kynema_sgf::FieldState::New, src_icns(0));
    meso_temp(0, kynema_sgf::FieldState::New, src_temp(0));
    EXPECT_FALSE(src_icns(0).contains_nan(0, AMREX_SPACEDIM, 0));
    EXPECT_FALSE(src_temp(0).contains_nan(0, 1, 0));
    for (int i = 0; i < AMREX_SPACEDIM; ++i) {
        EXPECT_NEAR(utils::field_min(src_icns, i), 0.0_rt, tol);
        EXPECT_NEAR(utils::field_max(src_icns, i), 0.0_rt, tol);
    }
    EXPECT_NEAR(utils::field_min(src_temp), 0.0_rt, tol);
    EXPECT_NEAR(utils::field_max(src_temp), 0.0_rt, tol);

    // First update, at the start of the first time step
    auto& time = sim().time();
    time.new_timestep();
    time.set_current_cfl(2.0_rt, 0.0_rt, 0.0_rt);
    const amrex::Real dt = time.delta_t();
    ASSERT_GT(dt, 0.0_rt);
    auto& abl = sim().physics_manager().get<kynema_sgf::ABL>();
    abl.pre_advance_work();

    src_icns.setVal(0.0_rt);
    src_temp.setVal(0.0_rt);
    meso_mom(0, kynema_sgf::FieldState::New, src_icns(0));
    meso_temp(0, kynema_sgf::FieldState::New, src_temp(0));
    EXPECT_FALSE(src_icns(0).contains_nan(0, AMREX_SPACEDIM, 0));
    EXPECT_FALSE(src_temp(0).contains_nan(0, 1, 0));

    // Exact forcing a_0 + a_z * z of each equation
    const amrex::Real fac = gain / dt;
    const amrex::Real fu_0 = tendency ? meso_u_0 : ((meso_u_0 - u_0) * fac);
    const amrex::Real fu_z = tendency ? meso_u_z : ((meso_u_z - u_z) * fac);
    const amrex::Real fv_0 = tendency ? meso_v_0 : ((meso_v_0 - v_0) * fac);
    const amrex::Real fv_z = tendency ? meso_v_z : ((meso_v_z - v_z) * fac);
    const amrex::Real ft_0 = tendency ? meso_t_0 : ((meso_t_0 - t_0) * fac);
    const amrex::Real ft_z = tendency ? meso_t_z : ((meso_t_z - t_z) * fac);
    EXPECT_NEAR(max_error_from_linear(src_icns, 0, fu_0, fu_z), 0.0_rt, tol);
    EXPECT_NEAR(max_error_from_linear(src_icns, 1, fv_0, fv_z), 0.0_rt, tol);
    EXPECT_NEAR(
        max_error_from_linear(src_icns, 2, 0.0_rt, 0.0_rt), 0.0_rt, tol);
    EXPECT_NEAR(max_error_from_linear(src_temp, 0, ft_0, ft_z), 0.0_rt, tol);
}

TEST_F(ABLMesoForcingTest, meso_forcing_profile_assimilation)
{
    check_meso_forcing(false);
}

TEST_F(ABLMesoForcingTest, meso_forcing_tendency) { check_meso_forcing(true); }

} // namespace kynema_sgf_tests
