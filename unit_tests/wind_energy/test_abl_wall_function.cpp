#include "abl_test_utils.H"
#include "src/wind_energy/ABLWallFunction.H"
#include "src/wind_energy/MOData.H"
#include "src/utilities/FieldPlaneAveraging.H"
#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace kynema_sgf_tests {

namespace {
//! Q L = -u*^3 theta / (kappa g): the flux and the Obukhov length agree
amrex::Real mo_flux_times_length(const kynema_sgf::MOData& mo)
{
    return -mo.utau * mo.utau * mo.utau * mo.theta_mean /
           (mo.kappa * mo.gravity);
}
} // namespace

//! ABL::pre_advance_work calls update_umean and then, with
//! ABLMesoForcingTemp, update_tflux with the flux of the mesoscale file.
class ABLWallFunctionTest : public ABLMeshTest
{
protected:
    //! Uniform 8 m/s wind at 300 K
    void setup_fields()
    {
        initialize_mesh();
        auto& pde_mgr = sim().pde_manager();
        pde_mgr.register_icns();
        pde_mgr.register_transport_pde("Temperature");
        auto& velocity = sim().repo().get_field("velocity");
        velocity.setVal(0.0_rt);
        velocity.setVal(8.0_rt, 0, 1);
        sim().repo().get_field("temperature").setVal(300.0_rt);
    }
};

TEST_F(ABLWallFunctionTest, meso_tflux_keeps_surface_temperature_flux)
{
    constexpr amrex::Real tol =
        std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt;
    populate_parameters();
    {
        amrex::ParmParse pp("ABL");
        pp.add("surface_temp_rate", -0.25_rt);
        pp.add("surface_temp_init", 299.5_rt);
    }
    setup_fields();

    kynema_sgf::VelPlaneAveraging vpa(sim(), 2, -1);
    kynema_sgf::FieldPlaneAveraging tpa(
        sim().repo().get_field("temperature"), sim().time(), 2, -1);
    vpa();
    tpa();

    kynema_sgf::ABLWallFunction wall_func(sim());
    wall_func.init_log_law_height(0);
    const auto& mo = wall_func.mo();
    EXPECT_EQ(
        mo.alg_type, kynema_sgf::MOData::ThetaCalcType::SURFACE_TEMPERATURE);

    // Surface colder than the air: downward heat flux
    wall_func.update_umean(vpa, tpa);
    const amrex::Real flux = mo.surf_temp_flux;
    EXPECT_LT(flux, 0.0_rt);

    // The mesoscale flux must not replace the flux of the surface temperature
    wall_func.update_tflux(0.0_rt);
    EXPECT_NEAR(mo.surf_temp_flux, flux, tol);
    EXPECT_NEAR(
        mo.surf_temp_flux * mo.obukhov_len, mo_flux_times_length(mo),
        1.0e-4_rt * std::abs(mo_flux_times_length(mo)));
}

TEST_F(ABLWallFunctionTest, meso_tflux_sets_heat_flux)
{
    constexpr amrex::Real tol =
        std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt;
    populate_parameters();
    {
        amrex::ParmParse pp("ABL");
        pp.add("surface_temp_flux", 0.05_rt);
    }
    setup_fields();

    kynema_sgf::VelPlaneAveraging vpa(sim(), 2, -1);
    kynema_sgf::FieldPlaneAveraging tpa(
        sim().repo().get_field("temperature"), sim().time(), 2, -1);
    vpa();
    tpa();

    kynema_sgf::ABLWallFunction wall_func(sim());
    wall_func.init_log_law_height(0);
    const auto& mo = wall_func.mo();
    EXPECT_EQ(mo.alg_type, kynema_sgf::MOData::ThetaCalcType::HEAT_FLUX);

    wall_func.update_umean(vpa, tpa);
    EXPECT_NEAR(mo.surf_temp_flux, 0.05_rt, tol);

    // With a surface heat flux the mesoscale flux is the boundary condition
    wall_func.update_tflux(0.1_rt);
    EXPECT_NEAR(mo.surf_temp_flux, 0.1_rt, tol);
}

} // namespace kynema_sgf_tests
