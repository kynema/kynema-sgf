#include "abl_test_utils.H"
#include "src/wind_energy/ABLWallFunction.H"
#include "src/wind_energy/MOData.H"
#include "src/utilities/FieldPlaneAveraging.H"
#include "src/utilities/trig_ops.H"
#include "src/incflo_enums.H"
#include "src/turbulence/TurbulenceModel.H"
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

//! One explicit diffusion step of the temperature equation above a wall-modeled
//! lower boundary. With no advection, no sources and no vertical temperature
//! gradient in the fluid, the plane-mean temperature of the first cell changes
//! by dt * q / dz, where q is the upward surface temperature flux.
class ABLTempWallModelTest : public ABLMeshTest
{
protected:
    //! Returns the change of the plane-mean first-cell temperature
    amrex::Real first_cell_temperature_change(
        const std::string& model,
        const bool heat_flux_mode,
        const amrex::Real surface_value,
        const bool perturb)
    {
        populate_parameters();
        {
            amrex::ParmParse pp("geometry");
            amrex::Vector<int> periodic{{1, 1, 0}};
            pp.addarr("is_periodic", periodic);
        }
        {
            // Split the wall plane into four boxes
            amrex::ParmParse pp("amr");
            pp.add("max_grid_size", 4);
            pp.add("blocking_factor", 4);
        }
        {
            amrex::ParmParse pp("zlo");
            pp.add("type", (std::string) "wall_model");
            pp.add("temperature_type", (std::string) "wall_model");
        }
        {
            amrex::ParmParse pp("zhi");
            pp.add("type", (std::string) "slip_wall");
        }
        {
            amrex::ParmParse pp("incflo");
            pp.add("diffusion_type", 0);
        }
        {
            amrex::ParmParse pp("transport");
            pp.add("viscosity", 0.01_rt);
        }
        {
            amrex::ParmParse pp("time");
            pp.add("fixed_dt", m_dt);
        }
        {
            amrex::ParmParse pp("ABL");
            pp.add("wall_shear_stress_type", model);
            if (heat_flux_mode) {
                pp.add("surface_temp_flux", surface_value);
            } else {
                pp.add("surface_temp_rate", 0.0_rt);
                pp.add("surface_temp_init", surface_value);
            }
        }
        initialize_mesh();

        auto& pde_mgr = sim().pde_manager();
        pde_mgr.register_icns();
        sim().create_turbulence_model();
        sim().turbulence_model().post_init_actions();
        sim().init_physics();

        auto& repo = sim().repo();
        auto& velocity = repo.get_field("velocity");
        auto& temperature = repo.get_field("temperature");
        repo.get_field("density").setVal(m_rho);

        // Horizontal wind (m_uval, m_vval) at m_tval. The temperature
        // perturbation has a zero plane mean; the wind speed varies from cell
        // to cell and its plane mean is perturbed_mean_wind_speed().
        const auto& geom = sim().mesh().Geom(0);
        const auto& problo = geom.ProbLoArray();
        const auto& probhi = geom.ProbHiArray();
        const auto& dx = geom.CellSizeArray();
        const amrex::Real amp = perturb ? 1.0_rt : 0.0_rt;
        const amrex::Real uval = m_uval;
        const amrex::Real vval = m_vval;
        const amrex::Real tval = m_tval;
        const amrex::Real two_pi = kynema_sgf::utils::two_pi();
        for (amrex::MFIter mfi(velocity(0)); mfi.isValid(); ++mfi) {
            const auto& bx = mfi.growntilebox();
            const auto& vel = velocity(0).array(mfi);
            const auto& theta = temperature(0).array(mfi);
            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
                const amrex::Real xi =
                    ((i + 0.5_rt) * dx[0]) / (probhi[0] - problo[0]);
                const amrex::Real eta =
                    ((j + 0.5_rt) * dx[1]) / (probhi[1] - problo[1]);
                vel(i, j, k, 0) = uval + (amp * 1.5_rt * std::sin(two_pi * xi));
                vel(i, j, k, 1) =
                    vval + (amp * 0.75_rt * std::cos(two_pi * eta));
                vel(i, j, k, 2) = 0.0_rt;
                theta(i, j, k) = tval + (amp * 0.5_rt * std::sin(two_pi * xi) *
                                         std::cos(two_pi * eta));
            });
        }

        // Plane averages and Monin-Obukhov update; registers the wall models
        for (auto& pp : sim().physics()) {
            pp->post_init_actions();
        }
        pde_mgr.advance_states();

        auto& teqn = pde_mgr("Temperature-" + pde_mgr.scheme());
        teqn.initialize();
        sim().turbulence_model().update_turbulent_viscosity(
            kynema_sgf::FieldState::Old, DiffusionType::Crank_Nicolson);
        teqn.compute_mueff(kynema_sgf::FieldState::Old);

        teqn.fields().src_term.setVal(0.0_rt);
        teqn.fields().conv_term.setVal(0.0_rt);

        const amrex::Real t_before = first_cell_mean(temperature);
        teqn.compute_diffusion_term(kynema_sgf::FieldState::Old);
        auto& mask_cell = repo.declare_int_field("mask_cell", 1, 1);
        mask_cell.setVal(1);
        teqn.compute_predictor_rhs(DiffusionType::Explicit);

        m_dz = dx[2];
        return first_cell_mean(temperature) - t_before;
    }

    amrex::Real first_cell_mean(const kynema_sgf::Field& field)
    {
        const auto& domain = sim().mesh().Geom(0).Domain();
        amrex::Box slab = domain;
        slab.setBig(2, domain.smallEnd(2));
        return field(0).sum(slab, 0) / static_cast<amrex::Real>(slab.numPts());
    }

    //! Plane mean of the horizontal wind speed set by
    //! first_cell_temperature_change with perturb = true, from the cell centres
    amrex::Real perturbed_mean_wind_speed()
    {
        const auto& domain = sim().mesh().Geom(0).Domain();
        const int nx = domain.length(0);
        const int ny = domain.length(1);
        const amrex::Real two_pi = kynema_sgf::utils::two_pi();
        amrex::Real total = 0.0_rt;
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                const amrex::Real u =
                    m_uval + (1.5_rt * std::sin(two_pi * (i + 0.5_rt) / nx));
                const amrex::Real v =
                    m_vval + (0.75_rt * std::cos(two_pi * (j + 0.5_rt) / ny));
                total += std::sqrt((u * u) + (v * v));
            }
        }
        return total / static_cast<amrex::Real>(nx * ny);
    }

    //! Temperature change of the first cell for an upward flux q
    [[nodiscard]] amrex::Real expected_change(const amrex::Real q) const
    {
        return m_dt * q / m_dz;
    }

    //! rtol is relative to the expected change; roundoff is always allowed
    void check_heat_flux(const std::string& model, const amrex::Real rtol)
    {
        const amrex::Real change =
            first_cell_temperature_change(model, true, m_flux, true);
        const amrex::Real expected = expected_change(m_flux);
        EXPECT_GT(change, 0.0_rt) << model;
        EXPECT_NEAR(change, expected, amrex::max(rtol * expected, m_tol))
            << model;
    }

    const amrex::Real m_dt{500.0_rt};
    const amrex::Real m_rho{1.2_rt};
    const amrex::Real m_uval{4.8_rt};
    const amrex::Real m_vval{6.4_rt};
    const amrex::Real m_tval{300.0_rt};
    const amrex::Real m_flux{0.05_rt};
    // Roundoff of a 300 K temperature with a margin of 100; the expected
    // changes are 0.6 K to 1.6 K, so this also resolves them in single
    // precision
    const amrex::Real m_tol{
        std::numeric_limits<amrex::Real>::epsilon() * 100.0_rt * m_tval};
    // The Monin-Obukhov models recover the flux from the surface temperature
    // of the last friction-velocity iteration, which stops at 1e-5 m/s
    const amrex::Real m_rtol_mo{1.0e-4_rt};
    amrex::Real m_dz{0.0_rt};
};

TEST_F(ABLTempWallModelTest, heat_flux_constant)
{
    check_heat_flux("constant", m_rtol_mo);
}

TEST_F(ABLTempWallModelTest, heat_flux_local)
{
    check_heat_flux("local", m_rtol_mo);
}

TEST_F(ABLTempWallModelTest, heat_flux_schumann)
{
    check_heat_flux("schumann", m_rtol_mo);
}

TEST_F(ABLTempWallModelTest, heat_flux_moeng)
{
    check_heat_flux("moeng", m_rtol_mo);
}

TEST_F(ABLTempWallModelTest, heat_flux_donelan)
{
    check_heat_flux("donelan", 0.0_rt);
}

TEST_F(ABLTempWallModelTest, heat_flux_donelan_downward)
{
    // A negative (downward) flux cools the first cell by the same amount
    const amrex::Real change =
        first_cell_temperature_change("donelan", true, -m_flux, true);
    EXPECT_NEAR(change, expected_change(-m_flux), m_tol);
}

TEST_F(ABLTempWallModelTest, surface_temperature_donelan)
{
    // Donelan bulk formula: q = 0.0012 * <U> * (theta_s - <theta>), with a
    // non-uniform wind and a plane-mean temperature of 300 K over a 302 K
    // surface
    const amrex::Real change =
        first_cell_temperature_change("donelan", false, 302.0_rt, true);
    const amrex::Real wspd = perturbed_mean_wind_speed();
    EXPECT_GT(wspd, 8.0_rt);
    EXPECT_GT(change, 0.0_rt);
    EXPECT_NEAR(change, expected_change(0.0012_rt * wspd * 2.0_rt), m_tol);
}

TEST_F(ABLTempWallModelTest, surface_temperature_donelan_cold_surface)
{
    // The same wind over a 297 K surface
    const amrex::Real change =
        first_cell_temperature_change("donelan", false, 297.0_rt, true);
    const amrex::Real wspd = perturbed_mean_wind_speed();
    EXPECT_LT(change, 0.0_rt);
    EXPECT_NEAR(change, expected_change(0.0012_rt * wspd * (-3.0_rt)), m_tol);
}

TEST_F(ABLTempWallModelTest, surface_temperature_moeng)
{
    // A surface warmer than the air heats the first cell with Moeng as well
    const amrex::Real change =
        first_cell_temperature_change("moeng", false, 302.0_rt, false);
    EXPECT_GT(change, 0.0_rt);
}

} // namespace kynema_sgf_tests
