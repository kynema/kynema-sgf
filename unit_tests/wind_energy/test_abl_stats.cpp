#include "abl_test_utils.H"
#include "ks_test_utils/iter_tools.H"
#include "ks_test_utils/test_utils.H"
#include "src/equation_systems/tke/TKE.H"
#include "src/wind_energy/ABL.H"
#include "src/wind_energy/ABLStats.H"
#include "src/incflo.H"
#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace kynema_sgf_tests {

namespace {
void init_field1(kynema_sgf::Field& fld)
{
    const int nlevels = fld.repo().num_active_levels();

    for (int lev = 0; lev < nlevels; ++lev) {
        const auto& farrs = fld(lev).arrays();
        amrex::ParallelFor(
            fld(lev), amrex::IntVect(0),
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                farrs[nbx](i, j, k) =
                    std::sin(0.01_rt * i) +
                    std::pow(static_cast<amrex::Real>(k), 0.2_rt) +
                    std::cos(0.01_rt * j);
            });
    }
    amrex::Gpu::streamSynchronize();
}

amrex::Real test_new_tke(
    kynema_sgf::Field& tke,
    kynema_sgf::Field& tkeold,
    kynema_sgf::Field& conv_term,
    kynema_sgf::Field& buoy_prod,
    kynema_sgf::Field& shear_prod,
    kynema_sgf::Field& dissipation,
    kynema_sgf::ScratchField& diffusion,
    const amrex::Real dt)
{
    amrex::Real error_total = 0;

    for (int lev = 0; lev < tke.repo().num_active_levels(); ++lev) {

        // Form tke estimate by adding to the old tke field
        const auto& tke_old_arrs = tkeold(lev).arrays();
        const auto& buoy_prod_arrs = buoy_prod(lev).const_arrays();
        const auto& shear_prod_arrs = shear_prod(lev).const_arrays();
        const auto& dissipation_arrs = dissipation(lev).const_arrays();
        const auto& diffusion_arrs = diffusion(lev).const_arrays();
        const auto& conv_arrs = conv_term(lev).const_arrays();
        amrex::ParallelFor(
            tkeold(lev), amrex::IntVect(0),
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                tke_old_arrs[nbx](i, j, k) +=
                    dt *
                    (conv_arrs[nbx](i, j, k) + shear_prod_arrs[nbx](i, j, k) +
                     buoy_prod_arrs[nbx](i, j, k) -
                     dissipation_arrs[nbx](i, j, k) +
                     diffusion_arrs[nbx](i, j, k));
            });
        amrex::Gpu::streamSynchronize();

        // Difference between tke estimate and tke calculated by the code
        error_total += amrex::ReduceSum(
            tke(lev), tkeold(lev), 0,
            [=] AMREX_GPU_HOST_DEVICE(
                amrex::Box const& bx,
                amrex::Array4<amrex::Real const> const& tke_arr,
                amrex::Array4<amrex::Real const> const& tke_est)
                -> amrex::Real {
                amrex::Real error = 0;

                amrex::Loop(bx, [=, &error](int i, int j, int k) {
                    error += std::abs(tke_arr(i, j, k) - tke_est(i, j, k));
                });

                return error;
            });
    }
    return error_total;
}

// Temperature with a capping inversion centered at z_inv, ghosts included
void init_inversion_temperature(
    kynema_sgf::Field& temperature, const amrex::Real z_inv)
{
    const auto& mesh = temperature.repo().mesh();
    for (int lev = 0; lev < temperature.repo().num_active_levels(); ++lev) {
        const auto& problo = mesh.Geom(lev).ProbLoArray();
        const auto& dx = mesh.Geom(lev).CellSizeArray();
        const auto& farrs = temperature(lev).arrays();
        amrex::ParallelFor(
            temperature(lev), temperature.num_grow(),
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                const amrex::Real z = problo[2] + ((k + 0.5_rt) * dx[2]);
                farrs[nbx](i, j, k) =
                    300.0_rt + (5.0_rt * std::tanh((z - z_inv) / 20.0_rt));
            });
    }
    amrex::Gpu::streamSynchronize();
}

void remove_nans(kynema_sgf::Field& field)
{
    for (int lev = 0; lev < field.repo().num_active_levels(); ++lev) {
        const auto& farrs = field(lev).arrays();
        amrex::ParallelFor(
            field(lev), amrex::IntVect(0), field(lev).nComp(),
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k, int n) {
                farrs[nbx](i, j, k, n) = std::isnan(farrs[nbx](i, j, k, n))
                                             ? 0.0_rt
                                             : farrs[nbx](i, j, k, n);
            });
    }
    amrex::Gpu::streamSynchronize();
}
} // namespace

TEST_F(ABLMeshTest, stats_tke_diffusion)
{
    // This test checks the implementation of the calc_diffusion routine to see
    // if it does what it is intended to do
    constexpr amrex::Real tol =
        std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt;
    constexpr amrex::Real val_shear = 0.5_rt;
    constexpr amrex::Real val_buoy = 0.4_rt;
    constexpr amrex::Real val_dissip = 0.3_rt;
    constexpr amrex::Real val_conv = 0.2_rt;
    constexpr amrex::Real val_tke = 1.6_rt;
    constexpr amrex::Real val_tkeold = 1.0_rt;
    constexpr amrex::Real dt = 0.1_rt;
    constexpr amrex::Real expected_diff = ((val_tke - val_tkeold) / dt) -
                                          val_conv - val_shear - val_buoy +
                                          val_dissip;

    populate_parameters();
    initialize_mesh();

    // Register fields and eqs for the sake of a functional test
    sim().repo().declare_field("temperature", 1, 3);
    sim().pde_manager().register_icns();

    // Register fields used in turbulence model OneEqKsgs
    auto& shear = sim().repo().declare_field("shear_prod", 1, 1);
    auto& buoy = sim().repo().declare_field("buoy_prod", 1, 1);
    auto& dissip = sim().repo().declare_field("dissipation", 1, 1);
    auto diff = sim().repo().create_scratch_field("diffusion", 1, 1);
    // Register transport pde for tke
    auto& tke_eqn = sim().pde_manager().register_transport_pde(
        kynema_sgf::pde::TKE::pde_name());
    auto& tke = tke_eqn.fields().field;

    // Populate values of fields
    shear.setVal(val_shear);
    buoy.setVal(val_buoy);
    dissip.setVal(val_dissip);
    tke_eqn.fields().conv_term.setVal(val_conv);
    tke.setVal(val_tke);
    tke.state(kynema_sgf::FieldState::Old).setVal(val_tkeold);

    // Initialize ABL Stats
    kynema_sgf::ABLWallFunction wall_func(sim());
    kynema_sgf::ABLStats stats(sim(), wall_func, 2, 0);

    // Calculate diffusion term
    stats.calc_tke_diffusion(*diff, buoy, shear, dissip, dt);

    // Check answer
    const auto min_val = utils::field_min(*diff, 0);
    const auto max_val = utils::field_max(*diff, 0);
    EXPECT_NEAR(expected_diff, min_val, tol);
    EXPECT_NEAR(expected_diff, max_val, tol);
}

TEST_F(ABLMeshTest, stats_energy_budget)
{
    // This test checks the assumptions behind the calc_diffusion routine
    constexpr amrex::Real tol =
        std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt;
    constexpr amrex::Real dt = 0.1_rt;
    constexpr amrex::Real val_shear = 0.5_rt;
    constexpr amrex::Real val_buoy = 0.4_rt;
    constexpr amrex::Real val_tlscale = 0.3_rt;

    // Set up turbulence model and other input arguments
    {
        amrex::ParmParse pp("turbulence");
        pp.add("model", (std::string) "OneEqKsgsM84");
    }
    {
        amrex::ParmParse pp("time");
        pp.add("fixed_dt", dt);
    }
    {
        amrex::ParmParse pp("TKE");
        pp.add("source_terms", (std::string) "KsgsM84Src");
    }
    {
        amrex::ParmParse pp("transport");
        pp.add("viscosity", 1.0e-5_rt);
    }

    // incflo.diffusion_type = 1
    populate_parameters();
    initialize_mesh();

    auto& icns = sim().pde_manager().register_icns();
    sim().init_physics();
    sim().create_turbulence_model();
    icns.initialize();
    sim().turbulence_model().post_init_actions();

    // Initialize ABL velocity
    const int lev = 0;
    for (auto& pp : sim().physics()) {
        pp->pre_init_actions();
        pp->initialize_fields(lev, sim().mesh().Geom(lev));
    }

    // Register transport pde for tke
    auto& tke_eqn = sim().pde_manager().register_transport_pde(
        kynema_sgf::pde::TKE::pde_name());
    tke_eqn.initialize();
    auto& tke = tke_eqn.fields().field;

    // Initialize ABL Stats
    kynema_sgf::ABLWallFunction wall_func(sim());
    kynema_sgf::ABLStats stats(sim(), wall_func, 2, 0);

    // Set initial tke value and advance states
    init_field1(tke);
    sim().pde_manager().rotate_state_history();

    // Initialize fields for tke source term
    auto& shear = sim().repo().get_field("shear_prod");
    auto& buoy = sim().repo().get_field("buoy_prod");
    auto& tlscale = sim().repo().get_field("turb_lscale");
    shear.setVal(val_shear);
    buoy.setVal(val_buoy);
    tlscale.setVal(val_tlscale);

    // Set up new and NPH density for the sake of src term
    auto& density_nph =
        sim().repo().get_field("density").state(kynema_sgf::FieldState::NPH);
    density_nph.setVal(1.0_rt);

    // Setup mask_cell array to avoid errors in solve
    auto& mask_cell = sim().repo().declare_int_field("mask_cell", 1, 1);
    mask_cell.setVal(1);

    // Populate advection velocities
    icns.pre_advection_actions(kynema_sgf::FieldState::Old);

    // Step forward in time for tke equation
    sim().turbulence_model().update_turbulent_viscosity(
        kynema_sgf::FieldState::Old, DiffusionType::Crank_Nicolson);
    tke_eqn.compute_advection_term(kynema_sgf::FieldState::Old);
    // Remove NaNs (not sure why they're there, but need to be removed)
    remove_nans(tke_eqn.fields().conv_term);
    tke_eqn.compute_mueff(kynema_sgf::FieldState::Old);
    tke_eqn.compute_source_term(kynema_sgf::FieldState::NPH);
    tke_eqn.compute_diffusion_term(kynema_sgf::FieldState::New);
    tke_eqn.compute_predictor_rhs(DiffusionType::Crank_Nicolson);
    tke_eqn.solve(0.5_rt * dt);
    tke_eqn.post_solve_actions();

    // Calculate diffusion term
    auto& dissip = sim().repo().get_field("dissipation");
    auto diff = sim().repo().create_scratch_field("diffusion", 1, 1);
    stats.calc_tke_diffusion(*diff, buoy, shear, dissip, dt);

    // Check assumptions in diffusion term: sum of terms gets result
    const amrex::Real err_total = test_new_tke(
        tke, tke.state(kynema_sgf::FieldState::Old), tke_eqn.fields().conv_term,
        buoy, shear, dissip, *(diff), dt);
    EXPECT_NEAR(err_total, 0.0_rt, tol);
}

TEST_F(ABLMeshTest, stats_capping_inversion_height)
{
    constexpr amrex::Real tol =
        std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt;
    populate_parameters();
    initialize_mesh();

    auto& pde_mgr = sim().pde_manager();
    pde_mgr.register_icns();
    pde_mgr.register_transport_pde("Temperature");
    sim().init_physics();

    // Largest dtheta/dz is closest to the cell centered at z = 27.5 dz
    auto& temperature = sim().repo().get_field("temperature");
    init_inversion_temperature(temperature, 425.0_rt);
    const amrex::Real dz = sim().mesh().Geom(0).CellSize(2);
    const amrex::Real zi_gold = 27.5_rt * dz;

    const auto& abl = sim().physics_manager().get<kynema_sgf::ABL>();
    kynema_sgf::ABLStats stats(sim(), abl.abl_wall_function(), 2, -1);
    stats.post_init_actions();
    stats.compute_zi();
    // zi is known on every rank, not only the I/O rank
    EXPECT_NEAR(stats.zi(), zi_gold, tol * zi_gold);
}

} // namespace kynema_sgf_tests
