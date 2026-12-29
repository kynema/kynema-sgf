#include "ks_test_utils/MeshTest.H"
#include "ks_test_utils/iter_tools.H"
#include "ks_test_utils/test_utils.H"
#include "src/ocean_waves/utils/wave_utils_K.H"
#include "src/ocean_waves/OceanWaves.H"
#include "src/ocean_waves/relaxation_zones/W2AWaves.H"
#include "src/ocean_waves/relaxation_zones/relaxation_zones_ops.H"
#include "src/boundary_conditions/field_boundary_fill/OceanWavesBoundary.H"
#include "src/utilities/constants.H"
#include "src/physics/multiphase/MultiPhase.H"
#include "src/equation_systems/icns/icns_advection.H"
#include "AMReX_REAL.H"

#include <array>
#include <numbers>

using namespace amrex::literals;

namespace kynema_sgf_tests {

namespace {
amrex::Real bottom_row_mean_u(kynema_sgf::Field& ow_vel, amrex::Real x_max);
amrex::Real max_surface_displacement(
    kynema_sgf::Field& levelset, amrex::Real x_lo, amrex::Real x_hi);
} // namespace

class OceanWavesOpTest : public MeshTest
{
protected:
    void populate_parameters() override
    {
        MeshTest::populate_parameters();

        {
            amrex::ParmParse pp("amr");
            amrex::Vector<int> ncell{{64, 4, 16}};
            pp.add("max_level", 0);
            pp.add("max_grid_size", 4);
            pp.addarr("n_cell", ncell);
        }
        {
            amrex::ParmParse pp("geometry");
            amrex::Vector<amrex::Real> problo{{0.0_rt, -0.25_rt, -1}};
            amrex::Vector<amrex::Real> probhi{{8.0_rt, 0.25_rt, 1}};

            pp.addarr("prob_lo", problo);
            pp.addarr("prob_hi", probhi);
        }
        {
            // Periodicity
            amrex::ParmParse pp("geometry");
            amrex::Vector<int> periodic{{0, 0, 0}};
            pp.addarr("is_periodic", periodic);
            // Boundary conditions
            amrex::ParmParse ppxlo("xlo");
            ppxlo.add("type", (std::string) "slip_wall");
            amrex::ParmParse ppylo("ylo");
            ppylo.add("type", (std::string) "slip_wall");
            amrex::ParmParse ppzlo("zlo");
            ppzlo.add("type", (std::string) "slip_wall");
            amrex::ParmParse ppxhi("xhi");
            ppxhi.add("type", (std::string) "slip_wall");
            amrex::ParmParse ppyhi("yhi");
            ppyhi.add("type", (std::string) "slip_wall");
            amrex::ParmParse ppzhi("zhi");
            ppzhi.add("type", (std::string) "slip_wall");
        }
        {
            // Physics
            amrex::ParmParse pp("incflo");
            amrex::Vector<std::string> phystr{"MultiPhase", "OceanWaves"};
            pp.addarr("physics", phystr);
            pp.add("use_godunov", 1);
        }
    }

    // Linear waves, wave generation at x-low with given gas velocity; fields
    // initialized, boundaries filled
    void init_wave_generation_case(
        const amrex::Vector<amrex::Real>& gas_vel,
        const amrex::Real phase_offset)
    {
        populate_parameters();
        {
            amrex::ParmParse pp("OceanWaves");
            pp.add("label", (std::string) "lin_ow");
            amrex::ParmParse ppow("OceanWaves.lin_ow");
            ppow.add("type", (std::string) "LinearWaves");
            ppow.add("wave_height", 0.05_rt);
            ppow.add("wave_length", 1.0_rt);
            ppow.add("water_depth", 1.0_rt);
            ppow.add("wave_phase_offset_radians", phase_offset);
            ppow.add("relax_zone_gen_length", 2.0_rt);
            ppow.add("numerical_beach_length", 4.0_rt);
        }
        {
            amrex::ParmParse pp("time");
            pp.add("fixed_dt", 0.1_rt);
        }
        {
            amrex::ParmParse ppxlo("xlo");
            ppxlo.add("type", (std::string) "wave_generation");
            ppxlo.addarr("velocity", gas_vel);
            ppxlo.add("vof", 0.0_rt);
            ppxlo.add("density", 1.0_rt);
        }

        initialize_mesh();
        auto& pde_mgr = sim().pde_manager();
        pde_mgr.register_icns();
        sim().init_physics();
        sim().init_field_boundaries();
        auto& oceanwaves =
            sim().physics_manager().get<kynema_sgf::ocean_waves::OceanWaves>();
        auto& oceanwaves_bndry = sim()
                                     .field_boundary_manager()
                                     .get<kynema_sgf::OceanWavesBoundary>();
        auto& repo = sim().repo();
        repo.get_field("velocity").setVal(gas_vel, 3);
        oceanwaves.pre_init_actions();
        for (int lev = 0; lev < repo.num_active_levels(); ++lev) {
            oceanwaves.initialize_fields(lev, mesh().Geom(lev));
        }
        oceanwaves.post_init_actions();
        oceanwaves_bndry.post_init_actions();
    }

    // Linear-wave targets at t = 0 (generation zone 2 m = 2 wavelengths);
    // returns bottom-row mean of x target velocity there
    amrex::Real linear_target_bottom_mean_u(const int zero_mass_transport)
    {
        populate_parameters();
        {
            amrex::ParmParse pp("OceanWaves");
            pp.add("label", (std::string) "lin_ow");
            amrex::ParmParse ppow("OceanWaves.lin_ow");
            ppow.add("type", (std::string) "LinearWaves");
            ppow.add("wave_height", 0.05_rt);
            ppow.add("wave_length", 1.0_rt);
            ppow.add("water_depth", 1.0_rt);
            ppow.add("relax_zone_gen_length", 2.0_rt);
            ppow.add("numerical_beach_length", 4.0_rt);
            if (zero_mass_transport >= 0) {
                ppow.add("zero_mass_transport", zero_mass_transport != 0);
            }
        }
        {
            amrex::ParmParse pp("time");
            pp.add("fixed_dt", 0.1_rt);
        }
        initialize_mesh();
        auto& pde_mgr = sim().pde_manager();
        pde_mgr.register_icns();
        sim().init_physics();
        sim().init_field_boundaries();
        auto& oceanwaves =
            sim().physics_manager().get<kynema_sgf::ocean_waves::OceanWaves>();
        oceanwaves.pre_init_actions();
        auto& repo = sim().repo();
        for (int lev = 0; lev < repo.num_active_levels(); ++lev) {
            oceanwaves.initialize_fields(lev, mesh().Geom(lev));
        }
        oceanwaves.post_init_actions();
        return bottom_row_mean_u(repo.get_field("ow_velocity"), 2.0_rt);
    }

    // Linear waves with an outlet relaxation zone (generation zone 0 to 2 m,
    // outlet zone 6 to 8 m); returns the largest initial displacement of the
    // interface from the zero sea level in the bulk, 3 m < x < 5 m.
    // initialize_wave_field is left unset when the argument is negative
    amrex::Real outlet_zone_bulk_displacement(const int initialize_wave_field)
    {
        populate_parameters();
        {
            amrex::ParmParse pp("OceanWaves");
            pp.add("label", (std::string) "lin_ow");
            amrex::ParmParse ppow("OceanWaves.lin_ow");
            ppow.add("type", (std::string) "LinearWaves");
            ppow.add("wave_height", 0.05_rt);
            ppow.add("wave_length", 1.0_rt);
            ppow.add("water_depth", 1.0_rt);
            ppow.add("relax_zone_gen_length", 2.0_rt);
            ppow.add("relax_zone_out_length", 2.0_rt);
            if (initialize_wave_field >= 0) {
                ppow.add("initialize_wave_field", initialize_wave_field != 0);
            }
        }
        {
            amrex::ParmParse pp("time");
            pp.add("fixed_dt", 0.1_rt);
        }
        initialize_mesh();
        auto& pde_mgr = sim().pde_manager();
        pde_mgr.register_icns();
        sim().init_physics();
        sim().init_field_boundaries();
        auto& oceanwaves =
            sim().physics_manager().get<kynema_sgf::ocean_waves::OceanWaves>();
        oceanwaves.pre_init_actions();
        auto& repo = sim().repo();
        for (int lev = 0; lev < repo.num_active_levels(); ++lev) {
            oceanwaves.initialize_fields(lev, mesh().Geom(lev));
        }
        return max_surface_displacement(
            repo.get_field("levelset"), 3.0_rt, 5.0_rt);
    }
};

namespace {

void initialize_relaxation_zone_field(
    const amrex::Box& bx,
    const amrex::Array4<amrex::Real>& theor_farr,
    amrex::Real dx,
    amrex::Real xlo,
    amrex::Real gen_length)
{
    amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
        const amrex::Real x = xlo + ((i + 0.5_rt) * dx);
        amrex::Real xtilde = amrex::max<amrex::Real>(
            amrex::min<amrex::Real>(1.0_rt - (x / gen_length), 1.0_rt), 0.0_rt);
        theor_farr(i, j, k) =
            std::expm1(std::pow(xtilde, 3.5_rt)) / std::expm1(1.0_rt);
    });
}

void init_relaxation_field(
    kynema_sgf::Field& theor_field, amrex::Real gen_length)
{
    const auto& geom = theor_field.repo().mesh().Geom();
    run_algorithm(theor_field, [&](const int lev, const amrex::MFIter& mfi) {
        auto theor_field_arr = theor_field(lev).array(mfi);
        const auto& bx = mfi.validbox();
        const auto& dx = geom[lev].CellSizeArray();
        const auto& problo = geom[lev].ProbLoArray();
        initialize_relaxation_zone_field(
            bx, theor_field_arr, dx[0], problo[0], gen_length);
    });
}

void apply_relaxation_zone_field(
    kynema_sgf::Field& comp, kynema_sgf::Field& targ, amrex::Real gen_length)
{

    const auto& geom = comp.repo().mesh().Geom();

    for (int lev = 0; lev < comp.repo().num_active_levels(); ++lev) {
        const auto& dx = geom[lev].CellSizeArray();
        const auto& problo = geom[lev].ProbLoArray();
        const auto& probhi = geom[lev].ProbHiArray();
        const auto& comp_arrs = comp(lev).arrays();
        const auto& targ_arrs = targ(lev).const_arrays();

        amrex::ParallelFor(
            comp(lev), amrex::IntVect(2),
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                const amrex::Real x = amrex::min<amrex::Real>(
                    amrex::max<amrex::Real>(
                        problo[0] + ((i + 0.5_rt) * dx[0]), problo[0]),
                    probhi[0]);
                if (x <= problo[0] + gen_length) {
                    const amrex::Real Gamma =
                        kynema_sgf::ocean_waves::utils::gamma_generate(
                            x - problo[0], gen_length);
                    comp_arrs[nbx](i, j, k) =
                        (targ_arrs[nbx](i, j, k) * (1.0_rt - Gamma)) +
                        (comp_arrs[nbx](i, j, k) * Gamma);
                }
            });
    }
    amrex::Gpu::streamSynchronize();
}

amrex::Real
field_error(kynema_sgf::Field& comp, kynema_sgf::Field& targ, int ncomp)
{
    amrex::Real error_total = 0.0_rt;
    int nc = ncomp;

    for (int lev = 0; lev < comp.repo().num_active_levels(); ++lev) {
        error_total += amrex::ReduceSum(
            comp(lev), targ(lev), 0,
            [=] AMREX_GPU_HOST_DEVICE(
                amrex::Box const& bx,
                amrex::Array4<amrex::Real const> const& comp_arr,
                amrex::Array4<amrex::Real const> const& targ_arr)
                -> amrex::Real {
                amrex::Real error = 0.0_rt;

                amrex::Loop(bx, nc, [=, &error](int i, int j, int k, int n) {
                    error +=
                        std::abs(comp_arr(i, j, k, n) - targ_arr(i, j, k, n));
                });

                return error;
            });
    }
    amrex::ParallelDescriptor::ReduceRealSum(error_total);
    return error_total;
}

amrex::Real field_error(kynema_sgf::Field& comp, kynema_sgf::Field& targ)
{
    return field_error(comp, targ, 1);
}

amrex::Real gas_velocity_error(
    kynema_sgf::Field& vel, kynema_sgf::Field& vof, amrex::Real gas_vel)
{
    amrex::Real error_total = 0.0_rt;
    const amrex::Real gvel = gas_vel;
    const int nc = 3;

    for (int lev = 0; lev < vel.repo().num_active_levels(); ++lev) {
        error_total += amrex::ReduceSum(
            vel(lev), vof(lev), 0,
            [=] AMREX_GPU_HOST_DEVICE(
                amrex::Box const& bx,
                amrex::Array4<amrex::Real const> const& vel_arr,
                amrex::Array4<amrex::Real const> const& vof_arr)
                -> amrex::Real {
                amrex::Real error = 0.0_rt;

                amrex::Loop(bx, nc, [=, &error](int i, int j, int k, int n) {
                    error +=
                        (vof_arr(i, j, k) <= kynema_sgf::constants::VOF_TOL
                             ? std::abs(vel_arr(i, j, k, n) - gvel)
                             : 0.0_rt);
                });

                return error;
            });
    }
    amrex::ParallelDescriptor::ReduceRealSum(error_total);
    return error_total;
}

// Expected inflow-boundary velocity: target in liquid cells; vof-weighted
// target and gas_vel in mixed cells; in gas cells, candidate (1st gas cell:
// boundary velocity of cell below; 2nd: half of that two cells below) where
// larger in magnitude than gas_vel (prescribed, so independent of filled
// field), else gas_vel
void make_target_velocity(
    kynema_sgf::Field& ow_velocity,
    kynema_sgf::Field& ow_vof,
    const amrex::Vector<amrex::Real>& gas_vel)
{
    constexpr amrex::Real tol = kynema_sgf::constants::VOF_TOL;
    const amrex::GpuArray<amrex::Real, 3> gvel{
        gas_vel[0], gas_vel[1], gas_vel[2]};
    for (int lev = 0; lev < ow_vof.repo().num_active_levels(); ++lev) {
        const auto& ow_vel_arrs = ow_velocity(lev).arrays();
        const auto& ow_vof_arrs = ow_vof(lev).const_arrays();
        // Gas cells first; they read only liquid-cell targets
        amrex::ParallelFor(
            ow_vof(lev), amrex::IntVect(2), ow_velocity.num_comp(),
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k, int n) {
                const auto f = ow_vof_arrs[nbx];
                if (f(i, j, k) > tol) {
                    return;
                }
                const auto v = ow_vel_arrs[nbx];
                bool has_cand = false;
                amrex::Real cand = 0.0_rt;
                // Boundary (vof-weighted if mixed) velocity of a liquid cell
                auto bdy_vel = [=](int kk) {
                    const amrex::Real fv = f(i, j, kk);
                    return (fv >= 1.0_rt - tol) ? v(i, j, kk, n)
                                                : (fv * v(i, j, kk, n)) +
                                                      ((1.0_rt - fv) * gvel[n]);
                };
                if (f.contains(i, j, k - 1) && f(i, j, k - 1) > tol) {
                    cand = bdy_vel(k - 1);
                    has_cand = true;
                } else if (f.contains(i, j, k - 2) && f(i, j, k - 2) > tol) {
                    cand = 0.5_rt * bdy_vel(k - 2);
                    has_cand = true;
                }
                v(i, j, k, n) = (has_cand && std::abs(cand) > std::abs(gvel[n]))
                                    ? cand
                                    : gvel[n];
            });
        amrex::Gpu::streamSynchronize();
        // Mixed cells, after gas cells (which read unmodified liquid targets)
        amrex::ParallelFor(
            ow_vof(lev), amrex::IntVect(2), ow_velocity.num_comp(),
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k, int n) {
                const amrex::Real fv = ow_vof_arrs[nbx](i, j, k);
                if (fv > tol && fv < 1.0_rt - tol) {
                    const auto v = ow_vel_arrs[nbx];
                    v(i, j, k, n) =
                        (fv * v(i, j, k, n)) + ((1.0_rt - fv) * gvel[n]);
                }
            });
    }
    amrex::Gpu::streamSynchronize();
}

void make_target_density(
    kynema_sgf::Field& ow_vof, const amrex::Real rho1, const amrex::Real rho2)
{
    for (int lev = 0; lev < ow_vof.repo().num_active_levels(); ++lev) {
        const auto& ow_vof_arrs = ow_vof(lev).arrays();
        amrex::ParallelFor(
            ow_vof(lev), amrex::IntVect(2),
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                ow_vof_arrs[nbx](i, j, k) =
                    (rho1 * ow_vof_arrs[nbx](i, j, k)) +
                    (rho2 * (1.0_rt - ow_vof_arrs[nbx](i, j, k)));
            });
    }
    amrex::Gpu::streamSynchronize();
}

amrex::Real
bdy_error(kynema_sgf::Field& comp, kynema_sgf::Field& targ, int ncomp)
{
    amrex::Real error_total = 0.0_rt;
    int nc = ncomp;

    for (int lev = 0; lev < comp.repo().num_active_levels(); ++lev) {
        error_total += amrex::ReduceSum(
            comp(lev), targ(lev), 0,
            [=] AMREX_GPU_HOST_DEVICE(
                amrex::Box const& bx,
                amrex::Array4<amrex::Real const> const& comp_arr,
                amrex::Array4<amrex::Real const> const& targ_arr)
                -> amrex::Real {
                amrex::Real error = 0.0_rt;

                amrex::Loop(bx, nc, [=, &error](int i, int j, int k, int n) {
                    if (i == 0) {
                        error += std::abs(
                            comp_arr(i - 1, j, k, n) -
                            targ_arr(i - 1, j, k, n));
                    }
                });

                return error;
            });
    }
    amrex::ParallelDescriptor::ReduceRealSum(error_total);
    return error_total;
}

amrex::Real bdy_error(kynema_sgf::Field& comp, kynema_sgf::Field& targ)
{
    return bdy_error(comp, targ, 1);
}

amrex::Real uface_bdy_error(kynema_sgf::Field& comp, kynema_sgf::Field& targ)
{
    amrex::Real error_total = 0.0_rt;

    for (int lev = 0; lev < comp.repo().num_active_levels(); ++lev) {
        error_total += amrex::ReduceSum(
            comp(lev), targ(lev), 0,
            [=] AMREX_GPU_HOST_DEVICE(
                amrex::Box const& bx,
                amrex::Array4<amrex::Real const> const& comp_arr,
                amrex::Array4<amrex::Real const> const& targ_arr)
                -> amrex::Real {
                amrex::Real error = 0.0_rt;

                amrex::Loop(bx, [=, &error](int i, int j, int k) {
                    if (i == 0) {
                        error += std::abs(
                            comp_arr(i, j, k, 0) - targ_arr(i - 1, j, k, 0));
                    }
                });

                return error;
            });
    }
    amrex::ParallelDescriptor::ReduceRealSum(error_total);
    return error_total;
}

void check_approx_liquid_centroid_z_velocity_in_place()
{
    constexpr amrex::Real tol =
        std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt;
    constexpr int ngrow = 2;
    // Several boxes in z to exercise box boundaries and ghost cells
    amrex::BoxArray ba(amrex::Box(amrex::IntVect(0), amrex::IntVect(7, 3, 15)));
    ba.maxSize(4);
    const amrex::DistributionMapping dm(ba);
    amrex::MultiFab vel(ba, dm, AMREX_SPACEDIM, ngrow + 1);
    amrex::MultiFab orig(ba, dm, AMREX_SPACEDIM, ngrow + 1);
    amrex::MultiFab gold(ba, dm, AMREX_SPACEDIM, ngrow + 1);
    amrex::MultiFab vof(ba, dm, 1, ngrow);

    const auto& vel_arrs = vel.arrays();
    const auto& vof_arrs = vof.arrays();
    amrex::ParallelFor(
        vel, amrex::IntVect(ngrow + 1),
        [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
            for (int n = 0; n < AMREX_SPACEDIM; ++n) {
                vel_arrs[nbx](i, j, k, n) =
                    (std::exp(0.2_rt * k) * (n + 1)) + (0.1_rt * i) - j;
            }
        });
    // Interface spanning several stacked partial cells, varying by column
    amrex::ParallelFor(
        vof, amrex::IntVect(ngrow),
        [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
            vof_arrs[nbx](i, j, k) = amrex::max<amrex::Real>(
                0.0_rt,
                amrex::min<amrex::Real>(
                    1.0_rt, (0.3_rt * (8 - k)) + (0.1_rt * (i + j) / 10.0_rt)));
        });
    amrex::Gpu::streamSynchronize();
    amrex::MultiFab::Copy(orig, vel, 0, 0, AMREX_SPACEDIM, ngrow + 1);

    // Reference from unmodified values
    const auto& orig_arrs = orig.const_arrays();
    const auto& gold_arrs = gold.arrays();
    amrex::ParallelFor(
        gold, amrex::IntVect(ngrow),
        [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
            const amrex::Real vf = vof_arrs[nbx](i, j, k);
            const bool partial = vf > kynema_sgf::constants::VOF_TOL &&
                                 vf <= 1.0_rt - kynema_sgf::constants::VOF_TOL;
            for (int n = 0; n < AMREX_SPACEDIM; ++n) {
                gold_arrs[nbx](i, j, k, n) =
                    partial ? kynema_sgf::ocean_waves::utils::
                                  approx_liquid_centroid_z_interp(
                                      vf, orig_arrs[nbx](i, j, k - 1, n),
                                      orig_arrs[nbx](i, j, k, n))
                            : orig_arrs[nbx](i, j, k, n);
            }
        });
    amrex::Gpu::streamSynchronize();

    kynema_sgf::ocean_waves::relaxation_zones::
        approx_liquid_centroid_z_velocity(vel, vof, ngrow);

    // Confirm the test exercises changes
    amrex::MultiFab diff(ba, dm, AMREX_SPACEDIM, ngrow + 1);
    amrex::MultiFab::Copy(diff, vel, 0, 0, AMREX_SPACEDIM, ngrow + 1);
    amrex::MultiFab::Subtract(diff, orig, 0, 0, AMREX_SPACEDIM, ngrow + 1);
    EXPECT_GT(diff.norm0(0, ngrow), 0.1_rt);
    // Matches reference everywhere it is applied, including ghosts
    amrex::MultiFab::Copy(diff, vel, 0, 0, AMREX_SPACEDIM, ngrow);
    amrex::MultiFab::Subtract(diff, gold, 0, 0, AMREX_SPACEDIM, ngrow);
    for (int n = 0; n < AMREX_SPACEDIM; ++n) {
        EXPECT_NEAR(diff.norm0(n, ngrow), 0.0_rt, tol);
    }
}

void check_w2a_secondary_velocity(kynema_sgf::CFDSim& sim, bool multiphase)
{
    auto& repo = sim.repo();
    auto& levelset = repo.declare_cc_field("ow_levelset", 1, 3);
    auto& vof = repo.declare_cc_field("ow_vof", 1, 2);
    auto& velocity = repo.declare_cc_field("ow_velocity", AMREX_SPACEDIM, 3);
    const auto plo = sim.mesh().Geom(0).ProbLoArray();
    const auto dx = sim.mesh().Geom(0).CellSizeArray();
    const auto& phi_arr = levelset(0).arrays();
    const auto& vel_arr = velocity(0).arrays();
    amrex::ParallelFor(
        velocity(0), amrex::IntVect(3),
        [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
            const amrex::Real z = plo[2] + ((k + 0.5_rt) * dx[2]);
            phi_arr[nbx](i, j, k) = 0.03125_rt - z;
            for (int n = 0; n < AMREX_SPACEDIM; ++n) {
                vel_arr[nbx](i, j, k, n) = (n + 1) * z;
            }
        });
    amrex::Gpu::streamSynchronize();
    amrex::MultiFab original(
        velocity(0).boxArray(), velocity(0).DistributionMap(), AMREX_SPACEDIM,
        3);
    amrex::MultiFab::Copy(original, velocity(0), 0, 0, AMREX_SPACEDIM, 3);
    vof.setVal(-1.0_rt);

    kynema_sgf::ocean_waves::W2AWaves::DataType data(sim, "test", 0);
    data.meta().has_beach = false;
    kynema_sgf::ocean_waves::ops::UpdateTargetFieldsSecondaryOp<
        kynema_sgf::ocean_waves::W2AWaves>()(data);

    const amrex::Real fraction = utils::field_probe(vof, 0, 0, 0, 8);
    ASSERT_GT(fraction, 0.0_rt);
    ASSERT_LT(fraction, 1.0_rt);
    EXPECT_NEAR(utils::field_probe(vof, 0, 0, 0, 7), 1.0_rt, 1.0e-12_rt);
    EXPECT_NEAR(utils::field_probe(vof, 0, 0, 0, 9), 0.0_rt, 1.0e-12_rt);
    const amrex::Real z_center = plo[2] + (8.5_rt * dx[2]);
    const amrex::Real z_expected =
        multiphase ? z_center - (0.5_rt * (1.0_rt - fraction) * dx[2])
                   : z_center;
    for (int n = 0; n < AMREX_SPACEDIM; ++n) {
        EXPECT_NEAR(
            utils::field_probe(velocity, 0, 0, 0, 8, n), (n + 1) * z_expected,
            1.0e-12_rt);
        EXPECT_NEAR(
            utils::field_probe(velocity, 0, 0, 0, 7, n),
            (n + 1) * (plo[2] + 7.5_rt * dx[2]), 1.0e-12_rt);
        EXPECT_NEAR(
            utils::field_probe(velocity, 0, 0, 0, 9, n),
            (n + 1) * (plo[2] + 9.5_rt * dx[2]), 1.0e-12_rt);
    }
    if (!multiphase) {
        amrex::MultiFab::Subtract(
            original, velocity(0), 0, 0, AMREX_SPACEDIM, 3);
        for (int n = 0; n < AMREX_SPACEDIM; ++n) {
            EXPECT_EQ(original.norm0(n, 3), 0.0_rt);
        }
    }
}

// Gas cell position in x-low ghost column (i = -1): 1 = first gas cell above
// target liquid, 2 = second, 3 = other gas, 0 = liquid or undetermined (column
// below not in box)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE int gas_cell_position(
    amrex::Array4<amrex::Real const> const& f, const int j, const int k)
{
    constexpr amrex::Real tol = kynema_sgf::constants::VOF_TOL;
    constexpr int i = -1;
    if (f(i, j, k) > tol || !f.contains(i, j, k - 1)) {
        return 0;
    }
    if (f(i, j, k - 1) > tol) {
        return 1;
    }
    if (!f.contains(i, j, k - 2)) {
        return 0;
    }
    return (f(i, j, k - 2) > tol) ? 2 : 3;
}

// Independent check of gas-cell velocity at x-low for zero gas velocity (wave
// velocity always wins): 1st gas cell = boundary velocity of cell below
// (target, times vof if mixed), 2nd = half of that two cells below, others = 0.
// comp: cell-centered velocity (ghosts at i = -1, ncomp components) or, with
// face = true, x-face velocity (faces at i = 0). Returns max error, counts of
// 1st/2nd/other gas cells, max candidate magnitude in 1st gas cells
std::array<amrex::Real, 5> gas_extension_check(
    kynema_sgf::Field& comp,
    kynema_sgf::Field& ow_vof,
    kynema_sgf::Field& ow_vel,
    const bool face,
    const int ncomp)
{
    std::array<amrex::Real, 5> result{0.0_rt, 0.0_rt, 0.0_rt, 0.0_rt, 0.0_rt};
    const int ic = face ? 0 : -1;
    for (int lev = 0; lev < comp.repo().num_active_levels(); ++lev) {
        amrex::ReduceOps<
            amrex::ReduceOpMax, amrex::ReduceOpSum, amrex::ReduceOpSum,
            amrex::ReduceOpSum, amrex::ReduceOpMax>
            reduce_op;
        amrex::ReduceData<
            amrex::Real, amrex::Real, amrex::Real, amrex::Real, amrex::Real>
            reduce_data(reduce_op);
        using ReduceTuple = typename decltype(reduce_data)::Type;
        for (amrex::MFIter mfi(comp(lev)); mfi.isValid(); ++mfi) {
            const auto& bx = mfi.validbox();
            const auto& c = comp(lev).const_array(mfi);
            const auto& f = ow_vof(lev).const_array(mfi);
            const auto& v = ow_vel(lev).const_array(mfi);
            reduce_op.eval(
                bx, reduce_data,
                [=] AMREX_GPU_DEVICE(int i, int j, int k) -> ReduceTuple {
                    if (i != 0) {
                        return {0.0_rt, 0.0_rt, 0.0_rt, 0.0_rt, 0.0_rt};
                    }
                    const int pos = gas_cell_position(f, j, k);
                    if (pos == 0) {
                        return {0.0_rt, 0.0_rt, 0.0_rt, 0.0_rt, 0.0_rt};
                    }
                    amrex::Real err = 0.0_rt;
                    amrex::Real cand_mag = 0.0_rt;
                    // Boundary velocity of a liquid cell, zero gas velocity
                    auto bdy_vel = [=](int kk, int n) {
                        const amrex::Real fv = f(-1, j, kk);
                        return (fv >= 1.0_rt - kynema_sgf::constants::VOF_TOL)
                                   ? v(-1, j, kk, n)
                                   : fv * v(-1, j, kk, n);
                    };
                    for (int n = 0; n < ncomp; ++n) {
                        const amrex::Real expected =
                            (pos == 1)
                                ? bdy_vel(k - 1, n)
                                : ((pos == 2) ? 0.5_rt * bdy_vel(k - 2, n)
                                              : 0.0_rt);
                        err = amrex::max(
                            err, std::abs(c(ic, j, k, n) - expected));
                        if (pos == 1) {
                            cand_mag = amrex::max(cand_mag, std::abs(expected));
                        }
                    }
                    return {
                        err, (pos == 1) ? 1.0_rt : 0.0_rt,
                        (pos == 2) ? 1.0_rt : 0.0_rt,
                        (pos == 3) ? 1.0_rt : 0.0_rt, cand_mag};
                });
        }
        const auto rv = reduce_data.value(reduce_op);
        result[0] = amrex::max(result[0], amrex::get<0>(rv));
        result[1] += amrex::get<1>(rv);
        result[2] += amrex::get<2>(rv);
        result[3] += amrex::get<3>(rv);
        result[4] = amrex::max(result[4], amrex::get<4>(rv));
    }
    amrex::ParallelDescriptor::ReduceRealMax(result[0]);
    amrex::ParallelDescriptor::ReduceRealSum(result[1]);
    amrex::ParallelDescriptor::ReduceRealSum(result[2]);
    amrex::ParallelDescriptor::ReduceRealSum(result[3]);
    amrex::ParallelDescriptor::ReduceRealMax(result[4]);
    return result;
}

// Max error of linear-wave target velocity vs. theory at liquid-centroid height
// (valid cells, x < x_max), and number of free-surface cells
std::pair<amrex::Real, amrex::Real> linear_target_velocity_check(
    kynema_sgf::Field& ow_vel,
    const amrex::Real wave_height,
    const amrex::Real wave_length,
    const amrex::Real water_depth,
    const amrex::Real g,
    const amrex::Real x_max)
{
    amrex::Real err_max = 0.0_rt;
    amrex::Real n_surface = 0.0_rt;
    const auto& geom = ow_vel.repo().mesh().Geom();
    for (int lev = 0; lev < ow_vel.repo().num_active_levels(); ++lev) {
        const auto problo = geom[lev].ProbLoArray();
        const auto dx = geom[lev].CellSizeArray();
        const amrex::Real k_w =
            2.0_rt * std::numbers::pi_v<amrex::Real> / wave_length;
        const amrex::Real omega =
            std::sqrt(k_w * g * std::tanh(k_w * water_depth));
        const amrex::Real amp = omega * wave_height / 2.0_rt;
        const amrex::Real sinh_kd = std::sinh(k_w * water_depth);
        const amrex::Real diag = std::sqrt((dx[0] * dx[0]) + (dx[2] * dx[2]));
        err_max = amrex::max(
            err_max,
            amrex::ReduceMax(
                ow_vel(lev), 0,
                [=] AMREX_GPU_HOST_DEVICE(
                    amrex::Box const& bx,
                    amrex::Array4<amrex::Real const> const& v) -> amrex::Real {
                    amrex::Real e = 0.0_rt;
                    amrex::Loop(bx, [=, &e](int i, int j, int k) {
                        const amrex::Real x =
                            problo[0] + ((i + 0.5_rt) * dx[0]);
                        const amrex::Real z =
                            problo[2] + ((k + 0.5_rt) * dx[2]);
                        const amrex::Real eta =
                            0.5_rt * wave_height * std::cos(k_w * x);
                        if (x >= x_max || eta - z + diag < 0.0_rt) {
                            return;
                        }
                        const amrex::Real zl =
                            kynema_sgf::ocean_waves::utils::liquid_centroid_z(
                                eta, z, dx[2]);
                        const amrex::Real u =
                            amp * std::cosh(k_w * (zl + water_depth)) /
                            sinh_kd * std::cos(k_w * x);
                        const amrex::Real w =
                            amp * std::sinh(k_w * (zl + water_depth)) /
                            sinh_kd * std::sin(k_w * x);
                        e = amrex::max(e, std::abs(v(i, j, k, 0) - u));
                        e = amrex::max(e, std::abs(v(i, j, k, 1)));
                        e = amrex::max(e, std::abs(v(i, j, k, 2) - w));
                    });
                    return e;
                }));
        n_surface += amrex::ReduceSum(
            ow_vel(lev), 0,
            [=] AMREX_GPU_HOST_DEVICE(
                amrex::Box const& bx,
                amrex::Array4<amrex::Real const> const& /*v*/) -> amrex::Real {
                amrex::Real n = 0.0_rt;
                amrex::Loop(bx, [=, &n](int i, int /*j*/, int k) {
                    const amrex::Real x = problo[0] + ((i + 0.5_rt) * dx[0]);
                    const amrex::Real z = problo[2] + ((k + 0.5_rt) * dx[2]);
                    const amrex::Real eta =
                        0.5_rt * wave_height * std::cos(k_w * x);
                    if (x < x_max && std::abs(eta - z) < 0.5_rt * dx[2]) {
                        n += 1.0_rt;
                    }
                });
                return n;
            });
    }
    amrex::ParallelDescriptor::ReduceRealMax(err_max);
    amrex::ParallelDescriptor::ReduceRealSum(n_surface);
    return {err_max, n_surface};
}

// Bottom-row mean of x target velocity (valid cells, x < x_max)
amrex::Real
bottom_row_mean_u(kynema_sgf::Field& ow_vel, const amrex::Real x_max)
{
    amrex::Real sum = 0.0_rt;
    amrex::Real count = 0.0_rt;
    const auto& geom = ow_vel.repo().mesh().Geom();
    for (int lev = 0; lev < ow_vel.repo().num_active_levels(); ++lev) {
        const auto problo = geom[lev].ProbLoArray();
        const auto dx = geom[lev].CellSizeArray();
        const int klo = geom[lev].Domain().smallEnd(2);
        sum += amrex::ReduceSum(
            ow_vel(lev), 0,
            [=] AMREX_GPU_HOST_DEVICE(
                amrex::Box const& bx,
                amrex::Array4<amrex::Real const> const& v) -> amrex::Real {
                amrex::Real s0 = 0.0_rt;
                amrex::Loop(bx, [=, &s0](int i, int j, int k) {
                    const amrex::Real x = problo[0] + ((i + 0.5_rt) * dx[0]);
                    if (k == klo && x < x_max) {
                        s0 += v(i, j, k, 0);
                    }
                });
                return s0;
            });
        count += amrex::ReduceSum(
            ow_vel(lev), 0,
            [=] AMREX_GPU_HOST_DEVICE(
                amrex::Box const& bx,
                amrex::Array4<amrex::Real const> const& /*v*/) -> amrex::Real {
                amrex::Real n = 0.0_rt;
                amrex::Loop(bx, [=, &n](int i, int /*j*/, int k) {
                    const amrex::Real x = problo[0] + ((i + 0.5_rt) * dx[0]);
                    if (k == klo && x < x_max) {
                        n += 1.0_rt;
                    }
                });
                return n;
            });
    }
    amrex::ParallelDescriptor::ReduceRealSum(sum);
    amrex::ParallelDescriptor::ReduceRealSum(count);
    return sum / count;
}

// Largest |levelset + z| over valid cells with x_lo < x < x_hi: the distance
// of the initial interface from z = 0
amrex::Real max_surface_displacement(
    kynema_sgf::Field& levelset, const amrex::Real x_lo, const amrex::Real x_hi)
{
    amrex::Real disp = 0.0_rt;
    const auto& geom = levelset.repo().mesh().Geom();
    for (int lev = 0; lev < levelset.repo().num_active_levels(); ++lev) {
        const auto problo = geom[lev].ProbLoArray();
        const auto dx = geom[lev].CellSizeArray();
        disp = std::max(
            disp, amrex::ReduceMax(
                      levelset(lev), 0,
                      [=] AMREX_GPU_HOST_DEVICE(
                          amrex::Box const& bx,
                          amrex::Array4<amrex::Real const> const& phi)
                          -> amrex::Real {
                          amrex::Real d0 = 0.0_rt;
                          amrex::Loop(bx, [=, &d0](int i, int j, int k) {
                              const amrex::Real x =
                                  problo[0] + ((i + 0.5_rt) * dx[0]);
                              const amrex::Real z =
                                  problo[2] + ((k + 0.5_rt) * dx[2]);
                              if (x > x_lo && x < x_hi) {
                                  d0 = std::max(d0, std::abs(phi(i, j, k) + z));
                              }
                          });
                          return d0;
                      }));
    }
    amrex::ParallelDescriptor::ReduceRealMax(disp);
    return disp;
}

} // namespace

TEST_F(OceanWavesOpTest, relaxation_zone)
{
    constexpr amrex::Real tol =
        std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt;

    populate_parameters();
    {
        amrex::ParmParse pp("geometry");
        amrex::Vector<int> periodic{{0, 0, 0}};
        pp.addarr("is_periodic", periodic);
    }

    initialize_mesh();

    auto& repo = sim().repo();
    const int ncomp = 1;
    const int nghost = 3;
    amrex::Real gen_length = 4.0_rt;
    auto& comp_field = repo.declare_field("comp_field", ncomp, nghost);
    auto& target_field = repo.declare_field("target_field", ncomp, nghost);
    auto& theoretical_field =
        repo.declare_field("theoretical_field", ncomp, nghost);
    comp_field.setVal(0.0_rt);
    target_field.setVal(1.0_rt);
    init_relaxation_field(theoretical_field, gen_length);
    apply_relaxation_zone_field(comp_field, target_field, gen_length);
    amrex::Real error_total = field_error(comp_field, theoretical_field);
    EXPECT_NEAR(error_total, 0.0_rt, tol);
}

TEST_F(OceanWavesOpTest, gas_phase)
{
    constexpr amrex::Real tol =
        std::numeric_limits<amrex::Real>::epsilon() * 1.0e8_rt;

    populate_parameters();
    {
        // Ocean Waves details
        amrex::ParmParse pp("OceanWaves");
        pp.add("label", (std::string) "lin_ow");
        amrex::ParmParse ppow("OceanWaves.lin_ow");
        ppow.add("type", (std::string) "LinearWaves");
        ppow.add("wave_height", 0.05_rt);
        ppow.add("wave_length", 1.0_rt);
        ppow.add("water_depth", 1.0_rt);
        // Wave generation and numerical beach
        ppow.add("relax_zone_gen_length", 2.0_rt);
        ppow.add("numerical_beach_length", 4.0_rt);
    }
    {
        amrex::ParmParse pp("time");
        pp.add("fixed_dt", 0.1_rt);
    }

    initialize_mesh();

    // ICNS must be initialized for MultiPhase physics, which is needed for
    // OceanWaves
    auto& pde_mgr = sim().pde_manager();
    pde_mgr.register_icns();
    // Initialize physics and boundary fill
    sim().init_physics();
    sim().init_field_boundaries();
    auto& oceanwaves =
        sim().physics_manager().get<kynema_sgf::ocean_waves::OceanWaves>();
    auto& oceanwaves_bndry =
        sim().field_boundary_manager().get<kynema_sgf::OceanWavesBoundary>();
    // Initialize fields
    oceanwaves.pre_init_actions();
    auto& repo = sim().repo();
    for (int lev = 0; lev < repo.num_active_levels(); ++lev) {
        oceanwaves.initialize_fields(lev, mesh().Geom(lev));
    }

    // Modify velocity field
    auto& velocity = repo.get_field("velocity");
    const amrex::Real gas_vel = 1.0_rt;
    velocity.setVal(gas_vel);

    // Do post-init step, which modifies velocity and vof fields
    oceanwaves.post_init_actions();
    oceanwaves_bndry.post_init_actions();

    // Get vof field
    auto& vof = repo.get_field("vof");

    // Check velocity field to confirm not modified
    amrex::Real error_total = gas_velocity_error(velocity, vof, gas_vel);
    EXPECT_NEAR(error_total, 0.0_rt, tol);
}

TEST_F(OceanWavesOpTest, boundary_fill)
{
    constexpr amrex::Real tol = 1.0e-3_rt;
    const amrex::Vector<amrex::Real> gas_vel{{1.0_rt, 0.0_rt, 0.0_rt}};

    populate_parameters();
    {
        // Ocean Waves details
        amrex::ParmParse pp("OceanWaves");
        pp.add("label", (std::string) "lin_ow");
        amrex::ParmParse ppow("OceanWaves.lin_ow");
        ppow.add("type", (std::string) "LinearWaves");
        ppow.add("wave_height", 0.05_rt);
        ppow.add("wave_length", 1.0_rt);
        ppow.add("water_depth", 1.0_rt);
        // Wave generation and numerical beach
        ppow.add("relax_zone_gen_length", 2.0_rt);
        ppow.add("numerical_beach_length", 4.0_rt);
    }
    {
        amrex::ParmParse pp("time");
        pp.add("fixed_dt", 0.1_rt);
    }
    {
        // Boundary conditions
        amrex::ParmParse ppxlo("xlo");
        ppxlo.add("type", (std::string) "wave_generation");
        ppxlo.addarr("velocity", gas_vel);
        ppxlo.add("vof", 0.0_rt);
        ppxlo.add("density", 1.0_rt);
    }

    initialize_mesh();

    // ICNS must be initialized for MultiPhase physics, which is needed for
    // OceanWaves
    auto& pde_mgr = sim().pde_manager();
    pde_mgr.register_icns();
    // Initialize physics and boundary fill
    sim().init_physics();
    sim().init_field_boundaries();
    auto& oceanwaves =
        sim().physics_manager().get<kynema_sgf::ocean_waves::OceanWaves>();
    auto& oceanwaves_bndry =
        sim().field_boundary_manager().get<kynema_sgf::OceanWavesBoundary>();
    // Initialize fields
    auto& repo = sim().repo();
    auto& velocity = repo.get_field("velocity");
    velocity.setVal(gas_vel, 3);
    oceanwaves.pre_init_actions();
    for (int lev = 0; lev < repo.num_active_levels(); ++lev) {
        oceanwaves.initialize_fields(lev, mesh().Geom(lev));
    }
    // Do post-init step, which includes fillpatch calls
    oceanwaves.post_init_actions();
    oceanwaves_bndry.post_init_actions();

    auto& multiphase = sim().physics_manager().get<kynema_sgf::MultiPhase>();
    const amrex::Real rho1 = multiphase.rho1();
    const amrex::Real rho2 = multiphase.rho2();

    // Get fields for comparison
    auto& ow_vof = repo.get_field("ow_vof");
    auto& vof = repo.get_field("vof");
    auto& ow_velocity = repo.get_field("ow_velocity");
    auto& density = repo.get_field("density");

    // Check velocity field to confirm not modified
    amrex::Real error_total = bdy_error(vof, ow_vof);
    EXPECT_NEAR(error_total, 0.0_rt, tol);
    make_target_velocity(ow_velocity, ow_vof, gas_vel);
    error_total = bdy_error(velocity, ow_velocity, AMREX_SPACEDIM);
    EXPECT_NEAR(error_total, 0.0_rt, tol);
    make_target_density(ow_vof, rho1, rho2);
    error_total = bdy_error(density, ow_vof);
    EXPECT_NEAR(error_total, 0.0_rt, tol);
}

TEST_F(OceanWavesOpTest, set_inflow_sibling)
{

    constexpr amrex::Real tol = 1.0e-3_rt;
    const amrex::Vector<amrex::Real> gas_vel{{1.0_rt, 0.0_rt, 0.0_rt}};

    populate_parameters();
    {
        // Ocean Waves details
        amrex::ParmParse pp("OceanWaves");
        pp.add("label", (std::string) "lin_ow");
        amrex::ParmParse ppow("OceanWaves.lin_ow");
        ppow.add("type", (std::string) "LinearWaves");
        ppow.add("wave_height", 0.05_rt);
        ppow.add("wave_length", 1.0_rt);
        ppow.add("water_depth", 1.0_rt);
        // Wave generation and numerical beach
        ppow.add("relax_zone_gen_length", 2.0_rt);
        ppow.add("numerical_beach_length", 4.0_rt);
    }
    {
        amrex::ParmParse pp("time");
        pp.add("fixed_dt", 0.1_rt);
    }
    {
        // Boundary conditions
        amrex::ParmParse ppxlo("xlo");
        ppxlo.add("type", (std::string) "wave_generation");
        ppxlo.addarr("velocity", gas_vel);
        ppxlo.add("vof", 0.0_rt);
        ppxlo.add("density", 1.0_rt);
    }

    initialize_mesh();

    // ICNS must be initialized for MultiPhase physics, which is needed for
    // OceanWaves
    auto& pde_mgr = sim().pde_manager();
    pde_mgr.register_icns();
    // Initialize physics and boundary fill
    sim().init_physics();
    sim().init_field_boundaries();
    auto& oceanwaves =
        sim().physics_manager().get<kynema_sgf::ocean_waves::OceanWaves>();
    auto& oceanwaves_bndry =
        sim().field_boundary_manager().get<kynema_sgf::OceanWavesBoundary>();
    // Initialize fields
    auto& repo = sim().repo();
    auto& velocity = repo.get_field("velocity");
    velocity.setVal(gas_vel, 3);
    oceanwaves.pre_init_actions();
    for (int lev = 0; lev < repo.num_active_levels(); ++lev) {
        oceanwaves.initialize_fields(lev, mesh().Geom(lev));
    }
    // Do post-init step, which includes fillpatch calls
    oceanwaves.post_init_actions();
    oceanwaves_bndry.post_init_actions();

    // Get MAC velocity in x
    auto& u_mac = repo.get_field("u_mac");
    // Set to 0 as a starting point
    u_mac.setVal(0.0_rt);
    // Initialize MAC projection operator
    auto mco = kynema_sgf::pde::MacProjOp(
        sim().repo(), sim().field_boundary_manager(), false, false, false,
        false);
    // Populate boundary using set inflow
    mco.set_inflow_velocity(0.0_rt);

    // Get fields for comparison
    auto& ow_vof = repo.get_field("ow_vof");
    auto& ow_velocity = repo.get_field("ow_velocity");

    // Check velocity field to confirm not modified
    make_target_velocity(ow_velocity, ow_vof, gas_vel);
    const amrex::Real error_total = uface_bdy_error(u_mac, ow_velocity);
    EXPECT_NEAR(error_total, 0.0_rt, tol);
}

TEST_F(OceanWavesOpTest, approx_liquid_centroid_z_velocity_in_place)
{
    check_approx_liquid_centroid_z_velocity_in_place();
}

TEST_F(OceanWavesOpTest, w2a_secondary_preserves_single_phase_velocity)
{
    populate_parameters();
    initialize_mesh();
    ASSERT_FALSE(sim().physics_manager().contains("MultiPhase"));
    ASSERT_FALSE(sim().repo().field_exists("vof"));
    check_w2a_secondary_velocity(sim(), false);
}

TEST_F(OceanWavesOpTest, w2a_secondary_adjusts_multiphase_velocity)
{
    populate_parameters();
    initialize_mesh();
    sim().pde_manager().register_icns();
    sim().physics_manager().create("MultiPhase", sim());
    ASSERT_TRUE(sim().repo().field_exists("vof"));
    check_w2a_secondary_velocity(sim(), true);
}

TEST_F(OceanWavesOpTest, boundary_fill_gas_extension)
{
    // Zero gas velocity, wave phase with nonzero u and w at boundary: wave
    // velocity used in first two gas cells
    constexpr amrex::Real tol =
        std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt;
    init_wave_generation_case(
        {0.0_rt, 0.0_rt, 0.0_rt}, 0.25_rt * std::numbers::pi_v<amrex::Real>);
    auto& repo = sim().repo();
    const auto res = gas_extension_check(
        repo.get_field("velocity"), repo.get_field("ow_vof"),
        repo.get_field("ow_velocity"), false, AMREX_SPACEDIM);
    EXPECT_GT(res[1], 0.0_rt);
    EXPECT_GT(res[2], 0.0_rt);
    EXPECT_GT(res[3], 0.0_rt);
    EXPECT_GT(res[4], 0.01_rt);
    EXPECT_NEAR(res[0], 0.0_rt, tol);
}

TEST_F(OceanWavesOpTest, set_inflow_sibling_gas_extension)
{
    constexpr amrex::Real tol =
        std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt;
    init_wave_generation_case(
        {0.0_rt, 0.0_rt, 0.0_rt}, 0.25_rt * std::numbers::pi_v<amrex::Real>);
    auto& repo = sim().repo();
    auto& u_mac = repo.get_field("u_mac");
    u_mac.setVal(0.0_rt);
    auto mco = kynema_sgf::pde::MacProjOp(
        sim().repo(), sim().field_boundary_manager(), false, false, false,
        false);
    mco.set_inflow_velocity(0.0_rt);
    const auto res = gas_extension_check(
        u_mac, repo.get_field("ow_vof"), repo.get_field("ow_velocity"), true,
        1);
    EXPECT_GT(res[1], 0.0_rt);
    EXPECT_GT(res[2], 0.0_rt);
    EXPECT_GT(res[3], 0.0_rt);
    EXPECT_GT(res[4], 0.01_rt);
    EXPECT_NEAR(res[0], 0.0_rt, tol);
}

TEST_F(OceanWavesOpTest, linear_target_velocity_at_liquid_centroid)
{
    // Target velocity = theory at liquid-centroid height from known surface
    // elevation (not interpolated afterward)
    constexpr amrex::Real tol =
        std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt;
    constexpr amrex::Real wave_height = 0.05_rt;
    constexpr amrex::Real wave_length = 1.0_rt;
    constexpr amrex::Real water_depth = 1.0_rt;
    constexpr amrex::Real gen_length = 2.0_rt;
    constexpr amrex::Real beach_length = 4.0_rt;

    populate_parameters();
    {
        amrex::ParmParse pp("OceanWaves");
        pp.add("label", (std::string) "lin_ow");
        amrex::ParmParse ppow("OceanWaves.lin_ow");
        ppow.add("type", (std::string) "LinearWaves");
        ppow.add("wave_height", wave_height);
        ppow.add("wave_length", wave_length);
        ppow.add("water_depth", water_depth);
        ppow.add("relax_zone_gen_length", gen_length);
        ppow.add("numerical_beach_length", beach_length);
        // Compare with linear theory alone (no return current)
        ppow.add("zero_mass_transport", false);
    }
    {
        amrex::ParmParse pp("time");
        pp.add("fixed_dt", 0.1_rt);
    }

    initialize_mesh();
    auto& pde_mgr = sim().pde_manager();
    pde_mgr.register_icns();
    sim().init_physics();
    sim().init_field_boundaries();
    auto& oceanwaves =
        sim().physics_manager().get<kynema_sgf::ocean_waves::OceanWaves>();
    oceanwaves.pre_init_actions();
    auto& repo = sim().repo();
    for (int lev = 0; lev < repo.num_active_levels(); ++lev) {
        oceanwaves.initialize_fields(lev, mesh().Geom(lev));
    }
    // Target fields at t = 0
    oceanwaves.post_init_actions();

    // Generation zone only: downstream, targets blend toward quiescent outlet
    // profile from 1.5 beach lengths before outlet
    const auto& prob_lo = mesh().Geom(0).ProbLoArray();
    const auto [err, n_surface] = linear_target_velocity_check(
        repo.get_field("ow_velocity"), wave_height, wave_length, water_depth,
        9.81_rt, prob_lo[0] + gen_length);
    EXPECT_GT(n_surface, 0.0_rt);
    EXPECT_NEAR(err, 0.0_rt, tol);
}

TEST_F(OceanWavesOpTest, linear_zero_mass_transport_default)
{
    // Default: targets include return current; over whole wavelengths of bottom
    // row the wave part averages out, leaving the current
    constexpr amrex::Real g = 9.81_rt;
    const amrex::Real k = 2.0_rt * std::numbers::pi_v<amrex::Real>;
    const amrex::Real eps = k * 0.05_rt / 2.0_rt;
    const amrex::Real expected = -0.5_rt * eps * eps *
                                 std::sqrt(1.0_rt / std::tanh(k * 1.0_rt)) *
                                 std::sqrt(g / (k * k * k)) / 1.0_rt;
    const amrex::Real mean_u = linear_target_bottom_mean_u(-1);
    EXPECT_LT(expected, -1.0e-3_rt);
    EXPECT_NEAR(mean_u, expected, 1.0e-10_rt);
}

TEST_F(OceanWavesOpTest, linear_zero_mass_transport_off)
{
    // zero_mass_transport = false: no mean current
    const amrex::Real mean_u = linear_target_bottom_mean_u(0);
    EXPECT_NEAR(mean_u, 0.0_rt, 1.0e-10_rt);
}

TEST_F(OceanWavesOpTest, outlet_zone_initializes_waves_by_default)
{
    // An outlet zone turns on the initial wave field unless told otherwise
    EXPECT_GT(outlet_zone_bulk_displacement(-1), 1.0e-2_rt);
}

TEST_F(OceanWavesOpTest, outlet_zone_initialize_wave_field_on)
{
    EXPECT_GT(outlet_zone_bulk_displacement(1), 1.0e-2_rt);
}

TEST_F(OceanWavesOpTest, outlet_zone_from_rest)
{
    // initialize_wave_field = false is honored with an outlet zone: flat
    // interface between the generation and outlet zones
    EXPECT_NEAR(outlet_zone_bulk_displacement(0), 0.0_rt, 1.0e-6_rt);
}

} // namespace kynema_sgf_tests
