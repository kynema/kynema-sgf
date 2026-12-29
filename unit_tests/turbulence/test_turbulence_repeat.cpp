#include <cmath>
#include <numbers>
#include <string>

#include "ks_test_utils/MeshTest.H"
#include "src/incflo.H"
#include "src/core/field_ops.H"
#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace kynema_sgf_tests {

namespace {

constexpr int ncell = 8;

// Smooth periodic fields, with a divergence-free velocity and with
// stratification of both signs
void set_fields(kynema_sgf::FieldRepo& repo)
{
    const amrex::Real wavenumber = 2.0_rt * std::numbers::pi_v<amrex::Real> /
                                   static_cast<amrex::Real>(ncell);
    auto& velocity = repo.get_field("velocity");
    auto& temperature = repo.get_field("temperature");
    const bool has_tke = repo.field_exists("tke");
    for (int lev = 0; lev < repo.num_active_levels(); ++lev) {
        const auto& vel = velocity(lev).arrays();
        const auto& temp = temperature(lev).arrays();
        const auto& tke = has_tke ? repo.get_field("tke")(lev).arrays()
                                  : amrex::MultiArray4<amrex::Real>();
        amrex::ParallelFor(
            velocity(lev), amrex::IntVect(0),
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                const amrex::Real x =
                    wavenumber * (static_cast<amrex::Real>(i) + 0.5_rt);
                const amrex::Real y =
                    wavenumber * (static_cast<amrex::Real>(j) + 0.5_rt);
                const amrex::Real z =
                    wavenumber * (static_cast<amrex::Real>(k) + 0.5_rt);
                // The last terms of u and w give a vertical gradient of w,
                // balanced by the horizontal divergence
                vel[nbx](i, j, k, 0) = 1.0_rt +
                                       (0.3_rt * std::sin(y) * std::cos(z)) +
                                       (0.2_rt * std::cos(x) * std::sin(z));
                vel[nbx](i, j, k, 1) = 0.2_rt * std::sin(z);
                vel[nbx](i, j, k, 2) = (0.1_rt * std::sin(x)) -
                                       (0.2_rt * std::sin(x) * std::cos(z));
                temp[nbx](i, j, k) =
                    300.0_rt + std::sin(z) + (0.5_rt * std::cos(x));
                if (has_tke) {
                    tke[nbx](i, j, k) =
                        0.1_rt * (1.5_rt + (std::sin(x) * std::cos(y)));
                }
            });
    }
    amrex::Gpu::streamSynchronize();
    velocity.fillpatch(0.0_rt);
    temperature.fillpatch(0.0_rt);
    if (has_tke) {
        repo.get_field("tke").fillpatch(0.0_rt);
    }
}

amrex::Real
max_difference(const amrex::MultiFab& first, const amrex::MultiFab& second)
{
    amrex::MultiFab difference(
        first.boxArray(), first.DistributionMap(), first.nComp(), 0);
    amrex::MultiFab::Copy(difference, first, 0, 0, first.nComp(), 0);
    amrex::MultiFab::Subtract(difference, second, 0, 0, first.nComp(), 0);
    amrex::Real result = 0.0_rt;
    for (int n = 0; n < first.nComp(); ++n) {
        result = amrex::max(result, difference.norm0(n));
    }
    return result;
}

} // namespace

class TurbulenceRepeatTest : public MeshTest
{
protected:
    void populate_parameters() override
    {
        MeshTest::populate_parameters();
        {
            amrex::ParmParse pp("amr");
            pp.addarr("n_cell", amrex::Vector<int>{ncell, ncell, ncell});
            pp.add("max_grid_size", ncell / 2);
        }
        amrex::ParmParse("geometry")
            .addarr("is_periodic", amrex::Vector<int>{1, 1, 1});
        {
            amrex::ParmParse pp("incflo");
            // The one-equation model needs the ABL physics, which also adds the
            // temperature equation
            pp.addarr("physics", amrex::Vector<std::string>{"ABL"});
            pp.addarr(
                "velocity", amrex::Vector<amrex::Real>{1.0_rt, 0.0_rt, 0.0_rt});
            pp.addarr(
                "gravity",
                amrex::Vector<amrex::Real>{0.0_rt, 0.0_rt, -9.81_rt});
            pp.add("density", 1.0_rt);
            pp.add("temperature", 300.0_rt);
            pp.add("use_godunov", 1);
            pp.add("do_initial_proj", false);
            pp.add("initial_iterations", 0);
        }
        {
            amrex::ParmParse pp("transport");
            pp.add("viscosity", 1.0e-5_rt);
            pp.add("laminar_prandtl", 0.7_rt);
            pp.add("turbulent_prandtl", 0.3333_rt);
            pp.add("reference_temperature", 300.0_rt);
        }
        {
            amrex::ParmParse pp("ABL");
            pp.addarr(
                "temperature_heights",
                amrex::Vector<amrex::Real>{0.0_rt, 1000.0_rt});
            pp.addarr(
                "temperature_values",
                amrex::Vector<amrex::Real>{300.0_rt, 300.0_rt});
            pp.add("kappa", 0.41_rt);
            pp.add("surface_roughness_z0", 0.1_rt);
            pp.add("perturb_velocity", false);
            pp.add("perturb_temperature", false);
        }
        amrex::ParmParse("TKE").addarr(
            "source_terms", amrex::Vector<std::string>{"KsgsM84Src"});
        {
            amrex::ParmParse pp("time");
            pp.add("fixed_dt", 0.05_rt);
            pp.add("plot_interval", -1);
            pp.add("checkpoint_interval", -1);
        }
        reset_prob_domain();
    }

    // Takes a step and repeats it once. With reset_new_scalars, the new state
    // of every scalar is first put back to the old state: the repeat rebuilds
    // those new states, so this must not matter
    static amrex::Vector<amrex::MultiFab>
    repeated_step(const bool reset_new_scalars)
    {
        incflo solver;
        solver.init_mesh();
        solver.init_kynema_sgf_modules();
        solver.prepare_for_time_integration();
        auto& repo = solver.repo();
        set_fields(repo);

        solver.sim().time().new_timestep();
        solver.compute_dt();
        solver.pre_advance_stage1();
        solver.pre_advance_stage2();
        solver.do_advance(0);

        if (reset_new_scalars) {
            for (auto& eqn : solver.sim().pde_manager().scalar_eqns()) {
                auto& field = eqn->fields().field;
                kynema_sgf::field_ops::copy(
                    field, field.state(kynema_sgf::FieldState::Old), 0, 0,
                    field.num_comp(), field.num_grow());
            }
        }
        solver.do_advance(1);

        amrex::Vector<std::string> names{"velocity", "temperature"};
        if (repo.field_exists("tke")) {
            names.emplace_back("tke");
        }
        amrex::Vector<amrex::MultiFab> result;
        for (const auto& name : names) {
            const auto& field = repo.get_field(name)(0);
            result.emplace_back(
                field.boxArray(), field.DistributionMap(), field.nComp(), 0);
            amrex::MultiFab::Copy(result.back(), field, 0, 0, field.nComp(), 0);
        }
        return result;
    }

    void repeat_ignores_new_scalars(
        const std::string& model, const int diffusion_type)
    {
        populate_parameters();
        amrex::ParmParse("turbulence").add("model", model);
        amrex::ParmParse("incflo").add("diffusion_type", diffusion_type);

        const auto reference = repeated_step(false);
        const auto with_reset = repeated_step(true);

        const amrex::Real tol = 1.0e-12_rt;
        ASSERT_EQ(reference.size(), with_reset.size());
        for (int n = 0; n < reference.size(); ++n) {
            EXPECT_LT(max_difference(reference[n], with_reset[n]), tol);
        }
    }
};

TEST_F(TurbulenceRepeatTest, one_eq_ksgs_crank_nicolson)
{
    repeat_ignores_new_scalars("OneEqKsgsM84", 1);
}

TEST_F(TurbulenceRepeatTest, one_eq_ksgs_implicit)
{
    repeat_ignores_new_scalars("OneEqKsgsM84", 2);
}

TEST_F(TurbulenceRepeatTest, amd_crank_nicolson)
{
    repeat_ignores_new_scalars("AMD", 1);
}

TEST_F(TurbulenceRepeatTest, smagorinsky_crank_nicolson)
{
    repeat_ignores_new_scalars("Smagorinsky", 1);
}

} // namespace kynema_sgf_tests
