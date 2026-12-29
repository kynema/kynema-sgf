#include <string>

#include "ks_test_utils/MeshTest.H"
#include "src/incflo.H"
#include "src/core/Physics.H"
#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace kynema_sgf_tests {

namespace {

// Adds a scalar equation, which the projection does not touch
class UniformTemperature
    : public kynema_sgf::Physics::Register<UniformTemperature>
{
public:
    static std::string identifier() { return "OversetRepeatTemperature"; }

    explicit UniformTemperature(kynema_sgf::CFDSim& sim)
        : m_temperature(sim.pde_manager()
                            .register_transport_pde("Temperature")
                            .fields()
                            .field)
    {}

    void initialize_fields(int level, const amrex::Geometry& /*geom*/) override
    {
        m_temperature(level).setVal(300.0_rt);
    }
    void post_init_actions() override {}
    void post_regrid_actions() override {}
    void pre_advance_work() override {}
    void post_advance_work() override {}

private:
    kynema_sgf::Field& m_temperature;
};

// Masked cells form a slab in x; the checked cells are inside it, where the
// pressure gradient comes from masked nodes only and so stays as it is
constexpr int slab_lo = 4;
constexpr int slab_hi = 11;
constexpr int check_lo = 6;
constexpr int check_hi = 9;

void mask_slab(kynema_sgf::FieldRepo& repo)
{
    auto& iblank_cell = repo.get_int_field("iblank_cell");
    auto& mask_cell = repo.get_int_field("mask_cell");
    auto& mask_node = repo.get_int_field("mask_node");
    for (int lev = 0; lev < repo.num_active_levels(); ++lev) {
        const auto& iblank = iblank_cell(lev).arrays();
        const auto& mcell = mask_cell(lev).arrays();
        const auto& mnode = mask_node(lev).arrays();
        amrex::ParallelFor(
            mask_cell(lev), mask_cell(lev).n_grow,
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                if ((i >= slab_lo) && (i <= slab_hi)) {
                    iblank[nbx](i, j, k) = -1;
                    mcell[nbx](i, j, k) = 0;
                }
            });
        amrex::ParallelFor(
            mask_node(lev), mask_node(lev).n_grow,
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                if ((i >= slab_lo) && (i <= slab_hi + 1)) {
                    mnode[nbx](i, j, k) = 0;
                }
            });
    }
    amrex::Gpu::streamSynchronize();
}

void set_in_slab(
    kynema_sgf::Field& field, const amrex::Vector<amrex::Real>& values)
{
    amrex::Gpu::DeviceVector<amrex::Real> dvalues(values.size());
    amrex::Gpu::copy(
        amrex::Gpu::hostToDevice, values.begin(), values.end(),
        dvalues.begin());
    const auto* vals = dvalues.data();
    for (int lev = 0; lev < field.repo().num_active_levels(); ++lev) {
        const auto& fld = field(lev).arrays();
        amrex::ParallelFor(
            field(lev), amrex::IntVect(0), field.num_comp(),
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k, int n) {
                if ((i >= slab_lo) && (i <= slab_hi)) {
                    fld[nbx](i, j, k, n) = vals[n];
                }
            });
    }
    amrex::Gpu::streamSynchronize();
}

// Largest difference from the values within the checked cells
amrex::Real difference_in_slab(
    const kynema_sgf::Field& field, const amrex::Vector<amrex::Real>& values)
{
    amrex::Real result = 0.0_rt;
    for (int n = 0; n < field.num_comp(); ++n) {
        const amrex::Real value = values[n];
        for (int lev = 0; lev < field.repo().num_active_levels(); ++lev) {
            const auto& fld = field(lev).const_arrays();
            result = amrex::max(
                result, amrex::ParReduce(
                            amrex::TypeList<amrex::ReduceOpMax>{},
                            amrex::TypeList<amrex::Real>{}, field(lev),
                            amrex::IntVect(0),
                            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k)
                                -> amrex::GpuTuple<amrex::Real> {
                                if ((i < check_lo) || (i > check_hi)) {
                                    return 0.0_rt;
                                }
                                return std::abs(fld[nbx](i, j, k, n) - value);
                            }));
        }
    }
    amrex::ParallelDescriptor::ReduceRealMax(result);
    return result;
}

} // namespace

class OversetRepeatTest : public MeshTest
{
protected:
    void populate_parameters() override
    {
        MeshTest::populate_parameters();
        {
            amrex::ParmParse pp("amr");
            pp.addarr("n_cell", amrex::Vector<int>{16, 8, 8});
            pp.add("max_grid_size", 8);
        }
        amrex::ParmParse("geometry")
            .addarr("is_periodic", amrex::Vector<int>{1, 1, 1});
        {
            amrex::ParmParse pp("incflo");
            pp.addarr(
                "physics", amrex::Vector<std::string>{
                               "FreeStream", UniformTemperature::identifier()});
            pp.addarr(
                "velocity", amrex::Vector<amrex::Real>{1.0_rt, 0.0_rt, 0.0_rt});
            pp.add("density", 1.0_rt);
            pp.add("temperature", 300.0_rt);
            pp.add("use_godunov", 1);
            pp.add("do_initial_proj", false);
            pp.add("initial_iterations", 0);
        }
        amrex::ParmParse("transport").add("viscosity", 0.01_rt);
        amrex::ParmParse("turbulence").add("model", std::string("Laminar"));
        {
            amrex::ParmParse pp("time");
            pp.add("fixed_dt", 0.01_rt);
            pp.add("plot_interval", -1);
            pp.add("checkpoint_interval", -1);
        }
        reset_prob_domain();
    }

    // Repeats a step after overset data arrived for it, and checks that the
    // masked cells still hold that data afterwards
    void repeat_with_received_data(const int diffusion_type)
    {
        populate_parameters();
        amrex::ParmParse("incflo").add("diffusion_type", diffusion_type);

        incflo solver;
        solver.sim().activate_overset();
        solver.init_mesh();
        solver.init_kynema_sgf_modules();
        solver.prepare_for_time_integration();
        mask_slab(solver.repo());

        solver.sim().time().new_timestep();
        solver.set_inputs();
        solver.predict_inputs();
        solver.prepare_solution_exchange();
        solver.advance_states(0);

        const amrex::Vector<amrex::Real> velocity{1.3_rt, 0.2_rt, -0.1_rt};
        const amrex::Vector<amrex::Real> temperature{305.0_rt};
        auto& velocity_field = solver.repo().get_field("velocity");
        auto& temperature_field = solver.repo().get_field("temperature");
        set_in_slab(velocity_field, velocity);
        set_in_slab(temperature_field, temperature);

        solver.advance_states(1);

        // The diffusion solves leave masked cells alone to their tolerance
        const amrex::Real tol = 1.0e-8_rt;
        EXPECT_LT(difference_in_slab(velocity_field, velocity), tol);
        EXPECT_LT(difference_in_slab(temperature_field, temperature), tol);

        // The old state, from which the step repeats, is as it was
        EXPECT_LT(
            difference_in_slab(
                velocity_field.state(kynema_sgf::FieldState::Old),
                {1.0_rt, 0.0_rt, 0.0_rt}),
            tol);
        EXPECT_LT(
            difference_in_slab(
                temperature_field.state(kynema_sgf::FieldState::Old),
                {300.0_rt}),
            tol);
    }
};

TEST_F(OversetRepeatTest, explicit_diffusion) { repeat_with_received_data(0); }

TEST_F(OversetRepeatTest, crank_nicolson_diffusion)
{
    repeat_with_received_data(1);
}

TEST_F(OversetRepeatTest, implicit_diffusion) { repeat_with_received_data(2); }

} // namespace kynema_sgf_tests
