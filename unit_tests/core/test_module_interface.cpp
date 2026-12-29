#include <stdexcept>

#include <nlohmann/json.hpp>

#include "ks_test_utils/MeshTest.H"
#include "src/ModuleInterface.H"
#include "src/core/Physics.H"
#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace kynema_sgf_tests {

namespace {

// Counts the timestep hooks that SGF calls on its physics
class HookCounter : public kynema_sgf::Physics::Register<HookCounter>
{
public:
    static std::string identifier() { return "ModuleInterfaceHookCounter"; }

    explicit HookCounter(kynema_sgf::CFDSim& /*sim*/) {}

    void
    initialize_fields(int /*level*/, const amrex::Geometry& /*geom*/) override
    {}
    void post_init_actions() override {}
    void post_regrid_actions() override {}
    void pre_advance_work() override { ++num_pre; }
    void post_advance_work() override { ++num_post; }

    static int num_pre;
    static int num_post;
};

int HookCounter::num_pre = 0;
int HookCounter::num_post = 0;

constexpr double dt = 0.1;
constexpr double tol = 1.0e-6;

} // namespace

class ModuleInterfaceTest : public MeshTest
{
protected:
    void populate_parameters() override
    {
        MeshTest::populate_parameters();
        HookCounter::num_pre = 0;
        HookCounter::num_post = 0;

        amrex::ParmParse("geometry")
            .addarr("is_periodic", amrex::Vector<int>{1, 1, 1});
        {
            amrex::ParmParse pp("incflo");
            pp.addarr(
                "physics", amrex::Vector<std::string>{
                               "FreeStream", HookCounter::identifier()});
            pp.addarr(
                "velocity", amrex::Vector<amrex::Real>{1.0_rt, 0.0_rt, 0.0_rt});
            pp.add("density", 1.0_rt);
            pp.add("use_godunov", 1);
            pp.add("do_initial_proj", false);
            pp.add("initial_iterations", 0);
        }
        amrex::ParmParse("transport").add("viscosity", 0.0_rt);
        amrex::ParmParse("turbulence").add("model", std::string("Laminar"));
        {
            amrex::ParmParse pp("time");
            pp.add("fixed_dt", static_cast<amrex::Real>(dt));
            pp.add("plot_interval", -1);
            pp.add("checkpoint_interval", -1);
            pp.add("regrid_interval", 5);
        }
        reset_prob_domain();
    }
};

TEST_F(ModuleInterfaceTest, timestep_lifecycle)
{
    populate_parameters();
    kynema_sgf::ModuleInterface module;
    module.initialize_mesh(false);
    module.prepare();

    EXPECT_EQ(module.identifier(), "Kynema-SGF");
    EXPECT_TRUE(module.is_fixed_timestep_size());
    EXPECT_EQ(module.overset_update_interval(), 5);
    EXPECT_EQ(module.time_index(), 0);
    EXPECT_NEAR(module.get_time(), 0.0, tol);

    const int num_iterations = 2;
    for (int step = 1; step <= 2; ++step) {
        for (int iteration = 0; iteration < num_iterations; ++iteration) {
            module.set_inputs(iteration);
            module.predict_inputs(iteration);
            // Pre-advance work waits for this call and is done only once
            EXPECT_EQ(HookCounter::num_pre, (iteration == 0) ? step - 1 : step);
            module.prepare_solution_exchange();
            EXPECT_EQ(HookCounter::num_pre, step);
            if (iteration > 0) {
                module.reset_states();
            }
            module.advance_states(iteration);
            module.calculate_outputs(iteration);

            // Retries stay at the same time
            EXPECT_EQ(module.time_index(), step);
            EXPECT_NEAR(module.get_time(), step * dt, tol);
            EXPECT_EQ(HookCounter::num_post, step - 1);
        }
        module.finalize_time_step();
        EXPECT_EQ(HookCounter::num_post, step);
    }
}

TEST_F(ModuleInterfaceTest, timestep_size_from_driver)
{
    populate_parameters();
    kynema_sgf::ModuleInterface module;
    module.initialize_mesh(false);
    module.prepare();

    module.set_inputs(0);
    EXPECT_NEAR(module.get_timestep_size(), dt, tol);
    module.set_timestep_size(0.5 * dt);
    module.predict_inputs(0);
    EXPECT_NEAR(module.get_timestep_size(), 0.5 * dt, tol);
    EXPECT_NEAR(module.get_time(), 0.5 * dt, tol);
}

TEST_F(ModuleInterfaceTest, no_coupling_payload)
{
    populate_parameters();
    kynema_sgf::ModuleInterface module;
    EXPECT_TRUE(module.initialization_data().is_null());
    EXPECT_TRUE(module.outputs().is_null());
    // Data that nothing can use are an error, no data are not
    EXPECT_NO_THROW(module.receive_inputs(nullptr));
    EXPECT_THROW(
        module.receive_inputs(nlohmann::json{{"version", 1}}),
        std::invalid_argument);
}

} // namespace kynema_sgf_tests
