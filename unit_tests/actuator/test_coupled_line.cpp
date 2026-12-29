#include <array>
#include <cmath>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

#include "ks_test_utils/MeshTest.H"
#include "src/CFDSim.H"
#include "src/ModuleInterface.H"
#include "src/core/Physics.H"
#include "AMReX_ParmParse.H"
#include "AMReX_REAL.H"
#include "AMReX_Utility.H"

using namespace amrex::literals;

namespace kynema_sgf_tests {

namespace {

// Gives the tests the simulation inside the module
class SimAccess : public kynema_sgf::Physics::Register<SimAccess>
{
public:
    static std::string identifier() { return "CoupledLineSimAccess"; }

    explicit SimAccess(kynema_sgf::CFDSim& sim) { simulation = &sim; }

    void
    initialize_fields(int /*level*/, const amrex::Geometry& /*geom*/) override
    {}
    void post_init_actions() override {}
    void post_regrid_actions() override {}
    void pre_advance_work() override {}
    void post_advance_work() override {}

    static kynema_sgf::CFDSim* simulation;
};

kynema_sgf::CFDSim* SimAccess::simulation = nullptr;

using Vec = std::array<double, 3>;

constexpr double dt = 0.1;
constexpr double density = 1.25;
#ifdef AMREX_USE_FLOAT
constexpr double tol = 2.0e-3;
#else
constexpr double tol = 1.0e-5;
#endif

// Total force of two points and the place where it acts: linear in time, so
// that the prediction is exact
Vec total_force(const double time)
{
    return {2.0 + (3.0 * time), -1.0 + time, 0.5};
}

Vec line_center(const double time) { return {8.0 + (2.0 * time), 8.0, 7.5}; }

nlohmann::json turbine_message(
    const double time, const bool with_force = true, const double scale = 1.0)
{
    const auto pos = line_center(time);
    const auto force = total_force(time);
    auto positions = nlohmann::json::array();
    auto forces = nlohmann::json::array();
    for (const double side : {-1.0, 1.0}) {
        positions.push_back({pos[0], pos[1] + side, pos[2]});
        forces.push_back(
            {0.5 * scale * force[0], 0.5 * scale * force[1],
             0.5 * scale * force[2]});
    }
    nlohmann::json item{
        {"label", "T1"}, {"position_time", time}, {"positions", positions}};
    if (with_force) {
        item["force_time"] = time;
        item["forces"] = forces;
    }
    return {{"version", 1}, {"actuators", nlohmann::json::array({item})}};
}

struct Source
{
    Vec sum{};
    // Along x, weighted with the x component
    double center{0.0};
};

Source fluid_source()
{
    auto& sim = *SimAccess::simulation;
    const auto& source = sim.repo().get_field("actuator_src_term")(0);
    const auto& geom = sim.mesh().Geom(0);
    const auto dx = geom.CellSizeArray();
    const auto problo = geom.ProbLoArray();
    const double volume = static_cast<double>(dx[0] * dx[1] * dx[2]);
    Source out;
    for (int n = 0; n < 3; ++n) {
        out.sum[n] = volume * static_cast<double>(source.sum(n));
    }
    const auto& arrs = source.const_arrays();
    amrex::Real moment = amrex::ParReduce(
        amrex::TypeList<amrex::ReduceOpSum>{}, amrex::TypeList<amrex::Real>{},
        source, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE(
            int nbx, int i, int j, int k) -> amrex::GpuTuple<amrex::Real> {
            const amrex::Real x = problo[0] + ((i + 0.5_rt) * dx[0]);
            return {x * arrs[nbx](i, j, k, 0)};
        });
    amrex::ParallelDescriptor::ReduceRealSum(moment);
    out.center = volume * static_cast<double>(moment) / out.sum[0];
    return out;
}

// The fluid gets the reaction, per unit density
void expect_source(const Source& source, const double force_time)
{
    const auto force = total_force(force_time);
    for (int n = 0; n < 3; ++n) {
        EXPECT_NEAR(source.sum[n], -force[n] / density, tol) << n;
    }
}

} // namespace

class CoupledLineTest : public MeshTest
{
protected:
    void populate_parameters() override
    {
        MeshTest::populate_parameters();
        {
            amrex::ParmParse pp("amr");
            pp.add("max_level", 0);
            pp.add("max_grid_size", 16);
            pp.addarr("n_cell", amrex::Vector<int>{32, 32, 32});
        }
        {
            amrex::ParmParse pp("geometry");
            pp.addarr(
                "prob_lo", amrex::Vector<amrex::Real>{0.0_rt, 0.0_rt, 0.0_rt});
            pp.addarr(
                "prob_hi",
                amrex::Vector<amrex::Real>{16.0_rt, 16.0_rt, 16.0_rt});
            pp.addarr("is_periodic", amrex::Vector<int>{1, 1, 1});
        }
        {
            amrex::ParmParse pp("incflo");
            pp.addarr(
                "physics",
                amrex::Vector<std::string>{
                    "FreeStream", "Actuator", SimAccess::identifier()});
            pp.addarr(
                "velocity", amrex::Vector<amrex::Real>{1.0_rt, 0.0_rt, 0.0_rt});
            pp.add("density", 1.0_rt);
            pp.add("use_godunov", 1);
            pp.add("do_initial_proj", false);
            pp.add("initial_iterations", 0);
        }
        amrex::ParmParse("transport").add("viscosity", 0.0_rt);
        amrex::ParmParse("turbulence").add("model", std::string("Laminar"));
        amrex::ParmParse("ICNS").add(
            "source_terms", std::string("ActuatorForcing"));
        {
            amrex::ParmParse pp("time");
            pp.add("fixed_dt", static_cast<amrex::Real>(dt));
            pp.add("plot_interval", -1);
            pp.add("checkpoint_interval", m_checkpoint_interval);
            pp.add("regrid_interval", -1);
        }
        if (!m_restart_file.empty()) {
            amrex::ParmParse("io").add("restart_file", m_restart_file);
        }
        amrex::ParmParse("io").add("check_file", m_check_file);
        {
            amrex::ParmParse pp("Actuator");
            pp.add("labels", std::string("T1"));
            pp.add("type", std::string("CoupledLine"));
        }
        {
            amrex::ParmParse pp("Actuator.CoupledLine");
            pp.add("num_points", 2);
            pp.add("epsilon", 1.0_rt);
            pp.add("density", static_cast<amrex::Real>(density));
            pp.addarr(
                "bounding_box_lo",
                amrex::Vector<amrex::Real>{1.0_rt, 1.0_rt, 1.0_rt});
            pp.addarr(
                "bounding_box_hi",
                amrex::Vector<amrex::Real>{15.0_rt, 15.0_rt, 15.0_rt});
            pp.add("output_interval", 1000);
        }
        reset_prob_domain();
    }

    // The part of a timestep before the exchange of coupling data
    static void advance(kynema_sgf::ModuleInterface& module)
    {
        module.set_inputs(0);
        module.predict_inputs(0);
        module.prepare_solution_exchange();
        module.advance_states(0);
        module.calculate_outputs(0);
    }

    int m_checkpoint_interval{-1};
    std::string m_check_file{"coupled_line_chk"};
    std::string m_restart_file;
};

TEST_F(CoupledLineTest, startup_messages)
{
    populate_parameters();
    kynema_sgf::ModuleInterface module;
    module.initialize_mesh(false);

    const auto description = module.initialization_data();
    EXPECT_EQ(description.at("version"), 1);
    EXPECT_EQ(description.at("units"), "SI");
    EXPECT_EQ(description.at("frame"), "global");
    EXPECT_EQ(description.at("step"), 0);
    EXPECT_NEAR(description.at("time_step").get<double>(), dt, tol);
    ASSERT_EQ(description.at("actuators").size(), 1);
    EXPECT_EQ(description.at("actuators")[0].at("label"), "T1");
    EXPECT_EQ(description.at("actuators")[0].at("num_points"), 2);
    // Nothing to sample before the positions are known
    EXPECT_TRUE(module.outputs().is_null());
    EXPECT_TRUE(module.needs_coupling_data());

    module.receive_initialization_data(turbine_message(0.0, false));
    EXPECT_FALSE(module.needs_coupling_data());
    module.prepare();
    const auto outputs = module.outputs();
    EXPECT_EQ(outputs.at("version"), 1);
    const auto& item = outputs.at("actuators").at(0);
    EXPECT_EQ(item.at("label"), "T1");
    EXPECT_NEAR(item.at("time").get<double>(), 0.0, tol);
    ASSERT_EQ(item.at("velocities").size(), 2);
    for (int i = 0; i < 2; ++i) {
        EXPECT_NEAR(item.at("velocities")[i][0].get<double>(), 1.0, tol);
        EXPECT_NEAR(item.at("velocities")[i][1].get<double>(), 0.0, tol);
        EXPECT_NEAR(item.at("densities")[i].get<double>(), 1.0, tol);
    }
    EXPECT_NEAR(item.at("positions")[0][1].get<double>(), 7.0, tol);
    EXPECT_NEAR(item.at("positions")[1][1].get<double>(), 9.0, tol);

    // No force until the first one arrives, and no prediction from zero
    advance(module);
    EXPECT_NEAR(fluid_source().sum[0], 0.0, tol);
    module.receive_inputs(turbine_message(dt));
    module.finalize_time_step();
    advance(module);
    expect_source(fluid_source(), dt);
}

// The initial iterations see the force of the initialization data
TEST_F(CoupledLineTest, initial_source)
{
    populate_parameters();
    kynema_sgf::ModuleInterface module;
    module.initialize_mesh(false);
    module.receive_initialization_data(turbine_message(0.0));
    module.prepare();
    const auto source = fluid_source();
    expect_source(source, 0.0);
    EXPECT_NEAR(source.center, line_center(0.0)[0], tol);
}

/* Forces and positions linear in time: the fluid gets both at t^{n+1/2},
 *  whether the messages are of the new time or one exchange late
 */
TEST_F(CoupledLineTest, predicts_to_middle_of_step)
{
    for (const double delay : {0.0, dt}) {
        populate_parameters();
        kynema_sgf::ModuleInterface module;
        module.initialize_mesh(false);
        module.receive_initialization_data(turbine_message(0.0));
        module.prepare();
        for (int step = 1; step <= 4; ++step) {
            advance(module);
            const double time_half = (step - 0.5) * dt;
            // Two different messages are in use after this many steps
            if (step >= ((delay > 0.0) ? 3 : 2)) {
                const auto source = fluid_source();
                expect_source(source, time_half);
                EXPECT_NEAR(source.center, line_center(time_half)[0], tol);
            }
            // Velocities are at the new time before the step is finished
            const auto item = module.outputs().at("actuators").at(0);
            EXPECT_NEAR(item.at("time").get<double>(), step * dt, tol);
            if (step >= 3) {
                EXPECT_NEAR(
                    item.at("positions")[0][0].get<double>(),
                    line_center(step * dt)[0], tol);
            }
            module.receive_inputs(turbine_message((step * dt) - delay));
            module.finalize_time_step();
        }
    }
}

// Data of the same time replace those received before
TEST_F(CoupledLineTest, repeated_exchange_replaces_data)
{
    populate_parameters();
    kynema_sgf::ModuleInterface module;
    module.initialize_mesh(false);
    module.receive_initialization_data(turbine_message(0.0));
    module.prepare();
    advance(module);
    module.receive_inputs(turbine_message(dt, true, 7.0));
    module.receive_inputs(turbine_message(dt));
    module.finalize_time_step();
    advance(module);
    expect_source(fluid_source(), 1.5 * dt);
}

/* Another iteration of a step uses the mean of the data at both ends of the
 *  step in place of the prediction
 */
TEST_F(CoupledLineTest, iteration_uses_received_data)
{
    populate_parameters();
    kynema_sgf::ModuleInterface module;
    module.initialize_mesh(false);
    module.receive_initialization_data(turbine_message(0.0));
    module.prepare();
    advance(module);
    expect_source(fluid_source(), 0.0);

    const auto expect_force = [](const double w_old, const double scale) {
        const auto source = fluid_source();
        for (int n = 0; n < 3; ++n) {
            const double force = (w_old * total_force(0.0)[n]) +
                                 ((1.0 - w_old) * scale * total_force(dt)[n]);
            EXPECT_NEAR(source.sum[n], -force / density, tol) << n;
        }
    };
    const auto& sim = *SimAccess::simulation;
    for (const double scale : {7.0, 2.0}) {
        module.receive_inputs(turbine_message(dt, true, scale));
        module.set_inputs(1);
        module.predict_inputs(1);
        module.prepare_solution_exchange();
        module.reset_states();
        module.advance_states(1);
        module.calculate_outputs(1);
        expect_force(0.5, scale);
        EXPECT_NEAR(fluid_source().center, line_center(0.5 * dt)[0], tol);
        // The same step, from the same state
        EXPECT_EQ(module.time_index(), 1);
        const auto& vel_old =
            sim.repo().get_field("velocity", kynema_sgf::FieldState::Old)(0);
        EXPECT_NEAR(static_cast<double>(vel_old.min(0)), 1.0, tol);
        EXPECT_NEAR(static_cast<double>(vel_old.max(0)), 1.0, tol);
    }
    module.finalize_time_step();
    // Extrapolated from the forces at both ends of the step before
    advance(module);
    expect_force(-0.5, 2.0);
}

// Corrections are further iterations of the step
TEST_F(CoupledLineTest, additional_iterations_repeat_step)
{
    std::array<std::string, 2> results;
    for (int i = 0; i < 2; ++i) {
        populate_parameters();
        kynema_sgf::ModuleInterface module;
        module.initialize_mesh(false);
        module.receive_initialization_data(turbine_message(0.0));
        module.prepare();
        advance(module);
        const auto first = module.outputs().dump();
        module.receive_inputs(turbine_message(dt));
        if (i == 0) {
            for (int iteration = 1; iteration < 3; ++iteration) {
                module.advance_states(iteration);
                module.calculate_outputs(iteration);
            }
        } else {
            module.additional_picard_iterations(2);
        }
        results[i] = module.outputs().dump();
        EXPECT_NE(results[i], first);
    }
    EXPECT_EQ(results[0], results[1]);
}

TEST_F(CoupledLineTest, first_order_uses_forces_as_received)
{
    populate_parameters();
    amrex::ParmParse("Actuator").add("load_accuracy", std::string("first"));
    kynema_sgf::ModuleInterface module;
    module.initialize_mesh(false);
    module.receive_initialization_data(turbine_message(0.0));
    module.prepare();
    advance(module);
    module.receive_inputs(turbine_message(dt));
    module.finalize_time_step();
    advance(module);
    expect_source(fluid_source(), dt);
}

TEST_F(CoupledLineTest, invalid_data_are_refused)
{
    populate_parameters();
    kynema_sgf::ModuleInterface module;
    module.initialize_mesh(false);
    module.receive_initialization_data(turbine_message(dt));

    const std::vector<std::function<void(nlohmann::json&)>> changes{
        [](auto& msg) { msg["version"] = 2; },
        [](auto& msg) { msg.erase("version"); },
        [](auto& msg) { msg["units"] = "imperial"; },
        [](auto& msg) { msg["frame"] = "rotor"; },
        [](auto& msg) { msg["actuators"] = nlohmann::json::array(); },
        [](auto& msg) { msg["actuators"][0]["label"] = "T2"; },
        [](auto& msg) { msg["actuators"].push_back(msg["actuators"][0]); },
        [](auto& msg) { msg["actuators"][0].erase("positions"); },
        [](auto& msg) { msg["actuators"][0].erase("force_time"); },
        [](auto& msg) { msg["actuators"][0]["forces"].erase(0); },
        [](auto& msg) { msg["actuators"][0]["forces"][1].erase(0); },
        [](auto& msg) { msg["actuators"][0]["forces"][1][2] = "1.0"; },
        [](auto& msg) { msg["actuators"][0]["forces"][1][2] = std::nan(""); },
        // Outside of the bounding box
        [](auto& msg) { msg["actuators"][0]["positions"][0][2] = 15.5; },
        // Back in time
        [](auto& msg) { msg["actuators"][0]["force_time"] = 0.0; },
    };
    for (size_t i = 0; i < changes.size(); ++i) {
        auto message = turbine_message(dt, true, 7.0);
        changes[i](message);
        EXPECT_THROW(module.receive_inputs(message), std::invalid_argument)
            << i;
    }
    // Nothing of them was used
    module.prepare();
    expect_source(fluid_source(), dt);
}

TEST_F(CoupledLineTest, missing_data_stop_the_run)
{
    populate_parameters();
    {
        kynema_sgf::ModuleInterface module;
        module.initialize_mesh(false);
        module.prepare();
        module.set_inputs(0);
        module.predict_inputs(0);
        EXPECT_THROW(module.prepare_solution_exchange(), amrex::RuntimeError);
    }
    {
        kynema_sgf::ModuleInterface module;
        module.initialize_mesh(false);
        module.receive_initialization_data(turbine_message(0.0));
        module.prepare();
        // One exchange late is allowed, two are not
        for (int step = 0; step < 2; ++step) {
            advance(module);
            module.finalize_time_step();
        }
        module.set_inputs(0);
        module.predict_inputs(0);
        EXPECT_THROW(module.prepare_solution_exchange(), amrex::RuntimeError);
    }
}

// A restarted run continues with the same source and samples, also when the
// forces of the checkpoint time were in use already
class CoupledLineRestartTest
    : public CoupledLineTest
    , public testing::WithParamInterface<bool>
{};

TEST_P(CoupledLineRestartTest, restart_continues)
{
    const bool iterate = GetParam();
    const auto run = [&](kynema_sgf::ModuleInterface& module, const int first,
                         const int last, std::vector<Source>& sources) {
        for (int step = first; step <= last; ++step) {
            advance(module);
            sources.push_back(fluid_source());
            // Forces that are not linear in time, one exchange late or used
            // in another iteration
            module.receive_inputs(turbine_message(
                (iterate ? step : step - 1) * dt, true, 1.0 + (step * step)));
            if (iterate) {
                module.advance_states(1);
                module.calculate_outputs(1);
            }
            module.finalize_time_step();
        }
    };

    std::vector<Source> gold;
    m_checkpoint_interval = 3;
    populate_parameters();
    {
        kynema_sgf::ModuleInterface module;
        module.initialize_mesh(false);
        module.receive_initialization_data(turbine_message(0.0));
        module.prepare();
        run(module, 1, 5, gold);
    }

    std::vector<Source> restarted;
    m_checkpoint_interval = -1;
    m_restart_file = amrex::Concatenate(m_check_file, 3, 5);
    populate_parameters();
    {
        kynema_sgf::ModuleInterface module;
        module.initialize_mesh(false);
        module.prepare();
        EXPECT_FALSE(module.outputs().is_null());
        run(module, 4, 5, restarted);
    }
    for (int i = 0; i < 2; ++i) {
        EXPECT_NEAR(restarted[i].center, gold[3 + i].center, 1.0e-3 * tol);
        for (int n = 0; n < 3; ++n) {
            EXPECT_NEAR(restarted[i].sum[n], gold[3 + i].sum[n], 1.0e-3 * tol);
        }
    }
    if (amrex::ParallelDescriptor::IOProcessor()) {
        amrex::FileSystem::RemoveAll(m_restart_file);
    }
}

INSTANTIATE_TEST_SUITE_P(CoupledLine, CoupledLineRestartTest, testing::Bool());

} // namespace kynema_sgf_tests
