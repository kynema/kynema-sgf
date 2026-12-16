#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <limits>
#include <string>
#include <vector>
#include "ks_test_utils/MeshTest.H"

#include "src/actuator/Actuator.H"
#include "src/actuator/ActuatorContainer.H"
#include "src/actuator/ActuatorModel.H"
#include "src/actuator/wing/FixedWing.H"
#include "src/actuator/wing/fixed_wing_ops.H"
#include "AMReX_ParmParse.H"
#include "AMReX_REAL.H"
#include "AMReX_Utility.H"

using namespace amrex::literals;

namespace kynema_sgf_tests {
namespace {
namespace act = kynema_sgf::actuator;
using WingModel = act::ActModel<act::FixedWing, act::ActSrcLine>;

// FLLC state and forces of the wing at the end of a step
struct WingState
{
    bool is_root{false};
    bool initialized{false};
    // Root only
    act::VecList correction;
    act::VecList force;
    // Actuator source of the step, summed over the domain
    std::array<amrex::Real, AMREX_SPACEDIM> source{};
};

class ActuatorNoOutputs : public act::Actuator
{
public:
    explicit ActuatorNoOutputs(kynema_sgf::CFDSim& sim) : act::Actuator(sim) {}

protected:
    void prepare_outputs() final {}
};

/* A fixed wing with the FLLC in uniform flow, through the actuator loop
 *
 *  The flow does not change, but the FLLC correction does, step by step
 *  (relaxation); a repeated or skipped FLLC update changes the forces.
 */
class ActWingRestartTest : public MeshTest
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
            amrex::ParmParse pp("time");
            pp.add("fixed_dt", m_dt);
        }
        {
            amrex::ParmParse pp("geometry");
            pp.addarr(
                "prob_lo",
                amrex::Vector<amrex::Real>{-16.0_rt, -16.0_rt, -16.0_rt});
            pp.addarr(
                "prob_hi",
                amrex::Vector<amrex::Real>{16.0_rt, 16.0_rt, 16.0_rt});
        }
        {
            amrex::ParmParse pp("Actuator");
            pp.add("labels", std::string("F1"));
            pp.add("type", std::string("FixedWingLine"));
        }
        {
            amrex::ParmParse pp("Actuator.FixedWingLine");
            pp.add("num_points", 21);
            pp.addarr(
                "epsilon", amrex::Vector<amrex::Real>{3.0_rt, 3.0_rt, 3.0_rt});
            pp.addarr(
                "epsilon_chord",
                amrex::Vector<amrex::Real>{0.25_rt, 0.25_rt, 0.25_rt});
            pp.add("pitch", 4.0_rt);
            pp.addarr("span_locs", amrex::Vector<amrex::Real>{0.0_rt, 1.0_rt});
            pp.addarr("chord", amrex::Vector<amrex::Real>{2.0_rt, 2.0_rt});
            pp.add("airfoil_table", m_afname);
            pp.add("airfoil_type", std::string("openfast"));
            pp.add("fllc", true);
            pp.add("fllc_start_time", m_fllc_start);
        }
        {
            amrex::ParmParse pp("Actuator.F1");
            pp.addarr(
                "start", amrex::Vector<amrex::Real>{0.0_rt, -4.0_rt, 0.0_rt});
            pp.addarr(
                "end", amrex::Vector<amrex::Real>{0.0_rt, 4.0_rt, 0.0_rt});
            pp.add("output_interval", 1000);
        }
    }

    void initialize_domain()
    {
        write_airfoil();
        initialize_mesh();
        sim().repo().declare_field("actuator_src_term", 3, 0);
        auto& vel = sim().repo().declare_field("velocity", 3, 3);
        auto& density = sim().repo().declare_field("density", 1, 3);
        vel.setVal(0.0_rt);
        vel.setVal(10.0_rt, 0, 1, 3);
        density.setVal(1.0_rt);
        act::ActuatorContainer::ParticleType::NextID(1U);
    }

    void write_airfoil() const
    {
        std::ofstream os(m_afname);
        os << "! Table of aerodynamics coefficients\n"
           << "        5   NumAlf\n"
           << "!    Alpha      Cl      Cd        Cm\n"
           << "!    (deg)      (-)     (-)       (-)\n"
           << "   -180.00    0.000   0.0400   0.0000\n"
           << "    -10.00   -0.900   0.0200   0.0000\n"
           << "      0.00    0.200   0.0100   0.0000\n"
           << "     10.00    1.200   0.0200   0.0000\n"
           << "    180.00    0.000   0.0400   0.0000\n";
    }

    static WingState state_of(const act::Actuator& actuator)
    {
        const auto& model = dynamic_cast<const WingModel&>(actuator.get_act(0));
        WingState state;
        state.is_root = model.info().is_root_proc;
        const auto& fllc = model.meta().fllc;
        state.initialized = fllc->initialized;
        state.correction = fllc->correction_velocity;
        state.force = model.grid().force;
        return state;
    }

    /* Steps from the current time to step m_num_steps; each step as
     *  incflo::Evolve, with a checkpoint (actuator data only) at its end
     */
    std::vector<WingState> run(ActuatorNoOutputs& actuator)
    {
        auto& time = sim().time();
        actuator.pre_init_actions();
        actuator.post_init_actions();
        std::vector<WingState> states(m_num_steps + 1);
        while (time.time_index() < m_num_steps) {
            time.new_timestep();
            time.set_current_cfl(0.1_rt, 0.0_rt, 0.0_rt);
            time.advance_time();
            actuator.pre_advance_work();
            const auto source = source_sum();
            actuator.post_advance_work();
            const int step = time.time_index();
            const std::string chkname = checkpoint_name(step);
            amrex::UtilCreateDirectory(chkname, 0755);
            actuator.write_checkpoint(chkname);
            states[step] = state_of(actuator);
            states[step].source = source;
        }
        return states;
    }

    std::array<amrex::Real, AMREX_SPACEDIM> source_sum()
    {
        const auto& src = sim().repo().get_field("actuator_src_term");
        std::array<amrex::Real, AMREX_SPACEDIM> sum{};
        for (int n = 0; n < AMREX_SPACEDIM; ++n) {
            sum[n] = src(0).sum(n);
        }
        return sum;
    }

    void restart_from(const int step)
    {
        amrex::ParmParse pp("io");
        pp.add("restart_file", checkpoint_name(step));
        sim().io_manager().initialize_io();
        sim().time().set_restart_time(
            step, static_cast<amrex::Real>(step) * m_dt);
    }

    [[nodiscard]] std::string checkpoint_name(const int step) const
    {
        return m_chkprefix + std::to_string(step);
    }

    // FLLC starts at the first force call past 0.25: the prediction in the
    // pre-advance of step 4 (time 0.3)
    const amrex::Real m_dt{0.1_rt};
    const amrex::Real m_fllc_start{0.25_rt};
    const int m_num_steps{7};
    const std::string m_afname{"test_wing_restart_airfoil.txt"};
    const std::string m_chkprefix{"test_wing_restart_chk"};
};

} // namespace

// Restarts before, at and after the FLLC start give the forces, FLLC
// state and actuator source (load prediction: from the loads of the step
// before the checkpoint) of the uninterrupted run, step by step
TEST_F(ActWingRestartTest, restart_continues_as_uninterrupted_run)
{
    initialize_domain();
    std::vector<WingState> gold;
    {
        ActuatorNoOutputs actuator(sim());
        gold = run(actuator);
    }
    const bool is_root = gold[1].is_root;
    ASSERT_FALSE(gold[3].initialized);
    ASSERT_TRUE(gold[4].initialized);
    // The correction changes each step: a repeated update would show
    if (is_root) {
        ASSERT_NE(gold[5].correction[10][2], gold[6].correction[10][2]);
    }

    // No state (FLLC starts later), no state with the FLLC starting in the
    // first step, state written in the first FLLC step, later state
    for (const int chk : {2, 3, 4, 5}) {
        restart_from(chk);
        ActuatorNoOutputs actuator(sim());
        const auto states = run(actuator);
        for (int step = chk + 1; step <= m_num_steps; ++step) {
            const auto& s = states[step];
            const auto& g = gold[step];
            ASSERT_EQ(s.initialized, g.initialized)
                << "restart " << chk << ", step " << step;
            for (int n = 0; n < AMREX_SPACEDIM; ++n) {
                EXPECT_EQ(s.source[n], g.source[n])
                    << "restart " << chk << ", step " << step;
            }
            ASSERT_EQ(s.force.size(), g.force.size());
            for (int i = 0; i < static_cast<int>(g.force.size()); ++i) {
                for (int n = 0; n < AMREX_SPACEDIM; ++n) {
                    EXPECT_EQ(s.force[i][n], g.force[i][n])
                        << "restart " << chk << ", step " << step << ", point "
                        << i;
                    if (is_root && g.initialized) {
                        EXPECT_EQ(s.correction[i][n], g.correction[i][n])
                            << "restart " << chk << ", step " << step
                            << ", point " << i;
                    }
                }
            }
        }
    }
    std::remove(m_afname.c_str());
}

// The source spreads (f^n + f^{n+1}) / 2 = 1.5 f^n - 0.5 f^{n-1} (fixed
// wing, constant time step); without load prediction, f^n. The first step
// has no f^{n-1}.
TEST_F(ActWingRestartTest, source_is_of_force_at_half_step)
{
    initialize_domain();
    std::vector<WingState> predicted;
    {
        ActuatorNoOutputs actuator(sim());
        predicted = run(actuator);
    }
    {
        amrex::ParmParse pp("Actuator.FixedWingLine");
        pp.add("load_accuracy", std::string("first"));
    }
    sim().time().set_restart_time(0, 0.0_rt);
    std::vector<WingState> current;
    {
        ActuatorNoOutputs actuator(sim());
        current = run(actuator);
    }

    for (int step = 1; step <= m_num_steps; ++step) {
        // Loads (no fluid solve) do not depend on the source
        for (int i = 0; i < static_cast<int>(current[step].force.size()); ++i) {
            for (int n = 0; n < AMREX_SPACEDIM; ++n) {
                ASSERT_EQ(
                    predicted[step].force[i][n], current[step].force[i][n]);
            }
        }
        for (int n = 0; n < AMREX_SPACEDIM; ++n) {
            const auto f_n = current[step].source[n];
            const auto gold =
                (step == 1)
                    ? f_n
                    : (1.5_rt * f_n) - (0.5_rt * current[step - 1].source[n]);
            const auto tol = 1.0e3_rt *
                             std::numeric_limits<amrex::Real>::epsilon() *
                             (std::abs(f_n) + std::abs(gold) + 1.0_rt);
            EXPECT_NEAR(predicted[step].source[n], gold, tol)
                << "step " << step << ", component " << n;
        }
    }
    // The loads change from step to step, so the prediction does something
    EXPECT_NE(current[5].source[0], current[6].source[0]);
    std::remove(m_afname.c_str());
}

} // namespace kynema_sgf_tests
