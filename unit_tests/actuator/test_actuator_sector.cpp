#include "ks_test_utils/MeshTest.H"

#include "src/actuator/Actuator.H"
#include "src/actuator/ActuatorContainer.H"
#include "src/actuator/ActuatorModel.H"
#include "src/actuator/ActParser.H"
#include "src/actuator/sector/ActuatorSector.H"
#include "src/actuator/sector/actuator_sector_ops.H"
#include "src/utilities/constants.H"
#include "src/utilities/trig_ops.H"
#include "src/utilities/tagging/ActuatorRefinement.H"

#include <fstream>
#include <limits>
#include <memory>

#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace kynema_sgf_tests {
namespace {

void write_airfoil_file(const std::string& fname)
{
    std::ofstream os(fname);
    os << "! OpenFAST-style test polar\n";
    os << "        5   NumAlf\n";
    os << "! Alpha Cl Cd Cm\n";
    os << "! deg   -  -  -\n";
    os << " -180.0  0.0 0.04 0.0\n";
    os << "  -10.0 -0.5 0.02 0.0\n";
    os << "    0.0  0.0 0.01 0.0\n";
    os << "   10.0  0.5 0.02 0.0\n";
    os << "  180.0  0.0 0.04 0.0\n";
}

void remove_file(const std::string& fname)
{
    std::ifstream f(fname);
    if (f.good()) {
        remove(fname.c_str());
    }
}

class ActuatorSectorTest : public MeshTest
{
protected:
    void populate_parameters() override
    {
        MeshTest::populate_parameters();

        {
            amrex::ParmParse pp("amr");
            amrex::Vector<int> ncell{{16, 16, 16}};
            pp.add("max_level", 0);
            pp.add("max_grid_size", 16);
            pp.addarr("n_cell", ncell);
        }
        {
            amrex::ParmParse pp("time");
            pp.add("fixed_dt", 1.0e-4_rt);
        }
        {
            amrex::ParmParse pp("geometry");
            pp.addarr(
                "prob_lo",
                amrex::Vector<amrex::Real>{-0.2_rt, -0.2_rt, -0.2_rt});
            pp.addarr(
                "prob_hi", amrex::Vector<amrex::Real>{0.2_rt, 0.2_rt, 0.2_rt});
        }
    }

    void initialize_domain()
    {
        initialize_mesh();
        sim().repo().declare_field("actuator_src_term", 3, 0);
        auto& vel = sim().repo().declare_field("velocity", 3, 3);
        auto& density = sim().repo().declare_field("density", 1, 3);
        vel.setVal(0.0_rt);
        density.setVal(1.0_rt);
        kynema_sgf::actuator::ActuatorContainer::ParticleType::NextID(1U);
    }

    void populate_actuator_inputs(
        const bool use_epsilon = false,
        const amrex::Real epsilon = 0.0_rt,
        const bool use_epsilon_chord = true,
        const amrex::Real epsilon_chord = 0.25_rt,
        const amrex::Real epsilon_min = 0.0_rt)
    {
        amrex::ParmParse pp_a("Actuator");
        pp_a.add("labels", (std::string) "R1");
        pp_a.add("type", (std::string) "ActuatorSector");

        amrex::ParmParse pp("Actuator.ActuatorSector");
        pp.add("rotor_diameter", 0.1_rt);
        pp.add("root_radius_fraction", 0.18_rt);
        pp.add("num_blades", 2);
        pp.add("omega", 2500.0_rt);
        if (use_epsilon) {
            pp.add("epsilon", epsilon);
        }
        if (use_epsilon_chord) {
            pp.add("epsilon_chord", epsilon_chord);
            pp.add("epsilon_min", epsilon_min);
        }
        pp.add("epsilon_dr", 1.5_rt);
        pp.add("epsilon_dl", 1.5_rt);
        pp.add("min_chord_dr", 2.0_rt);
        pp.add("airfoil_table", m_afname);
        pp.add("airfoil_type", (std::string) "openfast");
        pp.add("gaussian_type", (std::string) "table");
        pp.addarr("span_locs", amrex::Vector<amrex::Real>{0.0_rt, 1.0_rt});
        pp.addarr("chord", amrex::Vector<amrex::Real>{0.01_rt, 0.006_rt});
        pp.addarr("twist", amrex::Vector<amrex::Real>{12.0_rt, 4.0_rt});

        amrex::ParmParse pp_r("Actuator.R1");
        pp_r.addarr(
            "center", amrex::Vector<amrex::Real>{0.0_rt, 0.0_rt, 0.0_rt});
        pp_r.addarr(
            "translation_velocity",
            amrex::Vector<amrex::Real>{0.0_rt, 0.0_rt, 1.0_rt});
        pp_r.addarr(
            "rotor_normal", amrex::Vector<amrex::Real>{1.0_rt, 0.0_rt, 0.0_rt});
    }

    using SectorModel = ::kynema_sgf::actuator::ActModel<
        ::kynema_sgf::actuator::ActuatorSector,
        ::kynema_sgf::actuator::ActSrcSector>;

    // Sector one step in: large rotation per step, sampled at the step start,
    // motion prescribed
    std::unique_ptr<SectorModel> stepped_sector(
        const amrex::Real omega,
        const amrex::Vector<amrex::Real>& body_angular_velocity,
        const bool swirl_correction)
    {
        namespace act = ::kynema_sgf::actuator;
        write_airfoil_file(m_afname);
        initialize_domain();
        populate_actuator_inputs();
        {
            amrex::ParmParse pp("Actuator.ActuatorSector");
            pp.remove("omega");
            pp.add("omega", omega);
            pp.add(
                "swirl_correction",
                std::string(swirl_correction ? "true" : "false"));
            amrex::ParmParse pp_r("Actuator.R1");
            pp_r.addarr("angular_velocity", body_angular_velocity);
        }
        // Nonzero start time, so a missing sample time is caught
        sim().time().set_restart_time(5, 5.0e-3_rt);
        auto sector = std::make_unique<SectorModel>(sim(), "R1", 0);
        sector->read_inputs(
            act::utils::ActParser("Actuator.ActuatorSector", "Actuator.R1"));
        sector->init_actuator_source();

        sim().time().delta_t() = 1.0e-3_rt;
        sim().time().advance_time();
        ::kynema_sgf::actuator::VecList pos(sector->grid().vel_pos.size());
        auto pos_slice = ::kynema_sgf::utils::slice(pos, 0);
        // Set by Actuator in a simulation
        sector->info().sample_time = sim().time().current_time();
        sector->update_positions(pos_slice);
        sector->prescribe_model_motion();
        return sector;
    }

    // Set the sampled velocities and compute the loads of the step (else at
    // the sample time)
    static void compute_loads_with_velocity(
        SectorModel& sector,
        ::kynema_sgf::actuator::VecList vel,
        const bool step = true)
    {
        ::kynema_sgf::actuator::RealList density(vel.size(), 1.0_rt);
        const auto vel_slice = ::kynema_sgf::utils::slice(vel, 0);
        const auto density_slice = ::kynema_sgf::utils::slice(density, 0);
        sector.update_fields(vel_slice, density_slice);
        if (step) {
            sector.predict_loads();
        } else {
            sector.compute_loads();
        }
    }

    // Check the swirl correction with a nonzero sample-to-midpoint rotation:
    // uniform inflow is unchanged, and a zero-mean tangential deviation in the
    // blade frame at the sample time ends up tangential in the blade frame
    // at the load evaluation (or stays as sampled without the correction)
    void check_swirl_correction(
        const amrex::Real omega,
        const amrex::Vector<amrex::Real>& body_angular_velocity,
        const bool swirl_correction)
    {
        namespace act = ::kynema_sgf::actuator;
        namespace vs = ::kynema_sgf::vs;
        auto sector =
            stepped_sector(omega, body_angular_velocity, swirl_correction);
        const auto& meta = sector->meta();
        ASSERT_EQ(meta.swirl_correction, swirl_correction);

        const auto& time = sim().time();
        const auto t0 = time.current_time();
        const auto tmid = t0 + (0.5_rt * act::sector::timestep_width(sim()));
        const auto az0 = meta.rotor_motion->azimuth(meta.rotor_index, t0);
        const auto azmid = meta.rotor_motion->azimuth(meta.rotor_index, tmid);
        const auto orient0 = meta.body_motion->orientation(t0);
        const auto orientmid = meta.body_motion->orientation(tmid);
        // The blades turn by a large angle between the sample and the load
        // evaluation
        EXPECT_GT(std::abs(azmid - az0), 1.0_rt);

        const int nr = static_cast<int>(meta.radius.size());
        const int nvel = meta.num_blades * nr;
        const vs::Vector u_inf{3.0_rt, -2.0_rt, 1.5_rt};
        constexpr amrex::Real swirl = 4.0_rt;

        for (const bool with_swirl : {false, true}) {
            act::VecList vel(nvel);
            act::VecList expected_vel(nvel);
            for (int ib = 0; ib < meta.num_blades; ++ib) {
                const auto phase = ::kynema_sgf::utils::two_pi() *
                                   static_cast<amrex::Real>(ib) /
                                   static_cast<amrex::Real>(meta.num_blades);
                vs::Vector s_r, s_theta, s_normal;
                act::sector::blade_basis(
                    az0 + phase, orient0, s_r, s_theta, s_normal);
                vs::Vector e_r, e_theta, e_normal;
                act::sector::blade_basis(
                    azmid + phase, orientmid, e_r, e_theta, e_normal);
                const amrex::Real a = with_swirl ? swirl : 0.0_rt;
                for (int ir = 0; ir < nr; ++ir) {
                    const int ip = (ib * nr) + ir;
                    vel[ip] = u_inf + (s_theta * a);
                    expected_vel[ip] =
                        swirl_correction ? u_inf + (e_theta * a) : vel[ip];
                }
            }
            compute_loads_with_velocity(*sector, vel);

            for (int ib = 0; ib < meta.num_blades; ++ib) {
                const auto phase = ::kynema_sgf::utils::two_pi() *
                                   static_cast<amrex::Real>(ib) /
                                   static_cast<amrex::Real>(meta.num_blades);
                vs::Vector e_r, e_theta, e_normal;
                act::sector::blade_basis(
                    azmid + phase, orientmid, e_r, e_theta, e_normal);
                for (int ir = 0; ir < nr; ++ir) {
                    const int ip = (ib * nr) + ir;
                    const auto rel = expected_vel[ip] - meta.blade_velocity[ip];
                    // Relative to the velocity magnitude (O(10) here)
                    const amrex::Real tol = kynema_sgf::constants::TIGHT_TOL *
                                            (1.0_rt + vs::mag(rel));
                    EXPECT_NEAR(meta.vel_rel[ip].x(), rel & e_theta, tol)
                        << "blade " << ib << " station " << ir << " swirl "
                        << with_swirl;
                    EXPECT_NEAR(meta.vel_rel[ip].y(), rel & e_normal, tol)
                        << "blade " << ib << " station " << ir << " swirl "
                        << with_swirl;
                }
            }
        }
        remove_file(m_afname);
    }

    const std::string m_afname = "sector_airfoil.txt";
};

class ActPhysicsTest : public ::kynema_sgf::actuator::Actuator
{
public:
    explicit ActPhysicsTest(::kynema_sgf::CFDSim& sim)
        : ::kynema_sgf::actuator::Actuator(sim)
    {}

protected:
    void prepare_outputs() override {}
};

class ActuatorSectorRefinementTest : public ActuatorSectorTest
{
public:
    void populate_parameters() override
    {
        ActuatorSectorTest::populate_parameters();
        amrex::ParmParse pp("amr");
        pp.remove("max_level");
        pp.add("max_level", 1);
    }

    void create_mesh_instance() override
    {
        if (!m_mesh) {
            reset_prob_domain();
            m_mesh = std::make_unique<RefineMesh>();
        }
    }
};

} // namespace

TEST_F(ActuatorSectorTest, act_model_init)
{
    write_airfoil_file(m_afname);
    initialize_domain();
    populate_actuator_inputs();

    ::kynema_sgf::actuator::ActModel<
        ::kynema_sgf::actuator::ActuatorSector,
        ::kynema_sgf::actuator::ActSrcSector>
        sector(sim(), "R1", 0);
    {
        ::kynema_sgf::actuator::utils::ActParser pp(
            "Actuator.ActuatorSector", "Actuator.R1");
        sector.read_inputs(pp);
    }

    amrex::Vector<int> act_proc_count(amrex::ParallelDescriptor::NProcs(), 0);
    sector.determine_root_proc(act_proc_count);
    sector.init_actuator_source();

    const auto& meta = sector.meta();
    EXPECT_GT(meta.radius.size(), 0);
    EXPECT_EQ(meta.radius.size(), meta.dr.size());
    EXPECT_EQ(meta.gaussian_table_nintervals, 319);
    EXPECT_EQ(meta.gaussian_table.size(), meta.gaussian_table_nintervals + 1);
    EXPECT_EQ(sector.num_velocity_points(), 2 * meta.radius.size());

    const auto refinement = sector.refinement_geometries(0.5_rt);
    ASSERT_EQ(refinement.size(), 1U);
    EXPECT_EQ(refinement[0].label, "R1");
    constexpr amrex::Real tol = kynema_sgf::constants::TIGHT_TOL;
    EXPECT_NEAR(refinement[0].center.x(), 0.0_rt, tol);
    EXPECT_NEAR(refinement[0].center.y(), 0.0_rt, tol);
    EXPECT_NEAR(refinement[0].center.z(), 0.5_rt, tol);
    EXPECT_NEAR(refinement[0].normal.x(), 1.0_rt, tol);
    EXPECT_NEAR(refinement[0].normal.y(), 0.0_rt, tol);
    EXPECT_NEAR(refinement[0].normal.z(), 0.0_rt, tol);
    EXPECT_NEAR(refinement[0].rotor_radius, 0.05_rt, tol);
    EXPECT_NEAR(refinement[0].epsilon_max, 0.0025_rt, tol);

    remove_file(m_afname);
}

TEST_F(ActuatorSectorTest, actuator_lifecycle)
{
    write_airfoil_file(m_afname);
    initialize_domain();
    populate_actuator_inputs();

    ActPhysicsTest act(sim());
    act.pre_init_actions();
    act.post_init_actions();
    act.pre_advance_work();

    remove_file(m_afname);
}

TEST_F(ActuatorSectorTest, prescribed_motion_prepares_load_kinematics)
{
    namespace act = kynema_sgf::actuator;
    write_airfoil_file(m_afname);
    initialize_domain();
    populate_actuator_inputs();
    amrex::ParmParse pp("Actuator.R1");
    pp.addarr(
        "angular_velocity", amrex::Vector<amrex::Real>{0.0_rt, 2.0_rt, 3.0_rt});
    act::ActModel<act::ActuatorSector, act::ActSrcSector> sector(
        sim(), "R1", 0);
    sector.read_inputs(
        act::utils::ActParser("Actuator.ActuatorSector", "Actuator.R1"));
    sector.init_actuator_source();

    sim().time().delta_t() = 0.001_rt;
    sim().time().advance_time();
    sector.prescribe_model_motion();

    const auto& meta = sector.meta();
    const auto& grid = sector.grid();
    const auto positions = grid.pos;
    const auto counts = meta.theta_counts;
    const auto sample_positions = grid.vel_pos;
    const auto& time = sim().time();
    const auto dt = act::sector::timestep_width(sim());
    const auto tmid = time.current_time() + (0.5_rt * dt);
    constexpr auto tol = kynema_sgf::constants::TIGHT_TOL;
    EXPECT_NEAR(meta.center.z(), tmid, tol);
    EXPECT_NEAR(meta.azimuth, 2500.0_rt * tmid, tol);
    ASSERT_EQ(meta.blade_velocity.size(), grid.vel.size());
    ASSERT_EQ(meta.projection_basis.size(), grid.pos.size());
    EXPECT_GT(grid.pos.size(), grid.vel.size());

    int iq = 0;
    const int nr = static_cast<int>(meta.radius.size());
    for (int ib = 0; ib < meta.num_blades; ++ib) {
        const auto phase = kynema_sgf::utils::two_pi() *
                           static_cast<amrex::Real>(ib) / meta.num_blades;
        for (int ir = 0; ir < nr; ++ir) {
            kynema_sgf::vs::Vector e_r, e_theta, e_normal;
            act::sector::blade_basis(
                meta.azimuth + phase, meta.midpoint_orientation, e_r, e_theta,
                e_normal);
            const auto velocity =
                meta.translation_velocity +
                (meta.rotor_angular_velocity ^ (e_r * meta.radius[ir])) +
                e_theta * (meta.omega * meta.radius[ir]);
            for (int n = 0; n < AMREX_SPACEDIM; ++n) {
                EXPECT_NEAR(
                    meta.blade_velocity[(ib * nr) + ir][n], velocity[n], tol);
            }
            for (int it = 0; it < counts[ir]; ++it, ++iq) {
                const auto t =
                    time.current_time() +
                    (((static_cast<amrex::Real>(it) + 0.5_rt) / counts[ir]) *
                     dt);
                const auto orientation = meta.body_motion->orientation(t);
                act::sector::blade_basis(
                    meta.rotor_motion->azimuth(meta.rotor_index, t) + phase,
                    orientation, e_r, e_theta, e_normal);
                const auto position =
                    meta.body_motion->position(t) + e_r * meta.radius[ir];
                for (int n = 0; n < AMREX_SPACEDIM; ++n) {
                    EXPECT_NEAR(grid.pos[iq][n], position[n], tol);
                    EXPECT_NEAR(grid.force[iq][n], 0.0_rt, tol);
                }
            }
        }
    }

    sector.predict_loads();
    EXPECT_EQ(meta.theta_counts, counts);
    auto projected = kynema_sgf::vs::Vector::zero();
    for (int i = 0; i < static_cast<int>(positions.size()); ++i) {
        projected = projected + grid.force[i];
        for (int n = 0; n < AMREX_SPACEDIM; ++n) {
            EXPECT_EQ(grid.pos[i][n], positions[i][n]);
        }
    }
    // Integrated force at the load evaluation: the sum of the section forces
    auto force = kynema_sgf::vs::Vector::zero();
    for (int ib = 0; ib < meta.num_blades; ++ib) {
        for (int ir = 0; ir < nr; ++ir) {
            force = force + meta.blade_force[(ib * nr) + ir] * meta.dr[ir];
        }
    }
    EXPECT_GT(kynema_sgf::vs::mag(projected), 0.0_rt);
    for (int i = 0; i < static_cast<int>(sample_positions.size()); ++i) {
        for (int n = 0; n < AMREX_SPACEDIM; ++n) {
            EXPECT_EQ(grid.vel_pos[i][n], sample_positions[i][n]);
        }
    }
    EXPECT_GT(kynema_sgf::vs::mag(force), 0.0_rt);
    for (int n = 0; n < AMREX_SPACEDIM; ++n) {
        EXPECT_NEAR(meta.integrated_force[n], force[n], tol);
    }
    remove_file(m_afname);
}

TEST_F(ActuatorSectorTest, sampling_records_start_of_step_pose)
{
    namespace act = kynema_sgf::actuator;
    auto sector = stepped_sector(
        2500.0_rt, amrex::Vector<amrex::Real>{0.0_rt, 300.0_rt, -200.0_rt},
        false);
    const auto& meta = sector->meta();
    const auto& grid = sector->grid();
    const auto t0 = sim().time().current_time();
    const auto az0 = meta.rotor_motion->azimuth(meta.rotor_index, t0);
    const auto orient0 = meta.body_motion->orientation(t0);
    constexpr auto tol = kynema_sgf::constants::TIGHT_TOL;

    // The sample pose is the pose at the start of the step, not the
    // load-evaluation pose at the middle of the step
    EXPECT_NEAR(meta.sample_azimuth, az0, tol);
    EXPECT_GT(std::abs(meta.azimuth - meta.sample_azimuth), 1.0_rt);
    amrex::Real orientation_change = 0.0_rt;
    for (int n = 0; n < 9; ++n) {
        EXPECT_NEAR(meta.sample_orientation[n], orient0[n], tol);
        orientation_change = amrex::max(
            orientation_change,
            std::abs(meta.midpoint_orientation[n] - orient0[n]));
    }
    EXPECT_GT(orientation_change, 0.01_rt);

    const auto center =
        meta.body_motion->position(t0) + (orient0 & meta.body_offset);
    const int nr = static_cast<int>(meta.radius.size());
    ASSERT_EQ(grid.vel_pos.size(), meta.num_blades * nr);
    for (int ib = 0; ib < meta.num_blades; ++ib) {
        const auto phase = kynema_sgf::utils::two_pi() *
                           static_cast<amrex::Real>(ib) / meta.num_blades;
        kynema_sgf::vs::Vector e_r, e_theta, e_normal;
        act::sector::blade_basis(az0 + phase, orient0, e_r, e_theta, e_normal);
        for (int ir = 0; ir < nr; ++ir) {
            const auto position = center + e_r * meta.radius[ir];
            for (int n = 0; n < AMREX_SPACEDIM; ++n) {
                EXPECT_NEAR(grid.vel_pos[(ib * nr) + ir][n], position[n], tol);
            }
        }
    }
    remove_file(m_afname);
}

// Loads outside the step (outputs, first step): with the kinematics at the
// sample time; those of the step come back with predict_loads
TEST_F(ActuatorSectorTest, compute_loads_uses_sample_time_kinematics)
{
    auto sector = stepped_sector(
        2500.0_rt, amrex::Vector<amrex::Real>{0.0_rt, 300.0_rt, -200.0_rt},
        false);
    const auto& meta = sector->meta();
    const auto ts = sector->info().sample_time;
    constexpr auto tol = kynema_sgf::constants::TIGHT_TOL;
    const auto az_step = meta.load_azimuth;
    const auto omega_step = meta.load_omega;

    compute_loads_with_velocity(
        *sector,
        ::kynema_sgf::actuator::VecList(
            sector->grid().vel_pos.size(),
            kynema_sgf::vs::Vector{10.0_rt, 0.0_rt, 0.0_rt}),
        false);
    EXPECT_NEAR(
        meta.load_azimuth, meta.rotor_motion->azimuth(meta.rotor_index, ts),
        tol);
    EXPECT_NEAR(
        meta.load_omega, meta.rotor_motion->omega(meta.rotor_index, ts), tol);
    const auto orient = meta.body_motion->orientation(ts);
    for (int n = 0; n < 9; ++n) {
        EXPECT_NEAR(meta.load_orientation[n], orient[n], tol);
    }
    EXPECT_GT(std::abs(meta.load_azimuth - az_step), 1.0_rt);

    // The step's load kinematics again after prescribing the motion
    sector->prescribe_model_motion();
    sector->predict_loads();
    EXPECT_NEAR(meta.load_azimuth, az_step, tol);
    EXPECT_NEAR(meta.load_omega, omega_step, tol);
    remove_file(m_afname);
}

TEST_F(ActuatorSectorTest, swirl_correction_off_uses_sampled_velocity)
{
    check_swirl_correction(
        2500.0_rt, amrex::Vector<amrex::Real>{0.0_rt, 300.0_rt, -200.0_rt},
        false);
}

TEST_F(ActuatorSectorTest, swirl_correction_positive_rotation)
{
    check_swirl_correction(
        2500.0_rt, amrex::Vector<amrex::Real>{0.0_rt, 0.0_rt, 0.0_rt}, true);
}

TEST_F(ActuatorSectorTest, swirl_correction_negative_rotation)
{
    check_swirl_correction(
        -2500.0_rt, amrex::Vector<amrex::Real>{0.0_rt, 0.0_rt, 0.0_rt}, true);
}

TEST_F(ActuatorSectorTest, swirl_correction_with_body_rotation)
{
    check_swirl_correction(
        2500.0_rt, amrex::Vector<amrex::Real>{0.0_rt, 300.0_rt, -200.0_rt},
        true);
}

TEST_F(ActuatorSectorRefinementTest, asymmetric_actuator_refinement)
{
    write_airfoil_file(m_afname);
    initialize_domain();
    populate_actuator_inputs();

    auto& physics = sim().physics_manager().create("Actuator", sim());
    auto& actuator = dynamic_cast<::kynema_sgf::actuator::Actuator&>(physics);
    actuator.pre_init_actions();

    amrex::ParmParse pp("tagging.rotor_tracking");
    pp.addarr("actuator_labels", amrex::Vector<std::string>{"R1"});
    pp.add("min_level", 0);
    pp.add("max_level", 0);
    pp.add("radial_padding_epsilon", 0.0_rt);
    pp.add("forward_padding_diameter", 0.8_rt);
    pp.add("backward_padding_diameter", 0.3_rt);

    auto refiner =
        ::kynema_sgf::RefinementCriteria::create("ActuatorRefinement", sim());
    refiner->initialize("tagging.rotor_tracking");

    const auto& field = sim().repo().get_field("velocity")(0);
    amrex::TagBoxArray tags(field.boxArray(), field.DistributionMap());
    tags.setVal(amrex::TagBox::CLEAR);
    (*refiner)(0, tags, 0.0_rt, 0);
    amrex::Gpu::streamSynchronize();

    amrex::Gpu::PinnedVector<amrex::IntVect> tagged_cells;
    tags.collate(tagged_cells);
    ASSERT_EQ(tagged_cells.size(), 48U);

    const auto& geom = sim().mesh().Geom(0);
    const auto& problo = geom.ProbLoArray();
    const auto& dx = geom.CellSizeArray();
    amrex::Real xmin = std::numeric_limits<amrex::Real>::max();
    amrex::Real xmax = std::numeric_limits<amrex::Real>::lowest();
    for (const auto& cell : tagged_cells) {
        const amrex::Real x = problo[0] + ((cell[0] + 0.5_rt) * dx[0]);
        xmin = amrex::min(xmin, x);
        xmax = amrex::max(xmax, x);
    }
    constexpr amrex::Real tol = kynema_sgf::constants::TIGHT_TOL;
    EXPECT_NEAR(xmin, -0.0125_rt, tol);
    EXPECT_NEAR(xmax, 0.0625_rt, tol);

    remove_file(m_afname);
}

TEST_F(ActuatorSectorRefinementTest, logical_operators_use_cylinder_union)
{
    write_airfoil_file(m_afname);
    initialize_domain();
    populate_actuator_inputs();

    amrex::ParmParse pp_a("Actuator");
    pp_a.addarr("labels", amrex::Vector<std::string>{"R1", "R2"});
    amrex::ParmParse pp_r("Actuator.R2");
    pp_r.addarr("center", amrex::Vector<amrex::Real>{0.05_rt, 0.0_rt, 0.0_rt});
    pp_r.addarr(
        "rotor_normal", amrex::Vector<amrex::Real>{1.0_rt, 0.0_rt, 0.0_rt});

    auto& physics = sim().physics_manager().create("Actuator", sim());
    auto& actuator = dynamic_cast<::kynema_sgf::actuator::Actuator&>(physics);
    actuator.pre_init_actions();

    amrex::ParmParse pp("tagging.rotor_tracking");
    pp.addarr("actuator_labels", amrex::Vector<std::string>{"R1", "R2"});
    pp.add("radial_padding_epsilon", 0.0_rt);
    pp.add("forward_padding_diameter", 0.8_rt);
    pp.add("backward_padding_diameter", 0.3_rt);

    const auto& field = sim().repo().get_field("velocity")(0);
    amrex::TagBoxArray tags(field.boxArray(), field.DistributionMap());
    const auto& geom = sim().mesh().Geom(0);
    const auto& problo = geom.ProbLoArray();
    const auto& dx = geom.CellSizeArray();
    const auto total_cells = static_cast<std::size_t>(geom.Domain().numPts());
    constexpr std::size_t union_cells = 72;

    for (const std::string op : {"or", "and", "and_not", "or_not"}) {
        amrex::ParmParse pp_tagging("tagging");
        pp_tagging.addarr(
            "labels", amrex::Vector<std::string>{"rotor_tracking"});
        pp.add("type", std::string("ActuatorRefinement"));
        pp.add("operator", op);
        ::kynema_sgf::RefineCriteriaManager manager(sim());
        manager.initialize();
        for (const bool previous_tag : {false, true}) {
            SCOPED_TRACE(
                op + (previous_tag ? " initially set" : " initially clear"));
            tags.setVal(
                previous_tag ? amrex::TagBox::SET : amrex::TagBox::CLEAR);
            manager.tag_cells(1, tags, 0.0_rt, 0);
            amrex::Gpu::PinnedVector<amrex::IntVect> inactive_cells;
            tags.collate(inactive_cells);
            EXPECT_EQ(inactive_cells.size(), previous_tag ? total_cells : 0);
            tags.setVal(
                previous_tag ? amrex::TagBox::SET : amrex::TagBox::CLEAR);
            manager.tag_cells(0, tags, 0.0_rt, 0);
            amrex::Gpu::streamSynchronize();

            amrex::Gpu::PinnedVector<amrex::IntVect> tagged_cells;
            tags.collate(tagged_cells);
            std::size_t expected_count = 0;
            if (op == "or") {
                expected_count = previous_tag ? total_cells : union_cells;
            } else if (op == "and") {
                expected_count = previous_tag ? union_cells : 0;
            } else if (op == "and_not") {
                expected_count = previous_tag ? total_cells - union_cells : 0;
            } else {
                expected_count =
                    previous_tag ? total_cells : total_cells - union_cells;
            }
            EXPECT_EQ(tagged_cells.size(), expected_count);

            for (const auto& cell : tagged_cells) {
                const amrex::Real xpos =
                    problo[0] + ((cell[0] + 0.5_rt) * dx[0]);
                const amrex::Real ypos =
                    problo[1] + ((cell[1] + 0.5_rt) * dx[1]);
                const amrex::Real zpos =
                    problo[2] + ((cell[2] + 0.5_rt) * dx[2]);
                const bool in_union =
                    ((xpos >= -0.03_rt && xpos <= 0.08_rt) ||
                     (xpos >= 0.02_rt && xpos <= 0.13_rt)) &&
                    ((ypos * ypos) + (zpos * zpos)) <= 0.05_rt * 0.05_rt;
                bool expected_tag = false;
                if (op == "or") {
                    expected_tag = previous_tag || in_union;
                } else if (op == "and") {
                    expected_tag = previous_tag && in_union;
                } else if (op == "and_not") {
                    expected_tag = previous_tag && !in_union;
                } else {
                    expected_tag = previous_tag || !in_union;
                }
                EXPECT_TRUE(expected_tag);
            }
        }
    }

    remove_file(m_afname);
}

TEST_F(ActuatorSectorTest, fixed_epsilon_input)
{
    write_airfoil_file(m_afname);
    initialize_domain();
    populate_actuator_inputs(true, 0.004_rt, false);

    ::kynema_sgf::actuator::ActModel<
        ::kynema_sgf::actuator::ActuatorSector,
        ::kynema_sgf::actuator::ActSrcSector>
        sector(sim(), "R1", 0);
    {
        ::kynema_sgf::actuator::utils::ActParser pp(
            "Actuator.ActuatorSector", "Actuator.R1");
        sector.read_inputs(pp);
    }
    sector.init_actuator_source();

    const auto& meta = sector.meta();
    for (const auto eps : meta.epsilon_profile) {
        EXPECT_NEAR(eps, 0.004_rt, kynema_sgf::constants::TIGHT_TOL);
    }

    remove_file(m_afname);
}

TEST_F(ActuatorSectorTest, epsilon_chord_uses_minimum)
{
    write_airfoil_file(m_afname);
    initialize_domain();
    populate_actuator_inputs(false, 0.0_rt, true, 0.25_rt, 0.004_rt);

    ::kynema_sgf::actuator::ActModel<
        ::kynema_sgf::actuator::ActuatorSector,
        ::kynema_sgf::actuator::ActSrcSector>
        sector(sim(), "R1", 0);
    {
        ::kynema_sgf::actuator::utils::ActParser pp(
            "Actuator.ActuatorSector", "Actuator.R1");
        sector.read_inputs(pp);
    }
    sector.init_actuator_source();

    const auto& meta = sector.meta();
    for (int i = 0; i < static_cast<int>(meta.epsilon_profile.size()); ++i) {
        const amrex::Real expected =
            amrex::max(0.004_rt, 0.25_rt * meta.chord[i]);
        EXPECT_NEAR(
            meta.epsilon_profile[i], expected,
            kynema_sgf::constants::TIGHT_TOL);
    }

    remove_file(m_afname);
}

} // namespace kynema_sgf_tests
