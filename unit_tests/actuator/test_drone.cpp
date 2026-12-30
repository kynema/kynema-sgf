#include "src/actuator/drone/Drone.H"
#include "src/actuator/drone/drone_ops.H"
#include "src/actuator/Actuator.H"
#include "src/actuator/ActuatorContainer.H"
#include "src/actuator/ActuatorModel.H"
#include "src/utilities/sampling/MovingPlaneSampler.H"
#include "src/utilities/sampling/MovingVolumeSampler.H"
#include "src/utilities/sampling/Sampling.H"
#include "src/utilities/sampling/VolumeSampler.H"
#include "src/utilities/constants.H"
#include "src/utilities/ncutils/nc_interface.H"
#include "ks_test_utils/MeshTest.H"

#include "gtest/gtest.h"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>

#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace kynema_sgf_tests {
namespace {

using kynema_sgf::actuator::drone::rotor_body_offsets;
using kynema_sgf::actuator::drone::uniform_arm_angles;
constexpr amrex::Real test_tol = kynema_sgf::constants::TIGHT_TOL;

class DroneActuatorTest : public MeshTest
{
protected:
    void populate_parameters() override
    {
        MeshTest::populate_parameters();
        amrex::ParmParse pp_amr("amr");
        pp_amr.add("max_level", max_level());
        pp_amr.add("max_grid_size", 16);
        pp_amr.addarr("n_cell", amrex::Vector<int>{16, 16, 16});

        amrex::ParmParse pp_time("time");
        pp_time.add("fixed_dt", 1.0e-4_rt);

        amrex::ParmParse pp_geom("geometry");
        pp_geom.addarr(
            "prob_lo", amrex::Vector<amrex::Real>{-0.2_rt, -0.2_rt, -0.2_rt});
        pp_geom.addarr(
            "prob_hi", amrex::Vector<amrex::Real>{0.2_rt, 0.2_rt, 0.2_rt});
    }

    [[nodiscard]] virtual int max_level() const { return 0; }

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

    void populate_inputs()
    {
        amrex::ParmParse pp_a("Actuator");
        pp_a.add("labels", std::string("D1"));

        amrex::ParmParse pp_d("Actuator.Drone");
        pp_d.add("num_rotors", 4);
        pp_d.add("arm_length", 0.075_rt);
        pp_d.add("arm_phase_degrees", 45.0_rt);
        pp_d.add("rotor_diameter", 0.05_rt);
        pp_d.add("num_blades", 2);
        pp_d.add("root_radius_fraction", 0.18_rt);
        pp_d.add("epsilon_chord", 0.5_rt);
        pp_d.add("airfoil_table", m_airfoil_file);
        pp_d.add("airfoil_type", std::string("openfast"));
        pp_d.addarr("span_locs", amrex::Vector<amrex::Real>{0.0_rt, 1.0_rt});
        pp_d.addarr("chord", amrex::Vector<amrex::Real>{0.01_rt, 0.006_rt});
        pp_d.addarr("twist", amrex::Vector<amrex::Real>{12.0_rt, 4.0_rt});

        amrex::ParmParse pp_i("Actuator.D1");
        pp_i.add("type", std::string("Drone"));
        pp_i.addarr(
            "arm_length",
            amrex::Vector<amrex::Real>{0.075_rt, 0.075_rt, 0.075_rt, 0.075_rt});
        pp_i.addarr(
            "arm_angles_degrees",
            amrex::Vector<amrex::Real>{0.0_rt, 90.0_rt, 180.0_rt, 270.0_rt});
        pp_i.addarr(
            "center", amrex::Vector<amrex::Real>{0.0_rt, 0.0_rt, 0.0_rt});
        pp_i.addarr(
            "translation_velocity",
            amrex::Vector<amrex::Real>{0.1_rt, -0.2_rt, 0.3_rt});
        pp_i.addarr(
            "rotor_omegas", amrex::Vector<amrex::Real>{
                                2500.0_rt, -2500.0_rt, 2500.0_rt, -2500.0_rt});
        pp_i.addarr(
            "mirror_blades",
            amrex::Vector<std::string>{"false", "true", "false", "true"});

        amrex::ParmParse pp_s("Actuator.ActuatorSector");
        pp_s.add("rotor_diameter", 0.05_rt);
        pp_s.add("num_blades", 2);
        pp_s.add("root_radius_fraction", 0.18_rt);
        pp_s.add("epsilon_chord", 0.5_rt);
        pp_s.add("airfoil_table", m_airfoil_file);
        pp_s.add("airfoil_type", std::string("openfast"));
        pp_s.addarr("span_locs", amrex::Vector<amrex::Real>{0.0_rt, 1.0_rt});
        pp_s.addarr("chord", amrex::Vector<amrex::Real>{0.01_rt, 0.006_rt});
        pp_s.addarr("twist", amrex::Vector<amrex::Real>{12.0_rt, 4.0_rt});

        const amrex::Real offset = 0.075_rt / std::sqrt(2.0_rt);
        const amrex::Vector<amrex::Vector<amrex::Real>> centers{
            {offset, offset, 0.0_rt},
            {-offset, offset, 0.0_rt},
            {-offset, -offset, 0.0_rt},
            {offset, -offset, 0.0_rt}};
        for (int i = 0; i < 4; ++i) {
            amrex::ParmParse pp_r("Actuator.R" + std::to_string(i + 1));
            pp_r.add("omega", (i % 2 == 0) ? 2500.0_rt : -2500.0_rt);
            if (i % 2 != 0) {
                pp_r.addarr(
                    "twist", amrex::Vector<amrex::Real>{-12.0_rt, -4.0_rt});
            }
            pp_r.addarr("center", centers[i]);
            pp_r.addarr(
                "translation_velocity",
                amrex::Vector<amrex::Real>{0.1_rt, -0.2_rt, 0.3_rt});
            pp_r.addarr(
                "rotor_normal",
                amrex::Vector<amrex::Real>{0.0_rt, 0.0_rt, 1.0_rt});
        }
    }

    void write_airfoil() const
    {
        std::ofstream os(m_airfoil_file);
        os << "! test polar\n5 NumAlf\n! Alpha Cl Cd Cm\n! deg - - -\n"
              "-180 0 0.04 0\n-10 -0.5 0.02 0\n0 0 0.01 0\n"
              "10 0.5 0.02 0\n180 0 0.04 0\n";
    }

    const std::string m_airfoil_file{"drone_airfoil.txt"};
};

class DronePhysicsTest : public kynema_sgf::actuator::Actuator
{
public:
    explicit DronePhysicsTest(kynema_sgf::CFDSim& sim) : Actuator(sim) {}

protected:
    void prepare_outputs() override {}
};

class RepartitionDroneMesh : public AmrTestMesh
{
public:
    void move_refinement(const int coarse_cell_shift, const amrex::Real time)
    {
        m_coarse_cell_shift = coarse_cell_shift;
        regrid(0, time);
    }

protected:
    void ErrorEst(
        int lev,
        amrex::TagBoxArray& tags,
        amrex::Real /*time*/,
        int /*ngrow*/) override
    {
        auto refinement_box = Geom(lev).Domain();
        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
            refinement_box.grow(d, -refinement_box.length(d) / 4);
        }
        const int level_shift = m_coarse_cell_shift * (1 << lev);
        refinement_box.shift(1, level_shift);
        refinement_box &= Geom(lev).Domain();
        tags.setVal(amrex::BoxArray(refinement_box), amrex::TagBox::SET);
    }

private:
    int m_coarse_cell_shift{0};
};

class DroneSamplingTest : public DroneActuatorTest
{
protected:
    [[nodiscard]] int max_level() const override { return 2; }

    void populate_parameters() override
    {
        DroneActuatorTest::populate_parameters();
        amrex::ParmParse pp_amr("amr");
        pp_amr.add("max_grid_size", 4);
        pp_amr.add("blocking_factor", 1);
    }

    void create_mesh_instance() override
    {
        MeshTest::create_mesh_instance<RepartitionDroneMesh>();
    }
};

class SamplingCapture : public kynema_sgf::sampling::Sampling
{
public:
    SamplingCapture(kynema_sgf::CFDSim& sim, const std::string& label)
        : Sampling(sim, label)
    {}

    std::vector<amrex::Real> values;

protected:
    void process_output() override
    {
#ifdef KYNEMA_SGF_USE_NETCDF
        Sampling::process_output();
#endif
        values.assign(num_total_particles() * var_names().size(), 0.0_rt);
        sampling_container().populate_buffer(values);
    }
};

void initialize_solid_body_rotation(kynema_sgf::Field& velocity)
{
    const auto& mesh = velocity.repo().mesh();
    const int nlevels = velocity.repo().num_active_levels();

    for (int lev = 0; lev < nlevels; ++lev) {
        const auto dx = mesh.Geom(lev).CellSizeArray();
        const auto problo = mesh.Geom(lev).ProbLoArray();
        const auto arrays = velocity(lev).arrays();
        amrex::ParallelFor(
            velocity(lev), velocity.num_grow(),
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                const amrex::Real x = problo[0] + ((i + 0.5_rt) * dx[0]);
                const amrex::Real y = problo[1] + ((j + 0.5_rt) * dx[1]);
                arrays[nbx](i, j, k, 0) = 10.0_rt - y;
                arrays[nbx](i, j, k, 1) = 20.0_rt + x;
                arrays[nbx](i, j, k, 2) = 30.0_rt;
            });
    }
    amrex::Gpu::streamSynchronize();
}

TEST(DroneGeometry, plus_layout)
{
    const auto angles = uniform_arm_angles(4, 0.0_rt);
    const auto offsets =
        rotor_body_offsets({2.0_rt, 2.0_rt, 2.0_rt, 2.0_rt}, angles);

    ASSERT_EQ(offsets.size(), 4U);
    EXPECT_NEAR(offsets[0].x(), 2.0_rt, test_tol);
    EXPECT_NEAR(offsets[0].y(), 0.0_rt, test_tol);
    EXPECT_NEAR(offsets[1].x(), 0.0_rt, test_tol);
    EXPECT_NEAR(offsets[1].y(), 2.0_rt, test_tol);
    EXPECT_NEAR(offsets[2].x(), -2.0_rt, test_tol);
    EXPECT_NEAR(offsets[3].y(), -2.0_rt, test_tol);
}

TEST(DroneGeometry, unequal_irregular_arms)
{
    const kynema_sgf::actuator::RealList lengths{1.0_rt, 2.0_rt, 3.0_rt};
    const kynema_sgf::actuator::RealList angles{0.0_rt, 90.0_rt, 225.0_rt};
    const auto offsets = rotor_body_offsets(lengths, angles);

    EXPECT_NEAR(offsets[0].x(), 1.0_rt, test_tol);
    EXPECT_NEAR(offsets[1].y(), 2.0_rt, test_tol);
    EXPECT_NEAR(offsets[2].x(), -3.0_rt / std::sqrt(2.0_rt), test_tol);
    EXPECT_NEAR(offsets[2].y(), -3.0_rt / std::sqrt(2.0_rt), test_tol);
}

TEST(DroneGeometry, body_orientation_defaults_to_identity)
{
    const auto rotation = kynema_sgf::actuator::drone::body_rotation(
        kynema_sgf::vs::Vector::zero());
    const auto value =
        rotation & kynema_sgf::vs::Vector{1.0_rt, 2.0_rt, 3.0_rt};
    EXPECT_NEAR(value.x(), 1.0_rt, test_tol);
    EXPECT_NEAR(value.y(), 2.0_rt, test_tol);
    EXPECT_NEAR(value.z(), 3.0_rt, test_tol);
}

TEST_F(DroneActuatorTest, composite_lifecycle)
{
    write_airfoil();
    initialize_domain();
    populate_inputs();

    DronePhysicsTest actuator(sim());
    actuator.pre_init_actions();
    auto* drone = dynamic_cast<kynema_sgf::actuator::ActModel<
        kynema_sgf::actuator::Drone, kynema_sgf::actuator::ActSrcDrone>*>(
        &actuator.get_act(0));
    ASSERT_NE(drone, nullptr);
    ASSERT_EQ(drone->meta().rotors.size(), 4U);
    EXPECT_NEAR(
        drone->meta().rotors[0]->data.meta().center.x(),
        0.075_rt / std::sqrt(2.0_rt), test_tol);
    EXPECT_NEAR(
        drone->meta().rotors[0]->data.meta().center.y(),
        0.075_rt / std::sqrt(2.0_rt), test_tol);

    const auto refinement_at_zero = drone->refinement_geometries(0.0_rt);
    const auto refinement_at_one = drone->refinement_geometries(1.0_rt);
    const auto frame_at_zero = drone->reference_frame(0.0_rt);
    const auto frame_at_one = drone->reference_frame(1.0_rt);
    if (!frame_at_zero.has_value() || !frame_at_one.has_value()) {
        ADD_FAILURE() << "Drone reference frames are unavailable";
        return;
    }
    const auto& frame_zero = *frame_at_zero;
    const auto& frame_one = *frame_at_one;
    EXPECT_NEAR(frame_zero.position.x(), 0.0_rt, test_tol);
    EXPECT_NEAR(frame_one.position.x(), 0.1_rt, test_tol);
    EXPECT_NEAR(frame_one.position.y(), -0.2_rt, test_tol);
    EXPECT_NEAR(frame_one.position.z(), 0.3_rt, test_tol);
    ASSERT_EQ(refinement_at_zero.size(), 4U);
    ASSERT_EQ(refinement_at_one.size(), 4U);
    for (int i = 0; i < 4; ++i) {
        EXPECT_EQ(refinement_at_zero[i].label, "D1.R" + std::to_string(i + 1));
        EXPECT_NEAR(refinement_at_zero[i].rotor_radius, 0.025_rt, test_tol);
        EXPECT_NEAR(refinement_at_zero[i].epsilon_max, 0.005_rt, test_tol);
        EXPECT_NEAR(refinement_at_zero[i].normal.x(), 0.0_rt, test_tol);
        EXPECT_NEAR(refinement_at_zero[i].normal.y(), 0.0_rt, test_tol);
        EXPECT_NEAR(refinement_at_zero[i].normal.z(), 1.0_rt, test_tol);
        EXPECT_NEAR(
            refinement_at_one[i].center.x() - refinement_at_zero[i].center.x(),
            0.1_rt, test_tol);
        EXPECT_NEAR(
            refinement_at_one[i].center.y() - refinement_at_zero[i].center.y(),
            -0.2_rt, test_tol);
        EXPECT_NEAR(
            refinement_at_one[i].center.z() - refinement_at_zero[i].center.z(),
            0.3_rt, test_tol);
    }

    actuator.post_init_actions();
    actuator.pre_advance_work();

    remove(m_airfoil_file.c_str());
}

// Mixed load accuracy unless asked; the global input, then the label, and
// the rotors follow the drone
TEST_F(DroneActuatorTest, load_accuracy_is_mixed_unless_asked)
{
    using kynema_sgf::actuator::LoadAccuracy;
    write_airfoil();
    initialize_domain();
    populate_inputs();
    const auto accuracies = [this]() {
        DronePhysicsTest actuator(sim());
        actuator.pre_init_actions();
        actuator.post_init_actions();
        auto& drone = dynamic_cast<kynema_sgf::actuator::ActModel<
            kynema_sgf::actuator::Drone, kynema_sgf::actuator::ActSrcDrone>&>(
            actuator.get_act(0));
        std::vector<LoadAccuracy> levels{drone.info().load_accuracy};
        for (const auto& rotor : drone.meta().rotors) {
            levels.push_back(rotor->data.info().load_accuracy);
        }
        return levels;
    };
    for (const auto level : accuracies()) {
        EXPECT_EQ(level, LoadAccuracy::mixed);
    }
    {
        amrex::ParmParse pp("Actuator");
        pp.add("load_accuracy", std::string("second"));
    }
    for (const auto level : accuracies()) {
        EXPECT_EQ(level, LoadAccuracy::second);
    }
    {
        amrex::ParmParse pp("Actuator.D1");
        pp.add("load_accuracy", std::string("first"));
    }
    for (const auto level : accuracies()) {
        EXPECT_EQ(level, LoadAccuracy::first);
    }
}

TEST_F(DroneActuatorTest, actuator_attached_plane)
{
    write_airfoil();
    initialize_domain();
    populate_inputs();

    amrex::ParmParse pp_drone("Actuator.D1");
    pp_drone.addarr(
        "body_orientation_degrees",
        amrex::Vector<amrex::Real>{10.0_rt, 20.0_rt, 30.0_rt});

    auto& physics = sim().physics_manager().create("Actuator", sim());
    auto& actuator = dynamic_cast<kynema_sgf::actuator::Actuator&>(physics);
    actuator.pre_init_actions();
    const auto& model = actuator.get_act_bylabel("D1");
    const auto frame = model.reference_frame(0.0_rt);
    if (!frame.has_value()) {
        ADD_FAILURE() << "Drone reference frame is unavailable";
        return;
    }

    amrex::ParmParse pp_plane("drone_plane");
    pp_plane.add("actuator_label", std::string("D1"));
    pp_plane.addarr(
        "origin", amrex::Vector<amrex::Real>{-0.01_rt, 0.02_rt, 0.0_rt});
    pp_plane.addarr(
        "axis1", amrex::Vector<amrex::Real>{0.04_rt, 0.0_rt, 0.0_rt});
    pp_plane.addarr(
        "axis2", amrex::Vector<amrex::Real>{0.0_rt, 0.0_rt, 0.06_rt});
    pp_plane.addarr("num_points", amrex::Vector<int>{2, 3});
    pp_plane.addarr("offsets", amrex::Vector<amrex::Real>{-0.01_rt, 0.02_rt});
    pp_plane.addarr(
        "offset_vector", amrex::Vector<amrex::Real>{0.0_rt, -1.0_rt, 0.0_rt});

    kynema_sgf::sampling::MovingPlaneSampler plane(sim());
    plane.initialize("drone_plane");
    kynema_sgf::sampling::SampleLocType locations;
    plane.sampling_locations(locations);
    ASSERT_EQ(locations.locations().size(), 12U);

    const auto local_first = kynema_sgf::vs::Vector{0.01_rt, 0.02_rt, 0.03_rt} -
                             (0.02_rt * kynema_sgf::vs::Vector::ihat()) -
                             (0.03_rt * kynema_sgf::vs::Vector::khat()) +
                             (0.01_rt * kynema_sgf::vs::Vector::jhat());
    const auto expected_first = frame->apply_point(local_first);
    EXPECT_NEAR(locations.locations()[0][0], expected_first.x(), test_tol);
    EXPECT_NEAR(locations.locations()[0][1], expected_first.y(), test_tol);
    EXPECT_NEAR(locations.locations()[0][2], expected_first.z(), test_tol);

    remove(m_airfoil_file.c_str());
}

TEST_F(DroneActuatorTest, actuator_attached_volume)
{
    write_airfoil();
    initialize_domain();
    populate_inputs();

    amrex::ParmParse pp_drone("Actuator.D1");
    pp_drone.addarr(
        "body_orientation_degrees",
        amrex::Vector<amrex::Real>{10.0_rt, 20.0_rt, 30.0_rt});

    auto& physics = sim().physics_manager().create("Actuator", sim());
    auto& actuator = dynamic_cast<kynema_sgf::actuator::Actuator&>(physics);
    actuator.pre_init_actions();
    const auto frame = actuator.get_act_bylabel("D1").reference_frame(0.0_rt);
    if (!frame.has_value()) {
        ADD_FAILURE() << "Drone reference frame is unavailable";
        return;
    }

    const amrex::Vector<amrex::Real> local_lo{-0.02_rt, -0.03_rt, -0.01_rt};
    const amrex::Vector<amrex::Real> local_hi{0.02_rt, 0.03_rt, 0.01_rt};
    const amrex::Vector<int> num_points{3, 3, 2};
    amrex::ParmParse pp_volume("drone_volume");
    pp_volume.add("actuator_label", std::string("D1"));
    pp_volume.addarr("lo", local_lo);
    pp_volume.addarr("hi", local_hi);
    pp_volume.addarr("num_points", num_points);

    kynema_sgf::sampling::MovingVolumeSampler volume(sim());
    volume.initialize("drone_volume");
    kynema_sgf::sampling::SampleLocType locations;
    volume.sampling_locations(locations);
    ASSERT_EQ(locations.locations().size(), 18U);

    const auto check_locations = [&](const auto& sampled,
                                     const auto& rigid_frame) {
        int idx = 0;
        for (int k = 0; k < num_points[2]; ++k) {
            for (int j = 0; j < num_points[1]; ++j) {
                for (int i = 0; i < num_points[0]; ++i) {
                    const kynema_sgf::vs::Vector local{
                        local_lo[0] +
                            ((local_hi[0] - local_lo[0]) * i / num_points[0]),
                        local_lo[1] +
                            ((local_hi[1] - local_lo[1]) * j / num_points[1]),
                        local_lo[2] +
                            ((local_hi[2] - local_lo[2]) * k / num_points[2])};
                    const auto expected = rigid_frame.apply_point(local);
                    EXPECT_EQ(sampled.ids()[idx], idx);
                    EXPECT_NEAR(
                        sampled.locations()[idx][0], expected.x(), test_tol);
                    EXPECT_NEAR(
                        sampled.locations()[idx][1], expected.y(), test_tol);
                    EXPECT_NEAR(
                        sampled.locations()[idx][2], expected.z(), test_tol);
                    ++idx;
                }
            }
        }
    };
    check_locations(locations, *frame);

    sim().time().delta_t() = 0.01_rt;
    sim().time().advance_time();
    EXPECT_TRUE(volume.update_sampling_locations());
    kynema_sgf::sampling::SampleLocType updated_locations;
    volume.sampling_locations(updated_locations);
    const auto updated_frame =
        actuator.get_act_bylabel("D1").reference_frame(sim().time().new_time());
    if (!updated_frame.has_value()) {
        ADD_FAILURE() << "Updated drone reference frame is unavailable";
        return;
    }
    check_locations(updated_locations, *updated_frame);

    remove(m_airfoil_file.c_str());
}

TEST_F(DroneSamplingTest, moving_samplers_after_mesh_repartition)
{
    write_airfoil();
    initialize_domain();
    populate_inputs();

    amrex::ParmParse pp_drone("Actuator.D1");
    pp_drone.addarr(
        "body_orientation_degrees",
        amrex::Vector<amrex::Real>{10.0_rt, 20.0_rt, 30.0_rt});

    auto& physics = sim().physics_manager().create("Actuator", sim());
    auto& actuator = dynamic_cast<kynema_sgf::actuator::Actuator&>(physics);
    actuator.pre_init_actions();

    amrex::ParmParse pp_sampling("sampling_test");
    pp_sampling.add("output_interval", 1);
#ifdef KYNEMA_SGF_USE_NETCDF
    pp_sampling.add("output_format", std::string("netcdf"));
#endif
    pp_sampling.addarr(
        "labels", amrex::Vector<std::string>{
                      "moving_volume", "moving_plane", "static_volume"});
    pp_sampling.addarr("fields", amrex::Vector<std::string>{"velocity"});
    pp_sampling.addarr(
        "derived_fields", amrex::Vector<std::string>{"q_criterion"});

    amrex::ParmParse pp_volume("sampling_test.moving_volume");
    pp_volume.add("type", std::string("MovingVolumeSampler"));
    pp_volume.add("actuator_label", std::string("D1"));
    pp_volume.addarr(
        "lo", amrex::Vector<amrex::Real>{-0.04_rt, -0.04_rt, -0.02_rt});
    pp_volume.addarr(
        "hi", amrex::Vector<amrex::Real>{0.04_rt, 0.04_rt, 0.02_rt});
    pp_volume.addarr("num_points", amrex::Vector<int>{33, 32, 31});

    amrex::ParmParse pp_plane("sampling_test.moving_plane");
    pp_plane.add("type", std::string("MovingPlaneSampler"));
    pp_plane.add("actuator_label", std::string("D1"));
    pp_plane.addarr(
        "origin", amrex::Vector<amrex::Real>{-0.04_rt, -0.04_rt, 0.01_rt});
    pp_plane.addarr(
        "axis1", amrex::Vector<amrex::Real>{0.08_rt, 0.0_rt, 0.0_rt});
    pp_plane.addarr(
        "axis2", amrex::Vector<amrex::Real>{0.0_rt, 0.08_rt, 0.0_rt});
    pp_plane.addarr("num_points", amrex::Vector<int>{33, 32});

    amrex::ParmParse pp_static_volume("sampling_test.static_volume");
    pp_static_volume.add("type", std::string("VolumeSampler"));
    pp_static_volume.addarr(
        "lo", amrex::Vector<amrex::Real>{-0.18_rt, -0.18_rt, -0.18_rt});
    pp_static_volume.addarr(
        "hi", amrex::Vector<amrex::Real>{0.18_rt, 0.18_rt, 0.18_rt});
    pp_static_volume.addarr("num_points", amrex::Vector<int>{24, 38, 23});

#ifdef KYNEMA_SGF_USE_NETCDF
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::filesystem::create_directories("post_processing");
    }
    amrex::ParallelDescriptor::Barrier();
#endif

    SamplingCapture sampling(sim(), "sampling_test");
    sampling.initialize();

    const auto check_output = [&]() {
        if (!amrex::ParallelDescriptor::IOProcessor()) {
            return;
        }

        kynema_sgf::sampling::MovingVolumeSampler volume_reference(sim());
        volume_reference.initialize("sampling_test.moving_volume");
        volume_reference.update_sampling_locations();
        kynema_sgf::sampling::SampleLocType volume_locations;
        volume_reference.sampling_locations(volume_locations);

        kynema_sgf::sampling::MovingPlaneSampler plane_reference(sim());
        plane_reference.initialize("sampling_test.moving_plane");
        plane_reference.update_sampling_locations();
        kynema_sgf::sampling::SampleLocType plane_locations;
        plane_reference.sampling_locations(plane_locations);

        kynema_sgf::sampling::VolumeSampler static_volume_reference(sim());
        static_volume_reference.initialize("sampling_test.static_volume");
        kynema_sgf::sampling::SampleLocType static_volume_locations;
        static_volume_reference.sampling_locations(static_volume_locations);

        const auto nvolume = volume_reference.num_points();
        const auto nplane = plane_reference.num_points();
        const auto nstatic = static_volume_reference.num_points();
        const auto ntotal = nvolume + nplane + nstatic;
        ASSERT_EQ(sampling.values.size(), static_cast<size_t>(4 * ntotal));
        constexpr amrex::Real tol =
            std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt;
        const auto check_samples = [&](const auto& points,
                                       const amrex::Long offset) {
            for (amrex::Long ip = 0; ip < points.size(); ++ip) {
                EXPECT_NEAR(
                    sampling.values[offset + ip], 10.0_rt - points[ip][1], tol);
                EXPECT_NEAR(
                    sampling.values[ntotal + offset + ip],
                    20.0_rt + points[ip][0], tol);
                EXPECT_NEAR(
                    sampling.values[(2 * ntotal) + offset + ip], 30.0_rt, tol);
                EXPECT_NEAR(
                    sampling.values[(3 * ntotal) + offset + ip], 1.0_rt, tol);
            }
        };
        check_samples(volume_locations.locations(), 0);
        check_samples(plane_locations.locations(), nvolume);
        check_samples(static_volume_locations.locations(), nvolume + nplane);

#ifdef KYNEMA_SGF_USE_NETCDF
        auto ncf =
            ncutils::NCFile::open("post_processing/sampling_test00000.nc");
        const auto static_group = ncf.group("static_volume");
        const auto nt = ncf.dim("num_time_steps").len();
        ASSERT_GT(nt, 0U);
        std::vector<amrex::Real> static_q(static_cast<size_t>(nstatic), 0.0_rt);
        static_group.var("q_criterion")
            .get(static_q.data(), {nt - 1, 0}, {1, static_q.size()});
        for (const auto value : static_q) {
            EXPECT_NEAR(value, 1.0_rt, tol);
        }
        ncf.close();
#endif
    };

    using SamplingParticle =
        kynema_sgf::sampling::SamplingContainer::ParticleType;
    const amrex::Long next_id_before = SamplingParticle::NextID();

    sim().time().delta_t() = 0.01_rt;
    sim().time().advance_time();
    initialize_solid_body_rotation(sim().repo().get_field("velocity"));
    sampling.output_actions();
    check_output();

    amrex::Long rebuilt_particles =
        SamplingParticle::NextID() - next_id_before - 1;
    amrex::ParallelDescriptor::ReduceLongSum(rebuilt_particles);
    EXPECT_EQ(rebuilt_particles, sampling.num_total_particles());

    for (int istep = 0; istep < 3; ++istep) {
        sim().time().advance_time();
        mesh<RepartitionDroneMesh>()->move_refinement(
            (istep % 3) - 1, sim().time().new_time());
        initialize_solid_body_rotation(sim().repo().get_field("velocity"));
        sampling.post_regrid_actions();
        sampling.output_actions();
        check_output();
    }

    remove(m_airfoil_file.c_str());
#ifdef KYNEMA_SGF_USE_NETCDF
    if (amrex::ParallelDescriptor::IOProcessor()) {
        remove("post_processing/sampling_test00000.nc");
    }
#endif
}

TEST_F(DroneActuatorTest, matches_equivalent_standalone_sectors)
{
    namespace act = kynema_sgf::actuator;
    constexpr amrex::Real tol = kynema_sgf::constants::TIGHT_TOL;

    write_airfoil();
    initialize_domain();
    populate_inputs();

    act::ActModel<act::Drone, act::ActSrcDrone> drone(sim(), "D1", 0);
    drone.read_inputs(act::utils::ActParser("Actuator.Drone", "Actuator.D1"));
    drone.init_actuator_source();
    ASSERT_EQ(drone.meta().rotors.size(), 4U);

    for (int i = 0; i < 4; ++i) {
        const std::string label = "R" + std::to_string(i + 1);
        act::ActModel<act::ActuatorSector, act::ActSrcSector> sector(
            sim(), label, i);
        sector.read_inputs(
            act::utils::ActParser(
                "Actuator.ActuatorSector", "Actuator." + label));
        sector.init_actuator_source();

        const auto& drone_data = drone.meta().rotors[i]->data;
        const auto& drone_meta = drone_data.meta();
        const auto& sector_meta = sector.meta();
        const auto& drone_grid = drone_data.grid();
        const auto& sector_grid = sector.grid();

        EXPECT_EQ(drone_meta.num_blades, sector_meta.num_blades);
        EXPECT_NEAR(drone_meta.rotor_diameter, sector_meta.rotor_diameter, tol);
        EXPECT_NEAR(drone_meta.rotor_radius, sector_meta.rotor_radius, tol);
        EXPECT_NEAR(drone_meta.root_radius, sector_meta.root_radius, tol);
        EXPECT_NEAR(drone_meta.omega, sector_meta.omega, tol);

        for (int n = 0; n < AMREX_SPACEDIM; ++n) {
            EXPECT_NEAR(drone_meta.center[n], sector_meta.center[n], tol);
            EXPECT_NEAR(
                drone_meta.translation_velocity[n],
                sector_meta.translation_velocity[n], tol);
            EXPECT_NEAR(
                drone_meta.rotor_normal[n], sector_meta.rotor_normal[n], tol);
        }

        ASSERT_EQ(drone_meta.radius.size(), sector_meta.radius.size());
        EXPECT_EQ(drone_meta.dr.size(), sector_meta.dr.size());
        EXPECT_EQ(drone_meta.chord.size(), sector_meta.chord.size());
        EXPECT_EQ(drone_meta.twist.size(), sector_meta.twist.size());
        EXPECT_EQ(
            drone_meta.epsilon_profile.size(),
            sector_meta.epsilon_profile.size());
        EXPECT_EQ(drone_meta.theta_counts, sector_meta.theta_counts);
        for (int j = 0; j < static_cast<int>(drone_meta.radius.size()); ++j) {
            EXPECT_NEAR(drone_meta.radius[j], sector_meta.radius[j], tol);
            EXPECT_NEAR(drone_meta.dr[j], sector_meta.dr[j], tol);
            EXPECT_NEAR(drone_meta.chord[j], sector_meta.chord[j], tol);
            EXPECT_NEAR(drone_meta.twist[j], sector_meta.twist[j], tol);
            EXPECT_NEAR(
                drone_meta.epsilon_profile[j], sector_meta.epsilon_profile[j],
                tol);
        }

        EXPECT_EQ(drone_grid.pos.size(), sector_grid.pos.size());
        EXPECT_EQ(drone_grid.force.size(), sector_grid.force.size());
        EXPECT_EQ(drone_grid.epsilon.size(), sector_grid.epsilon.size());
        ASSERT_EQ(drone_grid.vel_pos.size(), sector_grid.vel_pos.size());
        EXPECT_EQ(drone_grid.vel.size(), sector_grid.vel.size());
        EXPECT_EQ(drone_grid.density.size(), sector_grid.density.size());
        for (int j = 0; j < static_cast<int>(drone_grid.vel_pos.size()); ++j) {
            for (int n = 0; n < AMREX_SPACEDIM; ++n) {
                EXPECT_NEAR(
                    drone_grid.vel_pos[j][n], sector_grid.vel_pos[j][n], tol);
            }
        }
    }

    remove(m_airfoil_file.c_str());
}

TEST_F(
    DroneActuatorTest, counter_rotating_rotors_have_same_axial_force_direction)
{
    namespace act = kynema_sgf::actuator;

    write_airfoil();
    initialize_domain();
    populate_inputs();

    act::ActModel<act::Drone, act::ActSrcDrone> drone(sim(), "D1", 0);
    drone.read_inputs(act::utils::ActParser("Actuator.Drone", "Actuator.D1"));
    drone.init_actuator_source();
    ASSERT_EQ(drone.meta().rotors.size(), 4U);

    sim().time().delta_t() = 0.001_rt;
    sim().time().advance_time();
    drone.prescribe_model_motion();
    const auto tmid = sim().time().current_time() +
                      (0.5_rt * act::sector::timestep_width(sim()));
    const auto body_center = drone.meta().body_motion->position(tmid);
    for (int n = 0; n < AMREX_SPACEDIM; ++n) {
        EXPECT_NEAR(drone.meta().center[n], body_center[n], test_tol);
    }

    amrex::Real reference_force_normal = 0.0_rt;
    for (int i = 0; i < 4; ++i) {
        auto& rotor_data = drone.meta().rotors[i]->data;
        act::ops::ComputeLoadsOp<act::ActuatorSector, act::ActSrcSector>()(
            rotor_data);
        const auto& rotor_meta = rotor_data.meta();
        EXPECT_NEAR(
            rotor_meta.azimuth,
            rotor_meta.rotor_motion->azimuth(rotor_meta.rotor_index, tmid),
            test_tol);
        const amrex::Real force_normal =
            rotor_meta.integrated_force & rotor_meta.rotor_normal;
        ASSERT_NE(force_normal, 0.0_rt);
        if (i == 0) {
            reference_force_normal = force_normal;
        } else {
            EXPECT_GT(force_normal * reference_force_normal, 0.0_rt);
        }
    }

    drone.compute_loads();
    auto expected_force = kynema_sgf::vs::Vector::zero();
    auto expected_moment = kynema_sgf::vs::Vector::zero();
    for (const auto& rotor : drone.meta().rotors) {
        const auto& meta = rotor->data.meta();
        expected_force = expected_force - meta.integrated_force;
        expected_moment = expected_moment - meta.integrated_moment -
                          ((meta.center - body_center) ^ meta.integrated_force);
    }
    for (int n = 0; n < AMREX_SPACEDIM; ++n) {
        EXPECT_NEAR(drone.meta().total_force[n], expected_force[n], test_tol);
        EXPECT_NEAR(drone.meta().total_moment[n], expected_moment[n], test_tol);
    }

    remove(m_airfoil_file.c_str());
}

#ifdef KYNEMA_SGF_USE_NETCDF
TEST_F(DroneActuatorTest, writes_rotors_as_nested_netcdf_groups)
{
    namespace act = kynema_sgf::actuator;

    write_airfoil();
    initialize_domain();
    populate_inputs();

    act::ActModel<act::Drone, act::ActSrcDrone> drone(sim(), "D1", 0);
    drone.read_inputs(act::utils::ActParser("Actuator.Drone", "Actuator.D1"));
    drone.init_actuator_source();
    drone.prepare_outputs(".");
    drone.write_outputs();

    auto ncf = ncutils::NCFile::open("D1.nc");
    EXPECT_EQ(ncf.dim("num_time_steps").len(), 1U);
    ASSERT_TRUE(ncf.has_group("D1"));
    auto drone_group = ncf.group("D1");
    EXPECT_TRUE(drone_group.has_var("force"));
    EXPECT_TRUE(drone_group.has_var("moment"));
    for (int i = 0; i < 4; ++i) {
        const std::string rotor_name = "R" + std::to_string(i + 1);
        ASSERT_TRUE(drone_group.has_group(rotor_name));
        auto rotor_group = drone_group.group(rotor_name);
        EXPECT_TRUE(rotor_group.has_var("thrust"));
        EXPECT_TRUE(rotor_group.has_var("torque"));
        EXPECT_TRUE(rotor_group.has_var("blade_force"));
        EXPECT_TRUE(rotor_group.has_var("aoa"));
        EXPECT_EQ(rotor_group.var("time").shape().front(), 1U);
    }
    ncf.close();

    EXPECT_FALSE(std::filesystem::exists("D1.R1.nc"));
    remove("D1.nc");
    remove(m_airfoil_file.c_str());
}
#endif

} // namespace
} // namespace kynema_sgf_tests
