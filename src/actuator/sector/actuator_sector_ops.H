#ifndef ACTUATOR_SECTOR_OPS_H
#define ACTUATOR_SECTOR_OPS_H

#include "src/actuator/sector/ActuatorSector.H"
#include "src/actuator/actuator_ops.H"
#include "src/actuator/actuator_utils.H"
#include "src/actuator/load_prediction.H"
#include "src/core/FieldRepo.H"

#include <cstddef>
#include <cmath>
#include <numbers>
#include <string>

namespace ncutils {
class NCGroup;
}

namespace kynema_sgf::actuator::sector {

void build_radial_grid(ActuatorSectorData& meta);

vs::Tensor orientation_matrix_from_normal(const vs::Vector& normal);

vs::Tensor rotation_matrix_from_euler_degrees(const vs::Vector& angles);

vs::Tensor rotation_matrix_from_vector(const vs::Vector& rotation_vector);

vs::Tensor orientation_at_time(
    amrex::Real time,
    const vs::Tensor& initial_orientation,
    const vs::Vector& rotor_angular_velocity);

vs::Vector blade_position(
    amrex::Real radius,
    amrex::Real theta,
    amrex::Real time,
    const vs::Vector& center0,
    const vs::Vector& translation_velocity,
    const vs::Tensor& initial_orientation,
    const vs::Vector& rotor_angular_velocity);

void blade_basis(
    amrex::Real theta,
    const vs::Tensor& orientation,
    vs::Vector& e_r,
    vs::Vector& e_theta,
    vs::Vector& e_normal);

// Velocity sample points on the blades at a time
void update_sample_points(ActuatorSector::DataType& data, amrex::Real time);

// Kinematics and force points for the coming step
void prescribe_motion(ActuatorSector::DataType& data);

// Set the initial placement and prescribed translation of a mounted rotor.
void set_placement(
    ActuatorSector::DataType& data,
    const vs::Vector& center,
    const vs::Vector& rotor_normal,
    const vs::Vector& translation_velocity);

void build_gaussian_table(ActuatorSectorData& meta);

amrex::Real timestep_width(const CFDSim& sim);

// Rotor and body kinematics of the load evaluation, at time tload
void set_load_kinematics(ActuatorSector::DataType& data, amrex::Real tload);

// Force at the swept projection points of blade-section loads
void project_section_loads(
    const ActuatorSectorData& meta, const VecList& loads, VecList& force);

ActuatorRefinementGeometry refinement_geometry(
    const ActuatorSectorData& meta, const std::string& label, amrex::Real time);

void prepare_netcdf_file(
    const std::string& ncfile,
    const ActuatorSectorData& meta,
    const ActInfo& info);

void prepare_netcdf_group(
    const ncutils::NCGroup& parent,
    const std::string& group_name,
    const ActuatorSectorData& meta);

void write_netcdf_group_metadata(
    const ncutils::NCGroup& parent,
    const std::string& group_name,
    const ActuatorSectorData& meta);

void write_netcdf(
    const std::string& ncfile,
    const ActuatorSectorData& meta,
    const ActInfo& info,
    const ActGrid& grid,
    amrex::Real time,
    int time_index);

void write_netcdf_group(
    const ncutils::NCGroup& parent,
    const std::string& group_name,
    const ActuatorSectorData& meta,
    const ActGrid& grid,
    amrex::Real time,
    int time_index,
    std::size_t time_record);

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real gaussian_norm_3d()
{
    const amrex::Real pi = std::numbers::pi_v<amrex::Real>;
    return 1.0_rt / (pi * std::sqrt(pi));
}

} // namespace kynema_sgf::actuator::sector

namespace kynema_sgf::actuator::ops {

template <>
struct LoadAccuracyTraits<ActuatorSector>
{
    static constexpr LoadAccuracy default_accuracy = LoadAccuracy::mixed;
    static constexpr bool has_mixed = true;
};

template <>
struct ReadInputsOp<ActuatorSector, ActSrcSector>
{
    void operator()(ActuatorSector::DataType& data, const utils::ActParser& pp);
};

template <>
struct InitDataOp<ActuatorSector, ActSrcSector>
{
    void operator()(ActuatorSector::DataType& data);
};

template <>
struct RefinementGeometryOp<ActuatorSector, ActSrcSector>
{
    [[nodiscard]] amrex::Vector<ActuatorRefinementGeometry>
    operator()(const ActuatorSector::DataType& data, amrex::Real time) const;
};

template <>
struct ReferenceFrameOp<ActuatorSector, ActSrcSector>
{
    [[nodiscard]] std::optional<motion::RigidTransform>
    operator()(const ActuatorSector::DataType& data, amrex::Real time) const;
};

template <>
struct UpdatePosOp<ActuatorSector, ActSrcSector>
{
    void operator()(ActuatorSector::DataType& data);
};

template <>
struct UpdateFieldsOp<ActuatorSector, ActSrcSector>
{
    void operator()(ActuatorSector::DataType& /*data*/) {}
};

template <>
struct PrescribeModelMotionOp<ActuatorSector, ActSrcSector>
{
    void operator()(ActuatorSector::DataType& data);
};

template <>
struct ComputeLoadsOp<ActuatorSector, ActSrcSector>
{
    // Loads at the time of the sampled fluid velocity, with the rotor and
    // body kinematics at that time
    void operator()(ActuatorSector::DataType& data);

    // Loads with the current load kinematics
    static void evaluate(ActuatorSector::DataType& data);
};

template <>
struct PredictLoadsOp<ActuatorSector, ActSrcSector>
{
    void operator()(ActuatorSector::DataType& data);
};

// Motion is prescribed rather than advanced by a dynamics solver.
template <>
struct AdvanceModelOp<ActuatorSector, ActSrcSector>
{
    void operator()(ActuatorSector::DataType& /*data*/) {}
};

template <>
struct ProcessOutputsOp<ActuatorSector, ActSrcSector>
{
    explicit ProcessOutputsOp(ActuatorSector::DataType& data) : m_data(data) {}
    void read_io_options(const utils::ActParser& pp);
    void prepare_outputs(const std::string& out_dir);
    void write_outputs();

private:
    ActuatorSector::DataType& m_data;
    std::string m_nc_filename;
    int m_out_freq{1};
};

template <>
class ActSrcOp<ActuatorSector, ActSrcSector>
{
private:
    ActuatorSector::DataType& m_data;
    Field& m_act_src;

    DeviceVecList m_pos;
    DeviceVecList m_force;
    DeviceVecList m_epsilon;
    amrex::Gpu::DeviceVector<amrex::Real> m_gaussian_table;

    // History of the blade-section loads (blade frame)
    LoadHistory m_loads;
    VecList m_fluid_load;
    VecList m_fluid_force;

    void copy_to_device();

public:
    explicit ActSrcOp(ActuatorSector::DataType& data)
        : m_data(data)
        , m_act_src(m_data.sim().repo().get_field("actuator_src_term"))
    {}

    void initialize();

    void setup_op() { copy_to_device(); }

    amrex::Vector<LoadHistory*> load_histories() { return {&m_loads}; }

    void
    operator()(int lev, const amrex::MFIter& mfi, const amrex::Geometry& geom);
};

} // namespace kynema_sgf::actuator::ops

#endif /* ACTUATOR_SECTOR_OPS_H */
