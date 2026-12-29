#ifndef DRONE_OPS_H
#define DRONE_OPS_H

#include "src/actuator/drone/Drone.H"
#include "src/actuator/actuator_ops.H"
#include "src/utilities/io_utils.H"

namespace kynema_sgf::actuator::ops {

template <>
struct LoadAccuracyTraits<Drone>
{
    static constexpr LoadAccuracy default_accuracy = LoadAccuracy::mixed;
    static constexpr bool has_mixed = true;
};

template <>
struct ReadInputsOp<Drone, ActSrcDrone>
{
    void operator()(Drone::DataType& data, const utils::ActParser& pp);
};

template <>
struct InitDataOp<Drone, ActSrcDrone>
{
    void operator()(Drone::DataType& data);
};

template <>
struct UpdatePosOp<Drone, ActSrcDrone>
{
    void operator()(Drone::DataType& data);
};

template <>
struct UpdateFieldsOp<Drone, ActSrcDrone>
{
    void operator()(Drone::DataType& data);
};

template <>
struct PrescribeModelMotionOp<Drone, ActSrcDrone>
{
    void operator()(Drone::DataType& data);
};

template <>
struct ComputeLoadsOp<Drone, ActSrcDrone>
{
    // Loads at the time of the sampled fluid velocity, with the kinematics at
    // that time
    void operator()(Drone::DataType& data);

    // Vehicle force and moment from the rotor loads
    static void total_loads(Drone::DataType& data);
};

template <>
struct PredictLoadsOp<Drone, ActSrcDrone>
{
    void operator()(Drone::DataType& data);
};

// Motion is prescribed rather than advanced by a dynamics solver.
template <>
struct AdvanceModelOp<Drone, ActSrcDrone>
{
    void operator()(Drone::DataType& /*data*/) {}
};

template <>
struct RefinementGeometryOp<Drone, ActSrcDrone>
{
    [[nodiscard]] amrex::Vector<ActuatorRefinementGeometry>
    operator()(const Drone::DataType& data, amrex::Real time) const;
};

template <>
struct ReferenceFrameOp<Drone, ActSrcDrone>
{
    [[nodiscard]] std::optional<motion::RigidTransform>
    operator()(const Drone::DataType& data, amrex::Real time) const;
};

template <>
struct ProcessOutputsOp<Drone, ActSrcDrone>
{
    explicit ProcessOutputsOp(Drone::DataType& data) : m_data(data) {}
    void read_io_options(const utils::ActParser& pp)
    {
        ioutils::query_with_legacy_name(
            pp, "output_interval", "output_frequency", m_output_frequency);
    }
    void prepare_outputs(const std::string& out_dir);
    void write_outputs();

private:
    Drone::DataType& m_data;
    std::string m_nc_filename;
    int m_output_frequency{1};
};

template <>
class ActSrcOp<Drone, ActSrcDrone>
{
public:
    explicit ActSrcOp(Drone::DataType& data) : m_data(data) {}
    void initialize();
    void setup_op();
    // Rotor histories, in rotor order
    amrex::Vector<LoadHistory*> load_histories();
    void
    operator()(int lev, const amrex::MFIter& mfi, const amrex::Geometry& geom);

private:
    Drone::DataType& m_data;
};

} // namespace kynema_sgf::actuator::ops

#endif
