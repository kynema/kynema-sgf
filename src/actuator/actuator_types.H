#ifndef ACTUATOR_TYPES_H
#define ACTUATOR_TYPES_H

#include "src/core/Slice.H"
#include "src/core/vs/vector_space.H"

#include "AMReX_Gpu.H"
#include "AMReX_RealBox.H"

#include <cstdint>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace kynema_sgf {

class CFDSim;

namespace actuator {

/* Abstract representation of an actuator type. */
struct ActuatorType
{};

/* Abstract representation of a source type. */
struct ActSrcType
{};

/* Actuator line representation. */
struct ActSrcLine : ActSrcType
{
    static std::string identifier() { return "Line"; }

    // Flag indicating if this is a line type
    static constexpr bool is_line = true;

    // Flag indicating if this is a disk type
    static constexpr bool is_disk = false;

    // Flag indicating if this is a sector type
    static constexpr bool is_sector = false;
};

/* Acutator disk representation. */
struct ActSrcDisk : ActSrcType
{
    static std::string identifier() { return "Disk"; }

    static constexpr bool is_line = false;
    static constexpr bool is_disk = true;
    static constexpr bool is_sector = false;
};

/* Actuator sector representation.
 *
 *  Sector models sweep blade-section loads through the timestep before
 *  spreading them to the flow.
 */
struct ActSrcSector : ActSrcType
{
    static std::string identifier() { return "Sector"; }

    static constexpr bool is_line = false;
    static constexpr bool is_disk = false;
    static constexpr bool is_sector = true;
};

/* Composite source representation used by a drone containing sector rotors. */
struct ActSrcDrone : ActSrcType
{
    static std::string identifier() { return ""; }

    static constexpr bool is_line = false;
    static constexpr bool is_disk = false;
    static constexpr bool is_sector = false;
};

using RealList = amrex::Vector<amrex::Real>;
using RealSlice = ::kynema_sgf::utils::Slice<amrex::Real>;
using VecList = amrex::Vector<kynema_sgf::vs::Vector>;
using VecSlice = ::kynema_sgf::utils::Slice<kynema_sgf::vs::Vector>;
using TensorList = amrex::Vector<kynema_sgf::vs::Tensor>;
using TensorSlice = ::kynema_sgf::utils::Slice<kynema_sgf::vs::Tensor>;
using DeviceVecList = amrex::Gpu::DeviceVector<kynema_sgf::vs::Vector>;
using DeviceTensorList = amrex::Gpu::DeviceVector<kynema_sgf::vs::Tensor>;

/* Rotor geometry exposed to actuator-following mesh refinement. */
struct ActuatorRefinementGeometry
{
    std::string label;
    vs::Vector center{vs::Vector::zero()};
    vs::Vector normal{vs::Vector::khat()};
    amrex::Real rotor_radius{0.0_rt};
    amrex::Real epsilon_max{0.0_rt};
};

/* Actuator data at each node for an actuator component. */
struct ActGrid
{
    // Position vectors of the actuator forcing points on the grid
    VecList pos;

    // Forcing points at the start of the step. Empty: those given to the
    // source op in the step before.
    VecList pos_old;

    // Force vector at the forcing points
    VecList force;

    // Gaussian smearing parameter
    VecList epsilon;

    // Transformation matrix at the forcing points
    TensorList orientation;

    // Position vectors for the points where velocity is sampled
    VecList vel_pos;

    // Velocity vector at the sampled locations
    VecList vel;

    // Density at the sampled locations
    RealList density;

    // Switch for turning off distance components in Gaussian calculation
    vs::Vector dcoord_flags{1.0_rt, 1.0_rt, 1.0_rt};

    /* Helper method to resize the data arrays defined on the grid */
    void resize(int num_force_pts, int num_vel_pts)
    {
        pos.resize(num_force_pts);
        force.resize(num_force_pts);
        epsilon.resize(num_force_pts);
        orientation.resize(num_force_pts);
        vel_pos.resize(num_vel_pts);
        vel.resize(num_vel_pts);
        density.resize(num_vel_pts);
    }

    /* Convenience function to resize both force/velocity data to same
     * locations
     */
    void resize(int num_pts) { resize(num_pts, num_pts); }
};

/* Slice of actutator data for components (tower, blade, etc) */
struct ComponentView
{
    VecSlice pos;
    VecSlice force;
    VecSlice epsilon;
    TensorSlice orientation;

    VecSlice vel_pos;
    VecSlice vel;
    VecSlice vel_rel;

    RealSlice chord;
};

/* Basic information that is common to all actuator types. */
/* Time accuracy of the actuator loads
 *
 *  first:  loads at t^n (fluid and actuator kinematics at t^n), given as
 *          they are to the fluid and the structure
 *  mixed:  loads from the fluid at t^n and the prescribed actuator
 *          kinematics at t^{n+1/2} (wings, sectors, drones)
 *  second: loads at t^n, extrapolated with those at t^{n-1}: fluid force
 *          at t^{n+1/2}, structure (Kynema-FMB) loads at t^{n+1}
 */
enum class LoadAccuracy : std::uint8_t { first, mixed, second };

LoadAccuracy load_accuracy_from_string(const std::string& name);

std::string to_string(LoadAccuracy accuracy);

struct ActInfo
{
    // Unique string identifier for the actuator body (wing, turbine)
    std::string label;

    // Set of MPI ranks where this actuator source is active
    std::set<int> procs;

    // Bounding box used to determine processes where this turbine has
    // influence
    amrex::RealBox bound_box;

    // Unique integer identifier for the turbine
    int id{-1};

    // Root process where this turbine is active
    int root_proc{-1};

    // Flag indicating whether this is root proc
    bool is_root_proc{false};

    // Flag indicating whether this actuator component is active in the current
    // MPI rank
    bool actuator_in_proc{false};

    // Flag indicating whether this process requires velocities sampled at
    // actuator point
    bool sample_vel_in_proc{false};

    // Time of the sampled fluid (set by Actuator before UpdatePosOp)
    amrex::Real sample_time{0.0_rt};

    // Time accuracy of the loads given to the fluid and the structure
    LoadAccuracy load_accuracy{LoadAccuracy::second};

    // Time of the loads, when it is not the start of the step (loads received
    // from another module)
    std::optional<amrex::Real> load_time;

    // False while a coupled actuator waits for its first loads
    bool has_loads{true};

    ActInfo(std::string label_in, const int id_in)
        : label(std::move(label_in)), id(id_in)
    {}
};

/* Abstract representation of data holder for specific actuator types. */
template <typename ActTrait>
class ActDataHolder
{
private:
    // Instance of the CFD simulation environment
    CFDSim& m_sim;

    // Basic information about this actuator component in relation to the
    // simulation (usually ActInfo)
    typename ActTrait::InfoType m_info;

    // Nodal data on the actuator grid defined for this component (usually
    // ActGrid)
    typename ActTrait::GridType m_grid;

    // Additional data necessary for a given actuator type
    typename ActTrait::MetaType m_meta;

public:
    /* Initialize the data structures */
    ActDataHolder(CFDSim& sim, const std::string& label, const int id)
        : m_sim(sim), m_info(label, id), m_grid(), m_meta()
    {}

    CFDSim& sim() { return m_sim; }
    [[nodiscard]] const CFDSim& sim() const { return m_sim; }

    typename ActTrait::InfoType& info() { return m_info; }
    [[nodiscard]] const typename ActTrait::InfoType& info() const
    {
        return m_info;
    }

    typename ActTrait::GridType& grid() { return m_grid; }
    [[nodiscard]] const typename ActTrait::GridType& grid() const
    {
        return m_grid;
    }

    typename ActTrait::MetaType& meta() { return m_meta; }
    [[nodiscard]] const typename ActTrait::MetaType& meta() const
    {
        return m_meta;
    }
};

} // namespace actuator
} // namespace kynema_sgf

#endif /* ACTUATOR_TYPES_H */
