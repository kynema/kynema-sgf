#ifndef COUPLEDPOINTS_H
#define COUPLEDPOINTS_H

#include <limits>

#include "src/actuator/actuator_types.H"
#include "src/actuator/load_prediction.H"
#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace kynema_sgf::actuator {

/* Actuator points owned by another module of a coupled simulation
 *
 *  The other module gives the positions and forces, each with its time; this
 *  module gives back the fluid velocity and density at the points. All data
 *  are the same on every rank. See coupling_data.H for the messages.
 */
struct CoupledPoints
{
    int num_pts{0};

    // Reference density: the source term is a force per unit density
    amrex::Real density{1.0_rt};

    // Received: the last two positions
    LoadHistory positions;

    // Received: the latest force of the fluid on the actuator [N]. The source
    // op keeps the forces of the steps before.
    VecList force;
    amrex::Real force_time{std::numeric_limits<amrex::Real>::lowest()};
    bool has_force{false};

    // Sent: the fluid at the points
    VecList sample_pos;
    VecList sample_vel;
    RealList sample_density;
    amrex::Real sample_time{0.0_rt};
    bool has_sample{false};

    [[nodiscard]] bool has_positions() const
    {
        return !positions.force_n().empty();
    }

    // Positions at a time, linear in time from the last two; constant with one
    void positions_at(const amrex::Real time, VecList& out) const
    {
        positions.extrapolate(1.0_rt, time - positions.time_n(), out);
    }
};

} // namespace kynema_sgf::actuator

#endif /* COUPLEDPOINTS_H */
