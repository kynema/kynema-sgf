#ifndef COUPLING_DATA_H
#define COUPLING_DATA_H

#include <nlohmann/json_fwd.hpp>

namespace kynema_sgf {
class SimTime;
}

namespace kynema_sgf::actuator {
class Actuator;
}

/* JSON messages of the coupled actuators, version 1
 *
 *  SI units, global frame, lists of points as [[x, y, z], ...]. Every message
 *  has "version": 1 and "actuators": [...], one entry per actuator with its
 *  "label". Other keys:
 *
 *  description, sent once: "provider", "units", "frame", "step", "time",
 *    "time_step"; per actuator "num_points"
 *  sampled_fluid, sent: "units", "frame"; per actuator "time", "positions"
 *    (where the fluid was sampled), "velocities", "densities"
 *  receive: per actuator "position_time", "positions", and "force_time",
 *    "forces": the force of the fluid on the actuator [N], at that time and
 *    without prediction. The forces may be left out until the first are
 *    known. Optional "units" and "frame" must be "SI" and "global". A message
 *    may hold some of the actuators only.
 *
 *  Times may repeat (the data replace those of that time) but not go back.
 */
namespace kynema_sgf::actuator::coupling {

// Whether some coupled actuator has no positions yet
bool needs_positions(const Actuator* act);

// Null without coupled actuators (act may be null)
nlohmann::json description(const Actuator* act, const SimTime& time);

// Null without coupled actuators or before the first positions arrive
nlohmann::json sampled_fluid(const Actuator* act);

// Null is ignored; throws std::invalid_argument, with nothing changed, for
// data that do not fit
void receive(const Actuator* act, const nlohmann::json& data);

} // namespace kynema_sgf::actuator::coupling

#endif /* COUPLING_DATA_H */
