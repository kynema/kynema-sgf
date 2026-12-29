#ifndef COUPLEDLINE_H
#define COUPLEDLINE_H

#include "src/actuator/actuator_types.H"
#include "src/actuator/coupled/CoupledPoints.H"

namespace kynema_sgf::actuator {

struct CoupledLineData : public CoupledPoints
{
    // Gaussian smearing factor along the global axes
    vs::Vector eps_inp{vs::Vector::one()};
};

/* Actuator points whose positions and forces come from another module
 *
 *  The other module computes the loads from the velocities sampled here, so
 *  this actuator has no aerodynamic model of its own.
 */
struct CoupledLine : public ActuatorType
{
    using InfoType = ActInfo;
    using GridType = ActGrid;
    using MetaType = CoupledLineData;
    using DataType = ActDataHolder<CoupledLine>;

    static std::string identifier() { return "Coupled"; }
};

} // namespace kynema_sgf::actuator

#endif /* COUPLEDLINE_H */
