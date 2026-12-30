#ifndef ACT_OPS_H
#define ACT_OPS_H

#include "src/actuator/actuator_types.H"
#include "src/actuator/ActParser.H"
#include "src/actuator/motion/RigidTransform.H"
#include "AMReX_Vector.H"

#include <istream>
#include <optional>
#include <ostream>
#include <string>

namespace kynema_sgf::actuator::ops {

/* Read user inputs from an input file for a given actuator object.
 *
 *  This operator is called within Physics::pre_init_actions() and, therefore,
 *  does not have access to mesh data. Actions that require mesh information for
 *  initialization should be deferred until ops::init_data_structures call.
 */
template <typename ActTrait, typename SrcTrait, typename = void>
struct ReadInputsOp;

/* Perform one-time initialization of the actuator object.
 *
 *  This operator is responsible for allocating memory ensuring that the
 *  actuator instance has been initialized and ready to be used by the Actuator
 *  physics instance. This function is called once during
 *  Actuator::post_init_actions().
 */
template <typename ActTrait, typename SrcTrait, typename = void>
struct InitDataOp;

/* Update the positions of the actuator nodes.
 *
 *  After this call, the actuator grid's vel_pos array contains the updated
 *  position vectors. The Actuator physics-level method coordinates this
 *  actuator-type operation and updates the sampling container.
 */
template <typename ActTrait, typename SrcTrait, typename = void>
struct UpdatePosOp;

/* Update actuator fields from sampled flow data.
 *
 *  ActuatorModel::update_fields() copies sampled velocity and density into the
 *  actuator grid, then dispatches to this actuator-type operation to update
 *  instance data.
 */
template <typename ActTrait, typename SrcTrait, typename = void>
struct UpdateFieldsOp;

/* Update the model motion if it is prescribed (as opposed to being solved) */
template <typename ActTrait, typename SrcTrait, typename = void>
struct PrescribeModelMotionOp
{
    void operator()(typename ActTrait::DataType& /*data*/) {}
};

/* Compute actuator loads. */
template <typename ActTrait, typename SrcTrait, typename = void>
struct ComputeLoadsOp;

/* Loads for the coming step, after PrescribeModelMotionOp and before
 *  AdvanceModelOp
 *
 *  Prescribed motion: loads with the motion of the step. Solved motion:
 *  loads at t^{n+1} for the solver. Default: nothing.
 */
template <typename ActTrait, typename SrcTrait, typename = void>
struct PredictLoadsOp
{
    void operator()(typename ActTrait::DataType& /*data*/) {}
};

/* Advance the actuator model by one CFD time step. */
template <typename ActTrait, typename SrcTrait, typename = void>
struct AdvanceModelOp;

/* Communicate actuator model data to the relevant processes. */
template <typename ActTrait, typename SrcTrait, typename = void>
struct CommunicateModelDataOp
{
    void operator()(typename ActTrait::DataType& /*data*/) {}
};

/* Compute source term for the momentum equation. */
template <typename ActTrait, typename SrcTrait, typename = void>
class ActSrcOp;

template <typename ActTrait, typename SrcTrait, typename = void>
struct ProcessOutputsOp;

/* Return rotor geometries used by actuator-following mesh refinement.
 *
 * The default implementation returns no geometries. Actuator types that
 * support actuator-following refinement specialize this operation.
 */
template <typename ActTrait, typename SrcTrait, typename = void>
struct RefinementGeometryOp
{
    [[nodiscard]] amrex::Vector<ActuatorRefinementGeometry> operator()(
        const typename ActTrait::DataType& /*data*/, amrex::Real /*time*/) const
    {
        return {};
    }
};

/* Return the rigid reference frame for actuator-attached utilities.
 *
 * The default implementation reports that an actuator does not provide a
 * reference frame. Actuator types with a meaningful rigid-body frame
 * specialize this operation.
 */
template <typename ActTrait, typename SrcTrait, typename = void>
struct ReferenceFrameOp
{
    [[nodiscard]] std::optional<motion::RigidTransform> operator()(
        const typename ActTrait::DataType& /*data*/, amrex::Real /*time*/) const
    {
        return std::nullopt;
    }
};

/* Determine the list of processes (MPI ranks) that is expected to be
 *  influenced by this actuator source.
 *
 *  The list of processes determines where sampled fields are gathered and
 *  ensures that all actuator data is properly mapped.
 */
template <typename T>
void determine_influenced_procs(typename T::DataType& /*data*/);

/* During initialization determine the influenced processes and elect a root
 *  process to manage I/O and external solver interfaces for this turbine.
 */
template <typename T>
void determine_root_proc(
    typename T::DataType& /*data*/, amrex::Vector<int>& /*act_proc_count*/);

/* Write restart data not held in fields, with each CFD checkpoint
 *
 *  Called on every rank. Default: nothing. See actuator_restart.H
 */
template <typename T>
void write_checkpoint(typename T::DataType& data, const std::string& chkname);

/* Restart data from before the post-advance load computation (every rank).
 *  Default: nothing.
 */
template <typename T>
void stage_checkpoint(typename T::DataType& data);

/* Load accuracy of a model unless the inputs say otherwise, and whether it
 *  has the mixed level (prescribed actuator kinematics at t^{n+1/2})
 */
template <typename T, typename = void>
struct LoadAccuracyTraits
{
    static constexpr LoadAccuracy default_accuracy = LoadAccuracy::second;
    static constexpr bool has_mixed = false;
};

/* Load history of the model itself (Kynema-FMB: structural loads), in the
 *  load-history file of the actuator (root). Default: nothing; read returns
 *  True.
 */
template <typename T>
void write_model_load_history(typename T::DataType& data, std::ostream& os);

template <typename T>
bool read_model_load_history(typename T::DataType& data, std::istream& is);

} // namespace kynema_sgf::actuator::ops

#include "src/actuator/actuator_opsI.H"

#endif /* ACT_OPS_H */
