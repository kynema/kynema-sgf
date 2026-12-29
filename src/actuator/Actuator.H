#ifndef ACTUATOR_H
#define ACTUATOR_H

#include "src/core/Physics.H"
#include "src/actuator/ActuatorModel.H"

/* Actuator source terms
 *  Actuator source modeling for wind turbines
 */

namespace kynema_sgf {

class Field;

namespace actuator {

class ActuatorModel;
class ActuatorContainer;

/* Actuator line/disk modeling for wind turbines.
 *
 *  This class provides an interface to model wind turbines in a wind farm as
 *  actuator line/disk source terms.
 *
 *  Actuator methods coordinate work across all instances; ActuatorModel
 *  methods such as update_fields() operate on one instance.
 *
 *  See ActuatorModel, ActuatorContainer
 */
class Actuator : public Physics::Register<Actuator>
{
public:
    static std::string identifier() { return "Actuator"; }

    explicit Actuator(CFDSim& /*sim*/);

    ~Actuator() override;

    void
    initialize_fields(int /*level*/, const amrex::Geometry& /*geom*/) override
    {}

    void pre_init_actions() override;

    void post_init_actions() override;

    void post_regrid_actions() override;

    void pre_advance_work() override;

    void post_advance_work() override;

    // Restart data of the actuators that no field holds
    void write_checkpoint(const std::string& chkname) override;

    [[nodiscard]] ActuatorModel& get_act(int index) const
    {
        return *m_actuators.at(index);
    }

    [[nodiscard]] ActuatorModel&
    get_act_bylabel(const std::string& actlabel) const;

    template <typename T>
    T* get_actuator(std::string& key) const;

    // Actuators that exchange data with another module
    [[nodiscard]] std::vector<ActuatorModel*> coupled_actuators() const;

    /* Source term for the initial iterations, from the data that the coupled
     *  actuators received after post_init_actions. Does nothing without them.
     */
    void update_initial_source();

    /* Source term for another iteration of the current step, with the data
     *  that the coupled actuators received since the last one. Forces and
     *  positions of t^{n+1} replace the prediction. Does nothing without them.
     */
    void update_coupled_source();

    // Sample the fluid at the points of the coupled actuators only, at the
    // positions of ``sample_time``. Does nothing without them.
    void sample_coupled_actuators(amrex::Real sample_time);

protected:
    // Total number of actuator components (e.g., turbines) in the flow field
    [[nodiscard]] int num_actuators() const
    {
        return static_cast<int>(m_actuators.size());
    }

    virtual void prepare_outputs();

private:
    void setup_particle_container();

    void update_actuator_and_container_positions(
        amrex::Real sample_time, bool coupled_only = false);

    void sample_fields();

    void update_actuator_data_from_particles(bool coupled_only = false);

    // Samples of the coupled actuators, from their root to all ranks
    void broadcast_coupled_samples();

    void prescribe_actuator_motion();

    void compute_actuator_loads();

    void predict_actuator_loads();

    void advance_actuator_models();

    void communicate_actuator_data();

    // With ``coupled_only``, only the coupled actuators give new data
    void accumulate_actuator_source_terms_for_fluid(bool coupled_only = false);

    void communicate_turbine_io();

    void compute_loads_on_new_procs();

    CFDSim& m_sim;

    Field& m_act_source;

    std::vector<std::unique_ptr<ActuatorModel>> m_actuators;

    std::unique_ptr<ActuatorContainer> m_container;

    // Loads match the current fluid; false after init/restart (first
    // pre_advance_work resamples)
    bool m_loads_current{false};

    // Actuators that entered this rank in the last regrid (no loads yet)
    std::vector<bool> m_new_in_proc;

    // Actuators that some rank joined in the last regrid (all ranks)
    amrex::Vector<int> m_joined;
};

} // namespace actuator
} // namespace kynema_sgf

#endif /* ACTUATOR_H */
