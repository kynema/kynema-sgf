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

protected:
    // Total number of actuator components (e.g., turbines) in the flow field
    [[nodiscard]] int num_actuators() const
    {
        return static_cast<int>(m_actuators.size());
    }

    virtual void prepare_outputs();

private:
    void setup_particle_container();

    void update_actuator_and_container_positions(amrex::Real sample_time);

    void sample_fields();

    void update_actuator_data_from_particles();

    void prescribe_actuator_motion();

    void compute_actuator_loads();

    void predict_actuator_loads();

    void advance_actuator_models();

    void communicate_actuator_data();

    void accumulate_actuator_source_terms_for_fluid();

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
