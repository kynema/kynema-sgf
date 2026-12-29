#ifndef MODULEINTERFACE_H
#define MODULEINTERFACE_H

#include <cstddef>
#include <string>
#include <vector>
#ifdef KYNEMA_SGF_USE_TIOGA
#include <memory>
#endif

#include <nlohmann/json_fwd.hpp>

#include "src/incflo.H"
#include "AMReX_ccse-mpi.H"

#ifdef KYNEMA_SGF_USE_TIOGA
namespace TIOGA {
class tioga;
}
#endif

namespace kynema_sgf {

using namespace amrex::mpidatatypes;

#ifdef KYNEMA_SGF_USE_TIOGA
class SGFTiogaIface;
#endif

namespace actuator {
class Actuator;
}

/* Kynema-SGF as a module of a coupled simulation.
 *
 *  Wraps incflo with the timestep lifecycle shared by the Kynema modules, so
 *  that an external driver only has to forward calls. It does not depend on
 *  driver headers. Expected order of calls:
 *
 *  - initialize_runtime(), once per process, before constructing an instance
 *  - initialize_mesh(), then prepare() after any initial overset exchange
 *  - every timestep, for each nonlinear iteration: set_inputs(),
 *    predict_inputs(), [overset connectivity], prepare_solution_exchange(),
 *    [overset exchange], reset_states() (retries only), advance_states(),
 *    calculate_outputs()
 *  - finalize_time_step(), once per timestep
 *  - finalize_runtime(), after all instances are destroyed
 *
 *  Methods taking an iteration do once-per-timestep work at iteration zero
 *  only. Every iteration advances from the old state, which stays available
 *  until the next timestep starts, with the latest solution as the estimate of
 *  the new state. So a timestep can be repeated without saving any state.
 */
class ModuleInterface
{
public:
    // Start AMReX on comm with the given input file. AMReX output goes to a
    // log file named after the input file, kept open until finalize_runtime().
    static void
    initialize_runtime(MPI_Comm comm, const std::string& input_file);

    static void finalize_runtime();

    ModuleInterface();

#ifdef KYNEMA_SGF_USE_TIOGA
    // Exchange the named cell and node fields through tg, which must outlive
    // this instance
    ModuleInterface(
        const std::vector<std::string>& cell_vars,
        const std::vector<std::string>& node_vars,
        TIOGA::tioga& tg);
#endif

    ~ModuleInterface();

    ModuleInterface(const ModuleInterface&) = delete;
    ModuleInterface& operator=(const ModuleInterface&) = delete;
    ModuleInterface(ModuleInterface&&) = delete;
    ModuleInterface& operator=(ModuleInterface&&) = delete;

    [[nodiscard]] std::string identifier() const { return "Kynema-SGF"; }

    // Create the mesh, physics and equations
    void initialize_mesh(bool use_overset);

    // Initial projection, iterations and output. Overset connectivity and the
    // first solution exchange, if any, must be complete.
    void prepare();

    // Coupling data, independent of overset and identical on every rank of the
    // module: velocities at the points of coupled actuators out, positions and
    // forces in. Messages are described in
    // src/actuator/coupled/coupling_data.H. Null without coupled actuators.
    // Invalid data throw. Data may arrive at any time between timesteps or
    // iterations; the next iteration or timestep uses the latest.
    [[nodiscard]] nlohmann::json initialization_data() const;
    void receive_initialization_data(const nlohmann::json& data);
    void receive_inputs(const nlohmann::json& inputs);

    // True while a coupled actuator has no positions, from the initialization
    // data or a checkpoint: prepare() needs them
    [[nodiscard]] bool needs_coupling_data() const;
    [[nodiscard]] nlohmann::json outputs() const;

    [[nodiscard]] bool is_fixed_timestep_size() const;
    [[nodiscard]] int time_index() const;
    [[nodiscard]] double get_time() const;
    [[nodiscard]] double get_timestep_size() const;
    void set_timestep_size(double dt);

    // Start the timestep: regrid and compute the timestep size
    void set_inputs(std::size_t iteration);

    // Advance the clock
    void predict_inputs(std::size_t iteration);

    // Finish the pre-advance work of the timestep. Required after overset
    // connectivity and before advance_states(), also without overset.
    void prepare_solution_exchange();

    // No-op: the old state is never changed during a timestep
    void reset_states() {}

    // Retries use the coupling data received since the last iteration
    void advance_states(std::size_t iteration);

    // Sample the new solution at the points of coupled actuators
    void calculate_outputs(std::size_t iteration);

    // Repeat the timestep this many times more, after advance_states(). Only
    // for the Godunov scheme. Does nothing with a prescribed velocity.
    void additional_picard_iterations(int count);

    void finalize_time_step();

    void dump_simulation_time() {}

    // Number of timesteps between updates of the overset connectivity
    [[nodiscard]] int overset_update_interval() const;

#ifdef KYNEMA_SGF_USE_TIOGA
    // Overset hooks. The driver coordinates connectivity and exchange.
    // Only valid for instances constructed with a Tioga instance.
    void pre_overset_conn_work();
    void post_overset_conn_work();
    void register_solution();
    void update_solution();
#endif

private:
    incflo m_incflo;

    // Part of m_incflo; null without actuators
    actuator::Actuator* m_actuators{nullptr};

    // Pre-advance work waits for overset connectivity
    bool m_pre_advance_pending{false};

#ifdef KYNEMA_SGF_USE_TIOGA
    // Refers to m_incflo, so it must be declared after it
    std::unique_ptr<SGFTiogaIface> m_tioga;
    std::vector<std::string> m_cell_vars;
    std::vector<std::string> m_node_vars;
#endif
};

} // namespace kynema_sgf

#endif /* MODULEINTERFACE_H */
