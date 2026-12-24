#include <array>
#include <fstream>
#include <memory>
#include <stdexcept>

#include <nlohmann/json.hpp>

#include "src/ModuleInterface.H"
#include "src/CFDSim.H"
#include "src/actuator/Actuator.H"
#include "src/actuator/coupled/coupling_data.H"
#include "src/core/SimTime.H"
#include "src/utilities/console_io.H"
#include "AMReX.H"
#include "AMReX_ParmParse.H"
#include "AMReX_REAL.H"

#ifdef KYNEMA_SGF_USE_TIOGA
#include "src/overset/SGFTiogaIface.H"
#endif

namespace kynema_sgf {

namespace {

// AMReX writes to this stream until it is finalized, so the stream belongs to
// the runtime rather than to a module instance
std::unique_ptr<std::ofstream>& runtime_log()
{
    static std::unique_ptr<std::ofstream> log;
    return log;
}

} // namespace

void ModuleInterface::initialize_runtime(
    MPI_Comm comm, const std::string& input_file)
{
    auto log = std::make_unique<std::ofstream>(
        input_file.substr(0, input_file.find_last_of('.')) + ".log");
    if (!*log) {
        throw std::runtime_error("Cannot open SGF log");
    }
    runtime_log() = std::move(log);
    auto& out = *runtime_log();

    std::string exe_name = "kynema_sgf";
    std::string file_name = input_file;
    int argc = 2;
    std::array<char*, 3> args{exe_name.data(), file_name.data(), nullptr};
    char** argv = args.data();

    amrex::Initialize(
        argc, argv, true, comm,
        []() {
            amrex::ParmParse pp("amrex");
            // Set the defaults so that we throw an exception instead of
            // attempting to generate backtrace files. However, if the user has
            // explicitly set these options in their input files respect those
            // settings.
            if (!pp.contains("throw_exception")) {
                pp.add("throw_exception", 1);
            }
            if (!pp.contains("signal_handling")) {
                pp.add("signal_handling", 0);
            }
        },
        out, out);

    io::print_banner(comm, amrex::OutStream());
}

void ModuleInterface::finalize_runtime()
{
    amrex::Finalize();
    runtime_log().reset();
}

ModuleInterface::ModuleInterface() = default;

ModuleInterface::~ModuleInterface() = default;

void ModuleInterface::initialize_mesh(const bool use_overset)
{
    if (use_overset) {
        m_incflo.sim().activate_overset();
    }
    m_incflo.init_mesh();
    m_incflo.init_kynema_sgf_modules();
    auto& physics = m_incflo.sim().physics_manager();
    if (physics.contains(actuator::Actuator::identifier())) {
        m_actuators = &physics.get<actuator::Actuator>();
    }
}

void ModuleInterface::prepare()
{
    if (m_actuators != nullptr) {
        // Initialization data arrived after the actuators were initialized
        m_actuators->update_initial_source();
    }
    m_incflo.prepare_for_time_integration();
    if (m_actuators != nullptr) {
        m_actuators->sample_coupled_actuators(m_incflo.time().new_time());
    }
}

nlohmann::json ModuleInterface::initialization_data() const
{
    return actuator::coupling::description(m_actuators, m_incflo.time());
}

void ModuleInterface::receive_initialization_data(const nlohmann::json& data)
{
    actuator::coupling::receive(m_actuators, data);
}

void ModuleInterface::receive_inputs(const nlohmann::json& inputs)
{
    actuator::coupling::receive(m_actuators, inputs);
}

nlohmann::json ModuleInterface::outputs() const
{
    return actuator::coupling::sampled_fluid(m_actuators);
}

bool ModuleInterface::needs_coupling_data() const
{
    return actuator::coupling::needs_positions(m_actuators);
}

bool ModuleInterface::is_fixed_timestep_size() const
{
    return !m_incflo.time().adaptive_timestep();
}

int ModuleInterface::time_index() const { return m_incflo.time().time_index(); }

double ModuleInterface::get_time() const
{
    return static_cast<double>(m_incflo.time().new_time());
}

double ModuleInterface::get_timestep_size() const
{
    return static_cast<double>(m_incflo.time().delta_t());
}

void ModuleInterface::set_timestep_size(const double dt)
{
    m_incflo.sim().time().delta_t() = static_cast<amrex::Real>(dt);
}

void ModuleInterface::set_inputs(const std::size_t iteration)
{
    if (iteration > 0) {
        return;
    }
    m_incflo.sim().time().new_timestep();
    m_incflo.set_inputs();
}

void ModuleInterface::predict_inputs(const std::size_t iteration)
{
    if (iteration > 0) {
        return;
    }
    m_incflo.predict_inputs();
    m_pre_advance_pending = true;
}

void ModuleInterface::prepare_solution_exchange()
{
    if (!m_pre_advance_pending) {
        return;
    }
    m_incflo.prepare_solution_exchange();
    m_pre_advance_pending = false;
}

void ModuleInterface::advance_states(const std::size_t iteration)
{
    if ((iteration > 0) && (m_actuators != nullptr)) {
        m_actuators->update_coupled_source();
    }
    m_incflo.advance_states(static_cast<int>(iteration));
}

void ModuleInterface::additional_picard_iterations(const int count)
{
    if (m_incflo.prescribed_velocity()) {
        return;
    }
    // Any iteration but the first repeats the timestep
    for (int i = 1; i <= count; ++i) {
        advance_states(i);
        calculate_outputs(i);
    }
}

void ModuleInterface::calculate_outputs(const std::size_t /*iteration*/)
{
    if (m_actuators != nullptr) {
        m_actuators->sample_coupled_actuators(m_incflo.time().new_time());
    }
}

void ModuleInterface::finalize_time_step() { m_incflo.finalize_time_step(); }

int ModuleInterface::overset_update_interval() const
{
    const int regrid_interval = m_incflo.time().regrid_interval();
    return regrid_interval > 0 ? regrid_interval : 100000000;
}

#ifdef KYNEMA_SGF_USE_TIOGA
ModuleInterface::ModuleInterface(
    const std::vector<std::string>& cell_vars,
    const std::vector<std::string>& node_vars,
    TIOGA::tioga& tg)
    : m_tioga(std::make_unique<SGFTiogaIface>(m_incflo.sim(), tg))
    , m_cell_vars(cell_vars)
    , m_node_vars(node_vars)
{}

void ModuleInterface::pre_overset_conn_work()
{
    AMREX_ALWAYS_ASSERT(m_tioga);
    m_tioga->pre_overset_conn_work();
}

void ModuleInterface::post_overset_conn_work()
{
    AMREX_ALWAYS_ASSERT(m_tioga);
    m_tioga->post_overset_conn_work();
}

void ModuleInterface::register_solution()
{
    AMREX_ALWAYS_ASSERT(m_tioga);
    m_tioga->register_solution(m_cell_vars, m_node_vars);
}

void ModuleInterface::update_solution()
{
    AMREX_ALWAYS_ASSERT(m_tioga);
    m_tioga->update_solution();
}
#endif

} // namespace kynema_sgf
