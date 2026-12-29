#include <algorithm>
#include <memory>
#include "src/actuator/Actuator.H"
#include "src/actuator/ActParser.H"
#include "src/actuator/ActuatorContainer.H"
#include "src/CFDSim.H"
#include "src/core/FieldRepo.H"
#include "src/utilities/io_utils.H"
#include "src/utilities/IOManager.H"
#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace kynema_sgf::actuator {

Actuator::Actuator(CFDSim& sim)
    : m_sim(sim)
    , m_act_source(sim.repo().declare_field("actuator_src_term", 3, 1))
{}

Actuator::~Actuator() = default;

void Actuator::pre_init_actions()
{
    BL_PROFILE("kynema-sgf::actuator::Actuator::pre_init_actions");
    amrex::ParmParse pp(identifier());

    amrex::Vector<std::string> labels;
    pp.getarr("labels", labels);
    ioutils::assert_with_message(
        ioutils::all_distinct(labels),
        "Duplicates in " + identifier() + ".labels");

    const int nturbines = static_cast<int>(labels.size());

    if (nturbines > 50) {
        amrex::Print()
            << "WARNING: There are many turbines in this case. Please ensure "
               "you have consolidated common turbine options under a common "
               "prefix. For example, the following: "
            << '\n';
        amrex::Print() << "  Actuator.Turb1.type            = UniformCtDisk"
                       << '\n';
        amrex::Print() << "  Actuator.Turb1.epsilon         = 5.0 5.0 5.0"
                       << '\n';
        amrex::Print() << "  Actuator.Turb2.type            = UniformCtDisk"
                       << '\n';
        amrex::Print() << "  Actuator.Turb2.epsilon         = 5.0 5.0 5.0"
                       << '\n';
        amrex::Print() << "becomes: " << '\n';
        amrex::Print() << "  Actuator.UniformCtDisk.epsilon = 5.0 5.0 5.0"
                       << '\n';
        amrex::Print() << "  Actuator.Turb1.type            = UniformCtDisk"
                       << '\n';
        amrex::Print() << "  Actuator.Turb2.type            = UniformCtDisk"
                       << '\n';
    }

    // Load accuracy of every actuator, else the model default;
    // Actuator.<type> and Actuator.<label> override
    std::string load_accuracy;
    pp.query("load_accuracy", load_accuracy);

    int cnt_turbfast = 0;
    for (int i = 0; i < nturbines; ++i) {
        const std::string& tname = labels[i];
        const std::string& prefix = identifier() + "." + tname;
        amrex::ParmParse pp1(prefix);

        std::string type;
        pp.query("type", type);
        pp1.query("type", type);
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!type.empty(), "type = " + type);
        cnt_turbfast +=
            ((type == "TurbineFastLine") || (type == "TurbineFastDisk")) ? 1
                                                                         : 0;

        auto obj = ActuatorModel::create(type, m_sim, tname, i);

        const std::string default_prefix = identifier() + "." + type;
        utils::ActParser inp(default_prefix, prefix);

        obj->read_inputs(inp);
        std::string accuracy = load_accuracy;
        inp.query("load_accuracy", accuracy);
        auto& info = obj->info();
        info.load_accuracy = accuracy.empty()
                                 ? obj->default_load_accuracy()
                                 : load_accuracy_from_string(accuracy);
        if ((info.load_accuracy == LoadAccuracy::mixed) &&
            !obj->has_mixed_load_accuracy()) {
            amrex::Abort(
                "Actuator " + tname + " (" + type +
                "): load_accuracy = mixed needs prescribed actuator motion "
                "(wings, sectors, drones); use first or second");
        }
        m_actuators.emplace_back(std::move(obj));
    }
    // Necessary condition only; allocate_ext_turbines checks each rank
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        cnt_turbfast <= amrex::ParallelDescriptor::NProcs(),
        "Actuator: " + std::to_string(cnt_turbfast) + " OpenFAST turbines on " +
            std::to_string(amrex::ParallelDescriptor::NProcs()) +
            " MPI ranks. Each OpenFAST turbine needs a rank of its own: use "
            "at least as many ranks as there are actuators.");
}

void Actuator::post_init_actions()
{
    BL_PROFILE("kynema-sgf::actuator::Actuator::post_init_actions");

    amrex::Vector<int> act_proc_count(amrex::ParallelDescriptor::NProcs(), 0);
    for (auto& act : m_actuators) {
        act->determine_root_proc(act_proc_count);
    }

    {
        // Sanity check that we have processed the turbines correctly
        int nact =
            std::accumulate(act_proc_count.begin(), act_proc_count.end(), 0);
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            num_actuators() == nact,
            "Processed actuator count = " + std::to_string(nact) +
                ", configured actuator count = " +
                std::to_string(num_actuators()));
    }

    for (auto& act : m_actuators) {
        act->init_actuator_source();
    }

    // Loads of the step before the checkpoint, for the load prediction
    auto& io = m_sim.io_manager();
    if (io.is_restart()) {
        for (auto& act : m_actuators) {
            if (act->info().is_root_proc &&
                !act->read_load_history(io.restart_file())) {
                amrex::OutStream()
                    << "\nWARNING: Actuator " << act->info().label
                    << ": the checkpoint " << io.restart_file()
                    << " has no load history for this actuator. The first "
                       "step runs without load prediction.\n";
            }
            act->broadcast_load_history();
        }
    }

    // Fill same-level velocity ghost cells before the first sample (initial
    // solution of a new external turbine). Coarse-fine, non-periodic and
    // density ghosts come later (fillpatch_state_fields in
    // incflo::init_kynema_sgf_modules); points within half a cell of those
    // sample stale values. During stepping: filled after the nodal projection.
    auto& vel = m_sim.repo().get_field("velocity");
    for (int lev = 0; lev < m_sim.repo().num_active_levels(); ++lev) {
        vel(lev).FillBoundary(m_sim.mesh().Geom()[lev].periodicity());
    }

    // Source for the initial iterations; resampled in first pre_advance_work
    setup_particle_container();
    update_actuator_and_container_positions(m_sim.time().current_time());
    sample_fields();
    update_actuator_data_from_particles();
    prescribe_actuator_motion();
    // Prescribed motion: the loads with the first step's kinematics, as in
    // pre_advance_work. The load history and the structure start in the
    // first step.
    for (auto& ac : m_actuators) {
        if (ac->info().actuator_in_proc) {
            if (ac->has_mixed_load_accuracy()) {
                ac->predict_loads();
            } else {
                ac->compute_loads();
            }
        }
    }
    communicate_actuator_data();
    accumulate_actuator_source_terms_for_fluid();
    prepare_outputs();
    m_loads_current = false;
}

void Actuator::post_regrid_actions()
{
    BL_PROFILE("kynema-sgf::actuator::Actuator::post_regrid_actions");

    std::vector<bool> was_in_proc(m_actuators.size());
    for (size_t i = 0; i < m_actuators.size(); ++i) {
        was_in_proc[i] = m_actuators[i]->info().actuator_in_proc;
    }

    const bool compute_root_proc =
        std::ranges::any_of(m_actuators, [](const auto& act) {
            return act->info().root_proc == -1;
        });
    if (compute_root_proc) {
        amrex::Vector<int> act_proc_count(
            amrex::ParallelDescriptor::NProcs(), 0);
        for (auto& act : m_actuators) {
            auto& info = act->info();
            info.procs =
                utils::determine_influenced_procs(m_sim.mesh(), info.bound_box);
            utils::determine_root_proc(act->info(), act_proc_count);
        }
    }

    for (auto& act : m_actuators) {
        act->determine_influenced_procs();
    }

    setup_particle_container();

    const int nact = static_cast<int>(m_actuators.size());
    m_new_in_proc.assign(nact, false);
    m_joined.assign(nact, 0);
    for (int i = 0; i < nact; ++i) {
        m_new_in_proc[i] =
            !was_in_proc[i] && m_actuators[i]->info().actuator_in_proc;
        m_joined[i] = m_new_in_proc[i] ? 1 : 0;
    }
    amrex::ParallelDescriptor::ReduceIntMax(m_joined.data(), nact);
    if (std::ranges::none_of(m_joined, [](const int j) { return j != 0; })) {
        m_new_in_proc.clear();
        m_joined.clear();
    }
}

/* Loads at t^n for actuators that entered a rank in the last regrid.
 *
 *  Sampling is collective; only the new ranks update fields and compute loads,
 *  so existing ranks keep their loads (no repeated FLLC update).
 */
void Actuator::compute_loads_on_new_procs()
{
    BL_PROFILE("kynema-sgf::actuator::Actuator::compute_loads_on_new_procs");

    m_container->reset_container();
    update_actuator_and_container_positions(m_sim.time().current_time());
    sample_fields();

    auto& pinfo = m_container->m_data;
    for (int i = 0, ic = 0; i < pinfo.num_objects; ++i) {
        const auto ig = pinfo.global_id[i];
        if (m_new_in_proc[ig]) {
            const auto vel = ::kynema_sgf::utils::slice(
                pinfo.velocity, ic, pinfo.num_pts[i]);
            const auto density =
                ::kynema_sgf::utils::slice(pinfo.density, ic, pinfo.num_pts[i]);
            m_actuators[ig]->update_fields(vel, density);
            m_actuators[ig]->compute_loads();
        }
        ic += pinfo.num_pts[i];
    }
}

/* Before the fluid step t^n -> t^{n+1}
 *
 *  Loads at t^n from post_advance_work (first step: computed here), then
 *  prescribed motion, predicted loads, model advance, source term.
 */
void Actuator::pre_advance_work()
{
    BL_PROFILE("kynema-sgf::actuator::Actuator::pre_advance_work");

    // Load history of ranks that joined an actuator: that of the root
    for (int i = 0; i < static_cast<int>(m_joined.size()); ++i) {
        if (m_joined[i] != 0) {
            m_actuators[i]->broadcast_load_history();
        }
    }

    if (!m_loads_current) {
        m_container->reset_container();
        update_actuator_and_container_positions(m_sim.time().current_time());
        sample_fields();
        update_actuator_data_from_particles();
        compute_actuator_loads();
    } else if (!m_new_in_proc.empty()) {
        compute_loads_on_new_procs();
    }
    m_loads_current = false;
    m_new_in_proc.clear();
    m_joined.clear();

    prescribe_actuator_motion();
    predict_actuator_loads();
    advance_actuator_models();
    communicate_actuator_data();
    accumulate_actuator_source_terms_for_fluid();
    communicate_turbine_io();
}

/* After the fluid step t^n -> t^{n+1}: sampling and loads at t^{n+1}, then
 *  outputs, which hold the state at t^{n+1}
 */
void Actuator::post_advance_work()
{
    BL_PROFILE("kynema-sgf::actuator::Actuator::post_advance_work");

    // Checkpoint state from before the load computation (redone on restart)
    for (auto& ac : m_actuators) {
        ac->stage_checkpoint();
    }

    m_container->reset_container();
    update_actuator_and_container_positions(m_sim.time().new_time());
    sample_fields();
    update_actuator_data_from_particles();
    compute_actuator_loads();
    m_loads_current = true;

    const int iproc = amrex::ParallelDescriptor::MyProc();
    for (auto& ac : m_actuators) {
        if (ac->info().root_proc == iproc) {
            ac->write_outputs();
        }
    }
}

void Actuator::communicate_turbine_io()
{
#ifdef KYNEMA_SGF_USE_HELICS
    BL_PROFILE("kynema-sgf::actuator::Actuator::communicate_turbine_io");

    if (!m_sim.helics().is_activated()) {
        return;
    }
    // send power and yaw from root actuator proc to io proc
    const int ptag = 0;
    const int ytag = 1;
    const size_t size = 1;
    for (auto& ac : m_actuators) {
        if (ac->info().is_root_proc) {
            amrex::ParallelDescriptor::Send(
                &m_sim.helics().m_turbine_power_to_controller[ac->info().id],
                size, amrex::ParallelDescriptor::IOProcessorNumber(), ptag);
            amrex::ParallelDescriptor::Send(
                &m_sim.helics()
                     .m_turbine_wind_direction_to_controller[ac->info().id],
                size, amrex::ParallelDescriptor::IOProcessorNumber(), ytag);
        }
        if (amrex::ParallelDescriptor::IOProcessor()) {
            amrex::ParallelDescriptor::Recv(
                &m_sim.helics().m_turbine_power_to_controller[ac->info().id],
                size, ac->info().root_proc, ptag);
            amrex::ParallelDescriptor::Recv(
                &m_sim.helics()
                     .m_turbine_wind_direction_to_controller[ac->info().id],
                size, ac->info().root_proc, ytag);
        }
    }
#endif
}

/* Set up the container for sampling fields.
 *
 *  Allocates memory and initializes the particles corresponding to actuator
 *  nodes for all actuators that influence the current MPI rank. This method is
 *  invoked once during initialization and during regrid step.
 */
void Actuator::setup_particle_container()
{
    BL_PROFILE("kynema-sgf::actuator::Actuator::setup_particle_container");

    const int ntotal = num_actuators();
    const int nlocal = static_cast<int>(std::count_if(
        m_actuators.begin(), m_actuators.end(),
        [](const std::unique_ptr<ActuatorModel>& obj) {
            return obj->info().sample_vel_in_proc;
        }));

    m_container = std::make_unique<ActuatorContainer>(m_sim.mesh(), nlocal);

    auto& pinfo = m_container->m_data;
    for (int i = 0, il = 0; i < ntotal; ++i) {
        if (m_actuators[i]->info().sample_vel_in_proc) {
            pinfo.global_id[il] = i;
            pinfo.num_pts[il] = m_actuators[i]->num_velocity_points();
            ++il;
        }
    }

    m_container->initialize_container();
}

/* Update actuator-node positions.
 *
 *  This physics-level method sets ActInfo::sample_time, asks each relevant
 *  ActuatorModel to update its position vectors, then updates the sampling
 *  container positions.
 *
 *  See Actuator::update_actuator_and_container_positions
 */
void Actuator::update_actuator_and_container_positions(
    const amrex::Real sample_time, const bool coupled_only)
{
    BL_PROFILE(
        "kynema-sgf::actuator::Actuator::update_actuator_and_container_"
        "positions");
    const auto skip = [&](const int i) {
        return coupled_only && (m_actuators[i]->coupled_points() == nullptr);
    };
    for (int i = 0; i < num_actuators(); ++i) {
        if (!skip(i)) {
            m_actuators[i]->info().sample_time = sample_time;
        }
    }
    auto& pinfo = m_container->m_data;
    for (int i = 0, ic = 0; i < pinfo.num_objects; ++i) {
        const auto ig = pinfo.global_id[i];
        if (!skip(ig)) {
            auto vpos = ::kynema_sgf::utils::slice(
                pinfo.position, ic, pinfo.num_pts[i]);
            m_actuators[ig]->update_positions(vpos);
        }
        ic += pinfo.num_pts[i];
    }
    m_container->update_positions();
}

void Actuator::sample_fields()
{
    BL_PROFILE("kynema-sgf::actuator::Actuator::sample_fields");

    // Sample velocity and density at the updated actuator locations.
    const auto& vel = m_sim.repo().get_field("velocity");
    const auto& density = m_sim.repo().get_field("density");
    m_container->sample_fields(vel, density);
}

/* Copy sampled fields back into each actuator instance.
 *
 *  ActuatorModel::update_fields passes those fields to the actuator-type
 *  operation that updates its instance data.
 *
 *  See Actuator::sample_fields
 */
void Actuator::update_actuator_data_from_particles(const bool coupled_only)
{
    BL_PROFILE(
        "kynema-sgf::actuator::Actuator::update_actuator_data_from_"
        "particles");
    auto& pinfo = m_container->m_data;
    for (int i = 0, ic = 0; i < pinfo.num_objects; ++i) {
        const auto ig = pinfo.global_id[i];

        const auto vel =
            ::kynema_sgf::utils::slice(pinfo.velocity, ic, pinfo.num_pts[i]);

        const auto density =
            ::kynema_sgf::utils::slice(pinfo.density, ic, pinfo.num_pts[i]);

        if (!coupled_only || (m_actuators[ig]->coupled_points() != nullptr)) {
            m_actuators[ig]->update_fields(vel, density);
        }
        ic += pinfo.num_pts[i];
    }
    broadcast_coupled_samples();
}

void Actuator::broadcast_coupled_samples()
{
    for (auto& ac : m_actuators) {
        auto* points = ac->coupled_points();
        if (points == nullptr) {
            continue;
        }
        constexpr int nreal = (2 * AMREX_SPACEDIM) + 1;
        amrex::Vector<amrex::Real> buf(
            static_cast<size_t>(points->num_pts) * nreal);
        const int root = ac->info().root_proc;
        if (ac->info().is_root_proc) {
            auto it = buf.begin();
            for (int i = 0; i < points->num_pts; ++i) {
                it = std::copy_n(points->sample_pos[i].data(), 3, it);
                it = std::copy_n(points->sample_vel[i].data(), 3, it);
                *it++ = points->sample_density[i];
            }
        }
        amrex::ParallelDescriptor::Bcast(
            buf.data(), static_cast<int>(buf.size()), root);
        const auto* ptr = buf.data();
        for (int i = 0; i < points->num_pts; ++i, ptr += nreal) {
            points->sample_pos[i] = vs::Vector{ptr[0], ptr[1], ptr[2]};
            points->sample_vel[i] = vs::Vector{ptr[3], ptr[4], ptr[5]};
            points->sample_density[i] = ptr[6];
        }
        points->sample_time = ac->info().sample_time;
        points->has_sample = points->has_positions();
    }
}

std::vector<ActuatorModel*> Actuator::coupled_actuators() const
{
    std::vector<ActuatorModel*> coupled;
    for (const auto& ac : m_actuators) {
        if (ac->coupled_points() != nullptr) {
            coupled.push_back(ac.get());
        }
    }
    return coupled;
}

void Actuator::update_initial_source()
{
    BL_PROFILE("kynema-sgf::actuator::Actuator::update_initial_source");
    const auto coupled = coupled_actuators();
    if (coupled.empty()) {
        return;
    }
    for (auto* ac : coupled) {
        if (ac->info().actuator_in_proc) {
            ac->prescribe_model_motion();
            ac->compute_loads();
        }
    }
    accumulate_actuator_source_terms_for_fluid();
}

void Actuator::update_coupled_source()
{
    BL_PROFILE("kynema-sgf::actuator::Actuator::update_coupled_source");
    const auto coupled = coupled_actuators();
    if (coupled.empty()) {
        return;
    }
    for (auto* ac : coupled) {
        if (ac->info().actuator_in_proc) {
            ac->prescribe_model_motion();
            ac->predict_loads();
        }
    }
    // Other source ops would take the last positions for the old ones
    accumulate_actuator_source_terms_for_fluid(true);
}

void Actuator::sample_coupled_actuators(const amrex::Real sample_time)
{
    BL_PROFILE("kynema-sgf::actuator::Actuator::sample_coupled_actuators");
    if (coupled_actuators().empty()) {
        return;
    }
    m_container->reset_container();
    update_actuator_and_container_positions(sample_time, true);
    sample_fields();
    update_actuator_data_from_particles(true);
}

void Actuator::prescribe_actuator_motion()
{
    BL_PROFILE("kynema-sgf::actuator::Actuator::prescribe_actuator_motion");
    for (auto& ac : m_actuators) {
        if (ac->info().actuator_in_proc) {
            ac->prescribe_model_motion();
        }
    }
}

void Actuator::compute_actuator_loads()
{
    BL_PROFILE("kynema-sgf::actuator::Actuator::compute_actuator_loads");
    for (auto& ac : m_actuators) {
        if (ac->info().actuator_in_proc) {
            ac->compute_loads();
        }
    }
}

void Actuator::predict_actuator_loads()
{
    BL_PROFILE("kynema-sgf::actuator::Actuator::predict_actuator_loads");
    for (auto& ac : m_actuators) {
        if (ac->info().actuator_in_proc) {
            ac->predict_loads();
        }
    }
}

void Actuator::advance_actuator_models()
{
    BL_PROFILE("kynema-sgf::actuator::Actuator::advance_actuator_models");
    for (auto& ac : m_actuators) {
        if (ac->info().actuator_in_proc) {
            ac->advance_model();
        }
    }
}

void Actuator::communicate_actuator_data()
{
    BL_PROFILE("kynema-sgf::actuator::Actuator::communicate_actuator_data");
    for (auto& ac : m_actuators) {
        if (ac->info().actuator_in_proc) {
            ac->communicate_model_data();
        }
    }
}

void Actuator::accumulate_actuator_source_terms_for_fluid(
    const bool coupled_only)
{
    BL_PROFILE(
        "kynema-sgf::actuator::Actuator::accumulate_actuator_source_terms_for_"
        "fluid");

    for (auto& ac : m_actuators) {
        if (ac->info().actuator_in_proc &&
            (!coupled_only || (ac->coupled_points() != nullptr))) {
            ac->prepare_source_term_data();
        }
    }

    m_act_source.setVal(0.0_rt);
    const int nlevels = m_sim.repo().num_active_levels();

    for (int lev = 0; lev < nlevels; ++lev) {
        auto& sfab = m_act_source(lev);
        const auto& geom = m_sim.mesh().Geom(lev);

#ifdef AMREX_USE_OMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
        for (amrex::MFIter mfi(sfab); mfi.isValid(); ++mfi) {
            for (auto& ac : m_actuators) {
                if (ac->info().actuator_in_proc) {
                    ac->compute_source_term(lev, mfi, geom);
                }
            }
        }

        // Ensure actuator src fills ghost cells prior to use (post-processing)
        // Just need the interior velocity ghost cells updated
        sfab.FillBoundary(geom.periodicity());
    }
}

void Actuator::prepare_outputs()
{
    BL_PROFILE("kynema-sgf::actuator::Actuator::prepare_outputs");

    const std::string post_dir = m_sim.io_manager().post_processing_directory();
    const std::string out_dir_prefix = post_dir + "/actuator";
    const std::string sname =
        amrex::Concatenate(out_dir_prefix, m_sim.time().time_index());
    if (!amrex::UtilCreateDirectory(sname, 0755)) {
        amrex::CreateDirectoryFailed(sname);
    }
    const int iproc = amrex::ParallelDescriptor::MyProc();
    for (auto& ac : m_actuators) {
        if (ac->info().root_proc == iproc) {
            ac->prepare_outputs(sname);
        }
    }
}

void Actuator::write_checkpoint(const std::string& chkname)
{
    BL_PROFILE("kynema-sgf::actuator::Actuator::write_checkpoint");

    // Each actuator writes its own restart data
    for (auto& ac : m_actuators) {
        ac->write_checkpoint(chkname);
    }
}

ActuatorModel& Actuator::get_act_bylabel(const std::string& actlabel) const
{
    BL_PROFILE("kynema-sgf::actuator::Actuator::get_act_bylabel");
    int thisid = 0; // Default to first actuator
    for (const auto& act : m_actuators) {
        std::string thislabel = act->label();
        if (thislabel == actlabel) {
            thisid = act->id();
        }
    }

    return *m_actuators.at(thisid);
}

template <typename T>
T* Actuator::get_actuator(std::string& key) const
{
    BL_PROFILE("kynema-sgf::actuator::Actuator::get_actuator");
    for (const auto& act : m_actuators) {
        std::string thislabel = act->label();
        if (thislabel == key) {
            int thisid = act->id();
            T* converted = dynamic_cast<T*>(*m_actuators.at(thisid));
            return converted;
        }
    }

    amrex::Abort("Could not find actuator");
}

} // namespace kynema_sgf::actuator
