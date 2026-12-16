#ifndef ACTUATOR_OPSI_H
#define ACTUATOR_OPSI_H

#include "src/actuator/actuator_utils.H"
#include "src/CFDSim.H"

#include <algorithm>

namespace kynema_sgf::actuator::ops {

template <typename T>
void determine_influenced_procs(typename T::DataType& data)
{
    auto& info = data.info();
    info.procs =
        utils::determine_influenced_procs(data.sim().mesh(), info.bound_box);

    if (info.root_proc > -1) {
        // During regrid, the influenced processes might have changed and might
        // no longer include the root proc. We insert it back to ensure that it
        // is always present on the list.
        info.procs.insert(info.root_proc);
    }

    const int iproc = amrex::ParallelDescriptor::MyProc();
    auto in_proc = info.procs.find(iproc);
    info.actuator_in_proc = (in_proc != info.procs.end());
    info.sample_vel_in_proc = info.actuator_in_proc;
}

template <typename T>
void determine_root_proc(
    typename T::DataType& data, amrex::Vector<int>& act_proc_count)
{
    auto& info = data.info();

    info.procs =
        utils::determine_influenced_procs(data.sim().mesh(), info.bound_box);

    utils::determine_root_proc(data.info(), act_proc_count);
}

template <typename T>
void write_checkpoint(
    [[maybe_unused]] typename T::DataType& data,
    [[maybe_unused]] const std::string& chkname)
{}

template <typename T>
void stage_checkpoint([[maybe_unused]] typename T::DataType& data)
{}

template <typename T>
void write_model_load_history(
    [[maybe_unused]] typename T::DataType& data,
    [[maybe_unused]] std::ostream& os)
{}

template <typename T>
bool read_model_load_history(
    [[maybe_unused]] typename T::DataType& data,
    [[maybe_unused]] std::istream& is)
{
    return true;
}

} // namespace kynema_sgf::actuator::ops

#endif /* ACTUATOR_OPSI_H */
