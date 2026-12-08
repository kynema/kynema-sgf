#ifndef TURBINEEXTERNAL_H
#define TURBINEEXTERNAL_H

#include "src/actuator/turbine/turbine_types.H"
#include "src/actuator/turbine/external/ExtTurbIface.H"
#include "src/core/ExtSolver.H"
#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace kynema_sgf::actuator {

template <typename SolverTurbine, typename SolverData>
struct TurbineExternalData : public TurbineBaseData
{
    amrex::Real density{1.0_rt};
    SolverTurbine ext_data;
    ::ext_turb::ExtTurbIface<SolverTurbine, SolverData>* ext_ptr{nullptr};

    MPI_Comm tcomm{MPI_COMM_NULL};

    // FLLC restart state kept before the post-advance load computation
    // changes it (ops::external_stage_checkpoint): per blade, the FLLC state
    // and the fluid velocity last sent to the external solver. Turbine root.
    bool chk_staged{false};
    std::vector<FLLCData> chk_fllc;
    std::vector<VecList> chk_fluid_vel;
};

template <typename SolverTurbine, typename SolverData>
struct TurbineFromExtSolver : public TurbineType
{
    using InfoType = TurbineInfo;
    using GridType = ActGrid;
    using MetaType = TurbineExternalData<SolverTurbine, SolverData>;
    using DataType =
        ActDataHolder<TurbineFromExtSolver<SolverTurbine, SolverData>>;

    static std::string identifier()
    {
        return ext_turb::ext_id<SolverTurbine>();
    }
};

} // namespace kynema_sgf::actuator

#endif /* TURBINEEXTERNAL_H */
