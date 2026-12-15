#ifndef DRAGFORCING_H
#define DRAGFORCING_H

#include "src/equation_systems/icns/MomentumSource.H"
#include "src/core/SimTime.H"
#include "src/CFDSim.H"
#include "src/utilities/constants.H"
#include "AMReX_ParmParse.H"
#include "AMReX_Print.H"
#include "AMReX_String.H"
#include "AMReX_REAL.H"

#include <cstdint>

using namespace amrex::literals;

namespace kynema_sgf::pde::icns {

//! Immersed boundary forcing methods available in DragForcing
enum class IBMethod : std::uint8_t { StairStep };

//! Return the immersed boundary method selected by DragForcing.ib_method
inline IBMethod drag_forcing_ib_method()
{
    amrex::ParmParse pp("DragForcing");
    std::string method{"stair_step"};
    pp.query("ib_method", method);
    method = amrex::toLower(method);
    if (method == "stair_step") {
        return IBMethod::StairStep;
    }
    amrex::Abort(
        "DragForcing: invalid ib_method '" + method +
        "'. Valid options are: stair_step");
    return IBMethod::StairStep;
}

/** Query a parameter specific to the stair_step immersed boundary method
 *
 *  Reads DragForcing.stair_step.<name>. The legacy DragForcing.<name> is
 *  still accepted with a deprecation warning; the new option takes
 *  precedence if both are present.
 */
template <typename T>
inline void query_stair_step_param(const std::string& name, T& value)
{
    amrex::ParmParse pp_new("DragForcing.stair_step");
    amrex::ParmParse pp_old("DragForcing");
    if (pp_new.contains(name)) {
        pp_new.get(name, value);
        if (pp_old.contains(name)) {
            amrex::Print()
                << "WARNING: DragForcing." << name
                << " option has been deprecated in favor of "
                   "DragForcing.stair_step."
                << name
                << ". Ignoring the deprecated option in favor of the "
                   "DragForcing.stair_step option."
                << '\n';
        }
    } else if (pp_old.contains(name)) {
        amrex::Print() << "WARNING: DragForcing." << name
                       << " option has been deprecated in favor of "
                          "DragForcing.stair_step."
                       << name << ". Please replace this option." << '\n';
        pp_old.get(name, value);
    }
}

/* Adds the forcing term to include the presence of immersed boundary */
class DragForcing : public MomentumSource::Register<DragForcing>
{
public:
    static std::string identifier() { return "DragForcing"; }

    explicit DragForcing(const CFDSim& sim);

    ~DragForcing() override;

    void operator()(
        int lev, FieldState fstate, amrex::MultiFab& src_term) const override;

private:
    const SimTime& m_time;
    const CFDSim& m_sim;
    const amrex::AmrCore& m_mesh;
    const Field& m_velocity;
    const Field* m_target_vel{nullptr};
    const Field* m_target_levelset{nullptr};
    IBMethod m_ib_method{IBMethod::StairStep};
    std::string m_1d_rans;
    amrex::Vector<amrex::Real> m_wind_heights;
    amrex::Vector<amrex::Real> m_u_values;
    amrex::Vector<amrex::Real> m_v_values;
    amrex::Vector<amrex::Real> m_w_values;
    amrex::Gpu::DeviceVector<amrex::Real> m_windht_d;
    amrex::Gpu::DeviceVector<amrex::Real> m_prof_u_d;
    amrex::Gpu::DeviceVector<amrex::Real> m_prof_v_d;
    amrex::Gpu::DeviceVector<amrex::Real> m_prof_w_d;

    amrex::Real m_drag_coefficient{10.0_rt};
    amrex::Real m_sponge_strength{1.0_rt};
    amrex::Real m_sponge_density{1.0_rt};
    amrex::Real m_terrain_time_factor{1.0_rt};
    amrex::Real m_bc_time_factor{5.0_rt};
    amrex::Real m_sponge_distance_west{0.0_rt};
    amrex::Real m_sponge_distance_east{0.0_rt};
    amrex::Real m_sponge_distance_south{0.0_rt};
    amrex::Real m_sponge_distance_north{0.0_rt};
    amrex::Real m_min_z{0.1_rt};
    amrex::Real m_min_z0{1.0e-4_rt};
    amrex::Real m_cd_max{1000.0_rt};
    bool m_sponge_west{false};
    bool m_sponge_east{false};
    bool m_sponge_south{false};
    bool m_sponge_north{false};
    bool m_is_laminar{false};
    bool m_terrain_is_waves{false};
    bool m_apply_MOSD{false};
    bool m_limit_terrain_original{false};
    bool m_limit_terrain_temporal{false};
    bool m_do_original_terrain{false};
    std::string m_wall_het_model{"none"};
    amrex::Real m_monin_obukhov_length{constants::LARGE_NUM};
    amrex::Real m_kappa{0.41_rt};
    amrex::Real m_gamma_m{5.0_rt};
    amrex::Real m_beta_m{16.0_rt};
};

} // namespace kynema_sgf::pde::icns

#endif
