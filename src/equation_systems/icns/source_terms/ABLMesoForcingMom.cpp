#include <iomanip>
#include "src/equation_systems/icns/source_terms/ABLMesoForcingMom.H"
#include "src/CFDSim.H"
#include "src/wind_energy/ABL.H"
#include "src/core/FieldUtils.H"
#include "src/utilities/index_operations.H"
#include "src/utilities/linear_interpolation.H"
#include "src/utilities/math_ops.H"
#include "AMReX_ParmParse.H"
#include "AMReX_Print.H"
#include "AMReX_GpuContainers.H"

using namespace amrex::literals;

namespace kynema_sgf::pde::icns {

ABLMesoForcingMom::ABLMesoForcingMom(const CFDSim& sim)
    : ABLMesoscaleForcing(sim, identifier())
{
    const auto& abl = sim.physics_manager().get<kynema_sgf::ABL>();
    abl.register_meso_mom_forcing(this);
    abl.abl_statistics().register_meso_mom_forcing(this);

    if (!abl.abl_meso_file().is_tendency_forcing()) {
        m_tendency = false;
        mean_velocity_init(
            abl.abl_statistics().vel_profile(), abl.abl_meso_file());
    } else {
        m_tendency = true;
        mean_velocity_init(abl.abl_meso_file());
    }

    if ((amrex::toLower(m_forcing_scheme) == "indirect") &&
        !m_update_transition_height) {
        indirect_forcing_init(); // do this once
    }
}

ABLMesoForcingMom::~ABLMesoForcingMom() = default;

void ABLMesoForcingMom::mean_velocity_init(const ABLMesoscaleInput& ncfile)
{
    const int num_meso_ht = ncfile.nheights();
    // Zero until the first update in ABL::pre_advance_work: the initial
    // iterations apply this source term before that
    m_error_meso_avg_U.resize(num_meso_ht, 0.0_rt);
    m_error_meso_avg_V.resize(num_meso_ht, 0.0_rt);
    m_meso_u_vals.resize(num_meso_ht);
    m_meso_v_vals.resize(num_meso_ht);
    m_meso_ht.resize(num_meso_ht);
    m_err_U.resize(num_meso_ht);
    m_err_V.resize(num_meso_ht);
    m_forcing_ht = ncfile.meso_heights();

    amrex::Gpu::copy(
        amrex::Gpu::hostToDevice, ncfile.meso_heights().begin(),
        ncfile.meso_heights().end(), m_meso_ht.begin());
}

void ABLMesoForcingMom::mean_velocity_init(
    const VelPlaneAveraging& vavg, const ABLMesoscaleInput& ncfile)
{
    const int num_meso_ht = ncfile.nheights();
    m_nht = vavg.ncell_line();
    m_axis = vavg.axis();

    m_zht.resize(m_nht);
    m_vavg_ht.resize(m_nht);
    // Zero until the first update in ABL::pre_advance_work: the initial
    // iterations apply this source term before that
    m_error_meso_avg_U.resize(m_nht, 0.0_rt);
    m_error_meso_avg_V.resize(m_nht, 0.0_rt);
    m_err_U.resize(m_nht);
    m_err_V.resize(m_nht);

    amrex::Gpu::copy(
        amrex::Gpu::hostToDevice, vavg.line_centroids().begin(),
        vavg.line_centroids().end(), m_vavg_ht.begin());

    std::copy(
        vavg.line_centroids().begin(), vavg.line_centroids().end(),
        m_zht.begin());
    m_forcing_ht = vavg.line_centroids();

    m_meso_u_vals.resize(num_meso_ht);
    m_meso_v_vals.resize(num_meso_ht);
    m_meso_ht.resize(num_meso_ht);

    amrex::Gpu::copy(
        amrex::Gpu::hostToDevice, ncfile.meso_heights().begin(),
        ncfile.meso_heights().end(), m_meso_ht.begin());
}

void ABLMesoForcingMom::mean_velocity_heights(
    std::unique_ptr<ABLMesoscaleInput> const& ncfile)
{
    if (m_forcing_scheme.empty()) {
        return;
    }

    amrex::Real currtime;
    currtime = m_time.current_time();

    const int num_meso_ht = ncfile->nheights();

    amrex::Vector<amrex::Real> time_interpolated_u(num_meso_ht);
    amrex::Vector<amrex::Real> time_interpolated_v(num_meso_ht);

    for (int i = 0; i < num_meso_ht; i++) {
        time_interpolated_u[i] = kynema_sgf::interp::linear(
            ncfile->meso_times(), ncfile->meso_u(), currtime, num_meso_ht, i);
        time_interpolated_v[i] = kynema_sgf::interp::linear(
            ncfile->meso_times(), ncfile->meso_v(), currtime, num_meso_ht, i);
    }

    for (int ih = 0; ih < num_meso_ht; ih++) {
        m_err_U[ih] = time_interpolated_u[ih];
        m_err_V[ih] = time_interpolated_v[ih];
    }

    amrex::Gpu::copy(
        amrex::Gpu::hostToDevice, time_interpolated_u.begin(),
        time_interpolated_u.end(), m_error_meso_avg_U.begin());

    amrex::Gpu::copy(
        amrex::Gpu::hostToDevice, time_interpolated_v.begin(),
        time_interpolated_v.end(), m_error_meso_avg_V.begin());
}

void ABLMesoForcingMom::mean_velocity_heights(
    const VelPlaneAveraging& vavg,
    std::unique_ptr<ABLMesoscaleInput> const& ncfile)
{
    if (m_forcing_scheme.empty()) {
        return;
    }

    amrex::Real currtime;
    currtime = m_time.current_time();
    const auto& dt = m_time.delta_t();

    amrex::Vector<amrex::Real> error_U(m_nht);
    amrex::Vector<amrex::Real> error_V(m_nht);

    const int numcomp = vavg.ncomp();
    const auto& vavg_lc = vavg.line_centroids();
    const auto& vavg_lavg = vavg.line_average();
    const auto& meso_times = ncfile->meso_times();
    const auto& meso_heights = ncfile->meso_heights();

    for (int i = 0; i < m_nht; i++) {
        const amrex::Real interpolated_u = kynema_sgf::interp::bilinear(
            meso_times, meso_heights, ncfile->meso_u(), currtime, vavg_lc[i]);
        const amrex::Real interpolated_v = kynema_sgf::interp::bilinear(
            meso_times, meso_heights, ncfile->meso_v(), currtime, vavg_lc[i]);
        error_U[i] = interpolated_u - vavg_lavg[static_cast<int>(numcomp * i)];
        error_V[i] = interpolated_v - vavg_lavg[(numcomp * i) + 1];
    }

    if (amrex::toLower(m_forcing_scheme) == "indirect") {
        if (m_update_transition_height) {
            // possible unexpected behaviors, as described in
            // ec5eb95c6ca853ce0fea8488e3f2515a2d6374e7
            m_transition_height = kynema_sgf::interp::linear(
                meso_times, ncfile->meso_transition_height(), currtime);
            amrex::Print() << "current transition height = "
                           << m_transition_height << '\n';

            set_transition_weighting();
            indirect_forcing_init();
        }

        amrex::Array<amrex::Real, 4> ezP_U;
        amrex::Array<amrex::Real, 4> ezP_V;

        // form Z^T W y
        for (int i = 0; i < 4; i++) {
            ezP_U[i] = 0.0_rt;
            ezP_V[i] = 0.0_rt;

            for (int ih = 0; ih < m_nht; ih++) {
                ezP_U[i] = ezP_U[i] + (error_U[ih] * m_W[ih] *
                                       utils::powi(m_zht[ih] * m_scaleFact, i));
                ezP_V[i] = ezP_V[i] + (error_V[ih] * m_W[ih] *
                                       utils::powi(m_zht[ih] * m_scaleFact, i));
            }
        }

        for (int i = 0; i < 4; i++) {
            m_poly_coeff_U[i] = 0.0_rt;
            m_poly_coeff_V[i] = 0.0_rt;
            for (int j = 0; j < 4; j++) {
                m_poly_coeff_U[i] =
                    m_poly_coeff_U[i] + (m_im_zTz(i, j) * ezP_U[j]);
                m_poly_coeff_V[i] =
                    m_poly_coeff_V[i] + (m_im_zTz(i, j) * ezP_V[j]);
            }
        }

        if (m_debug) {
            amrex::Print() << "direct vs indirect velocity error profile"
                           << '\n';
        }
        amrex::Vector<amrex::Real> error_U_direct(m_nht);
        amrex::Vector<amrex::Real> error_V_direct(m_nht);
        for (int ih = 0; ih < m_nht; ih++) {
            error_U_direct[ih] = error_U[ih];
            error_V_direct[ih] = error_V[ih];
            error_U[ih] = 0.0_rt;
            error_V[ih] = 0.0_rt;
            for (int j = 0; j < 4; j++) {
                error_U[ih] =
                    error_U[ih] + (m_poly_coeff_U[j] *
                                   utils::powi(m_zht[ih] * m_scaleFact, j));
                error_V[ih] =
                    error_V[ih] + (m_poly_coeff_V[j] *
                                   utils::powi(m_zht[ih] * m_scaleFact, j));
            }

            if (m_debug) {
                amrex::Print() << m_zht[ih] << " " << error_U_direct[ih] << " "
                               << error_U[ih] << " " << error_V_direct[ih]
                               << " " << error_V[ih] << '\n';
            }
        }

        if (amrex::toLower(m_forcing_transition) == "indirecttodirect") {
            blend_forcings(error_U, error_U_direct, error_U);
            blend_forcings(error_V, error_V_direct, error_V);

            if (m_debug) {
                for (int ih = 0; ih < m_nht; ih++) {
                    amrex::Print() << m_zht[ih] << " " << error_U[ih] << " "
                                   << error_V[ih] << '\n';
                }
            }
        }
    }

    if (forcing_to_constant()) {
        constant_forcing_transition(error_U);
        constant_forcing_transition(error_V);

        if (m_debug) {
            for (int ih = 0; ih < m_nht; ih++) {
                amrex::Print() << m_zht[ih] << " " << error_U[ih] << " "
                               << error_V[ih] << '\n';
            }
        }
    }

    for (int ih = 0; ih < m_nht; ih++) {
        error_U[ih] = error_U[ih] * m_gain_coeff / dt;
        error_V[ih] = error_V[ih] * m_gain_coeff / dt;
        m_err_U[ih] = error_U[ih];
        m_err_V[ih] = error_V[ih];
    }

    amrex::Gpu::copy(
        amrex::Gpu::hostToDevice, error_U.begin(), error_U.end(),
        m_error_meso_avg_U.begin());

    amrex::Gpu::copy(
        amrex::Gpu::hostToDevice, error_V.begin(), error_V.end(),
        m_error_meso_avg_V.begin());
}

void ABLMesoForcingMom::operator()(
    const int lev, const FieldState /*fstate*/, amrex::MultiFab& src_term) const
{
    if (m_forcing_scheme.empty()) {
        return;
    }
    const auto& problo = m_mesh.Geom(lev).ProbLoArray();
    const auto& dx = m_mesh.Geom(lev).CellSizeArray();
    const amrex::Real* vheights_begin =
        (m_tendency) ? m_meso_ht.data() : m_vavg_ht.data();
    const amrex::Real* vheights_end =
        (m_tendency) ? m_meso_ht.end() : m_vavg_ht.end();
    const amrex::Real* u_error_val = m_error_meso_avg_U.data();
    const amrex::Real* v_error_val = m_error_meso_avg_V.data();
    const int idir = (int)m_axis;

    auto const& src_arrs = src_term.arrays();

    amrex::ParallelFor(
        src_term, amrex::IntVect(0), AMREX_SPACEDIM,
        [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k, int n) {
            if (n >= 2) {
                return;
            }
            amrex::IntVect iv(i, j, k);
            const amrex::Real ht =
                problo[idir] + ((iv[idir] + 0.5_rt) * dx[idir]);
            const amrex::Real err =
                (n == 0) ? kynema_sgf::interp::linear(
                               vheights_begin, vheights_end, u_error_val, ht)
                         : kynema_sgf::interp::linear(
                               vheights_begin, vheights_end, v_error_val, ht);
            src_arrs[nbx](i, j, k, n) += err;
        });
}

} // namespace kynema_sgf::pde::icns
