#include "src/equation_systems/temperature/source_terms/ABLMesoForcingTemp.H"
#include "src/CFDSim.H"
#include "src/wind_energy/ABL.H"
#include "src/core/FieldUtils.H"
#include "src/utilities/ncutils/nc_interface.H"
#include "src/utilities/index_operations.H"
#include "src/utilities/linear_interpolation.H"
#include "src/utilities/math_ops.H"
#include "AMReX_ParmParse.H"
#include "AMReX_Print.H"
#include <memory>

using namespace amrex::literals;

namespace kynema_sgf::pde::temperature {

ABLMesoForcingTemp::ABLMesoForcingTemp(const CFDSim& sim)
    : ABLMesoscaleForcing(sim, identifier())
{
    const auto& abl = sim.physics_manager().get<kynema_sgf::ABL>();
    abl.register_meso_temp_forcing(this);
    abl.abl_statistics().register_meso_temp_forcing(this);

    if (!abl.abl_meso_file().is_tendency_forcing()) {
        m_tendency = false;
        mean_temperature_init(
            abl.abl_statistics().theta_profile_fine(), abl.abl_meso_file());
    } else {
        m_tendency = true;
        mean_temperature_init(abl.abl_meso_file());
    }

    if ((amrex::toLower(m_forcing_scheme) == "indirect") &&
        !m_update_transition_height) {
        indirect_forcing_init(); // do this once
    }
}

ABLMesoForcingTemp::~ABLMesoForcingTemp() = default;

void ABLMesoForcingTemp::mean_temperature_init(const ABLMesoscaleInput& ncfile)
{
    const int num_meso_ht = ncfile.nheights();
    // Zero until the first update in ABL::pre_advance_work: the initial
    // iterations apply this source term before that
    m_error_meso_avg_theta.resize(num_meso_ht, 0.0_rt);
    m_meso_theta_vals.resize(num_meso_ht);
    m_meso_ht.resize(num_meso_ht);
    m_err_Theta.resize(num_meso_ht);
    m_forcing_ht = ncfile.meso_heights();

    amrex::Gpu::copy(
        amrex::Gpu::hostToDevice, ncfile.meso_heights().begin(),
        ncfile.meso_heights().end(), m_meso_ht.begin());
}
void ABLMesoForcingTemp::mean_temperature_init(
    const FieldPlaneAveraging& tavg, const ABLMesoscaleInput& ncfile)
{
    const int num_meso_ht = ncfile.nheights();
    m_nht = tavg.ncell_line();

    m_axis = tavg.axis();

    m_zht.resize(m_nht);
    m_theta_ht.resize(m_nht);
    m_err_Theta.resize(m_nht);
    // Zero until the first update in ABL::pre_advance_work: the initial
    // iterations apply this source term before that
    m_error_meso_avg_theta.resize(m_nht, 0.0_rt);

    amrex::Gpu::copy(
        amrex::Gpu::hostToDevice, tavg.line_centroids().begin(),
        tavg.line_centroids().end(), m_theta_ht.begin());

    std::copy(
        tavg.line_centroids().begin(), tavg.line_centroids().end(),
        m_zht.begin());
    m_forcing_ht = tavg.line_centroids();

    m_meso_theta_vals.resize(num_meso_ht);
    m_meso_ht.resize(num_meso_ht);

    amrex::Gpu::copy(
        amrex::Gpu::hostToDevice, ncfile.meso_heights().begin(),
        ncfile.meso_heights().end(), m_meso_ht.begin());
}

amrex::Real ABLMesoForcingTemp::mean_temperature_heights(
    std::unique_ptr<ABLMesoscaleInput> const& ncfile)
{

    amrex::Real currtime;
    currtime = m_time.current_time();

    const amrex::Real interpTflux = kynema_sgf::interp::linear(
        ncfile->meso_times(), ncfile->meso_tflux(), currtime);

    if (m_forcing_scheme.empty()) {
        // no temperature profile assimilation
        return interpTflux;
    }

    const int num_meso_ht = ncfile->nheights();

    amrex::Vector<amrex::Real> time_interpolated_theta(num_meso_ht);

    for (int i = 0; i < num_meso_ht; i++) {
        time_interpolated_theta[i] = kynema_sgf::interp::linear(
            ncfile->meso_times(), ncfile->meso_temp(), currtime, num_meso_ht,
            i);
    }

    amrex::Gpu::copy(
        amrex::Gpu::hostToDevice, time_interpolated_theta.begin(),
        time_interpolated_theta.end(), m_error_meso_avg_theta.begin());

    for (int ih = 0; ih < num_meso_ht; ih++) {
        m_err_Theta[ih] = time_interpolated_theta[ih];
    }

    return interpTflux;
}

amrex::Real ABLMesoForcingTemp::mean_temperature_heights(
    const FieldPlaneAveraging& tavg,
    std::unique_ptr<ABLMesoscaleInput> const& ncfile)
{
    amrex::Real currtime;
    currtime = m_time.current_time();
    const auto& dt = m_time.delta_t();

    const amrex::Real interpTflux = kynema_sgf::interp::linear(
        ncfile->meso_times(), ncfile->meso_tflux(), currtime);

    if (m_forcing_scheme.empty()) {
        // no temperature profile assimilation
        return interpTflux;
    }

    amrex::Vector<amrex::Real> error_T(m_nht);

    for (int i = 0; i < m_nht; i++) {
        const amrex::Real interpolated_theta = kynema_sgf::interp::bilinear(

            ncfile->meso_times(), ncfile->meso_heights(), ncfile->meso_temp(),
            currtime, tavg.line_centroids()[i]);
        error_T[i] = interpolated_theta - tavg.line_average()[i];
    }

    if (amrex::toLower(m_forcing_scheme) == "indirect") {
        if (m_update_transition_height) {
            // possible unexpected behaviors, as described in
            // ec5eb95c6ca853ce0fea8488e3f2515a2d6374e7
            // First the index in time

            m_transition_height = kynema_sgf::interp::linear(
                ncfile->meso_times(), ncfile->meso_transition_height(),
                currtime);
            amrex::Print() << "current transition height = "
                           << m_transition_height << '\n';

            set_transition_weighting();
            indirect_forcing_init();
        }

        amrex::Array<amrex::Real, 4> ezP_T;

        // form Z^T W y
        for (int i = 0; i < 4; i++) {
            ezP_T[i] = 0.0_rt;

            for (int ih = 0; ih < m_nht; ih++) {
                ezP_T[i] = ezP_T[i] + (error_T[ih] * m_W[ih] *
                                       utils::powi(m_zht[ih] * m_scaleFact, i));
            }
        }

        for (int i = 0; i < 4; i++) {
            m_poly_coeff_theta[i] = 0.0_rt;
            for (int j = 0; j < 4; j++) {
                m_poly_coeff_theta[i] =
                    m_poly_coeff_theta[i] + (m_im_zTz(i, j) * ezP_T[j]);
            }
        }

        if (m_debug) {
            amrex::Print() << "direct vs indirect temperature error profile"
                           << '\n';
        }
        amrex::Vector<amrex::Real> error_T_direct(m_nht);
        for (int ih = 0; ih < m_nht; ih++) {
            error_T_direct[ih] = error_T[ih];
            error_T[ih] = 0.0_rt;
            for (int j = 0; j < 4; j++) {
                error_T[ih] =
                    error_T[ih] + (m_poly_coeff_theta[j] *
                                   utils::powi(m_zht[ih] * m_scaleFact, j));
            }

            if (m_debug) {
                amrex::Print() << m_zht[ih] << " " << error_T_direct[ih] << " "
                               << error_T[ih] << '\n';
            }
        }

        if (amrex::toLower(m_forcing_transition) == "indirecttodirect") {
            blend_forcings(error_T, error_T_direct, error_T);

            if (m_debug) {
                for (int ih = 0; ih < m_nht; ih++) {
                    amrex::Print() << m_zht[ih] << " " << error_T[ih] << '\n';
                }
            }
        }
    }

    if (forcing_to_constant()) {
        constant_forcing_transition(error_T);

        if (m_debug) {
            for (int ih = 0; ih < m_nht; ih++) {
                amrex::Print() << m_zht[ih] << " " << error_T[ih] << '\n';
            }
        }
    }

    for (int ih = 0; ih < m_nht; ih++) {
        error_T[ih] = error_T[ih] * m_gain_coeff / dt;
        m_err_Theta[ih] = error_T[ih];
    }

    amrex::Gpu::copy(
        amrex::Gpu::hostToDevice, error_T.begin(), error_T.end(),
        m_error_meso_avg_theta.begin());

    return interpTflux;
}

void ABLMesoForcingTemp::operator()(
    const int lev, const FieldState /*fstate*/, amrex::MultiFab& src_term) const
{
    if (m_forcing_scheme.empty()) {
        return;
    }

    const auto& problo = m_mesh.Geom(lev).ProbLoArray();
    const auto& dx = m_mesh.Geom(lev).CellSizeArray();

    const amrex::Real* theights_begin =
        (m_tendency) ? m_meso_ht.data() : m_theta_ht.data();
    const amrex::Real* theights_end =
        (m_tendency) ? m_meso_ht.end() : m_theta_ht.end();
    const amrex::Real* theta_error_val = m_error_meso_avg_theta.data();

    const int idir = (int)m_axis;

    auto const& src_arrs = src_term.arrays();

    amrex::ParallelFor(
        src_term, amrex::IntVect(0), 1,
        [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k, int) {
            amrex::IntVect iv(i, j, k);
            const amrex::Real ht =
                problo[idir] + ((iv[idir] + 0.5_rt) * dx[idir]);
            const amrex::Real theta_err = kynema_sgf::interp::linear(
                theights_begin, theights_end, theta_error_val, ht);

            src_arrs[nbx](i, j, k, 0) += theta_err;
        });
}

} // namespace kynema_sgf::pde::temperature
