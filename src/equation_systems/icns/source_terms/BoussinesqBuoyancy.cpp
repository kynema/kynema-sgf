#include "src/equation_systems/icns/source_terms/BoussinesqBuoyancy.H"
#include "src/CFDSim.H"
#include "src/core/FieldUtils.H"

#include "AMReX_ParmParse.H"

namespace kynema_sgf::pde::icns {

BoussinesqBuoyancy::BoussinesqBuoyancy(const CFDSim& sim)
    : m_temperature(sim.repo().get_field("temperature"))
    , m_transport(sim.transport_model())
{
    amrex::ParmParse pp_incflo("incflo");
    pp_incflo.queryarr("gravity", m_gravity);
}

BoussinesqBuoyancy::~BoussinesqBuoyancy() = default;

void BoussinesqBuoyancy::operator()(
    const int lev, const FieldState fstate, amrex::MultiFab& src_term) const
{
    // Built on the grids of this call: a field kept from an earlier call
    // would keep the old grids after a regrid
    amrex::MultiFab beta(src_term.boxArray(), src_term.DistributionMap(), 1, 0);
    amrex::MultiFab ref_theta(
        src_term.boxArray(), src_term.DistributionMap(), 1, 0);
    m_transport.beta_fill(lev, beta);
    m_transport.ref_theta_fill(lev, ref_theta);

    const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> gravity{
        m_gravity[0], m_gravity[1], m_gravity[2]};

    auto const& src_arrs = src_term.arrays();
    auto const& temp_arrs =
        m_temperature.state(field_impl::phi_state(fstate))(lev).const_arrays();
    auto const& beta_arrs = beta.const_arrays();
    auto const& ref_arrs = ref_theta.const_arrays();

    amrex::ParallelFor(
        src_term, amrex::IntVect(0), AMREX_SPACEDIM,
        [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k, int n) {
            const amrex::Real T = temp_arrs[nbx](i, j, k, 0);
            const amrex::Real T0 = ref_arrs[nbx](i, j, k);
            const amrex::Real fac = beta_arrs[nbx](i, j, k) * (T0 - T);
            src_arrs[nbx](i, j, k, n) += gravity[n] * fac;
        });
    // beta and ref_theta are freed on return; the kernel above reads them
    amrex::Gpu::streamSynchronize();
}

} // namespace kynema_sgf::pde::icns
