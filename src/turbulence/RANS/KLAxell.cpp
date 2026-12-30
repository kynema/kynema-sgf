#include "src/turbulence/RANS/KLAxell.H"
#include "src/equation_systems/PDEBase.H"
#include "src/turbulence/TurbModelDefs.H"
#include "src/fvm/gradient.H"
#include "src/fvm/strainrate.H"
#include "src/turbulence/turb_utils.H"
#include "src/equation_systems/tke/TKE.H"
#include "AMReX_ParmParse.H"
#include "src/utilities/math_ops.H"

using namespace amrex::literals;

namespace kynema_sgf {
namespace turbulence {

template <typename Transport>
KLAxell<Transport>::KLAxell(CFDSim& sim)
    : TurbModelBase<Transport>(sim)
    , m_vel(sim.repo().get_field("velocity"))
    , m_turb_lscale(sim.repo().declare_field("turb_lscale", 1))
    , m_shear_prod(sim.repo().declare_field("shear_prod", 1))
    , m_buoy_prod(sim.repo().declare_field("buoy_prod", 1))
    , m_dissip(sim.repo().declare_field("dissipation", 1))
    , m_rho(sim.repo().get_field("density"))
    , m_temperature(sim.repo().get_field("temperature"))
{
    auto& tke_eqn =
        sim.pde_manager().register_transport_pde(pde::TKE::pde_name());
    m_tke = &(tke_eqn.fields().field);
    auto& phy_mgr = this->m_sim.physics_manager();
    if (!phy_mgr.contains("ABL")) {
        amrex::Abort("KLAxell model only works with ABL physics");
    }
    {
        amrex::ParmParse pp("ABL");
        // KLAxell and its TKE source KransAxell use one constant surface
        // heat flux
        if (pp.contains("surface_temp_flux_timetable")) {
            amrex::Abort(
                "KLAxell: ABL.surface_temp_flux_timetable cannot be used with "
                "the KLAxell turbulence model, which needs the constant "
                "ABL.surface_temp_flux");
        }
        pp.get("surface_temp_flux", m_surf_flux);
        pp.query("meso_sponge_start", m_meso_sponge_start);
        // The length scale uses the same ABL.kappa as the KransAxell wall
        // boundary condition
        pp.query("kappa", m_kappa);
        if (!(m_kappa > 0.0_rt)) {
            amrex::Abort("KLAxell: ABL.kappa must be > 0");
        }
    }

    {
        amrex::ParmParse pp("incflo");
        pp.queryarr("gravity", m_gravity);
    }

    // TKE source term to be added to PDE
    turb_utils::inject_turbulence_src_terms(
        pde::TKE::pde_name(), {"KransAxell"});
}

template <typename Transport>
void KLAxell<Transport>::parse_model_coeffs()
{
    const std::string coeffs_dict = this->model_name() + "_coeffs";
    amrex::ParmParse pp(coeffs_dict);
    pp.query("Cmu", this->m_Cmu);
    pp.query("Cb_stable", this->m_Cb_stable);
    pp.query("Cb_unstable", this->m_Cb_unstable);
    // The stability functions fix C_mu' = C_mu / (1 + 0.277 Rt) and
    // Pr_t = (1 + 0.193 Rt) / (1 + 0.0302 Rt); these keys were read and
    // never used
    for (const std::string key : {"Cmu_prime", "prandtl"}) {
        if (pp.contains(key)) {
            amrex::Abort(
                coeffs_dict + "." + key +
                " is not used by KLAxell: C_mu' and the turbulent Prandtl "
                "number follow from " +
                coeffs_dict + ".Cmu and the Richardson number. Remove it.");
        }
    }
    if (!(this->m_Cmu > 0.0_rt)) {
        amrex::Abort(coeffs_dict + ".Cmu must be > 0");
    }
    if (!(this->m_Cb_stable > 0.0_rt)) {
        amrex::Abort(coeffs_dict + ".Cb_stable must be > 0");
    }
    if (!(this->m_Cb_unstable > 0.0_rt)) {
        amrex::Abort(coeffs_dict + ".Cb_unstable must be > 0");
    }
}

template <typename Transport>
TurbulenceModel::CoeffsDictType KLAxell<Transport>::model_coeffs() const
{
    return TurbulenceModel::CoeffsDictType{
        {"Cmu", this->m_Cmu},
        {"Cb_stable", this->m_Cb_stable},
        {"Cb_unstable", this->m_Cb_unstable}};
}

template <typename Transport>
void KLAxell<Transport>::post_init_actions()
{
    m_gradT = this->m_sim.repo().create_scratch_field(3, 0);
}

template <typename Transport>
void KLAxell<Transport>::post_regrid_actions()
{
    m_gradT = this->m_sim.repo().create_scratch_field(3, 0);
}

template <typename Transport>
void KLAxell<Transport>::update_turbulent_viscosity(
    const FieldState fstate, const DiffusionType /*unused*/)
{
    BL_PROFILE(
        "kynema-sgf::" + this->identifier() + "::update_turbulent_viscosity");

    fvm::gradient(*m_gradT, m_temperature.state(fstate));
    auto& gradT = *m_gradT;

    const auto& vel = this->m_vel.state(fstate);
    fvm::strainrate(this->m_shear_prod, vel);

    const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> gravity{
        m_gravity[0], m_gravity[1], m_gravity[2]};
    const auto beta = (this->m_transport).beta();
    const amrex::Real Cmu = m_Cmu;
    const amrex::Real Cb_stable = m_Cb_stable;
    const amrex::Real Cb_unstable = m_Cb_unstable;
    auto& mu_turb = this->mu_turb();
    const auto& den = this->m_rho.state(fstate);
    const auto& repo = mu_turb.repo();
    const auto& geom_vec = repo.mesh().Geom();
    const int nlevels = repo.num_active_levels();
    const amrex::Real Rtc = -1.0_rt;
    const amrex::Real Rtmin = -3.0_rt;
    const amrex::Real lambda = 30.0_rt;
    const amrex::Real kappa = m_kappa;
    const amrex::Real surf_flux = m_surf_flux;
    const auto tiny = std::numeric_limits<amrex::Real>::epsilon();
    const amrex::Real lengthscale_switch = m_meso_sponge_start;
    for (int lev = 0; lev < nlevels; ++lev) {
        const auto& geom = geom_vec[lev];
        const auto& problo = repo.mesh().Geom(lev).ProbLoArray();
        const amrex::Real dz = geom.CellSize()[2];

        const auto& mu_arrs = mu_turb(lev).arrays();
        const auto& rho_arrs = den(lev).const_arrays();
        const auto& gradT_arrs = gradT(lev).const_arrays();
        const auto& tlscale_arrs = (this->m_turb_lscale)(lev).arrays();
        const auto& tke_arrs = (*this->m_tke).state(fstate)(lev).arrays();
        const auto& buoy_prod_arrs = (this->m_buoy_prod)(lev).arrays();
        const auto& shear_prod_arrs = (this->m_shear_prod)(lev).arrays();
        const auto& beta_arrs = (*beta)(lev).const_arrays();

        // Add terrain components
        const bool has_terrain =
            this->m_sim.repo().int_field_exists("terrain_blank");
        if (has_terrain) {
            const auto* m_terrain_height =
                &this->m_sim.repo().get_field("terrain_height");
            const auto* m_terrain_blank =
                &this->m_sim.repo().get_int_field("terrain_blank");
            const auto& ht_arrs = (*m_terrain_height)(lev).const_arrays();
            const auto& blank_arrs = (*m_terrain_blank)(lev).const_arrays();
            amrex::ParallelFor(
                mu_turb(lev),
                [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                    amrex::Real stratification =
                        -((gradT_arrs[nbx](i, j, k, 0) * gravity[0]) +
                          (gradT_arrs[nbx](i, j, k, 1) * gravity[1]) +
                          (gradT_arrs[nbx](i, j, k, 2) * gravity[2])) *
                        beta_arrs[nbx](i, j, k);
                    const amrex::Real z = amrex::max<amrex::Real>(
                        problo[2] + ((k + 0.5_rt) * dz) - ht_arrs[nbx](i, j, k),
                        0.5_rt * dz);
                    const amrex::Real lscale_s =
                        (lambda * kappa * z) / (lambda + (kappa * z));
                    const amrex::Real lscale_b =
                        Cb_stable *
                        std::sqrt(
                            tke_arrs[nbx](i, j, k) /
                            amrex::max<amrex::Real>(stratification, tiny));
                    amrex::Real epsilon =
                        utils::powi(Cmu, 3) *
                        std::pow(tke_arrs[nbx](i, j, k), 1.5_rt) /
                        (tlscale_arrs[nbx](i, j, k) + tiny);
                    // k = 0 gives epsilon = 0 and 0/0; every term that uses Rt
                    // is multiplied by sqrt(k) = 0 there, so take Rt = 0
                    amrex::Real Rt =
                        (tke_arrs[nbx](i, j, k) > 0.0_rt)
                            ? utils::powi(tke_arrs[nbx](i, j, k) / epsilon, 2) *
                                  stratification
                            : 0.0_rt;
                    Rt = (Rt > Rtc)
                             ? Rt
                             : amrex::max<amrex::Real>(
                                   Rt, Rt - (utils::powi(Rt - Rtc, 2) /
                                             (Rt + Rtmin - (2.0_rt * Rtc))));
                    tlscale_arrs[nbx](i, j, k) =
                        (stratification > 0)
                            ? std::sqrt(
                                  utils::powi(lscale_s * lscale_b, 2) /
                                  (utils::powi(lscale_s, 2) +
                                   utils::powi(lscale_b, 2)))
                            : lscale_s *
                                  std::sqrt(
                                      1.0_rt -
                                      (utils::powi(Cmu, 6) *
                                       utils::powi(Cb_unstable, -2) * Rt));
                    tlscale_arrs[nbx](i, j, k) =
                        (stratification > 0)
                            ? amrex::min<amrex::Real>(
                                  tlscale_arrs[nbx](i, j, k),
                                  std::sqrt(
                                      Cmu * tke_arrs[nbx](i, j, k) /
                                      stratification))
                            : tlscale_arrs[nbx](i, j, k);
                    tlscale_arrs[nbx](i, j, k) =
                        (std::abs(surf_flux) < 1.0e-5_rt &&
                         z <= lengthscale_switch)
                            ? lscale_s
                            : tlscale_arrs[nbx](i, j, k);
                    Rt = (std::abs(surf_flux) < 1.0e-5_rt &&
                          z <= lengthscale_switch)
                             ? 0.0_rt
                             : Rt;
                    const amrex::Real Cmu_Rt =
                        (Cmu + (0.108_rt * Rt)) /
                        (1.0_rt + (0.308_rt * Rt) +
                         (0.00837_rt * utils::powi(Rt, 2)));
                    mu_arrs[nbx](i, j, k) = rho_arrs[nbx](i, j, k) * Cmu_Rt *
                                            tlscale_arrs[nbx](i, j, k) *
                                            std::sqrt(tke_arrs[nbx](i, j, k)) *
                                            (1.0_rt - blank_arrs[nbx](i, j, k));
                    const amrex::Real Cmu_prime_Rt =
                        Cmu / (1.0_rt + (0.277_rt * Rt));
                    const amrex::Real muPrime =
                        rho_arrs[nbx](i, j, k) * Cmu_prime_Rt *
                        tlscale_arrs[nbx](i, j, k) *
                        std::sqrt(tke_arrs[nbx](i, j, k)) *
                        (1.0_rt - blank_arrs[nbx](i, j, k));
                    buoy_prod_arrs[nbx](i, j, k) =
                        -(muPrime / rho_arrs[nbx](i, j, k)) * stratification;
                    shear_prod_arrs[nbx](i, j, k) *=
                        shear_prod_arrs[nbx](i, j, k) *
                        (mu_arrs[nbx](i, j, k) / rho_arrs[nbx](i, j, k));
                });
        } else {
            amrex::ParallelFor(
                mu_turb(lev),
                [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                    amrex::Real stratification =
                        -((gradT_arrs[nbx](i, j, k, 0) * gravity[0]) +
                          (gradT_arrs[nbx](i, j, k, 1) * gravity[1]) +
                          (gradT_arrs[nbx](i, j, k, 2) * gravity[2])) *
                        beta_arrs[nbx](i, j, k);
                    const amrex::Real z = problo[2] + ((k + 0.5_rt) * dz);
                    // Distance from the wall at prob_lo[2]
                    const amrex::Real zwall = (k + 0.5_rt) * dz;
                    const amrex::Real lscale_s =
                        (lambda * kappa * zwall) / (lambda + (kappa * zwall));
                    const amrex::Real lscale_b =
                        Cb_stable *
                        std::sqrt(
                            tke_arrs[nbx](i, j, k) /
                            amrex::max<amrex::Real>(stratification, tiny));
                    amrex::Real epsilon =
                        utils::powi(Cmu, 3) *
                        std::pow(tke_arrs[nbx](i, j, k), 1.5_rt) /
                        (tlscale_arrs[nbx](i, j, k) + tiny);
                    // k = 0 gives epsilon = 0 and 0/0; every term that uses Rt
                    // is multiplied by sqrt(k) = 0 there, so take Rt = 0
                    amrex::Real Rt =
                        (tke_arrs[nbx](i, j, k) > 0.0_rt)
                            ? utils::powi(tke_arrs[nbx](i, j, k) / epsilon, 2) *
                                  stratification
                            : 0.0_rt;
                    Rt = (Rt > Rtc)
                             ? Rt
                             : amrex::max<amrex::Real>(
                                   Rt, Rt - (utils::powi(Rt - Rtc, 2) /
                                             (Rt + Rtmin - (2.0_rt * Rtc))));
                    tlscale_arrs[nbx](i, j, k) =
                        (stratification > 0)
                            ? std::sqrt(
                                  utils::powi(lscale_s * lscale_b, 2) /
                                  (utils::powi(lscale_s, 2) +
                                   utils::powi(lscale_b, 2)))
                            : lscale_s *
                                  std::sqrt(
                                      1.0_rt -
                                      (utils::powi(Cmu, 6) *
                                       utils::powi(Cb_unstable, -2) * Rt));
                    tlscale_arrs[nbx](i, j, k) =
                        (stratification > 0)
                            ? amrex::min<amrex::Real>(
                                  tlscale_arrs[nbx](i, j, k),
                                  std::sqrt(
                                      Cmu * tke_arrs[nbx](i, j, k) /
                                      stratification))
                            : tlscale_arrs[nbx](i, j, k);
                    tlscale_arrs[nbx](i, j, k) =
                        (std::abs(surf_flux) < 1.0e-5_rt &&
                         z <= lengthscale_switch)
                            ? lscale_s
                            : tlscale_arrs[nbx](i, j, k);
                    Rt = (std::abs(surf_flux) < 1.0e-5_rt &&
                          z <= lengthscale_switch)
                             ? 0.0_rt
                             : Rt;
                    const amrex::Real Cmu_Rt =
                        (Cmu + (0.108_rt * Rt)) /
                        (1.0_rt + (0.308_rt * Rt) +
                         (0.00837_rt * utils::powi(Rt, 2)));
                    mu_arrs[nbx](i, j, k) = rho_arrs[nbx](i, j, k) * Cmu_Rt *
                                            tlscale_arrs[nbx](i, j, k) *
                                            std::sqrt(tke_arrs[nbx](i, j, k));
                    const amrex::Real Cmu_prime_Rt =
                        Cmu / (1.0_rt + (0.277_rt * Rt));
                    const amrex::Real muPrime =
                        rho_arrs[nbx](i, j, k) * Cmu_prime_Rt *
                        tlscale_arrs[nbx](i, j, k) *
                        std::sqrt(tke_arrs[nbx](i, j, k));
                    buoy_prod_arrs[nbx](i, j, k) =
                        -(muPrime / rho_arrs[nbx](i, j, k)) * stratification;
                    shear_prod_arrs[nbx](i, j, k) *=
                        shear_prod_arrs[nbx](i, j, k) *
                        (mu_arrs[nbx](i, j, k) / rho_arrs[nbx](i, j, k));
                });
        }
    }
    amrex::Gpu::streamSynchronize();

    mu_turb.fillpatch(this->m_sim.time().current_time());
}

template <typename Transport>
void KLAxell<Transport>::update_alphaeff(
    Field& alphaeff, const FieldState fstate)
{

    BL_PROFILE("kynema-sgf::" + this->identifier() + "::update_alphaeff");
    auto lam_alpha = (this->m_transport).alpha();
    auto& mu_turb = this->m_mu_turb;
    auto& repo = mu_turb.repo();

    fvm::gradient(*m_gradT, m_temperature.state(fstate));
    auto& gradT = *m_gradT;
    const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> gravity{
        m_gravity[0], m_gravity[1], m_gravity[2]};
    const auto beta = (this->m_transport).beta();
    const amrex::Real Cmu = m_Cmu;
    const int nlevels = repo.num_active_levels();
    for (int lev = 0; lev < nlevels; ++lev) {
        const auto& muturb_arrs = mu_turb(lev).arrays();
        const auto& alphaeff_arrs = alphaeff(lev).arrays();
        const auto& lam_diff_arrs = (*lam_alpha)(lev).arrays();
        const auto& tke_arrs = (*this->m_tke).state(fstate)(lev).arrays();
        const auto& gradT_arrs = gradT(lev).const_arrays();
        const auto& tlscale_arrs = (this->m_turb_lscale)(lev).arrays();
        const auto& beta_arrs = (*beta)(lev).const_arrays();
        const amrex::Real Rtc = -1.0_rt;
        const amrex::Real Rtmin = -3.0_rt;
        amrex::ParallelFor(
            mu_turb(lev), [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                amrex::Real stratification =
                    -((gradT_arrs[nbx](i, j, k, 0) * gravity[0]) +
                      (gradT_arrs[nbx](i, j, k, 1) * gravity[1]) +
                      (gradT_arrs[nbx](i, j, k, 2) * gravity[2])) *
                    beta_arrs[nbx](i, j, k);
                // k = 0 (with l = 0 in a stable cell, as the viscosity
                // update leaves it) gives 0/0; mu_t = 0 there, so take
                // Rt = 0. With k > 0 and l = 0, epsilon is infinite and
                // Rt = 0 as well. Neither division is evaluated.
                const amrex::Real tke = tke_arrs[nbx](i, j, k);
                const amrex::Real lscale = tlscale_arrs[nbx](i, j, k);
                amrex::Real Rt = 0.0_rt;
                if ((tke > 0.0_rt) && (lscale > 0.0_rt)) {
                    const amrex::Real epsilon =
                        utils::powi(Cmu, 3) * std::pow(tke, 1.5_rt) / lscale;
                    Rt = utils::powi(tke / epsilon, 2) * stratification;
                }
                Rt = (Rt > Rtc) ? Rt
                                : amrex::max<amrex::Real>(
                                      Rt, Rt - (utils::powi(Rt - Rtc, 2) /
                                                (Rt + Rtmin - (2.0_rt * Rtc))));
                const amrex::Real prandtlRt =
                    (1.0_rt + (0.193_rt * Rt)) / (1.0_rt + (0.0302_rt * Rt));
                alphaeff_arrs[nbx](i, j, k) =
                    lam_diff_arrs[nbx](i, j, k) +
                    (muturb_arrs[nbx](i, j, k) / prandtlRt);
            });
    }
    amrex::Gpu::streamSynchronize();

    alphaeff.fillpatch(this->m_sim.time().current_time());
}

template <typename Transport>
void KLAxell<Transport>::update_scalar_diff(
    Field& deff, const std::string& name)
{
    BL_PROFILE("kynema-sgf::" + this->identifier() + "::update_scalar_diff");

    if (name == pde::TKE::var_name()) {
        auto& mu_turb = this->mu_turb();
        deff.setVal(0.0_rt);
        field_ops::saxpy(
            deff, 2.0_rt, mu_turb, 0, 0, deff.num_comp(), deff.num_grow());
    } else {
        amrex::Abort(
            "KLAxell:update_scalar_diff not implemented for field " + name);
    }
}

template <typename Transport>
void KLAxell<Transport>::post_advance_work()
{
    BL_PROFILE("kynema-sgf::" + this->identifier() + "::post_advance_work");
}

} // namespace turbulence

INSTANTIATE_TURBULENCE_MODEL(KLAxell);

} // namespace kynema_sgf
