#include "src/turbulence/RANS/KLAxell.H"
#include "src/wind_energy/SurfaceStability.H"
#include "src/equation_systems/PDEBase.H"
#include "src/turbulence/TurbModelDefs.H"
#include "src/fvm/gradient.H"
#include "src/fvm/strainrate.H"
#include "src/turbulence/turb_utils.H"
#include "src/equation_systems/tke/TKE.H"
#include "AMReX_ParmParse.H"
#include "src/utilities/math_ops.H"
#include "src/physics/TerrainDrag.H"
#include "src/utilities/io_utils.H"
#include "src/utilities/linear_interpolation.H"
#include "src/utilities/trig_ops.H"

#include <algorithm>

using namespace amrex::literals;

namespace kynema_sgf {
namespace turbulence {

namespace {
//! Derivative at the first of three points p0, p1, p2 spaced s and t along
//! the direction away from a wall, from the quadratic through them. For
//! s = t = dx it is the stencil of flat ground at its bottom wall for a
//! tangential velocity: the zlo stencil (p1 / 3 + p0 - 4 g / 3) / dx with the
//! hoextrap ghost g = (15 p0 - 10 p1 + 3 p2) / 8, i.e.
//! (-3 p0 + 4 p1 - p2) / (2 dx).
AMREX_GPU_DEVICE AMREX_FORCE_INLINE amrex::Real one_sided_derivative(
    const amrex::Real p0,
    const amrex::Real p1,
    const amrex::Real p2,
    const amrex::Real s,
    const amrex::Real t)
{
    return (-((2.0_rt * s) + t) / (s * (s + t)) * p0) +
           ((s + t) / (s * t) * p1) - (s / ((s + t) * t) * p2);
}

//! Derivative at distance a from a wall where the value is zero, from the
//! quadratic through the wall, the point p0 and the next point p1 at a + s.
//! For a = dx / 2 and s = dx it is the stencil of flat ground at its bottom
//! wall for the wall-normal velocity, whose ghost holds the zero wall value:
//! (p1 / 3 + p0) / dx.
AMREX_GPU_DEVICE AMREX_FORCE_INLINE amrex::Real zero_wall_derivative(
    const amrex::Real p0,
    const amrex::Real p1,
    const amrex::Real a,
    const amrex::Real s)
{
    return ((s - a) / (a * s) * p0) + (a / ((a + s) * s) * p1);
}

//! Strain-rate magnitude sqrt(2 S_ij S_ij) of cell (i, j, k) as
//! fvm::strainrate computes it, except toward terrain. side[2 d] (low) and
//! side[2 d + 1] (high) are 0 for a fluid neighbor, 1 for a blanked cell and
//! 2 for a non-periodic domain face. Toward a blanked cell the derivative
//! takes the stencil flat ground uses at its bottom wall, the wall being the
//! face between the two cells: one-sided over the fluid cells for a
//! tangential component, through the zero wall value for the normal one.
//! Toward a domain face it keeps the boundary stencil of fvm::strainrate;
//! between two blanked cells the derivative is zero.
AMREX_GPU_DEVICE AMREX_FORCE_INLINE amrex::Real wall_strain_rate(
    amrex::Array4<amrex::Real const> const& vel,
    const int i,
    const int j,
    const int k,
    const amrex::GpuArray<int, 2 * AMREX_SPACEDIM>& side,
    const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& dx)
{
    // g[c][d] = d u_c / d x_d
    amrex::Real g[AMREX_SPACEDIM][AMREX_SPACEDIM];
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        const int di = (d == 0) ? 1 : 0;
        const int dj = (d == 1) ? 1 : 0;
        const int dk = (d == 2) ? 1 : 0;
        const int lo = side[2 * d];
        const int hi = side[(2 * d) + 1];
        for (int c = 0; c < AMREX_SPACEDIM; ++c) {
            const amrex::Real p0 = vel(i, j, k, c);
            const amrex::Real pp = vel(i + di, j + dj, k + dk, c);
            const amrex::Real pm = vel(i - di, j - dj, k - dk, c);
            amrex::Real grad = 0.0_rt;
            if (lo == 2) {
                grad = ((pp / 3.0_rt) + p0 - (4.0_rt / 3.0_rt * pm)) / dx[d];
            } else if (hi == 2) {
                grad = ((4.0_rt / 3.0_rt * pp) - p0 - (pm / 3.0_rt)) / dx[d];
            } else if ((lo == 1) && (hi == 1)) {
                grad = 0.0_rt;
            } else if (lo == 1) {
                grad =
                    (c == d)
                        ? zero_wall_derivative(p0, pp, 0.5_rt * dx[d], dx[d])
                        : one_sided_derivative(
                              p0, pp,
                              vel(i + (2 * di), j + (2 * dj), k + (2 * dk), c),
                              dx[d], dx[d]);
            } else if (hi == 1) {
                grad = -(
                    (c == d)
                        ? zero_wall_derivative(p0, pm, 0.5_rt * dx[d], dx[d])
                        : one_sided_derivative(
                              p0, pm,
                              vel(i - (2 * di), j - (2 * dj), k - (2 * dk), c),
                              dx[d], dx[d]));
            } else {
                grad = 0.5_rt * (pp - pm) / dx[d];
            }
            g[c][d] = grad;
        }
    }
    return std::sqrt(
        (2.0_rt * g[0][0] * g[0][0]) + (2.0_rt * g[1][1] * g[1][1]) +
        (2.0_rt * g[2][2] * g[2][2]) +
        ((g[0][1] + g[1][0]) * (g[0][1] + g[1][0])) +
        ((g[1][2] + g[2][1]) * (g[1][2] + g[2][1])) +
        ((g[2][0] + g[0][2]) * (g[2][0] + g[0][2])));
}
} // namespace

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
    , m_meso_sponge_start(pde::default_meso_sponge_start)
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
        pp.get("surface_temp_flux", m_surf_flux);
        pp.query("meso_sponge_start", m_meso_sponge_start);
    }
    // The friction velocity comes from ABL.monin_obukhov_length and the TKE
    // boundary condition from ABL.surface_temp_flux, both taken from the same
    // 1-D RANS solution. With ABL.surface_stability_type = heat_flux the
    // terrain-drag cells (terrain_face_stress, terrain_face_heat_flux) solve
    // the surface layer for that flux instead; the other surface types
    // abort
    {
        const auto stability = surface_stability::parse(
            identifier(), this->m_transport.reference_temperature());
        surface_stability::require_obukhov_length_or_heat_flux(
            stability, identifier());
        // The length scale uses the same ABL.kappa as the KransAxell wall
        // boundary condition; parse() aborts unless it is > 0
        m_kappa = stability.kappa;
        m_stability = stability;
    }
    {
        // Near-wall options for TerrainDrag: all off with the original
        // wall treatment (default), all on with the improved one, and each
        // can be set on its own
        const bool improved = terraindrag::improved_wall_treatment();
        m_terrain_wall_stencil = improved;
        m_terrain_blanked_face_length = improved;
        m_terrain_face_stress = improved;
        m_terrain_face_heat_flux = improved;
        amrex::ParmParse pp("KLAxell");
        pp.query("terrain_wall_stencil", m_terrain_wall_stencil);
        pp.query("terrain_blanked_face_length", m_terrain_blanked_face_length);
        pp.query("terrain_face_stress", m_terrain_face_stress);
        pp.query("terrain_face_heat_flux", m_terrain_face_heat_flux);

        const bool any_option =
            m_terrain_wall_stencil || m_terrain_blanked_face_length ||
            m_terrain_face_stress || m_terrain_face_heat_flux;
        // TerrainDrag declares terrain_drag before the turbulence model is
        // built; the kernels gate on the same field
        if (any_option &&
            !this->m_sim.repo().int_field_exists("terrain_drag")) {
            amrex::Abort(
                "KLAxell.terrain_* and TerrainDrag.wall_treatment = improved "
                "need TerrainDrag in incflo.physics");
        }
        // Without ABL.wall_het_model = mol there is no Obukhov length
        if (m_terrain_face_heat_flux && !m_stability.non_neutral) {
            if (pp.contains("terrain_face_heat_flux")) {
                amrex::Abort(
                    "KLAxell.terrain_face_heat_flux needs ABL.wall_het_model "
                    "= mol");
            }
            m_terrain_face_heat_flux = false;
        }
        // In the ocean-wave mode of TerrainDrag the blanking follows the
        // wave volume fraction, not the terrain height, so the blanked face
        // cannot be found from terrain_height
        const bool waves =
            this->m_sim.physics_manager().contains("OceanWaves") &&
            !this->m_sim.repo().field_exists("vof");
        if (m_terrain_blanked_face_length && waves) {
            if (pp.contains("terrain_blanked_face_length")) {
                amrex::Abort(
                    "KLAxell.terrain_blanked_face_length is not available "
                    "in the ocean-wave mode of TerrainDrag");
            }
            m_terrain_blanked_face_length = false;
        }
    }

    {
        amrex::ParmParse pp("incflo");
        pp.queryarr("gravity", m_gravity);
    }

    // TKE source term to be added to PDE
    turb_utils::inject_turbulence_src_terms(
        pde::TKE::pde_name(), {"KransAxell"});

    m_canopy = forestdrag::parse_canopy_turbulence();
}

template <typename Transport>
void KLAxell<Transport>::set_amrterrain_length()
{
    // z0 as the wall model reads it (ABLWallFunction: the aerodynamic length
    // when the aerodynamic and thermal lengths are both given). |f| from
    // CoriolisForcing and G from GeostrophicForcing.geostrophic_wind when
    // those momentum sources are active; without either, l_max is its 100 m
    // cap.
    {
        amrex::ParmParse pp("ABL");
        pp.query("surface_roughness_z0", m_lscale_z0);
        if (pp.contains("aerodynamic_roughness_length") &&
            pp.contains("thermal_roughness_length")) {
            pp.query("aerodynamic_roughness_length", m_lscale_z0);
        }
    }
    if (!(m_lscale_z0 > 0.0_rt) || !std::isfinite(m_lscale_z0)) {
        amrex::Abort(
            "KLAxell: ABL.surface_roughness_z0 must be finite and > 0 for "
            "KLAxell_coeffs.length_scale_type = amrterrain");
    }
    amrex::Vector<std::string> sources;
    {
        amrex::ParmParse pp("ICNS");
        pp.queryarr("source_terms", sources);
    }
    const auto uses = [&sources](const std::string& name) {
        return std::find(sources.begin(), sources.end(), name) != sources.end();
    };
    amrex::Real fcor = 0.0_rt;
    if (uses("CoriolisForcing")) {
        amrex::ParmParse pp("CoriolisForcing");
        amrex::Real latitude = 0.0_rt;
        amrex::Real period = 86164.091_rt;
        pp.get("latitude", latitude);
        pp.query("rotational_time_period", period);
        fcor = 2.0_rt * utils::two_pi() / period *
               std::sin(utils::radians(latitude));
    }
    amrex::Real gspeed = -1.0_rt;
    if (uses("GeostrophicForcing")) {
        amrex::ParmParse pp("GeostrophicForcing");
        amrex::Vector<amrex::Real> g;
        pp.queryarr("geostrophic_wind", g);
        if (g.size() >= 2) {
            gspeed = std::sqrt((g[0] * g[0]) + (g[1] * g[1]));
        } else {
            // e.g. GeostrophicForcing.geostrophic_wind_timetable: no single G
            amrex::Abort(
                "KLAxell: KLAxell_coeffs.length_scale_type = amrterrain needs "
                "GeostrophicForcing.geostrophic_wind (a time table gives no "
                "single G); use length_scale_type = lambda30 or a "
                "length_scale_file");
        }
    }
    constexpr amrex::Real lmax_cap = 100.0_rt;
    m_lscale_lmax = lmax_cap;
    if ((gspeed >= 0.0_rt) && (std::abs(fcor) > 0.0_rt)) {
        m_lscale_lmax =
            amrex::min(0.00027_rt * gspeed / std::abs(fcor), lmax_cap);
    }
    if (!(m_lscale_lmax > 0.0_rt)) {
        amrex::Abort(
            "KLAxell: KLAxell_coeffs.length_scale_type = amrterrain needs "
            "GeostrophicForcing.geostrophic_wind with a horizontal speed > 0");
    }
    amrex::Print() << "KLAxell: amrterrain surface length scale, z0 = "
                   << m_lscale_z0 << " m, l_max = " << m_lscale_lmax << " m"
                   << std::endl;
}

template <typename Transport>
void KLAxell<Transport>::parse_model_coeffs()
{
    const std::string coeffs_dict = this->model_name() + "_coeffs";
    amrex::ParmParse pp(coeffs_dict);
    pp.query("Cmu", this->m_Cmu);
    pp.query("Cb_stable", this->m_Cb_stable);
    pp.query("Cb_unstable", this->m_Cb_unstable);
    pp.query("legacy_alphaeff", m_legacy_alphaeff);
    // The stability functions fix C_mu' = C_mu / (1 + 0.277 Rt) and
    // Pr_t = (1 + 0.193 Rt) / (1 + 0.0302 Rt); these keys were read and
    // never used
    for (const std::string key : {"Cmu_prime", "prandtl"}) {
        if (pp.contains(key.c_str())) {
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
    // Schmidt number of k: TKE diffusivity mu_t / sigma_k. 0.5 (default,
    // 2 mu_t) keeps the earlier answers; 1.0 is Axell and Liungman (2001)
    // and the amrTerrain 1-D column.
    pp.query("sigma_k", m_sigma_k);
    if (!(m_sigma_k > 0.0_rt) || !std::isfinite(m_sigma_k)) {
        amrex::Abort(coeffs_dict + ".sigma_k must be finite and > 0");
    }
    // Long-tail stable mixing in stable cells (ECMWF long-tail functions),
    // the asymptotic mixing length in m; 0 (default): off
    pp.query("long_tail_length", m_lt_length);
    if (!(m_lt_length >= 0.0_rt) || !std::isfinite(m_lt_length)) {
        amrex::Abort(
            coeffs_dict + ".long_tail_length = " + std::to_string(m_lt_length) +
            ": must be finite and >= 0 (m)");
    }
    if (m_lt_length > 0.0_rt && m_legacy_alphaeff) {
        amrex::Abort(
            coeffs_dict + ".long_tail_length needs " + coeffs_dict +
            ".legacy_alphaeff = false: the legacy heat diffusivity recomputes "
            "Pr_t and would not carry the long-tail K_h");
    }
    // Surface length scale l_s(z), z the height above the ground
    // (KLAxell_coeffs.length_scale_type):
    //  amrterrain: 1/l_s^2 = 1/(kappa (z + z0))^2 + 1/l_max^2,
    //      l_max = min(0.00027 G / |f|, 100 m): the length of the amrTerrain
    //      1-D column;
    //  lambda30 (default): lambda kappa z / (lambda + kappa z), lambda = 30 m,
    //      the earlier fixed form;
    //  table: l_s(z) from KLAxell_coeffs.length_scale_file, which selects it
    //      by default.
    std::string lscale_file;
    pp.query("length_scale_file", lscale_file);
    std::string lscale_type = lscale_file.empty() ? "lambda30" : "table";
    pp.query("length_scale_type", lscale_type);
    if (lscale_type == "amrterrain") {
        m_lscale_type = LengthScaleType::amrterrain;
    } else if (lscale_type == "lambda30") {
        m_lscale_type = LengthScaleType::lambda30;
    } else if (lscale_type == "table") {
        m_lscale_type = LengthScaleType::table;
    } else {
        amrex::Abort(
            coeffs_dict + ".length_scale_type = " + lscale_type +
            ": must be amrterrain, lambda30 or table");
    }
    if ((m_lscale_type == LengthScaleType::table) == lscale_file.empty()) {
        amrex::Abort(
            coeffs_dict +
            ".length_scale_file must be given with, and only "
            "with, " +
            coeffs_dict + ".length_scale_type = table");
    }
    if (m_lscale_type == LengthScaleType::amrterrain) {
        set_amrterrain_length();
    }
    if (!lscale_file.empty()) {
        const auto tab = ioutils::read_length_scale_table(
            lscale_file, coeffs_dict + ".length_scale_file");
        m_lscale_z.resize(tab.z.size());
        m_lscale_l.resize(tab.l.size());
        amrex::Gpu::copy(
            amrex::Gpu::hostToDevice, tab.z.begin(), tab.z.end(),
            m_lscale_z.begin());
        amrex::Gpu::copy(
            amrex::Gpu::hostToDevice, tab.l.begin(), tab.l.end(),
            m_lscale_l.begin());
        amrex::Gpu::streamSynchronize();
    }
}

template <typename Transport>
TurbulenceModel::CoeffsDictType KLAxell<Transport>::model_coeffs() const
{
    return TurbulenceModel::CoeffsDictType{
        {"Cmu", this->m_Cmu},
        {"Cb_stable", this->m_Cb_stable},
        {"Cb_unstable", this->m_Cb_unstable},
        {"sigma_k", m_sigma_k},
        {"long_tail_length", m_lt_length}};
}

template <typename Transport>
void KLAxell<Transport>::post_init_actions()
{
    m_gradT = this->m_sim.repo().create_scratch_field(3, 0);
    // Pr_t = 1 (Rt = 0) until the first update_turbulent_viscosity
    m_prandtl_rt = this->m_sim.repo().create_scratch_field(1, 0);
    for (int lev = 0; lev < this->m_sim.repo().num_active_levels(); ++lev) {
        (*m_prandtl_rt)(lev).setVal(1.0_rt);
    }
}

template <typename Transport>
void KLAxell<Transport>::post_regrid_actions()
{
    m_gradT = this->m_sim.repo().create_scratch_field(3, 0);
    m_prandtl_rt = this->m_sim.repo().create_scratch_field(1, 0);
    for (int lev = 0; lev < this->m_sim.repo().num_active_levels(); ++lev) {
        (*m_prandtl_rt)(lev).setVal(1.0_rt);
    }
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
    const bool has_terrain =
        this->m_sim.repo().int_field_exists("terrain_blank");
    if (m_terrain_wall_stencil && has_terrain) {
        terrain_wall_strain_rate(vel);
    }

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
    // l_s from KLAxell_coeffs.length_scale_file (held at the end values
    // outside the table), the lambda = 30 m form or the amrterrain form
    const int nlt = static_cast<int>(m_lscale_z.size());
    const bool lambda30 = (m_lscale_type == LengthScaleType::lambda30);
    const amrex::Real lz0 = m_lscale_z0;
    const amrex::Real inv_lmax2 = 1.0_rt / (m_lscale_lmax * m_lscale_lmax);
    const amrex::Real* lt_z = m_lscale_z.data();
    const amrex::Real* lt_l = m_lscale_l.data();
    const amrex::Real kappa = m_kappa;
    const amrex::Real surf_flux = m_surf_flux;
    const auto tiny = std::numeric_limits<amrex::Real>::epsilon();
    const amrex::Real lengthscale_switch = m_meso_sponge_start;
    const amrex::Real lt_length = m_lt_length;
    // KLAxell.terrain_blanked_face_length: the TerrainDrag kernel below reads
    // the height of the top face of the blanked column in place of the
    // terrain height
    std::unique_ptr<ScratchField> face_height;
    if (m_terrain_blanked_face_length && has_terrain) {
        face_height = repo.create_scratch_field(1, 0);
        terrain_blanked_face_height(*face_height);
    }
    for (int lev = 0; lev < nlevels; ++lev) {
        const auto& geom = geom_vec[lev];
        const auto& problo = repo.mesh().Geom(lev).ProbLoArray();
        const amrex::Real dz = geom.CellSize()[2];

        const auto& mu_arrs = mu_turb(lev).arrays();
        const auto& rho_arrs = den(lev).const_arrays();
        const auto& gradT_arrs = gradT(lev).const_arrays();
        const auto& tlscale_arrs = (this->m_turb_lscale)(lev).arrays();
        const auto& tke_arrs = (*this->m_tke)(lev).arrays();
        const auto& buoy_prod_arrs = (this->m_buoy_prod)(lev).arrays();
        const auto& shear_prod_arrs = (this->m_shear_prod)(lev).arrays();
        const auto& beta_arrs = (*beta)(lev).const_arrays();
        const auto& prandtl_arrs = (*m_prandtl_rt)(lev).arrays();

        //! Add terrain components
        if (has_terrain) {
            const auto* m_terrain_height =
                &this->m_sim.repo().get_field("terrain_height");
            const auto* m_terrain_blank =
                &this->m_sim.repo().get_int_field("terrain_blank");
            const auto& ht_arrs = face_height
                                      ? (*face_height)(lev).const_arrays()
                                      : (*m_terrain_height)(lev).const_arrays();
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
                        (nlt > 0) ? interp::linear(lt_z, lt_z + nlt, lt_l, z)
                        : lambda30
                            ? (lambda * kappa * z) / (lambda + kappa * z)
                            : 1.0_rt / std::sqrt(
                                           (1.0_rt / (kappa * kappa *
                                                      (z + lz0) * (z + lz0))) +
                                           inv_lmax2);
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
                                             (Rt + Rtmin - 2.0_rt * Rtc)));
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
                        (Cmu + 0.108_rt * Rt) /
                        (1.0_rt + 0.308_rt * Rt +
                         0.00837_rt * utils::powi(Rt, 2));
                    mu_arrs[nbx](i, j, k) = rho_arrs[nbx](i, j, k) * Cmu_Rt *
                                            tlscale_arrs[nbx](i, j, k) *
                                            std::sqrt(tke_arrs[nbx](i, j, k)) *
                                            (1.0_rt - blank_arrs[nbx](i, j, k));
                    const amrex::Real Cmu_prime_Rt =
                        Cmu / (1.0_rt + 0.277_rt * Rt);
                    const amrex::Real muPrime =
                        rho_arrs[nbx](i, j, k) * Cmu_prime_Rt *
                        tlscale_arrs[nbx](i, j, k) *
                        std::sqrt(tke_arrs[nbx](i, j, k)) *
                        (1.0_rt - blank_arrs[nbx](i, j, k));
                    buoy_prod_arrs[nbx](i, j, k) =
                        -(muPrime / rho_arrs[nbx](i, j, k)) * stratification;
                    // Pr_t from the same Rt as mu_t and muPrime (mu_t / Pr_t is
                    // within 1% of muPrime for Rt in [-3, 100])
                    prandtl_arrs[nbx](i, j, k) =
                        (1.0_rt + 0.193_rt * Rt) / (1.0_rt + 0.0302_rt * Rt);
                    // KLAxell_coeffs.long_tail_length: mu_t and
                    // alpha_t = mu_t / Pr_t at least rho K_m and rho K_h, the
                    // buoyancy production from the larger heat diffusivity
                    if (lt_length > 0.0_rt && blank_arrs[nbx](i, j, k) == 0) {
                        const auto fa = long_tail_diffusivities(
                            lt_length, kappa, z, stratification,
                            shear_prod_arrs[nbx](i, j, k));
                        const amrex::Real rho = rho_arrs[nbx](i, j, k);
                        const amrex::Real alpha_t = amrex::max<amrex::Real>(
                            mu_arrs[nbx](i, j, k) / prandtl_arrs[nbx](i, j, k),
                            rho * fa.Kh);
                        mu_arrs[nbx](i, j, k) = amrex::max<amrex::Real>(
                            mu_arrs[nbx](i, j, k), rho * fa.Km);
                        if (alpha_t > 0.0_rt) {
                            prandtl_arrs[nbx](i, j, k) =
                                mu_arrs[nbx](i, j, k) / alpha_t;
                        }
                        // the heat flux of the temperature equation
                        buoy_prod_arrs[nbx](i, j, k) =
                            -(alpha_t / rho) * stratification;
                    }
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
                        (nlt > 0)
                            ? interp::linear(lt_z, lt_z + nlt, lt_l, zwall)
                        : lambda30
                            ? (lambda * kappa * zwall) /
                                  (lambda + kappa * zwall)
                            : 1.0_rt /
                                  std::sqrt(
                                      (1.0_rt / (kappa * kappa * (zwall + lz0) *
                                                 (zwall + lz0))) +
                                      inv_lmax2);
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
                                             (Rt + Rtmin - 2.0_rt * Rtc)));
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
                        (Cmu + 0.108_rt * Rt) /
                        (1.0_rt + 0.308_rt * Rt +
                         0.00837_rt * utils::powi(Rt, 2));
                    mu_arrs[nbx](i, j, k) = rho_arrs[nbx](i, j, k) * Cmu_Rt *
                                            tlscale_arrs[nbx](i, j, k) *
                                            std::sqrt(tke_arrs[nbx](i, j, k));
                    const amrex::Real Cmu_prime_Rt =
                        Cmu / (1.0_rt + 0.277_rt * Rt);
                    const amrex::Real muPrime =
                        rho_arrs[nbx](i, j, k) * Cmu_prime_Rt *
                        tlscale_arrs[nbx](i, j, k) *
                        std::sqrt(tke_arrs[nbx](i, j, k));
                    buoy_prod_arrs[nbx](i, j, k) =
                        -(muPrime / rho_arrs[nbx](i, j, k)) * stratification;
                    // Pr_t from the same Rt as mu_t and muPrime (mu_t / Pr_t is
                    // within 1% of muPrime for Rt in [-3, 100])
                    prandtl_arrs[nbx](i, j, k) =
                        (1.0_rt + 0.193_rt * Rt) / (1.0_rt + 0.0302_rt * Rt);
                    // KLAxell_coeffs.long_tail_length: mu_t and
                    // alpha_t = mu_t / Pr_t at least rho K_m and rho K_h, the
                    // buoyancy production from the larger heat diffusivity
                    if (lt_length > 0.0_rt) {
                        const auto fa = long_tail_diffusivities(
                            lt_length, kappa, zwall, stratification,
                            shear_prod_arrs[nbx](i, j, k));
                        const amrex::Real rho = rho_arrs[nbx](i, j, k);
                        const amrex::Real alpha_t = amrex::max<amrex::Real>(
                            mu_arrs[nbx](i, j, k) / prandtl_arrs[nbx](i, j, k),
                            rho * fa.Kh);
                        mu_arrs[nbx](i, j, k) = amrex::max<amrex::Real>(
                            mu_arrs[nbx](i, j, k), rho * fa.Km);
                        if (alpha_t > 0.0_rt) {
                            prandtl_arrs[nbx](i, j, k) =
                                mu_arrs[nbx](i, j, k) / alpha_t;
                        }
                        // the heat flux of the temperature equation
                        buoy_prod_arrs[nbx](i, j, k) =
                            -(alpha_t / rho) * stratification;
                    }
                    shear_prod_arrs[nbx](i, j, k) *=
                        shear_prod_arrs[nbx](i, j, k) *
                        (mu_arrs[nbx](i, j, k) / rho_arrs[nbx](i, j, k));
                });
        }

        // Canopy drag length limit, l <= alpha / (C_d LAD)
        if (m_canopy.m_enabled && m_canopy.m_length_alpha > 0.0_rt) {
            if (!this->m_sim.repo().field_exists("forest_drag")) {
                amrex::Abort(
                    "KLAxell: ForestDrag.canopy_tke needs ForestDrag in "
                    "incflo.physics");
            }
            forestdrag::limit_canopy_length_scale(
                this->m_sim.repo().get_field("forest_drag")(lev),
                m_canopy.m_length_alpha, (this->m_turb_lscale)(lev),
                mu_turb(lev), (this->m_shear_prod)(lev),
                (this->m_buoy_prod)(lev));
        }
    }
    amrex::Gpu::streamSynchronize();

    mu_turb.fillpatch(this->m_sim.time().current_time());

    // KLAxell.terrain_face_stress: after the canopy limit and the fill, so
    // that the drag-cell viscosity is sized against the final value of the
    // cell above it, which is a ghost cell when the drag cell is the top
    // cell of its box; the fill is then repeated for the drag cells
    if (m_terrain_face_stress && has_terrain) {
        for (int lev = 0; lev < nlevels; ++lev) {
            terrain_face_stress(lev, vel, m_temperature.state(fstate), den);
        }
        amrex::Gpu::streamSynchronize();
        mu_turb.fillpatch(this->m_sim.time().current_time());
    }
}

// TerrainDrag, KLAxell.terrain_wall_stencil: the central strain rate of a
//  fluid cell next to a blanked cell reads the near-zero velocity the drag
//  holds in the blanked cell, not a fluid value. For a wall on the face
//  between them dU/dz = U_{k+1} / (2 dz), ln(1.5 dz / z0) / 4 times the
//  log-law shear u* / (kappa dz / 2) (1.4 at dz = 2 m, z0 = 0.01 m). Flat
//  ground takes a one-sided stencil at its bottom wall (StencilKLO with the
//  hoextrap ghost of the tangential velocity and the zero wall value of the
//  normal one):
//      du_t/dn = (-3 u_0 + 4 u_1 - u_2) / (2 dx),
//      du_n/dn = (u_0 + u_1 / 3) / dx,
//  with u_0 the wall cell and u_1, u_2 the next fluid cells away from the
//  wall. The cells next to the blanked cells take the same stencil in each
//  direction that has a blanked neighbor, so that a wall on a cell face
//  reproduces flat ground, error included.
template <typename Transport>
void KLAxell<Transport>::terrain_wall_strain_rate(const Field& velocity)
{
    const auto& repo = this->m_sim.repo();
    const auto& blank = repo.get_int_field("terrain_blank");
    auto& strain = this->m_shear_prod;
    const int nlevels = repo.num_active_levels();
    for (int lev = 0; lev < nlevels; ++lev) {
        const auto& geom = repo.mesh().Geom(lev);
        const auto dx = geom.CellSizeArray();
        const auto dlo = amrex::lbound(geom.Domain());
        const auto dhi = amrex::ubound(geom.Domain());
        const amrex::GpuArray<int, AMREX_SPACEDIM> periodic{
            static_cast<int>(geom.isPeriodic(0)),
            static_cast<int>(geom.isPeriodic(1)),
            static_cast<int>(geom.isPeriodic(2))};
        const auto& s_arrs = strain(lev).arrays();
        const auto& v_arrs = velocity(lev).const_arrays();
        const auto& b_arrs = blank(lev).const_arrays();
        amrex::ParallelFor(
            strain(lev),
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) noexcept {
                const auto& bl = b_arrs[nbx];
                if (bl(i, j, k) == 1) {
                    return;
                }
                const amrex::GpuArray<int, AMREX_SPACEDIM> idx{i, j, k};
                const amrex::GpuArray<int, AMREX_SPACEDIM> lo{
                    dlo.x, dlo.y, dlo.z};
                const amrex::GpuArray<int, AMREX_SPACEDIM> hi{
                    dhi.x, dhi.y, dhi.z};
                amrex::GpuArray<int, 2 * AMREX_SPACEDIM> side{};
                bool wall = false;
                for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                    const int di = (d == 0) ? 1 : 0;
                    const int dj = (d == 1) ? 1 : 0;
                    const int dk = (d == 2) ? 1 : 0;
                    side[2 * d] = ((periodic[d] == 0) && (idx[d] == lo[d]))
                                      ? 2
                                      : bl(i - di, j - dj, k - dk);
                    side[(2 * d) + 1] =
                        ((periodic[d] == 0) && (idx[d] == hi[d]))
                            ? 2
                            : bl(i + di, j + dj, k + dk);
                    wall =
                        wall || (side[2 * d] == 1) || (side[(2 * d) + 1] == 1);
                }
                if (!wall) {
                    return;
                }
                s_arrs[nbx](i, j, k) =
                    wall_strain_rate(v_arrs[nbx], i, j, k, side, dx);
            });
    }
    amrex::Gpu::streamSynchronize();
}

// TerrainDrag, KLAxell.terrain_blanked_face_length: a cell is blanked when
//  its center is at or below the terrain height h, so the resolved wall is
//  the top face of the blanked column,
//      z_f = z_lo + max(0, dz floor((h - z_lo) / dz + 1/2)),
//  not h (the count of blanked cells is checked against the blanking test,
//  so that z_f also matches when h is at a cell center). The mixing length of
//  the TerrainDrag kernel is measured from z_f, z = max(z_c - z_f, dz / 2), as
//  flat ground measures it from its wall; with h between cell faces the height
//  above h puts the first fluid cells up to dz / 2 too close to the wall.
template <typename Transport>
void KLAxell<Transport>::terrain_blanked_face_height(
    ScratchField& face_height) const
{
    const auto& repo = this->m_sim.repo();
    const auto& terrain_height = repo.get_field("terrain_height");
    const int nlevels = repo.num_active_levels();
    for (int lev = 0; lev < nlevels; ++lev) {
        const auto& geom = repo.mesh().Geom(lev);
        const amrex::Real zlo = geom.ProbLoArray()[2];
        const amrex::Real dz = geom.CellSize()[2];
        const auto& h_arrs = terrain_height(lev).const_arrays();
        const auto& f_arrs = face_height(lev).arrays();
        amrex::ParallelFor(
            face_height(lev),
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) noexcept {
                // n matches the blanking of TerrainDrag
                const int n =
                    terrain_blanked_cells(h_arrs[nbx](i, j, k), zlo, dz);
                f_arrs[nbx](i, j, k) = zlo + (n * dz);
            });
    }
    amrex::Gpu::streamSynchronize();
}

// TerrainDrag, KLAxell.terrain_face_stress: DragForcing relaxes the drag
//  cell (terrain_drag == 1, first fluid cell above the blanked column) toward
//  the log-law velocity of the cell above it, which fixes the velocity
//  difference across the face between the two cells; the resolved flux
//  through that face is then the wall stress. The blanked cell below has no
//  turbulent viscosity, so the model viscosity leaves that flux short of
//  u*^2. Here the drag-cell viscosity is sized so that the face viscosity,
//  the mean of the two cells, carries the wall stress of the DragForcing
//  wall law over the current velocity difference:
//      u* = kappa |U_{k+1}| / (ln(1.5 dz / z0) - psi_m(1.5 dz / L)),
//      mu_f = rho u*^2 dz / max(|U_{k+1} - U_k|, 1e-2),
//      mu_k = max(2 mu_f - mu_{k+1}, 0),
//  with z0 floored at 1e-4 m and psi_m = 0 unless ABL.wall_het_model = mol,
//  as in DragForcing. With ABL.surface_stability_type = heat_flux, u* and L
//  are solved per cell for the given flux from the wind and temperature of
//  the cell above (surface_stability::solve, as DragForcing and
//  DragTempForcing do). The shear production of the drag cell keeps the
//  model viscosity.
template <typename Transport>
void KLAxell<Transport>::terrain_face_stress(
    const int lev,
    const Field& velocity,
    const Field& temperature,
    const Field& density)
{
    const auto& repo = this->m_sim.repo();
    const amrex::Real dz = repo.mesh().Geom(lev).CellSize()[2];
    const amrex::Real kappa = m_stability.kappa;
    // Same floor as DragForcing and DragTempForcing
    const amrex::Real min_z0 = 1.0e-4_rt;
    const amrex::Real psi_ref =
        m_stability.non_neutral ? surface_stability::psi_m(
                                      1.5_rt * dz / m_stability.obukhov_len,
                                      m_stability.beta_m, m_stability.gamma_m)
                                : 0.0_rt;
    const auto stability = m_stability;
    const bool local = stability.is_local();
    auto& mu_turb = this->mu_turb();
    const auto& mu_arrs = mu_turb(lev).arrays();
    const auto& rho_arrs = density(lev).const_arrays();
    const auto& v_arrs = velocity(lev).const_arrays();
    const auto& t_arrs = temperature(lev).const_arrays();
    const auto& drag_arrs =
        repo.get_int_field("terrain_drag")(lev).const_arrays();
    const auto& z0_arrs = repo.get_field("terrainz0")(lev).const_arrays();
    amrex::ParallelFor(
        mu_turb(lev),
        [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) noexcept {
            if (drag_arrs[nbx](i, j, k) != 1) {
                return;
            }
            const auto& v = v_arrs[nbx];
            const amrex::Real z0 =
                amrex::max<amrex::Real>(z0_arrs[nbx](i, j, k), min_z0);
            const amrex::Real mref = std::sqrt(
                (v(i, j, k + 1, 0) * v(i, j, k + 1, 0)) +
                (v(i, j, k + 1, 1) * v(i, j, k + 1, 1)));
            const amrex::Real us =
                local ? surface_stability::solve(
                            stability, mref, t_arrs[nbx](i, j, k + 1),
                            1.5_rt * dz, z0)
                            .utau
                      : kappa * mref / (std::log(1.5_rt * dz / z0) - psi_ref);
            const amrex::Real du = v(i, j, k + 1, 0) - v(i, j, k, 0);
            const amrex::Real dv = v(i, j, k + 1, 1) - v(i, j, k, 1);
            const amrex::Real dM = amrex::max<amrex::Real>(
                std::sqrt((du * du) + (dv * dv)), 1.0e-2_rt);
            const amrex::Real rho = rho_arrs[nbx](i, j, k);
            const amrex::Real mu_face = rho * us * us * dz / dM;
            mu_arrs[nbx](i, j, k) = amrex::max<amrex::Real>(
                (2.0_rt * mu_face) - mu_arrs[nbx](i, j, k + 1), 0.0_rt);
        });
}

template <typename Transport>
void KLAxell<Transport>::update_alphaeff(Field& alphaeff)
{

    BL_PROFILE("kynema-sgf::" + this->identifier() + "::update_alphaeff");
    auto lam_alpha = (this->m_transport).alpha();
    auto& mu_turb = this->m_mu_turb;
    auto& repo = mu_turb.repo();
    const int nlevels = repo.num_active_levels();
    // KLAxell.terrain_face_heat_flux, with ABL.wall_het_model = mol only
    const bool face_heat_flux =
        m_terrain_face_heat_flux && m_stability.non_neutral &&
        this->m_sim.repo().int_field_exists("terrain_drag");

    if (!m_legacy_alphaeff) {
        // alpha_t = mu_t / Pr_t(Rt), with the Rt of the last
        // update_turbulent_viscosity (neutral switch and clipping included)
        for (int lev = 0; lev < nlevels; ++lev) {
            const auto& muturb_arrs = mu_turb(lev).const_arrays();
            const auto& alphaeff_arrs = alphaeff(lev).arrays();
            const auto& lam_diff_arrs = (*lam_alpha)(lev).const_arrays();
            const auto& prandtl_arrs = (*m_prandtl_rt)(lev).const_arrays();
            amrex::ParallelFor(
                mu_turb(lev),
                [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                    alphaeff_arrs[nbx](i, j, k) = lam_diff_arrs[nbx](i, j, k) +
                                                  (muturb_arrs[nbx](i, j, k) /
                                                   prandtl_arrs[nbx](i, j, k));
                });
        }
        amrex::Gpu::streamSynchronize();
        alphaeff.fillpatch(this->m_sim.time().current_time());
        if (face_heat_flux) {
            terrain_face_heat_flux(alphaeff, *lam_alpha);
        }
        return;
    }

    // KLAxell_coeffs.legacy_alphaeff = true: Rt recomputed from the current
    // l, without the neutral switch of update_turbulent_viscosity
    fvm::gradient(*m_gradT, m_temperature);
    auto& gradT = *m_gradT;
    const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> gravity{
        m_gravity[0], m_gravity[1], m_gravity[2]};
    const auto beta = (this->m_transport).beta();
    const amrex::Real Cmu = m_Cmu;
    for (int lev = 0; lev < nlevels; ++lev) {
        const auto& muturb_arrs = mu_turb(lev).arrays();
        const auto& alphaeff_arrs = alphaeff(lev).arrays();
        const auto& lam_diff_arrs = (*lam_alpha)(lev).arrays();
        const auto& tke_arrs = (*this->m_tke)(lev).arrays();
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
                amrex::Real epsilon = utils::powi(Cmu, 3) *
                                      std::pow(tke_arrs[nbx](i, j, k), 1.5_rt) /
                                      tlscale_arrs[nbx](i, j, k);
                // k = 0 gives 0/0; mu_t = 0 there, so take Rt = 0. With
                // k > 0 and l = 0, epsilon is infinite and Rt = 0 already.
                amrex::Real Rt =
                    (tke_arrs[nbx](i, j, k) > 0.0_rt)
                        ? utils::powi(tke_arrs[nbx](i, j, k) / epsilon, 2) *
                              stratification
                        : 0.0_rt;
                Rt = (Rt > Rtc) ? Rt
                                : amrex::max<amrex::Real>(
                                      Rt, Rt - (utils::powi(Rt - Rtc, 2) /
                                                (Rt + Rtmin - 2.0_rt * Rtc)));
                const amrex::Real prandtlRt =
                    (1.0_rt + 0.193_rt * Rt) / (1.0_rt + 0.0302_rt * Rt);
                alphaeff_arrs[nbx](i, j, k) =
                    lam_diff_arrs[nbx](i, j, k) +
                    (muturb_arrs[nbx](i, j, k) / prandtlRt);
            });
    }
    amrex::Gpu::streamSynchronize();

    alphaeff.fillpatch(this->m_sim.time().current_time());
    if (face_heat_flux) {
        terrain_face_heat_flux(alphaeff, *lam_alpha);
    }
}

// TerrainDrag, KLAxell.terrain_face_heat_flux (ABL.wall_het_model = mol):
//  DragTempForcing relaxes the drag cell toward the MOST temperature from the
//  cell above it, which fixes the temperature difference across the face
//  between the two, so that face carries the surface heat flux. The drag-cell
//  heat diffusivity is sized so that the face (the mean of the two cells)
//  carries the MOST heat flux given by the Obukhov length, with the friction
//  velocity of terrain_face_stress and theta* from the drag cell as in
//  DragTempForcing:
//      theta* = theta_k u*^2 / (kappa g L),   q = -u* theta*,
//      alpha_f = rho q dz / (theta_k - theta_{k+1}),
//      alpha_k = max(2 alpha_f - alpha_{k+1}, alpha_lam).
//  With ABL.surface_stability_type = heat_flux, u* and q are those of the
//  surface layer solved per cell for the given flux (surface_stability::solve
//  from the cell above, as in DragTempForcing): q is the input flux, or the
//  flux the stable bound zeta = 2 can carry where the wind is too weak for it.
//  Left unchanged where the difference is below 1e-4 K or runs against the
//  flux (q (theta_k - theta_{k+1}) <= 0). Called after the fill of alphaeff,
//  since alpha_{k+1} is a ghost cell when the drag cell is the top cell of
//  its box, and fills alphaeff again.
template <typename Transport>
void KLAxell<Transport>::terrain_face_heat_flux(
    Field& alphaeff, const ScratchField& lam_alpha)
{
    const auto& repo = this->m_sim.repo();
    for (int lev = 0; lev < repo.num_active_levels(); ++lev) {
        terrain_face_heat_flux(lev, alphaeff, lam_alpha);
    }
    amrex::Gpu::streamSynchronize();
    alphaeff.fillpatch(this->m_sim.time().current_time());
}

template <typename Transport>
void KLAxell<Transport>::terrain_face_heat_flux(
    const int lev, Field& alphaeff, const ScratchField& lam_alpha)
{
    const auto& repo = this->m_sim.repo();
    const amrex::Real dz = repo.mesh().Geom(lev).CellSize()[2];
    const amrex::Real kappa = m_stability.kappa;
    const amrex::Real min_z0 = 1.0e-4_rt;
    const amrex::Real L = m_stability.obukhov_len;
    const amrex::Real gmod = m_stability.gravity;
    const auto stability = m_stability;
    const bool local = stability.is_local();
    // Only the Obukhov-length input has a fixed L
    const amrex::Real psi_ref =
        local ? 0.0_rt
              : surface_stability::psi_m(
                    1.5_rt * dz / L, m_stability.beta_m, m_stability.gamma_m);
    const auto& alpha_arrs = alphaeff(lev).arrays();
    const auto& lam_arrs = lam_alpha(lev).const_arrays();
    const auto& v_arrs = m_vel(lev).const_arrays();
    const auto& t_arrs = m_temperature(lev).const_arrays();
    const auto& rho_arrs = m_rho(lev).const_arrays();
    const auto& drag_arrs =
        repo.get_int_field("terrain_drag")(lev).const_arrays();
    const auto& z0_arrs = repo.get_field("terrainz0")(lev).const_arrays();
    amrex::ParallelFor(
        alphaeff(lev),
        [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) noexcept {
            if (drag_arrs[nbx](i, j, k) != 1) {
                return;
            }
            const auto& v = v_arrs[nbx];
            const auto& t = t_arrs[nbx];
            const amrex::Real z0 =
                amrex::max<amrex::Real>(z0_arrs[nbx](i, j, k), min_z0);
            const amrex::Real mref = std::sqrt(
                (v(i, j, k + 1, 0) * v(i, j, k + 1, 0)) +
                (v(i, j, k + 1, 1) * v(i, j, k + 1, 1)));
            // Upward heat flux, positive when the surface heats the air
            amrex::Real q = 0.0_rt;
            if (local) {
                q = surface_stability::solve(
                        stability, mref, t(i, j, k + 1), 1.5_rt * dz, z0)
                        .surf_temp_flux;
            } else {
                const amrex::Real us =
                    kappa * mref / (std::log(1.5_rt * dz / z0) - psi_ref);
                const amrex::Real ts =
                    t(i, j, k) * us * us / (kappa * gmod * L);
                q = -us * ts;
            }
            // Down-gradient: the flux runs from the drag cell up
            const amrex::Real dth = t(i, j, k) - t(i, j, k + 1);
            if ((q * dth <= 0.0_rt) || (std::abs(dth) < 1.0e-4_rt)) {
                return;
            }
            const amrex::Real a_face = rho_arrs[nbx](i, j, k) * q * dz / dth;
            alpha_arrs[nbx](i, j, k) = amrex::max<amrex::Real>(
                (2.0_rt * a_face) - alpha_arrs[nbx](i, j, k + 1),
                lam_arrs[nbx](i, j, k));
        });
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
            deff, 1.0_rt / m_sigma_k, mu_turb, 0, 0, deff.num_comp(),
            deff.num_grow());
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
