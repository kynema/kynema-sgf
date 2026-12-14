#ifndef KLAXELL_H
#define KLAXELL_H

#include <cmath>
#include <cstdint>
#include <string>
#include "src/core/ScratchField.H"
#include "src/turbulence/TurbModelBase.H"
#include "src/physics/ForestCanopy.H"
#include "src/wind_energy/SurfaceStability.H"
#include "AMReX_REAL.H"
#include "AMReX_GpuQualifiers.H"
#include "AMReX_GpuContainers.H"
#include "AMReX_Extension.H"

using namespace amrex::literals;

namespace kynema_sgf::turbulence {

/** Number of cells of a column that TerrainDrag blanks below height h
 *
 *  TerrainDrag blanks cell m when zlo + (m + 1/2) dz <= h. The rounded
 *  estimate floor((h - zlo) / dz + 1/2) can be one off in round-off when h
 *  is at or next to a cell center; it is corrected with the same test, so
 *  that the count matches the blanking.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE int terrain_blanked_cells(
    const amrex::Real h, const amrex::Real zlo, const amrex::Real dz) noexcept
{
    int n = static_cast<int>(std::floor(((h - zlo) / dz) + 0.5_rt));
    n = (n > 0) ? n : 0;
    if ((n > 0) && (zlo + ((n - 1 + 0.5_rt) * dz) > h)) {
        --n;
    }
    if (zlo + ((n + 0.5_rt) * dz) <= h) {
        ++n;
    }
    return n;
}

//! N^2 (1/s^2) at and below which long_tail_diffusivities is zero; it ramps
//! linearly to the full value at 2 long_tail_n2_min (the same value as
//! amrTerrain's LT_N2_MIN)
inline constexpr amrex::Real long_tail_n2_min = 1.0e-6_rt;

//! Eddy diffusivities of momentum and heat (m^2/s)
struct EddyDiffusivities
{
    amrex::Real Km{0.0_rt};
    amrex::Real Kh{0.0_rt};
};

/** Long-tail stable diffusivities of the ECMWF model (Beljaars and Viterbo
 *  1998; IFS documentation Part IV, Cy50r1, Eqs. 3.55 and 3.57), for
 *  KLAxell_coeffs.long_tail_length
 *
 *  Ri = N^2 / S^2, 1/l = 1/(kappa z) + 1/lambda,
 *  K_m = l^2 S / (1 + 2 b Ri / sqrt(1 + d Ri)),
 *  K_h = l^2 S / (1 + 2 b Ri sqrt(1 + d Ri)), b = 5, d = 1.
 *  Zero where N^2 <= long_tail_n2_min, S <= 0, z <= 0 or lambda <= 0; for
 *  N2_0 < N^2 < 2 N2_0 (N2_0 = long_tail_n2_min) K_m and K_h are multiplied
 *  by (N^2 - N2_0) / N2_0. Unlike the k-l closure it does not vanish with k
 *  or at a critical Ri.
 *
 *  As N^2 -> 0+ the functions tend to the neutral l^2 S, so a floor that
 *  starts at N^2 = 0 jumps from 0 to l^2 S there. In a neutral layer the
 *  3-D potential temperature carries solver noise (|N^2| up to about
 *  6e-7 1/s^2 in a 2 h neutral precursor), which switched the floor on and
 *  off from cell to cell. long_tail_n2_min = 1e-6 1/s^2 (a gradient of
 *  about 3e-5 K/m at 300 K) is above that noise and far below the
 *  stratification of stable layers (1e-4 to 1e-3 1/s^2), where the ramp
 *  has no effect. The ramp keeps the floor continuous, so noise above the
 *  cutoff (finer grids) gives a small K, not l^2 S.
 *
 *  @param lambda Asymptotic mixing length (m)
 *  @param kappa von Karman constant
 *  @param z Height above the ground (m)
 *  @param N2 Squared buoyancy frequency (1/s^2)
 *  @param S Shear (strain-rate magnitude, 1/s)
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE EddyDiffusivities
long_tail_diffusivities(
    const amrex::Real lambda,
    const amrex::Real kappa,
    const amrex::Real z,
    const amrex::Real N2,
    const amrex::Real S) noexcept
{
    EddyDiffusivities K;
    if (!(lambda > 0.0_rt) || !(N2 > long_tail_n2_min) || !(S > 0.0_rt) ||
        !(z > 0.0_rt)) {
        return K;
    }
    constexpr amrex::Real b = 5.0_rt;
    constexpr amrex::Real d = 1.0_rt;
    const amrex::Real Ri = N2 / (S * S);
    // S * S can underflow in single precision: Ri = inf would give inf / inf
    // = NaN below; K tends to 0 there (K_m ~ Ri^(-1/2) l^2 S)
    if (!(Ri < 1.0e30_rt)) {
        return K;
    }
    const amrex::Real l = 1.0_rt / ((1.0_rt / (kappa * z)) + (1.0_rt / lambda));
    const amrex::Real q = std::sqrt(1.0_rt + (d * Ri));
    // linear ramp from 0 at long_tail_n2_min to 1 at twice it
    const amrex::Real ramp = amrex::min<amrex::Real>(
        1.0_rt, (N2 - long_tail_n2_min) / long_tail_n2_min);
    const amrex::Real base = ramp * l * l * S;
    K.Km = base / (1.0_rt + (2.0_rt * b * Ri / q));
    K.Kh = base / (1.0_rt + (2.0_rt * b * Ri * q));
    return K;
}

/** Base class for 1-Equation RANS TKE turbulence model
 *  \ingroup turb_model
 */
template <typename Transport>
class KLAxell : public TurbModelBase<Transport>
{
public:
    static std::string identifier()
    {
        return "KLAxell-" + Transport::identifier();
    }

    explicit KLAxell(CFDSim& sim);

    [[nodiscard]] std::string model_name() const override { return "KLAxell"; }

    //! Update the turbulent viscosity field
    void update_turbulent_viscosity(
        FieldState fstate, DiffusionType /*unused*/) override;

    //! Do any post advance work
    void post_advance_work() override;

    //! Actions to perform post initialization
    void post_init_actions() override;

    //! Actions to perform post regrid
    void post_regrid_actions() override;

    //! Update the effective thermal diffusivity field
    void update_alphaeff(Field& alphaeff) override;

    //! Update the effective scalar diffusivity field
    void update_scalar_diff(Field& deff, const std::string& name) override;

    /** With TerrainDrag and ``KLAxell.terrain_wall_stencil``: strain rate of
     *  the fluid cells next to the blanked cells from the stencil that flat
     *  ground uses at its bottom wall, the wall being the face of the blanked
     *  cell. Public because it launches a device lambda.
     *
     *  @param velocity Velocity field of the state being updated
     */
    void terrain_wall_strain_rate(const Field& velocity);

    //! z0 and l_max of the amrterrain surface length, from the ABL,
    //! CoriolisForcing and GeostrophicForcing inputs
    void set_amrterrain_length();

    /** With TerrainDrag and ``KLAxell.terrain_blanked_face_length``: height
     *  of the top face of the blanked column, from which the mixing length is
     *  measured in place of the terrain height. Public because it launches a
     *  device lambda.
     *
     *  @param face_height Scratch field (one component) set to the face height
     */
    void terrain_blanked_face_height(ScratchField& face_height) const;

    /** With TerrainDrag and ``KLAxell.terrain_face_stress``: viscosity of the
     *  drag cells sized so that the face above each one carries the wall
     *  stress u*^2 of the DragForcing wall law. Reads mu_{k+1}, so it is
     *  called after the fill of the viscosity. Public because it launches a
     *  device lambda.
     *
     *  @param lev Level to update
     *  @param velocity Velocity field of the state being updated
     *  @param density Density field of the state being updated
     */
    void terrain_face_stress(
        int lev,
        const Field& velocity,
        const Field& temperature,
        const Field& density);

    /** With TerrainDrag, ``KLAxell.terrain_face_heat_flux`` and
     *  ``ABL.wall_het_model = mol``: heat diffusivity of the drag cells sized
     *  so that the face above each one carries the surface heat flux
     *  -u* theta* given by the Obukhov length. Reads alpha_{k+1}, so it is
     *  called after the fill of alphaeff. Public because it launches a
     *  device lambda.
     *
     *  @param lev Level to update
     *  @param alphaeff Effective thermal diffusivity being updated
     *  @param lam_alpha Laminar thermal diffusivity
     */
    void terrain_face_heat_flux(
        int lev, Field& alphaeff, const ScratchField& lam_alpha);

    //! terrain_face_heat_flux on every level, followed by the fill of
    //! alphaeff
    void terrain_face_heat_flux(Field& alphaeff, const ScratchField& lam_alpha);

    //! Parse turbulence model coefficients
    void parse_model_coeffs() override;

    //! Return turbulence model coefficients
    [[nodiscard]] TurbulenceModel::CoeffsDictType model_coeffs() const override;

private:
    Field& m_vel;
    Field& m_turb_lscale;
    Field& m_shear_prod;
    Field& m_buoy_prod;
    Field& m_dissip;
    Field& m_rho;
    Field* m_tke{nullptr};
    //! Turbulence constant
    amrex::Real m_Cmu{0.556_rt};
    amrex::Real m_Cb_stable{0.25_rt};
    amrex::Real m_Cb_unstable{0.35_rt};
    //! Schmidt number of k (KLAxell_coeffs.sigma_k): TKE diffusivity
    //! mu_t / sigma_k
    amrex::Real m_sigma_k{0.5_rt};
    //! KLAxell_coeffs.long_tail_length (m): asymptotic length of the
    //! long-tail stable mixing; mu_t and alpha_t are at least the
    //! long_tail_diffusivities in stable cells. 0 (default): off
    amrex::Real m_lt_length{0.0_rt};
    //! Surface length-scale table (KLAxell_coeffs.length_scale_file): heights
    //! above the ground (m) and lengths (m); empty for the lambda = 30 m form
    amrex::Gpu::DeviceVector<amrex::Real> m_lscale_z;
    amrex::Gpu::DeviceVector<amrex::Real> m_lscale_l;
    //! Surface length form (KLAxell_coeffs.length_scale_type)
    enum class LengthScaleType : std::uint8_t { amrterrain, lambda30, table };
    LengthScaleType m_lscale_type{LengthScaleType::lambda30};
    //! amrterrain form: roughness length and asymptotic length (m)
    amrex::Real m_lscale_z0{0.1_rt};
    amrex::Real m_lscale_lmax{100.0_rt};
    //! von Karman constant (ABL.kappa), shared with KransAxell
    amrex::Real m_kappa{0.41_rt};
    Field& m_temperature;
    //! Gravity vector (m/s^2)
    amrex::Vector<amrex::Real> m_gravity{0.0_rt, 0.0_rt, -9.81_rt};
    amrex::Real m_surf_flux{0};
    //! ABL.meso_sponge_start, same default as KransAxell
    amrex::Real m_meso_sponge_start;
    //! KLAxell_coeffs.legacy_alphaeff: recompute Rt in update_alphaeff
    bool m_legacy_alphaeff{false};

    std::unique_ptr<ScratchField> m_gradT;
    //! Pr_t(Rt) from the last update_turbulent_viscosity, used by
    //! update_alphaeff
    std::unique_ptr<ScratchField> m_prandtl_rt;

    //! Canopy length scale limit (ForestDrag.canopy_tke, canopy_length_alpha)
    forestdrag::CanopyTurbulence m_canopy;

    //! Surface-layer inputs (ABL.wall_het_model, ABL.surface_stability_type:
    //! monin_obukhov_length or heat_flux, ABL.monin_obukhov_length,
    //! ABL.surface_temp_flux, ABL.kappa, ABL.mo_beta_m, ABL.mo_gamma_m,
    //! incflo.gravity), parsed as
    //! DragForcing and DragTempForcing parse them; used by the face stress
    //! and heat flux below
    surface_stability::StabilityParams m_stability;

    //! TerrainDrag options (``KLAxell.<name>``), all off by default and all
    //! on with ``TerrainDrag.wall_treatment = improved``
    //! Flat-ground wall stencil for the strain rate of the wall cells
    bool m_terrain_wall_stencil{false};
    //! Mixing length measured from the top face of the blanked column
    bool m_terrain_blanked_face_length{false};
    //! Drag-cell viscosity from the wall stress on the face above it
    bool m_terrain_face_stress{false};
    //! Drag-cell heat diffusivity from the surface heat flux on the face
    //! above it (mol only)
    bool m_terrain_face_heat_flux{false};
};

} // namespace kynema_sgf::turbulence

#endif /* KLAXELL_H */
