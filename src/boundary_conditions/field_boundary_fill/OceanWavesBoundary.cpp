#include <cmath>

#include "src/CFDSim.H"
#include "src/boundary_conditions/field_boundary_fill/OceanWavesBoundary.H"
#include "src/core/FieldUtils.H"
#include "src/boundary_conditions/field_boundary_fill/OceanWavesFillInflow.H"
#include "src/boundary_conditions/field_boundary_fill/FieldBoundary.H"
#include "src/utilities/index_operations.H"
#include "src/utilities/constants.H"
#include "src/physics/multiphase/MultiPhase.H"
#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace kynema_sgf {

namespace {
// Boundary velocity of a liquid-containing cell with target vof vf: wave
// velocity if full, vof-weighted wave and gas velocity if mixed
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real mixed_velocity(
    const amrex::Real vf, const amrex::Real u_wave, const amrex::Real u_gas)
{
    return (vf >= 1.0_rt - constants::VOF_TOL)
               ? u_wave
               : (vf * u_wave) + ((1.0_rt - vf) * u_gas);
}
} // namespace

OceanWavesBoundary::OceanWavesBoundary(CFDSim& sim)
    : m_time(sim.time()), m_repo(sim.repo()), m_mesh(sim.mesh())
{
    // Get liquid density, will only be used if vof is present
    if (sim.physics_manager().contains("MultiPhase")) {
        m_rho1 = sim.physics_manager().get<kynema_sgf::MultiPhase>().rho1();
    }
    if (!sim.physics_manager().contains("OceanWaves")) {
        amrex::Abort(
            "OceanWaves physics must be present to use OceanWavesBoundary\n");
    }
    m_ow_velocity = &sim.repo().get_field("ow_velocity");
    m_ow_vof = &sim.repo().get_field("ow_vof");
}

void OceanWavesBoundary::post_init_actions()
{
    BL_PROFILE("kynema-sgf::OceanWavesBoundary::post_init_actions");
    m_repo.get_field("velocity")
        .add_fill_patch_op<OceanWavesFillInflow>(m_mesh, m_time, *this);
    m_vof_exists = m_repo.field_exists("vof");
    if (m_vof_exists) {
        m_repo.get_field("vof").add_fill_patch_op<OceanWavesFillInflow>(
            m_mesh, m_time, *this);
        m_repo.get_field("density").add_fill_patch_op<OceanWavesFillInflow>(
            m_mesh, m_time, *this);
    }

    m_terrain_exists = m_repo.int_field_exists("terrain_blank");
    if (m_terrain_exists) {
        m_terrain_blank_ptr = &m_repo.get_int_field("terrain_blank");
    }

    const amrex::Real init_fill_bdy_time = m_time.current_time();
    record_boundary_data_time(init_fill_bdy_time);

    // Do fills now that intended fill patch ops have been registered
    // These fills are the ones from relaxation zones ops
    if (m_vof_exists) {
        m_repo.get_field("vof").fillpatch(init_fill_bdy_time);
        m_repo.get_field("velocity").fillpatch(init_fill_bdy_time);
        m_repo.get_field("density").fillpatch(init_fill_bdy_time);
    }
}

void OceanWavesBoundary::pre_advance_work()
{
    BL_PROFILE("kynema-sgf::OceanWavesBoundary::pre_advance_work");
    // ow values at nph time for advection boundaries
    const amrex::Real adv_bdy_time =
        0.5_rt * (m_time.current_time() + m_time.new_time());
    record_boundary_data_time(adv_bdy_time);
}

bool OceanWavesBoundary::provides_inflow_values(
    const Field& field, const amrex::Orientation ori) const
{
    const auto bct = field.bc_type()[ori];
    // Velocity is liquid-only; density blends with the base fill.
    return m_repo.field_exists("vof") && field.name() == "vof" &&
           (bct == BC::mass_inflow || bct == BC::mass_inflow_outflow);
}

void OceanWavesBoundary::pre_predictor_work()
{
    BL_PROFILE("kynema-sgf::OceanWavesBoundary::pre_predictor_work");
    // ow values at new time for boundary fills
    const amrex::Real bdy_fill_time = m_time.new_time();
    record_boundary_data_time(bdy_fill_time);
}

void OceanWavesBoundary::set_velocity(
    const int lev,
    const amrex::Real /*time*/,
    const Field& fld,
    amrex::MultiFab& mfab,
    const int dcomp,
    const int orig_comp) const
{
    BL_PROFILE("kynema-sgf::OceanWavesBoundary::set_velocity");

    const auto& geom = m_mesh.Geom(lev);
    const auto& bctype = fld.bc_type();
    const int nghost = 1;
    const auto& domain = geom.growPeriodicDomain(nghost);

    const bool terrain_and_vof_exist = m_terrain_exists && m_vof_exists;
    // Mixed-cell weighting and gas-cell wave velocity extension: multiphase
    // only (waves as terrain keep boundary values)
    const bool extend_into_gas = m_vof_exists;

    for (amrex::OrientationIter oit; oit != nullptr; ++oit) {
        auto ori = oit();
        if ((bctype[ori] != BC::mass_inflow) &&
            (bctype[ori] != BC::mass_inflow_outflow) &&
            (bctype[ori] != BC::wave_generation)) {
            continue;
        }

        const int idir = ori.coordDir();
        const auto& dbx = ori.isLow() ? amrex::adjCellLo(domain, idir, nghost)
                                      : amrex::adjCellHi(domain, idir, nghost);

        auto shift_to_interior =
            amrex::IntVect::TheDimensionVector(idir) * (ori.isLow() ? 1 : -1);

        for (amrex::MFIter mfi(mfab); mfi.isValid(); ++mfi) {
            auto gbx = amrex::grow(mfi.validbox(), nghost);
            amrex::IntVect shift_to_cc = {0, 0, 0};
            const auto& bx = utils::face_aware_boundary_box_intersection(
                shift_to_cc, gbx, dbx, ori);
            if (!bx.ok()) {
                continue;
            }

            const int source_idx =
                field_impl::matching_grid_index(mfi, (*m_ow_velocity)(lev));
            const auto& targ_vof = (*m_ow_vof)(lev).const_array(source_idx);
            const auto& targ_arr =
                (*m_ow_velocity)(lev).const_array(source_idx);
            const auto& arr = mfab[mfi].array();
            const int numcomp = mfab.nComp();

            const auto terrain_blank_flags =
                terrain_and_vof_exist
                    ? (*m_terrain_blank_ptr)(lev).const_array(source_idx)
                    : amrex::Array4<int const>();

            const amrex::IntVect below = -amrex::IntVect::TheDimensionVector(2);
            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
                const amrex::IntVect iv{i, j, k};
                for (int n = 0; n < numcomp; n++) {
                    const amrex::Real tvf = targ_vof(iv);
                    const amrex::Real u_gas = arr(iv, dcomp + n);
                    if (tvf > constants::VOF_TOL) {
                        // Liquid cells: wave velocity; mixed cells
                        // (multiphase): vof-weighted wave and gas velocity
                        arr(iv, dcomp + n) =
                            extend_into_gas
                                ? mixed_velocity(
                                      tvf, targ_arr(iv, orig_comp + n), u_gas)
                                : targ_arr(iv, orig_comp + n);
                    } else if (extend_into_gas) {
                        // Gas cells above target liquid: boundary velocity of
                        // cell below (1st gas cell) or half of that from two
                        // cells below (2nd); used only where larger in
                        // magnitude than existing gas value. Gas value of this
                        // cell stands in for that of the mixed cell below
                        bool has_cand = false;
                        amrex::Real cand = 0.0_rt;
                        if (targ_vof.contains(iv + below) &&
                            targ_vof(iv + below) > constants::VOF_TOL) {
                            cand = mixed_velocity(
                                targ_vof(iv + below),
                                targ_arr(iv + below, orig_comp + n), u_gas);
                            has_cand = true;
                        } else if (
                            targ_vof.contains(i, j, k - 2) &&
                            targ_vof(i, j, k - 2) > constants::VOF_TOL) {
                            cand = 0.5_rt *
                                   mixed_velocity(
                                       targ_vof(i, j, k - 2),
                                       targ_arr(i, j, k - 2, orig_comp + n),
                                       u_gas);
                            has_cand = true;
                        }
                        if (has_cand &&
                            std::abs(cand) > std::abs(arr(iv, dcomp + n))) {
                            arr(iv, dcomp + n) = cand;
                        }
                    }
                    if (terrain_and_vof_exist) {
                        // Terrain-blanked adjacent cell means 0 velocity
                        if (terrain_blank_flags(
                                iv + shift_to_cc + shift_to_interior) == 1) {
                            arr(iv, dcomp + n) = 0.0_rt;
                        }
                    }
                }
            });
            utils::extend_boundary_ghost_layers(bx, arr, ori, dcomp, numcomp);
        }
        utils::fill_transverse_ghosts(
            mfab, geom, fld.bcrec(), ori, dcomp, mfab.nComp(), orig_comp);
    }
}

void OceanWavesBoundary::set_vof(
    const int lev,
    const amrex::Real /*time*/,
    const Field& fld,
    amrex::MultiFab& mfab) const
{
    BL_PROFILE("kynema-sgf::OceanWavesBoundary::set_vof");

    const auto& geom = m_mesh.Geom(lev);
    const auto& bctype = fld.bc_type();
    const int nghost = 1;
    const auto& domain = geom.growPeriodicDomain(nghost);

    for (amrex::OrientationIter oit; oit != nullptr; ++oit) {
        auto ori = oit();
        if ((bctype[ori] != BC::mass_inflow) &&
            (bctype[ori] != BC::mass_inflow_outflow) &&
            (bctype[ori] != BC::wave_generation)) {
            continue;
        }

        const int idir = ori.coordDir();
        const auto& dbx = ori.isLow() ? amrex::adjCellLo(domain, idir, nghost)
                                      : amrex::adjCellHi(domain, idir, nghost);

        for (amrex::MFIter mfi(mfab); mfi.isValid(); ++mfi) {
            auto gbx = amrex::grow(mfi.validbox(), nghost);
            const auto& bx =
                utils::face_aware_boundary_box_intersection(gbx, dbx, ori);
            if (!bx.ok()) {
                continue;
            }

            const auto& targ_arr = (*m_ow_vof)(lev).const_array(mfi);
            const auto& arr = mfab[mfi].array();

            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
                arr(i, j, k) = targ_arr(i, j, k);
            });
            utils::extend_boundary_ghost_layers(bx, arr, ori, 0, 1);
        }
        utils::fill_transverse_ghosts(mfab, geom, fld.bcrec(), ori, 0, 1);
    }
}

void OceanWavesBoundary::set_density(
    const int lev,
    const amrex::Real /*time*/,
    const Field& fld,
    amrex::MultiFab& mfab) const
{

    if (m_rho1 < 0.0_rt) {
        return;
    }

    BL_PROFILE("kynema-sgf::OceanWavesBoundary::set_density");

    const auto& geom = m_mesh.Geom(lev);
    const auto& bctype = fld.bc_type();
    const int nghost = 1;
    const amrex::Real rho1 = m_rho1;
    const auto& domain = geom.growPeriodicDomain(nghost);

    for (amrex::OrientationIter oit; oit != nullptr; ++oit) {
        auto ori = oit();
        if ((bctype[ori] != BC::mass_inflow) &&
            (bctype[ori] != BC::mass_inflow_outflow) &&
            (bctype[ori] != BC::wave_generation)) {
            continue;
        }

        const int idir = ori.coordDir();
        const auto& dbx = ori.isLow() ? amrex::adjCellLo(domain, idir, nghost)
                                      : amrex::adjCellHi(domain, idir, nghost);

        for (amrex::MFIter mfi(mfab); mfi.isValid(); ++mfi) {
            auto gbx = amrex::grow(mfi.validbox(), nghost);
            const auto& bx =
                utils::face_aware_boundary_box_intersection(gbx, dbx, ori);
            if (!bx.ok()) {
                continue;
            }

            const auto& targ_vof = (*m_ow_vof)(lev).const_array(mfi);
            const auto& arr = mfab[mfi].array();

            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
                // Assume density is correct for gas phase only
                arr(i, j, k) = (targ_vof(i, j, k) * rho1) +
                               ((1.0_rt - targ_vof(i, j, k)) * arr(i, j, k));
            });
            utils::extend_boundary_ghost_layers(bx, arr, ori, 0, 1);
        }
        utils::fill_transverse_ghosts(mfab, geom, fld.bcrec(), ori, 0, 1);
    }
}

void OceanWavesBoundary::set_inflow_sibling_velocity(
    const int lev,
    const amrex::Real /*time*/,
    const Field& fld,
    const amrex::Array<amrex::MultiFab*, AMREX_SPACEDIM> mfabs) const
{
    BL_PROFILE("kynema-sgf::OceanWavesBoundary::set_inflow_sibling_velocity");

    const bool terrain_and_vof_exist = m_terrain_exists && m_vof_exists;
    // Mixed-cell weighting and gas-cell wave velocity extension: multiphase
    // only (waves as terrain keep boundary values)
    const bool extend_into_gas = m_vof_exists;
    const auto& bctype = fld.bc_type();
    const auto& geom = fld.repo().mesh().Geom(lev);

    for (amrex::OrientationIter oit; oit != nullptr; ++oit) {
        const auto ori = oit();
        if ((bctype[ori] != BC::mass_inflow) &&
            (bctype[ori] != BC::mass_inflow_outflow) &&
            (bctype[ori] != BC::wave_generation)) {
            continue;
        }

        const int idir = ori.coordDir();
        const auto& domain_box = geom.Domain();

        auto shift_to_interior =
            amrex::IntVect::TheDimensionVector(idir) * (ori.isLow() ? 1 : -1);

        for (int fdir = 0; fdir < AMREX_SPACEDIM; ++fdir) {

            // Only face-normal velocities populated here
            if (idir != fdir) {
                continue;
            }
            const auto& dbx = ori.isLow() ? amrex::bdryLo(domain_box, idir)
                                          : amrex::bdryHi(domain_box, idir);

            // Shift from valid face index to first cell-centered ghost
            amrex::IntVect shift_to_cc = {0, 0, 0};
            if (ori.isLow()) {
                --shift_to_cc[fdir];
            }

            auto& mfab = *mfabs[fdir];
#ifdef AMREX_USE_OMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
            for (amrex::MFIter mfi(mfab); mfi.isValid(); ++mfi) {
                const auto& vbx = mfi.validbox();
                const auto& bx = vbx & dbx;
                if (!bx.ok()) {
                    continue;
                }

                const auto& targ_vof = (*m_ow_vof)(lev).const_array(mfi);
                const auto& targ_arr = (*m_ow_velocity)(lev).const_array(mfi);
                const auto& marr = mfab[mfi].array();

                const auto terrain_blank_flags =
                    terrain_and_vof_exist
                        ? (*m_terrain_blank_ptr)(lev).const_array(mfi)
                        : amrex::Array4<int const>();

                amrex::ParallelFor(
                    bx, [=] AMREX_GPU_DEVICE(
                            const int i, const int j, const int k) {
                        amrex::IntVect cc_iv = {i, j, k};
                        cc_iv += shift_to_cc;
                        const amrex::IntVect cc_below =
                            cc_iv - amrex::IntVect::TheDimensionVector(2);

                        const amrex::Real tvf = targ_vof(cc_iv);
                        const amrex::Real u_gas = marr(i, j, k, 0);
                        if (tvf > constants::VOF_TOL) {
                            // Liquid cells: wave velocity; mixed cells
                            // (multiphase): vof-weighted wave and gas face
                            // velocity
                            marr(i, j, k, 0) =
                                extend_into_gas
                                    ? mixed_velocity(
                                          tvf, targ_arr(cc_iv, fdir), u_gas)
                                    : targ_arr(cc_iv, fdir);
                        } else if (extend_into_gas) {
                            // Gas cells above target liquid: boundary velocity
                            // of cell below (1st gas cell) or half of that from
                            // two cells below (2nd); used only where larger in
                            // magnitude than existing gas face velocity. Gas
                            // value of this face stands in for that of the
                            // mixed cell below
                            bool has_cand = false;
                            amrex::Real cand = 0.0_rt;
                            const amrex::IntVect cc_below2 =
                                cc_below -
                                amrex::IntVect::TheDimensionVector(2);
                            if (targ_vof.contains(cc_below) &&
                                targ_vof(cc_below) > constants::VOF_TOL) {
                                cand = mixed_velocity(
                                    targ_vof(cc_below),
                                    targ_arr(cc_below, fdir), u_gas);
                                has_cand = true;
                            } else if (
                                targ_vof.contains(cc_below2) &&
                                targ_vof(cc_below2) > constants::VOF_TOL) {
                                cand = 0.5_rt * mixed_velocity(
                                                    targ_vof(cc_below2),
                                                    targ_arr(cc_below2, fdir),
                                                    u_gas);
                                has_cand = true;
                            }
                            if (has_cand &&
                                std::abs(cand) > std::abs(marr(i, j, k, 0))) {
                                marr(i, j, k, 0) = cand;
                            }
                        }
                        if (terrain_and_vof_exist) {
                            // Terrain-blanked boundary-adjacent cell should set
                            // boundary velocity to 0
                            if (terrain_blank_flags(
                                    cc_iv + shift_to_interior) == 1) {
                                marr(i, j, k, 0) = 0.0_rt;
                            }
                        }
                    });
            }
        }
    }
}

} // namespace kynema_sgf
