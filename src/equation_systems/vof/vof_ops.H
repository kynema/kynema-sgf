#ifndef VOF_OPS_H
#define VOF_OPS_H

#include "src/equation_systems/vof/vof.H"
#include "src/physics/multiphase/MultiPhase.H"
#include "AMReX_MultiFabUtil.H"
#include "AMReX_Reduce.H"
#include "AMReX_GpuAtomic.H"
#include "AMReX_GpuContainers.H"

namespace kynema_sgf::pde {

/* Field registration operator for VOF equation system */
template <typename Scheme>
struct FieldRegOp<VOF, Scheme>
{
    explicit FieldRegOp(CFDSim& sim_in) : sim(sim_in) {}

    PDEFields operator()(const SimTime& time)
    {
        auto& repo = sim.repo();
        auto fields = create_fields_instance<VOF, Scheme>(time, repo);

        auto& levelset = repo.declare_cc_field("levelset", 1, 3, 1);
        auto& curvature = repo.declare_cc_field("interface_curvature", 1, 1, 1);

        levelset.set_default_fillpatch_bc(sim.time());
        curvature.set_default_fillpatch_bc(sim.time());

        // Register fields for output/restart
        auto& iomgr = sim.io_manager();
        iomgr.register_io_var(fields.field.name());

        return fields;
    }

    CFDSim& sim;
};

/* Right-hand side (RHS) evaluator for VOF transport equation */
template <typename Scheme>
struct ComputeRHSOp<VOF, Scheme>
{
    explicit ComputeRHSOp(PDEFields& fields_in) : fields(fields_in) {}

    void predictor_rhs(
        const DiffusionType /*unused*/,
        const amrex::Real /*unused*/,
        bool /*unused*/)
    {}

    void corrector_rhs(
        const DiffusionType /*unused*/,
        const amrex::Real /*unused*/,
        bool /*unused*/)
    {}

    void improve_explicit_diff(const amrex::Real /*unused*/) {}

    // data members
    PDEFields& fields;
};

/* Implementation of post-processing actions for the VOF equation */

template <>
struct PostSolveOp<VOF>
{
    PostSolveOp(CFDSim& sim, PDEFields& fields) : m_sim(sim), m_fields(fields)
    {}

    /** Average the fine level down into the covered terrain cells of lev
     *
     *  Only covered cells that are blanked are replaced; covered fluid cells
     *  keep the values they get from the averaged-down fine-level fluxes.
     */
    void average_down_covered_terrain(const int lev)
    {
        auto& repo = m_sim.repo();
        const auto& blanking = repo.get_int_field("terrain_blank");
        auto& vof = m_fields.field;
        const auto& ba = m_sim.mesh().boxArray(lev);
        const auto& dm = m_sim.mesh().DistributionMap(lev);

        amrex::MultiFab avg(ba, dm, 1, 0);
        amrex::MultiFab::Copy(avg, vof(lev), 0, 0, 1, 0);
        amrex::average_down(
            vof(lev + 1), avg, 0, 1, m_sim.mesh().refRatio(lev));
        // 1 = covered by the finer level
        const auto covered = amrex::makeFineMask(
            ba, dm, m_sim.mesh().boxArray(lev + 1), m_sim.mesh().refRatio(lev),
            0, 1);

        const auto blank_arrs = blanking(lev).const_arrays();
        const auto cov_arrs = covered.const_arrays();
        const auto avg_arrs = avg.const_arrays();
        const auto vof_arrs = vof(lev).arrays();
        amrex::ParallelFor(
            vof(lev), amrex::IntVect(0),
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                if (cov_arrs[nbx](i, j, k) == 1 &&
                    blank_arrs[nbx](i, j, k) == 1) {
                    vof_arrs[nbx](i, j, k) = avg_arrs[nbx](i, j, k);
                }
            });
        amrex::Gpu::streamSynchronize();
    }

    /** Box-planes of a level that are filled as a whole
     *
     *  A box-plane is the set of cells of one box in one k-plane. It
     *  qualifies when neither it nor any box next to it (periodic images
     *  included) has an unblanked cell in that plane. Returns one flag per
     *  local box and plane, indexed local_index * nkm + (k - kmlo), for the
     *  planes kmlo <= k < kmlo + nkm.
     */
    amrex::Gpu::DeviceVector<int> box_fill_planes(
        const int lev,
        const amrex::MultiFab& buf,
        const int kmlo,
        const int nkm)
    {
        const auto& blanking = m_sim.repo().get_int_field("terrain_blank");
        const auto& ba = buf.boxArray();
        const auto nbox = static_cast<amrex::Long>(ba.size());
        const int kmhi = kmlo + nkm - 1;

        // Box-planes (of all boxes) that hold an unblanked cell
        amrex::Gpu::DeviceVector<int> wet(nbox * nkm, 0);
        for (amrex::MFIter mfi(buf); mfi.isValid(); ++mfi) {
            amrex::Box bx = mfi.validbox();
            bx.setSmall(2, amrex::max(bx.smallEnd(2), kmlo));
            bx.setBig(2, amrex::min(bx.bigEnd(2), kmhi));
            if (!bx.ok()) {
                continue;
            }
            const auto blk = blanking(lev).const_array(mfi);
            int* wb =
                wet.data() + (static_cast<amrex::Long>(mfi.index()) * nkm);
            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
                if (blk(i, j, k) == 0) {
                    int* flag = wb + (k - kmlo);
                    if (*flag == 0) {
                        amrex::HostDevice::Atomic::Add(flag, 1);
                    }
                }
            });
        }
        amrex::Gpu::streamSynchronize();
        amrex::Vector<int> wet_h(wet.size());
        amrex::Gpu::copy(
            amrex::Gpu::deviceToHost, wet.begin(), wet.end(), wet_h.begin());
        amrex::ParallelAllReduce::Max(
            wet_h.data(), static_cast<int>(wet_h.size()),
            amrex::ParallelContext::CommunicatorSub());

        const auto shifts = m_sim.mesh().Geom(lev).periodicity().shiftIntVect();
        amrex::Vector<int> qual_h(
            static_cast<amrex::Long>(buf.local_size()) * nkm, 0);
        for (amrex::MFIter mfi(buf); mfi.isValid(); ++mfi) {
            const int ib = mfi.index();
            const auto off = static_cast<amrex::Long>(mfi.LocalIndex()) * nkm;
            amrex::Vector<amrex::Long> nbrs;
            for (const auto& sh : shifts) {
                for (const auto& is :
                     ba.intersections(amrex::grow(ba[ib], 1) + sh)) {
                    if (is.first != ib) {
                        nbrs.push_back(
                            static_cast<amrex::Long>(is.first) * nkm);
                    }
                }
            }
            const auto& vb = mfi.validbox();
            const auto self = static_cast<amrex::Long>(ib) * nkm;
            for (int kk = 0; kk < nkm; ++kk) {
                const int k = kmlo + kk;
                if (k < vb.smallEnd(2) || k > vb.bigEnd(2) ||
                    wet_h[self + kk] != 0) {
                    continue;
                }
                bool dry = true;
                for (const auto n : nbrs) {
                    if (wet_h[n + kk] != 0) {
                        dry = false;
                        break;
                    }
                }
                qual_h[off + kk] = dry ? 1 : 0;
            }
        }
        amrex::Gpu::DeviceVector<int> qual(qual_h.size());
        amrex::Gpu::copy(
            amrex::Gpu::hostToDevice, qual_h.begin(), qual_h.end(),
            qual.begin());
        return qual;
    }

    /** Lateral fill of the uncovered blanked cells of one level
     *
     *  Blanked cells that border unblanked cells (including diagonally, within
     *  the k-plane) take the average vof of those neighbors; the fill then
     *  propagates inward one layer per sweep. Only uncovered cells of this
     *  level are sources or targets; no coarser- or finer-level data is used.
     *
     *  The value donated by an unblanked cell is clipped using its unblanked
     *  neighbors directly above and below: a cell beneath a (nearly) full
     *  cell is submerged and donates 1; otherwise, a cell above a (nearly)
     *  empty cell is above the free surface and donates 0. Only cells at the
     *  free surface donate their own value, so small departures from 0 or 1
     *  away from the surface are not spread into the terrain.
     *
     *  With clipped donors, nearly every plane has donors that are all 0 or
     *  all 1. The blanked cells of such a plane are set to that value
     *  directly, and only the planes with other donor values are swept.
     *
     *  Within a swept plane, a box that has no unblanked cell in that plane,
     *  and whose neighboring boxes have none either, is filled as a whole:
     *  once at least two cells of the ring around the box are assigned, all
     *  its cells take the ring average. The fill then crosses such boxes in
     *  one sweep each instead of one sweep per cell. Boxes with or next to
     *  unblanked cells are swept cell by cell.
     */
    void fill_level(const int lev, kynema_sgf::ScratchField& scratch)
    {
        auto& repo = m_sim.repo();
        const auto& blanking = repo.get_int_field("terrain_blank");
        auto& vof = m_fields.field;
        const int nlevels = repo.num_active_levels();
        constexpr amrex::Real vof_tiny = 1.0e-8_rt;
        constexpr amrex::Real clip_tol = 1.0e-2_rt;

        auto& buf = scratch(lev);
        const auto periodicity = m_sim.mesh().Geom(lev).periodicity();
        const auto ngrow = buf.nGrowVect();
        const auto domain = m_sim.mesh().Geom(lev).Domain();
        amrex::iMultiFab level_mask;
        if (lev < nlevels - 1) {
            level_mask = amrex::makeFineMask(
                m_sim.mesh().boxArray(lev), m_sim.mesh().DistributionMap(lev),
                m_sim.mesh().boxArray(lev + 1), m_sim.mesh().refRatio(lev), 1,
                0);
        } else {
            level_mask.define(
                m_sim.mesh().boxArray(lev), m_sim.mesh().DistributionMap(lev),
                1, 0, amrex::MFInfo());
            level_mask.setVal(1);
        }
        buf.setVal(-1.0_rt);

        const auto blank_arrs = blanking(lev).const_arrays();
        const auto mask_arrs = level_mask.const_arrays();
        {
            const auto buf_arrs = buf.arrays();
            const auto vof_arrs = vof(lev).const_arrays();
            amrex::ParallelFor(
                buf, amrex::IntVect(0),
                [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                    if (mask_arrs[nbx](i, j, k) == 1 &&
                        domain.contains(i, j, k) &&
                        blank_arrs[nbx](i, j, k) == 0) {
                        amrex::Real val = vof_arrs[nbx](i, j, k);
                        if (blank_arrs[nbx](i, j, k + 1) == 0 &&
                            vof_arrs[nbx](i, j, k + 1) >= 1.0_rt - clip_tol) {
                            val = 1.0_rt;
                        } else if (
                            blank_arrs[nbx](i, j, k - 1) == 0 &&
                            vof_arrs[nbx](i, j, k - 1) < clip_tol) {
                            val = 0.0_rt;
                        }
                        buf_arrs[nbx](i, j, k, 0) = val;
                    }
                });
            amrex::Gpu::streamSynchronize();
        }

        // Each k-plane is filled independently. In a plane whose donors are
        // all 0 or all 1, every reachable cell receives that value, so the
        // blanked cells of such a plane are set directly. Only the remaining
        // (mixed) planes are swept.
        const int klo = domain.smallEnd(2);
        const int nk = domain.length(2);
        // Per plane: [0, nk) has a 0 donor, [nk, 2nk) has a 1 donor,
        // [2nk, 3nk) has another donor value
        const int nflags = 3 * nk;
        amrex::Gpu::DeviceVector<int> has_val(nflags, 0);
        {
            auto* hv = has_val.data();
            const auto buf_arrs = buf.const_arrays();
            amrex::ParallelFor(
                buf, amrex::IntVect(0),
                [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                    const amrex::Real val = buf_arrs[nbx](i, j, k, 0);
                    if (val >= 0.0_rt) {
                        // Exactly 0 or exactly 1 (donors lie in [0, 1]); any
                        // other value, however close, makes the plane mixed
                        const bool is_zero = !(val > 0.0_rt);
                        const bool is_one = !(val < 1.0_rt) && !(val > 1.0_rt);
                        const int kind = is_zero ? 0 : (is_one ? 1 : 2);
                        const int idx = (kind * nk) + (k - klo);
                        int* flag = hv + idx;
                        if (*flag == 0) {
                            amrex::HostDevice::Atomic::Add(flag, 1);
                        }
                    }
                });
            amrex::Gpu::streamSynchronize();
        }
        amrex::Vector<int> has_val_h(nflags);
        amrex::Gpu::copy(
            amrex::Gpu::deviceToHost, has_val.begin(), has_val.end(),
            has_val_h.begin());
        amrex::ParallelAllReduce::Max(
            has_val_h.data(), nflags,
            amrex::ParallelContext::CommunicatorSub());

        // Uniform value per plane, or -1 when the plane has no donors or is
        // mixed; mixed planes lie within [kmix_lo, kmix_hi]
        amrex::Vector<amrex::Real> uniform_h(nk, -1.0_rt);
        int kmix_lo = domain.bigEnd(2) + 1;
        int kmix_hi = klo - 1;
        for (int kk = 0; kk < nk; ++kk) {
            const int n_types =
                has_val_h[kk] + has_val_h[nk + kk] + has_val_h[(2 * nk) + kk];
            if (n_types == 1 && has_val_h[(2 * nk) + kk] == 0) {
                uniform_h[kk] = (has_val_h[nk + kk] > 0) ? 1.0_rt : 0.0_rt;
            } else if (n_types > 0) {
                kmix_lo = amrex::min(kmix_lo, kk + klo);
                kmix_hi = amrex::max(kmix_hi, kk + klo);
            }
        }
        amrex::Gpu::DeviceVector<amrex::Real> uniform(nk);
        amrex::Gpu::copy(
            amrex::Gpu::hostToDevice, uniform_h.begin(), uniform_h.end(),
            uniform.begin());
        {
            const auto* un = uniform.data();
            const auto buf_arrs = buf.arrays();
            amrex::ParallelFor(
                buf, amrex::IntVect(0),
                [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                    auto bf = buf_arrs[nbx];
                    if (bf(i, j, k, 0) < 0.0_rt) {
                        bf(i, j, k, 0) = un[k - klo];
                    }
                });
            amrex::Gpu::streamSynchronize();
        }
        buf.FillBoundary(0, 1, ngrow, periodicity);
        // Cells outside the swept planes keep equal values in both components
        amrex::MultiFab::Copy(buf, buf, 0, 1, 1, ngrow);

        // Box-planes filled as a whole, and per sweep the value each one
        // takes (negative until its ring has at least two assigned cells)
        const int nkm = amrex::max(kmix_hi - kmix_lo + 1, 0);
        const int nbp = buf.local_size() * nkm;
        amrex::Gpu::DeviceVector<int> box_fill;
        amrex::Gpu::DeviceVector<amrex::Real> ring_val(nbp);
        amrex::Gpu::DeviceVector<amrex::Box> local_boxes(buf.local_size());
        if (nkm > 0) {
            box_fill = box_fill_planes(lev, buf, kmix_lo, nkm);
            amrex::Vector<amrex::Box> boxes_h(buf.local_size());
            for (amrex::MFIter mfi(buf); mfi.isValid(); ++mfi) {
                boxes_h[mfi.LocalIndex()] = mfi.validbox();
            }
            amrex::Gpu::copy(
                amrex::Gpu::hostToDevice, boxes_h.begin(), boxes_h.end(),
                local_boxes.begin());
        }

        int src = 0;
        while (kmix_lo <= kmix_hi) {
            const int dst = 1 - src;
            if (nbp > 0) {
                const auto buf_carrs = buf.const_arrays();
                const int* bfill = box_fill.data();
                const amrex::Box* lboxes = local_boxes.data();
                amrex::Real* rval = ring_val.data();
                const int kmlo = kmix_lo;
                const int s = src;
                amrex::ParallelFor(nbp, [=] AMREX_GPU_DEVICE(int idx) {
                    rval[idx] = -1.0_rt;
                    if (bfill[idx] == 0) {
                        return;
                    }
                    const int li = idx / nkm;
                    const int k = kmlo + (idx % nkm);
                    const auto& a = buf_carrs[li];
                    const auto lo = amrex::lbound(lboxes[li]);
                    const auto hi = amrex::ubound(lboxes[li]);
                    // Already assigned (all cells of the box-plane together)
                    if (a(lo.x, lo.y, k, s) >= 0.0_rt) {
                        return;
                    }
                    amrex::Real sum = 0.0_rt;
                    int cnt = 0;
                    auto add = [&](const int ii, const int jj) {
                        if (domain.contains(ii, jj, k)) {
                            const amrex::Real nval = a(ii, jj, k, s);
                            if (nval >= 0.0_rt) {
                                sum += nval;
                                ++cnt;
                            }
                        }
                    };
                    for (int ii = lo.x - 1; ii <= hi.x + 1; ++ii) {
                        add(ii, lo.y - 1);
                        add(ii, hi.y + 1);
                    }
                    for (int jj = lo.y; jj <= hi.y; ++jj) {
                        add(lo.x - 1, jj);
                        add(hi.x + 1, jj);
                    }
                    if (cnt > 1) {
                        amrex::Real val = sum / static_cast<amrex::Real>(cnt);
                        // Snap to VOF bounds
                        if (val < vof_tiny) {
                            val = 0.0_rt;
                        } else if (val > 1.0_rt - vof_tiny) {
                            val = 1.0_rt;
                        }
                        rval[idx] = val;
                    }
                });
            }
            amrex::ReduceOps<amrex::ReduceOpSum> reduce_op;
            amrex::ReduceData<amrex::Long> reduce_data(reduce_op);
            for (amrex::MFIter mfi(buf); mfi.isValid(); ++mfi) {
                amrex::Box bx = mfi.validbox();
                bx.setSmall(2, amrex::max(bx.smallEnd(2), kmix_lo));
                bx.setBig(2, amrex::min(bx.bigEnd(2), kmix_hi));
                if (!bx.ok()) {
                    continue;
                }
                const auto bf = buf.array(mfi);
                const auto off =
                    static_cast<amrex::Long>(mfi.LocalIndex()) * nkm;
                const int* bfill = box_fill.data() + off;
                const amrex::Real* rval = ring_val.data() + off;
                const int kmlo = kmix_lo;
                reduce_op.eval(
                    bx, reduce_data,
                    [=] AMREX_GPU_DEVICE(
                        int i, int j, int k) -> amrex::GpuTuple<amrex::Long> {
                        const amrex::Real cur = bf(i, j, k, src);
                        if (cur >= 0.0_rt) {
                            bf(i, j, k, dst) = cur;
                            return {0};
                        }
                        if (bfill[k - kmlo] != 0) {
                            const amrex::Real val = rval[k - kmlo];
                            bf(i, j, k, dst) = val;
                            return {val >= 0.0_rt ? 1 : 0};
                        }
                        amrex::Real sum = 0.0_rt;
                        int cnt = 0;
                        for (int ni = -1; ni <= 1; ++ni) {
                            for (int nj = -1; nj <= 1; ++nj) {
                                const int ii = i + ni;
                                const int jj = j + nj;
                                if (!domain.contains(ii, jj, k)) {
                                    continue;
                                }
                                const amrex::Real nval = bf(ii, jj, k, src);
                                if (nval >= 0.0_rt && (ni != 0 || nj != 0)) {
                                    sum += nval;
                                    ++cnt;
                                }
                            }
                        }
                        if (cnt > 1) {
                            amrex::Real val =
                                sum / static_cast<amrex::Real>(cnt);
                            // Snap to VOF bounds
                            if (val < vof_tiny) {
                                val = 0.0_rt;
                            } else if (val > 1.0_rt - vof_tiny) {
                                val = 1.0_rt;
                            }
                            bf(i, j, k, dst) = val;
                            return {1};
                        }
                        bf(i, j, k, dst) = -1.0_rt;
                        return {0};
                    });
            }
            amrex::Long nfilled = amrex::get<0>(reduce_data.value(reduce_op));
            amrex::ParallelDescriptor::ReduceLongSum(nfilled);
            buf.FillBoundary(dst, 1, ngrow, periodicity);
            src = dst;
            // No cell was assigned during this sweep; nothing left to do
            if (nfilled == 0) {
                break;
            }
        }

        const auto buf_arrs = buf.const_arrays();
        const auto vof_arrs = vof(lev).arrays();
        amrex::ParallelFor(
            vof(lev), amrex::IntVect(0),
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                const amrex::Real val = buf_arrs[nbx](i, j, k, src);
                if (mask_arrs[nbx](i, j, k) == 1 &&
                    blank_arrs[nbx](i, j, k) == 1 && val >= 0.0_rt) {
                    vof_arrs[nbx](i, j, k) = val;
                }
            });
        amrex::Gpu::streamSynchronize();
    }

    /** Extrapolate vof laterally into terrain-blanked cells
     *
     *  Levels are processed from finest to coarsest. On each level, the
     *  uncovered blanked cells are filled laterally from that level's
     *  uncovered unblanked cells. Before a coarser level is filled, its
     *  covered blanked cells are set to the average of the (already filled)
     *  finer level, so terrain values on coarse levels are consistent with
     *  the finer levels above them.
     */
    void extrapolate_vof_into_terrain()
    {
        auto& repo = m_sim.repo();
        auto& vof = m_fields.field;
        const int nlevels = repo.num_active_levels();

        // Two components used to ping-pong between sweeps so that values
        // assigned during a sweep are not used as sources within that sweep.
        // A negative value flags a cell that has not been assigned yet.
        auto scratch = repo.create_scratch_field(2, 1);

        for (int lev = nlevels - 1; lev >= 0; --lev) {
            if (lev < nlevels - 1) {
                average_down_covered_terrain(lev);
            }
            fill_level(lev, *scratch);
        }

        vof.fillpatch(m_sim.time().new_time());
    }

    void operator()(const amrex::Real /*unused*/)
    {
        m_fields.field.fillpatch(m_sim.time().new_time());

        if (m_sim.repo().int_field_exists("terrain_blank")) {
            extrapolate_vof_into_terrain();
        }

        auto& multiphase = m_sim.physics_manager().get<MultiPhase>();
        multiphase.set_density_via_vof();

        // Calculate n+1/2 density
        multiphase.set_nph_density();
        // Convert advalpha to advrho
        multiphase.calculate_advected_facedensity();
    }

    CFDSim& m_sim;
    PDEFields& m_fields;
};

} // namespace kynema_sgf::pde

#endif /* VOF_OPS_H */
