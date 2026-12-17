#ifndef W2A_WAVES_OPS_H
#define W2A_WAVES_OPS_H

#include "src/ocean_waves/relaxation_zones/W2AWaves.H"
#include "src/ocean_waves/OceanWavesOps.H"
#include "src/ocean_waves/OceanWaves.H"
#include "src/ocean_waves/relaxation_zones/relaxation_zones_ops.H"
#include "src/equation_systems/vof/volume_fractions.H"
#include "src/physics/multiphase/MultiPhase.H"
#include "src/core/FieldRepo.H"
#include "src/core/field_ops.H"
#include "src/equation_systems/BCOps.H"
#include "AMReX_MultiFabUtil.H"
#include "AMReX_REAL.H"
#include <array>

using namespace amrex::literals;

#ifdef KYNEMA_SGF_USE_W2A
namespace {
int evaluate_read_resize(
    int& ntime,
    bool& read_flag,
    bool& resize_flag,
    amrex::Real& wtime,
    amrex::Real& t_last,
    const int new_ntime,
    const amrex::Real wtinit,
    const amrex::Real wdt,
    const amrex::Real time)
{
    // Flag to indicate that data must be read twice for interpolation
    int double_data = 0;
    // Check if time indicates reading must take place
    if (new_ntime != ntime) {
        // New data is needed - reading should happen
        read_flag = true;
        // If time index has proceeded more than 1 step
        if (new_ntime > ntime + 1) {
            // Double reading is necessary
            double_data = 1;
        }
        // Time index for reading
        ntime = new_ntime;
        // Sim time to go with recorded data
        wtime = new_ntime * wdt - wtinit;
        // If double reading is deemed necessary, check for convenience
        if (double_data == 1 && std::abs(wtime - time) <= 1.0e-10_rt) {
            // Reading can be done just once, w2a fields replace ow fields
            double_data = 2;
        }
    }
    // Check if reading must take place for other reasons
    if (t_last < -1.0e-10_rt) {
        // Signifies initialization from scratch without waves or a restart
        read_flag = true;
        // Resizing needs to happen for the first time
        resize_flag = true;

        // Confirm that new time is not coincident with modes time step
        if (std::abs(wtime - time) > 1.0e-10_rt) {
            // Data must be read before and after wtime
            double_data = 1;
        } else {
            // Data need only be read once, w2a fields will replace ow fields
            double_data = 2;
        }

    } else if (std::abs(t_last) < 1.0e-10_rt) {
        // Signifies initialization with waves
        read_flag = true;
        // Resizing needs to happen for the first time
        resize_flag = true;

        // levelset and velocity fields are up-to-date at t=0
        // interpolation is ready to go
    }
    // Record latest time as 'last' for next timestep
    t_last = time;
    // Return flag regarding double reading
    return double_data;
}

int update_offset_timestep(const int ntime, const int n0)
{
    // Offending timestep (goes too far): ntime + offset
    // Farthest back timesteps are permitted to go: n0
    // Subtract offset by offending timestep, add back lower limit
    // new offset = offset - (ntime + offset) + n0
    return (-ntime + n0);
}

void check_modes_error(std::string& error)
{
    const int root = amrex::ParallelDescriptor::IOProcessorNumber();
    int length = static_cast<int>(error.size());
    amrex::ParallelDescriptor::Bcast(&length, 1, root);
    if (!length) return;
    error.resize(length);
    amrex::ParallelDescriptor::Bcast(error.data(), error.size(), root);
    amrex::Abort(error);
}

template <typename VT>
void initialize_modes_reader(
    ReadModes<VT>& reader, const std::string& filename, bool is_ocean)
{
    ModesMetadata metadata;
    std::string error;
    if (amrex::ParallelDescriptor::IOProcessor()) {
        try {
            if (!reader.initialize(filename, is_ocean, false, false))
                throw std::runtime_error(
                    "Waves2AMR: cannot open modes file " + filename);
            metadata = reader.metadata();
        } catch (const std::exception& exception) {
            error = exception.what();
        }
    }
    check_modes_error(error);
    const int root = amrex::ParallelDescriptor::IOProcessorNumber();
    amrex::ParallelDescriptor::Bcast(
        metadata.dimensions.data(), metadata.dimensions.size(), root);
    amrex::ParallelDescriptor::Bcast(
        metadata.scalars.data(), metadata.scalars.size(), root);
    if (!amrex::ParallelDescriptor::IOProcessor())
        reader.initialize(metadata, is_ocean);
}

template <typename VT>
void broadcast_modes(std::vector<VT>& modes)
{
    // Broadcast bytes for real and complex coefficients without depending on
    // MPI complex datatype support. Chunking avoids MPI's int-count limit.
    auto* bytes = reinterpret_cast<char*>(modes.data());
    std::size_t remaining = modes.size() * sizeof(VT);
    const int root = amrex::ParallelDescriptor::IOProcessorNumber();
    while (remaining) {
        const auto count = std::min(
            remaining,
            static_cast<std::size_t>(std::numeric_limits<int>::max()));
        amrex::ParallelDescriptor::Bcast(bytes, count, root);
        bytes += count;
        remaining -= count;
    }
}

void read_wave_modes(
    kynema_sgf::ocean_waves::W2AWaves::MetaType& wdata, int ntime_off = 0)
{
    BL_PROFILE("Waves2AMR::read_wave_modes");
    const int root = amrex::ParallelDescriptor::IOProcessorNumber();
    // Status: 1 = new coefficients, 2 = coefficients already distributed.
    int state[3]{1, wdata.n_offset, 0};
    std::string error;
    if (amrex::ParallelDescriptor::IOProcessor()) {
        try {
            const bool rates = wdata.cubic_time;
            auto read = [&](int step) {
                BL_PROFILE("Waves2AMR::parse_modes");
                return wdata.is_ocean
                           ? wdata.c_rmodes.read_into(
                                 step, wdata.c_mX, wdata.c_mY, wdata.c_mZ,
                                 wdata.c_mFS, nullptr,
                                 rates ? &wdata.c_mT : nullptr,
                                 rates ? &wdata.c_mFST : nullptr)
                           : wdata.r_rmodes.read_into(
                                 step, wdata.r_mX, wdata.r_mY, wdata.r_mZ,
                                 wdata.r_mFS, &wdata.r_mAdd,
                                 rates ? &wdata.r_mT : nullptr,
                                 rates ? &wdata.r_mFST : nullptr,
                                 rates ? &wdata.r_mAddT : nullptr);
            };
            const auto step = static_cast<long long>(wdata.ntime) +
                              wdata.n_offset + ntime_off;
            if (step < -1 || step > std::numeric_limits<int>::max())
                throw std::runtime_error(
                    "Waves2AMR: invalid requested timestep");
            state[2] = static_cast<int>(step);
            if (state[2] == wdata.loaded_modes_step) {
                state[0] = 2;
            } else if (!read(state[2])) {
                state[1] = update_offset_timestep(wdata.ntime, wdata.n_winit);
                state[2] = wdata.ntime + state[1] + ntime_off;
                amrex::Print()
                    << "WARNING (waves2amr_ops): end of mode data "
                       "file detected, resetting to beginning of mode data.\n";
                if (state[2] == wdata.loaded_modes_step) {
                    state[0] = 2;
                } else if (!read(state[2]))
                    throw std::runtime_error(
                        "Waves2AMR: EOF after resetting modes; check "
                        "HOS_init_time, "
                        "HOS_init_timestep and the modes file length");
            }
        } catch (const std::exception& exception) {
            error = exception.what();
        }
    }
    check_modes_error(error);
    amrex::ParallelDescriptor::Bcast(state, 3, root);
    wdata.n_offset = state[1];
    if (state[0] == 1) {
        BL_PROFILE("Waves2AMR::broadcast_modes");
        if (wdata.cubic_time) {
            // Receiving ranks need sized destinations for the derivatives
            wdata.c_mT.resize(wdata.c_mX.size());
            wdata.c_mFST.resize(wdata.c_mX.size());
            wdata.r_mT.resize(wdata.r_mX.size());
            wdata.r_mFST.resize(wdata.r_mX.size());
            wdata.r_mAddT.resize(wdata.r_mAdd.size());
        }
        if (wdata.is_ocean) {
            for (auto* modes :
                 {&wdata.c_mX, &wdata.c_mY, &wdata.c_mZ, &wdata.c_mFS})
                broadcast_modes(*modes);
            if (wdata.cubic_time) {
                for (auto* modes : {&wdata.c_mT, &wdata.c_mFST})
                    broadcast_modes(*modes);
            }
        } else {
            for (auto* modes :
                 {&wdata.r_mX, &wdata.r_mY, &wdata.r_mZ, &wdata.r_mFS,
                  &wdata.r_mAdd})
                broadcast_modes(*modes);
            if (wdata.cubic_time) {
                for (auto* modes : {&wdata.r_mT, &wdata.r_mFST, &wdata.r_mAddT})
                    broadcast_modes(*modes);
            }
        }
        if (wdata.cubic_time) {
            // Velocity mode rates follow from the dphi/dt modes
            try {
                if (wdata.is_ocean) {
                    modes_hosgrid::ocean_velocity_rate_modes(
                        wdata.c_rmodes.get_first_fft_dimension(),
                        wdata.c_rmodes.get_second_fft_dimension(),
                        wdata.c_rmodes.get_xlen(), wdata.c_rmodes.get_ylen(),
                        wdata.c_rmodes.get_depth(), wdata.c_rmodes.get_L(),
                        wdata.c_mT, wdata.c_mXt, wdata.c_mYt, wdata.c_mZt);
                } else {
                    modes_hosgrid::nwt_velocity_rate_modes(
                        wdata.r_rmodes.get_first_fft_dimension(),
                        wdata.r_rmodes.get_second_fft_dimension(),
                        wdata.r_rmodes.get_xlen(), wdata.r_rmodes.get_ylen(),
                        wdata.r_rmodes.get_L(), wdata.r_mT, wdata.r_mXt,
                        wdata.r_mYt, wdata.r_mZt);
                }
            } catch (const std::exception& exception) {
                amrex::Abort(exception.what());
            }
        }
    }
    wdata.loaded_modes_step = state[2];
}

void report_reconstruction(
    kynema_sgf::ocean_waves::W2AWaves::MetaType& wdata,
    const modes_hosgrid::OceanReconstructionStats& stats,
    std::size_t nx,
    std::size_t ny)
{
    if (stats.selections == wdata.reported_selection) return;
    wdata.reported_selection = stats.selections;
    amrex::AllPrint out;
    out << "OceanWaves: rank " << amrex::ParallelDescriptor::MyProc()
        << " reconstruction " << stats.method << ", local nodes " << nx << " x "
        << ny << ", accounted scratch " << stats.scratch_bytes << " bytes";
    if (wdata.reconstruction_options.method == "pruned_deterministic") {
        out << ", deterministic selection\n";
    } else {
        out << ", calibrated transform " << stats.seconds << " s\n";
    }
}

void reconstruct_ocean_samples(
    kynema_sgf::ocean_waves::W2AWaves::MetaType& wdata,
    const std::vector<std::complex<double>>& modes,
    const std::vector<int>& xs,
    const std::vector<int>& ys,
    amrex::Gpu::DeviceVector<amrex::Real>& output,
    double scale = 1.)
{
    try {
        // Account for the other two device components and compact depth modes.
        const auto reserved = wdata.reconstruction_reserved_bytes +
                              2 * xs.size() * ys.size() * sizeof(amrex::Real) +
                              3 * modes.size() * sizeof(std::complex<double>);
        auto samples = wdata.reconstruction->evaluate(modes, xs, ys, reserved);
        for (auto& sample : samples) sample *= scale;
        AMREX_ALWAYS_ASSERT(output.size() == samples.size());
        amrex::Gpu::copy(
            amrex::Gpu::hostToDevice, samples.begin(), samples.end(),
            output.begin());
        report_reconstruction(
            wdata, wdata.reconstruction->stats(), xs.size(), ys.size());
    } catch (const std::exception& error) {
        amrex::Abort(error.what());
    }
}

void reserve_wave_stencils(
    kynema_sgf::ocean_waves::W2AWaves::MetaType& wdata,
    const amrex::Vector<amrex::MultiFab*>& fields)
{
    auto& bytes = wdata.reconstruction_reserved_bytes;
    bytes = (static_cast<std::size_t>(wdata.n0_sp) + wdata.n1_sp) * sizeof(int);
    for (auto* field : fields) {
        for (amrex::MFIter mfi(*field); mfi.isValid(); ++mfi) {
            const auto cells = mfi.growntilebox();
            bytes +=
                static_cast<std::size_t>(cells.length(0)) * cells.length(1) *
                (wdata.interpolation == interp_to_mfab::Interpolation::cubic
                     ? 12
                     : 24) *
                sizeof(amrex::Real);
        }
    }
}

// With rate = true, stream d(eta)/dt (without the levelset offset) instead
void stream_wave_elevation(
    kynema_sgf::ocean_waves::W2AWaves::MetaType& wdata,
    const amrex::Vector<amrex::MultiFab*>& fields,
    const amrex::Vector<amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>>& problo,
    const amrex::Vector<amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>>& dx,
    const bool rate = false)
{
    reserve_wave_stencils(wdata, fields);
    const double scale =
        wdata.dimL / (rate ? (wdata.is_ocean ? wdata.c_rmodes.get_T()
                                             : wdata.r_rmodes.get_T())
                           : 1.);
    interp_to_mfab::local_eta_to_levelset_field(
        wdata.n0_sp, wdata.n1_sp, wdata.dx0, wdata.dx1, wdata.xlo0, wdata.xlo1,
        wdata.zsl, wdata.is_ocean, fields, problo, dx,
        [&](const auto& xs, const auto& ys, auto& eta) {
            if (wdata.is_ocean) {
                reconstruct_ocean_samples(
                    wdata, rate ? wdata.c_mFST : wdata.c_mFS, xs, ys, eta,
                    scale);
            } else {
                try {
                    // Match velocity's reservation so the shared FFT plan
                    // remains valid when alternating elevation and velocity.
                    const auto samples_count = xs.size() * ys.size();
                    auto samples = wdata.nwt_reconstruction->evaluate(
                        rate ? wdata.r_mFST : wdata.r_mFS, true, true, xs, ys,
                        wdata.reconstruction_reserved_bytes +
                            3 * samples_count * sizeof(amrex::Real) +
                            wdata.nwt_reconstruction->velocity_scratch_bytes(
                                samples_count));
                    for (auto& sample : samples) sample *= scale;
                    amrex::Gpu::copy(
                        amrex::Gpu::hostToDevice, samples.begin(),
                        samples.end(), eta.begin());
                    report_reconstruction(
                        wdata, wdata.nwt_reconstruction->stats(), xs.size(),
                        ys.size());
                } catch (const std::exception& error) {
                    amrex::Abort(error.what());
                }
            }
        },
        wdata.interpolation, !rate);
}

// With rate = true, stream the velocity time derivative instead
void stream_wave_velocity(
    kynema_sgf::ocean_waves::W2AWaves::MetaType& wdata,
    const amrex::Vector<amrex::MultiFab*>& fields,
    const amrex::Vector<amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>>& problo,
    const amrex::Vector<amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>>& dx,
    const amrex::Vector<int>& indices,
    const bool rate = false)
{
    reserve_wave_stencils(wdata, fields);
    // Velocity modes are scaled by dimL / dimT; a rate needs one more 1 / dimT
    const double dimT =
        wdata.is_ocean ? wdata.c_rmodes.get_T() : wdata.r_rmodes.get_T();
    const double scale_T = rate ? dimT * dimT : dimT;
    interp_to_mfab::stream_velocity_to_field(
        wdata.n0_sp, wdata.n1_sp, wdata.dx0, wdata.dx1, wdata.xlo0, wdata.xlo1,
        wdata.is_ocean, indices, wdata.hvec, fields, problo, dx, {},
        [&](int height, const auto& xs, const auto& ys, auto& u, auto& v,
            auto& w) {
            if (!wdata.is_ocean) {
                try {
                    auto samples = wdata.nwt_reconstruction->velocity(
                        wdata.r_rmodes.get_xlen(), wdata.r_rmodes.get_ylen(),
                        wdata.hvec[height], wdata.zsl, wdata.dimL, scale_T,
                        rate ? wdata.r_mXt : wdata.r_mX,
                        rate ? wdata.r_mYt : wdata.r_mY,
                        rate ? wdata.r_mZt : wdata.r_mZ,
                        rate ? wdata.r_mAddT : wdata.r_mAdd, xs, ys,
                        wdata.reconstruction_reserved_bytes +
                            3 * xs.size() * ys.size() * sizeof(amrex::Real));
                    const std::array<amrex::Gpu::DeviceVector<amrex::Real>*, 3>
                        output{&u, &v, &w};
                    for (int c = 0; c < 3; ++c)
                        amrex::Gpu::copy(
                            amrex::Gpu::hostToDevice, samples[c].begin(),
                            samples[c].end(), output[c]->begin());
                    report_reconstruction(
                        wdata, wdata.nwt_reconstruction->stats(), xs.size(),
                        ys.size());
                } catch (const std::exception& error) {
                    amrex::Abort(error.what());
                }
                return;
            }
            std::vector<std::complex<double>> um, vm, wm;
            modes_hosgrid::ocean_velocity_modes(
                wdata.c_rmodes.get_first_fft_dimension(),
                wdata.c_rmodes.get_second_fft_dimension(),
                wdata.c_rmodes.get_xlen(), wdata.c_rmodes.get_ylen(),
                wdata.c_rmodes.get_depth(), wdata.hvec[height], wdata.zsl,
                wdata.dimL, scale_T, rate ? wdata.c_mXt : wdata.c_mX,
                rate ? wdata.c_mYt : wdata.c_mY,
                rate ? wdata.c_mZt : wdata.c_mZ, um, vm, wm);
            reconstruct_ocean_samples(wdata, um, xs, ys, u);
            reconstruct_ocean_samples(wdata, vm, xs, ys, v);
            reconstruct_ocean_samples(wdata, wm, xs, ys, w);
        },
        wdata.interpolation);
}

void populate_fields_all_levels(
    kynema_sgf::ocean_waves::W2AWaves::MetaType& wdata,
    amrex::Vector<amrex::Geometry>& geom_all,
    kynema_sgf::Field& lvs_field,
    kynema_sgf::Field& vel_field,
    const bool rate = false)
{
    // Interpolate to fields (vector of MultiFabs)
    const auto fields = vel_field.vec_ptrs();
    amrex::Vector<amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>> problo, dx;
    for (int lev = 0; lev < fields.size(); ++lev) {
        const auto& geometry = geom_all[lev];
        problo.push_back(geometry.ProbLoArray());
        dx.push_back(geometry.CellSizeArray());
    }
    stream_wave_elevation(wdata, lvs_field.vec_ptrs(), problo, dx, rate);
    stream_wave_velocity(wdata, fields, problo, dx, wdata.indvec, rate);
}

// Weights (a0, a1, b0, b1) of target = a0 V0 + a1 V1 + b0 D0 + b1 D1 for
// values V and time derivatives D at t0 and t1: cubic Hermite or linear
std::array<amrex::Real, 4> time_interp_weights(
    const amrex::Real t0,
    const amrex::Real t1,
    const amrex::Real time,
    const bool cubic)
{
    const amrex::Real dt = t1 - t0;
    AMREX_ALWAYS_ASSERT(dt > 0.0_rt);
    const amrex::Real s =
        amrex::max(0.0_rt, amrex::min(1.0_rt, (time - t0) / dt));
    if (!cubic) {
        return {1.0_rt - s, s, 0.0_rt, 0.0_rt};
    }
    const amrex::Real s2 = s * s;
    const amrex::Real s3 = s2 * s;
    return {
        2.0_rt * s3 - 3.0_rt * s2 + 1.0_rt, -2.0_rt * s3 + 3.0_rt * s2,
        dt * (s3 - 2.0_rt * s2 + s), dt * (s3 - s2)};
}

// Interpolate w2a data at t0 (old) and t1 (new) to time, writing the ow
// fields. Time derivatives (d*) are used when provided (cubic Hermite).
void time_interpolate_wave_fields(
    kynema_sgf::Field& lvs_field,
    kynema_sgf::Field& vel_field,
    const kynema_sgf::Field& lvs_old,
    const kynema_sgf::Field& vel_old,
    const kynema_sgf::Field& lvs_new,
    const kynema_sgf::Field& vel_new,
    const kynema_sgf::Field* dlvs_old,
    const kynema_sgf::Field* dvel_old,
    const kynema_sgf::Field* dlvs_new,
    const kynema_sgf::Field* dvel_new,
    const amrex::Real t0,
    const amrex::Real t1,
    const amrex::Real time,
    const amrex::Real current = 0.0_rt)
{
    const bool cubic = dlvs_old && dvel_old && dlvs_new && dvel_new;
    const auto w = time_interp_weights(t0, t1, time, cubic);
    const auto lvs_ng = lvs_field.num_grow();
    const auto vel_ng = vel_field.num_grow();
    kynema_sgf::field_ops::lincomb(
        lvs_field, w[0], lvs_old, 0, w[1], lvs_new, 0, 0, 1, lvs_ng);
    kynema_sgf::field_ops::lincomb(
        vel_field, w[0], vel_old, 0, w[1], vel_new, 0, 0, AMREX_SPACEDIM,
        vel_ng);
    if (cubic) {
        kynema_sgf::field_ops::saxpy(
            lvs_field, w[2], *dlvs_old, 0, 0, 1, lvs_ng);
        kynema_sgf::field_ops::saxpy(
            lvs_field, w[3], *dlvs_new, 0, 0, 1, lvs_ng);
        kynema_sgf::field_ops::saxpy(
            vel_field, w[2], *dvel_old, 0, 0, AMREX_SPACEDIM, vel_ng);
        kynema_sgf::field_ops::saxpy(
            vel_field, w[3], *dvel_new, 0, 0, AMREX_SPACEDIM, vel_ng);
    }
    // Keep cached HOS fields wave-only; rebuild the total target every update.
    if (current != 0.0_rt) {
        for (int lev = 0; lev < vel_field.repo().num_active_levels(); ++lev) {
            const auto vel = vel_field(lev).arrays();
            amrex::ParallelFor(
                vel_field(lev), vel_ng,
                [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                    vel[nbx](i, j, k, 0) += current;
                });
        }
        amrex::Gpu::streamSynchronize();
    }
}

} // namespace
#endif

namespace kynema_sgf::ocean_waves::ops {

template <>
struct ReadInputsOp<W2AWaves>
{
    void operator()(
        W2AWaves::DataType& data, const ::kynema_sgf::utils::MultiParser& pp)
    {
// Check for W2A initialization
#ifndef KYNEMA_SGF_USE_W2A
        // Assert Waves2AMR must be used for initial condition file
        amrex::Abort(
            "ocean_waves/W2AWaves: Kynema-SGF was not built with Waves2AMR "
            "support; associated wave data cannot be processed for relaxation "
            "zones.");

        amrex::ignore_unused(data, pp);
#else
        auto& wdata = data.meta();
        auto& info = data.info();
        relaxation_zones::read_inputs(wdata, info, pp);

        pp.get("HOS_modes_filename", wdata.modes_file);
        pp.query("HOS_simulation_is_ocean", wdata.is_ocean);
        if (!wdata.is_ocean && wdata.current != 0.0_rt) {
            amrex::Abort(
                "W2A current is supported only for HOS-Ocean wave-only modes");
        }
        pp.query("HOS_init_timestep", wdata.ntime);
        if (!pp.contains("HOS_init_timestep")) {
            pp.query("HOS_init_time", wdata.t_winit);
        }
        pp.query("HOS_domain_offset_x", wdata.xlo0);
        pp.query("HOS_domain_offset_y", wdata.xlo1);
        pp.query("fft_max_padding_level", wdata.max_padding_level);
        if (wdata.max_padding_level < -1) {
            amrex::Abort(
                "fft_max_padding_level must be -1, 0, or a positive integer");
        }
        pp.query("fft_reconstruction", wdata.reconstruction_options.method);
        std::string interpolation{"cubic"};
        pp.query("interpolation", interpolation);
        if (interpolation != "linear" && interpolation != "cubic")
            amrex::Abort("OceanWaves interpolation must be linear or cubic");
        wdata.interpolation = interpolation == "cubic"
                                  ? interp_to_mfab::Interpolation::cubic
                                  : interp_to_mfab::Interpolation::linear;
        amrex::Print() << "OceanWaves: spatial interpolation " << interpolation
                       << "\n";
        std::string time_interpolation{"cubic"};
        pp.query("time_interpolation", time_interpolation);
        if (time_interpolation != "linear" && time_interpolation != "cubic")
            amrex::Abort(
                "OceanWaves time_interpolation must be linear or cubic");
        wdata.cubic_time = time_interpolation == "cubic";
        amrex::Print() << "OceanWaves: time interpolation "
                       << (wdata.cubic_time
                               ? "cubic (Hermite with HOS time derivatives)"
                               : "linear")
                       << "\n";
        double scratch_mb = 512.;
        pp.query("fft_scratch_memory_mb", scratch_mb);
        if (!std::isfinite(scratch_mb) || scratch_mb <= 0 ||
            scratch_mb >=
                static_cast<double>(std::numeric_limits<std::size_t>::max()) /
                    (1024. * 1024.)) {
            amrex::Abort("fft_scratch_memory_mb must be finite and positive");
        }
        wdata.reconstruction_options.scratch_bytes =
            static_cast<std::size_t>(scratch_mb * 1024. * 1024.);
        if (wdata.reconstruction_options.method != "auto" &&
            wdata.reconstruction_options.method != "full" &&
            wdata.reconstruction_options.method != "pruned" &&
            wdata.reconstruction_options.method != "pruned_deterministic") {
            amrex::Abort(
                "fft_reconstruction must be auto, full, pruned, or "
                "pruned_deterministic");
        }

        // Default fftw_plan is deterministic
        std::string fftw_planner_flag{"estimate"};
        pp.query("fftw_planner_flag", fftw_planner_flag);

        amrex::Vector<amrex::Real> prob_lo_input(AMREX_SPACEDIM);
        amrex::ParmParse pp_geom("geometry");
        pp_geom.getarr("prob_lo", prob_lo_input);

        // Read user inputs to height vector
        int nheights = 0;
        int nh_above = 1;
        amrex::Real dz0 = 0.0_rt;
        pp.get("number_interp_points_in_z", nheights);
        pp.get("interp_spacing_at_surface", dz0);
        pp.query("number_interp_above_surface", nh_above);

        // Initialize mode reader
        if (wdata.is_ocean) {
            initialize_modes_reader(wdata.c_rmodes, wdata.modes_file, true);
        } else {
            initialize_modes_reader(wdata.r_rmodes, wdata.modes_file, false);
        }
        amrex::Print()
            << "OceanWaves: modes I/O on rank "
            << amrex::ParallelDescriptor::IOProcessorNumber()
            << ", direct seeking and compact broadcasts to all ranks\n";

        // Get dt of HOS data
        wdata.dt_modes = wdata.is_ocean ? wdata.c_rmodes.get_dtout()
                                        : wdata.r_rmodes.get_dtout();

        // Get initial time and timestep synced
        if (wdata.t_winit > 0.0_rt) {
            // If initial time was specified
            // Get time index near requested time
            wdata.ntime =
                wdata.is_ocean
                    ? wdata.c_rmodes.time2step(wdata.t_winit, wdata.ntime)
                    : wdata.r_rmodes.time2step(wdata.t_winit, wdata.ntime);
            ;
            // Sync time to time index
            wdata.t_winit = wdata.dt_modes * wdata.ntime;
            // Save first timestep
            wdata.n_winit = wdata.ntime;
        } else {
            // If initial timestep is being used
            wdata.t_winit = wdata.dt_modes * wdata.ntime;
            // Save first timestep
            wdata.n_winit = wdata.ntime;
        }

        amrex::Print() << "OceanWaves: Initializing Waves2AMR profile at time "
                       << wdata.t_winit << ", step " << wdata.n_winit
                       << std::endl;

        // Initialize variables to store modes
        amrex::Real depth{0.0_rt};
        if (wdata.is_ocean) {
            int vsize = wdata.c_rmodes.get_vector_size();
            amrex::Real initval = 0.0_rt;
            wdata.c_mX.resize(vsize, initval);
            wdata.c_mY.resize(vsize, initval);
            wdata.c_mZ.resize(vsize, initval);
            wdata.c_mFS.resize(vsize, initval);
            if (wdata.cubic_time) {
                wdata.c_mT.resize(vsize, initval);
                wdata.c_mFST.resize(vsize, initval);
            }

            // Get dimensions of data
            wdata.n0 = wdata.c_rmodes.get_first_fft_dimension();
            wdata.n1 = wdata.c_rmodes.get_second_fft_dimension();
            wdata.n0_sp = wdata.c_rmodes.get_first_spatial_dimension();
            wdata.n1_sp = wdata.c_rmodes.get_second_spatial_dimension();
            const auto& mesh = data.sim().mesh();
            auto target_dx = mesh.Geom(0).CellSizeArray();
            for (int lev = 0; lev < mesh.maxLevel(); ++lev) {
                const auto ratio = mesh.refRatio(lev);
                for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
                    target_dx[dir] /= ratio[dir];
                }
            }
            const auto padded = modes_hosgrid::ocean_fft_dimensions(
                wdata.n0, wdata.n1, wdata.c_rmodes.get_ylen(),
                wdata.c_rmodes.get_xlen(), target_dx[1], target_dx[0],
                wdata.max_padding_level);
            amrex::Print() << "OceanWaves: FFT grid (nx, ny) " << wdata.n1
                           << " " << wdata.n0 << " -> " << padded[1] << " "
                           << padded[0] << ", target spacing " << target_dx[0]
                           << " " << target_dx[1] << ", fft_max_padding_level "
                           << wdata.max_padding_level << "\n";
            wdata.n0 = padded[0];
            wdata.n1 = padded[1];
            wdata.n0_sp = wdata.n1;
            wdata.n1_sp = wdata.n0;
            // Get resolution
            wdata.dx0 = wdata.c_rmodes.get_xlen() / wdata.n0_sp;
            wdata.dx1 = wdata.c_rmodes.get_ylen() / wdata.n1_sp;
            // Get depth
            depth = wdata.c_rmodes.get_depth();
            // Get dimensional length
            wdata.dimL = wdata.c_rmodes.get_L();
            // Get nominal last timestep of data
            wdata.n_wstop = static_cast<int>(
                (wdata.c_rmodes.get_Tstop() + 1.0e-8_rt) / wdata.dt_modes);

            amrex::Print()
                << "OceanWaves: Waves2AMR parameters from HOS-Ocean file: \n"
                << "    nx " << wdata.n0_sp << "  dx " << wdata.dx0 << "  Lx "
                << wdata.c_rmodes.get_xlen() << std::endl
                << "    ny " << wdata.n1_sp << "  dy " << wdata.dx1 << "  Ly "
                << wdata.c_rmodes.get_ylen() << std::endl
                << "    depth " << depth << std::endl
                << "    output time interval " << wdata.dt_modes
                << "  nominal last time " << wdata.n_wstop * wdata.dt_modes
                << std::endl;
        } else {
            int vsize = wdata.r_rmodes.get_vector_size();
            int vasize = wdata.r_rmodes.get_addl_vector_size();
            amrex::Real initval = 0.0_rt;
            wdata.r_mX.resize(vsize, initval);
            wdata.r_mY.resize(vsize, initval);
            wdata.r_mZ.resize(vsize, initval);
            wdata.r_mFS.resize(vsize, initval);
            wdata.r_mAdd.resize(vasize, initval);
            if (wdata.cubic_time) {
                wdata.r_mT.resize(vsize, initval);
                wdata.r_mFST.resize(vsize, initval);
                wdata.r_mAddT.resize(vasize, initval);
            }

            // Get dimensions of data
            wdata.n0 = wdata.r_rmodes.get_first_fft_dimension();
            wdata.n1 = wdata.r_rmodes.get_second_fft_dimension();
            wdata.n2 = wdata.r_rmodes.get_third_dimension();
            wdata.n0_sp = wdata.r_rmodes.get_first_spatial_dimension();
            wdata.n1_sp = wdata.r_rmodes.get_second_spatial_dimension();
            const auto& mesh = data.sim().mesh();
            auto target_dx = mesh.Geom(0).CellSizeArray();
            for (int lev = 0; lev < mesh.maxLevel(); ++lev) {
                const auto ratio = mesh.refRatio(lev);
                for (int dir = 0; dir < AMREX_SPACEDIM; ++dir)
                    target_dx[dir] /= ratio[dir];
            }
            const auto padded = modes_hosgrid::nwt_fft_dimensions(
                wdata.n0, wdata.n1, wdata.r_rmodes.get_ylen(),
                wdata.r_rmodes.get_xlen(), target_dx[1], target_dx[0],
                wdata.max_padding_level);
            amrex::Print() << "OceanWaves: NWT endpoint grid (nx, ny) "
                           << wdata.n1 << " " << wdata.n0 << " -> " << padded[1]
                           << " " << padded[0] << ", fft_max_padding_level "
                           << wdata.max_padding_level << "\n";
            wdata.n0 = padded[0];
            wdata.n1 = padded[1];
            wdata.n0_sp = wdata.n1;
            wdata.n1_sp = wdata.n0;
            // Get resolution (slightly different for NWT)
            wdata.dx0 = wdata.r_rmodes.get_xlen() / (wdata.n0_sp - 1);
            wdata.dx1 =
                wdata.r_rmodes.get_ylen() / amrex::max(wdata.n1_sp - 1, 1);
            // Get depth
            depth = wdata.r_rmodes.get_depth();
            // Get dimensional length
            wdata.dimL = wdata.r_rmodes.get_L();
            // Get nominal last timestep of data
            wdata.n_wstop = static_cast<int>(
                (wdata.r_rmodes.get_Tstop() + 1.0e-8_rt) / wdata.dt_modes);

            amrex::Print()
                << "OceanWaves: Waves2AMR parameters from HOS-NWT file: \n"
                << "    nx " << wdata.n0_sp << "  dx " << wdata.dx0 << "  Lx "
                << wdata.r_rmodes.get_xlen() << std::endl
                << "    ny " << wdata.n1_sp << "  dy " << wdata.dx1 << "  Ly "
                << wdata.r_rmodes.get_ylen() << std::endl
                << "    nz " << wdata.n2 << "  depth " << depth << std::endl
                << "    output time interval " << wdata.dt_modes
                << "  nominal last time " << wdata.n_wstop * wdata.dt_modes
                << std::endl;
        }

        // Check if stop time is exceeded, introduce offset to ntime
        if (wdata.ntime + wdata.n_offset > wdata.n_wstop) {
            // If exceeding stop step, calculate new offset
            wdata.n_offset = update_offset_timestep(wdata.ntime, wdata.n_winit);
            // Print warning to screen
            amrex::Print()
                << "WARNING (waves2amr_ops): available mode data exceeded, "
                   "resetting to beginning of mode data.\n";
        }

        // Warning if depth does not correspond to simulation
        if (std::abs(depth - (wdata.zsl - prob_lo_input[2])) >
            1.0e-3_rt * depth) {
            amrex::Print()
                << "WARNING: Mismatch between water depths from Kynema-SGF "
                   "domain and HOS data interpreted by Waves2AMR. \n   ^This "
                   "warning is not a concern when using waves as terrain.\n";
        }

        // Set up planner flag based on input
        auto plan_f = modes_hosgrid::planner_flags::estimate;
        if (fftw_planner_flag == "patient") {
            plan_f = modes_hosgrid::planner_flags::patient;
        } else if (fftw_planner_flag == "exhaustive") {
            plan_f = modes_hosgrid::planner_flags::exhaustive;
        } else if (fftw_planner_flag == "measure") {
            plan_f = modes_hosgrid::planner_flags::measure;
        } else if (!(fftw_planner_flag == "estimate")) {
            amrex::Print()
                << "WARNING (waves2amr_ops): invalid fftw_planner_flag "
                   "specified; defaulting to estimate (FFTW_ESTIMATE).\n";
        }
        // Set up compact reconstruction; FFT plans wait until local nodes
        // exist.
        auto& options = wdata.reconstruction_options;
        options.planner_flags =
            plan_f == modes_hosgrid::planner_flags::patient ? FFTW_PATIENT
            : plan_f == modes_hosgrid::planner_flags::exhaustive
                ? FFTW_EXHAUSTIVE
            : plan_f == modes_hosgrid::planner_flags::measure ? FFTW_MEASURE
                                                              : FFTW_ESTIMATE;
        if (options.method == "pruned_deterministic" &&
            options.planner_flags != FFTW_ESTIMATE) {
            amrex::Abort(
                "fft_reconstruction = pruned_deterministic requires "
                "fftw_planner_flag = estimate");
        }
        if (wdata.is_ocean) {
            wdata.reconstruction =
                std::make_unique<modes_hosgrid::OceanReconstruction>(
                    wdata.c_rmodes.get_first_fft_dimension(),
                    wdata.c_rmodes.get_second_fft_dimension(), wdata.n0,
                    wdata.n1, options);
        } else {
            wdata.nwt_reconstruction =
                std::make_unique<modes_hosgrid::NwtReconstruction>(
                    wdata.r_rmodes.get_first_fft_dimension(),
                    wdata.r_rmodes.get_second_fft_dimension(), wdata.n0,
                    wdata.n1, options);
        }

        // Create height vector for velocity mode conversion before
        // interpolation, with prob_lo as bottom
        int flag = interp_to_mfab::create_height_vector(
            wdata.hvec, nheights, dz0, wdata.zsl, prob_lo_input[2], nh_above);
        // Fail if flag indicates it should
        if (flag > 0) {
            amrex::Abort(
                "Waves2AMR ReadInputsOp: create_height_vector error, failure "
                "code " +
                std::to_string(flag));
        }

        amrex::Real z_double{0.0_rt};
        bool found_z_double{false};
        for (int n = 0; n < wdata.hvec.size() - 1; ++n) {
            const amrex::Real dz = wdata.hvec[n] - wdata.hvec[n + 1];
            if (!found_z_double && dz >= 2.0_rt * dz0) {
                z_double = 0.5_rt * (wdata.hvec[n] + wdata.hvec[n + 1]);
                found_z_double = true;
            }
        }

        amrex::Print()
            << "OceanWaves: Waves2AMR height vector for interpolation: \n"
            << "    start " << wdata.hvec[0] << "  end "
            << wdata.hvec[wdata.hvec.size() - 1] << "  num points "
            << wdata.hvec.size() << std::endl
            << "    initial dz " << wdata.hvec[0] - wdata.hvec[1]
            << "  first two grown dz "
            << wdata.hvec[nh_above] - wdata.hvec[nh_above + 1] << " "
            << wdata.hvec[nh_above + 1] - wdata.hvec[nh_above + 2]
            << "  final dz "
            << wdata.hvec[wdata.hvec.size() - 2] -
                   wdata.hvec[wdata.hvec.size() - 1]
            << std::endl;

        if (found_z_double) {
            amrex::Print()
                << "    interp spacing reaches double that of surface at "
                << z_double << std::endl;
        } else {
            amrex::Print() << "    interp spacing remains less than double "
                              "that of surface "
                           << std::endl;
        }

        read_wave_modes(wdata);

        // Declare fields for HOS
        auto& w2a_levelset =
            data.sim().repo().declare_field("w2a_levelset", 1, 3, 2);
        auto& w2a_velocity = data.sim().repo().declare_field(
            "w2a_velocity", AMREX_SPACEDIM, 3, 2);

        // Extrapolation can work well when finer data is available
        w2a_levelset.set_default_fillpatch_bc(data.sim().time());
        w2a_velocity.set_default_fillpatch_bc(data.sim().time());

        if (wdata.cubic_time) {
            // Time derivatives at the Old and New w2a times for Hermite
            // interpolation (field states are limited to three, so values and
            // derivatives are held in separate fields)
            auto& w2a_dlevelset_dt =
                data.sim().repo().declare_field("w2a_dlevelset_dt", 1, 3, 2);
            auto& w2a_dvelocity_dt = data.sim().repo().declare_field(
                "w2a_dvelocity_dt", AMREX_SPACEDIM, 3, 2);
            w2a_dlevelset_dt.set_default_fillpatch_bc(data.sim().time());
            w2a_dvelocity_dt.set_default_fillpatch_bc(data.sim().time());
        }
#endif
    }
}; // namespace ops

template <>
struct InitDataOp<W2AWaves>
{
    void operator()(
        W2AWaves::DataType& data,
        int level,
        const amrex::Geometry& geom,
        bool multiphase_mode)
    {

#ifdef KYNEMA_SGF_USE_W2A
        auto& wdata = data.meta();

        auto& sim = data.sim();

        // Fill ow fields, then populate flow fields according to setup
        auto& ow_levelset = sim.repo().get_field("ow_levelset");
        auto& ow_velocity = sim.repo().get_field("ow_velocity");

        auto& velocity = sim.repo().get_field("velocity");
        // Set w2a fields to default values to prep for updates
        auto& w2a_levelset = sim.repo().get_field("w2a_levelset");
        auto& w2a_velocity = sim.repo().get_field("w2a_velocity");
        // Copy current fields to old w2a fields for time interp
        auto& w2a_lvs_old = w2a_levelset.state(kynema_sgf::FieldState::Old);
        auto& w2a_vel_old = w2a_velocity.state(kynema_sgf::FieldState::Old);

        Field* levelset{nullptr};
        if (multiphase_mode) {
            levelset = &sim.repo().get_field("levelset");
        }

        const auto& problo = geom.ProbLoArray();
        const auto& probhi = geom.ProbHiArray();
        const auto& dx = geom.CellSizeArray();

        // Set t_last to 0.0_rt to signify information read in
        wdata.t_last = 0.0_rt;

        // Time derivatives start at rest, consistent with quiescent w2a data
        if (wdata.cubic_time) {
            for (const std::string name :
                 {"w2a_dlevelset_dt", "w2a_dvelocity_dt"}) {
                auto& field = sim.repo().get_field(name);
                field(level).setVal(0.0_rt);
                field.state(kynema_sgf::FieldState::Old)(level).setVal(0.0_rt);
            }
        }

        // indvec is complete upon initialization (all heights every proc)
        amrex::Vector<int> indvec(wdata.hvec.size());
        std::iota(indvec.begin(), indvec.end(), 0);
        // Interpolate to MultiFabs (one level at a time)
        stream_wave_elevation(wdata, {&ow_levelset(level)}, {problo}, {dx});
        stream_wave_velocity(
            wdata, {&ow_velocity(level)}, {problo}, {dx}, indvec);

        // Populate flow fields according to intended forcing and init setup
        const auto& ow_phi = ow_levelset(level).const_arrays();
        const auto& ow_vel = ow_velocity(level).arrays();
        const auto& vel = velocity(level).arrays();
        const auto& phi_arrs = multiphase_mode
                                   ? (*levelset)(level).arrays()
                                   : amrex::MultiArray4<amrex::Real>();

        const auto& w2a_phi = w2a_levelset(level).arrays();
        const auto& w2a_vel = w2a_velocity(level).arrays();
        const auto& w2a_phi_o = w2a_lvs_old(level).arrays();
        const auto& w2a_vel_o = w2a_vel_old(level).arrays();

        const amrex::Real gen_length = wdata.gen_length;
        const amrex::Real beach_length = wdata.beach_length;
        const amrex::Real y_length = wdata.zone_length_y;
        const amrex::Real zero_sea_level = wdata.zsl;
        const amrex::Real current = wdata.current;

        const bool has_beach = wdata.has_beach && multiphase_mode;
        const bool init_wave_field = wdata.init_wave_field || !multiphase_mode;

        amrex::MultiFab phi_tmp_fab(
            velocity(level).boxArray(), velocity(level).DistributionMap(), 1,
            3);
        amrex::MultiFab vel_tmp_fab(
            velocity(level).boxArray(), velocity(level).DistributionMap(),
            AMREX_SPACEDIM, 3);

        const auto& phi_tmp = phi_tmp_fab.arrays();
        const auto& vel_tmp = vel_tmp_fab.arrays();

        amrex::ParallelFor(
            velocity(level), amrex::IntVect(3),
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                const amrex::Real x = problo[0] + (i + 0.5_rt) * dx[0];
                const amrex::Real y = problo[1] + (j + 0.5_rt) * dx[1];
                const amrex::Real z = problo[2] + (k + 0.5_rt) * dx[2];

                // Wave profile
                const utils::WaveVec wave_sol{
                    ow_vel[nbx](i, j, k, 0) + current, ow_vel[nbx](i, j, k, 1),
                    ow_vel[nbx](i, j, k, 2), ow_phi[nbx](i, j, k) + z};
                const utils::WaveVec current_only{
                    current, 0.0_rt, 0.0_rt, zero_sea_level};

                // Specify initial state for each region of domain
                const auto bulk = init_wave_field ? wave_sol : current_only;
                const auto outlet = has_beach ? current_only : wave_sol;

                const auto local_profile = utils::harmonize_profiles_2d(
                    x, y, problo[0], gen_length, probhi[0], beach_length,
                    problo[1], probhi[1], y_length, wave_sol, bulk, outlet);

                phi_tmp[nbx](i, j, k) = local_profile[3] - z;
                vel_tmp[nbx](i, j, k, 0) = local_profile[0];
                vel_tmp[nbx](i, j, k, 1) = local_profile[1];
                vel_tmp[nbx](i, j, k, 2) = local_profile[2];

                if (multiphase_mode) {
                    phi_arrs[nbx](i, j, k) = phi_tmp[nbx](i, j, k);
                }

                // Start old values at w2a solution (for the sake of time
                // interpolation)
                w2a_phi_o[nbx](i, j, k) = wave_sol[3] - z;
                w2a_vel_o[nbx](i, j, k, 0) = ow_vel[nbx](i, j, k, 0);
                w2a_vel_o[nbx](i, j, k, 1) = wave_sol[1];
                w2a_vel_o[nbx](i, j, k, 2) = wave_sol[2];
                ow_vel[nbx](i, j, k, 0) = wave_sol[0];

                // Default w2a values matter for where no updates happen
                w2a_phi[nbx](i, j, k) = zero_sea_level - z;
                w2a_vel[nbx](i, j, k, 0) = 0.0_rt;
                w2a_vel[nbx](i, j, k, 1) = 0.0_rt;
                w2a_vel[nbx](i, j, k, 2) = 0.0_rt;
            });
        amrex::Gpu::streamSynchronize();

        amrex::ParallelFor(
            velocity(level), amrex::IntVect(2),
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                const amrex::Real eps =
                    2.0_rt * std::cbrt(dx[0] * dx[1] * dx[2]);
                const amrex::Real vof_local =
                    multiphase::levelset_to_vof(i, j, k, eps, phi_tmp[nbx]);

                if (vof_local > 1.0_rt - constants::VOF_TOL) {
                    // Entire cell is liquid
                    vel[nbx](i, j, k, 0) = vel_tmp[nbx](i, j, k, 0);
                    vel[nbx](i, j, k, 1) = vel_tmp[nbx](i, j, k, 1);
                    vel[nbx](i, j, k, 2) = vel_tmp[nbx](i, j, k, 2);
                } else if (vof_local > constants::VOF_TOL) {
                    // Velocity of liquid becomes velocity of entire cell,
                    // evaluated at approx. liquid centroid z (as for targets)
                    for (int n = 0; n < AMREX_SPACEDIM; ++n) {
                        vel[nbx](i, j, k, n) =
                            utils::approx_liquid_centroid_z_interp(
                                vof_local, vel_tmp[nbx](i, j, k - 1, n),
                                vel_tmp[nbx](i, j, k, n));
                    }
                }
            });
        amrex::Gpu::streamSynchronize();
#else
        amrex::ignore_unused(data, level, geom, multiphase_mode);
#endif
    }
}; // namespace ocean_waves

template <>
struct UpdateTargetFieldsOp<W2AWaves>
{
    void operator()(W2AWaves::DataType& data, const amrex::Real time)
    {

#ifdef KYNEMA_SGF_USE_W2A
        auto& wdata = data.meta();
        auto& sim = data.sim();

        // Update ow fields every time
        auto& ow_levelset = sim.repo().get_field("ow_levelset");
        auto& ow_velocity = sim.repo().get_field("ow_velocity");
        // Update HOS fields when necessary
        auto& w2a_levelset = sim.repo().get_field("w2a_levelset");
        auto& w2a_velocity = sim.repo().get_field("w2a_velocity");
        // Old state of HOS fields used for time interpolation
        auto& w2a_lvs_old = w2a_levelset.state(kynema_sgf::FieldState::Old);
        auto& w2a_vel_old = w2a_velocity.state(kynema_sgf::FieldState::Old);
        auto nlevels = sim.repo().num_active_levels();
        auto geom = sim.mesh().Geom();
        // Time derivatives of HOS fields (cubic time interpolation only)
        Field* w2a_dlvs{nullptr};
        Field* w2a_dvel{nullptr};
        Field* w2a_dlvs_old{nullptr};
        Field* w2a_dvel_old{nullptr};
        if (wdata.cubic_time) {
            w2a_dlvs = &sim.repo().get_field("w2a_dlevelset_dt");
            w2a_dvel = &sim.repo().get_field("w2a_dvelocity_dt");
            w2a_dlvs_old = &w2a_dlvs->state(kynema_sgf::FieldState::Old);
            w2a_dvel_old = &w2a_dvel->state(kynema_sgf::FieldState::Old);
        }
        // Pairs of (levelset-like, velocity-like) fields at the Old and New
        // HOS times, including derivatives when present
        amrex::Vector<std::pair<Field*, Field*>> old_new;
        old_new.emplace_back(&w2a_lvs_old, &w2a_levelset);
        old_new.emplace_back(&w2a_vel_old, &w2a_velocity);
        if (wdata.cubic_time) {
            old_new.emplace_back(w2a_dlvs_old, w2a_dlvs);
            old_new.emplace_back(w2a_dvel_old, w2a_dvel);
        }
        auto copy_new_to_old = [&]() {
            for (auto& [old_field, new_field] : old_new) {
                kynema_sgf::field_ops::copy(
                    *old_field, *new_field, 0, 0, new_field->num_comp(),
                    new_field->num_grow());
            }
        };
        auto average_down_levels = [&](Field& field) {
            for (int lev = nlevels - 1; lev > 0; --lev) {
                amrex::average_down(
                    field(lev), field(lev - 1), 0, field.num_comp(),
                    sim.mesh().refRatio(lev - 1));
            }
        };

        // Proxy for multiphase mode of ocean waves
        bool vof_exists = sim.repo().field_exists("vof");

        // Time of the previous target update (for reporting)
        const amrex::Real t_last = wdata.t_last;

        // Check if new HOS data needs to be read
        bool read_flag = false;
        // Check if time indicates reading must take place
        int new_ntime =
            wdata.is_ocean
                ? wdata.c_rmodes.time2step(time + wdata.t_winit, wdata.ntime)
                : wdata.r_rmodes.time2step(time + wdata.t_winit, wdata.ntime);
        int double_data = evaluate_read_resize(
            wdata.ntime, read_flag, wdata.resize_flag, wdata.t, wdata.t_last,
            new_ntime, wdata.t_winit, wdata.dt_modes, time);
        // Check if stop time is exceeded, introduce offset to ntime
        if (read_flag) {
            // Need to only check when reading is occurring
            if (wdata.ntime + wdata.n_offset > wdata.n_wstop) {
                // If exceeding stop step, calculate new offset
                wdata.n_offset =
                    update_offset_timestep(wdata.ntime, wdata.n_winit);
                // Print warning to screen
                amrex::Print()
                    << "WARNING (waves2amr_ops): available mode data exceeded, "
                       "resetting to beginning of mode data.\n";
            }
        }
        // Resizing (assuming reading is taking place) must happen after regrid
        if (wdata.regrid_occurred) {
            // resize_flag remains true until resizing occurs, but
            // regrid_occurred resets every timestep
            wdata.resize_flag = true;
        }

        // Read HOS data if necessary based on time
        if (read_flag) {

            amrex::Print() << "OceanWaves: Waves2AMR reading from file: step "
                           << wdata.ntime << std::endl
                           << "    last interp time " << t_last << std::endl
                           << "    simulation time  " << time << std::endl
                           << "    new data time    " << wdata.t << std::endl
                           << "    double data read " << double_data
                           << std::endl;

            if (wdata.resize_flag) {
                // Reset flag
                wdata.resize_flag = false;
                // Flags for indicating overlap, assume none at first
                bool flag_z = false;
                bool flag_xlo = false;
                bool flag_xhi = false;
                bool flag_ylo = false;
                bool flag_yhi = false;
                // Get heights for this processor, check overlap in z
                flag_z =
                    (interp_to_mfab::get_local_height_indices(
                         wdata.indvec, wdata.hvec, ow_velocity.vec_ptrs(),
                         geom) == 1);
                if (flag_z && wdata.interpolation ==
                                  interp_to_mfab::Interpolation::cubic) {
                    // Cubic needs an additional height on either side of the
                    // bracketing pair, with one-sided stencils at the
                    // endpoints.
                    const int first = std::max(0, wdata.indvec.front() - 2);
                    const int last = std::min(
                        static_cast<int>(wdata.hvec.size()) - 1,
                        wdata.indvec.back() + 2);
                    wdata.indvec.resize(last - first + 1);
                    std::iota(wdata.indvec.begin(), wdata.indvec.end(), first);
                }
                // No overlap from heights definitely means no interp

                // Check lateral bounds (in x)
                flag_xlo =
                    (interp_to_mfab::check_lateral_overlap_lo(
                         wdata.gen_length, 0, ow_velocity.vec_ptrs(), geom) ==
                     1);
                // No overlap with gen region means no interp, unless ...
                if (!wdata.has_beach) {
                    // ... if overlap exists here, needing interp
                    flag_xhi =
                        (interp_to_mfab::check_lateral_overlap_hi(
                             wdata.beach_length, 0, ow_velocity.vec_ptrs(),
                             geom) == 1);
                }
                // Then in y, if y zones are present
                if (wdata.zone_length_y > constants::EPS) {
                    flag_ylo =
                        (interp_to_mfab::check_lateral_overlap_lo(
                             wdata.zone_length_y, 1, ow_velocity.vec_ptrs(),
                             geom) == 1);
                    flag_yhi =
                        (interp_to_mfab::check_lateral_overlap_hi(
                             wdata.zone_length_y, 1, ow_velocity.vec_ptrs(),
                             geom) == 1);
                }

                // Wave generation zones are irrelevant for single-phase mode,
                // indicated by nonexistence of vof
                if (!vof_exists) {
                    flag_xlo = true;
                    flag_xhi = true;
                }

                if (flag_z && (flag_xlo || flag_xhi || flag_ylo || flag_yhi)) {
                    // Interpolation is needed
                    wdata.do_interp = true;
                    // Node footprints are gathered lazily by the stream.
                } else {
                    // No overlapping with spatial data or no overlapping with
                    // relaxation zones, interpolation can be skipped
                    wdata.do_interp = false;
                }
            }
            if (double_data == 0) {
                // Previous W2A data (at t - dt_modes) becomes the old data
                copy_new_to_old();
            } else if (double_data == 1) {
                // Previous W2A data is unknown, read into old fields
                read_wave_modes(wdata, -1);
                if (wdata.do_interp) {
                    populate_fields_all_levels(
                        wdata, geom, w2a_lvs_old, w2a_vel_old);
                    if (wdata.cubic_time) {
                        populate_fields_all_levels(
                            wdata, geom, *w2a_dlvs_old, *w2a_dvel_old, true);
                    }
                }

                // Average down to get fine information on coarse grid where
                // possible (may be unnecessary), then fill patch to get
                // correct ghost cells after average down
                for (auto& old_new_pair : old_new) {
                    average_down_levels(*old_new_pair.first);
                    old_new_pair.first->fillpatch(sim.time().new_time());
                }
            }

            // After possible prior read, now read data for this ntime
            read_wave_modes(wdata);
            if (wdata.do_interp) {
                populate_fields_all_levels(
                    wdata, geom, w2a_levelset, w2a_velocity);
                if (wdata.cubic_time) {
                    populate_fields_all_levels(
                        wdata, geom, *w2a_dlvs, *w2a_dvel, true);
                }
            }

            // Average down to get fine information on coarse grid where
            // possible and update ghost cells (may be unnecessary)
            for (auto& old_new_pair : old_new) {
                auto& field = *old_new_pair.second;
                for (int lev = nlevels - 1; lev > 0; --lev) {
                    amrex::average_down(
                        field(lev), field(lev - 1), 0, field.num_comp(),
                        sim.mesh().refRatio(lev - 1));
                    field(lev - 1).FillBoundary(geom[lev - 1].periodicity());
                }
            }

            if (double_data == 2) {
                // Only the new data is used at this time; keep old data valid
                copy_new_to_old();
            }
        }

        // Temporally interpolate between the HOS data at t - dt_modes (Old)
        // and t (New) at every timestep to get the target solution
        time_interpolate_wave_fields(
            ow_levelset, ow_velocity, w2a_lvs_old, w2a_vel_old, w2a_levelset,
            w2a_velocity, w2a_dlvs_old, w2a_dvel_old, w2a_dlvs, w2a_dvel,
            wdata.t - wdata.dt_modes, wdata.t, time, wdata.current);
#else
        amrex::ignore_unused(data, time);
#endif
    }
};

} // namespace kynema_sgf::ocean_waves::ops

#endif /* WAVES2AMR_OPS_H */
