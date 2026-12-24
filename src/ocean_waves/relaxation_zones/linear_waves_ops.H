#ifndef LINEAR_WAVES_OPS_H
#define LINEAR_WAVES_OPS_H

#include "src/ocean_waves/relaxation_zones/LinearWaves.H"
#include "src/ocean_waves/OceanWavesOps.H"
#include "src/ocean_waves/OceanWaves.H"
#include "src/ocean_waves/relaxation_zones/relaxation_zones_ops.H"
#include "src/equation_systems/vof/volume_fractions.H"
#include "AMReX_REAL.H"

#include <algorithm>
#include <string>

using namespace amrex::literals;

namespace kynema_sgf::ocean_waves::ops {

template <>
struct ReadInputsOp<LinearWaves>
{
    void operator()(
        LinearWaves::DataType& data, const ::kynema_sgf::utils::MultiParser& pp)
    {
        auto& wdata = data.meta();
        auto& info = data.info();
        relaxation_zones::read_inputs(wdata, info, pp);
        // Get gravity, assume negative z
        amrex::Vector<amrex::Real> gravity{0.0_rt, 0.0_rt, -9.81_rt};
        amrex::ParmParse pp_incflo("incflo");
        pp_incflo.queryarr("gravity", gravity);
        wdata.g = -gravity[2];

        pp.get("wave_length", wdata.wave_length);
        pp.get("wave_height", wdata.wave_height);
        pp.query("zero_mass_transport", wdata.zero_mass_transport);
        {
            // Multiphase only (water mass to conserve); waves as terrain keep
            // terrain kinematics
            amrex::Vector<std::string> physics;
            pp_incflo.queryarr("physics", physics);
            if (std::ranges::find(physics, "MultiPhase") == physics.end()) {
                wdata.zero_mass_transport = false;
            }
        }
        if (wdata.zero_mass_transport) {
            // Return current cancelling (second-order) mass transport
            // (Fenton 1990, Table 1, Eq. (10)):
            // u1 = sqrt(g/k^3)/d eps^2 D2, D2 = -sqrt(coth(kd))/2
            const amrex::Real k =
                2.0_rt * std::numbers::pi_v<amrex::Real> / wdata.wave_length;
            const amrex::Real eps = k * wdata.wave_height / 2.0_rt;
            const amrex::Real kd = amrex::min<amrex::Real>(
                k * wdata.water_depth,
                50.0_rt * std::numbers::pi_v<amrex::Real>);
            const amrex::Real coth_kd = (1.0_rt + std::exp(-2.0_rt * kd)) /
                                        (1.0_rt - std::exp(-2.0_rt * kd));
            wdata.mean_current = -0.5_rt * eps * eps * std::sqrt(coth_kd) *
                                 std::sqrt(wdata.g / (k * k * k)) /
                                 wdata.water_depth;
            amrex::Print() << "Linear waves without mass transport: Eulerian "
                              "mean current "
                           << wdata.mean_current << " m/s.\n";
        }
        pp.query("wave_phase_offset_radians", wdata.wave_phase_offset);
        if (!pp.contains("wave_phase_offset_radians")) {
            pp.query("wave_phase_offset_degrees", wdata.wave_phase_offset);
            wdata.wave_phase_offset *=
                std::numbers::pi_v<amrex::Real> / 180.0_rt;
        } else if (pp.contains("wave_phase_offset_degrees")) {
            amrex::Abort(
                "ReadInputsOp<LinearWaves> : wave phase offset is specified in "
                "both radians and degrees. Please use only one.");
        }
    }
};

template <>
struct InitDataOp<LinearWaves>
{
    void operator()(
        LinearWaves::DataType& data,
        int level,
        const amrex::Geometry& geom,
        bool multiphase_mode)
    {
        const auto& wdata = data.meta();

        auto& sim = data.sim();

        Field* levelset{nullptr};
        if (multiphase_mode) {
            levelset = &sim.repo().get_field("levelset");
        }
        auto& velocity = sim.repo().get_field("velocity");

        const auto& problo = geom.ProbLoArray();
        const auto& probhi = geom.ProbHiArray();
        const auto& dx = geom.CellSizeArray();

        const auto& vel = velocity(level).arrays();
        const auto& phi_arrs = multiphase_mode
                                   ? (*levelset)(level).arrays()
                                   : amrex::MultiArray4<amrex::Real>();

        const amrex::Real zero_sea_level = wdata.zsl;
        const amrex::Real gen_length = wdata.gen_length;
        const amrex::Real beach_length = wdata.beach_length;
        const amrex::Real g = wdata.g;
        const bool has_beach = wdata.has_beach && multiphase_mode;
        const bool init_wave_field = wdata.init_wave_field || !multiphase_mode;

        const amrex::Real wave_height = wdata.wave_height;
        const amrex::Real wave_length = wdata.wave_length;
        const amrex::Real phase_offset = wdata.wave_phase_offset;
        const amrex::Real water_depth = wdata.water_depth;
        const amrex::Real current = wdata.current;
        // Return current is part of the wave solution: not applied in quiescent
        // outlet region
        const amrex::Real mean_current = wdata.mean_current;

        amrex::ParallelFor(
            velocity(level), amrex::IntVect(3),
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                const amrex::Real x = problo[0] + ((i + 0.5_rt) * dx[0]);
                const amrex::Real z = problo[2] + ((k + 0.5_rt) * dx[2]);

                const amrex::Real wave_number =
                    2.0_rt * std::numbers::pi_v<amrex::Real> / wave_length;
                const amrex::Real omega = std::pow(
                    wave_number * g * std::tanh(wave_number * water_depth),
                    0.5_rt);
                const amrex::Real phase = (wave_number * x) - phase_offset;

                // Wave profile, velocity at height zv
                const amrex::Real eta_w =
                    (wave_height / 2.0_rt * std::cos(phase)) + zero_sea_level;
                const auto wave_profile = [=](const amrex::Real zv) {
                    const amrex::Real u_w =
                        omega * wave_height / 2.0_rt *
                        std::cosh(
                            wave_number * (zv - zero_sea_level + water_depth)) /
                        std::sinh(wave_number * water_depth) * std::cos(phase);
                    const amrex::Real w_w =
                        omega * wave_height / 2.0_rt *
                        std::sinh(
                            wave_number * (zv - zero_sea_level + water_depth)) /
                        std::sinh(wave_number * water_depth) * std::sin(phase);
                    return utils::WaveVec{
                        u_w + mean_current, 0.0_rt, w_w, eta_w};
                };

                // Quiescent profile
                const utils::WaveVec quiescent{
                    0.0_rt, 0.0_rt, 0.0_rt, zero_sea_level};

                // Specify initial state for each region of domain
                const auto local_profile_at = [=](const amrex::Real zv) {
                    const auto wave_sol = wave_profile(zv);
                    const auto bulk = init_wave_field ? wave_sol : quiescent;
                    const auto outlet = has_beach ? quiescent : wave_sol;
                    return utils::harmonize_profiles_1d(
                        x, problo[0], gen_length, probhi[0], beach_length,
                        wave_sol, bulk, outlet);
                };

                auto local_profile = local_profile_at(z);

                const amrex::Real phi = local_profile[3] - z;
                const amrex::Real cell_length_2D =
                    std::sqrt((dx[0] * dx[0]) + (dx[2] * dx[2]));

                if (phi + cell_length_2D >= 0) {
                    if (multiphase_mode && utils::surface_below_cell_top(
                                               local_profile[3], z, dx[2])) {
                        // Liquid velocity at approx. liquid centroid height of
                        // local free surface (as for targets)
                        local_profile = local_profile_at(
                            utils::liquid_centroid_z(
                                local_profile[3], z, dx[2]));
                    }
                    vel[nbx](i, j, k, 0) = current + local_profile[0];
                    vel[nbx](i, j, k, 1) = local_profile[1];
                    vel[nbx](i, j, k, 2) = local_profile[2];
                }
                if (multiphase_mode) {
                    phi_arrs[nbx](i, j, k) = phi;
                }
            });
        amrex::Gpu::streamSynchronize();
    }
};

template <>
struct UpdateTargetFieldsOp<LinearWaves>
{
    void operator()(LinearWaves::DataType& data, const amrex::Real time)
    {
        const auto& wdata = data.meta();

        auto& sim = data.sim();

        auto& ow_levelset = sim.repo().get_field("ow_levelset");
        auto& ow_velocity = sim.repo().get_field("ow_velocity");

        auto nlevels = sim.repo().num_active_levels();
        auto geom = sim.mesh().Geom();

        for (int lev = 0; lev < nlevels; ++lev) {
            const auto& problo = geom[lev].ProbLoArray();
            const auto& dx = geom[lev].CellSizeArray();

            const auto& phi = ow_levelset(lev).arrays();
            const auto& vel = ow_velocity(lev).arrays();

            const amrex::Real wave_height = wdata.wave_height;
            const amrex::Real wave_length = wdata.wave_length;
            const amrex::Real phase_offset = wdata.wave_phase_offset;
            const amrex::Real water_depth = wdata.water_depth;
            const amrex::Real zero_sea_level = wdata.zsl;
            const amrex::Real g = wdata.g;
            // Uniform current: specified plus return current (if any)
            const amrex::Real current = wdata.current + wdata.mean_current;
            // Single-phase (waves as terrain): targets at cell centers
            const bool multiphase_mode =
                sim.physics_manager().contains("MultiPhase");

            amrex::ParallelFor(
                ow_velocity(lev), amrex::IntVect(3),
                [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                    const amrex::Real x = amrex::max<amrex::Real>(
                        problo[0], problo[0] + ((i + 0.5_rt) * dx[0]));
                    const amrex::Real z = problo[2] + ((k + 0.5_rt) * dx[2]);

                    const amrex::Real wave_number =
                        2.0_rt * std::numbers::pi_v<amrex::Real> / wave_length;
                    const amrex::Real omega = std::pow(
                        wave_number * g * std::tanh(wave_number * water_depth),
                        0.5_rt);
                    const amrex::Real phase =
                        (wave_number * (x - (current * time))) -
                        (omega * time) - phase_offset;

                    const amrex::Real eta =
                        (wave_height / 2.0_rt * std::cos(phase)) +
                        zero_sea_level;

                    phi[nbx](i, j, k) = eta - z;

                    const amrex::Real cell_length_2D =
                        std::sqrt((dx[0] * dx[0]) + (dx[2] * dx[2]));
                    if (phi[nbx](i, j, k) + cell_length_2D >= 0) {
                        // Liquid velocity at approx. liquid centroid height
                        // from known surface elevation
                        const amrex::Real z_liq =
                            multiphase_mode
                                ? utils::liquid_centroid_z(eta, z, dx[2])
                                : z;
                        vel[nbx](i, j, k, 0) =
                            (omega * wave_height / 2.0_rt *
                             std::cosh(
                                 wave_number *
                                 (z_liq - zero_sea_level + water_depth)) /
                             std::sinh(wave_number * water_depth) *
                             std::cos(phase)) +
                            current;
                        vel[nbx](i, j, k, 1) = 0.0_rt;
                        vel[nbx](i, j, k, 2) =
                            omega * wave_height / 2.0_rt *
                            std::sinh(
                                wave_number *
                                (z_liq - zero_sea_level + water_depth)) /
                            std::sinh(wave_number * water_depth) *
                            std::sin(phase);
                    } else {
                        vel[nbx](i, j, k, 0) = 0.0_rt;
                        vel[nbx](i, j, k, 1) = 0.0_rt;
                        vel[nbx](i, j, k, 2) = 0.0_rt;
                    }
                });
        }
        amrex::Gpu::streamSynchronize();
    }
};

} // namespace kynema_sgf::ocean_waves::ops

#endif /* LINEAR_WAVES_OPS_H */
