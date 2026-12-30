#ifndef CHANNELBUILDER_H
#define CHANNELBUILDER_H

#include "src/core/Physics.H"
#include "src/core/Field.H"
#include "src/CFDSim.H"
#include "AMReX_Gpu.H"
#include "AMReX_REAL.H"
#include <cmath>

using namespace amrex::literals;

namespace kynema_sgf::channelbuilder {

enum class ChannelSegmentType : std::uint8_t { Ellipse, Trapezoid };

enum class ChannelVelocityProfile : std::uint8_t { Uniform, Linear, Parabolic };
[[nodiscard]] AMREX_GPU_HOST_DEVICE bool trapezoid(
    const amrex::Real& top,
    const amrex::Real& bottom,
    const amrex::Real& height,
    const amrex::Real& hcoord,
    const amrex::Real& vcoord);

[[nodiscard]] AMREX_GPU_HOST_DEVICE bool ellipse(
    const amrex::Real& ax_horz,
    const amrex::Real& ax_vert,
    const amrex::Real& hcoord,
    const amrex::Real& vcoord);

/* Check if a point is within the bounding planes of a segment
 *  defined by start and end points.
 */
[[nodiscard]] AMREX_GPU_HOST_DEVICE bool is_point_within_planes(
    const amrex::Real& x,
    const amrex::Real& y,
    const amrex::Real& z,
    const amrex::Real& start_x,
    const amrex::Real& start_y,
    const amrex::Real& start_z,
    const amrex::Real& end_x,
    const amrex::Real& end_y,
    const amrex::Real& end_z);

/* Calculate local shape dimensions according to linear interpolation between
 * start and end dimensions using length along segment.
 */
[[nodiscard]] AMREX_GPU_HOST_DEVICE amrex::GpuArray<amrex::Real, 3>
get_local_dimensions(
    const amrex::Real& x,
    const amrex::Real& y,
    const amrex::Real& z,
    const amrex::Real& start_x,
    const amrex::Real& start_y,
    const amrex::Real& start_z,
    const amrex::Real& end_x,
    const amrex::Real& end_y,
    const amrex::Real& end_z,
    const amrex::Real& dim0_s,
    const amrex::Real& dim1_s,
    const amrex::Real& dim2_s,
    const amrex::Real& dim0_e,
    const amrex::Real& dim1_e,
    const amrex::Real& dim2_e);

/* Transform global coordinates to local segment coordinates.
 *  Returns [xloc, yloc, zloc] where xloc is along segment,
 *  yloc is lateral/horizontal, zloc is vertical to segment.
 */
[[nodiscard]] AMREX_GPU_HOST_DEVICE amrex::GpuArray<amrex::Real, 3>
transform_to_local_coordinates(
    bool do_translation,
    bool is_active,
    const amrex::Real& x,
    const amrex::Real& y,
    const amrex::Real& z,
    const amrex::Real& start_x,
    const amrex::Real& start_y,
    const amrex::Real& start_z,
    const amrex::Real& end_x,
    const amrex::Real& end_y,
    const amrex::Real& end_z);

/* Tangential velocity of a confined vortex at radius r.
 *  v = vmax * f(r/R) / max(f), f(s) = s * (1 - s^2)^2 inside R and 0 outside.
 *  The peak is at r = R / sqrt(5). The velocity and its gradient vanish at R,
 *  so the surrounding flow is untouched and the net circulation is zero.
 */
[[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
confined_vortex_speed(
    const amrex::Real r, const amrex::Real radius, const amrex::Real vmax)
{
    const amrex::Real s = r / radius;
    const amrex::Real g = 1.0_rt - (s * s);
    const amrex::Real fmax = 16.0_rt / (25.0_rt * std::sqrt(5.0_rt));
    return (s < 1.0_rt) ? vmax * s * g * g / fmax : 0.0_rt;
}

/* Velocity (x, y) of a counter-rotating pair of Gaussian vortices.
 *  xv, yv are relative to the center of the pair. The vortices are at
 *  yv = +-separation/2 and the pair propels itself in +x at about
 *  translation_speed (for core radii small compared to the separation).
 */
[[nodiscard]] AMREX_GPU_HOST_DEVICE
    AMREX_FORCE_INLINE amrex::GpuArray<amrex::Real, 2>
    vortex_pair_velocity(
        const amrex::Real xv,
        const amrex::Real yv,
        const amrex::Real separation,
        const amrex::Real core_radius,
        const amrex::Real translation_speed)
{
    amrex::GpuArray<amrex::Real, 2> vel{{0.0_rt, 0.0_rt}};
    for (int n = 0; n < 2; ++n) {
        // Counter-clockwise vortex above, clockwise vortex below
        const amrex::Real sgn = (n == 0) ? 1.0_rt : -1.0_rt;
        const amrex::Real dy = yv - (sgn * 0.5_rt * separation);
        const amrex::Real r2 = (xv * xv) + (dy * dy);
        const amrex::Real a2 = core_radius * core_radius;
        // (circulation / 2 pi) * (1 - exp(-r^2/a^2)) / r^2, finite at r = 0
        const amrex::Real f = (r2 > 1.0e-6_rt * a2)
                                  ? (1.0_rt - std::exp(-r2 / a2)) / r2
                                  : 1.0_rt / a2;
        const amrex::Real omega = sgn * separation * translation_speed * f;
        vel[0] -= omega * dy;
        vel[1] += omega * xv;
    }
    return vel;
}

/* Channel segment geometry and velocity initialization physics. */

class ChannelBuilder : public Physics::Register<ChannelBuilder>
{
public:
    static std::string identifier() { return "ChannelBuilder"; }

    explicit ChannelBuilder(CFDSim& sim);

    ~ChannelBuilder() override = default;

    void initialize_fields(int level, const amrex::Geometry& geom) override;

    void pre_init_actions() override {}

    void post_init_actions() override {}

    void post_regrid_actions() override;

    void pre_advance_work() override {}

    void post_advance_work() override {}

private:
    CFDSim& m_sim;
    const FieldRepo& m_repo;
    const amrex::AmrCore& m_mesh;

    bool m_is_multiphase{false};
    bool m_initialize_terrain{true};
    bool m_initialize_velocity{true};
    bool m_zero_blanked_velocity{true};
    bool m_initialize_drag{false};
    bool m_terrain_fields_only{false};
    amrex::Real m_rho_init{1.0_rt};
    amrex::Real m_water_level{0.0_rt};
    amrex::Real m_land_level{0.0_rt};

    // Optional vortex (vertical axis) added to the initial velocity: a single
    // confined vortex or a counter-rotating pair
    bool m_has_vortex{false};
    bool m_vortex_is_pair{false};
    amrex::Real m_vortex_separation{0.0_rt};
    amrex::Real m_vortex_speed{0.0_rt};
    amrex::Real m_vortex_radius{0.0_rt};
    amrex::Vector<amrex::Real> m_vortex_center{0.0_rt, 0.0_rt};

    // Quantities for constructing channels
    amrex::Gpu::DeviceVector<ChannelSegmentType> m_type;
    amrex::Gpu::DeviceVector<amrex::Real> m_dim0_s;
    amrex::Gpu::DeviceVector<amrex::Real> m_dim1_s;
    amrex::Gpu::DeviceVector<amrex::Real> m_dim2_s;
    amrex::Gpu::DeviceVector<amrex::Real> m_dim0_e;
    amrex::Gpu::DeviceVector<amrex::Real> m_dim1_e;
    amrex::Gpu::DeviceVector<amrex::Real> m_dim2_e;
    amrex::Gpu::DeviceVector<amrex::Array<amrex::Real, 3>> m_segment_start;
    amrex::Gpu::DeviceVector<amrex::Array<amrex::Real, 3>> m_segment_end;

    // Quantities for setting velocity in channels
    amrex::Gpu::DeviceVector<ChannelVelocityProfile> m_velocity_profile;
    amrex::Gpu::DeviceVector<amrex::Real> m_flow_speed;
};
} // namespace kynema_sgf::channelbuilder

#endif
