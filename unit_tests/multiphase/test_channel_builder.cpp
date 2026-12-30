#include "ks_test_utils/AmrexTest.H"
#include "src/physics/multiphase/ChannelBuilder.H"
#include "AMReX_REAL.H"
#include <cmath>
#include <limits>

using namespace amrex::literals;

namespace kynema_sgf_tests {

class ChannelBuilderTest : public ::testing::Test
{
public:
    const amrex::Real m_tol =
        std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt;
};

TEST_F(ChannelBuilderTest, trapezoid_inside_outside)
{
    const amrex::Real top = 2.0_rt;
    const amrex::Real bottom = 4.0_rt;
    const amrex::Real height = 6.0_rt;

    // Interior points
    EXPECT_TRUE(
        kynema_sgf::channelbuilder::trapezoid(
            top, bottom, height, 0.0_rt, 0.0_rt));
    EXPECT_TRUE(
        kynema_sgf::channelbuilder::trapezoid(
            top, bottom, height, 1.2_rt, 0.8_rt));
    EXPECT_TRUE(
        kynema_sgf::channelbuilder::trapezoid(
            top, bottom, height, 1.5_rt, -0.8_rt));

    // Boundary points should be included
    EXPECT_TRUE(
        kynema_sgf::channelbuilder::trapezoid(
            top, bottom, height, 2.0_rt, -3.0_rt));
    EXPECT_TRUE(
        kynema_sgf::channelbuilder::trapezoid(
            top, bottom, height, -2.0_rt, -3.0_rt));
    EXPECT_TRUE(
        kynema_sgf::channelbuilder::trapezoid(
            top, bottom, height, 1.5_rt, 0.0_rt));
    EXPECT_TRUE(
        kynema_sgf::channelbuilder::trapezoid(
            top, bottom, height, -1.5_rt, 0.0_rt));
    EXPECT_TRUE(
        kynema_sgf::channelbuilder::trapezoid(
            top, bottom, height, 1.0_rt, 3.0_rt));
    EXPECT_TRUE(
        kynema_sgf::channelbuilder::trapezoid(
            top, bottom, height, -1.0_rt, 3.0_rt));

    // Exterior points
    EXPECT_FALSE(
        kynema_sgf::channelbuilder::trapezoid(
            top, bottom, height, 2.0_rt, -3.1_rt));
    EXPECT_FALSE(
        kynema_sgf::channelbuilder::trapezoid(
            top, bottom, height, -2.0_rt, -3.1_rt));
    EXPECT_FALSE(
        kynema_sgf::channelbuilder::trapezoid(
            top, bottom, height, 1.0_rt, 3.1_rt));
    EXPECT_FALSE(
        kynema_sgf::channelbuilder::trapezoid(
            top, bottom, height, -1.0_rt, 3.1_rt));
    EXPECT_FALSE(
        kynema_sgf::channelbuilder::trapezoid(
            top, bottom, height, 2.1_rt, -3.0_rt));
    EXPECT_FALSE(
        kynema_sgf::channelbuilder::trapezoid(
            top, bottom, height, -2.1_rt, -3.0_rt));
    EXPECT_FALSE(
        kynema_sgf::channelbuilder::trapezoid(
            top, bottom, height, 1.1_rt, 3.0_rt));
    EXPECT_FALSE(
        kynema_sgf::channelbuilder::trapezoid(
            top, bottom, height, -1.1_rt, 3.0_rt));
    EXPECT_FALSE(
        kynema_sgf::channelbuilder::trapezoid(
            top, bottom, height, 1.6_rt, 0.0_rt));
    EXPECT_FALSE(
        kynema_sgf::channelbuilder::trapezoid(
            top, bottom, height, -1.6_rt, 0.0_rt));
}

TEST_F(ChannelBuilderTest, ellipse_inside_outside)
{
    const amrex::Real ax_horz = 6.0_rt;
    const amrex::Real ax_vert = 4.0_rt;

    // Interior points
    EXPECT_TRUE(
        kynema_sgf::channelbuilder::ellipse(ax_horz, ax_vert, 0.0_rt, 0.0_rt));
    EXPECT_TRUE(
        kynema_sgf::channelbuilder::ellipse(ax_horz, ax_vert, 2.0_rt, 0.5_rt));

    // Boundary point should be included
    EXPECT_TRUE(
        kynema_sgf::channelbuilder::ellipse(ax_horz, ax_vert, 3.0_rt, 0.0_rt));

    // Exterior points
    EXPECT_FALSE(
        kynema_sgf::channelbuilder::ellipse(ax_horz, ax_vert, 3.2_rt, 0.0_rt));
    EXPECT_FALSE(
        kynema_sgf::channelbuilder::ellipse(ax_horz, ax_vert, 2.5_rt, 1.5_rt));
}

TEST_F(ChannelBuilderTest, is_point_within_planes)
{
    // Define a simple segment from (0, 0, 0) to (10, 0, 0)
    const amrex::Real start_x = 0.0_rt;
    const amrex::Real start_y = 0.0_rt;
    const amrex::Real start_z = 0.0_rt;
    const amrex::Real end_x = 10.0_rt;
    const amrex::Real end_y = 0.0_rt;
    const amrex::Real end_z = 0.0_rt;

    // Point between planes should return true
    EXPECT_TRUE(
        kynema_sgf::channelbuilder::is_point_within_planes(
            5.0_rt, 0.0_rt, 0.0_rt, start_x, start_y, start_z, end_x, end_y,
            end_z));

    // Points on or near segment should return true
    EXPECT_TRUE(
        kynema_sgf::channelbuilder::is_point_within_planes(
            0.0_rt, 0.0_rt, 0.0_rt, start_x, start_y, start_z, end_x, end_y,
            end_z));
    EXPECT_TRUE(
        kynema_sgf::channelbuilder::is_point_within_planes(
            10.0_rt, 0.0_rt, 0.0_rt, start_x, start_y, start_z, end_x, end_y,
            end_z));

    // Points outside segment planes should return false
    EXPECT_FALSE(
        kynema_sgf::channelbuilder::is_point_within_planes(
            -5.0_rt, 0.0_rt, 0.0_rt, start_x, start_y, start_z, end_x, end_y,
            end_z));
    EXPECT_FALSE(
        kynema_sgf::channelbuilder::is_point_within_planes(
            15.0_rt, 0.0_rt, 0.0_rt, start_x, start_y, start_z, end_x, end_y,
            end_z));
}

TEST_F(ChannelBuilderTest, interpolate_to_get_local_dimensions)
{
    // Define a segment from (0, 0, 0) to (10, 8, 6)
    const amrex::Real start_x = 0.0_rt;
    const amrex::Real start_y = 0.0_rt;
    const amrex::Real start_z = 0.0_rt;
    const amrex::Real end_x = 10.0_rt;
    const amrex::Real end_y = 8.0_rt;
    const amrex::Real end_z = 6.0_rt;
    const amrex::Real dim0_s = 1.0_rt;
    const amrex::Real dim1_s = 2.0_rt;
    const amrex::Real dim2_s = 3.0_rt;
    const amrex::Real dim0_e = 4.0_rt;
    const amrex::Real dim1_e = 5.0_rt;
    const amrex::Real dim2_e = 6.0_rt;

    auto local_dims = kynema_sgf::channelbuilder::get_local_dimensions(
        5.0_rt, 4.0_rt, 3.0_rt, start_x, start_y, start_z, end_x, end_y, end_z,
        dim0_s, dim1_s, dim2_s, dim0_e, dim1_e, dim2_e);
    EXPECT_NEAR(local_dims[0], 2.5_rt, m_tol);
    EXPECT_NEAR(local_dims[1], 3.5_rt, m_tol);
    EXPECT_NEAR(local_dims[2], 4.5_rt, m_tol);
}

TEST_F(ChannelBuilderTest, transform_to_local_coordinates)
{
    const amrex::Vector<amrex::Real> start{2.0_rt, 3.0_rt, 5.0_rt};
    amrex::Vector<amrex::Real> end{10.0_rt, 3.0_rt, 5.0_rt};

    // Test translation
    auto translate = kynema_sgf::channelbuilder::transform_to_local_coordinates(
        true, false, 0.0_rt, 0.0_rt, 0.0_rt, start[0], start[1], start[2],
        end[0], end[1], end[2]);
    EXPECT_NEAR(translate[0], -2.0_rt, m_tol);
    EXPECT_NEAR(translate[1], -3.0_rt, m_tol);
    EXPECT_NEAR(translate[2], -5.0_rt, m_tol);

    // Test rotation
    end[0] = 7.0_rt;
    end[1] = 8.0_rt;
    end[2] = 10.0_rt;

    auto rotate = kynema_sgf::channelbuilder::transform_to_local_coordinates(
        true, false, end[0], end[1], end[2], start[0], start[1], start[2],
        end[0], end[1], end[2]);
    EXPECT_NEAR(rotate[0], std::sqrt(75.0_rt), m_tol);
    EXPECT_NEAR(rotate[1], 0.0_rt, m_tol);
    EXPECT_NEAR(rotate[2], 0.0_rt, m_tol);

    // Test both in 2D - xy
    end[2] = 5.0_rt;

    auto both_xy = kynema_sgf::channelbuilder::transform_to_local_coordinates(
        true, false, 2.0_rt + (2.0_rt / std::sqrt(2.0_rt)), 3.0_rt, 5.0_rt,
        start[0], start[1], start[2], end[0], end[1], end[2]);
    EXPECT_NEAR(both_xy[0], 1.0_rt, m_tol);
    EXPECT_NEAR(both_xy[1], -1.0_rt, m_tol);
    EXPECT_NEAR(both_xy[2], 0.0_rt, m_tol);

    // Test both in 2D - xz
    end[1] = 3.0_rt;
    end[2] = 10.0_rt;

    auto both_xz = kynema_sgf::channelbuilder::transform_to_local_coordinates(
        true, false, 2.0_rt + (2.0_rt / std::sqrt(2.0_rt)), 3.0_rt, 5.0_rt,
        start[0], start[1], start[2], end[0], end[1], end[2]);
    EXPECT_NEAR(both_xz[0], 1.0_rt, m_tol);
    EXPECT_NEAR(both_xz[1], 0.0_rt, m_tol);
    EXPECT_NEAR(both_xz[2], -1.0_rt, m_tol);

    // Test both - vertical segment
    end[0] = 2.0_rt;
    auto both_z_only =
        kynema_sgf::channelbuilder::transform_to_local_coordinates(
            true, false, 1.5_rt, 3.0_rt, 8.0_rt, start[0], start[1], start[2],
            end[0], end[1], end[2]);
    EXPECT_NEAR(both_z_only[0], 3.0_rt, m_tol);
    EXPECT_NEAR(both_z_only[1], 0.0_rt, m_tol);
    EXPECT_NEAR(both_z_only[2], 0.5_rt, m_tol);
}

TEST_F(ChannelBuilderTest, confined_vortex_speed)
{
    using kynema_sgf::channelbuilder::confined_vortex_speed;
    const amrex::Real radius = 100.0_rt;
    const amrex::Real vmax = 3.0_rt;
    const amrex::Real r_peak = radius / std::sqrt(5.0_rt);
    EXPECT_NEAR(confined_vortex_speed(0.0_rt, radius, vmax), 0.0_rt, m_tol);
    EXPECT_NEAR(confined_vortex_speed(r_peak, radius, vmax), vmax, m_tol);
    EXPECT_LT(confined_vortex_speed(0.9_rt * r_peak, radius, vmax), vmax);
    EXPECT_LT(confined_vortex_speed(1.1_rt * r_peak, radius, vmax), vmax);
    // Exactly zero at and beyond the radius
    EXPECT_EQ(confined_vortex_speed(radius, radius, vmax), 0.0_rt);
    EXPECT_EQ(confined_vortex_speed(2.0_rt * radius, radius, vmax), 0.0_rt);
}

TEST_F(ChannelBuilderTest, vortex_pair_velocity)
{
    using kynema_sgf::channelbuilder::vortex_pair_velocity;
    const amrex::Real sep = 50.0_rt;
    const amrex::Real core = 10.0_rt;
    const amrex::Real speed = 1.5_rt;
    // Each vortex center is carried in +x by the other vortex (the factor
    // 1 - exp(-25^2 / 10^2 * 4) is 1 to within the tolerance)
    for (const amrex::Real sgn : {-1.0_rt, 1.0_rt}) {
        const auto vc =
            vortex_pair_velocity(0.0_rt, sgn * 0.5_rt * sep, sep, core, speed);
        EXPECT_NEAR(vc[0], speed, 1.0e-6_rt);
        EXPECT_NEAR(vc[1], 0.0_rt, m_tol);
    }
    // Both vortices push the center line forward
    const auto mid = vortex_pair_velocity(0.0_rt, 0.0_rt, sep, core, speed);
    EXPECT_NEAR(
        mid[0], 4.0_rt * speed * (1.0_rt - std::exp(-6.25_rt)), 1.0e-5_rt);
    // Symmetric about the center line
    const auto up = vortex_pair_velocity(7.0_rt, 31.0_rt, sep, core, speed);
    const auto dn = vortex_pair_velocity(7.0_rt, -31.0_rt, sep, core, speed);
    EXPECT_NEAR(up[0], dn[0], m_tol);
    EXPECT_NEAR(up[1], -dn[1], m_tol);
}

} // namespace kynema_sgf_tests
