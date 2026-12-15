#include "ks_test_utils/MeshTest.H"
#include "src/utilities/DerivedQuantity.H"

#include "AMReX_REAL.H"

#include <cmath>

using namespace amrex::literals;

namespace kynema_sgf_tests {

namespace {

//! Velocity that is linear in space, so that the differences of the code are
//! exact: u = 2 z - 3 y, v = 4 x - 5 z, w = 6 y - 7 x. Its vorticity is
//! (dw/dy - dv/dz, du/dz - dw/dx, dv/dx - du/dy) = (11, 9, 7).
void init_linear_velocity(kynema_sgf::Field& vel)
{
    const auto& geom = vel.repo().mesh().Geom(0);
    const auto& dx = geom.CellSizeArray();
    const auto& problo = geom.ProbLoArray();
    auto& mfab = vel(0);
    const auto& varrs = mfab.arrays();
    // Ghost cells included: the differences at a box boundary read them
    amrex::ParallelFor(
        mfab, mfab.n_grow,
        [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) noexcept {
            const amrex::Real x = problo[0] + ((i + 0.5_rt) * dx[0]);
            const amrex::Real y = problo[1] + ((j + 0.5_rt) * dx[1]);
            const amrex::Real z = problo[2] + ((k + 0.5_rt) * dx[2]);
            varrs[nbx](i, j, k, 0) = (2.0_rt * z) - (3.0_rt * y);
            varrs[nbx](i, j, k, 1) = (4.0_rt * x) - (5.0_rt * z);
            varrs[nbx](i, j, k, 2) = (6.0_rt * y) - (7.0_rt * x);
        });
    amrex::Gpu::streamSynchronize();
}

} // namespace

class DerivedQuantityTest : public MeshTest
{
protected:
    void populate_parameters() override
    {
        MeshTest::populate_parameters();
        {
            amrex::ParmParse pp("amr");
            pp.addarr("n_cell", amrex::Vector<int>{{16, 16, 16}});
            pp.add("max_level", 0);
            pp.add("max_grid_size", 8);
            pp.add("blocking_factor", 4);
        }
        {
            amrex::ParmParse pp("geometry");
            pp.addarr(
                "prob_hi",
                amrex::Vector<amrex::Real>{{1.0_rt, 2.0_rt, 4.0_rt}});
        }
    }
};

//! The derived quantity "vorticity" has three components, named vorticityx
//! to vorticityz, with the sign of the curl of the velocity
TEST_F(DerivedQuantityTest, vorticity_vector)
{
    initialize_mesh();
    auto& vel = sim().repo().declare_field("velocity", 3, 1, 1);
    init_linear_velocity(vel);

    kynema_sgf::DerivedQtyMgr derived(sim().repo());
    derived.create(amrex::Vector<std::string>{"vorticity", "mag_vorticity"});
    ASSERT_TRUE(derived.contains("vorticity"));
    ASSERT_EQ(derived.num_comp(), 4);

    amrex::Vector<std::string> names;
    derived.var_names(names);
    ASSERT_EQ(names.size(), 4U);
    EXPECT_EQ(names[0], "vorticityx");
    EXPECT_EQ(names[1], "vorticityy");
    EXPECT_EQ(names[2], "vorticityz");
    EXPECT_EQ(names[3], "mag_vorticity");

    auto fld = sim().repo().create_scratch_field(derived.num_comp(), 0);
    derived(*fld, 0);

    const amrex::Real tol = 1.0e-11_rt;
    const amrex::Vector<amrex::Real> expected{
        11.0_rt, 9.0_rt, 7.0_rt, std::sqrt(251.0_rt)};
    for (int n = 0; n < 4; ++n) {
        EXPECT_NEAR((*fld)(0).min(n), expected[n], tol);
        EXPECT_NEAR((*fld)(0).max(n), expected[n], tol);
    }
}

} // namespace kynema_sgf_tests
