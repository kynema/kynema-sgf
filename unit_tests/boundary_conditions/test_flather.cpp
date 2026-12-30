#include "gtest/gtest.h"
#include "ks_test_utils/MeshTest.H"
#include "src/boundary_conditions/field_boundary_fill/Flather.H"
#include "AMReX_REAL.H"
#include "AMReX_ParmParse.H"
#include "AMReX_Reduce.H"
#include <array>
#include <limits>

using namespace amrex::literals;

namespace kynema_sgf_tests {

namespace {
void initialize_vof(
    kynema_sgf::Field& vof,
    const amrex::Vector<amrex::Geometry>& geom,
    amrex::Real wlev)
{
    for (int lev = 0; lev < vof.repo().num_active_levels(); ++lev) {
        auto& vof_mfab = vof(lev);
        auto vof_arrs = vof_mfab.arrays();
        const auto& zlo = geom[lev].ProbLo(2);
        const auto& dz = geom[lev].CellSize(2);
        amrex::ParallelFor(
            vof_mfab, amrex::IntVect(1),
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                const amrex::Real z = zlo + ((k + 0.5_rt) * dz);

                if (z + (0.5_rt * dz) <= wlev) {
                    vof_arrs[nbx](i, j, k) = 1.0_rt;
                } else if (z - (0.5_rt * dz) >= wlev) {
                    vof_arrs[nbx](i, j, k) = 0.0_rt;
                } else {
                    vof_arrs[nbx](i, j, k) = (wlev - (z - (0.5_rt * dz))) / dz;
                }
            });
    }
}
} // namespace

class FlatherBoundaryAverageTest : public MeshTest
{
protected:
    void populate_parameters() override
    {
        MeshTest::populate_parameters();

        {
            amrex::ParmParse pp("geometry");
            amrex::Vector<amrex::Real> problo{{0.0_rt, 0.0_rt, 0.0_rt}};
            amrex::Vector<amrex::Real> probhi{{8.0_rt, 8.0_rt, 8.0_rt}};
            pp.addarr("prob_lo", problo);
            pp.addarr("prob_hi", probhi);
            amrex::Vector<int> periodic{{0, 0, 0}};
            pp.addarr("is_periodic", periodic);
        }
        {
            amrex::ParmParse pp("amr");
            const amrex::Vector<int> ncell{{m_nx, m_nx, m_nx}};
            pp.add("max_level", 1);
            pp.add("max_grid_size", m_nx);
            pp.add("blocking_factor", 2);
            pp.addarr("n_cell", ncell);
        }

        std::stringstream ss;
        ss << "1 // Number of levels" << '\n';
        ss << "1 // Number of boxes at this level" << '\n';
        ss << "0 0 2 4 8 6" << '\n';

        create_mesh_instance<RefineMesh>();
        std::unique_ptr<kynema_sgf::CartBoxRefinement> box_refine(
            new kynema_sgf::CartBoxRefinement(sim()));
        box_refine->read_inputs(mesh(), ss);

        if (mesh<RefineMesh>() != nullptr) {
            mesh<RefineMesh>()->refine_criteria_vec().push_back(
                std::move(box_refine));
        }
    }

    const int m_nx{32};
    const amrex::Real m_wlev{4.07_rt};
};

TEST_F(FlatherBoundaryAverageTest, accumulate_boundary_multilevel)
{
    constexpr amrex::Real u0 = 2.0_rt;
    constexpr amrex::Real v0 = 3.0_rt;
    constexpr amrex::Real tol =
        std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt;

    populate_parameters();
    initialize_mesh();

    auto& repo = mesh().field_repo();
    auto& velocity = repo.declare_field("velocity", 3, 1);
    repo.declare_face_normal_field({"u_mac", "v_mac", "w_mac"}, 1, 1, 1);
    auto& vof = repo.declare_field("vof", 1, 1);

    velocity.setVal(u0, 0, 1, 1);
    velocity.setVal(v0, 1, 1, 1);
    velocity.setVal(0.0_rt, 2, 1, 1);
    initialize_vof(vof, mesh().Geom(), m_wlev);

    kynema_sgf::Flather flather(sim());

    kynema_sgf::MultiLevelVector xlo_uh;
    kynema_sgf::MultiLevelVector xlo_h;
    kynema_sgf::MultiLevelVector xhi_uh;
    kynema_sgf::MultiLevelVector xhi_h;
    kynema_sgf::MultiLevelVector ylo_uh;
    kynema_sgf::MultiLevelVector ylo_h;
    kynema_sgf::MultiLevelVector yhi_uh;
    kynema_sgf::MultiLevelVector yhi_h;

    xlo_uh.resize(1, mesh().Geom());
    xlo_h.resize(1, mesh().Geom());
    xhi_uh.resize(1, mesh().Geom());
    xhi_h.resize(1, mesh().Geom());
    ylo_uh.resize(0, mesh().Geom());
    ylo_h.resize(0, mesh().Geom());
    yhi_uh.resize(0, mesh().Geom());
    yhi_h.resize(0, mesh().Geom());

    const int nlevels = repo.num_active_levels();
    EXPECT_EQ(nlevels, 2);

    // Flow is in positive x and y (outflow at xhi and yhi)
    // - means it is capped at other boundaries
    for (int lev = 0; lev < nlevels; ++lev) {
        flather.accumulate_boundary(
            lev, 0, -1, true, xlo_uh, xlo_h, false,
            kynema_sgf::FieldState::New);
        flather.accumulate_boundary(
            lev, 0, -1, false, xhi_uh, xhi_h, false,
            kynema_sgf::FieldState::New);
        flather.accumulate_boundary(
            lev, 1, -1, true, ylo_uh, ylo_h, false,
            kynema_sgf::FieldState::New);
        flather.accumulate_boundary(
            lev, 1, -1, false, yhi_uh, yhi_h, false,
            kynema_sgf::FieldState::New);

        const auto xhi_idx = xhi_uh.ncells(lev) - 1;
        const auto yhi_idx = yhi_uh.ncells(lev) - 1;

        EXPECT_NEAR(xlo_uh.host_data(lev)[0], 0.0_rt, tol);
        EXPECT_NEAR(xhi_uh.host_data(lev)[xhi_idx], u0 * m_wlev, tol);
        EXPECT_NEAR(ylo_uh.host_data(lev)[0], 0.0_rt, tol);
        EXPECT_NEAR(yhi_uh.host_data(lev)[yhi_idx], v0 * m_wlev, tol);

        EXPECT_NEAR(xlo_h.host_data(lev)[0], m_wlev, tol);
        EXPECT_NEAR(xhi_h.host_data(lev)[xhi_idx], m_wlev, tol);
        EXPECT_NEAR(ylo_h.host_data(lev)[0], m_wlev, tol);
        EXPECT_NEAR(yhi_h.host_data(lev)[yhi_idx], m_wlev, tol);
    }

    velocity.setVal(-u0, 0, 1, 1);
    velocity.setVal(-v0, 1, 1, 1);
    // Flow is now reversed, opposite sides have outflow
    for (int lev = 0; lev < nlevels; ++lev) {
        flather.accumulate_boundary(
            lev, 0, -1, true, xlo_uh, xlo_h, false,
            kynema_sgf::FieldState::New);
        flather.accumulate_boundary(
            lev, 0, -1, false, xhi_uh, xhi_h, false,
            kynema_sgf::FieldState::New);
        flather.accumulate_boundary(
            lev, 1, -1, true, ylo_uh, ylo_h, false,
            kynema_sgf::FieldState::New);
        flather.accumulate_boundary(
            lev, 1, -1, false, yhi_uh, yhi_h, false,
            kynema_sgf::FieldState::New);

        const auto xhi_idx = xhi_uh.ncells(lev) - 1;
        const auto yhi_idx = yhi_uh.ncells(lev) - 1;

        EXPECT_NEAR(xlo_uh.host_data(lev)[0], -u0 * m_wlev, tol);
        EXPECT_NEAR(xhi_uh.host_data(lev)[xhi_idx], 0.0_rt, tol);
        EXPECT_NEAR(ylo_uh.host_data(lev)[0], -v0 * m_wlev, tol);
        EXPECT_NEAR(yhi_uh.host_data(lev)[yhi_idx], 0.0_rt, tol);

        const auto dz = (8.0_rt / (m_nx << lev));

        // Liquid only
        flather.accumulate_boundary(
            lev, 0, 0, true, xlo_uh, xlo_h, false, kynema_sgf::FieldState::New);
        const auto hliq = std::floor(m_wlev / dz) * dz;
        EXPECT_NEAR(xlo_uh.host_data(lev)[0], -u0 * hliq, tol);

        // Mix only
        flather.accumulate_boundary(
            lev, 0, 1, true, xlo_uh, xlo_h, false, kynema_sgf::FieldState::New);
        const auto hmix = m_wlev - hliq;
        EXPECT_NEAR(xlo_uh.host_data(lev)[0], -u0 * hmix, tol);
    }
}

TEST_F(
    FlatherBoundaryAverageTest, accumulate_boundary_multilevel_boundary_cells)
{
    constexpr amrex::Real u0 = 4.0_rt;
    constexpr amrex::Real v0 = 1.5_rt;
    constexpr amrex::Real u0_mac = 11.0_rt;
    constexpr amrex::Real v0_mac = 13.0_rt;
    constexpr amrex::Real tol =
        std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt;

    populate_parameters();
    initialize_mesh();

    auto& repo = mesh().field_repo();
    auto& velocity = repo.declare_field("velocity", 3, 1);

    const auto mac_fields =
        repo.declare_face_normal_field({"u_mac", "v_mac", "w_mac"}, 1, 1, 1);
    auto& vof = repo.declare_field("vof", 1, 1);

    velocity.setVal(u0, 0, 1, 1);
    velocity.setVal(v0, 1, 1, 1);
    velocity.setVal(0.0_rt, 2, 1, 1);
    mac_fields[0]->setVal(u0_mac, 0, 1, 1);
    mac_fields[1]->setVal(v0_mac, 0, 1, 1);
    mac_fields[2]->setVal(0.0_rt, 0, 1, 1);
    initialize_vof(vof, mesh().Geom(), m_wlev);

    kynema_sgf::Flather flather(sim());

    kynema_sgf::MultiLevelVector xlo_uh;
    kynema_sgf::MultiLevelVector xlo_h;
    kynema_sgf::MultiLevelVector xhi_uh;
    kynema_sgf::MultiLevelVector xhi_h;
    kynema_sgf::MultiLevelVector ylo_uh;
    kynema_sgf::MultiLevelVector ylo_h;
    kynema_sgf::MultiLevelVector yhi_uh;
    kynema_sgf::MultiLevelVector yhi_h;

    xlo_uh.resize(1, mesh().Geom());
    xlo_h.resize(1, mesh().Geom());
    xhi_uh.resize(1, mesh().Geom());
    xhi_h.resize(1, mesh().Geom());
    ylo_uh.resize(0, mesh().Geom());
    ylo_h.resize(0, mesh().Geom());
    yhi_uh.resize(0, mesh().Geom());
    yhi_h.resize(0, mesh().Geom());

    const int nlevels = repo.num_active_levels();
    EXPECT_EQ(nlevels, 2);

    for (int lev = 0; lev < nlevels; ++lev) {
        flather.accumulate_boundary(
            lev, 0, -1, true, xlo_uh, xlo_h, true, kynema_sgf::FieldState::New);
        flather.accumulate_boundary(
            lev, 0, -1, false, xhi_uh, xhi_h, true,
            kynema_sgf::FieldState::New);
        flather.accumulate_boundary(
            lev, 1, -1, true, ylo_uh, ylo_h, true, kynema_sgf::FieldState::New);
        flather.accumulate_boundary(
            lev, 1, -1, false, yhi_uh, yhi_h, true,
            kynema_sgf::FieldState::New);

        EXPECT_NEAR(xlo_uh.host_data(lev)[0], u0 * m_wlev, tol);
        EXPECT_NEAR(xhi_uh.host_data(lev)[0], u0 * m_wlev, tol);
        EXPECT_NEAR(ylo_uh.host_data(lev)[0], v0 * m_wlev, tol);
        EXPECT_NEAR(yhi_uh.host_data(lev)[0], v0 * m_wlev, tol);

        EXPECT_NEAR(xlo_h.host_data(lev)[0], m_wlev, tol);
        EXPECT_NEAR(xhi_h.host_data(lev)[0], m_wlev, tol);
        EXPECT_NEAR(ylo_h.host_data(lev)[0], m_wlev, tol);
        EXPECT_NEAR(yhi_h.host_data(lev)[0], m_wlev, tol);

        // MAC velocity
        flather.accumulate_boundary(
            lev, 0, -1, true, xlo_uh, xlo_h, true, kynema_sgf::FieldState::New,
            true);
        flather.accumulate_boundary(
            lev, 1, -1, true, ylo_uh, ylo_h, true, kynema_sgf::FieldState::New,
            true);

        EXPECT_NEAR(xlo_uh.host_data(lev)[0], u0_mac * m_wlev, tol);
        EXPECT_NEAR(ylo_uh.host_data(lev)[0], v0_mac * m_wlev, tol);
    }
}

class FlatherThreeLevelTest : public MeshTest
{
protected:
    void populate_parameters() override
    {
        MeshTest::populate_parameters();

        {
            amrex::ParmParse pp("geometry");
            amrex::Vector<amrex::Real> problo{{0.0_rt, 0.0_rt, 0.0_rt}};
            amrex::Vector<amrex::Real> probhi{{8.0_rt, 8.0_rt, 8.0_rt}};
            pp.addarr("prob_lo", problo);
            pp.addarr("prob_hi", probhi);
            amrex::Vector<int> periodic{{0, 0, 0}};
            pp.addarr("is_periodic", periodic);
        }
        {
            amrex::ParmParse pp("amr");
            const amrex::Vector<int> ncell{{m_nx, m_nx, m_nx}};
            pp.add("max_level", 2);
            pp.add("max_grid_size", m_nx);
            pp.add("blocking_factor", 2);
            pp.addarr("n_cell", ncell);
        }

        // Two levels of refinement, nested so that the finest level is two
        // refinement ratios removed from the coarsest
        std::stringstream ss;
        ss << "2 // Number of levels" << '\n';
        ss << "1 // Number of boxes at this level" << '\n';
        ss << "0 0 2 4 8 6" << '\n';
        ss << "1 // Number of boxes at this level" << '\n';
        ss << "0 0 3 2 8 5" << '\n';

        create_mesh_instance<RefineMesh>();
        std::unique_ptr<kynema_sgf::CartBoxRefinement> box_refine(
            new kynema_sgf::CartBoxRefinement(sim()));
        box_refine->read_inputs(mesh(), ss);

        if (mesh<RefineMesh>() != nullptr) {
            mesh<RefineMesh>()->refine_criteria_vec().push_back(
                std::move(box_refine));
        }
    }

    const int m_nx{32};
    const amrex::Real m_wlev{4.07_rt};
};

TEST_F(FlatherThreeLevelTest, accumulate_boundary_index_translation)
{
    constexpr amrex::Real u0 = 2.0_rt;
    constexpr amrex::Real v0 = 3.0_rt;
    constexpr amrex::Real tol =
        std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt;

    populate_parameters();
    initialize_mesh();

    auto& repo = mesh().field_repo();
    auto& velocity = repo.declare_field("velocity", 3, 1);
    repo.declare_face_normal_field({"u_mac", "v_mac", "w_mac"}, 1, 1, 1);
    auto& vof = repo.declare_field("vof", 1, 1);

    // Negative velocity makes xlo and ylo the outflow boundaries, so the
    // interior sums are not clipped to zero
    velocity.setVal(-u0, 0, 1, 1);
    velocity.setVal(-v0, 1, 1, 1);
    velocity.setVal(0.0_rt, 2, 1, 1);
    initialize_vof(vof, mesh().Geom(), m_wlev);

    kynema_sgf::Flather flather(sim());

    const int nlevels = repo.num_active_levels();
    ASSERT_EQ(nlevels, 3);
    const int finest = nlevels - 1;

    kynema_sgf::MultiLevelVector xlo_uh;
    kynema_sgf::MultiLevelVector xlo_h;
    kynema_sgf::MultiLevelVector ylo_uh;
    kynema_sgf::MultiLevelVector ylo_h;

    xlo_uh.resize(1, mesh().Geom());
    xlo_h.resize(1, mesh().Geom());
    ylo_uh.resize(0, mesh().Geom());
    ylo_h.resize(0, mesh().Geom());

    // Accumulating on the finest level draws contributions from levels that
    // are one and two refinement ratios coarser
    flather.accumulate_boundary(
        finest, 0, -1, true, xlo_uh, xlo_h, false, kynema_sgf::FieldState::New);
    flather.accumulate_boundary(
        finest, 1, -1, true, ylo_uh, ylo_h, false, kynema_sgf::FieldState::New);

    ASSERT_EQ(xlo_h.ncells(finest), m_nx * 4);
    ASSERT_EQ(ylo_h.ncells(finest), m_nx * 4);

    // Each column is covered by exactly one level, so a coarse index must map
    // onto a contiguous range of fine indices with no gaps and no overlap.
    // A gap leaves a column short and an overlap double counts it.
    for (int n = 0; n < xlo_h.ncells(finest); ++n) {
        EXPECT_NEAR(xlo_h.host_data(finest)[n], m_wlev, tol)
            << "xlo liquid height, column " << n;
        EXPECT_NEAR(xlo_uh.host_data(finest)[n], -u0 * m_wlev, tol)
            << "xlo depth-integrated velocity, column " << n;
    }
    for (int n = 0; n < ylo_h.ncells(finest); ++n) {
        EXPECT_NEAR(ylo_h.host_data(finest)[n], m_wlev, tol)
            << "ylo liquid height, column " << n;
        EXPECT_NEAR(ylo_uh.host_data(finest)[n], -v0 * m_wlev, tol)
            << "ylo depth-integrated velocity, column " << n;
    }
}

namespace {

// Interior (valid-cell) tangential velocity; varies in every index so that
// a copy from the wrong cell is detected
AMREX_GPU_HOST_DEVICE amrex::Real
tangential_interior(const amrex::IntVect& iv, int n)
{
    return 0.3_rt + (0.1_rt * n) + (0.01_rt * iv[0]) + (0.002_rt * iv[1]) +
           (0.0005_rt * iv[2]);
}

// Exterior (ghost-cell) tangential velocity, as left by a prior fill of the
// boundary data; varies along the normal too, so that each ghost layer starts
// out different from the first one
AMREX_GPU_HOST_DEVICE amrex::Real
tangential_exterior(const amrex::IntVect& iv, int n)
{
    return -0.8_rt - (0.1_rt * n) - (0.003_rt * (iv[0] + iv[1])) -
           (0.0007_rt * iv[2]);
}

/* Expected Flather result in the first ghost layer, at a boundary cell whose
 * transverse indices lie in the domain. The water level is set so that cells
 * below k_mix are fully liquid, k_mix is mixed and cells above are gas.
 */
struct FlatherExpectation
{
    int idir{0};
    int interior_idx{0};
    int k_mix{0};
    amrex::Real un_exterior{0.0_rt};
    amrex::Real un_liquid{0.0_rt};
    amrex::Real un_mixed{0.0_rt};
    bool interior_tangential{false};

    [[nodiscard]] AMREX_GPU_HOST_DEVICE amrex::Real
    value(const amrex::IntVect& bnd, int n) const
    {
        const int k = bnd[2];
        if (k > k_mix) {
            // Gas: Flather leaves the boundary data alone
            return (n == idir) ? un_exterior : tangential_exterior(bnd, n);
        }
        if (n == idir) {
            return (k < k_mix) ? un_liquid : un_mixed;
        }
        if (interior_tangential) {
            amrex::IntVect adj = bnd;
            adj[idir] = interior_idx;
            return tangential_interior(adj, n);
        }
        return tangential_exterior(bnd, n);
    }
};

struct GhostErrors
{
    amrex::Long first_layer{0};
    amrex::Long normal_layers{0};
    amrex::Long transverse{0};
};

} // namespace

class FlatherSetVelocityTest : public MeshTest
{
protected:
    void populate_parameters() override
    {
        MeshTest::populate_parameters();
        {
            amrex::ParmParse pp("geometry");
            amrex::Vector<amrex::Real> problo{{0.0_rt, 0.0_rt, 0.0_rt}};
            amrex::Vector<amrex::Real> probhi{{8.0_rt, 8.0_rt, 8.0_rt}};
            pp.addarr("prob_lo", problo);
            pp.addarr("prob_hi", probhi);
            amrex::Vector<int> periodic{{0, 0, 0}};
            pp.addarr("is_periodic", periodic);
        }
        {
            amrex::ParmParse pp("amr");
            const amrex::Vector<int> ncell{{m_nx, m_nx, m_nx}};
            pp.add("max_level", 0);
            // Several grids per face, so that ghosts between grids are
            // checked as well as ghosts past the transverse boundaries
            pp.add("max_grid_size", m_nx / 2);
            pp.add("blocking_factor", 2);
            pp.addarr("n_cell", ncell);
        }
    }

    void setup()
    {
        populate_parameters();
        initialize_mesh();
        auto& repo = mesh().field_repo();
        m_velocity = &repo.declare_field("velocity", AMREX_SPACEDIM, m_ng);
        repo.declare_face_normal_field({"u_mac", "v_mac", "w_mac"}, 1, 1, 1);
        m_vof = &repo.declare_field("vof", 1, 1);
        initialize_vof(*m_vof, mesh().Geom(), m_wlev);
    }

public:
    /* Make ori the only Flather boundary, fill the interior and the boundary
     * ghosts, run the Flather fill and count mismatches in all ghost cells
     * past ori. Public because nvcc does not allow extended device lambdas
     * in a private or protected member function.
     */
    GhostErrors run_face(
        const amrex::Orientation ori,
        const amrex::Real un_interior,
        const amrex::Real un_exterior,
        FlatherExpectation expect)
    {
        auto& velocity = *m_velocity;
        const int idir = ori.coordDir();
        const auto& geom = mesh().Geom(0);
        const auto& domain = geom.Domain();

        for (amrex::OrientationIter oit; oit != nullptr; ++oit) {
            velocity.bc_type()[oit()] = BC::zero_gradient;
        }
        velocity.bc_type()[ori] = BC::mass_inflow_outflow;
        for (auto& bc : velocity.bcrec()) {
            for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                bc.setLo(d, amrex::BCType::foextrap);
                bc.setHi(d, amrex::BCType::foextrap);
            }
            bc.set(ori, amrex::BCType::ext_dir);
        }

        // Exterior data everywhere, then interior data in the valid cells
        // and the ghosts shared between grids
        const auto& varrs = velocity(0).arrays();
        amrex::ParallelFor(
            velocity(0), amrex::IntVect(m_ng),
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                const amrex::IntVect iv{i, j, k};
                for (int n = 0; n < AMREX_SPACEDIM; ++n) {
                    varrs[nbx](i, j, k, n) =
                        (n == idir) ? un_exterior : tangential_exterior(iv, n);
                }
            });
        amrex::ParallelFor(
            velocity(0), [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                const amrex::IntVect iv{i, j, k};
                for (int n = 0; n < AMREX_SPACEDIM; ++n) {
                    varrs[nbx](i, j, k, n) =
                        (n == idir) ? un_interior : tangential_interior(iv, n);
                }
            });
        amrex::Gpu::streamSynchronize();
        velocity(0).FillBoundary(geom.periodicity());

        kynema_sgf::Flather flather(sim());
        flather.pre_advance_work();
        flather.update_flather_variables(0, kynema_sgf::FieldState::New);
        flather.set_velocity(0, 0.0_rt, velocity, velocity(0));

        const int bnd_idx =
            ori.isLow() ? domain.smallEnd(idir) - 1 : domain.bigEnd(idir) + 1;
        expect.idir = idir;
        expect.interior_idx =
            ori.isLow() ? domain.smallEnd(idir) : domain.bigEnd(idir);
        expect.un_exterior = un_exterior;

        auto ghosts = amrex::grow(domain, m_ng);
        ghosts.setRange(
            idir, ori.isLow() ? domain.smallEnd(idir) - m_ng : bnd_idx, m_ng);
        const auto dlo = domain.smallEnd();
        const auto dhi = domain.bigEnd();
        constexpr amrex::Real tol =
            std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt;

        amrex::ReduceOps<
            amrex::ReduceOpSum, amrex::ReduceOpSum, amrex::ReduceOpSum>
            reduce_op;
        amrex::ReduceData<amrex::Long, amrex::Long, amrex::Long> reduce_data(
            reduce_op);
        using ReduceTuple = typename decltype(reduce_data)::Type;
        for (amrex::MFIter mfi(velocity(0)); mfi.isValid(); ++mfi) {
            const auto vbx = mfi.validbox();
            const auto bx = amrex::grow(vbx, m_ng) & ghosts;
            if (!bx.ok()) {
                continue;
            }
            const auto arr = velocity(0).const_array(mfi);
            reduce_op.eval(
                bx, reduce_data,
                [=] AMREX_GPU_DEVICE(int i, int j, int k) -> ReduceTuple {
                    const amrex::IntVect iv{i, j, k};
                    // First-layer cell this ghost should match: same
                    // transverse position, clamped into the domain
                    amrex::IntVect bnd = iv;
                    bnd[idir] = bnd_idx;
                    bool transverse = false;
                    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                        if (d == idir) {
                            continue;
                        }
                        transverse = transverse || iv[d] < vbx.smallEnd(d) ||
                                     iv[d] > vbx.bigEnd(d);
                        bnd[d] = amrex::max(dlo[d], amrex::min(dhi[d], iv[d]));
                    }
                    amrex::Long bad = 0;
                    for (int n = 0; n < AMREX_SPACEDIM; ++n) {
                        bad += static_cast<amrex::Long>(
                            !(amrex::Math::abs(
                                  arr(iv, n) - expect.value(bnd, n)) <= tol));
                    }
                    const amrex::Long none = 0;
                    if (transverse) {
                        return {none, none, bad};
                    }
                    return (iv[idir] == bnd_idx) ? ReduceTuple{bad, none, none}
                                                 : ReduceTuple{none, bad, none};
                });
        }
        auto counts = reduce_data.value(reduce_op);
        GhostErrors errors{
            .first_layer = amrex::get<0>(counts),
            .normal_layers = amrex::get<1>(counts),
            .transverse = amrex::get<2>(counts)};
        amrex::ParallelDescriptor::ReduceLongSum(errors.first_layer);
        amrex::ParallelDescriptor::ReduceLongSum(errors.normal_layers);
        amrex::ParallelDescriptor::ReduceLongSum(errors.transverse);
        return errors;
    }

protected:
    static void expect_no_errors(const GhostErrors& errors)
    {
        EXPECT_EQ(errors.first_layer, 0) << "first ghost layer";
        EXPECT_EQ(errors.normal_layers, 0) << "outer normal ghost layers";
        EXPECT_EQ(errors.transverse, 0) << "transverse ghosts";
    }

    static std::array<amrex::Orientation, 4> lateral_faces()
    {
        return {
            amrex::Orientation(0, amrex::Orientation::low),
            amrex::Orientation(0, amrex::Orientation::high),
            amrex::Orientation(1, amrex::Orientation::low),
            amrex::Orientation(1, amrex::Orientation::high)};
    }

    static amrex::Real outward(const amrex::Orientation ori)
    {
        return ori.isLow() ? -1.0_rt : 1.0_rt;
    }

    const int m_nx{16};
    const int m_ng{3};
    // dz = 0.5: cells 0-7 are liquid, cell 8 is half liquid, cells 9+ are gas
    const amrex::Real m_wlev{4.25_rt};
    const int m_k_mix{8};
    const amrex::Real m_h_liq{4.0_rt};
    const amrex::Real m_h_mix{0.25_rt};
    kynema_sgf::Field* m_velocity{nullptr};
    kynema_sgf::Field* m_vof{nullptr};
};

TEST_F(FlatherSetVelocityTest, interior_outflow_copies_unscaled_tangential)
{
    setup();
    for (const auto ori : lateral_faces()) {
        SCOPED_TRACE(::testing::Message() << "face " << int(ori));
        const amrex::Real s = outward(ori);
        const amrex::Real u_int = 1.0_rt;
        const amrex::Real u_ext = 1.2_rt;
        // Equal interior and boundary depths, so the Flather target is the
        // boundary transport; the interior scale is within the bounds
        const amrex::Real scale =
            ((u_ext * m_wlev) - (u_int * m_h_mix)) / (u_int * m_h_liq);
        ASSERT_GT(std::abs(scale - 1.0_rt), 0.1_rt);
        FlatherExpectation expect;
        expect.k_mix = m_k_mix;
        expect.un_liquid = s * u_int * scale;
        // Mixed cells take the unscaled interior normal velocity
        expect.un_mixed = s * u_int;
        // Tangential components come from the interior, without the scale
        expect.interior_tangential = true;
        expect_no_errors(run_face(ori, s * u_int, s * u_ext, expect));
    }
}

TEST_F(FlatherSetVelocityTest, prescribed_inflow_keeps_exterior_tangential)
{
    setup();
    for (const auto ori : lateral_faces()) {
        SCOPED_TRACE(::testing::Message() << "face " << int(ori));
        const amrex::Real s = outward(ori);
        // Exterior data flows into the domain; the interior flows out
        const amrex::Real u_ext = -s * 1.0_rt;
        FlatherExpectation expect;
        expect.k_mix = m_k_mix;
        expect.un_liquid = u_ext;
        expect.un_mixed = u_ext;
        expect.interior_tangential = false;
        expect_no_errors(run_face(ori, s * 1.0_rt, u_ext, expect));
    }
}

TEST_F(FlatherSetVelocityTest, unbounded_scale_keeps_exterior_tangential)
{
    setup();
    for (const auto ori : lateral_faces()) {
        SCOPED_TRACE(::testing::Message() << "face " << int(ori));
        const amrex::Real s = outward(ori);
        const amrex::Real u_int = 1.0_rt;
        const amrex::Real u_ext = 3.0_rt;
        // The interior scale exceeds the maximum (2), so the exterior profile
        // is used for the outflow
        ASSERT_GT(
            ((u_ext * m_wlev) - (u_int * m_h_mix)) / (u_int * m_h_liq), 2.0_rt);
        FlatherExpectation expect;
        expect.k_mix = m_k_mix;
        expect.un_liquid = s * u_ext;
        expect.un_mixed = s * u_ext;
        expect.interior_tangential = false;
        expect_no_errors(run_face(ori, s * u_int, s * u_ext, expect));
    }
}

TEST_F(FlatherSetVelocityTest, no_interior_outflow_keeps_exterior_tangential)
{
    setup();
    for (const auto ori : lateral_faces()) {
        SCOPED_TRACE(::testing::Message() << "face " << int(ori));
        const amrex::Real s = outward(ori);
        // The interior flows inward, so it has no outflow profile to scale;
        // the exterior profile is used for the outflow
        const amrex::Real u_ext = s * 1.0_rt;
        FlatherExpectation expect;
        expect.k_mix = m_k_mix;
        expect.un_liquid = u_ext;
        expect.un_mixed = u_ext;
        expect.interior_tangential = false;
        expect_no_errors(run_face(ori, -s * 0.5_rt, u_ext, expect));
    }
}

TEST_F(FlatherSetVelocityTest, damped_return_flow_keeps_column_flux)
{
    {
        amrex::ParmParse pp("Flather");
        pp.add("lateral_variation_factor", 1.0_rt);
        pp.add("return_flow_factor", 0.9_rt);
    }
    setup();
    for (const auto ori : lateral_faces()) {
        SCOPED_TRACE(::testing::Message() << "face " << int(ori));
        const amrex::Real s = outward(ori);
        // The interior flows inward everywhere, so there is no lateral
        // variation and the exterior flux must be recovered. That only happens
        // if the column sums use the same damped velocity as the cells.
        const amrex::Real u_ext = s * 1.0_rt;
        FlatherExpectation expect;
        expect.k_mix = m_k_mix;
        expect.un_liquid = u_ext;
        expect.un_mixed = u_ext;
        expect.interior_tangential = true;
        expect_no_errors(run_face(ori, -s * 0.5_rt, u_ext, expect));
    }
}

TEST_F(FlatherSetVelocityTest, damp_return_flow)
{
    using kynema_sgf::damp_return_flow;
    constexpr amrex::Real tol =
        std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt;
    // Outgoing flow is untouched on both sides
    EXPECT_EQ(damp_return_flow(2.0_rt, false, 0.5_rt), 2.0_rt);
    EXPECT_EQ(damp_return_flow(-2.0_rt, true, 0.5_rt), -2.0_rt);
    // Returning flow keeps the given fraction
    EXPECT_NEAR(damp_return_flow(-2.0_rt, false, 0.5_rt), -1.0_rt, tol);
    EXPECT_NEAR(damp_return_flow(2.0_rt, true, 0.5_rt), 1.0_rt, tol);
}

} // namespace kynema_sgf_tests