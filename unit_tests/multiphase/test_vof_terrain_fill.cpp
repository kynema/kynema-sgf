#include "ks_test_utils/MeshTest.H"
#include "ks_test_utils/iter_tools.H"
#include "ks_test_utils/test_utils.H"
#include "src/equation_systems/SchemeTraits.H"
#include "src/equation_systems/vof/vof.H"
#include "src/equation_systems/vof/vof_ops.H"
#include "src/utilities/tagging/CartBoxRefinement.H"
#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace kynema_sgf_tests {
namespace {

//! 4 x 4 blanked column block within a uniform vof field
void init_blanked_block(
    kynema_sgf::Field& vof,
    kynema_sgf::IntField& blanking,
    const amrex::Real vof_fluid)
{
    run_algorithm(vof, [&](const int lev, const amrex::MFIter& mfi) {
        const auto& bx = mfi.validbox();
        const auto& vof_arr = vof(lev).array(mfi);
        const auto& blank_arr = blanking(lev).array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
            const bool in_terrain =
                (i >= 2) && (i <= 5) && (j >= 2) && (j <= 5);
            blank_arr(i, j, k) = in_terrain ? 1 : 0;
            vof_arr(i, j, k) = in_terrain ? 0.0_rt : vof_fluid;
        });
    });
    vof.fillpatch(0.0_rt);
}

//! Single blanked plane at i = 4, with a vof field that varies in x and z
void init_blanked_plane(kynema_sgf::Field& vof, kynema_sgf::IntField& blanking)
{
    run_algorithm(vof, [&](const int lev, const amrex::MFIter& mfi) {
        const auto& bx = mfi.validbox();
        const auto& vof_arr = vof(lev).array(mfi);
        const auto& blank_arr = blanking(lev).array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
            const bool in_terrain = (i == 4);
            blank_arr(i, j, k) = in_terrain ? 1 : 0;
            vof_arr(i, j, k) =
                in_terrain ? 0.0_rt : (0.1_rt * i) + (0.01_rt * k);
        });
    });
    vof.fillpatch(0.0_rt);
}

void init_diagonal_case(kynema_sgf::Field& vof, kynema_sgf::IntField& blanking)
{
    run_algorithm(vof, [&](const int lev, const amrex::MFIter& mfi) {
        const auto& bx = mfi.validbox();
        const auto& vof_arr = vof(lev).array(mfi);
        const auto& blank_arr = blanking(lev).array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
            const bool is_center = (i == 4) && (j == 4);
            const bool is_cardinal = ((i == 4) && (j == 3 || j == 5)) ||
                                     ((j == 4) && (i == 3 || i == 5));
            const bool is_diagonal = (i == 3 || i == 5) && (j == 3 || j == 5);
            blank_arr(i, j, k) = (is_center || is_cardinal) ? 1 : 0;
            vof_arr(i, j, k) =
                is_diagonal ? ((0.1_rt * i) + (0.01_rt * j)) : 0.0_rt;
        });
    });
    vof.fillpatch(0.0_rt);
}

void init_boundary_source_case(
    kynema_sgf::Field& vof, kynema_sgf::IntField& blanking)
{
    run_algorithm(vof, [&](const int lev, const amrex::MFIter& mfi) {
        const auto& bx = mfi.validbox();
        const auto& vof_arr = vof(lev).array(mfi);
        const auto& blank_arr = blanking(lev).array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
            const bool is_target = (i == 1) && (j == 4);
            const bool is_boundary = (i == 0) || (i == 7);
            blank_arr(i, j, k) = is_target ? 1 : 0;
            vof_arr(i, j, k) = is_boundary ? 1.0_rt : 0.2_rt;
        });
    });
    vof.fillpatch(0.0_rt);
}

void get_error_uniform(
    kynema_sgf::ScratchField& err_fld,
    kynema_sgf::Field& vof,
    const amrex::Real vof_fluid)
{
    run_algorithm(vof, [&](const int lev, const amrex::MFIter& mfi) {
        const auto& bx = mfi.validbox();
        const auto& err_arr = err_fld(lev).array(mfi);
        const auto& vof_arr = vof(lev).const_array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
            err_arr(i, j, k) = amrex::Math::abs(vof_arr(i, j, k) - vof_fluid);
        });
    });
}

void get_error_blanked_plane(
    kynema_sgf::ScratchField& err_fld, kynema_sgf::Field& vof)
{
    run_algorithm(vof, [&](const int lev, const amrex::MFIter& mfi) {
        const auto& bx = mfi.validbox();
        const auto& err_arr = err_fld(lev).array(mfi);
        const auto& vof_arr = vof(lev).const_array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
            // Average of the i = 3 and i = 5 neighbors within the same plane
            const amrex::Real expected = (i == 4)
                                             ? (0.4_rt + (0.01_rt * k))
                                             : ((0.1_rt * i) + (0.01_rt * k));
            err_arr(i, j, k) = amrex::Math::abs(vof_arr(i, j, k) - expected);
        });
    });
}

void get_error_diagonal_case(
    kynema_sgf::ScratchField& err_fld, kynema_sgf::Field& vof)
{
    run_algorithm(vof, [&](const int lev, const amrex::MFIter& mfi) {
        const auto& bx = mfi.validbox();
        const auto& err_arr = err_fld(lev).array(mfi);
        const auto& vof_arr = vof(lev).const_array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
            const bool is_center = (i == 4) && (j == 4);
            const bool is_diagonal = (i == 3 || i == 5) && (j == 3 || j == 5);
            const amrex::Real expected =
                is_center     ? ((0.1_rt * 4.0_rt) + (0.01_rt * 4.0_rt))
                : is_diagonal ? ((0.1_rt * i) + (0.01_rt * j))
                              : 0.0_rt;
            err_arr(i, j, k) =
                (is_center || is_diagonal)
                    ? amrex::Math::abs(vof_arr(i, j, k) - expected)
                    : 0.0_rt;
        });
    });
}

void get_error_boundary_source_case(
    kynema_sgf::ScratchField& err_fld, kynema_sgf::Field& vof)
{
    run_algorithm(vof, [&](const int lev, const amrex::MFIter& mfi) {
        const auto& bx = mfi.validbox();
        const auto& err_arr = err_fld(lev).array(mfi);
        const auto& vof_arr = vof(lev).const_array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
            const amrex::Real expected =
                ((i == 1) && (j == 4))
                    ? 0.5_rt
                    : (((i == 0) || (i == 7)) ? 1.0_rt : 0.2_rt);
            err_arr(i, j, k) = amrex::Math::abs(vof_arr(i, j, k) - expected);
        });
    });
}

class VOFTerrainFillTest : public MeshTest
{
protected:
    void populate_parameters() override
    {
        MeshTest::populate_parameters();

        {
            // Multiple boxes to exercise the ghost exchange between sweeps
            amrex::ParmParse pp("amr");
            pp.add("max_level", 0);
            pp.add("max_grid_size", 4);
        }
        {
            amrex::ParmParse pp("MultiPhase");
            pp.add("density_fluid1", 1000.0_rt);
            pp.add("density_fluid2", 1.0_rt);
        }
        {
            amrex::ParmParse pp("incflo");
            amrex::Vector<std::string> physics{"MultiPhase"};
            pp.addarr("physics", physics);
            pp.add("use_godunov", 1);
        }
    }

    void setup_sim()
    {
        initialize_mesh();

        auto& pde_mgr = sim().pde_manager();
        auto& mom_eqn = pde_mgr.register_icns();
        sim().create_turbulence_model();
        mom_eqn.initialize();

        // Registers the VOF equation and the associated fields
        sim().init_physics();

        sim().repo().declare_int_field("terrain_blank", 1, 1, 1);
    }

    kynema_sgf::pde::PDEFields& vof_fields()
    {
        return sim()
            .pde_manager()(
                kynema_sgf::pde::VOF::pde_name() + "-" +
                kynema_sgf::fvm::Godunov::scheme_name())
            .fields();
    }
};

//! Long domain in x with small boxes, so some terrain boxes are neither wet
//! nor next to a wet box
class VOFTerrainFillBoxTest : public VOFTerrainFillTest
{
protected:
    void populate_parameters() override
    {
        VOFTerrainFillTest::populate_parameters();
        {
            amrex::ParmParse pp("amr");
            amrex::Vector<int> ncell{{24, 8, 8}};
            pp.addarr("n_cell", ncell);
        }
        {
            amrex::ParmParse pp("geometry");
            amrex::Vector<amrex::Real> probhi{{24.0_rt, 8.0_rt, 8.0_rt}};
            pp.addarr("prob_hi", probhi);
        }
    }
};

//! Two levels, refined in a box given by its corners; the terrain is x > 4
class VOFTerrainFillAMRTest : public VOFTerrainFillTest
{
protected:
    void setup_sim_two_levels(const std::string& refine_box)
    {
        populate_parameters();
        {
            amrex::ParmParse pp("amr");
            pp.add("max_level", 1);
            pp.add("max_grid_size", 4);
            pp.add("blocking_factor", 2);
            pp.add("n_error_buf", 0);
        }
        std::stringstream ss;
        ss << "1 // Number of levels" << '\n';
        ss << "1 // Number of boxes at this level" << '\n';
        ss << refine_box << '\n';

        create_mesh_instance<RefineMesh>();
        auto box_refine =
            std::make_unique<kynema_sgf::CartBoxRefinement>(sim());
        box_refine->read_inputs(mesh(), ss);
        mesh<RefineMesh>()->refine_criteria_vec().push_back(
            std::move(box_refine));

        setup_sim();
    }
};

constexpr amrex::Real tol =
    std::numeric_limits<amrex::Real>::epsilon() * 1.0e2_rt;

//! Fluid for i < 4, terrain for i >= 4; liquid below k_interface, gas above,
//! and an interface plane whose vof varies in y, so the cell-by-cell fill
//! would vary in y across the terrain
void init_box_fill_case(
    kynema_sgf::Field& vof,
    kynema_sgf::IntField& blanking,
    const int k_interface,
    const amrex::Real vof_terrain)
{
    run_algorithm(vof, [&](const int lev, const amrex::MFIter& mfi) {
        const auto& bx = mfi.validbox();
        const auto& vof_arr = vof(lev).array(mfi);
        const auto& blank_arr = blanking(lev).array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
            const bool in_terrain = (i >= 4);
            blank_arr(i, j, k) = in_terrain ? 1 : 0;
            const amrex::Real v = (k < k_interface) ? 1.0_rt
                                  : (k == k_interface)
                                      ? (0.3_rt + (0.05_rt * j))
                                      : 0.0_rt;
            vof_arr(i, j, k) = in_terrain ? vof_terrain : v;
        });
    });
    vof.fillpatch(0.0_rt);
}

//! Error in the interface plane of the box-fill case:
//! - every terrain cell is assigned a value within the range of the donors;
//! - cells next to the fluid (i = 4) take the average of their three fluid
//!   neighbors, as without box fill (interior j only, away from the periodic
//!   wrap of the y-varying donors);
//! - in boxes that are neither wet nor next to a wet box (8 <= i < 20),
//!   every cell of the box has the same value.
void get_error_box_fill_case(
    kynema_sgf::ScratchField& err_fld,
    kynema_sgf::Field& vof,
    const int k_interface,
    const int box_size)
{
    run_algorithm(vof, [&](const int lev, const amrex::MFIter& mfi) {
        const auto& bx = mfi.validbox();
        const auto& err_arr = err_fld(lev).array(mfi);
        const auto& vof_arr = vof(lev).const_array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
            amrex::Real err = 0.0_rt;
            if (k == k_interface && i >= 4) {
                const amrex::Real val = vof_arr(i, j, k);
                if (val < 0.3_rt || val > 0.65_rt) {
                    err = 1.0_rt;
                } else if (i == 4 && j >= 1 && j <= 6) {
                    err = amrex::Math::abs(val - (0.3_rt + (0.05_rt * j)));
                } else if (i >= 8 && i < 20) {
                    const amrex::Real corner =
                        vof_arr(i - (i % box_size), j - (j % box_size), k);
                    err = amrex::Math::abs(val - corner);
                }
            }
            err_arr(i, j, k) = err;
        });
    });
}

//! Set every blanked cell to a given vof value
void set_blanked_vof(
    kynema_sgf::Field& vof,
    kynema_sgf::IntField& blanking,
    const amrex::Real val)
{
    run_algorithm(vof, [&](const int lev, const amrex::MFIter& mfi) {
        const auto& vof_arr = vof(lev).array(mfi);
        const auto& blank_arr = blanking(lev).const_array(mfi);
        amrex::ParallelFor(
            mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) {
                if (blank_arr(i, j, k) == 1) {
                    vof_arr(i, j, k) = val;
                }
            });
    });
}

//! Terrain where x > 4 (ghost cells included); fluid vof differs by level
void init_two_level_terrain(
    const amrex::AmrCore& mesh,
    kynema_sgf::Field& vof,
    kynema_sgf::IntField& blanking,
    const amrex::Real vof_fine,
    const amrex::Real vof_coarse)
{
    for (int lev = 0; lev <= mesh.finestLevel(); ++lev) {
        const auto problo = mesh.Geom(lev).ProbLoArray();
        const auto dx = mesh.Geom(lev).CellSizeArray();
        const amrex::Real fluid_val = (lev == 1) ? vof_fine : vof_coarse;
        const auto blank_arrs = blanking(lev).arrays();
        amrex::ParallelFor(
            blanking(lev), blanking(lev).nGrowVect(),
            [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                blank_arrs[nbx](i, j, k) =
                    (problo[0] + ((i + 0.5_rt) * dx[0])) > 4.0_rt ? 1 : 0;
            });
        const auto vof_arrs = vof(lev).arrays();
        amrex::ParallelFor(
            vof(lev), [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) {
                vof_arrs[nbx](i, j, k) =
                    (problo[0] + ((i + 0.5_rt) * dx[0])) > 4.0_rt ? 0.0_rt
                                                                  : fluid_val;
            });
    }
    amrex::Gpu::streamSynchronize();
    vof.fillpatch(0.0_rt);
}

//! Coarse cells (level 0) that differ from the expected value: terrain cells
//! covered by the fine level hold the fine value, all others the coarse value
int count_coarse_mismatch(
    const amrex::AmrCore& mesh,
    kynema_sgf::Field& vof,
    const amrex::Real vof_fine,
    const amrex::Real vof_coarse,
    const amrex::Real atol)
{
    const auto problo = mesh.Geom(0).ProbLoArray();
    const auto dx = mesh.Geom(0).CellSizeArray();
    const auto vof_arrs = vof(0).const_arrays();
    // 1 = covered by the fine level
    const auto covered_mask = amrex::makeFineMask(
        mesh.boxArray(0), mesh.DistributionMap(0), mesh.boxArray(1),
        mesh.refRatio(0), 0, 1);
    const auto cov_arrs = covered_mask.const_arrays();
    int nbad = amrex::ParReduce(
        amrex::TypeList<amrex::ReduceOpSum>{}, amrex::TypeList<int>{}, vof(0),
        amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE(
            int nbx, int i, int j, int k) -> amrex::GpuTuple<int> {
            const bool terrain = (problo[0] + ((i + 0.5_rt) * dx[0])) > 4.0_rt;
            const bool covered = cov_arrs[nbx](i, j, k) == 1;
            const amrex::Real expected =
                (terrain && covered) ? vof_fine : vof_coarse;
            const bool bad =
                amrex::Math::abs(vof_arrs[nbx](i, j, k) - expected) > atol;
            return {bad ? 1 : 0};
        });
    amrex::ParallelDescriptor::ReduceIntSum(nbad);
    return nbad;
}

//! Liquid below k_interface with a submerged deficit cell, interface cell at
//! k_interface, gas above with a wisp of liquid at k_wisp; terrain block in
//! the middle holds vof_terrain
void init_clipped_donor_case(
    kynema_sgf::Field& vof,
    kynema_sgf::IntField& blanking,
    const amrex::Real vof_interface,
    const amrex::Real vof_deficit,
    const amrex::Real vof_wisp,
    const amrex::Real vof_terrain,
    const int k_interface,
    const int k_wisp)
{
    run_algorithm(vof, [&](const int lev, const amrex::MFIter& mfi) {
        const auto& bx = mfi.validbox();
        const auto& vof_arr = vof(lev).array(mfi);
        const auto& blank_arr = blanking(lev).array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
            const bool in_terrain =
                (i >= 2) && (i <= 5) && (j >= 2) && (j <= 5);
            blank_arr(i, j, k) = in_terrain ? 1 : 0;
            amrex::Real v = (k < k_interface)    ? 1.0_rt
                            : (k == k_interface) ? vof_interface
                            : (k == k_wisp)      ? vof_wisp
                                                 : 0.0_rt;
            if (i == 1 && j == 3 && k == 1) {
                v = vof_deficit;
            }
            vof_arr(i, j, k) = in_terrain ? vof_terrain : v;
        });
    });
    vof.fillpatch(0.0_rt);
}

//! Error in the blanked cells: submerged layers are filled with 1 (the
//! deficit cell donates 1), the interface layer keeps its value, the wisp is
//! dropped; layers k = 0 and k = k_top are left out
void get_error_clipped_donor_case(
    kynema_sgf::ScratchField& err_fld,
    kynema_sgf::Field& vof,
    kynema_sgf::IntField& blanking,
    const amrex::Real vof_interface,
    const int k_interface,
    const int k_top)
{
    run_algorithm(vof, [&](const int lev, const amrex::MFIter& mfi) {
        const auto& bx = mfi.validbox();
        const auto& err_arr = err_fld(lev).array(mfi);
        const auto& vof_arr = vof(lev).const_array(mfi);
        const auto& blank_arr = blanking(lev).const_array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
            const amrex::Real expected = (k < k_interface)    ? 1.0_rt
                                         : (k == k_interface) ? vof_interface
                                                              : 0.0_rt;
            err_arr(i, j, k) =
                (blank_arr(i, j, k) == 1 && k != k_top && k != 0)
                    ? amrex::Math::abs(vof_arr(i, j, k) - expected)
                    : 0.0_rt;
        });
    });
}

} // namespace

//! Blanked cells several layers deep must all recover a uniform vof value
TEST_F(VOFTerrainFillTest, uniform_vof_block)
{
    setup_sim();

    auto& repo = sim().repo();
    auto& vof = repo.get_field("vof");
    auto& blanking = repo.get_int_field("terrain_blank");
    constexpr amrex::Real vof_fluid = 0.7_rt;

    // The innermost blanked cells have no unblanked lateral neighbors and are
    // only reached by successive sweeps
    init_blanked_block(vof, blanking, vof_fluid);

    kynema_sgf::pde::PostSolveOp<kynema_sgf::pde::VOF> post_solve(
        sim(), vof_fields());
    post_solve.extrapolate_vof_into_terrain();

    auto error_ptr = repo.create_scratch_field(1, 0);
    auto& error_fld = *error_ptr;
    get_error_uniform(error_fld, vof, vof_fluid);

    EXPECT_NEAR(error_fld(0).max(0), 0.0_rt, tol);
}

//! Planes whose donors are all 0 or all 1 are set directly, without sweeps
TEST_F(VOFTerrainFillTest, uniform_planes_set_directly)
{
    setup_sim();

    auto& repo = sim().repo();
    auto& vof = repo.get_field("vof");
    auto& blanking = repo.get_int_field("terrain_blank");
    kynema_sgf::pde::PostSolveOp<kynema_sgf::pde::VOF> post_solve(
        sim(), vof_fields());
    auto error_ptr = repo.create_scratch_field(1, 0);
    auto& error_fld = *error_ptr;

    for (const amrex::Real vof_fluid : {1.0_rt, 0.0_rt}) {
        init_blanked_block(vof, blanking, vof_fluid);
        if (vof_fluid < 0.5_rt) {
            // Start the terrain away from the expected value
            set_blanked_vof(vof, blanking, 0.5_rt);
        }
        post_solve.extrapolate_vof_into_terrain();
        get_error_uniform(error_fld, vof, vof_fluid);
        EXPECT_NEAR(error_fld(0).max(0), 0.0_rt, tol);
    }
}

//! Blanked cells average their lateral neighbors only, not their z neighbors
TEST_F(VOFTerrainFillTest, lateral_average_only)
{
    setup_sim();

    auto& repo = sim().repo();
    auto& vof = repo.get_field("vof");
    auto& blanking = repo.get_int_field("terrain_blank");

    init_blanked_plane(vof, blanking);

    kynema_sgf::pde::PostSolveOp<kynema_sgf::pde::VOF> post_solve(
        sim(), vof_fields());
    post_solve.extrapolate_vof_into_terrain();

    auto error_ptr = repo.create_scratch_field(1, 0);
    auto& error_fld = *error_ptr;
    get_error_blanked_plane(error_fld, vof);

    EXPECT_NEAR(error_fld(0).max(0), 0.0_rt, tol);
}

TEST_F(VOFTerrainFillTest, lateral_diagonal_average)
{
    setup_sim();

    auto& repo = sim().repo();
    auto& vof = repo.get_field("vof");
    auto& blanking = repo.get_int_field("terrain_blank");

    init_diagonal_case(vof, blanking);

    kynema_sgf::pde::PostSolveOp<kynema_sgf::pde::VOF> post_solve(
        sim(), vof_fields());
    post_solve.extrapolate_vof_into_terrain();

    auto error_ptr = repo.create_scratch_field(1, 0);
    auto& error_fld = *error_ptr;
    get_error_diagonal_case(error_fld, vof);

    EXPECT_NEAR(error_fld(0).max(0), 0.0_rt, tol);
}

TEST_F(VOFTerrainFillTest, includes_valid_domain_boundary_sources)
{
    setup_sim();

    auto& repo = sim().repo();
    auto& vof = repo.get_field("vof");
    auto& blanking = repo.get_int_field("terrain_blank");

    init_boundary_source_case(vof, blanking);

    kynema_sgf::pde::PostSolveOp<kynema_sgf::pde::VOF> post_solve(
        sim(), vof_fields());
    post_solve.extrapolate_vof_into_terrain();

    auto error_ptr = repo.create_scratch_field(1, 0);
    auto& error_fld = *error_ptr;
    get_error_boundary_source_case(error_fld, vof);

    EXPECT_NEAR(error_fld(0).max(0), 0.0_rt, tol);
}

//! Cells that cannot be reached from any unblanked cell are left alone
TEST_F(VOFTerrainFillTest, fully_blanked_domain)
{
    setup_sim();

    auto& repo = sim().repo();
    auto& vof = repo.get_field("vof");
    auto& blanking = repo.get_int_field("terrain_blank");
    constexpr amrex::Real vof_init = 0.25_rt;

    blanking.setVal(1);
    vof.setVal(vof_init);

    kynema_sgf::pde::PostSolveOp<kynema_sgf::pde::VOF> post_solve(
        sim(), vof_fields());
    post_solve.extrapolate_vof_into_terrain();

    EXPECT_NEAR(vof(0).max(0), vof_init, tol);
    EXPECT_NEAR(vof(0).min(0), vof_init, tol);
}

//! Covered coarse terrain takes the average of the fine level; covered coarse
//! fluid and uncovered coarse cells keep coarse-level values
TEST_F(VOFTerrainFillAMRTest, covered_coarse_terrain_averaged_down)
{
    // Fine level covers y < 4, both fluid and terrain
    setup_sim_two_levels("0.0 0.0 0.0 8.0 3.9 8.0");
    ASSERT_EQ(mesh().finestLevel(), 1);
    constexpr amrex::Real vof_fine = 0.6_rt;
    constexpr amrex::Real vof_coarse = 0.1_rt;
    auto& vof = sim().repo().get_field("vof");
    auto& blanking = sim().repo().get_int_field("terrain_blank");
    init_two_level_terrain(mesh(), vof, blanking, vof_fine, vof_coarse);

    kynema_sgf::pde::PostSolveOp<kynema_sgf::pde::VOF> post_solve(
        sim(), vof_fields());
    post_solve.extrapolate_vof_into_terrain();

    // Fine level: fluid and filled terrain hold the fine value
    EXPECT_NEAR(vof(1).min(0), vof_fine, tol);
    EXPECT_NEAR(vof(1).max(0), vof_fine, tol);

    EXPECT_EQ(count_coarse_mismatch(mesh(), vof, vof_fine, vof_coarse, tol), 0);
}

//! Fluid cells beneath a (nearly) full cell donate 1 and fluid cells above
//! a (nearly) empty cell donate 0, so only the free surface value spreads
TEST_F(VOFTerrainFillTest, submerged_and_gas_donors_clipped)
{
    setup_sim();

    auto& repo = sim().repo();
    auto& vof = repo.get_field("vof");
    auto& blanking = repo.get_int_field("terrain_blank");
    constexpr amrex::Real vof_interface = 0.4_rt;
    constexpr amrex::Real vof_deficit = 0.97_rt;
    constexpr amrex::Real vof_wisp = 0.005_rt;
    constexpr amrex::Real vof_terrain = 0.25_rt;
    constexpr int k_interface = 3;
    constexpr int k_wisp = 5;

    // Liquid below k = 3 with a submerged deficit cell, interface cell at
    // k = 3, gas above with a wisp of liquid at k = 5
    init_clipped_donor_case(
        vof, blanking, vof_interface, vof_deficit, vof_wisp, vof_terrain,
        k_interface, k_wisp);
    blanking(0).FillBoundary(mesh().Geom(0).periodicity());

    kynema_sgf::pde::PostSolveOp<kynema_sgf::pde::VOF> post_solve(
        sim(), vof_fields());
    post_solve.extrapolate_vof_into_terrain();

    // The mesh is periodic: the top layer sees the bottom (liquid) layer
    // above it and the bottom layer sees the top (gas) layer below it, so
    // both are left out of the check
    const int k_top = mesh().Geom(0).Domain().bigEnd(2);
    auto error_ptr = repo.create_scratch_field(1, 0);
    auto& error_fld = *error_ptr;
    get_error_clipped_donor_case(
        error_fld, vof, blanking, vof_interface, k_interface, k_top);

    EXPECT_NEAR(error_fld(0).max(0), 0.0_rt, tol);
}

//! In a swept plane, terrain boxes away from the fluid are filled as a whole,
//! while cells next to the fluid keep the cell-by-cell values
TEST_F(VOFTerrainFillBoxTest, box_fill_away_from_fluid)
{
    setup_sim();
    ASSERT_EQ(mesh().boxArray(0).size(), 24);

    auto& repo = sim().repo();
    auto& vof = repo.get_field("vof");
    auto& blanking = repo.get_int_field("terrain_blank");
    constexpr int k_interface = 3;
    constexpr int box_size = 4;
    init_box_fill_case(vof, blanking, k_interface, 0.25_rt);

    kynema_sgf::pde::PostSolveOp<kynema_sgf::pde::VOF> post_solve(
        sim(), vof_fields());
    post_solve.extrapolate_vof_into_terrain();

    auto error_ptr = repo.create_scratch_field(1, 0);
    auto& error_fld = *error_ptr;
    get_error_box_fill_case(error_fld, vof, k_interface, box_size);
    EXPECT_NEAR(error_fld(0).max(0), 0.0_rt, tol);
}

} // namespace kynema_sgf_tests
