#include "ks_test_utils/MeshTest.H"
#include "src/utilities/tagging/FieldRefinement.H"

#include "AMReX_ParReduce.H"
#include "AMReX_REAL.H"
#include "AMReX_TagBox.H"

using namespace amrex::literals;

namespace kynema_sgf_tests {

namespace {

constexpr amrex::Real grad_error{0.5_rt};

// Solid block of the 16^3 mesh, cells 4 to 11 in each direction: 1 inside
// the block, 0 outside
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
block_value(const int i, const int j, const int k)
{
    const bool inside =
        (i >= 4) && (i <= 11) && (j >= 4) && (j <= 11) && (k >= 4) && (k <= 11);
    return inside ? 1.0_rt : 0.0_rt;
}

// Block values in the valid cells. The ghost cells keep -1: if the tagging
// used them as they are, it would tag every cell next to a box boundary.
void init_block(kynema_sgf::Field& fld)
{
    auto& mfab = fld(0);
    mfab.setVal(-1.0_rt);
    const auto& farrs = mfab.arrays();
    amrex::ParallelFor(
        mfab, [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) noexcept {
            farrs[nbx](i, j, k) = block_value(i, j, k);
        });
    amrex::Gpu::streamSynchronize();
}

// Number of tagged cells, and number of cells whose tag differs from the
// grad_error rule applied to the exact block values (a jump of grad_error or
// more to a face neighbour)
amrex::GpuTuple<int, int> count_tags(const amrex::TagBoxArray& tags)
{
    const auto& tarrs = tags.const_arrays();
    auto counts = amrex::ParReduce(
        amrex::TypeList<amrex::ReduceOpSum, amrex::ReduceOpSum>{},
        amrex::TypeList<int, int>{}, tags, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE(int nbx, int i, int j, int k) noexcept
            -> amrex::GpuTuple<int, int> {
            const amrex::Real f = block_value(i, j, k);
            amrex::Real jump = 0.0_rt;
            for (int s = -1; s <= 1; s += 2) {
                jump = amrex::max(
                    jump, std::abs(block_value(i + s, j, k) - f),
                    std::abs(block_value(i, j + s, k) - f),
                    std::abs(block_value(i, j, k + s) - f));
            }
            const bool expected = (jump >= grad_error);
            const bool tagged = (tarrs[nbx](i, j, k) == amrex::TagBox::SET);
            return {
                static_cast<int>(tagged), static_cast<int>(expected != tagged)};
        });
    int ntagged = amrex::get<0>(counts);
    int nwrong = amrex::get<1>(counts);
    amrex::ParallelDescriptor::ReduceIntSum(ntagged);
    amrex::ParallelDescriptor::ReduceIntSum(nwrong);
    return {ntagged, nwrong};
}

} // namespace

class FieldRefinementTest : public MeshTest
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
                amrex::Vector<amrex::Real>{{1.0_rt, 1.0_rt, 1.0_rt}});
        }
        {
            amrex::ParmParse pp("tagging.block");
            pp.add("field_name", std::string("block"));
            pp.addarr("grad_error", amrex::Vector<amrex::Real>{grad_error});
        }
    }

    // Tag level 0 with FieldRefinement grad_error on the block field and
    // check the tags against the exact block values
    void check_grad_error_tags(kynema_sgf::Field& fld)
    {
        // At least eight boxes: the block crosses box boundaries, where the
        // gradient needs ghost cells from the neighbouring box
        ASSERT_GE(mesh().boxArray(0).size(), 8);
        init_block(fld);

        kynema_sgf::FieldRefinement refine(sim());
        refine.initialize("tagging.block");
        amrex::TagBoxArray tags(mesh().boxArray(0), mesh().DistributionMap(0));
        tags.setVal(amrex::TagBox::CLEAR);
        refine(0, tags, time().current_time(), 0);

        // Cells on the block surface (8^3 - 6^3 = 296) and the fluid cells
        // that share a face with it (6 faces x 8 x 8 = 384); none inside
        const auto counts = count_tags(tags);
        EXPECT_EQ(amrex::get<0>(counts), 680);
        EXPECT_EQ(amrex::get<1>(counts), 0);

        // The valid values are not changed by the tagging
        const amrex::Real valid_sum = fld(0).sum(0);
        EXPECT_NEAR(valid_sum, 512.0_rt, 1.0e-12_rt);
    }
};

// A field without a fill operator: grad_error used to call Field::fillpatch
// on it, which fills no ghost cells for such a field
TEST_F(FieldRefinementTest, grad_error_field_without_fill_operator)
{
    initialize_mesh();
    auto& fld = sim().repo().declare_field("block", 1, 1, 1);
    ASSERT_FALSE(fld.has_fillpatch_op());
    check_grad_error_tags(fld);
}

// A field with a fill operator takes the fillpatch path, with the same tags
TEST_F(FieldRefinementTest, grad_error_field_with_fill_operator)
{
    initialize_mesh();
    auto& fld = sim().repo().declare_field("block", 1, 1, 1);
    fld.set_default_fillpatch_bc(time());
    ASSERT_TRUE(fld.has_fillpatch_op());
    check_grad_error_tags(fld);
}

} // namespace kynema_sgf_tests
