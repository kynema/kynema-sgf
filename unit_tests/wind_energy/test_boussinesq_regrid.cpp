#include <fstream>
#include <limits>
#include <memory>
#include <sstream>
#include <string>

#include "abl_test_utils.H"
#include "ks_test_utils/test_utils.H"
#include "src/wind_energy/ABL.H"
#include "src/equation_systems/icns/icns.H"
#include "src/equation_systems/icns/source_terms/BoussinesqBuoyancy.H"
#include "src/equation_systems/icns/source_terms/ABLMeanBoussinesq.H"
#include "src/utilities/tagging/CartBoxRefinement.H"

#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace kynema_sgf_tests {

namespace {

// Replace the refinement criteria of the test mesh with one box, given in
// physical coordinates
void set_refinement_box(
    kynema_sgf::CFDSim& sim, RefineMesh& mesh, const std::string& box)
{
    std::stringstream ss;
    ss << "1 // Number of levels" << std::endl;
    ss << "1 // Number of boxes at this level" << std::endl;
    ss << box << std::endl;
    std::unique_ptr<kynema_sgf::CartBoxRefinement> box_refine(
        new kynema_sgf::CartBoxRefinement(sim));
    box_refine->read_inputs(mesh, ss);
    mesh.refine_criteria_vec().clear();
    mesh.refine_criteria_vec().push_back(std::move(box_refine));
}

void add_two_level_inputs()
{
    amrex::ParmParse pp("amr");
    pp.add("max_level", 1);
    pp.add("blocking_factor", 2);
    pp.add("max_grid_size", 16);
}

// The z component must equal `expected` in every cell of every level, and
// the other components must be zero
void check_uniform_source(
    const kynema_sgf::Field& src_term, const amrex::Real expected)
{
    constexpr amrex::Real tol =
        std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt;
    for (int i = 0; i < 2; ++i) {
        EXPECT_NEAR(utils::field_min(src_term, i), 0.0_rt, tol);
        EXPECT_NEAR(utils::field_max(src_term, i), 0.0_rt, tol);
    }
    EXPECT_NEAR(utils::field_min(src_term, 2), expected, tol);
    EXPECT_NEAR(utils::field_max(src_term, 2), expected, tol);
}

} // namespace

// The source terms are created once and survive a regrid, so what they
// allocate for the thermal expansion coefficient and the reference
// temperature has to follow the grids of each call. Level 1 moves and gets
// a different number of boxes here.
TEST_F(ABLMeshTest, boussinesq_after_regrid)
{
    constexpr amrex::Real temp = 310.0_rt;
    populate_parameters();
    add_two_level_inputs();
    create_mesh_instance<RefineMesh>();
    auto* rmesh = mesh<RefineMesh>();
    ASSERT_NE(rmesh, nullptr);
    set_refinement_box(sim(), *rmesh, "0 0 0 120 120 150");
    initialize_mesh();
    ASSERT_EQ(mesh().num_levels(), 2);

    auto& pde_mgr = sim().pde_manager();
    pde_mgr.register_icns();
    pde_mgr.register_transport_pde("Temperature");
    sim().create_transport_model();
    sim().init_physics();

    const kynema_sgf::pde::icns::BoussinesqBuoyancy bb(sim());
    auto& src_term = pde_mgr.icns().fields().src_term;
    auto& temperature =
        sim().repo().get_field("temperature", kynema_sgf::FieldState::Old);
    // f = beta * (T0 - T) * g, with T0 = 300 K and beta = 1 / T0
    const amrex::Real expected = -9.81_rt * (300.0_rt - temp) / 300.0_rt;

    temperature.setVal(temp);
    src_term.setVal(0.0_rt);
    for (int lev = 0; lev < mesh().num_levels(); ++lev) {
        bb(lev, kynema_sgf::FieldState::Old, src_term(lev));
    }
    check_uniform_source(src_term, expected);

    const auto old_grids = mesh().boxArray(1);
    set_refinement_box(sim(), *rmesh, "0 0 300 120 120 900");
    rmesh->regrid(0, 0.0_rt);
    ASSERT_EQ(mesh().num_levels(), 2);
    ASSERT_NE(mesh().boxArray(1), old_grids);
    ASSERT_GT(mesh().boxArray(1).size(), old_grids.size());

    temperature.setVal(temp);
    src_term.setVal(0.0_rt);
    for (int lev = 0; lev < mesh().num_levels(); ++lev) {
        bb(lev, kynema_sgf::FieldState::Old, src_term(lev));
    }
    check_uniform_source(src_term, expected);
}

TEST_F(ABLMeshTest, abl_mean_boussinesq_after_regrid)
{
    constexpr amrex::Real temp = 305.0_rt;
    const std::string profile_file{"abl_mean_boussinesq_regrid_profile.txt"};
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::ofstream os(profile_file);
        os << "2\n0.0 " << temp << "\n2000.0 " << temp << "\n";
    }
    amrex::ParallelDescriptor::Barrier();

    populate_parameters();
    add_two_level_inputs();
    amrex::ParmParse("ABLMeanBoussinesq")
        .add("temperature_profile_filename", profile_file);
    create_mesh_instance<RefineMesh>();
    auto* rmesh = mesh<RefineMesh>();
    ASSERT_NE(rmesh, nullptr);
    set_refinement_box(sim(), *rmesh, "0 0 0 120 120 150");
    initialize_mesh();
    ASSERT_EQ(mesh().num_levels(), 2);

    auto& pde_mgr = sim().pde_manager();
    pde_mgr.register_icns();
    pde_mgr.register_transport_pde("Temperature");
    sim().create_transport_model();
    sim().init_physics();

    const kynema_sgf::pde::icns::ABLMeanBoussinesq mb(sim());
    auto& src_term = pde_mgr.icns().fields().src_term;
    // f = beta * (T_profile - T0) * g, with T0 = 300 K and beta = 1 / T0
    const amrex::Real expected = -9.81_rt * (temp - 300.0_rt) / 300.0_rt;

    src_term.setVal(0.0_rt);
    for (int lev = 0; lev < mesh().num_levels(); ++lev) {
        mb(lev, kynema_sgf::FieldState::Old, src_term(lev));
    }
    check_uniform_source(src_term, expected);

    const auto old_grids = mesh().boxArray(1);
    set_refinement_box(sim(), *rmesh, "0 0 300 120 120 900");
    rmesh->regrid(0, 0.0_rt);
    ASSERT_EQ(mesh().num_levels(), 2);
    ASSERT_NE(mesh().boxArray(1), old_grids);
    ASSERT_GT(mesh().boxArray(1).size(), old_grids.size());

    src_term.setVal(0.0_rt);
    for (int lev = 0; lev < mesh().num_levels(); ++lev) {
        mb(lev, kynema_sgf::FieldState::Old, src_term(lev));
    }
    check_uniform_source(src_term, expected);
}

} // namespace kynema_sgf_tests
