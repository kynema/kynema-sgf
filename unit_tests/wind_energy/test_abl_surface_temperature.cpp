#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include "abl_test_utils.H"
#include "src/wind_energy/ABLWallFunction.H"
#include "src/wind_energy/MOData.H"
#include "src/utilities/FieldPlaneAveraging.H"
#include "AMReX_REAL.H"
#include "AMReX_ParmParse.H"
#include "AMReX_ParallelDescriptor.H"

using namespace amrex::literals;

namespace kynema_sgf_tests {

namespace {
void write_time_table(
    const std::string& fname,
    const std::string& header,
    const amrex::Vector<amrex::Real>& times,
    const amrex::Vector<amrex::Real>& values)
{
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::ofstream os(fname);
        os << header << '\n';
        for (amrex::Long n = 0; n < times.size(); ++n) {
            os << times[n] << '\t' << values[n] << '\n';
        }
    }
    amrex::ParallelDescriptor::Barrier();
}

void write_file(const std::string& fname, const std::string& contents)
{
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::ofstream os(fname);
        os << contents;
    }
    amrex::ParallelDescriptor::Barrier();
}
} // namespace

class ABLSurfaceTemperatureTest : public ABLMeshTest
{
protected:
    void populate_parameters() override
    {
        ABLMeshTest::populate_parameters();
        amrex::ParmParse pp("time");
        pp.add("fixed_dt", 2.5_rt);
    }

    // Uniform 8 m/s wind at 300 K
    void setup_fields()
    {
        initialize_mesh();
        auto& pde_mgr = sim().pde_manager();
        pde_mgr.register_icns();
        pde_mgr.register_transport_pde("Temperature");
        auto& velocity = sim().repo().get_field("velocity");
        velocity.setVal(0.0_rt);
        velocity.setVal(8.0_rt, 0, 1);
        sim().repo().get_field("temperature").setVal(300.0_rt);
    }

    // Move the simulation time to fixed_dt
    void advance_one_step()
    {
        auto& time = sim().time();
        time.new_timestep();
        time.set_current_cfl(0.0_rt, 0.0_rt, 0.0_rt);
        time.advance_time();
        time.new_timestep();
    }
};

TEST_F(ABLSurfaceTemperatureTest, heat_flux_timetable)
{
    constexpr amrex::Real tol =
        std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt;
    write_time_table(
        "abl_heat_flux_table.txt", "time\tflux", {0.0_rt, 10.0_rt},
        {0.05_rt, 0.15_rt});
    populate_parameters();
    {
        amrex::ParmParse pp("ABL");
        pp.add("surface_temp_flux_timetable", "abl_heat_flux_table.txt");
    }
    setup_fields();

    kynema_sgf::VelPlaneAveraging vpa(sim(), 2, -1);
    kynema_sgf::FieldPlaneAveraging tpa(
        sim().repo().get_field("temperature"), sim().time(), 2, -1);
    vpa();
    tpa();

    kynema_sgf::ABLWallFunction wall_func(sim());
    wall_func.init_log_law_height(0);
    EXPECT_EQ(
        wall_func.mo().alg_type, kynema_sgf::MOData::ThetaCalcType::HEAT_FLUX);

    wall_func.update_umean(vpa, tpa);
    EXPECT_NEAR(wall_func.mo().surf_temp_flux, 0.05_rt, tol);

    advance_one_step();
    EXPECT_NEAR(sim().time().current_time(), 2.5_rt, tol);
    wall_func.update_umean(vpa, tpa);
    EXPECT_NEAR(wall_func.mo().surf_temp_flux, 0.075_rt, tol);
    // Unstable surface layer: the surface is warmer than the air
    EXPECT_GT(wall_func.mo().surf_temp, 300.0_rt);
}

TEST_F(ABLSurfaceTemperatureTest, heat_flux_timetable_header_only)
{
    write_time_table("abl_header_only.txt", "time\tflux", {}, {});
    populate_parameters();
    {
        amrex::ParmParse pp("ABL");
        pp.add("surface_temp_flux_timetable", "abl_header_only.txt");
    }
    setup_fields();
    EXPECT_THROW(
        kynema_sgf::ABLWallFunction wall_func(sim()), std::runtime_error);
}

// The table cannot be combined with another surface temperature boundary
// condition
TEST_F(ABLSurfaceTemperatureTest, heat_flux_timetable_exclusive)
{
    write_time_table(
        "abl_heat_flux_exclusive.txt", "time\tflux", {0.0_rt, 10.0_rt},
        {0.05_rt, 0.15_rt});
    const amrex::Vector<std::string> other_keys{
        "surface_temp_flux", "surface_temp_rate"};
    populate_parameters();
    setup_fields();
    for (const auto& key : other_keys) {
        SCOPED_TRACE(key);
        amrex::ParmParse pp("ABL");
        pp.add("surface_temp_flux_timetable", "abl_heat_flux_exclusive.txt");
        pp.add(key, 0.05_rt);
        EXPECT_THROW(
            kynema_sgf::ABLWallFunction wall_func(sim()), std::runtime_error);
        pp.remove(key);
    }
}

TEST_F(ABLSurfaceTemperatureTest, heat_flux_timetable_excludes_temp_table)
{
    write_time_table(
        "abl_heat_flux_exclusive_2.txt", "time\tflux", {0.0_rt, 10.0_rt},
        {0.05_rt, 0.15_rt});
    write_time_table(
        "abl_surf_temp_exclusive.txt", "time\ttemperature", {0.0_rt, 10.0_rt},
        {300.0_rt, 301.0_rt});
    populate_parameters();
    setup_fields();
    amrex::ParmParse pp("ABL");
    pp.add("surface_temp_flux_timetable", "abl_heat_flux_exclusive_2.txt");
    pp.add("surface_temp_timetable", "abl_surf_temp_exclusive.txt");
    EXPECT_THROW(
        kynema_sgf::ABLWallFunction wall_func(sim()), std::runtime_error);
}

// Outside the range of the table the first or the last entry is held
TEST_F(ABLSurfaceTemperatureTest, heat_flux_timetable_holds_ends)
{
    constexpr amrex::Real tol =
        std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt;
    // The time is 0 and then 2.5 s
    write_time_table(
        "abl_heat_flux_ends.txt", "time\tflux", {1.0_rt, 2.0_rt},
        {0.05_rt, 0.15_rt});
    populate_parameters();
    {
        amrex::ParmParse pp("ABL");
        pp.add("surface_temp_flux_timetable", "abl_heat_flux_ends.txt");
    }
    setup_fields();

    kynema_sgf::VelPlaneAveraging vpa(sim(), 2, -1);
    kynema_sgf::FieldPlaneAveraging tpa(
        sim().repo().get_field("temperature"), sim().time(), 2, -1);
    vpa();
    tpa();

    kynema_sgf::ABLWallFunction wall_func(sim());
    wall_func.init_log_law_height(0);

    wall_func.update_umean(vpa, tpa);
    EXPECT_NEAR(wall_func.mo().surf_temp_flux, 0.05_rt, tol);

    advance_one_step();
    EXPECT_NEAR(sim().time().current_time(), 2.5_rt, tol);
    wall_func.update_umean(vpa, tpa);
    EXPECT_NEAR(wall_func.mo().surf_temp_flux, 0.15_rt, tol);
}

// A table with a malformed row, decreasing times or no header stops the run,
// for both time tables
TEST_F(ABLSurfaceTemperatureTest, timetable_rejects_bad_rows)
{
    const amrex::Vector<std::string> bad_tables{
        "time value\n0 .05\n2 x.1\n5 .2\n",
        "time value\n0 .05\n# noon\n2 .1\n5 .2\n",
        "time value\n0 .05\n2\n5 .2\n9 .3\n",
        "time value\n0 .05\n2 .1 7\n5 .2\n",
        "time value\n0 .05\n5 .2\n2 .1\n",
        "0 .05\n2 .1\n5 .2\n"};
    const amrex::Vector<std::string> keys{
        "surface_temp_flux_timetable", "surface_temp_timetable"};
    const std::string fname = "abl_bad_table.txt";
    populate_parameters();
    setup_fields();
    for (const auto& key : keys) {
        amrex::ParmParse pp("ABL");
        pp.add(key, fname);
        for (const auto& table : bad_tables) {
            SCOPED_TRACE(key + ": " + table);
            write_file(fname, table);
            EXPECT_THROW(
                kynema_sgf::ABLWallFunction wall_func(sim()),
                std::runtime_error);
        }
        pp.remove(key);
    }
}

// Blank lines, a missing final newline and equal times (a step change) are
// accepted
TEST_F(ABLSurfaceTemperatureTest, timetable_accepts_step_and_blank_lines)
{
    constexpr amrex::Real tol =
        std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt;
    write_file(
        "abl_step_table.txt",
        "time flux\n0 0.05\n\n2.5 0.05\r\n2.5 0.2\n  \n10 0.2");
    populate_parameters();
    {
        amrex::ParmParse pp("ABL");
        pp.add("surface_temp_flux_timetable", "abl_step_table.txt");
    }
    setup_fields();

    kynema_sgf::VelPlaneAveraging vpa(sim(), 2, -1);
    kynema_sgf::FieldPlaneAveraging tpa(
        sim().repo().get_field("temperature"), sim().time(), 2, -1);
    vpa();
    tpa();

    kynema_sgf::ABLWallFunction wall_func(sim());
    wall_func.init_log_law_height(0);
    wall_func.update_umean(vpa, tpa);
    EXPECT_NEAR(wall_func.mo().surf_temp_flux, 0.05_rt, tol);
}

// ABL::pre_advance_work calls update_umean and then, with ABLMesoForcingTemp,
// update_tflux with the flux of the mesoscale file. That flux applies only to
// a constant surface heat flux, not to the flux time table.

TEST_F(ABLSurfaceTemperatureTest, meso_tflux_keeps_heat_flux_timetable)
{
    constexpr amrex::Real tol =
        std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt;
    write_time_table(
        "abl_meso_flux_table.txt", "time\tflux", {0.0_rt, 10.0_rt},
        {0.05_rt, 0.15_rt});
    populate_parameters();
    {
        amrex::ParmParse pp("ABL");
        pp.add("surface_temp_flux_timetable", "abl_meso_flux_table.txt");
    }
    setup_fields();

    kynema_sgf::VelPlaneAveraging vpa(sim(), 2, -1);
    kynema_sgf::FieldPlaneAveraging tpa(
        sim().repo().get_field("temperature"), sim().time(), 2, -1);
    vpa();
    tpa();

    kynema_sgf::ABLWallFunction wall_func(sim());
    wall_func.init_log_law_height(0);
    const auto& mo = wall_func.mo();

    wall_func.update_umean(vpa, tpa);
    EXPECT_NEAR(mo.surf_temp_flux, 0.05_rt, tol);

    wall_func.update_tflux(0.0_rt);
    EXPECT_NEAR(mo.surf_temp_flux, 0.05_rt, tol);
}

} // namespace kynema_sgf_tests
