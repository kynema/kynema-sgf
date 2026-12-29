#include <array>
#include <iomanip>
#include <limits>
#include <sstream>
#include "gtest/gtest.h"
#include "src/actuator/load_prediction.H"
#include "src/actuator/drone/drone_ops.H"
#include "src/actuator/sector/actuator_sector_ops.H"
#include "src/actuator/wing/fixed_wing_ops.H"
#include "src/actuator/wing/FlatPlate.H"
#include "src/actuator/disk/uniform_ct_ops.H"
#include "src/actuator/turbine/kynema_fmb/kynema_fmb_types.H"
#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace kynema_sgf_tests {
namespace {
namespace act = kynema_sgf::actuator;
namespace vs = kynema_sgf::vs;

act::VecList loads(const amrex::Real scale)
{
    return act::VecList{
        vs::Vector{scale, -2.0_rt * scale, 0.5_rt},
        vs::Vector{1.0_rt / 3.0_rt, scale * scale, -scale}};
}

void expect_loads(
    const act::VecList& out, const act::VecList& gold, const amrex::Real tol)
{
    ASSERT_EQ(out.size(), gold.size());
    for (int i = 0; i < static_cast<int>(gold.size()); ++i) {
        for (int n = 0; n < AMREX_SPACEDIM; ++n) {
            EXPECT_NEAR(out[i][n], gold[i][n], tol) << i << ", " << n;
        }
    }
}

const amrex::Real tol = 1.0e2_rt * std::numeric_limits<amrex::Real>::epsilon();

} // namespace

// Without f^{n-1}: f^n, for the fluid and the structure
TEST(LoadHistory, first_loads_are_not_extrapolated)
{
    act::LoadHistory hist;
    hist.record(loads(2.0_rt), 0.0_rt);
    EXPECT_FALSE(hist.can_extrapolate());
    act::VecList out;
    hist.extrapolate(0.5_rt, 0.1_rt, out);
    expect_loads(out, loads(2.0_rt), 0.0_rt);
}

// f^{n+1} = f^n + r (f^n - f^{n-1}), r = dt^{n+1} / dt^n; the fluid gets
// the mean of f^n and f^{n+1}
TEST(LoadHistory, extrapolates_with_ratio_of_time_steps)
{
    act::LoadHistory hist;
    hist.record(loads(1.0_rt), 0.0_rt);
    hist.record(loads(3.0_rt), 0.2_rt);
    ASSERT_TRUE(hist.can_extrapolate());
    const auto f_n = loads(3.0_rt);
    const auto f_nm1 = loads(1.0_rt);
    // Next step half as long: r = 0.5
    act::VecList f_np1(f_n.size());
    for (int i = 0; i < static_cast<int>(f_n.size()); ++i) {
        f_np1[i] = f_n[i] + (0.5_rt * (f_n[i] - f_nm1[i]));
    }
    act::VecList out;
    hist.extrapolate(1.0_rt, 0.1_rt, out);
    expect_loads(out, f_np1, tol);
    act::VecList half(f_n.size());
    for (int i = 0; i < static_cast<int>(f_n.size()); ++i) {
        half[i] = 0.5_rt * (f_n[i] + f_np1[i]);
    }
    hist.extrapolate(0.5_rt, 0.1_rt, out);
    expect_loads(out, half, tol);
}

// Loads computed again at the time of f^n (first step, restart) replace it
TEST(LoadHistory, loads_at_same_time_replace_last)
{
    act::LoadHistory hist;
    hist.record(loads(1.0_rt), 0.0_rt);
    hist.record(loads(3.0_rt), 0.1_rt);
    hist.record(loads(5.0_rt), 0.1_rt);
    EXPECT_EQ(hist.time_nm1(), 0.0_rt);
    expect_loads(hist.force_nm1(), loads(1.0_rt), 0.0_rt);
    expect_loads(hist.force_n(), loads(5.0_rt), 0.0_rt);
}

// Another number of points: no extrapolation
TEST(LoadHistory, other_number_of_points_drops_old_loads)
{
    act::LoadHistory hist;
    hist.record(loads(1.0_rt), 0.0_rt);
    act::VecList more = loads(3.0_rt);
    more.push_back(vs::Vector{1.0_rt, 1.0_rt, 1.0_rt});
    hist.record(more, 0.1_rt);
    EXPECT_FALSE(hist.can_extrapolate());
}

// The checkpoint holds f^n and its time; after the restart, the loads at
// the checkpoint time extrapolate from them as without restart
TEST(LoadHistory, restart_extrapolates_as_uninterrupted)
{
    act::LoadHistory gold;
    gold.record(loads(1.0_rt / 7.0_rt), 0.1_rt);
    std::stringstream ss;
    ss << std::setprecision(std::numeric_limits<amrex::Real>::max_digits10);
    gold.write(ss, 0.2_rt);
    gold.record(loads(3.0_rt), 0.2_rt);

    act::LoadHistory hist;
    ASSERT_TRUE(hist.read(ss, 2));
    hist.record(loads(3.0_rt), 0.2_rt);
    act::VecList out;
    act::VecList out_gold;
    hist.extrapolate(0.5_rt, 0.1_rt, out);
    gold.extrapolate(0.5_rt, 0.1_rt, out_gold);
    expect_loads(out, out_gold, 0.0_rt);
}

// Loads of the checkpoint time, received during the step: a restart records
// them again
TEST(LoadHistory, restart_after_loads_of_new_time)
{
    act::LoadHistory gold;
    gold.record(loads(1.0_rt / 7.0_rt), 0.1_rt);
    gold.record(loads(3.0_rt), 0.2_rt);
    std::stringstream ss;
    ss << std::setprecision(std::numeric_limits<amrex::Real>::max_digits10);
    gold.write(ss, 0.2_rt);

    act::LoadHistory hist;
    ASSERT_TRUE(hist.read(ss, 2));
    hist.record(loads(3.0_rt), 0.2_rt);
    act::VecList out;
    act::VecList out_gold;
    hist.extrapolate(0.5_rt, 0.1_rt, out);
    gold.extrapolate(0.5_rt, 0.1_rt, out_gold);
    expect_loads(out, out_gold, 0.0_rt);
}

TEST(LoadHistory, history_of_other_points_is_refused)
{
    act::LoadHistory written;
    written.record(loads(1.0_rt), 0.1_rt);
    std::stringstream ss;
    written.write(ss, 0.2_rt);
    act::LoadHistory hist;
    hist.record(loads(2.0_rt), 0.0_rt);
    EXPECT_FALSE(hist.read(ss, 3));
    expect_loads(hist.force_n(), loads(2.0_rt), 0.0_rt);
}

// Broadcast to ranks joining an actuator: the whole history
TEST(LoadHistory, unpack_gives_packed_history)
{
    act::LoadHistory a;
    a.record(loads(1.0_rt), 0.0_rt);
    a.record(loads(3.0_rt), 0.1_rt);
    act::LoadHistory b;
    b.record(loads(2.0_rt), 0.05_rt);
    amrex::Vector<amrex::Real> buf;
    a.pack(buf);
    b.pack(buf);

    act::LoadHistory a2;
    act::LoadHistory b2;
    int pos = a2.unpack(buf, 0);
    pos = b2.unpack(buf, pos);
    EXPECT_EQ(pos, static_cast<int>(buf.size()));
    act::VecList out;
    act::VecList gold;
    a2.extrapolate(1.0_rt, 0.1_rt, out);
    a.extrapolate(1.0_rt, 0.1_rt, gold);
    expect_loads(out, gold, 0.0_rt);
    EXPECT_FALSE(b2.can_extrapolate());
    expect_loads(b2.force_n(), loads(2.0_rt), 0.0_rt);
}

// Second for wings, mixed for sectors and drones; mixed only with
// prescribed motion
TEST(LoadAccuracy, model_defaults)
{
    using act::LoadAccuracy;
    using act::ops::LoadAccuracyTraits;
    EXPECT_EQ(
        LoadAccuracyTraits<act::FixedWing>::default_accuracy,
        LoadAccuracy::second);
    EXPECT_EQ(
        LoadAccuracyTraits<act::FlatPlate>::default_accuracy,
        LoadAccuracy::second);
    EXPECT_EQ(
        LoadAccuracyTraits<act::ActuatorSector>::default_accuracy,
        LoadAccuracy::mixed);
    EXPECT_EQ(
        LoadAccuracyTraits<act::Drone>::default_accuracy, LoadAccuracy::mixed);
    EXPECT_EQ(
        LoadAccuracyTraits<act::UniformCt>::default_accuracy,
        LoadAccuracy::second);
    EXPECT_TRUE(LoadAccuracyTraits<act::FixedWing>::has_mixed);
    EXPECT_TRUE(LoadAccuracyTraits<act::ActuatorSector>::has_mixed);
    EXPECT_TRUE(LoadAccuracyTraits<act::Drone>::has_mixed);
    EXPECT_FALSE(LoadAccuracyTraits<act::UniformCt>::has_mixed);
}

TEST(LoadAccuracy, names)
{
    using act::LoadAccuracy;
    for (const auto level :
         {LoadAccuracy::first, LoadAccuracy::mixed, LoadAccuracy::second}) {
        EXPECT_EQ(act::load_accuracy_from_string(act::to_string(level)), level);
    }
    EXPECT_EQ(act::load_accuracy_from_string("Second"), LoadAccuracy::second);
}

// Kynema-FMB structural loads: f^{n+1} for the advance, interpolated in
// substeps
TEST(StructuralLoadHistory, predicts_and_interpolates_substeps)
{
    using Loads = ::sgf_fmb::StructuralLoadHistory::Loads;
    ::sgf_fmb::StructuralLoadHistory hist;
    const Loads f_nm1{{1.0, 2.0, 3.0, 4.0, 5.0, 6.0}};
    const Loads f_n{{2.0, 2.0, 1.0, 4.0, 7.0, 0.0}};
    hist.record(f_nm1, 0.0);
    EXPECT_FALSE(hist.predict(0.1));
    hist.record(f_n, 0.1);
    ASSERT_TRUE(hist.predict(0.2));
    // r = 2
    const std::array<double, 6> f_np1{4.0, 2.0, -3.0, 4.0, 11.0, -12.0};
    const auto at_end = hist.at(1.0);
    const auto at_half = hist.at(0.5);
    for (int c = 0; c < 6; ++c) {
        EXPECT_DOUBLE_EQ(at_end[0][c], f_np1[c]);
        EXPECT_DOUBLE_EQ(at_half[0][c], 0.5 * (f_n[0][c] + f_np1[c]));
    }
    // A new record clears the prediction until predict
    hist.record(Loads{f_np1}, 0.3);
    EXPECT_FALSE(hist.predicted);
}

} // namespace kynema_sgf_tests
