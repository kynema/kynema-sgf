#ifndef KYNEMA_FMB_TYPES_H
#define KYNEMA_FMB_TYPES_H

#include <array>
#include <cstddef>
#include <iomanip>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <vector>
#include "src/actuator/turbine/external/external_base_types.H"
#include "AMReX_REAL.H"

using namespace amrex::literals;

/* Kynema-FMB types are only used in KynemaFMBHost.cpp, which is compiled with
 *  the same compiler as Kokkos (see CMakeLists.txt), since nvcc and the host
 *  compiler lay out Kokkos::View differently. This header is also compiled by
 *  that file, so it must not include AMReX headers that contain GPU code.
 */
namespace kynema_fmb::interfaces {
class TurbineInterface;
} // namespace kynema_fmb::interfaces

namespace sgf_fmb {

/* Structural loads of the last two steps, f^n and f^{n-1}, and the loads the
 *  structure advances with, f^{n+1} = f^n + r (f^n - f^{n-1}) with
 *  r = dt^{n+1} / dt^n (Kynema-FMB FSI algorithm, step 1)
 *
 *  Loads: forces and moments, aerodynamic node loads of each body, then the
 *  hub node. Recording at a new time shifts f^n to f^{n-1}; at the time of
 *  f^n replaces f^n.
 */
struct StructuralLoadHistory
{
    using Loads = std::vector<std::array<double, 6>>;

    Loads n;
    Loads nm1;
    Loads np1;
    double time_n{std::numeric_limits<double>::lowest()};
    double time_nm1{std::numeric_limits<double>::lowest()};
    bool has_n{false};
    bool has_nm1{false};
    // np1 holds f^{n+1} for the coming step
    bool predicted{false};

    void record(const Loads& loads, const double time)
    {
        if (has_n && (time > time_n)) {
            nm1 = n;
            time_nm1 = time_n;
            has_nm1 = true;
        }
        n = loads;
        time_n = time;
        has_n = true;
        if (has_nm1 && (nm1.size() != n.size())) {
            has_nm1 = false;
        }
        predicted = false;
    }

    // f^{n+1} into np1; False without f^{n-1}
    bool predict(const double dt_new)
    {
        predicted = has_n && has_nm1 && (time_n > time_nm1);
        if (!predicted) {
            return false;
        }
        const double r = dt_new / (time_n - time_nm1);
        np1 = n;
        for (size_t i = 0; i < n.size(); ++i) {
            for (size_t c = 0; c < 6; ++c) {
                np1[i][c] += r * (n[i][c] - nm1[i][c]);
            }
        }
        return true;
    }

    // Loads at t^n + frac * dt^{n+1}, between f^n and f^{n+1}
    [[nodiscard]] Loads at(const double frac) const
    {
        Loads loads = n;
        for (size_t i = 0; i < n.size(); ++i) {
            for (size_t c = 0; c < 6; ++c) {
                loads[i][c] += frac * (np1[i][c] - n[i][c]);
            }
        }
        return loads;
    }
};

inline std::string
checkpoint_filename(int time_index, const std::string& turbine_name)
{
    std::stringstream idx_str;
    idx_str << "kynema_fmb_" << std::setfill('0') << std::setw(5) << time_index
            << "_" << turbine_name << ".chk";
    return idx_str.str();
}
} // namespace sgf_fmb

namespace ext_turb {

/* Representation of a turbine for exchanging data with Kynema-FMB */
struct KynemaFMBTurbine : public ext_turb::ExternalTurbine
{
    // Aero section frame: x along span (beam axis), y along chord, z normal
    // to chord
    static constexpr BladeFrame blade_frame{BladeFrame::span_chord_normal};

    /* Variables exclusive to KynemaFMB turbine type */
    std::unique_ptr<kynema_fmb::interfaces::TurbineInterface> interface;

    KynemaFMBTurbine();
    ~KynemaFMBTurbine();

    // Need buffers to make data contiguous to fit into coupling
    void allocate_buffers()
    {
        buffer_cf.resize(length_force(0));
        buffer_pv.resize(
            length_fluid_velocity(0) + length_fluid_velocity(1) +
            length_fluid_velocity(2));
        buffer_sv.resize(
            length_fluid_velocity(0) + length_fluid_velocity(1) +
            length_fluid_velocity(2));
        buffer_fv.resize(
            length_fluid_velocity(0) + length_fluid_velocity(1) +
            length_fluid_velocity(2));

        buffer_f.resize(length_force(0) + length_force(1) + length_force(2));
        buffer_pf.resize(
            length_position_at_force(0) + length_position_at_force(1) +
            length_position_at_force(2));
        buffer_ori.resize(length_orientation());

        ptr_cf = buffer_cf.data();
        ptr_pv = buffer_pv.data();
        ptr_sv = buffer_sv.data();
        ptr_fv = buffer_fv.data();
        ptr_f = buffer_f.data();
        ptr_pf = buffer_pf.data();
        ptr_ori = buffer_ori.data();
    }

    void populate_buffers(bool one_way_coupled);

    void pass_fluid_velocity_and_hub_load();

    void save_and_zero_aerodynamic_loads();

    /* Helper functions for navigating indices */
    [[nodiscard]] int body_index(int id) const;

    [[nodiscard]] int node_index(int id) const;

    /* Data access functions needed for every turbine type */

    [[nodiscard]] float* position_at_vel(int dir) const override
    {
        return ptr_pv +
               (static_cast<std::ptrdiff_t>(dir) * length_fluid_velocity(0));
    }

    [[nodiscard]] float* solid_velocity(int dir) const override
    {
        return ptr_sv +
               (static_cast<std::ptrdiff_t>(dir) * length_fluid_velocity(0));
    }

    [[nodiscard]] float* fluid_velocity(int dir) const override
    {
        return ptr_fv +
               (static_cast<std::ptrdiff_t>(dir) * length_fluid_velocity(0));
    }

    [[nodiscard]] float* force(int dir) const override
    {
        return ptr_f + (static_cast<std::ptrdiff_t>(dir) * length_force(0));
    }

    [[nodiscard]] float* position_at_force(int dir) const override
    {
        return ptr_pf +
               (static_cast<std::ptrdiff_t>(dir) * length_position_at_force(0));
    }

    [[nodiscard]] float* chord_at_force() const override { return ptr_cf; }

    [[nodiscard]] float* orientation() const override { return ptr_ori; }

    [[nodiscard]] int length_fluid_velocity(int dir) const override
    {
        return length_force(dir);
    }

    [[nodiscard]] int length_force(int /*dir*/) const override;

    [[nodiscard]] int length_position_at_force(int dir) const override
    {
        return length_force(dir);
    }

    [[nodiscard]] int length_orientation() const override
    {
        return length_force(0) * AMREX_SPACEDIM * AMREX_SPACEDIM;
    }

    [[nodiscard]] int num_vel_pts_blade() const override
    {
        return num_pts_blade;
    }

    amrex::Real fluid_density{1.0_rt};
    amrex::Real rotational_speed{0.0_rt};
    amrex::Real generator_power{0.0_rt};
    amrex::Real wind_speed{0.0_rt};
    amrex::Real yaw{0.0_rt};
    amrex::Real generator_efficiency{1.0_rt};
    int section_refinement_blade{0};
    int section_refinement_tower{2};
    int substep_counter{0};
    bool one_way_coupled{false};

    // Load prediction for the structure (turbine root)
    sgf_fmb::StructuralLoadHistory load_history;

    std::string controller_shared_lib_path;
    std::string controller_input_file;

    std::vector<float> buffer_cf;
    std::vector<float> buffer_pv;
    std::vector<float> buffer_sv;
    std::vector<float> buffer_fv;
    std::vector<float> buffer_f;
    std::vector<float> buffer_pf;
    std::vector<float> buffer_ori;
    float* ptr_cf{nullptr};
    float* ptr_pv{nullptr};
    float* ptr_sv{nullptr};
    float* ptr_fv{nullptr};
    float* ptr_f{nullptr};
    float* ptr_pf{nullptr};
    float* ptr_ori{nullptr};
};

struct KynemaFMBSolverData
{
    std::string output_dir{"kynema_fmb_velocity_data"};

    amrex::Real damping_factor{0.0_rt};
    int nl_iter_max{12};
    amrex::Real abs_err_tol{1.0e-5_rt};
    amrex::Real rel_err_tol{1.0e-4_rt};
    std::vector<amrex::Real> gravity{0.0_rt, 0.0_rt, -9.81_rt};
};

} // namespace ext_turb

// Functions that use Kynema-FMB types, defined in KynemaFMBHost.cpp
namespace sgf_fmb {
void init_turbine_interface(
    ext_turb::KynemaFMBTurbine& fi,
    const ext_turb::KynemaFMBSolverData& solver_data);

void calculate_aerodynamic_loads(ext_turb::KynemaFMBTurbine& fi);

void update_turbine_model(ext_turb::KynemaFMBTurbine& fi, bool advance);

/* Record the structural loads of the step (from the last load computation)
 *  at ``time``; with ``enabled``, predict those at time + dt_new for the
 *  coming advance
 */
void predict_structural_loads(
    ext_turb::KynemaFMBTurbine& fi, double time, double dt_new, bool enabled);

void get_hub_state(ext_turb::KynemaFMBTurbine& fi);

void set_time_step_index(ext_turb::KynemaFMBTurbine& fi);

void write_checkpoint_file(
    ext_turb::KynemaFMBTurbine& fi, const std::string& fname);
} // namespace sgf_fmb

#endif /* KYNEMA_FMB_TYPES_H */
