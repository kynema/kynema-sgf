#ifndef TURBINE_KYNEMA_FMB_OPS_H
#define TURBINE_KYNEMA_FMB_OPS_H

#include <iomanip>
#include <limits>
#include <numbers>
#include <yaml-cpp/yaml.h>
#include "src/actuator/turbine/kynema_fmb/TurbineKynemaFMB.H"
#include "src/actuator/turbine/external/turbine_external_ops.H"
#include "src/utilities/io_utils.H"
#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace kynema_sgf::actuator::ops {

template <typename SrcTrait>
struct ReadInputsOp<TurbineKynemaFMB, SrcTrait>
{
    void
    operator()(TurbineKynemaFMB::DataType& data, const utils::ActParser& pp)
    {
        auto& tf = data.meta().ext_data;
        // Always need an input file
        pp.get("kynema_fmb_input_file", tf.input_file);
        // Get hub height and turbine diameter from turbine input,
        // not Kynema-SGF input file
        const YAML::Node wio = YAML::LoadFile(tf.input_file);
        {
            const auto& wio_blade = wio["components"]["blade"];
            const auto& ref_axis = wio_blade["reference_axis"];
            const auto z_values =
                ref_axis["z"]["values"].as<std::vector<amrex::Real>>();
            data.info().rotor_diameter = 2.0_rt * z_values[z_values.size() - 1];
        }
        {
            const auto& wio_tower = wio["components"]["tower"];
            const auto& tower_ref_axis = wio_tower["reference_axis"];
            const auto z_values =
                tower_ref_axis["z"]["values"].as<std::vector<amrex::Real>>();
            data.info().hub_height = z_values[z_values.size() - 1];
        }

        read_ops<TurbineKynemaFMB::DataType>(data, pp);

        // Avoid using directly specified "modes"
        // Use a restart file if included

        pp.query("kynema_fmb_restart_step", tf.checkpoint_file);

        std::string sim_mode = "init";
        if (!tf.checkpoint_file.empty()) {
            std::string checkpoint_dir = ".";
            pp.query("kynema_fmb_restart_directory", checkpoint_dir);
            int checkpoint_step = std::stoi(tf.checkpoint_file);
            tf.time_index = checkpoint_step;
            tf.checkpoint_file =
                checkpoint_dir + "/" +
                sgf_fmb::checkpoint_filename(checkpoint_step, tf.tlabel);
            sim_mode = "restart";
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                amrex::FileSystem::Exists(tf.checkpoint_file),
                "turbine_kynema_fmb_ops: Cannot find Kynema-FMB checkpoint "
                "file: " +
                    tf.checkpoint_file);
        }
        if (sim_mode == "init") {
            tf.sim_mode = ::ext_turb::SimMode::init;
            amrex::Print() << "Initializing turbine: " << tf.tlabel
                           << std::endl;
        } else {
            tf.sim_mode = ::ext_turb::SimMode::restart;
            amrex::Print() << "Restarting turbine: " << tf.tlabel << std::endl;
        }

        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            amrex::FileSystem::Exists(tf.input_file),
            "turbine_kynema_fmb_ops: Cannot find Kynema-FMB input file: " +
                tf.input_file);

        pp.query(
            "controller_shared_library_path", tf.controller_shared_lib_path);
        pp.query("controller_input_file", tf.controller_input_file);

        // Do Kynema-SGF inputs specific to kynema_fmb turbine
        tf.fluid_density = data.meta().density;

        tf.dt_ext = -1.;
        pp.query("dt", tf.dt_ext);
        if (tf.dt_ext < 0.0_rt) {
            tf.dt_ext = tf.dt_cfd;
        }

        // One-way coupling flag for aerodynamic loads
        pp.query("decouple_structure_from_aero_loading", tf.one_way_coupled);

        // Number of beam elements read in from file
        pp.get("num_struct_nodes_blade", tf.num_blade_elem);
        pp.get("num_struct_nodes_tower", tf.num_tower_elem);
        // Section refinement for blades and tower
        pp.query("section_ref_blade", tf.section_refinement_blade);
        pp.query("section_ref_tower", tf.section_refinement_tower);
        // Initial or constant angular rotation speed
        ioutils::query_with_legacy_name(
            pp, "rot_speed_radps", "rot_speed_rpm", tf.rotational_speed);
        if (!pp.contains("rot_speed_radps") && pp.contains("rot_speed_rpm")) {
            tf.rotational_speed *=
                2.0_rt * std::numbers::pi_v<amrex::Real> / 60.0_rt;
        }
        // Initial generator speed
        pp.query("generator_power_init", tf.generator_power);
        // Initial wind speed
        amrex::Vector<amrex::Real> vel_vec{tf.wind_speed, 0., 0.};
        pp.queryarr("hub_wind_vector_init", vel_vec);
        tf.wind_speed = std::sqrt(
            vel_vec[0] * vel_vec[0] + vel_vec[1] * vel_vec[1] +
            vel_vec[2] * vel_vec[2]);
        // Initial or constant nacelle yaw
        ioutils::query_with_legacy_name(pp, "yaw_rad", "yaw_deg", tf.yaw);
        if (!pp.contains("yaw_rad") && pp.contains("yaw_deg")) {
            tf.yaw *= std::numbers::pi_v<amrex::Real> / 180.0_rt;
        }
        // Generator efficiency
        pp.query("generator_efficiency", tf.generator_efficiency);
    }
};

template <>
void determine_influenced_procs<TurbineKynemaFMB>(
    typename TurbineKynemaFMB::DataType& data)
{
    external_determine_influenced_procs<TurbineKynemaFMB::DataType>(data);
}

template <>
void write_checkpoint<TurbineKynemaFMB>(
    typename TurbineKynemaFMB::DataType& data, const std::string& chkname)
{
    external_write_checkpoint<TurbineKynemaFMB::DataType>(data, chkname);
}

template <>
void stage_checkpoint<TurbineKynemaFMB>(
    typename TurbineKynemaFMB::DataType& data)
{
    external_stage_checkpoint<TurbineKynemaFMB::DataType>(data);
}

// Structural loads f^n and their time (turbine root)
template <>
inline void write_model_load_history<TurbineKynemaFMB>(
    typename TurbineKynemaFMB::DataType& data, std::ostream& os)
{
    const auto& hist = data.meta().ext_data.load_history;
    const auto prec = os.precision();
    os << std::setprecision(std::numeric_limits<double>::max_digits10);
    restart::write_value(os, "has_structural_load", hist.has_n ? 1 : 0);
    if (hist.has_n) {
        os << "structural_load_time " << hist.time_n << '\n';
        restart::write_value(
            os, "structural_load", static_cast<int>(hist.n.size()));
        for (const auto& load : hist.n) {
            for (const auto value : load) {
                os << value << ' ';
            }
            os << '\n';
        }
    }
    os.precision(prec);
}

template <>
inline bool read_model_load_history<TurbineKynemaFMB>(
    typename TurbineKynemaFMB::DataType& data, std::istream& is)
{
    int has_n = 0;
    if (!restart::read_value(is, "has_structural_load", has_n)) {
        return false;
    }
    ::sgf_fmb::StructuralLoadHistory hist;
    if (has_n != 0) {
        std::string name;
        int num = -1;
        if (!(is >> name >> hist.time_n) || (name != "structural_load_time") ||
            !restart::read_value(is, "structural_load", num) || (num < 0)) {
            return false;
        }
        hist.n.resize(num);
        for (auto& load : hist.n) {
            for (auto& value : load) {
                if (!(is >> value)) {
                    return false;
                }
            }
        }
        hist.has_n = true;
    }
    data.meta().ext_data.load_history = hist;
    return true;
}

template <>
void determine_root_proc<TurbineKynemaFMB>(
    typename TurbineKynemaFMB::DataType& data,
    amrex::Vector<int>& act_proc_count)
{
    external_determine_root_proc<
        TurbineKynemaFMB::DataType, ::ext_turb::KynemaFMBTurbine,
        ::ext_turb::KynemaFMBSolverData>(data, act_proc_count);
}

template <typename SrcTrait>
struct InitDataOp<TurbineKynemaFMB, SrcTrait>
{
    void operator()(TurbineKynemaFMB::DataType& data)
    {
        BL_PROFILE("kynema-sgf::InitDataOp<TurbineKynemaFMB>");
        init_data_op<TurbineKynemaFMB::DataType>(data);
        // Bounding box enlarged by init_epsilon: redo the list of ranks with
        // patches inside it
        external_determine_influenced_procs<TurbineKynemaFMB::DataType>(data);
    }
};

template <typename SrcTrait>
struct UpdatePosOp<TurbineKynemaFMB, SrcTrait>
{
    void operator()(typename TurbineKynemaFMB::DataType& data)
    {
        BL_PROFILE("kynema-sgf::actuator::UpdatePosOp<TurbineKynemaFMB>");
        update_pos_op<TurbineKynemaFMB::DataType>(data);
    }
};

template <typename SrcTrait>
struct UpdateFieldsOp<TurbineKynemaFMB, SrcTrait>
{
    void operator()(typename TurbineKynemaFMB::DataType& data)
    {
        BL_PROFILE("kynema-sgf::actuator::UpdateFieldsOp<TurbineKynemaFMB>");
        update_fields_op<TurbineKynemaFMB::DataType>(data);
    }
};

template <typename SrcTrait>
struct ComputeLoadsOp<TurbineKynemaFMB, SrcTrait>
{
    void operator()(typename TurbineKynemaFMB::DataType& data)
    {
        BL_PROFILE(
            "kynema-sgf::actuator::ComputeLoadsOp<"
            "TurbineKynemaFMB>");
        update_external_turbine_loads<TurbineKynemaFMB::DataType>(data);
    }
};

/* Structural loads at t^{n+1} for the advance (Kynema-FMB FSI algorithm,
 *  step 1): extrapolated from the loads at t^n and t^{n-1}
 */
template <typename SrcTrait>
struct PredictLoadsOp<TurbineKynemaFMB, SrcTrait>
{
    void operator()(typename TurbineKynemaFMB::DataType& data)
    {
        BL_PROFILE("kynema-sgf::actuator::PredictLoadsOp<TurbineKynemaFMB>");
        if (!data.info().is_root_proc) {
            return;
        }
        const auto& time = data.sim().time();
        ::sgf_fmb::predict_structural_loads(
            data.meta().ext_data, time.current_time(), time.delta_t(),
            data.info().load_accuracy == LoadAccuracy::second);
    }
};

template <typename SrcTrait>
struct AdvanceModelOp<TurbineKynemaFMB, SrcTrait>
{
    void operator()(typename TurbineKynemaFMB::DataType& data)
    {
        BL_PROFILE(
            "kynema-sgf::actuator::AdvanceModelOp<"
            "TurbineKynemaFMB>");
        advance_external_turbine<TurbineKynemaFMB::DataType>(data);
    }
};

template <typename SrcTrait>
struct ProcessOutputsOp<TurbineKynemaFMB, SrcTrait>
{
private:
    typename TurbineKynemaFMB::DataType& m_data;

    // Path to the output directory (specified by Actuator physics class)
    std::string m_out_dir;

    // NetCDF output filename for this turbine
    std::string m_nc_filename;

    // Output interval (specified in input file)
    int m_out_freq{10};

public:
    explicit ProcessOutputsOp(typename TurbineKynemaFMB::DataType& data)
        : m_data(data)
    {}

    void read_io_options(const utils::ActParser& pp)
    {
        ioutils::query_with_legacy_name(
            pp, "output_interval", "output_frequency", m_out_freq);
    }

    void prepare_outputs(const std::string& out_dir)
    {
        m_nc_filename = out_dir + "/" + m_data.info().label + ".nc";
        utils::prepare_netcdf_file(
            m_nc_filename, m_data.meta(), m_data.info(), m_data.grid());
    }

    void write_outputs()
    {
        const auto& time = m_data.sim().time();
        const int tidx = time.time_index();
        if ((m_out_freq > 0) && (tidx % m_out_freq != 0)) {
            return;
        }

        utils::write_netcdf(
            m_nc_filename, m_data.meta(), m_data.info(), m_data.grid(),
            time.new_time());
    }
};

} // namespace kynema_sgf::actuator::ops

#endif /* TURBINE_KYNEMA_FMB_OPS_H */
