#include <algorithm>
#include <fstream>

#include "src/actuator/coupled/CoupledLine.H"
#include "src/actuator/coupled/coupled_line_ops.H"
#include "src/actuator/ActuatorModel.H"
#include "src/actuator/actuator_restart.H"
#include "src/utilities/IOManager.H"
#include "src/utilities/io_utils.H"
#include "src/utilities/ncutils/nc_interface.H"
#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace kynema_sgf::actuator {

template class ActModel<CoupledLine, ActSrcLine>;

namespace coupled {

void read_inputs(CoupledLine::DataType& data, const utils::ActParser& pp)
{
    auto& meta = data.meta();
    auto& info = data.info();

    pp.get("num_points", meta.num_pts);
    pp.get_either("epsilon", meta.eps_inp);
    pp.get("density", meta.density);
    // The points may move, so the region they can reach is an input
    vs::Vector box_lo;
    vs::Vector box_hi;
    pp.get("bounding_box_lo", box_lo);
    pp.get("bounding_box_hi", box_hi);

    const std::string who = "Actuator " + info.label + ": ";
    if (meta.num_pts < 1) {
        amrex::Abort(who + "num_points must be positive");
    }
    if (!(meta.density > 0.0_rt)) {
        amrex::Abort(who + "density must be larger than 0");
    }
    for (int n = 0; n < AMREX_SPACEDIM; ++n) {
        if (!(meta.eps_inp[n] > 0.0_rt)) {
            amrex::Abort(who + "epsilon must be larger than 0");
        }
        if (!(box_lo[n] < box_hi[n])) {
            amrex::Abort(who + "bounding_box_lo must be below bounding_box_hi");
        }
    }
    info.bound_box = amrex::RealBox(
        box_lo.x(), box_lo.y(), box_lo.z(), box_hi.x(), box_hi.y(), box_hi.z());
}

void init_data_structures(CoupledLine::DataType& data)
{
    auto& meta = data.meta();
    auto& grid = data.grid();
    const int npts = meta.num_pts;
    grid.resize(npts);
    grid.epsilon.assign(npts, meta.eps_inp);
    grid.orientation.assign(npts, vs::Tensor::identity());
    grid.force.assign(npts, vs::Vector::zero());
    grid.vel.assign(npts, vs::Vector::zero());
    grid.density.assign(npts, 0.0_rt);

    // Until the other module gives the positions: the center of the part of
    // the bounding box inside the domain, where the fluid can be sampled
    const auto& box = data.info().bound_box;
    const auto& geom = data.sim().mesh().Geom(0);
    vs::Vector center;
    for (int n = 0; n < AMREX_SPACEDIM; ++n) {
        center[n] = 0.5_rt * (amrex::max<amrex::Real>(
                                  static_cast<amrex::Real>(box.lo(n)),
                                  static_cast<amrex::Real>(geom.ProbLo(n))) +
                              amrex::min<amrex::Real>(
                                  static_cast<amrex::Real>(box.hi(n)),
                                  static_cast<amrex::Real>(geom.ProbHi(n))));
    }
    grid.pos.assign(npts, center);
    grid.pos_old = grid.pos;
    grid.vel_pos = grid.pos;

    meta.sample_pos = grid.pos;
    meta.sample_vel = grid.vel;
    meta.sample_density = grid.density;

    auto& io = data.sim().io_manager();
    if (io.is_restart() && !read_checkpoint(data, io.restart_file())) {
        amrex::Print() << "\nWARNING: Actuator " << data.info().label
                       << ": the checkpoint " << io.restart_file()
                       << " has no positions and forces for this actuator. "
                          "They have to come with the initialization data.\n";
    }
}

void apply_force(CoupledLine::DataType& data)
{
    const auto& meta = data.meta();
    auto& info = data.info();
    info.has_loads = meta.has_force;
    if (!meta.has_force) {
        return;
    }
    info.load_time = meta.force_time;
    // Reaction on the fluid, per unit density as for external turbines
    for (int i = 0; i < meta.num_pts; ++i) {
        data.grid().force[i] = (-1.0_rt / meta.density) * meta.force[i];
    }
}

void check_received_data(const CoupledLine::DataType& data)
{
    const auto& meta = data.meta();
    const auto& time = data.sim().time();
    const std::string who = "Actuator " + data.info().label + ": ";
    if (!meta.has_positions()) {
        amrex::Abort(
            who +
            "no positions received from the module it is coupled to. This "
            "actuator type needs a coupled simulation.");
    }
    // Data may be one exchange late: from the start of the step before
    const auto oldest =
        time.current_time() -
        amrex::max<amrex::Real>(time.delta_t(), time.delta_t_nm1());
    const auto tol = 1.0e-3_rt * time.delta_t();
    if ((meta.positions.time_n() < oldest - tol) ||
        (meta.has_force && (meta.force_time < oldest - tol))) {
        amrex::Abort(
            who + "the latest positions (time " +
            std::to_string(meta.positions.time_n()) + ") or forces (time " +
            std::to_string(meta.force_time) +
            ") are more than one step older than the current time " +
            std::to_string(time.current_time()) +
            ". Check the data exchange of the coupled simulation.");
    }
}

// All ranks hold the same data; the root writes
void write_checkpoint(CoupledLine::DataType& data, const std::string& chkname)
{
    const auto& meta = data.meta();
    const auto& label = data.info().label;
    if (!data.info().is_root_proc || !meta.has_positions()) {
        return;
    }
    const auto& hist = meta.positions;
    const bool has_two = hist.can_extrapolate();
    auto os =
        restart::create_file(chkname, label, data.sim().time().new_time());
    restart::write_value(os, "num_positions", has_two ? 2 : 1);
    if (has_two) {
        restart::write_reals(
            os, "old_position_time",
            amrex::Vector<amrex::Real>{hist.time_nm1()});
        restart::write_list(os, "old_position", hist.force_nm1());
    }
    restart::write_reals(
        os, "position_time", amrex::Vector<amrex::Real>{hist.time_n()});
    restart::write_list(os, "position", hist.force_n());
    restart::write_value(os, "has_force", meta.has_force ? 1 : 0);
    if (meta.has_force) {
        restart::write_reals(
            os, "force_time", amrex::Vector<amrex::Real>{meta.force_time});
        restart::write_list(os, "force", meta.force);
    }
    restart::close_file(os, chkname, label);
}

bool read_checkpoint(CoupledLine::DataType& data, const std::string& chkname)
{
    auto& meta = data.meta();
    std::ifstream is;
    if (!restart::open_file(
            is, chkname, data.info().label, data.sim().time().current_time())) {
        return false;
    }
    int num_positions = 0;
    if (!restart::read_value(is, "num_positions", num_positions)) {
        return false;
    }
    LoadHistory positions;
    amrex::Vector<amrex::Real> time(1);
    VecList list(meta.num_pts);
    if (num_positions > 1) {
        if (!restart::read_reals(is, "old_position_time", time) ||
            !restart::read_list(is, "old_position", list)) {
            return false;
        }
        positions.record(list, time[0]);
    }
    if (!restart::read_reals(is, "position_time", time) ||
        !restart::read_list(is, "position", list)) {
        return false;
    }
    positions.record(list, time[0]);
    int has_force = 0;
    if (!restart::read_value(is, "has_force", has_force)) {
        return false;
    }
    if (has_force != 0) {
        if (!restart::read_reals(is, "force_time", time) ||
            !restart::read_list(is, "force", list)) {
            return false;
        }
        meta.force = list;
        meta.force_time = time[0];
        meta.has_force = true;
    }
    meta.positions = positions;
    return true;
}

void prepare_netcdf_file(
    const std::string& ncfile, const CoupledLine::DataType& data)
{
#ifdef KYNEMA_SGF_USE_NETCDF
    if (!data.info().is_root_proc) {
        return;
    }
    auto ncf = ncutils::NCFile::create(ncfile, NC_CLOBBER | NC_NETCDF4);
    const std::string nt_name = "num_time_steps";
    const std::string np_name = "num_actuator_points";
    const std::vector<std::string> vec_dims{nt_name, np_name, "ndim"};
    ncf.enter_def_mode();
    ncf.put_attr("title", "Kynema-SGF coupled actuator output");
    ncf.put_attr("version", ioutils::kynema_sgf_version());
    ncf.put_attr("created_on", ioutils::timestamp());
    ncf.def_dim(nt_name, NC_UNLIMITED);
    ncf.def_dim("ndim", AMREX_SPACEDIM);
    auto grp = ncf.def_group(data.info().label);
    grp.def_dim(np_name, data.meta().num_pts);
    grp.def_var("time", NC_DOUBLE, {nt_name});
    grp.def_var("force_time", NC_DOUBLE, {nt_name});
    grp.def_var("xyz", NC_DOUBLE, vec_dims);
    grp.def_var("velocity", NC_DOUBLE, vec_dims);
    grp.def_var("force", NC_DOUBLE, vec_dims);
    ncf.exit_def_mode();
#else
    amrex::ignore_unused(ncfile, data);
#endif
}

void write_netcdf(const std::string& ncfile, const CoupledLine::DataType& data)
{
#ifdef KYNEMA_SGF_USE_NETCDF
    const auto& meta = data.meta();
    if (!data.info().is_root_proc || !meta.has_force) {
        return;
    }
    auto ncf = ncutils::NCFile::open(ncfile, NC_WRITE);
    const size_t nt = ncf.dim("num_time_steps").len();
    const std::vector<size_t> start{nt, 0, 0};
    const std::vector<size_t> count{
        1, static_cast<size_t>(meta.num_pts), AMREX_SPACEDIM};
    auto grp = ncf.group(data.info().label);
    grp.var("time").put(&meta.sample_time, {nt}, {1});
    grp.var("force_time").put(&meta.force_time, {nt}, {1});
    grp.var("xyz").put(meta.sample_pos[0].data(), start, count);
    grp.var("velocity").put(meta.sample_vel[0].data(), start, count);
    grp.var("force").put(meta.force[0].data(), start, count);
#else
    amrex::ignore_unused(ncfile, data);
#endif
}

} // namespace coupled
} // namespace kynema_sgf::actuator
