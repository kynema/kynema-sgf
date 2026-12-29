#ifndef COUPLED_LINE_OPS_H
#define COUPLED_LINE_OPS_H

#include <string>

#include "src/actuator/coupled/CoupledLine.H"
#include "src/actuator/actuator_ops.H"

namespace kynema_sgf::actuator {
namespace coupled {

void read_inputs(CoupledLine::DataType& data, const utils::ActParser& pp);

void init_data_structures(CoupledLine::DataType& data);

// Give the source op the latest received force and its time
void apply_force(CoupledLine::DataType& data);

// Abort when the received data are too old for the step about to be taken
void check_received_data(const CoupledLine::DataType& data);

void write_checkpoint(CoupledLine::DataType& data, const std::string& chkname);

/* Received data from the restart checkpoint, on every rank; False, with
 *  nothing changed, when it has none that fits
 */
bool read_checkpoint(CoupledLine::DataType& data, const std::string& chkname);

void prepare_netcdf_file(
    const std::string& ncfile, const CoupledLine::DataType& data);

void write_netcdf(const std::string& ncfile, const CoupledLine::DataType& data);

} // namespace coupled

namespace ops {

template <>
struct ReadInputsOp<CoupledLine, ActSrcLine>
{
    void operator()(CoupledLine::DataType& data, const utils::ActParser& pp)
    {
        coupled::read_inputs(data, pp);
    }
};

template <>
struct InitDataOp<CoupledLine, ActSrcLine>
{
    void operator()(CoupledLine::DataType& data)
    {
        coupled::init_data_structures(data);
    }
};

template <>
struct UpdatePosOp<CoupledLine, ActSrcLine>
{
    void operator()(CoupledLine::DataType& data)
    {
        const auto& meta = data.meta();
        if (meta.has_positions()) {
            meta.positions_at(data.info().sample_time, data.grid().vel_pos);
        }
    }
};

template <>
struct UpdateFieldsOp<CoupledLine, ActSrcLine>
{
    void operator()(CoupledLine::DataType& data)
    {
        auto& meta = data.meta();
        const auto& grid = data.grid();
        meta.sample_pos = grid.vel_pos;
        meta.sample_vel = grid.vel;
        meta.sample_density = grid.density;
        meta.sample_time = data.info().sample_time;
    }
};

// Positions at both ends of the step; the source op uses their mean
template <>
struct PrescribeModelMotionOp<CoupledLine, ActSrcLine>
{
    void operator()(CoupledLine::DataType& data)
    {
        const auto& meta = data.meta();
        if (meta.has_positions()) {
            const auto& time = data.sim().time();
            auto& grid = data.grid();
            meta.positions_at(time.current_time(), grid.pos_old);
            meta.positions_at(time.new_time(), grid.pos);
        }
    }
};

template <>
struct ComputeLoadsOp<CoupledLine, ActSrcLine>
{
    void operator()(CoupledLine::DataType& data) { coupled::apply_force(data); }
};

// Forces may have arrived after the last load computation
template <>
struct PredictLoadsOp<CoupledLine, ActSrcLine>
{
    void operator()(CoupledLine::DataType& data)
    {
        coupled::check_received_data(data);
        coupled::apply_force(data);
    }
};

template <>
struct AdvanceModelOp<CoupledLine, ActSrcLine>
{
    void operator()(CoupledLine::DataType& /*data*/) {}
};

template <>
inline void write_checkpoint<CoupledLine>(
    CoupledLine::DataType& data, const std::string& chkname)
{
    coupled::write_checkpoint(data, chkname);
}

template <>
struct ProcessOutputsOp<CoupledLine, ActSrcLine>
{
private:
    CoupledLine::DataType& m_data;
    std::string m_nc_filename;
    int m_out_freq{10};

public:
    explicit ProcessOutputsOp(CoupledLine::DataType& data) : m_data(data) {}

    void read_io_options(const utils::ActParser& pp)
    {
        pp.query("output_interval", m_out_freq);
    }

    void prepare_outputs(const std::string& out_dir)
    {
        m_nc_filename = out_dir + "/" + m_data.info().label + ".nc";
        coupled::prepare_netcdf_file(m_nc_filename, m_data);
    }

    void write_outputs()
    {
        if (m_data.sim().time().time_index() % m_out_freq == 0) {
            coupled::write_netcdf(m_nc_filename, m_data);
        }
    }
};

} // namespace ops
} // namespace kynema_sgf::actuator

#endif /* COUPLED_LINE_OPS_H */
