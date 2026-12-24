#ifndef ACTUATORMODEL_H
#define ACTUATORMODEL_H

#include "src/core/Factory.H"
#include "src/actuator/actuator_types.H"
#include "src/actuator/actuator_ops.H"
#include "src/actuator/ActSrcLineOp.H"
#include "src/actuator/turbine/ActSrcDiskOp_Turbine.H"
#include "src/actuator/disk/ActSrcDiskOp.H"
#include "src/actuator/ActParser.H"
#include "src/actuator/actuator_restart.H"
#include "src/actuator/load_prediction.H"
#include "src/actuator/coupled/CoupledPoints.H"

#include <fstream>
#include <type_traits>

namespace kynema_sgf {

class CFDSim;

namespace actuator {

/* Abstract representation of an actuator source in the flow field.
 *
 *  This class is intended to represent a single object (e.g., turbine, fixed
 *  wing) that exists in the computational domain. A collection of source
 *  objects (e.g., turbines in a wind farm) is modeled using the
 *  kynema_sgf::Actuator physics class that holds a collection of instances of
 *  ActuatorModel and coordinates their work. Actuator physics-level methods
 *  handle the collection (e.g., Actuator::sample_fields()); ActuatorModel
 *  methods such as ActuatorModel::update_fields() handle one instance and
 *  dispatch to its actuator-type operations.
 */
class ActuatorModel
    : public Factory<ActuatorModel, CFDSim&, const std::string&, const int>
{
public:
    static std::string base_identifier() { return "ActuatorModel"; }

    ~ActuatorModel() override = default;

    [[nodiscard]] virtual const std::string& label() const = 0;

    [[nodiscard]] virtual int id() const = 0;

    [[nodiscard]] virtual const ActInfo& info() const = 0;

    virtual ActInfo& info() = 0;

    virtual void read_inputs(const utils::ActParser&) = 0;

    virtual void determine_influenced_procs() = 0;

    virtual void determine_root_proc(amrex::Vector<int>&) = 0;

    virtual void init_actuator_source() = 0;

    [[nodiscard]] virtual int num_velocity_points() const = 0;

    virtual void update_positions(VecSlice&) = 0;

    virtual void update_fields(const VecSlice&, const RealSlice&) = 0;

    virtual void prescribe_model_motion() = 0;

    virtual void compute_loads() = 0;

    virtual void predict_loads() = 0;

    virtual void advance_model() = 0;

    virtual void communicate_model_data() = 0;

    // Restart state from before the post-advance load computation
    virtual void stage_checkpoint() = 0;

    virtual void prepare_source_term_data() = 0;

    virtual void compute_source_term(
        int lev, const amrex::MFIter& mfi, const amrex::Geometry& geom) = 0;

    virtual void prepare_outputs(const std::string&) = 0;

    virtual void write_outputs() = 0;

    [[nodiscard]] virtual amrex::Vector<ActuatorRefinementGeometry>
    refinement_geometries(amrex::Real time) const = 0;

    [[nodiscard]] virtual std::optional<motion::RigidTransform>
    reference_frame(amrex::Real time) const = 0;

    virtual void write_checkpoint(const std::string&) = 0;

    /* Load history from the restart checkpoint (root); False when the
     *  checkpoint has none that fits
     */
    virtual bool read_load_history(const std::string& chkname) = 0;

    // Load history of the root to all ranks (collective)
    virtual void broadcast_load_history() = 0;

    // Load accuracy unless the inputs say otherwise
    [[nodiscard]] virtual LoadAccuracy default_load_accuracy() const = 0;

    // Whether the model has the mixed load accuracy
    [[nodiscard]] virtual bool has_mixed_load_accuracy() const = 0;

    // Data exchanged with another module of a coupled simulation; null for
    // actuators with a model of their own
    virtual CoupledPoints* coupled_points() { return nullptr; }
};

// File of the load history of an actuator in a checkpoint
inline std::string load_history_label(const std::string& label)
{
    return label + ".loads";
}

/* Concrete implementation of the ActuatorModel for different actuator types. */
template <typename ActTrait, typename SrcTrait = ActSrcLine>
class ActModel : public ActuatorModel::Register<ActModel<ActTrait, SrcTrait>>
{
private:
    // Instance that holds all data related to a particular actuator type
    typename ActTrait::DataType m_data;

    // Source computation operator
    ops::ActSrcOp<ActTrait, SrcTrait> m_src_op;

    // Outputs processor
    ops::ProcessOutputsOp<ActTrait, SrcTrait> m_out_op;

public:
    static std::string identifier()
    {
        return ActTrait::identifier() + SrcTrait::identifier();
    }

    ActModel(CFDSim& sim, const std::string& label, const int id)
        : m_data(sim, label, id), m_src_op(m_data), m_out_op(m_data)
    {
        m_data.info().load_accuracy =
            ops::LoadAccuracyTraits<ActTrait>::default_accuracy;
    }

    // Return the unique identifier (name) for this instance
    [[nodiscard]] const std::string& label() const override
    {
        return m_data.info().label;
    }

    // Return the unique tag (integer ID) for this instance
    [[nodiscard]] int id() const override { return m_data.info().id; }

    // Return the core info object for this actuator instance
    [[nodiscard]] const ActInfo& info() const override { return m_data.info(); }

    // Return the core info object for this actuator instance
    ActInfo& info() override { return m_data.info(); }

    // Return the meta info object for this actuator instance
    [[nodiscard]] const auto& meta() const { return m_data.meta(); }

    // Return the actuator grid for inspection and diagnostics
    [[nodiscard]] const auto& grid() const { return m_data.grid(); }

    void read_inputs(const utils::ActParser& pp) override
    {
        ops::ReadInputsOp<ActTrait, SrcTrait>()(m_data, pp);
        m_out_op.read_io_options(pp);
    }

    void determine_influenced_procs() override
    {
        ops::determine_influenced_procs<ActTrait>(m_data);
    }

    void determine_root_proc(amrex::Vector<int>& act_proc_count) override;

    [[nodiscard]] int num_velocity_points() const override;

    void update_positions(VecSlice& pos) override
    {
        ops::UpdatePosOp<ActTrait, SrcTrait>()(m_data);
        const auto& vpos = m_data.grid().vel_pos;
        std::copy(vpos.begin(), vpos.end(), pos.begin());
    }

    void update_fields(const VecSlice& vel, const RealSlice& density) override
    {
        std::copy(vel.begin(), vel.end(), m_data.grid().vel.begin());
        std::copy(
            density.begin(), density.end(), m_data.grid().density.begin());
        ops::UpdateFieldsOp<ActTrait, SrcTrait>()(m_data);
    }

    void prescribe_model_motion() override
    {
        ops::PrescribeModelMotionOp<ActTrait, SrcTrait>()(m_data);
    }

    void compute_loads() override
    {
        ops::ComputeLoadsOp<ActTrait, SrcTrait>()(m_data);
    }

    void predict_loads() override
    {
        ops::PredictLoadsOp<ActTrait, SrcTrait>()(m_data);
    }

    void advance_model() override
    {
        ops::AdvanceModelOp<ActTrait, SrcTrait>()(m_data);
    }

    void communicate_model_data() override
    {
        ops::CommunicateModelDataOp<ActTrait, SrcTrait>()(m_data);
    }

    void stage_checkpoint() override
    {
        ops::stage_checkpoint<ActTrait>(m_data);
    }

    void prepare_source_term_data() override { m_src_op.setup_op(); }

    void compute_source_term(
        const int lev,
        const amrex::MFIter& mfi,
        const amrex::Geometry& geom) override
    {
        m_src_op(lev, mfi, geom);
    }

    void prepare_outputs(const std::string& out_dir) override
    {
        m_out_op.prepare_outputs(out_dir);
    }

    void write_outputs() override { m_out_op.write_outputs(); }

    [[nodiscard]] amrex::Vector<ActuatorRefinementGeometry>
    refinement_geometries(const amrex::Real time) const override
    {
        return ops::RefinementGeometryOp<ActTrait, SrcTrait>()(m_data, time);
    }

    [[nodiscard]] std::optional<motion::RigidTransform>
    reference_frame(const amrex::Real time) const override
    {
        return ops::ReferenceFrameOp<ActTrait, SrcTrait>()(m_data, time);
    }

    void write_checkpoint(const std::string& chkname) override
    {
        ops::write_checkpoint<ActTrait>(m_data, chkname);
        write_load_history(chkname);
    }

    bool read_load_history(const std::string& chkname) override;

    void broadcast_load_history() override;

    [[nodiscard]] LoadAccuracy default_load_accuracy() const override
    {
        return ops::LoadAccuracyTraits<ActTrait>::default_accuracy;
    }

    [[nodiscard]] bool has_mixed_load_accuracy() const override
    {
        return ops::LoadAccuracyTraits<ActTrait>::has_mixed;
    }

    CoupledPoints* coupled_points() override
    {
        if constexpr (
            std::is_base_of_v<CoupledPoints, typename ActTrait::MetaType>) {
            return &m_data.meta();
        } else {
            return nullptr;
        }
    }

private:
    // Load history with each CFD checkpoint (root)
    void write_load_history(const std::string& chkname);

public:
    void init_actuator_source() override
    {
        ops::InitDataOp<ActTrait, SrcTrait>()(m_data);
        m_src_op.initialize();
    }
};

template <typename ActTrait, typename SrcTrait>
void ActModel<ActTrait, SrcTrait>::write_load_history(
    const std::string& chkname)
{
    const auto& info = m_data.info();
    if (!info.is_root_proc) {
        return;
    }
    const auto label = load_history_label(info.label);
    auto os =
        restart::create_file(chkname, label, m_data.sim().time().new_time());
    const auto histories = m_src_op.load_histories();
    restart::write_value(
        os, "num_load_histories", static_cast<int>(histories.size()));
    for (const auto* hist : histories) {
        restart::write_value(
            os, "num_points", static_cast<int>(hist->force_n().size()));
        hist->write(os, m_data.sim().time().new_time());
    }
    ops::write_model_load_history<ActTrait>(m_data, os);
    restart::close_file(os, chkname, label);
}

template <typename ActTrait, typename SrcTrait>
bool ActModel<ActTrait, SrcTrait>::read_load_history(const std::string& chkname)
{
    std::ifstream is;
    if (!restart::open_file(
            is, chkname, load_history_label(m_data.info().label),
            m_data.sim().time().current_time())) {
        return false;
    }
    auto histories = m_src_op.load_histories();
    int num = 0;
    if (!restart::read_value(is, "num_load_histories", num) ||
        (num != static_cast<int>(histories.size()))) {
        return false;
    }
    // Read into copies; nothing changes unless all fit
    amrex::Vector<LoadHistory> read_hist(num);
    for (int i = 0; i < num; ++i) {
        int npts = 0;
        if (!restart::read_value(is, "num_points", npts) ||
            !read_hist[i].read(is, npts)) {
            return false;
        }
    }
    if (!ops::read_model_load_history<ActTrait>(m_data, is)) {
        return false;
    }
    for (int i = 0; i < num; ++i) {
        *histories[i] = read_hist[i];
    }
    return true;
}

template <typename ActTrait, typename SrcTrait>
void ActModel<ActTrait, SrcTrait>::broadcast_load_history()
{
    const int root = m_data.info().root_proc;
    auto histories = m_src_op.load_histories();
    amrex::Vector<amrex::Real> buf;
    if (amrex::ParallelDescriptor::MyProc() == root) {
        for (const auto* hist : histories) {
            hist->pack(buf);
        }
    }
    int nbuf = static_cast<int>(buf.size());
    amrex::ParallelDescriptor::Bcast(&nbuf, 1, root);
    buf.resize(nbuf);
    amrex::ParallelDescriptor::Bcast(buf.data(), nbuf, root);
    if (amrex::ParallelDescriptor::MyProc() != root) {
        int pos = 0;
        for (auto* hist : histories) {
            pos = hist->unpack(buf, pos);
        }
    }
}

template <typename ActTrait, typename SrcTrait>
void ActModel<ActTrait, SrcTrait>::determine_root_proc(
    amrex::Vector<int>& act_proc_count)
{
    ops::determine_root_proc<ActTrait>(m_data, act_proc_count);
    {
        // Sanity checks
        const auto& linfo = m_data.info();
        const auto& plist = linfo.procs;
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            linfo.root_proc > -1,
            "linfo.root_proc = " + std::to_string(linfo.root_proc));
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            plist.find(linfo.root_proc) != plist.end(),
            "linfo.root_proc = " + std::to_string(linfo.root_proc) +
                ", plist.size() = " + std::to_string(plist.size()));
    }
}

template <typename ActTrait, typename SrcTrait>
int ActModel<ActTrait, SrcTrait>::num_velocity_points() const
{
    const auto& linfo = m_data.info();
    auto& grid = m_data.grid();

    return (linfo.sample_vel_in_proc) ? grid.vel.size() : 0;
}

} // namespace actuator
} // namespace kynema_sgf

#endif /* ACTUATORMODEL_H */
