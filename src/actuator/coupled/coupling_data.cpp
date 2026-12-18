#include <algorithm>
#include <cmath>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <nlohmann/json.hpp>

#include "src/actuator/coupled/coupling_data.H"
#include "src/actuator/Actuator.H"
#include "src/actuator/ActuatorModel.H"
#include "src/actuator/coupled/CoupledPoints.H"
#include "src/core/SimTime.H"
#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace kynema_sgf::actuator::coupling {

namespace {

constexpr int message_version = 1;
constexpr auto units = "SI";
constexpr auto frame = "global";

struct TimedList
{
    amrex::Real time;
    VecList values;
};

struct Update
{
    CoupledPoints* points;
    TimedList positions;
    std::optional<TimedList> force;
};

void require(const bool condition, const std::string& message)
{
    if (!condition) {
        throw std::invalid_argument("Coupled actuator data: " + message);
    }
}

std::vector<ActuatorModel*> coupled_actuators(const Actuator* act)
{
    return (act != nullptr) ? act->coupled_actuators()
                            : std::vector<ActuatorModel*>{};
}

nlohmann::json to_json(const VecList& list)
{
    auto out = nlohmann::json::array();
    for (const auto& vec : list) {
        out.push_back(
            {static_cast<double>(vec.x()), static_cast<double>(vec.y()),
             static_cast<double>(vec.z())});
    }
    return out;
}

amrex::Real read_number(const nlohmann::json& value, const std::string& name)
{
    require(value.is_number(), name + " must be a number");
    const auto number = value.get<double>();
    require(std::isfinite(number), name + " must be finite");
    return static_cast<amrex::Real>(number);
}

const nlohmann::json& entry(
    const nlohmann::json& data, const std::string& key, const std::string& who)
{
    require(data.contains(key), who + " has no \"" + key + "\"");
    return data.at(key);
}

/* Read a list and its time
 *
 *  A time equal to ``last_time`` up to round-off becomes it, so that the data
 *  replace the last; an earlier time is refused.
 */
TimedList read_list(
    const nlohmann::json& data,
    const std::string& key,
    const std::string& time_key,
    const std::string& who,
    const int num_pts,
    const std::optional<amrex::Real> last_time)
{
    TimedList out;
    out.time = read_number(entry(data, time_key, who), who + " " + time_key);
    if (last_time) {
        const auto tol =
            1.0e-10_rt * amrex::max<amrex::Real>(1.0_rt, std::abs(*last_time));
        require(
            out.time >= *last_time - tol,
            who + " " + time_key + " goes back in time");
        if (out.time <= *last_time + tol) {
            out.time = *last_time;
        }
    }
    const auto& values = entry(data, key, who);
    require(
        values.is_array() && (static_cast<int>(values.size()) == num_pts),
        who + " needs " + std::to_string(num_pts) + " entries in \"" + key +
            "\"");
    out.values.reserve(num_pts);
    for (const auto& value : values) {
        require(
            value.is_array() && (value.size() == AMREX_SPACEDIM),
            who + " needs 3 components per point in \"" + key + "\"");
        out.values.push_back(
            {read_number(value[0], who + " " + key),
             read_number(value[1], who + " " + key),
             read_number(value[2], who + " " + key)});
    }
    return out;
}

void check_bounds(
    const VecList& positions, const ActInfo& info, const std::string& who)
{
    require(
        std::ranges::all_of(
            positions,
            [&](const auto& pos) {
                return info.bound_box.contains(pos.data());
            }),
        who + " has points outside of its bounding box");
}

Update read_update(
    ActuatorModel& model, const nlohmann::json& data, const std::string& who)
{
    auto& points = *model.coupled_points();
    Update update{
        &points,
        read_list(
            data, "positions", "position_time", who, points.num_pts,
            points.has_positions()
                ? std::optional<amrex::Real>(points.positions.time_n())
                : std::nullopt),
        std::nullopt};
    check_bounds(update.positions.values, model.info(), who);
    if (data.contains("forces") || data.contains("force_time")) {
        update.force = read_list(
            data, "forces", "force_time", who, points.num_pts,
            points.has_force ? std::optional<amrex::Real>(points.force_time)
                             : std::nullopt);
    }
    return update;
}

} // namespace

bool needs_positions(const Actuator* act)
{
    return std::ranges::any_of(coupled_actuators(act), [](auto* model) {
        return !model->coupled_points()->has_positions();
    });
}

nlohmann::json description(const Actuator* act, const SimTime& time)
{
    const auto coupled = coupled_actuators(act);
    if (coupled.empty()) {
        return nullptr;
    }
    auto list = nlohmann::json::array();
    for (auto* model : coupled) {
        list.push_back(
            {{"label", model->label()},
             {"num_points", model->coupled_points()->num_pts}});
    }
    return {
        {"version", message_version},
        {"provider", "Kynema-SGF"},
        {"units", units},
        {"frame", frame},
        {"step", time.time_index()},
        {"time", static_cast<double>(time.new_time())},
        {"time_step", static_cast<double>(time.delta_t())},
        {"actuators", list}};
}

nlohmann::json sampled_fluid(const Actuator* act)
{
    auto list = nlohmann::json::array();
    for (auto* model : coupled_actuators(act)) {
        const auto& points = *model->coupled_points();
        if (!points.has_sample) {
            continue;
        }
        auto densities = nlohmann::json::array();
        for (const auto rho : points.sample_density) {
            densities.push_back(static_cast<double>(rho));
        }
        list.push_back(
            {{"label", model->label()},
             {"time", static_cast<double>(points.sample_time)},
             {"positions", to_json(points.sample_pos)},
             {"velocities", to_json(points.sample_vel)},
             {"densities", densities}});
    }
    if (list.empty()) {
        return nullptr;
    }
    return {
        {"version", message_version},
        {"units", units},
        {"frame", frame},
        {"actuators", list}};
}

void receive(const Actuator* act, const nlohmann::json& data)
{
    if (data.is_null()) {
        return;
    }
    const auto coupled = coupled_actuators(act);
    require(
        !coupled.empty(), "received, but no actuator has the type CoupledLine");
    require(data.is_object(), "the message must be an object");
    const auto& version = entry(data, "version", "the message");
    require(
        version.is_number_integer() && (version == message_version),
        "the version must be " + std::to_string(message_version));
    require(data.value("units", nlohmann::json(units)) == units, "units");
    require(data.value("frame", nlohmann::json(frame)) == frame, "frame");
    const auto& list = entry(data, "actuators", "the message");
    require(list.is_array() && !list.empty(), "\"actuators\" must be a list");

    // Read everything before changing anything
    std::vector<Update> updates;
    std::set<std::string> labels;
    for (const auto& item : list) {
        require(item.is_object(), "each actuator must be an object");
        const auto& label_data = entry(item, "label", "an actuator");
        require(label_data.is_string(), "a label must be a string");
        const auto label = label_data.get<std::string>();
        const auto model = std::ranges::find_if(
            coupled, [&](auto* ac) { return ac->label() == label; });
        require(
            model != coupled.end(),
            "no actuator of type CoupledLine has the label " + label);
        require(labels.insert(label).second, label + " is given twice");
        updates.push_back(read_update(**model, item, label));
    }
    for (auto& update : updates) {
        auto& points = *update.points;
        points.positions.record(update.positions.values, update.positions.time);
        if (update.force) {
            points.force = std::move(update.force->values);
            points.force_time = update.force->time;
            points.has_force = true;
        }
    }
}

} // namespace kynema_sgf::actuator::coupling
