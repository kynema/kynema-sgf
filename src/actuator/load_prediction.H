#ifndef LOAD_PREDICTION_H
#define LOAD_PREDICTION_H

#include <istream>
#include <limits>
#include <ostream>
#include <string>
#include "src/actuator/actuator_restart.H"
#include "src/actuator/actuator_types.H"
#include "AMReX_REAL.H"
#include "AMReX_Vector.H"

/* Load prediction of the Kynema-FMB FSI algorithm (actuator-line CFD)
 *
 *  Loads at t^{n+1} by first-order extrapolation from t^n and t^{n-1}:
 *
 *    f^{n+1} = f^n + r (f^n - f^{n-1}),  r = dt^{n+1} / dt^n
 *
 *  The structure (Kynema-FMB) advances with f^{n+1}; the fluid with the
 *  force at t^{n+1/2}, (f^n + f^{n+1}) / 2 = f^n + r/2 (f^n - f^{n-1}).
 */
namespace kynema_sgf::actuator {

// Weight of f^n - f^{n-1} in the load at t^n + frac * dt^{n+1}
inline amrex::Real extrapolation_weight(
    const amrex::Real frac,
    const amrex::Real dt_new,
    const amrex::Real time_n,
    const amrex::Real time_nm1)
{
    return frac * dt_new / (time_n - time_nm1);
}

/* Loads of the last two steps: f^n and f^{n-1}, with their times
 *
 *  Recording at a new time shifts f^n to f^{n-1}; at the time of f^n
 *  (repeated load computation: first step, restart) replaces f^n.
 */
class LoadHistory
{
public:
    void record(const VecList& force, const amrex::Real time)
    {
        if (m_has_n && (time > m_time_n)) {
            m_force_nm1 = m_force_n;
            m_time_nm1 = m_time_n;
            m_has_nm1 = true;
        }
        m_force_n = force;
        m_time_n = time;
        m_has_n = true;
        if (m_has_nm1 && (m_force_nm1.size() != m_force_n.size())) {
            m_has_nm1 = false;
        }
    }

    // Both loads, at distinct times
    [[nodiscard]] bool can_extrapolate() const
    {
        return m_has_n && m_has_nm1 && (m_time_n > m_time_nm1);
    }

    /* Loads at t^n + frac * dt_new into ``out``: frac = 1/2 for the fluid
     *  (t^{n+1/2}), 1 for the structure (t^{n+1}); f^n without f^{n-1}
     */
    void extrapolate(
        const amrex::Real frac, const amrex::Real dt_new, VecList& out) const
    {
        out = m_force_n;
        if (!can_extrapolate()) {
            return;
        }
        const auto w = extrapolation_weight(frac, dt_new, m_time_n, m_time_nm1);
        for (int i = 0; i < static_cast<int>(out.size()); ++i) {
            out[i] = out[i] + (w * (m_force_n[i] - m_force_nm1[i]));
        }
    }

    void reset() { *this = LoadHistory(); }

    [[nodiscard]] const VecList& force_n() const { return m_force_n; }
    [[nodiscard]] const VecList& force_nm1() const { return m_force_nm1; }
    [[nodiscard]] amrex::Real time_n() const { return m_time_n; }
    [[nodiscard]] amrex::Real time_nm1() const { return m_time_nm1; }

    /* Checkpoint at time ``chk_time``: the loads before it, as a restart
     *  records those of ``chk_time`` next. Normally these are the last; when
     *  the last are of ``chk_time`` already (received during the step), those
     *  before them are needed too.
     */
    void write(std::ostream& os, const amrex::Real chk_time) const
    {
        const bool both =
            can_extrapolate() &&
            (m_time_n > chk_time - (1.0e-3_rt * (m_time_n - m_time_nm1)));
        restart::write_value(os, "has_load", both ? 2 : (m_has_n ? 1 : 0));
        if (both) {
            restart::write_reals(
                os, "old_load_time", amrex::Vector<amrex::Real>{m_time_nm1});
            restart::write_list(os, "old_load", m_force_nm1);
        }
        if (m_has_n) {
            restart::write_reals(
                os, "load_time", amrex::Vector<amrex::Real>{m_time_n});
            restart::write_list(os, "load", m_force_n);
        }
    }

    /* Read what write wrote; False, with nothing changed, when it does not
     *  fit (another number of points)
     */
    bool read(std::istream& is, const int num_points)
    {
        int has_n = 0;
        if (!restart::read_value(is, "has_load", has_n)) {
            return false;
        }
        LoadHistory hist;
        if (has_n != 0) {
            amrex::Vector<amrex::Real> time(1);
            VecList force(num_points);
            if (has_n > 1) {
                if (!restart::read_reals(is, "old_load_time", time) ||
                    !restart::read_list(is, "old_load", force)) {
                    return false;
                }
                hist.record(force, time[0]);
            }
            if (!restart::read_reals(is, "load_time", time) ||
                !restart::read_list(is, "load", force)) {
                return false;
            }
            hist.record(force, time[0]);
        }
        *this = hist;
        return true;
    }

    // Flat copy of the whole history (broadcast to ranks joining an
    // actuator)
    void pack(amrex::Vector<amrex::Real>& buf) const
    {
        buf.push_back(m_has_n ? 1.0_rt : 0.0_rt);
        buf.push_back(m_has_nm1 ? 1.0_rt : 0.0_rt);
        buf.push_back(m_time_n);
        buf.push_back(m_time_nm1);
        buf.push_back(static_cast<amrex::Real>(m_force_n.size()));
        buf.push_back(static_cast<amrex::Real>(m_force_nm1.size()));
        for (const auto* list : {&m_force_n, &m_force_nm1}) {
            for (const auto& f : *list) {
                buf.push_back(f.x());
                buf.push_back(f.y());
                buf.push_back(f.z());
            }
        }
    }

    // Inverse of pack, from ``pos``; returns the position after it
    int unpack(const amrex::Vector<amrex::Real>& buf, int pos)
    {
        m_has_n = buf[pos++] > 0.5_rt;
        m_has_nm1 = buf[pos++] > 0.5_rt;
        m_time_n = buf[pos++];
        m_time_nm1 = buf[pos++];
        m_force_n.resize(static_cast<int>(buf[pos++]));
        m_force_nm1.resize(static_cast<int>(buf[pos++]));
        for (auto* list : {&m_force_n, &m_force_nm1}) {
            for (auto& f : *list) {
                f = vs::Vector{buf[pos], buf[pos + 1], buf[pos + 2]};
                pos += 3;
            }
        }
        return pos;
    }

private:
    VecList m_force_n;
    VecList m_force_nm1;
    amrex::Real m_time_n{std::numeric_limits<amrex::Real>::lowest()};
    amrex::Real m_time_nm1{std::numeric_limits<amrex::Real>::lowest()};
    bool m_has_n{false};
    bool m_has_nm1{false};
};

/* The force a source op spreads into the fluid for the step from the
 *  current time: f^{n+1/2} with load prediction, else f^n
 *
 *  Records ``force`` (f^n) at the current time first, or at ActInfo::load_time
 *  when the loads have a time of their own. Returns ``force`` or
 *  ``fluid_force_out``.
 */
template <typename DataType>
const VecList* fluid_force(
    DataType& data,
    LoadHistory& history,
    const VecList& force,
    VecList& fluid_force_out)
{
    const auto& time = data.sim().time();
    const auto& info = data.info();
    if (!info.has_loads) {
        return &force;
    }
    history.record(force, info.load_time.value_or(time.current_time()));
    if (info.load_accuracy != LoadAccuracy::second) {
        return &force;
    }
    if (info.load_time) {
        // One prediction from the time of the loads to t^{n+1/2}
        const auto time_half = time.current_time() + (0.5_rt * time.delta_t());
        history.extrapolate(
            1.0_rt, time_half - *info.load_time, fluid_force_out);
        return &fluid_force_out;
    }
    history.extrapolate(0.5_rt, time.delta_t(), fluid_force_out);
    return &fluid_force_out;
}

} // namespace kynema_sgf::actuator

#endif /* LOAD_PREDICTION_H */
