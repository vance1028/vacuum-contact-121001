// 密封转换时序：同一时钟下的独立环槽压力与接触（间隙）读数，
// 区分“刚刚重新接触”与“已重新形成可用支承”，并结合阻隔资格与已排刀具操作
// 给出各圈对下一道工序实际可用的时间段。
#ifndef FIXTURE_TRANSITION_HPP
#define FIXTURE_TRANSITION_HPP

#include <algorithm>
#include <cmath>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "csv.hpp"

namespace fixture {

struct PressureSample {
    double seconds = 0.0;
    std::string ring;
    double pressure = 0.0;
    double largest_gap = 0.0;
};

struct TraceProfile {
    std::string name;
    std::vector<PressureSample> samples;  // 已按时间排序
};

struct JoinRule {
    std::string ring;
    std::string neighbor;
    double minimum_work_pressure = 0.0;
    double barrier_gap = 0.0;
    double release_delay = 0.0;
};

struct AllowedAction {
    std::string action;
    double minimum_feedback_time = 0.0;
    std::vector<std::string> available_rings;
    bool uses_normal_load_window = false;
};

struct Commitment {
    std::string operation;
    double accepted_at = 0.0;
    double needed_at = 0.0;
    std::string required_ring;
    double restricted_tool_scale = 0.0;
    double full_tool_scale = 0.0;
    bool can_reclamp = false;
};

struct RingWindow {
    std::string ring;
    bool lost_support = false;       // 泄压过程中是否曾失去支持
    double leak_started = 0.0;       // 首次跌破工作压力/间隙超阈
    double recontact_time = 0.0;     // 间隙首次回到阻隔阈值内（刚刚重新接触）
    double support_ready_time = 0.0; // 压力恢复且持续观察时限后（可用支承）
    double pressure_recovered = 0.0; // 压力单独回到工作阈值的时刻
    std::vector<std::pair<double, double>> usable_intervals;
};

inline std::vector<TraceProfile> read_pressure_traces(const CsvTable& table) {
    std::map<std::string, std::vector<PressureSample>> by_name;
    for (std::size_t i = 0; i < table.size(); ++i) {
        PressureSample s;
        s.seconds = table.value(i, "seconds");
        s.ring = table.text(i, "ring");
        s.pressure = table.value(i, "pressure_magnitude");
        s.largest_gap = table.value(i, "largest_gap");
        by_name[table.text(i, "profile")].push_back(s);
    }
    std::vector<TraceProfile> out;
    for (auto& kv : by_name) {
        std::sort(kv.second.begin(), kv.second.end(),
                  [](const PressureSample& a, const PressureSample& b) {
                      return a.seconds < b.seconds;
                  });
        TraceProfile p;
        p.name = kv.first;
        p.samples = std::move(kv.second);
        out.push_back(std::move(p));
    }
    return out;
}

inline std::vector<JoinRule> read_join_rules(const CsvTable& table) {
    std::vector<JoinRule> rules;
    for (std::size_t i = 0; i < table.size(); ++i) {
        JoinRule r;
        r.ring = table.text(i, "ring");
        r.neighbor = table.text(i, "neighbor");
        r.minimum_work_pressure = table.value(i, "minimum_work_pressure");
        r.barrier_gap = table.value(i, "barrier_gap");
        r.release_delay = table.value(i, "release_delay");
        rules.push_back(r);
    }
    return rules;
}

inline std::vector<AllowedAction> read_allowed_actions(const CsvTable& table) {
    std::vector<AllowedAction> out;
    for (std::size_t i = 0; i < table.size(); ++i) {
        AllowedAction a;
        a.action = table.text(i, "action");
        a.minimum_feedback_time = table.value(i, "minimum_feedback_time");
        std::string rings = table.text(i, "available_rings");
        std::stringstream ss(rings);
        std::string token;
        while (std::getline(ss, token, '+'))
            if (!token.empty()) a.available_rings.push_back(token);
        a.uses_normal_load_window = table.value(i, "uses_normal_load_window") > 0.5;
        out.push_back(a);
    }
    return out;
}

inline std::vector<Commitment> read_commitments(const CsvTable& table) {
    std::vector<Commitment> out;
    for (std::size_t i = 0; i < table.size(); ++i) {
        Commitment c;
        c.operation = table.text(i, "operation");
        c.accepted_at = table.value(i, "accepted_at");
        c.needed_at = table.value(i, "needed_at");
        c.required_ring = table.text(i, "required_ring");
        c.restricted_tool_scale = table.value(i, "restricted_tool_scale");
        c.full_tool_scale = table.value(i, "full_tool_scale");
        c.can_reclamp = table.value(i, "can_reclamp") > 0.5;
        out.push_back(c);
    }
    return out;
}

// 对单个环槽的独立轨迹做时序判定。
// 规则：压力跌破工作阈值或间隙超过阻隔间隙 => 失密开始；
// 间隙首次回到阻隔间隙内 => 重新接触（不等于恢复支承）；
// 压力回到工作阈值后，还须持续满足 release_delay 的观察时限，才记为可用支承。
inline RingWindow analyze_ring_window(const std::string& ring,
                                      const std::vector<PressureSample>& samples,
                                      const std::vector<JoinRule>& rules) {
    RingWindow w;
    w.ring = ring;
    double work_pressure = 0.0;
    double barrier_gap = 0.0;
    double release_delay = 0.0;
    for (const auto& r : rules) {
        if (r.ring == ring) {
            work_pressure = r.minimum_work_pressure;
            barrier_gap = r.barrier_gap;
            release_delay = r.release_delay;
            break;
        }
    }
    bool was_leaking = false;
    bool recontacted = false;
    double pressure_back_since = -1.0;
    for (const auto& s : samples) {
        bool pressure_ok = s.pressure >= work_pressure - 1e-12;
        bool gap_ok = s.largest_gap <= barrier_gap + 1e-12;
        if (!pressure_ok || !gap_ok) {
            if (!was_leaking) {
                w.leak_started = s.seconds;
                was_leaking = true;
                w.lost_support = true;
            }
            pressure_back_since = -1.0;
        } else {
            if (was_leaking && !recontacted && gap_ok) {
                w.recontact_time = s.seconds;
                recontacted = true;
            }
            if (pressure_ok && gap_ok) {
                if (pressure_back_since < 0.0) {
                    pressure_back_since = s.seconds;
                    w.pressure_recovered = s.seconds;
                }
                if (recontacted &&
                    s.seconds - pressure_back_since >= release_delay - 1e-12 &&
                    w.support_ready_time == 0.0) {
                    w.support_ready_time = s.seconds;
                }
            }
        }
    }
    if (!was_leaking) {
        w.lost_support = false;
        double t0 = samples.empty() ? 0.0 : samples.front().seconds;
        double t1 = samples.empty() ? 0.0 : samples.back().seconds;
        w.support_ready_time = t0;
        w.recontact_time = t0;
        w.pressure_recovered = t0;
        // 全程密封：整个观测窗口都是可用支承时间区间。
        w.usable_intervals.emplace_back(t0, t1);
    } else if (w.support_ready_time > 0.0 && !samples.empty()) {
        // 经历失密后恢复：可用支承从确认时刻持续到观测结束（期间条件保持才计入）。
        double ready = w.support_ready_time;
        double end = samples.back().seconds;
        bool still_ok = true;
        for (const auto& s : samples) {
            if (s.seconds < ready) continue;
            bool ok = s.pressure >= work_pressure - 1e-12 &&
                      s.largest_gap <= barrier_gap + 1e-12;
            if (!ok) { still_ok = false; break; }
        }
        if (still_ok) w.usable_intervals.emplace_back(ready, end);
    }
    return w;
}

// 结合已接刀具操作，给出每个操作在当前时序证据下能否按时办理及改期建议。
struct ScheduleDecision {
    Commitment commitment;
    bool can_hold = false;
    bool restricted_only = false;  // 仅可办限载段
    double earliest_full_load = 0.0;
    std::string note;
};

inline std::vector<ScheduleDecision> schedule_commitments(
    const std::vector<Commitment>& commitments,
    const std::map<std::string, RingWindow>& windows,
    const std::vector<AllowedAction>& actions) {
    std::vector<ScheduleDecision> decisions;
    for (const auto& c : commitments) {
        ScheduleDecision d;
        d.commitment = c;
        auto it = windows.find(c.required_ring);
        double ready = (it != windows.end()) ? it->second.support_ready_time : 1e300;
        d.earliest_full_load = ready;
        bool ring_ready_by_need = ready <= c.needed_at + 1e-12;
        // 限载加工只要求隔离失密圈后内区仍有支承，查 allowed_actions 的隔离操作。
        const AllowedAction* isolated = nullptr;
        for (const auto& a : actions) {
            if (a.action == "isolated_outer") isolated = &a;
        }
        bool inner_ring_available = true;
        if (isolated) {
            inner_ring_available =
                std::find(isolated->available_rings.begin(),
                          isolated->available_rings.end(),
                          c.required_ring) != isolated->available_rings.end();
        }
        if (ring_ready_by_need) {
            d.can_hold = true;
            d.note = "所需环槽在 needed_at 前已重新形成可用支承，可按全幅载荷办理";
        } else if (inner_ring_available && c.can_reclamp) {
            d.restricted_only = true;
            d.note = "全幅窗口来不及；可在隔离失密外圈后按限载尺度 " +
                     std::to_string(c.restricted_tool_scale) +
                     " 办理内区工序，全幅操作改期至 " + std::to_string(ready);
        } else {
            d.can_hold = false;
            d.note = "所需环槽不能在 needed_at 前恢复可用支承且不可重夹，该操作必须改期至 " +
                     std::to_string(ready);
        }
        decisions.push_back(d);
    }
    return decisions;
}

}  // namespace fixture

#endif
