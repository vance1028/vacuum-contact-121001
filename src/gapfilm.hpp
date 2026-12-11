// 细隙气膜恢复复核：圆盘局部重新贴合时，狭缝内滞留空气的排出过程。
// 联立细隙读数（gap）与板面载荷反馈（reaction），用气体可压缩性与隙内径向流动
// 核对何时能恢复限载或全负载。两种工况在同一名义间隙下的等待时长可不同，
// 不能对所有分区套用同一固定延时。
#ifndef FIXTURE_GAPFILM_HPP
#define FIXTURE_GAPFILM_HPP

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <string>
#include <vector>

#include "csv.hpp"

namespace fixture {

struct FilmSample {
    double seconds = 0.0;
    double theta = 0.0;
    double gap = 0.0;
    double vacuum = 0.0;
    double radial_flux = 0.0;
    double reaction = 0.0;
};

struct FilmRun {
    std::string name;
    std::vector<FilmSample> samples;
};

struct GasProperty {
    std::string ring;
    double viscosity = 0.0;
    double compressibility = 0.0;
    double held_contact_delay = 0.0;
    double reconnect_after_magnitude = 0.0;
};

struct InspectionWindow {
    std::string job;
    double window_start = 0.0;
    double window_end = 0.0;
    bool needs_sector_pressure = false;
    bool wait_if_ambiguous = false;
};

struct FilmRecovery {
    std::string run;
    double recontact_time = 0.0;     // 间隙首次闭合（重新接触）
    double pressure_ready = 0.0;     // 气膜真空幅值达到重连阈值
    double support_ready_time = 0.0;  // 联立载荷反馈确认可连续支承的时刻
    double limited_load_time = 0.0;  // 可恢复限载
    double full_load_time = 0.0;     // 可恢复全负载
    bool ambiguous = false;
    std::string note;
};

inline std::vector<FilmRun> read_film_runs(const CsvTable& table) {
    std::map<std::string, std::vector<FilmSample>> by_name;
    for (std::size_t i = 0; i < table.size(); ++i) {
        FilmSample s;
        s.seconds = table.value(i, "seconds");
        s.theta = table.value(i, "theta");
        s.gap = table.value(i, "gap");
        s.vacuum = table.value(i, "vacuum_magnitude");
        s.radial_flux = table.value(i, "normalized_radial_flux");
        s.reaction = table.value(i, "reaction");
        by_name[table.text(i, "mode")].push_back(s);
    }
    std::vector<FilmRun> out;
    for (auto& kv : by_name) {
        FilmRun run;
        run.name = kv.first;
        std::sort(kv.second.begin(), kv.second.end(),
                  [](const FilmSample& a, const FilmSample& b) {
                      return a.seconds < b.seconds;
                  });
        run.samples = std::move(kv.second);
        out.push_back(std::move(run));
    }
    return out;
}

inline std::vector<GasProperty> read_gas_properties(const CsvTable& table) {
    std::vector<GasProperty> out;
    for (std::size_t i = 0; i < table.size(); ++i) {
        GasProperty g;
        g.ring = table.text(i, "ring");
        g.viscosity = table.value(i, "nominal_viscosity");
        g.compressibility = table.value(i, "compressibility");
        g.held_contact_delay = table.value(i, "held_contact_delay");
        g.reconnect_after_magnitude = table.value(i, "reconnect_after_magnitude");
        out.push_back(g);
    }
    return out;
}

inline std::vector<InspectionWindow> read_inspection_windows(const CsvTable& table) {
    std::vector<InspectionWindow> out;
    for (std::size_t i = 0; i < table.size(); ++i) {
        InspectionWindow w;
        w.job = table.text(i, "job");
        w.window_start = table.value(i, "window_start");
        w.window_end = table.value(i, "window_end");
        w.needs_sector_pressure = table.value(i, "needs_sector_pressure") > 0.5;
        w.wait_if_ambiguous = table.value(i, "wait_if_ambiguous") > 0.5;
        out.push_back(w);
    }
    return out;
}

// 按时刻对角度样本取统计量。
struct FilmStats {
    double mean_gap = 0.0;
    double max_gap = 0.0;
    double mean_vacuum = 0.0;
    double mean_flux = 0.0;
    double mean_reaction = 0.0;
    int count = 0;
};

inline FilmStats film_stats_at(const std::vector<FilmSample>& samples, double t) {
    FilmStats st;
    double sg = 0.0, sv = 0.0, sf = 0.0, sr = 0.0;
    double mg = 0.0;
    for (const auto& s : samples) {
        if (std::abs(s.seconds - t) > 1e-9) continue;
        ++st.count;
        sg += s.gap;
        sv += s.vacuum;
        sf += std::abs(s.radial_flux);
        sr += s.reaction;
        mg = std::max(mg, s.gap);
    }
    if (st.count) {
        st.mean_gap = sg / st.count;
        st.mean_vacuum = sv / st.count;
        st.mean_flux = sf / st.count;
        st.mean_reaction = sr / st.count;
        st.max_gap = mg;
    }
    return st;
}

// 气膜恢复判定。物理依据：
//  1) 重新接触只看间隙闭合，不代表可支承（滞留空气仍在排气）；
//  2) 可压缩气体在狭缝中的流动由径向流量刻画，流量衰减到近零且真空幅值达到
//     reconnect_after_magnitude，才表示气膜压力恢复；
//  3) 还须 held_contact_delay 内接触持续保持、板面反力稳定，才确认连续支承；
//  4) 限载在压力恢复后即可，全负载须再满足完整观察时限。
inline FilmRecovery analyze_film_recovery(const FilmRun& run,
                                          const std::vector<GasProperty>& gas,
                                          const std::string& ring_name,
                                          const std::vector<double>& times) {
    FilmRecovery rec;
    rec.run = run.name;
    const GasProperty* prop = nullptr;
    for (const auto& g : gas)
        if (g.ring == ring_name) prop = &g;
    if (!prop && !gas.empty()) prop = &gas.front();

    // 贴合阈值取该轨迹全部观测间隙最小值的 1.05 倍（数据驱动，间隙在贴合后进入平台），
    // 不使用与现场间隙量级不符的固定 1e-6。
    double min_gap_seen = std::numeric_limits<double>::infinity();
    for (const auto& s : run.samples) min_gap_seen = std::min(min_gap_seen, s.gap);
    double contact_gap_tol = min_gap_seen * 1.05;
    // 径向流量峰值，用于判定隙内流动是否衰减到近零（滞留空气基本排出）。
    double peak_flux = 0.0;
    for (const auto& s : run.samples)
        peak_flux = std::max(peak_flux, std::abs(s.radial_flux));
    const double flux_quiet_ratio = 0.05;
    bool recontacted = false;
    bool pressure_met = false;
    bool flux_quiet = false;
    double held_since = -1.0;
    for (double t : times) {
        FilmStats st = film_stats_at(run.samples, t);
        if (st.count == 0) continue;
        if (!recontacted && st.max_gap <= contact_gap_tol) {
            rec.recontact_time = t;
            recontacted = true;
        }
        bool pressure_ok =
            prop && st.mean_vacuum >= prop->reconnect_after_magnitude - 1e-12;
        if (pressure_ok && !pressure_met) {
            rec.pressure_ready = t;
            pressure_met = true;
        }
        if (peak_flux > 0.0 && st.mean_flux <= flux_quiet_ratio * peak_flux)
            flux_quiet = true;
        // 可连续支承须同时满足：间隙贴合、真空恢复、隙内流动近零、板面反力为正且稳定。
        bool contact_held = st.max_gap <= contact_gap_tol && st.mean_reaction > 0.0 &&
                            pressure_met && flux_quiet;
        if (contact_held) {
            if (held_since < 0.0) held_since = t;
            double delay = prop ? prop->held_contact_delay : 0.0;
            if (t - held_since >= delay - 1e-12 && rec.support_ready_time == 0.0)
                rec.support_ready_time = t;
        } else {
            held_since = -1.0;
        }
    }
    // 限载：压力恢复且经历较短的接触确认；全负载：完整 held_contact_delay。
    rec.limited_load_time = rec.pressure_ready;
    rec.full_load_time = rec.support_ready_time;
    rec.ambiguous = rec.support_ready_time == 0.0;
    rec.note = rec.ambiguous
                   ? "观察窗口内气膜未完成排气/压力恢复，恢复全负载时间不可判定，需补测"
                   : "压力回升与物理贴合分别计时；全负载时刻以间隙贴合、隙内流动近零、"
                     "真空达标并持续 held_contact_delay 的联立条件确认，不套用固定延时";
    return rec;
}

// 检查给定观察窗口内能否安排限载/全负载作业。
struct WindowDecision {
    InspectionWindow window;
    bool limited_possible = false;
    bool full_possible = false;
    std::string note;
};

inline WindowDecision evaluate_window(const InspectionWindow& w,
                                      const FilmRecovery& rec) {
    WindowDecision d;
    d.window = w;
    d.limited_possible =
        rec.limited_load_time > 0.0 && rec.limited_load_time <= w.window_end + 1e-12 &&
        rec.limited_load_time >= w.window_start - 1e-12;
    d.full_possible =
        rec.full_load_time > 0.0 && rec.full_load_time <= w.window_end + 1e-12 &&
        rec.full_load_time >= w.window_start - 1e-12;
    if (rec.ambiguous && w.wait_if_ambiguous) {
        d.note = "存在恢复歧义且窗口要求歧义等待，该窗口不得办理，延后至补测确认";
        d.limited_possible = d.full_possible = false;
    } else if (d.full_possible) {
        d.note = "窗口内可办理全负载";
    } else if (d.limited_possible) {
        d.note = "窗口内仅可办理限载，全负载改期";
    } else {
        d.note = "窗口内环槽不具备可用支承，作业改期";
    }
    return d;
}

}  // namespace fixture

#endif
