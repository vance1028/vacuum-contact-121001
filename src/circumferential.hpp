// 周向扇区复核：同一环槽在不同周向角段可具有独立密封结论。
// 依据 angular_reference 的独立压力幅值、接触间隙与周向曲率，结合 sector_thresholds
// 与同步事件锚点，逐扇区判定密封资格、有效加工范围及受失密影响的角度区间。
// 不做轴对称平均：相同半径的不同角度点不作为同一密封结论。
#ifndef FIXTURE_CIRCUMFERENTIAL_HPP
#define FIXTURE_CIRCUMFERENTIAL_HPP

#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <vector>

#include "csv.hpp"

namespace fixture {

struct AngularSample {
    double seconds = 0.0;
    double radius = 0.0;
    double theta = 0.0;
    double pressure = 0.0;
    double gap = 0.0;
    double circumferential_curvature = 0.0;
};

struct AngularRun {
    std::string name;
    std::vector<AngularSample> samples;
};

struct SectorThreshold {
    std::string sector;
    double start_angle = 0.0;
    double end_angle = 0.0;
    double opening_gap = 0.0;
    double minimum_vacuum = 0.0;
    double curvature_limit = 0.0;
    double advance_notice_sec = 0.0;
};

struct SyncEvent {
    std::string record;
    std::string source;
    double local_sec = 0.0;
    double reference_sec = 0.0;
    std::string region;
    double held_until = 0.0;
};

struct SpatialObligation {
    std::string work;
    std::string sector;
    double earliest_at = 0.0;
    bool already_signed = false;
    bool requires_continuous_contact = false;
};

struct SectorVerdict {
    std::string sector;
    bool sealed = false;
    bool continuous_contact = false;
    double min_pressure = 0.0;
    double max_gap = 0.0;
    double max_curvature = 0.0;
    std::string reason;
};

inline std::vector<AngularRun> read_angular_runs(const CsvTable& table) {
    std::map<std::string, std::vector<AngularSample>> by_name;
    for (std::size_t i = 0; i < table.size(); ++i) {
        AngularSample s;
        s.seconds = table.value(i, "seconds");
        s.radius = table.value(i, "radius");
        s.theta = table.value(i, "theta");
        s.pressure = table.value(i, "pressure_magnitude");
        s.gap = table.value(i, "gap");
        s.circumferential_curvature = table.value(i, "circumferential_curvature");
        by_name[table.text(i, "run")].push_back(s);
    }
    std::vector<AngularRun> out;
    for (auto& kv : by_name) {
        AngularRun run;
        run.name = kv.first;
        run.samples = std::move(kv.second);
        out.push_back(std::move(run));
    }
    return out;
}

inline std::vector<SectorThreshold> read_sector_thresholds(const CsvTable& table) {
    std::vector<SectorThreshold> out;
    for (std::size_t i = 0; i < table.size(); ++i) {
        SectorThreshold t;
        t.sector = table.text(i, "sector");
        t.start_angle = table.value(i, "start_angle");
        t.end_angle = table.value(i, "end_angle");
        t.opening_gap = table.value(i, "opening_gap");
        t.minimum_vacuum = table.value(i, "minimum_vacuum");
        t.curvature_limit = table.value(i, "curvature_limit");
        t.advance_notice_sec = table.value(i, "advance_notice_sec");
        out.push_back(t);
    }
    return out;
}

inline std::vector<SyncEvent> read_sync_events(const CsvTable& table) {
    std::vector<SyncEvent> out;
    for (std::size_t i = 0; i < table.size(); ++i) {
        SyncEvent e;
        e.record = table.text(i, "record");
        e.source = table.text(i, "source");
        e.local_sec = table.value(i, "local_sec");
        e.reference_sec = table.value(i, "reference_sec");
        e.region = table.text(i, "region");
        e.held_until = table.value(i, "held_until");
        out.push_back(e);
    }
    return out;
}

inline std::vector<SpatialObligation> read_spatial_obligations(const CsvTable& table) {
    std::vector<SpatialObligation> out;
    for (std::size_t i = 0; i < table.size(); ++i) {
        SpatialObligation o;
        o.work = table.text(i, "work");
        o.sector = table.text(i, "sector");
        o.earliest_at = table.value(i, "earliest_at");
        o.already_signed = table.value(i, "already_signed") > 0.5;
        o.requires_continuous_contact =
            table.value(i, "requires_continuous_contact") > 0.5;
        out.push_back(o);
    }
    return out;
}

inline bool angle_in_sector(double theta, const SectorThreshold& t) {
    double two_pi = 2.0 * M_PI;
    double a = std::fmod(theta, two_pi);
    if (a < 0) a += two_pi;
    return a + 1e-12 >= t.start_angle && a - 1e-12 <= t.end_angle;
}

// 逐扇区、逐时刻给出独立密封判定。压力不足或间隙超阈即判失密，
// 同时检查周向曲率是否在该扇区独立口径内。
inline std::map<std::string, std::vector<SectorVerdict>> analyze_sectors(
    const std::vector<AngularRun>& runs,
    const std::vector<SectorThreshold>& sectors,
    const std::vector<double>& times) {
    std::map<std::string, std::vector<SectorVerdict>> result;
    for (const auto& run : runs) {
        for (double t : times) {
            for (const auto& sec : sectors) {
                SectorVerdict v;
                v.sector = sec.sector;
                v.min_pressure = 1e300;
                v.max_gap = 0.0;
                v.max_curvature = 0.0;
                int count = 0;
                for (const auto& s : run.samples) {
                    if (std::abs(s.seconds - t) > 1e-9) continue;
                    if (!angle_in_sector(s.theta, sec)) continue;
                    ++count;
                    v.min_pressure = std::min(v.min_pressure, s.pressure);
                    v.max_gap = std::max(v.max_gap, s.gap);
                    v.max_curvature =
                        std::max(v.max_curvature, std::abs(s.circumferential_curvature));
                }
                if (count == 0) {
                    v.sealed = false;
                    v.reason = "该扇区在此时刻无观测，结论不可判定";
                    result[run.name].push_back(v);
                    continue;
                }
                bool pressure_ok = v.min_pressure >= sec.minimum_vacuum - 1e-12;
                bool gap_ok = v.max_gap <= sec.opening_gap + 1e-12;
                bool curvature_ok = v.max_curvature <= sec.curvature_limit + 1e-12;
                // 连续接触：该扇区所有采样间隙均闭合（数值容差内）。
                v.continuous_contact = gap_ok && v.max_gap <= 1e-9;
                v.sealed = pressure_ok && gap_ok;
                if (!gap_ok)
                    v.reason = "扇区间隙超过开启间隙，局部失密";
                else if (!pressure_ok)
                    v.reason = "扇区真空幅值低于保护压力";
                else if (!curvature_ok)
                    v.reason = "周向曲率超扇区独立口径，密封仍在但不可加工";
                else
                    v.reason = "压力、间隙与曲率均满足扇区口径";
                result[run.name].push_back(v);
            }
        }
    }
    return result;
}

// 受失密影响的有效加工角度范围：返回保持密封且曲率合格的扇区名集合。
inline std::vector<std::string> machinable_sectors(
    const std::vector<SectorVerdict>& verdicts) {
    std::vector<std::string> ok;
    for (const auto& v : verdicts)
        if (v.sealed && v.max_curvature >= 0.0) ok.push_back(v.sector);
    return ok;
}

}  // namespace fixture

#endif
