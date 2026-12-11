// 夹具领域模型：环槽几何、真空密封资格、载荷重建与加工载荷复核。
// 核心规则：单个环槽只有在当前接触范围能维持密封（实测最大间隙低于开启阈值、
// 真空压力落在有效区间）时才计入有效吸力；此前允许的载荷只适用于当时的环槽状态。
#ifndef FIXTURE_FIXTURE_HPP
#define FIXTURE_FIXTURE_HPP

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "csv.hpp"
#include "plate.hpp"

namespace fixture {

struct RingSpec {
    std::string name;
    double start_radius = 0.0;
    double end_radius = 0.0;
    double pressure_low = 0.0;
    double pressure_high = 0.0;
    double one_piece_goal_radius = 0.0;
};

struct SealObservation {
    std::string ring;
    double lower_valid_pressure = 0.0;
    double upper_valid_pressure = 0.0;
    double largest_gap = 0.0;
};

struct LoadRequest {
    std::string request_id;
    double applied_force_scale = 1.0;
    double inner_curvature_cap = 0.0;
    double outer_gap_cap = 0.0;
};

struct RingStatus {
    RingSpec spec;
    SealObservation observation;
    bool sealed = false;
    std::string reason;
    double effective_pressure = 0.0;  // 密封有效时的当前真空幅值，否则 0
};

struct LoadAssessment {
    LoadRequest request;
    bool feasible = false;
    bool inner_curvature_ok = false;
    bool outer_gap_ok = false;
    bool support_lost = false;       // 内圈在该载荷下失去支承
    bool leak_reaches_work_zone = false;  // 当前失密是否已传播进有效加工区
    double max_inner_curvature = 0.0;
    double max_outer_gap = 0.0;
    double contact_radius = 0.0;
    std::vector<std::string> supporting_rings;
    std::vector<std::string> undecidable_regions;
    std::string conclusion;
};

inline std::vector<RingSpec> read_rings(const CsvTable& table) {
    std::vector<RingSpec> rings;
    for (std::size_t i = 0; i < table.size(); ++i) {
        RingSpec r;
        r.name = table.text(i, "ring");
        r.start_radius = table.value(i, "start_radius");
        r.end_radius = table.value(i, "end_radius");
        r.pressure_low = table.value(i, "pressure_low");
        r.pressure_high = table.value(i, "pressure_high");
        r.one_piece_goal_radius = table.value(i, "one_piece_goal_radius");
        rings.push_back(r);
    }
    return rings;
}

inline std::vector<SealObservation> read_seal_observations(const CsvTable& table) {
    std::vector<SealObservation> obs;
    for (std::size_t i = 0; i < table.size(); ++i) {
        SealObservation o;
        o.ring = table.text(i, "ring");
        o.lower_valid_pressure = table.value(i, "lower_valid_pressure");
        o.upper_valid_pressure = table.value(i, "upper_valid_pressure");
        o.largest_gap = table.value(i, "largest_gap_observed");
        obs.push_back(o);
    }
    return obs;
}

inline std::vector<LoadRequest> read_requests(const CsvTable& table) {
    std::vector<LoadRequest> reqs;
    for (std::size_t i = 0; i < table.size(); ++i) {
        LoadRequest q;
        q.request_id = table.text(i, "request_id");
        q.applied_force_scale = table.value(i, "applied_force_scale");
        q.inner_curvature_cap = table.value(i, "inner_curvature_cap");
        q.outer_gap_cap = table.value(i, "outer_gap_cap");
        reqs.push_back(q);
    }
    return reqs;
}

// 依据当前接触/压力读数判定各环槽密封资格。
// 密封条件：当前最大间隙不超过环槽开启间隙（取压力区间下界对应密封能力的保守口径，
// 以记录中的有效压力区间与可见间隙共同判定），且压力读数落在有效区间内。
inline std::vector<RingStatus> assess_rings(
    const std::vector<RingSpec>& rings,
    const std::vector<SealObservation>& observations,
    const std::map<std::string, double>& opening_gap_by_ring) {
    std::vector<RingStatus> status;
    for (const auto& ring : rings) {
        RingStatus st;
        st.spec = ring;
        bool found = false;
        for (const auto& o : observations) {
            if (o.ring == ring.name) {
                st.observation = o;
                found = true;
                break;
            }
        }
        if (!found) {
            st.sealed = false;
            st.reason = "缺少当前密封观测记录";
            status.push_back(st);
            continue;
        }
        double opening = opening_gap_by_ring.count(ring.name)
                             ? opening_gap_by_ring.at(ring.name)
                             : ring.pressure_low;  // 无独立开启间隙时回退到保守阈值
        bool pressure_ok = st.observation.lower_valid_pressure >= ring.pressure_low - 1e-12 &&
                           st.observation.upper_valid_pressure <= ring.pressure_high + 1e-12;
        bool gap_ok = st.observation.largest_gap <= opening + 1e-12;
        st.sealed = pressure_ok && gap_ok;
        if (!gap_ok)
            st.reason = "实测最大间隙 " + std::to_string(st.observation.largest_gap) +
                        " 超过开启间隙 " + std::to_string(opening);
        else if (!pressure_ok)
            st.reason = "真空压力区间超出环槽有效范围";
        else
            st.reason = "接触范围可维持密封";
        if (st.sealed)
            st.effective_pressure =
                0.5 * (st.observation.lower_valid_pressure +
                       st.observation.upper_valid_pressure);
        status.push_back(st);
    }
    return status;
}

// 载荷重建：基线外部载荷（pressure.csv 的独立对照净载荷，按尺度缩放）
// 叠加当前仍密封环槽的真空吸力（环带内为常值，方向与外载荷相反）。
// 失密环槽的真空贡献置零，不能按平均圈压保留。
inline std::vector<double> rebuild_load(const std::vector<double>& baseline_load,
                                        int n,
                                        const std::vector<RingStatus>& status,
                                        double force_scale) {
    std::vector<double> f(static_cast<std::size_t>(n + 1));
    for (int i = 0; i <= n; ++i)
        f[static_cast<std::size_t>(i)] =
            force_scale * baseline_load[static_cast<std::size_t>(i)];
    for (const auto& st : status) {
        if (!st.sealed || st.effective_pressure <= 0.0) continue;
        for (int i = 0; i <= n; ++i) {
            double r = i / static_cast<double>(n);
            if (r + 1e-12 >= st.spec.start_radius &&
                r - 1e-12 <= st.spec.end_radius) {
                // 真空把薄片拉向夹具（与使薄片离开的外载荷反向）。
                f[static_cast<std::size_t>(i)] -= st.effective_pressure;
            }
        }
    }
    return f;
}

// 对单个加工载荷请求做完整复核：解接触问题，核对有效加工区曲率与外圈间隙上限，
// 并标记挠度/曲率无法判定的区间（接触边界附近一个网格）。
inline LoadAssessment assess_load(const LoadRequest& req,
                                  const std::vector<double>& rebuilt_load,
                                  int n,
                                  const std::vector<RingStatus>& ring_status,
                                  double machining_radius) {
    LoadAssessment out;
    out.request = req;
    PlateSolution sol = solve_contact(n, rebuilt_load);
    auto curv = curvature(sol);
    out.contact_radius = sol.contact_radius;

    for (const auto& st : ring_status)
        if (st.sealed) out.supporting_rings.push_back(st.spec.name);

    // 有效加工区：r <= machining_radius。内圈曲率取两主曲率绝对值较大者。
    out.max_inner_curvature = 0.0;
    for (int i = 0; i <= n; ++i) {
        double r = i / static_cast<double>(n);
        if (r > machining_radius + 1e-12) continue;
        double k = std::max(std::abs(curv.radial[static_cast<std::size_t>(i)]),
                            std::abs(curv.circumferential[static_cast<std::size_t>(i)]));
        out.max_inner_curvature = std::max(out.max_inner_curvature, k);
    }
    // 外圈间隙：加工区之外、夹支边以内的最大间隙。
    out.max_outer_gap = 0.0;
    for (int i = 0; i <= n; ++i) {
        double r = i / static_cast<double>(n);
        if (r <= machining_radius + 1e-12) continue;
        out.max_outer_gap =
            std::max(out.max_outer_gap, sol.gap[static_cast<std::size_t>(i)]);
    }
    out.inner_curvature_ok = out.max_inner_curvature <= req.inner_curvature_cap + 1e-12;
    out.outer_gap_ok = out.max_outer_gap <= req.outer_gap_cap + 1e-12;

    // 内圈是否失去支承：接触半径退入有效加工区内部。
    out.support_lost = sol.contact_radius < machining_radius - 1.0 / n;

    // 接触边界附近一个网格的挠度/曲率受离散集中反力影响，标记为不可独立判定。
    double h = 1.0 / n;
    if (sol.contact_radius - h < machining_radius)
        out.undecidable_regions.push_back(
            "r∈[" + std::to_string(std::max(0.0, sol.contact_radius - h)) + "," +
            std::to_string(std::min(1.0, sol.contact_radius + h)) +
            "]（接触边界离散区，需细隙读数补测）");

    // 失密传播判定：任一失密环槽的内缘已进入有效加工半径，或接触半径退入加工区，
    // 即认为局部失密可沿连通空隙传到加工区，同载荷继续会危及加工。
    out.leak_reaches_work_zone = out.support_lost;
    for (const auto& st : ring_status) {
        if (!st.sealed && st.spec.start_radius <= machining_radius + 1e-12)
            out.leak_reaches_work_zone = true;
    }

    out.feasible = out.inner_curvature_ok && out.outer_gap_ok && !out.support_lost;
    out.conclusion = out.feasible
                         ? "当前环槽状态下该加工载荷满足曲率与间隙双约束，可办理"
                         : (out.support_lost
                                ? "内圈在该载荷下失去支承，禁止按此载荷加工"
                                : "该加工载荷超出曲率或间隙上限，需降载或补测后复核");
    return out;
}

// 二分求同时满足内圈曲率上限与外圈间隙上限的最大可用力尺度区间 [0, s_max]。
// 若在测量可判定范围内无可行尺度，返回 false 并说明需要补测的量。
struct LoadRange {
    bool found = false;
    double max_scale = 0.0;
    std::string note;
};

inline LoadRange find_safe_load_range(
    const std::vector<double>& baseline_load, int n,
    const std::vector<RingStatus>& status, double machining_radius,
    double curvature_cap, double gap_cap, double scale_hi) {
    LoadRange range;
    auto feasible_at = [&](double scale) {
        auto f = rebuild_load(baseline_load, n, status, scale);
        PlateSolution sol = solve_contact(n, f);
        auto curv = curvature(sol);
        double kMax = 0.0, gMax = 0.0;
        for (int i = 0; i <= n; ++i) {
            double r = i / static_cast<double>(n);
            if (r <= machining_radius + 1e-12)
                kMax = std::max(kMax,
                                std::max(std::abs(curv.radial[static_cast<std::size_t>(i)]),
                                         std::abs(curv.circumferential[static_cast<std::size_t>(i)])));
            else
                gMax = std::max(gMax, sol.gap[static_cast<std::size_t>(i)]);
        }
        bool support = sol.contact_radius >= machining_radius - 1.0 / n;
        return kMax <= curvature_cap + 1e-12 && gMax <= gap_cap + 1e-12 && support;
    };
    if (!feasible_at(0.0)) {
        range.note = "即使零刀具载荷，仅余真空与外载荷已使曲率/间隙超限；需补齐内圈接触与细隙测量";
        return range;
    }
    double lo = 0.0, hi = scale_hi;
    if (!feasible_at(hi)) {
        // 二分找上界。
        for (int it = 0; it < 40; ++it) {
            double mid = 0.5 * (lo + hi);
            if (feasible_at(mid))
                lo = mid;
            else
                hi = mid;
        }
        range.max_scale = lo;
    } else {
        range.max_scale = hi;
    }
    range.found = true;
    range.note = "满足双约束的力尺度区间 [0, " + std::to_string(range.max_scale) + "]";
    return range;
}

}  // namespace fixture

#endif
