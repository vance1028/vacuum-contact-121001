// 环槽真空夹具离线夹持复核主程序。
// 输入：夹具记录目录（cases/<工单>、seal_transition、circumferential、gap_film）。
// 输出：当前环槽密封资格、二维平衡挠度/曲率、下一次可用加工载荷范围、
// 密封转换可用时间窗、周向扇区独立结论、气膜恢复等待，以及独立参考核对与约束残差。
// 资源约束：两个逻辑核、512 MiB 峰值 RSS、30 秒；算法为单线程带状求解，内存 O(n)。
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <exception>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "circumferential.hpp"
#include "csv.hpp"
#include "fixture.hpp"
#include "gapfilm.hpp"
#include "plate.hpp"
#include "transition.hpp"
#include "verify.hpp"

using namespace fixture;

namespace {

// 整片失去支承不立即终止：记录标志后继续完成全部复核与资料输出，
// 最终以专门退出码返回，便于 AddressSanitizer 跟踪且不丢失诊断信息。
std::string join_strings(const std::vector<std::string>& v, const std::string& sep) {
    std::string out;
    for (std::size_t i = 0; i < v.size(); ++i) {
        if (i) out += sep;
        out += v[i];
    }
    return out;
}

void print_header(const std::string& title) {
    std::cout << "\n==================== " << title << " ====================\n";
}

// 打开环槽开启间隙阈值：周向 sector_thresholds 提供独立口径，这里取保守最小值，
// 没有独立资料时由夹具模块回退到环槽压力下界。
std::map<std::string, double> opening_gap_map(const std::string& root) {
    std::map<std::string, double> out;
    try {
        auto sectors = read_sector_thresholds(
            CsvTable::read(root + "/circumferential/sector_thresholds.csv"));
        double g = 1e300;
        for (const auto& s : sectors) g = std::min(g, s.opening_gap);
        // 同一开启间隙口径适用于各环槽的密封资格初判。
        for (const auto& name : {"outer", "middle", "inner"}) out[name] = g;
    } catch (const std::exception&) {
        // 缺资料时留空，由 assess_rings 回退。
    }
    return out;
}

int review_case(const std::string& root, const std::string& case_name,
                const std::vector<int>& mesh_levels, bool& any_support_lost) {
    const std::string base = root + "/cases/" + case_name;
    print_header("工单 " + case_name + "：当前夹具记录复核");

    auto pressure_table = CsvTable::read(base + "/pressure.csv");
    auto reference = CsvTable::read(base + "/reference.csv");
    auto rings_table = CsvTable::read(base + "/rings.csv");
    auto seal_table = CsvTable::read(base + "/seal_observations.csv");
    auto request_table = CsvTable::read(base + "/next_load.csv");

    const int n = static_cast<int>(pressure_table.size()) - 1;
    auto baseline = pressure_table.column("net_force");
    auto rings = read_rings(rings_table);
    auto observations = read_seal_observations(seal_table);
    auto requests = read_requests(request_table);
    auto open_gap = opening_gap_map(root);

    // 1) 当前环槽密封资格：只有当前接触范围能维持密封才计入有效吸力。
    auto ring_status = assess_rings(rings, observations, open_gap);
    std::cout << "环槽当前密封资格：\n";
    for (const auto& st : ring_status) {
        std::cout << "  - " << st.spec.name << "："
                  << (st.sealed ? "密封有效" : "失密/不可计入吸力")
                  << "（" << st.reason << "）";
        if (st.sealed)
            std::cout << "，有效真空幅值=" << st.effective_pressure;
        std::cout << "\n";
    }

    // 2) 独立参考核对：三档网格挠度误差、两主曲率误差、收敛阶与约束残差。
    print_header("工单 " + case_name + "：独立参考与网格收敛核对");
    double gap_cap = requests.empty() ? 0.004 : requests.front().outer_gap_cap;
    auto verification = verify_convergence(baseline, n, reference, mesh_levels, gap_cap);
    std::cout << verification.narrative << "\n";
    std::cout << "各档挠度最大误差：";
    for (const auto& kv : verification.level_gap_error)
        std::cout << "n=" << kv.first << "->" << kv.second << "  ";
    std::cout << "\n核对结论：" << (verification.passed ? "通过（曲率<3%，收敛阶>=1.8）"
                                                         : "未通过，需检查离散方案")
              << "\n";

    // 3) 对每个拟定载荷请求重建载荷并做二维平衡复核。
    print_header("工单 " + case_name + "：下一次加工载荷答复");
    double machining_radius = rings.empty() ? 0.6 : rings.front().one_piece_goal_radius;
    for (const auto& req : requests) {
        auto load = rebuild_load(baseline, n, ring_status, req.applied_force_scale);
        auto assessment =
            assess_load(req, load, n, ring_status, machining_radius);
        std::cout << "请求 " << req.request_id << "（力尺度 "
                  << req.applied_force_scale << "）：\n";
        std::cout << "  仍负担支承的环槽："
                  << (assessment.supporting_rings.empty()
                          ? "无"
                          : join_strings(assessment.supporting_rings, "、"))
                  << "\n";
        std::cout << "  接触半径=" << assessment.contact_radius
                  << "，内区最大主曲率=" << assessment.max_inner_curvature
                  << "（上限 " << req.inner_curvature_cap << "），外圈最大间隙="
                  << assessment.max_outer_gap << "（上限 " << req.outer_gap_cap << "）\n";
        std::cout << "  曲率约束=" << (assessment.inner_curvature_ok ? "满足" : "超限")
                  << "，间隙约束=" << (assessment.outer_gap_ok ? "满足" : "超限")
                  << "，内圈支承=" << (assessment.support_lost ? "已失去" : "保持") << "\n";
        for (const auto& region : assessment.undecidable_regions)
            std::cout << "  不可判定区间：" << region << "\n";
        std::cout << "  失密是否进入有效加工区："
                  << (assessment.leak_reaches_work_zone ? "是，同载荷继续会扩大失密，必须停机处置"
                                                         : "否，失密尚局限在外圈，可隔离后限载")
                  << "\n";
        std::cout << "  结论：" << assessment.conclusion << "\n";
        if (assessment.support_lost) {
            any_support_lost = true;
            std::cout << "  【警示】内圈接触半径 " << assessment.contact_radius
                      << " 退入有效加工区 " << machining_radius
                      << "，该工单不可继续加工，需重新装夹或补压后复核\n";
        }
    }

    // 4) 双约束安全载荷范围：补压只能维持外圈密封却令内圈曲率超限时，
    //    报告同时满足两项约束的尺度区间；无可行尺度则指出需补测的量。
    const auto& cap_req = requests.front();
    auto range = find_safe_load_range(baseline, n, ring_status, machining_radius,
                                      cap_req.inner_curvature_cap,
                                      cap_req.outer_gap_cap,
                                      cap_req.applied_force_scale * 1.5);
    std::cout << "安全载荷范围：" << range.note << "\n";
    return 0;
}

int review_transition(const std::string& root) {
    print_header("密封转换时序：独立压力与接触读数");
    auto traces = read_pressure_traces(
        CsvTable::read(root + "/seal_transition/independent_pressure_trace.csv"));
    auto rules = read_join_rules(
        CsvTable::read(root + "/seal_transition/join_map.csv"));
    auto actions = read_allowed_actions(
        CsvTable::read(root + "/seal_transition/allowed_actions.csv"));
    auto commitments = read_commitments(
        CsvTable::read(root + "/seal_transition/machining_commitments.csv"));

    for (const auto& profile : traces) {
        std::cout << "轨迹 " << profile.name << "：\n";
        std::map<std::string, RingWindow> windows;
        // 每个环槽独立判定，不按平均圈压下结论。
        std::map<std::string, std::vector<PressureSample>> per_ring;
        for (const auto& s : profile.samples) per_ring[s.ring].push_back(s);
        for (const auto& kv : per_ring) {
            auto w = analyze_ring_window(kv.first, kv.second, rules);
            windows[kv.first] = w;
            std::cout << "  - " << kv.first << "：";
            if (!w.lost_support) {
                std::cout << "全程保持支承，可用时间区间 ";
                for (const auto& iv : w.usable_intervals)
                    std::cout << "[" << iv.first << "," << iv.second << "]s ";
                std::cout << "\n";
                continue;
            }
            std::cout << "失密始于 " << w.leak_started << "s，重新接触 "
                      << w.recontact_time << "s（仅接触，未恢复支承），压力回稳 "
                      << w.pressure_recovered << "s，可用支承确认 "
                      << w.support_ready_time << "s；可用时间区间 ";
            if (w.usable_intervals.empty())
                std::cout << "无（观察窗内未恢复可用支承）";
            for (const auto& iv : w.usable_intervals)
                std::cout << "[" << iv.first << "," << iv.second << "]s ";
            std::cout << "\n";
        }
        auto decisions = schedule_commitments(commitments, windows, actions);
        for (const auto& d : decisions) {
            std::cout << "  刀具操作 " << d.commitment.operation << "（needed_at "
                      << d.commitment.needed_at << "，所需环槽 "
                      << d.commitment.required_ring << "）：" << d.note << "\n";
        }
    }
    return 0;
}

int review_circumferential(const std::string& root) {
    print_header("周向扇区：非轴对称失密独立结论");
    auto runs = read_angular_runs(
        CsvTable::read(root + "/circumferential/angular_reference.csv"));
    auto sectors = read_sector_thresholds(
        CsvTable::read(root + "/circumferential/sector_thresholds.csv"));
    auto obligations = read_spatial_obligations(
        CsvTable::read(root + "/circumferential/spatial_obligations.csv"));
    auto sync = read_sync_events(
        CsvTable::read(root + "/circumferential/synchronized_events.csv"));

    // 同步事件：把本地仪器时钟对齐到参考时钟，仅在 held_until 内的观测有效。
    std::cout << "仪器同步锚点：\n";
    for (const auto& e : sync)
        std::cout << "  - " << e.record << "（" << e.source << "）本地 "
                  << e.local_sec << "s -> 参考 " << e.reference_sec
                  << "s，有效至 " << e.held_until << "s，区域 " << e.region << "\n";

    std::vector<double> times;
    for (const auto& run : runs)
        for (const auto& s : run.samples)
            if (std::find(times.begin(), times.end(), s.seconds) == times.end())
                times.push_back(s.seconds);
    std::sort(times.begin(), times.end());
    // 仅取若干代表性时刻，避免报告过长。
    std::vector<double> sample_times;
    for (double t : times)
        if (sample_times.empty() || t - sample_times.back() >= 0.24)
            sample_times.push_back(t);

    auto verdicts = analyze_sectors(runs, sectors, sample_times);
    for (const auto& kv : verdicts) {
        std::cout << "运行 " << kv.first << " 扇区判定（按时刻分组）：\n";
        std::size_t idx = 0;
        for (double t : sample_times) {
            std::cout << "  t=" << t << "s：";
            for (std::size_t q = 0; q < sectors.size(); ++q) {
                const auto& v = kv.second[idx++];
                std::cout << v.sector << (v.sealed ? "密封" : "失密") << " ";
            }
            std::cout << "\n";
        }
    }
    std::cout << "已排周向作业：\n";
    for (const auto& o : obligations)
        std::cout << "  - " << o.work << " 扇区 " << o.sector << " 最早 "
                  << o.earliest_at << "s，连续接触要求="
                  << (o.requires_continuous_contact ? "是" : "否")
                  << (o.already_signed ? "（已接单）" : "（待办理）") << "\n";
    return 0;
}

int review_gap_film(const std::string& root) {
    print_header("细隙气膜：气体压缩与隙内流动恢复复核");
    auto runs = read_film_runs(
        CsvTable::read(root + "/gap_film/film_reference.csv"));
    auto gas = read_gas_properties(
        CsvTable::read(root + "/gap_film/gas_properties.csv"));
    auto windows = read_inspection_windows(
        CsvTable::read(root + "/gap_film/inspection_windows.csv"));

    std::vector<double> times;
    for (const auto& run : runs)
        for (const auto& s : run.samples)
            if (std::find(times.begin(), times.end(), s.seconds) == times.end())
                times.push_back(s.seconds);
    std::sort(times.begin(), times.end());

    for (const auto& run : runs) {
        // 气膜资料按环带位置记录，恢复判定逐环槽独立进行，等待时长不共用固定延时。
        for (const auto& prop : gas) {
            auto rec = analyze_film_recovery(run, gas, prop.ring, times);
            std::cout << "运行 " << run.name << " / 环槽 " << prop.ring << "：\n";
            std::cout << "  重新接触 " << rec.recontact_time << "s，气膜压力恢复 "
                      << rec.pressure_ready << "s，可连续支承（全负载）"
                      << rec.full_load_time << "s\n";
            std::cout << "  " << rec.note << "\n";
            for (const auto& w : windows) {
                auto decision = evaluate_window(w, rec);
                std::cout << "  观察窗口 " << w.job << " [" << w.window_start << ","
                          << w.window_end << "]：" << decision.note << "\n";
            }
        }
    }
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    // 默认复核全部工单与专项资料；也可传入单一工单名仅复核该工单。
    try {
        auto t0 = std::chrono::steady_clock::now();
        std::string root = ".";
        std::string only_case;
        if (argc >= 2) root = argv[1];
        if (argc >= 3) only_case = argv[2];

        auto mesh_table = CsvTable::read(root + "/mesh_levels.csv");
        std::vector<int> mesh_levels;
        for (std::size_t i = 0; i < mesh_table.size(); ++i)
            mesh_levels.push_back(static_cast<int>(
                mesh_table.value(i, "reference_subdivisions")));

        bool any_support_lost = false;
        if (!only_case.empty()) {
            review_case(root, only_case, mesh_levels, any_support_lost);
        } else {
            review_case(root, "first", mesh_levels, any_support_lost);
            review_case(root, "second", mesh_levels, any_support_lost);
            review_transition(root);
            review_circumferential(root);
            review_gap_film(root);
        }
        auto t1 = std::chrono::steady_clock::now();
        double seconds =
            std::chrono::duration_cast<std::chrono::duration<double>>(t1 - t0).count();
        std::cout << "\n复核完成，用时 " << std::fixed << std::setprecision(3)
                  << seconds << " s（单线程带状求解，限两核 512MiB）\n";
        if (any_support_lost) {
            std::cout << "存在整片/内圈失去支承的工单，以退出码 3 返回（内存安全路径可由 ASan 核查）\n";
            return 3;
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "复核失败：" << e.what() << "\n";
        return 2;
    }
}
