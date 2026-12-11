// 轴对称圆片弯曲算子与接触（互补）求解。
// 归一化：半径 1、弯曲刚度 1，外缘位移与斜率固定（夹支），法向间隙向上为正。
// 控制方程在自由区为 ∇⁴ g = f，接触区 g = 0 且支承反力 R = ∇⁴g - f >= 0，满足 g·R = 0。
#ifndef FIXTURE_PLATE_HPP
#define FIXTURE_PLATE_HPP

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include "banded.hpp"

namespace fixture {

struct PlateSolution {
    int n = 0;
    std::vector<double> radius;
    std::vector<double> gap;        // 板面间隙（>=0）
    std::vector<double> reaction;   // 向上法向支承反力（接触区 >=0）
    int contact_edge = 0;           // 接触圆盘最外节点索引
    double contact_radius = 0.0;    // 亚网格接触半径（内部反力外推过零点）
    int iterations = 0;
    double free_residual = 0.0;     // 自由区方程残差 max|A g - f|
    double contact_residual = 0.0;  // 接触区互补/反力约束残差
    double complementarity = 0.0;   // max g*R
};

// 构造二阶轴对称拉普拉斯 L = g'' + g'/r（中心用轴对称 g'(0)=0 处理）。
// 节点 0..n，h=1/n；节点 n 夹支，斜率零的虚节点 g_{n+1}=g_{n-1}。
inline BandMatrix laplacian_operator(int n) {
    const int N = n + 1;
    const double h = 1.0 / n;
    BandMatrix L(N, 1, 1);
    // 中心：L g(0) = 4 (g1 - g0)/h^2
    L.at(0, 0) = -4.0 / (h * h);
    L.at(0, 1) = 4.0 / (h * h);
    for (int i = 1; i < n; ++i) {
        double r = i * h;
        L.at(i, i - 1) = 1.0 / (h * h) - 1.0 / (2.0 * r * h);
        L.at(i, i) = -2.0 / (h * h);
        L.at(i, i + 1) = 1.0 / (h * h) + 1.0 / (2.0 * r * h);
    }
    // 外缘节点 n：虚节点并入后只有 (n,n-1) 与主对角两项。
    L.at(n, n) = -2.0 / (h * h);
    L.at(n, n - 1) = (1.0 / (h * h) - 1.0 / (2.0 * h)) +
                     (1.0 / (h * h) + 1.0 / (2.0 * h));
    return L;
}

// 两带状矩阵乘积 A = L·L（带宽相加）。
inline BandMatrix banded_product(const BandMatrix& L) {
    int n = L.n;
    int lb = 2 * L.lb;
    int ub = 2 * L.ub;
    BandMatrix A(n, lb, ub);
    for (int i = 0; i < n; ++i) {
        for (int j = std::max(0, i - lb); j <= std::min(n - 1, i + ub); ++j) {
            double s = 0.0;
            int klo = std::max({0, i - L.lb, j - L.ub});
            int khi = std::min({n - 1, i + L.ub, j + L.lb});
            for (int k = klo; k <= khi; ++k) s += L.get(i, k) * L.get(k, j);
            A.at(i, j) = s;
        }
    }
    return A;
}

// 在给定接触边界 k（接触节点 0..k，自由节点 k+1..n-1，节点 n 夹支）下求解。
// 边界节点 k 固定 g=0 但保留完整方程，其集中反力单独报告，不参与内部可行性判定。
struct FixedBoundaryResult {
    std::vector<double> gap;
    std::vector<double> Ag;
};

inline FixedBoundaryResult solve_fixed_boundary(const BandMatrix& A,
                                                const std::vector<double>& f,
                                                int k) {
    int n = A.n - 1;
    FixedBoundaryResult r;
    r.gap.assign(A.n, 0.0);
    // 自由未知量为节点 k+1..n-1（节点 n 夹支为零）。
    int first = k + 1;
    int count = n - first;
    if (count > 0) {
        BandMatrix sub(count, A.lb, A.ub);
        std::vector<double> rhs(static_cast<std::size_t>(count));
        for (int ii = 0; ii < count; ++ii) {
            int gi = first + ii;
            rhs[static_cast<std::size_t>(ii)] = f[static_cast<std::size_t>(gi)];
            for (int jj = 0; jj < count; ++jj) {
                int gj = first + jj;
                if (A.inside(gi, gj)) sub.at(ii, jj) = A.get(gi, gj);
            }
        }
        sub.factorize_spd();
        auto x = sub.solve(rhs);
        for (int ii = 0; ii < count; ++ii)
            r.gap[static_cast<std::size_t>(first + ii)] = x[static_cast<std::size_t>(ii)];
    }
    r.Ag = A.multiply(r.gap);
    return r;
}

// 接触互补求解：接触区为中心圆盘，边界由内部反力与自由间隙的可行性二分确定。
inline PlateSolution solve_contact(int n, const std::vector<double>& f) {
    if (static_cast<int>(f.size()) != n + 1)
        throw std::runtime_error("载荷长度与网格不匹配");
    BandMatrix L = laplacian_operator(n);
    BandMatrix A = banded_product(L);
    const int N = n + 1;
    double fscale = 1.0;
    for (double v : f) fscale = std::max(fscale, std::abs(v));
    const double tolR = 1e-8 * fscale + 1e-12;
    const double tolG = 1e-10;

    // 第一阶段：找满足内部反力非负的最大接触边界（随 k 增大反力下降，单调）。
    // 注意空判定集必须视为“未知/通过”，worst 用 +inf 初始化而非 0。
    auto interior_worst = [&](int k, const std::vector<double>& Ag) {
        if (k == 0) return std::numeric_limits<double>::infinity();
        double worst = std::numeric_limits<double>::infinity();
        for (int i = 0; i < k; ++i)
            worst = std::min(worst, Ag[static_cast<std::size_t>(i)] -
                                    f[static_cast<std::size_t>(i)]);
        return worst;
    };
    auto gap_worst = [&](int k, const std::vector<double>& g) {
        if (k + 1 >= n) return std::numeric_limits<double>::infinity();
        double worst = std::numeric_limits<double>::infinity();
        for (int i = k + 1; i < n; ++i)
            worst = std::min(worst, g[static_cast<std::size_t>(i)]);
        return worst;
    };

    // 第一阶段：找满足内部反力非负的最大接触边界。可行性在节点对齐下可能
    // 存在局部非单调，直接扫描并保留“最后一个可行段”的上界，避免二分误判。
    int kReaction = 0;
    for (int candidate = 1; candidate < n; ++candidate) {
        auto r = solve_fixed_boundary(A, f, candidate);
        if (interior_worst(candidate, r.Ag) >= -tolR) kReaction = candidate;
    }
    // 第二阶段：找满足自由间隙非负的最小接触边界，同样扫描处理非单调。
    int kGap = n - 1;
    for (int candidate = n - 2; candidate >= 0; --candidate) {
        auto r = solve_fixed_boundary(A, f, candidate);
        if (gap_worst(candidate, r.gap) >= -tolG) kGap = candidate;
    }
    // 可行区间 [kGap, kReaction]。离散节点对齐使连续接触半径落在两节点之间。
    // 取区间上界（最大内部支承圆盘）作为节点级边界，再用内部反力线性外推
    // 得到亚网格接触半径，避免把边界节点的集中反力误当作分布支承。
    int k;
    if (kGap <= kReaction) {
        k = kReaction;
    } else {
        k = kGap;  // 节点对齐导致区间为空：保证间隙不侵入
    }

    PlateSolution sol;
    sol.n = n;
    sol.contact_edge = k;
    sol.radius.resize(N);
    for (int i = 0; i < N; ++i) sol.radius[static_cast<std::size_t>(i)] = i / static_cast<double>(n);

    // 二分已给出可行边界，做最终一次定边界求解并记录互补条件核验量。
    FixedBoundaryResult state = solve_fixed_boundary(A, f, k);
    sol.iterations = 1;
    sol.gap = state.gap;
    sol.reaction.assign(N, 0.0);
    for (int i = 0; i <= k; ++i) {
        double r = state.Ag[static_cast<std::size_t>(i)] - f[static_cast<std::size_t>(i)];
        sol.reaction[static_cast<std::size_t>(i)] = r;  // 边界集中反力保留原值供报告
    }
    // 亚网格接触半径：用接触区稳定内部节点（排除最后两个承载集中反力的节点）
    // 的反力做线性最小二乘，外推 R(r)=0 的位置。
    sol.contact_radius = k / static_cast<double>(n);
    if (k >= 6) {
        int pts[3] = {k - 5, k - 4, k - 3};
        double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
        for (int p : pts) {
            double rr = p / static_cast<double>(n);
            double rv = state.Ag[static_cast<std::size_t>(p)] -
                        f[static_cast<std::size_t>(p)];
            sx += rr;
            sy += rv;
            sxx += rr * rr;
            sxy += rr * rv;
        }
        double denom = 3.0 * sxx - sx * sx;
        if (std::abs(denom) > 1e-300) {
            double slope = (3.0 * sxy - sx * sy) / denom;
            double intercept = (sy - slope * sx) / 3.0;
            if (slope < 0.0) {  // 反力随半径下降，过零点在外推方向
                double rZero = -intercept / slope;
                double nodeEdge = k / static_cast<double>(n);
                if (rZero >= pts[0] / static_cast<double>(n) &&
                    rZero <= nodeEdge + 1.0 / n && rZero >= 0.0 && rZero <= 1.0)
                    sol.contact_radius = rZero;
            }
        }
    }
    // 残差与互补量。
    sol.free_residual = 0.0;
    for (int i = k + 1; i < n; ++i)
        sol.free_residual = std::max(
            sol.free_residual,
            std::abs(state.Ag[static_cast<std::size_t>(i)] - f[static_cast<std::size_t>(i)]));
    sol.contact_residual = 0.0;
    for (int i = 0; i < k; ++i)
        sol.contact_residual = std::max(
            sol.contact_residual,
            std::abs(std::min(0.0, sol.reaction[static_cast<std::size_t>(i)])));
    sol.complementarity = 0.0;
    for (int i = 0; i < N; ++i)
        sol.complementarity = std::max(
            sol.complementarity,
            std::abs(sol.gap[static_cast<std::size_t>(i)] *
                     sol.reaction[static_cast<std::size_t>(i)]));
    return sol;
}

// 两主曲率（二阶中心差分）：径向 kappa_r = g''，周向 kappa_theta = g'/r。
struct CurvatureField {
    std::vector<double> radial;
    std::vector<double> circumferential;
};

inline CurvatureField curvature(const PlateSolution& sol) {
    int n = sol.n;
    double h = 1.0 / n;
    CurvatureField c;
    c.radial.assign(n + 1, 0.0);
    c.circumferential.assign(n + 1, 0.0);
    const auto& g = sol.gap;
    for (int i = 1; i < n; ++i) {
        c.radial[static_cast<std::size_t>(i)] =
            (g[static_cast<std::size_t>(i + 1)] -
             2.0 * g[static_cast<std::size_t>(i)] +
             g[static_cast<std::size_t>(i - 1)]) /
            (h * h);
        c.circumferential[static_cast<std::size_t>(i)] =
            (g[static_cast<std::size_t>(i + 1)] -
             g[static_cast<std::size_t>(i - 1)]) /
            (2.0 * sol.radius[static_cast<std::size_t>(i)] * h);
    }
    // 中心轴对称：g = g0 + c r^2 => g''(0)=2c, L g(0)=4c。
    double c0 = (g[1] - g[0]) / (h * h);
    c.radial[0] = 2.0 * c0;
    c.circumferential[0] = 2.0 * c0;
    return c;
}

// 径向加权积分 2π ∫ v(r) r dr（梯形公式）。
inline double radial_integral(int n, const std::vector<double>& v) {
    double h = 1.0 / n;
    double s = 0.0;
    for (int i = 0; i < n; ++i) {
        double r0 = i * h, r1 = (i + 1) * h;
        s += 0.5 * (r0 * v[static_cast<std::size_t>(i)] +
                    r1 * v[static_cast<std::size_t>(i + 1)]) *
             h;
    }
    return 2.0 * M_PI * s;
}

}  // namespace fixture

#endif
