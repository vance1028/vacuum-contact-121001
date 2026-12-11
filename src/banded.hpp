// 带型矩阵与高斯消元：板弯曲算子的填充带宽固定，避免稠密矩阵的内存与时间开销。
#ifndef FIXTURE_BANDED_HPP
#define FIXTURE_BANDED_HPP

#include <algorithm>
#include <cassert>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace fixture {

// 对称正定带型矩阵，下半带宽 lb、上半带宽 ub（均含主对角）。
// 存储方式：band[k][j] 为第 j 行、第 j + (k - lb) 列的元素。
class BandMatrix {
public:
    int n = 0;
    int lb = 0;
    int ub = 0;
    std::vector<std::vector<double>> band;

    BandMatrix() = default;
    BandMatrix(int n_, int lb_, int ub_)
        : n(n_), lb(lb_), ub(ub_), band(static_cast<std::size_t>(lb_ + ub_ + 1),
                                        std::vector<double>(n_, 0.0)) {}

    bool inside(int i, int j) const {
        return i >= 0 && i < n && j >= 0 && j < n && j - i >= -lb && j - i <= ub;
    }
    double& at(int i, int j) {
        assert(inside(i, j));
        return band[static_cast<std::size_t>(lb + j - i)][static_cast<std::size_t>(i)];
    }
    double get(int i, int j) const {
        if (!inside(i, j)) return 0.0;
        return band[static_cast<std::size_t>(lb + j - i)][static_cast<std::size_t>(i)];
    }

    // 无选主元带状 LU 分解（就地）。正定矩阵数值稳定，且不破坏带状结构。
    // 分解后下三角（不含主对角）存乘子 L_ik，主对角及上方存上三角 U。
    void factorize_spd() {
        for (int k = 0; k < n; ++k) {
            double akk = get(k, k);
            if (!std::isfinite(akk) || akk <= 0.0)
                throw std::runtime_error("带型矩阵非正定，无法分解");
            // 本列主对角下方的乘子。
            int ihi = std::min(n - 1, k + lb);
            for (int i = k + 1; i <= ihi; ++i) {
                at(i, k) = get(i, k) / akk;  // L_ik
            }
            // 对右下角带内元素做秩一更新：A_ij -= L_ik * U_kj。
            for (int i = k + 1; i <= ihi; ++i) {
                double lik = get(i, k);
                int jhi = std::min(n - 1, k + ub);
                for (int j = k + 1; j <= jhi; ++j) {
                    if (inside(i, j)) at(i, j) -= lik * get(k, j);
                }
            }
        }
    }

    // 分解后求解 A x = b。
    std::vector<double> solve(const std::vector<double>& b) const {
        std::vector<double> y(n);
        for (int i = 0; i < n; ++i) {
            double s = b[static_cast<std::size_t>(i)];
            int jlo = std::max(0, i - lb);
            for (int j = jlo; j < i; ++j) s -= get(i, j) * y[static_cast<std::size_t>(j)];
            y[static_cast<std::size_t>(i)] = s;
        }
        std::vector<double> x(n);
        for (int i = n - 1; i >= 0; --i) {
            double s = y[static_cast<std::size_t>(i)];
            int jhi = std::min(n - 1, i + ub);
            for (int j = i + 1; j <= jhi; ++j)
                s -= get(i, j) * x[static_cast<std::size_t>(j)];
            x[static_cast<std::size_t>(i)] = s / get(i, i);
        }
        return x;
    }

    std::vector<double> multiply(const std::vector<double>& x) const {
        std::vector<double> y(n, 0.0);
        for (int i = 0; i < n; ++i) {
            int jlo = std::max(0, i - lb);
            int jhi = std::min(n - 1, i + ub);
            for (int j = jlo; j <= jhi; ++j)
                y[static_cast<std::size_t>(i)] +=
                    get(i, j) * x[static_cast<std::size_t>(j)];
        }
        return y;
    }
};

// 稠密小矩阵高斯消元（用于小型标定计算）。
inline std::vector<double> dense_solve(std::vector<std::vector<double>> A,
                                       std::vector<double> b) {
    int n = static_cast<int>(A.size());
    for (int i = 0; i < n; ++i) {
        int pivot = i;
        for (int k = i + 1; k < n; ++k)
            if (std::abs(A[k][i]) > std::abs(A[pivot][i])) pivot = k;
        std::swap(A[i], A[pivot]);
        std::swap(b[i], b[pivot]);
        if (std::abs(A[i][i]) < 1e-300) throw std::runtime_error("稠密矩阵奇异");
        for (int k = 0; k < n; ++k) {
            if (k == i) continue;
            double f = A[k][i] / A[i][i];
            for (int j = i; j < n; ++j) A[k][j] -= f * A[i][j];
            b[k] -= f * b[i];
        }
    }
    std::vector<double> x(n);
    for (int i = 0; i < n; ++i) x[i] = b[i] / A[i][i];
    return x;
}

}  // namespace fixture

#endif
