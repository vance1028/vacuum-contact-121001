// CSV 读取与基础数值工具：所有现场记录均为带表头的逗号分隔文本。
#ifndef FIXTURE_CSV_HPP
#define FIXTURE_CSV_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fixture {

inline std::string trim(const std::string& in) {
    std::size_t a = 0, b = in.size();
    while (a < b && std::isspace(static_cast<unsigned char>(in[a]))) ++a;
    while (b > a && std::isspace(static_cast<unsigned char>(in[b - 1]))) --b;
    return in.substr(a, b - a);
}

inline std::vector<std::string> split_csv(const std::string& line) {
    std::vector<std::string> out;
    std::string cell;
    std::stringstream ss(line);
    while (std::getline(ss, cell, ',')) out.push_back(trim(cell));
    if (!line.empty() && line.back() == ',') out.emplace_back();
    return out;
}

inline double parse_double(const std::string& token) {
    if (token.empty()) throw std::runtime_error("空数值单元");
    std::size_t used = 0;
    const char* begin = token.c_str();
    char* end = nullptr;
    double value = std::strtod(begin, &end);
    used = static_cast<std::size_t>(end - begin);
    if (used != token.size() || !std::isfinite(value)) {
        throw std::runtime_error("观测值不合法: " + token);
    }
    return value;
}

// 带表头的 CSV 表：行字典按列名访问，数值列即时解析并校验有限性。
class CsvTable {
public:
    std::vector<std::string> header;
    std::vector<std::map<std::string, std::string>> rows;

    static CsvTable read(const std::string& path) {
        std::ifstream file(path);
        if (!file) throw std::runtime_error("无法打开记录文件: " + path);
        CsvTable table;
        std::string line;
        if (!std::getline(file, line)) throw std::runtime_error("空记录文件: " + path);
        table.header = split_csv(line);
        while (std::getline(file, line)) {
            if (trim(line).empty()) continue;
            auto cells = split_csv(line);
            if (cells.size() != table.header.size())
                throw std::runtime_error("观测列数不合法: " + path);
            std::map<std::string, std::string> row;
            for (std::size_t i = 0; i < cells.size(); ++i) row[table.header[i]] = cells[i];
            table.rows.push_back(std::move(row));
        }
        return table;
    }

    std::size_t size() const { return rows.size(); }

    std::string text(std::size_t row, const std::string& col) const {
        auto it = rows[row].find(col);
        if (it == rows[row].end()) throw std::runtime_error("缺少列: " + col);
        return it->second;
    }
    double value(std::size_t row, const std::string& col) const {
        return parse_double(text(row, col));
    }
    std::vector<double> column(const std::string& col) const {
        std::vector<double> out;
        out.reserve(rows.size());
        for (std::size_t i = 0; i < rows.size(); ++i) out.push_back(value(i, col));
        return out;
    }
};

// 一维线性插值（节点坐标严格递增）。
inline double interpolate(const std::vector<double>& xs, const std::vector<double>& ys,
                          double x) {
    if (xs.size() != ys.size() || xs.size() < 2)
        throw std::runtime_error("插值节点不足");
    if (x <= xs.front()) return ys.front();
    if (x >= xs.back()) return ys.back();
    auto it = std::upper_bound(xs.begin(), xs.end(), x);
    std::size_t hi = static_cast<std::size_t>(it - xs.begin());
    std::size_t lo = hi - 1;
    double t = (x - xs[lo]) / (xs[hi] - xs[lo]);
    return ys[lo] * (1.0 - t) + ys[hi] * t;
}

}  // namespace fixture

#endif
