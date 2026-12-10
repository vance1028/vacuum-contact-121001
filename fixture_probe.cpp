#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

std::vector<double> read_row(const std::string& text, std::size_t width) {
    std::vector<double> values;
    std::istringstream row(text);
    std::string column;
    while (std::getline(row, column, ',')) {
        std::size_t consumed = 0;
        const double value = std::stod(column, &consumed);
        if (consumed != column.size() || !std::isfinite(value)) {
            throw std::runtime_error("观测值不合法");
        }
        values.push_back(value);
    }
    if (values.size() != width) {
        throw std::runtime_error("观测列数不合法");
    }
    return values;
}

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "请指定一份参考场文件。\n";
        return 2;
    }
    try {
        std::ifstream file(argv[1]);
        std::string line;
        if (!std::getline(file, line) || line != "r,gap,reaction,radial_curvature,circumferential_curvature") {
            throw std::runtime_error("参考场表头不匹配");
        }
        std::cout << std::setprecision(10);

        double first_gap = 1, inner_gap = 0, peak = 0, complementarity = 0;
        int count = 0;
        while (std::getline(file, line)) {
            const auto value = read_row(line, 5);
            const double radius = value[0], gap = value[1], reaction = value[2];
            if (gap > 1e-8) first_gap = std::min(first_gap, radius);
            if (radius <= .60) inner_gap = std::max(inner_gap, gap);
            peak = std::max(peak, gap);
            complementarity = std::max(complementarity, std::abs(gap * reaction));
            ++count;
        }
        if (count < 3) throw std::runtime_error("圆片参考过少");
        std::cout << "first_open_radius=" << first_gap << " inner_gap=" << inner_gap
                  << " peak_gap=" << peak << " complementarity=" << complementarity << '\n';

    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 2;
    }
}
