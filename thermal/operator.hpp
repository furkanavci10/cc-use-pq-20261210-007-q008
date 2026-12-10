#pragma once
#include "model/config.hpp"
#include <array>
#include <vector>

namespace thermal {
using Field = std::vector<double>;
struct HeatRates {
    std::array<double, 4> boundary{};
    double source = 0;
    double total() const;
};
struct FaceConnection {
    std::size_t from;
    std::size_t to;
    double conductance;
};
struct OuterConnection {
    std::size_t cell;
    double area;
    double half_resistance;
};
struct BoundaryOperator {
    std::vector<double> diagonal;
    std::vector<double> forcing;
    std::array<std::vector<double>, 4> entering;
    std::array<double, 4> reservoir{};
    double source = 0;
    double stable_step = 0;
};
class HeatOperator {
public:
    explicit HeatOperator(const Config& config);
    BoundaryOperator prepare(const Stage& stage) const;
    HeatRates evaluate(const BoundaryOperator& boundary, const Field& values, Field& slope) const;
    double energy(const Field& values) const;
    double volume() const;
    const Field& initial() const;
private:
    const Config& config_;
    Field capacity_;
    Field initial_;
    Field internal_degree_;
    std::vector<FaceConnection> links_;
    std::array<std::vector<OuterConnection>, 4> exterior_;
};
}
