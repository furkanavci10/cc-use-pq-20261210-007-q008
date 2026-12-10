#include "thermal/operator.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace thermal {
namespace {
const Config& checked_config(const Config& config) {
    validate(config);
    return config;
}
double sum(const std::array<double, 4>& values) {
    return std::accumulate(values.begin(), values.end(), 0.0);
}
double conductance(double k1, double k2, double distance, double area) {
    return area / (0.5 * distance / k1 + 0.5 * distance / k2);
}
double face_conductance(const Boundary& boundary, const OuterConnection& face) {
    if (boundary.kind == BoundaryKind::insulated) return 0;
    const double outside = boundary.kind == BoundaryKind::film ? 1 / boundary.transfer : 0;
    return face.area / (face.half_resistance + outside);
}
}

double HeatRates::total() const { return source + sum(boundary); }
double HeatOperator::volume() const { return config_.width * config_.height; }
const Field& HeatOperator::initial() const { return initial_; }

HeatOperator::HeatOperator(const Config& c)
    : config_(checked_config(c)), capacity_(c.nx * c.ny), initial_(c.nx * c.ny),
      internal_degree_(c.nx * c.ny, 0) {
    const double dx = c.dx();
    const double dy = c.dy();
    std::vector<const Material*> materials(c.nx * c.ny);
    for (const auto& b : c.blocks) {
        const auto& m = c.materials[b.material];
        for (std::size_t y = b.y0; y < b.y1; ++y) {
            for (std::size_t x = b.x0; x < b.x1; ++x) {
                const auto cell = c.cell(x, y);
                materials[cell] = &m;
                capacity_[cell] = dx * dy * m.capacity;
                initial_[cell] = b.initial;
            }
        }
    }
    const auto add_link = [&](std::size_t a, std::size_t b, double g) {
        links_.push_back({a, b, g});
        internal_degree_[a] += g;
        internal_degree_[b] += g;
    };
    const auto add_side = [&](Face side, std::size_t cell, double area, double resistance) {
        exterior_[static_cast<std::size_t>(side)].push_back({cell, area, resistance});
    };
    links_.reserve(2 * capacity_.size());
    for (std::size_t y = 0; y < c.ny; ++y) {
        for (std::size_t x = 0; x < c.nx; ++x) {
            const auto cell = c.cell(x, y);
            const auto& material = *materials[cell];
            if (x + 1 < c.nx) {
                const auto right = c.cell(x + 1, y);
                add_link(cell, right, conductance(material.kx, materials[right]->kx, dx, dy));
            } else {
                add_side(Face::east, cell, dy, 0.5 * dx / material.kx);
            }
            if (y + 1 < c.ny) {
                const auto above = c.cell(x, y + 1);
                add_link(cell, above, conductance(material.ky, materials[above]->ky, dy, dx));
            } else {
                add_side(Face::north, cell, dx, 0.5 * dy / material.ky);
            }
            if (!x) add_side(Face::west, cell, dy, 0.5 * dx / material.kx);
            if (!y) add_side(Face::south, cell, dx, 0.5 * dy / material.ky);
        }
    }
}

BoundaryOperator HeatOperator::prepare(const Stage& stage) const {
    BoundaryOperator result;
    result.diagonal = internal_degree_;
    const double local_source = stage.generation * config_.dx() * config_.dy();
    result.forcing.assign(capacity_.size(), local_source);
    result.source = stage.generation * volume();
    for (std::size_t side = 0; side < exterior_.size(); ++side) {
        const auto& boundary = stage.sides[side];
        const auto& faces = exterior_[side];
        result.reservoir[side] = boundary.ambient;
        result.entering[side].reserve(faces.size());
        for (const auto& face : faces) {
            const auto g = face_conductance(boundary, face);
            result.entering[side].push_back(g);
            result.diagonal[face.cell] += g;
        }
    }
    double worst = 0;
    for (std::size_t cell = 0; cell < capacity_.size(); ++cell) {
        worst = std::max(worst, result.diagonal[cell] / capacity_[cell]);
    }
    if (!std::isfinite(worst) || worst <= 0) throw std::runtime_error("invalid heat operator rate");
    result.stable_step = 0.9 / worst;
    return result;
}

HeatRates HeatOperator::evaluate(const BoundaryOperator& boundary, const Field& values, Field& slope) const {
    if (values.size() != capacity_.size() || &values == &slope) {
        throw std::runtime_error("incompatible temperature field");
    }
    slope = boundary.forcing;
    for (const auto& link : links_) {
        const auto transfer = link.conductance * (values[link.to] - values[link.from]);
        slope[link.from] += transfer;
        slope[link.to] -= transfer;
    }
    HeatRates rate;
    rate.source = boundary.source;
    for (std::size_t side = 0; side < exterior_.size(); ++side) {
        double combined = 0;
        const auto& faces = exterior_[side];
        for (std::size_t i = 0; i < faces.size(); ++i) {
            const auto cell = faces[i].cell;
            const auto heat = boundary.entering[side][i] * (boundary.reservoir[side] - values[cell]);
            slope[cell] += heat;
            combined += heat;
        }
        rate.boundary[side] = combined;
    }
    for (std::size_t i = 0; i < capacity_.size(); ++i) {
        slope[i] /= capacity_[i];
    }
    return rate;
}

double HeatOperator::energy(const Field& values) const {
    if (values.size() != capacity_.size()) throw std::runtime_error("energy field has wrong size");
    long double total = 0;
    for (std::size_t i = 0; i < values.size(); ++i) {
        total += static_cast<long double>(capacity_[i]) * values[i];
    }
    return static_cast<double>(total);
}
}
