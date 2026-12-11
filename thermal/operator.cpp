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

HeatOperator::HeatOperator(const Config& c) : config_(checked_config(c)) {
    build(nullptr);
}

HeatOperator::HeatOperator(const Config& c, const std::vector<char>& active)
    : config_(checked_config(c)) {
    if (active.size() != c.nx * c.ny) throw std::runtime_error("active mask has wrong size");
    build(&active);
}

void HeatOperator::build(const std::vector<char>* mask) {
    const std::size_t count = config_.nx * config_.ny;
    capacity_.assign(count, 0);
    initial_.assign(count, 0);
    internal_degree_.assign(count, 0);
    active_.assign(count, 1);
    restricted_ = mask != nullptr;
    if (mask != nullptr) active_ = *mask;
    active_volume_ = 0;
    for (std::size_t i = 0; i < count; ++i) {
        if (active_[i]) active_volume_ += config_.dx() * config_.dy();
    }
    std::vector<const Material*> materials(count, nullptr);
    for (const auto& b : config_.blocks) {
        const auto& m = config_.materials[b.material];
        for (std::size_t y = b.y0; y < b.y1; ++y) {
            for (std::size_t x = b.x0; x < b.x1; ++x) {
                const auto cell = config_.cell(x, y);
                materials[cell] = &m;
                capacity_[cell] = config_.dx() * config_.dy() * m.capacity;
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
    links_.reserve(2 * count);
    for (std::size_t y = 0; y < config_.ny; ++y) {
        for (std::size_t x = 0; x < config_.nx; ++x) {
            const auto cell = config_.cell(x, y);
            if (!active_[cell]) continue;
            const auto& material = *materials[cell];
            if (x + 1 < config_.nx) {
                const auto right = config_.cell(x + 1, y);
                if (active_[right]) {
                    add_link(cell, right, conductance(material.kx, materials[right]->kx,
                        config_.dx(), config_.dy()));
                } else {
                    add_side(Face::east, cell, config_.dy(), 0.5 * config_.dx() / material.kx);
                }
            } else {
                add_side(Face::east, cell, config_.dy(), 0.5 * config_.dx() / material.kx);
            }
            if (y + 1 < config_.ny) {
                const auto above = config_.cell(x, y + 1);
                if (active_[above]) {
                    add_link(cell, above, conductance(material.ky, materials[above]->ky,
                        config_.dy(), config_.dx()));
                } else {
                    add_side(Face::north, cell, config_.dx(), 0.5 * config_.dy() / material.ky);
                }
            } else {
                add_side(Face::north, cell, config_.dx(), 0.5 * config_.dy() / material.ky);
            }
            if (x == 0) {
                add_side(Face::west, cell, config_.dy(), 0.5 * config_.dx() / material.kx);
            } else if (!active_[cell - 1]) {
                add_side(Face::west, cell, config_.dy(), 0.5 * config_.dx() / material.kx);
            }
            if (y == 0) {
                add_side(Face::south, cell, config_.dx(), 0.5 * config_.dy() / material.ky);
            } else if (!active_[cell - config_.nx]) {
                add_side(Face::south, cell, config_.dx(), 0.5 * config_.dy() / material.ky);
            }
        }
    }
}

BoundaryOperator HeatOperator::prepare(const Stage& stage) const {
    BoundaryOperator result;
    result.diagonal = internal_degree_;
    const double local_source = stage.generation * config_.dx() * config_.dy();
    result.forcing.assign(capacity_.size(), 0.0);
    for (std::size_t cell = 0; cell < capacity_.size(); ++cell) {
        if (active_[cell]) result.forcing[cell] = local_source;
    }
    // The unmasked operator keeps the original whole-domain volume expression so
    // baseline evidence stays bit-stable; masked phases source only active cells.
    result.source = stage.generation * (restricted_ ? active_volume_ : volume());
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
        if (active_[cell]) worst = std::max(worst, result.diagonal[cell] / capacity_[cell]);
    }
    if (!std::isfinite(worst)) throw std::runtime_error("invalid heat operator rate");
    // An empty active domain has no rate; callers step a frozen field with the
    // user step bound instead of rejecting the completed handoff.
    result.stable_step = worst > 0 ? 0.9 / worst : std::numeric_limits<double>::infinity();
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
        if (active_[i]) slope[i] /= capacity_[i];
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

double HeatOperator::energy_mask(const Field& values, const std::vector<char>& mask) const {
    if (values.size() != capacity_.size() || mask.size() != capacity_.size()) {
        throw std::runtime_error("masked energy field has wrong size");
    }
    long double total = 0;
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (mask[i]) total += static_cast<long double>(capacity_[i]) * values[i];
    }
    return static_cast<double>(total);
}

double HeatOperator::energy_cells(const Field& values,
    const std::vector<std::size_t>& cells) const {
    if (values.size() != capacity_.size()) throw std::runtime_error("energy field has wrong size");
    long double total = 0;
    for (std::size_t cell : cells) {
        if (cell >= capacity_.size()) throw std::runtime_error("energy cell out of range");
        total += static_cast<long double>(capacity_[cell]) * values[cell];
    }
    return static_cast<double>(total);
}
}
