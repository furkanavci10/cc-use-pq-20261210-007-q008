#include "evidence/exposure.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace thermal {
namespace {
void require(bool valid, const char* message) {
    if (!valid) throw std::runtime_error(message);
}
bool near(double a, double b) {
    return std::abs(a - b) <= 1e-10 * std::max({1.0, std::abs(a), std::abs(b)});
}
}
Exposure initial_exposure(double temp, double threshold, double at) {
    const bool active = temp > threshold;
    return {temp, temp, 0, 0, active ? at : -1, active ? at : -1, active ? 1U : 0U, active};
}

void observe(Exposure& result, double previous, double next, double threshold, double from, double to) {
    if (!(std::isfinite(previous) && std::isfinite(next) && std::isfinite(to) && from < to)) {
        throw std::runtime_error("invalid probe observation");
    }
    result.minimum = std::min(result.minimum, next);
    result.maximum = std::max(result.maximum, next);
    const double a = previous - threshold;
    const double b = next - threshold;
    if (a <= 0 && b <= 0) {
        result.active = false;
        return;
    }
    double begin = from;
    double end = to;
    if (a <= 0) begin += (to - from) * (-a) / (b - a);
    if (b <= 0) end = from + (to - from) * a / (a - b);
    if (!result.active) {
        ++result.episodes;
        if (result.first_onset < 0) result.first_onset = begin;
    }
    result.active = b > 0;
    result.last_above_end = end;
    result.above += end - begin;
    result.excess += 0.5 * (std::max(a, 0.0) + std::max(b, 0.0)) * (end - begin);
}

void integrate_heat(HeatRates& integrated, const HeatRates& a, const HeatRates& b,
    const HeatRates& c, double dt) {
    const auto quadrature = [dt](double x, double y, double z) {
        return dt * (x + y + 4 * z) / 6;
    };
    integrated.source += quadrature(a.source, b.source, c.source);
    for (std::size_t i = 0; i < integrated.boundary.size(); ++i) {
        integrated.boundary[i] += quadrature(a.boundary[i], b.boundary[i], c.boundary[i]);
    }
}

double balance_residual(const StageEvidence& stage) {
    return stage.energy_end - stage.energy_start - stage.integrated.total();
}

Exposure combined_exposure(const Config& config, const std::vector<StageEvidence>& stages, std::size_t index) {
    if (stages.empty() || index >= config.probes.size()) throw std::runtime_error("no probe history");
    Exposure total = stages.front().probes.at(index);
    for (std::size_t i = 1; i < stages.size(); ++i) {
        const auto& latest = stages[i].probes.at(index);
        const double previous = stages[i - 1].probe_final.at(index);
        total.above += latest.above;
        total.excess += latest.excess;
        total.maximum = std::max(total.maximum, latest.maximum);
        total.minimum = std::min(total.minimum, latest.minimum);
        const bool contiguous = total.active && previous > config.probes[index].threshold;
        total.episodes += latest.episodes - (contiguous ? 1 : 0);
        if (total.first_onset < 0) total.first_onset = latest.first_onset;
        if (latest.last_above_end >= 0) total.last_above_end = latest.last_above_end;
        total.active = latest.active;
    }
    return total;
}

bool exceeds(const Exposure& evidence, const Probe& probe) {
    return evidence.excess > probe.limit;
}

void validate_stage_evidence(const Config& c, const StageEvidence& e, std::size_t expected) {
    require(expected < c.stages.size() && e.ordinal == expected, "checkpoint stage order");
    require(e.from == c.start(expected) && e.to == c.stages[expected].end, "checkpoint stage time");
    require(e.steps > 0 && e.steps <= c.step_budget && e.smallest_step > 0 &&
        e.largest_step >= e.smallest_step && e.largest_step <= c.max_step * (1 + 1e-10),
        "invalid stage step evidence");
    require(std::isfinite(e.energy_start) && std::isfinite(e.energy_end) &&
        std::isfinite(e.integrated.total()), "non-finite heat evidence");
    require(near(e.integrated.source, c.stages[expected].generation * c.width * c.height * (e.to - e.from)),
        "stage source energy does not match its duration");
    require(e.probes.size() == c.probes.size() && e.probe_final.size() == c.probes.size(),
        "stage probe inventory does not match");
    for (std::size_t i = 0; i < e.probes.size(); ++i) {
        const auto& p = e.probes[i];
        const double final = e.probe_final[i];
        const double threshold = c.probes[i].threshold;
        require(std::isfinite(p.minimum) && std::isfinite(p.maximum) &&
            std::isfinite(p.above) && std::isfinite(p.excess) && std::isfinite(final) &&
            p.minimum <= final && final <= p.maximum &&
            p.above >= 0 && p.above <= (e.to - e.from) * (1 + 1e-10) && p.excess >= 0 &&
            p.active == (final > threshold), "invalid observation extrema or exposure");
        if (p.episodes == 0) {
            require(p.first_onset == -1 && p.last_above_end == -1 && !p.active &&
                p.above == 0 && p.excess == 0, "unexpected empty exposure");
        } else {
            require(p.episodes <= e.steps + 1 && p.first_onset >= e.from &&
                p.last_above_end >= p.first_onset && p.last_above_end <= e.to,
                "threshold crossing outside stage");
        }
    }
}
}
