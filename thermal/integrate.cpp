#include "thermal/integrate.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace thermal {
namespace {
bool close(double a, double b) {
    return std::abs(a - b) <= 1e-9 * std::max({1.0, std::abs(a), std::abs(b)});
}

class Stepper {
public:
    Stepper(const HeatOperator& op, const BoundaryOperator& rhs, std::size_t count)
        : op_(op), rhs_(rhs), u1_(count), u2_(count), slope_(count), next_(count) {}

    void step(Field& field, double dt, HeatRates& integrated) {
        const auto a = op_.evaluate(rhs_, field, slope_);
        for (std::size_t i = 0; i < field.size(); ++i) {
            u1_[i] = field[i] + dt * slope_[i];
        }
        const auto b = op_.evaluate(rhs_, u1_, slope_);
        for (std::size_t i = 0; i < field.size(); ++i) {
            u2_[i] = 0.75 * field[i] + 0.25 * (u1_[i] + dt * slope_[i]);
        }
        const auto c = op_.evaluate(rhs_, u2_, slope_);
        for (std::size_t i = 0; i < field.size(); ++i) {
            next_[i] = field[i] + (2.0 / 3.0) * (u2_[i] + dt * slope_[i] - field[i]);
            if (!std::isfinite(next_[i]) || std::abs(next_[i]) > 1e16) {
                throw std::runtime_error("temperature advance left the model bounds");
            }
        }
        integrate_heat(integrated, a, b, c, dt);
        field.swap(next_);
    }
    const Field& prior() const { return next_; }
private:
    const HeatOperator& op_;
    const BoundaryOperator& rhs_;
    Field u1_, u2_, slope_, next_;
};
}

Integrator::Integrator(const Config& config) : config_(config), op_(config) {}

Run Integrator::begin() const { return {0, 0, op_.initial(), {}}; }

std::size_t Integrator::count_steps(std::size_t ordinal, const BoundaryOperator& rhs,
    std::size_t remaining) const {
    const double duration = config_.stages[ordinal].end - config_.start(ordinal);
    const double bound = std::min(config_.max_step, rhs.stable_step);
    const double needed = std::ceil(duration / bound);
    if (!std::isfinite(needed) || needed < 1 || needed > static_cast<double>(remaining)) {
        throw std::runtime_error("step budget would be exceeded in stage: " + config_.stages[ordinal].name);
    }
    return static_cast<std::size_t>(needed);
}

StageEvidence Integrator::run_stage(Field& field, std::size_t ordinal, const BoundaryOperator& boundary,
    std::size_t count) const {
    StageEvidence ledger;
    ledger.ordinal = ordinal;
    ledger.steps = count;
    ledger.from = config_.start(ordinal);
    ledger.to = config_.stages[ordinal].end;
    ledger.energy_start = op_.energy(field);
    ledger.smallest_step = std::numeric_limits<double>::infinity();
    std::vector<std::size_t> indices;
    for (const auto& probe : config_.probes) {
        const auto index = config_.cell(probe.x, probe.y);
        indices.push_back(index);
        ledger.probes.push_back(initial_exposure(field[index], probe.threshold, ledger.from));
    }
    Stepper method(op_, boundary, field.size());
    double time = ledger.from;
    const double nominal = (ledger.to - ledger.from) / static_cast<double>(count);
    for (std::size_t i = 1; i <= count; ++i) {
        const double next = i == count ? ledger.to : ledger.from + nominal * static_cast<double>(i);
        const double dt = next - time;
        if (dt <= 0 || dt > boundary.stable_step * (1 + 1e-9)) {
            throw std::runtime_error("time step cannot be represented safely");
        }
        ledger.smallest_step = std::min(ledger.smallest_step, dt);
        ledger.largest_step = std::max(ledger.largest_step, dt);
        method.step(field, dt, ledger.integrated);
        for (std::size_t j = 0; j < indices.size(); ++j) {
            const auto index = indices[j];
            observe(ledger.probes[j], method.prior()[index], field[index],
                config_.probes[j].threshold, time, next);
        }
        time = next;
    }
    for (const auto index : indices) ledger.probe_final.push_back(field[index]);
    ledger.energy_end = op_.energy(field);
    validate_stage_evidence(config_, ledger, ordinal);
    const double scale = std::max({1.0, std::abs(ledger.energy_start), std::abs(ledger.energy_end),
        std::abs(ledger.integrated.total())});
    if (std::abs(balance_residual(ledger)) > 1e-8 * scale) {
        throw std::runtime_error("discrete energy balance outside tolerance");
    }
    return ledger;
}

void Integrator::advance(Run& run, std::size_t target) const {
    validate_run(run);
    if (target < run.completed || target > config_.stages.size()) {
        throw std::runtime_error("target is outside the remaining handoff stages");
    }
    while (run.completed < target) {
        auto boundary = op_.prepare(config_.stages[run.completed]);
        const auto count = count_steps(run.completed, boundary, config_.step_budget - run.steps);
        Field candidate = run.field;
        auto evidence = run_stage(candidate, run.completed, boundary, count);
        run.history.push_back(std::move(evidence));
        run.field.swap(candidate);
        ++run.completed;
        run.steps += count;
    }
}

void Integrator::validate_run(const Run& run) const {
    if (run.completed > config_.stages.size() || run.completed != run.history.size() ||
        run.field.size() != op_.initial().size() || run.steps > config_.step_budget) {
        throw std::runtime_error("invalid checkpoint dimensions or progress");
    }
    if (!std::all_of(run.field.begin(), run.field.end(), [](double t) {
        return std::isfinite(t) && std::abs(t) <= 1e16;
    })) throw std::runtime_error("checkpoint contains invalid temperature");
    std::size_t steps = 0;
    double energy = op_.energy(op_.initial());
    for (std::size_t i = 0; i < run.completed; ++i) {
        const auto& stage = run.history[i];
        validate_stage_evidence(config_, stage, i);
        if (!close(stage.energy_start, energy) || stage.steps > config_.step_budget - steps) {
            throw std::runtime_error("checkpoint history has a gap");
        }
        steps += stage.steps;
        energy = stage.energy_end;
    }
    if (steps != run.steps || !close(energy, op_.energy(run.field))) {
        throw std::runtime_error("checkpoint field conflicts with energy ledger");
    }
    for (std::size_t i = 0; i < config_.probes.size(); ++i) {
        const auto& p = config_.probes[i];
        const auto index = config_.cell(p.x, p.y);
        const double expected = run.completed ? run.history.back().probe_final[i] : op_.initial()[index];
        if (expected != run.field[index]) throw std::runtime_error("checkpoint conflicts with probe ledger");
    }
    if (!run.completed && run.field != op_.initial()) throw std::runtime_error("initial field mismatch");
}
}
