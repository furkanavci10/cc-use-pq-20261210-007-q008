#include "tests/check.hpp"
#include "evidence/field-review.hpp"
#include "thermal/integrate.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>

using namespace thermal;
namespace {
constexpr double pi = 3.14159265358979323846;

void uniform() {
    auto c = base();
    c.stages = {{"same", 0.31, {}, 0}, {"still", 0.82, {}, 0}};
    Integrator solver(c);
    auto run = solver.begin();
    solver.advance(run, 2);
    for (double t : run.field) near(t, 4, 1e-13, "insulated uniform field");
    near(run.history[0].energy_start, 43.2, 1e-12, "absolute heat inventory");
    near(run.history[1].energy_start, run.history[0].energy_end, 1e-12, "handoff energy");
    for (const auto& stage : run.history) {
        near(stage.integrated.total(), 0, 0, "insulated boundary power");
        near(balance_residual(stage), 0, 1e-12, "stationary balance");
        check(stage.smallest_step > 0, "positive step");
        check(stage.largest_step <= c.max_step + 1e-14, "requested step bound");
    }
    const auto result = combined_exposure(c, run.history, 0);
    near(result.above, 0, 0, "uniform case exposure");
    check(!exceeds(result, c.probes[0]), "uniform within threshold");
}
void heating() {
    auto c = base();
    c.stages = {{"load", 0.4, {}, 90}, {"shed", 0.9, {}, -36}};
    c.probes[0].threshold = 5.3;
    c.probes[0].limit = 0.05;
    Integrator solver(c);
    auto run = solver.begin();
    solver.advance(run, 2);
    for (double t : run.field) near(t, 5, 1e-12, "uniform source analytic final");
    auto& first = run.history[0];
    auto& second = run.history[1];
    near(first.probe_final[0], 6, 1e-12, "uniform end load");
    near(second.probe_final[0], 5, 1e-12, "uniform end shed");
    near(first.integrated.source, 21.6, 2e-12, "source heat load");
    near(second.integrated.source, -10.8, 2e-12, "source heat shed");
    near(balance_residual(first), 0, 2e-11, "source stage energy");
    near(balance_residual(second), 0, 2e-11, "sink stage energy");
    const auto result = combined_exposure(c, run.history, 0);
    near(result.minimum, 4, 1e-12, "probe min");
    near(result.maximum, 6, 1e-12, "probe max");
    near(result.first_onset, 0.26, 1e-12, "analytic upward crossing");
    near(result.last_above_end, 0.75, 1e-12, "analytic downward crossing");
    near(result.above, 0.49, 1e-12, "continuous across boundary");
    near(result.excess, 0.1715, 1e-12, "independently integrated triangle");
    check(result.episodes == 1 && !result.active, "one continuing excursion");
    check(exceeds(result, c.probes[0]), "configured engineering threshold exceeded");
}
Config wave(std::size_t n) {
    auto c = base(n, n);
    c.width = c.height = 1;
    c.blocks.clear();
    c.stages[0].end = 0.13;
    for (std::size_t y = 0; y < n; ++y) {
        for (std::size_t x = 0; x < n; ++x) {
            const double phase = std::cos(pi * (x + 0.5) / n) * std::cos(pi * (y + 0.5) / n);
            c.blocks.push_back({x, x + 1, y, y + 1, 0, 8 + 3 * phase});
        }
    }
    return c;
}
double wave_error(std::size_t n, double dt, bool semidiscrete) {
    auto c = wave(n);
    c.max_step = dt;
    const auto& a = c.materials[0];
    const double factor = semidiscrete ? 4 * n * n * std::pow(std::sin(pi / (2 * n)), 2) : pi * pi;
    const double decay = std::exp(-factor * (a.kx + a.ky) * c.stages[0].end / a.capacity);
    Integrator solver(c);
    auto run = solver.begin();
    const auto initial = run.field;
    solver.advance(run, 1);
    double error = 0;
    long double energy = 0;
    for (std::size_t i = 0; i < run.field.size(); ++i) {
        const double expected = 8 + (initial[i] - 8) * decay;
        error = std::max(error, std::abs(run.field[i] - expected));
        energy += run.field[i];
    }
    near(static_cast<double>(energy / run.field.size()), 8, 1e-11, "cosine has zero net heat");
    return error;
}
void convergence() {
    const auto coarse = wave_error(8, 0.01, false);
    const auto middle = wave_error(16, 0.01, false);
    const auto fine = wave_error(32, 0.01, false);
    check(coarse > 1e-4 && fine < 0.0004, "independent cosine value bounds");
    check(coarse / middle > 3.7 && middle / fine > 3.7, "expected second order spatial convergence");
    const auto t0 = wave_error(8, 0.026, true);
    const auto t1 = wave_error(8, 0.013, true);
    const auto t2 = wave_error(8, 0.0065, true);
    check(t2 < 1.4e-8 && t2 > 1e-9, "time error on resolved mode");
    check(t0 / t1 > 7.5 && t1 / t2 > 7.5, "third order time convergence");
    std::cout << "space_errors " << coarse << ' ' << middle << ' ' << fine << '\n';
    std::cout << "time_errors " << t0 << ' ' << t1 << ' ' << t2 << '\n';
}
void composite() {
    auto c = base(12, 6);
    c.materials = {{"inner", 1, 2, 25}, {"outer", 0.2, 3, 15}};
    c.stages[0].end = 0.31;
    c.stages[0].sides = {{{BoundaryKind::film, 25, 3}, {BoundaryKind::fixed, 3, 0}, {}, {}}};
    c.blocks.clear();
    const double q = (25 - 3) / (1.0 / 3 + 0.5 / 1 + 0.5 / 0.2);
    for (std::size_t x = 0; x < c.nx; ++x) {
        const double loc = (x + 0.5) * c.dx();
        const double bulk_drop = loc <= 0.5 ? loc : 0.5 + (loc - 0.5) / 0.2;
        const double temperature = 25 - q * (1.0 / 3 + bulk_drop);
        c.blocks.push_back({x, x + 1, 0, c.ny, x < 6 ? 0U : 1U, temperature});
    }
    Integrator solver(c);
    auto run = solver.begin();
    const auto reference = run.field;
    solver.advance(run, 1);
    for (std::size_t i = 0; i < reference.size(); ++i) {
        near(run.field[i], reference[i], 1e-12, "composite steady solution");
    }
    const auto& e = run.history[0];
    near(e.integrated.boundary[0], q * c.height * e.to, 1e-12, "film heat sign and magnitude");
    near(e.integrated.boundary[1], -q * c.height * e.to, 1e-12, "fixed heat magnitude");
    near(e.integrated.boundary[2], 0, 0, "insulated south flux");
    near(e.integrated.boundary[3], 0, 0, "insulated north flux");
    const auto left = inspect_section(c, run, {0, 6, 0, c.ny}, 14);
    const auto right = inspect_section(c, run, {6, 12, 0, c.ny}, 14);
    near(left.higher_interface, -q * c.height, 1e-12, "internal section leakage");
    near(right.lower_interface, q * c.height, 1e-12, "opposite interface transfer");
    near(left.heat_content + right.heat_content, e.energy_end, 1e-10, "partitioned heat inventory");
    check(left.zones[0].material == "inner" && right.zones[0].material == "outer", "per-material evidence");
    check(left.maximum > right.maximum, "piecewise drop ordered");
    near(right.hottest_x, 6.5 * c.dx(), 1e-12, "hotspot center");
    const auto mixed = inspect_section(c, run, {4, 8, 1, 5}, 14);
    check(mixed.cells == 16 && mixed.zones[0].cells == 8 && mixed.zones[1].cells == 8,
        "mixed section material membership");
    near(mixed.mean, (mixed.zones[0].mean + mixed.zones[1].mean) / 2, 1e-12, "area-mean");
    check(mixed.above > 0 && mixed.above <= mixed.cells, "threshold cell count");
    check(format_section(c, run, mixed).find("inside_interface") != std::string::npos,
        "section evidence rendered");
    std::cout << "composite_flux " << q * c.height << '\n';
}
void boundary_change() {
    auto c = base(8, 6);
    c.stages = {{"hot", 0.037, {{{BoundaryKind::fixed, 24, 0}, {}, {}, {}}}, 0},
        {"sealed", 0.079, {}, 0},
        {"cold", 0.11, {{{BoundaryKind::film, -10, 20}, {}, {}, {}}}, 0}};
    c.probes = {{"edge", 0, 2, 5, 0.001}, {"deep", 6, 2, 5, 0.001}};
    Integrator solver(c);
    auto run = solver.begin();
    solver.advance(run, 3);
    const auto& warm = run.history[0];
    const auto& sealed = run.history[1];
    const auto& cold = run.history[2];
    check(warm.integrated.boundary[0] > 0 && cold.integrated.boundary[0] < 0, "boundary signs");
    near(sealed.integrated.total(), 0, 0, "boundary stage switch exact");
    near(sealed.energy_end, warm.energy_end, 1e-10, "insulated stage continuity");
    near(cold.energy_start, sealed.energy_end, 1e-10, "next stage energy ancestry");
    check(warm.probe_final[0] > warm.probe_final[1], "edge hotter first");
    near(warm.from, 0, 0, "exact first stage beginning");
    near(cold.to, 0.11, 0, "exact time horizon");
    near(warm.to, sealed.from, 0, "no step crosses boundary change");
    check(*std::max_element(run.field.begin(), run.field.end()) <= 24, "no positive overshoot");
    check(*std::min_element(run.field.begin(), run.field.end()) >= -10, "no negative overshoot");
    std::cout << "boundary_heat " << warm.integrated.boundary[0] << ' ' << cold.integrated.boundary[0] << '\n';
}
}
void numerics() {
    uniform();
    heating();
    convergence();
    composite();
    boundary_change();
}
