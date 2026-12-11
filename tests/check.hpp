#pragma once
#include "model/config.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

inline void check(bool predicate, const std::string& message) {
    if (!predicate) throw std::runtime_error(message);
}
inline void near(double actual, double expected, double bound, const std::string& message) {
    if (!std::isfinite(actual) || std::abs(actual - expected) > bound) {
        std::cerr << message << ": actual=" << actual << " expected=" << expected << " bound=" << bound << '\n';
        throw std::runtime_error(message);
    }
}
template<class F>
void rejects(F fn, const std::string& reason) {
    try {
        fn();
    } catch (const std::exception& error) {
        check(std::string(error.what()).find(reason) != std::string::npos,
            "unexpected exception: " + std::string(error.what()));
        return;
    }
    throw std::runtime_error("missing expected error: " + reason);
}
inline thermal::Config base(std::size_t nx = 10, std::size_t ny = 6) {
    thermal::Config c;
    c.nx = nx;
    c.ny = ny;
    c.width = 1.0;
    c.height = 0.6;
    c.max_step = 0.04;
    c.step_budget = 100000;
    c.materials = {{"plain", 1, 1.5, 18}};
    c.blocks = {{0, nx, 0, ny, 0, 4}};
    c.stages = {{"carry", 0.4, {}, 0}};
    c.probes = {{"central", nx / 2, ny / 2, 5, 0.15}};
    return c;
}
void numerics();
void continuity();
void contract();
void batch_suite();
