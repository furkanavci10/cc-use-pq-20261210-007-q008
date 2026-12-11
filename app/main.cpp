#include "batch/settlement.hpp"
#include "continuity/checkpoint.hpp"
#include "continuity/files.hpp"
#include "continuity/report.hpp"
#include "evidence/field-review.hpp"
#include "evidence/survey.hpp"
#include <algorithm>
#include <charconv>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace thermal;

void usage(std::ostream& out) {
    out << "thermal-handoff run <scenario> <report>\n"
        << "thermal-handoff pause <scenario> <completed-stages> <checkpoint>\n"
        << "thermal-handoff resume <scenario> <checkpoint> <report>\n"
        << "thermal-handoff inspect <report> <probe>\n"
        << "thermal-handoff verify <scenario> <report>\n"
        << "thermal-handoff measure <scenario> <maximum-KiB>\n"
        << "thermal-handoff compare <scenario> <checkpoint> <survey>\n"
        << "thermal-handoff section <scenario> <checkpoint> <x0> <x1> <y0> <y1> <threshold>\n"
        << "thermal-handoff settle <scenario> <pickups> <batch-report>\n"
        << "thermal-handoff settle-resume <scenario> <pickups> <checkpoint> <batch-report>\n"
        << "thermal-handoff settle-verify <scenario> <pickups> <batch-report>\n"
        << "thermal-handoff batch-inspect <batch-report> <batch-or-probe>\n"
        << "thermal-handoff checkpoint-report <scenario> <checkpoint> <report>\n";
}

std::size_t cardinal(const std::string& text, bool zero_allowed = false) {
    std::size_t result = 0;
    auto parsed = std::from_chars(text.data(), text.data() + text.size(), result);
    if (parsed.ec != std::errc{} || parsed.ptr != text.data() + text.size() || (!result && !zero_allowed)) {
        throw std::runtime_error("expected a positive integer");
    }
    return result;
}

int process(const std::vector<std::string>& args) {
    const auto& command = args.front();
    if (command == "inspect" && args.size() == 3) {
        std::cout << inspect_report(read_file(args[1], 8 * 1024 * 1024), args[2]);
        return 0;
    }
    if (command == "verify" && args.size() == 3) {
        verify_report(args[2], load_config(args[1]));
        std::cout << "verified\n";
        return 0;
    }
    if (command == "compare" && args.size() == 4) {
        const auto config = load_config(args[1]);
        const auto results = compare_survey(config, load_checkpoint(args[2], config), read_survey(args[3]));
        std::cout << survey_report(results);
        return std::any_of(results.begin(), results.end(), [](const auto& row) { return !row.within; }) ? 3 : 0;
    }
    if (command == "section" && args.size() == 8) {
        const auto config = load_config(args[1]);
        const auto run = load_checkpoint(args[2], config);
        const Section section{cardinal(args[3], true), cardinal(args[4]),
            cardinal(args[5], true), cardinal(args[6])};
        std::size_t parsed = 0;
        const double threshold = std::stod(args[7], &parsed);
        if (parsed != args[7].size()) throw std::runtime_error("invalid section threshold");
        std::cout << format_section(config, run, inspect_section(config, run, section, threshold));
        return 0;
    }
    if (command == "batch-inspect" && args.size() == 3) {
        std::cout << batch_inspect_report(read_file(args[1], 16 * 1024 * 1024), args[2]);
        return 0;
    }
    if (command == "checkpoint-report" && args.size() == 4) {
        const auto config = load_config(args[1]);
        const auto run = load_checkpoint(args[2], config);
        save_report(args[3], config, run);
        std::cout << "checkpoint-report stages=" << run.completed << " steps=" << run.steps << '\n';
        return 0;
    }
    if (command == "settle" && args.size() == 4) {
        const auto config = load_config(args[1]);
        const auto manifest = read_pickup_manifest(args[2], config);
        const auto outcome = run_batch_settlement(config, manifest);
        write_once(args[3], outcome.report);
        std::cout << "batch-report stages=" << config.stages.size() << " steps=" << outcome.total_steps
            << " carries=" << outcome.carries.size()
            << " energy-checks=" << (outcome.energy_checks_ok ? "ok" : "fail")
            << " records=" << (outcome.records_ok ? "ok" : "fail") << '\n';
        for (const auto& carry : outcome.carries) {
            std::cout << "carry " << carry.batch << " model=" << carry.model_heat
                << " reference=" << carry.reference_heat
                << " rel-error=" << carry.carry_rel_error << '\n';
        }
        for (const auto& closure : outcome.racks) {
            std::cout << "rack " << closure.after_batch << " rel-error=" << closure.relative_error
                << " pallet=" << closure.exchange_model.boundary[2] << '\n';
        }
        return outcome.closure_ok ? 0 : 1;
    }
    if (command == "settle-resume" && args.size() == 5) {
        const auto config = load_config(args[1]);
        const auto manifest = read_pickup_manifest(args[2], config);
        const auto prefix = load_checkpoint(args[3], config);
        const auto outcome = resume_batch_settlement(config, manifest, prefix);
        write_once(args[4], outcome.report);
        std::cout << "batch-resume stages=" << config.stages.size() << " steps=" << outcome.total_steps
            << " carries=" << outcome.carries.size()
            << " closure=" << (outcome.closure_ok ? "pass" : "fail") << '\n';
        return outcome.closure_ok ? 0 : 1;
    }
    if (command == "settle-verify" && args.size() == 4) {
        const auto config = load_config(args[1]);
        const auto manifest = read_pickup_manifest(args[2], config);
        verify_batch_report(args[3], config, manifest);
        std::cout << "batch-verified\n";
        return 0;
    }
    const bool direct = command == "run" && args.size() == 3;
    const bool pause = command == "pause" && args.size() == 4;
    const bool resume = command == "resume" && args.size() == 4;
    const bool measure = command == "measure" && args.size() == 3;
    if (!(direct || pause || resume || measure)) {
        usage(std::cerr);
        return 2;
    }
    const auto config = load_config(args[1]);
    Integrator solver(config);
    auto run = resume ? load_checkpoint(args[2], config) : solver.begin();
    const auto target = pause ? cardinal(args[2]) : config.stages.size();
    solver.advance(run, target);
    if (pause) {
        save_checkpoint(args[3], config, run);
        std::cout << "checkpoint stages=" << run.completed << " steps=" << run.steps << '\n';
    } else if (measure) {
        const auto maximum = cardinal(args[2]);
        const auto rss = peak_rss_kib();
        const auto& ledger = run.history.back();
        std::cout << "peak_rss_kib=" << rss << " limit_kib=" << maximum
            << " stages=" << run.completed << " steps=" << run.steps
            << " cells=" << run.field.size() << " residual=" << balance_residual(ledger) << '\n';
        if (rss > maximum) throw std::runtime_error("measured peak RSS exceeds budget");
    } else {
        save_report(resume ? args[3] : args[2], config, run);
        std::cout << "report stages=" << run.completed << " steps=" << run.steps << '\n';
    }
    return 0;
}
}

int main(int argc, char** argv) {
    if (argc < 2) {
        usage(std::cerr);
        return 2;
    }
    if (argc == 2 && std::string(argv[1]) == "--help") {
        usage(std::cout);
        return 0;
    }
    try {
        return process(std::vector<std::string>(argv + 1, argv + argc));
    } catch (const std::exception& error) {
        std::cerr << "thermal-handoff: " << error.what() << '\n';
        return 1;
    }
}
