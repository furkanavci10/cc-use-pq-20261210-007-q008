#include "tests/check.hpp"
#include "continuity/checkpoint.hpp"
#include "continuity/files.hpp"
#include "continuity/report.hpp"
#include "evidence/field-review.hpp"
#include "evidence/survey.hpp"
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <unistd.h>

using namespace thermal;
namespace {
struct Scratch {
    std::filesystem::path path;
    Scratch() {
        auto pattern = (std::filesystem::temp_directory_path() / "thermal-test-XXXXXX").string();
        const char* created = mkdtemp(pattern.data());
        if (!created) throw std::runtime_error("cannot create private test scratch");
        path = created;
    }
    ~Scratch() {
        std::error_code error;
        std::filesystem::remove_all(path, error);
    }
};
Config trip() {
    auto c = base();
    c.stages = {
        {"loading", 0.21, {{{BoundaryKind::fixed, 30, 0}, {}, {}, {}}}, 0},
        {"handoff", 0.37, {{{}, {}, {}, {BoundaryKind::film, 30, 5}}}, 20},
        {"arrival", 0.71, {{{BoundaryKind::film, -3, 20}, {}, {}, {}}}, 0},
    };
    c.probes = {{"wall", 0, 2, 6, 0.01}, {"spine", 7, 5, 6, 0.01}};
    return c;
}

void recover() {
    Scratch scratch;
    const auto c = trip();
    const auto path = scratch.path / "stage.checkpoint";
    const auto report_path = scratch.path / "arrival.report";
    const auto same_path = scratch.path / "direct.report";
    Integrator solver(c);
    auto stopped = solver.begin();
    solver.advance(stopped, 1);
    save_checkpoint(path, c, stopped);
    const auto checkpoint_first = read_file(path, 1 << 20);
    save_checkpoint(path, c, stopped);
    check(checkpoint_first == read_file(path, 1 << 20), "identical retry is stable");
    auto resumed = load_checkpoint(path, c);
    check(resumed.field == stopped.field, "exact source field");
    check(resumed.history[0].probe_final == stopped.history[0].probe_final, "exact initial evidence");
    check(resumed.completed == 1 && resumed.steps == stopped.steps, "resume identity");
    solver.advance(resumed, 3);
    auto uninterrupted = solver.begin();
    solver.advance(uninterrupted, 3);
    check(uninterrupted.field == resumed.field, "bitwise same continuation");
    save_report(same_path, c, uninterrupted);
    save_report(report_path, c, resumed);
    check(read_file(same_path, 1 << 20) == read_file(report_path, 1 << 20),
        "independent full and resumed records identical");
    verify_report(report_path, c);
    const auto focused = inspect_report(read_file(report_path, 1 << 20), "wall");
    check(focused.find("reading wall loading") != std::string::npos, "first evidence in final export");
    check(focused.find("reading wall arrival") != std::string::npos, "last evidence in final export");
    check(focused.find("reading spine") == std::string::npos, "probe scoped report");
    check(focused.find("outcome review") != std::string::npos, "requested review");
    rejects([&] { inspect_report(read_file(report_path, 1 << 20), "unknown"); }, "does not exist");
    const auto c2 = [&] { auto changed = c; changed.stages[2].sides[0].ambient = 0; return changed; }();
    rejects([&] { load_checkpoint(path, c2); }, "different complete scenario");
    rejects([&] { verify_report(report_path, c2); }, "different scenario");
    rejects([&] { save_checkpoint(path, c, resumed); }, "already contains a different result");
    check(read_file(path, 1 << 20) == checkpoint_first, "published checkpoint never overwritten");
}
void incomplete_and_retry() {
    Scratch scratch;
    auto c = trip();
    c.probes[0].limit = 1e10;
    c.probes[1].limit = 1e10;
    Integrator solver(c);
    auto cold = solver.begin();
    rejects([&] { make_report(c, cold); }, "no completed stage");
    solver.advance(cold, 1);
    auto partial = make_report(c, cold);
    check(partial.find("outcome partial") != std::string::npos, "partial never claims final eligibility");
    const auto path = scratch.path / "partial.report";
    save_report(path, c, cold);
    verify_report(path, c);
    solver.advance(cold, 3);
    rejects([&] { save_report(path, c, cold); }, "already contains a different result");
    check(partial == read_file(path, 1 << 20), "partial persists precisely");
    const auto final = scratch.path / "final.report";
    save_report(final, c, cold);
    check(make_report(c, cold).find("outcome within") != std::string::npos, "complete within");
    verify_report(final, c);
    rejects([&] { solver.advance(cold, 2); }, "outside the remaining");
    rejects([&] { solver.advance(cold, 4); }, "outside the remaining");
    std::ofstream(scratch.path / ".thermal-preexisting") << "interrupted process";
    save_report(final, c, cold);
    check(std::filesystem::exists(scratch.path / ".thermal-preexisting"), "ignore abandoned file");
}
void invalid_checkpoint() {
    const auto c = trip();
    Integrator solver(c);
    auto run = solver.begin();
    solver.advance(run, 1);
    auto bytes = serialize_checkpoint(c, run);
    auto damaged = bytes;
    damaged.back() ^= 1;
    rejects([&] { restore_checkpoint(c, damaged); }, "checksum");
    rejects([&] { restore_checkpoint(c, bytes.substr(0, 8)); }, "header");
    const auto body = open_envelope(bytes, "CHECKPOINT");
    rejects([&] { restore_checkpoint(c, envelope("CHECKPOINT", body + "\nother data")); }, "trailing");
    auto oversize = body;
    const auto progress = oversize.find("progress 1 ");
    const auto end = oversize.find('\n', progress);
    oversize.replace(progress, end - progress, "progress 1 1 4294967295");
    rejects([&] { restore_checkpoint(c, envelope("CHECKPOINT", oversize)); }, "dimensions");
    auto no_field = body.substr(0, body.find("field"));
    rejects([&] { restore_checkpoint(c, envelope("CHECKPOINT", no_field)); }, "incomplete");
    run.history[0].energy_end += 2;
    rejects([&] { solver.validate_run(run); }, "energy ledger");
    run.history[0].energy_end -= 2;
    run.history[0].probe_final[0] -= 1;
    rejects([&] { solver.validate_run(run); }, "probe ledger");
    auto empty = solver.begin();
    empty.field[10] += 1;
    empty.field[11] -= 1;
    rejects([&] { solver.validate_run(empty); }, "initial field mismatch");
}
void interrupted_advance() {
    auto c = trip();
    c.stages[0].sides = {};
    c.stages[0].end = 0.013;
    c.max_step = 0.03;
    c.step_budget = 1;
    Integrator solver(c);
    auto run = solver.begin();
    rejects([&] { solver.advance(run, 3); }, "step budget");
    check(run.completed == 1 && run.steps == 1 && run.history.size() == 1,
        "successful prefix retained but failing stage not committed");
    check(std::all_of(run.field.begin(), run.field.end(), [](double x) { return x == 4; }),
        "unadvanced candidate cannot leak");
    const auto replay = restore_checkpoint(c, serialize_checkpoint(c, run));
    check(replay.completed == 1, "valid committed prefix after error");
    rejects([&] { solver.advance(run, 2); }, "step budget");
    check(run.field == replay.field, "repeated failure preserves same state");
}
void measurement_comparison() {
    Scratch scratch;
    const auto scenario = trip();
    Integrator solver(scenario);
    auto run = solver.begin();
    solver.advance(run, 2);
    const auto path = scratch.path / "probe.survey";
    write_once(path, "SURVEY 1\nloading wall 5 25\nhandoff spine 20 0.001\n");
    const auto measurements = read_survey(path);
    const auto result = compare_survey(scenario, run, measurements);
    check(result.size() == 2, "both independent observations kept");
    check(result.front().within && !result.back().within, "separate per-observation tolerance");
    check(result.back().difference < 0, "signed measurement residual");
    check(survey_report(result).find("residuals 2 1 ") != std::string::npos, "survey summary");
    auto duplicate = measurements;
    duplicate.push_back(duplicate.front());
    rejects([&] { compare_survey(scenario, run, duplicate); }, "duplicate survey point");
    duplicate.pop_back();
    duplicate.back().stage = "arrival";
    rejects([&] { compare_survey(scenario, run, duplicate); }, "unfinished stage");
    duplicate.back().probe = "missing";
    rejects([&] { compare_survey(scenario, run, duplicate); }, "unknown measurement coordinate");
    const auto broken = scratch.path / "broken.survey";
    write_once(broken, "SURVEY 1\nloading wall 5 -1\n");
    rejects([&] { read_survey(broken); }, "invalid survey row");
}

void report_error_cases() {
    Scratch scratch;
    const auto c = trip();
    Integrator solver(c);
    auto end = solver.begin();
    solver.advance(end, c.stages.size());
    const auto p = scratch.path / "a.report";
    const auto bytes = make_report(c, end);
    auto body = open_envelope(bytes, "REPORT");
    const auto pos = body.find("outcome review");
    check(pos != std::string::npos, "review marker in test report");
    body.replace(pos, 14, "outcome within");
    write_once(p, envelope("REPORT", body));
    rejects([&] { verify_report(p, c); }, "deterministic replay");
    const auto link = scratch.path / "link.report";
    std::filesystem::create_symlink(p, link);
    rejects([&] { read_file(link, 1 << 20); }, "ordinary evidence");
    rejects([&] { read_file(p, 6); }, "byte limit");
    rejects([&] { open_envelope(bytes, "CHECKPOINT"); }, "type, version");
    const auto snapshot = solver.begin();
    rejects([&] { inspect_section(c, snapshot, {3, 3, 0, 1}, 2); }, "nonempty");
    const auto measured = peak_rss_kib();
    check(measured > 100 && measured < (1U << 27), "RSS meaningfully measurable");
}
}
void continuity() {
    recover();
    incomplete_and_retry();
    invalid_checkpoint();
    interrupted_advance();
    measurement_comparison();
    report_error_cases();
}
