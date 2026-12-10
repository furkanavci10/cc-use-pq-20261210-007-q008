#include "continuity/report.hpp"
#include "continuity/files.hpp"
#include <algorithm>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <sys/resource.h>

namespace thermal {
namespace {
constexpr std::size_t report_limit = 8 * 1024 * 1024;

void write_observation(std::ostream& out, const Exposure& p, double temperature) {
    out << temperature << ' ' << p.minimum << ' ' << p.maximum << ' ' << p.above << ' ' << p.excess
        << ' ' << p.first_onset << ' ' << p.last_above_end << ' ' << p.episodes;
}
void write_heat(std::ostream& out, const HeatRates& heat) {
    out << heat.source;
    for (double side : heat.boundary) out << ' ' << side;
}
}

std::string make_report(const Config& config, const Run& run) {
    Integrator(config).validate_run(run);
    if (run.history.empty()) throw std::runtime_error("no completed stage to report");
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    const auto [lo, hi] = std::minmax_element(run.field.begin(), run.field.end());
    out << "scenario " << hex_fingerprint(fingerprint(canonical_config(config))) << '\n';
    out << "progress " << run.completed << ' ' << config.stages.size() << ' ' << run.steps << '\n';
    out << "range " << *lo << ' ' << *hi << " kelvin-offset\n";
    double total_residual = 0;
    HeatRates total_heat;
    for (const auto& stage : run.history) {
        out << "stage " << config.stages[stage.ordinal].name << ' ' << stage.from << ' ' << stage.to
            << ' ' << stage.steps << ' ' << stage.energy_start << ' ' << stage.energy_end << ' ';
        write_heat(out, stage.integrated);
        out << ' ' << balance_residual(stage) << ' ' << stage.smallest_step << ' ' << stage.largest_step << '\n';
        total_residual += balance_residual(stage);
        total_heat.source += stage.integrated.source;
        for (std::size_t i = 0; i < 4; ++i) total_heat.boundary[i] += stage.integrated.boundary[i];
        for (std::size_t i = 0; i < config.probes.size(); ++i) {
            out << "reading " << config.probes[i].name << ' ' << config.stages[stage.ordinal].name << ' ';
            write_observation(out, stage.probes[i], stage.probe_final[i]);
            out << '\n';
        }
    }
    out << "energy ";
    write_heat(out, total_heat);
    out << ' ' << total_residual << '\n';
    bool attention = false;
    for (std::size_t i = 0; i < config.probes.size(); ++i) {
        const auto& probe = config.probes[i];
        const auto exposure = combined_exposure(config, run.history, i);
        const bool above = exceeds(exposure, probe);
        attention = attention || above;
        out << "probe " << probe.name << ' ' << probe.threshold << ' ' << probe.limit << ' ';
        write_observation(out, exposure, run.history.back().probe_final[i]);
        out << ' ' << (above ? "exceeded" : "within") << '\n';
    }
    out << "outcome " << (attention ? "review" : (run.completed < config.stages.size() ? "partial" : "within"))
        << '\n';
    return envelope("REPORT", out.str());
}

void save_report(const std::filesystem::path& path, const Config& config, const Run& run) {
    auto rendered = make_report(config, run);
    if (rendered.size() > report_limit) throw std::runtime_error("report exceeds maximum size");
    write_once(path, rendered);
}

std::string inspect_report(std::string content, const std::string& probe) {
    std::istringstream rows(open_envelope(content, "REPORT"));
    std::ostringstream result;
    std::string line;
    bool matched = false;
    while (std::getline(rows, line)) {
        std::istringstream row(line);
        std::string group, name;
        row >> group;
        if (group == "scenario" || group == "progress" || group == "energy" || group == "outcome") {
            result << line << '\n';
            continue;
        }
        if ((group == "reading" || group == "probe") && row >> name && name == probe) {
            result << line << '\n';
            if (group == "probe") matched = true;
        }
    }
    if (!matched) throw std::runtime_error("probe does not exist in report");
    return result.str();
}

void verify_report(const std::filesystem::path& path, const Config& config) {
    const auto saved = read_file(path, report_limit);
    std::istringstream body(open_envelope(saved, "REPORT"));
    std::string tag, expected;
    if (!(body >> tag >> expected) || tag != "scenario" ||
        expected != hex_fingerprint(fingerprint(canonical_config(config)))) {
        throw std::runtime_error("report belongs to a different scenario");
    }
    std::size_t completed = 0;
    if (!(body >> tag >> completed) || tag != "progress" || completed == 0 ||
        completed > config.stages.size()) {
        throw std::runtime_error("report progress does not match scenario");
    }
    Integrator integrator(config);
    auto replay = integrator.begin();
    integrator.advance(replay, completed);
    if (saved != make_report(config, replay)) throw std::runtime_error("report differs from deterministic replay");
}

std::size_t peak_rss_kib() {
    rusage usage{};
    if (getrusage(RUSAGE_SELF, &usage) != 0 || usage.ru_maxrss <= 0) {
        throw std::runtime_error("cannot measure Linux peak RSS");
    }
    return static_cast<std::size_t>(usage.ru_maxrss);
}
}
