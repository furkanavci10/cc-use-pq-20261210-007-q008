#include "evidence/survey.hpp"
#include "continuity/files.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <set>
#include <sstream>
#include <stdexcept>

namespace thermal {
namespace {
template<typename Item>
std::size_t find_name(const std::vector<Item>& items, const std::string& name) {
    const auto it = std::find_if(items.begin(), items.end(), [&](const Item& item) {
        return item.name == name;
    });
    if (it == items.end()) throw std::runtime_error("unknown measurement coordinate: " + name);
    return static_cast<std::size_t>(it - items.begin());
}
bool valid_temperature(double value) {
    return std::isfinite(value) && value >= -200 && value <= 1000;
}
}
std::vector<SurveyPoint> read_survey(const std::filesystem::path& path) {
    const auto bytes = read_file(path, 256 * 1024);
    std::istringstream lines(bytes);
    std::string line;
    std::vector<SurveyPoint> result;
    bool heading = false;
    std::size_t count = 0;
    while (std::getline(lines, line)) {
        ++count;
        if (line.size() > 1024 || result.size() >= 8192) {
            throw std::runtime_error("survey exceeds record limits");
        }
        if (const auto pos = line.find('#'); pos != std::string::npos) line.resize(pos);
        std::istringstream row(line);
        row.imbue(std::locale::classic());
        std::string stage;
        if (!(row >> stage)) continue;
        if (!heading) {
            std::string version, extra;
            if (stage != "SURVEY" || !(row >> version) || version != "1" || row >> extra) {
                throw std::runtime_error("expected SURVEY 1");
            }
            heading = true;
            continue;
        }
        SurveyPoint point{};
        point.stage = stage;
        std::string extra;
        if (!(row >> point.probe >> point.observed >> point.tolerance) || row >> extra ||
            !valid_temperature(point.observed) || point.tolerance < 0 ||
            point.tolerance > 1000 || !std::isfinite(point.tolerance)) {
            throw std::runtime_error("invalid survey row: " + std::to_string(count));
        }
        result.push_back(point);
    }
    if (!heading || result.empty()) throw std::runtime_error("survey has no observations");
    return result;
}

std::vector<SurveyResult> compare_survey(const Config& config, const Run& run,
    const std::vector<SurveyPoint>& measurements) {
    Integrator(config).validate_run(run);
    std::set<std::pair<std::size_t, std::size_t>> checked;
    std::vector<SurveyResult> results;
    results.reserve(measurements.size());
    for (const auto& fact : measurements) {
        const auto stage = find_name(config.stages, fact.stage);
        const auto probe = find_name(config.probes, fact.probe);
        if (stage >= run.completed) throw std::runtime_error("survey asks for an unfinished stage");
        if (!checked.emplace(stage, probe).second) throw std::runtime_error("duplicate survey point");
        const auto predicted = run.history[stage].probe_final[probe];
        const auto difference = predicted - fact.observed;
        results.push_back({fact, predicted, difference, std::abs(difference) <= fact.tolerance});
    }
    return results;
}

std::string survey_report(const std::vector<SurveyResult>& results) {
    if (results.empty()) throw std::runtime_error("cannot report an empty survey");
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    std::size_t misses = 0;
    double peak = 0;
    long double squares = 0;
    for (const auto& row : results) {
        if (!row.within) ++misses;
        peak = std::max(peak, std::abs(row.difference));
        squares += static_cast<long double>(row.difference) * row.difference;
        out << "comparison " << row.reference.stage << ' ' << row.reference.probe << ' '
            << row.reference.observed << ' ' << row.predicted << ' ' << row.difference << ' '
            << row.reference.tolerance << ' ' << (row.within ? "within" : "outside") << '\n';
    }
    out << "residuals " << results.size() << ' ' << misses << ' ' << peak << ' '
        << std::sqrt(static_cast<double>(squares / results.size())) << '\n';
    return out.str();
}
}
