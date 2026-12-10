#pragma once
#include "thermal/integrate.hpp"
#include <filesystem>
#include <string>
#include <vector>

namespace thermal {
struct SurveyPoint {
    std::string stage;
    std::string probe;
    double observed;
    double tolerance;
};
struct SurveyResult {
    SurveyPoint reference;
    double predicted;
    double difference;
    bool within;
};

std::vector<SurveyPoint> read_survey(const std::filesystem::path& path);
std::vector<SurveyResult> compare_survey(const Config& config, const Run& run,
    const std::vector<SurveyPoint>& measurements);
std::string survey_report(const std::vector<SurveyResult>& results);
}
