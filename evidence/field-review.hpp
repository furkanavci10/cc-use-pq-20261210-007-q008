#pragma once
#include "thermal/integrate.hpp"

namespace thermal {
struct Section {
    std::size_t x0, x1, y0, y1;
};
struct Zone {
    std::string material;
    std::size_t cells = 0;
    double minimum = 0, maximum = 0, mean = 0, energy = 0;
};
struct SectionReview {
    Section section;
    std::size_t cells = 0, above = 0;
    double minimum = 0, maximum = 0, mean = 0;
    double hottest_x = 0, hottest_y = 0;
    double heat_content = 0;
    double lower_interface = 0, higher_interface = 0;
    std::vector<Zone> zones;
};
SectionReview inspect_section(const Config& config, const Run& run, Section section, double threshold);
std::string format_section(const Config& config, const Run& run, const SectionReview& review);
}
