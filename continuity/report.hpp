#pragma once
#include "thermal/integrate.hpp"
#include <filesystem>
#include <string>

namespace thermal {
std::string make_report(const Config& config, const Run& run);
void save_report(const std::filesystem::path& path, const Config& config, const Run& run);
std::string inspect_report(std::string content, const std::string& probe);
void verify_report(const std::filesystem::path& path, const Config& config);
std::size_t peak_rss_kib();
}
