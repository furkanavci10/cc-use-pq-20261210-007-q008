#pragma once
#include "thermal/integrate.hpp"
#include <filesystem>

namespace thermal {
std::string serialize_checkpoint(const Config& config, const Run& run);
Run restore_checkpoint(const Config& config, const std::string& bytes);
void save_checkpoint(const std::filesystem::path& path, const Config& config, const Run& run);
Run load_checkpoint(const std::filesystem::path& path, const Config& config);
}
