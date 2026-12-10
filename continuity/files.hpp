#pragma once
#include <filesystem>
#include <string>

namespace thermal {
std::string read_file(const std::filesystem::path& path, std::size_t limit);
void write_once(const std::filesystem::path& path, const std::string& bytes);
std::string envelope(const std::string& kind, const std::string& body);
std::string open_envelope(const std::string& content, const std::string& kind);
}
