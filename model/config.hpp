#pragma once
#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <iosfwd>
#include <string>
#include <vector>

namespace thermal {
enum class Face : std::size_t { west, east, south, north };
enum class BoundaryKind { insulated, fixed, film };

struct Material {
    std::string name;
    double kx;
    double ky;
    double capacity;
};

struct Block {
    std::size_t x0, x1, y0, y1;
    std::size_t material;
    double initial;
};

struct Boundary {
    BoundaryKind kind = BoundaryKind::insulated;
    double ambient = 0;
    double transfer = 0;
};

struct Stage {
    std::string name;
    double end;
    std::array<Boundary, 4> sides;
    double generation;
};

struct Probe {
    std::string name;
    std::size_t x, y;
    double threshold;
    double limit;
};

// A named transport batch position: a half-open grid rectangle occupied by one
// inert sample on the pallet. Batches are pairwise disjoint; a pickup removes
// the whole rectangle at a stage boundary.
struct Batch {
    std::string name;
    std::size_t x0, x1, y0, y1;
};

struct Config {
    std::size_t nx = 0, ny = 0;
    double width = 0, height = 0, max_step = 0;
    std::size_t step_budget = 0;
    std::vector<Material> materials;
    std::vector<Block> blocks;
    std::vector<Stage> stages;
    std::vector<Probe> probes;
    std::vector<Batch> batches;

    std::size_t cell(std::size_t x, std::size_t y) const;
    double dx() const;
    double dy() const;
    double start(std::size_t stage) const;
};

constexpr std::size_t max_cells = 262144;
constexpr std::size_t max_stages = 128;
constexpr std::size_t max_probes = 64;
constexpr std::size_t max_batches = 64;

const char* name_of(Face face);
void validate(const Config& config);
Config parse_config(std::istream& stream);
Config load_config(const std::filesystem::path& path);
std::string canonical_config(const Config& config);
std::uint64_t fingerprint(const std::string& text);
std::string hex_fingerprint(std::uint64_t value);
}
