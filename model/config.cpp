#include "model/config.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <unordered_set>

namespace thermal {
namespace {
constexpr double min_extent = 1e-4;
constexpr double max_extent = 1000;
constexpr double max_duration = 1e7;

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}
bool between(double value, double lo, double hi) {
    return std::isfinite(value) && value >= lo && value <= hi;
}
bool identifier(const std::string& name) {
    return !name.empty() && name.size() <= 32 &&
        std::all_of(name.begin(), name.end(), [](unsigned char c) {
            return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') ||
                (c >= '0' && c <= '9') || c == '-' || c == '_';
        });
}
void label(std::unordered_set<std::string>& seen, const std::string& name) {
    require(identifier(name) && seen.insert(name).second, "invalid or duplicate name: " + name);
}
Boundary parse_boundary(std::istream& row) {
    std::string key;
    Boundary result;
    require(static_cast<bool>(row >> key), "missing boundary kind");
    if (key == "insulated") return result;
    if (key == "fixed") {
        result.kind = BoundaryKind::fixed;
        require(static_cast<bool>(row >> result.ambient), "missing fixed temperature");
        return result;
    }
    if (key == "film") {
        result.kind = BoundaryKind::film;
        require(static_cast<bool>(row >> result.ambient >> result.transfer), "missing film data");
        return result;
    }
    throw std::runtime_error("unknown boundary: " + key);
}
void write_boundary(std::ostream& out, const Boundary& b) {
    switch (b.kind) {
    case BoundaryKind::insulated: out << " insulated"; break;
    case BoundaryKind::fixed: out << " fixed " << b.ambient; break;
    case BoundaryKind::film: out << " film " << b.ambient << ' ' << b.transfer; break;
    }
}
void check_boundary(const Boundary& boundary) {
    if (boundary.kind == BoundaryKind::insulated) {
        require(boundary.ambient == 0 && boundary.transfer == 0, "extraneous insulated parameters");
    } else if (boundary.kind == BoundaryKind::fixed || boundary.kind == BoundaryKind::film) {
        require(between(boundary.ambient, -200, 1000), "boundary temperature outside model range");
        require(boundary.kind == BoundaryKind::fixed ? boundary.transfer == 0 :
            between(boundary.transfer, 1e-5, 1e6), "invalid film conductance");
    } else {
        throw std::runtime_error("invalid boundary kind");
    }
}
template<typename T>
void read(std::istream& row, T& value) {
    require(static_cast<bool>(row >> value), "incomplete or invalid record");
}
template<typename First, typename... Rest>
void read(std::istream& row, First& first, Rest&... rest) {
    read(row, first);
    read(row, rest...);
}
}

std::size_t Config::cell(std::size_t x, std::size_t y) const {
    return y * nx + x;
}
double Config::dx() const { return width / static_cast<double>(nx); }
double Config::dy() const { return height / static_cast<double>(ny); }
double Config::start(std::size_t stage) const {
    return stage ? stages.at(stage - 1).end : 0.0;
}
const char* name_of(Face face) {
    return std::array<const char*, 4>{"west", "east", "south", "north"}.at(static_cast<std::size_t>(face));
}

void validate(const Config& c) {
    require(c.nx >= 2 && c.ny >= 2 && c.ny <= max_cells && c.nx <= max_cells / c.ny,
        "grid dimensions exceed model limits");
    require(between(c.width, min_extent, max_extent) && between(c.height, min_extent, max_extent),
        "invalid physical grid size");
    require(between(c.max_step, 1e-9, max_duration) && c.step_budget > 0 && c.step_budget <= 2000000,
        "invalid time step settings");
    require(!c.materials.empty() && c.materials.size() <= 64, "invalid material count");
    std::unordered_set<std::string> seen;
    for (const auto& material : c.materials) {
        label(seen, material.name);
        require(between(material.kx, 1e-8, 1e6) && between(material.ky, 1e-8, 1e6) &&
            between(material.capacity, 1e-5, 1e9), "invalid material coefficients");
    }
    require(!c.blocks.empty() && c.blocks.size() <= 4096, "invalid block count");
    std::vector<bool> covered(c.nx * c.ny);
    for (const auto& block : c.blocks) {
        require(block.x0 < block.x1 && block.x1 <= c.nx && block.y0 < block.y1 && block.y1 <= c.ny &&
            block.material < c.materials.size() && between(block.initial, -200, 1000),
            "invalid material block or initial temperature");
        for (std::size_t y = block.y0; y < block.y1; ++y) {
            for (std::size_t x = block.x0; x < block.x1; ++x) {
                const auto index = c.cell(x, y);
                require(!covered[index], "overlapping material blocks");
                covered[index] = true;
            }
        }
    }
    require(std::all_of(covered.begin(), covered.end(), [](bool value) { return value; }),
        "uncovered cell in material layout");
    require(!c.stages.empty() && c.stages.size() <= max_stages, "invalid stage count");
    seen.clear();
    for (std::size_t i = 0; i < c.stages.size(); ++i) {
        const auto& stage = c.stages[i];
        label(seen, stage.name);
        require(between(stage.end, 1e-8, max_duration) && stage.end - c.start(i) >= 1e-8,
            "stage end must strictly advance");
        require(between(stage.generation, -1e8, 1e8), "invalid volume heat source");
        for (const auto& b : stage.sides) check_boundary(b);
    }
    require(!c.probes.empty() && c.probes.size() <= max_probes, "invalid probe count");
    seen.clear();
    for (const auto& p : c.probes) {
        label(seen, p.name);
        require(p.x < c.nx && p.y < c.ny && between(p.threshold, -200, 1000) &&
            between(p.limit, 0, 1e16), "invalid probe coordinates or thresholds");
    }
    require(c.batches.size() <= max_batches, "invalid batch count");
    seen.clear();
    for (const auto& b : c.batches) {
        label(seen, b.name);
        require(b.x0 < b.x1 && b.x1 <= c.nx && b.y0 < b.y1 && b.y1 <= c.ny,
            "invalid batch rectangle");
    }
    for (std::size_t i = 0; i < c.batches.size(); ++i) {
        for (std::size_t j = i + 1; j < c.batches.size(); ++j) {
            const auto& a = c.batches[i];
            const auto& b = c.batches[j];
            const bool overlap_x = std::max(a.x0, b.x0) < std::min(a.x1, b.x1);
            const bool overlap_y = std::max(a.y0, b.y0) < std::min(a.y1, b.y1);
            require(!(overlap_x && overlap_y), "overlapping batch positions");
        }
    }
}

Config parse_config(std::istream& stream) {
    Config config;
    bool header = false, grid = false, clock = false;
    std::string line;
    std::size_t line_number = 0, bytes = 0;
    while (std::getline(stream, line)) {
        ++line_number;
        bytes += line.size() + 1;
        require(line.size() <= 4096 && bytes <= 1024 * 1024, "scenario text exceeds limits");
        if (const auto comment = line.find('#'); comment != std::string::npos) line.resize(comment);
        std::istringstream row(line);
        row.imbue(std::locale::classic());
        std::string tag;
        if (!(row >> tag)) continue;
        try {
            if (!header) {
                int version = 0;
                read(row, version);
                require(tag == "THERMAL" && version == 1, "expected THERMAL 1");
                header = true;
            } else if (tag == "grid") {
                require(!grid, "duplicate grid");
                read(row, config.nx, config.ny, config.width, config.height);
                grid = true;
            } else if (tag == "clock") {
                require(!clock, "duplicate clock");
                read(row, config.max_step, config.step_budget);
                clock = true;
            } else if (tag == "material") {
                Material m{};
                read(row, m.name, m.kx, m.ky, m.capacity);
                config.materials.push_back(m);
            } else if (tag == "block") {
                Block b{};
                std::string material;
                read(row, b.x0, b.x1, b.y0, b.y1, material, b.initial);
                auto it = std::find_if(config.materials.begin(), config.materials.end(),
                    [&](const Material& m) { return m.name == material; });
                require(it != config.materials.end(), "undeclared material: " + material);
                b.material = static_cast<std::size_t>(it - config.materials.begin());
                config.blocks.push_back(b);
            } else if (tag == "batch") {
                Batch batch{};
                read(row, batch.name, batch.x0, batch.x1, batch.y0, batch.y1);
                config.batches.push_back(batch);
            } else if (tag == "stage") {
                Stage stage{};
                read(row, stage.name, stage.end, stage.generation);
                for (auto& b : stage.sides) b = parse_boundary(row);
                config.stages.push_back(stage);
            } else if (tag == "probe") {
                Probe probe{};
                read(row, probe.name, probe.x, probe.y, probe.threshold, probe.limit);
                config.probes.push_back(probe);
            } else {
                throw std::runtime_error("unknown record: " + tag);
            }
            std::string extra;
            require(!(row >> extra), "unexpected trailing field");
        } catch (const std::exception& error) {
            throw std::runtime_error("line " + std::to_string(line_number) + ": " + error.what());
        }
    }
    require(stream.eof() && header && grid && clock, "scenario incomplete or unreadable");
    validate(config);
    return config;
}

Config load_config(const std::filesystem::path& path) {
    require(std::filesystem::is_regular_file(path), "scenario needs a regular file");
    require(std::filesystem::file_size(path) <= 1024 * 1024, "scenario file exceeds limits");
    std::ifstream input(path);
    require(input.is_open(), "cannot open scenario: " + path.string());
    return parse_config(input);
}

std::string canonical_config(const Config& c) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    out << "THERMAL 1\ngrid " << c.nx << ' ' << c.ny << ' ' << c.width << ' ' << c.height
        << "\nclock " << c.max_step << ' ' << c.step_budget << '\n';
    for (const auto& m : c.materials) {
        out << "material " << m.name << ' ' << m.kx << ' ' << m.ky << ' ' << m.capacity << '\n';
    }
    for (const auto& b : c.blocks) {
        out << "block " << b.x0 << ' ' << b.x1 << ' ' << b.y0 << ' ' << b.y1 << ' '
            << c.materials[b.material].name << ' ' << b.initial << '\n';
    }
    for (const auto& b : c.batches) {
        out << "batch " << b.name << ' ' << b.x0 << ' ' << b.x1 << ' ' << b.y0 << ' '
            << b.y1 << '\n';
    }
    for (const auto& s : c.stages) {
        out << "stage " << s.name << ' ' << s.end << ' ' << s.generation;
        for (const auto& b : s.sides) write_boundary(out, b);
        out << '\n';
    }
    for (const auto& p : c.probes) {
        out << "probe " << p.name << ' ' << p.x << ' ' << p.y << ' ' << p.threshold << ' ' << p.limit << '\n';
    }
    return out.str();
}
std::uint64_t fingerprint(const std::string& text) {
    std::uint64_t value = 14695981039346656037ULL;
    for (unsigned char byte : text) {
        value ^= byte;
        value *= 1099511628211ULL;
    }
    return value;
}
std::string hex_fingerprint(std::uint64_t value) {
    std::ostringstream out;
    out << std::hex << std::setfill('0') << std::setw(16) << value;
    return out.str();
}
}
