#pragma once
#include "evidence/exposure.hpp"
#include "model/config.hpp"
#include "thermal/integrate.hpp"
#include <array>
#include <cstdint>
#include <filesystem>
#include <string>
#include <vector>

namespace thermal {

// One actual station pickup record. The manifest is the operational record the
// next shift receives together with the pre-removal checkpoint field.
struct Pickup {
    std::string batch;
    std::string after_stage;
    double record_heat = 0;  // station figure for the carried heat content
    std::size_t batch_index = 0;
    std::size_t stage_ordinal = 0;  // removal happens after this stage ends
};

struct PickupManifest {
    std::vector<Pickup> pickups;
    std::string canonical;
};

PickupManifest parse_pickup_manifest(std::istream& stream, const Config& config);
PickupManifest read_pickup_manifest(const std::filesystem::path& path, const Config& config);
std::string canonical_pickup_manifest(const PickupManifest& manifest);
std::uint64_t pickup_manifest_fingerprint(const PickupManifest& manifest);

struct CarryRecord {
    std::string batch;
    std::size_t batch_index = 0;
    std::size_t after_stage = 0;
    std::string after_stage_name;
    double at_time = 0;
    std::size_t cells = 0;
    double model_heat = 0;       // primary FVM capacity sum at the pre-removal field
    double reference_heat = 0;  // independent long-double energy reference
    double record_heat = 0;     // value from the actual pickup manifest
    double carry_rel_error = 0; // |model-reference| / reference scale
    double record_rel_error = 0;
    bool carry_ok = false;
    bool record_ok = false;
    double domain_energy_before = 0;  // active rack-domain energy at the event
    double rack_energy_after = 0;     // remaining mask energy after extraction
    double handover_residual = 0;     // domain_before - carry - rack_after
};

struct RackStage {
    std::size_t ordinal = 0;
    std::string name;
    double from = 0, to = 0;
    std::size_t steps = 0;
    double energy_start = 0, energy_end = 0;
    HeatRates integrated;
    double residual = 0;
};

// Heat budget of the region still on the rack during one masked segment that
// starts right after a pickup and runs until the next pickup or the horizon.
struct RackClosure {
    std::string after_batch;
    std::size_t first_stage = 0;
    std::size_t last_stage = 0;  // exclusive
    std::vector<RackStage> stages;
    double start_model = 0, end_model = 0;
    HeatRates exchange_model;
    double residual_model = 0;
    double start_reference = 0, end_reference = 0;
    double exchange_reference_total = 0;
    std::array<double, 4> exchange_reference_side{};
    double residual_reference = 0;
    double relative_error = 0;
    bool ok = false;
};

struct BatchProbeRecord {
    std::string batch;
    std::string probe;
    std::size_t probe_index = 0;
    std::size_t lifetime_stages = 0;  // stages covered by this exposure span
    double final_temperature = 0;
    Exposure exposure{};
    bool exceeded = false;
    bool removed = false;  // true: frozen at pickup; false: continued to horizon
};

struct BatchOutcome {
    std::string report;  // complete BATCH envelope handoff document
    bool energy_checks_ok = false;  // the two mandated <= 1e-6 references
    bool records_ok = false;        // manifest figures reconcile at <= 1e-6
    bool closure_ok = false;
    std::size_t total_steps = 0;
    std::size_t final_active_cells = 0;
    std::vector<CarryRecord> carries;
    std::vector<RackClosure> racks;
    std::vector<BatchProbeRecord> probe_records;
};

// Runs the complete handoff: full-domain transport prefix, pickup transitions
// at stage boundaries, masked continuation of the surviving rack region.
BatchOutcome run_batch_settlement(const Config& config, const PickupManifest& manifest);

// Continues from a plain checkpoint taken at or before the first pickup
// boundary. The checkpoint holds the pre-removal field and prefix evidence.
BatchOutcome resume_batch_settlement(const Config& config, const PickupManifest& manifest,
    Run prefix);

void verify_batch_report(const std::filesystem::path& path, const Config& config,
    const PickupManifest& manifest);
std::string batch_inspect_report(std::string content, const std::string& name);

constexpr double batch_energy_tolerance = 1e-6;
}  // namespace thermal
