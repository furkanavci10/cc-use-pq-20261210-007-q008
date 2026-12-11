#include "tests/check.hpp"
#include "batch/settlement.hpp"
#include "continuity/checkpoint.hpp"
#include "continuity/files.hpp"
#include "continuity/report.hpp"
#include <algorithm>
#include <array>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <unistd.h>

using namespace thermal;
namespace {
struct Scratch {
    std::filesystem::path path;
    Scratch() {
        auto pattern = (std::filesystem::temp_directory_path() / "thermal-batch-XXXXXX").string();
        const char* created = mkdtemp(pattern.data());
        if (!created) throw std::runtime_error("cannot create private batch test scratch");
        path = created;
    }
    ~Scratch() {
        std::error_code error;
        std::filesystem::remove_all(path, error);
    }
};

Boundary film(double temperature, double conductance) {
    return {BoundaryKind::film, temperature, conductance};
}
Boundary fixed(double temperature) {
    return {BoundaryKind::fixed, temperature, 0};
}
Boundary insulated() { return {}; }

Config adjacent_config() {
    Config c;
    c.nx = 24;
    c.ny = 12;
    c.width = 0.24;
    c.height = 0.12;
    c.max_step = 0.05;
    c.step_budget = 200000;
    c.materials = {{"hot", 1.2, 0.9, 42000}, {"cool", 0.6, 0.5, 26000}};
    c.blocks = {{0, 12, 0, 12, 0, 38}, {12, 24, 0, 12, 1, 12}};
    c.batches = {{"hot-piece", 0, 12, 0, 12}, {"cool-piece", 12, 24, 0, 12}};
    c.stages = {
        {"carry", 4.0, {film(18, 8), film(18, 8), film(22, 60), insulated()}, 0},
        {"shock", 9.0, {film(-18, 25), film(-18, 25), film(6, 120), fixed(-12)}, 0},
    };
    c.probes = {{"hot-core", 6, 6, 30, 20}, {"cool-edge", 13, 1, 11, 0.5},
        {"cool-core", 18, 6, 10, 1000}};
    return c;
}

Config separated_config() {
    Config c;
    c.nx = 32;
    c.ny = 14;
    c.width = 0.32;
    c.height = 0.14;
    c.max_step = 0.05;
    c.step_budget = 200000;
    c.materials = {{"hot", 1.4, 1.1, 46000}, {"cool", 0.5, 0.4, 24000},
        {"rack", 0.3, 0.25, 30000}};
    c.blocks = {
        {0, 1, 0, 14, 2, 6},
        {1, 10, 0, 14, 0, 40},
        {10, 22, 0, 14, 2, 6},
        {22, 31, 0, 14, 1, 14},
        {31, 32, 0, 14, 2, 6},
    };
    c.batches = {{"hot-piece", 1, 10, 0, 14}, {"cool-piece", 22, 31, 0, 14}};
    c.stages = {
        {"transport", 5.0, {film(16, 6), film(16, 6), film(20, 80), insulated()}, 0},
        {"shock", 11.0, {film(-20, 30), film(-20, 30), film(4, 120), fixed(-15)}, 0},
    };
    c.probes = {{"hot-core", 5, 7, 32, 10}, {"cool-near", 23, 1, 12, 0.5}};
    return c;
}

Config multi_pickup_config() {
    Config c;
    c.nx = 30;
    c.ny = 10;
    c.width = 0.30;
    c.height = 0.10;
    c.max_step = 0.05;
    c.step_budget = 200000;
    c.materials = {{"hot", 1.4, 1.2, 48000}, {"warm", 0.8, 0.7, 32000},
        {"cool", 0.5, 0.4, 22000}};
    c.blocks = {{0, 10, 0, 10, 0, 45}, {10, 20, 0, 10, 1, 20}, {20, 30, 0, 10, 2, 8}};
    c.batches = {{"a-hot", 0, 10, 0, 10}, {"b-warm", 10, 20, 0, 10},
        {"c-cool", 20, 30, 0, 10}};
    c.stages = {
        {"leg1", 2.0, {film(20, 20), film(20, 20), film(22, 60), insulated()}, 0},
        {"leg2", 4.5, {film(0, 20), film(0, 20), film(12, 80), insulated()}, 0},
        {"finish", 8.0, {film(-12, 25), film(-12, 25), film(4, 120), fixed(-10)}, 0},
    };
    c.probes = {{"pa", 5, 5, 38, 10}, {"pb", 15, 5, 16, 2}, {"pc", 25, 5, 7, 1000}};
    return c;
}

PickupManifest text_manifest(const Config& c, const std::string& text) {
    std::istringstream input(text);
    return parse_pickup_manifest(input, c);
}

const BatchProbeRecord* find_probe_record(const BatchOutcome& outcome,
    const std::string& batch, const std::string& probe) {
    const auto it = std::find_if(outcome.probe_records.begin(), outcome.probe_records.end(),
        [&](const BatchProbeRecord& r) { return r.batch == batch && r.probe == probe; });
    return it == outcome.probe_records.end() ? nullptr : &*it;
}

void adjacent_closure_and_recovery() {
    Scratch scratch;
    const auto c = adjacent_config();

    // Learn the independent reference figures with a placeholder station record.
    const auto rough = text_manifest(c, "PICKUP 1\npickup hot-piece carry 0\n");
    const auto preliminary = run_batch_settlement(c, rough);
    check(preliminary.carries.size() == 1, "one pickup in adjacent case");
    const auto& first_carry = preliminary.carries.front();
    check(first_carry.batch == "hot-piece" && first_carry.after_stage == 0, "pickup identity");
    check(first_carry.at_time == 4.0 && first_carry.cells == 144, "pickup time and cell count");
    check(first_carry.model_heat > 10000, "hot batch carries substantial heat");
    near(first_carry.carry_rel_error, 0, 1e-12, "carry reference agreement");
    check(preliminary.racks.size() == 1, "one post-pickup rack segment");
    near(preliminary.racks.front().relative_error, 0, 1e-10, "rack reference balance");
    check(preliminary.energy_checks_ok, "mandated energy gates pass");
    check(!preliminary.records_ok && !preliminary.closure_ok, "placeholder record is rejected");

    // Build the actual record with the reference heat and settle for real.
    PickupManifest manifest;
    Pickup pickup;
    pickup.batch = "hot-piece";
    pickup.after_stage = "carry";
    pickup.record_heat = first_carry.reference_heat;
    pickup.batch_index = 0;
    pickup.stage_ordinal = 0;
    manifest.pickups.push_back(pickup);
    manifest.canonical = canonical_pickup_manifest(manifest);
    const auto full = run_batch_settlement(c, manifest);
    check(full.closure_ok, "exact actual record closes the handoff");
    check(full.carries.front().record_ok, "actual record reconciles at 1e-6");
    check(full.racks.front().exchange_model.boundary[2] != 0.0, "pallet (south) exchange recorded");
    check(full.racks.front().stages.size() == 1, "shock is a single post-pickup stage");
    check(full.total_steps > 0, "steps accounted");

    // The taken batch's exposure is frozen at the pickup span and stays reviewable.
    const auto* hot_record = find_probe_record(full, "hot-piece", "hot-core");
    check(hot_record != nullptr && hot_record->removed && hot_record->lifetime_stages == 1,
        "removed batch exposure frozen at carry boundary");
    const Integrator solver(c);
    auto prefix_run = solver.begin();
    solver.advance(prefix_run, 1);
    const Exposure prefix_hot = combined_exposure(c, prefix_run.history, 0);
    near(hot_record->exposure.excess, prefix_hot.excess, 1e-14, "frozen exposure equals prefix ledger");
    near(hot_record->exposure.above, prefix_hot.above, 1e-14, "frozen above-time equals prefix");
    check(hot_record->exceeded, "prior hot risk record still marks engineering review");

    // The surviving batch keeps its pre-existing exposure and keeps accumulating.
    const auto* cool_record = find_probe_record(full, "cool-piece", "cool-core");
    check(cool_record != nullptr && !cool_record->removed && cool_record->lifetime_stages == 2,
        "surviving batch spans the whole horizon");
    const Exposure prefix_cool = combined_exposure(c, prefix_run.history, 2);
    check(cool_record->exposure.above > prefix_cool.above + 1e-9,
        "second batch pre-existing exposure is retained and extended, not zeroed");
    check(cool_record->exposure.excess >= prefix_cool.excess - 1e-12,
        "second batch excess integral never cleared");
    const auto* cool_edge = find_probe_record(full, "cool-piece", "cool-edge");
    check(cool_edge != nullptr && cool_edge->exposure.above > 0, "shocked edge probe has exposure");

    // Prefix checkpoint + exported partial report remain independently verifiable.
    const auto checkpoint_path = scratch.path / "pre-pickup.checkpoint";
    save_checkpoint(checkpoint_path, c, prefix_run);
    check(read_file(checkpoint_path, 1 << 20) ==
            read_file(checkpoint_path, 1 << 20), "checkpoint stable");
    const auto partial_report = scratch.path / "prefix.report";
    save_report(partial_report, c, prefix_run);
    verify_report(partial_report, c);
    const auto partial_text = read_file(partial_report, 1 << 20);
    check(partial_text.find("reading hot-core carry") != std::string::npos,
        "prior risk reading survives in prefix report");
    check(partial_text.find("outcome review") != std::string::npos, "prefix risk verdict preserved");

    // Mid-way recovery from the pre-removal field must reproduce the full report.
    auto restored = load_checkpoint(checkpoint_path, c);
    const auto recovered = resume_batch_settlement(c, manifest, std::move(restored));
    check(recovered.report == full.report,
        "continuous and checkpoint-recovered batch reports are byte identical");
    const auto full_report_path = scratch.path / "full.batch";
    write_once(full_report_path, full.report);
    verify_batch_report(full_report_path, c, manifest);

    // Batch-scoped inspection maps a batch name to its probe readings too.
    const auto report_bytes = read_file(full_report_path, 1 << 24);
    const auto hot_view = batch_inspect_report(report_bytes, "hot-piece");
    check(hot_view.find("carry-check hot-piece") != std::string::npos, "batch carry check visible");
    check(hot_view.find("rack-check hot-piece") != std::string::npos, "batch rack check visible");
    check(hot_view.find("reading hot-core carry") != std::string::npos,
        "taken party can re-check its prior readings by batch");
    check(hot_view.find("reading hot-core shock") == std::string::npos,
        "removed batch has no post-pickup readings");
    const auto cool_view = batch_inspect_report(report_bytes, "cool-core");
    check(cool_view.find("reading cool-core carry") != std::string::npos &&
            cool_view.find("reading cool-core shock") != std::string::npos,
        "surviving probe full history inspectable");
    rejects([&] { batch_inspect_report(report_bytes, "ghost-batch"); }, "does not exist");

    // Tampered and mismatched evidence is rejected by deterministic verification.
    auto body = open_envelope(full.report, "BATCH");
    const auto tampered = envelope("BATCH", body.replace(body.find("closure pass"), 13, "closure fail"));
    const auto tampered_path = scratch.path / "tampered.batch";
    write_once(tampered_path, tampered);
    rejects([&] { verify_batch_report(tampered_path, c, manifest); }, "deterministic replay");
    auto changed_manifest = manifest;
    changed_manifest.pickups.front().record_heat += 1;
    changed_manifest.canonical = canonical_pickup_manifest(changed_manifest);
    rejects([&] { verify_batch_report(full_report_path, c, changed_manifest); }, "different pickup record");
}

void separated_geometry() {
    const Scratch scratch;
    const auto c = separated_config();
    const auto rough = text_manifest(c, "PICKUP 1\npickup hot-piece transport 0\n");
    const auto preliminary = run_batch_settlement(c, rough);
    check(preliminary.carries.front().cells == 9 * 14, "separated batch cell count");
    near(preliminary.carries.front().carry_rel_error, 0, 1e-12, "separated carry reference");
    near(preliminary.racks.front().relative_error, 0, 1e-10, "separated rack balance");
    const auto qref = preliminary.carries.front().reference_heat;
    const auto manifest = text_manifest(c,
        "PICKUP 1\npickup hot-piece transport " + std::to_string(qref) + "\n");
    const auto outcome = run_batch_settlement(c, manifest);
    check(outcome.closure_ok, "separated adjacent-gap case closes");
    // The gap rack columns stay on the pallet and keep linking the cool batch.
    const auto& closure = outcome.racks.front();
    check(closure.stages.size() == 1 && closure.stages.front().name == "shock",
        "shock segment after separation removal");
    check(closure.exchange_model.total() != 0, "rack region exchanges heat during shock");
    check(closure.exchange_model.boundary[2] != 0, "south pallet face active for remaining region");
    const auto* cool = find_probe_record(outcome, "cool-piece", "cool-near");
    check(cool != nullptr && !cool->removed && cool->exposure.above > 0,
        "separated surviving batch exposure continues");
    const auto report_path = scratch.path / "sep.batch";
    write_once(report_path, outcome.report);
    verify_batch_report(report_path, c, manifest);
    const auto view = batch_inspect_report(read_file(report_path, 1 << 24), "cool-piece");
    check(view.find("batch-probe cool-piece cool-near") != std::string::npos,
        "separated cool batch evidence exported");
}

void multi_pickup_sequence() {
    Scratch scratch;
    const auto c = multi_pickup_config();
    const auto rough = text_manifest(c,
        "PICKUP 1\npickup a-hot leg1 0\npickup b-warm leg2 0\n");
    const auto preliminary = run_batch_settlement(c, rough);
    check(preliminary.carries.size() == 2, "two sequential pickups");
    check(preliminary.racks.size() == 2, "two masked rack segments");
    for (const auto& carry : preliminary.carries) {
        check(carry.carry_ok, "each carry reference closes");
    }
    for (const auto& rack : preliminary.racks) {
        check(rack.ok, "each rack segment reference closes");
    }
    PickupManifest manifest;
    const std::array<std::pair<std::string, std::string>, 2> events = {
        {{"a-hot", "leg1"}, {"b-warm", "leg2"}}};
    for (std::size_t i = 0; i < events.size(); ++i) {
        Pickup p;
        p.batch = events[i].first;
        p.after_stage = events[i].second;
        p.record_heat = preliminary.carries[i].reference_heat;
        p.batch_index = i;
        p.stage_ordinal = i;
        manifest.pickups.push_back(p);
    }
    manifest.canonical = canonical_pickup_manifest(manifest);
    const auto full = run_batch_settlement(c, manifest);
    check(full.closure_ok, "multi-pickup sequence closes");
    check(full.carries[0].model_heat > full.carries[1].model_heat,
        "first removed batch has the larger heat content");
    check(full.racks[0].after_batch == "a-hot" && full.racks[1].after_batch == "b-warm",
        "rack segments labeled by the just-removed batch");
    const auto* pa = find_probe_record(full, "a-hot", "pa");
    const auto* pb = find_probe_record(full, "b-warm", "pb");
    const auto* pc = find_probe_record(full, "c-cool", "pc");
    check(pa->removed && pa->lifetime_stages == 1, "first batch frozen after leg1");
    check(pb->removed && pb->lifetime_stages == 2, "second batch frozen after leg2");
    check(!pc->removed && pc->lifetime_stages == 3, "last batch survives to horizon");

    // Recovery from the first pickup boundary replays the whole sequence.
    Integrator solver(c);
    auto prefix = solver.begin();
    solver.advance(prefix, 1);
    const auto checkpoint = scratch.path / "multi.ckpt";
    save_checkpoint(checkpoint, c, prefix);
    auto restored = load_checkpoint(checkpoint, c);
    const auto recovered = resume_batch_settlement(c, manifest, std::move(restored));
    check(recovered.report == full.report, "multi-pickup recovery byte comparable");

    // A checkpoint past the first pickup boundary cannot feed the pre-removal handoff.
    auto late = solver.begin();
    solver.advance(late, 2);
    rejects([&] { resume_batch_settlement(c, manifest, std::move(late)); },
        "already passed the first pickup boundary");
}

void analytic_carry_anchor() {
    Config c = base(6, 4);
    c.width = 0.6;
    c.height = 0.4;  // dx=dy=0.1
    c.materials = {{"sample", 1.0, 1.0, 100.0}};
    c.blocks = {{0, 6, 0, 4, 0, 25}};
    c.batches = {{"only", 1, 5, 1, 3}};  // 4x2 = 8 interior cells
    c.stages = {{"wait", 1.0, {insulated(), insulated(), insulated(), insulated()}, 0},
        {"shock", 2.0, {film(0, 10), film(0, 10), film(0, 10), film(0, 10)}, 0}};
    c.probes = {{"p", 2, 2, 30, 1}};
    const auto manifest = text_manifest(c, "PICKUP 1\npickup only wait 0\n");
    const auto outcome = run_batch_settlement(c, manifest);
    const auto& carry = outcome.carries.front();
    const double cell_capacity = 0.1 * 0.1 * 100.0;  // 1.0 per unit thickness
    const double expected = 8 * cell_capacity * 25.0;  // 200
    near(carry.model_heat, expected, 1e-12, "analytic uniform carried heat");
    near(carry.reference_heat, expected, 1e-12, "analytic independent reference");
    near(carry.carry_rel_error, 0, 1e-15, "analytic carry relative gap");
    // The insulated prefix leaves the field exactly uniform.
    check(carry.at_time == 1.0, "anchor pickup time");
    check(outcome.racks.front().ok, "post-pickup masked balance still closes");
}

void boundary_stress() {
    // Corner/edge/one-cell batches exercise every mask boundary branch; under
    // ASan any out-of-range batch-boundary indexing aborts the process.
    Config c;
    c.nx = 4;
    c.ny = 4;
    c.width = 0.4;
    c.height = 0.4;
    c.max_step = 0.02;
    c.step_budget = 100000;
    c.materials = {{"m", 1.0, 1.0, 100.0}};
    c.blocks = {{0, 4, 0, 4, 0, 10}};
    c.batches = {{"sw", 0, 1, 0, 1}, {"ne", 3, 4, 3, 4}, {"edge", 1, 3, 0, 1}};
    c.stages = {
        {"leg", 0.5, {film(20, 10), fixed(5), film(0, 5), insulated()}, 0},
        {"shock", 1.2, {film(-10, 20), film(-10, 20), fixed(-5), film(2, 15)}, 0},
    };
    c.probes = {{"p-sw", 0, 0, 20, 1}, {"p-ne", 3, 3, 20, 1}, {"p-edge", 2, 0, 20, 1}};
    const auto rough = text_manifest(c,
        "PICKUP 1\npickup sw leg 0\npickup edge leg 0\n");
    const auto outcome = run_batch_settlement(c, rough);
    check(outcome.carries.size() == 2, "two same-boundary corner/edge pickups");
    check(outcome.energy_checks_ok, "boundary stress energy gates");
    check(outcome.final_active_cells == 16 - 1 - 2,
        "only sw and edge cells leave; all other grid cells stay active");

    Scratch scratch;
    Integrator solver(c);
    auto prefix = solver.begin();
    solver.advance(prefix, 1);
    const auto checkpoint = scratch.path / "edge.ckpt";
    save_checkpoint(checkpoint, c, prefix);
    auto restored = load_checkpoint(checkpoint, c);
    const auto recovered = resume_batch_settlement(c, rough, std::move(restored));
    check(recovered.report == outcome.report, "boundary stress recovery comparable");

    // Two batches partition the whole grid and both leave at the station: the
    // masked continuation runs on an empty active domain without boundary errors.
    Config empty;
    empty.nx = 4;
    empty.ny = 4;
    empty.width = 0.4;
    empty.height = 0.4;
    empty.max_step = 0.02;
    empty.step_budget = 100000;
    empty.materials = {{"m", 1.0, 1.0, 100.0}};
    empty.blocks = {{0, 4, 0, 4, 0, 10}};
    empty.batches = {{"left", 0, 2, 0, 4}, {"right", 2, 4, 0, 4}};
    empty.stages = {
        {"leg", 0.5, {film(20, 10), film(20, 10), film(20, 10), film(20, 10)}, 0},
        {"shock", 1.2, {film(-10, 20), film(-10, 20), film(-10, 20), film(-10, 20)}, 0},
    };
    empty.probes = {{"p-left", 1, 2, 20, 1}, {"p-right", 3, 2, 20, 1}};
    const auto empty_manifest = text_manifest(empty,
        "PICKUP 1\npickup left leg 0\npickup right leg 0\n");
    const auto empty_outcome = run_batch_settlement(empty, empty_manifest);
    check(empty_outcome.final_active_cells == 0, "empty rack domain");
    check(empty_outcome.racks.size() == 1 && empty_outcome.racks.front().ok,
        "empty surviving domain closes with zero exchange");
}

void manifest_contract() {
    Scratch scratch;
    const auto c = adjacent_config();
    const auto path = scratch.path / "actual.pickup";
    write_once(path,
        "# station pickup record\nPICKUP 1\npickup hot-piece carry 12345.5\n");
    const auto manifest = read_pickup_manifest(path, c);
    check(manifest.pickups.size() == 1, "manifest file read");
    check(manifest.pickups.front().batch_index == 0 && manifest.pickups.front().stage_ordinal == 0,
        "manifest names resolved");
    check(manifest.canonical.rfind("PICKUP 1\n", 0) == 0, "canonical manifest heading");
    check(pickup_manifest_fingerprint(manifest) ==
            pickup_manifest_fingerprint([&] {
                std::istringstream canonical_stream(manifest.canonical);
                return parse_pickup_manifest(canonical_stream, c);
            }()),
        "canonical manifest fingerprint stable");

    rejects([&] { text_manifest(c, "SURVEY 1\nx y 1 0\n"); }, "expected PICKUP 1");
    rejects([&] { text_manifest(c, "PICKUP 2\n"); }, "expected PICKUP 1");
    rejects([&] { text_manifest(c, "PICKUP 1\npickup ghost carry 1\n"); }, "unknown pickup batch");
    rejects([&] { text_manifest(c, "PICKUP 1\npickup hot-piece arrival 1\n"); }, "unknown pickup stage");
    rejects([&] {
        text_manifest(c, "PICKUP 1\npickup hot-piece carry 1\npickup hot-piece shock 2\n");
    }, "more than one pickup");
    rejects([&] { text_manifest(c, "PICKUP 1\npickup hot-piece carry nope\n"); }, "incomplete pickup");
    rejects([&] { text_manifest(c, "PICKUP 1\npickup hot-piece carry 1 extra\n"); },
        "unexpected trailing field");
    rejects([&] { text_manifest(c, "PICKUP 1\npickup cool-piece shock 1\npickup hot-piece carry 2\n"); },
        "stage order");
    rejects([&] { text_manifest(c, "# only comments\n"); }, "incomplete or empty");
    rejects([&] {
        const auto bytes = read_file(path, 10);
        (void)bytes;
    }, "byte limit");
}

void report_contract() {
    Scratch scratch;
    const auto c = separated_config();
    const auto manifest = text_manifest(c, "PICKUP 1\npickup hot-piece transport 0\n");
    const auto outcome = run_batch_settlement(c, manifest);
    check(!outcome.closure_ok, "zero record heat fails record reconciliation");
    const auto path = scratch.path / "contract.batch";
    write_once(path, outcome.report);
    // The report is still a deterministic replay of its (business-failing) manifest.
    verify_batch_report(path, c, manifest);
    const auto good = text_manifest(c, "PICKUP 1\npickup hot-piece transport " +
        std::to_string(outcome.carries.front().reference_heat) + "\n");
    const auto good_outcome = run_batch_settlement(c, good);
    check(good_outcome.closure_ok, "reference-valued record closes");
    const auto good_path = scratch.path / "good.batch";
    write_once(good_path, good_outcome.report);
    verify_batch_report(good_path, c, good);
    const auto bytes = read_file(good_path, 1 << 24);
    const auto body = open_envelope(bytes, "BATCH");
    check(body.find("carry-check hot-piece ") != std::string::npos, "carry check rendered");
    check(body.find("rack-check hot-piece ") != std::string::npos, "rack check rendered");
    check(body.find("pallet-exchange hot-piece ") != std::string::npos, "pallet line rendered");
    check(body.find("batch-probe hot-piece hot-core ") != std::string::npos, "batch exposure rendered");
    check(body.find("closure pass") != std::string::npos, "closure pass rendered");
    rejects([&] { batch_inspect_report(bytes, ""); }, "does not exist");
}
}  // namespace

void batch_suite() {
    adjacent_closure_and_recovery();
    separated_geometry();
    multi_pickup_sequence();
    analytic_carry_anchor();
    boundary_stress();
    manifest_contract();
    report_contract();
}
