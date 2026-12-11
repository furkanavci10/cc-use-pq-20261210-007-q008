#include "batch/settlement.hpp"
#include "continuity/files.hpp"
#include "thermal/operator.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <unordered_set>

namespace thermal {
namespace {
constexpr std::size_t manifest_limit = 256 * 1024;
constexpr std::size_t batch_report_limit = 16 * 1024 * 1024;

void require_record(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

double relative_gap(long double difference, long double reference) {
    const long double scale = std::max({1.0L, std::fabs(reference), std::fabs(difference)});
    return static_cast<double>(std::fabs(difference) / scale);
}

std::vector<std::size_t> material_layout(const Config& config) {
    std::vector<std::size_t> cells(config.nx * config.ny);
    for (const auto& block : config.blocks) {
        for (std::size_t y = block.y0; y < block.y1; ++y) {
            for (std::size_t x = block.x0; x < block.x1; ++x) {
                cells[config.cell(x, y)] = block.material;
            }
        }
    }
    return cells;
}

std::vector<std::size_t> batch_cells(const Config& config, const Batch& batch) {
    std::vector<std::size_t> cells;
    cells.reserve((batch.x1 - batch.x0) * (batch.y1 - batch.y0));
    for (std::size_t y = batch.y0; y < batch.y1; ++y) {
        for (std::size_t x = batch.x0; x < batch.x1; ++x) {
            cells.push_back(config.cell(x, y));
        }
    }
    return cells;
}

std::vector<std::size_t> batch_probe_indices(const Config& config, const Batch& batch) {
    std::vector<std::size_t> indices;
    for (std::size_t j = 0; j < config.probes.size(); ++j) {
        const auto& probe = config.probes[j];
        if (probe.x >= batch.x0 && probe.x < batch.x1 && probe.y >= batch.y0 &&
            probe.y < batch.y1) {
            indices.push_back(j);
        }
    }
    return indices;
}

// Independent energy reference: rebuilds cell capacities from the raw scenario
// and accumulates in extended precision, in rectangle order, without touching
// the FVM operator's capacity table.
long double ld_energy_cells(const Config& config, const std::vector<std::size_t>& materials,
    const Field& field, const std::vector<std::size_t>& cells) {
    const long double area = static_cast<long double>(config.dx()) * config.dy();
    long double total = 0;
    for (std::size_t cell : cells) {
        total += area * static_cast<long double>(config.materials[materials[cell]].capacity) *
            static_cast<long double>(field[cell]);
    }
    return total;
}

long double ld_energy_mask(const Config& config, const std::vector<std::size_t>& materials,
    const Field& field, const std::vector<char>& mask) {
    const long double area = static_cast<long double>(config.dx()) * config.dy();
    long double total = 0;
    for (std::size_t cell = 0; cell < mask.size(); ++cell) {
        if (mask[cell]) {
            total += area * static_cast<long double>(config.materials[materials[cell]].capacity) *
                static_cast<long double>(field[cell]);
        }
    }
    return total;
}

void integrate_heat_ld(long double& source, std::array<long double, 4>& boundary,
    const HeatRates& a, const HeatRates& b, const HeatRates& c, double dt) {
    const auto quadrature = [dt](double x, double y, double z) {
        return static_cast<long double>(dt) *
            (static_cast<long double>(x) + static_cast<long double>(y) +
                4.0L * static_cast<long double>(z)) /
            6.0L;
    };
    source += quadrature(a.source, b.source, c.source);
    for (std::size_t i = 0; i < boundary.size(); ++i) {
        boundary[i] += quadrature(a.boundary[i], b.boundary[i], c.boundary[i]);
    }
}

// SSPRK3 stepper for a masked domain. Inactive cells are frozen exactly at
// their removal-time values; all active arithmetic goes through the same
// operator and the same stage weights as the continuous integrator.
class MaskedStepper {
public:
    MaskedStepper(const HeatOperator& op, const BoundaryOperator& rhs, std::size_t count,
        const std::vector<char>& mask)
        : op_(op), rhs_(rhs), mask_(mask), u1_(count), u2_(count), slope_(count), next_(count) {}

    void step(Field& field, double dt, HeatRates& integrated, long double& source_ld,
        std::array<long double, 4>& boundary_ld) {
        const auto a = op_.evaluate(rhs_, field, slope_);
        for (std::size_t i = 0; i < field.size(); ++i) u1_[i] = field[i] + dt * slope_[i];
        const auto b = op_.evaluate(rhs_, u1_, slope_);
        for (std::size_t i = 0; i < field.size(); ++i) {
            u2_[i] = 0.75 * field[i] + 0.25 * (u1_[i] + dt * slope_[i]);
        }
        const auto c = op_.evaluate(rhs_, u2_, slope_);
        for (std::size_t i = 0; i < field.size(); ++i) {
            next_[i] = field[i] + (2.0 / 3.0) * (u2_[i] + dt * slope_[i] - field[i]);
            if (!mask_[i]) next_[i] = field[i];
            if (!std::isfinite(next_[i]) || std::abs(next_[i]) > 1e16) {
                throw std::runtime_error("temperature advance left the model bounds");
            }
        }
        integrate_heat(integrated, a, b, c, dt);
        integrate_heat_ld(source_ld, boundary_ld, a, b, c, dt);
        field.swap(next_);
    }

    const Field& prior() const { return next_; }

private:
    const HeatOperator& op_;
    const BoundaryOperator& rhs_;
    const std::vector<char>& mask_;
    Field u1_, u2_, slope_, next_;
};

struct SegmentResult {
    std::vector<StageEvidence> stages;
    std::size_t steps = 0;
    long double start_reference = 0;
    long double end_reference = 0;
    long double source_reference = 0;
    std::array<long double, 4> boundary_reference{};
};

SegmentResult run_masked_segment(const Config& config, const HeatOperator& op,
    const std::vector<char>& mask, Field& field, std::size_t first, std::size_t last,
    std::size_t budget_left, const std::vector<std::size_t>& materials) {
    SegmentResult result;
    for (std::size_t ordinal = first; ordinal < last; ++ordinal) {
        const auto& stage = config.stages[ordinal];
        BoundaryOperator rhs = op.prepare(stage);
        const double duration = stage.end - config.start(ordinal);
        const double bound = std::min(config.max_step, rhs.stable_step);
        const double needed = std::ceil(duration / bound);
        if (!std::isfinite(needed) || needed < 1 ||
            needed > static_cast<double>(budget_left - result.steps)) {
            throw std::runtime_error("step budget would be exceeded in stage: " + stage.name);
        }
        const std::size_t count = static_cast<std::size_t>(needed);

        StageEvidence evidence;
        evidence.ordinal = ordinal;
        evidence.steps = count;
        evidence.from = config.start(ordinal);
        evidence.to = stage.end;
        evidence.energy_start = op.energy_mask(field, mask);
        evidence.smallest_step = std::numeric_limits<double>::infinity();
        evidence.largest_step = 0;
        evidence.probes.resize(config.probes.size());
        evidence.probe_final.resize(config.probes.size());
        std::vector<std::size_t> active_probes;
        active_probes.reserve(config.probes.size());
        for (std::size_t j = 0; j < config.probes.size(); ++j) {
            const auto& probe = config.probes[j];
            const auto index = config.cell(probe.x, probe.y);
            if (mask[index]) {
                evidence.probes[j] = initial_exposure(field[index], probe.threshold, evidence.from);
                active_probes.push_back(j);
            } else {
                evidence.probes[j] = Exposure{0, 0, 0, 0, -1, -1, 0, false};
            }
        }
        if (ordinal == first) {
            result.start_reference = ld_energy_mask(config, materials, field, mask);
        }
        MaskedStepper stepper(op, rhs, field.size(), mask);
        double time = evidence.from;
        const double nominal = (evidence.to - evidence.from) / static_cast<double>(count);
        long double source_ld = 0;
        std::array<long double, 4> boundary_ld{};
        for (std::size_t i = 1; i <= count; ++i) {
            const double next_time = i == count ? evidence.to : evidence.from + nominal * static_cast<double>(i);
            const double dt = next_time - time;
            if (dt <= 0 || dt > rhs.stable_step * (1 + 1e-9)) {
                throw std::runtime_error("time step cannot be represented safely");
            }
            evidence.smallest_step = std::min(evidence.smallest_step, dt);
            evidence.largest_step = std::max(evidence.largest_step, dt);
            stepper.step(field, dt, evidence.integrated, source_ld, boundary_ld);
            for (std::size_t j : active_probes) {
                const auto& probe = config.probes[j];
                const auto index = config.cell(probe.x, probe.y);
                observe(evidence.probes[j], stepper.prior()[index], field[index],
                    probe.threshold, time, next_time);
            }
            time = next_time;
        }
        for (std::size_t j = 0; j < config.probes.size(); ++j) {
            evidence.probe_final[j] = field[config.cell(config.probes[j].x, config.probes[j].y)];
        }
        evidence.energy_end = op.energy_mask(field, mask);
        const double scale = std::max({1.0, std::abs(evidence.energy_start),
            std::abs(evidence.energy_end), std::abs(evidence.integrated.total())});
        if (std::abs(balance_residual(evidence)) > 1e-8 * scale) {
            throw std::runtime_error("masked stage energy balance outside tolerance: " + stage.name);
        }
        result.source_reference += source_ld;
        for (std::size_t side = 0; side < 4; ++side) {
            result.boundary_reference[side] += boundary_ld[side];
        }
        result.steps += count;
        result.stages.push_back(std::move(evidence));
    }
    result.end_reference = ld_energy_mask(config, materials, field, mask);
    return result;
}

Exposure combine_range(const Config& config, const std::vector<StageEvidence>& trace,
    std::size_t probe, std::size_t end) {
    require_record(end > 0 && end <= trace.size() && probe < config.probes.size(),
        "internal exposure span out of range");
    Exposure total = trace.front().probes.at(probe);
    for (std::size_t i = 1; i < end; ++i) {
        const auto& latest = trace[i].probes.at(probe);
        const double previous = trace[i - 1].probe_final.at(probe);
        total.above += latest.above;
        total.excess += latest.excess;
        total.maximum = std::max(total.maximum, latest.maximum);
        total.minimum = std::min(total.minimum, latest.minimum);
        const bool contiguous = total.active && previous > config.probes[probe].threshold;
        total.episodes += latest.episodes - (contiguous ? 1 : 0);
        if (total.first_onset < 0) total.first_onset = latest.first_onset;
        if (latest.last_above_end >= 0) total.last_above_end = latest.last_above_end;
        total.active = latest.active;
    }
    return total;
}

RackClosure make_rack_closure(const std::string& after_batch, const SegmentResult& segment) {
    RackClosure closure;
    closure.after_batch = after_batch;
    closure.first_stage = segment.stages.front().ordinal;
    closure.last_stage = segment.stages.back().ordinal + 1;
    closure.start_model = segment.stages.front().energy_start;
    closure.end_model = segment.stages.back().energy_end;
    closure.stages.reserve(segment.stages.size());
    for (const auto& stage : segment.stages) {
        RackStage row;
        row.ordinal = stage.ordinal;
        row.from = stage.from;
        row.to = stage.to;
        row.steps = stage.steps;
        row.energy_start = stage.energy_start;
        row.energy_end = stage.energy_end;
        row.integrated = stage.integrated;
        row.residual = balance_residual(stage);
        closure.stages.push_back(std::move(row));
        closure.exchange_model.source += stage.integrated.source;
        for (std::size_t side = 0; side < 4; ++side) {
            closure.exchange_model.boundary[side] += stage.integrated.boundary[side];
        }
        closure.residual_model += balance_residual(stage);
    }
    closure.start_reference = static_cast<double>(segment.start_reference);
    closure.end_reference = static_cast<double>(segment.end_reference);
    long double exchange_ref = segment.source_reference;
    for (std::size_t side = 0; side < 4; ++side) {
        closure.exchange_reference_side[side] = static_cast<double>(segment.boundary_reference[side]);
        exchange_ref += segment.boundary_reference[side];
    }
    closure.exchange_reference_total = static_cast<double>(exchange_ref);
    const long double residual = segment.end_reference - segment.start_reference - exchange_ref;
    closure.residual_reference = static_cast<double>(residual);
    closure.relative_error = relative_gap(residual, segment.end_reference);
    closure.ok = closure.relative_error <= batch_energy_tolerance;
    return closure;
}

struct PickupGroup {
    std::size_t event_count;  // number of completed stages at the boundary
    std::vector<std::size_t> positions;
};

std::vector<PickupGroup> make_groups(const PickupManifest& manifest) {
    std::vector<PickupGroup> groups;
    for (std::size_t i = 0; i < manifest.pickups.size(); ++i) {
        const std::size_t event = manifest.pickups[i].stage_ordinal + 1;
        if (groups.empty() || groups.back().event_count != event) {
            groups.push_back({event, {}});
        }
        groups.back().positions.push_back(i);
    }
    return groups;
}

void write_observation(std::ostream& out, const Exposure& p, double temperature) {
    out << temperature << ' ' << p.minimum << ' ' << p.maximum << ' ' << p.above << ' '
        << p.excess << ' ' << p.first_onset << ' ' << p.last_above_end << ' ' << p.episodes;
}

std::string render_batch_report(const Config& config, const PickupManifest& manifest,
    const BatchOutcome& outcome, const std::vector<StageEvidence>& trace) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    const auto scenario_fp = hex_fingerprint(fingerprint(canonical_config(config)));
    const auto manifest_fp = hex_fingerprint(pickup_manifest_fingerprint(manifest));
    out << "scenario " << scenario_fp << '\n';
    out << "manifest " << manifest_fp << ' ' << manifest.pickups.size() << '\n';
    out << "progress " << config.stages.size() << ' ' << config.stages.size() << ' '
        << outcome.total_steps << ' ' << config.nx * config.ny << ' '
        << outcome.final_active_cells << '\n';

    HeatOperator initial_op(config);
    for (const auto& batch : config.batches) {
        const auto cells = batch_cells(config, batch);
        const double initial_heat = initial_op.energy_cells(initial_op.initial(), cells);
        out << "batch " << batch.name << ' ' << batch.x0 << ' ' << batch.x1 << ' '
            << batch.y0 << ' ' << batch.y1 << ' ' << cells.size() << ' ' << initial_heat << '\n';
    }

    // Stage-by-stage probe readings for every batch probe over its own lifetime,
    // so the taken party's prior risk record stays fully auditable here.
    std::unordered_set<std::size_t> removed_batches;
    for (const auto& carry : outcome.carries) removed_batches.insert(carry.batch_index);
    for (std::size_t bi = 0; bi < config.batches.size(); ++bi) {
        const auto& batch = config.batches[bi];
        const auto probe_indices = batch_probe_indices(config, batch);
        std::size_t lifetime = config.stages.size();
        if (removed_batches.count(bi)) {
            const auto it = std::find_if(outcome.carries.begin(), outcome.carries.end(),
                [bi](const CarryRecord& c) { return c.batch_index == bi; });
            lifetime = it->after_stage + 1;
        }
        for (std::size_t j : probe_indices) {
            const auto& probe = config.probes[j];
            for (std::size_t i = 0; i < lifetime; ++i) {
                const auto& stage = trace[i];
                out << "reading " << probe.name << ' ' << config.stages[stage.ordinal].name << ' ';
                write_observation(out, stage.probes[j], stage.probe_final[j]);
                out << '\n';
            }
        }
    }

    for (const auto& carry : outcome.carries) {
        out << "pickup " << carry.batch << ' ' << carry.after_stage_name << ' ' << carry.at_time
            << ' ' << carry.record_heat << '\n';
        out << "carry " << carry.batch << ' ' << carry.model_heat << ' ' << carry.reference_heat
            << ' ' << carry.record_heat << ' ' << carry.carry_rel_error << ' '
            << carry.record_rel_error << ' ' << (carry.carry_ok ? "pass" : "fail") << ' '
            << (carry.record_ok ? "pass" : "fail") << '\n';
        out << "carry-check " << carry.batch << ' ' << carry.carry_rel_error << ' '
            << (carry.carry_ok ? "pass" : "fail") << '\n';
        out << "record-check " << carry.batch << ' ' << carry.record_rel_error << ' '
            << (carry.record_ok ? "pass" : "fail") << '\n';
        out << "handover " << carry.batch << ' ' << carry.at_time << ' '
            << carry.domain_energy_before << ' ' << carry.model_heat << ' '
            << carry.rack_energy_after << ' ' << carry.handover_residual << '\n';
    }

    for (const auto& closure : outcome.racks) {
        for (const auto& stage : closure.stages) {
            out << "rack-stage " << closure.after_batch << ' '
                << config.stages[stage.ordinal].name << ' ' << stage.from << ' ' << stage.to << ' '
                << stage.steps << ' ' << stage.energy_start << ' ' << stage.energy_end << ' '
                << stage.integrated.source;
            for (double side : stage.integrated.boundary) out << ' ' << side;
            out << ' ' << stage.residual << '\n';
        }
        out << "rack-exchange " << closure.after_batch << ' ' << closure.exchange_model.source;
        for (double side : closure.exchange_model.boundary) out << ' ' << side;
        out << ' ' << closure.exchange_model.total() << '\n';
        out << "pallet-exchange " << closure.after_batch << ' '
            << closure.exchange_model.boundary[static_cast<std::size_t>(Face::south)] << '\n';
        out << "rack-balance " << closure.after_batch << ' ' << closure.start_reference << ' '
            << closure.end_reference << ' ' << closure.exchange_reference_total << ' '
            << closure.residual_reference << ' ' << closure.relative_error << ' '
            << (closure.ok ? "pass" : "fail") << '\n';
        out << "rack-check " << closure.after_batch << ' ' << closure.relative_error << ' '
            << (closure.ok ? "pass" : "fail") << '\n';
    }

    bool attention = false;
    for (const auto& record : outcome.probe_records) {
        const auto& probe = config.probes[record.probe_index];
        attention = attention || record.exceeded;
        out << "batch-probe " << record.batch << ' ' << record.probe << ' ' << probe.threshold << ' '
            << probe.limit << ' ' << record.final_temperature << ' ';
        write_observation(out, record.exposure, record.final_temperature);
        out << ' ' << (record.exceeded ? "exceeded" : "within") << ' '
            << (record.removed ? "removed" : "continued") << '\n';
    }

    double carry_max = 0;
    double rack_max = 0;
    for (const auto& c : outcome.carries) carry_max = std::max(carry_max, c.carry_rel_error);
    for (const auto& r : outcome.racks) rack_max = std::max(rack_max, r.relative_error);
    out << "closure-summary " << carry_max << ' ' << rack_max << " 1e-6 "
        << (outcome.energy_checks_ok ? "pass" : "fail") << '\n';
    out << "outcome " << (attention ? "review" : "within") << '\n';
    out << "closure " << (outcome.closure_ok ? "pass" : "fail") << '\n';
    return envelope("BATCH", out.str());
}

BatchOutcome drive_settlement(const Config& config, const PickupManifest& manifest, Run run) {
    require_record(!config.batches.empty(), "batch settlement requires declared batch positions");
    for (const auto& batch : config.batches) {
        require_record(!batch_probe_indices(config, batch).empty(),
            "batch " + batch.name + " must contain at least one probe");
    }
    const auto groups = make_groups(manifest);
    require_record(!groups.empty(), "pickup manifest has no records");
    const std::size_t stage_count = config.stages.size();
    const std::size_t first_event = groups.front().event_count;
    require_record(first_event <= stage_count, "pickup stage is outside the scenario");
    if (run.completed > first_event) {
        throw std::runtime_error(
            "checkpoint already passed the first pickup boundary; the pre-removal field is required");
    }

    Integrator solver(config);
    solver.advance(run, first_event);
    std::vector<StageEvidence> trace = std::move(run.history);
    std::size_t steps = run.steps;
    Field field = std::move(run.field);
    std::vector<char> mask(config.nx * config.ny, 1);
    const auto materials = material_layout(config);
    HeatOperator full_op(config);

    BatchOutcome outcome;
    outcome.total_steps = steps;

    std::size_t segment_start = first_event;
    for (const auto& group : groups) {
        const std::size_t event = group.event_count;
        require_record(event >= segment_start && event <= stage_count, "pickup groups out of order");
        if (event > segment_start) {
            HeatOperator segment_op(config, mask);
            SegmentResult segment = run_masked_segment(config, segment_op, mask, field,
                segment_start, event, config.step_budget - steps, materials);
            steps += segment.steps;
            std::string after = outcome.carries.empty() ? std::string{} : outcome.carries.back().batch;
            RackClosure closure = make_rack_closure(after, segment);
            for (auto& stage_row : closure.stages) {
                stage_row.name = config.stages[stage_row.ordinal].name;
            }
            outcome.racks.push_back(std::move(closure));
            trace.insert(trace.end(), std::make_move_iterator(segment.stages.begin()),
                std::make_move_iterator(segment.stages.end()));
            segment_start = event;
        }
        for (std::size_t position : group.positions) {
            const Pickup& pickup = manifest.pickups[position];
            const Batch& batch = config.batches[pickup.batch_index];
            const auto cells = batch_cells(config, batch);
            CarryRecord carry;
            carry.batch = pickup.batch;
            carry.batch_index = pickup.batch_index;
            carry.after_stage = pickup.stage_ordinal;
            carry.after_stage_name = config.stages[pickup.stage_ordinal].name;
            carry.at_time = config.stages[pickup.stage_ordinal].end;
            carry.cells = cells.size();
            carry.model_heat = full_op.energy_cells(field, cells);
            const long double reference = ld_energy_cells(config, materials, field, cells);
            carry.reference_heat = static_cast<double>(reference);
            carry.record_heat = pickup.record_heat;
            carry.carry_rel_error = relative_gap(
                static_cast<long double>(carry.model_heat) - reference, reference);
            carry.record_rel_error = relative_gap(
                static_cast<long double>(carry.record_heat) - reference, reference);
            carry.carry_ok = carry.carry_rel_error <= batch_energy_tolerance;
            carry.record_ok = carry.record_rel_error <= batch_energy_tolerance;
            carry.domain_energy_before = full_op.energy_mask(field, mask);
            for (std::size_t cell : cells) mask[cell] = 0;
            carry.rack_energy_after = full_op.energy_mask(field, mask);
            carry.handover_residual = carry.domain_energy_before - carry.model_heat -
                carry.rack_energy_after;
            outcome.carries.push_back(carry);

            for (std::size_t j : batch_probe_indices(config, batch)) {
                BatchProbeRecord record;
                record.batch = batch.name;
                record.probe = config.probes[j].name;
                record.probe_index = j;
                record.lifetime_stages = event;
                record.exposure = combine_range(config, trace, j, event);
                record.final_temperature = trace[event - 1].probe_final[j];
                record.exceeded = exceeds(record.exposure, config.probes[j]);
                record.removed = true;
                outcome.probe_records.push_back(std::move(record));
            }
        }
    }

    if (segment_start < stage_count) {
        HeatOperator segment_op(config, mask);
        SegmentResult segment = run_masked_segment(config, segment_op, mask, field,
            segment_start, stage_count, config.step_budget - steps, materials);
        steps += segment.steps;
        RackClosure closure = make_rack_closure(outcome.carries.back().batch, segment);
        for (auto& stage_row : closure.stages) {
            stage_row.name = config.stages[stage_row.ordinal].name;
        }
        outcome.racks.push_back(std::move(closure));
        trace.insert(trace.end(), std::make_move_iterator(segment.stages.begin()),
            std::make_move_iterator(segment.stages.end()));
    } else {
        RackClosure closure;
        closure.after_batch = outcome.carries.back().batch;
        closure.first_stage = stage_count;
        closure.last_stage = stage_count;
        closure.start_model = full_op.energy_mask(field, mask);
        closure.end_model = closure.start_model;
        const long double reference = ld_energy_mask(config, materials, field, mask);
        closure.start_reference = closure.end_reference = static_cast<double>(reference);
        closure.residual_reference = 0;
        closure.relative_error = 0;
        closure.ok = true;
        outcome.racks.push_back(std::move(closure));
    }

    outcome.total_steps = steps;
    outcome.final_active_cells = static_cast<std::size_t>(
        std::count(mask.begin(), mask.end(), char{1}));

    std::unordered_set<std::size_t> removed;
    for (const auto& carry : outcome.carries) removed.insert(carry.batch_index);
    for (std::size_t bi = 0; bi < config.batches.size(); ++bi) {
        if (removed.count(bi)) continue;
        const auto& batch = config.batches[bi];
        for (std::size_t j : batch_probe_indices(config, batch)) {
            BatchProbeRecord record;
            record.batch = batch.name;
            record.probe = config.probes[j].name;
            record.probe_index = j;
            record.lifetime_stages = stage_count;
            record.exposure = combine_range(config, trace, j, stage_count);
            record.final_temperature = trace.back().probe_final[j];
            record.exceeded = exceeds(record.exposure, config.probes[j]);
            record.removed = false;
            outcome.probe_records.push_back(std::move(record));
        }
    }
    std::sort(outcome.probe_records.begin(), outcome.probe_records.end(),
        [&](const BatchProbeRecord& a, const BatchProbeRecord& b) {
            if (a.batch != b.batch) {
                return std::find_if(config.batches.begin(), config.batches.end(),
                           [&](const Batch& x) { return x.name == a.batch; }) -
                    config.batches.begin() <
                    std::find_if(config.batches.begin(), config.batches.end(),
                        [&](const Batch& x) { return x.name == b.batch; }) -
                    config.batches.begin();
            }
            return a.probe_index < b.probe_index;
        });

    outcome.energy_checks_ok = std::all_of(outcome.carries.begin(), outcome.carries.end(),
                                   [](const CarryRecord& c) { return c.carry_ok; }) &&
        std::all_of(outcome.racks.begin(), outcome.racks.end(),
            [](const RackClosure& r) { return r.ok; });
    outcome.records_ok = std::all_of(outcome.carries.begin(), outcome.carries.end(),
        [](const CarryRecord& c) { return c.record_ok; });
    outcome.closure_ok = outcome.energy_checks_ok && outcome.records_ok;
    outcome.report = render_batch_report(config, manifest, outcome, trace);
    return outcome;
}
}  // namespace

std::string canonical_pickup_manifest(const PickupManifest& manifest) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    out << "PICKUP 1\n";
    for (const auto& pickup : manifest.pickups) {
        out << "pickup " << pickup.batch << ' ' << pickup.after_stage << ' '
            << pickup.record_heat << '\n';
    }
    return out.str();
}

std::uint64_t pickup_manifest_fingerprint(const PickupManifest& manifest) {
    return fingerprint(manifest.canonical.empty() ? canonical_pickup_manifest(manifest)
                                                 : manifest.canonical);
}

PickupManifest parse_pickup_manifest(std::istream& stream, const Config& config) {
    validate(config);
    PickupManifest manifest;
    bool heading = false;
    std::unordered_set<std::string> seen_batches;
    std::string line;
    std::size_t line_number = 0;
    std::size_t bytes = 0;
    while (std::getline(stream, line)) {
        ++line_number;
        bytes += line.size() + 1;
        require_record(line.size() <= 4096 && bytes <= manifest_limit, "pickup record exceeds limits");
        if (const auto comment = line.find('#'); comment != std::string::npos) line.resize(comment);
        std::istringstream row(line);
        row.imbue(std::locale::classic());
        std::string tag;
        if (!(row >> tag)) continue;
        try {
            if (!heading) {
                std::string version;
                std::string extra;
                require_record(tag == "PICKUP" && (row >> version) && version == "1" &&
                    !(row >> extra), "expected PICKUP 1");
                heading = true;
                continue;
            }
            if (tag != "pickup") throw std::runtime_error("unknown pickup record: " + tag);
            Pickup pickup{};
            std::string batch_name, stage_name;
            require_record(static_cast<bool>(row >> batch_name >> stage_name >> pickup.record_heat),
                "incomplete pickup record");
            std::string extra;
            require_record(!(row >> extra), "unexpected trailing field in pickup record");
            auto batch_it = std::find_if(config.batches.begin(), config.batches.end(),
                [&](const Batch& b) { return b.name == batch_name; });
            require_record(batch_it != config.batches.end(), "unknown pickup batch: " + batch_name);
            auto stage_it = std::find_if(config.stages.begin(), config.stages.end(),
                [&](const Stage& s) { return s.name == stage_name; });
            require_record(stage_it != config.stages.end(), "unknown pickup stage: " + stage_name);
            require_record(seen_batches.insert(batch_name).second,
                "batch appears in more than one pickup record: " + batch_name);
            require_record(std::isfinite(pickup.record_heat) &&
                    std::abs(pickup.record_heat) <= 1e15,
                "invalid recorded carried heat");
            pickup.batch = batch_name;
            pickup.after_stage = stage_name;
            pickup.batch_index = static_cast<std::size_t>(batch_it - config.batches.begin());
            pickup.stage_ordinal = static_cast<std::size_t>(stage_it - config.stages.begin());
            if (!manifest.pickups.empty()) {
                require_record(pickup.stage_ordinal >= manifest.pickups.back().stage_ordinal,
                    "pickup records must follow stage order");
            }
            manifest.pickups.push_back(pickup);
        } catch (const std::exception& error) {
            throw std::runtime_error("pickup line " + std::to_string(line_number) + ": " + error.what());
        }
    }
    require_record(stream.eof() && heading && !manifest.pickups.empty(),
        "pickup manifest is incomplete or empty");
    manifest.canonical = canonical_pickup_manifest(manifest);
    return manifest;
}

PickupManifest read_pickup_manifest(const std::filesystem::path& path, const Config& config) {
    const auto bytes = read_file(path, manifest_limit);
    std::istringstream stream(bytes);
    return parse_pickup_manifest(stream, config);
}

BatchOutcome run_batch_settlement(const Config& config, const PickupManifest& manifest) {
    Run run = Integrator(config).begin();
    return drive_settlement(config, manifest, std::move(run));
}

BatchOutcome resume_batch_settlement(const Config& config, const PickupManifest& manifest,
    Run prefix) {
    Integrator(config).validate_run(prefix);
    return drive_settlement(config, manifest, std::move(prefix));
}

void verify_batch_report(const std::filesystem::path& path, const Config& config,
    const PickupManifest& manifest) {
    const auto saved = read_file(path, batch_report_limit);
    std::istringstream body(open_envelope(saved, "BATCH"));
    std::string tag, scenario_identity, manifest_identity;
    std::size_t record_count = 0;
    if (!(body >> tag >> scenario_identity) || tag != "scenario" ||
        scenario_identity != hex_fingerprint(fingerprint(canonical_config(config)))) {
        throw std::runtime_error("batch report belongs to a different scenario");
    }
    if (!(body >> tag >> manifest_identity >> record_count) || tag != "manifest" ||
        manifest_identity != hex_fingerprint(pickup_manifest_fingerprint(manifest)) ||
        record_count != manifest.pickups.size()) {
        throw std::runtime_error("batch report belongs to a different pickup record");
    }
    const auto replay = run_batch_settlement(config, manifest);
    if (saved != replay.report) {
        throw std::runtime_error("batch report differs from deterministic replay");
    }
}

std::string batch_inspect_report(std::string content, const std::string& name) {
    const std::string body = open_envelope(content, "BATCH");
    std::istringstream index_rows(body);
    std::string line;
    std::unordered_set<std::string> wanted{name};
    // A batch name also selects the stage readings of every probe assigned to it.
    while (std::getline(index_rows, line)) {
        std::istringstream row(line);
        std::string tag, batch, probe;
        if (row >> tag >> batch >> probe && tag == "batch-probe" && batch == name) {
            wanted.insert(probe);
        }
    }
    std::istringstream rows(body);
    std::ostringstream result;
    bool matched = false;
    static const std::unordered_set<std::string> global_tags = {
        "scenario", "manifest", "progress", "outcome", "closure", "closure-summary"};
    while (std::getline(rows, line)) {
        std::istringstream row(line);
        std::string tag;
        row >> tag;
        bool mentions = false;
        std::istringstream tokens(line);
        std::string token;
        while (tokens >> token) {
            if (wanted.count(token) != 0) {
                mentions = true;
                break;
            }
        }
        if (global_tags.count(tag)) {
            result << line << '\n';
            continue;
        }
        if (mentions) {
            result << line << '\n';
            matched = true;
        }
    }
    if (!matched) {
        throw std::runtime_error("batch or probe does not exist in batch report: " + name);
    }
    return result.str();
}
}  // namespace thermal
