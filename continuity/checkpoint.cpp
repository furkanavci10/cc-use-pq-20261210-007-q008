#include "continuity/checkpoint.hpp"
#include "continuity/files.hpp"
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>

namespace thermal {
namespace {
constexpr std::size_t byte_limit = 16 * 1024 * 1024;

void write_stage(std::ostream& out, const StageEvidence& stage) {
    out << "stage " << stage.ordinal << ' ' << stage.steps << ' ' << stage.from << ' ' << stage.to
        << ' ' << stage.energy_start << ' ' << stage.energy_end << ' ' << stage.smallest_step
        << ' ' << stage.largest_step << ' ' << stage.integrated.source;
    for (double face : stage.integrated.boundary) out << ' ' << face;
    out << '\n';
    for (std::size_t i = 0; i < stage.probes.size(); ++i) {
        const auto& p = stage.probes[i];
        out << "probe " << p.minimum << ' ' << p.maximum << ' ' << p.above << ' ' << p.excess
            << ' ' << p.first_onset << ' ' << p.last_above_end << ' ' << p.episodes << ' '
            << p.active << ' ' << stage.probe_final[i] << '\n';
    }
}

class CheckpointReader {
public:
    explicit CheckpointReader(const std::string& bytes) : in_(open_envelope(bytes, "CHECKPOINT")) {
        in_.imbue(std::locale::classic());
    }
    template<typename... Parts>
    void values(Parts&... outputs) {
        if (!(in_ >> ... >> outputs)) throw std::runtime_error("checkpoint incomplete");
    }
    void marker(const char* expected) {
        std::string found;
        values(found);
        if (found != expected) throw std::runtime_error("checkpoint expected section: " + std::string(expected));
    }
    void end() {
        std::string extra;
        if (in_ >> extra) throw std::runtime_error("unexpected checkpoint trailing data");
    }
    StageEvidence stage(std::size_t probes) {
        marker("stage");
        StageEvidence e;
        values(e.ordinal, e.steps, e.from, e.to, e.energy_start, e.energy_end,
            e.smallest_step, e.largest_step, e.integrated.source);
        for (auto& side : e.integrated.boundary) values(side);
        e.probes.reserve(probes);
        e.probe_final.reserve(probes);
        for (std::size_t i = 0; i < probes; ++i) {
            marker("probe");
            Exposure p;
            double temp = 0;
            values(p.minimum, p.maximum, p.above, p.excess, p.first_onset, p.last_above_end,
                p.episodes, p.active, temp);
            e.probes.push_back(p);
            e.probe_final.push_back(temp);
        }
        return e;
    }
private:
    std::istringstream in_;
};
}

std::string serialize_checkpoint(const Config& config, const Run& run) {
    Integrator(config).validate_run(run);
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    out << "scenario " << hex_fingerprint(fingerprint(canonical_config(config))) << '\n';
    out << "progress " << run.completed << ' ' << run.steps << ' ' << run.field.size() << '\n';
    for (const auto& stage : run.history) write_stage(out, stage);
    out << "field\n";
    for (const auto value : run.field) out << value << '\n';
    return envelope("CHECKPOINT", out.str());
}

Run restore_checkpoint(const Config& config, const std::string& bytes) {
    validate(config);
    CheckpointReader reader(bytes);
    reader.marker("scenario");
    std::string identity;
    reader.values(identity);
    if (identity != hex_fingerprint(fingerprint(canonical_config(config)))) {
        throw std::runtime_error("checkpoint belongs to a different complete scenario");
    }
    reader.marker("progress");
    Run run;
    std::size_t field_size = 0;
    reader.values(run.completed, run.steps, field_size);
    if (run.completed > config.stages.size() || field_size != config.nx * config.ny ||
        run.steps > config.step_budget) {
        throw std::runtime_error("checkpoint dimensions outside scenario");
    }
    run.history.reserve(run.completed);
    for (std::size_t i = 0; i < run.completed; ++i) {
        auto evidence = reader.stage(config.probes.size());
        validate_stage_evidence(config, evidence, i);
        run.history.push_back(std::move(evidence));
    }
    reader.marker("field");
    run.field.resize(field_size);
    for (auto& value : run.field) reader.values(value);
    reader.end();
    Integrator(config).validate_run(run);
    return run;
}

void save_checkpoint(const std::filesystem::path& path, const Config& config, const Run& run) {
    const auto output = serialize_checkpoint(config, run);
    if (output.size() > byte_limit) throw std::runtime_error("checkpoint exceeds limits");
    write_once(path, output);
}
Run load_checkpoint(const std::filesystem::path& path, const Config& config) {
    return restore_checkpoint(config, read_file(path, byte_limit));
}
}
