#include "tests/check.hpp"
#include "evidence/exposure.hpp"
#include "continuity/files.hpp"
#include <limits>
#include <sstream>

using namespace thermal;
namespace {
const std::string specimen =
    "THERMAL 1\n"
    "# synthetic\n"
    "grid 6 4 1.2 0.8\n"
    "clock 0.05 10000\n"
    "material wall 0.8 0.2 14\n"
    "material pack 0.5 0.7 21\n"
    "block 0 3 0 4 wall 7\n"
    "block 3 6 0 4 pack 6\n"
    "stage loading 1.3 0 fixed 9 film 15 1.6 insulated insulated\n"
    "stage shelter 1.7 -3 insulated insulated film -10 2 fixed 3\n"
    "probe rim 0 1 7 1.1\n"
    "probe cargo 5 3 7.2 2\n";
Config parse(const std::string& text) {
    std::istringstream input(text);
    return parse_config(input);
}
void parsed_contract() {
    auto c = parse(specimen);
    check(c.nx == 6 && c.ny == 4 && c.cell(5, 3) == 23, "finite rectangular indexing");
    near(c.dx(), 0.2, 1e-14, "grid spacing");
    near(c.dy(), 0.2, 1e-14, "grid spacing y");
    check(c.stages[0].sides[0].kind == BoundaryKind::fixed, "fixed parsed");
    check(c.stages[0].sides[1].kind == BoundaryKind::film, "film parsed");
    near(c.stages[0].sides[1].transfer, 1.6, 0, "film conductance");
    near(c.stages[1].generation, -3, 0, "negative source parsed");
    near(c.start(1), 1.3, 0, "stage inherited start");
    near(c.probes[1].threshold, 7.2, 0, "probe threshold preserves precision");
    const auto normalized = canonical_config(c);
    check(canonical_config(parse(normalized)) == normalized, "canonical input stable");
    check(canonical_config(parse(specimen + "# comment\n")) == normalized, "comments do not alter identity");
    c.stages[1].sides[2].transfer = 4;
    check(fingerprint(canonical_config(c)) != fingerprint(normalized), "meaningful change changes identity");
    for (const auto f : {Face::west, Face::east, Face::south, Face::north}) {
        check(std::string(name_of(f)).size() >= 4, "boundary identity");
    }
}
void bad_reader() {
    auto change = [](const std::string& from, const std::string& to) {
        auto text = specimen;
        text.replace(text.find(from), from.size(), to);
        return text;
    };
    rejects([&] { parse(change("THERMAL 1", "THERMAL 2")); }, "expected THERMAL 1");
    rejects([&] { parse(change("grid 6", "grid -6")); }, "dimensions exceed");
    rejects([&] { parse(change("stage shelter 1.7", "stage shelter 1.3")); }, "strictly advance");
    rejects([&] { parse(change("block 3 6", "block 2 6")); }, "overlapping");
    rejects([&] { parse(change("block 3 6", "block 4 6")); }, "uncovered");
    rejects([&] { parse(change("pack 6", "foreign 6")); }, "undeclared material");
    rejects([&] { parse(change("film 15 1.6", "film 15 0")); }, "film conductance");
    rejects([&] { parse(change("fixed 9", "unknown 9")); }, "unknown boundary");
    rejects([&] { parse(change("probe rim 0", "probe rim 6")); }, "probe coordinates");
    rejects([&] { parse(change("probe rim 0", "probe cargo 0")); }, "duplicate name");
    rejects([&] { parse(specimen + "grid 6 4 1 1\n"); }, "duplicate grid");
    rejects([&] { parse(specimen + "stage\n"); }, "line 13");
    rejects([&] { parse(specimen + "material a 3 3 3 3\n"); }, "trailing field");
    rejects([&] { parse(specimen + std::string(4097, ' ')); }, "exceeds");
}
void programmatic_errors() {
    auto c = base();
    c.width = std::numeric_limits<double>::infinity();
    rejects([&] { validate(c); }, "physical grid");
    c = base();
    c.materials[0].kx = std::numeric_limits<double>::quiet_NaN();
    rejects([&] { validate(c); }, "material coefficients");
    c = base();
    c.stages[0].sides[1].ambient = 21;
    rejects([&] { validate(c); }, "extraneous");
    c = base();
    c.probes[0].limit = -1;
    rejects([&] { validate(c); }, "probe coordinates");
    c = base();
    c.stages[0].sides[1] = {BoundaryKind::fixed, 10, 5};
    rejects([&] { validate(c); }, "film conductance");
}
void crossing_edges() {
    auto ex = initial_exposure(1, 2, 3);
    observe(ex, 1, 3, 2, 3, 5);
    observe(ex, 3, 2, 2, 5, 6);
    observe(ex, 2, 2, 2, 6, 7);
    observe(ex, 2, 4, 2, 7, 9);
    observe(ex, 4, 1, 2, 9, 12);
    near(ex.first_onset, 4, 1e-12, "first linear crossing");
    near(ex.last_above_end, 11, 1e-12, "last linear crossing");
    near(ex.above, 6, 1e-12, "two separate positive intervals");
    near(ex.excess, 5, 1e-12, "four integrated triangles");
    check(ex.episodes == 2 && !ex.active, "exact threshold has no duration");
    auto active = initial_exposure(5, 3, 2);
    check(active.active && active.episodes == 1 && active.first_onset == 2, "already hot at stage start");
    observe(active, 5, 6, 3, 2, 3);
    near(active.above, 1, 0, "whole above duration");
    near(active.excess, 2.5, 0, "whole above trapezoid");
    rejects([&] { observe(active, 6, 5, 3, 3, 3); }, "invalid probe observation");
}
}
void contract() {
    parsed_contract();
    bad_reader();
    programmatic_errors();
    crossing_edges();
}
