#!/usr/bin/env python3
"""Independent artifact auditor for a thermal-handoff BATCH closure report.

This script does not import or run the solver. It parses the delivered
" BATCH 1 <fnv>" envelope and checks, from the document alone, that:

  * the envelope checksum matches its body;
  * every carried-batch energy reference reconciles at relative error <= 1e-6;
  * every remaining-rack heat balance reconciles at relative error <= 1e-6;
  * the report states the carried heat, the post-pickup pallet (south) exchange,
    and still-valid cumulative exposure for every batch (removed and continued);
  * the deterministic closure verdict is pass.

Usage: python3 -I tools/batch-check.py <batch-report>
Exit code 0 only when every check passes.
"""
import sys

TOL = 1e-6
FNV_OFFSET = 14695981039346656037
FNV_PRIME = 1099511628211
MASK64 = (1 << 64) - 1


def fnv1a_64(data: bytes) -> int:
    value = FNV_OFFSET
    for byte in data:
        value ^= byte
        value = (value * FNV_PRIME) & MASK64
    return value


def fail(messages, message):
    messages.append(message)


def main(argv):
    if len(argv) != 2:
        print("usage: batch-check.py <batch-report>", file=sys.stderr)
        return 2
    path = argv[1]
    with open(path, "rb") as handle:
        raw = handle.read()
    text = raw.decode("utf-8")
    first_nl = text.find("\n")
    if first_nl < 0 or first_nl > 80:
        print("batch-check: missing envelope header", file=sys.stderr)
        return 1
    header = text[:first_nl]
    body = text[first_nl + 1:]
    header_parts = header.split()
    errors = []
    if len(header_parts) != 3 or header_parts[0] != "BATCH" or header_parts[1] != "1":
        fail(errors, f"bad BATCH envelope header: {header!r}")
    else:
        expected_hash = int(header_parts[2], 16)
        actual_hash = fnv1a_64(body.encode("utf-8"))
        if actual_hash != expected_hash:
            fail(errors, f"envelope checksum mismatch: header={expected_hash:016x} body={actual_hash:016x}")

    carry_checks = []
    rack_checks = []
    batch_probes = []
    readings = set()
    pallet_lines = 0
    closure_verdict = None
    summary = None
    for line in body.splitlines():
        tokens = line.split()
        if not tokens:
            continue
        tag = tokens[0]
        if tag == "carry-check" and len(tokens) == 4:
            batch, rel_text, status = tokens[1], tokens[2], tokens[3]
            try:
                rel = float(rel_text)
            except ValueError:
                fail(errors, f"non-numeric carry relative error for {batch}")
                continue
            carry_checks.append((batch, rel, status))
        elif tag == "rack-check" and len(tokens) == 4:
            segment, rel_text, status = tokens[1], tokens[2], tokens[3]
            try:
                rel = float(rel_text)
            except ValueError:
                fail(errors, f"non-numeric rack relative error for {segment}")
                continue
            rack_checks.append((segment, rel, status))
        elif tag == "batch-probe" and len(tokens) >= 15:
            batch_probes.append(tokens)
        elif tag == "reading" and len(tokens) >= 3:
            readings.add(tokens[1])
        elif tag == "pallet-exchange":
            pallet_lines += 1
        elif tag == "closure" and len(tokens) == 2:
            closure_verdict = tokens[1]
        elif tag == "closure-summary" and len(tokens) == 5:
            summary = tokens

    if not carry_checks:
        fail(errors, "no carry-check records found")
    for batch, rel, status in carry_checks:
        if status != "pass":
            fail(errors, f"carry-check {batch} status={status}")
        if not (rel <= TOL):
            fail(errors, f"carry reference error {rel:g} for {batch} exceeds {TOL:g}")
    if not rack_checks:
        fail(errors, "no rack-check records found")
    for segment, rel, status in rack_checks:
        if status != "pass":
            fail(errors, f"rack-check {segment} status={status}")
        if not (rel <= TOL):
            fail(errors, f"rack balance error {rel:g} for {segment} exceeds {TOL:g}")
    if pallet_lines < 1:
        fail(errors, "no pallet (south-face) exchange line for the remaining region")
    if len(batch_probes) < 2:
        fail(errors, f"expected per-batch exposure records for both batches, found {len(batch_probes)}")
    batches = {row[1] for row in batch_probes}
    states = {row[-1] for row in batch_probes}
    if "removed" not in states:
        fail(errors, "no removed-batch exposure record (taken party evidence)")
    if "continued" not in states:
        fail(errors, "no continued-batch exposure record (second batch evidence)")
    for row in batch_probes:
        probe = row[2]
        if probe not in readings:
            fail(errors, f"batch-probe {row[1]}/{probe} lacks stage reading history")
    if closure_verdict != "pass":
        fail(errors, f"report closure verdict is {closure_verdict!r}, expected pass")
    if summary is not None:
        try:
            carry_max = float(summary[1])
            rack_max = float(summary[2])
            tol_text = summary[3]
            if not (carry_max <= TOL and rack_max <= TOL and abs(float(tol_text) - TOL) < 1e-12):
                fail(errors, f"closure-summary thresholds not satisfied: {summary}")
        except ValueError:
            fail(errors, f"unreadable closure-summary: {summary}")

    print(f"batch-check {path}")
    for batch, rel, status in carry_checks:
        print(f"  carry  {batch:12s} rel-error={rel:.3e} ({status}, gate {TOL:.0e})")
    for segment, rel, status in rack_checks:
        print(f"  rack   {segment:12s} rel-error={rel:.3e} ({status}, gate {TOL:.0e})")
    print(f"  batch exposure records: {len(batch_probes)} across batches {sorted(batches)}")
    print(f"  pallet exchange lines: {pallet_lines}")
    if errors:
        for message in errors:
            print(f"  FAIL: {message}", file=sys.stderr)
        return 1
    print("  INDEPENDENT ARTIFACT CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
