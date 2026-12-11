"""Local audit of a frozen linear expression score; no fitting or clinical use."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import sys

VERSION = "0.1.1"
MAX_BYTES = 32 * 1024 * 1024


def table(path):
    try:
        with Path(path).open("rb") as stream:
            raw = stream.read(MAX_BYTES + 1)
    except OSError:
        raise ValueError("cannot read an input TSV; check paths and permissions") from None
    if len(raw) > MAX_BYTES:
        raise ValueError("TSV exceeds the 32 MiB input limit")
    try:
        decoded = raw.decode("utf-8-sig")
    except UnicodeError:
        raise ValueError("input TSV is not valid UTF-8") from None
    reader = csv.reader(io.StringIO(decoded, newline=""), delimiter="\t", strict=True)
    header = next(reader, [])
    if (not header or any(not v or v != v.strip() for v in header)
            or len(set(header)) != len(header)):
        raise ValueError("missing, blank, or duplicate TSV header")
    rows = []
    for row in reader:
        if len(row) != len(header):
            raise ValueError(f"TSV line {reader.line_num}: wrong column count")
        rows.append(row)
    if not rows:
        raise ValueError("TSV has no data rows")
    return header, rows, hashlib.sha256(raw).hexdigest()


def by_id(rows):
    result = {}
    for key, *fields in rows:
        if not key or key != key.strip() or key in result:
            raise ValueError("blank, padded, or duplicate row identifier")
        result[key] = fields
    return result


def finite(s):
    try:
        x = float(s)
    except ValueError:
        raise ValueError("invalid numeric value") from None
    if not math.isfinite(x):
        raise ValueError("non-finite numeric value")
    return x


def audit(weights_path, expression_path, groups_path, fit, evaluation, minimum=1.0):
    if not fit.strip() or not evaluation.strip() or fit.strip().casefold() == evaluation.strip().casefold():
        raise ValueError("fit and evaluation cohort labels must be different and nonempty")
    if not math.isfinite(minimum) or not 0 < minimum <= 1:
        raise ValueError("minimum coverage must be in (0, 1]")
    wh, wr, wd = table(weights_path)
    eh, er, ed = table(expression_path)
    gh, gr, gd = table(groups_path)
    if wh != ["feature", "weight"] or gh != ["sample", "group"] or eh[0] != "feature" or len(eh) < 2:
        raise ValueError("invalid TSV schema; see README")
    w = {k: finite(v[0]) for k, v in by_id(wr).items()}
    w = {k: v for k, v in w.items() if v != 0.0}
    if not w:
        raise ValueError("weights contain no nonzero coefficient")
    raw_expression = by_id(er)
    expression = {k: [finite(v) for v in fields] for k, fields in raw_expression.items()}
    groups = {k: fields[0] for k, fields in by_id(gr).items()}
    samples = eh[1:]
    if set(samples) != set(groups):
        raise ValueError("group sample IDs must match expression columns")
    if set(groups.values()) != {"control", "comparison"} or min(tuple(groups.values()).count(k) for k in ("control", "comparison")) < 2:
        raise ValueError("control and comparison each need at least two samples")
    matched = sorted(w.keys() & expression.keys())
    if minimum == 1.0 and len(matched) != len(w):
        raise ValueError(f"full weight coverage requires all nonzero features; matched {len(matched)} of {len(w)}")
    denominator = math.fsum(abs(w[k]) for k in matched)
    coverage = denominator / math.fsum(abs(v) for v in w.values())
    if not matched or coverage < minimum:
        raise ValueError(f"weight coverage {coverage:.6g} is below {minimum:.6g}")
    group_scores = {"control": [], "comparison": []}
    for i, sample in enumerate(samples):
        score = math.fsum((w[k] / denominator) * expression[k][i] for k in matched)
        group_scores[groups[sample]].append(score)
    means = {k: math.fsum(v) / len(v) for k, v in group_scores.items()}
    return {
        "schema_version": 1,
        "tool_version": VERSION,
        "input_sha256": {"weights": wd, "expression": ed, "groups": gd},
        "coverage": {"nonzero_weights": len(w), "matched_features": len(matched),
                     "minimum_weight_mass_fraction": minimum, "weight_mass_fraction": coverage},
        "sample_counts": {k: len(v) for k, v in group_scores.items()},
        "group_mean_weighted_score": means,
        "comparison_minus_control": means["comparison"] - means["control"],
        "independence_check": "caller-supplied cohort labels differ; no participant-level verification",
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("weights", "expression", "groups", "fit-cohort", "evaluation-cohort"):
        parser.add_argument("--" + name, required=True)
    parser.add_argument("--min-coverage", type=float, default=1.0)
    parser.add_argument("--version", action="version", version=VERSION)
    args = parser.parse_args(argv)
    try:
        report = audit(args.weights, args.expression, args.groups,
                       args.fit_cohort, args.evaluation_cohort, args.min_coverage)
        output = json.dumps(report, sort_keys=True, indent=2, allow_nan=False)
    except (ValueError, csv.Error, OSError, OverflowError) as exc:
        print(f"Validation error: {exc}", file=sys.stderr)
        return 2
    print(output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
