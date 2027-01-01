"""Run native demultiplexing without R and compare with generate_reference.R outputs."""

from __future__ import annotations

import argparse
import csv
import json
import traceback
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse


def read_frame(case: Path, name: str) -> pd.DataFrame:
    # Parse the 17-digit numbers directly from strings. pandas' default
    # CSV converter can lose low bits, and its float_precision is deprecated.
    path = case / f"{name}.tsv.gz"
    if name in {"assignments", "counts", "calls", "rng"}:
        return pd.read_csv(path, sep="\t", index_col=0)
    return pd.read_csv(path, sep="\t", index_col=0, dtype=str).astype(np.float64)


def case_input(case: Path):
    with (case / "settings.tsv").open() as stream:
        settings = next(csv.DictReader(stream, delimiter="\t"))
    cuts = [float(value) for value in settings["init_cos_cut"].split(",")]
    kwargs = {
        "seed": int(settings["seed"]),
        "max_iter": int(settings["max_iter"]),
        "max_cell_fit": int(settings["max_cell_fit"]),
        "init_cos_cut": cuts[0] if len(cuts) == 1 else cuts,
        "prob_cut": float(settings["prob_cut"]),
        "residual_type": settings["residual_type"],
    }
    counts = read_frame(case, "counts")
    if settings["sparse"] == "TRUE":
        kwargs.update(cell_names=counts.index.tolist(), tag_names=counts.columns.tolist())
        return sparse.csr_matrix(counts.to_numpy()), kwargs
    return counts, kwargs


def ordered_frame(actual, expected, name, *, ordered_columns=True):
    """Never silently align IDs or discard a missing or extra observation."""
    if not isinstance(actual, pd.DataFrame):
        raise TypeError(f"{name} must be a DataFrame")
    if not actual.index.equals(expected.index):
        raise ValueError(f"{name} row names or order differ")
    if not ordered_columns:
        if not actual.columns.is_unique:
            raise ValueError(f"{name} has duplicate columns")
        return actual.loc[:, expected.columns]
    if not actual.columns.equals(expected.columns):
        raise ValueError(f"{name} column names or order differ")
    return actual


def numeric_difference(actual, expected, atol, rtol):
    """Summarize differences, including sign of infinity and missing-value masks."""
    a = actual.to_numpy(dtype=float, na_value=np.nan)
    b = expected.to_numpy(dtype=float, na_value=np.nan)
    mismatch = ~np.isclose(a, b, atol=atol, rtol=rtol, equal_nan=True)
    finite = np.isfinite(a) & np.isfinite(b)
    delta = np.abs(a[finite] - b[finite])
    stats = {
        "mismatches": int(mismatch.sum()),
        "nonfinite_mismatches": int((mismatch & ~finite).sum()),
        "max_abs": float(delta.max(initial=0.0)),
    }
    if stats["mismatches"]:
        i, j = np.argwhere(mismatch)[0]
        stats["first"] = (
            f"{expected.index[i]} / {expected.columns[j]}: "
            f"Python={float(a[i, j])!r}, R={float(b[i, j])!r}"
        )
    return stats


def compare(case: Path, result, prob_cut, atol, rtol):
    summary = {}
    expected = read_frame(case, "assignments")
    actual = ordered_frame(result.assignments, expected, "assignments", ordered_columns=False)
    for field in expected.columns:
        a, b = actual[field], expected[field]
        equal = a.eq(b).fillna(False) | (a.isna() & b.isna())
        summary[field] = {"mismatches": int((~equal).sum())}
        if not equal.all():
            summary[field]["first"] = str(expected.index[~equal][0])

    tags = read_frame(case, "probabilities")
    for name, observed in (
        ("probabilities", result.probabilities),
        ("residuals", result.residuals),
        ("coefficients", result.coefficients),
        ("calls", result.probabilities > prob_cut),
    ):
        reference = tags if name == "probabilities" else read_frame(case, name)
        observed = ordered_frame(observed, reference, name)
        tolerances = (0, 0) if name == "calls" else (atol, rtol)
        summary[name] = numeric_difference(observed, reference, *tolerances)

    if set(result.diagnostics) != set(tags.columns):
        raise ValueError("Diagnostics keys differ from R tags")
    for i, tag in enumerate(tags.columns, start=1):
        reference = read_frame(case, f"diagnostics-{i:02d}")
        observed = ordered_frame(
            result.diagnostics[tag], reference, f"diagnostics[{tag}]", ordered_columns=False
        )
        # Failed fits have a different field order in R. Compare by field name.
        for field in reference.columns:
            key = f"diagnostics.{field}"
            diff = numeric_difference(observed[[field]], reference[[field]], atol, rtol)
            if "first" in diff:
                diff["first"] = tag + " / " + diff["first"]
            if key not in summary:
                summary[key] = diff
            else:
                stats = summary[key]
                for count in ("mismatches", "nonfinite_mismatches"):
                    stats[count] += diff[count]
                stats["max_abs"] = max(stats["max_abs"], diff["max_abs"])
                if "first" in diff:
                    stats.setdefault("first", diff["first"])

    # Random states are validation outputs, never inputs to demultiplex().
    reference = read_frame(case, "rng")
    for tag in tags.columns:
        state = np.asarray(result._rng_states[tag])
        summary[f"rng.{tag}"] = {
            "mismatches": int(not np.array_equal(state, reference[tag].to_numpy()))
        }
    summary["rng.end"] = {
        "mismatches": int(not np.array_equal(result._rng_end, reference["end"].to_numpy()))
    }
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="Output from generate_reference.R")
    parser.add_argument("--case", action="append", help="Case to run, repeatable. Default: all")
    parser.add_argument("--report", type=Path, help="Optional JSON metrics and first differences")
    parser.add_argument("--atol", type=float, default=1e-8)
    parser.add_argument("--rtol", type=float, default=1e-6)
    args = parser.parse_args()
    if any(not np.isfinite(tol) or tol < 0 for tol in (args.atol, args.rtol)):
        parser.error("Tolerances must be finite and nonnegative")
    available = (args.directory / "cases.txt").read_text().splitlines()
    cases = args.case or available
    if not cases or set(cases).difference(available):
        parser.error(f"Choose from {', '.join(available)}")

    from demultiplex2 import demultiplex

    report = {"atol": args.atol, "rtol": args.rtol, "cases": {}}
    failed = False
    for name in cases:
        case = args.directory / name
        print(name, flush=True)
        try:
            counts, kwargs = case_input(case)
            result = demultiplex(counts, **kwargs)
            metrics = compare(case, result, kwargs["prob_cut"], args.atol, args.rtol)
        except (ValueError, TypeError, RuntimeError, KeyError, OSError, AssertionError) as exc:
            failed = True
            report["cases"][name] = {"error": f"{type(exc).__name__}: {exc}"}
            traceback.print_exc()
            continue
        report["cases"][name] = metrics
        for field, stats in metrics.items():
            n = stats["mismatches"]
            failed |= n > 0
            if n or field in {
                "final_assign",
                "calls",
                "probabilities",
                "coefficients",
                "residuals",
            }:
                maximum = f", max abs {stats['max_abs']:.4g}" if "max_abs" in stats else ""
                first = f", first {stats['first']}" if "first" in stats else ""
                print(f"  {field}: {n} differing{maximum}{first}")
    if args.report:
        args.report.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
