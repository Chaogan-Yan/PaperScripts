#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Read an existing WCST error-rate summary; do not treat it as trial-level data.

The input must contain five columns in this verified order: Subject, the two
 Session 1 error rates, and the two Session 2 error rates. Source headers are
 renamed by position, so no source-language literals are embedded in this code.
The original headers are preserved in summary_audit.json.

The summary does not contain trials, error counts, trial counts, or RT, so the
 +/-3 SD rule cannot be recovered and the denominator cannot be inferred from
 numeric steps. Accuracy is not computed by default. Use --derive-accuracy only
 after confirming that the two error categories are mutually exclusive and
 exhaustive and share the same denominator of all valid trials.

Example:
    python read_WCST_summary.py --input WCST_error_rates_bySubject_bySession.xlsx \
        --output results_wcst_summary

Dependencies: pandas, openpyxl. The input file is not modified; the output
 directory must not already exist.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import pandas as pd

RATE_NAMES = ["conservative_error_rate", "nonconservative_error_rate"]
REQUIRED_COLUMNS = [
    "Subject",
    "conservative_error_rate_S1",
    "conservative_error_rate_S2",
    "nonconservative_error_rate_S1",
    "nonconservative_error_rate_S2",
]
ACCURACY_COLUMN = "conditionally_derived_accuracy_1_minus_sum_of_two_error_rates"
ACCURACY_ASSUMPTION = (
    "The user confirmed that the two error categories are mutually exclusive "
    "and exhaustive and share the same denominator of all valid trials."
)


def subject_text(value: object) -> str:
    """Preserve leading zeros in text IDs; convert numeric Excel IDs to plain text."""
    if pd.isna(value):
        raise ValueError("Subject contains an empty value; check the source table.")
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        if isinstance(value, float) and not float(value).is_integer():
            raise ValueError(f"Subject contains a non-integer numeric ID: {value!r}")
        value = str(int(value))
    result = str(value).strip()
    if not result:
        raise ValueError("Subject contains a blank ID; check the source table.")
    return result


def read_summary(path: Path, derive_accuracy: bool = False):
    """Return a long table, subject list, and source/scope audit record."""
    path = Path(path)
    if not path.is_file():
        raise ValueError(f"Input file not found: {path}")
    if path.suffix.lower() != ".xlsx":
        raise ValueError("This script reads WCST summary tables in .xlsx format.")
    with pd.ExcelFile(path, engine="openpyxl") as workbook:
        if "Sheet1" not in workbook.sheet_names:
            raise ValueError("Verified summary worksheet Sheet1 was not found.")
        data = pd.read_excel(workbook, sheet_name="Sheet1", dtype=object)

    source_columns = [str(c) for c in data.columns]
    if len(source_columns) != 5 or source_columns[0].strip() != "Subject":
        raise ValueError(
            f"Unexpected summary layout. Expected five columns with Subject first; found: {source_columns}."
        )
    data.columns = REQUIRED_COLUMNS

    n_rows_loaded = len(data)
    data = data.dropna(how="all").copy()
    if data.empty:
        raise ValueError("The summary table contains no subject data.")
    data["Subject"] = data["Subject"].map(subject_text)
    duplicate_ids = data.loc[data["Subject"].duplicated(False), "Subject"].tolist()
    if duplicate_ids:
        raise ValueError(f"Duplicate Subject IDs cannot be treated as separate participants: {duplicate_ids}")

    text_numeric_count = 0
    for column in REQUIRED_COLUMNS[1:]:
        text_numeric_count += int(data[column].map(lambda v: isinstance(v, str)).sum())
        numeric = pd.to_numeric(data[column], errors="coerce")
        invalid = numeric.isna() | ~numeric.between(0, 1, inclusive="both")
        if invalid.any():
            ids = data.loc[invalid, "Subject"].tolist()
            raise ValueError(
                f"{column} contains missing, non-numeric, or out-of-range proportions; subjects: {ids}. "
                "Use decimal proportions such as 0.20; do not enter 20 or text containing %."
            )
        data[column] = numeric.astype(float)

    parts = []
    for session in (1, 2):
        cols = [f"{name}_S{session}" for name in RATE_NAMES]
        part = data[["Subject"] + cols].rename(
            columns={f"{name}_S{session}": name for name in RATE_NAMES}
        )
        part.insert(1, "Session", session)
        parts.append(part)
    long = pd.concat(parts, ignore_index=True)
    long = long.sort_values(["Subject", "Session"], kind="stable").reset_index(drop=True)

    if derive_accuracy:
        component_sum = long[RATE_NAMES].sum(axis=1)
        if (component_sum > 1 + 1e-12).any():
            bad = long.loc[component_sum > 1 + 1e-12, ["Subject", "Session"]]
            raise ValueError(
                "The two error rates sum to more than 1, so accuracy cannot be derived under a "
                "mutually exclusive and exhaustive same-denominator assumption: "
                + bad.to_json(orient="records", force_ascii=False)
            )
        # clip only removes tiny negative values caused by floating-point error.
        long[ACCURACY_COLUMN] = (1 - component_sum).clip(0, 1)

    subjects = data[["Subject"]].sort_values("Subject", kind="stable").reset_index(drop=True)
    audit = {
        "task": "WCST",
        "source_file": str(path.resolve()),
        "source_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "source_sheet": "Sheet1",
        "source_columns": source_columns,
        "input_granularity": "Subject x session wide table of precomputed error rates",
        "input_columns": REQUIRED_COLUMNS,
        "n_rows_loaded": n_rows_loaded,
        "n_empty_rows_ignored": n_rows_loaded - len(data),
        "n_subjects": len(subjects),
        "n_subject_session_rows": len(long),
        "sessions": [1, 2],
        "rate_scale": "decimal proportion 0..1",
        "numeric_text_values_converted": text_numeric_count,
        "error_category_labels": RATE_NAMES,
        "source_summary_rates_recomputed_from_trials": False,
        "trial_denominator_verified": False,
        "reaction_time_available": False,
        "sd_filter_recoverable_from_summary": False,
        "derived_accuracy_enabled": derive_accuracy,
        "derived_accuracy_assumption": ACCURACY_ASSUMPTION if derive_accuracy else None,
        "derived_accuracy_column": ACCURACY_COLUMN if derive_accuracy else None,
        "limitations": [
            "Error categories are renamed to English labels; the source table provides no operational definitions.",
            "Error counts, trial counts, and fixed denominators were not inferred from proportions.",
            "No reaction times were generated or imputed, and no +/-3 SD exclusion was applied or reversed.",
            "The sum of the two error rates is not assumed to equal total errors by default, and accuracy is not derived unless explicitly requested.",
        ],
    }
    return long, subjects, audit


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input", type=Path, required=True, help="WCST error-rate summary .xlsx with the verified structure")
    parser.add_argument("--output", type=Path, required=True, help="New output directory; an existing directory raises an error")
    parser.add_argument(
        "--derive-accuracy",
        action="store_true",
        help="Explicitly confirm mutually exclusive and exhaustive errors with a shared denominator before deriving accuracy; off by default",
    )
    args = parser.parse_args()
    try:
        if args.output.exists():
            raise ValueError(f"Output directory already exists; stopping to avoid overwriting: {args.output}")
        long, subjects, audit = read_summary(args.input, args.derive_accuracy)
        args.output.mkdir(parents=True, exist_ok=False)
        long.to_csv(args.output / "WCST_error_rates_long.csv", index=False, encoding="utf-8-sig")
        subjects.to_csv(args.output / "subjects.csv", index=False, encoding="utf-8-sig")
        (args.output / "summary_audit.json").write_text(
            json.dumps(audit, ensure_ascii=False, indent=2), encoding="utf-8"
        )
    except (ValueError, OSError, ImportError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        raise SystemExit(2)
    print(f"Done: {len(subjects)} subjects, {len(long)} subject-by-session summary rows. Output: {args.output}")
    if args.derive_accuracy:
        print("Accuracy was derived under the explicitly confirmed conditions; this is not a recomputation from trial-level data.")


if __name__ == "__main__":
    main()
