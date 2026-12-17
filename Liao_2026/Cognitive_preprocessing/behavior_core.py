#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Trial-level accuracy and reaction time for SST / WCST / ENB / RecMEm, reconstructed 2026-12-01.

This is not recovered historical source code. Input fields and inclusion rules
must match the actual raw tables. Accuracy is computed before RT cleaning; RT is
reported separately for all responded trials and for correct responded trials.
Within each output group, one mean +/- 3 sample SD pass is applied. The pass is
not iterated, and 200/3000 ms bounds are not added automatically.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

TASKS = ("SST", "WCST", "ENB", "RecMEm")
KEYS = ["subject", "session"]


def text_values(s):
    """Convert identifiers/conditions to text; drop integer '.0' from numeric reads only."""
    return s.astype("string").str.strip().str.replace(r"^(\d+)\.0$", r"\1", regex=True)


def inspect_file(path):
    """Show worksheets and column names only; do not print participant data."""
    path = Path(path)
    if path.suffix.lower() == ".xlsx":
        book = pd.ExcelFile(path)
        return {s: list(pd.read_excel(book, sheet_name=s, nrows=0).columns) for s in book.sheet_names}
    sep = "\t" if path.suffix.lower() in (".tsv", ".txt") else ","
    return {"text_file": list(pd.read_csv(path, sep=sep, nrows=0, encoding="utf-8-sig").columns)}


def load_input(spec, base_dir):
    path = (base_dir / spec["input"]).resolve()
    if not path.is_file():
        raise ValueError(f"Input file not found: {path}. Update the config 'input' path; the example file is not real data.")
    suffix = path.suffix.lower()
    if suffix == ".xlsx":
        if spec.get("sheet") is None:
            raise ValueError("For Excel input, 'sheet' must be specified to avoid reading a summary or duplicate worksheet.")
        raw = pd.read_excel(path, sheet_name=spec["sheet"], dtype=object)
    elif suffix in (".csv", ".tsv", ".txt"):
        sep = spec.get("separator", "\t" if suffix in (".tsv", ".txt") else ",")
        raw = pd.read_csv(path, sep=sep, dtype=object, encoding=spec.get("encoding", "utf-8-sig"))
    else:
        raise ValueError("Supported formats: xlsx, UTF-8 CSV, TSV, or TXT with an explicit separator. Convert legacy .xls to .xlsx first.")
    return raw, {"source_file": str(path), "source_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                 "sheet": spec.get("sheet"), "n_source_rows": len(raw)}


def normalize(raw, task, spec):
    """Apply explicit field mapping; missing ACC or identifiers raise errors."""
    required = KEYS + ["acc", "rt"]
    required += {"SST": ["trial_type"], "ENB": ["block", "stim"], "RecMEm": ["stim"], "WCST": []}[task]
    mapping = spec["columns"]
    if set(required) - set(mapping):
        raise ValueError(f"{task} config is missing mappings: {sorted(set(required) - set(mapping))}")
    if len(set(mapping.values())) != len(mapping):
        raise ValueError(f"{task}: different variables must not map to the same source column")
    absent = set(mapping.values()) - set(raw.columns)
    if absent:
        raise ValueError(f"{task}: missing source columns {sorted(absent)}; actual columns: {list(raw.columns)}. An error-rate summary cannot replace trial-level data.")
    x = raw.copy()
    x.insert(0, "__source_row__", np.arange(2, len(x) + 2))
    selected = pd.Series(True, index=x.index)
    for col, allowed in spec.get("row_filters", {}).items():
        if col not in x or not isinstance(allowed, list) or not allowed:
            raise ValueError(f"Invalid row_filters entry: {col}; values must be a non-empty list")
        selected &= text_values(x[col]).isin([str(v) for v in allowed])
    excluded = x.loc[~selected].copy()
    excluded["exclusion_reason"] = "configured_row_filter"
    x = x.loc[selected].copy()
    d = x[list(mapping.values())].rename(columns={v: k for k, v in mapping.items()})
    d.insert(0, "source_row", x["__source_row__"].to_numpy())
    # Exclude trailing non-trial rows only when the configuration allows it.
    # RT alone is not evidence of trial identity.
    identity = [c for c in required if c != "rt"]
    blank = pd.DataFrame({c: text_values(d[c]).isna() | text_values(d[c]).eq("") for c in identity}).all(axis=1)
    if blank.any():
        positions = np.flatnonzero(blank.to_numpy())
        trailing = np.array_equal(positions, np.arange(positions[0], len(d)))
        if not spec.get("allow_trailing_summary_rows", False) or not trailing:
            raise ValueError(f"{task}: rows without identifiers/ratings found; check non-trial rows or configure trailing handling explicitly")
        tail = x.loc[d.index[blank]].copy()
        tail["exclusion_reason"] = "trailing_non_trial"
        excluded = pd.concat([excluded, tail], ignore_index=True)
        d = d.loc[~blank].copy()
    if d.empty:
        raise ValueError(f"{task}: no trials remain after filtering")
    for col in [c for c in required if c not in ("acc", "rt")]:
        d[col] = text_values(d[col])
        if d[col].isna().any() or d[col].eq("").any():
            raise ValueError(f"{task}.{col} is missing; check the input. Values are not imputed or dropped automatically.")
    d["acc"] = pd.to_numeric(d["acc"], errors="coerce")
    if not d["acc"].isin([0, 1]).all():
        raise ValueError(f"{task}.acc must be coded 0/1 per trial; PercentCorrect, Score, or summary error rates are not acceptable")
    d["rt_original"] = d["rt"]
    d["rt_ms"] = pd.to_numeric(d["rt"], errors="coerce").astype(float)
    unit = spec.get("rt_unit")
    if unit not in ("ms", "s"):
        raise ValueError(f"{task}: rt_unit must be explicitly set to ms or s")
    if unit == "s":
        d["rt_ms"] *= 1000
    # Optional WCST error categories must be trial-level 0/1 flags, not cumulative counts.
    flags = [c for c in ("perseverative_error", "nonperseverative_error") if c in d]
    if flags and not spec.get("wcst_error_columns_are_trial_flags", False):
        raise ValueError("Confirm that WCST error columns are trial-level 0/1 flags before enabling wcst_error_columns_are_trial_flags")
    for col in flags:
        d[col] = pd.to_numeric(d[col], errors="coerce")
        if not d[col].isin([0, 1]).all() or ((d[col] == 1) & (d.acc == 1)).any():
            raise ValueError(f"{col} must be trial-level 0/1 and must not be 1 on correct trials")
    if len(flags) == 2 and d[flags].sum(axis=1).gt(1).any():
        raise ValueError("The two WCST error categories overlap on the same trial; check the task's error-classification definition")
    return d.reset_index(drop=True), excluded


def trim_rt(g, eligible, policy):
    """Apply basic exclusions, compute M/SD, apply one 3SD pass, then average."""
    rt = g.rt_ms
    reason = pd.Series("kept", index=g.index, dtype=object)
    reason.loc[~eligible] = "outside_population"
    reason.loc[reason.eq("kept") & rt.isna()] = "missing_or_non_numeric"
    reason.loc[reason.eq("kept") & ~np.isfinite(rt)] = "nonfinite"
    reason.loc[reason.eq("kept") & rt.eq(0)] = "zero_rt"
    reason.loc[reason.eq("kept") & rt.lt(0)] = "negative_rt"
    lower_limit, upper_limit = policy.get("min_rt_ms"), policy.get("max_rt_ms")
    if lower_limit is not None:
        reason.loc[reason.eq("kept") & rt.lt(float(lower_limit))] = "below_configured_min"
    if upper_limit is not None:
        reason.loc[reason.eq("kept") & rt.gt(float(upper_limit))] = "above_configured_max"
    base = rt.loc[reason.eq("kept")]
    mean = base.mean()
    sd = base.std(ddof=1)
    low, high = mean - 3 * sd, mean + 3 * sd
    if len(base) >= 2 and np.isfinite(sd) and sd > 0:
        reason.loc[reason.eq("kept") & (rt.lt(low) | rt.gt(high))] = "outside_3sd"
    kept = rt.loc[reason.eq("kept")]
    metrics = {"n_candidate_trials": int(eligible.sum()), "n_before_3sd": len(base),
               "mean_before_3sd_ms": mean, "sd_before_3sd_ms": sd, "lower_3sd_ms": low,
               "upper_3sd_ms": high, "n_outside_3sd": int(reason.eq("outside_3sd").sum()),
               "n_kept": len(kept), "mean_ms": kept.mean(), "median_ms": kept.median(),
               "sd_ms": kept.std(ddof=1)}
    for label in ("missing_or_non_numeric", "nonfinite", "zero_rt", "negative_rt", "below_configured_min", "above_configured_max"):
        metrics["n_" + label] = int(reason.eq(label).sum())
    audit = pd.DataFrame({"included": reason.eq("kept"), "reason": reason,
                          "lower_3sd_ms": low, "upper_3sd_ms": high}, index=g.index)
    return metrics, audit


def view_definitions(task, d, spec):
    """Each view selects its own trials and is cleaned independently."""
    values = spec.get("values", {})
    for key, labels in values.items():
        if not isinstance(labels, list) or not labels or any(not isinstance(v, str) or not v.strip() for v in labels):
            raise ValueError(f"values.{key} must be a non-empty list of strings, e.g. [\"2-Back\"], not a plain string")
    if task == "SST":
        go, stop = values.get("go", ["Response"]), values.get("stop", ["StopSignal"])
        if set(go) & set(stop):
            raise ValueError("SST Go and Stop labels must not overlap")
        unknown = set(d.trial_type) - set(go) - set(stop)
        if unknown:
            raise ValueError(f"SST unmapped trial_type values: {sorted(unknown)}")
        return [("go", d.loc[d.trial_type.isin(go)], [], "standard"),
                ("stop", d.loc[d.trial_type.isin(stop)], [], "stop")]
    if task == "WCST":
        return [("overall", d, [], "standard")]
    if task == "ENB":
        two = values.get("two_back", ["2-Back"])
        neg = values.get("negative_face", ["NegFace"])
        return [("overall_pooled_blocks", d, [], "standard"),
                ("by_block", d, ["block"], "standard"),
                ("by_block_stim", d, ["block", "stim"], "standard"),
                ("2back_overall", d.loc[d.block.isin(two)], [], "standard"),
                ("negface_by_block", d.loc[d.stim.isin(neg)], ["block"], "standard")]
    neg, neutral = values.get("negative_face", ["NegFace"]), values.get("neutral_face", ["NeutFace"])
    return [("overall", d, [], "standard"), ("by_stim", d, ["stim"], "standard"),
            ("negative_face", d.loc[d.stim.isin(neg)], [], "standard"),
            ("neutral_face", d.loc[d.stim.isin(neutral)], [], "standard")]


def process_frame(raw, task, spec):
    """Return writable tables and audit information for unit checks and CLI use."""
    if task not in TASKS:
        raise ValueError(f"Unknown task: {task}")
    policy = spec.get("rt_policy", {})
    lo, hi = policy.get("min_rt_ms"), policy.get("max_rt_ms")
    if any(v is not None and (not isinstance(v, (int, float)) or not np.isfinite(v) or v < 0) for v in (lo, hi)):
        raise ValueError("RT bounds must be non-negative finite numbers or null")
    if lo is not None and hi is not None and lo > hi:
        raise ValueError("The RT lower bound must not exceed the upper bound")
    d, excluded = normalize(raw, task, spec)
    tables, audits, views = {}, [], []
    for name, part, strata, kind in view_definitions(task, d, spec):
        cols = KEYS + strata
        views.append({"view": name, "n_trials": len(part), "status": "computed" if len(part) else "no_matching_trials", "rt_sd_group_by": cols})
        if part.empty:
            continue
        records = []
        for key, g in part.groupby(cols, sort=False, dropna=False):
            key = key if isinstance(key, tuple) else (key,)
            nc = int(g.acc.eq(1).sum())
            row = {**dict(zip(cols, key)), "n_trials": len(g), "n_correct": nc,
                   "n_incorrect": len(g) - nc, "accuracy": nc / len(g), "error_rate": 1 - nc / len(g)}
            a = g.copy()
            a["view"] = name
            a["included_accuracy"] = True
            populations = {"rt_all": pd.Series(True, index=g.index), "rt_correct": g.acc.eq(1)}
            if kind == "stop":
                row["stop_success_rate"] = row["accuracy"]
                row["stop_failure_rate"] = row["error_rate"]
                row["n_success_with_recorded_positive_rt"] = int((g.acc.eq(1) & np.isfinite(g.rt_ms) & g.rt_ms.gt(0)).sum())
                populations = {"failed_stop_rt": g.acc.eq(0)}
            for label, eligible in populations.items():
                stats, trace = trim_rt(g, eligible, policy)
                row.update({label + "_" + k: v for k, v in stats.items()})
                for c in trace:
                    a[label + "_" + c] = trace[c]
            for flag in ("perseverative_error", "nonperseverative_error"):
                if flag in g:
                    row[flag + "_n"] = int(g[flag].sum())
                    row[flag + "_rate"] = g[flag].sum() / len(g)
            if all(c in g for c in ("perseverative_error", "nonperseverative_error")):
                row["unclassified_error_n"] = int((g.acc.eq(0) & g[["perseverative_error", "nonperseverative_error"]].sum(axis=1).eq(0)).sum())
            records.append(row)
            audits.append(a)
        tables[f"{task}_{name}.csv"] = pd.DataFrame(records)
    if not tables:
        raise ValueError(f"{task}: no valid output was generated")
    tables[f"{task}_trial_audit.csv"] = pd.concat(audits, ignore_index=True)
    tables[f"{task}_excluded_rows.csv"] = excluded
    info = {"task": task, "source_status": "reconstructed_not_historical_source_code",
            "n_included_trials": len(d), "n_subjects": int(d.subject.nunique()),
            "n_excluded_rows": len(excluded), "views": views,
            "accuracy_denominator": "all included trials in each view; unaffected by RT exclusions",
            "rt_rule": {"positive_finite_only": True, "sd_factor": 3, "sd_ddof": 1, "passes": 1,
                        "equal_to_bounds_retained": True, "min_rt_ms": lo, "max_rt_ms": hi},
            "config_used": spec}
    return tables, info


def run_config(config_path, output_dir, task=None):
    config_path, output_dir = Path(config_path).resolve(), Path(output_dir).resolve()
    if output_dir.exists():
        raise ValueError(f"Output directory already exists: {output_dir}. Use a new directory to avoid overwriting results.")
    config = json.loads(config_path.read_text(encoding="utf-8-sig"))
    targets = [task] if task else list(TASKS)
    prepared = []
    # Load and compute all targets before writing, so a partial run cannot be reported as complete.
    for name in targets:
        if name not in config.get("tasks", {}):
            raise ValueError(f"Config is missing task {name}")
        spec = config["tasks"][name]
        raw, source = load_input(spec, config_path.parent)
        tables, info = process_frame(raw, name, spec)
        info.update(source)
        prepared.append((name, tables, info))
    output_dir.mkdir(parents=True)
    for name, tables, info in prepared:
        folder = output_dir / name
        folder.mkdir()
        for filename, table in tables.items():
            table.to_csv(folder / filename, index=False, encoding="utf-8-sig")
        (folder / "run_info.json").write_text(json.dumps(info, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")
        print(f"{name}: {info['n_subjects']} subjects, {info['n_included_trials']} included trials; output {folder}")
        absent = [v['view'] for v in info['views'] if v['status'] == 'no_matching_trials']
        if absent:
            print("  Views with no matching trials: " + ", ".join(absent) + "; check the values labels.")
    return prepared


def main(task=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", type=Path, help="Explicit field/file configuration JSON")
    parser.add_argument("--output", type=Path, help="A new output directory that does not yet exist")
    parser.add_argument("--inspect", type=Path, help="Print worksheets and column names for a file only")
    args = parser.parse_args()
    if args.inspect:
        print(json.dumps(inspect_file(args.inspect), ensure_ascii=False, indent=2))
        return
    if not args.config or not args.output:
        parser.error("Both --config and --output are required for computation; --inspect can be used alone")
    try:
        run_config(args.config, args.output, task)
    except (ValueError, OSError, KeyError, ImportError) as exc:
        raise SystemExit(f"Failed: {exc}")


if __name__ == "__main__":
    main()
