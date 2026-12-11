#!/usr/bin/env python3
"""Shared parsing helpers for the FUMA result pipeline."""

import csv
from pathlib import Path
import yaml


def resolve_latest_factor_fuma(base_dir="input/fuma"):
    """Return the highest-numbered local SleepDuration factor FUMA export."""
    base = Path(base_dir)
    candidates = []
    import re
    patterns = ("SleepDuration_Factor_FUMA_job*", "SleepFactor_*_FUMA_job*")
    for pattern in patterns:
        for directory in base.glob(pattern):
            match = re.search(r"job(\d+)$", directory.name)
            if match and directory.is_dir():
                candidates.append((int(match.group(1)), directory))
    if not candidates:
        raise FileNotFoundError(f"No SleepDuration factor FUMA export found under {base}")
    return max(candidates)[1]


def load_config(path):
    with Path(path).open(encoding="utf-8") as handle:
        config = yaml.safe_load(handle)

    factor = config["factor_gwas"]
    if not factor.get("fuma_dir") or factor.get("select_latest", False):
        factor["fuma_dir"] = str(resolve_latest_factor_fuma())
    return config


def read_tsv(path, comment=None):
    """Read a whitespace-aligned or tab-separated FUMA table."""
    path = Path(path)
    rows = []
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if comment and line.startswith(comment):
                continue
            line = line.rstrip("\n")
            if not line:
                continue
            rows.append(line.split("\t") if "\t" in line else line.split())
    if not rows:
        return [], []
    header = rows[0]
    records = []
    width = len(header)
    for values in rows[1:]:
        if len(values) == width:
            records.append(dict(zip(header, values)))
        elif len(values) > width and width:
            records.append(dict(zip(header, values[:width])))
    return header, records


def write_tsv(path, columns, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def overlap(start_a, end_a, start_b, end_b, flank=0):
    return start_a <= end_b + flank and start_b <= end_a + flank


def benjamini_hochberg(values):
    """Return FDR-adjusted p-values aligned with input values."""
    finite = [(i, v) for i, v in enumerate(values) if v is not None]
    finite.sort(key=lambda item: item[1])
    adjusted = [None] * len(values)
    running = 1.0
    for rank_index in range(len(finite) - 1, -1, -1):
        original_index, p = finite[rank_index]
        rank = rank_index + 1
        running = min(running, p * len(finite) / rank)
        adjusted[original_index] = min(1.0, running)
    return adjusted
