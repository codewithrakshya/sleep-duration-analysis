#!/usr/bin/env python3
"""Convert the four YueSleep GWAS files to GCTB's tab-delimited .ma format."""

from __future__ import annotations

import argparse
import csv
import gzip
import itertools
import math
import sys
from pathlib import Path
from typing import TextIO


TRAITS = {
    "sleepfactor": {
        "path": "LocusBlend/SleepFactor_LocusBlend.b37.tsv.gz",
        "format": "factor",
        "n": 460003,
    },
    "dashti": {
        "path": "Dashti2019slepdur.chrall.CPRA_b37.tsv.gz",
        "format": "dashti",
        "n": 446118,
    },
    "austin_short": {
        "path": "AustinZimmerman2023_ShortSleep.b37.chrall.tsv.gz",
        "format": "fuma_full",
        "n": 539349,
    },
    "portas": {
        "path": "PortasL2026_SleepDuration.b37.chrall.tsv.gz",
        "format": "fuma_full",
        "n": 80013,
    },
}

MISSING = {"", "NA", "N/A", "NAN", "."}


def open_text(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return path.open("r", encoding="utf-8", newline="")


def value(row: dict[str, str], key: str) -> str:
    return (row.get(key) or "").strip()


def first_value(row: dict[str, str], *keys: str) -> str:
    for key in keys:
        candidate = value(row, key)
        if candidate.upper() not in MISSING:
            return candidate
    return ""


def as_float(raw: str) -> float | None:
    if raw.upper() in MISSING:
        return None
    try:
        result = float(raw)
    except ValueError:
        return None
    return result if math.isfinite(result) else None


def read_reference_frequencies(path: Path) -> dict[str, tuple[str, str, float]]:
    frequencies: dict[str, tuple[str, str, float]] = {}
    with open_text(path) as handle:
        header: list[str] | None = None
        for line in handle:
            fields = line.split()
            if not fields:
                continue
            if header is None:
                header = fields
                continue
            row = dict(zip(header, fields))
            snp = row.get("SNP", "")
            allele1 = row.get("A1", "")
            allele2 = row.get("A2", "")
            maf = as_float(row.get("MAF", ""))
            if snp and allele1 and allele2 and maf is not None and 0 <= maf <= 0.5:
                frequencies[snp] = (allele1.upper(), allele2.upper(), maf)

    if not frequencies:
        raise ValueError(f"No usable PLINK frequency rows found in {path}")
    return frequencies


def reference_effect_frequency(
    snp: str,
    effect_allele: str,
    reference_frequencies: dict[str, tuple[str, str, float]],
) -> float | None:
    reference = reference_frequencies.get(snp)
    if reference is None:
        return None
    allele1, allele2, maf = reference
    if effect_allele == allele1:
        return maf
    if effect_allele == allele2:
        return 1.0 - maf
    return None


def source_values(
    row: dict[str, str], source_format: str, configured_n: int
) -> tuple[str, str, str, str, str, str, str] | None:
    if source_format == "factor":
        snp = value(row, "SNP")
        effect = value(row, "A1").upper()
        other = value(row, "A2").upper()
        beta = value(row, "BETA")
        se = value(row, "SE")
        p = value(row, "P")
        n = str(configured_n)
    elif source_format == "dashti":
        snp = first_value(row, "DBSNP_ID", "G1000_ID", "ID")
        effect = value(row, "ALT").upper()
        other = value(row, "REF").upper()
        beta = value(row, "BETA")
        se = value(row, "SE")
        p = value(row, "P")
        n = first_value(row, "N") or str(configured_n)
    else:
        snp = first_value(row, "DBSNP_ID", "ID", "SNP")
        effect = value(row, "ALT").upper()
        other = value(row, "REF").upper()
        beta = value(row, "ES")
        se = value(row, "SE")
        lp = as_float(value(row, "LP"))
        p = str(max(10.0 ** (-lp), 1e-300)) if lp is not None and lp >= 0 else ""
        n = first_value(row, "SS") or str(configured_n)
        if as_float(n) is None:
            n = str(configured_n)

    if any(item in MISSING for item in (snp, effect, other, beta, se, p, n)):
        return None
    return snp, effect, other, beta, se, p, n


def read_rows(path: Path, source_format: str):
    with open_text(path) as handle:
        if source_format == "dashti":
            first_data_line = ""
            for line in handle:
                if not line.startswith("#"):
                    first_data_line = line
                    break
            if not first_data_line:
                raise ValueError(f"No tabular header found in {path}")
            yield from csv.DictReader(
                itertools.chain((first_data_line,), handle), delimiter="\t"
            )
        else:
            yield from csv.DictReader(handle, delimiter="\t")


def convert(
    trait: str, yuesleep_root: Path, output: Path, reference_freq: Path | None
) -> None:
    config = TRAITS[trait]
    source = yuesleep_root / config["path"]
    if not source.is_file():
        raise FileNotFoundError(f"GWAS summary statistics not found: {source}")

    reference_frequencies = None
    if config["format"] == "factor":
        if reference_freq is None:
            raise ValueError("--reference-freq is required for sleepfactor")
        reference_frequencies = read_reference_frequencies(reference_freq)

    output.parent.mkdir(parents=True, exist_ok=True)
    written = 0
    skipped = 0
    with output.open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["SNP", "A1", "A2", "FREQ", "BETA", "SE", "P", "N"])
        for row in read_rows(source, config["format"]):
            fields = source_values(row, config["format"], config["n"])
            if fields is None:
                skipped += 1
                continue
            snp, effect, other, beta_raw, se_raw, p_raw, n_raw = fields
            beta = as_float(beta_raw)
            se = as_float(se_raw)
            p = as_float(p_raw)
            n = as_float(n_raw)
            if (
                beta is None
                or se is None
                or se <= 0
                or p is None
                or not 0 < p <= 1
                or n is None
                or n <= 0
            ):
                skipped += 1
                continue

            if config["format"] == "factor":
                if reference_frequencies is None:
                    raise ValueError("Reference frequencies were not loaded")
                freq = reference_effect_frequency(snp, effect, reference_frequencies)
            else:
                freq = as_float(value(row, "AF"))
            if freq is None or not 0 < freq < 1 or effect == other:
                skipped += 1
                continue

            writer.writerow(
                [
                    snp,
                    effect,
                    other,
                    f"{freq:.8g}",
                    f"{beta:.8g}",
                    f"{se:.8g}",
                    f"{p:.8g}",
                    f"{n:.8g}",
                ]
            )
            written += 1

    if written == 0:
        if output.exists():
            output.unlink()
        raise ValueError(f"No usable summary-statistic rows were written for {trait}")
    print(f"{trait}: wrote {written:,} rows; skipped {skipped:,}. Output: {output}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trait", choices=TRAITS)
    parser.add_argument("--yuesleep-root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--reference-freq", type=Path)
    args = parser.parse_args()

    try:
        convert(args.trait, args.yuesleep_root, args.output, args.reference_freq)
    except (OSError, ValueError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
