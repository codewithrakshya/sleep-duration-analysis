#!/usr/bin/env python3
"""Convert the uploaded GWAS files to GCTB's tab-delimited .ma format."""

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
        "path": "SleepFactor_LocusBlend.b37.tsv.gz",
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


def read_ldm_variants(path: Path) -> dict[str, tuple[str, str, float]]:
    variants: dict[str, tuple[str, str, float]] = {}
    with open_text(path) as handle:
        header = handle.readline().split()
        required = {"ID", "A1", "A2", "A2Freq"}
        missing = required.difference(header)
        if missing:
            raise ValueError(
                f"LD-matrix info file is missing required columns "
                f"{', '.join(sorted(missing))}: {path}"
            )
        columns = {name: index for index, name in enumerate(header)}
        for line in handle:
            fields = line.split()
            if not fields or len(fields) < len(header):
                continue
            snp = fields[columns["ID"]]
            allele1 = fields[columns["A1"]].upper()
            allele2 = fields[columns["A2"]].upper()
            a2_frequency = as_float(fields[columns["A2Freq"]])
            if (
                snp
                and allele1
                and allele2
                and allele1 != allele2
                and a2_frequency is not None
                and 0 < a2_frequency < 1
            ):
                if snp in variants:
                    raise ValueError(f"Duplicate SNP ID in LD-matrix info file: {snp}")
                variants[snp] = (allele1, allele2, a2_frequency)

    if not variants:
        raise ValueError(f"No usable variant rows found in LD-matrix info file: {path}")
    return variants


def reference_effect_frequency(
    snp: str,
    effect_allele: str,
    other_allele: str,
    ldm_variants: dict[str, tuple[str, str, float]],
) -> tuple[float | None, str]:
    reference = ldm_variants.get(snp)
    if reference is None:
        return None, "not_in_reference"
    allele1, allele2, a2_frequency = reference
    if (effect_allele, other_allele) == (allele1, allele2):
        return 1.0 - a2_frequency, "matched"
    if (effect_allele, other_allele) == (allele2, allele1):
        return a2_frequency, "matched"
    return None, "allele_mismatch"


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
    trait: str, gwas_dir: Path, output: Path, ldm_info: Path
) -> None:
    config = TRAITS[trait]
    source = gwas_dir / config["path"]
    if not source.is_file():
        raise FileNotFoundError(f"GWAS summary statistics not found: {source}")
    if not ldm_info.is_file():
        raise FileNotFoundError(f"GCTB LD-matrix info file not found: {ldm_info}")
    ldm_variants = read_ldm_variants(ldm_info)

    output.parent.mkdir(parents=True, exist_ok=True)
    written = 0
    invalid = 0
    not_in_reference = 0
    allele_mismatch = 0
    with output.open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["SNP", "A1", "A2", "freq", "b", "se", "p", "N"])
        for row in read_rows(source, config["format"]):
            fields = source_values(row, config["format"], config["n"])
            if fields is None:
                invalid += 1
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
                or effect == other
            ):
                invalid += 1
                continue

            freq, match_status = reference_effect_frequency(
                snp, effect, other, ldm_variants
            )
            if match_status == "not_in_reference":
                not_in_reference += 1
                continue
            if match_status == "allele_mismatch" or freq is None:
                allele_mismatch += 1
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
        raise ValueError(
            f"No summary-statistic variants matched the LD reference for {trait} "
            f"(invalid: {invalid:,}; absent from reference: {not_in_reference:,}; "
            f"allele mismatches: {allele_mismatch:,})"
        )
    print(
        f"{trait}: wrote {written:,} variants; invalid rows: {invalid:,}; "
        f"absent from LD reference: {not_in_reference:,}; "
        f"allele mismatches: {allele_mismatch:,}. Output: {output}"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trait", choices=TRAITS)
    parser.add_argument("--gwas-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--ldm-info", type=Path, required=True)
    args = parser.parse_args()

    try:
        convert(args.trait, args.gwas_dir, args.output, args.ldm_info)
    except (OSError, ValueError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
