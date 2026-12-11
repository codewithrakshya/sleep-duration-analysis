#!/usr/bin/env python3
"""Stage 6: normalize and QC FUMA ANNOVAR annotation categories."""

import argparse
from pathlib import Path
from fuma_utils import load_config, read_tsv, write_tsv


def category(name):
    normalized = name.lower()
    if normalized.startswith("utr"):
        return "UTR"
    if "nc" in normalized:
        return "ncRNA"
    if normalized in {"downstream", "upstream"}:
        return normalized
    if normalized in {"exonic", "intronic", "intergenic"}:
        return normalized
    return "other"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    config = load_config(args.config)
    studies = [(config["factor_gwas"]["name"], config["factor_gwas"])] + [(s["name"], s) for s in config["source_gwas"]]
    rows = []
    for trait, study in studies:
        path = Path(study["fuma_dir"]) / "annov.stats.txt"
        if not path.is_file():
            continue
        _, annotations = read_tsv(path)
        totals = {}
        proportions = {}
        for row in annotations:
            cat = category(row["annot"])
            totals[cat] = totals.get(cat, 0) + int(float(row["count"]))
            proportions[cat] = proportions.get(cat, 0.0) + float(row["prop"])
        total = sum(totals.values())
        for cat in sorted(totals):
            rows.append({"trait": trait, "annotation_category": cat, "count": totals[cat], "proportion": f"{totals[cat] / total:.5g}" if total else "0"})
    write_tsv(args.output, ["trait", "annotation_category", "count", "proportion"], rows)
    print(f"Summarized annotations for {len(studies)} FUMA exports")


if __name__ == "__main__":
    main()
