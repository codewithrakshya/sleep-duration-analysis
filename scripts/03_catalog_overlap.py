#!/usr/bin/env python3
"""Stage 3: compare candidate loci with GWAS Catalog associations."""

import argparse
from pathlib import Path
from fuma_utils import load_config, read_tsv, write_tsv


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    config = load_config(args.config)
    fuma = Path(config["factor_gwas"]["fuma_dir"])
    _, loci = read_tsv(fuma / "GenomicRiskLoci.txt")
    _, catalog = read_tsv(fuma / "gwascatalog.txt")

    known_traits = {}
    for row in catalog:
        locus = row.get("GenomicLocus")
        if not locus:
            continue
        known_traits.setdefault(locus, set()).add(row["Trait"])
    overlap_loci = set(known_traits)
    rows = []
    for locus in loci:
        number = locus["GenomicLocus"]
        traits = sorted(known_traits.get(number, set()))
        rows.append({"factor_locus": number, "catalog_overlap": "yes" if number in overlap_loci else "no", "catalog_traits": "; ".join(traits)})
    write_tsv(args.output, ["factor_locus", "catalog_overlap", "catalog_traits"], rows)
    print(f"Summarized GWAS Catalog overlap for {len(rows)} loci")


if __name__ == "__main__":
    main()
