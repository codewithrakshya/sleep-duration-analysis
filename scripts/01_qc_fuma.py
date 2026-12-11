#!/usr/bin/env python3
"""Stage 1: validate and summarize FUMA exports."""

import argparse
from pathlib import Path
from fuma_utils import load_config, read_tsv, write_tsv

REQUIRED_FILES = ("GenomicRiskLoci.txt", "IndSigSNPs.txt", "leadSNPs.txt")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    config = load_config(args.config)
    studies = [(config["factor_gwas"]["name"], config["factor_gwas"])] + [(s["name"], s) for s in config["source_gwas"]]
    rows = []
    for trait, study in studies:
        directory = Path(study["fuma_dir"])
        missing = [name for name in REQUIRED_FILES if not (directory / name).is_file()]
        if missing:
            rows.append({"trait": trait, "status": "FAIL", "message": "Missing " + ", ".join(missing), "n_genomic_risk_loci": 0, "n_independent_snps": 0})
            continue
        _, loci = read_tsv(directory / "GenomicRiskLoci.txt")
        _, independent = read_tsv(directory / "IndSigSNPs.txt")
        rows.append({"trait": trait, "status": "PASS", "message": "Required FUMA exports present", "n_genomic_risk_loci": len(loci), "n_independent_snps": len(independent)})
    write_tsv(args.output, ["trait", "status", "message", "n_genomic_risk_loci", "n_independent_snps"], rows)
    print(f"Wrote FUMA QC summary to {args.output}")


if __name__ == "__main__":
    main()
