#!/usr/bin/env python3
"""Stage 2: compare Genomic SEM FUMA loci with source-GWAS FUMA loci."""

import argparse
from pathlib import Path
from fuma_utils import load_config, read_tsv, write_tsv, overlap


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    config = load_config(args.config)
    flank = int(config["locus_overlap"]["flank_bp"])
    _, factor = read_tsv(Path(config["factor_gwas"]["fuma_dir"]) / "GenomicRiskLoci.txt")
    sources = []
    for study in config["source_gwas"]:
        _, rows = read_tsv(Path(study["fuma_dir"]) / "GenomicRiskLoci.txt")
        sources.append((study["name"], rows))

    rows = []
    for locus in factor:
        exact, flanked = [], []
        for name, source_loci in sources:
            for source in source_loci:
                if locus["chr"] != source["chr"]:
                    continue
                if overlap(int(locus["start"]), int(locus["end"]), int(source["start"]), int(source["end"]), 0):
                    exact.append(f"{name}:{source['GenomicLocus']}")
                if overlap(int(locus["start"]), int(locus["end"]), int(source["start"]), int(source["end"]), flank):
                    flanked.append(f"{name}:{source['GenomicLocus']}")
        status = "novel" if not flanked else "known"
        rows.append({"factor_locus": locus["GenomicLocus"], "chr": locus["chr"], "start": locus["start"], "end": locus["end"], "lead_snp": locus["uniqID"], "exact_source_overlap": ";".join(exact), "flanked_source_overlap": ";".join(flanked), "locus_status": status})
    write_tsv(args.output, ["factor_locus", "chr", "start", "end", "lead_snp", "exact_source_overlap", "flanked_source_overlap", "locus_status"], rows)
    print(f"Compared {len(rows)} GenomicSEM loci and wrote {args.output}")


if __name__ == "__main__":
    main()
