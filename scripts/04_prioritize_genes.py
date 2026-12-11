#!/usr/bin/env python3
"""Stage 4: combine FUMA gene mappings and MAGMA results by locus."""

import argparse
from pathlib import Path
from fuma_utils import load_config, read_tsv, write_tsv


def is_yes(value):
    return str(value).strip().lower() in {"yes", "y", "true"}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    config = load_config(args.config)
    fuma = Path(config["factor_gwas"]["fuma_dir"])
    _, genes = read_tsv(fuma / "genes.txt")
    _, magma = read_tsv(fuma / "magma.genes.out")
    magma_by_symbol = {row["SYMBOL"]: row.get("P") for row in magma if row.get("SYMBOL")}

    rows = []
    threshold = float(config["thresholds"]["magma_gene_p"])
    for gene in genes:
        symbol = gene.get("symbol") or gene.get("HUGO")
        if not symbol or symbol in {"NA", ""}:
            continue
        positional = "yes" if int(gene.get("posMapSNPs", 0) or 0) > 0 else "no"
        ci = gene.get("ciMap", "")
        ci_tissue = gene.get("ciMapts", "")
        chromatin = "yes" if ci.lower() in {"yes", "chromatin"} or ci_tissue else "no"
        eqtl = "yes" if "eqtl" in ci_tissue.lower() else "no"
        p_text = magma_by_symbol.get(symbol, "")
        try:
            magma_p = float(p_text)
        except (TypeError, ValueError):
            magma_p = None
        evidence = sum(value == "yes" for value in (positional, eqtl, chromatin)) + int(magma_p is not None and magma_p < threshold)
        rows.append({"factor_locus": gene["GenomicLocus"], "gene_symbol": symbol, "positional_mapping": positional, "eqtl_mapping": eqtl, "chromatin_mapping": chromatin, "magma_p": "" if magma_p is None else f"{magma_p:.3g}", "evidence_count": evidence})
    config_results = Path(config["outputs"]["results_dir"])
    _, locus_overlap = read_tsv(config_results / "02_locus_overlap" / "source_overlap.tsv")
    novel_loci = {row["factor_locus"] for row in locus_overlap if row["locus_status"] == "novel"}
    rows = [row for row in rows if row["factor_locus"] in novel_loci]
    rows.sort(key=lambda row: (tuple(int(part) for part in row["factor_locus"].replace(":", ";").split(";")), -row["evidence_count"], row["gene_symbol"]))
    write_tsv(args.output, ["factor_locus", "gene_symbol", "positional_mapping", "eqtl_mapping", "chromatin_mapping", "magma_p", "evidence_count"], rows)
    print(f"Prioritized {len(rows)} mapped genes")


if __name__ == "__main__":
    main()
