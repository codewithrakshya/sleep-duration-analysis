#!/usr/bin/env python3
"""Stage 7: join final locus, gene, functional, and annotation results."""

import argparse
from pathlib import Path
from fuma_utils import load_config, read_tsv, write_tsv


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    config = load_config(args.config)
    results = Path(config["outputs"]["results_dir"])
    _, overlap = read_tsv(results / "02_locus_overlap" / "source_overlap.tsv")
    _, catalog = read_tsv(results / "03_catalog_overlap" / "catalog_overlap.tsv")
    _, genes = read_tsv(results / "04_gene_prioritization" / "novel_locus_genes.tsv")

    catalog_by_locus = {row["factor_locus"]: row for row in catalog}
    genes_by_locus = {}
    for row in genes:
        genes_by_locus.setdefault(row["factor_locus"], []).append(row)
    rows = []
    for locus in overlap:
        locus_genes = genes_by_locus.get(locus["factor_locus"], [])
        significant = sorted({g["gene_symbol"] for g in locus_genes if g["magma_p"] and float(g["magma_p"] or 1) < float(config["thresholds"]["magma_gene_p"])})
        evidence = []
        if locus_genes:
            evidence.append(f"{len(locus_genes)} mapped genes")
        if significant:
            evidence.append("MAGMA: " + "; ".join(significant))
        catalog_row = catalog_by_locus.get(locus["factor_locus"], {})
        if catalog_row.get("catalog_overlap") == "yes":
            evidence.append("GWAS Catalog overlap")
        genes_string = "; ".join(g["gene_symbol"] for g in locus_genes[:10]) if locus_genes else ""
        rows.append({"factor_locus": locus["factor_locus"], "locus_status": locus["locus_status"], "lead_snp": locus["lead_snp"], "gene_symbol": genes_string, "magma_p": "; ".join(g["magma_p"] for g in locus_genes if g["magma_p"] and float(g["magma_p"]) < float(config["thresholds"]["magma_gene_p"])), "functional_evidence": "; ".join(evidence)})
    rows = [row for row in rows if row["locus_status"] == "novel"]
    write_tsv(args.output, ["factor_locus", "locus_status", "lead_snp", "gene_symbol", "magma_p", "functional_evidence"], rows)
    print(f"Wrote final deliverable with {len(rows)} novel loci")


if __name__ == "__main__":
    main()
