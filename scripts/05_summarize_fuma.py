#!/usr/bin/env python3
"""Stage 5: extract MAGMA, pathway, and tissue summaries from FUMA."""

import argparse
from pathlib import Path
from fuma_utils import load_config, read_tsv, write_tsv, benjamini_hochberg


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    config = load_config(args.config)
    fuma = Path(config["factor_gwas"]["fuma_dir"])
    tables = [("gene_set", fuma / "magma.gsa.out"), ("gene_property", fuma / "magma_exp_gtex_v8_ts_avg_log2TPM.gsa.out")]
    rows = []
    for category, path in tables:
        if not path.is_file():
            continue
        _, results = read_tsv(path, comment="#")
        for row in results:
            name = row.get("FULL_NAME") or row.get("VARIABLE")
            p_text = row.get("P", "")
            try:
                p_value = float(p_text)
            except (TypeError, ValueError):
                continue
            rows.append({"category": category, "test": name, "n": row.get("NGENES", ""), "p_value": p_value})
    p_values = [row["p_value"] for row in rows]
    adjusted = benjamini_hochberg(p_values)
    for row, fdr in zip(rows, adjusted):
        row["fdr"] = f"{fdr:.3g}" if fdr is not None else ""
        row["p_value"] = f"{row['p_value']:.3g}"
    rows.sort(key=lambda row: (row["category"], float(row["fdr"]), row["test"]))
    write_tsv(args.output, ["category", "test", "n", "p_value", "fdr"], rows)
    print(f"Summarized {len(rows)} MAGMA functional tests")


if __name__ == "__main__":
    main()
