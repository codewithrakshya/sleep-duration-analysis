#!/usr/bin/env python3

"""
SleepFactor LDtrait phenotype-association matrix.

Input:
    SleepFactor_LDtrait_Consolidated.xlsx

Required sheets:
    93 SNP Summary
    Unique Records

Primary filters:
    R2 >= 0.8
    0 < published P < 5e-8

Outputs:
    Full sleep-phenotype matrices, split into readable PNG panels
    Optional candidate-only matrix
    One audit workbook with corrected QC, cell-level evidence,
    and trait labels for manual review

Interpretation:
    Previously reported catalog associations, not independent replication.
    No effect-direction, causality, or colocalization claims.
"""

import argparse
import math
import re
import textwrap
from collections import defaultdict
from decimal import Decimal, InvalidOperation
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from openpyxl import load_workbook
from openpyxl.styles import Font


R2_MIN = Decimal("0.8")
P_MAX = Decimal("5e-8")


def decimal_value(value):
    if value is None:
        return None

    text = str(value).strip().replace("−", "-")

    try:
        result = Decimal(text)
        return result if result.is_finite() else None
    except InvalidOperation:
        return None


def clean(value):
    return "" if value is None else str(value).strip()


def read_sheet(workbook, name):
    if name not in workbook.sheetnames:
        raise ValueError(f"Missing workbook sheet: {name}")

    iterator = workbook[name].iter_rows(values_only=True)
    headers = [clean(value) for value in next(iterator)]

    return [
        dict(zip(headers, row))
        for row in iterator
        if any(value is not None for value in row)
    ]


def sleep_class(trait):
    """
    Conservative screening only.
    Original trait labels remain unchanged in the figures.
    Mixed/multitrait labels are excluded from the main matrix.
    """
    text = trait.lower()

    sleep_terms = [
        "sleep",
        "insomnia",
        "chronotype",
        "morningness",
        "morning person",
        "napping",
        "daytime nap",
        "snoring",
        "restless legs",
        "somnolence",
    ]

    if not any(term in text for term in sleep_terms):
        return "Other"

    mixed_terms = [
        "pleiotrop",
        "mtag",
        "multi-trait",
        "multitrait",
        " and ",
        " or ",
    ]

    if any(term in text for term in mixed_terms):
        return "Mixed / review"

    if any(
        term in text
        for term in ["sleep duration", "short sleep", "long sleep"]
    ):
        return "Duration-related"

    return "Other sleep"


def read_candidate_list(path, valid_queries):
    if path is None:
        return []

    candidates = [
        line.strip()
        for line in Path(path).read_text().splitlines()
        if line.strip()
    ]

    if len(candidates) != len(set(candidates)):
        raise ValueError("Candidate list contains duplicate rsIDs.")

    if any(not re.fullmatch(r"rs\d+", snp) for snp in candidates):
        raise ValueError(
            "Candidate list must contain one rsID per line, without a header."
        )

    missing = sorted(set(candidates) - set(valid_queries))

    if missing:
        raise ValueError(
            "Candidate SNPs absent from the query list:\n"
            + "\n".join(missing)
        )

    return candidates


def read_novel_list(path, valid_queries):
    if path is None:
        return []

    novel = [
        line.strip()
        for line in Path(path).read_text().splitlines()
        if line.strip()
    ]

    if len(novel) != len(set(novel)):
        raise ValueError("Novel-SNP list contains duplicate rsIDs.")

    if any(not re.fullmatch(r"rs\d+", snp) for snp in novel):
        raise ValueError(
            "Novel-SNP list must contain one rsID per line, without a header."
        )

    missing = sorted(set(novel) - set(valid_queries))

    if missing:
        raise ValueError(
            "Novel SNPs absent from the SleepFactor query list:\n"
            + "\n".join(missing)
        )

    return novel


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--input",
        default="SleepFactor_LDtrait_Consolidated.xlsx",
    )

    parser.add_argument(
        "--outdir",
        default="LDtrait_figures",
    )

    parser.add_argument(
        "--candidate-list",
        default=None,
        help=(
            "Optional verified candidate list: "
            "one rsID per line, no header."
        ),
    )

    parser.add_argument(
        "--novel-list",
        default=None,
        help=(
            "Optional SleepFactor novel-SNP list: "
            "one rsID per line, no header."
        ),
    )

    parser.add_argument(
        "--columns-per-panel",
        type=int,
        default=93,
    )

    parser.add_argument(
        "--color-cap",
        type=float,
        default=20,
        help=(
            "Maximum displayed -log10(P). "
            "Larger values retain their true values in the audit workbook."
        ),
    )

    args = parser.parse_args()

    if args.columns_per_panel < 1:
        raise ValueError("--columns-per-panel must be positive.")

    if args.color_cap <= -math.log10(float(P_MAX)):
        raise ValueError("--color-cap must exceed 7.31.")

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    wb = load_workbook(
        args.input,
        read_only=True,
        data_only=True,
    )

    summary = read_sheet(wb, "93 SNP Summary")
    records = read_sheet(wb, "Unique Records")
    wb.close()

    queries = [clean(row["Query SNP"]) for row in summary]

    if len(queries) != len(set(queries)):
        raise ValueError("Duplicate query SNPs in 93 SNP Summary.")

    if any(not re.fullmatch(r"rs\d+", snp) for snp in queries):
        raise ValueError("Invalid query SNP in summary.")

    # Preserve the supplied query order.
    # If it came from the genomic-order comparison table,
    # that genomic order is retained.
    query_set = set(queries)

    candidates = read_candidate_list(
        args.candidate_list,
        queries,
    )
    candidate_set = set(candidates)

    novel_snps = read_novel_list(
        args.novel_list,
        queries,
    )
    novel_set = set(novel_snps)

    required = {
        "Query",
        "GWAS Trait",
        "PMID",
        "RS Number",
        "R2",
        "P-value",
    }

    if not records:
        raise ValueError("Unique Records contains no records.")

    missing = required - set(records[0])

    if missing:
        raise ValueError(f"Missing source columns: {sorted(missing)}")

    # Remove only exact duplicate source records.
    # Do not include derived/provenance columns in the duplicate key.
    source_fields = [
        "Query",
        "GWAS Trait",
        "PMID",
        "RS Number",
        "Position (GRCh37)",
        "Alleles",
        "R2",
        "D'",
        "Risk Allele",
        "Effect Size (95% CI)",
        "Beta or OR",
        "P-value",
    ]

    source_fields = [
        field for field in source_fields if field in records[0]
    ]

    seen = set()
    unique = []

    for row in records:
        key = tuple(clean(row.get(field)) for field in source_fields)

        if key not in seen:
            seen.add(key)
            unique.append(row)

    returned_queries = {
        clean(row["Query"])
        for row in unique
    }

    unexpected = returned_queries - query_set

    if unexpected:
        raise ValueError(
            "Returned queries absent from the summary:\n"
            + "\n".join(sorted(unexpected))
        )

    primary = []
    invalid_numeric = 0

    for row in unique:
        r2 = decimal_value(row["R2"])
        p = decimal_value(row["P-value"])

        valid = (
            r2 is not None
            and p is not None
            and Decimal("0") <= r2 <= Decimal("1")
            and Decimal("0") < p <= Decimal("1")
        )

        if not valid:
            invalid_numeric += 1
            continue

        if r2 >= R2_MIN and p < P_MAX:
            primary.append(row)

    primary_queries = {
        clean(row["Query"])
        for row in primary
    }

    # --------------------------------------------------------
    # TRAIT LABEL AUDIT
    # --------------------------------------------------------

    trait_groups = defaultdict(list)

    for row in primary:
        trait_groups[clean(row["GWAS Trait"])].append(row)

    trait_review = []

    for trait, rows in sorted(trait_groups.items()):
        category = sleep_class(trait)

        trait_review.append({
            "Original trait label": trait,
            "Automatic category": category,
            "Included in sleep matrix": category in {
                "Duration-related",
                "Other sleep",
            },
            "Distinct query SNPs": len({
                clean(row["Query"]) for row in rows
            }),
            "Qualifying catalog records": len(rows),
            "Manual review": (
                "Review mixed phenotype"
                if category == "Mixed / review"
                else "Check label before publication"
            ),
        })

    # --------------------------------------------------------
    # ONE CELL PER QUERY SNP + ORIGINAL TRAIT LABEL
    # --------------------------------------------------------

    cell_groups = defaultdict(list)

    for row in primary:
        trait = clean(row["GWAS Trait"])
        category = sleep_class(trait)

        if category in {"Duration-related", "Other sleep"}:
            cell_groups[
                (clean(row["Query"]), trait)
            ].append(row)

    cells = []

    for (query, trait), rows in cell_groups.items():
        best = min(
            rows,
            key=lambda row: decimal_value(row["P-value"]),
        )

        p = decimal_value(best["P-value"])
        score = float(-p.log10())

        exact_present = any(
            clean(row["Query"]) == clean(row["RS Number"])
            for row in rows
        )

        cells.append({
            "Query SNP": query,
            "Original trait label": trait,
            "Trait category": sleep_class(trait),
            "Minimum published P": clean(best["P-value"]),
            "Minus log10 P": score,
            "Variant at minimum P": clean(best["RS Number"]),
            "R2 at minimum P": clean(best["R2"]),
            "PMID at minimum P": clean(best["PMID"]),
            "Exact-SNP evidence present": exact_present,
            "Catalog records contributing": len(rows),
            "Associated variants": "; ".join(sorted({
                clean(row["RS Number"]) for row in rows
            })),
            "PMIDs": "; ".join(sorted({
                clean(row["PMID"])
                for row in rows
                if clean(row["PMID"])
            })),
            "Candidate flag": query in candidate_set,
            "Novel SleepFactor SNP": query in novel_set,
        })

    if not cells:
        raise ValueError(
            "No sleep-related cells pass the filters. "
            "Inspect the trait labels and source columns."
        )

    # Duration-related rows first, then other sleep rows.
    trait_categories = {
        cell["Original trait label"]: cell["Trait category"]
        for cell in cells
    }

    trait_coverage = defaultdict(set)

    for cell in cells:
        trait_coverage[cell["Original trait label"]].add(
            cell["Query SNP"]
        )

    traits = sorted(
        trait_categories,
        key=lambda trait: (
            0 if trait_categories[trait] == "Duration-related" else 1,
            -len(trait_coverage[trait]),
            trait.lower(),
        ),
    )

    lookup = {
        (cell["Query SNP"], cell["Original trait label"]): cell
        for cell in cells
    }

    all_trait_groups = defaultdict(list)

    for row in primary:
        query = clean(row["Query"])

        if query in novel_set:
            all_trait_groups[
                (query, clean(row["GWAS Trait"]))
            ].append(row)

    all_trait_cells = []

    for (query, trait), rows in all_trait_groups.items():
        best = min(
            rows,
            key=lambda row: decimal_value(row["P-value"]),
        )
        p = decimal_value(best["P-value"])

        all_trait_cells.append({
            "Query SNP": query,
            "Original trait label": trait,
            "Minus log10 P": float(-p.log10()),
            "Exact-SNP evidence present": any(
                clean(row["Query"]) == clean(row["RS Number"])
                for row in rows
            ),
        })

    all_trait_coverage = defaultdict(set)

    for cell in all_trait_cells:
        all_trait_coverage[cell["Original trait label"]].add(
            cell["Query SNP"]
        )

    all_traits = sorted(
        all_trait_coverage,
        key=lambda trait: (
            -len(all_trait_coverage[trait]),
            trait.lower(),
        ),
    )

    all_trait_lookup = {
        (cell["Query SNP"], cell["Original trait label"]): cell
        for cell in all_trait_cells
    }

    # --------------------------------------------------------
    # FIGURE FUNCTION
    # --------------------------------------------------------

    def plot_matrix(
        selected_queries,
        filename,
        title,
        selected_traits,
        selected_lookup,
        trait_scope,
    ):
        nrows = len(selected_traits)
        ncols = len(selected_queries)

        values = np.full((nrows, ncols), np.nan)
        exact_positions = []

        for y, trait in enumerate(selected_traits):
            for x, query in enumerate(selected_queries):
                cell = selected_lookup.get((query, trait))

                if cell is None:
                    continue

                values[y, x] = cell["Minus log10 P"]

                if cell["Exact-SNP evidence present"]:
                    exact_positions.append((x, y))

        fig_width = max(12, ncols * 0.36 + 6)
        row_height = 0.38 if nrows > 60 else 0.32
        fig_height = max(6, nrows * row_height + 3.8)

        fig, ax = plt.subplots(
            figsize=(fig_width, fig_height)
        )

        # Matplotlib's default colormap; no direction encoded.
        image = ax.imshow(
            np.ma.masked_invalid(values),
            aspect="auto",
            interpolation="nearest",
            vmin=-math.log10(float(P_MAX)),
            vmax=args.color_cap,
        )

        if exact_positions:
            ax.scatter(
                [position[0] for position in exact_positions],
                [position[1] for position in exact_positions],
                marker=".",
                c="black",
                s=22,
                zorder=3,
            )

        ax.set_xticks(range(ncols))
        ax.set_xticklabels(
            selected_queries,
            rotation=90,
            fontsize=8,
        )

        ax.set_yticks(range(nrows))
        ax.set_yticklabels(
            [
                textwrap.fill(trait, width=45)
                for trait in selected_traits
            ],
            fontsize=8 if nrows > 60 else 9,
        )

        # Bold labels identify verified candidates if supplied.
        for label, query in zip(
            ax.get_xticklabels(),
            selected_queries,
        ):
            if query in candidate_set:
                label.set_fontweight("bold")
            if query in novel_set:
                label.set_color("#C62828")
                label.set_fontweight("bold")
                label.set_bbox(
                    dict(
                        boxstyle="round,pad=0.18",
                        facecolor="#FDE7E7",
                        edgecolor="#C62828",
                        linewidth=1.1,
                    )
                )

        for x, query in enumerate(selected_queries):
            if (
                query in novel_set
                and len(novel_set.intersection(selected_queries))
                < len(selected_queries)
            ):
                ax.axvspan(
                    x - 0.5,
                    x + 0.5,
                    ymin=0.995,
                    ymax=1.018,
                    color="#C62828",
                    lw=0,
                    clip_on=False,
                    zorder=5,
                )

        ax.set_xlabel("SleepFactor representative lead SNP")
        ax.set_ylabel("Previously reported phenotype")
        ax.set_title(title, pad=16, fontweight="bold")

        ax.set_xticks(
            np.arange(-0.5, ncols, 1),
            minor=True,
        )
        ax.set_yticks(
            np.arange(-0.5, nrows, 1),
            minor=True,
        )
        ax.grid(
            which="minor",
            linewidth=0.35,
            alpha=0.25,
        )
        ax.tick_params(which="minor", bottom=False, left=False)

        colorbar = fig.colorbar(
            image,
            ax=ax,
            fraction=0.025,
            pad=0.025,
            extend="max",
        )
        colorbar.set_label(
            "Minimum published −log₁₀(P)\n"
            f"(display capped at {args.color_cap:g})"
        )

        legend = [
            Line2D(
                [0], [0],
                marker=".",
                linestyle="none",
                color="black",
                markersize=8,
                label="Exact query-SNP association present",
            )
        ]

        if novel_set:
            legend.append(
                Line2D(
                    [0], [0],
                    marker="s",
                    linestyle="none",
                    markerfacecolor="#FDE7E7",
                    markeredgecolor="#C62828",
                    markersize=8,
                    label="Novel SleepFactor SNP",
                )
            )

        fig.legend(
            handles=legend,
            loc="lower center",
            bbox_to_anchor=(0.5, 0.065),
            frameon=False,
        )

        note = (
            "Published P < 5×10⁻⁸; R² ≥ 0.8. "
            "Colored cells without a dot have proxy-only evidence.\n"
            f"Blank cells: no qualifying {trait_scope} association returned "
            "under these settings—not evidence of absence.\n"
            "Unsigned association evidence; no effect-direction "
            "harmonization. Related traits and studies are not independent."
        )

        if candidate_set:
            note += "\nBold rsIDs identify the supplied candidate list."
        if novel_set:
            note += "\nRed outlined rsIDs identify novel SleepFactor lead SNPs."

        fig.text(
            0.5,
            0.012,
            note,
            ha="center",
            va="bottom",
            fontsize=9,
        )

        fig.tight_layout(rect=[0, 0.15, 1, 0.95])

        path = outdir / filename

        fig.savefig(
            path,
            dpi=300,
            bbox_inches="tight",
        )
        plt.close(fig)

        print(f"Created: {path}")

    # --------------------------------------------------------
    # FULL QUERY SET: KEEP NO-HIT QUERIES IN THE FIGURE
    # --------------------------------------------------------

    number_panels = math.ceil(
        len(queries) / args.columns_per_panel
    )

    for panel in range(number_panels):
        start = panel * args.columns_per_panel
        end = start + args.columns_per_panel

        plot_matrix(
            queries[start:end],
            f"SleepFactor_sleep_matrix_panel_{panel + 1:02d}.png",
            (
                "Previously reported sleep associations "
                "at SleepFactor lead variants\n"
                f"All {len(queries)} representative lead SNPs"
            ),
            traits,
            lookup,
            "sleep",
        )

    if candidates:
        # Preserve original query order, not candidate-file order.
        ordered_candidates = [
            query for query in queries
            if query in candidate_set
        ]

        plot_matrix(
            ordered_candidates,
            "SleepFactor_candidate_sleep_matrix.png",
            (
                "Previously reported sleep associations "
                "at candidate SleepFactor loci"
            ),
            traits,
            lookup,
            "sleep",
        )

    if novel_snps and all_traits:
        ordered_novel = [
            query for query in queries
            if query in novel_set
        ]

        plot_matrix(
            ordered_novel,
            "SleepFactor_novel_SNP_all_traits_matrix.png",
            (
                "Previously reported associations across all traits "
                "at novel SleepFactor lead variants\n"
                f"All {len(ordered_novel)} novel lead SNPs"
            ),
            all_traits,
            all_trait_lookup,
            "trait",
        )

    # --------------------------------------------------------
    # CORRECTED COVERAGE / QUERY SUMMARY
    # --------------------------------------------------------

    query_summary = []

    for query in queries:
        query_cells = [
            cell for cell in cells
            if cell["Query SNP"] == query
        ]

        query_summary.append({
            "Query SNP": query,
            "Any returned record": query in returned_queries,
            "Any primary-filter association": query in primary_queries,
            "Qualifying sleep phenotype labels": len(query_cells),
            "Duration-related hit": any(
                cell["Trait category"] == "Duration-related"
                for cell in query_cells
            ),
            "Other sleep hit": any(
                cell["Trait category"] == "Other sleep"
                for cell in query_cells
            ),
            "Candidate flag": query in candidate_set,
            "Novel SleepFactor SNP": query in novel_set,
            "Coverage interpretation": (
                "Returned record present"
                if query in returned_queries
                else "No returned record; query completion not verified"
            ),
        })

    qc = [
        ("Submitted queries", len(queries)),
        ("Queries with returned records", len(returned_queries)),
        (
            "Queries without returned records",
            len(query_set - returned_queries),
        ),
        (
            "Queries with primary-filter associations",
            len(primary_queries),
        ),
        ("Unique source records", len(unique)),
        ("Primary-filter records", len(primary)),
        ("Invalid numeric records", invalid_numeric),
        ("Sleep matrix cells", len(cells)),
        ("Sleep phenotype labels", len(traits)),
        ("Candidate SNPs supplied", len(candidates)),
        ("Novel SleepFactor SNPs supplied", len(novel_snps)),
    ]

    methods = [
        (
            "Purpose",
            "Unsigned matrix of previously reported sleep associations.",
        ),
        (
            "Reference settings",
            "GRCh37; CEU/TSI/FIN/GBR/IBS; ±500 kb, "
            "as reported for the LDtrait queries.",
        ),
        (
            "Filters",
            "R2 >= 0.8 and 0 < published P < 5e-8.",
        ),
        (
            "Cell unit",
            "One query SNP × original phenotype label. "
            "Minimum qualifying published P displayed.",
        ),
        (
            "Exact marker",
            "Black dot means at least one qualifying record "
            "has Query == RS Number. The minimum-P record "
            "may still be a proxy.",
        ),
        (
            "Blank cells",
            "No qualifying included sleep association returned. "
            "Not proof of absence or novelty.",
        ),
        (
            "Trait screening",
            "Keyword-based; mixed/multitrait labels excluded "
            "and retained in Trait Review for manual checking.",
        ),
        (
            "Direction",
            "Not harmonized; signed Z-scores are not plotted.",
        ),
        (
            "Color cap",
            f"Displayed -log10(P) capped at {args.color_cap:g}; "
            "uncapped values retained in Cell Evidence.",
        ),
        (
            "Query order",
            "Preserved from 93 SNP Summary; genomic ordering "
            "is not independently reconstructed.",
        ),
        (
            "Novel SleepFactor SNPs",
            "Optional --novel-list marks lead SNPs classified as novel "
            "relative to the source-GWAS FUMA loci.",
        ),
        (
            "Interpretation",
            "Catalog annotation, not independent replication, "
            "causality, or colocalization.",
        ),
    ]

    audit_path = outdir / "SleepFactor_matrix_audit.xlsx"

    with pd.ExcelWriter(
        audit_path,
        engine="openpyxl",
    ) as writer:
        pd.DataFrame(
            methods,
            columns=["Item", "Detail"],
        ).to_excel(
            writer,
            sheet_name="README",
            index=False,
        )

        pd.DataFrame(
            qc,
            columns=["Metric", "Value"],
        ).to_excel(
            writer,
            sheet_name="Corrected QC",
            index=False,
        )

        pd.DataFrame(query_summary).to_excel(
            writer,
            sheet_name="Query Summary",
            index=False,
        )

        pd.DataFrame(cells).to_excel(
            writer,
            sheet_name="Cell Evidence",
            index=False,
        )

        pd.DataFrame(trait_review).to_excel(
            writer,
            sheet_name="Trait Review",
            index=False,
        )

        pd.DataFrame([
            row for row in primary
            if sleep_class(clean(row["GWAS Trait"]))
            == "Mixed / review"
        ]).to_excel(
            writer,
            sheet_name="Mixed Sleep Review",
            index=False,
        )

        for ws in writer.book.worksheets:
            ws.freeze_panes = "A2"
            ws.auto_filter.ref = ws.dimensions

            for cell in ws[1]:
                cell.font = Font(bold=True)

            for column in ws.columns:
                letter = column[0].column_letter
                width = min(
                    65,
                    max(
                        12,
                        max(
                            len(str(cell.value or ""))
                            for cell in column[:150]
                        ) + 2,
                    ),
                )
                ws.column_dimensions[letter].width = width

    print(f"Created: {audit_path}")

    print("\nCorrected QC")
    print("-" * 50)

    for metric, value in qc:
        print(f"{metric}: {value}")

    print(
        "\nReview Trait Review and Cell Evidence "
        "before using the figure in a presentation."
    )


if __name__ == "__main__":
    main()