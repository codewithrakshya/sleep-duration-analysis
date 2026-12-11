#!/usr/bin/env python3
"""Create presentation-ready figures from the local FUMA pipeline outputs."""

import csv
import math
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from fuma_utils import resolve_latest_factor_fuma

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 12,
    "axes.labelsize": 10,
    "figure.dpi": 150,
})

COLORS = {"GenomicSEM": "#263238", "novel": "#0072B2", "known": "#BFC6CC", "Dashti": "#E69F00", "AustinZimmerman": "#009E73", "Portas": "#CC79A7"}


def read_tsv(path):
    with open(path, encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def save(fig, directory, stem):
    directory.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(directory / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(directory / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def overlap_figure(rows, output_dir):
    studies = ["Dashti", "AustinZimmerman", "Portas"]
    patterns = Counter()
    for row in rows:
        text = row["flanked_source_overlap"]
        patterns[tuple(study in text for study in studies)] += 1

    names = {
        (False, False, False): "Novel: no input-GWAS overlap",
        (True, False, False): "Dashti",
        (False, True, False): "Austin-Zimmerman",
        (False, False, True): "Portas",
        (True, True, False): "Dashti + Austin-Zimmerman",
        (True, False, True): "Dashti + Portas",
        (False, True, True): "Austin-Zimmerman + Portas",
        (True, True, True): "All three input GWASs",
    }
    entries = [(names[key], patterns[key]) for key in names if patterns[key]]
    entries.sort(key=lambda item: item[1])

    fig, ax = plt.subplots(figsize=(8.2, 4.8))
    labels = [x[0] for x in entries]
    counts = [x[1] for x in entries]
    bars = ax.barh(labels, counts, color=["#0072B2" if "Novel" in label else "#6B7280" for label in labels], height=0.65)
    ax.set_xlabel("Number of GenomicSEM genomic risk loci")
    ax.set_title("GenomicSEM loci overlapping component GWAS loci")
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="x", alpha=0.18)
    ax.set_axisbelow(True)
    for bar, count in zip(bars, counts):
        ax.text(count + 0.35, bar.get_y() + bar.get_height() / 2, str(count), va="center", fontweight="bold")
    ax.set_xlim(0, max(counts) + 8)
    fig.text(0.01, 0.01, "Loci were considered overlapping when boundaries were within 250 kb.", fontsize=8, color="#555555")
    save(fig, output_dir, "01_factor_locus_source_overlap")


def factor_manhattan(loci, overlap, output_dir):
    chromosomes = [str(i) for i in range(1, 23)] + ["X"]
    offsets = {}
    cumulative = 0
    for chrom in chromosomes:
        positions = [int(r["end"]) for r in loci if r["chr"] == chrom]
        if positions:
            offsets[chrom] = cumulative
            cumulative += max(positions) + 25_000_000

    status = {row["factor_locus"]: row["locus_status"] for row in overlap}
    fig, ax = plt.subplots(figsize=(12.5, 4.8))
    novel_annotations = []
    for chrom in chromosomes:
        chrom_rows = [row for row in loci if row["chr"] == chrom]
        for row in chrom_rows:
            x = offsets[chrom] + (int(row["start"])+int(row["end"]))/2
            p = float(row["p"])
            y = -math.log10(max(p, 1e-300))
            is_novel = status.get(row["GenomicLocus"], "") == "novel"
            color = COLORS["novel"] if is_novel else COLORS["known"]
            ax.scatter(x, y, s=28 if is_novel else 20, color=color, edgecolor="white", linewidth=0.25, zorder=3)
            if is_novel:
                rsid = row.get("rsID", "").strip()
                lead_label = rsid if rsid and rsid.lower() != "nan" else row["uniqID"]
                novel_annotations.append(ax.annotate(
                    lead_label,
                    (x, y),
                    xytext=(x, y),
                    textcoords=ax.transData,
                    fontsize=4,
                    rotation=45,
                    rotation_mode="anchor",
                    color="#174A5B",
                    clip_on=False,
                ))

    tick_positions, tick_labels = [], []
    for chrom in chromosomes:
        chrom_rows = [row for row in loci if row["chr"] == chrom]
        if chrom_rows:
            xs = [offsets[chrom] + (int(r["start"])+int(r["end"]))/2 for r in chrom_rows]
            tick_positions.append(sum(xs)/len(xs))
            tick_labels.append(chrom)
    ax.axhline(-math.log10(5e-8), color="#D62728", linestyle="--", linewidth=1)
    ax.set_xticks(tick_positions, tick_labels, rotation=0)
    ax.set_xlim(-10_000_000, cumulative)
    ax.set_ylabel("−log₁₀(P) of lead SNP")
    ax.set_xlabel("Chromosome")
    ax.set_title("GenomicSEM genomic risk loci")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=0.18)

    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([0],[0], marker="o", color="none", markerfacecolor=COLORS["novel"], label="Novel to input GWASs", markersize=7), Line2D([0],[0], marker="o", color="none", markerfacecolor=COLORS["known"], label="Overlaps input GWAS", markersize=7)], frameon=False, loc="upper right")

    # Place labels in pixel space so that nearby novel loci receive distinct vertical tiers.
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    placed_bboxes = []
    for annotation in novel_annotations:
        point_px = ax.transData.transform(annotation.xy)
        candidates = [(16, 12), (16, 26), (24, 9), (24, 34), (34, 18),
                      (16, -4), (24, -12), (34, 6), (42, 24), (42, 0)]
        best = None
        best_bbox = None
        for dx, dy in candidates:
            candidate_px = (point_px[0] + dx, point_px[1] + dy)
            annotation.xyann = ax.transData.inverted().transform(candidate_px)
            bbox = annotation.get_window_extent(renderer).expanded(1.04, 1.15)
            if not ax.bbox.contains(*bbox.get_points()[0]) or not ax.bbox.contains(*bbox.get_points()[1]):
                continue
            if not any(bbox.overlaps(other) for other in placed_bboxes):
                best = candidate_px
                best_bbox = bbox
                break
        if best is None:
            # Keep unresolved labels nearby using a small extra horizontal offset.
            for dx in range(48, 85, 4):
                candidate_px = (point_px[0] + dx, point_px[1] + 12)
                annotation.xyann = ax.transData.inverted().transform(candidate_px)
                bbox = annotation.get_window_extent(renderer).expanded(1.04, 1.15)
                if ax.bbox.contains(*bbox.get_points()[0]) and ax.bbox.contains(*bbox.get_points()[1]) and not any(bbox.overlaps(other) for other in placed_bboxes):
                    best_bbox = bbox
                    break
        if best_bbox is not None:
            placed_bboxes.append(best_bbox)

    # Draw short orthogonal/45-degree leaders rather than long curved or diagonal connectors.
    fig.canvas.draw()
    for annotation in novel_annotations:
        point_px = ax.transData.transform(annotation.xy)
        label_px = ax.transData.transform(annotation.xyann)
        dx = label_px[0] - point_px[0]
        dy = label_px[1] - point_px[1]
        if abs(dx) < 2 and abs(dy) >= 2:
            path_px = [point_px, label_px]
        elif abs(dy) < 2:
            path_px = [point_px, label_px]
        else:
            horizontal_direction = 1 if dx >= 0 else -1
            bend_px = (point_px[0] + horizontal_direction * abs(dy), label_px[1])
            # If the label is too close horizontally, use a 45-degree diagonal plus a vertical line.
            if abs(dx) < abs(dy):
                bend_px = (label_px[0], point_px[1] + (1 if dy >= 0 else -1) * abs(dx))
                path_px = [point_px, bend_px, label_px]
            else:
                path_px = [point_px, bend_px, label_px]
        path_data = [ax.transData.inverted().transform(pixel) for pixel in path_px]
        ax.plot([point[0] for point in path_data], [point[1] for point in path_data],
                color="#174A5B", linewidth=0.35, alpha=0.75, zorder=2)

    save(fig, output_dir, "02_factor_loci_manhattan")


def magma_gene_figure(genes, output_dir):
    records = []
    for row in genes:
        if row["magma_p"]:
            try:
                p = float(row["magma_p"])
            except ValueError:
                continue
            records.append((row["gene_symbol"], p, int(row["factor_locus"])))
    records.sort(key=lambda x: x[1])
    records = records[:20]
    labels = [f"{symbol} ({locus})" for symbol, p, locus in records]
    values = [-math.log10(p) for symbol, p, locus in records]

    fig, ax = plt.subplots(figsize=(8.6, 6.2))
    y = list(range(len(records)))
    colors = [COLORS["novel"] if value >= -math.log10(2.5e-6) else "#8A9198" for value in values]
    ax.barh(y, values, color=colors, height=0.62)
    ax.axvline(-math.log10(2.5e-6), color="#D62728", linestyle="--", linewidth=1.2, label="MAGMA P = 2.5 × 10⁻⁶")
    ax.set_yticks(y, labels)
    ax.invert_yaxis()
    ax.set_xlabel("−log₁₀(MAGMA P)")
    ax.set_title("Strongest MAGMA-supported mapped genes at novel loci")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="x", alpha=0.18)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, loc="lower right")
    fig.text(0.01, 0.01, "Labels are Gene symbol (novel factor locus number). Threshold shown for exploratory prioritization.", fontsize=8, color="#555555")
    save(fig, output_dir, "03_novel_locus_magma_genes")


def summary_count_figure(qc, output_dir):
    labels = ["GenomicSEM", "Dashti", "Austin-Zimmerman", "Portas"]
    loci = [93, 78, 25, 4]
    independent = [232, 377, 41, 8]
    fig, axes = plt.subplots(1, 2, figsize=(8.8, 4.0), sharey=True)
    axes[0].barh(labels, loci, color=[COLORS["GenomicSEM"], COLORS["Dashti"], COLORS["AustinZimmerman"], COLORS["Portas"]])
    axes[0].set_title("Genomic risk loci")
    axes[1].barh(labels, independent, color=[COLORS["GenomicSEM"], COLORS["Dashti"], COLORS["AustinZimmerman"], COLORS["Portas"]])
    axes[1].set_title("Independent significant SNPs")
    for ax in axes:
        ax.set_xlabel("Number")
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="x", alpha=0.18)
        ax.set_axisbelow(True)
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    for ax, values in zip(axes, (loci, independent)):
        for y, value in enumerate(values):
            ax.text(value + max(loci + independent)*0.012, y, str(value), va="center", fontweight="bold")
    fig.suptitle("FUMA association counts are not directly interchangeable", fontweight="bold")
    save(fig, output_dir, "04_fuma_locus_snp_counts")


def annotation_figure(annotation, output_dir):
    factor = [row for row in annotation if row["trait"] == "GenomicSEM"]
    factor.sort(key=lambda row: float(row["count"]), reverse=True)
    labels = [row["annotation_category"] for row in factor]
    counts = [int(row["count"]) for row in factor]
    fig, ax = plt.subplots(figsize=(8.4, 4.3))
    bars = ax.bar(labels, counts, color="#0072B2")
    ax.set_ylabel("Number of candidate SNP annotations")
    ax.set_title("GenomicSEM candidate SNP functional annotations")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=0.18)
    ax.set_axisbelow(True)
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    for bar, row in zip(bars, factor):
        ax.text(bar.get_x()+bar.get_width()/2, bar.get_height()+max(counts)*0.012, f"{100*int(row['count'])/sum(counts):.1f}%", ha="center", fontsize=8)
    save(fig, output_dir, "05_factor_annotation_counts")


def main():
    overlap = read_tsv("results/02_locus_overlap/source_overlap.tsv")
    genes = read_tsv("results/04_gene_prioritization/novel_locus_genes.tsv")
    qc = read_tsv("results/01_qc/fuma_qc.tsv")
    annotation = read_tsv("results/06_annotation_qc/annotation_summary.tsv")

    with open(resolve_latest_factor_fuma() / "GenomicRiskLoci.txt", encoding="utf-8") as handle:
        loci = list(csv.DictReader(handle, delimiter="\t"))
    output_dir = Path("reports/presentation_figures")
    overlap_figure(overlap, output_dir)
    factor_manhattan(loci, overlap, output_dir)
    magma_gene_figure(genes, output_dir)
    summary_count_figure(qc, output_dir)
    annotation_figure(annotation, output_dir)
    print(f"Created five figures in {output_dir}")


if __name__ == "__main__":
    main()
