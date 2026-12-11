#!/usr/bin/env python3
"""Quantify independent- and lead-SNP density within FUMA genomic risk loci."""

import csv
import math
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from fuma_utils import resolve_latest_factor_fuma

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "figure.dpi": 150})
COLORS = {"factor": "#0072B2", "dashti": "#E69F00"}


def read(path):
    with open(path, encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def save(fig, directory, stem):
    fig.tight_layout()
    fig.savefig(directory / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(directory / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def main():
    base = Path("input/fuma")
    factor = resolve_latest_factor_fuma(base)
    dashti = base / "Dashti_SleepDuration_FEMA_job781259"
    if not dashti.exists():
        dashti = base / "Dashti_SleepDuration_FUMA_job781259"

    datasets = {}
    for label, directory in (("SleepFactor", factor), ("Dashti", dashti)):
        loci = read(directory / "GenomicRiskLoci.txt")
        independent = read(directory / "IndSigSNPs.txt")
        leads = read(directory / "leadSNPs.txt")
        datasets[label] = {"loci": loci, "independent": independent, "leads": leads}

        ind_by_locus = Counter(row["GenomicLocus"] for row in independent)
        lead_by_locus = Counter(row["GenomicLocus"] for row in leads)
        summary_rows = []
        for locus in loci:
            locus_id = locus["GenomicLocus"]
            summary_rows.append({
                "trait": label,
                "factor_locus": locus_id,
                "chr": locus["chr"],
                "start": locus["start"],
                "end": locus["end"],
                "lead_snp": locus["uniqID"],
                "independent_snps_in_ind_sig_table": ind_by_locus[locus_id],
                "independent_snps_reported_by_risk_locus": locus["nIndSigSNPs"],
                "lead_snps_in_lead_table": lead_by_locus[locus_id],
                "lead_snps_reported_by_risk_locus": locus["nLeadSNPs"],
            })
        directory_out = Path("results/08_snp_density")
        directory_out.mkdir(parents=True, exist_ok=True)
        with open(directory_out / f"{label.lower()}_locus_snp_density.tsv", "w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=summary_rows[0].keys(), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(summary_rows)

    metrics = [
        ("Genomic risk loci", len(datasets["SleepFactor"]["loci"]), len(datasets["Dashti"]["loci"])),
        ("Independent significant SNPs", len(datasets["SleepFactor"]["independent"]), len(datasets["Dashti"]["independent"])),
        ("Lead SNPs", len(datasets["SleepFactor"]["leads"]), len(datasets["Dashti"]["leads"])),
    ]
    output_dir = Path("reports/presentation_figures")
    output_dir.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(8.8, 4.5))
    y = range(len(metrics))
    height = 0.34
    ax.barh([i - height/2 for i in y], [x[1] for x in metrics], height, label="SleepFactor", color=COLORS["factor"])
    ax.barh([i + height/2 for i in y], [x[2] for x in metrics], height, label="Dashti", color=COLORS["dashti"])
    ax.set_yticks(list(y), [x[0] for x in metrics])
    ax.invert_yaxis()
    ax.set_xlabel("Count")
    ax.set_title("FUMA locus and SNP-count hierarchy")
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="x", alpha=0.18)
    ax.set_axisbelow(True)
    ax.legend(frameon=False)
    for i, (_, factor_count, dashti_count) in enumerate(metrics):
        ax.text(factor_count + max(x[2] for x in metrics)*0.012, i-height/2, str(factor_count), va="center", fontweight="bold")
        ax.text(dashti_count + max(x[2] for x in metrics)*0.012, i+height/2, str(dashti_count), va="center", fontweight="bold")
    save(fig, output_dir, "06_fuma_hierarchy_counts")

    ratios_factor = [len(datasets["SleepFactor"]["independent"])/len(datasets["SleepFactor"]["loci"]), len(datasets["SleepFactor"]["leads"])/len(datasets["SleepFactor"]["loci"])]
    ratios_dashti = [len(datasets["Dashti"]["independent"])/len(datasets["Dashti"]["loci"]), len(datasets["Dashti"]["leads"])/len(datasets["Dashti"]["loci"])]
    fig, ax = plt.subplots(figsize=(8.2, 4.6))
    categories = ["Independent SNPs / locus", "Lead SNPs / locus"]
    x = range(len(categories))
    ax.bar([v - 0.18 for v in x], ratios_factor, 0.36, label="SleepFactor", color=COLORS["factor"])
    ax.bar([v + 0.18 for v in x], ratios_dashti, 0.36, label="Dashti", color=COLORS["dashti"])
    ax.set_xticks(list(x), categories)
    ax.set_ylabel("SNPs per genomic risk locus")
    ax.set_title("Dashti associations are more concentrated within loci")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=0.18)
    ax.set_axisbelow(True)
    for xi, value in zip([v-0.18 for v in x], ratios_factor): ax.text(xi, value+0.08, f"{value:.2f}", ha="center", fontweight="bold")
    for xi, value in zip([v+0.18 for v in x], ratios_dashti): ax.text(xi, value+0.08, f"{value:.2f}", ha="center", fontweight="bold")
    ax.legend(frameon=False)
    save(fig, output_dir, "07_snp_density_ratios")

    fig, ax = plt.subplots(figsize=(10.5, 5.2))
    factor_values = list(Counter(row["GenomicLocus"] for row in datasets["SleepFactor"]["independent"]).values())
    dashti_values = list(Counter(row["GenomicLocus"] for row in datasets["Dashti"]["independent"]).values())
    max_count = max(factor_values + dashti_values)
    bins = range(0, max_count + 2)
    ax.hist([factor_values, dashti_values], bins=bins, label=["SleepFactor", "Dashti"], color=[COLORS["factor"], COLORS["dashti"]], alpha=0.78)
    ax.set_xlim(0, max_count + 1)
    ax.set_xlabel("Independent significant SNPs per genomic risk locus")
    ax.set_ylabel("Number of genomic risk loci")
    ax.set_title("Distribution of independent significant SNPs within loci")
    ax.xaxis.set_major_locator(MaxNLocator(nbins=12, integer=True))
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=0.18)
    ax.set_axisbelow(True)
    ax.legend(frameon=False)
    save(fig, output_dir, "08_independent_snp_density_distribution")

    print("Created FUMA hierarchy figures and locus-density tables")


if __name__ == "__main__":
    main()
