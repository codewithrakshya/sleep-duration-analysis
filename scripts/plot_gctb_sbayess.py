#!/usr/bin/env python3
"""Plot genome-wide and regional SBayesS SNP posterior inclusion probabilities."""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np


TARGET_SNP = "rs6702421"
TARGET_CHROM = "1"
TARGET_POSITION = 197_559_324
REGION_HALF_WIDTH = 500_000
ALT_CHROM_COLORS = ("#315F7D", "#9CB2C2")
HIGHLIGHT_COLOR = "#C7473A"


def read_snp_results(path: Path) -> tuple[list[str], np.ndarray, np.ndarray, list[str]]:
    with path.open(encoding="utf-8") as handle:
        header = handle.readline().split()
        required = {"Name", "Chrom", "Position", "PIP"}
        missing = required.difference(header)
        if missing:
            raise ValueError(
                f"SNP results are missing columns: {', '.join(sorted(missing))}"
            )
        columns = {name: index for index, name in enumerate(header)}
        names: list[str] = []
        chromosomes: list[str] = []
        positions: list[int] = []
        pips: list[float] = []
        for line_number, line in enumerate(handle, start=2):
            fields = line.split()
            if not fields:
                continue
            try:
                names.append(fields[columns["Name"]])
                chromosomes.append(fields[columns["Chrom"]])
                positions.append(int(fields[columns["Position"]]))
                pips.append(float(fields[columns["PIP"]]))
            except (IndexError, ValueError) as error:
                raise ValueError(
                    f"Malformed SNP results row at line {line_number}"
                ) from error

    pip_values = np.asarray(pips, dtype=float)
    if not len(pip_values) or not np.isfinite(pip_values).all():
        raise ValueError("SNP results contain no PIPs or contain non-finite PIPs")
    if ((pip_values < 0) | (pip_values > 1)).any():
        raise ValueError("PIP values must be between 0 and 1")
    return (
        names,
        np.asarray(chromosomes, dtype=str),
        np.asarray(positions, dtype=np.int64),
        pip_values,
    )


def read_parameters(path: Path) -> dict[str, tuple[float, float]]:
    parameters: dict[str, tuple[float, float]] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        fields = line.split()
        if len(fields) >= 3 and fields[0] in {"hsq", "Pi", "S"}:
            parameters[fields[0]] = (float(fields[1]), float(fields[2]))
    missing = {"hsq", "Pi", "S"}.difference(parameters)
    if missing:
        raise ValueError(
            f"Parameter results are missing: {', '.join(sorted(missing))}"
        )
    return parameters


def read_genome_build(path: Path) -> str:
    if path.is_file():
        for line in path.read_text(encoding="utf-8").splitlines():
            match = re.match(r"^\s*build\s*:\s*([^#\s]+)", line)
            if match:
                return match.group(1)
    return "unverified"


def chromosome_sort_key(chromosome: str) -> tuple[int, int | str]:
    if chromosome.isdigit():
        return (0, int(chromosome))
    return (1, chromosome)


def make_figure(
    snp_results: Path,
    parameter_results: Path,
    config_path: Path,
    output_prefix: Path,
) -> None:
    names, chromosomes, positions, pips = read_snp_results(snp_results)
    parameters = read_parameters(parameter_results)
    genome_build = read_genome_build(config_path)
    pi_mean = parameters["Pi"][0]

    target_indices = [index for index, name in enumerate(names) if name == TARGET_SNP]
    if len(target_indices) != 1:
        raise ValueError(
            f"Expected exactly one {TARGET_SNP} row in {snp_results}; "
            f"found {len(target_indices)}"
        )
    target_index = target_indices[0]
    target_position = int(positions[target_index])
    target_pip = float(pips[target_index])
    if (
        chromosomes[target_index] != TARGET_CHROM
        or target_position != TARGET_POSITION
    ):
        raise ValueError(
            f"{TARGET_SNP} has {chromosomes[target_index]}:{target_position} "
            f"in the SNP results, expected {TARGET_CHROM}:{TARGET_POSITION}"
        )

    chromosome_order = sorted(set(chromosomes), key=chromosome_sort_key)
    offsets: dict[str, int] = {}
    chromosome_centers: list[float] = []
    cumulative_position = 0
    chromosome_maxima: dict[str, int] = {}
    for chromosome in chromosome_order:
        mask = chromosomes == chromosome
        chromosome_max = int(positions[mask].max())
        chromosome_maxima[chromosome] = chromosome_max
        offsets[chromosome] = cumulative_position
        chromosome_centers.append(
            (cumulative_position + chromosome_max / 2) / 1_000_000
        )
        cumulative_position += chromosome_max + 5_000_000

    genome_x = np.fromiter(
        (
            (offsets[chromosome] + position) / 1_000_000
            for chromosome, position in zip(chromosomes, positions)
        ),
        dtype=float,
        count=len(positions),
    )
    target_x = (offsets[TARGET_CHROM] + target_position) / 1_000_000

    fig = plt.figure(figsize=(12.5, 8.4), facecolor="white")
    grid = fig.add_gridspec(
        2,
        2,
        left=0.075,
        right=0.985,
        top=0.885,
        bottom=0.295,
        hspace=0.42,
        wspace=0.25,
        height_ratios=(1.08, 1),
    )
    genome_ax = fig.add_subplot(grid[0, :])
    distribution_ax = fig.add_subplot(grid[1, 0])
    regional_ax = fig.add_subplot(grid[1, 1])

    fig.suptitle(
        "SleepFactor SBayesS posterior inclusion probabilities",
        fontsize=16,
        fontweight="bold",
        y=0.97,
    )
    fig.text(
        0.5,
        0.925,
        f"{len(pips):,} SNPs  |  Genomic coordinates: {genome_build}",
        ha="center",
        fontsize=10,
        color="#4B5563",
    )

    for index, chromosome in enumerate(chromosome_order):
        mask = chromosomes == chromosome
        genome_ax.scatter(
            genome_x[mask],
            pips[mask],
            s=1.8,
            marker=".",
            color=ALT_CHROM_COLORS[index % 2],
            alpha=0.58,
            linewidths=0,
            rasterized=True,
        )
    genome_ax.scatter(
        target_x,
        target_pip,
        s=42,
        marker="*",
        color=HIGHLIGHT_COLOR,
        edgecolor="white",
        linewidth=0.5,
        zorder=5,
        label=f"{TARGET_SNP} (PIP={target_pip:.2f})",
    )
    genome_ax.annotate(
        f"{TARGET_SNP}\nPIP={target_pip:.2f}",
        xy=(target_x, target_pip),
        xytext=(8, 14),
        textcoords="offset points",
        fontsize=8,
        color=HIGHLIGHT_COLOR,
        arrowprops={"arrowstyle": "-", "color": HIGHLIGHT_COLOR, "lw": 0.8},
    )
    genome_ax.set_xticks(chromosome_centers, chromosome_order)
    for chromosome in chromosome_order[1:]:
        genome_ax.axvline(
            offsets[chromosome] / 1_000_000,
            color="#D9DEE3",
            linewidth=0.55,
            zorder=0,
        )
    genome_ax.set_xlim(0, cumulative_position / 1_000_000)
    genome_ax.set_ylim(-0.015, 1.02)
    genome_ax.set_ylabel("Posterior inclusion probability (PIP)")
    genome_ax.set_xlabel("Chromosome (cumulative position, Mb)")
    genome_ax.set_title("A  Genome-wide PIP", loc="left", fontweight="bold")
    genome_ax.grid(axis="y", color="#E5E7EB", linewidth=0.55)
    genome_ax.set_axisbelow(True)

    distribution_ax.hist(
        pips,
        bins=np.linspace(0, 1, 101),
        color="#66869B",
        edgecolor="white",
        linewidth=0.2,
    )
    distribution_ax.set_yscale("log")
    distribution_ax.axvline(
        pi_mean,
        color=HIGHLIGHT_COLOR,
        linestyle="--",
        linewidth=1.8,
    )
    distribution_ax.text(
        0.98,
        0.96,
        f"Pi mean = {pi_mean:.6f}\n"
        "model-estimated nonzero-effect proportion\n"
        "(not a PIP cutoff)",
        transform=distribution_ax.transAxes,
        ha="right",
        va="top",
        fontsize=8,
        color="#30343B",
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "white", "alpha": 0.9, "edgecolor": "#D1D5DB"},
    )
    distribution_ax.set_xlim(0, 1)
    distribution_ax.set_xlabel("PIP")
    distribution_ax.set_ylabel("Number of SNPs (log scale)")
    distribution_ax.set_title("B  Distribution of SNP PIPs", loc="left", fontweight="bold")
    distribution_ax.grid(axis="y", color="#E5E7EB", linewidth=0.55)
    distribution_ax.set_axisbelow(True)

    region_mask = (
        (chromosomes == TARGET_CHROM)
        & (positions >= TARGET_POSITION - REGION_HALF_WIDTH)
        & (positions <= TARGET_POSITION + REGION_HALF_WIDTH)
    )
    regional_x = positions[region_mask] / 1_000_000
    regional_pips = pips[region_mask]
    regional_ax.scatter(
        regional_x,
        regional_pips,
        s=15,
        color="#66869B",
        alpha=0.75,
        linewidths=0,
        rasterized=True,
    )
    regional_ax.scatter(
        target_position / 1_000_000,
        target_pip,
        s=78,
        marker="*",
        color=HIGHLIGHT_COLOR,
        edgecolor="white",
        linewidth=0.6,
        zorder=5,
    )
    regional_ax.annotate(
        f"{TARGET_SNP}\nPIP={target_pip:.2f}",
        xy=(target_position / 1_000_000, target_pip),
        xytext=(10, 10),
        textcoords="offset points",
        fontsize=8,
        color=HIGHLIGHT_COLOR,
        arrowprops={"arrowstyle": "-", "color": HIGHLIGHT_COLOR, "lw": 0.8},
    )
    regional_ax.set_xlim(
        (TARGET_POSITION - REGION_HALF_WIDTH) / 1_000_000,
        (TARGET_POSITION + REGION_HALF_WIDTH) / 1_000_000,
    )
    regional_ax.set_ylim(0, max(0.18, target_pip * 1.12))
    regional_ax.set_xlabel(f"Chromosome 1 position (Mb; {genome_build})")
    regional_ax.set_ylabel("PIP")
    regional_ax.set_title(
        "C  rs6702421 region (±500 kb)",
        loc="left",
        fontweight="bold",
    )
    regional_ax.grid(color="#E5E7EB", linewidth=0.55)
    regional_ax.set_axisbelow(True)

    axes = (genome_ax, distribution_ax, regional_ax)
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=8)
        ax.title.set_fontsize(11)

    hsq_mean, hsq_sd = parameters["hsq"]
    pi_mean, pi_sd = parameters["Pi"]
    s_mean, s_sd = parameters["S"]
    fig.text(
        0.5,
        0.22,
        "Posterior parameter estimates (mean; SD):  "
        f"hsq = {hsq_mean:.6f} (SD {hsq_sd:.6f})     "
        f"Pi = {pi_mean:.6f} (SD {pi_sd:.6f})     "
        f"S = {s_mean:.6f} (SD {s_sd:.6f})",
        ha="center",
        fontsize=9.5,
        fontweight="medium",
        color="#20252B",
    )
    fig.text(
        0.075,
        0.105,
        "Caption: Higher PIP indicates greater posterior support for a SNP having a nonzero effect under SBayesS. "
        "These are model-based estimates; this figure does not establish causality or colocalization with narcolepsy.",
        ha="left",
        va="center",
        fontsize=8.5,
        color="#374151",
        wrap=True,
    )
    fig.text(
        0.075,
        0.052,
        f"Positions are labeled {genome_build} according to config/analysis.yaml. "
        "rs6702421: chr1:197,559,324; regional window ±500 kb.",
        ha="left",
        va="center",
        fontsize=8,
        color="#6B7280",
    )

    output_prefix.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_prefix.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(
        output_prefix.with_suffix(".pdf"),
        bbox_inches="tight",
        metadata={"Title": "SleepFactor SBayesS posterior inclusion probabilities"},
    )
    plt.close(fig)
    print(
        f"Wrote {output_prefix.with_suffix('.png')} and "
        f"{output_prefix.with_suffix('.pdf')} "
        f"({len(pips):,} SNPs; {int(region_mask.sum()):,} regional SNPs; "
        f"{TARGET_SNP} PIP={target_pip:.8f})"
    )


def main() -> int:
    project_root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--snp-results",
        type=Path,
        default=project_root / "results/gctb/sleepfactor.snpRes",
    )
    parser.add_argument(
        "--parameter-results",
        type=Path,
        default=project_root / "results/gctb/sleepfactor.parRes",
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=project_root / "config/analysis.yaml",
    )
    parser.add_argument(
        "--output-prefix",
        type=Path,
        default=project_root / "results/gctb/sleepfactor_sbayess_pip",
    )
    args = parser.parse_args()
    make_figure(
        args.snp_results,
        args.parameter_results,
        args.config,
        args.output_prefix,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
