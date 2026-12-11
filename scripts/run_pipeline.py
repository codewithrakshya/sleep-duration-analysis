#!/usr/bin/env python3
"""Run the local FUMA pipeline and archive dated outputs by factor job."""

import datetime as dt
import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
REPORTS = ROOT / "reports"
WORKBOOK = ROOT / "FUMA_Supplementary_Tables_BlackWhite.xlsx"


def latest_factor_dir():
    import sys
    sys.path.insert(0, str(ROOT / "scripts"))
    from fuma_utils import resolve_latest_factor_fuma
    return resolve_latest_factor_fuma(ROOT / "input/fuma")


def archive_outputs(directory: Path) -> Path:
    destination = ROOT / "results_archive" / dt.date.today().isoformat() / directory.name
    destination.mkdir(parents=True, exist_ok=True)
    if RESULTS.exists():
        shutil.copytree(RESULTS, destination / "results", dirs_exist_ok=True)
    if REPORTS.exists():
        shutil.copytree(REPORTS, destination / "reports", dirs_exist_ok=True)
    if WORKBOOK.exists():
        shutil.copy2(WORKBOOK, destination / WORKBOOK.name)
    return destination


def run(command: list[str]) -> None:
    subprocess.run(command, cwd=ROOT, check=True)


def main() -> None:
    factor_dir = latest_factor_dir()
    print(f"Running factor job: {factor_dir.name}")
    commands = [
        ["python3", "scripts/01_qc_fuma.py", "--config", "config/analysis.yaml", "--output", "results/01_qc/fuma_qc.tsv"],
        ["python3", "scripts/02_compare_loci.py", "--config", "config/analysis.yaml", "--output", "results/02_locus_overlap/source_overlap.tsv"],
        ["python3", "scripts/03_catalog_overlap.py", "--config", "config/analysis.yaml", "--output", "results/03_catalog_overlap/catalog_overlap.tsv"],
        ["python3", "scripts/04_prioritize_genes.py", "--config", "config/analysis.yaml", "--output", "results/04_gene_prioritization/novel_locus_genes.tsv"],
        ["python3", "scripts/05_summarize_fuma.py", "--config", "config/analysis.yaml", "--output", "results/05_functional_summary/fuma_functional_summary.tsv"],
        ["python3", "scripts/06_annotation_qc.py", "--config", "config/analysis.yaml", "--output", "results/06_annotation_qc/annotation_summary.tsv"],
        ["python3", "scripts/07_join_results.py", "--config", "config/analysis.yaml", "--output", "results/07_final/novel_loci_and_genes.tsv"],
        ["python3", "scripts/08_make_figures.py"],
        ["python3", "scripts/09_make_snp_density_figures.py"],
        ["python3", "scripts/10_build_supplementary_workbook.py"],
    ]
    for command in commands:
        run(command)
    destination = ROOT / "results_archive" / dt.date.today().isoformat() / factor_dir.name
    destination.mkdir(parents=True, exist_ok=True)
    shutil.copytree(RESULTS, destination / "results", dirs_exist_ok=True)
    shutil.copytree(REPORTS, destination / "reports", dirs_exist_ok=True)
    if WORKBOOK.exists():
        shutil.copy2(WORKBOOK, destination / WORKBOOK.name)
    print(f"Archived dated outputs in {destination}")


if __name__ == "__main__":
    main()
