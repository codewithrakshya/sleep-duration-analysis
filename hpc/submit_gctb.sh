#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 ]]; then
  echo "Usage: $0 <sleepfactor|dashti|austin_short|portas>" >&2
  exit 2
fi

case "$1" in
  sleepfactor|dashti|austin_short|portas) ;;
  *)
    echo "Unknown trait: $1" >&2
    echo "Choose one of: sleepfactor, dashti, austin_short, portas" >&2
    exit 2
    ;;
esac

project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$project_root"

if ! command -v qsub >/dev/null 2>&1; then
  echo "qsub is not available; run this on a Wynton login or development node." >&2
  exit 1
fi

: "${GCTB_LDM:?Set GCTB_LDM to the prefix ending in .ldm.sparse}"
export GWAS_SUMSTATS_DIR="${GWAS_SUMSTATS_DIR:-$project_root/input/gwas_summary_statistics}"

if [[ ! -f "${GCTB_LDM}.info" || ! -f "${GCTB_LDM}.bin" ]]; then
  echo "Could not find sparse LD matrix files: ${GCTB_LDM}.info and ${GCTB_LDM}.bin" >&2
  exit 1
fi
if [[ ! -d "$GWAS_SUMSTATS_DIR" ]]; then
  echo "Could not find GWAS summary-statistics directory: $GWAS_SUMSTATS_DIR" >&2
  exit 1
fi
case "$1" in
  sleepfactor) source_file=SleepFactor_LocusBlend.b37.tsv.gz ;;
  dashti) source_file=Dashti2019slepdur.chrall.CPRA_b37.tsv.gz ;;
  austin_short) source_file=AustinZimmerman2023_ShortSleep.b37.chrall.tsv.gz ;;
  portas) source_file=PortasL2026_SleepDuration.b37.chrall.tsv.gz ;;
esac
if [[ ! -f "$GWAS_SUMSTATS_DIR/$source_file" ]]; then
  echo "Could not find GWAS summary-statistics file: $GWAS_SUMSTATS_DIR/$source_file" >&2
  exit 1
fi

mkdir -p results/gctb
exec qsub -cwd -V hpc/gctb_trait.sh "$1"
