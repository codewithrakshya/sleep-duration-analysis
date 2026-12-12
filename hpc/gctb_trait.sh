#!/usr/bin/env bash
#$ -S /bin/bash
#$ -cwd
#$ -j y
#$ -pe smp 1
#$ -l mem_free=32G
#$ -l h_rt=48:00:00

set -euo pipefail

trait=${1:?Usage: qsub hpc/gctb_trait.sh <trait>}
project_root="${SGE_O_WORKDIR:-$PWD}"
if [[ ! -f "$project_root/hpc/prepare_gctb_sumstats.py" ]]; then
  echo "Could not locate project files from SGE working directory: $project_root" >&2
  exit 1
fi
cd "$project_root"

gwas_dir="${GWAS_SUMSTATS_DIR:-$project_root/input/gwas_summary_statistics}"
gctb_bin="${GCTB_BIN:-gctb}"
output_dir="$project_root/results/gctb"
sumstats="$output_dir/${trait}.ma"

: "${GCTB_LDM:?Set GCTB_LDM to the prefix ending in .ldm.sparse}"
[[ -f "${GCTB_LDM}.info" && -f "${GCTB_LDM}.bin" ]] || {
  echo "Could not find sparse LD matrix files: ${GCTB_LDM}.info and ${GCTB_LDM}.bin" >&2
  exit 1
}

if [[ "$gctb_bin" == */* ]]; then
  [[ -x "$gctb_bin" ]] || { echo "GCTB executable not found: $gctb_bin" >&2; exit 1; }
else
  command -v "$gctb_bin" >/dev/null 2>&1 || {
    echo "GCTB executable '$gctb_bin' is not on PATH; set GCTB_BIN." >&2
    exit 1
  }
fi

python3 hpc/prepare_gctb_sumstats.py "$trait" \
  --gwas-dir "$gwas_dir" \
  --output "$sumstats" \
  --ldm-info "${GCTB_LDM}.info"

mkdir -p "$output_dir"
"$gctb_bin" \
  --sbayes S \
  --ldm "$GCTB_LDM" \
  --gwas-summary "$sumstats" \
  --out "$output_dir/$trait"
