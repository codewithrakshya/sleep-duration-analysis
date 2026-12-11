#!/usr/bin/env bash
#$ -S /bin/bash
#$ -cwd
#$ -j y
#$ -pe smp 1
#$ -l mem_free=32G
#$ -l h_rt=48:00:00

set -euo pipefail

trait=${1:?Usage: qsub hpc/gctb_trait.sh <trait>}
project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$project_root"

yuesleep_root="${YUESLEEP_ROOT:-$project_root/..}"
gctb_bin="${GCTB_BIN:-gctb}"
output_dir="$project_root/results/gctb"
sumstats="$output_dir/${trait}.ma"

: "${GCTB_LDM:?Set GCTB_LDM to the prefix ending in .ldm.sparse}"
: "${GCTB_REF_FREQ:?Set GCTB_REF_FREQ to the matching PLINK .frq file}"

if [[ "$gctb_bin" == */* ]]; then
  [[ -x "$gctb_bin" ]] || { echo "GCTB executable not found: $gctb_bin" >&2; exit 1; }
else
  command -v "$gctb_bin" >/dev/null 2>&1 || {
    echo "GCTB executable '$gctb_bin' is not on PATH; set GCTB_BIN." >&2
    exit 1
  }
fi

python3 hpc/prepare_gctb_sumstats.py "$trait" \
  --yuesleep-root "$yuesleep_root" \
  --output "$sumstats" \
  --reference-freq "$GCTB_REF_FREQ"

mkdir -p "$output_dir"
"$gctb_bin" \
  --sbayes S \
  --ldm "$GCTB_LDM" \
  --gwas-summary "$sumstats" \
  --out "$output_dir/$trait"
