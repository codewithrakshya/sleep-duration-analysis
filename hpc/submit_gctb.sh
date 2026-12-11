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
: "${GCTB_REF_FREQ:?Set GCTB_REF_FREQ to the matching PLINK .frq file}"
export YUESLEEP_ROOT="${YUESLEEP_ROOT:-$project_root/..}"

if [[ ! -f "${GCTB_LDM}.info" || ! -f "${GCTB_LDM}.bin" ]]; then
  echo "Could not find sparse LD matrix files: ${GCTB_LDM}.info and ${GCTB_LDM}.bin" >&2
  exit 1
fi
if [[ ! -f "$GCTB_REF_FREQ" ]]; then
  echo "Could not find reference allele-frequency file: $GCTB_REF_FREQ" >&2
  exit 1
fi
if [[ ! -d "$YUESLEEP_ROOT" ]]; then
  echo "Could not find YueSleep data directory: $YUESLEEP_ROOT" >&2
  exit 1
fi

mkdir -p results/gctb
exec qsub -cwd -V hpc/gctb_trait.sh "$1"
