#!/usr/bin/env bash
#SBATCH --job-name=pdbmi
#SBATCH --output=pdbmi-%j.out
#SBATCH --error=pdbmi-%j.err
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G

set -Eeuo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$SCRIPT_DIR/.." && pwd)}"
PROJECT_DIR="$(cd "$PROJECT_DIR" && pwd)"

SIF="${PDBMI_SIF:-${PROJECT_DIR}/hpc/build/pdbmi-audit.sif}"
STRUCTURE="${PDBMI_STRUCTURE:-${PROJECT_DIR}/tests/fixtures/tiny_test.pdb}"
CHAIN="${PDBMI_CHAIN:-A}"
MUTATION="${PDBMI_MUTATION:-A50V}"
STABILITY="${PDBMI_STABILITY:-none}"
CONSERVATION="${PDBMI_CONSERVATION:-none}"
DATA_DIR="${PDBMI_DATA_DIR:-${PROJECT_DIR}/hpc/results}"

echo "========== PDB MUTANT IMPACT VISUALIZER =========="
echo "Project:       $PROJECT_DIR"
echo "SIF:           $SIF"
echo "Structure:     $STRUCTURE"
echo "Chain:         $CHAIN"
echo "Mutation:      $MUTATION"
echo "Stability:     $STABILITY"
echo "Conservation:  $CONSERVATION"
echo "Job ID:        ${SLURM_JOB_ID:-local}"

command -v apptainer >/dev/null 2>&1 || {
    echo "ERROR: Apptainer is not installed or not on PATH."
    exit 1
}

[[ -f "$SIF" ]] || {
    echo "ERROR: SIF image not found: $SIF"
    exit 1
}

[[ -f "$STRUCTURE" ]] || {
    echo "ERROR: Structure file not found: $STRUCTURE"
    exit 1
}

case "$STABILITY" in
    none|dynamut2|foldx) ;;
    *) echo "ERROR: Invalid PDBMI_STABILITY value."; exit 2 ;;
esac

case "$CONSERVATION" in
    none|ebi) ;;
    *) echo "ERROR: Invalid PDBMI_CONSERVATION value."; exit 2 ;;
esac

SIF="$(realpath "$SIF")"
STRUCTURE="$(realpath "$STRUCTURE")"

mkdir -p "$DATA_DIR"
DATA_DIR="$(cd "$DATA_DIR" && pwd)"
mkdir -p "$DATA_DIR/cache"

OUTPUT="${DATA_DIR}/${MUTATION}_${SLURM_JOB_ID:-local}.json"
STRUCTURE_DIR="$(dirname "$STRUCTURE")"

path_is_within() {
    case "$1/" in
        "$2/"*) return 0 ;;
        *) return 1 ;;
    esac
}

BIND_ARGS=()

# Mount external input structures read-only.
if ! path_is_within "$STRUCTURE_DIR" "$PROJECT_DIR" &&
   ! path_is_within "$STRUCTURE_DIR" "$DATA_DIR"; then
    BIND_ARGS+=(--bind "${STRUCTURE_DIR}:${STRUCTURE_DIR}:ro")
fi

# Bind the data directory if it is outside the project directory.
if ! path_is_within "$DATA_DIR" "$PROJECT_DIR"; then
    BIND_ARGS+=(--bind "${DATA_DIR}:${DATA_DIR}")
fi

# Make the project directory available inside the container.
BIND_ARGS+=(--bind "${PROJECT_DIR}:${PROJECT_DIR}")

echo ""
echo "========== RUN PIPELINE INSIDE APPTAINER =========="

apptainer exec \
    "${BIND_ARGS[@]}" \
    --pwd "$PROJECT_DIR" \
    "$SIF" \
    pdbmi run \
        --structure "$STRUCTURE" \
        --chain "$CHAIN" \
        --mutation "$MUTATION" \
        --stability "$STABILITY" \
        --conservation "$CONSERVATION" \
        --data-dir "$DATA_DIR/cache" \
        --output "$OUTPUT" \
        --strict

echo ""
echo "========== VALIDATE GENERATED REPORT =========="

apptainer exec \
    --bind "${DATA_DIR}:${DATA_DIR}" \
    "$SIF" \
    pdbmi validate "$OUTPUT"

echo ""
echo "Report saved to: $OUTPUT"
