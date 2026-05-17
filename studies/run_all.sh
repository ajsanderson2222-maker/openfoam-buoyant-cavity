#!/bin/bash
# Run all four turbulence model cases sequentially.
# Each case logs to log.foamRun_<model> and samples to postProcessing_<model>/

set -e
source /opt/openfoam13/etc/bashrc

MODELS="kOmegaSST kEpsilon RNGkEpsilon LRR"
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"

for MODEL in $MODELS; do
    echo "========================================"
    echo "  Running: $MODEL"
    echo "========================================"
    cd "$SCRIPT_DIR/$MODEL"

    blockMesh > log.blockMesh_${MODEL} 2>&1

    foamRun > log.foamRun_${MODEL} 2>&1

    foamPostProcess -latestTime -func sample > log.sample_${MODEL} 2>&1

    # copy sample output tagged by model name into shared results dir
    LATEST=$(ls postProcessing/sample/ | sort -n | tail -1)
    DEST="$SCRIPT_DIR/results_${MODEL}"
    mkdir -p "$DEST"
    cp postProcessing/sample/$LATEST/*.xy "$DEST"/

    echo "  Done — profiles in $DEST"
    cd "$SCRIPT_DIR"
done

echo "All models complete."
