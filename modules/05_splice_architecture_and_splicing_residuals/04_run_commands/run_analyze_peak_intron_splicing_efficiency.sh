#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
EVIDENCE="${EVIDENCE:-/media/desk16/iy2151/Analysis/data/RNA-seq/intron_splicing_evidence_v1/All_species_peak_intron_splicing_evidence.tsv}"
OUTDIR="${OUTDIR:-/media/desk16/iy2151/Analysis/data/RNA-seq/intron_splicing_efficiency_pilot_v1}"

mkdir -p "$OUTDIR"

python3 "$SCRIPT_DIR/analyze_peak_intron_splicing_efficiency.py" \
  --evidence "$EVIDENCE" \
  --outdir "$OUTDIR" \
  --prefix All_species_peak_splicing_pilot \
  --thresholds 5,10,20 \
  --bootstrap 10000 \
  --seed 20260906

echo "Results: $OUTDIR"
