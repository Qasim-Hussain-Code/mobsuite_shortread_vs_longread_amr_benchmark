#!/bin/bash
# run step 03, start it again if it dies
# it saves each isolate as it goes
# usage: bash env/run_03_with_retries.sh [manifest] [outdir]
MAN=${1:-data/manifest.tsv}; OUT=${2:-results/tables}
for i in $(seq 1 20); do
  echo "=== attempt $i $(date +%T)"
  python scripts/03_score_amr_risk_distortion.py --manifest $MAN --outdir $OUT && { echo ALL_DONE; exit 0; }
  sleep 10
done
exit 1
