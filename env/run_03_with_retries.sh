#!/bin/bash
# step 03 in a retry loop; it caches each isolate, so a kill costs one isolate
MAN=${1:-data/manifest.tsv}; OUT=${2:-results/tables}
for i in $(seq 1 20); do
  echo "=== attempt $i $(date +%T)"
  python scripts/03_score_amr_risk_distortion.py --manifest $MAN --outdir $OUT && { echo ALL_DONE; exit 0; }
  sleep 10
done
exit 1
