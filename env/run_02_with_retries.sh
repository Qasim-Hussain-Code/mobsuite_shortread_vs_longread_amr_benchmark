#!/bin/bash
# run step 02, start it again if it dies
# the WSL machine goes down when C: fills up
# step 02 picks up where it stopped
# usage: bash env/run_02_with_retries.sh [manifest] [jobs] [threads]
MAN=${1:-data/manifest.tsv}; JOBS=${2:-2}; THREADS=${3:-6}
for i in $(seq 1 15); do
  echo "=== attempt $i $(date +%T)"
  MSYS_NO_PATHCONV=1 wsl.exe bash /mnt/e/mobsuite_shortread_vs_longread_amr_benchmark/env/run_in_tools.sh \
    python3 scripts/02_run_mobsuite_and_amr.py --manifest $MAN --jobs $JOBS --threads $THREADS 2>&1 | grep -v Warning
  [ ${PIPESTATUS[0]} -eq 0 ] && n=$(python -c "import csv,sys,os;r=list(csv.DictReader(open('$MAN'),delimiter='\t'));print(sum(not os.path.exists(f'work/{x[\"isolate\"]}/draft/.map.done') for x in r))") && [ "$n" = 0 ] && { echo ALL_DONE; exit 0; }
  sleep 20
done
exit 1
