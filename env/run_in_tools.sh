#!/bin/bash
# run a command with the E: user-space tools on PATH, from the repo root
source /mnt/e/mobsuite_shortread_vs_longread_amr_benchmark/env/activate_userspace.sh
export PYTHONWARNINGS=ignore
cd /mnt/e/mobsuite_shortread_vs_longread_amr_benchmark
exec "$@"
