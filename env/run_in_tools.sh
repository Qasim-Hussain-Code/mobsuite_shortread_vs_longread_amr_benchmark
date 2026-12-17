#!/bin/bash
# run a command with the E: tools on PATH
# usage: wsl.exe bash env/run_in_tools.sh python3 scripts/02_run_mobsuite_and_amr.py
source /mnt/e/mobsuite_shortread_vs_longread_amr_benchmark/env/activate_userspace.sh
export PYTHONWARNINGS=ignore
cd /mnt/e/mobsuite_shortread_vs_longread_amr_benchmark || exit 1
exec "$@"
