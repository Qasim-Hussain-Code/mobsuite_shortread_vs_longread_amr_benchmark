#!/bin/bash
# fetch MOB-suite and AMRFinderPlus databases onto E:
source /mnt/e/mobsuite_shortread_vs_longread_amr_benchmark/env/activate_userspace.sh
export PYTHONWARNINGS=ignore
mob_init 2>&1 | grep -v SyntaxWarning | tail -20
amrfinder -u 2>&1 | tail -10
amrfinder --database_version 2>&1 | tail -3
echo DB_INIT_DONE
