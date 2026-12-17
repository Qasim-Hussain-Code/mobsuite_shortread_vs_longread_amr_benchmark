#!/usr/bin/env bash
# print the version of every tool we use
# usage: wsl.exe bash env/check_tools.sh > env/tool_versions.txt
source /mnt/e/mobsuite_shortread_vs_longread_amr_benchmark/env/activate_userspace.sh
export PYTHONWARNINGS=ignore

# one line per tool
for t in mob_recon mob_typer minimap2 mash python3; do
  p=$(command -v $t) || { echo "$t MISSING"; continue; }
  echo "$t $($t --version < /dev/null 2>&1 | head -1) $p"
done
for t in blastn makeblastdb; do
  p=$(command -v $t) || { echo "$t MISSING"; continue; }
  echo "$t $($t -version < /dev/null 2>&1 | head -1 | sed 's/^.*: //') $p"
done
echo "amrfinder $($U/amrfinder/amrfinder --version < /dev/null 2>&1 | head -1) $U/bin/amrfinder"

# and the two databases
echo "amrfinder_db $(cat $U/amrfinder/data/2025-07-16.1/version.txt 2>/dev/null)"
echo "mobsuite_db $(head -1 $U/pylib/mob_suite/databases/status.txt 2>/dev/null)"
