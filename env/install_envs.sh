#!/usr/bin/env bash
# Install both envs under E: (/mnt/e) with micromamba.
# The WSL disk sits on a full C: drive, and conda's own unpacker fails on
# the /mnt/e 9p mount ("seeking backwards is not allowed").
set -euo pipefail
ROOT=/mnt/e/mobsuite_shortread_vs_longread_amr_benchmark
ENVS=/mnt/e/conda_envs_amrbench
M=$ENVS/bin/micromamba
chmod +x $M
export MAMBA_ROOT_PREFIX=$ENVS/mamba_root MAMBA_EXTRACT_THREADS=1 MAMBA_DOWNLOAD_THREADS=2
$M --version
for pair in tools:tools.yml py:analysis.yml; do
  name=${pair%%:*}; yml=${pair##*:}
  if [ ! -f $ENVS/$name/conda-meta/history ]; then
    $M create -y -p $ENVS/$name -f $ROOT/env/$yml
  fi
  $M env export -p $ENVS/$name --explicit > $ROOT/env/$name.lock.txt
done
# MOB-suite and AMRFinderPlus databases
$ENVS/tools/bin/mob_init
$ENVS/tools/bin/amrfinder -u
echo INSTALL_DONE
