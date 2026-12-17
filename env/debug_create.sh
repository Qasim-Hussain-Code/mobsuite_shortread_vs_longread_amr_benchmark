#!/usr/bin/env bash
export MAMBA_ROOT_PREFIX=/mnt/e/conda_envs_amrbench/mamba_root
M=/mnt/e/conda_envs_amrbench/bin/micromamba
$M create -y --dry-run -p /mnt/e/conda_envs_amrbench/tools -f /mnt/e/mobsuite_shortread_vs_longread_amr_benchmark/env/tools.yml 2>&1 | tail -20
echo "rc=${PIPESTATUS[0]}"
