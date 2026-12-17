# shellcheck shell=bash
# source this inside WSL to get the tools
U=/mnt/e/conda_envs_amrbench/userspace
export PYTHONPATH=$U/pylib
export PATH=$U/bin:$U/amrfinder:$U/pylib/bin:$PATH
