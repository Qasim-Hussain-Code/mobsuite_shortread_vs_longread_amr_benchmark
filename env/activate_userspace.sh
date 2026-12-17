# source this inside WSL to put the E: tools on PATH
U=/mnt/e/conda_envs_amrbench/userspace
export PYTHONPATH=$U/pylib
export PATH=$U/bin:$U/amrfinder:$U/pylib/bin:$PATH
