#!/usr/bin/env bash
# Gate 0 tool check: prints the path and version of each tool, or MISSING.
source ~/miniconda3/etc/profile.d/conda.sh 2>/dev/null
echo "conda envs:"; conda env list
for env in base $(conda env list | awk 'NR>2 && $1!~"#" {print $1}'); do
  conda activate "$env" 2>/dev/null || continue
  echo "== env: $env"
  for t in mob_recon mob_typer amrfinder abricate blastn minimap2 mash makeblastdb; do
    p=$(command -v $t) && echo "  $t: $p" || echo "  $t: MISSING"
  done
done
