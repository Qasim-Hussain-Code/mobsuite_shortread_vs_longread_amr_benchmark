#!/bin/bash
# same steps as mob_init 3.1.9, from archives already downloaded
# (mob_init's single long download keeps dropping on this line)
set -euo pipefail
source /mnt/e/mobsuite_shortread_vs_longread_amr_benchmark/env/activate_userspace.sh
DL=/mnt/e/conda_envs_amrbench/downloads
DB=$U/pylib/mob_suite/databases
mkdir -p $DB && cd $DB
rm -f .lock

# unpack data.tar.gz, then the .gz files inside it
if [ ! -f ncbi_plasmid_full_seqs.fas ]; then
  tar -xzf $DL/mobsuite_data.tar.gz -C $DB
  [ -d data ] && cp data/* . && rm -rf data
  rm -f data.tar.gz ._data  # partial leftovers from a failed mob_init
  for g in *.gz; do [ -e "$g" ] && gunzip -f "$g"; done
fi

# blast and mash databases
makeblastdb -in repetitive.dna.fas -dbtype nucl > /dev/null
makeblastdb -in ncbi_plasmid_full_seqs.fas -parse_seqids -dbtype nucl > /dev/null
mash sketch -p 8 -i -o ncbi_plasmid_full_seqs.fas.msh -k 21 -s 1000 ncbi_plasmid_full_seqs.fas > /dev/null 2>&1

# ete3 taxonomy: run env/build_taxa_sqlite.py with Windows python (sqlite over /mnt/e is too slow)
[ -s taxa.sqlite ] || { echo "build taxa.sqlite first: env/build_taxa_sqlite.py"; exit 1; }
echo "Download date: $(date +%F) (offline init from Zenodo 10304948 data.tar.gz)" > status.txt
ls -la $DB | head -50
echo MOB_INIT_OFFLINE_DONE
