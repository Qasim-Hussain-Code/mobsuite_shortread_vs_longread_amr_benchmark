# build the taxonomy database mob-suite needs
# sqlite over the WSL mount is slow
# this takes around an hour
# usage: PYTHONPATH=E:/conda_envs_amrbench/winpylib python env/build_taxa_sqlite.py
from ete3 import NCBITaxa

DB = "E:/conda_envs_amrbench/userspace/pylib/mob_suite/databases/taxa.sqlite"
n = NCBITaxa(dbfile=DB, taxdump_file="E:/conda_envs_amrbench/downloads/taxdump.tar.gz")
print(n.get_taxid_translator([562, 573, 28901]))
