"""Build MOB-suite's ete3 taxa.sqlite with Windows Python.

SQLite inserts over the WSL /mnt/e mount crawl and get cut off, so this
step runs natively on Windows. ete3 3.1.3 source + legacy-cgi sit in
E:/conda_envs_amrbench/winpylib (pip --target, no system install).
run: PYTHONPATH=E:/conda_envs_amrbench/winpylib python env/build_taxa_sqlite.py
"""
from ete3 import NCBITaxa

DB = "E:/conda_envs_amrbench/userspace/pylib/mob_suite/databases/taxa.sqlite"
n = NCBITaxa(dbfile=DB, taxdump_file="E:/conda_envs_amrbench/downloads/taxdump.tar.gz")
print(n.get_taxid_translator([562, 573, 28901]))
