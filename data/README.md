# data

Only the manifests are tracked by git. The assemblies and the downloads are not, they come back with
`python scripts/01_fetch_paired_cohort.py --mode full`.

| file or folder | what is in it |
| --- | --- |
| `manifest.tsv` | one row per isolate, with the source, the counts and the SHA-256 of both assemblies |
| `manifest_rejected.tsv` | the isolates left out, and why |
| `manifest_pilot.tsv` | the 20 isolate pilot, the first of the same order |
| `raw/` | the files as downloaded, the PlasEval archive, the plASgraph2 graphs and the NCBI genomes |
| `truth/` | one closed genome per isolate, the header says chromosome or plasmid and that it is circular |
| `draft/` | the Illumina only assembly of the same isolate |

The hashes in the manifest are of the files in `truth/` and `draft/`, so a fetch that gives a different
file is caught by `tests/test_pipeline.py`.
