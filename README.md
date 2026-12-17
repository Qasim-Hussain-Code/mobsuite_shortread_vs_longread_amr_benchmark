# MOB-suite short read against long read AMR benchmark

A benchmark that asks how far the plasmid picture from a short read assembly differs from the closed genome of the same isolate, and what that does to the AMR risk read off it. It runs MOB-recon, MOB-typer and AMRFinderPlus on both assemblies of 134 public isolates, and trains a model that flags the plasmid bins worth sequencing again.

## Overview

The pipeline:
- downloads a closed genome and a short read assembly of the same isolate, and pins every file by SHA-256
- runs MOB-typer and AMRFinderPlus on the closed genome, MOB-recon on the draft
- matches every predicted bin to the closed plasmids on exact 21-mer containment
- follows each AMR gene from the closed genome to where the draft puts it
- trains three model families on short read features, with isolate, clone and cluster disjoint folds
- draws the figures and writes this README from the tables

## Result

MOB-recon rebuilds 67.2 per cent (256 of 381, 95 per cent interval 62.3 to 71.7) of the closed plasmids as one correct bin. Size barely moves that share, from 65.3 per cent to 71.3 per cent across the three size classes. What changes is how it fails. 47 of the 176 plasmids under 20 kb are missed outright. None of the 111 over 100 kb are missed, but 31 come back split or part of a bin.

The AMR picture moves with it. 10.1 per cent (51 of 504, 95 per cent interval 7.8 to 13.1) of plasmid AMR genes land on a chromosomal or unbinned contig. The other direction is worse: 40.4 per cent (126 of 312, 95 per cent interval 35.1 to 45.9) of chromosomal AMR genes are put in a plasmid bin. Of the plasmids carrying two or more AMR genes, 52.1 per cent (38 of 73, 95 per cent interval 40.8 to 63.1) have those genes broken apart. The mobility call differs for 5.4 per cent (18 of 331, 95 per cent interval 3.5 to 8.4) of the plasmids a draft recovers.

A plasmid the reference database already knows is easier. Of the 150 plasmids within a mash distance of 0.001 of a MOB-suite entry, 79.3 per cent come out correct, against 59.3 per cent of the 231 that are not. A benchmark on known plasmids reads better than the method is.

The triage model separates the bins that went wrong. 431 bins went into it, 200 of them broken or carrying a misplaced gene. The short read features reach an AUROC of 0.842 (95 per cent interval 0.840 to 0.846), bin length and GC alone 0.705 (95 per cent interval 0.669 to 0.727). Shuffling the labels 100 times gives 0.494 on average (p = 0.010). With a whole species held out it runs from 0.69 on E. faecium to 0.87 on A. baumannii.

Ranking whole isolates is a different question, and there the features add nothing. Sequencing the quarter the model ranks highest recovers 43.5 per cent of the broken bins, bin length and GC alone 45.0 per cent, a random order 29.5 per cent. The gain is in picking the bin, not the isolate.

![What MOB-recon does to the closed plasmids, by size, AMR carriage, taxon and reference database](results/figures/fig2_reconstruction_strata.png)

Every number above is a row in `results/tables/`, and `results/checksums.tsv` pins each table.

## Data

| dataset | what is used | source |
| --- | --- | --- |
| PlasEval | 51 E. coli, the hybrid assembly as truth and the Unicycler short read assembly as the draft | Zenodo 10.5281/zenodo.13117709 |
| plASgraph2 | 83 isolates, the Unicycler short read graph as the draft | github.com/fmfi-compbio/plasgraph2-datasets |
| NCBI | the closed genome of each plASgraph2 BioSample | NCBI Datasets, assembly level Complete Genome |

The cohort is 134 isolates (67 E. coli, 29 S. enterica, 29 K. pneumoniae, 7 A. baumannii, 2 E. faecium). Every replicon of a closed genome has to be circular and its chromosome at least 1 Mb, which left out 23 further isolates, with their reason in `data/manifest_rejected.tsv`. Every file is pinned by SHA-256 in `data/manifest.tsv`. The plASgraph2 drafts and their NCBI closed genomes are the same BioSample, not the same assembly run.

## Directory structure

```text
mobsuite_shortread_vs_longread_amr_benchmark/
  scripts/     the steps 01 to 06 and the gate 0 check
  env/         the tool install, the database setup and the retry wrappers
  data/        the manifests, the assemblies are not tracked
  results/     the tables behind every number, the figures and the checksums
  tests/       the checks on the tables and the folds
  work/        not tracked, the tool output per isolate
```

## Requirements

- WSL2 or Linux for the tools, and python 3.11 or newer for the analysis
- MOB-suite 3.1.9, AMRFinderPlus 4.0.23, BLAST 2.16, minimap2 2.28 and mash 2.3, versions in `env/tool_versions.txt`
- about 3.3 GB of free disk for the two databases, 2.5 GB for the downloads and the assemblies, and 3.4 GB for the tool output of this cohort
- internet for the install and the download, 537 MB of databases and 1.1 GB of assemblies

## Usage

```bash
git clone https://github.com/Qasim-Hussain-Code/mobsuite_shortread_vs_longread_amr_benchmark.git
cd mobsuite_shortread_vs_longread_amr_benchmark
wsl.exe bash env/install_userspace.sh
python scripts/01_fetch_paired_cohort.py --mode full
bash env/run_02_with_retries.sh data/manifest.tsv 2 6
bash env/run_03_with_retries.sh
python scripts/04_xai_nanopore_triage_model.py
python scripts/05_generate_figures_and_tables.py
python scripts/06_tests_and_readme.py
```

- the tools go under `/mnt/e/conda_envs_amrbench/userspace` as plain files, no conda and no sudo
- step 02 took 11 h of running time on our laptop (WSL2 with 6 GB of memory, 2 isolates at a time), step 03 about 1 h 20 min, and the rest minutes
- steps 02 and 03 pick up where they stopped, so a run that dies costs one isolate
- `--mode pilot` fetches 20 isolates over the five species, a quick first look
- every script prints its options with `--help`

## Output

| folder | what is in it |
| --- | --- |
| `results/tables/` | the outcome of every plasmid and bin, where every AMR gene went, the folds, the model scores and the audits |
| `results/figures/` | the six figures |
| `results/gate0/` | the pilot tables and its cross validation check |
| `results/checksums.tsv` | the SHA-256 of every table |

## Limitations

- the truth comes from two sources, 51 of the 134 pairs a hybrid assembly and the rest an NCBI closed genome of the same BioSample
- 150 of the 381 closed plasmids are already in the MOB-suite reference database, which flatters the method, and the numbers above are also given split on that
- containment is computed on exact 21-mers, the quantity mash screen estimates, not the estimate
- the cohort is 67 E. coli, 29 S. enterica, 29 K. pneumoniae, 7 A. baumannii, 2 E. faecium, so the non-Enterobacteriaceae numbers rest on few isolates
- this measures what MOB-recon does to one short read assembler on this cohort, it does not show what a plasmid does in a patient

## Citation

- Robertson J, Nash JHE. MOB-suite: software tools for clustering, reconstruction and typing of plasmids from draft assemblies. Microbial Genomics 2018;4(8):e000206. doi:10.1099/mgen.0.000206
- Robertson J, Bessonov K, Schonfeld J, Nash JHE. Universal whole-sequence-based plasmid typing and its utility to prediction of host range and epidemiological surveillance. Microbial Genomics 2020;6(10):mgen000435. doi:10.1099/mgen.0.000435
- Feldgarden M, et al. AMRFinderPlus and the Reference Gene Catalog facilitate examination of the genomic links among antimicrobial resistance, stress response, and virulence. Scientific Reports 2021;11:12728. doi:10.1038/s41598-021-91456-0
- Li H. Minimap2: pairwise alignment for nucleotide sequences. Bioinformatics 2018;34(18):3094-3100. doi:10.1093/bioinformatics/bty191
- Ondov BD, et al. Mash: fast genome and metagenome distance estimation using MinHash. Genome Biology 2016;17:132. doi:10.1186/s13059-016-0997-x
- Wick RR, Judd LM, Gorrie CL, Holt KE. Unicycler: resolving bacterial genome assemblies from short and long sequencing reads. PLOS Computational Biology 2017;13(6):e1005595. doi:10.1371/journal.pcbi.1005595
- Mane A, Sanderson H, White AP, Zaheer R, Beiko RG, Chauve C. PlasEval: a framework for comparing and evaluating plasmid detection tools. BMC Bioinformatics 2024. doi:10.1186/s12859-024-05941-0
- Sielemann J, Sielemann K, Brejova B, Vinar T, Chauve C. plASgraph2: using graph neural networks to detect plasmid contigs from an assembly graph. Frontiers in Microbiology 2023;14:1267695. doi:10.3389/fmicb.2023.1267695
- Lundberg SM, Lee SI. A unified approach to interpreting model predictions. Advances in Neural Information Processing Systems 2017;30:4765-4774. arXiv:1705.07874

## Licence

The code is under the MIT licence, see `license`. The PlasEval assemblies are CC BY 4.0, the plASgraph2 datasets are MIT, and the NCBI genomes are public domain. The licence of every tool is with the tool, and the versions we used are in `env/tool_versions.txt`.
