#!/usr/bin/env python3
# step 06: write the readme and run the tests
# every number comes from a table
# usage: python scripts/06_tests_and_readme.py [--no-tests]
import argparse, hashlib, subprocess, sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
T = ROOT / "results" / "tables"


def kv(name):
    return pd.read_csv(T / name, sep="\t").set_index("metric").value


def pct(x):
    return f"{100 * float(x):.1f} per cent"


def rate(s, stem):
    # the rate with its interval, from summary.tsv
    hits, n = int(s[f"{stem}_hits"]), int(s[f"{stem}_n"])
    return (f"{pct(hits / n)} ({hits} of {n}, 95 per cent interval "
            f"{100 * float(s[f'{stem}_rate_lo95']):.1f} to {100 * float(s[f'{stem}_rate_hi95']):.1f})")


SPECIES_LABEL = {"Ecoli": "E. coli", "Kpneumoniae": "K. pneumoniae", "Senterica": "S. enterica",
                 "Abaumannii": "A. baumannii", "Efaecium": "E. faecium"}


def render_readme():
    s = kv("summary.tsv")
    k = kv("model_key_numbers.tsv")
    man = pd.read_csv(ROOT / "data" / "manifest.tsv", sep="\t")
    coh = pd.read_csv(T / "cohort_summary.tsv", sep="\t")
    cvs = pd.read_csv(T / "cv_summary.tsv", sep="\t")
    st = pd.read_csv(T / "reconstruction_by_strata.tsv", sep="\t")
    best = k["best_model"]
    cv = cvs[cvs.model == best].set_index("feature_set")
    sizes = st[st.stratum == "size_class"].set_index("level")
    loso = pd.read_csv(T / "loso_species.tsv", sep="\t")
    loso = loso[(loso.feature_set == "combined") & (loso.model == best)]
    refdb = st[st.stratum == "reference_db"].set_index("level")
    sp_line = ", ".join(f"{int(r.isolates)} {SPECIES_LABEL.get(r.species, r.species)}"
                        for r in coh.sort_values("isolates", ascending=False).itertuples())
    n_src = man.source.value_counts()

    def auroc(fs):
        return (f"{cv.loc[fs, 'auroc_mean']:.3f} (95 per cent interval "
                f"{cv.loc[fs, 'auroc_lo95']:.3f} to {cv.loc[fs, 'auroc_hi95']:.3f})")

    L = []
    L.append("# MOB-suite short read against long read AMR benchmark\n")
    L.append("A benchmark that asks how far the plasmid picture from a short read assembly differs from the "
             "closed genome of the same isolate, and what that does to the AMR risk read off it. It runs "
             "MOB-recon, MOB-typer and AMRFinderPlus on both assemblies of "
             f"{len(man)} public isolates, and trains a model that flags the plasmid bins worth sequencing again.\n")

    L.append("## Overview\n")
    L.append("The pipeline:")
    L.append("- downloads a closed genome and a short read assembly of the same isolate, and pins every file by SHA-256")
    L.append("- runs MOB-typer and AMRFinderPlus on the closed genome, MOB-recon on the draft")
    L.append("- matches every predicted bin to the closed plasmids on exact 21-mer containment")
    L.append("- follows each AMR gene from the closed genome to where the draft puts it")
    L.append("- trains three model families on short read features, with isolate, clone and cluster disjoint folds")
    L.append("- draws the figures and writes this README from the tables\n")

    L.append("## Result\n")
    L.append(f"MOB-recon rebuilds {rate(s, 'correct_single_unit')} of the closed plasmids as one correct bin. "
             f"Size barely moves that share, from "
             f"{pct(sizes.frac_correct.min())} to {pct(sizes.frac_correct.max())} across the three size classes. "
             f"What changes is how it fails. "
             f"{int(sizes.loc['<20kb', 'missed'])} of the {int(sizes.loc['<20kb', 'n'])} plasmids under 20 kb are "
             f"missed outright. None of the {int(sizes.loc['>100kb', 'n'])} over 100 kb are missed, but "
             f"{int(sizes.loc['>100kb', 'split']) + int(sizes.loc['>100kb', 'partial'])} come back split or "
             f"part of a bin.\n")
    L.append(f"The AMR picture moves with it. {rate(s, 'arg_compartmentalization_error')} of plasmid AMR genes "
             f"land on a chromosomal or unbinned contig. The other direction is worse: "
             f"{rate(s, 'chromosomal_arg_false_plasmid')} of chromosomal AMR genes are put in a plasmid bin. "
             f"Of the plasmids carrying two or more AMR genes, {rate(s, 'mdr_colocalization_breakup')} have those "
             f"genes broken apart. The mobility call differs for {rate(s, 'mobility_discordance')} of the plasmids "
             f"a draft recovers.\n")
    L.append(f"A plasmid the reference database already knows is easier. Of the "
             f"{int(refdb.loc['in MOB-suite DB', 'n'])} plasmids within a mash distance of 0.001 of a MOB-suite "
             f"entry, {pct(refdb.loc['in MOB-suite DB', 'frac_correct'])} come out correct, against "
             f"{pct(refdb.loc['not in DB', 'frac_correct'])} of the {int(refdb.loc['not in DB', 'n'])} that are "
             f"not. A benchmark on known plasmids reads better than the method is.\n")
    cur = pd.read_csv(T / "triage_curve.tsv", sep="\t")
    at25 = {r: g.loc[(g.frac_isolates_resequenced - 0.25).abs().idxmin(), "frac_errors_recovered"]
            for r, g in cur.groupby("ranking")}
    L.append(f"The triage model separates the bins that went wrong. {int(k['n_bins'])} bins went into it, "
             f"{int(k['n_positive'])} of them broken or carrying a misplaced gene. The short read features reach "
             f"an AUROC of {auroc('triage_only')}, bin length and GC alone {auroc('length_GC')}. "
             f"Shuffling the labels "
             f"{len(pd.read_csv(T / 'permutation_null.tsv', sep=chr(9)))} times gives "
             f"{float(k['null_auroc_mean']):.3f} on average (p = {float(k['permutation_p']):.3f}). With a whole "
             f"species held out it runs from "
             f"{loso.auroc.min():.2f} on {SPECIES_LABEL.get(loso.loc[loso.auroc.idxmin(), 'held_out_species'])} to "
             f"{loso.auroc.max():.2f} on {SPECIES_LABEL.get(loso.loc[loso.auroc.idxmax(), 'held_out_species'])}.\n")
    L.append(f"Ranking whole isolates is a different question, and there the features add nothing. Sequencing the "
             f"quarter the model ranks highest recovers {pct(at25['random_forest:combined'])} of the broken bins, "
             f"bin length and GC alone {pct(at25['random_forest:length_GC'])}, a random order "
             f"{pct(at25['random'])}. The gain is in picking the bin, not the isolate.\n")
    L.append("![What MOB-recon does to the closed plasmids, by size, AMR carriage, taxon and reference database]"
             "(results/figures/fig2_reconstruction_strata.png)\n")
    L.append("Every number above is a row in `results/tables/`, and `results/checksums.tsv` pins each table.\n")

    L.append("## Data\n")
    L.append("| dataset | what is used | source |")
    L.append("| --- | --- | --- |")
    L.append(f"| PlasEval | {int(n_src.get('PlasEval', 0))} E. coli, the hybrid assembly as truth and the Unicycler "
             "short read assembly as the draft | Zenodo 10.5281/zenodo.13117709 |")
    L.append(f"| plASgraph2 | {int(n_src.get('plASgraph2', 0))} isolates, the Unicycler short read graph as the draft "
             "| github.com/fmfi-compbio/plasgraph2-datasets |")
    L.append("| NCBI | the closed genome of each plASgraph2 BioSample | NCBI Datasets, assembly level Complete Genome |")
    L.append("")
    rej = pd.read_csv(ROOT / "data" / "manifest_rejected.tsv", sep="\t")
    L.append(f"The cohort is {len(man)} isolates ({sp_line}). Every replicon of a closed genome has to be circular "
             f"and its chromosome at least 1 Mb, which left out {len(rej)} further isolates, with their reason in "
             f"`data/manifest_rejected.tsv`. Every file is pinned by SHA-256 in `data/manifest.tsv`. The plASgraph2 "
             f"drafts and their NCBI closed genomes are the same BioSample, not the same assembly run.\n")

    L.append("## Directory structure\n")
    L.append("```text")
    L.append("mobsuite_shortread_vs_longread_amr_benchmark/")
    L.append("  scripts/     the steps 01 to 06 and the gate 0 check")
    L.append("  env/         the tool install, the database setup and the retry wrappers")
    L.append("  data/        the manifests, the assemblies are not tracked")
    L.append("  results/     the tables behind every number, the figures and the checksums")
    L.append("  tests/       the checks on the tables and the folds")
    L.append("  work/        not tracked, the tool output per isolate")
    L.append("```\n")

    L.append("## Requirements\n")
    L.append("- WSL2 or Linux for the tools, and python 3.11 or newer for the analysis")
    L.append("- MOB-suite 3.1.9, AMRFinderPlus 4.0.23, BLAST 2.16, minimap2 2.28 and mash 2.3, versions in "
             "`env/tool_versions.txt`")
    L.append("- about 3.3 GB of free disk for the two databases, 2.5 GB for the downloads and the assemblies, "
             "and 3.4 GB for the tool output of this cohort")
    L.append("- internet for the install and the download, 537 MB of databases and 1.1 GB of assemblies\n")

    L.append("## Usage\n")
    L.append("```bash")
    L.append("git clone https://github.com/Qasim-Hussain-Code/mobsuite_shortread_vs_longread_amr_benchmark.git")
    L.append("cd mobsuite_shortread_vs_longread_amr_benchmark")
    L.append("wsl.exe bash env/install_userspace.sh")
    L.append("python scripts/01_fetch_paired_cohort.py --mode full")
    L.append("bash env/run_02_with_retries.sh data/manifest.tsv 2 6")
    L.append("bash env/run_03_with_retries.sh")
    L.append("python scripts/04_xai_nanopore_triage_model.py")
    L.append("python scripts/05_generate_figures_and_tables.py")
    L.append("python scripts/06_tests_and_readme.py")
    L.append("```\n")
    L.append("- the tools go under `/mnt/e/conda_envs_amrbench/userspace` as plain files, no conda and no sudo")
    L.append("- step 02 took 11 h of running time on our laptop (WSL2 with 6 GB of memory, 2 isolates at a "
             "time), step 03 about 1 h 20 min, and the rest minutes")
    L.append("- steps 02 and 03 pick up where they stopped, so a run that dies costs one isolate")
    L.append("- `--mode pilot` fetches 20 isolates over the five species, a quick first look")
    L.append("- every script prints its options with `--help`\n")

    L.append("## Output\n")
    L.append("| folder | what is in it |")
    L.append("| --- | --- |")
    L.append("| `results/tables/` | the outcome of every plasmid and bin, where every AMR gene went, the folds, "
             "the model scores and the audits |")
    L.append("| `results/figures/` | the six figures |")
    L.append("| `results/gate0/` | the pilot tables and its cross validation check |")
    L.append("| `results/checksums.tsv` | the SHA-256 of every table |")
    L.append("")

    L.append("## Limitations\n")
    L.append(f"- the truth comes from two sources, {int(n_src.get('PlasEval', 0))} of the {len(man)} pairs a "
             f"hybrid assembly and the rest an NCBI closed genome of the same BioSample")
    L.append(f"- {int(s['n_truth_plasmids_in_refdb'])} of the {int(s['n_truth_plasmids'])} closed plasmids are "
             f"already in the MOB-suite reference database, which flatters the method, and the numbers above are "
             f"also given split on that")
    L.append("- containment is computed on exact 21-mers, the quantity mash screen estimates, not the estimate")
    L.append(f"- the cohort is {sp_line}, so the non-Enterobacteriaceae numbers rest on few isolates")
    L.append("- this measures what MOB-recon does to one short read assembler on this cohort, it does not show "
             "what a plasmid does in a patient\n")

    L.append("## Citation\n")
    L.append("- Robertson J, Nash JHE. MOB-suite: software tools for clustering, reconstruction and typing of "
             "plasmids from draft assemblies. Microbial Genomics 2018;4(8):e000206. doi:10.1099/mgen.0.000206")
    L.append("- Robertson J, Bessonov K, Schonfeld J, Nash JHE. Universal whole-sequence-based plasmid typing and "
             "its utility to prediction of host range and epidemiological surveillance. Microbial Genomics "
             "2020;6(10):mgen000435. doi:10.1099/mgen.0.000435")
    L.append("- Feldgarden M, et al. AMRFinderPlus and the Reference Gene Catalog facilitate examination of the "
             "genomic links among antimicrobial resistance, stress response, and virulence. Scientific Reports "
             "2021;11:12728. doi:10.1038/s41598-021-91456-0")
    L.append("- Li H. Minimap2: pairwise alignment for nucleotide sequences. Bioinformatics 2018;34(18):3094-3100. "
             "doi:10.1093/bioinformatics/bty191")
    L.append("- Ondov BD, et al. Mash: fast genome and metagenome distance estimation using MinHash. Genome Biology "
             "2016;17:132. doi:10.1186/s13059-016-0997-x")
    L.append("- Wick RR, Judd LM, Gorrie CL, Holt KE. Unicycler: resolving bacterial genome assemblies from short "
             "and long sequencing reads. PLOS Computational Biology 2017;13(6):e1005595. "
             "doi:10.1371/journal.pcbi.1005595")
    L.append("- Mane A, Sanderson H, White AP, Zaheer R, Beiko RG, Chauve C. PlasEval: a framework for comparing "
             "and evaluating plasmid detection tools. BMC Bioinformatics 2024. doi:10.1186/s12859-024-05941-0")
    L.append("- Sielemann J, Sielemann K, Brejova B, Vinar T, Chauve C. plASgraph2: using graph neural networks to "
             "detect plasmid contigs from an assembly graph. Frontiers in Microbiology 2023;14:1267695. "
             "doi:10.3389/fmicb.2023.1267695")
    L.append("- Lundberg SM, Lee SI. A unified approach to interpreting model predictions. Advances in Neural "
             "Information Processing Systems 2017;30:4765-4774. arXiv:1705.07874\n")

    L.append("## Licence\n")
    L.append("The code is under the MIT licence, see `license`. The PlasEval assemblies are CC BY 4.0, the "
             "plASgraph2 datasets are MIT, and the NCBI genomes are public domain. The licence of every tool is "
             "with the tool, and the versions we used are in `env/tool_versions.txt`.")
    return "\n".join(L) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-tests", action="store_true")
    a = ap.parse_args()
    (ROOT / "README.md").write_text(render_readme(), encoding="utf-8", newline="\n")
    rows = [(p.relative_to(ROOT).as_posix(), hashlib.sha256(p.read_bytes()).hexdigest())
            for p in sorted(T.glob("*.tsv"))]
    pd.DataFrame(rows, columns=["file", "sha256"]).to_csv(ROOT / "results" / "checksums.tsv", sep="\t", index=False,
                                                          lineterminator="\n")
    if not a.no_tests:
        # keep pytest off C:, it is full here
        tmp = ROOT / "work" / "pytest_tmp"
        sys.exit(subprocess.run([sys.executable, "-m", "pytest", "-q", str(ROOT / "tests"),
                                 "--basetemp", str(tmp)]).returncode)


if __name__ == "__main__":
    main()
