#!/usr/bin/env python3
"""Step 06: write README.md from results/ and run the pytest suite.

Every number in the README is read from a results table at render time;
tests/test_pipeline.py re-renders it and fails if README.md differs.
Also writes results/checksums.tsv (SHA-256 of every results table).

usage: python scripts/06_tests_and_readme.py [--no-tests]
"""
import argparse, hashlib, subprocess, sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
T = ROOT / "results" / "tables"


def kv(name):
    return pd.read_csv(T / name, sep="\t").set_index("metric").value


def pct(x):
    return f"{100 * float(x):.1f}%"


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
    n_pl = int(s["n_truth_plasmids"])
    correct = int(s.get("plasmid_outcome_correct_single_unit", 0))
    sp_line = ", ".join(f"{r.species} {int(r.isolates)}" for r in coh.itertuples())

    L = []
    L.append("# mobsuite_shortread_vs_longread_amr_benchmark\n")
    L.append(f"Short-read MOB-recon gets plasmid AMR wrong in ways raw contig F1 does not show. On {len(man)} real isolates "
             f"with closed long-read/hybrid truth, {pct(s['arg_compartmentalization_error_rate'])} of plasmid ARGs land on "
             f"chromosome or unbinned contigs and {pct(s['mdr_colocalization_breakup_rate'])} of multi-ARG plasmids are "
             f"broken up; a short-read-only triage model ranks which isolates need Nanopore.\n")
    L.append("## data\n")
    L.append(f"- {len(man)} isolates ({sp_line}), {n_pl} closed circular truth plasmids, pinned by SHA-256 in `data/manifest.tsv`")
    L.append("- truth: PlasEval Unicycler hybrids (Zenodo 10.5281/zenodo.13117709) and NCBI Complete Genomes of plASgraph2 BioSamples")
    L.append("- test input: Illumina-only Unicycler assemblies of the same isolates (PlasEval; fmfi-compbio/plasgraph2-datasets)\n")
    L.append("## reconstruction (tau = 0.80, exact 21-mer containment)\n")
    L.append(f"- correct single unit: {correct}/{n_pl} ({pct(correct / n_pl)})  `results/tables/summary.tsv`")
    for lv in ["<20kb", "20-100kb", ">100kb"]:
        if lv in sizes.index:
            L.append(f"- {lv}: {pct(sizes.loc[lv, 'frac_correct'])} correct of {int(sizes.loc[lv, 'n'])}  `results/tables/reconstruction_by_strata.tsv`")
    L.append("")
    L.append("## AMR risk distortion\n")
    L.append(f"- plasmid ARGs misassigned to chromosome/unbinned: {pct(s['arg_compartmentalization_error_rate'])} "
             f"of {int(s['n_truth_plasmid_args_detected_in_draft'])}  `results/tables/summary.tsv`")
    L.append(f"- chromosomal ARGs falsely put on a plasmid: {pct(s['chromosomal_arg_false_plasmid_rate'])}")
    L.append(f"- multi-ARG plasmids broken up: {pct(s['mdr_colocalization_breakup_rate'])} of {int(s['n_multi_arg_plasmids'])}")
    L.append(f"- mobility call discordant (recovered plasmids): {pct(s['mobility_discordance_rate'])} "
             f"of {int(s['n_plasmids_recovered_for_mobility'])}  `results/tables/mobility_concordance.tsv`\n")
    L.append("## triage model (isolate-, clone- and MOB-cluster-disjoint CV)\n")
    L.append(f"- {int(k['n_bins'])} predicted bins, {int(k['n_positive'])} broken or ARG-misattributed; best family: {best}")
    for fs in ["length_GC", "triage_only", "combined"]:
        L.append(f"- {fs}: AUROC {cv.loc[fs, 'auroc_mean']:.3f} ± {cv.loc[fs, 'auroc_sd']:.3f}, "
                 f"AUPRC {cv.loc[fs, 'auprc_mean']:.3f}  `results/tables/cv_summary.tsv`")
    L.append(f"- label-permutation null ({len(pd.read_csv(T / 'permutation_null.tsv', sep=chr(9)))} runs): "
             f"mean AUROC {float(k['null_auroc_mean']):.3f}, p = {float(k['permutation_p']):.3f}")
    L.append(f"- re-sequencing the top 25% highest-risk isolates recovers {pct(k['errors_recovered_top25pct_isolates'])} "
             f"of short-read plasmid-bin errors  `results/tables/triage_curve.tsv`")
    L.append("- leave-one-species-out: `results/tables/loso_species.tsv`; SHAP: `results/tables/shap_importance.tsv`\n")
    L.append("## run\n")
    L.append("```")
    L.append("bash env/install_envs.sh                      # tools + py envs on E: (micromamba)")
    L.append("python scripts/01_fetch_paired_cohort.py --mode full")
    L.append("python scripts/02_run_mobsuite_and_amr.py --manifest data/manifest.tsv")
    L.append("python scripts/03_score_amr_risk_distortion.py")
    L.append("python scripts/04_xai_nanopore_triage_model.py")
    L.append("python scripts/05_generate_figures_and_tables.py")
    L.append("python scripts/06_tests_and_readme.py")
    L.append("```\n")
    L.append("## figures\n")
    for f in sorted((ROOT / "results" / "figures").glob("fig*.png")):
        L.append(f"- `results/figures/{f.name}`")
    L.append("")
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
        sys.exit(subprocess.run([sys.executable, "-m", "pytest", "-q", str(ROOT / "tests")]).returncode)


if __name__ == "__main__":
    main()
