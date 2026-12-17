#!/usr/bin/env python3
"""Step 05: six 300-DPI figures and the summary tables behind them.

Every figure is drawn from a TSV in results/tables/ (written here or by
steps 03-04), so each number in a figure can be checked in a table.

  fig1_cohort.png                 cohort_summary.tsv
  fig2_reconstruction_strata.png  reconstruction_by_strata.tsv
  fig3_arg_mdr.png                arg_localization_summary.tsv, mdr_breakup_by_strata.tsv
  fig4_mobility.png               mobility_concordance.tsv
  fig5_controlomics.png           cv_summary.tsv, loso_species.tsv, permutation_null.tsv
  fig6_shap_triage.png            shap_importance.tsv, triage_curve.tsv
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
# validated categorical palette (dataviz reference, light mode), fixed order
C = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
OUTCOMES = ["correct_single_unit", "split", "merge", "hybrid", "partial", "missed"]
SIZE_ORDER = ["<20kb", "20-100kb", ">100kb"]
SPECIES_LABEL = {"Ecoli": "E. coli", "Kpneumoniae": "K. pneumoniae", "Senterica": "S. enterica",
                 "Abaumannii": "A. baumannii", "Efaecium": "E. faecium"}
FEAT_SETS = ["length_GC", "triage_only", "combined"]
MODELS = ["logreg_l2", "hist_gbm", "random_forest"]

plt.rcParams.update({"font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
                     "legend.frameon": False, "savefig.dpi": 300, "font.family": "DejaVu Sans"})


def tsv(df, path):
    df.to_csv(path, sep="\t", index=False, float_format="%.4f", lineterminator="\n")


def stacked(ax, table, cats, title):
    """100% stacked horizontal bars, n per bar written at the right."""
    left = np.zeros(len(table))
    tot = table[cats].sum(axis=1).to_numpy()
    for i, c in enumerate(cats):
        v = table[c].to_numpy() / np.where(tot == 0, 1, tot)
        ax.barh(table.index.astype(str), v, left=left, color=C[i], edgecolor="white", linewidth=1, label=c, height=0.7)
        left += v
    for y, n in enumerate(tot):
        ax.text(1.01, y, f"n={int(n)}", va="center", fontsize=7, color=INK2)
    ax.set_xlim(0, 1)
    ax.set_title(title, loc="left", fontsize=8.5, color=INK)
    ax.grid(axis="y", visible=False)
    ax.invert_yaxis()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", default=str(ROOT / "data" / "manifest.tsv"))
    ap.add_argument("--tables", default=str(ROOT / "results" / "tables"))
    ap.add_argument("--figures", default=str(ROOT / "results" / "figures"))
    a = ap.parse_args()
    T, F = Path(a.tables), Path(a.figures)
    F.mkdir(parents=True, exist_ok=True)
    man = pd.read_csv(a.manifest, sep="\t")
    plas = pd.read_csv(T / "plasmid_outcomes.tsv", sep="\t")
    args = pd.read_csv(T / "arg_localization.tsv", sep="\t")
    mdr = pd.read_csv(T / "mdr_colocalization.tsv", sep="\t")
    bins = pd.read_csv(T / "bin_outcomes.tsv", sep="\t")

    # ---- Fig 1 cohort
    coh = man.groupby("species").agg(isolates=("isolate", "size"), truth_plasmids=("n_truth_plasmids", "sum")).reset_index()
    sz = pd.crosstab(plas.species, plas.size_class).reindex(columns=SIZE_ORDER, fill_value=0)
    coh = coh.merge(sz.reset_index(), on="species", how="left").fillna(0)
    coh = coh.merge(bins.groupby("species").size().rename("predicted_bins").reset_index(), on="species", how="left").fillna(0)
    coh = coh.merge(args.groupby("species").size().rename("truth_args").reset_index(), on="species", how="left").fillna(0)
    tsv(coh, T / "cohort_summary.tsv")
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.6), gridspec_kw=dict(width_ratios=[1, 1.4]))
    lab = coh.species.map(SPECIES_LABEL)
    ax[0].barh(lab, coh.isolates, color=C[0], height=0.6)
    for y, v in enumerate(coh.isolates):
        ax[0].text(v + 0.5, y, str(int(v)), va="center", fontsize=7, color=INK)
    ax[0].set_xlabel("isolates")
    ax[0].invert_yaxis()
    ax[0].grid(axis="y", visible=False)
    ax[0].set_title("a  Paired isolates", loc="left", fontsize=8.5)
    left = np.zeros(len(coh))
    for i, s in enumerate(SIZE_ORDER):
        ax[1].barh(lab, coh[s], left=left, color=C[i], edgecolor="white", linewidth=1, height=0.6, label=s)
        left += coh[s].to_numpy()
    ax[1].invert_yaxis()
    ax[1].set_yticklabels([])
    ax[1].grid(axis="y", visible=False)
    ax[1].set_xlabel("closed truth plasmids")
    ax[1].legend(title="plasmid size", fontsize=7, title_fontsize=7, loc="lower right")
    ax[1].set_title("b  Truth plasmids by size", loc="left", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(F / "fig1_cohort.png")
    plt.close(fig)

    # ---- Fig 2 reconstruction outcome by stratum
    strata = []
    plas["reference_db"] = plas.truth_in_refdb.map({1: "in MOB-suite DB", 0: "not in DB"})
    for col, order in [("size_class", SIZE_ORDER), ("arg_status", ["ARG+", "ARG-"]),
                       ("taxon_group", ["Enterobacteriaceae", "non_Enterobacteriaceae"]),
                       ("reference_db", ["in MOB-suite DB", "not in DB"])]:
        t = pd.crosstab(plas[col], plas.outcome).reindex(index=[o for o in order if o in set(plas[col])],
                                                         columns=OUTCOMES, fill_value=0)
        t.index.name = "level"
        t = t.reset_index()
        t.insert(0, "stratum", col)
        strata.append(t)
    st = pd.concat(strata, ignore_index=True)
    st["n"] = st[OUTCOMES].sum(axis=1)
    st["frac_correct"] = st.correct_single_unit / st.n
    tsv(st, T / "reconstruction_by_strata.tsv")
    fig, ax = plt.subplots(4, 1, figsize=(7.2, 5.6), gridspec_kw=dict(height_ratios=[3, 2, 2, 2]))
    for i, (s, title) in enumerate([("size_class", "a  Plasmid size"), ("arg_status", "b  ARG carriage"),
                                    ("taxon_group", "c  Taxon"), ("reference_db", "d  Truth plasmid in reference DB")]):
        stacked(ax[i], st[st.stratum == s].set_index("level"), OUTCOMES, title)
    ax[-1].set_xlabel("share of closed truth plasmids")
    ax[0].legend(ncol=6, fontsize=6.5, loc="lower left", bbox_to_anchor=(0, 1.18))
    fig.tight_layout()
    fig.savefig(F / "fig2_reconstruction_strata.png")
    plt.close(fig)

    # ---- Fig 3 ARG compartmentalisation + MDR breakup
    det = args[args.status != "not_detected_in_draft"]
    asum = pd.crosstab(det.truth_compartment, det.status)
    asum = asum.reset_index()
    tsv(asum, T / "arg_localization_summary.tsv")
    mrow = []
    if len(mdr):
        m = mdr.merge(plas[["isolate", "plasmid", "size_class"]], on=["isolate", "plasmid"])
        for col in ["species", "size_class"]:
            for lv, g in m.groupby(col):
                mrow.append(dict(stratum=col, level=lv, n_multi_arg_plasmids=len(g), n_breakup=int(g.breakup.sum()),
                                 breakup_rate=g.breakup.mean()))
        mrow.append(dict(stratum="all", level="all", n_multi_arg_plasmids=len(m), n_breakup=int(m.breakup.sum()),
                         breakup_rate=m.breakup.mean()))
    mb = pd.DataFrame(mrow)
    tsv(mb, T / "mdr_breakup_by_strata.tsv")
    ch = det[det.truth_compartment == "chromosome"].copy()
    ch["to_plasmid"] = (ch.status == "chromosomal_arg_to_plasmid").astype(int)
    cs = ch.groupby("species").to_plasmid.agg(n_chromosomal_args="size", n_to_plasmid_bin="sum").reset_index()
    cs["rate"] = cs.n_to_plasmid_bin / cs.n_chromosomal_args
    tsv(cs, T / "chromosomal_arg_to_plasmid_by_species.tsv")
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.8), gridspec_kw=dict(width_ratios=[1.1, 1, 1]))
    pl = det[det.truth_compartment == "plasmid"].status.value_counts()
    order = ["correct_plasmid", "plasmid_arg_to_chromosome", "plasmid_arg_to_unbinned"]
    vals = [pl.get(o, 0) for o in order]
    ax[0].bar(["plasmid\nbin", "chromo-\nsome", "un-\nbinned"], vals, color=[C[0], C[1], C[3]], width=0.6)
    for x, v in enumerate(vals):
        ax[0].text(x, v, f"{v}\n({v / max(sum(vals), 1):.0%})", ha="center", va="bottom", fontsize=7)
    ax[0].set_ylabel("ARGs on closed truth plasmids")
    ax[0].set_title("a  Plasmid ARGs, draft placement", loc="left", fontsize=8.5)
    ax[0].grid(axis="x", visible=False)
    ax[0].margins(y=0.2)
    ax[1].barh(cs.species.map(SPECIES_LABEL), cs.rate, color=C[1], height=0.6)
    for y, (r, n, k) in enumerate(zip(cs.rate, cs.n_chromosomal_args, cs.n_to_plasmid_bin)):
        ax[1].text(r + 0.01, y, f"{k}/{n}", va="center", fontsize=7)
    ax[1].set_xlim(0, 1.15)
    ax[1].invert_yaxis()
    ax[1].grid(axis="y", visible=False)
    ax[1].set_xlabel("chromosomal ARGs put in a plasmid bin")
    ax[1].set_title("b  Chromosome to plasmid", loc="left", fontsize=8.5)
    if len(mb):
        sp = mb[mb.stratum == "species"]
        ax[2].barh(sp.level.map(SPECIES_LABEL), sp.breakup_rate, color=C[1], height=0.6)
        for y, (r, n, k) in enumerate(zip(sp.breakup_rate, sp.n_multi_arg_plasmids, sp.n_breakup)):
            ax[2].text(r + 0.01, y, f"{k}/{n}", va="center", fontsize=7)
        ax[2].set_xlim(0, 1.15)
        ax[2].invert_yaxis()
        ax[2].grid(axis="y", visible=False)
    ax[2].set_xlabel("multi-ARG plasmids broken up")
    ax[2].set_title("c  MDR co-localisation", loc="left", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(F / "fig3_arg_mdr.png")
    plt.close(fig)

    # ---- Fig 4 mobility concordance (sequential single hue)
    mob = pd.read_csv(T / "mobility_concordance.tsv", sep="\t", index_col=0)
    cls = ["conjugative", "mobilizable", "non-mobilizable"]
    mob = mob.reindex(index=[c for c in cls if c in mob.index], columns=[c for c in cls if c in mob.columns], fill_value=0)
    fig, ax = plt.subplots(figsize=(3.6, 3.0))
    rowfrac = mob.div(mob.sum(axis=1).replace(0, 1), axis=0)
    ax.imshow(rowfrac.to_numpy(), cmap=matplotlib.colors.LinearSegmentedColormap.from_list("b", ["#ffffff", "#0e3d7e"]), vmin=0, vmax=1)
    for i in range(mob.shape[0]):
        for j in range(mob.shape[1]):
            f = rowfrac.iat[i, j]
            ax.text(j, i, f"{mob.iat[i, j]}\n{f:.0%}", ha="center", va="center", fontsize=7, color="white" if f > 0.55 else INK)
    ax.set_xticks(range(mob.shape[1]), mob.columns, rotation=20)
    ax.set_yticks(range(mob.shape[0]), mob.index)
    ax.set_xlabel("short-read MOB-typer (bin)")
    ax.set_ylabel("closed-truth MOB-typer")
    ax.grid(False)
    ax.set_title("Mobility call concordance", loc="left", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(F / "fig4_mobility.png")
    plt.close(fig)

    # ---- Fig 5 Controlomics audits
    cvs = pd.read_csv(T / "cv_summary.tsv", sep="\t")
    loso = pd.read_csv(T / "loso_species.tsv", sep="\t")
    null = pd.read_csv(T / "permutation_null.tsv", sep="\t")
    key = pd.read_csv(T / "model_key_numbers.tsv", sep="\t").set_index("metric").value
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.6), gridspec_kw=dict(width_ratios=[1.3, 1.3, 1]))
    w = 0.26
    for i, fs in enumerate(FEAT_SETS):
        d = cvs[cvs.feature_set == fs].set_index("model").reindex(MODELS)
        x = np.arange(len(MODELS)) + (i - 1) * w
        ax[0].bar(x, d.auroc_mean, w * 0.9, yerr=d.auroc_sd, color=C[i], label=fs, error_kw=dict(lw=0.8, ecolor=INK2))
    ax[0].axhline(0.5, color=INK2, lw=0.8, ls="--")
    ax[0].set_xticks(range(len(MODELS)), ["LogReg", "HistGB", "RF"])
    ax[0].set_ylim(0.3, 1)
    ax[0].set_ylabel("CV AUROC (mean ± SD, 5 repeats)")
    ax[0].legend(fontsize=6.5, loc="upper left")
    ax[0].grid(axis="x", visible=False)
    ax[0].set_title("a  Feature sets", loc="left", fontsize=8.5)
    best = key["best_model"]
    sp = sorted(loso.held_out_species.unique())
    for i, fs in enumerate(FEAT_SETS):
        d = loso[(loso.model == best) & (loso.feature_set == fs)].set_index("held_out_species").reindex(sp)
        ax[1].bar(np.arange(len(sp)) + (i - 1) * w, d.auroc.fillna(0), w * 0.9, color=C[i])
    ax[1].axhline(0.5, color=INK2, lw=0.8, ls="--")
    ax[1].set_xticks(range(len(sp)), [SPECIES_LABEL[s] for s in sp], rotation=30, ha="right", fontsize=6.5)
    ax[1].set_ylim(0, 1)
    ax[1].set_ylabel(f"held-out AUROC ({best})")
    ax[1].grid(axis="x", visible=False)
    ax[1].set_title("b  Leave-one-species-out", loc="left", fontsize=8.5)
    ax[2].hist(null.auroc, bins=20, color=C[0], edgecolor="white", linewidth=0.8)
    obs = float(key["combined_auroc_repeat0"])
    ax[2].axvline(obs, color=C[1], lw=2)
    ax[2].text(obs, ax[2].get_ylim()[1] * 0.92, f" observed {obs:.2f}\n p={float(key['permutation_p']):.3f}",
               fontsize=6.5, ha="right" if obs > 0.75 else "left")
    ax[2].set_xlabel("AUROC, shuffled labels")
    ax[2].set_ylabel("permutations")
    ax[2].set_title(f"c  {len(null)}-label permutation null", loc="left", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(F / "fig5_controlomics.png")
    plt.close(fig)

    # ---- Fig 6 SHAP + triage curve
    imp = pd.read_csv(T / "shap_importance.tsv", sep="\t")
    cur = pd.read_csv(T / "triage_curve.tsv", sep="\t")
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw=dict(width_ratios=[1, 1.1]))
    ax[0].barh(imp.feature, imp.mean_abs_shap, color=C[0], height=0.6)
    ax[0].invert_yaxis()
    ax[0].set_xlabel(f"mean |SHAP| ({imp.model.iloc[0]})")
    ax[0].tick_params(axis="y", labelsize=6.5)
    ax[0].grid(axis="y", visible=False)
    ax[0].set_title("a  What drives triage risk", loc="left", fontsize=8.5)
    names = [f"{best}:combined", f"{best}:length_GC", "random"]
    labels = ["combined model", "length + GC only", "random order"]
    for i, (n, l) in enumerate(zip(names, labels)):
        d = cur[cur.ranking == n]
        ax[1].plot(np.r_[0, d.frac_isolates_resequenced], np.r_[0, d.frac_errors_recovered], color=C[i], lw=2, label=l)
    at = cur[(cur.ranking == names[0]) & (cur.frac_isolates_resequenced == 0.25)].frac_errors_recovered.iloc[0]
    ax[1].plot([0.25], [at], "o", color=C[0], ms=6, mec="white", mew=1.5)
    ax[1].annotate(f"top 25% isolates\n→ {at:.0%} of errors", (0.25, at), xytext=(0.35, max(at - 0.25, 0.05)),
                   fontsize=7, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
    ax[1].set_xlabel("isolates sent for Nanopore (ranked by risk)")
    ax[1].set_ylabel("short-read plasmid-bin errors recovered")
    ax[1].set_xlim(0, 1)
    ax[1].set_ylim(0, 1.02)
    ax[1].legend(fontsize=6.5, loc="upper left")
    ax[1].set_title("b  Nanopore triage operating curve", loc="left", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(F / "fig6_shap_triage.png")
    plt.close(fig)
    print("figures written to", F)


if __name__ == "__main__":
    main()
