#!/usr/bin/env python3
"""Step 04: explainable Nanopore triage model.

Target: broken_or_arg_misattributed (per predicted MOB-recon plasmid bin,
from step 03). Features: only what the Illumina draft + MOB-suite show.

Folds (written to results/tables/cv_folds.tsv before any model is fit):
  - isolates in the same clonal group (draft MinHash Jaccard >= 0.95) stay together
  - groups dealt to 5 folds, species-balanced, 5 repeats
  - a training bin is purged when its MOB cluster also occurs in the test fold
So every split is isolate-, clone- and MOB-cluster-disjoint.

Audits:
  1. length+GC vs triage features vs combined, 3 model families
  2. leave-one-species-out (clusters shared with the held-out species purged)
  3. 100 label permutations of the best combined model
  4. SHAP on the tree model + Nanopore triage operating curve
"""
import argparse, json, sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(Path(__file__).resolve().parent))
from amrbench_lib import ROOT, kmers, read_fasta

SEED = 20261213
Y = "broken_or_arg_misattributed"
BASE = ["log10_bin_length", "GC_content"]
TRIAGE = ["n_contigs_in_bin", "is_single_contig", "mash_neighbor_distance", "IS_transposase_count_per_10kb",
          "ARG_count_in_bin", "has_rep_marker", "has_mob_marker", "has_oriT", "total_predicted_plasmids_in_isolate"]
FEATURE_SETS = {"length_GC": BASE, "triage_only": TRIAGE, "combined": BASE + TRIAGE}
N_FOLDS, N_REPEATS, N_PERM = 5, 5, 100


def models():
    return {
        "logreg_l2": lambda: make_pipeline(StandardScaler(), LogisticRegression(C=0.5, max_iter=5000)),
        "hist_gbm": lambda: HistGradientBoostingClassifier(max_depth=3, learning_rate=0.05, max_iter=200,
                                                           l2_regularization=1.0, min_samples_leaf=10, random_state=SEED),
        "random_forest": lambda: RandomForestClassifier(n_estimators=500, min_samples_leaf=3, max_features="sqrt",
                                                        n_jobs=-1, random_state=SEED),
    }


# ---- clonal groups from MinHash sketches of the drafts -----------------------

def sketch(path, s=2000):
    # bottom-s of a union = bottom-s of the per-contig bottom-s sets, so go
    # contig by contig and never hold every k-mer of the genome at once
    keep = []
    for x in read_fasta(path).values():
        if len(x) < 21:
            continue
        k = kmers(x)
        h = (k * np.uint64(0x9E3779B97F4A7C15)) ^ (k >> np.uint64(29))
        keep.append(np.unique(h)[:s])
    return np.unique(np.concatenate(keep))[:s]


def clonal_groups(man, thr=0.95):
    sk = {r.isolate: sketch(ROOT / r.draft_fna) for r in man.itertuples()}
    isos = sorted(sk)
    parent = {i: i for i in isos}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    pairs = []
    for i, a in enumerate(isos):
        for b in isos[i + 1:]:
            u = np.union1d(sk[a], sk[b])[:2000]
            j = np.intersect1d(np.intersect1d(sk[a], sk[b]), u).size / len(u)
            if j >= thr:
                parent[find(a)] = find(b)
                pairs.append((a, b, round(j, 4)))
    return {i: find(i) for i in isos}, pairs


def make_folds(bins, groups):
    rows = []
    gsp = bins.groupby("clonal_group").species.agg(lambda s: s.mode()[0])
    for rep in range(N_REPEATS):
        rng = np.random.default_rng(SEED + rep)
        fold_of = {}
        for sp, g in gsp.groupby(gsp):  # deal each species' groups round-robin
            order = rng.permutation(sorted(g.index))
            start = rng.integers(N_FOLDS)
            for i, grp in enumerate(order):
                fold_of[grp] = (start + i) % N_FOLDS
        f = bins.clonal_group.map(fold_of).to_numpy()
        for k in range(N_FOLDS):
            test = f == k
            purge = (~test) & bins.mob_cluster.isin(set(bins.mob_cluster[test])).to_numpy()
            role = np.where(test, "test", np.where(purge, "purged", "train"))
            rows.append(pd.DataFrame(dict(bin_uid=bins.bin_uid, repeat=rep, fold=k, role=role)))
    return pd.concat(rows, ignore_index=True)


def fit_predict(make, Xtr, ytr, Xte):
    if len(np.unique(ytr)) < 2:
        return np.full(len(Xte), ytr.mean())
    m = make()
    m.fit(Xtr, ytr)
    return m.predict_proba(Xte)[:, 1]


def cv_oof(bins, folds, feats, make, rep, y=None):
    y = bins[Y].to_numpy() if y is None else y
    X = bins[feats].to_numpy(float)
    p = np.full(len(bins), np.nan)
    fr = folds[folds.repeat == rep]
    for k in range(N_FOLDS):
        r = fr[fr.fold == k].role.to_numpy()
        tr, te = r == "train", r == "test"
        p[te] = fit_predict(make, X[tr], y[tr], X[te])
    return p


def triage_curve(bins, score, label="model"):
    """Rank isolates by their highest bin risk; re-sequence the top fraction;
    report the share of all positive (broken/misattributed) bins recovered."""
    d = bins.assign(score=score)
    iso = d.groupby("isolate").agg(risk=("score", "max"), errors=(Y, "sum")).sort_values("risk", ascending=False)
    tot = iso.errors.sum()
    out = []
    for frac in np.round(np.arange(0.05, 1.0001, 0.05), 2):
        n = int(np.ceil(frac * len(iso)))
        out.append(dict(ranking=label, frac_isolates_resequenced=frac, n_isolates=n,
                        frac_errors_recovered=iso.errors.iloc[:n].sum() / tot if tot else np.nan))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", default=str(ROOT / "data" / "manifest.tsv"))
    ap.add_argument("--tables", default=str(ROOT / "results" / "tables"))
    ap.add_argument("--n-perm", type=int, default=N_PERM)
    a = ap.parse_args()
    T = Path(a.tables)
    man = pd.read_csv(a.manifest, sep="\t", dtype=str)
    bins = pd.read_csv(T / "bin_outcomes.tsv", sep="\t")
    bins = bins.sort_values(["isolate", "bin"]).reset_index(drop=True)
    bins["bin_uid"] = bins.isolate + "::" + bins["bin"].astype(str)
    bins["mob_cluster"] = bins["mob_cluster"].astype(str)

    grp, pairs = clonal_groups(man[man.isolate.isin(bins.isolate)])
    bins["clonal_group"] = bins.isolate.map(grp)
    pd.DataFrame(pairs, columns=["isolate_a", "isolate_b", "minhash_jaccard"]).to_csv(
        T / "clonal_pairs.tsv", sep="\t", index=False, lineterminator="\n")
    folds = make_folds(bins, grp)
    folds.to_csv(T / "cv_folds.tsv", sep="\t", index=False, lineterminator="\n")

    # audit 1: feature sets x model families
    rows, oof_store = [], {}
    for fs, feats in FEATURE_SETS.items():
        for mn, make in models().items():
            for rep in range(N_REPEATS):
                p = cv_oof(bins, folds, feats, make, rep)
                oof_store[(fs, mn, rep)] = p
                rows.append(dict(feature_set=fs, model=mn, repeat=rep,
                                 auroc=roc_auc_score(bins[Y], p), auprc=average_precision_score(bins[Y], p)))
    cv = pd.DataFrame(rows)
    cv.to_csv(T / "cv_repeats.tsv", sep="\t", index=False, float_format="%.4f", lineterminator="\n")
    cvs = cv.groupby(["feature_set", "model"]).agg(auroc_mean=("auroc", "mean"), auroc_sd=("auroc", "std"),
                                                   auprc_mean=("auprc", "mean"), auprc_sd=("auprc", "std")).reset_index()
    cvs["prevalence"] = bins[Y].mean()
    # paired gain over length+GC, per repeat
    base = cv[cv.feature_set == "length_GC"].set_index(["model", "repeat"])
    for fs in ["triage_only", "combined"]:
        d = cv[cv.feature_set == fs].set_index(["model", "repeat"])
        g = (d[["auroc", "auprc"]] - base[["auroc", "auprc"]]).groupby("model").agg(["mean", "min"])
        for mn in g.index:
            m = (cvs.feature_set == fs) & (cvs.model == mn)
            cvs.loc[m, "delta_auroc_vs_lengthGC"] = g.loc[mn, ("auroc", "mean")]
            cvs.loc[m, "delta_auroc_min_over_repeats"] = g.loc[mn, ("auroc", "min")]
            cvs.loc[m, "delta_auprc_vs_lengthGC"] = g.loc[mn, ("auprc", "mean")]
    cvs.to_csv(T / "cv_summary.tsv", sep="\t", index=False, float_format="%.4f", lineterminator="\n")
    best = cvs[cvs.feature_set == "combined"].sort_values("auroc_mean", ascending=False).iloc[0].model
    print(cvs.to_string(index=False))

    # audit 2: leave-one-species-out
    loso = []
    for sp in sorted(bins.species.unique()):
        te = (bins.species == sp).to_numpy()
        tr = (~te) & ~bins.mob_cluster.isin(set(bins.mob_cluster[te])).to_numpy()
        for fs, feats in FEATURE_SETS.items():
            for mn, make in models().items():
                p = fit_predict(make, bins.loc[tr, feats].to_numpy(float), bins[Y][tr].to_numpy(),
                                bins.loc[te, feats].to_numpy(float))
                yt = bins[Y][te]
                loso.append(dict(held_out_species=sp, feature_set=fs, model=mn, n_test_bins=int(te.sum()),
                                 n_test_pos=int(yt.sum()), n_train_bins=int(tr.sum()),
                                 auroc=roc_auc_score(yt, p) if yt.nunique() == 2 else np.nan,
                                 auprc=average_precision_score(yt, p) if yt.nunique() == 2 else np.nan))
    pd.DataFrame(loso).to_csv(T / "loso_species.tsv", sep="\t", index=False, float_format="%.4f", lineterminator="\n")

    # audit 3: label permutation null (best combined model, repeat-0 folds)
    make = models()[best]
    obs = cv[(cv.feature_set == "combined") & (cv.model == best) & (cv.repeat == 0)].auroc.iloc[0]
    rng = np.random.default_rng(SEED)
    null = []
    for i in range(a.n_perm):
        yp = rng.permutation(bins[Y].to_numpy())
        p = cv_oof(bins, folds, BASE + TRIAGE, make, 0, y=yp)
        null.append(dict(perm=i, auroc=roc_auc_score(yp, p)))
    null = pd.DataFrame(null)
    null.to_csv(T / "permutation_null.tsv", sep="\t", index=False, float_format="%.4f", lineterminator="\n")
    perm_p = (1 + (null.auroc >= obs).sum()) / (1 + len(null))

    # audit 4: SHAP on the tree model fitted to all bins + triage curve on OOF scores
    import shap
    tree_name = best if best != "logreg_l2" else "hist_gbm"
    tm = models()[tree_name]()
    X = bins[BASE + TRIAGE]
    tm.fit(X.to_numpy(float), bins[Y])
    sv = shap.TreeExplainer(tm).shap_values(X.to_numpy(float))
    if isinstance(sv, list):
        sv = sv[1]
    if sv.ndim == 3:
        sv = sv[:, :, 1]
    shp = pd.DataFrame(sv, columns=BASE + TRIAGE)
    shp.insert(0, "bin_uid", bins.bin_uid)
    shp.to_csv(T / "shap_values.tsv", sep="\t", index=False, float_format="%.5f", lineterminator="\n")
    imp = shp.drop(columns="bin_uid").abs().mean().sort_values(ascending=False).rename("mean_abs_shap").reset_index()
    imp.columns = ["feature", "mean_abs_shap"]
    imp["model"] = tree_name
    imp.to_csv(T / "shap_importance.tsv", sep="\t", index=False, float_format="%.5f", lineterminator="\n")

    mean_oof = {fs: np.mean([oof_store[(fs, best, r)] for r in range(N_REPEATS)], axis=0) for fs in FEATURE_SETS}
    curve = []
    for fs in FEATURE_SETS:
        curve += triage_curve(bins, mean_oof[fs], f"{best}:{fs}")
    curve += triage_curve(bins, np.random.default_rng(SEED).random(len(bins)), "random")
    curve = pd.DataFrame(curve)
    curve.to_csv(T / "triage_curve.tsv", sep="\t", index=False, float_format="%.4f", lineterminator="\n")
    oof = bins[["bin_uid", "isolate", "species", Y]].copy()
    for fs in FEATURE_SETS:
        oof[f"oof_{fs}"] = mean_oof[fs]
    oof.to_csv(T / "oof_predictions.tsv", sep="\t", index=False, float_format="%.5f", lineterminator="\n")

    at25 = curve[(curve.ranking == f"{best}:combined") & (curve.frac_isolates_resequenced == 0.25)].frac_errors_recovered.iloc[0]
    key = dict(best_model=best, shap_model=tree_name, n_bins=len(bins), n_positive=int(bins[Y].sum()),
               n_isolates=bins.isolate.nunique(), n_clonal_pairs=len(pairs),
               combined_auroc_repeat0=round(float(obs), 4), permutation_p=round(float(perm_p), 4),
               null_auroc_mean=round(float(null.auroc.mean()), 4), null_auroc_95pct=round(float(null.auroc.quantile(0.95)), 4),
               errors_recovered_top25pct_isolates=round(float(at25), 4))
    pd.DataFrame(key.items(), columns=["metric", "value"]).to_csv(T / "model_key_numbers.tsv", sep="\t", index=False, lineterminator="\n")
    print(json.dumps(key, indent=1))


if __name__ == "__main__":
    main()
