#!/usr/bin/env python3
"""Gate 0 quick CV check on the pilot bins.

Does a small set of short-read-observable features predict
broken_or_arg_misattributed better than log10(bin length) + GC alone?

Folds: isolates split into 5 groups; any training bin whose MOB cluster also
occurs in the test fold is dropped (isolate- and cluster-disjoint). 20
repeats with different isolate shuffles; out-of-fold scores pooled per repeat.
Model: L2 logistic regression on standardised features.
"""
import argparse, json, sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
BASE = ["log10_bin_length", "GC_content"]
TRIAGE = ["n_contigs_in_bin", "is_single_contig", "mash_neighbor_distance",
          "IS_transposase_count_per_10kb", "missing_rep_or_mob_marker", "contig_N50_ratio"]
Y = "broken_or_arg_misattributed"


def folds(df, k, seed):
    iso = np.array(sorted(df.isolate.unique()))
    np.random.default_rng(seed).shuffle(iso)
    grp = {s: i % k for i, s in enumerate(iso)}
    f = df.isolate.map(grp).to_numpy()
    for i in range(k):
        test = f == i
        test_clusters = set(df.mob_cluster[test])
        train = (~test) & ~df.mob_cluster.isin(test_clusters).to_numpy()
        yield train, test


def oof(df, feats, seed, k=5):
    p = np.full(len(df), np.nan)
    for tr, te in folds(df, k, seed):
        if df[Y][tr].nunique() < 2:
            p[te] = df[Y][tr].mean()
            continue
        m = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=2000))
        m.fit(df.loc[tr, feats], df[Y][tr])
        p[te] = m.predict_proba(df.loc[te, feats])[:, 1]
    return p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bins", default=str(ROOT / "results" / "gate0" / "bin_outcomes.tsv"))
    ap.add_argument("--out", default=str(ROOT / "results" / "gate0" / "gate0_cv_check.tsv"))
    a = ap.parse_args()
    df = pd.read_csv(a.bins, sep="\t").reset_index(drop=True)
    rows = []
    for name, feats in [("length_GC", BASE), ("triage_only", TRIAGE), ("combined", BASE + TRIAGE)]:
        for rep in range(20):
            p = oof(df, feats, seed=1000 + rep)
            rows.append(dict(model=name, repeat=rep, auroc=roc_auc_score(df[Y], p), auprc=average_precision_score(df[Y], p)))
    r = pd.DataFrame(rows)
    s = r.groupby("model").agg(auroc_mean=("auroc", "mean"), auroc_sd=("auroc", "std"),
                               auprc_mean=("auprc", "mean"), auprc_sd=("auprc", "std")).reset_index()
    s["n_bins"] = len(df)
    s["n_positive"] = int(df[Y].sum())
    s["n_isolates"] = df.isolate.nunique()
    s.to_csv(a.out, sep="\t", index=False, float_format="%.4f", lineterminator="\n")
    r.to_csv(a.out.replace(".tsv", "_repeats.tsv"), sep="\t", index=False, float_format="%.4f", lineterminator="\n")
    print(s.to_string(index=False))


if __name__ == "__main__":
    main()
