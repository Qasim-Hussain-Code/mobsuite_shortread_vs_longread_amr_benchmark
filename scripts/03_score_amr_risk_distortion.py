#!/usr/bin/env python3
# step 03: short read bins against the closed genomes
# exact 21-mer sets, like mash screen
# CR is how much of a plasmid a bin holds
# CA is how much of the bin is that plasmid
# usage: python scripts/03_score_amr_risk_distortion.py --manifest data/manifest.tsv
import argparse, sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from amrbench_lib import (ROOT, TAU, count_is_elements, has_marker, kmers, n50, n_shared,
                          read_amrfinder, read_contig_report, read_fasta, read_is_blast,
                          read_mobtyper, read_paf)

SPLIT_MIN, MISSED_MAX = 0.10, 0.20
REFDB_MAX = 0.001  # this close counts as in the database


def wilson(hits, n, z=1.96):
    # wilson interval, it behaves near 0 and 1
    if n == 0:
        return (np.nan, np.nan)
    p = hits / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return ((c - half) / d, (c + half) / d)


def size_class(n):
    return "<20kb" if n < 20_000 else ("20-100kb" if n <= 100_000 else ">100kb")


def bin_key(sample_id):
    # mob_recon writes it as sample:cluster
    return sample_id.split(":")[-1]


def score_isolate(row):
    iso = row["isolate"]
    w = ROOT / "work" / iso
    truth = read_fasta(ROOT / row["truth_fna"])
    draft = read_fasta(ROOT / row["draft_fna"])
    rep = {n: ("chromosome" if "|chromosome|" in n else n.split("|")[1]) for n in truth}
    chrom_name = [n for n in truth if rep[n] == "chromosome"][0]
    plasmids = [n for n in truth if rep[n] != "chromosome"]

    ################## where the draft puts each contig ##################
    # chromosome, a plasmid bin, or left out
    cr = read_contig_report(w / "draft" / "mob_recon" / "contig_report.txt")
    cr["contig"] = cr["contig_id"].str.split().str[0]
    compart = {c: "unbinned" for c in draft}
    binof = {}
    for _, r in cr.iterrows():
        if r["molecule_type"] == "plasmid":
            compart[r["contig"]] = "plasmid"
            binof[r["contig"]] = r["primary_cluster_id"]
        else:
            compart[r["contig"]] = "chromosome"
    bins = {}
    for c, b in binof.items():
        bins.setdefault(b, []).append(c)

    ################## k-mer sets ##################
    # the closed replicons, and every bin
    kp = {p: kmers(truth[p], circular=True) for p in plasmids}
    kchrom = kmers(truth[chrom_name], circular=True)
    kplas_all = np.unique(np.concatenate(list(kp.values()))) if kp else np.empty(0, np.uint64)
    kchrom_only = np.setdiff1d(kchrom, kplas_all, assume_unique=True)
    kb = {b: np.unique(np.concatenate([kmers(draft[c]) for c in cs])) for b, cs in bins.items()}

    ################## amr genes ##################
    # truth and draft
    targ = read_amrfinder(w / "truth" / "amrfinder.tsv")
    targ["replicon"] = targ["Contig id"].map(rep)
    darg = read_amrfinder(w / "draft" / "amrfinder.tsv")
    darg["compartment"] = darg["Contig id"].map(compart).fillna("unbinned")
    darg["bin"] = darg["Contig id"].map(binof)

    # pair them up through the contig alignment
    paf = read_paf(w / "draft" / "contigs_vs_truth.paf")
    targ["matched"] = False
    darg["truth_idx"] = -1
    for i, d in darg.iterrows():
        hits = paf[(paf.q == d["Contig id"]) & (paf.qs <= d.Start) & (paf.qe >= d.Stop)]
        cands = []
        for _, h in hits.iterrows():
            if h.strand == "+":
                ts, te = h.ts + (d.Start - h.qs), h.ts + (d.Stop - h.qs)
            else:
                ts, te = h.ts + (h.qe - d.Stop), h.ts + (h.qe - d.Start)
            m = targ[(targ["Contig id"] == h.t) & (targ.Start <= te) & (targ.Stop >= ts) & ~targ.matched]
            cands += [(j, h.match) for j in m.index]
        same = [c for c in cands if targ.at[c[0], "Element symbol"] == d["Element symbol"]]
        pick = sorted(same or cands, key=lambda c: -c[1])
        if not pick:  # contig not aligned over the gene: fall back on the gene symbol
            pick = [(j, 0) for j in targ.index[(targ["Element symbol"] == d["Element symbol"]) & ~targ.matched]]
        if pick:
            j = pick[0][0]
            targ.at[j, "matched"] = True
            darg.at[i, "truth_idx"] = j

    arg_rows = []
    for j, t in targ.iterrows():
        d = darg[darg.truth_idx == j]
        if d.empty:
            status, dcomp, dbin = "not_detected_in_draft", "", ""
        else:
            dcomp, dbin = d.iloc[0]["compartment"], d.iloc[0]["bin"]
            truth_pl = t["replicon"] != "chromosome"
            if truth_pl:
                status = "correct_plasmid" if dcomp == "plasmid" else f"plasmid_arg_to_{dcomp}"
            else:
                status = "chromosomal_arg_to_plasmid" if dcomp == "plasmid" else "correct_chromosome"
        arg_rows.append(dict(isolate=iso, gene=t["Element symbol"], amr_class=t["Class"],
                             truth_replicon=t["replicon"], truth_compartment="chromosome" if t["replicon"] == "chromosome" else "plasmid",
                             draft_compartment=dcomp, draft_bin=dbin if isinstance(dbin, str) else "", status=status))
    arg_df = pd.DataFrame(arg_rows, columns=["isolate", "gene", "amr_class", "truth_replicon", "truth_compartment",
                                             "draft_compartment", "draft_bin", "status"])

    ################## mobility of the closed plasmids ##################
    # near zero, mob-suite knows it already
    tmob, tdist = {}, {}
    for p in plasmids:
        f = w / "truth" / "plasmids" / f"{rep[p]}.mobtyper.txt"
        m = read_mobtyper(f)
        tmob[p] = m.iloc[0]["predicted_mobility"] if len(m) else "NA"
        tdist[p] = float(m.iloc[0]["mash_neighbor_distance"]) if len(m) and has_marker(m.iloc[0]["mash_neighbor_distance"]) else 1.0
    dmob = read_mobtyper(w / "draft" / "mob_recon" / "mobtyper_results.txt")
    dmob_by_bin = {bin_key(s): r for s, (_, r) in zip(dmob["sample_id"], dmob.iterrows())} if len(dmob) else {}

    ################## what happened to each plasmid ##################
    # correct, split, merged, mixed or missed
    plas_rows = []
    best_bin_of = {}
    for p in plasmids:
        Kp = kp[p]
        stats = []
        for b, Kb in kb.items():
            s = n_shared(Kb, Kp)
            if s:
                stats.append((b, s / len(Kp), s / len(Kb)))
        stats.sort(key=lambda x: -x[1])
        b_best, CR, CA = stats[0] if stats else ("", 0.0, 0.0)
        n_bins_holding = sum(1 for _, c, _ in stats if c >= SPLIT_MIN)
        if CR >= TAU and CA >= TAU:
            outcome = "correct_single_unit"
        elif CR >= TAU:
            Kb = kb[b_best]
            other = np.setdiff1d(Kb, Kp, assume_unique=True)
            in_chrom = n_shared(other, kchrom_only)
            in_plas = n_shared(other, kplas_all)
            outcome = "hybrid" if in_chrom > in_plas else "merge"
        elif n_bins_holding >= 2:
            outcome = "split"
        elif CR >= MISSED_MAX:
            outcome = "partial"
        else:
            outcome = "missed"
        best_bin_of[p] = b_best if CR >= MISSED_MAX else ""
        n_args = int((targ["replicon"] == rep[p]).sum())
        dm = dmob_by_bin.get(b_best) if best_bin_of[p] else None
        plas_rows.append(dict(isolate=iso, plasmid=rep[p], accession=p.split("|")[2], length=len(truth[p]),
                              size_class=size_class(len(truth[p])), n_args=n_args, arg_status="ARG+" if n_args else "ARG-",
                              best_bin=b_best, CR=round(CR, 4), CA=round(CA, 4), n_bins_holding_10pct=n_bins_holding,
                              outcome=outcome, truth_mobility=tmob[p],
                              truth_mash_db_distance=tdist[p], truth_in_refdb=int(tdist[p] <= REFDB_MAX),
                              draft_mobility=dm["predicted_mobility"] if dm is not None else "not_recovered"))
    plas_df = pd.DataFrame(plas_rows)

    ################## what each bin is ##################
    # and what short reads show
    is_counts = count_is_elements(read_is_blast(w / "draft" / "is_blast.tsv"))
    asm_n50 = n50([len(s) for s in draft.values()])
    bin_rows = []
    for b, cs in bins.items():
        Kb = kb[b]
        chrom_frac = n_shared(Kb, kchrom_only) / len(Kb) if len(Kb) else 0
        best = max(((p, n_shared(Kb, kp[p])) for p in plasmids), key=lambda x: x[1], default=(None, 0))
        p_star, s = best
        CA = s / len(Kb) if len(Kb) else 0
        CR = s / len(kp[p_star]) if p_star else 0
        if chrom_frac >= TAU:
            outcome = "single_contig_FP" if len(cs) == 1 else "multi_contig_FP"
        elif CR >= TAU and CA >= TAU:
            outcome = "correct"
        else:
            outcome = "broken"
        bargs = darg[darg["bin"] == b]
        n_chrom_arg_in_bin = int(sum(targ.at[j, "replicon"] == "chromosome" for j in bargs.truth_idx if j >= 0))
        # genes of this plasmid that landed elsewhere
        lost = 0
        if p_star is not None and CA >= 0.5:
            a = arg_df[arg_df.truth_replicon == rep[p_star]]
            lost = int(((a.status != "not_detected_in_draft") & (a.draft_bin != b)).sum())
        m = dmob_by_bin.get(b)
        lens = [len(draft[c]) for c in cs]
        L = sum(lens)
        gc = sum(draft[c].count("G") + draft[c].count("C") for c in cs) / L
        n_is = sum(is_counts.get(c, 0) for c in cs)
        feat = dict(
            log10_bin_length=np.log10(L), GC_content=gc,
            n_contigs_in_bin=len(cs), is_single_contig=int(len(cs) == 1),
            mash_neighbor_distance=float(m["mash_neighbor_distance"]) if m is not None and has_marker(m["mash_neighbor_distance"]) else 1.0,
            IS_transposase_count_per_10kb=n_is / L * 1e4,
            ARG_count_in_bin=len(bargs),
            has_rep_marker=int(m is not None and has_marker(m["rep_type(s)"])),
            has_mob_marker=int(m is not None and has_marker(m["relaxase_type(s)"])),
            has_oriT=int(m is not None and has_marker(m["orit_type(s)"])),
            total_predicted_plasmids_in_isolate=len(bins),
            contig_N50_ratio=n50(lens) / asm_n50,
        )
        feat["missing_rep_or_mob_marker"] = int(not (feat["has_rep_marker"] and feat["has_mob_marker"]))
        bin_rows.append(dict(isolate=iso, species=row["species"], taxon_group=row["taxon_group"], bin=b,
                             mob_cluster=b, bin_length=L, best_truth_plasmid=rep[p_star] if p_star else "",
                             best_truth_in_refdb=int(p_star is not None and tdist[p_star] <= REFDB_MAX),
                             CR=round(CR, 4), CA=round(CA, 4), chrom_only_frac=round(chrom_frac, 4),
                             bin_outcome=outcome, n_chrom_args_in_bin=n_chrom_arg_in_bin, n_plasmid_args_lost=lost,
                             draft_mobility=m["predicted_mobility"] if m is not None else "NA",
                             secondary_cluster=m["secondary_cluster_id"] if m is not None and "secondary_cluster_id" in m else "",
                             **feat))
    bin_df = pd.DataFrame(bin_rows)
    if len(bin_df):
        bin_df["broken_or_arg_misattributed"] = ((bin_df.bin_outcome != "correct") | (bin_df.n_chrom_args_in_bin > 0)
                                                 | (bin_df.n_plasmid_args_lost > 0)).astype(int)

    ################## multi drug plasmids ##################
    # are their genes still together
    mdr_rows = []
    for p in plasmids:
        a = arg_df[(arg_df.truth_replicon == rep[p]) & (arg_df.status != "not_detected_in_draft")]
        if len(a) < 2:
            continue
        places = set(a.draft_bin.where(a.draft_compartment == "plasmid", a.draft_compartment))
        n_classes = a.amr_class.nunique()
        broken = len(places) >= 2 or bool(set(a.draft_compartment) - {"plasmid"})
        mdr_rows.append(dict(isolate=iso, plasmid=rep[p], n_args_detected=len(a), n_classes=n_classes,
                             mdr_3class=int(n_classes >= 3), n_draft_locations=len(places),
                             draft_locations=";".join(sorted(places)), breakup=int(broken)))
    return plas_df, bin_df, arg_df, pd.DataFrame(mdr_rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", default=str(ROOT / "data" / "manifest.tsv"))
    ap.add_argument("--outdir", default=str(ROOT / "results" / "tables"))
    ap.add_argument("--cache", default=str(ROOT / "work" / "score_cache"))
    a = ap.parse_args()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    man = pd.read_csv(a.manifest, sep="\t", dtype=str)
    names = ["plasmid_outcomes", "bin_outcomes", "arg_localization", "mdr_colocalization"]
    # one isolate at a time
    cache = Path(a.cache)
    cache.mkdir(parents=True, exist_ok=True)
    for _, r in man.iterrows():
        iso = r["isolate"]
        if (cache / f"{iso}.done").exists():
            continue
        print("scoring", iso, flush=True)
        for name, df in zip(names, score_isolate(r)):
            if len(df):
                df.insert(1, "species", r["species"]) if "species" not in df else None
                df.insert(2, "taxon_group", r["taxon_group"]) if "taxon_group" not in df else None
            df.to_csv(cache / f"{iso}.{name}.tsv", sep="\t", index=False, float_format="%.6g", lineterminator="\n")
        (cache / f"{iso}.done").touch()

    def collect(name):
        # an isolate with nothing to report leaves an empty file
        got = [pd.read_csv(p, sep="\t") for i in man.isolate
               for p in [cache / f"{i}.{name}.tsv"] if p.stat().st_size > 1]
        return pd.concat(got, ignore_index=True) if got else pd.DataFrame()
    plas, bins, args, mdr = [collect(n) for n in names]
    for df, name in [(plas, "plasmid_outcomes"), (bins, "bin_outcomes"), (args, "arg_localization"), (mdr, "mdr_colocalization")]:
        df.to_csv(out / f"{name}.tsv", sep="\t", index=False, float_format="%.6g", lineterminator="\n")

    # mobility calls, recovered plasmids only
    rec = plas[plas.draft_mobility != "not_recovered"]
    mob = pd.crosstab(rec.truth_mobility, rec.draft_mobility)
    mob.to_csv(out / "mobility_concordance.tsv", sep="\t", lineterminator="\n")

    pl_args = args[args.truth_compartment == "plasmid"]
    pl_det = pl_args[pl_args.status != "not_detected_in_draft"]
    ch_det = args[(args.truth_compartment == "chromosome") & (args.status != "not_detected_in_draft")]
    summ = [
        ("n_isolates", len(man)), ("n_truth_plasmids", len(plas)), ("n_predicted_bins", len(bins)),
        *[(f"plasmid_outcome_{k}", v) for k, v in plas.outcome.value_counts().sort_index().items()],
        *[(f"bin_outcome_{k}", v) for k, v in bins.bin_outcome.value_counts().sort_index().items()],
        ("n_truth_plasmid_args", len(pl_args)), ("n_truth_plasmid_args_detected_in_draft", len(pl_det)),
        ("arg_compartmentalization_error_rate", round((pl_det.status != "correct_plasmid").mean(), 4) if len(pl_det) else np.nan),
        ("n_plasmid_args_to_chromosome", int((pl_det.status == "plasmid_arg_to_chromosome").sum())),
        ("n_plasmid_args_to_unbinned", int((pl_det.status == "plasmid_arg_to_unbinned").sum())),
        ("chromosomal_arg_false_plasmid_rate", round((ch_det.status == "chromosomal_arg_to_plasmid").mean(), 4) if len(ch_det) else np.nan),
        ("n_multi_arg_plasmids", len(mdr)),
        ("mdr_colocalization_breakup_rate", round(mdr.breakup.mean(), 4) if len(mdr) else np.nan),
        ("n_mdr_3class_plasmids", int(mdr.mdr_3class.sum()) if len(mdr) else 0),
        ("mdr_3class_breakup_rate", round(mdr[mdr.mdr_3class == 1].breakup.mean(), 4) if len(mdr) and mdr.mdr_3class.sum() else np.nan),
        ("n_plasmids_recovered_for_mobility", len(rec)),
        ("mobility_discordance_rate", round((rec.truth_mobility != rec.draft_mobility).mean(), 4) if len(rec) else np.nan),
        ("bin_label_positive_rate", round(bins.broken_or_arg_misattributed.mean(), 4) if len(bins) else np.nan),
        ("n_truth_plasmids_in_refdb", int(plas.truth_in_refdb.sum())),
        *[(f"correct_single_unit_rate_refdb{k}", round((g.outcome == "correct_single_unit").mean(), 4))
          for k, g in plas.groupby("truth_in_refdb")],
    ]
    # a 95 per cent interval for each headline rate
    for name, hits, n in [("correct_single_unit", (plas.outcome == "correct_single_unit").sum(), len(plas)),
                          ("arg_compartmentalization_error", (pl_det.status != "correct_plasmid").sum(), len(pl_det)),
                          ("chromosomal_arg_false_plasmid", (ch_det.status == "chromosomal_arg_to_plasmid").sum(), len(ch_det)),
                          ("mdr_colocalization_breakup", mdr.breakup.sum() if len(mdr) else 0, len(mdr)),
                          ("mobility_discordance", (rec.truth_mobility != rec.draft_mobility).sum(), len(rec))]:
        lo, hi = wilson(int(hits), int(n))
        summ += [(f"{name}_rate_lo95", round(lo, 4)), (f"{name}_rate_hi95", round(hi, 4)),
                 (f"{name}_n", int(n)), (f"{name}_hits", int(hits))]
    pd.DataFrame(summ, columns=["metric", "value"]).to_csv(out / "summary.tsv", sep="\t", index=False, lineterminator="\n")
    print(pd.DataFrame(summ, columns=["metric", "value"]).to_string(index=False))


if __name__ == "__main__":
    main()
