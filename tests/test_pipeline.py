"""Pipeline checks: schema, input pins, leakage, disjoint folds, reproducibility.
Run from the repo root inside the py env:  pytest -q tests/"""
import filecmp, hashlib, importlib.util, subprocess, sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
T = ROOT / "results" / "tables"
MAN = ROOT / "data" / "manifest.tsv"


def load(name):
    spec = importlib.util.spec_from_file_location(name.replace(".py", ""), ROOT / "scripts" / name)
    mod = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(ROOT / "scripts"))
    spec.loader.exec_module(mod)
    return mod


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


@pytest.fixture(scope="module")
def man():
    return pd.read_csv(MAN, sep="\t", dtype=str)


@pytest.fixture(scope="module")
def bins():
    return pd.read_csv(T / "bin_outcomes.tsv", sep="\t")


def test_manifest_schema(man):
    need = {"isolate", "species", "taxon_group", "biosample", "truth_fna", "truth_sha256", "draft_fna", "draft_sha256"}
    assert need <= set(man.columns)
    assert man.isolate.is_unique and man.biosample.is_unique
    assert 100 <= len(man) <= 150
    assert (man.taxon_group == "non_Enterobacteriaceae").any()


def test_inputs_match_pinned_sha256(man):
    for r in man.itertuples():
        assert sha(ROOT / r.truth_fna) == r.truth_sha256, r.truth_fna
        assert sha(ROOT / r.draft_fna) == r.draft_sha256, r.draft_fna


def test_truth_replicons_all_circular(man):
    for r in man.itertuples():
        heads = [l for l in open(ROOT / r.truth_fna) if l.startswith(">")]
        assert sum("|chromosome|" in h for h in heads) == 1
        assert all(h.rstrip().endswith("|circular") for h in heads)


def test_bin_table_schema(bins):
    m = load("04_xai_nanopore_triage_model.py")
    for c in m.BASE + m.TRIAGE + [m.Y, "isolate", "mob_cluster", "species"]:
        assert c in bins.columns, c
    assert bins[m.BASE + m.TRIAGE].notna().all().all()
    assert set(bins[m.Y].unique()) <= {0, 1}


def test_no_truth_derived_feature():
    m = load("04_xai_nanopore_triage_model.py")
    truth_cols = {"CR", "CA", "chrom_only_frac", "bin_outcome", "best_truth_plasmid", "n_chrom_args_in_bin",
                  "n_plasmid_args_lost", "best_truth_in_refdb", m.Y}
    for feats in m.FEATURE_SETS.values():
        assert not truth_cols & set(feats)


def test_folds_isolate_clone_cluster_disjoint(bins):
    folds = pd.read_csv(T / "cv_folds.tsv", sep="\t")
    b = bins.assign(bin_uid=bins.isolate + "::" + bins["bin"].astype(str)).set_index("bin_uid")
    clones = {}
    for r in pd.read_csv(T / "clonal_pairs.tsv", sep="\t").itertuples():
        clones.setdefault(r.isolate_a, set()).add(r.isolate_b)
    for (rep, k), f in folds.groupby(["repeat", "fold"]):
        tr = b.loc[f[f.role == "train"].bin_uid]
        te = b.loc[f[f.role == "test"].bin_uid]
        assert not set(tr.isolate) & set(te.isolate)
        assert not set(tr.mob_cluster.astype(str)) & set(te.mob_cluster.astype(str))
        for a in te.isolate.unique():
            assert not clones.get(a, set()) & set(tr.isolate)
    # every bin is tested exactly once per repeat
    t = folds[folds.role == "test"].groupby("repeat").bin_uid.agg(lambda s: s.is_unique and len(s) == len(b))
    assert t.all()


def test_figure_tables_byte_reproducible(tmp_path):
    names = ["cohort_summary.tsv", "reconstruction_by_strata.tsv", "arg_localization_summary.tsv",
             "mdr_breakup_by_strata.tsv", "chromosomal_arg_to_plasmid_by_species.tsv"]
    before = {n: sha(T / n) for n in names}
    subprocess.run([sys.executable, ROOT / "scripts" / "05_generate_figures_and_tables.py",
                    "--tables", T, "--figures", tmp_path], check=True, capture_output=True)
    for n in names:
        assert sha(T / n) == before[n], n


def test_scoring_byte_reproducible(tmp_path, man):
    sub = tmp_path / "man.tsv"
    man.head(2).to_csv(sub, sep="\t", index=False, lineterminator="\n")
    subprocess.run([sys.executable, ROOT / "scripts" / "03_score_amr_risk_distortion.py", "--manifest", sub,
                    "--outdir", tmp_path, "--cache", tmp_path / "cache"], check=True, capture_output=True)
    for name in ["plasmid_outcomes.tsv", "bin_outcomes.tsv", "arg_localization.tsv"]:
        new = pd.read_csv(tmp_path / name, sep="\t", dtype=str)
        old = pd.read_csv(T / name, sep="\t", dtype=str)
        old = old[old.isolate.isin(new.isolate)].reset_index(drop=True)
        pd.testing.assert_frame_equal(new, old)


def test_readme_matches_results():
    """README.md is generated from results/; regenerating must not change it."""
    m = load("06_tests_and_readme.py")
    assert m.render_readme() == (ROOT / "README.md").read_text(encoding="utf-8")
