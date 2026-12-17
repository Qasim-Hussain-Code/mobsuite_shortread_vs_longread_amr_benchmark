#!/usr/bin/env python3
"""Step 02: annotate truth and draft assemblies.

Truth (closed genome):   MOB-typer per plasmid replicon, AMRFinderPlus.
Draft (Illumina only):   MOB-recon (bins + MOB-typer per bin), AMRFinderPlus,
                         blastn of contigs vs the MOB-suite repetitive-element
                         DB (IS / transposase / Tn hits, used as a feature).
Link between the two:    minimap2 asm5 of draft contigs onto truth replicons.

Outputs land in work/<isolate>/{truth,draft}/. A finished step leaves a
.done file, so re-running only does what is missing.
Run inside the tools env (WSL):  python scripts/02_run_mobsuite_and_amr.py --manifest data/manifest_pilot.tsv --jobs 3
"""
import argparse, csv, glob, os, shutil, subprocess, sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
AMR_ORGANISM = {"Ecoli": "Escherichia", "Kpneumoniae": "Klebsiella_pneumoniae", "Senterica": "Salmonella",
                "Abaumannii": "Acinetobacter_baumannii", "Efaecium": "Enterococcus_faecium"}


def run(cmd, log):
    with open(log, "a") as fh:
        fh.write("$ " + " ".join(map(str, cmd)) + "\n")
        fh.flush()
        subprocess.run(list(map(str, cmd)), check=True, stdout=fh, stderr=subprocess.STDOUT)


def step(done, fn):
    if done.exists():
        return
    fn()
    done.touch()


def repetitive_db():
    import mob_suite
    db = Path(mob_suite.__file__).parent / "databases" / "repetitive.dna.fas"
    if not db.exists():
        sys.exit("MOB-suite databases missing: run mob_init first")
    if not Path(str(db) + ".nsq").exists() and not glob.glob(str(db) + "*.nsq"):
        subprocess.run(["makeblastdb", "-in", db, "-dbtype", "nucl"], check=True, stdout=subprocess.DEVNULL)
    return db


def split_fasta(src, outdir, keep):
    """Write one FASTA per record whose header passes keep(); used for plasmids."""
    outdir.mkdir(parents=True, exist_ok=True)
    paths, name, seq = [], None, []

    def flush():
        if name and keep(name):
            p = outdir / (name.split("|")[1] + ".fna")
            p.write_text(">" + name + "\n" + "".join(seq) + "\n")
            paths.append(p)
    for line in open(src):
        if line.startswith(">"):
            flush()
            name, seq = line[1:].strip(), []
        else:
            seq.append(line.strip())
    flush()
    return paths


def process(row, threads, rep_db):
    iso, sp = row["isolate"], row["species"]
    w = ROOT / "work" / iso
    t, d = w / "truth", w / "draft"
    t.mkdir(parents=True, exist_ok=True)
    d.mkdir(parents=True, exist_ok=True)
    truth, draft = ROOT / row["truth_fna"], ROOT / row["draft_fna"]
    log = w / "commands.log"
    org = ["--organism", AMR_ORGANISM[sp]] if sp in AMR_ORGANISM else []

    # truth: MOB-typer on each plasmid replicon
    def truth_mobtyper():
        plas = split_fasta(truth, t / "plasmids", lambda n: "|plasmid_" in n)
        rows = []
        for p in plas:
            out = t / "plasmids" / (p.stem + ".mobtyper.txt")
            run(["mob_typer", "-i", p, "-o", out, "-n", threads], log)
            rows.append(out)
        merged = t / "mobtyper_truth.txt"
        with open(merged, "w") as fh:
            for i, r in enumerate(rows):
                lines = open(r).read().splitlines()
                fh.write("\n".join(lines if i == 0 else lines[1:]) + "\n")
        if not rows:
            merged.write_text("")
    step(t / ".mobtyper.done", truth_mobtyper)
    step(t / ".amr.done", lambda: run(["amrfinder", "-n", truth, *org, "--threads", threads,
                                       "-o", t / "amrfinder.tsv"], log))

    # draft: MOB-recon, AMRFinderPlus, IS blast, contig mapping
    def mobrecon():
        out = d / "mob_recon"
        if out.exists():
            shutil.rmtree(out)
        run(["mob_recon", "-i", draft, "-o", out, "-n", threads, "--force"], log)
    step(d / ".mobrecon.done", mobrecon)
    step(d / ".amr.done", lambda: run(["amrfinder", "-n", draft, *org, "--threads", threads,
                                       "-o", d / "amrfinder.tsv"], log))
    step(d / ".is.done", lambda: run(["blastn", "-query", draft, "-db", rep_db, "-outfmt",
                                      "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore slen",
                                      "-evalue", "1e-20", "-perc_identity", "80", "-num_threads", threads,
                                      "-out", d / "is_blast.tsv"], log))
    step(d / ".map.done", lambda: run(["bash", "-c", f"minimap2 -x asm5 -c --secondary=yes -N 5 -t {threads} "
                                       f"'{truth}' '{draft}' > '{d / 'contigs_vs_truth.paf'}'"], log))
    return iso


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", default=str(ROOT / "data" / "manifest.tsv"))
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    rows = list(csv.DictReader(open(a.manifest), delimiter="\t"))
    rep_db = repetitive_db()
    failed = []
    with ProcessPoolExecutor(a.jobs) as ex:
        futs = {ex.submit(process, r, a.threads, rep_db): r["isolate"] for r in rows}
        for f in as_completed(futs):
            try:
                print("done", f.result(), flush=True)
            except Exception as e:
                failed.append(futs[f])
                print("FAILED", futs[f], e, flush=True)
    if failed:
        sys.exit(f"{len(failed)} isolates failed: {failed}")


if __name__ == "__main__":
    main()
