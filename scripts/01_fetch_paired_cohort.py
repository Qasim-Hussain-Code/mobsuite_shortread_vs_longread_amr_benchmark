#!/usr/bin/env python3
"""Step 01: fetch the paired cohort and write data/manifest.tsv.

Each isolate gets two files:
  data/truth/<iso>.fna  closed long-read/hybrid genome, one record per replicon
  data/draft/<iso>.fna  Illumina-only Unicycler assembly of the same isolate

Sources (both Unicycler short-read drafts, so the test input is uniform):
  PlasEval (Zenodo 10.5281/zenodo.13117709): E. coli, hybrid + short-read FASTA
  plASgraph2 datasets (GitHub fmfi-compbio/plasgraph2-datasets): short-read
    Unicycler GFA; the truth is the NCBI 'Complete Genome' of the same BioSample

An isolate is kept only if every truth replicon is circular and the largest
replicon (the chromosome) is >= 1 Mb. Plain standard library on purpose.

usage: python scripts/01_fetch_paired_cohort.py --mode pilot|full
"""
import argparse, csv, gzip, hashlib, io, json, os, random, sys, time, urllib.parse, urllib.request, zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
SEED = 20261213

PLASEVAL_ZIP = "https://zenodo.org/records/13117709/files/Ecoli_assemblies.zip"
PLASEVAL_CSV = "https://zenodo.org/records/13117709/files/Ecoli_samples.csv"
PG2_BASE = "https://raw.githubusercontent.com/fmfi-compbio/plasgraph2-datasets/master/"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
DATASETS = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{}/download?include_annotation_type=GENOME_FASTA"

SPECIES = {"Escherichia coli": "Ecoli", "Klebsiella pneumoniae": "Kpneumoniae",
           "Salmonella enterica": "Senterica", "Acinetobacter baumannii": "Abaumannii",
           "Enterococcus faecium": "Efaecium"}
ENTEROBACTERIACEAE = {"Ecoli", "Kpneumoniae", "Senterica"}
# pilot: 20 isolates spread over all five species
PILOT_N = {"Ecoli": 6, "Kpneumoniae": 6, "Senterica": 4, "Abaumannii": 3, "Efaecium": 1}
FULL_CAP = 150


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def fetch(url, dest, tries=10):
    """Download once; later runs reuse the file (its hash goes in the manifest)."""
    dest = Path(dest)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "amrbench/0.1"})
            with urllib.request.urlopen(req, timeout=300) as r, open(str(dest) + ".part", "wb") as out:
                out.write(r.read())
            os.replace(str(dest) + ".part", dest)
            return dest
        except Exception as e:
            print(f"  retry {i+1} {url}: {e}", file=sys.stderr)
            time.sleep(3 * (i + 1))
    raise RuntimeError("download failed: " + url)


def eutils_json(endpoint, **params):
    params.update(retmode="json", tool="amrbench")
    url = EUTILS + endpoint + "?" + urllib.parse.urlencode(params)
    for i in range(5):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                out = json.load(r)
            time.sleep(0.4)  # NCBI allows 3 requests/s without a key
            return out
        except Exception:
            time.sleep(3 * (i + 1))
    raise RuntimeError(url)


def read_fasta(handle):
    name, seq = None, []
    for line in handle:
        line = line.rstrip()
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(seq)
            name, seq = line[1:], []
        elif line:
            seq.append(line)
    if name is not None:
        yield name, "".join(seq)


def write_fasta(path, records):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="\n") as out:
        for name, seq in records:
            out.write(">" + name + "\n")
            for i in range(0, len(seq), 80):
                out.write(seq[i:i + 80] + "\n")


# ---- candidate lists -------------------------------------------------------

def plaseval_candidates():
    table = fetch(PLASEVAL_CSV, RAW / "plaseval" / "Ecoli_samples.csv")
    rows = list(csv.DictReader(open(table, newline=""), delimiter="\t"))
    out = []
    for r in rows:
        r = {k.strip(): v.strip() for k, v in r.items()}
        out.append(dict(source="PlasEval", source_id=r["Assembly_Name"], biosample=r["NCBI BioSample"],
                        species="Ecoli", short_reads=r["Short Read SRA Accession"],
                        long_reads=r["Long Read SRA Accession"], ncbi_assembly=r["GenBank Assembly Accession"]))
    return out


def plasgraph2_candidates():
    table = fetch(PG2_BASE + "all_samples.csv", RAW / "plasgraph2" / "all_samples.csv")
    lookup = RAW / "plasgraph2" / "ncbi_assembly_lookup.tsv"
    rows = [r for r in csv.DictReader(open(table, newline=""))
            if " ".join(r["species"].split()[:2]) in SPECIES]
    seen = {}
    if lookup.exists():
        seen = {r["sample_id"]: r for r in csv.DictReader(open(lookup, newline=""), delimiter="\t")}
    for r in rows:
        s = r["sample_id"]
        if s in seen:
            continue
        acc, level = "", ""
        if s.startswith(("SAM", "ERS", "SRS")):
            ids = eutils_json("esearch.fcgi", db="assembly", term=s + "[BioSample]")["esearchresult"]["idlist"]
            if ids:
                summ = eutils_json("esummary.fcgi", db="assembly", id=",".join(ids))["result"]
                docs = sorted((summ[i] for i in summ["uids"]),
                              key=lambda d: (d["assemblystatus"] != "Complete Genome",
                                             not d["assemblyaccession"].startswith("GCA"),
                                             d["assemblyaccession"]))
                acc, level = docs[0]["assemblyaccession"], docs[0]["assemblystatus"]
        seen[s] = dict(sample_id=s, ncbi_assembly=acc, level=level)
    with open(lookup, "w", newline="") as f:
        w = csv.DictWriter(f, ["sample_id", "ncbi_assembly", "level"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        for s in sorted(seen):
            w.writerow(seen[s])
    out = []
    for r in rows:
        hit = seen[r["sample_id"]]
        if hit["level"] != "Complete Genome":
            continue
        out.append(dict(source="plASgraph2", source_id=r["our_id"], biosample=r["sample_id"],
                        species=SPECIES[" ".join(r["species"].split()[:2])], short_reads=r["short_reads"],
                        long_reads=r["long_reads"], ncbi_assembly=hit["ncbi_assembly"],
                        pg2_dataset=r["dataset"]))
    return out


# ---- per-isolate materialisation -----------------------------------------

def plaseval_files(c):
    zpath = fetch(PLASEVAL_ZIP, RAW / "plaseval" / "Ecoli_assemblies.zip")
    base = f"Ecoli_assemblies/{c['source_id']}/"
    with zipfile.ZipFile(zpath) as z:
        truth_raw = z.read(base + "hybrid.fasta.gz")
        draft_raw = z.read(base + "short_read.fasta.gz")
    truth = []
    for name, seq in read_fasta(io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(truth_raw)))):
        circ = "circular=true" in name
        truth.append(dict(id="hyb" + name.split()[0], seq=seq, circular=circ, title=name))
    draft = [(n.split()[0], s) for n, s in read_fasta(io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(draft_raw))))]
    return truth, draft, [("plaseval_zip", zpath)]


def gfa_segments(path):
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("S\t"):
                parts = line.rstrip("\n").split("\t")
                if parts[2] not in ("", "*"):  # a few graphs carry an empty segment
                    yield parts[1], parts[2]


def ncbi_truth(acc):
    zpath = fetch(DATASETS.format(acc), RAW / "ncbi" / f"{acc}.zip")
    recs = []
    with zipfile.ZipFile(zpath) as z:
        fna = [n for n in z.namelist() if n.endswith(".fna")]
        for n in fna:
            recs += list(read_fasta(io.TextIOWrapper(z.open(n))))
    topo_cache = RAW / "ncbi" / f"{acc}.topology.tsv"
    if topo_cache.exists():
        topo = dict(line.rstrip("\n").split("\t") for line in open(topo_cache))
    else:
        accs = [n.split()[0] for n, _ in recs]
        res = eutils_json("esummary.fcgi", db="nuccore", id=",".join(accs))["result"]
        topo = {res[u]["accessionversion"]: res[u].get("topology", "") for u in res["uids"]}
        with open(topo_cache, "w", newline="\n") as f:
            for k in sorted(topo):
                f.write(f"{k}\t{topo[k]}\n")
    truth = [dict(id=n.split()[0], seq=s, circular=topo.get(n.split()[0]) == "circular", title=n) for n, s in recs]
    return truth, zpath


def plasgraph2_files(c):
    folder = c["pg2_dataset"]
    gfa = fetch(PG2_BASE + f"{folder}/{c['source_id']}-u.gfa.gz", RAW / "plasgraph2" / folder / f"{c['source_id']}-u.gfa.gz")
    draft = list(gfa_segments(gfa))
    truth, zpath = ncbi_truth(c["ncbi_assembly"])
    return truth, draft, [("pg2_gfa", gfa), ("ncbi_zip", zpath)]


def validate_truth(truth):
    """Largest replicon is the chromosome; every replicon must be circular."""
    truth = sorted(truth, key=lambda r: -len(r["seq"]))
    problems = []
    if len(truth[0]["seq"]) < 1_000_000:
        problems.append("chromosome<1Mb")
    n_linear = sum(not r["circular"] for r in truth)
    if n_linear:
        problems.append(f"{n_linear}_noncircular_replicons")
    for i, r in enumerate(truth):
        r["role"] = "chromosome" if i == 0 else "plasmid"
    return truth, problems


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["pilot", "full"], required=True)
    ap.add_argument("--prefetch-jobs", type=int, default=8,
                    help="parallel downloads into data/raw before the main loop (full mode)")
    ap.add_argument("--prefetch-only", action="store_true", help="only fill the download cache")
    args = ap.parse_args()

    cands = plaseval_candidates()
    pe_biosamples = {c["biosample"] for c in cands}
    cands += [c for c in plasgraph2_candidates() if c["biosample"] not in pe_biosamples]
    cands.sort(key=lambda c: (c["species"], c["biosample"]))

    # one fixed shuffle per species; pilot = the first PILOT_N of each, the
    # full cohort walks further down the same order, so the pilot is nested in it
    rng = random.Random(SEED)
    by_sp = {}
    for c in cands:
        by_sp.setdefault(c["species"], []).append(c)
    for sp in by_sp:
        rng.shuffle(by_sp[sp])

    if args.mode == "full" and args.prefetch_jobs > 1:
        # the line here is slow per connection; fill the download cache in parallel
        from concurrent.futures import ThreadPoolExecutor
        pg2 = [c for c in cands if c["source"] == "plASgraph2"]
        jobs = [(PG2_BASE + f"{c['pg2_dataset']}/{c['source_id']}-u.gfa.gz",
                 RAW / "plasgraph2" / c["pg2_dataset"] / f"{c['source_id']}-u.gfa.gz") for c in pg2]
        jobs += [(DATASETS.format(c["ncbi_assembly"]), RAW / "ncbi" / f"{c['ncbi_assembly']}.zip") for c in pg2]
        with ThreadPoolExecutor(args.prefetch_jobs) as ex:
            list(ex.map(lambda j: fetch(*j), jobs))
        print(f"prefetched {len(jobs)} files", flush=True)
        if args.prefetch_only:
            return

    rejects, kept = [], []
    want = PILOT_N if args.mode == "pilot" else None
    for sp in sorted(by_sp):
        n_ok = 0
        for c in by_sp[sp]:
            if want and n_ok >= want.get(sp, 0):
                break
            iso = f"{sp}_{c['biosample']}"
            print(f"[{sp}] {iso} ({c['source']})", flush=True)
            truth, draft, src_files = (plaseval_files if c["source"] == "PlasEval" else plasgraph2_files)(c)
            draft = [(n, s) for n, s in draft if s]  # a few assemblies carry an empty contig
            truth, problems = validate_truth(truth)
            if problems:
                rejects.append(dict(isolate=iso, source=c["source"], reason=";".join(problems)))
                continue
            tpath, dpath = ROOT / "data" / "truth" / f"{iso}.fna", ROOT / "data" / "draft" / f"{iso}.fna"
            npl = 0
            recs = []
            for r in truth:
                if r["role"] == "plasmid":
                    npl += 1
                    rid = f"{iso}|plasmid_{npl}|{r['id']}|circular"
                else:
                    rid = f"{iso}|chromosome|{r['id']}|circular"
                recs.append((rid, r["seq"].upper()))
            write_fasta(tpath, recs)
            write_fasta(dpath, [(f"{iso}_c{n}", s.upper()) for n, s in draft])
            kept.append(dict(
                isolate=iso, species=sp, taxon_group="Enterobacteriaceae" if sp in ENTEROBACTERIACEAE else "non_Enterobacteriaceae",
                biosample=c["biosample"], source=c["source"], source_id=c["source_id"],
                short_reads=c["short_reads"], long_reads=c["long_reads"], ncbi_assembly=c.get("ncbi_assembly", ""),
                truth_source="PlasEval_Unicycler_hybrid" if c["source"] == "PlasEval" else "NCBI_Complete_Genome",
                draft_source="Unicycler_short_read",
                n_truth_plasmids=npl, chromosome_length=len(truth[0]["seq"]),
                n_draft_contigs=len(draft), draft_length=sum(len(s) for _, s in draft),
                truth_fna=tpath.relative_to(ROOT).as_posix(), truth_sha256=sha256(tpath),
                draft_fna=dpath.relative_to(ROOT).as_posix(), draft_sha256=sha256(dpath),
                source_files=";".join(f"{k}={Path(p).relative_to(ROOT).as_posix()}:{sha256(p)}" for k, p in src_files)))
            n_ok += 1
        if want and n_ok < want.get(sp, 0):
            print(f"WARNING: only {n_ok} valid {sp} isolates", file=sys.stderr)

    if args.mode == "full" and len(kept) > FULL_CAP:
        # trim the largest species from the tail of its shuffled order
        while len(kept) > FULL_CAP:
            counts = {}
            for k in kept:
                counts[k["species"]] = counts.get(k["species"], 0) + 1
            big = max(counts, key=counts.get)
            drop = [k for k in kept if k["species"] == big][-1]
            kept.remove(drop)

    name = "manifest_pilot.tsv" if args.mode == "pilot" else "manifest.tsv"
    with open(ROOT / "data" / name, "w", newline="") as f:
        w = csv.DictWriter(f, list(kept[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(kept, key=lambda k: k["isolate"]))
    with open(ROOT / "data" / name.replace(".tsv", "_rejected.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, ["isolate", "source", "reason"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rejects)
    print(f"kept {len(kept)}, rejected {len(rejects)} -> data/{name}")


if __name__ == "__main__":
    main()
