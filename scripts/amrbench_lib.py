# helpers shared by steps 03 to 06
# k-mer code, and readers for the tool output
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
K = 21
TAU = 0.80

_CODE = np.full(256, 4, dtype=np.uint8)
for i, b in enumerate(b"ACGT"):
    _CODE[b] = i
    _CODE[b + 32] = i  # lower case


def read_fasta(path):
    out, name, seq = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    out[name] = "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if name is not None:
        out[name] = "".join(seq)
    return out


def kmers(seq, circular=False, k=K):
    # sorted canonical k-mers, two bits a base
    if circular and len(seq) >= k:
        seq = seq + seq[:k - 1]
    a = _CODE[np.frombuffer(seq.encode(), dtype=np.uint8)]
    n = len(a) - k + 1
    if n <= 0:
        return np.empty(0, dtype=np.uint64)
    # drop any window with an N
    bad = (a == 4).astype(np.int32)
    badwin = np.convolve(bad, np.ones(k, dtype=np.int32), "valid") > 0
    a64 = np.where(a == 4, 0, a).astype(np.uint64)
    rc64 = (3 - a64)
    fwd = np.zeros(n, dtype=np.uint64)
    rev = np.zeros(n, dtype=np.uint64)
    for j in range(k):
        fwd |= a64[j:j + n] << np.uint64(2 * (k - 1 - j))
        rev |= rc64[j:j + n] << np.uint64(2 * j)
    can = np.minimum(fwd, rev)[~badwin]
    return np.unique(can)


def n_shared(a, b):
    return int(np.intersect1d(a, b, assume_unique=True).size)


def n50(lengths):
    s = sorted(lengths, reverse=True)
    half, acc = sum(s) / 2, 0
    for x in s:
        acc += x
        if acc >= half:
            return x
    return 0


################## tool output ##################

def read_contig_report(path):
    df = pd.read_csv(path, sep="\t", dtype=str)
    df["size"] = df["size"].astype(int)
    return df


def read_mobtyper(path):
    if not Path(path).exists() or Path(path).stat().st_size == 0:
        return pd.DataFrame()
    return pd.read_csv(path, sep="\t", dtype=str)


def has_marker(value):
    return isinstance(value, str) and value.strip() not in ("", "-", "nan")


def read_amrfinder(path):
    # acquired genes only, no point mutations
    df = pd.read_csv(path, sep="\t", dtype=str)
    # names changed between version 3 and 4
    ren = {"Gene symbol": "Element symbol", "Sequence name": "Element name",
           "Element type": "Type", "Element subtype": "Subtype"}
    df = df.rename(columns={k: v for k, v in ren.items() if k in df.columns})
    # an internal stop means a broken gene
    df = df[(df["Type"] == "AMR") & (df["Subtype"] == "AMR") & (df["Method"] != "INTERNAL_STOP")].copy()
    df["Start"] = df["Start"].astype(int)
    df["Stop"] = df["Stop"].astype(int)
    return df[["Contig id", "Start", "Stop", "Strand", "Element symbol", "Class", "Subclass", "Method"]].reset_index(drop=True)


PAF_COLS = ["q", "qlen", "qs", "qe", "strand", "t", "tlen", "ts", "te", "match", "alnlen", "mapq"]


def read_paf(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            rows.append(p[:12])
    df = pd.DataFrame(rows, columns=PAF_COLS)
    for c in ["qlen", "qs", "qe", "tlen", "ts", "te", "match", "alnlen", "mapq"]:
        df[c] = df[c].astype(int)
    return df


def read_is_blast(path):
    cols = ["q", "s", "pident", "length", "qs", "qe", "ss", "se", "evalue", "bits", "slen"]
    if Path(path).stat().st_size == 0:
        return pd.DataFrame(columns=cols)
    return pd.read_csv(path, sep="\t", names=cols)


def count_is_elements(hits, min_frac=0.5):
    # IS and transposon hits a contig carries
    # hits over half the element, overlaps merged
    h = hits[hits["length"] >= min_frac * hits["slen"]].copy()
    out = {}
    for q, g in h.groupby("q"):
        iv = sorted((min(a, b), max(a, b)) for a, b in zip(g.qs, g.qe))
        n, end = 0, -1
        for s, e in iv:
            if s > end:
                n += 1
                end = e
            else:
                end = max(end, e)
        out[q] = n
    return out
