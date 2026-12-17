#!/usr/bin/env python3
"""Download one big file in parallel byte ranges, resuming each part.

The line here drops long connections, so every part retries on its own.
usage: python env/fetch_parallel.py URL OUT [--parts 12] [--md5 HEX]
"""
import argparse, hashlib, os, sys, time, urllib.request
from concurrent.futures import ThreadPoolExecutor


def size_of(url):
    req = urllib.request.Request(url, method="HEAD")
    with urllib.request.urlopen(req, timeout=60) as r:
        return int(r.headers["Content-Length"]), r.geturl()


def get_part(url, path, start, end):
    want = end - start + 1
    for attempt in range(200):
        have = os.path.getsize(path) if os.path.exists(path) else 0
        if have >= want:
            return
        req = urllib.request.Request(url, headers={"Range": f"bytes={start + have}-{end}"})
        try:
            with urllib.request.urlopen(req, timeout=60) as r, open(path, "ab") as fh:
                while True:
                    buf = r.read(1 << 16)
                    if not buf:
                        break
                    fh.write(buf)
        except Exception as e:
            time.sleep(min(30, 2 + attempt))
    raise RuntimeError(f"part {path} gave up")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("url")
    ap.add_argument("out")
    ap.add_argument("--parts", type=int, default=12)
    ap.add_argument("--md5")
    a = ap.parse_args()
    if os.path.exists(a.out):
        print("exists", a.out)
        return
    total, url = size_of(a.url)
    step = -(-total // a.parts)
    parts = [(f"{a.out}.part{i:03d}", i * step, min(total, (i + 1) * step) - 1) for i in range(a.parts)]
    with ThreadPoolExecutor(a.parts) as ex:
        list(ex.map(lambda p: get_part(url, *p), parts))
    md5 = hashlib.md5()
    with open(a.out + ".tmp", "wb") as out:
        for p, _, _ in parts:
            with open(p, "rb") as fh:
                for buf in iter(lambda: fh.read(1 << 20), b""):
                    md5.update(buf)
                    out.write(buf)
    if a.md5 and md5.hexdigest() != a.md5:
        sys.exit(f"md5 mismatch {md5.hexdigest()} != {a.md5}")
    os.replace(a.out + ".tmp", a.out)
    for p, _, _ in parts:
        os.remove(p)
    print("ok", a.out, total, md5.hexdigest())


if __name__ == "__main__":
    main()
