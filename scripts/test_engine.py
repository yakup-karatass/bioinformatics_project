#!/usr/bin/env python3
"""Standalone test of the compiled pybind11 module (no Celery / FastAPI).

    python scripts/test_engine.py --module-dir build --fasta data/fasta/toy.fa
    python scripts/test_engine.py --module-dir build --fasta data/fasta/chr22.fa --repeat 50

Debug tips:  gdb --args python scripts/test_engine.py ...
             valgrind --leak-check=full python scripts/test_engine.py --repeat 3   (toy only; slow)
"""
import argparse
import json
import resource
import sys
import time
from pathlib import Path

GUIDE = "GAGTCCGAGCAGAAGAAGAA"


def rss_mb() -> float:
    with open("/proc/self/statm") as f:
        return int(f.read().split()[1]) * resource.getpagesize() / 1e6


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--module-dir", required=True, help="dir containing crispr_engine*.so")
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--index-dir", default="data/index_test")
    ap.add_argument("--repeat", type=int, default=20, help="repeated searches for leak check")
    ap.add_argument("--rebuild", action="store_true")
    a = ap.parse_args()

    sys.path.insert(0, str(Path(a.module_dir).resolve()))
    import crispr_engine as ce

    idx = Path(a.index_dir)
    print(f"[start] rss={rss_mb():.0f} MB")

    if a.rebuild or not (idx / "index.fm").exists():
        t = time.perf_counter()
        ce.build_index(a.fasta, str(idx))
        print(f"[build_index] {time.perf_counter() - t:.1f}s  rss={rss_mb():.0f} MB "
              f"(peak {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e3:.0f} MB)")

    t = time.perf_counter()
    ce.load_index(str(idx))
    print(f"[load_index] {time.perf_counter() - t:.1f}s  rss={rss_mb():.0f} MB")

    t = time.perf_counter()
    hits = ce.search_offtargets(GUIDE, 3)
    assert len(hits) == len({(h['chrom'], h['start'], h['strand']) for h in hits}), 'duplicate hits'
    print(f"[search k=3] {len(hits)} hits in {time.perf_counter() - t:.3f}s")
    for h in hits[:15]:
        print("  ", h)

    # --- input validation must raise, not crash
    for bad in [("ACGT", 3), (GUIDE.replace("A", "N", 1), 3), (GUIDE, 9), (GUIDE, -1)]:
        try:
            ce.search_offtargets(*bad)
            print(f"FAIL: no error for {bad}")
            return 1
        except ValueError:
            pass
    print("[validation] OK")

    # --- ground truth (toy FASTA only)
    truth_file = Path(a.fasta).with_suffix(".truth.json")
    if truth_file.exists():
        sites = json.loads(truth_file.read_text())["sites"]
        key = lambda h: (h["chrom"], h["start"], h["strand"], h["mismatches"])
        want3 = {key(s) for s in sites if s["valid_pam"] and s["mismatches"] <= 3}
        got3 = {key(h) for h in hits}
        assert got3 == want3, f"k=3 mismatch\n missing={want3 - got3}\n extra={got3 - want3}"
        print(f"[truth k=3] OK ({len(want3)} expected sites)")

        t = time.perf_counter()
        hits4 = ce.search_offtargets(GUIDE, 4)
        assert len(hits4) == len({(h['chrom'], h['start'], h['strand']) for h in hits4}), 'duplicate hits at k=4'
        got4 = {key(h) for h in hits4}
        want4 = {key(s) for s in sites if s["valid_pam"] and s["mismatches"] <= 4}
        assert got4 == want4, f"k=4 mismatch\n missing={want4 - got4}\n extra={got4 - want4}"
        print(f"[truth k=4] OK ({len(want4)} sites, {time.perf_counter() - t:.2f}s)")

    # --- leak check: RSS should plateau
    base = rss_mb()
    for i in range(a.repeat):
        ce.search_offtargets(GUIDE, 3)
    drift = rss_mb() - base
    print(f"[leak check] {a.repeat} searches, rss drift = {drift:+.1f} MB")
    if drift > 50:
        print("WARNING: RSS grew >50 MB - investigate")
        return 1

    print("ALL OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
