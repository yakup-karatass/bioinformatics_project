#!/usr/bin/env python3
"""Prepare a small FASTA that fits a 16 GB machine.

    python scripts/prepare_fasta.py chr22   # downloads hg38 chr22 (~51 Mb) -> data/fasta/chr22.fa
    python scripts/prepare_fasta.py toy     # 2 random contigs (~4 Mb) with planted sites -> data/fasta/toy.fa
                                            # + data/fasta/toy.truth.json (ground truth for test_engine.py)
"""
import gzip
import json
import random
import shutil
import sys
import urllib.request
from pathlib import Path

OUT = Path(__file__).resolve().parent.parent / "data" / "fasta"
CHR22_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr22.fa.gz"
GUIDE = "GAGTCCGAGCAGAAGAAGAA"  # EMX1 guide used in tests
COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def mutate(seq: str, positions: list[int]) -> str:
    s = list(seq)
    for p in positions:
        s[p] = next(b for b in "ACGT" if b != s[p])  # deterministic substitution
    return "".join(s)


def download_chr22() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    gz, fa = OUT / "chr22.fa.gz", OUT / "chr22.fa"
    print(f"downloading {CHR22_URL}")
    urllib.request.urlretrieve(CHR22_URL, gz)
    with gzip.open(gz, "rb") as fi, open(fa, "wb") as fo:
        shutil.copyfileobj(fi, fo)
    gz.unlink()
    print(f"wrote {fa} ({fa.stat().st_size / 1e6:.1f} MB)")


def make_toy(contig_len: int = 2_000_000, seed: int = 7) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rng = random.Random(seed)
    contigs = {n: [rng.choice("ACGT") for _ in range(contig_len)] for n in ("toy1", "toy2")}

    # (contig, pos, strand, mismatch positions in guide, PAM as seen in guide orientation, expected?)
    plan = [
        ("toy1", 100_000, "+", [], "AGG", True),
        ("toy1", 300_000, "+", [3, 11], "CGG", True),
        ("toy1", 500_000, "-", [], "TGG", True),
        ("toy2", 100_000, "-", [0, 9, 17], "GGG", True),
        ("toy2", 300_000, "+", [2, 8, 14, 19], "AGG", False),   # 4 mm: only with max_mismatch=4
        ("toy2", 500_000, "+", [], "TAG", False),               # exact but bad PAM -> never reported
        ("toy2", 700_000, "-", [5], "AAG", False),              # bad PAM on '-' strand
    ]
    truth = []
    for contig, pos, strand, mms, pam, _ in plan:
        site = mutate(GUIDE, mms)
        if strand == "+":
            ins, start = site + pam, pos
        else:
            ins, start = revcomp(site + pam), pos + 3  # window follows the 3-nt CCN
        contigs[contig][pos:pos + len(ins)] = list(ins)
        pam_ok = pam[1:] == "GG"
        truth.append({"chrom": contig, "start": start, "strand": strand,
                      "mismatches": len(mms), "pam": pam, "valid_pam": pam_ok})

    with open(OUT / "toy.fa", "w") as f:
        for name, seq in contigs.items():
            s = "".join(seq)
            f.write(f">{name} toy contig\n")
            for i in range(0, len(s), 60):
                f.write(s[i:i + 60] + "\n")
    (OUT / "toy.truth.json").write_text(json.dumps({"guide": GUIDE, "sites": truth}, indent=2))
    print(f"wrote {OUT / 'toy.fa'} and toy.truth.json")


if __name__ == "__main__":
    {"chr22": download_chr22, "toy": make_toy}.get(sys.argv[1] if len(sys.argv) > 1 else "", lambda: sys.exit(__doc__))()
