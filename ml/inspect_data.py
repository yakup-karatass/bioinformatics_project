#!/usr/bin/env python3
"""Report what is actually inside the CRISPR-Bulge datasets.

Run this before preparing training data.  It makes no decisions and writes
nothing; it prints the composition of each dataset so the preparation choices
(which rows the engine can reach, how to split, what to encode) are made
against the real file rather than an assumed format.

The CSVs are hundreds of megabytes and expand several-fold in memory as
pandas objects, so every pass here is chunked and reads only the columns it
needs.  Peak memory stays well under a gigabyte.

    python3 ml/inspect_data.py ~/crispr_data
"""
from __future__ import annotations

import sys
from collections import Counter
from pathlib import Path

import pandas as pd

# Column names, taken from OT_deep_score_src/general_utilities.py in the
# CRISPR-Bulge repository.
SG_RNA = "sgRNA"
ALIGNED_SG_RNA = "Align.sgRNA"
ALIGNED_OFF_TARGET = "Align.off-target"
READS = "reads"
LABEL = "label"
MISMATCHES = "Align.#Mismatches"
BULGES = "Align.#Bulges"

WANTED = [SG_RNA, ALIGNED_SG_RNA, ALIGNED_OFF_TARGET, READS, LABEL, MISMATCHES, BULGES]
DTYPES = {
    SG_RNA: "string",
    ALIGNED_SG_RNA: "string",
    ALIGNED_OFF_TARGET: "string",
    LABEL: "Int8",
    MISMATCHES: "Int8",
    BULGES: "Int8",
    READS: "float32",
}
CHUNK = 400_000

DATASETS = {
    "CHANGEseq": "CHANGEseq/include_on_targets/CHANGEseq_CR_Lazzarotto_2020_dataset.csv",
    "GUIDEseq": "GUIDEseq/include_on_targets/GUIDEseq_CR_Lazzarotto_2020_dataset.csv",
    "NewGUIDEseq": "NewGUIDEseq/include_on_targets/NewGUIDEseq_CR_Lazzarotto_2020_dataset.csv",
    "FullGUIDEseq": "FullGUIDEseq/include_on_targets/FullGUIDEseq_CR_Lazzarotto_2020_dataset.csv",
}


def describe(name: str, path: Path) -> None:
    print(f"\n{'=' * 70}\n{name}\n{'=' * 70}", flush=True)
    if not path.exists():
        print(f"  YOK: {path}")
        return
    print(f"dosya           : {path.stat().st_size / 1e6:,.0f} MB", flush=True)

    header = pd.read_csv(path, nrows=0)
    columns = list(header.columns)
    print(f"kolonlar        : {columns}", flush=True)
    usecols = [c for c in WANTED if c in columns]
    dtypes = {c: DTYPES[c] for c in usecols}

    rows = 0
    guides: set[str] = set()
    labels: Counter[int] = Counter()
    mismatches: Counter[int] = Counter()
    bulges: Counter[int] = Counter()
    lengths: Counter[int] = Counter()
    alphabet: set[str] = set()
    reads_positive = 0
    reads_max = 0.0
    reachable_rows = 0
    reachable_positive = 0
    sample: pd.DataFrame | None = None

    for chunk in pd.read_csv(path, usecols=usecols, dtype=dtypes, chunksize=CHUNK):
        rows += len(chunk)
        if sample is None:
            sample = chunk.head(5).copy()
        if SG_RNA in chunk:
            guides.update(chunk[SG_RNA].dropna().unique().tolist())
        if LABEL in chunk:
            labels.update(chunk[LABEL].dropna().astype(int).value_counts().to_dict())
        if MISMATCHES in chunk:
            mismatches.update(chunk[MISMATCHES].dropna().astype(int).value_counts().to_dict())
        if BULGES in chunk:
            bulges.update(chunk[BULGES].dropna().astype(int).value_counts().to_dict())
        if READS in chunk:
            positive = chunk[READS] > 0
            reads_positive += int(positive.sum())
            if positive.any():
                reads_max = max(reads_max, float(chunk.loc[positive, READS].max()))
        if ALIGNED_OFF_TARGET in chunk:
            text = chunk[ALIGNED_OFF_TARGET].dropna()
            lengths.update(text.str.len().value_counts().to_dict())
            if len(alphabet) < 12:
                alphabet.update("".join(text.head(5000)))
        if BULGES in chunk and MISMATCHES in chunk:
            mask = (chunk[BULGES] == 0) & (chunk[MISMATCHES] <= 4)
            reachable_rows += int(mask.sum())
            if LABEL in chunk:
                reachable_positive += int((chunk[LABEL] == 1).loc[mask].sum())
        print(f"  ... {rows:,} satir okundu", end="\r", flush=True)

    print(" " * 40, end="\r")
    print(f"satir           : {rows:,}")
    print(f"benzersiz sgRNA : {len(guides)}")

    positives = labels.get(1, 0)
    if labels:
        print(f"etiket dagilimi : {dict(sorted(labels.items()))}")
        print(f"pozitif orani   : {positives / rows:.4%}")
        print(f"dengesizlik     : 1 pozitife {(rows - positives) / max(positives, 1):,.0f} negatif")
    if reads_positive:
        print(f"reads > 0       : {reads_positive:,}  (en yuksek {reads_max:,.0f})")
    if mismatches:
        print(f"uyumsuzluk      : {dict(sorted(mismatches.items()))}")
    if bulges:
        print(f"bulge           : {dict(sorted(bulges.items()))}")

    if reachable_rows:
        print("\nmotorun bulabilecegi alt kume (0 bulge, <=4 uyumsuzluk):")
        print(f"  satir         : {reachable_rows:,} / {rows:,}  ({reachable_rows / rows:.1%})")
        if positives:
            print(f"  pozitif       : {reachable_positive:,} / {positives:,}"
                  f"  ({reachable_positive / positives:.1%})")
            print(f"  KAYIP pozitif : {positives - reachable_positive:,}")

    if lengths:
        print(f"\ndizi uzunluklari: {dict(sorted(lengths.items()))}")
        print(f"alfabe          : {sorted(alphabet)}")

    if sample is not None:
        print("\nornek satirlar:")
        with pd.option_context("display.width", 200, "display.max_colwidth", 30):
            print(sample.to_string(index=False))


def main() -> int:
    if len(sys.argv) != 2:
        print(__doc__)
        return 2
    root = Path(sys.argv[1]).expanduser() / "files" / "datasets"
    if not root.exists():
        print(f"datasets klasoru bulunamadi: {root}")
        return 1

    print(f"kok: {root}")
    for name, relative in DATASETS.items():
        describe(name, root / relative)
    return 0


if __name__ == "__main__":
    sys.exit(main())
