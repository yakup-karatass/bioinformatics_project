#!/usr/bin/env python3
"""Measure how much of the experimental data our own search engine can reach.

The engine finds 20-nt sites with an NGG PAM, no bulges, and at most four
substitutions.  The CRISPR-Bulge datasets are broader than that: they were
built by searching to edit distance 6 and they keep non-NGG PAMs.  Any
off-target outside the engine's reach can never appear in a candidate list, so
the model cannot score it however well it is trained.

This prints that boundary for the training and test sets.  The number belongs
in the report: it is the honest ceiling on recall.

    python3 ml/reachability.py ~/crispr_data
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

OFF_TARGET = "Align.off-target"
READS = "reads"
MISMATCHES = "Align.#Mismatches"
BULGES = "Align.#Bulges"

USECOLS = [OFF_TARGET, READS, MISMATCHES, BULGES]
DTYPES = {OFF_TARGET: "string", READS: "float32", MISMATCHES: "Int8", BULGES: "Int8"}
CHUNK = 500_000

# The repository's own default; model folders are named read_ts_0, so a
# threshold of 0 (any read) is what the published models used.
READ_THRESHOLDS = (0, 100)

DATASETS = {
    "CHANGEseq (egitim)": "CHANGEseq/include_on_targets/CHANGEseq_CR_Lazzarotto_2020_dataset.csv",
    "GUIDEseq (test)": "GUIDEseq/include_on_targets/GUIDEseq_CR_Lazzarotto_2020_dataset.csv",
}


def analyse(name: str, path: Path) -> None:
    print(f"\n{'=' * 72}\n{name}\n{'=' * 72}", flush=True)
    if not path.exists():
        print(f"  YOK: {path}")
        return

    rows = 0
    counts = {t: {"pos": 0, "no_bulge": 0, "mm4": 0, "ngg": 0} for t in READ_THRESHOLDS}
    pam_counter: dict[str, int] = {}

    for chunk in pd.read_csv(path, usecols=USECOLS, dtype=DTYPES, chunksize=CHUNK):
        rows += len(chunk)
        sequence = chunk[OFF_TARGET].fillna("")
        # The last three characters are the PAM in guide orientation.
        pam = sequence.str[-3:]
        is_ngg = pam.str[-2:] == "GG"

        no_bulge = chunk[BULGES].fillna(99) == 0
        few_mm = chunk[MISMATCHES].fillna(99) <= 4

        for threshold in READ_THRESHOLDS:
            positive = chunk[READS].fillna(0) > threshold
            bucket = counts[threshold]
            bucket["pos"] += int(positive.sum())
            bucket["no_bulge"] += int((positive & no_bulge).sum())
            bucket["mm4"] += int((positive & no_bulge & few_mm).sum())
            bucket["ngg"] += int((positive & no_bulge & few_mm & is_ngg).sum())

        # PAM composition of the true off-targets, any read count.
        for value, count in pam[chunk[READS].fillna(0) > 0].str[-2:].value_counts().items():
            pam_counter[value] = pam_counter.get(value, 0) + int(count)

        print(f"  ... {rows:,} satir", end="\r", flush=True)

    print(" " * 40, end="\r")
    print(f"toplam satir: {rows:,}\n")

    for threshold in READ_THRESHOLDS:
        bucket = counts[threshold]
        total = bucket["pos"]
        label = "reads > 0" if threshold == 0 else f"reads > {threshold}"
        print(f"--- pozitif tanimi: {label} ---")
        if not total:
            print("  pozitif yok\n")
            continue
        print(f"  pozitif (gercek off-target) : {total:,}")
        print(f"  + bulge yok                 : {bucket['no_bulge']:,}"
              f"  ({bucket['no_bulge'] / total:.1%})")
        print(f"  + <=4 uyumsuzluk            : {bucket['mm4']:,}"
              f"  ({bucket['mm4'] / total:.1%})")
        print(f"  + NGG PAM  = MOTORUN KAPSAMI: {bucket['ngg']:,}"
              f"  ({bucket['ngg'] / total:.1%})")
        print(f"  ULASILAMAYAN                : {total - bucket['ngg']:,}"
              f"  ({1 - bucket['ngg'] / total:.1%})\n")

    if pam_counter:
        top = sorted(pam_counter.items(), key=lambda kv: -kv[1])[:8]
        shown = sum(pam_counter.values())
        print("gercek off-target'larin PAM dagilimi (son iki baz):")
        for value, count in top:
            print(f"  {value}  {count:>8,}  {count / shown:6.1%}")


def main() -> int:
    if len(sys.argv) != 2:
        print(__doc__)
        return 2
    root = Path(sys.argv[1]).expanduser() / "files" / "datasets"
    if not root.exists():
        print(f"datasets klasoru bulunamadi: {root}")
        return 1
    for name, relative in DATASETS.items():
        analyse(name, root / relative)
    return 0


if __name__ == "__main__":
    sys.exit(main())
