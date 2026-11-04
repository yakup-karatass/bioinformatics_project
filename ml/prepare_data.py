#!/usr/bin/env python3
"""Turn the CRISPR-Bulge CSVs into encoded arrays for model training.

Scope: the rows kept here are exactly the ones our own search engine can
produce — no bulges, at most four substitutions, NGG PAM.  Training on the
full file would teach the model about sites it will never be asked to score,
and would make the reported performance incomparable to what the platform
actually does.  ml/reachability.py measures what this filter discards.

Each kept row is encoded as a 20x16 matrix: one position per spacer base, and
at each position a one-hot over the sixteen possible (guide base, target base)
pairs.  The diagonal pairs are matches; the rest carry mismatch identity,
which is the information the MIT score throws away.  The PAM is not encoded:
after the NGG filter only its first base varies, and CFD ignores that base.

MIT and CFD are computed for every row from worker/scoring.py, so the model
can be compared against both baselines on identical rows.

    python3 ml/prepare_data.py ~/crispr_data

Writes ml/data/{train,val,test}.npz plus a summary.json.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "worker"))
import scoring  # noqa: E402  (worker/scoring.py: MIT + CFD)

SG_RNA = "sgRNA"
OFF_TARGET = "Align.off-target"
ALIGNED_SG_RNA = "Align.sgRNA"
READS = "reads"
MISMATCHES = "Align.#Mismatches"
BULGES = "Align.#Bulges"
CHROM = "chrom"
START = "Align.chromStart"
END = "Align.chromEnd"

# Coordinates are kept so chromatin accessibility can be joined onto each row
# later; they are not model inputs.
USECOLS = [SG_RNA, ALIGNED_SG_RNA, OFF_TARGET, READS, MISMATCHES, BULGES,
           CHROM, START, END]
DTYPES = {
    SG_RNA: "string",
    ALIGNED_SG_RNA: "string",
    OFF_TARGET: "string",
    READS: "float32",
    MISMATCHES: "Int8",
    BULGES: "Int8",
    CHROM: "string",
    START: "int64",
    END: "int64",
}
CHUNK = 500_000

SPACER_LENGTH = 20
BASES = "ACGT"
BASE_INDEX = {base: i for i, base in enumerate(BASES)}
PAIR_CHANNELS = 16

# Any read counts as a real off-target.  The published CRISPR-Bulge models use
# the same threshold (their model directories are named read_ts_0).
READ_THRESHOLD = 0
VALIDATION_FRACTION = 0.2
SEED = 10  # same seed the CRISPR-Bulge repository uses for its sgRNA shuffle

TRAIN_CSV = "CHANGEseq/include_on_targets/CHANGEseq_CR_Lazzarotto_2020_dataset.csv"
TEST_CSV = "GUIDEseq/include_on_targets/GUIDEseq_CR_Lazzarotto_2020_dataset.csv"


def load_reachable(path: Path, name: str) -> pd.DataFrame:
    """Read one CSV in chunks, keeping only engine-reachable rows."""
    kept: list[pd.DataFrame] = []
    total = 0
    for chunk in pd.read_csv(path, usecols=USECOLS, dtype=DTYPES, chunksize=CHUNK):
        total += len(chunk)
        target = chunk[OFF_TARGET].fillna("")
        guide = chunk[ALIGNED_SG_RNA].fillna("")
        mask = (
            (chunk[BULGES].fillna(99) == 0)
            & (chunk[MISMATCHES].fillna(99) <= 4)
            & (target.str.len() == 23)
            & (guide.str.len() == 23)
            & (target.str[-2:] == "GG")
            & (~target.str[:SPACER_LENGTH].str.contains("[^ACGT]", regex=True))
            & (~guide.str[:SPACER_LENGTH].str.contains("[^ACGT]", regex=True))
        )
        if mask.any():
            kept.append(chunk.loc[mask].copy())
        print(f"  {name}: {total:,} satir tarandi", end="\r", flush=True)

    print(" " * 50, end="\r")
    frame = pd.concat(kept, ignore_index=True) if kept else pd.DataFrame(columns=USECOLS)
    print(f"  {name}: {total:,} satirdan {len(frame):,} tanesi motorun kapsaminda")
    return frame


def encode(frame: pd.DataFrame) -> np.ndarray:
    """Encode (guide, target) spacer pairs as an N x 20 x 16 float32 array."""
    guides = frame[ALIGNED_SG_RNA].str[:SPACER_LENGTH].to_numpy(dtype=str)
    targets = frame[OFF_TARGET].str[:SPACER_LENGTH].to_numpy(dtype=str)

    guide_codes = np.frombuffer("".join(guides).encode(), dtype="S1").reshape(-1, SPACER_LENGTH)
    target_codes = np.frombuffer("".join(targets).encode(), dtype="S1").reshape(-1, SPACER_LENGTH)

    lookup = np.full(256, -1, dtype=np.int8)
    for base, index in BASE_INDEX.items():
        lookup[ord(base)] = index
    guide_index = lookup[guide_codes.view(np.uint8)]
    target_index = lookup[target_codes.view(np.uint8)]
    if (guide_index < 0).any() or (target_index < 0).any():
        raise ValueError("kodlanamayan baz bulundu; filtre kacirmis")

    pair = guide_index.astype(np.int32) * 4 + target_index.astype(np.int32)
    encoded = np.zeros((len(frame), SPACER_LENGTH, PAIR_CHANNELS), dtype=np.float32)
    rows = np.arange(len(frame))[:, None]
    positions = np.arange(SPACER_LENGTH)[None, :]
    encoded[rows, positions, pair] = 1.0
    return encoded


def baseline_scores(frame: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    """MIT and CFD for every row, from the project's own scoring module."""
    mit = np.empty(len(frame), dtype=np.float32)
    cfd = np.empty(len(frame), dtype=np.float32)
    guides = frame[ALIGNED_SG_RNA].str[:SPACER_LENGTH].tolist()
    targets_full = frame[OFF_TARGET].tolist()
    for i, (guide, target_full) in enumerate(zip(guides, targets_full)):
        target = target_full[:SPACER_LENGTH]
        pam = target_full[SPACER_LENGTH:SPACER_LENGTH + 3]
        mit[i] = scoring.mit_score(guide, target)
        cfd[i] = scoring.cfd_score(guide, target, pam)
    return mit, cfd


def save(path: Path, frame: pd.DataFrame, encoded: np.ndarray) -> dict:
    labels = (frame[READS].to_numpy(dtype=np.float32) > READ_THRESHOLD).astype(np.int8)
    mit, cfd = baseline_scores(frame)
    guide_codes, guide_names = pd.factorize(frame[SG_RNA])
    np.savez_compressed(
        path,
        X=encoded,
        y=labels,
        reads=frame[READS].to_numpy(dtype=np.float32),
        mismatches=frame[MISMATCHES].to_numpy(dtype=np.int8),
        mit=mit,
        cfd=cfd,
        chrom=frame[CHROM].to_numpy(dtype=object),
        start=frame[START].to_numpy(dtype=np.int64),
        end=frame[END].to_numpy(dtype=np.int64),
        guide_id=guide_codes.astype(np.int16),
        guide_names=np.array(guide_names, dtype=object),
    )
    positives = int(labels.sum())
    summary = {
        "rows": len(frame),
        "positives": positives,
        "negatives": len(frame) - positives,
        "positive_rate": round(positives / len(frame), 6) if len(frame) else 0.0,
        "guides": int(frame[SG_RNA].nunique()),
        "file_mb": round(path.stat().st_size / 1e6, 1),
    }
    print(f"  {path.name}: {summary['rows']:,} satir, {positives:,} pozitif "
          f"({summary['positive_rate']:.1%}), {summary['guides']} rehber, "
          f"{summary['file_mb']} MB")
    return summary


def main() -> int:
    if len(sys.argv) != 2:
        print(__doc__)
        return 2
    root = Path(sys.argv[1]).expanduser() / "files" / "datasets"
    if not root.exists():
        print(f"datasets klasoru bulunamadi: {root}")
        return 1

    out_dir = REPO_ROOT / "ml" / "data"
    out_dir.mkdir(parents=True, exist_ok=True)

    print("CHANGE-seq okunuyor (egitim + dogrulama)")
    train_all = load_reachable(root / TRAIN_CSV, "CHANGEseq")
    print("GUIDE-seq okunuyor (bagimsiz test)")
    test = load_reachable(root / TEST_CSV, "GUIDEseq")

    if train_all.empty or test.empty:
        print("filtre sonrasi veri kalmadi; durduruldu")
        return 1

    # Split by guide, never by row: the same guide in train and validation
    # would let the model memorise the guide instead of learning the rule.
    guides = sorted(train_all[SG_RNA].unique())
    rng = np.random.default_rng(SEED)
    rng.shuffle(guides)
    cut = max(1, int(len(guides) * VALIDATION_FRACTION))
    val_guides = set(guides[:cut])
    is_val = train_all[SG_RNA].isin(val_guides)
    train, val = train_all.loc[~is_val].copy(), train_all.loc[is_val].copy()

    shared = sorted(set(test[SG_RNA].unique()) & set(train_all[SG_RNA].unique()))

    print("\nkodlaniyor ve yaziliyor")
    summary = {
        "source": "CRISPR-Bulge (Yaish & Orenstein 2024), CHANGE-seq + GUIDE-seq",
        "filter": "0 bulge, <=4 mismatches, NGG PAM, 23-nt alignment, ACGT only",
        "label": f"reads > {READ_THRESHOLD}",
        "encoding": "20 positions x 16 (guide base, target base) pair one-hot",
        "seed": SEED,
        "splits": {},
        "guides_shared_between_train_and_test": len(shared),
    }
    for name, frame in (("train", train), ("val", val), ("test", test)):
        summary["splits"][name] = save(out_dir / f"{name}.npz", frame, encode(frame))

    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2))

    print(f"\nyazildi: {out_dir}")
    if shared:
        print(f"\nDIKKAT: {len(shared)} rehber hem CHANGE-seq hem GUIDE-seq'te var.")
        print("Test seti farkli bir deneysel yontemden geliyor, ama ayni rehberleri")
        print("iceriyor. Raporda belirt; istersen bu rehberleri egitimden cikarip")
        print("daha kati bir degerlendirme de yapabilirsin.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
