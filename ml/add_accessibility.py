#!/usr/bin/env python3
"""Join chromatin accessibility onto each candidate site and test whether it
adds anything to the sequence-only scores.

The question this answers is the one the project rests on: CFD and the neural
network both read sequence alone, so if accessibility carries independent
information, adding it should raise AUPRC on in-cellula data.  It should not
help on CHANGE-seq, which was run on naked DNA in a tube -- that contrast is
itself the control.

Accessibility is read as the mean bigWig signal over a window centred on the
site, then log1p-transformed because the signal is heavily skewed.  Sites on
contigs absent from the track, or with no data, get 0.

    python3 ml/add_accessibility.py ml/encode/ENCFF978UJN.bigWig

Rewrites the npz files with an `accessibility` array and prints the analysis.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pyBigWig
from scipy.stats import mannwhitneyu
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.preprocessing import StandardScaler

DATA_DIR = Path(__file__).resolve().parent / "data"
MODEL_DIR = Path(__file__).resolve().parent / "models"
SPLITS = ("train", "val", "test")
FLANK = 250  # accessibility is regional; ATAC/DNase peaks run a few hundred bp


def read_signal(bigwig, chrom: str, start: int, end: int, flank: int) -> float:
    """Mean signal over the site plus flanks, or 0 where the track has none."""
    length = bigwig.chroms().get(chrom)
    if length is None:
        return 0.0
    left = max(0, int(start) - flank)
    right = min(length, int(end) + flank)
    if right <= left:
        return 0.0
    try:
        value = bigwig.stats(chrom, left, right, type="mean")[0]
    except (RuntimeError, OverflowError):
        return 0.0
    return 0.0 if value is None or not np.isfinite(value) else float(value)


def annotate(path: Path, bigwig, flank: int) -> dict:
    data = {key: value for key, value in np.load(path, allow_pickle=True).items()}
    chroms = data["chrom"]
    starts = data["start"]
    ends = data["end"]

    raw = np.empty(len(chroms), dtype=np.float32)
    for i in range(len(chroms)):
        raw[i] = read_signal(bigwig, str(chroms[i]), starts[i], ends[i], flank)
        if i % 2000 == 0:
            print(f"    {i:,}/{len(chroms):,}", end="\r", flush=True)
    print(" " * 30, end="\r")

    data["accessibility"] = np.log1p(raw).astype(np.float32)
    np.savez_compressed(path, **data)

    covered = float((raw > 0).mean())
    print(f"  {path.name}: {len(raw):,} satir, %{covered * 100:.1f} sinyal var, "
          f"ortalama {raw.mean():.3f}")
    return {"rows": len(raw), "covered": round(covered, 4),
            "mean_raw_signal": round(float(raw.mean()), 4)}


def separation(name: str, labels: np.ndarray, values: np.ndarray) -> dict:
    """Is accessibility higher at real off-targets than at the rest?"""
    positive = values[labels == 1]
    negative = values[labels == 0]
    if not len(positive) or not len(negative):
        return {}
    statistic, pvalue = mannwhitneyu(positive, negative, alternative="greater")
    ratio = float(np.expm1(positive.mean()) / max(np.expm1(negative.mean()), 1e-9))
    print(f"  {name:<22} pozitif {positive.mean():.4f}  negatif {negative.mean():.4f}"
          f"  oran {ratio:5.2f}x  p={pvalue:.2e}")
    return {"positive_mean": round(float(positive.mean()), 4),
            "negative_mean": round(float(negative.mean()), 4),
            "ratio": round(ratio, 3),
            "mannwhitney_p": float(pvalue)}


def to_logodds(scores: np.ndarray) -> np.ndarray:
    """Map a bounded score onto the log-odds scale.

    CFD and the network both output something like a probability, often close
    to 0 or 1.  A linear combiner on that scale wastes most of its range on
    the saturated ends, so the scores are stretched before combining.
    """
    clipped = np.clip(scores.astype(np.float64), 1e-6, 1 - 1e-6)
    return np.log(clipped / (1 - clipped))


def combine_cv_interaction(name: str, base: np.ndarray, extra: np.ndarray,
                           mismatches: np.ndarray, labels: np.ndarray,
                           groups: np.ndarray, threshold: int = 3) -> dict:
    """Like combine_cv, but lets accessibility act only where binding is weak.

    The stratified result says accessibility carries nothing at two mismatches
    and something at three or four.  A plain additive combiner cannot express
    that: it fits one weight for accessibility across every row.  Adding the
    product of accessibility and a weak-binding indicator gives the fit a way
    to switch the feature on only where the data says it belongs.

    The fitted accessibility coefficients are reported, because a weight near
    zero is itself the answer: the combiner looked at the feature and declined
    to use it.
    """
    weak = (mismatches >= threshold).astype(np.float64)
    features = np.column_stack([to_logodds(base), extra, extra * weak])

    predictions = np.zeros(len(labels), dtype=np.float64)
    coefficients = []
    for held_out in np.unique(groups):
        test_mask = groups == held_out
        train_mask = ~test_mask
        positives = labels[train_mask].sum()
        if positives == 0 or positives == train_mask.sum():
            predictions[test_mask] = base[test_mask]
            continue
        scaler = StandardScaler().fit(features[train_mask])
        model = LogisticRegression(max_iter=1000, class_weight="balanced")
        model.fit(scaler.transform(features[train_mask]), labels[train_mask])
        predictions[test_mask] = model.predict_proba(
            scaler.transform(features[test_mask]))[:, 1]
        coefficients.append(model.coef_[0])

    mean_coef = np.mean(coefficients, axis=0) if coefficients else np.zeros(3)
    alone = average_precision_score(labels, base)
    together = average_precision_score(labels, predictions)
    print(f"  {name:<22} tek basina {alone:.4f}  +etkilesim {together:.4f}"
          f"  fark {together - alone:+.4f}")
    print(f"  {'':<22} katsayilar: skor {mean_coef[0]:+.3f}  "
          f"erisim {mean_coef[1]:+.3f}  erisim x zayif-baglanma {mean_coef[2]:+.3f}")
    return {"alone": round(float(alone), 4),
            "with_interaction": round(float(together), 4),
            "delta": round(float(together - alone), 4),
            "coef_score": round(float(mean_coef[0]), 4),
            "coef_accessibility": round(float(mean_coef[1]), 4),
            "coef_interaction": round(float(mean_coef[2]), 4)}


def combine_cv(name: str, base: np.ndarray, extra: np.ndarray,
               labels: np.ndarray, groups: np.ndarray) -> dict:
    """Does base + accessibility beat base alone, inside the cellular data?

    The combiner cannot be fitted on CHANGE-seq: that assay ran on naked DNA,
    so accessibility is uninformative there and the fit would simply zero its
    weight.  Instead it is cross-validated across GUIDE-seq guides -- every
    prediction comes from a model that never saw that guide -- which asks the
    question the project actually cares about: in cells, does accessibility
    carry anything the sequence score does not already have?
    """
    predictions = np.zeros(len(labels), dtype=np.float64)
    features = np.column_stack([to_logodds(base), extra])
    for held_out in np.unique(groups):
        test_mask = groups == held_out
        train_mask = ~test_mask
        if labels[train_mask].sum() == 0 or labels[train_mask].sum() == train_mask.sum():
            predictions[test_mask] = base[test_mask]
            continue
        scaler = StandardScaler().fit(features[train_mask])
        model = LogisticRegression(max_iter=1000, class_weight="balanced")
        model.fit(scaler.transform(features[train_mask]), labels[train_mask])
        predictions[test_mask] = model.predict_proba(
            scaler.transform(features[test_mask]))[:, 1]

    alone = average_precision_score(labels, base)
    together = average_precision_score(labels, predictions)
    print(f"  {name:<22} tek basina {alone:.4f}  +erisilebilirlik {together:.4f}"
          f"  fark {together - alone:+.4f}")
    return {"alone": round(float(alone), 4),
            "with_accessibility": round(float(together), 4),
            "delta": round(float(together - alone), 4),
            "auroc_alone": round(float(roc_auc_score(labels, base)), 4),
            "auroc_with": round(float(roc_auc_score(labels, predictions)), 4)}


def model_scores(split: dict) -> np.ndarray | None:
    checkpoint = MODEL_DIR / "offtarget.pt"
    if not checkpoint.exists():
        return None
    import torch
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from model import OffTargetNet

    net = OffTargetNet()
    net.load_state_dict(torch.load(checkpoint, map_location="cpu"))
    net.eval()
    x = torch.from_numpy(split["X"])
    with torch.no_grad():
        out = [torch.sigmoid(net(x[i:i + 2048])) for i in range(0, len(x), 2048)]
    return torch.cat(out).numpy()


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("bigwig", type=Path)
    parser.add_argument("--flank", type=int, default=FLANK)
    args = parser.parse_args()

    if not args.bigwig.exists():
        print(f"bigWig yok: {args.bigwig}")
        return 1

    bigwig = pyBigWig.open(str(args.bigwig))
    print(f"track: {args.bigwig.name}  ({len(bigwig.chroms())} kontig)")
    print(f"pencere: site +/- {args.flank} bp\n")

    report = {"track": args.bigwig.name, "flank": args.flank, "splits": {}}
    print("erisilebilirlik okunuyor")
    for split in SPLITS:
        path = DATA_DIR / f"{split}.npz"
        if not path.exists():
            print(f"  {path} yok, atlandi")
            continue
        report["splits"][split] = annotate(path, bigwig, args.flank)
    bigwig.close()

    train = dict(np.load(DATA_DIR / "train.npz", allow_pickle=True))
    test = dict(np.load(DATA_DIR / "test.npz", allow_pickle=True))

    print("\nGERCEK OFF-TARGET'LARDA ERISILEBILIRLIK DAHA YUKSEK MI?")
    report["separation"] = {
        "CHANGEseq (tup ici)": separation("CHANGEseq (tup ici)", train["y"],
                                          train["accessibility"]),
        "GUIDEseq (hucre ici)": separation("GUIDEseq (hucre ici)", test["y"],
                                           test["accessibility"]),
    }

    print("\nTEK BASINA ERISILEBILIRLIK (test seti)")
    auprc = float(average_precision_score(test["y"], test["accessibility"]))
    base_rate = float(test["y"].mean())
    print(f"  AUPRC {auprc:.4f}  (sans {base_rate:.4f})")
    report["accessibility_alone_auprc"] = round(auprc, 4)

    print("\nDIZI SKORUNA EKLENDIGINDE")
    print("(GUIDE-seq icinde, rehber duzeyinde capraz dogrulama)")
    groups = test["guide_id"]
    report["combined"] = {}
    report["combined"]["CFD"] = combine_cv(
        "CFD", test["cfd"], test["accessibility"], test["y"], groups)
    # MIT is on a 0-100 scale; rescale so the shared log-odds step applies.
    report["combined"]["MIT"] = combine_cv(
        "MIT", test["mit"] / 100.0, test["accessibility"], test["y"], groups)

    predictions = model_scores(test)
    if predictions is not None:
        report["combined"]["model"] = combine_cv(
            "CNN-BiLSTM", predictions, test["accessibility"], test["y"], groups)
    else:
        print("  (model yok; once ml/train_model.py calistir)")

    print("\nETKILESIM TERIMI ILE (erisilebilirlik yalnizca >=3 uyumsuzlukta etkili)")
    report["interaction"] = {}
    report["interaction"]["CFD"] = combine_cv_interaction(
        "CFD", test["cfd"], test["accessibility"], test["mismatches"],
        test["y"], groups)
    if predictions is not None:
        report["interaction"]["model"] = combine_cv_interaction(
            "CNN-BiLSTM", predictions, test["accessibility"], test["mismatches"],
            test["y"], groups)

    # Pre-registered from the literature: EGOLD reports that chromatin matters
    # more where the guide binds weakly, so the effect should concentrate in
    # the high-mismatch rows rather than spread evenly.
    print("\nUYUMSUZLUK SAYISINA GORE (EGOLD'un ongorusu: yuk arttikca etki buyur)")
    report["by_mismatch"] = {}
    for count in sorted(np.unique(test["mismatches"])):
        mask = test["mismatches"] == count
        labels = test["y"][mask]
        if labels.sum() < 10 or labels.sum() == mask.sum():
            continue
        values = test["accessibility"][mask]
        statistic, pvalue = mannwhitneyu(
            values[labels == 1], values[labels == 0], alternative="greater")
        ratio = float(np.expm1(values[labels == 1].mean())
                      / max(np.expm1(values[labels == 0].mean()), 1e-9))
        auprc = float(average_precision_score(labels, values))
        print(f"  {count} uyumsuzluk: {int(mask.sum()):>6,} satir, "
              f"{int(labels.sum()):>4,} pozitif  oran {ratio:5.2f}x  "
              f"p={pvalue:.1e}  AUPRC {auprc:.4f} (sans {labels.mean():.4f})")
        report["by_mismatch"][int(count)] = {
            "rows": int(mask.sum()), "positives": int(labels.sum()),
            "ratio": round(ratio, 3), "p": float(pvalue),
            "auprc": round(auprc, 4), "chance": round(float(labels.mean()), 4)}

    # One report per track, so a second cell type does not overwrite the first.
    out = MODEL_DIR / f"accessibility_{args.bigwig.stem}.json"
    out.write_text(json.dumps(report, indent=2))
    print(f"\nyazildi: {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
