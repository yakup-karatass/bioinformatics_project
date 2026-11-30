#!/usr/bin/env python3
"""Confidence intervals for the scorer comparison, and how far the scorers agree.

Three questions the report could not answer before:

1. Is the AUPRC difference between the model and CFD real?  The point
   estimates differ by 0.002, which is well inside the range where a different
   sample would reverse the order.  Reported without an interval, it invites
   the reader to believe a ranking that the data does not support.

2. How far do the three scorers agree when ranking *guides*, rather than
   individual sites?  Choosing a guide is the decision the tool exists to
   support, and the HBB example in the project report suggested the three
   disagree -- but ten guides from one gene cannot establish that.

3. Which of them tracks the off-target burden that was actually measured?
   Agreement is interesting; being right is what matters.

The resampling unit throughout is the **guide**, never the row.  Sites
belonging to one guide are not independent observations: they share a spacer,
and a guide that binds promiscuously contributes many correlated positives.
Resampling rows would treat 12,971 dependent sites as 12,971 independent ones
and produce intervals several times too narrow.

    ~/mlenv/bin/python ml/compare_scorers.py
    ~/mlenv/bin/python ml/compare_scorers.py --bootstrap 5000
    ~/mlenv/bin/python ml/compare_scorers.py \
        --data-dir ml/data_strict --model-dir ml/models_strict

Writes scorer_comparison.json beside the checkpoint it evaluated.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import torch
from sklearn.metrics import average_precision_score, roc_auc_score

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from model import OffTargetNet  # noqa: E402

DATA = HERE / "data" / "test.npz"
CHECKPOINT = HERE / "models" / "offtarget.pt"
OUTPUT = HERE / "models" / "scorer_comparison.json"

SEED = 10


# --------------------------------------------------------------- loading

def load_test() -> dict:
    if not DATA.exists():
        raise SystemExit(f"{DATA} not found -- run ml/prepare_data.py first")
    with np.load(DATA, allow_pickle=True) as handle:
        return {key: handle[key] for key in handle.files}


def model_scores(x: np.ndarray, batch: int = 2048) -> np.ndarray:
    if not CHECKPOINT.exists():
        raise SystemExit(f"{CHECKPOINT} not found -- run ml/train_model.py first")
    net = OffTargetNet()
    net.load_state_dict(torch.load(CHECKPOINT, map_location="cpu"))
    net.eval()
    tensor = torch.from_numpy(x).float()
    out = []
    with torch.no_grad():
        for start in range(0, len(tensor), batch):
            out.append(torch.sigmoid(net(tensor[start:start + batch])).numpy().ravel())
    return np.concatenate(out)


# ------------------------------------------------- part 1: AUPRC intervals

def metric_pair(y: np.ndarray, scores: np.ndarray) -> tuple[float, float]:
    return (float(average_precision_score(y, scores)),
            float(roc_auc_score(y, scores)))


def cluster_bootstrap(y, scorers, guide_rows, draws, rng):
    """Resample guides with replacement; recompute every metric each time."""
    names = list(scorers)
    collected = {name: {"auprc": [], "auroc": []} for name in names}
    guide_ids = np.arange(len(guide_rows))

    usable = 0
    for _ in range(draws):
        picked = rng.choice(guide_ids, size=len(guide_ids), replace=True)
        rows = np.concatenate([guide_rows[g] for g in picked])
        y_boot = y[rows]
        # A resample can miss every positive; AUPRC is undefined there.
        if y_boot.min() == y_boot.max():
            continue
        usable += 1
        for name in names:
            auprc, auroc = metric_pair(y_boot, scorers[name][rows])
            collected[name]["auprc"].append(auprc)
            collected[name]["auroc"].append(auroc)

    return collected, usable


def interval(values: list[float]) -> dict:
    if not values:
        # Every resample was degenerate.  Say so rather than invent a band.
        return {"lo": None, "hi": None}
    array = np.asarray(values)
    return {"lo": round(float(np.percentile(array, 2.5)), 4),
            "hi": round(float(np.percentile(array, 97.5)), 4)}


def paired_difference(a: list[float], b: list[float]) -> dict:
    """Difference distribution, its interval, and a two-sided bootstrap p."""
    diff = np.asarray(a) - np.asarray(b)
    above = float((diff > 0).mean())
    p = 2 * min(above, 1 - above)
    return {
        "mean": round(float(diff.mean()), 4),
        **interval(diff.tolist()),
        "fraction_above_zero": round(above, 4),
        "p_two_sided": round(min(p, 1.0), 4),
    }


# ------------------------------------- parts 2 and 3: guide-level ranking

def guide_aggregates(data: dict, model: np.ndarray, guide_rows) -> dict:
    """The three per-guide risk measures the interface shows, plus the truth.

    These mirror what the page computes after a batch scan, so the numbers
    here are comparable with it -- with one difference worth stating: the
    sites are the reachable CRISPR-Bulge candidates for each guide, not the
    output of a genome-wide scan.
    """
    specificity, worst_cfd, worst_model = [], [], []
    positives, reads = [], []

    for rows in guide_rows:
        off = rows[data["mismatches"][rows] > 0]
        risk = float(data["mit"][off].sum()) if len(off) else 0.0
        specificity.append(10_000.0 / (100.0 + risk))
        worst_cfd.append(float(data["cfd"][off].max()) if len(off) else 0.0)
        worst_model.append(float(model[off].max()) if len(off) else 0.0)
        # What the assay actually found for this guide.
        positives.append(int(data["y"][off].sum()) if len(off) else 0)
        reads.append(float(data["reads"][off].sum()) if len(off) else 0.0)

    return {
        # Aligned so that larger always means riskier.
        "risk": {
            "MIT": -np.asarray(specificity),
            "CFD": np.asarray(worst_cfd),
            "model": np.asarray(worst_model),
        },
        "measured": {
            "positives": np.asarray(positives, dtype=float),
            "log_reads": np.log1p(np.asarray(reads)),
        },
    }


def spearman(a: np.ndarray, b: np.ndarray) -> float:
    from scipy.stats import spearmanr
    rho = spearmanr(a, b).statistic
    return 0.0 if np.isnan(rho) else float(rho)


def spearman_with_interval(a, b, draws, rng) -> dict:
    from scipy.stats import spearmanr
    point = spearman(a, b)
    index = np.arange(len(a))
    samples = []
    for _ in range(draws):
        picked = rng.choice(index, size=len(index), replace=True)
        if len(np.unique(a[picked])) < 2 or len(np.unique(b[picked])) < 2:
            continue
        samples.append(float(spearmanr(a[picked], b[picked]).statistic))
    result = {"rho": round(point, 3), "p": round(float(spearmanr(a, b).pvalue), 6)}
    if samples:
        result.update(interval(samples))
    return result


def riskiest_overlap(risk: dict, k: int) -> dict:
    picks = {name: set(np.argsort(-values)[:k].tolist()) for name, values in risk.items()}
    common = set.intersection(*picks.values())
    union = set.union(*picks.values())
    return {"k": k, "agreed_by_all": len(common), "distinct_guides": len(union),
            "max_possible_distinct": k * len(picks)}


# ------------------------------------------------------------------ main

def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bootstrap", type=int, default=2000,
                        help="resampling draws (default 2000)")
    parser.add_argument("--data-dir", default=None,
                        help="Directory holding test.npz (default: ml/data).")
    parser.add_argument("--model-dir", default=None,
                        help="Directory holding offtarget.pt; the report is "
                             "written here too (default: ml/models).")
    args = parser.parse_args()

    global DATA, CHECKPOINT, OUTPUT
    if args.data_dir:
        DATA = Path(args.data_dir).expanduser() / "test.npz"
    if args.model_dir:
        model_dir = Path(args.model_dir).expanduser()
        CHECKPOINT = model_dir / "offtarget.pt"
        OUTPUT = model_dir / "scorer_comparison.json"
    print(f"data: {DATA}\nmodel: {CHECKPOINT}\n")

    rng = np.random.default_rng(SEED)
    data = load_test()
    y = data["y"].astype(int)
    guide_ids = data["guide_id"]
    guide_rows = [np.flatnonzero(guide_ids == g) for g in np.unique(guide_ids)]

    print(f"test set: {len(y):,} sites, {int(y.sum()):,} positives, "
          f"{len(guide_rows)} guides")
    print(f"resampling {len(guide_rows)} guides, {args.bootstrap} draws\n")

    model = model_scores(data["X"])
    scorers = {
        "mismatch_count": -data["mismatches"].astype(float),
        "MIT": data["mit"].astype(float),
        "CFD": data["cfd"].astype(float),
        "model": model,
    }

    report = {"test_sites": int(len(y)), "test_positives": int(y.sum()),
              "guides": len(guide_rows), "bootstrap_draws": args.bootstrap,
              "resampling_unit": "guide"}

    # ---- part 1
    print("AUPRC and AUROC, 95% intervals over guide resamples")
    print(f"  {'scorer':<16}{'AUPRC':>8}{'95% CI':>20}{'AUROC':>9}{'95% CI':>20}")
    collected, usable = cluster_bootstrap(y, scorers, guide_rows, args.bootstrap, rng)
    report["usable_draws"] = usable
    if not usable:
        raise SystemExit("every resample was single-class; nothing to report")
    if usable < args.bootstrap:
        print(f"  ({args.bootstrap - usable} resamples discarded as single-class)")
    report["scorers"] = {}
    for name, scores in scorers.items():
        auprc, auroc = metric_pair(y, scores)
        ap_ci = interval(collected[name]["auprc"])
        roc_ci = interval(collected[name]["auroc"])
        report["scorers"][name] = {"auprc": round(auprc, 4), "auprc_ci": ap_ci,
                                   "auroc": round(auroc, 4), "auroc_ci": roc_ci}
        band = lambda ci: ("  [none]" if ci["lo"] is None
                           else f"  [{ci['lo']:.4f}, {ci['hi']:.4f}]")
        print(f"  {name:<16}{auprc:>8.4f}{band(ap_ci)}{auroc:>9.4f}{band(roc_ci)}")

    print("\nPaired differences (positive favours the first scorer)")
    report["differences"] = {}
    for metric in ("auprc", "auroc"):
        for left, right in (("model", "CFD"), ("model", "MIT"), ("CFD", "MIT")):
            key = f"{left}_minus_{right}_{metric}"
            diff = paired_difference(collected[left][metric], collected[right][metric])
            report["differences"][key] = diff
            verdict = "excludes 0" if diff["lo"] > 0 or diff["hi"] < 0 else "includes 0"
            print(f"  {metric.upper():<6}{left:>6} - {right:<6}"
                  f"{diff['mean']:>+9.4f}  [{diff['lo']:+.4f}, {diff['hi']:+.4f}]"
                  f"  p = {diff['p_two_sided']:.3f}  ({verdict})")

    # ---- parts 2 and 3
    aggregates = guide_aggregates(data, model, guide_rows)
    risk, measured = aggregates["risk"], aggregates["measured"]

    print(f"\nGuide-level agreement across {len(guide_rows)} guides "
          "(Spearman between risk rankings)")
    report["guide_level_agreement"] = {}
    for left, right in (("MIT", "CFD"), ("MIT", "model"), ("CFD", "model")):
        stat = spearman_with_interval(risk[left], risk[right], args.bootstrap, rng)
        report["guide_level_agreement"][f"{left}_vs_{right}"] = stat
        band = (f"  [{stat['lo']:+.3f}, {stat['hi']:+.3f}]"
                if "lo" in stat else "")
        print(f"  {left:>6} vs {right:<6} rho = {stat['rho']:+.3f}{band}")

    report["riskiest_overlap"] = {str(k): riskiest_overlap(risk, k) for k in (3, 5, 10)}
    print("\n  riskiest-k overlap:")
    for k, stat in report["riskiest_overlap"].items():
        print(f"    top {k:>2}: all three agree on {stat['agreed_by_all']}, "
              f"{stat['distinct_guides']} distinct guides named "
              f"(out of {stat['max_possible_distinct']} picks)")

    print("\nAgainst what the assay measured, per guide")
    report["vs_measured"] = {}
    for truth_name, truth in measured.items():
        report["vs_measured"][truth_name] = {}
        print(f"  {truth_name}:")
        for name, values in risk.items():
            stat = spearman_with_interval(values, truth, args.bootstrap, rng)
            report["vs_measured"][truth_name][name] = stat
            band = (f"  [{stat['lo']:+.3f}, {stat['hi']:+.3f}]"
                    if "lo" in stat else "")
            print(f"    {name:>6} rho = {stat['rho']:+.3f}{band}  p = {stat['p']:.4g}")

    # What the run actually did, rather than what was true when this was
    # written: ml/data and ml/data_strict differ precisely in whether the
    # model was allowed to see the test set's guides.
    shared = None
    try:
        shared = json.loads((DATA.parent / "summary.json").read_text()).get(
            "guides_shared_between_train_and_test")
    except (OSError, ValueError, AttributeError):
        pass
    report["test_guides_in_training"] = shared

    if shared is None:
        overlap = ("whether any test guide appears in training is not recorded "
                   "beside this test set")
    elif shared:
        overlap = (f"{shared} of these test guides also appear in training, so "
                   "the model -- unlike MIT and CFD -- has seen them under "
                   "another assay")
    else:
        overlap = ("no test guide appears in training, so this compares the "
                   "scorers on guides the model has never seen")

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(json.dumps(report, indent=2))
    print(f"\nwritten: {OUTPUT}")
    print(f"\nSites here are the reachable CRISPR-Bulge candidates per guide, not "
          f"a genome-wide scan, and\n{overlap}. These are associations on one "
          f"assay, not a validation of guide\nselection in general.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
