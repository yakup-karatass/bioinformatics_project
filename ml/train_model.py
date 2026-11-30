#!/usr/bin/env python3
"""Train the off-target model and compare it against the MIT and CFD baselines.

Metrics: AUPRC is reported first and used for model selection.  Accuracy is
deliberately not reported -- the test set is 6.6% positive, so a model that
answers "no off-target" every time scores 93% and is useless.  AUROC is shown
too, but on data this imbalanced it flatters every model.

The baselines are scored on exactly the same rows, so the comparison is fair:
MIT and CFD were computed per row in ml/prepare_data.py.

    python3 ml/train_model.py                 # train, evaluate, save
    python3 ml/train_model.py --baseline-only # just the MIT/CFD numbers

Writes ml/models/offtarget.pt and ml/models/report.json.  --data-dir and
--model-dir point both at another pair of directories, which is how the
strict run (ml/data_strict) is trained and reported without overwriting the
evaluation already published.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import torch
from sklearn.metrics import average_precision_score, roc_auc_score
from torch import nn
from torch.utils.data import DataLoader, TensorDataset

sys.path.insert(0, str(Path(__file__).resolve().parent))
from model import OffTargetNet, count_parameters  # noqa: E402

DATA_DIR = Path(__file__).resolve().parent / "data"
MODEL_DIR = Path(__file__).resolve().parent / "models"
SEED = 10


def load(split: str) -> dict:
    path = DATA_DIR / f"{split}.npz"
    if not path.exists():
        raise SystemExit(f"{path} not found -- run ml/prepare_data.py first")
    data = np.load(path, allow_pickle=True)
    return {key: data[key] for key in data.files}


def evaluate_scores(name: str, y_true: np.ndarray, scores: np.ndarray) -> dict:
    """AUPRC and AUROC for one scorer, plus the no-skill reference."""
    auprc = float(average_precision_score(y_true, scores))
    auroc = float(roc_auc_score(y_true, scores))
    baseline = float(y_true.mean())
    print(f"  {name:<25} AUPRC {auprc:.4f}   AUROC {auroc:.4f}"
          f"   ({auprc / baseline:.1f}x chance)")
    return {"auprc": round(auprc, 4), "auroc": round(auroc, 4)}


def run_epoch(
    model: nn.Module,
    loader: DataLoader,
    criterion: nn.Module,
    optimizer: torch.optim.Optimizer | None,
) -> float:
    training = optimizer is not None
    model.train(training)
    total = 0.0
    count = 0
    with torch.set_grad_enabled(training):
        for inputs, targets in loader:
            logits = model(inputs)
            loss = criterion(logits, targets)
            if training:
                optimizer.zero_grad()
                loss.backward()
                nn.utils.clip_grad_norm_(model.parameters(), 1.0)
                optimizer.step()
            total += loss.item() * len(targets)
            count += len(targets)
    return total / max(count, 1)


@torch.no_grad()
def predict(model: nn.Module, x: torch.Tensor, batch: int = 2048) -> np.ndarray:
    model.eval()
    out = [torch.sigmoid(model(x[i:i + batch])) for i in range(0, len(x), batch)]
    return torch.cat(out).numpy()


@torch.no_grad()
def mean_attention(model: nn.Module, x: torch.Tensor, batch: int = 2048) -> list[float]:
    model.eval()
    weights = [model(x[i:i + batch], return_attention=True)[1]
               for i in range(0, len(x), batch)]
    return torch.cat(weights).mean(dim=0).tolist()


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--epochs", type=int, default=40)
    parser.add_argument("--batch-size", type=int, default=256)
    parser.add_argument("--lr", type=float, default=1e-3)
    parser.add_argument("--patience", type=int, default=8)
    parser.add_argument("--baseline-only", action="store_true")
    parser.add_argument("--data-dir", default=None,
                        help="Directory holding train/val/test.npz "
                             "(default: ml/data).")
    parser.add_argument("--model-dir", default=None,
                        help="Where the checkpoint and report are written "
                             "(default: ml/models).")
    parser.add_argument(
        "--shuffle-labels", action="store_true",
        help="Control: destroy the signal by permuting the training labels. "
             "If attention still rises toward the PAM, that shape comes from "
             "the architecture, not from biology.")
    args = parser.parse_args()

    global DATA_DIR, MODEL_DIR
    if args.data_dir:
        DATA_DIR = Path(args.data_dir).expanduser()
    if args.model_dir:
        MODEL_DIR = Path(args.model_dir).expanduser()
    print(f"data: {DATA_DIR}\nmodels: {MODEL_DIR}\n")

    torch.manual_seed(SEED)
    np.random.seed(SEED)

    train, val, test = load("train"), load("val"), load("test")
    for name, split in (("train", train), ("validation", val), ("test", test)):
        positives = int(split["y"].sum())
        print(f"{name:<10} {len(split['y']):>7,} rows, {positives:>6,} positive "
              f"({positives / len(split['y']):.1%})")

    print("\nBASELINES (test set)")
    report = {"baselines": {}, "test_positive_rate": round(float(test["y"].mean()), 4)}
    report["baselines"]["CFD"] = evaluate_scores("CFD (Doench 2016)", test["y"], test["cfd"])
    report["baselines"]["MIT"] = evaluate_scores("MIT (Hsu 2013)", test["y"], test["mit"])
    # Fewer mismatches should mean more risk, so the count is negated.
    report["baselines"]["mismatch_count"] = evaluate_scores(
        "mismatch count alone", test["y"], -test["mismatches"].astype(float))

    if args.baseline_only:
        return 0

    train_labels = train["y"].astype(np.float32)
    if args.shuffle_labels:
        rng = np.random.default_rng(SEED)
        train_labels = rng.permutation(train_labels)
        print("\nCONTROL: training labels permuted (no signal left)")

    x_train = torch.from_numpy(train["X"])
    y_train = torch.from_numpy(train_labels)
    x_val = torch.from_numpy(val["X"])
    y_val = torch.from_numpy(val["y"].astype(np.float32))
    x_test = torch.from_numpy(test["X"])

    model = OffTargetNet()
    print(f"\nmodel parameters: {count_parameters(model):,}")

    optimizer = torch.optim.Adam(model.parameters(), lr=args.lr, weight_decay=1e-5)
    criterion = nn.BCEWithLogitsLoss()
    train_loader = DataLoader(
        TensorDataset(x_train, y_train), batch_size=args.batch_size, shuffle=True)
    val_loader = DataLoader(TensorDataset(x_val, y_val), batch_size=args.batch_size)

    MODEL_DIR.mkdir(parents=True, exist_ok=True)
    suffix = "_shuffled" if args.shuffle_labels else ""
    checkpoint = MODEL_DIR / f"offtarget{suffix}.pt"
    best_auprc = -1.0
    best_epoch = 0
    started = time.perf_counter()

    print(f"\n{'epoch':>5} {'train':>9} {'val loss':>10} {'val AUPRC':>10}")
    for epoch in range(1, args.epochs + 1):
        train_loss = run_epoch(model, train_loader, criterion, optimizer)
        val_loss = run_epoch(model, val_loader, criterion, None)
        val_auprc = float(average_precision_score(val["y"], predict(model, x_val)))
        marker = ""
        if val_auprc > best_auprc:
            best_auprc, best_epoch = val_auprc, epoch
            torch.save(model.state_dict(), checkpoint)
            marker = "  <- saved"
        print(f"{epoch:>5} {train_loss:>9.4f} {val_loss:>10.4f} {val_auprc:>10.4f}{marker}")
        if epoch - best_epoch >= args.patience:
            print(f"\nno improvement for {args.patience} epochs, stopped")
            break

    elapsed = time.perf_counter() - started
    print(f"\nbest epoch {best_epoch} (val AUPRC {best_auprc:.4f}), "
          f"{elapsed:.0f} s")

    model.load_state_dict(torch.load(checkpoint))
    print("\nMODEL (test set)")
    report["model"] = evaluate_scores("CNN-BiLSTM+attention", test["y"], predict(model, x_test))
    report["best_epoch"] = best_epoch
    report["val_auprc"] = round(best_auprc, 4)
    report["parameters"] = count_parameters(model)
    report["train_seconds"] = round(elapsed, 1)
    report["mean_attention_by_position"] = [
        round(w, 5) for w in mean_attention(model, x_test)
    ]

    cfd_auprc = report["baselines"]["CFD"]["auprc"]
    delta = report["model"]["auprc"] - cfd_auprc
    verdict = "above CFD" if delta > 0 else "below CFD"
    print(f"\ndifference against CFD: {delta:+.4f} AUPRC -> {verdict}")
    print("a point estimate; ml/compare_scorers.py puts an interval on it")

    attention = report["mean_attention_by_position"]
    peak = int(np.argmax(attention)) + 1
    print(f"\npeak attention position: {peak}/20 (PAM-proximal end = 20)")
    five_prime = float(np.mean(attention[:10]))
    three_prime = float(np.mean(attention[10:]))
    report["attention_3prime_over_5prime"] = round(three_prime / five_prime, 3)
    print(f"3' / 5' attention ratio: {three_prime / five_prime:.2f}x")

    # Does the learned profile agree with the independently measured MIT
    # position weights?  Rank correlation, because only the ordering is
    # comparable between an attention weight and a cleavage penalty.
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "worker"))
    import scoring  # noqa: E402
    from scipy.stats import spearmanr  # noqa: E402

    rho, pvalue = spearmanr(attention, scoring.MIT_POSITION_PENALTIES)
    report["attention_vs_mit_spearman"] = {"rho": round(float(rho), 3),
                                           "p": float(pvalue)}
    print(f"attention vs MIT weights: Spearman r={rho:.3f}  p={pvalue:.2e}")

    (MODEL_DIR / f"report{suffix}.json").write_text(json.dumps(report, indent=2))
    print(f"\nwritten: {checkpoint} and {MODEL_DIR / f'report{suffix}.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
