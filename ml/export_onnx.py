#!/usr/bin/env python3
"""Export the trained model to ONNX so the worker can score without PyTorch.

Serving the .pt directly would mean installing torch in the worker image,
which adds about two gigabytes to something that is rebuilt constantly.  The
exported graph is about eleven kilobytes and runs under onnxruntime, roughly
fifty megabytes.

Both outputs are exported: the probability, and the attention weight per
spacer position.  The second is what lets the interface show which positions
the model actually used, rather than asking people to take the score on
trust.

The export is verified against PyTorch before it is written, so a graph that
disagrees with the model never reaches the worker.

    python3 ml/export_onnx.py          # -> worker/offtarget.onnx
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import torch
from torch import nn

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent
sys.path.insert(0, str(HERE))
from model import OffTargetNet  # noqa: E402

CHECKPOINT = HERE / "models" / "offtarget.pt"
OUTPUT = REPO_ROOT / "worker" / "offtarget.onnx"
METADATA = REPO_ROOT / "worker" / "offtarget.onnx.json"
TOLERANCE = 1e-5


class ScoreAndAttention(nn.Module):
    """Serving wrapper: probability plus the attention weights behind it."""

    def __init__(self, net: nn.Module) -> None:
        super().__init__()
        self.net = net

    def forward(self, x: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        logits, attention = self.net(x, return_attention=True)
        return torch.sigmoid(logits), attention


def main() -> int:
    if not CHECKPOINT.exists():
        print(f"{CHECKPOINT} not found -- run ml/train_model.py first", file=sys.stderr)
        return 1

    net = OffTargetNet()
    net.load_state_dict(torch.load(CHECKPOINT, map_location="cpu"))
    net.eval()
    wrapped = ScoreAndAttention(net).eval()

    sample = torch.randn(4, 20, 16)
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    torch.onnx.export(
        wrapped, (sample,), str(OUTPUT),
        input_names=["x"], output_names=["score", "attention"],
        dynamic_axes={"x": {0: "batch"},
                      "score": {0: "batch"},
                      "attention": {0: "batch"}},
        opset_version=17,
    )
    print(f"written: {OUTPUT}  ({OUTPUT.stat().st_size / 1024:.0f} KB)")

    # Agreement check on a batch size the export never saw.
    import onnxruntime as ort

    session = ort.InferenceSession(str(OUTPUT), providers=["CPUExecutionProvider"])
    probe = torch.randn(23, 20, 16)
    onnx_score, onnx_attention = session.run(None, {"x": probe.numpy()})
    with torch.no_grad():
        torch_score, torch_attention = wrapped(probe)

    score_error = float(np.abs(onnx_score - torch_score.numpy()).max())
    attention_error = float(np.abs(onnx_attention - torch_attention.numpy()).max())
    print(f"score deviation     : {score_error:.2e}")
    print(f"attention deviation : {attention_error:.2e}")

    if max(score_error, attention_error) > TOLERANCE:
        print(f"ABORTED: deviation exceeds the {TOLERANCE:.0e} tolerance", file=sys.stderr)
        OUTPUT.unlink(missing_ok=True)
        return 1

    report = HERE / "models" / "report.json"
    METADATA.write_text(json.dumps({
        "source_checkpoint": CHECKPOINT.name,
        "opset": 17,
        "inputs": {"x": "(batch, 20, 16) float32, guide/target pair one-hot"},
        "outputs": {"score": "(batch,) probability",
                    "attention": "(batch, 20) weight per spacer position"},
        "max_export_error": max(score_error, attention_error),
        "test_auprc": json.loads(report.read_text()).get("model", {}).get("auprc")
        if report.exists() else None,
    }, indent=2))
    print(f"metadata: {METADATA}")
    print("\nThe ONNX file sits in worker/ and reaches the image via COPY worker/.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
