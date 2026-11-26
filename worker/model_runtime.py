"""Run the off-target model inside the worker.

The graph is loaded once per process and reused, the same way the genome
index is: loading it per request would dominate the cost of scoring a few
hundred sites.

Everything here degrades rather than fails.  If the ONNX file is missing --
an older image, a checkout where the model was never exported -- the worker
keeps serving MIT and CFD and simply omits the model's score.  A scoring
model that takes the whole service down with it is worse than no model.
"""
from __future__ import annotations

import logging
import os
import threading
from pathlib import Path

import numpy as np

from encoding import encode_pairs

log = logging.getLogger(__name__)

MODEL_PATH = Path(os.getenv("CRISPR_MODEL_PATH", Path(__file__).with_name("offtarget.onnx")))
BATCH = 1024

_lock = threading.Lock()
_session = None
_load_attempted = False


def _session_or_none():
    """Load the graph once; remember failure so it is not retried per task."""
    global _session, _load_attempted
    if _session is not None or _load_attempted:
        return _session
    with _lock:
        if _session is not None or _load_attempted:
            return _session
        _load_attempted = True
        if not MODEL_PATH.is_file():
            log.warning("model not found (%s); only MIT and CFD will be returned",
                        MODEL_PATH)
            return None
        try:
            import onnxruntime as ort

            options = ort.SessionOptions()
            # The worker already runs four task threads; letting each
            # inference spawn its own pool would oversubscribe the CPU.
            options.intra_op_num_threads = 1
            options.inter_op_num_threads = 1
            _session = ort.InferenceSession(
                str(MODEL_PATH), options, providers=["CPUExecutionProvider"])
            log.info("model loaded: %s", MODEL_PATH)
        except Exception:  # noqa: BLE001 - never let this stop the worker
            log.exception("model failed to load; only MIT and CFD will be returned")
            _session = None
        return _session


def available() -> bool:
    return _session_or_none() is not None


def preload() -> None:
    """Warm the graph at boot so the first request does not pay for it."""
    _session_or_none()


def score_pairs(guides: list[str], targets: list[str]
                ) -> tuple[list[float] | None, list[list[float]] | None]:
    """Model probability and per-position attention for each (guide, target).

    Returns (None, None) when the model is unavailable, so callers can carry
    on without it.
    """
    session = _session_or_none()
    if session is None or not guides:
        return None, None

    try:
        encoded = encode_pairs(guides, targets)
    except ValueError:
        # A site the encoder rejects (an ambiguous base, say) is not a reason
        # to fail the whole scan.
        log.warning("unencodable sequence; model score skipped")
        return None, None

    scores: list[float] = []
    attention: list[list[float]] = []
    try:
        for start in range(0, len(encoded), BATCH):
            chunk = encoded[start:start + BATCH]
            batch_score, batch_attention = session.run(None, {"x": chunk})
            scores.extend(np.asarray(batch_score, dtype=float).ravel().tolist())
            attention.extend(np.asarray(batch_attention, dtype=float).tolist())
    except Exception:  # noqa: BLE001
        log.exception("model inference failed; only MIT and CFD will be returned")
        return None, None

    if len(scores) != len(guides) or len(attention) != len(guides):
        log.error(
            "model returned inconsistent batch sizes: expected %d, got %d scores and %d attention rows",
            len(guides), len(scores), len(attention),
        )
        return None, None
    if any(len(row) != 20 for row in attention):
        log.error("model returned attention rows that are not 20 positions long")
        return None, None
    if not np.isfinite(scores).all() or not np.isfinite(attention).all():
        log.error("model returned non-finite score or attention values")
        return None, None

    return scores, attention
