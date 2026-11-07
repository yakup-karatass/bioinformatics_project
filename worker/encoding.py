"""The one place a (guide, target) pair becomes model input.

Training and inference must encode identically or the model sees nonsense at
serving time while scoring perfectly in evaluation, which is the kind of bug
that shows up as "the model works in the notebook but not in the product".
So both ml/prepare_data.py and the worker import this function rather than
each carrying their own copy.

Layout: one row per site, twenty spacer positions, and at each position a
one-hot over the sixteen (guide base, target base) pairs.  Channel index is
``guide * 4 + target`` with bases ordered A, C, G, T, so the four diagonal
channels (0, 5, 10, 15) are matches and the rest carry mismatch identity.
"""
from __future__ import annotations

import numpy as np

SPACER_LENGTH = 20
BASES = "ACGT"
PAIR_CHANNELS = 16

# Lookup from byte value to base index; -1 marks anything not A/C/G/T.
_LOOKUP = np.full(256, -1, dtype=np.int8)
for _index, _base in enumerate(BASES):
    _LOOKUP[ord(_base)] = _index


def encode_pairs(guides: list[str], targets: list[str]) -> np.ndarray:
    """Encode aligned spacer pairs as an (N, 20, 16) float32 array."""
    if len(guides) != len(targets):
        raise ValueError("guide and target counts differ")
    if not guides:
        return np.zeros((0, SPACER_LENGTH, PAIR_CHANNELS), dtype=np.float32)

    guide_text = "".join(g[:SPACER_LENGTH].upper() for g in guides)
    target_text = "".join(t[:SPACER_LENGTH].upper() for t in targets)
    expected = len(guides) * SPACER_LENGTH
    if len(guide_text) != expected or len(target_text) != expected:
        raise ValueError("every guide and target must be at least 20 nt")

    guide_bytes = np.frombuffer(guide_text.encode(), dtype=np.uint8)
    target_bytes = np.frombuffer(target_text.encode(), dtype=np.uint8)
    guide_index = _LOOKUP[guide_bytes].reshape(-1, SPACER_LENGTH)
    target_index = _LOOKUP[target_bytes].reshape(-1, SPACER_LENGTH)
    if (guide_index < 0).any() or (target_index < 0).any():
        raise ValueError("sequences must contain only A/C/G/T")

    pair = guide_index.astype(np.int32) * 4 + target_index.astype(np.int32)
    encoded = np.zeros((len(guides), SPACER_LENGTH, PAIR_CHANNELS), dtype=np.float32)
    rows = np.arange(len(guides))[:, None]
    positions = np.arange(SPACER_LENGTH)[None, :]
    encoded[rows, positions, pair] = 1.0
    return encoded
