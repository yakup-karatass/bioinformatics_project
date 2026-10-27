"""MIT CRISPR-Cas9 mismatch scoring for off-target hits.

The score estimates relative cleavage activity for a single off-target site.  It
is not a clinical prediction and must not be used as the sole guide-selection
criterion.  Positions are zero-based in the guide's 5' -> 3' orientation.
"""
from __future__ import annotations

from collections.abc import Iterable, Mapping
from math import prod


GUIDE_LENGTH = 20

# Hsu et al. (2013) MIT position-specific mismatch penalties, ordered from the
# guide 5' end to the PAM-proximal 3' end.  A mismatch at a high-weight
# position causes a larger reduction in the predicted activity.
MIT_POSITION_PENALTIES: tuple[float, ...] = (
    0.0, 0.0, 0.014, 0.0, 0.0, 0.395, 0.317, 0.0, 0.389, 0.079,
    0.445, 0.508, 0.613, 0.851, 0.732, 0.828, 0.615, 0.804, 0.685, 0.583,
)


def mismatch_positions(guide: str, target: str) -> tuple[int, ...]:
    """Return mismatch offsets after validating two guide-oriented 20-mers."""
    guide = guide.upper()
    target = target.upper()
    if len(guide) != GUIDE_LENGTH or len(target) != GUIDE_LENGTH:
        raise ValueError("guide and target must each be exactly 20 nt")
    if set(guide + target) - set("ACGT"):
        raise ValueError("guide and target must contain only A/C/G/T")
    return tuple(i for i, (a, b) in enumerate(zip(guide, target)) if a != b)


def mit_score(guide: str, target: str) -> float:
    """Return the MIT single-site off-target score on a 0--100 scale.

    The implementation follows the position, clustering, and mismatch-count
    terms from Hsu et al.  Exact matches score 100; callers should normally
    exclude them when aggregating off-target risk.
    """
    positions = mismatch_positions(guide, target)
    if not positions:
        return 100.0

    position_term = prod(1.0 - MIT_POSITION_PENALTIES[position] for position in positions)
    if len(positions) == 1:
        mean_distance = GUIDE_LENGTH - 1
    else:
        distances = [right - left for left, right in zip(positions, positions[1:])]
        mean_distance = sum(distances) / len(distances)
    clustering_term = 1.0 / (((GUIDE_LENGTH - 1 - mean_distance) / (GUIDE_LENGTH - 1)) * 4.0 + 1.0)
    count_term = 1.0 / (len(positions) ** 2)
    return round(100.0 * position_term * clustering_term * count_term, 4)


def guide_specificity(hits: Iterable[Mapping[str, object]]) -> float:
    """Aggregate scored off-targets into the MIT guide specificity (0--100).

    Perfect matches are excluded because they represent the intended on-target
    locus.  Each remaining mapping must contain a numeric ``mit_score``.
    """
    risk = sum(
        float(hit["mit_score"])
        for hit in hits
        if int(hit["mismatches"]) > 0
    )
    return round(10_000.0 / (100.0 + risk), 4)
