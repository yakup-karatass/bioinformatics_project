"""MIT and CFD CRISPR-Cas9 mismatch scoring for off-target hits.

Both scores estimate relative cleavage activity for a single off-target site.
Neither is a clinical prediction, and neither should be the sole
guide-selection criterion.  Positions are zero-based in the guide's 5' -> 3'
orientation unless stated otherwise.
"""
from __future__ import annotations

import json
from collections.abc import Iterable, Mapping
from math import prod
from pathlib import Path


GUIDE_LENGTH = 20

# Hsu et al. (2013) MIT position-specific mismatch penalties, ordered from the
# guide 5' end to the PAM-proximal 3' end.  A mismatch at a high-weight
# position causes a larger reduction in the predicted activity.
MIT_POSITION_PENALTIES: tuple[float, ...] = (
    0.0, 0.0, 0.014, 0.0, 0.0, 0.395, 0.317, 0.0, 0.389, 0.079,
    0.445, 0.508, 0.613, 0.851, 0.732, 0.828, 0.615, 0.804, 0.685, 0.583,
)

# CFD tables (Doench et al. 2016).  Loaded from a versioned data file rather
# than inlined, so the response can report exactly which table produced a
# score.  See cfd_table.json for the citation and provenance.
_CFD = json.loads(Path(__file__).with_name("cfd_table.json").read_text())
CFD_MISMATCH_SCORES: dict[str, float] = _CFD["mismatch"]
CFD_PAM_SCORES: dict[str, float] = _CFD["pam"]
CFD_TABLE_VERSION: str = _CFD["_source"]["version"]

_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _validated(guide: str, target: str) -> tuple[str, str]:
    """Upper-case and check two guide-oriented 20-mers."""
    guide = guide.upper()
    target = target.upper()
    if len(guide) != GUIDE_LENGTH or len(target) != GUIDE_LENGTH:
        raise ValueError("guide and target must each be exactly 20 nt")
    if set(guide + target) - set("ACGT"):
        raise ValueError("guide and target must contain only A/C/G/T")
    return guide, target


def mismatch_positions(guide: str, target: str) -> tuple[int, ...]:
    """Return mismatch offsets after validating two guide-oriented 20-mers."""
    guide, target = _validated(guide, target)
    return tuple(i for i, (a, b) in enumerate(zip(guide, target)) if a != b)


def alignment_string(guide: str, target: str) -> str:
    """Return a 20-character map of the comparison: '|' match, 'X' mismatch.

    Downstream scoring models consume mismatch identity and position, so this
    is emitted alongside each hit rather than recomputed by every consumer.
    """
    guide, target = _validated(guide, target)
    return "".join("|" if a == b else "X" for a, b in zip(guide, target))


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


def cfd_score(guide: str, target: str, pam: str) -> float:
    """Return the CFD single-site off-target score on a 0.0--1.0 scale.

    Unlike the MIT score, CFD weights each mismatch by its *identity* (the
    RNA:DNA pair) as well as its position, and multiplies in a PAM term.  A
    perfect match at an NGG PAM scores 1.0.

    ``pam`` is the 3-nt PAM in guide orientation.  Only its last two bases
    carry weight, matching Doench et al.; the first base is the ``N``.  Note
    that a search restricted to NGG always contributes a PAM term of 1.0.
    """
    guide, target = _validated(guide, target)
    pam = pam.upper()
    if len(pam) != 3:
        raise ValueError("pam must be exactly 3 nt")

    score = CFD_PAM_SCORES.get(pam[1:], 0.0)
    if score == 0.0:
        return 0.0
    for position, (guide_base, target_base) in enumerate(zip(guide, target), start=1):
        if guide_base == target_base:
            continue
        rna = "U" if guide_base == "T" else guide_base
        dna = target_base.translate(_COMPLEMENT)
        score *= CFD_MISMATCH_SCORES[f"r{rna}:d{dna},{position}"]
    return round(score, 6)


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
