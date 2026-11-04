import unittest

from worker.scoring import (
    CFD_TABLE_VERSION,
    alignment_string,
    cfd_score,
    guide_specificity,
    mismatch_positions,
    mit_score,
)


GUIDE = "GAGTCCGAGCAGAAGAAGAA"


def with_mismatches(*positions: int) -> str:
    target = list(GUIDE)
    for position in positions:
        target[position] = next(base for base in "ACGT" if base != target[position])
    return "".join(target)


class MitScoringTests(unittest.TestCase):
    def test_exact_match_scores_100(self):
        self.assertEqual(mit_score(GUIDE, GUIDE), 100.0)

    def test_mismatch_positions_are_guide_oriented(self):
        target = with_mismatches(0, 10)
        self.assertEqual(mismatch_positions(GUIDE, target), (0, 10))

    def test_known_scores_are_pinned(self):
        # The two planted toy-genome off-targets.  Absolute values guard the
        # formula itself; the relative tests below would survive a broken term.
        self.assertEqual(mit_score(GUIDE, with_mismatches(3, 11)), 3.7095)
        self.assertEqual(mit_score(GUIDE, with_mismatches(0, 9, 17)), 0.6247)

    def test_pam_proximal_mismatch_is_penalised_more_than_5_prime_mismatch(self):
        # Position 2 carries a small weight, position 17 a large one.  Position
        # 0 is unusable here: its MIT weight is zero, so it would score 100.
        five_prime = with_mismatches(2)
        pam_proximal = with_mismatches(17)
        self.assertGreater(mit_score(GUIDE, five_prime), mit_score(GUIDE, pam_proximal))

    def test_multiple_clustered_mismatches_score_lower_than_spread_mismatches(self):
        # Both endpoints have zero position weight, so only the clustering term
        # can account for the difference.
        clustered = with_mismatches(0, 1)
        spread = with_mismatches(0, 7)
        self.assertGreater(mit_score(GUIDE, spread), mit_score(GUIDE, clustered))

    def test_specificity_excludes_exact_on_target(self):
        hits = [
            {"mismatches": 0, "mit_score": 100.0},
            {"mismatches": 1, "mit_score": 50.0},
        ]
        self.assertEqual(guide_specificity(hits), round(10_000 / 150, 4))

    def test_invalid_sequences_are_rejected(self):
        with self.assertRaises(ValueError):
            mit_score("A" * 19, "A" * 20)
        with self.assertRaises(ValueError):
            mit_score("A" * 20, "N" * 20)


class CfdScoringTests(unittest.TestCase):
    def test_table_is_the_published_one(self):
        self.assertEqual(CFD_TABLE_VERSION, "nbt.3437-CFD")

    def test_perfect_match_at_ngg_scores_one(self):
        self.assertEqual(cfd_score(GUIDE, GUIDE, "AGG"), 1.0)
        self.assertEqual(cfd_score(GUIDE, GUIDE, "TGG"), 1.0)

    def test_known_scores_are_pinned(self):
        # Verified against crisporWebsite/CFD_Scoring/cfd-score-calculator.py.
        self.assertEqual(cfd_score(GUIDE, "GAGACCGAGCAAAAGAAGAA", "CGG"), 0.444444)
        self.assertEqual(cfd_score(GUIDE, "AAGTCCGAGAAGAAGAAAAA", "GGG"), 0.54)
        self.assertEqual(cfd_score(GUIDE, "GAATCCGAACAGAAAAAGAC", "AGG"), 0.103132)

    def test_non_canonical_pam_is_penalised(self):
        # CFD's PAM term distinguishes NGG from alternatives; NAG is tolerated
        # at roughly a quarter of NGG, NAA not at all.
        self.assertEqual(cfd_score(GUIDE, GUIDE, "AAG"), 0.259259)
        self.assertEqual(cfd_score(GUIDE, GUIDE, "AAA"), 0.0)

    def test_mismatch_identity_changes_the_score(self):
        # The distinguishing feature versus MIT: same position, different base.
        target_a = GUIDE[:10] + "A" + GUIDE[11:]
        target_t = GUIDE[:10] + "T" + GUIDE[11:]
        self.assertNotEqual(cfd_score(GUIDE, target_a, "AGG"), cfd_score(GUIDE, target_t, "AGG"))

    def test_invalid_input_is_rejected(self):
        with self.assertRaises(ValueError):
            cfd_score(GUIDE, GUIDE, "GG")
        with self.assertRaises(ValueError):
            cfd_score(GUIDE, "N" * 20, "AGG")


class AlignmentTests(unittest.TestCase):
    def test_alignment_marks_each_position(self):
        self.assertEqual(alignment_string(GUIDE, GUIDE), "|" * 20)
        self.assertEqual(
            alignment_string(GUIDE, with_mismatches(0, 19)),
            "X" + "|" * 18 + "X",
        )
