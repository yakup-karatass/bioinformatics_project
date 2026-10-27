import unittest

from worker.scoring import guide_specificity, mismatch_positions, mit_score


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

    def test_pam_proximal_mismatch_is_penalised_more_than_5_prime_mismatch(self):
        five_prime = with_mismatches(0)
        pam_proximal = with_mismatches(17)
        self.assertGreater(mit_score(GUIDE, five_prime), mit_score(GUIDE, pam_proximal))

    def test_multiple_clustered_mismatches_score_lower_than_spread_mismatches(self):
        clustered = with_mismatches(0, 1)
        spread = with_mismatches(0, 18)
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
