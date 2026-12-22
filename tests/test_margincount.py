import math
import unittest
from fractions import Fraction
from itertools import product

from margincount import (
    MarginCounter, brute_count, brute_graphs, count_graphs, count_matrices,
    count_unsorted_states, entry_distribution, erdos_gallai,
    finite_differences, gale_ryser, w_binary, w_cap, w_contingency,
    w_factorial, w_geometric, w_linear, w_signed, w_trivial,
)

WEIGHTS = [w_trivial, w_binary, w_contingency, w_linear, w_signed,
           w_factorial, w_geometric(2), w_cap(2)]


class TestAgainstBruteForce(unittest.TestCase):
    def test_small_margins_all_weights(self):
        cases = [([1, 1], [1, 1]), ([2, 1], [1, 2]), ([2, 2], [2, 2]),
                 ([3, 1], [2, 2]), ([2, 2, 1], [2, 2, 1]),
                 ([3, 0, 1], [1, 1, 2]), ([0, 0], [0, 0]),
                 ([4], [1, 1, 2]), ([1, 2, 3], [3, 3])]
        for rows, cols in cases:
            for w in WEIGHTS:
                self.assertEqual(count_matrices(rows, cols, w),
                                 brute_count(rows, cols, w),
                                 (rows, cols, w))

    def test_mismatched_sums_zero(self):
        for w in WEIGHTS:
            self.assertEqual(count_matrices([2, 2], [1, 1], w), 0)

    def test_sorted_state_matches_unsorted(self):
        for rows, cols, w in [([3] * 5, [3] * 5, w_binary),
                              ([4] * 4, [4] * 4, w_contingency),
                              ([5, 1, 4], [4, 3, 3], w_linear)]:
            value, _ = count_unsorted_states(rows, cols, w)
            self.assertEqual(count_matrices(rows, cols, w), value)


class TestKnownValues(unittest.TestCase):
    def test_permutations(self):
        for n in range(1, 8):
            self.assertEqual(count_matrices([1] * n, [1] * n, w_binary),
                             math.factorial(n))
            self.assertEqual(count_matrices([1] * n, [1] * n, w_contingency),
                             math.factorial(n))

    def test_binary_regular(self):
        expected = {4: [1, 24, 90, 24], 5: [1, 120, 2040, 2040, 120],
                    6: [1, 720, 67950, 297200, 67950, 720]}
        for n, row in expected.items():
            for d, value in enumerate(row, start=0):
                if d == 0:
                    continue
                self.assertEqual(
                    count_matrices([d] * n, [d] * n, w_binary), value)

    def test_contingency_regular(self):
        self.assertEqual([count_matrices([s] * 3, [s] * 3, w_contingency)
                          for s in range(1, 7)],
                         [6, 21, 55, 120, 231, 406])
        self.assertEqual(count_matrices([4] * 4, [4] * 4, w_contingency),
                         10147)
        self.assertEqual(count_matrices([6] * 5, [6] * 5, w_contingency),
                         164176640)

    def test_two_by_two_closed_form(self):
        # rows (a,b), cols (c,d): entry (0,0) determines everything
        for a, b, c in product(range(6), repeat=3):
            d = a + b - c
            if d < 0:
                continue
            lo = max(0, a - d, c - b)
            hi = min(a, c)
            self.assertEqual(
                count_matrices([a, b], [c, d], w_contingency),
                max(0, hi - lo + 1))

    def test_trivial_weight(self):
        self.assertEqual(count_matrices([0, 0], [0, 0], w_trivial), 1)
        self.assertEqual(count_matrices([1, 0], [1, 0], w_trivial), 0)
        self.assertEqual(count_matrices([2] * 3, [2] * 3, w_trivial), 0)

    def test_complement_symmetry_binary(self):
        for n in range(3, 7):
            for d in range(1, n):
                self.assertEqual(
                    count_matrices([d] * n, [d] * n, w_binary),
                    count_matrices([n - d] * n, [n - d] * n, w_binary))

    def test_transpose_symmetry(self):
        rows, cols = [5, 1, 4, 2], [3, 3, 3, 3]
        for w in WEIGHTS:
            self.assertEqual(count_matrices(rows, cols, w),
                             count_matrices(cols, rows, w))


class TestFeasibility(unittest.TestCase):
    def test_gale_ryser_census(self):
        for rows in product(range(4), repeat=4):
            for cols in product(range(4), repeat=4):
                if sum(rows) != sum(cols):
                    continue
                self.assertEqual(
                    gale_ryser(rows, cols),
                    count_matrices(rows, cols, w_binary) > 0,
                    (rows, cols))

    def test_erdos_gallai_census(self):
        for deg in product(range(5), repeat=5):
            self.assertEqual(erdos_gallai(deg), count_graphs(deg) > 0, deg)


class TestGraphs(unittest.TestCase):
    def test_against_brute(self):
        for deg in [(2, 2, 2, 2), (3, 2, 2, 1), (1, 1, 1, 1, 0),
                    (4, 1, 1, 1, 1), (2, 2, 2, 2, 2), (3, 3, 3, 3, 2)]:
            self.assertEqual(count_graphs(deg), brute_graphs(deg), deg)

    def test_regular_counts(self):
        self.assertEqual([count_graphs([d] * 6) for d in range(6)],
                         [1, 15, 70, 70, 15, 1])
        self.assertEqual([count_graphs([d] * 8) for d in range(8)],
                         [1, 105, 3507, 19355, 19355, 3507, 105, 1])
        self.assertEqual(count_graphs([2] * 10), 286884)

    def test_impossible_degrees(self):
        self.assertEqual(count_graphs([1, 1, 1]), 0)      # odd sum
        self.assertEqual(count_graphs([3, 0, 0]), 0)      # degree >= n
        self.assertEqual(count_graphs([2, 2, 0]), 0)      # not graphical


class TestStructure(unittest.TestCase):
    def test_signed_weight_is_sign_of_total(self):
        # prod (-1)^a_ij = (-1)^(total sum) for every matrix
        for rows, cols in [([2] * 3, [2] * 3), ([3] * 3, [3] * 3),
                           ([4] * 4, [4] * 4), ([5, 1], [3, 3])]:
            sign = -1 if sum(rows) % 2 else 1
            self.assertEqual(count_matrices(rows, cols, w_signed),
                             sign * count_matrices(rows, cols, w_contingency))

    def test_ehrhart_polynomial_birkhoff(self):
        # count(s) for margins (s,...,s) is a polynomial of degree (k-1)^2
        for k in (3, 4):
            deg = (k - 1) ** 2
            vals = [count_matrices([s] * k, [s] * k, w_contingency)
                    for s in range(deg + 3)]
            diffs = finite_differences(vals)
            self.assertTrue(all(x == 0 for x in diffs[deg + 1]))
            self.assertNotEqual(diffs[deg][0], 0)

    def test_ehrhart_leading_coefficients(self):
        # volume of the Birkhoff polytope B_k (Ehrhart leading coefficient)
        for k, lead in [(2, Fraction(1)), (3, Fraction(1, 8)),
                        (4, Fraction(11, 11340))]:
            deg = (k - 1) ** 2
            vals = [count_matrices([s] * k, [s] * k, w_contingency)
                    for s in range(deg + 2)]
            diffs = finite_differences(vals)
            self.assertEqual(diffs[deg][0] / math.factorial(deg), lead)

    def test_entry_distribution_sums_to_one(self):
        for rows, cols, w in [([2, 2], [2, 2], w_contingency),
                              ([4] * 4, [4] * 4, w_contingency),
                              ([3] * 6, [3] * 6, w_binary),
                              ([5, 1, 4], [4, 3, 3], w_linear)]:
            dist = entry_distribution(rows, cols, w)
            self.assertEqual(sum(dist.values()), 1)
            # mean of entry (0,0) under symmetry of equal margins
            if len(set(rows)) == 1 and len(set(cols)) == 1:
                mean = sum(t * p for t, p in dist.items())
                self.assertEqual(mean, Fraction(rows[0], len(cols)))

    def test_entry_distribution_known(self):
        dist = entry_distribution([2, 2], [2, 2], w_contingency)
        self.assertEqual(dist, {0: Fraction(1, 3), 1: Fraction(1, 3),
                                2: Fraction(1, 3)})
        dist = entry_distribution([3] * 6, [3] * 6, w_binary)
        self.assertEqual(dist[1], Fraction(1, 2))

    def test_cap_monotone_and_saturates(self):
        counts = [count_matrices([4] * 4, [4] * 4, w_cap(u))
                  for u in range(6)]
        self.assertEqual(counts, [0, 1, 2371, 8515, 10147, 10147])

    def test_counter_reuse_and_state_reduction(self):
        counter = MarginCounter([3] * 6, w_binary)
        self.assertEqual(counter.count([3] * 6), 297200)
        _, unsorted = count_unsorted_states([3] * 6, [3] * 6, w_binary)
        self.assertLess(counter.states, unsorted)


if __name__ == "__main__":
    unittest.main()
