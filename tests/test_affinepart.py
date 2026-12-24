import random
import unittest
from collections import Counter
from fractions import Fraction

from affinepartlab.core import (
    affine_subspaces, block_direction, census, check_partition,
    direction_pattern, equality_types, fractal_blocks, greedy_merge_trial,
    homog_count, homog_dint_distribution, linear_subspaces, list_partitions,
    merge_terminals, n_extremal, points, rank_q, ratio_c, slack,
    slack_distribution,
)


class TestSubspaces(unittest.TestCase):
    def test_linear_subspace_counts(self):
        # tong Gaussian binomial: F2^3: 1+7+7+1; F3^2: 1+4+1
        self.assertEqual(len(linear_subspaces(2, 3)), 16)
        self.assertEqual(len(linear_subspaces(3, 2)), 6)
        self.assertEqual(len(linear_subspaces(2, 4)), 67)

    def test_affine_subspace_counts_by_dim(self):
        am = affine_subspaces(2, 4)
        self.assertEqual(Counter(d for d, _ in am.values()),
                         Counter({0: 16, 1: 120, 2: 140, 3: 30, 4: 1}))
        am = affine_subspaces(3, 3)
        self.assertEqual(Counter(d for d, _ in am.values()),
                         Counter({0: 27, 1: 117, 2: 39, 3: 1}))

    def test_rank(self):
        self.assertEqual(rank_q([(1, 0), (0, 1), (1, 1)], 2), 2)
        self.assertEqual(rank_q([(1, 1), (2, 2)], 3), 1)
        self.assertEqual(rank_q([], 2), 0)

    def test_block_direction(self):
        line = frozenset({(0, 1), (1, 1), (2, 1)})
        self.assertEqual(block_direction(3, line),
                         frozenset({(0, 0), (1, 0), (2, 0)}))
        # 4 diem khong phai mat phang affine trong F2^3
        bad = frozenset({(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)})
        self.assertIsNone(block_direction(2, bad))
        # kich thuoc khong phai luy thua q
        self.assertIsNone(block_direction(2, frozenset({(0, 0), (1, 0), (0, 1)})))


class TestCensus(unittest.TestCase):
    def test_totals(self):
        self.assertEqual(sum(census(2, 2).values()), 11)
        self.assertEqual(sum(census(2, 3).values()), 912)
        self.assertEqual(sum(census(3, 2).values()), 30)

    def test_inequality_holds_everywhere(self):
        for q, n in [(2, 2), (2, 3), (2, 4), (3, 2)]:
            cen = census(q, n)
            for (s, prof, dint) in cen:
                self.assertGreaterEqual(slack(q, n, s, dint), 0)

    def test_slack_distribution_f2_3(self):
        self.assertEqual(slack_distribution(2, 3),
                         Counter({0: 232, 1: 441, 2: 210, 3: 28, 4: 1}))

    def test_slack_parity_q3(self):
        # khoi co kich thuoc le -> s le -> slack chan khi q = 3
        for sl in slack_distribution(3, 2):
            self.assertEqual(sl % 2, 0)

    def test_equality_types_f2_3(self):
        eq = equality_types(2, 3)
        self.assertEqual(eq[(4, (0, 4), 0)], 98)
        self.assertEqual(eq[(4, (2, 1, 1), 0)], 84)
        self.assertEqual(sum(eq.values()), 232)

    def test_equality_types_f3_2(self):
        eq = equality_types(3, 2)
        self.assertEqual(eq[(3, (0, 3), 1)], 4)
        self.assertEqual(eq[(5, (3, 2), 0)], 12)

    def test_list_partitions_matches_census(self):
        parts = list_partitions(2, 3)
        self.assertEqual(len(parts), 912)
        full = (1 << 8) - 1
        for p in parts:
            union = 0
            for mask, dim, S in p:
                self.assertEqual(union & mask, 0)
                union |= mask
            self.assertEqual(union, full)

    def test_direction_patterns_four_lines(self):
        # 98 phan hoach 4 duong thang dang thuc: 56 huong phan biet het
        # (khoi xay dung them cua q=2) + 42 kieu 2+2 (the fractal)
        parts = [p for p in list_partitions(2, 3)
                 if len(p) == 4 and all(d == 1 for _, d, _ in p)]
        pats = Counter(direction_pattern(p) for p in parts)
        self.assertEqual(pats[(1, 1, 1, 1)], 56)
        self.assertEqual(pats[(2, 2)], 42)
        self.assertEqual(pats[(4,)], 7)  # 4 duong thang song song, dint=1


class TestHomog(unittest.TestCase):
    def test_c_2_2(self):
        self.assertEqual([homog_count(2, n, 2) for n in (2, 3, 4, 5)],
                         [1, 105, 1505, 15345])

    def test_c_3_1_parallel_only(self):
        for n in (1, 2, 3):
            self.assertEqual(homog_count(3, n, 1), (3 ** n - 1) // 2)

    def test_c_3_2(self):
        self.assertEqual(homog_count(3, 2, 2), 1)
        self.assertEqual(homog_count(3, 3, 2), 17641)

    def test_homog_dint_sharpness(self):
        # n = N_q(m): dint = 0 dat duoc; n = N+1: dint >= 1
        self.assertEqual(homog_dint_distribution(2, 3, 2),
                         Counter({0: 98, 1: 7}))
        self.assertEqual(homog_dint_distribution(2, 4, 2),
                         Counter({1: 1470, 2: 35}))
        self.assertEqual(homog_dint_distribution(3, 3, 2),
                         Counter({0: 17628, 1: 13}))

    def test_ratio_c_exact(self):
        self.assertEqual(ratio_c(2, 3, 2), Fraction(105, 512))
        self.assertEqual(n_extremal(2, 3), 7)
        self.assertEqual(n_extremal(3, 2), 4)


class TestFractal(unittest.TestCase):
    def test_fractal_extremal(self):
        for q, m in [(2, 2), (2, 3), (3, 1), (3, 2)]:
            N, blocks = fractal_blocks(q, m)
            self.assertEqual(N, n_extremal(q, m))
            self.assertEqual(len(blocks), q ** m)
            dims, dint = check_partition(q, N, blocks)
            self.assertEqual(set(dims), {N - m})
            self.assertEqual(dint, 0)
            self.assertEqual(slack(q, N, q ** m, dint), 0)


class TestMerge(unittest.TestCase):
    def test_merge_terminals_f2_3(self):
        terms, seqs, by_s = merge_terminals(2, 3)
        # trang thai ket thuc: 56 phan hoach 4 duong thang huong phan biet
        # + 7 phan hoach 2 mat phang song song; tat ca deu dang thuc
        self.assertEqual(terms, Counter({(4, (0, 4), 0): 56,
                                         (2, (0, 0, 2), 2): 7}))
        self.assertEqual(seqs, 6384)
        self.assertEqual(by_s, Counter({2: 5040, 4: 1344}))

    def test_merge_q3_stuck_immediately(self):
        # hop 2 diem khong phai duong thang F3: khong gop duoc gi
        terms, seqs, by_s = merge_terminals(3, 2)
        self.assertEqual(terms, Counter({(9, (9,), 0): 1}))
        self.assertEqual(seqs, 1)

    def test_greedy_merge_seeded(self):
        rng = random.Random(20261224)
        finals = [greedy_merge_trial(2, 3, rng) for _ in range(50)]
        self.assertTrue(set(finals) <= {2, 4})


if __name__ == "__main__":
    unittest.main()
