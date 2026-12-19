import random
import unittest

from xysum_lab.core import (
    balanced_merge, fam_ap, fam_blocks, fam_distinct, fam_duplicates,
    fam_original, fam_outliers, fam_random_range, fam_scales,
    fam_symmetric, forest_kernel, gap_indistinguishable, heap_merge,
    mergesort_count, nullspace_basis, oracle, sorted_pairs,
    staircase_class, theorem1_bounds,
)


class TestOracle(unittest.TestCase):
    def test_ap_support(self):
        oc = oracle(*fam_ap(50))
        self.assertEqual(oc["S"], 99)
        self.assertEqual(oc["N"], 2500)
        self.assertEqual(oc["max_mult"], 50)

    def test_distinct_support(self):
        oc = oracle(*fam_distinct(30))
        self.assertEqual(oc["S"], 900)
        self.assertEqual(oc["redundant"], 0)
        self.assertEqual(oc["equalities"], 0)

    def test_paper_example_supports(self):
        # S values reported in the paper's Table 4.
        self.assertEqual(oracle(*fam_original(64))["S"], 568)
        self.assertEqual(oracle(*fam_original(256))["S"], 4336)
        self.assertEqual(oracle(*fam_symmetric(16))["S"], 138)
        self.assertEqual(oracle(*fam_symmetric(64))["S"], 822)
        self.assertEqual(oracle(*fam_symmetric(256))["S"], 5358)

    def test_equalities_vs_redundant(self):
        oc = oracle(*fam_ap(20))
        # sum C(m,2) >> N - S: counting equations overcounts redundancy.
        self.assertGreater(oc["equalities"], 5 * oc["redundant"])


class TestMerges(unittest.TestCase):
    def _check(self, X, Y):
        want = sorted_pairs(X, Y)
        self.assertEqual(balanced_merge(X, Y)["order"], want)
        self.assertEqual(heap_merge(X, Y)["order"], want)

    def test_all_families(self):
        rng = random.Random(7)
        for X, Y in [fam_ap(33), fam_distinct(33), fam_original(64),
                     fam_symmetric(32), fam_scales(64), fam_blocks(64),
                     fam_random_range(50, 80, rng),
                     fam_outliers(64, 5, rng),
                     fam_duplicates(60, 6, rng)]:
            self._check(X, Y)

    def test_singleton_and_ties(self):
        self._check([5], [7])
        self._check([1, 1, 1], [2, 2])

    def test_balanced_beats_heap_when_support_small(self):
        X, Y = fam_ap(128)
        self.assertLess(balanced_merge(X, Y)["steps"],
                        heap_merge(X, Y)["comparisons"] // 4)

    def test_theorem1_bounds_cover_records(self):
        for X, Y in [fam_ap(64), fam_scales(64), fam_symmetric(32),
                      fam_distinct(64)]:
            bm = balanced_merge(X, Y)
            tb = theorem1_bounds(X, Y)
            self.assertLessEqual(bm["records_read"],
                                 3 * tb["bound_s"] + tb["N"])

    def test_orientation_matters_original(self):
        X, Y = fam_original(256)
        forward = balanced_merge(X, Y)["records_read"]
        transposed = balanced_merge(Y, X)["records_read"]
        self.assertLess(transposed, forward)

    def test_mergesort_count(self):
        out, comps = mergesort_count([3, 1, 2, 1])
        self.assertEqual(out, [1, 1, 2, 3])
        self.assertGreater(comps, 0)


class TestLinearAlgebra(unittest.TestCase):
    def test_nullspace_basis_annihilates_rows(self):
        rng = random.Random(3)
        d, p = 12, 1000003
        rows = []
        for _ in range(8):
            row = {}
            for c in rng.sample(range(d), 4):
                row[c] = rng.choice([1, -1])
            rows.append(row)
        basis = nullspace_basis(rows, d, p)
        for vec in basis:
            for row in rows:
                self.assertEqual(
                    sum(v * vec[c] for c, v in row.items()) % p, 0)

    def test_nullspace_full_rank(self):
        rows = [{0: 1}, {1: 1}, {2: 1}]
        self.assertEqual(nullspace_basis(rows, 3, 101), [])

    def test_nullspace_no_rows(self):
        self.assertEqual(len(nullspace_basis([], 5, 101)), 5)

    def test_staircase_class(self):
        U, V = list(range(10)), list(range(10))
        cells, visits = staircase_class(U, V, 9)
        self.assertEqual(len(cells), 10)
        self.assertLessEqual(visits, 20)
        cells, _ = staircase_class(U, V, 100)
        self.assertEqual(cells, [])


class TestForestKernel(unittest.TestCase):
    def test_representatives_at_least_S(self):
        for X, Y in [fam_ap(64), fam_scales(64), fam_symmetric(32)]:
            r = forest_kernel(X, Y, random.Random(11))
            self.assertGreaterEqual(r["R_kernel_all"], oracle(X, Y)["S"])
            self.assertGreaterEqual(r["R_rand"], oracle(X, Y)["S"])
            self.assertTrue(r["passed"])

    def test_forest_helps_vs_draws_only(self):
        X, Y = fam_scales(128)
        r = forest_kernel(X, Y, random.Random(5))
        self.assertLess(r["R_kernel_all"], r["R_kernel_draws"] // 2)

    def test_kernel_beats_direct_merging(self):
        X, Y = fam_scales(128)
        r = forest_kernel(X, Y, random.Random(5))
        self.assertLess(r["R_kernel_all"], r["R_direct_all"])

    def test_distinct_nothing_to_merge(self):
        X, Y = fam_distinct(64)
        r = forest_kernel(X, Y, random.Random(5))
        self.assertEqual(r["R_kernel_all"], 64 * 64)
        self.assertEqual(r["forest_edges"], 0)

    def test_forced_prime_two_fallback(self):
        # Paper Section 5.7: forcing modulus 2 makes all checks fail and
        # the algorithm falls back to sorting individual cells.
        X, Y = fam_ap(32)
        r = forest_kernel(X, Y, random.Random(5), forced_prime=2)
        self.assertFalse(r["passed"])
        self.assertEqual(r["R_rand"], r["P"])

    def test_listed_cells_near_expectation(self):
        X, Y = fam_scales(128)
        r = forest_kernel(X, Y, random.Random(5), ablations=False)
        self.assertAlmostEqual(r["listed"] / r["listed_expected"], 1.0,
                               delta=0.35)

    def test_forest_edges_at_most_d(self):
        X, Y = fam_scales(128)
        r = forest_kernel(X, Y, random.Random(5), ablations=False)
        self.assertLessEqual(r["forest_edges"], r["d"])

    def test_duplicates_dedup_shrinks_grid(self):
        rng = random.Random(9)
        X, Y = fam_duplicates(128, 8, rng)
        r = forest_kernel(X, Y, random.Random(5), ablations=False)
        self.assertLess(r["P"], 128 * 128 // 4)


class TestGap(unittest.TestCase):
    def test_gap_order_invisible(self):
        out = gap_indistinguishable()
        self.assertEqual([round(v, 6) for v in out[1.5]["order"]],
                         [0, 1, 1.5, 2.5])
        self.assertEqual(out[3.0]["order"], [0, 1, 3, 4])
        # First two gaps swap order although pair-sum order is identical.
        self.assertGreater(out[1.5]["gaps"][0], out[1.5]["gaps"][1])
        self.assertLess(out[3.0]["gaps"][0], out[3.0]["gaps"][1])


if __name__ == "__main__":
    unittest.main()
