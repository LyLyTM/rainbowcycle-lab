import unittest
from fractions import Fraction
from itertools import combinations, product

from rainbowcyclelab.core import (
    census, complete_bipartite, cycle, degree_two_graphs, disjoint_union,
    diversity_stats, gap_type, greedy_census, has_rainbow, independent_sets,
    is_independent, max_degree, max_rainbow_size, path,
    rainbow_assignments, rainbow_count_stats, transversal_max,
)


def brute_has_rainbow(adj, family, m):
    """Independent brute force: choose m indices and one vertex from each."""
    for idx in combinations(range(len(family)), m):
        pools = [[v for v in range(len(adj)) if family[i] >> v & 1]
                 for i in idx]
        for verts in product(*pools):
            if len(set(verts)) < m:
                continue
            mask = 0
            for v in verts:
                mask |= 1 << v
            if is_independent(adj, mask):
                return True
    return False


class TestOracle(unittest.TestCase):
    def test_oracle_matches_brute_force(self):
        adj = cycle(7)
        sets = independent_sets(adj, 3)
        for a in sets:
            for b in sets:
                for c in sets:
                    fam = (a, b, c)
                    for m in (1, 2, 3):
                        self.assertEqual(
                            has_rainbow(adj, fam, m),
                            brute_has_rainbow(adj, fam, m))

    def test_k_smaller_than_m_impossible(self):
        adj = cycle(9)
        fam = tuple(independent_sets(adj, 4)[:3])
        self.assertFalse(has_rainbow(adj, fam, 4))
        self.assertEqual(max_rainbow_size(adj, fam), 3)

    def test_independent_set_counts(self):
        # C_{2n+1}: exactly 2n+1 maximum-ish n-sets (one double gap)
        for n in range(2, 7):
            self.assertEqual(len(independent_sets(cycle(2 * n + 1), n)),
                             2 * n + 1)
        self.assertEqual(len(independent_sets(cycle(8), 4)), 2)
        self.assertEqual(len(independent_sets(cycle(10), 4)), 25)


class TestThreshold(unittest.TestCase):
    def test_t_equal_2n_sharp(self):
        # Only the two constant families (all-even / all-odd) succeed.
        for n in range(2, 7):
            c = census(cycle(2 * n), n, n, n)
            self.assertEqual(c["good"], 2)
            self.assertEqual(c["fraction"], Fraction(1, 2 ** (n - 1)))

    def test_t_at_least_2n_plus_1_always(self):
        for n, t in [(2, 5), (3, 7), (3, 8), (4, 9), (4, 10),
                     (5, 11), (6, 13)]:
            c = census(cycle(t), n, n, n, with_dist=False)
            self.assertEqual(c["fraction"], 1, (n, t))

    def test_max_rainbow_at_t_equal_2n(self):
        c = census(cycle(8), 4, 4, 4)
        self.assertEqual(c["max_rainbow_dist"], {3: 14, 4: 2})


class TestDegreeTwo(unittest.TestCase):
    def test_d2_census_n3(self):
        total = good = 0
        for _spec, adj in degree_two_graphs(8):
            if not independent_sets(adj, 3):
                continue
            self.assertLessEqual(max_degree(adj), 2)
            c = census(adj, 3, 2, 2, with_dist=False)
            total += c["families"]
            good += c["good"]
        self.assertEqual((total, good), (49756, 49756))

    def test_d2_census_n4(self):
        total = good = 0
        for _spec, adj in degree_two_graphs(7):
            if not independent_sets(adj, 4):
                continue
            c = census(adj, 4, 3, 3, with_dist=False)
            total += c["families"]
            good += c["good"]
        self.assertEqual((total, good), (82939, 82939))

    def test_degree_three_counterexample(self):
        # K_{3,3}: left/right are independent 3-sets, every cross pair
        # adjacent, so the mixed family has no rainbow pair.
        adj = complete_bipartite(3, 3)
        self.assertEqual(max_degree(adj), 3)
        left, right = 0b000111, 0b111000
        self.assertTrue(is_independent(adj, left))
        self.assertTrue(is_independent(adj, right))
        self.assertEqual(max_rainbow_size(adj, (left, right)), 1)
        self.assertEqual(transversal_max(adj, (left, right)), 2)
        c = census(adj, 3, 2, 2, with_dist=False)
        self.assertEqual(c["fraction"], Fraction(1, 2))

    def test_knn_fraction(self):
        for n in range(3, 6):
            c = census(complete_bipartite(n, n), n, n - 1, n - 1,
                       with_dist=False)
            self.assertEqual(c["fraction"], Fraction(1, 2 ** (n - 2)))


class TestCounts(unittest.TestCase):
    def test_count_stats_c9(self):
        r = rainbow_count_stats(cycle(9), 4, 4, 4)
        self.assertEqual(r["mean_assign"], Fraction(2048, 243))
        self.assertEqual(r["mean_vertex"], Fraction(7, 3))
        self.assertEqual(r["min_assign"], 2)
        self.assertEqual(r["vertex_dist"], {1: 675, 2: 3240, 3: 2430, 4: 216})

    def test_count_stats_c7(self):
        r = rainbow_count_stats(cycle(7), 3, 3, 3)
        self.assertEqual(r["mean_assign"], Fraction(162, 49))
        self.assertEqual(r["min_assign"], 1)

    def test_diversity_decreases_assignments(self):
        d = diversity_stats(cycle(9), 4, 4, 4)
        self.assertEqual(d[1], (9, Fraction(24)))
        means = [d[i][1] for i in sorted(d)]
        self.assertEqual(means, sorted(means, reverse=True))

    def test_gap_types(self):
        from collections import Counter
        self.assertEqual(
            Counter(gap_type(9, s) for s in independent_sets(cycle(9), 4)),
            Counter({(1, 1, 1, 2): 9}))
        self.assertEqual(
            Counter(gap_type(10, s) for s in independent_sets(cycle(10), 4)),
            Counter({(1, 1, 2, 2): 15, (1, 1, 1, 3): 10}))

    def test_two_rotations(self):
        adj = cycle(9)
        a = sum(1 << v for v in (0, 2, 4, 6))
        b = sum(1 << v for v in (1, 3, 5, 7))   # rotation by 1, disjoint
        c = sum(1 << v for v in (2, 4, 6, 8))   # rotation by 2
        self.assertEqual(len(rainbow_assignments(adj, (a, a, b, b), 4)), 4)
        self.assertEqual(len(rainbow_assignments(adj, (a, a, c, c), 4)), 24)


class TestGreedy(unittest.TestCase):
    def test_greedy_fractions_c9(self):
        adj = cycle(9)
        self.assertEqual(greedy_census(adj, 4, 4, 4, "label")["fraction"],
                         Fraction(1889, 6561))
        self.assertEqual(
            greedy_census(adj, 4, 4, 4, "least_blocking")["fraction"],
            Fraction(1939, 2187))
        self.assertEqual(
            greedy_census(adj, 4, 4, 4, "most_constrained")["fraction"],
            Fraction(3107, 6561))

    def test_greedy_never_guaranteed(self):
        for n, t in [(3, 7), (4, 9), (5, 11)]:
            for strat in ("label", "reverse", "least_blocking",
                          "most_constrained"):
                g = greedy_census(cycle(t), n, n, n, strat)
                self.assertLess(g["fraction"], 1, (n, strat))


class TestOtherGraphs(unittest.TestCase):
    def test_paths_and_unions_m_equal_n(self):
        cases = [(path(9), 4), (disjoint_union(cycle(5), cycle(5)), 4),
                 (disjoint_union(path(4), path(4)), 4)]
        for adj, n in cases:
            c = census(adj, n, n, n, with_dist=False)
            self.assertEqual(c["fraction"], 1)

    def test_transversal_always_full_on_c8_but_rainbow_not(self):
        adj = cycle(8)
        sets = independent_sets(adj, 4)
        for a in sets:
            for b in sets:
                for c_ in sets:
                    for d in sets:
                        fam = (a, b, c_, d)
                        self.assertEqual(transversal_max(adj, fam), 4)


if __name__ == "__main__":
    unittest.main()
