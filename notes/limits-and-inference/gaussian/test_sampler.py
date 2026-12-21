"""Independent, non-induced edge-subset enumeration on tiny graphs."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb
import unittest

import numpy as np

from sampler import compile_library, null_moments, sample, stats_from_bitsets


def recount(n, graph):
    edges = [e for e, on in zip(combinations(range(n), 2), graph) if on]
    w = sum(len(set(a + b)) == 3 for a, b in combinations(edges, 2))
    triples = Counter(tuple(sorted(Counter(a+b+c).values()))
                      for a, b, c in combinations(edges, 3))
    t, h, p, separate = (triples[key] for key in
                        [(2, 2, 2), (1, 1, 1, 3), (1, 1, 2, 2), (1, 1, 1, 1, 2)])
    nb = [0]*n
    for u, v in edges:
        nb[u] |= 1 << v
        nb[v] |= 1 << u
    assert (len(edges), w, t) == stats_from_bitsets(nb, n)
    assert separate == (len(edges)-2)*w - 3*h - 2*p - 3*t
    return np.array([len(edges), w, t, h, p, separate])


class Checks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not hasattr(cls, "lib"):
            cls.lib = compile_library()

    def test_numpy_replay(self):
        if self.lib is None:
            self.skipTest("C++ accelerator disabled")
        rng = np.random.default_rng(9981)
        for b in [[1.2185, -1, -2], [-2, 1, 3, -4, 2, -1], *np.eye(6)*2]:
            graph = rng.integers(0, 2, 55, dtype=np.uint8)
            copy = graph.copy()
            args = (b, 772, 12, 7, 100, len(b) == 6)
            a, rate_a = sample(self.lib, 11, graph, *args)
            c, rate_c = sample(None, 11, copy, *args)
            np.testing.assert_array_equal(a, c)
            np.testing.assert_array_equal(graph, copy)
            self.assertEqual(rate_a, rate_c)

    def test_exact_null(self):
        for m in range(11):
            values = []
            for edges in combinations(range(10), m):
                graph = np.zeros(10, np.uint8)
                graph[list(edges)] = 1
                values.append(int(recount(5, graph)[1]))
            mean = Fraction(sum(values), len(values))
            var = Fraction(sum(x*x for x in values), len(values)) - mean**2
            self.assertEqual(null_moments(5, m), (mean, var))

    def test_stationary_means(self):
        # Exhaustive reference probabilities, independent of the change formulas.
        # Check sign, scaling, and the 2K2 correction using both transition laws.
        for fixed, n in [(True, 6), (False, 5)]:
            graph = np.zeros(comb(n, 2), np.uint8)
            b = [1, -3, 2, -2, -9, 4] if fixed else [1.2185, -1, -2]
            reference, weights = [], []
            for m in ([6] if fixed else range(len(graph)+1)):
                for edges in combinations(range(len(graph)), m):
                    graph.fill(0)
                    graph[list(edges)] = 1
                    counts = recount(n, graph)
                    _, w, t, h, p, sep = counts
                    match = (comb(m, 2)-w)/n**2
                    if fixed:
                        terms = [w/n, t/n, h/n**2, p/n**2, sep/n**3, match]
                    else:
                        terms = [m, w/n, match]
                    weights.append(np.exp(-np.dot(b, terms)))
                    reference.append(counts if fixed else counts[:2])
            expected = np.average(reference, weights=weights, axis=0)
            out, _ = sample(self.lib, n, graph, b, 182, 200, 5, 60000, fixed)
            batches = out.reshape(120, 500, -1).mean(axis=1)
            error = batches.std(axis=0, ddof=1)/np.sqrt(len(batches))
            self.assertTrue(np.all(abs(out.mean(axis=0)-expected) < 6*error+1e-10))

    def test_swaps(self):
        rng = np.random.default_rng(591)
        for n, m in ((6, 3), (7, 11), (8, 24), (9, 17)):
            graph = np.zeros(comb(n, 2), np.uint8)
            graph[rng.choice(len(graph), m, replace=False)] = 1
            for b in [[-2, 1, 3, -4, 2, -1], *np.eye(6)*3]:
                for steps in (1, 1, 5, 37, 701):
                    counts, _ = sample(self.lib, n, graph, b, int(rng.integers(2**32)),
                                       0, steps, 1)
                    self.assertEqual(graph.sum(), m)
                    expected = recount(n, graph)
                    mask = counts[0] >= 0
                    if b[4]:
                        self.assertTrue(mask.all())
                    np.testing.assert_array_equal(counts[0, mask], expected[mask])

    def test_glauber(self):
        graph = np.zeros(21, np.uint8)
        for i in range(20):
            counts, _ = sample(self.lib, 7, graph, [1.2185, -1, -2], i, 1, 1, 7, False)
            np.testing.assert_array_equal(counts[-1], recount(7, graph)[:2])


if __name__ == "__main__":
    unittest.main()
