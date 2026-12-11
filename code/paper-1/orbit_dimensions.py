"""Exact orbit counts behind Table 3 of Paper 1 (Corollary 3.6).

For each n and j, enumerates every j-edge subset of K_n, reduces it to a
canonical form up to graph isomorphism, and counts the classes g_j(n). The
dimension of the vertex-symmetric k-order class is sum_{j<=k} g_j(n).
Also prints the orbit sizes at n = 6 (Table 2). Runs in about a minute.

Usage: python orbit_dimensions.py [max_n]   (default max_n = 8)
"""
import itertools
import sys


def canonical(edges):
    """Lexicographically smallest relabelling of the graph spanned by edges."""
    vertices = sorted({v for e in edges for v in e})
    best = None
    for perm in itertools.permutations(range(len(vertices))):
        relabel = dict(zip(vertices, perm))
        form = tuple(sorted(tuple(sorted((relabel[a], relabel[b]))) for a, b in edges))
        if best is None or form < best:
            best = form
    return best


def orbit_sizes(n, j):
    """Map canonical graph -> number of j-edge subsets of K_n isomorphic to it."""
    all_edges = list(itertools.combinations(range(n), 2))
    sizes = {}
    for subset in itertools.combinations(all_edges, j):
        key = canonical(subset)
        sizes[key] = sizes.get(key, 0) + 1
    return sizes


def main(max_n=8, max_j=4):
    print("n   g_1..g_%d(n)        dim V_k for k = 1..%d" % (max_j, max_j))
    for n in range(3, max_n + 1):
        g = [len(orbit_sizes(n, j)) for j in range(1, max_j + 1)]
        dims = list(itertools.accumulate(g))
        print("%-3d %-18s %s" % (n, g, dims))
    print("\nOrbit sizes at n = 6:")
    for j in (1, 2, 3):
        sizes = orbit_sizes(6, j)
        print("  j=%d: %s, total %d" % (j, sorted(sizes.values()), sum(sizes.values())))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 8)
