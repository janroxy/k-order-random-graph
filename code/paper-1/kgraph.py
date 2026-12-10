"""Samplers and exact formulas for k-order random graphs (Paper 1).

Convention (Paper 1, Definition 2.x): P_f(S) = exp(-f(S)) / Z_f, where
f(S) = sum over T subset of S of mu(T), with mu(T) = 0 for |T| > k.
"""
import numpy as np
from scipy.special import gammaln, logsumexp
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components


def binom_float(s, j):
    """C(s, j) as floats for an integer array s and small integer j."""
    s = np.asarray(s, dtype=float)
    out = np.ones_like(s)
    for i in range(j):
        out *= (s - i) / (i + 1)
    return np.where(s >= j, out, 0.0)


def log_edge_count_weights(m, mus):
    """log w(s), s = 0..m, for an S_{E*}-invariant model with coefficients mus = (mu_1, ..., mu_k).

    w(s) = C(m, s) exp(-sum_j mu_j C(s, j)) / Z   (Theorem: mixture representation).
    """
    s = np.arange(m + 1)
    logw = gammaln(m + 1) - gammaln(s + 1) - gammaln(m - s + 1)
    for j, mu in enumerate(mus, start=1):
        logw = logw - mu * binom_float(s, j)
    return logw - logsumexp(logw)


def edge_count_moments(m, mus):
    logw = log_edge_count_weights(m, mus)
    w = np.exp(logw)
    s = np.arange(m + 1)
    mean = float(np.sum(w * s))
    var = float(np.sum(w * (s - mean) ** 2))
    return mean, var


def sample_edge_counts(rng, m, mus, size):
    w = np.exp(log_edge_count_weights(m, mus))
    return rng.choice(m + 1, size=size, p=w / w.sum())


def sample_gnm_edges(rng, n, s):
    """Uniform s-edge subgraph of K_n, returned as arrays (u, v) with u < v."""
    m = n * (n - 1) // 2
    if 2 * s > m:
        idx = rng.choice(m, size=s, replace=False)
    else:
        # rejection sampling of distinct indices; fast when s is small relative to m
        idx = np.unique(rng.integers(0, m, size=s + s // 10 + 10))
        while len(idx) < s:
            idx = np.unique(np.concatenate([idx, rng.integers(0, m, size=s - len(idx) + 10)]))
        idx = rng.permutation(idx)[:s]
    # invert the row-major index of the strict upper triangle
    u = (n - 2 - np.floor(np.sqrt(-8 * idx + 4 * n * (n - 1) - 7) / 2.0 - 0.5)).astype(np.int64)
    v = idx + u + 1 - m + (n - u) * ((n - u) - 1) // 2
    return u, v.astype(np.int64)


def largest_component_fraction(n, u, v):
    if len(u) == 0:
        return 1.0 / n
    a = coo_matrix((np.ones(len(u)), (u, v)), shape=(n, n))
    _, labels = connected_components(a, directed=False)
    return np.bincount(labels).max() / n


def degree_variance_formula(n, m, mean_s, var_s):
    """Exact Var(d_v) for an S_{E*}-invariant model (Proposition: degree variance)."""
    pbar = mean_s / m
    return (n - 1) * pbar * (1 - pbar) + 4.0 / (n * (n + 1)) * (var_s - m * pbar * (1 - pbar))


def giant_beta(c, iters=2000):
    """Largest solution of beta = 1 - exp(-c beta)."""
    if c <= 1:
        return 0.0
    b = 1.0
    for _ in range(iters):
        b = 1 - np.exp(-c * b)
    return b


class EdgeTriangleSampler:
    """Single-edge-flip Metropolis-Hastings for f(S) = mu1 |S| + muK3 * #triangles(S).

    This is the S_n-invariant k = 3 model whose only non-zero orbit coefficients are
    the single edge and the triangle. Adjacency is kept as Python int bitsets.
    """

    def __init__(self, n, mu1, mu_k3, rng):
        self.n, self.mu1, self.mu_k3, self.rng = n, mu1, mu_k3, rng
        self.adj = [0] * n
        self.edges = 0

    def triangles_closed(self, u, v):
        return (self.adj[u] & self.adj[v]).bit_count()

    def step_block(self, steps):
        n, mu1, mu3, adj = self.n, self.mu1, self.mu_k3, self.adj
        us = self.rng.integers(0, n, size=steps)
        vs = self.rng.integers(0, n - 1, size=steps)
        logu = np.log(self.rng.random(steps))
        for i in range(steps):
            u = int(us[i]); v = int(vs[i])
            if v >= u:
                v += 1
            t = (adj[u] & adj[v]).bit_count()
            delta = mu1 + mu3 * t              # Delta_e f(S) = f(S + e) - f(S - e)
            present = (adj[u] >> v) & 1
            # add: accept w.p. min(1, exp(-delta)); remove: min(1, exp(+delta))
            log_ratio = delta if present else -delta
            if log_ratio >= 0 or logu[i] < log_ratio:
                adj[u] ^= 1 << v
                adj[v] ^= 1 << u
                self.edges += -1 if present else 1

    def adjacency_matrix(self):
        n = self.n
        a = np.zeros((n, n), dtype=np.int64)
        for u in range(n):
            x = self.adj[u]
            while x:
                b = x & -x
                a[u, b.bit_length() - 1] = 1
                x ^= b
        return a


def clustering_and_density(a):
    n = a.shape[0]
    deg = a.sum(1)
    tri = np.trace(a @ a @ a) / 6
    wedges = float(np.sum(deg * (deg - 1)) / 2)
    m = n * (n - 1) / 2
    return (3 * tri / wedges if wedges else 0.0), a.sum() / 2 / m
