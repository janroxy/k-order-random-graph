"""I5: one-graph tests of 'no shape' on real networks.

For each observed simple undirected graph (isolated vertices dropped) we compute
  M = edges, W = wedges (2-paths), T = triangles,
and three tests:

1. Conditional wedge test given M (null G(n, M), exact for every
   edge-exchangeable model of Paper 1, including Erdos-Renyi):
   Z_W = (W - E[W|M]) / sd_W.  W is a function of the degree variance.
2. Conditional triangle test given M (same null): Z_T.
3. Degree-preserving triangle test: null = uniform simple graph with the
   observed degree sequence, sampled by double-edge-swap MCMC. This asks
   whether triangles exceed what the degrees alone produce, i.e. it
   separates a triangle effect from the wedge/degree effect.

Null sds and p-values come from seeded Monte Carlo (draws of G(n, M); thinned
swap-chain states); the numbers of draws, burn-in and thinning depend on the
size of the graph (see settings()). p-values are one-sided, upper tail,
(1 + #{null >= obs}) / (1 + reps).

Also reported: the I3/L4 effective wedge parameter estimate
  b_eff_hat = (n q / s^2 - 1) / q,  q = rho(1 - rho),  rho = M / C(n, 2),
  s^2 = degree variance; under the dense model s^2 / (n q) -> 1/(1 + b_eff q).
On sparse heterogeneous graphs this is only descriptive (negative = more
degree spread than Erdos-Renyi, i.e. attractive wedges).

Usage: python I5_real_networks.py [edge-list files ...]
Each extra file is read as a whitespace-separated edge list 'u v' (comments '#').
"""
import math
import os
import random
import sys

import networkx as nx
import numpy as np
import scipy.sparse as sp

SEED = 20261221


def simple(G):
    H = nx.Graph()
    H.add_edges_from((u, v) for u, v in G.edges() if u != v)
    return nx.convert_node_labels_to_integers(H)


def counts(A):
    """A: scipy.sparse CSR 0/1 symmetric adjacency."""
    deg = np.asarray(A.sum(1)).ravel().astype(np.int64)
    M = int(deg.sum() // 2)
    W = int((deg * (deg - 1) // 2).sum())
    T = int(round((A @ A).multiply(A).sum() / 6))
    return M, W, T, deg


def cond_means(n, M):
    m = n * (n - 1) // 2
    EW = n * math.comb(n - 1, 2) * M * (M - 1) / (m * (m - 1))
    ET = math.comb(n, 3) * M * (M - 1) * (M - 2) / (m * (m - 1) * (m - 2))
    return EW, ET


def pair_from_index(k, n):
    """Linear index in the row-major upper triangle -> (i, j), i < j."""
    k = np.asarray(k, dtype=np.int64)
    i = (n - 2 - np.floor(np.sqrt(-8.0 * k + 4.0 * n * (n - 1) - 7) / 2.0 - 0.5)).astype(np.int64)
    j = k + i + 1 - n * (n - 1) // 2 + (n - i) * ((n - i) - 1) // 2
    return i, j


def adjacency(n, i, j):
    A = sp.coo_matrix((np.ones(len(i), dtype=np.int64), (i, j)), shape=(n, n))
    return (A + A.T).tocsr()


def gnm_null(n, M, reps, rng):
    m = n * (n - 1) // 2
    W = np.empty(reps); T = np.empty(reps)
    for r in range(reps):
        i, j = pair_from_index(rng.choice(m, M, replace=False), n)
        _, W[r], T[r], _ = counts(adjacency(n, i, j))
    return W, T


def degree_null(G, reps, seed, burn, thin):
    """Triangle counts along a double-edge-swap chain (degrees fixed).

    burn, thin: proposed swaps per edge before the first recorded state and
    between recorded states. The triangle count is updated incrementally.
    """
    rnd = random.Random(seed)
    n = G.number_of_nodes()
    edges = [tuple(e) for e in G.edges()]
    adj = [set(G.neighbors(v)) for v in range(n)]
    M = len(edges)
    T = sum(len(adj[u] & adj[v]) for u, v in edges) // 3

    def swap_once(T):
        i, j = rnd.randrange(M), rnd.randrange(M)
        if i == j:
            return T
        a, b = edges[i]
        c, d = edges[j]
        if rnd.random() < 0.5:
            c, d = d, c
        # a-b, c-d  ->  a-d, c-b
        if len({a, b, c, d}) < 4 or d in adj[a] or b in adj[c]:
            return T
        T -= len(adj[a] & adj[b]); adj[a].discard(b); adj[b].discard(a)
        T -= len(adj[c] & adj[d]); adj[c].discard(d); adj[d].discard(c)
        T += len(adj[a] & adj[d]); adj[a].add(d); adj[d].add(a)
        T += len(adj[c] & adj[b]); adj[c].add(b); adj[b].add(c)
        edges[i] = (a, d); edges[j] = (c, b)
        return T

    trace = []
    for s in range(burn):
        for _ in range(M):
            T = swap_once(T)
        trace.append(T)
    out = np.empty(reps)
    for r in range(reps):
        for _ in range(thin * M):
            T = swap_once(T)
        out[r] = T
    return out, trace


def settings(M):
    """(G(n,M) draws, swap-chain states, burn-in and thinning in swaps per edge)."""
    if M <= 5000:
        return 2000, 1000, 50, 5
    if M <= 50000:
        return 200, 200, 50, 2
    return 100, 100, 20, 1


def pval(null, obs):
    return (1 + np.sum(null >= obs)) / (1 + len(null))


def analyse(name, G, rng, seed):
    G = simple(G)
    n = G.number_of_nodes()
    A = nx.to_scipy_sparse_array(G, dtype=np.int64, format="csr")
    A = sp.csr_matrix(A)
    M, W, T, deg = counts(A)
    reps_gnm, reps_deg, burn, thin = settings(M)
    rho = M / math.comb(n, 2)
    q = rho * (1 - rho)
    s2 = deg.var()
    beff = (n * q / s2 - 1) / q
    EW, ET = cond_means(n, M)
    nW, nT = gnm_null(n, M, reps_gnm, rng)
    dT, trace = degree_null(G, reps_deg, seed, burn, thin)
    row = dict(network=name, n=n, M=M, density=rho, W=W, EW_gnm=EW,
               Z_W=(W - EW) / nW.std(ddof=1), p_W=pval(nW, W),
               T=T, ET_gnm=ET, Z_T=(T - ET) / nT.std(ddof=1), p_T=pval(nT, T),
               ET_deg=dT.mean(), Z_T_deg=(T - dT.mean()) / dT.std(ddof=1),
               p_T_deg=pval(dT, T), ratio_T_deg=T / dT.mean(),
               s2_over_nq=s2 / (n * q), b_eff_hat=beff,
               reps_gnm=reps_gnm, reps_deg=reps_deg, burn=burn, thin=thin)
    print(" ".join(f"{k}={v:.4g}" if isinstance(v, float) else f"{k}={v}"
                   for k, v in row.items()), flush=True)
    k = max(1, len(trace) // 10)
    print("  burn-in triangle trace:", trace[::k], "| null T range", dT.min(), dT.max(), flush=True)
    return row


def read_edgelist(path):
    G = nx.Graph()
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            u, v = line.split()[:2]
            G.add_edge(u, v)
    return G


if __name__ == "__main__":
    import csv
    rng = np.random.default_rng(SEED)
    nets = [("Zachary karate", nx.karate_club_graph()),
            ("Florentine marriages", nx.florentine_families_graph()),
            ("Les Miserables", nx.les_miserables_graph())]
    for path in sys.argv[1:]:
        if path.endswith(".gml"):
            G = nx.read_gml(path, label="id")
        else:
            G = read_edgelist(path)
        nets.append((path.rsplit("/", 1)[-1].split(".")[0], G.to_undirected()))
    rows = [analyse(nm, G, rng, SEED + k) for k, (nm, G) in enumerate(nets)]
    out = os.environ.get("I5_OUT", "i5_results.csv")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
