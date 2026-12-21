"""Exact checks for the I1-I2 note by full enumeration of graphs on n = 5, 6
vertices (2^15 graphs at n = 6). Deterministic; runs in a few seconds.
Prints: rank of (1, N_O); MLE/MPLE behaviour for the order-2 model and reduced
models; conditional MLE given the edge count; identities among orbit counts;
affine dimension of orbit counts at fixed edge count.
"""
import itertools
import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp


def canon(edges):
    vs = sorted({v for e in edges for v in e})
    best = None
    for p in itertools.permutations(range(len(vs))):
        mp = dict(zip(vs, p))
        f = tuple(sorted(tuple(sorted((mp[a], mp[b]))) for a, b in edges))
        if best is None or f < best:
            best = f
    return best


ORB = ["K2", "P3", "2K2", "K3", "P4", "K13", "P3+K2", "3K2"]
REPS = [[(0, 1)], [(0, 1), (1, 2)], [(0, 1), (2, 3)], [(0, 1), (1, 2), (0, 2)],
        [(0, 1), (1, 2), (2, 3)], [(0, 1), (0, 2), (0, 3)], [(0, 1), (1, 2), (3, 4)],
        [(0, 1), (2, 3), (4, 5)]]
NAMES = {canon(r): name for r, name in zip(REPS, ORB)}


def count_matrix(n, k=3):
    pairs = list(itertools.combinations(range(n), 2))
    m = len(pairs)
    G = np.arange(2**m, dtype=np.int64)
    N = np.zeros((2**m, len(ORB)), dtype=np.int64)
    for j in range(1, k + 1):
        for T in itertools.combinations(range(m), j):
            s = sum(1 << t for t in T)
            N[:, ORB.index(NAMES[canon([pairs[t] for t in T])])] += (G & s) == s
    return pairs, N


for n in (5, 6):
    _, Nn = count_matrix(n)
    X = np.hstack([np.ones((Nn.shape[0], 1)), Nn]).astype(float)
    print(f"n={n}: rank of (1, N_O) =", np.linalg.matrix_rank(X))

pairs, N = count_matrix(6)
N = N.astype(float)
m = len(pairs)
idx = {p: i for i, p in enumerate(pairs)}
E = N[:, 0]


def G(edges):
    return sum(1 << idx[tuple(sorted(e))] for e in edges)


def change_stats(obs):
    D = np.zeros((m, 8)); y = np.zeros(m)
    for e in range(m):
        b = 1 << e
        D[e] = N[obs | b] - N[obs & ~b]
        y[e] = (obs >> e) & 1
    return D, y


def fit_mle(obs, cols, x0=None):
    Nc = N[:, cols]
    f = lambda mu: mu @ Nc[obs] + logsumexp(-Nc @ mu)
    g = lambda mu: Nc[obs] - np.exp(-Nc @ mu - logsumexp(-Nc @ mu)) @ Nc
    return minimize(f, np.zeros(len(cols)) if x0 is None else x0, jac=g, method="BFGS",
                    options={"gtol": 1e-12, "maxiter": 10000})


def fit_mple(obs, cols):
    D, y = change_stats(obs)
    D = D[:, cols]
    f = lambda mu: -(y @ (-D @ mu) - np.logaddexp(0, -D @ mu).sum())
    g = lambda mu: D.T @ (y - 1 / (1 + np.exp(D @ mu)))
    r = minimize(f, np.zeros(len(cols)), jac=g, method="BFGS", options={"gtol": 1e-12, "maxiter": 10000})
    return r, np.linalg.matrix_rank(D)


examples = {
    "7-edge graph": G([(0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (4, 5), (1, 4)]),
    "star K1,5": G([(0, i) for i in range(1, 6)]),
    "perfect matching": G([(0, 1), (2, 3), (4, 5)]),
}
for name, o in examples.items():
    r = fit_mle(o, [0, 1, 2]); rp, rk = fit_mple(o, [0, 1, 2])
    print(name, "counts", N[o, :3].astype(int), "| MLE at stop", np.round(r.x, 3),
          "| MPLE at stop", np.round(rp.x, 3), "design rank", rk)
o = examples["7-edge graph"]
for s in range(3):
    x0 = np.random.default_rng(s).normal(size=3)
    print("order-2 MLE from start", s, np.round(fit_mle(o, [0, 1, 2], x0).x, 3))
for cols, name in (([0, 1], "K2+P3"), ([0, 1, 3], "K2+P3+K3"), ([0, 3], "K2+K3")):
    r = fit_mle(o, cols); rp, rk = fit_mple(o, cols)
    print(name, "MLE", np.round(r.x, 4), "max|grad|", f"{np.abs(r.jac).max():.1e}", "| MPLE", np.round(rp.x, 4))
sel = E == 7
Wv = N[sel, 1]
rc = minimize(lambda g: g[0] * N[o, 1] + logsumexp(-g[0] * Wv), [0.0], method="BFGS")
print("W range over 7-edge graphs", Wv.min(), Wv.max(), "| conditional MLE gamma", np.round(rc.x, 4))
print("P3 + 2K2 == C(E,2):", np.all(N[:, 1] + N[:, 2] == E * (E - 1) / 2))
print("sum of 3-edge orbits == C(E,3):", np.all(N[:, 3:8].sum(1) == E * (E - 1) * (E - 2) / 6))
print("P3+K2 identity:", np.all(N[:, 6] == N[:, 1] * (E - 2) - 3 * N[:, 5] - 2 * N[:, 4] - 3 * N[:, 3]))
dims = {}
for M in range(16):
    s = E == M
    dims[M] = int(np.linalg.matrix_rank(np.hstack([np.ones((s.sum(), 1)), N[s]])) - 1)
print("affine dimension of orbit counts at fixed M:", dims)
