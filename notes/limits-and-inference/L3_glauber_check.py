"""Numerical check for the L3 note: Glauber dynamics for a dense k = 2
vertex-symmetric model with coefficients mu_K2 = b_K2, mu_P3 = b_P3 / n,
mu_2K2 = b_2K2 / n^2 (exp(-f) convention). Three choices with the same
c_2 = b_P3/2 + b_2K2/8 = -0.5 and c_1 = b_K2/2 = 0.25 should have the same
limiting edge density rho*, the maximiser of g (Paper 1, Section 6).
Seeded; runs in about 15 s.
"""
from math import comb
import numpy as np
from scipy.optimize import brentq


def run(n, bK2, bP3, b2K2, sweeps, seed):
    rng = np.random.default_rng(seed)
    A = np.zeros((n, n), dtype=np.int64)
    deg = np.zeros(n, dtype=np.int64)
    E = 0
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    mK2, mP3, m2K2 = bK2, bP3 / n, b2K2 / n**2
    dens = []
    for s in range(sweeps):
        order = rng.permutation(len(pairs))
        U = rng.random(len(pairs))
        for t, idx in enumerate(order):
            u, v = pairs[idx]
            a = int(A[u, v])
            du, dv, Eo = int(deg[u]) - a, int(deg[v]) - a, E - a
            # Delta_e f = mu_K2 + mu_P3 * (wedges through e) + mu_2K2 * (edges disjoint from e)
            df = mK2 + mP3 * (du + dv) + m2K2 * (Eo - du - dv)
            new = 1 if U[t] < 1 / (1 + np.exp(df)) else 0
            if new != a:
                A[u, v] = A[v, u] = new
                d = new - a
                deg[u] += d
                deg[v] += d
                E += d
        if s >= sweeps // 2:
            dens.append(E / len(pairs))
    return np.mean(dens), np.std(dens)


if __name__ == "__main__":
    c1, c2 = 0.25, -0.5
    rho = brentq(lambda r: 0.5 * np.log((1 - r) / r) - (c1 + 2 * c2 * r), 1e-9, 1 - 1e-9)
    cases = {"wedge only": (-1.0, 0.0), "2K2 only": (0.0, -4.0), "mixed": (-0.5, -2.0)}
    for n in (60, 120, 240):
        for name, (bP3, b2K2) in cases.items():
            mf = brentq(lambda r: np.log((1 - r) / r)
                        - (0.5 + bP3 / n * 2 * (n - 2) * r + b2K2 / n**2 * comb(n - 2, 2) * r),
                        1e-9, 1 - 1e-9)
            m, sd = run(n, 0.5, bP3, b2K2, 60 if n == 240 else 120, 2)
            print(n, name, "finite-n mean-field", round(mf, 4), "Glauber", round(m, 4), "sd", round(sd, 4))
    print("limit rho* =", round(rho, 4))
