"""Simulation for the I3 note (k = 2, dense orbit scaling).
Model: mu_K2 = b1, mu_P3 = bw / n, mu_2K2 = bm / n^2, P(S) ~ exp(-f(S)).
For each setting and n in (60, 120, 240), 20 independent graphs from 60 sweeps of
seeded Glauber dynamics started at G(n, rho*). From each single graph we compute
rho_hat = |S| / m and the degree-variance estimator
    bw_hat = ((n - 2) rho_hat (1 - rho_hat) / s^2 - 1) / (rho_hat (1 - rho_hat)),
s^2 the sample variance of the degrees (ddof = 1). Also prints the heuristic
standard deviation 1 / sqrt(I), I = n q^2 / (2 (1 + bw q)^2), q = rho*(1 - rho*).
Runs in about 2 minutes.
"""
import math
import random
import numpy as np
import pandas as pd
from scipy.optimize import brentq


def glauber_k2(n, b1, bw, bm, sweeps, seed, p0):
    rnd = random.Random(seed)
    adj = [[0] * n for _ in range(n)]
    deg = [0] * n
    E = 0
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    for (i, j) in pairs:
        if rnd.random() < p0:
            adj[i][j] = adj[j][i] = 1
            deg[i] += 1; deg[j] += 1; E += 1
    mw, mm = bw / n, bm / n**2
    for _ in range(sweeps):
        rnd.shuffle(pairs)
        for (u, v) in pairs:
            a = adj[u][v]
            du, dv, Eo = deg[u] - a, deg[v] - a, E - a
            df = b1 + mw * (du + dv) + mm * (Eo - du - dv)   # Delta_e f
            new = 1 if rnd.random() * (1 + math.exp(df)) < 1 else 0
            if new != a:
                d = new - a
                adj[u][v] = adj[v][u] = new
                deg[u] += d; deg[v] += d; E += d
    return E, deg


def rho_star(b1, bw, bm):
    return brentq(lambda r: math.log((1 - r) / r) - (b1 + 2 * bw * r + bm * r / 2), 1e-9, 1 - 1e-9)


if __name__ == "__main__":
    rA = rho_star(0.5, -1, 0)
    settings = {"A": (0.5, -1.0, 0.0), "B": (0.5 + rA, -1.0, -2.0),
                "C": (0.5, 1.0, 0.0), "D": (0.5, 0.0, 0.0)}
    rows = []
    for name, (b1, bw, bm) in settings.items():
        rs = rho_star(b1, bw, bm)
        for n in (60, 120, 240):
            m = n * (n - 1) // 2
            for rep in range(20):
                E, deg = glauber_k2(n, b1, bw, bm, 60, 1000 * n + rep, rs)
                d = np.array(deg); p = E / m; s2 = d.var(ddof=1)
                rows.append((name, n, rep, p, ((n - 2) * p * (1 - p) / s2 - 1) / (p * (1 - p)), rs, bw))
    df = pd.DataFrame(rows, columns=["setting", "n", "rep", "rho_hat", "bw_hat", "rho_star", "bw"])
    g = df.groupby(["setting", "n"])
    out = g.agg(rho_star=("rho_star", "first"), rho_mean=("rho_hat", "mean"), rho_sd=("rho_hat", "std"),
                bw=("bw", "first"), bw_hat_mean=("bw_hat", "mean"), bw_hat_sd=("bw_hat", "std")).reset_index()
    q = out.rho_star * (1 - out.rho_star)
    out["pred_sd"] = 1 / np.sqrt(out.n * q**2 / (2 * (1 + out.bw * q) ** 2))
    print(out.round(4).to_string(index=False))
