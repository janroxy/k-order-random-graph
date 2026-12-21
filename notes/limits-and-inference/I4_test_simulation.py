"""Simulation for the I4 note: one-graph tests of 'no shape' (Erdos-Renyi or any
edge-exchangeable model of Paper 1) against wedge and triangle alternatives.

Statistics, conditional on the edge count M (exact null: G(n, M)):
  Z_W = (W - E[W | M]) / sd_W,   W = number of wedges (2-paths)
  Z_T = (T - E[T | M]) / sd_T,   T = number of triangles
E[. | M] are exact G(n, M) means; sd_W, sd_T are estimated from 2000 G(n, m/2)
draws. One-sided tests reject for Z > 1.645 (attractive alternatives).
Alternatives (dense orbit scaling, rho* = 1/2):
  wedge:    mu_K2 = -b, mu_P3 = b / n,  b = -c / sqrt(n)
  triangle: mu_K2 = -b/4, mu_K3 = b / n, b = -c / sqrt(n)
sampled by 60 sweeps of seeded Glauber dynamics from G(n, 1/2), 100 graphs each.
"""
import math
import random
import sys
import numpy as np


def stats_from_bitsets(nb, n):
    deg = [x.bit_count() for x in nb]
    M = sum(deg) // 2
    W = sum(d * (d - 1) // 2 for d in deg)
    T = 0
    for u in range(n):
        x = nb[u]
        while x:
            low = x & -x
            v = low.bit_length() - 1
            x ^= low
            if v > u:
                T += (nb[u] & nb[v]).bit_count()
    return M, W, T // 3


def gnm(n, M, rnd):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    nb = [0] * n
    for (i, j) in rnd.sample(pairs, M):
        nb[i] |= 1 << j; nb[j] |= 1 << i
    return nb


def gnp(n, p, rnd):
    nb = [0] * n
    for i in range(n):
        for j in range(i + 1, n):
            if rnd.random() < p:
                nb[i] |= 1 << j; nb[j] |= 1 << i
    return nb


def glauber(n, mK2, mP3, mK3, sweeps, seed):
    rnd = random.Random(seed)
    nb = gnp(n, 0.5, rnd)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    for _ in range(sweeps):
        rnd.shuffle(pairs)
        for (u, v) in pairs:
            bu, bv = 1 << u, 1 << v
            a = 1 if nb[u] & bv else 0
            nu, nv = nb[u] & ~bv, nb[v] & ~bu
            df = mK2 + mP3 * (nu.bit_count() + nv.bit_count()) + mK3 * (nu & nv).bit_count()
            new = 1 if rnd.random() * (1 + math.exp(df)) < 1 else 0
            if new != a:
                if new:
                    nb[u] |= bv; nb[v] |= bu
                else:
                    nb[u] &= ~bv; nb[v] &= ~bu
    return nb


def cond_means(n, M):
    m = n * (n - 1) // 2
    EW = n * math.comb(n - 1, 2) * M * (M - 1) / (m * (m - 1))
    ET = math.comb(n, 3) * M * (M - 1) * (M - 2) / (m * (m - 1) * (m - 2))
    return EW, ET


def null_sds(n, reps, rnd):
    m = n * (n - 1) // 2
    M = m // 2
    EW, ET = cond_means(n, M)
    w, t = [], []
    for _ in range(reps):
        _, W, T = stats_from_bitsets(gnm(n, M, rnd), n)
        w.append(W - EW); t.append(T - ET)
    return np.std(w, ddof=1), np.std(t, ddof=1), np.corrcoef(w, t)[0, 1]


def zstats(nb, n, sdW, sdT):
    M, W, T = stats_from_bitsets(nb, n)
    EW, ET = cond_means(n, M)
    return (W - EW) / sdW, (T - ET) / sdT


if __name__ == "__main__":
    rnd = random.Random(12345)
    out = {}
    for n in (60, 120):
        sdW, sdT, r = null_sds(n, 2000, rnd)
        print(f"n={n}: null sd_W={sdW:.1f} sd_T={sdT:.1f} corr(W,T | M)={r:.3f}", flush=True)
        # size under G(n, p) with p unknown (unconditional draws)
        zs = np.array([zstats(gnp(n, 0.5, rnd), n, sdW, sdT) for _ in range(1000)])
        print(f"  size check G(n,1/2), 1000 graphs: mean Z_W={zs[:,0].mean():.3f} sd={zs[:,0].std():.3f} "
              f"P(Z_W>1.645)={np.mean(zs[:,0]>1.645):.3f} | mean Z_T={zs[:,1].mean():.3f} sd={zs[:,1].std():.3f} "
              f"P(Z_T>1.645)={np.mean(zs[:,1]>1.645):.3f}", flush=True)
        for alt in ("wedge", "triangle"):
            for c in (0, 8, 16):
                b = -c / math.sqrt(n)
                if alt == "wedge":
                    mK2, mP3, mK3 = -b, b / n, 0.0
                else:
                    mK2, mP3, mK3 = -b / 4, 0.0, b / n
                zs = np.array([zstats(glauber(n, mK2, mP3, mK3, 60, 100000 * n + 1000 * c + rep + (7 if alt == 'triangle' else 0)), n, sdW, sdT)
                               for rep in range(100)])
                print(f"  {alt:8s} c={c:2d}: power Z_W={np.mean(zs[:,0]>1.645):.2f} power Z_T={np.mean(zs[:,1]>1.645):.2f} "
                      f"mean Z_W={zs[:,0].mean():.2f} mean Z_T={zs[:,1].mean():.2f}", flush=True)
