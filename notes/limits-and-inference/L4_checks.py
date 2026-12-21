"""Numerical checks for the L4 note.
(1) Maximise Phi_beta = -T_beta - I over two-block graphons (40-60 Nelder-Mead starts)
    and compare with the best constant: triangle repulsion (threshold ~16.13) and
    attractive wedge + repulsive two-disjoint-edges (core-periphery at beta_P3 < -4).
The Glauber checks quoted in the note (triangle repulsion at n = 60, core-periphery at
n = 120) were run interactively with the samplers of I4_test_simulation.py and
I3_k2_simulation.py; they are not reproduced by this script. About 30 seconds.
"""
import importlib.util
import math
import os
import random
import warnings
import numpy as np
from scipy.optimize import minimize

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("i4", os.path.join(HERE, "I4_test_simulation.py"))
i4 = importlib.util.module_from_spec(spec); spec.loader.exec_module(i4)


def I(u):
    u = np.clip(u, 1e-12, 1 - 1e-12)
    return 0.5 * (u * np.log(u) + (1 - u) * np.log(1 - u))


def phi_block(x, beta):
    a = 1 / (1 + np.exp(-x[0])); p = 1 / (1 + np.exp(-np.array(x[1:])))
    P = np.array([[p[0], p[1]], [p[1], p[2]]]); w = np.array([a, 1 - a])
    rho = w @ P @ w; d = P @ w
    tP3 = w @ d**2; tK3 = np.einsum("i,j,k,ij,jk,ki->", w, w, w, P, P, P); Iw = w @ I(P) @ w
    T = beta["K2"] / 2 * rho + beta["P3"] / 2 * tP3 + beta["2K2"] / 8 * rho**2 + beta["K3"] / 6 * tK3
    return -T - Iw


def best_const(beta):
    us = np.linspace(1e-4, 1 - 1e-4, 20001)
    v = -(beta["K2"] / 2 * us + beta["P3"] / 2 * us**2 + beta["2K2"] / 8 * us**2 + beta["K3"] / 6 * us**3) - I(us)
    i = v.argmax(); return v[i], us[i]


def best_block(beta, starts=40, seed=0):
    rng = np.random.default_rng(seed); best = (-np.inf, None)
    for _ in range(starts):
        r = minimize(lambda x: -phi_block(x, beta), rng.normal(scale=2, size=4), method="Nelder-Mead",
                     options={"xatol": 1e-9, "fatol": 1e-12, "maxiter": 20000})
        if -r.fun > best[0]:
            best = (-r.fun, r.x)
    x = best[1]
    return best[0], 1 / (1 + np.exp(-x[0])), 1 / (1 + np.exp(-x[1:]))


def gain_T(bT):
    beta = {"K2": -bT / 4, "P3": 0, "2K2": 0, "K3": bT}
    return best_block(beta)[0] - best_const(beta)[0]


if __name__ == "__main__":
    lo, hi = 10.0, 20.0
    for _ in range(18):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if gain_T(mid) > 1e-7 else (mid, hi)
    print(f"triangle threshold (two-block, rho = 1/2): {lo:.3f}-{hi:.3f}; bipartite bound 24 log 2 = {24*math.log(2):.3f}")
    for bm in (20, 80):
        for bw in (-3.8, -4.0, -4.2, -4.5, -5.0):
            c2 = bw / 2 + bm / 8
            beta = {"K2": -2 * c2, "P3": bw, "2K2": bm, "K3": 0}
            vb, a, p = best_block(beta); vc, uc = best_const(beta)
            print(f"bm={bm} bw={bw}: gain={vb - vc:.2e} a={a:.3f} p={np.round(p, 3)}")
