"""Exact edge-count law of an edge-exchangeable k = 3 model (Paper 1, Figure 3).

The model has mu_2 = 0 and an attractive third-order coefficient
mu_3 = mu3_hat / m^2 with mu3_hat = -12 (dense scaling of Theorem 6.4).
Everything is computed exactly from the mixture weights
w(s) = C(m, s) exp(-sum_j mu_j C(s, j)) / Z, without simulation.

Usage:  python exact_mixture.py
Writes results/e5_mixture_k3.csv and figures/fig_mixture_k3.pdf.
"""
import csv
import os

import numpy as np
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import kgraph as K

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "results")
FIGURES = os.path.join(HERE, "..", "..", "papers", "paper-1-k-order-foundations", "figures")

MU3_HAT = -12.0
RHO = np.linspace(1e-7, 1 - 1e-7, 400001)


def g(mu1):
    """Limiting rate function g(rho) = eta(rho) - mu1 rho - mu3_hat rho^3 / 6."""
    eta = -RHO * np.log(RHO) - (1 - RHO) * np.log(1 - RHO)
    return eta - mu1 * RHO - MU3_HAT * RHO ** 3 / 6


def local_maxima(mu1):
    v = g(mu1)
    idx = np.where((v[1:-1] > v[:-2]) & (v[1:-1] >= v[2:]))[0] + 1
    return [(RHO[i], v[i]) for i in idx]


def rho_star(mu1):
    """Global maximizer of g: the limit of |S|/m (Theorem 6.4)."""
    return max(local_maxima(mu1), key=lambda t: t[1])[0]


def coexistence_mu1():
    def gap(mu1):
        mx = local_maxima(mu1)
        return mx[0][1] - mx[-1][1]
    return brentq(gap, 1.5, 2.5, xtol=1e-10)


def finite_n_coexistence(n):
    """mu1 at which the dense and sparse phases carry equal mass for this n."""
    def dense_mass(mu1):
        m, c = mus(n, mu1)
        w = np.exp(K.log_edge_count_weights(m, c))
        return w[m // 2:].sum() - 0.5
    return brentq(dense_mass, 1.0, 3.0, xtol=1e-10)


def mus(n, mu1):
    m = n * (n - 1) // 2
    return m, (mu1, 0.0, MU3_HAT / m ** 2)


def main():
    os.makedirs(RESULTS, exist_ok=True)
    mu1c = coexistence_mu1()
    modes = local_maxima(mu1c)
    print(f"coexistence at mu1 = {mu1c:.6f}, modes {[round(r, 4) for r, _ in modes]}")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.0, 3.3))
    n = 100
    mu1n = finite_n_coexistence(n)
    print(f"equal-mass point for n = {n}: mu1 = {mu1n:.6f}")
    for mu1, ls in zip([mu1n - 0.01, mu1n, mu1n + 0.01], [":", "-", "--"]):
        m, c = mus(n, mu1)
        w = np.exp(K.log_edge_count_weights(m, c))
        ax1.plot(np.arange(m + 1) / m, w * m, ls, color="k", lw=1.1,
                 label=fr"$\mu_1 = {mu1:.3f}$")
    ax1.set_xlabel(r"edge density $|S|/m$")
    ax1.set_ylabel(r"density of $|S|/m$")
    ax1.set_title(r"$n = 100$, $\mu_2 = 0$, $\mu_3 = -12/m^2$")
    ax1.legend(frameon=False, fontsize=8, loc="upper center")

    grid = np.linspace(0.8, 3.0, 221)
    rows = []
    for n, ls in zip([30, 100, 300], [":", "--", "-."]):
        means = []
        for mu1 in grid:
            m, c = mus(n, mu1)
            mean, var = K.edge_count_moments(m, c)
            means.append(mean / m)
            rows.append((n, f"{mu1:.4f}", f"{mean / m:.6f}", f"{var / m:.6f}"))
        ax2.plot(grid, means, ls, color="k", lw=1.0, label=fr"$\mathbb{{E}}|S|/m$, $n = {n}$")
    ax2.plot(grid, [rho_star(x) for x in grid], "-", color="0.6", lw=2.0, zorder=0,
             label=r"limit $\rho^*(\mu_1)$")
    ax2.axvline(mu1c, color="0.75", lw=0.8)
    ax2.set_xlabel(r"$\mu_1$")
    ax2.set_ylabel("edge density")
    ax2.set_title("mean density and its limit")
    ax2.legend(frameon=False, fontsize=8, loc="center right")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGURES, "fig_mixture_k3.pdf"))
    plt.close(fig)

    with open(os.path.join(RESULTS, "e5_mixture_k3.csv"), "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["# coexistence mu1", f"{mu1c:.6f}", "modes",
                     ";".join(f"{r:.5f}" for r, _ in modes)])
        wr.writerow(["# equal-mass mu1 for n = 100", f"{mu1n:.6f}"])
        wr.writerow(["n", "mu1", "mean_density", "var_over_m"])
        wr.writerows(rows)


if __name__ == "__main__":
    main()
