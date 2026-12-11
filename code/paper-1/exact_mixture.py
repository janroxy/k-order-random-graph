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


def dense_mass(n, mu1):
    """Probability that |S| >= m/2 (the dense phase) for this n and mu1."""
    m, c = mus(n, mu1)
    w = np.exp(K.log_edge_count_weights(m, c))
    return w[m // 2:].sum()


def finite_n_coexistence(n):
    """mu1 at which the dense and sparse phases carry equal mass for this n."""
    return brentq(lambda u: dense_mass(n, u) - 0.5, 1.0, 3.0, xtol=1e-10)


def mus(n, mu1):
    m = n * (n - 1) // 2
    return m, (mu1, 0.0, MU3_HAT / m ** 2)


def main():
    os.makedirs(RESULTS, exist_ok=True)
    mu1c = coexistence_mu1()
    modes = local_maxima(mu1c)
    print(f"coexistence at mu1 = {mu1c:.6f}, modes {[round(r, 4) for r, _ in modes]}")

    colors = ["#257de0", "#f47230", "#00b894"]  # colour plus line style: readable in print
    fig = plt.figure(figsize=(9.6, 3.4))
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.35], wspace=0.3)
    axa = fig.add_subplot(gs[0])
    axb = fig.add_subplot(gs[1], sharey=axa)
    axc = fig.add_subplot(gs[2])

    # (a), (b): exact law of |S|/m at n = 100, zoomed on each mode, for the
    # three values of mu1 at which the dense phase carries mass 0.9, 0.5, 0.1.
    n = 100
    mu1n = finite_n_coexistence(n)
    print(f"equal-mass point for n = {n}: mu1 = {mu1n:.6f}")
    for target, ls, col in zip([0.9, 0.5, 0.1], [":", "-", "--"], colors):
        mu1 = brentq(lambda u: dense_mass(n, u) - target, 1.0, 3.0, xtol=1e-12)
        m, c = mus(n, mu1)
        w = np.exp(K.log_edge_count_weights(m, c))
        for ax in (axa, axb):
            ax.plot(np.arange(m + 1) / m, w * m, ls, color=col, lw=1.6,
                    label=fr"$\mu_1 = {mu1:.4f}$, dense mass {target:.1f}")
    axa.set_xlim(0.11, 0.19)
    axb.set_xlim(0.965, 0.995)
    for ax, title in ((axa, "(a) sparse mode"), (axb, "(b) dense mode")):
        ax.set_title(title, fontsize=10)
        ax.set_xlabel(r"edge density $|S|/m$")
        ax.spines[["top", "right"]].set_visible(False)
    axa.set_ylabel(r"density of $|S|/m$, $n = 100$")
    axa.set_ylim(bottom=0)
    axa.legend(frameon=False, fontsize=7, loc="upper right")

    # (c): exact mean density near the jump, for n = 30, 100, 300, and its limit.
    zoom = np.linspace(1.80, 1.92, 481)
    for n_, ls, col in zip([30, 100, 300], [":", "--", "-."], colors):
        means = [K.edge_count_moments(*mus(n_, x))[0] / mus(n_, x)[0] for x in zoom]
        axc.plot(zoom, means, ls, color=col, lw=1.6, label=fr"$\mathbb{{E}}|S|/m$, $n = {n_}$")
    axc.plot(zoom, [rho_star(x) for x in zoom], "-", color="0.55", lw=2.4, zorder=0,
             label=r"limit $\rho^*(\mu_1)$")
    axc.set_xlabel(r"$\mu_1$")
    axc.set_ylabel("edge density")
    axc.set_title(r"(c) mean density near $\mu_1^c$", fontsize=10)
    axc.spines[["top", "right"]].set_visible(False)
    axc.legend(frameon=False, fontsize=7, loc="lower left")
    fig.savefig(os.path.join(FIGURES, "fig_mixture_k3.pdf"), bbox_inches="tight")
    plt.close(fig)

    # Table of exact mean densities on a wide grid (unchanged CSV output).
    grid = np.linspace(0.8, 3.0, 221)
    rows = []
    for n_ in [30, 100, 300]:
        for mu1 in grid:
            m, c = mus(n_, mu1)
            mean, var = K.edge_count_moments(m, c)
            rows.append((n_, f"{mu1:.4f}", f"{mean / m:.6f}", f"{var / m:.6f}"))

    with open(os.path.join(RESULTS, "e5_mixture_k3.csv"), "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["# coexistence mu1", f"{mu1c:.6f}", "modes",
                     ";".join(f"{r:.5f}" for r, _ in modes)])
        wr.writerow(["# equal-mass mu1 for n = 100", f"{mu1n:.6f}"])
        wr.writerow(["n", "mu1", "mean_density", "var_over_m"])
        wr.writerows(rows)


if __name__ == "__main__":
    main()
