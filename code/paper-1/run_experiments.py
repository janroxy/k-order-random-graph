"""Reproduce the numerical results of Paper 1, Section 8.

Usage:  python run_experiments.py [--quick]
Writes CSV tables to results/ and PDF figures to the paper's figures/ folder.
All randomness is seeded, so reruns give identical numbers.
"""
import argparse
import csv
import os
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import kgraph as K

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "results")
FIGURES = os.path.join(HERE, "..", "..", "papers", "paper-1-k-order-foundations", "figures")


def write_csv(name, header, rows):
    os.makedirs(RESULTS, exist_ok=True)
    with open(os.path.join(RESULTS, name), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)


def exp_percolation(rng, quick):
    """E1: giant component under pairwise coupling mu2 = mu_hat / n (Corollary 6.x)."""
    ns = [500, 2000] if quick else [500, 2000, 8000]
    mu_hats = [0.0, 1.0, 2.0, 4.0]
    reps = 40 if quick else 200
    offsets = np.linspace(-1.0, 1.0, 41)
    summary, curves = [], []
    for n in ns:
        m = n * (n - 1) // 2
        for mh in mu_hats:
            pred = np.log(n - 2) - mh / 2
            chis, means_c = [], []
            for off in offsets:
                mu1 = pred + off
                ss = K.sample_edge_counts(rng, m, (mu1, mh / n), reps)
                fr = np.array([K.largest_component_fraction(n, *K.sample_gnm_edges(rng, n, int(s))) for s in ss])
                c = 2 * ss / n
                chis.append(n * fr.var())
                means_c.append(c.mean())
                curves.append((n, mh, mu1, c.mean(), fr.mean(), n * fr.var()))
            # exact mu1 at which E[2|S|/n] = 1 (bisection on the exact mixture law)
            lo, hi = pred - 3, pred + 3
            for _ in range(60):
                mid = (lo + hi) / 2
                mean_s, _ = K.edge_count_moments(m, (mid, mh / n))
                lo, hi = (mid, hi) if 2 * mean_s / n > 1 else (lo, mid)
            ipk = int(np.argmax(chis))
            peak = pred + offsets[ipk]
            summary.append((n, mh, round(pred, 3), round(lo, 3), round(peak, 3), round(means_c[ipk], 3)))
            print(f"  E1 n={n} mu_hat={mh}: asymptotic {pred:.3f}, exact c=1 at {lo:.3f}, "
                  f"chi peak at mu1={peak:.3f} (mean degree {means_c[ipk]:.3f})")
    write_csv("e1_percolation_summary.csv",
              ["n", "mu_hat", "mu1_c_asymptotic", "mu1_c_exact_mean_degree_1", "mu1_chi_peak",
               "mean_degree_at_chi_peak"], summary)
    write_csv("e1_percolation_curves.csv", ["n", "mu_hat", "mu1", "mean_degree", "S_max", "chi"], curves)

    nmax = ns[-1]
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    for mh, mk in zip(mu_hats, "os^D"):
        rows = [r for r in curves if r[0] == nmax and r[1] == mh]
        ax.plot([r[3] for r in rows], [r[4] for r in rows], mk, ms=3.5, mfc="none",
                label=fr"$\hat\mu_2={mh:g}$")
    cs = np.linspace(0, 3.2, 300)
    ax.plot(cs, [K.giant_beta(c) for c in cs], "k-", lw=1, label=r"$\beta(c)$")
    ax.set_xlabel(r"mean degree $c = 2|S|/n$")
    ax.set_ylabel(r"$|C_{\max}|/n$")
    ax.set_title(f"n = {nmax}")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGURES, "fig_percolation.pdf"))
    plt.close(fig)


def exp_density(quick):
    """E4: exact law of the edge density; bimodal for mu_hat < -4 (Proposition 6.x)."""
    n = 100
    m = n * (n - 1) // 2
    rows = []
    fig, ax = plt.subplots(figsize=(5.2, 3.2))
    for mh, ls in zip([-2.0, -4.0, -6.0], ["-", "--", ":"]):
        mu1 = -mh * (m - 1) / (2 * m)   # makes the law symmetric about rho = 1/2
        logw = K.log_edge_count_weights(m, (mu1, mh / m))
        w = np.exp(logw)
        rho = np.arange(m + 1) / m
        ax.plot(rho, w * m, ls, color="k", lw=1.1, label=fr"$\hat\mu_2={mh:g}$")
        # local maxima of the exact law
        peaks = [i for i in range(1, m) if w[i] > w[i - 1] and w[i] >= w[i + 1]]
        rows.append((mh, mu1, len(peaks), ";".join(f"{p / m:.3f}" for p in peaks)))
    ax.set_xlabel(r"edge density $\rho = |S|/m$")
    ax.set_ylabel("density of $|S|/m$")
    ax.set_title(r"$n = 100$, $\mu_1 = -\hat\mu_2 (m-1)/(2m)$")
    ax.legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(0.12, 0.98))
    fig.tight_layout()
    fig.savefig(os.path.join(FIGURES, "fig_density.pdf"))
    plt.close(fig)
    write_csv("e4_density_modes.csv", ["mu_hat", "mu1", "number_of_modes", "mode_densities"], rows)
    print("  E4", rows)


def exp_degree_variance(rng, quick):
    """E2: degree variance, exact formula vs Laplace approximation vs simulation (Proposition 6.x)."""
    n = 200
    m = n * (n - 1) // 2
    reps = 400 if quick else 4000
    rows = []
    for mh in [-3.5, -2.0, -1.0, 0.0, 1.0, 2.0, 4.0]:
        mu1 = 0.0
        mean_s, var_s = K.edge_count_moments(m, (mu1, mh / m))
        rho = mean_s / m
        exact = K.degree_variance_formula(n, m, mean_s, var_s)
        binom = (n - 1) * rho * (1 - rho)
        laplace_var_s = m * rho * (1 - rho) / (1 + mh * rho * (1 - rho))
        laplace = K.degree_variance_formula(n, m, mean_s, laplace_var_s)
        ss = K.sample_edge_counts(rng, m, (mu1, mh / m), reps)
        deg = np.zeros((reps, n))
        for r, s in enumerate(ss):
            u, v = K.sample_gnm_edges(rng, n, int(s))
            deg[r] = np.bincount(u, minlength=n) + np.bincount(v, minlength=n)
        sim = float(deg.var(axis=0, ddof=1).mean())
        rows.append((mh, round(rho, 4), round(binom, 3), round(exact, 3), round(laplace, 3), round(sim, 3)))
        print(f"  E2 mu_hat={mh}: rho={rho:.4f} binom={binom:.3f} exact={exact:.3f} laplace={laplace:.3f} sim={sim:.3f}")
    write_csv("e2_degree_variance.csv",
              ["mu_hat", "edge_density", "binomial_var", "exact_var", "laplace_var", "simulated_var"], rows)


def exp_triangles(rng, quick):
    """E3: edge + triangle model (S_n-invariant, k = 3) via MCMC: conditional odds and metastability."""
    n = 100
    m = n * (n - 1) // 2
    c3 = n * (n - 1) * (n - 2) // 6
    mu1 = np.log(19.0)                       # edge density 0.05 when mu_K3 = 0
    burn, sweeps, chains = (50, 100, 2) if quick else (200, 600, 4)
    rho = np.linspace(1e-5, 1 - 1e-5, 400001)
    eta = -rho * np.log(rho) - (1 - rho) * np.log(1 - rho)
    rows, odds_rows = [], []
    for mu3 in [0.0, -0.05, -0.1, -0.25, -0.5, -0.75]:
        # mean-field global maximiser of the density (ER-like approximation of the free energy)
        phi = m * eta - mu1 * m * rho - mu3 * c3 * rho ** 3
        rho_mf = float(rho[np.argmax(phi)])
        for start in ["empty", "complete"]:
            cl, de = [], []
            counts = {}
            for ch in range(chains):
                smp = K.EdgeTriangleSampler(n, mu1, mu3, np.random.default_rng(rng.integers(2**63)))
                if start == "complete":
                    full = (1 << n) - 1
                    smp.adj = [full ^ (1 << u) for u in range(n)]
                    smp.edges = m
                smp.step_block(burn * m)
                for _ in range(sweeps):
                    smp.step_block(m)
                    c, d = K.clustering_and_density(smp.adjacency_matrix())
                    cl.append(c); de.append(d)
                    if start == "empty":
                        for _ in range(50):
                            u, v = rng.choice(n, 2, replace=False)
                            t = smp.triangles_closed(int(u), int(v))
                            pres = (smp.adj[int(u)] >> int(v)) & 1
                            a, b = counts.get(t, (0, 0))
                            counts[t] = (a + pres, b + 1)
            cl, de = np.array(cl), np.array(de)
            rows.append((mu3, start, round(rho_mf, 4), round(de.mean(), 4), round(de.std(), 4),
                         round(cl.mean(), 4), round(cl.std(), 4)))
            print(f"  E3 mu_K3={mu3} start={start}: mean-field rho {rho_mf:.4f}; "
                  f"density {de.mean():.4f}+-{de.std():.4f}, clustering {cl.mean():.4f}+-{cl.std():.4f}")
            for t in sorted(counts):
                a, b = counts[t]
                if b >= 500 and 0 < a < b:
                    p = a / b
                    se = 1 / np.sqrt(b * p * (1 - p))
                    odds_rows.append((mu3, t, b, round(np.log(a / (b - a)), 3), round(se, 3),
                                      round(-mu1 - mu3 * t, 3)))
    write_csv("e3_triangles.csv", ["mu_K3", "start", "mean_field_global_density", "density_mean", "density_sd",
                                   "clustering_mean", "clustering_sd"], rows)
    write_csv("e3_conditional_log_odds.csv",
              ["mu_K3", "triangles_closed", "samples", "empirical_log_odds", "std_error",
               "theoretical_log_odds"], odds_rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="smaller runs for a smoke test")
    args = ap.parse_args()
    os.makedirs(FIGURES, exist_ok=True)
    rng = np.random.default_rng(20261210)
    for name, fn in [("E1 percolation", lambda: exp_percolation(rng, args.quick)),
                     ("E2 degree variance", lambda: exp_degree_variance(rng, args.quick)),
                     ("E3 triangles", lambda: exp_triangles(rng, args.quick)),
                     ("E4 density", lambda: exp_density(args.quick))]:
        t0 = time.time()
        print(name)
        fn()
        print(f"  done in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
