"""Exact (rational-arithmetic) checks of finite statements in Paper 1.

Every graph on n <= 5 labelled vertices is enumerated and each identity is
verified with exact fractions; nothing is approximated. Coefficients enter
through lambda_j = exp(-mu_j), chosen rational, so that Gibbs weights
exp(-f(S)) = prod_j lambda_j^C(|S|, j) are rational.

Checked (statement names as in the paper):
  Mixture Representation     edge-exchangeable models are mixtures of G(n, M)
  Converse / Characterization  exp(-mu_j) recovered from w by forward
                             differences, and mu(T) = 0 for |T| > k
  Exact Computation          edge marginals and the pair-covariance identity
  Degree Variance Modulation exact degree-variance identity
  Conditional Edge Odds      odds exp(-Delta_e f(S)) for a triangle model
  FKG                        lattice condition for an attractive model
  Moebius Characterization of Submodularity   symmetric criterion vs brute force
Usage:  python exact_checks.py          (under a second)
"""
import itertools
import random
from fractions import Fraction as Fr
from math import comb


def edges_of(n):
    return list(itertools.combinations(range(n), 2))


def subsets(m):
    return range(1 << m)


def popcount(x):
    return bin(x).count("1")


def symmetric_weights(m, lambdas):
    """exp(-f(S)) for f(S) = sum_j mu_j C(|S|, j), lambda_j = exp(-mu_j)."""
    out = []
    for S in subsets(m):
        s = popcount(S)
        v = Fr(1)
        for j, lam in enumerate(lambdas, start=1):
            v *= lam ** comb(s, j)
        out.append(v)
    return out


def check_mixture_and_converse(n, lambdas):
    m = comb(n, 2)
    W = symmetric_weights(m, lambdas)
    Z = sum(W)
    P = [x / Z for x in W]
    # Mixture Representation: P depends on |S| only, and w(s) has the stated form
    by_size = {}
    for S in subsets(m):
        by_size.setdefault(popcount(S), set()).add(P[S])
    assert all(len(v) == 1 for v in by_size.values())
    w = [len(by_size[s]) and comb(m, s) * next(iter(by_size[s])) for s in range(m + 1)]
    assert sum(w) == 1
    for s in range(m + 1):
        lam = Fr(1)
        for j, l in enumerate(lambdas, start=1):
            lam *= l ** comb(s, j)
        assert w[s] == comb(m, s) * lam / Z
    # Converse: exp(-phi(i)) = (w(i)/C(m,i)) / w(0); exp(-mu_j) = prod_i exp(-phi(i))^{(-1)^{j-i} C(j,i)}
    e_phi = [(w[i] / comb(m, i)) / w[0] for i in range(m + 1)]
    k = len(lambdas)
    for j in range(1, m + 1):
        val = Fr(1)
        for i in range(j + 1):
            val *= e_phi[i] ** ((-1) ** (j - i) * comb(j, i))
        assert val == (lambdas[j - 1] if j <= k else 1), (j, val)
    # Moebius inversion of f on actual subsets (multiplicative form), |T| <= 4
    for T in subsets(m):
        if popcount(T) > 4:
            continue
        val = Fr(1)
        R = T
        while True:
            val *= (P[R] / P[0]) ** ((-1) ** (popcount(T) - popcount(R)))
            if R == 0:
                break
            R = (R - 1) & T
        t = popcount(T)
        if t:
            assert val == (lambdas[t - 1] if t <= k else 1)
    return P, w


def check_moments(n, P, w):
    m = comb(n, 2)
    E = edges_of(n)
    ES = sum(s * w[s] for s in range(m + 1))
    VS = sum(s * s * w[s] for s in range(m + 1)) - ES ** 2
    pbar = ES / m
    marg = [sum(P[S] for S in subsets(m) if S >> e & 1) for e in range(m)]
    assert all(x == pbar for x in marg)
    cov_formula = (VS - m * pbar * (1 - pbar)) / (m * (m - 1))
    for e, f in itertools.combinations(range(m), 2):
        joint = sum(P[S] for S in subsets(m) if S >> e & 1 and S >> f & 1)
        assert joint - pbar * pbar == cov_formula
    # degree variance identity
    inc = [i for i, (a, b) in enumerate(E) if 0 in (a, b)]
    Ed = sum(P[S] * sum(S >> i & 1 for i in inc) for S in subsets(m))
    Ed2 = sum(P[S] * sum(S >> i & 1 for i in inc) ** 2 for S in subsets(m))
    var_d = Ed2 - Ed ** 2
    assert Ed == (n - 1) * pbar
    assert var_d == (n - 1) * pbar * (1 - pbar) + Fr(4, n * (n + 1)) * (VS - m * pbar * (1 - pbar))
    return cov_formula


def check_triangle_odds(n, lam1, lamK3):
    """f(S) = mu_1 |S| + mu_K3 N_K3(S): odds of e given the rest = exp(-Delta_e f(S))."""
    m = comb(n, 2)
    E = edges_of(n)
    tri = [sum(1 << E.index(p) for p in itertools.combinations(t, 2))
           for t in itertools.combinations(range(n), 3)]
    def weight(S):
        return lam1 ** popcount(S) * lamK3 ** sum(1 for T in tri if S & T == T)
    for S in subsets(m):
        for e in range(m):
            if S >> e & 1:
                continue
            closed = sum(1 for T in tri if T >> e & 1 and (S | 1 << e) & T == T)
            assert weight(S | 1 << e) / weight(S) == lam1 * lamK3 ** closed


def check_fkg(n, lambdas):
    m = comb(n, 2)
    W = symmetric_weights(m, lambdas)
    for A in subsets(m):
        for B in subsets(m):
            assert W[A | B] * W[A & B] >= W[A] * W[B]


def check_submodularity_criterion(trials=300, m=6, seed=1):
    rng = random.Random(seed)
    for _ in range(trials):
        mus = [Fr(rng.randint(-6, 6), rng.randint(1, 4)) for _ in range(rng.randint(2, 4))]
        k = len(mus)
        f = [sum(mus[j - 1] * comb(popcount(S), j) for j in range(1, k + 1)) for S in subsets(m)]
        brute = all(f[S | 1 << e] - f[S] >= f[T | 1 << e] - f[T]
                    for T in subsets(m) for S in subsets(m) if S & T == S
                    for e in range(m) if not T >> e & 1)
        crit = all(sum(mus[j - 1] * comb(s, j - 2) for j in range(2, k + 1)) <= 0
                   for s in range(m - 1))
        assert brute == crit


def main():
    cases = [
        (4, [Fr(2, 3), Fr(3, 2), Fr(1, 2)]),       # k = 3, mixed signs
        (5, [Fr(1, 3), Fr(5, 4)]),                 # k = 2, attractive
        (5, [Fr(3, 1), Fr(1, 2), Fr(7, 5)]),       # k = 3, mixed signs
    ]
    for n, lambdas in cases:
        P, w = check_mixture_and_converse(n, lambdas)
        cov = check_moments(n, P, w)
        print(f"n={n} lambdas={[str(x) for x in lambdas]}: mixture, converse, covariance and degree-variance identities OK; "
              f"edge covariance = {float(cov):+.5f}")
    check_triangle_odds(4, Fr(1, 2), Fr(3, 1))
    print("n=4 triangle model: conditional odds OK")
    check_fkg(4, [Fr(1, 2), Fr(3, 2), Fr(5, 4)])
    print("n=4 attractive model: FKG lattice condition OK")
    check_submodularity_criterion()
    print("m=6: symmetric submodularity criterion agrees with brute force on 300 random models")


if __name__ == "__main__":
    main()
