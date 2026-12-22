# Prompt 3 for Codex: stress-test Conjecture 13 (results given the edge count)

You work offline on a git repository supplied as `k-order-random-graph-0i8yqj-v2.zip`.
It is a clone of branch `claude/project-thread-0i8yqj` with full history. You have no
network access and cannot open papers: every formula you need is in this prompt.

1. Unzip, then `git checkout -b codex/conjecture-13`.
2. Put all new files in the new folder `notes/limits-and-inference/conj13/`. Do not edit
   files outside it.
3. Commit on `codex/conjecture-13` and return one patch file:
   `git format-patch claude/project-thread-0i8yqj..codex/conjecture-13 --stdout > codex-conjecture-13.patch`.
   Do not push.

Useful background in the repository (same folder `notes/limits-and-inference/`):
`G1-gaussian-theorems.tex` (the proved results, Section 6 with your earlier simulations,
Conjecture 13 in Section 7), `L4-repulsive.tex` (D, local stability, triangle repulsion),
`gaussian/REPORT.md` and `gaussian/sampler.py`, `gaussian/kernels.cpp` (your earlier
fixed-edge-count sampler, which you may reuse).

## 1. Model and notation

A graph S on n vertices; N = n(n-1)/2 pairs; M = |S| edges; p = M/N, the edge density
(the Erdős–Rényi p); q = p(1-p).

P(S) is proportional to exp(-sum_O mu_O N_O(S)), where N_O(S) is the number of edge
subsets of S isomorphic to the orbit O (a graph without isolated vertices), negative
coefficients are attractive, and mu_O = beta_O n^(2 - v(O)) (dense scaling, v = number
of vertices).

| orbit O | e(O) | v(O) | Aut | wedges N_P3(O) | disjoint edge pairs N_2K2(O) | vertex degrees |
|---|---|---|---|---|---|---|
| P3 (wedge) | 2 | 3 | 2 | 1 | 0 | 1,2,1 |
| 2K2 | 2 | 4 | 8 | 0 | 1 | 1,1,1,1 |
| K3 | 3 | 3 | 6 | 3 | 0 | 2,2,2 |
| K13 (3-star) | 3 | 4 | 6 | 3 | 0 | 3,1,1,1 |
| P4 (3-edge path) | 3 | 4 | 2 | 2 | 1 | 1,2,2,1 |
| P3+K2 (disjoint union) | 3 | 5 | 4 | 1 | 2 | 1,2,1,1,1 |
| 3K2 | 3 | 6 | 48 | 0 | 3 | 1,1,1,1,1,1 |

Given M, the law does not depend on the K2 coefficient, and 2K2 and 3K2 drop out at
leading order (N_2K2 = C(M,2) - N_P3 exactly). Identity from the I1-I2 note:
N_{P3+K2} = (M-2) N_P3 - 3 N_K13 - 2 N_P4 - 3 N_K3.

**Graphon form.** With beta^F_O = -beta_O / |Aut O|, exp(-sum_O mu_O N_O) =
exp(n^2 sum_O beta^F_O t_inj(O, S)) exactly, where t_inj counts injective edge-preserving
maps V(O) -> V(S), divided by n^v(O). The variational problem at fixed density rho is

    F_rho(W) = sum_{e(O) >= 2} beta^F_O t(O, W) - (1/2) iint I(W(x,y)) dx dy,
    I(u) = u log u + (1-u) log(1-u),

maximised over symmetric measurable W: [0,1]^2 -> [0,1] with iint W = rho; t(O, W) is the
homomorphism density. The constant graphon gives F_rho(rho) = sum beta^F_O rho^e(O) - I(rho)/2.

**Quantities at density rho** (q = rho(1 - rho)):

- D(rho) = sum_{e(O) >= 2} (beta_O / |Aut O|) N_P3(O) rho^(e(O) - 2). For k <= 3:
  2D = beta_P3 + rho beta_K3 + rho beta_K13 + 2 rho beta_P4 + (rho/2) beta_{P3+K2}.
- tau = 1 / (1 + 2 q D).
- E(rho) = sum (beta_O / |Aut O|) N_2K2(O) rho^(e - 2) and phi'(rho) = -4 q (D + E): the
  slope of the unconditional mean-field map. The unconditional one-phase condition is phi' < 1.
- Local stability at fixed density: 1 + 2 q D > 0. (Second variation of F_rho at the
  constant along mean-zero h: -[D ||hbar||^2 + ||h||^2/(4q)], hbar(x) = int h(x,y) dy; the
  worst direction is h = f(x) + f(y).)
- **One-vertex potential.** The cost, per vertex and in units of n, of one vertex whose
  neighbourhood density is r instead of rho, with the edge count fixed:

      U_rho(r) = KL(r || rho) - sum_O beta^F_O [ sum_{u in V(O)} (r^(d_u) rho^(e - d_u) - rho^e) - 2 e rho^(e-1) (r - rho) ],
      KL(r || rho) = r log(r/rho) + (1-r) log((1-r)/(1-rho)).

  For k <= 3 this is U_rho(r) = KL(r || rho) + (r - rho)^2 [ D(rho) + (r - rho) beta_K13 / 6 ],
  and U_rho''(rho)/2 = (1 + 2 q D)/(2q), so local stability is the curvature of U at rho.
  I derived U as the first-order cost of a strip of measure epsilon and checked the
  closed form against exact step-graphon densities (error below 1e-7). Check it again in
  a unit test.
- **Two-star case.** c_rho = log(rho/(1 - rho)) / (2 rho - 1), with c_(1/2) = 2. It equals
  min over r != rho of KL(r || rho)/(r - rho)^2, attained at r = 1 - rho. So U_rho > 0 for
  r != rho exactly when beta_P3 > -2 c_rho. For rho != 1/2, c_rho < 1/(2q).

## 2. What is known

- **Proved** (G1 note, via Fang, Liu, Su, Wang, arXiv:2506.15159) for attractive
  coefficients in the unconditional one-phase region. Given M, the wedge count W = N_P3 has
  CLT mean m_n = N(n-2)p^2 - 2 N q^2 D tau and variance s_n^2 = N n q^2 tau^2. With the
  degree variance s^2 = (1/n) sum_i (d_i - dbar)^2, R = s^2/((n-1) q) and Y = sqrt(n)(R - tau),
  Y -> N(0, 2 tau^2). The test statistic Z_W = (W - E_0 W)/sd_0(W), standardised by the
  moments under uniform G(n, M), satisfies (Z_W - Delta_n)/tau -> N(0, 1) with
  Delta_n = (tau - 1) sqrt((n-1)/2). Exact null moments: L = N(n-2), J = N(2n-4)(2n-5),
  p_j = C(M, j)/C(N, j), E_0 W = L p_2, Var_0 W = L p_2 + J p_3 + (L^2 - L - J) p_4 - (L p_2)^2.
- **Fang, Liu, Wang (arXiv:2609.14335)**: two-star model with weight
  exp(2 beta_FLW (two-star count)/n), beta_FLW >= 0 (so beta_P3 = -2 beta_FLW), conditioned
  on M = N p. Their Proposition 1.1: the constant graphon is the unique maximiser of the
  fixed-density problem if beta_FLW <= c_p, and is not a maximiser if beta_FLW > c_p.
  Without conditioning the threshold is c_p/2. They list a CLT proved directly under the
  fixed-edge measure as an open question. Their Kawasaki (edge-swap) mixing theorem needs
  beta_FLW < c_p and, when |p - 1/2| <= 0.4632, also 4 beta_FLW p(1-p) < 1/2.
- **Your earlier simulations** (`gaussian/REPORT.md`, n <= 800): every formula held,
  including repulsive coefficients outside the Dobrushin region
  sum_O 2 e(e-1) |beta_O| / |Aut O| < 4, and two attractive settings beyond the
  unconditional one-phase region (beta_P3 = -2 at rho = 1/2, where phi' = 1; beta_P4 = -2
  at rho = 1/2, where phi' = 3/2). Errors fell roughly like 1/n.

## 3. The conjecture to test

**Conjecture 13 (revised).** Coefficients of any sign; M/N -> rho in (0, 1); p = M/N in
all formulas. Suppose that for every density rho' near rho:
(a) the constant graphon is the unique maximiser of F_rho'; and
(b) U_rho'(r) > 0 for all r != rho', and 1 + 2 q D(rho') > 0.
Then the results in the first bullet of Section 2 hold.

The original version had only (a) and 1 + 2 q D > 0. **Suspected failure of the original
version:** the two-star at rho != 1/2 with beta_P3 = -2 c_rho. There (a) holds (Fang, Liu,
Wang) and 1 + 2 q D > 0, but U_rho(1 - rho) = 0. So a vertex of degree about (1 - rho) n
costs only o(n). Each such defect vertex changes W by about n^2 (1 - 2 rho)^2 / 2, far more
than sd(W), which is of order n^(3/2), so W should be non-Gaussian. This is a heuristic,
not a proof.

**Thresholds along a path** of growing coefficients: beta_loc (1 + 2 q D = 0), beta_vtx
(min over r != rho of U_rho(r) reaches 0) and beta_glob (the constant stops being the unique
maximiser of F_rho). For the two-star, beta_vtx = beta_glob = -2 c_rho. My closed-form
values for single attractive orbits:

| orbit | rho | beta_loc | beta_vtx | beta_glob |
|---|---|---|---|---|
| P3 | 0.2 | -6.25 | -4.621 | -4.621 (Fang, Liu, Wang) |
| P3 | 0.5 | -4.0 | -4.0 | -4.0 (Fang, Liu, Wang) |
| P4 | 0.2 | -15.625 | -11.553 | your task |
| P4 | 0.5 | -4.0 | -4.0 | your task |
| K13 | 0.2 | -31.25 | -10.584 | your task |
| K13 | 0.5 | -8.0 | -7.138 | your task |
| P3+K2 | 0.2 | -62.5 | -46.210 | your task |
| P3+K2 | 0.5 | -16.0 | -16.0 | your task |

**Your job:** try to break the revised conjecture, and show where the original one fails.

## 4. Tasks

### Task A: the variational map (deterministic; do this first)

A1. Implement F_rho for step graphons (K blocks, weights a, symmetric values w) with exact
homomorphism densities, either by enumerating block assignments or by closed forms: with
d = w a and A = diag(a), t(K2) = a'wa, t(P3) = sum_x a_x d_x^2, t(K13) = sum_x a_x d_x^3,
t(P4) = sum_{x,y} a_x a_y d_x w_xy d_y, t(K3) = trace((wA)^3), t(P3+K2) = t(P3) t(K2).
Unit tests: compare with brute-force enumeration, and with injective counts on random graphs.

A2. Maximise F_rho - F_rho(rho) over K-block graphons, K = 2, ..., 8, with the density
constraint exact. Use many random starts plus structured ones: a small block with
neighbourhood density r* = argmin U (a one-vertex defect), core–periphery, and two-block
near-bipartite. Cross-check with an Euler–Lagrange iteration on an m x m grid (m >= 100):
W(x,y) = sigmoid(2 sum_O beta^F_O sum_{e in E(O)} tbar_e(x,y) - lambda). Here tbar_e(x,y) is
the symmetrised density of O with the ends of edge e pinned at x and y, and lambda is set
by bisection so that iint W = rho. Verify this stationarity equation by finite differences
before you rely on it, and use damping.

A3. Validation and one open number. For the two-star at rho in {0.1, 0.2, 0.3, 0.5}, your
beta_glob must equal -2 c_rho. For triangle repulsion at rho = 1/2, report beta_glob and the
maximiser. Earlier notes found 16.13 with two blocks, jumping to
(a; w11, w12, w22) = (0.5; 0.026, 0.974, 0.026), and the bound 24 log 2 = 16.64 from the
complete bipartite graphon. Check whether more blocks lower 16.13.

A4. Map beta_loc, beta_vtx and beta_glob for:
- single attractive orbits P3, P4, K13, K3 and P3+K2, at rho in {0.2, 0.5};
- repulsive K3 at rho in {0.2, 0.5};
- at least three mixed-sign pairs of your choice outside the Dobrushin region (for example
  beta_P3 < 0 with beta_K3 > 0, beta_P4 < 0 with beta_P3 > 0, beta_K13 > 0 with beta_P3 < 0),
  as two-parameter phase diagrams if time allows.

For each path, say which threshold comes first, and whether beta_glob ever comes before
both beta_vtx and beta_loc (condition (a) is in the conjecture for that case). Also settle
the two G1 settings: beta_P3 = -2 at rho = 1/2 (Fang, Liu, Wang already give uniqueness
there, since beta_FLW = 1 < c_(1/2) = 2; confirm it), and beta_P4 = -2 at rho = 1/2 (open).
Is the constant the unique maximiser there?

### Task B: simulations at fixed M (the stress test)

Sampler: Metropolis edge swaps at fixed M. Reuse `../gaussian/sampler.py` and
`../gaussian/kernels.cpp`, which update the P3, K3, K13, P4 and P3+K2 counts incrementally;
if you change them, extend the tests. Use n in {100, 200, 400}, plus 800 for B1 if
affordable.

- **B1 (main family, the suspected counterexample).** Two-star at rho = 0.2:
  beta_P3 = -2 c_rho s with s in {0.5, 0.75, 0.9, 0.95, 1.0, 1.05}. Also rho = 0.5:
  beta_P3 = -4 s with s in {0.5, 0.75, 0.9, 0.95}; there all three thresholds coincide and
  tau grows without bound.
- **B2.** For each path of A4, settings at 50%, 80%, 90% and 95% of the way to the first
  threshold, and one or two beyond it.
- **B3.** Repulsive settings deep outside the Dobrushin region, where the revised
  conjecture predicts Gaussian behaviour: beta_P3 = +8, beta_P4 = +8, beta_K13 = +8 and
  beta_K3 = +8, each at rho = 0.2 and 0.5. Check them in Task A first.

**For each setting, record:**
- the mean, variance, skewness and excess kurtosis of Y and of Z_W, against the
  predictions N(0, 2 tau^2) and N(Delta_n, tau^2);
- the number of defect vertices with |d_i/(n-1) - p| > theta, where theta = |r* - rho|/2
  and r* = argmin U, or theta = 0.25 where r* is not defined;
- the largest |d_i/(n-1) - p|;
- the triangle density against p^3;
- past beta_glob, a statistic that shows the structure the variational solution predicts,
  for example the agreement with the A2 maximiser's block pattern after spectral ordering.

**Starts and metastability.** For every setting, run chains from two starts:
(i) uniform G(n, M);
(ii) a planted start: for B1, K in {1, 3} defect vertices of degree about r*(n-1); in
other families, the A2 maximiser, sampled as a random graph with that block structure,
where one exists.

Near beta_vtx a planted defect should survive for exponentially long times even where it
is improbable. Report which basin each chain ends in, and do not average chains that sit in
different basins. Use the usual diagnostics (split R-hat <= 1.01 and ESS >= 100, as in your
earlier run) and say clearly where they fail.

Optional, sharper test for B1: compare the observed frequency of defects from uniform
starts with n exp(-n U_rho(r*)), as an order of magnitude only.

### Task C: finite-size scaling

Where the formulas hold, express the errors as functions of n and of the distance delta to
the first threshold. The errors are |E R - tau|/tau, |Var Y/(2 tau^2) - 1| and the KS
distances. Take delta = 1 + 2 q D for the local threshold, or delta = min_r U/(r - rho)^2
for the one-vertex threshold. Test whether the errors collapse onto a function of
n delta^a, and estimate a. A rough power count suggests a between 2 and 3; treat that as a
hypothesis. The answer tells us how close to a boundary the Gaussian formulas can be
trusted at a given n.

## 5. Questions REPORT.md must answer first, in this order

1. Does the revised Conjecture 13 survive? List every setting where the formulas fail
   although (a) and (b) hold (a counterexample), with the evidence.
2. Does the original version fail at the two-star point beta_P3 = -2 c_rho, rho = 0.2
   (defects, non-Gaussian W)? How does that show at finite n, and from which s do chains
   started from uniform G(n, M) find defects?
3. For each path, the order of beta_loc, beta_vtx and beta_glob, and whether beta_glob can
   come first.
4. The triangle-repulsion threshold at rho = 1/2 with up to 8 blocks.
5. The two G1 settings: is the constant the unique maximiser or not?
6. The scaling exponent a, with its uncertainty.

## 6. Practicalities

- Offline. Use NumPy, SciPy, Matplotlib, and g++ for the kernels if present; SymPy is
  optional. Seed everything. One command, `python3 notes/limits-and-inference/conj13/run.py`,
  reruns everything and prints the runtime.
- Budget: about 2 hours of computing. If the full grid will not fit, shrink it (fewer s
  values, n <= 400) rather than overrun, and say what you cut.
- Unit tests:
  - step-graphon densities against brute force;
  - the closed form of U against strip perturbation;
  - incremental counts against full recounts;
  - the sampler's stationary law against exact enumeration at n = 5 or 6.
- Deliverables in `conj13/`: code, tests, CSV files and PNG figures. Figures: the threshold
  map; defect counts and kurtosis against s for B1; the error collapse. Also REPORT.md,
  which opens with the answers to Section 5, gives one table per task, states the runtime
  and software versions, and marks heuristics as heuristics.
- Commit on `codex/conjecture-13` and return the patch file named at the top. Do not push.

Sources of the statements above: the formulas come from our notes; the statements about
Fang, Liu and Wang come from their paper (Proposition 1.1, Lemma 3.1, the introduction and
the hypotheses of Theorem 2.1). Apart from the first bullet of Section 2, nothing here is a
verified theorem.
