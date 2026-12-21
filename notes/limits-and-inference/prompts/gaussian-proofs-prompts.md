# Prompts: from Gaussian conjectures to theorems (Paper II, Sections 7-8)

Two prompts, written to be pasted as they are. Each is self-contained.
Prepared 21 December 2026. The literature leads below were checked to exist
(arXiv abstract pages), but their theorem statements were read only in summary:
both prompts ask for the exact statements to be verified.

---

## Prompt 1 - for Perplexity (literature and proof strategy)

I am writing a research paper on "k-order random graphs" and need to turn
three Gaussian-approximation claims, now heuristic, into theorems. I want a
literature-grounded proof strategy, not a general survey.

**The model.** Vertex set [n], m = n(n-1)/2 possible edges. A graph S has
probability P(S) proportional to exp(-f(S)), with
f(S) = sum over O of mu_O * N_O(S),
where O runs over isomorphism classes of graphs with 1 to k edges and no
isolated vertices (k = 2 or 3), and N_O(S) is the number of edge subsets of S
isomorphic to O. Sign convention: a negative coefficient is attractive.
Dense orbit scaling: mu_O = beta_O * n^(2 - v(O)), with v(O) the number of
vertices of O. Then f is approximately n^2 * sum_O beta_O * t(O, S) / |Aut O|,
where t is the (injective) homomorphism density. So the model is a dense ERGM
exp(n^2 * sum_H theta_H t(H, G)) with theta_O = -beta_O / |Aut O|, up to
O(1/n) corrections from injective versus ordinary homomorphism counts.
Disconnected orbits (2K2, P3+K2, 3K2) are included. rho* is the limiting edge
density (the Erdos-Renyi p of the limit) and q = rho*(1 - rho*).

For k = 2 the orbits are K2, P3 (wedge, two-star) and 2K2, with
mu_K2 = beta_1, mu_P3 = beta_w / n, mu_2K2 = beta_m / n^2.
Given the edge count M, the law is G(n, M) tilted by exp(-(gamma/2) sum_i d_i^2),
gamma = beta_w/n - beta_m/n^2 (d_i = degrees).

**Claims to prove.**
- C1 (degree variance). With s^2 the sample variance of the degrees,
  s^2/(n q) -> tau = 1/(1 + beta_w q) in probability (assuming 1 + beta_w q > 0),
  and sqrt(n) (s^2/(n q) - tau) -> N(0, 2 tau^2). Hence the estimator
  beta_w_hat = (1/q_hat)((n-2) q_hat / s^2 - 1) is consistent with standard
  deviation about I_n^(-1/2), I_n = n q^2 / (2 (1 + beta_w q)^2).
- C2 (conditional test). Let W be the wedge count and
  Z_W = (W - E[W | M]) / sd(W | M), with mean and sd computed under G(n, M).
  Under the model, Z_W is approximately N(Delta_n, 1) with
  Delta_n = (1/(1 + beta_w q) - 1) * sqrt(n/2), also for local alternatives
  beta_w = -c / sqrt(n). Detection boundary: |beta_w| of order n^(-1/2).
- C3 (order 3). For k = 3 the degree variance converges to n q / (1 + 2 q D),
  D = sum_O beta_O / |Aut O| * rho*^(e(O) - 2) * N_P3(O),
  where N_P3(O) is the number of wedges inside O. Written out:
  2D = beta_P3 + rho beta_K3 + rho beta_K13 + 2 rho beta_P4 + (rho/2) beta_{P3+K2}.
- C4 (edge-count part not estimable). For k = 2 and fixed beta_w, all
  (beta_1, beta_m) on the line beta_1 + beta_m rho*/2 = log((1 - rho*)/rho*) - 2 beta_w rho*
  give the same rho*. Conjecture: for two points on this line, the total
  variation distance between the laws of the graph stays bounded away from 1
  (and plausibly from 0) as n -> infinity, so no estimator of (beta_1, beta_m)
  is consistent beyond that one combination.

Regimes of interest: (a) attractive (all coefficients of orbits with at least
two edges are <= 0) in the subcritical / uniqueness region; (b) the
"absolute Dobrushin region" sum_O 2 e(O)(e(O) - 1) |beta_O| / |Aut O| < 4,
which allows mixed signs and repulsion; (c) beyond uniqueness (phase
coexistence), lower priority.

**Leads I already found (verify each one: exact theorem numbers, hypotheses,
parametrisation, sign convention, conditional or unconditional):**
1. S. Mukherjee, Y. Xu, "Statistics of the two-star ERGM", arXiv:1310.4526.
   Its summary says: a CLT for the degree variance in all regimes for the
   two-star model with positive two-star parameter, and sqrt(n)-consistent
   estimation of both parameters.
2. X. Fang, S.-H. Liu, Z. Su, X. Wang, "Conditional central limit theorems for
   exponential random graphs", arXiv:2506.15159. Its summary says: a CLT for the
   two-star count conditional on the edge count, subcritical region, positive
   coefficients, explicit variance with denominator
   (1 - 2 q sum_l beta_l s_l p^(e_l - 1))^2, rate n^(-1/2 + eps); a local
   limit theorem for the edge count; a conjecture for general subgraph counts.
3. X. Fang, S.-H. Liu, Q.-M. Shao, Y.-K. Zhao, "Normal approximation for
   exponential random graphs", arXiv:2404.01666 (edge-count CLT in the
   subcritical region, Stein's method).
4. H.-L. Liu, S.-H. Liu, D. Lu, "Fluctuations of subgraph counts in exponential
   random graphs", arXiv:2610.28078 (subcritical ferromagnetic region and an
   absolute Dobrushin region (1/2) sum_j |beta_j| e_j (e_j - 1) < 1, signed
   coefficients, normal approximation for subgraph counts, Fisher information).
5. S. Ganguly, K. Nam, "Sub-critical exponential random graphs: concentration
   of measure and some applications", arXiv:1909.11080.
6. G. Reinert, N. Ross, "Approximating stationary distributions of fast mixing
   Glauber dynamics, with applications to exponential random graphs",
   Ann. Appl. Probab. 29(5), 2019, arXiv:1712.05736.
Also search for anything newer (2025-2026) on conditional CLTs, degree
statistics, or estimation in dense ERGMs, including models with disconnected
subgraph terms.

**What I need back.**
1. A table: paper, theorem number, model class (which subgraphs, which signs),
   region, statistic, conditional on what, rate.
2. A dictionary from my parameters (beta_O, mu_O, |Aut O|, injective counts,
   exp(-f)) to each paper's parameters, with the sign flips made explicit.
   Check whether disconnected terms such as 2K2 = t(K2)^2 are allowed.
3. For each of C1-C4: which published result proves it (as stated or after
   translation), under which conditions, and exactly what is missing.
   For C4, assess this route: an edge-count CLT with its explicit O(1) mean
   correction (which differs between points on the line), a local limit
   theorem for the edge count to pass to total variation, and the fact that
   the conditional laws given M merge because the beta_m difference changes
   the tilt only by O(n^(-1/2)).
4. For each missing piece, a proof strategy: key lemmas, which technique
   (exchangeable pairs and Stein's method, Hubbard-Stratonovich/beta-model
   mixtures, Dobrushin-type concentration, log-Sobolev), and where the main
   difficulty is. I expect the main gap to be a CLT conditional on the edge
   count when coefficients have mixed signs (Dobrushin region).
5. Whether the constants in my formulas (tau, I_n, Delta_n, the 2D formula)
   agree with the published variance formulas after translation; if not,
   which side looks wrong.

Rules: cite only papers you have opened; give theorem numbers and quote
hypotheses; mark clearly anything you could not verify; do not invent
references or results.

---

## Prompt 2 - for Codex (numerical checks in the repository)

Repository: janroxy/k-order-random-graph. Start from branch
`claude/project-thread-0i8yqj` and work on a new branch
`codex/gaussian-checks`. Do not push to `main` and do not edit existing files
outside the new folder `notes/limits-and-inference/gaussian/`.

**Context.** Read these notes first (LaTeX, same folder):
`I3-one-graph.tex` (degree-variance estimator, Proposition "Degree variance;
heuristic", Conjecture on the edge-count line), `I4-testing.tex`
(conditional wedge test, Proposition "Detection boundary; heuristic"),
`L4-repulsive.tex` (the quantity D(rho) and stability 1 + 2 q D > 0),
`I1-I2-identifiability-mple.tex` (orbit identities). Existing code to reuse:
`I4_test_simulation.py`, `I3_k2_simulation.py`, `I5_real_networks.py`.

Model: P(S) proportional to exp(-sum_O mu_O N_O(S)), N_O = number of edge
subsets of S isomorphic to O, negative coefficient = attractive, dense orbit
scaling mu_O = beta_O n^(2 - v(O)) (v = number of vertices). q = rho(1 - rho),
rho = M / C(n, 2). |Aut|: P3 2, K3 6, K13 6, P4 2, P3+K2 4, 2K2 8, 3K2 48.

**Tasks.**
1. Conditional sampler. Implement Kawasaki dynamics that keeps the edge count
   M fixed (swap a random edge and a random non-edge, Metropolis acceptance
   with the exact change in f), for k = 2 and for k = 3 orbits K3, K13, P4,
   P3+K2 (use the identity N_{P3+K2} = (M - 2) N_P3 - 3 N_K13 - 2 N_P4 - 3 N_K3
   from the I1-I2 note, and check it). Use numpy and numba if available;
   update counts incrementally; verify incremental counts against full
   recounts in a unit test.
2. Claim C1/C2 (k = 2). For n in {100, 200, 400, 800}, rho in {0.3, 0.5} and
   beta_w in {-2, -1, 0, 1, 2}, sample graphs from the law given M and check:
   (a) s^2/(n q) against tau = 1/(1 + beta_w q);
   (b) sqrt(n)(s^2/(n q) - tau) against N(0, 2 tau^2): mean, variance,
   QQ-plot, Kolmogorov-Smirnov distance;
   (c) the law of Z_W against N(Delta_n, 1), Delta_n = (tau - 1) sqrt(n/2),
   including local alternatives beta_w = -c / sqrt(n), c in {4, 8, 16}.
   Report how the errors shrink with n (fit a power of n).
3. Claim C3 (k = 3). At rho = 0.5, n in {100, 200, 400}, set one coefficient
   at a time to +-2 (beta_K3, beta_K13, beta_P4, beta_{P3+K2}; others 0) and
   compare s^2/(n q) with 1/(1 + 2 q D), where
   2D = beta_P3 + rho beta_K3 + rho beta_K13 + 2 rho beta_P4 + (rho/2) beta_{P3+K2}.
   Report any coefficient whose observed effect disagrees with this formula.
4. Literature constants. Translate the variance formula of Fang, Liu, Su,
   Wang (arXiv:2506.15159, Theorem 1.1: conditional CLT for the two-star count
   given the edge count) and the degree-variance limit of Mukherjee and Xu
   (arXiv:1310.4526, Theorem 1.2) into our parameters with sympy, and check
   symbolically whether they agree with Var(W | M) ~ n^3 q^2 / (2 (1 + beta_w q)^2)
   and with tau. If they differ, find the source (normalisation of
   homomorphism counts, factors of p, sign conventions). Do not guess: if a
   formula cannot be read from the paper, say so.
5. Claim C4 (edge-count line, k = 2). Pick two parameter points A and B on
   the same line (as in `I3_k2_simulation.py`, settings A and B), sample the
   unconditional law with Glauber dynamics at n in {60, 120, 240, 480}, and
   estimate the total variation distance between the two laws of M (histogram
   or kernel estimate with a bootstrap error), and the difference of means of
   n (rho_hat - rho*) relative to its standard deviation. The conjecture
   predicts a limit strictly between 0 and 1.
6. Mixing checks. For every setting, run at least two chains from different
   starts and report a convergence diagnostic (for example R-hat on s^2 and W);
   discard settings that do not converge and say so.

**Deliverables** in `notes/limits-and-inference/gaussian/`: the scripts
(fixed seeds, one command to rerun everything, runtime printed), CSV files of
results, PNG figures (QQ-plots, error versus n on log-log axes), and
`REPORT.md` with one table per claim, a plain statement of which claims the
numbers support or contradict, and the total runtime. Commit on
`codex/gaussian-checks` and push that branch; do not open a pull request.
