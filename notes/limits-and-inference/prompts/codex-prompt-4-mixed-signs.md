# Prompt 4 for Codex: work out the seven-step proof plan for mixed signs

You work offline on a git repository supplied as `k-order-random-graph-0i8yqj-v3.zip`.
It is a clone of branch `claude/project-thread-0i8yqj` with full history. You have no
network access and cannot open papers. Everything you may rely on is stated in this
prompt, with a label saying where it comes from (Section 2). Do not use any other
published result unless you prove it, or state it in full and label it [recalled by
Codex].

1. Unzip, then `git checkout -b codex/mixed-signs`.
2. Put all new files in the new folder `notes/limits-and-inference/mixedsigns/`. Do not
   edit files outside it (in particular, do not edit G1).
3. Commit on `codex/mixed-signs` and return one patch file:
   `git format-patch claude/project-thread-0i8yqj..codex/mixed-signs --stdout > codex-mixed-signs.patch`.
   Do not push.

Read first, in `notes/limits-and-inference/`: `G1-gaussian-theorems.tex`, Section 7
("What remains open"): Conjecture 12, the paragraph "A proof plan in D" (the seven
steps), Lemma 15 and Corollary 16. Also useful: `gaussian/REPORT.md`,
`gaussian/sampler.py`, `gaussian/kernels.cpp` (your earlier samplers: Glauber dynamics
and the fixed-edge-count swap chain, orbits with at most 3 edges), `I1-I2-identifiability-mple.tex`
(the counting identities), `L4-repulsive.tex`.

## 0. Goal

G1 proves, for attractive single-phase models, a central limit theorem for the wedge
count W given the edge count M (Theorem 4), by translating a theorem of Fang, Liu, Su
and Wang [FLSW]. Their proof uses positive coefficients (attractive interactions).
Conjecture 12 says the same holds for coefficients of either sign in the Dobrushin
region D. G1 lists a seven-step plan. Your job is to turn as much of the plan as
possible into complete proofs, to find every place where it can fail, and to check the
quantitative claims numerically.

Success means a LaTeX note in which every step is one of: (a) proved in full; (b)
reduced, by a complete argument, to a result that is stated word for word and labelled;
or (c) an open gap, stated as a precise lemma with the exact quantities and rates that
the rest of the proof needs. Do not paper over gaps. A correct partial result with a
precisely stated gap is worth more than a complete-looking proof with a hidden hole.

## 1. Model and notation

A graph S on n vertices; edges are the N = n(n-1)/2 pairs; Y_e in {0,1} is the
indicator of pair e; M = |S|; p = M/N (the Erdős–Rényi p); q = p(1-p).

P(S) is proportional to exp(-H(S)), H(S) = sum_O mu_O N_O(S), where N_O(S) is the number
of edge subsets of S isomorphic to the orbit O (a graph without isolated vertices),
mu_O = beta_O n^(2 - v(O)) (dense scaling, v = number of vertices), and negative
coefficients are attractive. Orbits have at most k edges; K2 is always present. Your
proofs should be for general k where they can be; numerics use k <= 3.

| orbit O | e(O) | v(O) | Aut | wedges N_P3(O) | disjoint edge pairs N_2K2(O) |
|---|---|---|---|---|---|
| P3 (wedge) | 2 | 3 | 2 | 1 | 0 |
| 2K2 | 2 | 4 | 8 | 0 | 1 |
| K3 | 3 | 3 | 6 | 3 | 0 |
| K13 (3-star) | 3 | 4 | 6 | 3 | 0 |
| P4 (3-edge path) | 3 | 4 | 2 | 2 | 1 |
| P3+K2 (disjoint union) | 3 | 5 | 4 | 1 | 2 |
| 3K2 | 3 | 6 | 48 | 0 | 3 |

Every pair of edges is a wedge or a disjoint pair, so N_P3(O) + N_2K2(O) = C(e(O), 2).

**Translation (exact, G1 Lemma 1).** With beta^F_O = -beta_O/|Aut O| (and
beta^F_K2 = -beta_K2/2), exp(-H(S)) = exp(n^2 sum_O beta^F_O t(O,S)), where t(O,S) is
the number of injective edge-preserving maps V(O) -> V(S) divided by n^v(O). This is
the parametrisation of [FLSW], [SS] and [LLL]. Define
Phi(a) = sum_O beta^F_O e(O) a^(e(O)-1) and phi(a) = e^(2 Phi(a)) / (1 + e^(2 Phi(a))).
The mean-field density p_beta solves a = phi(a). The model is *subcritical* if this
equation has a unique solution p_beta in (0,1) and phi'(p_beta) < 1.

**Dobrushin region D.** alpha := (1/2) sum_{e(O) >= 2} |beta^F_O| e(O)(e(O)-1)
= sum_O e(O)(e(O)-1)|beta_O| / (2|Aut O|) < 1. In G1's form: sum_O 2e(O)(e(O)-1)|beta_O|/|Aut O| < 4.
alpha is the D(beta) of [LLL] and equals (1/2) Phi'_{|beta|}(1) of [SS]. Contributions
to G1's sum per unit |beta|: P3 2, 2K2 1/2, K3 2, K13 2, P4 6, P3+K2 3, 3K2 1/4.

**Local quantities.** For a pair e and configuration y:
- Delta_e H(y) = H(y with Y_e=1) - H(y with Y_e=0); then P(Y_e = 1 | rest) = sigma(-Delta_e H), sigma(x) = 1/(1+e^-x).
- For pairs e != f, the mixed difference d_ef H(y) = sum over the four settings of (y_e, y_f) of +-H, which equals sum_O mu_O times the number of copies of O that contain both e and f and whose other edges are present in y.
- Heat-bath Glauber dynamics: pick a uniform pair e, resample Y_e from its conditional law. It is reversible for P.
- p~ := E Y_e (the same for every e, by symmetry). Do not confuse it with p_beta.
- Q_{+1}(y) = (1/N) sum_{e not in y} sigma(-Delta_e H(y)) and Q_{-1}(y) = (1/N) sum_{e in y} sigma(Delta_e H(y)): the probabilities that one Glauber step raises or lowers the edge count.
- For G1: D(p) = sum_O (beta_O/|Aut O|) N_P3(O) p^(e(O)-2), tau = 1/(1 + 2qD).
- Falling factorials are written x^{\underline r} = x(x-1)...(x-r+1) (Concrete Mathematics notation; see Section 7).

## 2. Labels

Every fact below carries one label. Keep the labels in your note.
- [R] Claude read the statement in the paper itself.
- [P] Taken from Perplexity's report; not verified by Claude.
- [M] From Claude's memory; not verified. Treat as a lead, not as a fact.
- [C] Claude's own derivation, not yet checked numerically or line by line. Check it.
- In your note, add [proved here] and [recalled by Codex] for your own material.

## 3. What the sources give

### Fang, Liu, Su, Wang, "Conditional central limit theorems for exponential random graphs", arXiv:2506.15159 [FLSW]

- [R] Theorem 1.1: under beta^F_2, ..., beta^F_m > 0 (beta^F_1 any sign) with beta in a
  compact subset B of the subcritical region (coefficients may depend on n inside B),
  the two-star count V given the edge count is approximately normal. In our variables
  this is G1 Theorem 4: for every K and epsilon > 0 there is C such that, uniformly over
  integers M with |M - N rho*| <= K n,
  d_W( law of (W - m_n(M))/s_n(M) given |S| = M , N(0,1) ) <= C n^(-1/2 + epsilon),
  with p = M/N, m_n(M) = N(n-2)p^2 - 2N q^2 D(p) tau and s_n(M)^2 = N n q^2 tau^2.
  The theorem is stated with p~_n = E Y_ij and a constant depending only on epsilon and B.
- [R] Proposition 1.1: |p~ - p_beta| <= C/n uniformly on compact sets. Its proof starts
  from (1.9), |p~ - p_beta| <= C/sqrt(n), which the paper attributes to Reinert and Ross
  (2019) "in the subcritical region", and also uses (5.29) of [FLSZ] and (2.32).
- [R] Proposition 1.2: the local distance between the edge count E_n and a discretised
  normal Z^(d) is at most C n^(-9/8). Inputs: (1.12) d_K(E_n, Z^(d)) <= C n^(-1/4), from
  [FLSZ]; the smoothness quantity (3.10)
  S(X) := sum_i |P(X = i+2) - 2P(X = i+1) + P(X = i)|;
  the criterion (3.11) d_loc(U, V) <= c d_K(U, V)^(1/2) [S(U) + S(V)]^(1/2), quoted from
  Röllin and Ross (2015, Theorem 2.2, with m = 1, l = 2); S(Z^(d)) <= c n^(-2); and the
  bound S(E_n) <= C n^(-2) (3.12). [P] d_loc is the largest difference of the two
  probability mass functions.
- [R] Lemma 3.2 is Röllin and Ross (2015, Theorem 3.7): for three consecutive steps of a
  reversible stationary Markov chain, it bounds S(X) by 1/q_1^2 times terms in Var Q_{+-1}
  and E|Q_{+-1,+-1} - Q_{+-1}^2|. Claude did not record its exact form. [M] Q_{+-1,+-1} are
  the corresponding two-step probabilities and q_1 = E Q_{+1}.
- [R] Lemma 3.3: for the Glauber chain, q_1 = p(1-p) + O(1/n), Var Q_{+-1} = O(n^-2) and
  E|Q_{+-1,+-1} - Q_{+-1}^2| = O(n^-2). Positivity enters only the variance bounds: the
  proof says the edge indicators "are positively associated because beta_2, ..., beta_m > 0",
  applies Newman's covariance inequality (3.14) and the covariance bound (3.18) taken
  from Ganguly and Nam [GN, eqs. (86), (87)]. The bound on E|Q_{1,1} - Q_1^2| is a direct
  computation without positivity.
- [P] (3.18) and (2.31) have the form |Cov(Y_g, Y_h)| = O(n^(v(g ∩ h) - 2)) for subgraph
  indicators Y_g = prod_{e in g} Y_e, where v(g ∩ h) is the number of shared vertices.
- [R] Lemma 4.1: f_{d,A} = O_r(||A||_2) (4.2) in the subcritical region. In Dobrushin's
  region this is Sambale and Sinulis [SS, Theorem 3.7] (via a modified log-Sobolev
  inequality); the paper extends it to the subcritical region "using the Poincaré
  inequality by adapting the proofs in Götze and Sambale (2019) and Sambale and Sinulis
  (2020)". [M] f_{d,A} is a degree-d polynomial chaos in the centred edge variables with
  coefficient array A; Claude did not read its definition.
- [P] Theorem 1.1 is derived from an abstract conditional CLT by exchangeable pairs,
  Proposition 2.1, which the report attributes to Dey and Terlov, together with moment
  bounds (Lemmas 2.2–2.4, 4.2) and a Hoeffding-type decomposition (2.35). The report says
  these need d_ij H̄_C = O(n^(-3/2)) and E d H̄ = O(1/n) at exact precision, and that
  positivity made some covariance sums one-signed there. Claude has not read Sections 2
  and 4 of [FLSW].

### Sambale, Sinulis, "Logarithmic Sobolev inequalities for finite spin systems and applications", Bernoulli 26 (2020), arXiv:1807.07765 [SS]

- [R] The ERGM there uses connected graphs G_i; coefficients may have any sign.
- [R] Theorem 2.1(1): if (1/2) Phi'_{|beta|}(1) < 1 (that is, alpha < 1), the ERGM
  satisfies a modified log-Sobolev inequality with constant rho_0 <= C |I_n| (|I_n| = N).
- [R] Theorem 3.1(1): a log-Sobolev inequality for difference operators. Theorems 3.6 and
  3.7: higher-order concentration. Proposition 4.2: the interdependence matrix J has
  ||J|| <= (1/2) Phi'_{|beta|}(1).

### Liu, Liu, Lu, "Fluctuations of subgraph counts in exponential random graphs", arXiv:2610.28078 [LLL]

- [R] D = {beta : (1/2) sum_{j >= 2} |beta^F_j| e_j(e_j - 1) < 1}; coefficients may have
  either sign. sup_a |phi'(a)| <= D(beta) < 1 on D.
- [R] Theorem 2.2: for a compact set in D, d_Kol + d_Wass + |sigma_hat^2/sigma^2 - 1| <= C/n for
  the standardised count of a subgraph H, including H = K2 (the edge count); this rate is
  optimal. Claude did not record the exact centring and the formula for sigma_hat.
- [R] The counted graph H may be disconnected. Claude did not check whether the model
  graphs H_j may be disconnected.
- [R] Corollary 2.1 leaves the conditional law open and points to [FLSW].

### Other sources

- [R] (bibliographic) H. Föllmer, "A covariance estimate for Gibbs measures", J. Funct.
  Anal. 46 (1982), 387–395. [M] Content: under Dobrushin's condition, with influence matrix
  C and D = sum_{k >= 0} C^k, |Cov(f, g)| <= (1/4) sum_{i,j} delta_i(f) D_ij delta_j(g),
  where delta_i is the oscillation in coordinate i. Section 4 gives a proof route that
  does not depend on this memory.
- [M] Y. Ollivier, "Ricci curvature of Markov chains on metric spaces", J. Funct. Anal.
  (2009): a contraction of the Wasserstein-1 distance by 1 - kappa implies spectral gap
  >= kappa for reversible chains. Section 4 gives the short proof.
- [M] A. Röllin, N. Ross, "Local limit theorems via Landau–Kolmogorov inequalities",
  Bernoulli 21 (2015).
- [M, unsure] P. S. Dey, G. Terlov, a Stein's-method conditional CLT (title and venue not
  verified).
- [R] Fang, Liu, Wang, arXiv:2609.14335: for the attractive two-star model, a central limit
  theorem under the fixed-edge-count measure is listed as an open problem.
- [R] [FLSZ] = Fang, Liu, Shao, Zhao, "Normal approximation for exponential random graphs",
  Probab. Theory Related Fields (2025), arXiv:2404.01666. [GN] = Ganguly, Nam, arXiv:1909.11080.

## 4. The seven steps, with the routes Claude now proposes

The plan in G1 leans on [SS] for step 1 and on [FLSW] Section 3.1 for step 4. Claude
found self-contained routes for steps 1, 3 and 4 that need no positivity and no
connectedness. They are labelled [C]: check every line.

**Step 1: Poincaré inequality from Dobrushin's condition.** [C]
- Influence of f on e: C_ef = sup |P(Y_e=1 | y) - P(Y_e=1 | y')| over y, y' differing only
  at f. Since |sigma(x) - sigma(y)| <= |x-y|/4, C_ef <= (1/4) sup_y |d_ef H(y)|.
- Counting copies in K_n (there are n^{\underline v}/|Aut O| copies of O):
  - e, f sharing a vertex: C_ef <= (1/4) sum_O |beta_O| n^(2-v) 2 N_P3(O) (n-3)^{\underline{v-3}} / |Aut O| <= a/n,
    with a = (1/2) sum_O N_P3(O)|beta_O|/|Aut O|.
  - e, f disjoint: C_ef <= (1/4) sum_O |beta_O| n^(2-v) 8 N_2K2(O) (n-4)^{\underline{v-4}} / |Aut O| <= b/n^2,
    with b = 2 sum_O N_2K2(O)|beta_O|/|Aut O|.
  - Row sum: sum_f C_ef <= 2(n-2) a/n + C(n-2,2) b/n^2 <= 2a + b/2 = alpha.
  Connectedness of O plays no role.
- Path coupling for heat-bath Glauber in the Hamming metric: two configurations that
  differ only at f; update the same uniform pair e in both, coupled optimally. If e = f
  they agree afterwards; otherwise they disagree at e with probability at most C_ef. The
  expected distance is at most 1 - 1/N + (1/N) sum_e C_ef <= 1 - (1 - alpha)/N.
- Contraction implies a spectral gap: for reversible P with W1-contraction 1 - kappa, an
  eigenfunction g with P g = lambda g, lambda != 1, is non-constant, and
  Lip(P g) <= (1 - kappa) Lip(g) gives |lambda| <= 1 - kappa. So the gap is at least
  kappa = (1 - alpha)/N.
- The Dirichlet form of heat-bath Glauber is (1/N) sum_e E[Var_e F], where Var_e is the
  variance under the conditional law of Y_e. Hence, for every F,
  Var F <= (1/(1 - alpha)) sum_e E[Var_e F] <= (1/(4(1 - alpha))) sum_e E[(d_e F)^2],
  with d_e F(y) = F(y with Y_e=1) - F(y with Y_e=0). This replaces [SS] for step 1 and
  covers disconnected orbits (needed for G1 Theorem 10, whose model contains 2K2).

**Step 3: covariance bounds.** [C]
- For F: {0,1}^N -> R, let delta_f(F) be its oscillation in coordinate f, and let P be the
  heat-bath kernel. Claim: delta_f(P F) <= (1 - 1/N) delta_f(F) + (1/N) sum_{e != f} C_ef delta_e(F).
  (For e != f, write E_e F(y) = pi_e(y) F(y^{e1}) + (1 - pi_e(y)) F(y^{e0}) and change y_f;
  for e = f, E_f F does not depend on y_f.)
- Cov(F, G) = sum_{t >= 0} E[(I - P) P^t F · G] = sum_t (1/N) sum_e E[Cov_e(P^t F, G)] by
  reversibility, and |Cov_e(u, v)| <= (1/4) delta_e(u) delta_e(v). Summing the geometric
  series gives Föllmer's form:
  |Cov(F, G)| <= (1/4) delta(G)^T (I - C^T)^(-1) delta(F).
- Replace C by its majorant Cbar = (a/n) A_1 + (b/n^2) A_2, where A_1 and A_2 are the
  adjacency matrices of "share one vertex" and "disjoint" on the pairs (the Johnson
  scheme J(n,2)). Entrywise C <= Cbar and spectral radius of Cbar <= alpha < 1, so
  (I - C)^(-1) <= (I - Cbar)^(-1) entrywise. Eigenvalues: A_1 has 2(n-2), n-4, -2;
  A_2 has C(n-2,2), -(n-3), 1, on eigenspaces of dimension 1, n-1, n(n-3)/2.
  Expected result: (I - Cbar)^(-1) = I + x A_1 + y A_2 with x = O(1/n) and y = O(n^-2).
  Derive x and y exactly.
- Consequence: for subgraph indicators, |Cov(Y_F, Y_G)| <= (1/4) sum_{e in F, f in G} R_ef,
  R = (I - Cbar)^(-1). This is O(1) if F and G share an edge, O(1/n) if they share a
  vertex but no edge, and O(n^-2) if they are vertex-disjoint. It is at least as strong
  as the [P] form of (3.18), and sign-free.

**Step 4: the mean edge probability.** [C] This bypasses [FLSW] Section 3.1 and (1.9).
- p~ = E sigma(-Delta_e H). Taylor's theorem with |sigma''| <= 1/10 gives
  |p~ - sigma(-E Delta_e H)| <= (1/20) Var(Delta_e H).
- Var(Delta_e H) = O(1/n) by step 1, because d_g Delta_e H = d_eg H has size O(1/n) for
  the 2(n-2) pairs g sharing a vertex with e and O(n^-2) for the disjoint ones.
- E Delta_e H = sum_O mu_O sum over copies c of O containing e of E Y_{c minus e}. The
  number of such copies is 2 e(O) (n-2)^{\underline{v-2}}/|Aut O|, and step 3 with
  exchangeability gives E Y_F = p~^|F| + O(1/n) for every fixed F (telescope one edge at
  a time, using the sum over edge pairs, not the shared-vertex count). Hence
  E Delta_e H = -2 Phi(p~) + O(1/n), so p~ = phi(p~) + O(1/n).
- On D, sup_a |phi'(a)| <= alpha < 1 ([LLL]; also direct: phi' = 2 Phi' sigma(1-sigma) <= Phi'/2).
  So |p~ - p_beta| <= |phi(p~) - phi(p_beta)| + C/n gives |p~ - p_beta| <= C/((1 - alpha) n).
  This is [FLSW] Proposition 1.1 on D, with no sign assumption.

**Step 6 input: Var Q_{+-1} = O(n^-2).** [C] Q_{+1} depends on y_g through the factor
(1 - y_g) of one term (O(1/N)) and through Delta_e H for the pairs e near g; so
|d_g Q_{+1}| <= C/N deterministically. Step 1 gives Var Q_{+1} <= C N (C/N)^2 = O(n^-2).
Same for Q_{-1}. This replaces positive association in [FLSW] Lemma 3.3.

**Steps 2, 5, 6 and 7** depend on literature that Claude has not read in full (Section 3).
Notes:
- Step 6 needs only d_K(E_n, Z^(d)) -> 0 to give d_loc = o(1/n), which is all that G1
  Theorem 10 and the conditional CLT use: with S(E_n) + S(Z^(d)) <= C n^-2, (3.11) gives
  d_loc <= C n^(-1) d_K^(1/2). With [LLL]'s d_K <= C/n it gives C n^(-3/2).
- Step 7 is the exchangeable-pair engine; step 5 its moment bounds. The fixed-M law is,
  by G1 Lemma 15 (k <= 3), a model with connected orbits only and coefficients beta'(M).
- [C] On D: 2q|D| <= (1/4) sum_O e(O)(e(O)-1)|beta_O|/|Aut O| < 1/2, so 1 + 2qD > 1/2 and tau < 2.

## 5. Tasks

### Task A: proofs (the core; most of your effort)

Write `mixedsigns/G2-mixed-signs.tex`. Copy G1's preamble (same packages, theorem
styles and the line `\relpenalty=10000 \binoppenalty=10000 \emergencystretch=3em`).
Prove, for general k unless stated:

- A1 (influence). The bounds on C_ef, the constants a, b, alpha of step 1, and alpha < 1
  if and only if the coefficients lie in G1's region D. State the finite-n versions with the
  falling factorials.
- A2 (Poincaré). The path-coupling contraction, the spectral-gap lemma and the Poincaré
  inequality of step 1, with explicit constants, uniform on compact subsets of D.
- A3 (covariance). The oscillation recursion, Föllmer's form of the covariance bound
  (proved, not cited), the exact inverse (I - Cbar)^(-1) in the Johnson scheme, and the
  bounds on Cov(Y_F, Y_G).
- A4 (joint moments). E Y_F = p~^|F| + O(1/n) for every fixed F, uniformly on compacts of
  D, and the refinement you need for step 5 (for example E Y_F - p~^|F| to order n^-1
  with an explicit leading term, if step 5 needs it).
- A5 (mean edge probability). |p~ - p_beta| <= C/n on D, by the route of step 4.
- A6 (Glauber probabilities). q_1 = p_beta(1 - p_beta) + O(1/n), Var Q_{+-1} = O(n^-2),
  and E|Q_{+-1,+-1} - Q_{+-1}^2| = O(n^-2) (define the two-step quantities yourself and say
  so).
- A7 (higher-order concentration from Poincaré). The bound that step 5 needs on
  polynomial chaoses (the role of [FLSW] Lemma 4.1). Use only A2 and A3; if you need an
  L^p version of the Poincaré inequality (moment growth for functions with bounded
  differences), prove it.
- A8. Lemma 15 of G1 and Corollary 16 re-derived independently (k <= 3).

### Task B: the literature-dependent steps (2, 5, 6, 7)

For each step:
1. State precisely what the rest of the proof needs from it (quantity, rate, uniformity).
2. If you can prove it from Task A, do so in full.
3. Otherwise state the outside result you would use word for word, labelled [recalled by
   Codex] or with the Section 3 label, and show how it plugs in.
4. Mark every place where positivity could still be hiding (one-signed sums, monotone
   couplings, FKG), and show the sign-free replacement or state the gap.

For step 2, try a self-contained Stein's-method proof for the edge count with the
Glauber exchangeable pair and Tasks A2–A5 (any rate d_K <= C n^(-c) is useful; say
which rate you get). For step 6, either prove S(E_n) <= C n^-2 from Task A6 with your
own smoothing argument, or state the Röllin–Ross inequality you use in full, labelled.
For steps 5 and 7, choose one route and say why:
- Route A: the route of [FLSW] as far as Section 3 describes it (an abstract conditional
  CLT by exchangeable pairs, plus the local limit theorem for E_n, plus moment bounds).
- Route B: a direct proof under the fixed-M law, using G1 Lemma 15 (only connected
  orbits given M) and an exchangeable pair from the swap chain that keeps M fixed. [FLW]
  lists this as open even for the attractive two-star, so treat it as research.

### Task C: exact checks at small n (do this before Task D)

Use exhaustive enumeration (n = 5: 2^10 graphs; n = 6: 2^15; n = 7: 2^21 if time allows).
Use at least three parameter vectors in D with mixed signs, including a disconnected
orbit (2K2 or P3+K2).
- C1. Compute every influence C_ef exactly and compare with a/n and b/n^2 (finite-n forms).
- C2. Check the covariance inequality |Cov(F, G)| <= (1/4) delta(G)^T (I - C^T)^(-1) delta(F)
  for F, G among edge indicators, wedge and triangle indicators, and W itself. It must
  hold exactly; report the worst ratio.
- C3. Compute the spectral gap of heat-bath Glauber (n = 5 dense; n = 6 sparse) and
  compare with (1 - alpha)/N.
- C4. Check G1 Lemma 15: for each M, the conditional law given M of the original model
  equals that of the connected model with coefficients beta'(M), to machine precision.
- C5. Check E Delta_e H, p~ and phi(p~) against the expansions of step 4 (the O(1/n)
  terms will not be small at n = 7; report them anyway).

### Task D: simulations (about 60 minutes of computing)

Reuse your samplers. Glauber dynamics for unconditional quantities; the swap chain for
fixed M. Seed everything. Settings (choose beta_K2 so that p_beta = rho; use rho = 0.3
and 0.5):
- D1: beta_P3 = -0.6, beta_K3 = +0.5 (G1 sum 2.2).
- D2: beta_P3 = +0.8, beta_K13 = -0.5, beta_P4 = +0.1 (G1 sum 3.2).
- D3: beta_P3 = -0.8, beta_2K2 = +2, beta_3K2 = -4 (G1 sum 3.6; disconnected orbits).
- D4: beta_P3 = +1.6 (repulsive wedge, G1 sum 3.2).
- D5 (outside D, covered by G1 Corollary 16 given M): beta_P3 = -1, beta_2K2 = +8 (G1 sum 6).
Use n in {25, 50, 100, 200} (add 400 if cheap). Measure, with Monte Carlo standard errors:
- n (E[Y_e Y_f] - p~^2) for pairs sharing a vertex (use E W divided by the number of
  wedges in K_n) and n^2 (E[Y_e Y_f] - p~^2) for disjoint pairs (use E N_2K2): both should
  stay bounded and match the Task A3 constants in sign and size;
- n |p~ - p_beta|;
- n^2 Var Q_{+1} and n^2 Var Q_{-1};
- the integrated autocorrelation time of M and W per sweep (N steps): it should stay
  bounded if the gap bound holds;
- d_K and the largest pmf difference between E_n and the discretised normal with the
  sample mean and variance, against n (expect n^-1 and n^(-3/2) on D; say how Monte Carlo
  error limits what you can see);
- at fixed M = round(N rho), the mean and standard deviation of W against m_n(M) and
  s_n(M) from G1 Theorem 4, and the Kolmogorov distance of (W - m_n)/s_n to N(0,1). For
  D3 and D5 this tests G1 Corollary 16.

## 6. What REPORT.md must answer first, in this order

1. Which of the seven steps are now proved in full, which reduce to a labelled outside
   result, and which are open? One line each.
2. Are the [C] derivations of Section 4 correct? List every error you found and its fix.
3. Did any exact check in Task C fail? (A failure of C2, C3 or C4 means a proof is wrong.)
4. For steps 5 and 7: which route, how far it got, and the precise statement of each
   remaining gap.
5. Do the simulations of Task D agree with the predicted orders? Fitted exponents with
   standard errors.
6. Does anything you found contradict G1 (Lemma 15, Corollary 16, Conjecture 12 or 13)?

## 7. Practicalities

- Budget: about 2.5 hours in all, of which about 1 hour of computing (Tasks C and D).
  If Task D will not fit, drop n = 400 first, then D5, then rho = 0.3.
- Unit tests in `mixedsigns/test_*.py`: the Johnson-scheme identities against explicit
  matrices for n = 5, 6, 7; the influence bounds; the counting formulas for copies
  containing a pair, a wedge and a disjoint pair, by brute force.
- LaTeX rules for the note (the project owner's rules): never let inline math break
  across lines (the `\relpenalty` line above does this); displayed formulas on one line,
  except an exceptionally wide one, whose second line goes to the right (`multline`).
  Write falling and rising factorials as `x^{\underline{r}}` and `x^{\overline{r}}`, and
  cite Graham, Knuth and Patashnik, *Concrete Mathematics*, 2nd ed. (1994) for this
  notation. Use the model's sign convention (negative = attractive) and always say that
  rho is the Erdős–Rényi p. If LaTeX is not available, check the source by eye; we will
  compile it.
- Deliverables in `mixedsigns/`: `G2-mixed-signs.tex`, `REPORT.md`, code, tests, CSV files
  and PNG figures (the covariance scalings; n |p~ - p_beta|; n^2 Var Q; the local distance
  against n; the fixed-M checks).
- Honesty: every claim in the note is proved, labelled, or listed as a gap. Say plainly
  when a step does not work. If you recall a published result, give its statement in
  full and label it [recalled by Codex]; do not present it as checked.
