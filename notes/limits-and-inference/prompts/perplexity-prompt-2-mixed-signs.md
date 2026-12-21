# Perplexity prompt 2: the open mixed-sign lemma, preprint status, newer work

Paste as it is. Prepared 21 December 2026, after Perplexity's first report.

---

This continues your earlier report on Gaussian approximations for dense
exponential random graphs (ERGMs). Recap of where we stand: for attractive
models in the subcritical region, my claims follow from Fang-Liu-Su-Wang
(arXiv:2506.15159, Theorem 1.1, conditional CLT for the two-star count given
the edge count) and Mukherjee-Xu (arXiv:1310.4526). I now need the cases those
papers do not cover. Same rules as before: open every paper you cite, give
theorem numbers, quote hypotheses, and mark anything you could not verify. Do
not invent references or results.

Model, in the convention of Fang et al.: P(G) proportional to
exp(n^2 sum_{l=1..m} beta_l t(H_l, G)), H_1 = K2, H_l (l >= 2) fixed graphs
without isolated vertices, possibly disconnected (examples: two-star P3,
triangle K3, star K13, path P4, P3 + K2, 2K2). "Mixed signs" means
beta_l (l >= 2) of either sign. The absolute Dobrushin region is
D = { (1/2) sum_{l>=2} |beta_l| e_l (e_l - 1) < 1 } (e_l = edges of H_l).

**A. The main open lemma.** Prove, or find, a CLT for the two-star count V
conditional on the edge count E_n = N p_n (N = n(n-1)/2) for parameters in D
with mixed signs, with the same mean and variance as Fang-Liu-Su-Wang
Theorem 1.1:
  mean N(n-2)p^2 + 2Nq^2 S1/(1 - 2q S0), variance N n p^2 q^2/(1 - 2q S0)^2,
  S0 = sum beta_l s_l p^(e_l-1), S1 = sum beta_l s_l p^(e_l), q = 1 - p,
  s_l = number of two-stars in H_l.
1. List every place where Fang-Liu-Su-Wang (and the results it imports from
   Fang-Liu-Shao-Zhao, arXiv:2404.01666, and Ganguly-Nam, arXiv:1909.11080)
   uses positivity of beta_l: positive association / Newman's inequality,
   monotone coupling, the bound |p - p_tilde| <= C/n, higher-order
   concentration, the local limit theorem for E_n. Quote the lemma numbers.
2. For each such step, give a replacement valid in D with signed coefficients,
   with a precise reference that you have opened. Candidates to check (I have
   not verified their content): Sambale and Sinulis on (modified)
   log-Sobolev inequalities for finite spin systems with applications to ERGMs;
   Goetze, Sambale and Sinulis on higher-order concentration for weakly
   dependent variables; Chatterjee's exchangeable-pair concentration
   (thesis / PTRF 2007); Kuelske's concentration for Gibbs fields under
   Dobrushin uniqueness; path coupling / Dobrushin contraction for Glauber
   dynamics. Also note: in D, heat-bath Glauber dynamics has spectral gap of
   order 1/N and correlation decay sum_t (A/4)^t (Dobrushin interdependence
   matrix A), which my own paper proves directly.
3. Assemble a step-by-step proof plan for the lemma: each step either
   "follows from [paper, theorem]" or "new, sketch: ...", with the step you
   expect to be hardest.

**B. The simplest repulsive case.** The two-star model with negative two-star
parameter (repulsive, "antiferromagnetic" two-star), with and without
conditioning on the edge count. Is a CLT for the degree variance (or the
two-star count) known? Does a Hubbard-Stratonovich representation with an
imaginary field, or another trick, work there? Check Mukherjee-Xu for the sign
range of their results, and open the papers by Bianchi, Collet and
Magnanini, by Winstein, and by Mukherjee and Winstein that the earlier
papers cite, and say what each proves about signs and conditioning.

**C. Local limit theorem for the edge count in D.** Is a local CLT for E_n
known for signed coefficients in D? If not, can the Roellin-Ross
second-difference criterion used in Fang-Liu-Su-Wang Proposition 1.2 be
verified in D without positive association (for example by a coupling of
Glauber chains that differ in one edge)?

**D. Publication status.** For each paper, journal, volume, year, or "preprint
only" with the latest arXiv version and date: Mukherjee-Xu 1310.4526;
Fang-Liu-Shao-Zhao 2404.01666; Fang-Liu-Su-Wang 2506.15159; Liu-Liu-Lu
2610.28078; Ganguly-Nam 1909.11080; Reinert-Ross 1712.05736 (Ann. Appl.
Probab. 29(5), 2019 - confirm); Chatterjee-Diaconis, "Estimating and
understanding exponential random graph models", Ann. Statist. 2013 (confirm).

**E. Newer work.** A systematic search for 2024-2026 papers on: conditional
CLTs in ERGMs; fluctuations of degree statistics or subgraph counts in dense
ERGMs; estimation or testing from a single dense ERGM graph; ERGMs with
mixed-sign or repulsive terms. For each, one line on what it proves and in
which region.

**F. Degree-preserving test (for the real-data section).** I test triangle
excess against the uniform random graph with the observed degree sequence,
sampled by double-edge swaps. (i) What is known about the asymptotic law
(mean, variance, CLT) of the triangle count of a uniform random graph with a
given degree sequence, dense and sparse heavy-tailed? (ii) What is known about
mixing of the double-edge-swap ("switch") Markov chain for such degree
sequences (rapid-mixing results and their conditions)?

**G. Check my proof of the edge-count result.** Setting: k = 2 orbit model
(edge, two-star, 2K2 terms), attractive, subcritical, two parameter points
A and B with the same two-star coefficient and the same limiting density but
different (edge, 2K2) coefficients. Given the edge count M, the two laws are
exponential tilts of each other by exp(-delta V) with delta of order n^(-2).
My argument: (1) choose the edge coefficient so that the model's mean edge
count equals M (the conditional law does not depend on it), so Theorem 1.1
of Fang-Liu-Su-Wang applies at every M in a window of width O(n), uniformly;
(2) by that CLT, V lies within K n^(3/2) of a centre c(M) with probability
at least 1 - eta under both A and B (the two centres differ by O(n)); on that
event the likelihood ratio given M is a constant times e^(+-epsilon), and the
constant is forced to be close to 1 because both laws give the event mass
close to 1; hence the conditional total variation tends to 0 uniformly in
the window; (3) the total variation of the full laws is then that of the
edge-count laws plus o(1); (4) by the local limit theorem (Fang-Liu-Su-Wang
Proposition 1.2) both edge-count laws put mass at least c/n on every point
of a common window of width of order n, so their overlap is at least a
constant and the total variation stays below 1 - c. Find any gap, and say
whether step (2) needs the uniformity of Theorem 1.1 in a form the paper
actually states.
