# Perplexity prompt 3: literature on fluctuations in dense ERGMs (24 December 2026)

Paste everything below the line into Perplexity. It asks neutral survey questions and does not mention our results.

---

I am surveying the probability literature on dense exponential random graph models (ERGMs) and need an accurate map of what is proved, under which hypotheses, as of December 2026.

**Model.** On n labelled vertices, p(G) ∝ exp(n² Σ_i β_i t(H_i, G)), where H_1 = K_2, the H_i are fixed finite graphs (possibly disconnected) and t is the homomorphism density (state whether a paper uses injective or all homomorphisms). "Ferromagnetic" means β_i ≥ 0 for i ≥ 2. Please note each paper's sign convention.

**Questions.** For each, list the relevant papers with authors, year, arXiv number, journal status if published, and the theorem numbers. State the exact hypotheses: signs of the β_i, regime (Dobrushin / "absolute high temperature", subcritical, supercritical, critical), whether disconnected H_i are allowed, and whether parameters may depend on n.

1. Central limit theorems for subgraph counts (edges, two-stars/wedges, triangles, degrees, the degree variance), unconditional and **conditional on the number of edges**. Which results allow some β_i < 0 (repulsive terms)? Which use positive association (FKG, Newman's inequality), and which avoid it?
2. **Local limit theorems** for the edge count, with the best known rate in local (pointwise) distance and in Kolmogorov distance.
3. Asymptotics of covariances between edge indicators (two edges sharing a vertex, two disjoint edges), including **signed** leading constants, not only upper bounds. Also asymptotics of the marginal edge probability minus the mean-field fixed point.
4. Concentration, Poincaré and log-Sobolev inequalities for ERGMs with coefficients of **either sign** (for example Sambale–Sinulis), and whether they require connected H_i.
5. Methods on the fixed-edge-count slice: exchangeable pairs from edge swaps or Kawasaki dynamics, Stein's method conditional on M, and mixing times of conditional dynamics.
6. Statistical consequences: tests of Erdős–Rényi against ERGM alternatives (for example Bresler–Nagaraj), conditional or degree-based tests, consistency or inconsistency of estimators of individual coefficients from one graph.
7. **Open problems** stated explicitly in recent papers, with quotations and locations. Please check at least Fang–Liu–Su–Wang (arXiv:2506.15159), Fang–Liu–Wang (arXiv:2609.14335), Fang–Liu–Shao–Zhao (arXiv:2404.01666), Liu–Liu–Lu (arXiv:2610.28078), Winstein (arXiv:2503.07571, 2507.10531, 2601.14170), Magnanini–Passuello (arXiv:2507.17484), Ganguly–Nam (arXiv:1909.11080), Reinert–Ross (AAP 2019) and Mukherjee–Xu (Bernoulli 2023).

**Format.** Group answers by question. For every claim say whether you read it in the paper itself (give the theorem or page) or inferred it from an abstract or a secondary source. Do not guess hypotheses: write "not stated" where a paper is silent. Finish with a short list of the results that appear **not** to be in the literature yet, each with the paper that comes closest.
