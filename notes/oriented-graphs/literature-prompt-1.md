# Literature exploration: random oriented graphs, tournaments, ordered set partitions and the permutohedron face lattice

You are helping a mathematician (probability and combinatorics) map the existing literature before starting a project. **Accuracy matters more than coverage.**

## Rules for your answer

1. **Cite only works you can verify.** For each one, give authors, title, journal or book, volume (issue), pages, year, DOI and arXiv number where they exist.
2. **Point to the exact place.** For each claim, give the theorem, proposition or section of the paper that supports it.
3. **Separate what you checked from what you recall.** Mark each reference [READ] if you checked the statement in the paper itself, [ABSTRACT] if you saw only the abstract, and [MEMORY] if you recall it without checking. Never invent a reference, a theorem number or a DOI. If unsure, say so or leave it out.
4. **Say if you cannot browse.** If you have no live web access, say so at the top, and mark every reference [MEMORY].
5. **Grade each question.** Answer it as (a) known, with references, (b) partly known, saying what is missing, or (c) nothing found, listing the searches you ran (arXiv, MathSciNet or zbMATH, Google Scholar, keywords).
6. **End with two lists:**
   - the 15 most relevant references, with full data;
   - any open problems stated explicitly in the literature, quoted with their source.

## Setting

- **Graphs.** Let $[n]=\{1,\dots,n\}$ and $N=\binom n2$. A simple graph is $y\in\{0,1\}^N$. An oriented graph is $x\in\{-1,0,+1\}^N$: at most one arc per pair and no loops. A tournament is $x\in\{-1,+1\}^N$.
- **Background (well known, for orientation only):**
  - The connected components of a graph give a set partition of $[n]$. Set partitions are the flats of the cycle matroid of $K_n$, and the exponential formula reads $G=\exp(C)$.
  - A tournament splits uniquely into an ordered sequence of strong components, which gives $T(z)=1/(1-S(z))$.
  - Ordered set partitions are the faces of the permutohedron, equivalently the covectors of the oriented matroid of $K_n$, the braid arrangement.
  - The reflexive–transitive closure of an arc set is a preorder. Total preorders are exactly the ordered set partitions.
- **The models of interest.** These are probability laws $P(x)\propto\exp(-f(x))$ on tournaments or oriented graphs, where $f$ has an interaction (Möbius, or Fourier–Walsh) expansion over arc subsets of size at most $k$. The laws are invariant under relabelling the vertices, so the parameters are indexed by the oriented graphs with at most $k$ arcs and no isolated vertices. Examples are counts of out-stars, in-stars, directed 2-paths, cyclic and transitive triangles. The scaling of interest is dense, as in Chatterjee–Diaconis for graphs: coefficient of a pattern with $v$ vertices of order $n^{2-v}$.

## Questions

**Q1. Exponential models on tournaments and oriented graphs.** We want models with subgraph-count statistics in the dense regime. Have the following been studied?
- variational principles and large deviations for random tournaments, including tournament limits or kernels $W(u,v)+W(v,u)=1$;
- phase transitions and degeneracy;
- normal approximation for pattern counts.

Compare with directed network models (Holland–Leinhardt $p_1$, $p^*$ for digraphs), but our focus is oriented graphs and tournaments, which have no reciprocated arcs.

**Q2. Interaction expansions.** Has anyone studied Möbius, Fourier–Walsh or cluster expansions of laws on $\{-1,+1\}^N$ (tournaments) or on $\{-1,0,1\}^N$ (oriented graphs) with interactions of bounded order? We also want the classification of parameters under the action of $S_n$ on pairs, and spin models whose spins are the orientations of pairs.

**Q3. Scores and cyclic triangles.** We are interested in the Kendall–Babington Smith identity: the number of cyclic triangles equals $\binom n3-\sum_i\binom{s_i}{2}$, where $s_i$ are the scores. What limit theorems are known for the score variance and the cyclic-triangle count in these cases?
- uniform random tournaments;
- non-uniform models (Bradley–Terry, models weighted by the number of cyclic triangles);
- random oriented graphs conditioned on the number of arcs.

**Q4. Strong components and random ordered partitions.** What is known about the strong components of random tournaments, of random digraphs $D(n,p)$ and of random oriented graphs? Which product-form (Gibbs) laws on ordered set partitions or compositions are studied (for example regenerative composition structures), and are they linked to strong decompositions?

**Q5. Emergence of an order.** Look for models on tournaments that interpolate between the uniform tournament and transitive tournaments (linear orders):
- the Mallows model;
- tournaments with a hidden ranking, noisy sorting, feedback arc sets, Kemeny ranking;
- exponential models that reward transitive triangles.

Is there a known phase transition in which a ranking emerges spontaneously, and a mean-field or variational description of it?

**Q6. Probability on the permutohedron face lattice.** What exists on random walks and measures on ordered set partitions or faces of the braid arrangement (Tits product, left-regular bands, hyperplane-arrangement walks)? What is the Möbius function of this face lattice? Is any of this connected to random oriented graphs or tournaments?

**Q7. Closure operators on arc sets.** What is known about the lattice of preorders (quasi-orders) on $[n]$: its Möbius function, rank, and the up-set of total preorders (weak orders)? Is there any matroid-like structure on directed graphs that maps them to ordered partitions (oriented matroids, greedoids, antimatroids, convex geometries of acyclic orientations)?

**Q8. Quasirandomness and limits.** What is known on quasirandom tournaments and oriented graphs, tournament limits, flag-algebra results and inducibility for oriented patterns?

**Q9. Inference from one observed tournament or oriented network.** We want consistency of maximum or pseudo-likelihood estimators, and tests of transitivity or consistency in paired comparisons.

## Starting points (verify them, and go beyond them)

- J. W. Moon, *Topics on Tournaments* (1968).
- M. G. Kendall and B. Babington Smith, "On the method of paired comparisons", Biometrika (1940).
- F. R. K. Chung and R. L. Graham, quasi-random tournaments, J. Graph Theory (1991).
- R. M. Karp, the transitive closure of a random digraph, Random Structures & Algorithms (1990).
- K. S. Brown and P. Diaconis, "Random walks and hyperplane arrangements", Ann. Probab. (1998).
- P. Bidigare, P. Hanlon and D. Rockmore, Duke Math. J. (1999).
- P. W. Holland and S. Leinhardt, JASA (1981).
- S. Chatterjee and P. Diaconis, "Estimating and understanding exponential random graph models", Ann. Statist. (2013).
- C. L. Mallows, Biometrika (1957).
- A. Gnedin and J. Pitman, regenerative composition structures, Ann. Probab. (2005).
