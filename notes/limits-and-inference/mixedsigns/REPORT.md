# G2 • Mixed signs in the absolute Dobrushin region

## 1. Which steps are proved?

The [note](G2-mixed-signs.pdf) and [LaTeX source](G2-mixed-signs.tex) give the following proof status. Each “proved” refers to the argument supplied here. This is a new research argument for review. No external paper was opened or relied on for an unrecorded hypothesis.

| G1 step | Outcome for fixed finite k, uniformly on compact subsets of D |
|---|---|
| 1. Concentration | **Proved.** Heat-bath gap at least $(1-\alpha)/N$, Poincaré and the fixed-moment polynomial estimate needed here, including disconnected orbits. |
| 2. Edge count | **Proved.** A corrected observable gives $O(n^{-1})$ in Kolmogorov distance, Wasserstein distance and relative variance error, centred at the true mean. |
| 3. Covariance | **Proved.** Oscillation recursion, resolvent and the adjacent and disjoint orders, with separate signed limits. |
| 4. Mean edge probability | **Proved.** $\widetilde p-\rho=O(n^{-1})$, with its first correction. |
| 5. Moments | **Proved for Route B.** Lemmas 2–4 give the required product, fluctuation and generator bounds under the free law. |
| 6. Local limit | **Proved.** Two-step reversal gives $S(M)=O(n^{-2})$, hence maximal mass error $O(n^{-3/2})$ and central masses at least $c_K/n$. |
| 7. Conditional normal approximation | **Proved for Route B.** Lemma 5 and conditioning give the G1 centre, scale and $O_\varepsilon(n^{-1/2+\varepsilon})$ Wasserstein rate. |

The argument uses steps 1, 3, 4 and 5 before completing step 2. It establishes the estimates required by this route. It does not reconstruct the unspecified statements of FLSW Sections 2 and 4 or assert a modified log-Sobolev theorem.

## 2. Which [C] calculations needed correction?

* **Inverse diagonal.** The proposed $I+xA_1+yA_2$ misses the diagonal contribution of return walks. With $u,v_1,w$ as in A3, put $f(t)=(u-w)/N+(v_1-w)(t-4/n)/(n-2)$. The coefficients of $I,A_1,A_2$ are $w+f(2),f(1),f(0)$. The first exceeds one for any nonzero majorant row.
* **Signed derivative.** The valid comparison is $|\phi'|\le|\Phi'|/2\le\alpha$. The intermediate inequality $\phi'\le\Phi'/2$ can fail for negative $\Phi'$. The stability estimate $2q|D(p)|\le\alpha/2$ is correct.
* **Direction of influence.** A one-disagreement coupling sums a column. The symmetric majorant bounds rows and columns. With column oscillations the covariance formula uses the transpose as proposed.
* **Meaning of the bound.** A3 controls absolute values. It cannot predict a sign or give an asymptotic equality. We derive signed constants from the free wedge drift and edge variance.
* **Domain of reduction.** The fixed-count reduction requires $k\le3$ and cannot by itself justify a free-law estimate. The main proof allows disconnected graphs directly. For the mean of a move probability the density is the mean-field fixed point. Using $m/N$ instead costs $O_K(n^{-1})$ only within the stated window.

The finite copy factors 2 and 8, the Poincaré constant, the oscillation calculation, the sigmoid Taylor bound, product telescoping and the one-coordinate bound for $Q_\pm$ check out. We define the two-step probabilities explicitly and prove smoothing without a recalled inequality.

## 3. Did any exhaustive check fail?

**No mathematical failure was found.** All four vectors passed C1, C2 and C4 at 5, 6 and 7 vertices. C3 passed at 5 and 6. C5 reports the actual finite-size residuals. The largest C2 ratio was **0.985521469** (D3, seven vertices, an edge against itself), or **0.80118** excluding identical functions. The smallest measured gap was 0.054421 against 0.006667. The largest C4 total variation discrepancy was **$1.913\times10^{-15}$**.

An early seven-vertex C4 comparison tripped the tolerance when a sequential weighted bin sum accumulated roundoff. Summing each slice with a pairwise reduction and checking that the energy difference is constant on the slice resolved the discrepancy. “Exhaustive” means all states were included. Counts are integers, while probabilities and eigenpairs use floating point. The [full results](exact.csv) include eigensolver residuals and C5 errors.

## 4. What closes steps 5 and 7?

**Route B.** A reversible down-then-up heat-bath proposal exposes the free generator in the conditional drift. It permits arbitrary signs and avoids any unrecorded positivity hypothesis in a conditional Stein theorem. The simulation uses a different, Metropolis swap with the same invariant conditional law.

* The first-order field has both an adjacent-edge sum $R_e/n$ and a centred common-neighbour sum $B_e/n$. Both can be order $n^{-1/2}$. Dropping the second can spoil the required precision.
* For every square-free product on at least four active vertices, Lemma 3 proves an $O(n^{-2})$ expectation. Average off one root edge to obtain $G$ of $L^2$ norm $O(n^{-1})$. Pair both $X_f$ and $B_f/n$ against $G$ in the Dirichlet identity. When a repeated factor leaves a constant, fixing its two edges already costs $O(n^{-2})$. The resulting linear system contracts in maximum norm because $2|a_*|<1$.
* In the signed wedge drift, a fresh outside label gives four or more active vertices. A single collision costs $1/n$ and still leaves a nonconstant average unless it belongs to the retained adjacent term. This gives an $O_s(n)$ free generator error at every fixed moment order.
* For the swap write $U$ for the sum of centred wedges, $U_*=Nq(\tau-1)$ and $\lambda=2q/(N\tau)$. The conditional drift given the starting graph is $-\lambda(U-U_*)+O_s(n^{-1})$, its second moment is $2\lambda s_n^2+O_s(\sqrt n)$ and its third absolute moment is $O_s(n^{3/2})$. These norms are under the free law. A mass lower bound $c_K/n$ transfers them to the slice with an arbitrarily small power loss.

**Remaining gaps in the seven steps.** None identified in this route under the stated assumptions. The two places most deserving independent scrutiny are Lemma 3 and the collision bookkeeping in Lemma 4. Verification of the alternate FLSW proof route remains outside this result. The separate extension for Corollary 16 uses monotonicity only at an attractive limiting vector.

## 5. Do the simulation orders agree?

The covariance, mean, move variance and mixing measurements support bounded rescaled quantities. The disjoint slope is steeper than −2 over these sizes. The histogram distances are dominated by sampling error. The fixed-count wedge comparisons improve with size, with a persistent finite-size bias.

The table fits the **unscaled** quantities in D1–D4. Each size contributes the mean absolute value across the eight model-density settings. A least-squares fit of its logarithm against $\log n$ gives the slope. The bootstrap column propagates Monte Carlo uncertainty. The regression column uses the four-size residuals with two degrees of freedom. Neither accounts for systematic finite-size bias.

| Quantity | Slope | Bootstrap SE | Regression SE |
|---|---:|---:|---:|
| Adjacent covariance | −1.0019 | 0.0028 | 0.0040 |
| Disjoint covariance | −2.1448 | 0.0496 | 0.0446 |
| Marginal probability error | −0.9964 | 0.0118 | 0.0051 |
| Variance of $Q_+$ | −2.0138 | 0.0091 | 0.0077 |
| Variance of $Q_-$ | −2.0223 | 0.0082 | 0.0041 |
| Integrated time for M | 0.0105 | 0.0165 | 0.0235 |
| Integrated time for W | 0.0122 | 0.0165 | 0.0225 |
| Edge CDF error | 0.2074 | 0.0528 | 0.0785 |
| Largest edge mass error | −0.0436 | 0.0473 | 0.0520 |
| Fixed-count wedge Kolmogorov distance | −0.4770 | 0.0213 | 0.0198 |
| Fixed-count absolute standardized mean error | −0.4660 | 0.0259 | 0.0083 |
| Fixed-count absolute SD ratio error | −0.9529 | 0.0894 | 0.0427 |

The [fits](fits.csv) also separate D5. Its fixed-count wedge Kolmogorov slope is −0.482 ± 0.056. The theorem controls Wasserstein distance. A fitted Kolmogorov slope answers a different question. An upper bound alone need not be attained.

## 6. Does this contradict G1?

* **Lemma 15 holds.** Counting marked wedges in triples and collecting powers of $n$ gives its coefficients exactly.
* **Corollary 16 survives a proof gap.** For example at $\rho=1/2$, take $\beta_{P_3}=-1/4$ and $\beta_{P_3\sqcup K_2}=-1$, with the other shape coefficients zero. The limiting reduced wedge coefficient is −1/2. All three induced connected triple coefficients are positive for finite $n$. Deleting them changes relative probabilities, and the quoted attractive theorem does not apply directly. Proposition 6 supplies a separate coupling proof for vanishing perturbations of a strictly stable, unique attractive limit. Also, convergence of $m/N$ alone need not have the $1/n$ rate of the central window.
* **Conjecture 12 is supported by the proof in G2**, including the degree statistic, estimator, test and overlap on the edge-count line. A relative $o(1)$ error in the null SD alone does not justify a growing test shift. The exact null moments give relative $O(n^{-1})$. The information $n i$ is the leading Gaussian information. For literal finite-sample equality there is a counterexample at $n=4,m=3$ in the note.
* **Conjecture 13 remains open.** The proof needs control of an unconstrained free law and a local mass lower bound. It does not deduce either from the variational and one-vertex hypotheses of that conjecture. No counterexample was found.

## Design and exhaustive results

Negative coefficients are attractive. Here $\rho$ is the Erdős–Rényi $p$ at the mean-field fixed point. On each slice the predictions use the actual $p=m/N$ and $q=p(1-p)$. We set $\beta_{K_2}=-\log(\rho/(1-\rho))-2\sum_{O\ne K_2}\beta_O e(O)\rho^{e(O)-1}/|\mathrm{Aut}\,O|$. For the simulation designs the fixed point is unique. In D5 the mean-field map is decreasing. In the first four designs contraction suffices.

| Vector | P3 | K3 | K13 | P4 | P3+K2 | 2K2 | 3K2 | G1 sum $4\alpha$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| D1 | −0.6 | 0.5 | 0 | 0 | 0 | 0 | 0 | 2.2 |
| D2 | 0.8 | 0 | −0.5 | 0.1 | 0 | 0 | 0 | 3.2 |
| D3 | −0.8 | 0 | 0 | 0 | 0 | 2 | −4 | 3.6 |
| D4 | 1.6 | 0 | 0 | 0 | 0 | 0 | 0 | 3.2 |
| D5 | −1 | 0 | 0 | 0 | 0 | 8 | 0 | 6.0 |
| CX | 0.19 | −0.22 | 0.16 | −0.11 | 0.26 | −0.8 | 1.1 | 3.255 |

CX is an extra exhaustive design. For each of 1,024, 32,768 and 2,097,152 states per vector, `exact.py` counts orbit subsets by degree patterns and a subset sum transform, independently of the sampler's counting identities. C1 maximizes over all backgrounds for each ordered pair at 5 and 6. At 7, vertex relabelling reduces the entire matrix to two exhaustive suprema and the zero diagonal. D1 has exactly zero disjoint influence by its support. Last-bit fluctuations in the numerical energy differences are roundoff.

C2 includes every labelled edge, wedge, triangle and the full wedge count, giving 51, 96 and 162 functions at the three sizes. Joint moments come from sums over supersets of unions. C3 diagonalizes the reversible symmetric conjugate, dense at five vertices and sparse at six. The largest second-eigenpair residual was $1.64\times10^{-12}$. C4 compares all $m=0,\ldots,N$ in each design. The maximum within-slice spread of the energy difference was $7.11\times10^{-15}$.

| n | Vector | ρ | Adjacent / finite bound | Disjoint / finite bound | Worst C2 | Gap / lower bound |
|---:|---|---:|---:|---:|---:|---:|
| 5 | D1 | 0.3 | 0.025446 / 0.055000 | 0.000000 / 0.000000 | 0.787662 | 0.089030 / 0.045000 |
| 5 | D2 | 0.5 | 0.043454 / 0.054000 | 0.004000 / 0.004000 | 0.973553 | 0.093045 / 0.020000 |
| 5 | D3 | 0.5 | 0.039972 / 0.040000 | 0.019996 / 0.020000 | 0.984167 | 0.082192 / 0.010000 |
| 5 | CX | 0.3 | 0.010825 / 0.028620 | 0.010261 / 0.014480 | 0.832660 | 0.098261 / 0.018625 |
| 6 | D1 | 0.3 | 0.021690 / 0.045833 | 0.000000 / 0.000000 | 0.795531 | 0.058497 / 0.030000 |
| 6 | D2 | 0.5 | 0.037141 / 0.047917 | 0.002778 / 0.002778 | 0.977788 | 0.062841 / 0.013333 |
| 6 | D3 | 0.5 | 0.033320 / 0.033333 | 0.013888 / 0.014660 | 0.984712 | 0.054421 / 0.006667 |
| 6 | CX | 0.3 | 0.010007 / 0.025903 | 0.007138 / 0.011231 | 0.833835 | 0.065778 / 0.012417 |
| 7 | D1 | 0.3 | 0.018877 / 0.039286 | 0.000000 / 0.000000 | 0.801335 | — |
| 7 | D2 | 0.5 | 0.032395 / 0.042857 | 0.002041 / 0.002041 | 0.980625 | — |
| 7 | D3 | 0.5 | 0.028564 / 0.028571 | 0.010204 / 0.011454 | 0.985521 | — |
| 7 | CX | 0.3 | 0.009250 / 0.023535 | 0.005253 / 0.008944 | 0.834785 | — |

C5 at $n=7$ illustrates why the size of the $1/n$ correction matters. The last three columns are the scaled residuals in the field approximation, the self-consistency equation, and the density approximation. D2 even has opposite field signs at this size.

| Vector | $E\Delta_e H$ | $-2\Phi(\widetilde p)$ | $\widetilde p$ | $\phi(\widetilde p)$ | $n(E\Delta_e H+2\Phi(\widetilde p))$ | $n(\widetilde p-\phi(\widetilde p))$ | $n(\widetilde p-\rho)$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| D1 | 0.95201 | 0.86648 | 0.27894 | 0.29599 | 0.59874 | −0.11936 | −0.14745 |
| D2 | −0.15707 | 0.05424 | 0.53896 | 0.48644 | −1.47918 | 0.36759 | 0.27270 |
| D3 | 0.06337 | 0.01713 | 0.48431 | 0.49572 | 0.32368 | −0.07984 | −0.10982 |
| CX | 0.85982 | 0.84714 | 0.29744 | 0.30003 | 0.08880 | −0.01819 | −0.01795 |

## Simulations and precision

We ran all 40 requested cells at $n=25,50,100,200$ for both densities. The optional 400 was omitted because the expensive three-edge designs already need an extra vertex scan per update, and the histogram comparison needs more draws per bin even at 200. [simulation.csv](simulation.csv) gives every estimate, target, Monte Carlo SE and diagnostic.

* **Free law.** `random_scan.cpp` uses the graph, random generator and insertion counts of `../gaussian/kernels.cpp`. A sweep makes $N$ uniform coordinate choices with replacement. Each update uses the full conditional probability, including changes to the disconnected counts. We started at the empty and complete graphs, discarded 64 sweeps and recorded $M,W$ every sweep. Every fourth saved sweep includes both exact move probabilities averaged over the $N$ coordinates.
* **Fixed count.** We reduced the coefficients at $m=\operatorname{round}(N\rho)$ with ties to even. The existing Kawasaki sampler started from the first $m$ lexicographic edges and from a uniform $m$-subset. Each chain discarded $24N$ proposals and saved one draw every $\lfloor N/3\rfloor$ proposals. Mean acceptance across chains ranged from 0.894 to 0.989. D3 and D5 both have just a limiting attractive wedge interaction after reduction. For D5, $\beta'_{P_3}=-1-8/n$. Only its conditional comparisons are covered here.
* **Precision.** The two chains per law each saved 8,192, 6,144, 4,096 and 2,048 draws at successive sizes. Split R-hat on free $M,W,Q_+,Q_-$ and fixed $W$ never exceeded 1.00256. All cells were retained. SEs use 256 resamples of 32 contiguous blocks pooled from both chains, each block lying inside one chain. For each size we averaged over independently simulated cells and refitted the slopes on the bootstrap replicates. The block bootstrap describes variability, with possible bias for maxima and absolute values near zero.
* **Mixing.** The integrated time estimate adds twice the sum of within-block autocorrelations through lag ten to one. Observed ranges in sweeps were 1.24–3.29 for $M$ and 1.23–3.28 for $W$. In D the nonconstant eigenvalues of a sweep are between zero and $\exp(-(1-\alpha))$ by step 1 and positivity of the heat-bath operator. Summing this geometric bound gives an integrated time at most $1+2/(\exp(1-\alpha)-1)$. The truncated estimate and split R-hat can miss longer modes.

### Signed predictions at n = 200

Each entry gives **estimate ± bootstrap SE / limiting prediction**. The first two columns of estimates use $E W$ and $E[\binom M2-W]$ divided by the corresponding complete-graph counts, subtracting $\widetilde p^2$. The computation cancels the linear part before averaging and uses the equivalent variance-of-$M$ identity for the disjoint column. The finite A3 envelopes are in `adj_bound` and `dis_bound`. The signed limits in G2 use the drift and variance identities. D5 values in this table are extrapolations.

| Vector | ρ | $n$ × adjacent covariance | $n^2$ × disjoint covariance | $n(\widetilde p-\rho)$ |
|---|---:|---:|---:|---:|
| D1 | 0.3 | 0.0215 ± 0.0004 / 0.0219 | -0.0151 ± 0.0131 / 0.0102 | -0.1626 ± 0.0168 / -0.1605 |
| D1 | 0.5 | 0.0236 ± 0.0005 / 0.0240 | 0.0058 ± 0.0139 / 0.0102 | -0.2864 ± 0.0211 / -0.2915 |
| D2 | 0.3 | -0.0270 ± 0.0003 / -0.0272 | 0.0029 ± 0.0106 / 0.0094 | 0.1362 ± 0.0127 / 0.1440 |
| D2 | 0.5 | -0.0351 ± 0.0003 / -0.0349 | 0.0136 ± 0.0093 / 0.0102 | 0.2262 ± 0.0142 / 0.2481 |
| D3 | 0.3 | 0.0422 ± 0.0004 / 0.0424 | -0.0468 ± 0.0102 / -0.0717 | -0.0333 ± 0.0166 / -0.0066 |
| D3 | 0.5 | 0.0613 ± 0.0008 / 0.0625 | -0.0699 ± 0.0177 / -0.0603 | -0.2742 ± 0.0214 / -0.2931 |
| D4 | 0.3 | -0.0535 ± 0.0002 / -0.0528 | 0.0432 ± 0.0058 / 0.0425 | 0.2586 ± 0.0083 / 0.2614 |
| D4 | 0.5 | -0.0713 ± 0.0003 / -0.0714 | 0.0686 ± 0.0070 / 0.0635 | 0.4433 ± 0.0093 / 0.4444 |
| D5 | 0.3 | 0.0574 ± 0.0006 / 0.0558 | -0.3702 ± 0.0062 / -0.3475 | 0.7452 ± 0.0103 / 0.7256 |
| D5 | 0.5 | 0.0847 ± 0.0006 / 0.0833 | -0.4941 ± 0.0075 / -0.5000 | 1.3414 ± 0.0121 / 1.3333 |

All 32 in-region adjacent estimates have the predicted sign. For disjoint pairs, D1 at $\rho=0.3$ has the opposite estimated sign at 25 and 200. At 200 the SE is larger than the predicted signal. D3 at 0.3 is about 2.4 SEs from its disjoint limit. The largest absolute point estimate divided by its finite A3 bound over D1–D4 was 0.786 for adjacent pairs and 0.101 for disjoint pairs. Finite corrections and sampling error both matter.

The mean absolute differences between scaled move variances and their leading constants over D1–D4 at 200 were 0.00383 for increases and 0.00522 for decreases. For example D4 at 0.5 gave 0.2386 ± 0.0101 and 0.2363 ± 0.0100, with common prediction 0.2250. The columns `mean_abs`, `qplus` and `qminus` already include their powers of $n$.

[Covariances](covariance.png) · [Absolute marginal error](mean.png) · [Move variances](moves.png) · [Autocorrelation](mixing.png)

### Limitations of the edge histograms

The fitted comparison rounds a normal with the sample mean and variance to integers. We evaluate its CDF at the cell boundaries, including the first omitted cell on each side for the largest mass difference. For each cell, 128 independent rounded-normal samples of the same length and fitted parameters were generated, refitting both moments every time. These controls illustrate noise from histogram fitting without chain dependence. They do not estimate the bias of a correlated sample.

| n | Edge CDF error | Independent control | Edge mass error | Independent control | Fixed-count wedge KS |
|---:|---:|---:|---:|---:|---:|
| 25 | 0.004986 | 0.004045 | 0.003752 | 0.003323 | 0.15178 |
| 50 | 0.004749 | 0.004956 | 0.003137 | 0.003073 | 0.10295 |
| 100 | 0.005669 | 0.006341 | 0.003276 | 0.002979 | 0.07639 |
| 200 | 0.007590 | 0.009332 | 0.003344 | 0.003335 | 0.05569 |

These are D1–D4 means. With $T$ independent draws and central masses of order $1/n$, the SD of even a single empirical mass is of order $1/\sqrt{nT}$. Resolving $n^{-3/2}$ at one central cell already requires $T$ well above $n^2$. At 200 we have 4,096 draws against $n^2=40,000$. The maximum over cells and serial dependence make inference harder. The positive CDF slope and nearly flat local slope cannot be interpreted as population rates.

[Edge CDF and local distances](local.png)

### Wedges at fixed M, n = 200

Each mean and SD entry gives **estimate ± bootstrap SE / G1 target**. The KS statistic compares $(W-m_n)/s_n$ with the standard normal, using both sides of each CDF jump. It uses no refitting.

| Vector | ρ | Mean | SD | KS ± SE |
|---|---:|---:|---:|---:|
| D1 | 0.3 | 355002.42 ± 6.41 / 355054.13 | 449.42 ± 5.66 / 462.67 | 0.0643 ± 0.0067 |
| D1 | 0.5 | 985443.87 ± 7.78 / 985527.05 | 537.46 ± 6.49 / 546.57 | 0.0755 ± 0.0074 |
| D2 | 0.3 | 354047.81 ± 6.30 / 354075.76 | 360.70 ± 3.60 / 364.59 | 0.0485 ± 0.0089 |
| D2 | 0.5 | 984320.15 ± 7.76 / 984354.57 | 418.35 ± 4.26 / 429.03 | 0.0484 ± 0.0081 |
| D3 | 0.3 | 355402.49 ± 7.64 / 355461.84 | 494.93 ± 5.69 / 503.54 | 0.0665 ± 0.0078 |
| D3 | 0.5 | 986203.71 ± 9.13 / 986293.75 | 610.67 ± 6.90 / 623.44 | 0.0716 ± 0.0069 |
| D4 | 0.3 | 353552.19 ± 6.34 / 353566.99 | 314.21 ± 3.30 / 313.58 | 0.0319 ± 0.0086 |
| D4 | 0.5 | 983617.68 ± 5.83 / 983628.57 | 357.39 ± 3.69 / 356.25 | 0.0388 ± 0.0072 |
| D5 | 0.3 | 355697.24 ± 9.54 / 355728.87 | 521.93 ± 5.41 / 530.31 | 0.0394 ± 0.0073 |
| D5 | 0.5 | 986662.92 ± 13.14 / 986708.33 | 665.65 ± 7.28 / 665.00 | 0.0480 ± 0.0084 |

Over D1–D4 the average signed mean error in units of $s_n$ changed from −0.251 to −0.095 and the average SD ratio from 0.890 to 0.986. The standardized bias shrinks, but at 200 several means still differ by many Monte Carlo SEs from the asymptotic centre. The theorem allows such finite-size deviations. The disconnected D3 and D5 settings show no persistent failure of the conditional scaling in these data.

[Fixed-count comparisons](fixed.png)

## Reproduction and scope

From the repository root run

```sh
cd notes/limits-and-inference/mixedsigns
python3 -B run.py
```

This builds the C++17 library in `.work/`, runs the seven tests, enumerates C before starting D, simulates two cells concurrently, and writes the CSVs, six PNGs and elapsed seconds. The scripts use the existing `gaussian/` sampler and its parent imports. The tested environment had Python 3.14.4, NumPy 2.3.5, SciPy 1.16.3, Pillow 12.1.1, DejaVu Sans fonts and g++ 15.2.0. The local option `--resume` reuses all 40 cached traces and requires `exact.csv`. It is intended for postprocessing an unchanged design. The patch excludes the cache.

Cell index $j$ starts at zero in increasing size, then D1–D5, then densities 0.3 and 0.5. Chain $c=0,1$ uses seed $93742100+100j+10c$, with offsets 1 and 2 for the random fixed-count start and the swaps. Bootstrap and histogram control seeds are $180299+j$ and $9542355+j$. The sparse eigensolve starts from seed 576.

The original exhaustive run took 47.8 s, the chains took 940.1 s, and the final cached rebuild including compilation, tests, analysis and figures took 45.3 s. Together these stages took about **17 min 13 s**. They were timed separately. The continuation reused the completed chains, reproduced all original simulation columns, and independently reran the exhaustive calculation in 42.0 s with identical CSV bytes. Run times vary with machine load.

To rebuild the note from this directory run `pdflatex -no-shell-escape -halt-on-error G2-mixed-signs.tex` twice. Inputs are the supplied prompt and repository notes. The labels [R], [P], [M] and [C] carry the provenance in that prompt. The mathematical verification remains an analytical argument for review. The computations check examples and sampler identities.
