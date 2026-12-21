# Conditional degree variance and the edge-count line

**The simulations support C1, the corrected C2 variance and the four C3 coefficients.** C4 is consistent with persistent partial overlap of the two edge-count laws. All 96 settings passed the mixing screen. The C4 estimates concern the marginal law of $M$.

**Total measured runtime was 943.27 seconds (15 min 43 s)** on two workers. Sampling took 901.57 seconds. Compilation, tests, constant checks and producing the results from saved traces took 41.70 seconds.

## C1. Degree variance at fixed edge count

Let $N=\binom n2$, $\rho=M/N$, $q=\rho(1-\rho)$, $W=\sum_i\binom{d_i}{2}$ and $\tau=(1+\beta_w q)^{-1}$. Following [I3](../I3_k2_simulation.py), I used

$$
s^2=\frac{2(W+M)-4M^2/n}{n-1},\qquad R=\frac{s^2}{nq},\qquad Y=\sqrt n(R-\tau).
$$

The [per-setting results](k2.csv) also give the mean ratio with divisor $n$ as in I5. The table averages cell statistics equally over $\rho\in\{0.3,0.5\}$ and $\beta_w\in\{-2,-1,0,1,2\}$ at each size. The ratio error is the absolute difference between the cell mean of $R$ and $\tau$. For each cell the target for $Y$ is $N(0,2\tau^2)$. Variance errors are absolute relative errors. KS is the two-sided empirical Kolmogorov–Smirnov distance to the specified normal CDF with no fitted parameters.

| n | Mean absolute ratio error | Mean Y | Worst KS | Mean variance / target | Mean relative variance error | Mean KS |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 100 | 0.0400 | -0.4001 | 0.2260 | 0.9317 | 0.0683 | 0.1028 |
| 200 | 0.0214 | -0.3019 | 0.1834 | 0.9637 | 0.0439 | 0.0809 |
| 400 | 0.0095 | -0.1903 | 0.1058 | 0.9593 | 0.0419 | 0.0549 |
| 800 | 0.0056 | -0.1572 | 0.0994 | 0.9837 | 0.0218 | 0.0476 |

**C1 is supported, with appreciable finite-size bias under strong attraction.** From 100 to 800 vertices, the fitted powers of $n$ are $-0.97$ for absolute mean ratio error, $-0.47$ for absolute mean of $Y$, $-0.50$ for relative variance error and $-0.39$ for KS. At $n=800$, $\rho=0.5$, $\beta_w=-2$, the mean ratio is 1.9786 against 2. The scaled mean is still $-0.605$ and the variance is 7.57 against 8. This cell illustrates how a small bias in $R$ can remain visible in the CLT.

## C2. Conditional wedge test

**The corrected $N(\Delta_n,\tau^2)$ approximation fits fixed alternatives better.** Write $\Delta_n=(\tau-1)\sqrt{n/2}$. Here $Z_W=(W-E_0W)/\operatorname{sd}_0(W)$ uses the uniform $G(n,M)$ null. The table shows $n=800$ and $\rho=0.5$. The last three rows use $\beta_w=-c/\sqrt n$. Each KS column uses the same prescribed mean.

| β or c | Mean Z | Δ | Var(Z) | τ² | KS, SD 1 | KS, SD τ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| β = -2 | 19.6838 | 20.0000 | 3.8099 | 4.0000 | 0.2099 | 0.0770 |
| β = -1 | 6.6132 | 6.6667 | 1.8187 | 1.7778 | 0.0958 | 0.0324 |
| β = 0 | -0.0138 | 0.0000 | 0.9916 | 1.0000 | 0.0292 | 0.0292 |
| β = 1 | -3.9710 | -4.0000 | 0.6123 | 0.6400 | 0.0703 | 0.0168 |
| β = 2 | -6.6838 | -6.6667 | 0.4480 | 0.4444 | 0.1053 | 0.0201 |
| c = 4 | 0.7457 | 0.7330 | 1.1501 | 1.0746 | 0.0231 | 0.0164 |
| c = 8 | 1.5421 | 1.5218 | 1.1286 | 1.1580 | 0.0258 | 0.0136 |
| c = 16 | 3.2590 | 3.2943 | 1.4325 | 1.3566 | 0.0587 | 0.0351 |

The corrected scale lowers KS in **32 of 32** nonzero fixed cells and **23 of 24** local cells. At $n=800$, the mean KS across the eight nonzero fixed cells falls from 0.109 to 0.034 when switching from SD 1 to SD $\tau$. Including the null cells, the fitted exponents are $-0.09$ and $-0.28$, respectively. The mean absolute shift error scales as $n^{-0.43}$. The mean absolute variance error against 1 stays large (0.705 to 0.796). Relative to $\tau^2$ the mean absolute relative error drops from 0.048 to 0.019, with fitted exponent $-0.42$.

For local alternatives the corresponding KS exponents are $-0.56$ and $-0.51$, and the absolute shift error scales as $n^{-0.93}$. Both scales converge to the same limit. At $n=800$ and $\rho=0.5$, the one-sided 5% normal-threshold rejection rates for $c=4,8,16$ were 0.198, 0.463 and 0.914. The respective limiting powers are 0.174, 0.409 and 0.882. [k2.csv](k2.csv) gives both finite-size normal power predictions and each observed rejection rate.

The scale change follows directly from $W=(n-1)s^2/2+2M^2/n-M$. At fixed $M$, the C1 variance prediction implies a leading variance of $n^3q^2\tau^2/2$ for $W$, while the null has leading variance $n^3q^2/2$. For fixed $c$, $\tau\to1$ and $\Delta_n\to cq/\sqrt2$, preserving the local detection boundary in [I4](../I4-testing.tex).

For the exact null put $L=N(n-2)$, $J=N(2n-4)(2n-5)$ and $p_j=\binom Mj/\binom Nj$. There are $L$ identical ordered wedge pairs and $J$ pairs sharing exactly one edge. The others have four distinct edges. I standardized $Z_W$ with $E_0W=Lp_2$ and $\operatorname{Var}_0W=Lp_2+Jp_3+(L^2-L-J)p_4-(Lp_2)^2$.

The QQ plots show $Y/(\sqrt2\tau)$ and $Z_W-\Delta_n$ against standard normal quantiles. The orange series should have slope $\tau$ under the correction. See fixed coefficients at [ρ = 0.3](qq_fixed_30.png) and [ρ = 0.5](qq_fixed_50.png), and local alternatives at [ρ = 0.3](qq_local_30.png) and [ρ = 0.5](qq_local_50.png).

![Mean errors on logarithmic axes](errors.png)

## C3. Single order-three coefficients

At $\rho=0.5$ each row activates only the indicated coefficient. The prediction is $(1+2qD)^{-1}$ with $2D=\beta_{P_3}+\rho\beta_{K_3}+\rho\beta_{K_{1,3}}+2\rho\beta_{P_4}+(\rho/2)\beta_{P_3+K_2}$. All denominators are positive as required by [L4](../L4-repulsive.tex). The [full results](k3.csv) include Monte Carlo standard errors (MCSEs) at each size.

| Orbit | β | Limit | n = 100 | n = 200 | n = 400 | MCSE at 400 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| K3 | -2 | 1.3333 | 1.2777 | 1.3136 | 1.3227 | 0.0034 |
| K3 | 2 | 0.8000 | 0.7856 | 0.7965 | 0.7968 | 0.0017 |
| K13 | -2 | 1.3333 | 1.2724 | 1.3024 | 1.3176 | 0.0035 |
| K13 | 2 | 0.8000 | 0.7940 | 0.7934 | 0.7987 | 0.0016 |
| P4 | -2 | 2.0000 | 1.7668 | 1.8940 | 1.9405 | 0.0058 |
| P4 | 2 | 0.6667 | 0.6688 | 0.6666 | 0.6676 | 0.0015 |
| P3+K2 | -2 | 1.1429 | 1.0992 | 1.1154 | 1.1316 | 0.0026 |
| P3+K2 | 2 | 0.8889 | 0.8907 | 0.8935 | 0.8884 | 0.0018 |

**No coefficient shows a persistent disagreement in direction or magnitude.** The mean absolute error in $R$ drops from 0.0522 to 0.0129, with fitted exponent $-1.01$. The largest discrepancy is attractive $P_4$. Its gap below 2 shrinks from 0.2332 to 0.1060 to 0.0595. This last gap still exceeds ten MCSEs. All four attractive cases lie below their limits by more than three MCSEs at 400, so equating the limit with a finite-size expectation would be inaccurate.

## C4. Edge counts along the stationarity line

In $(\beta_1,\beta_w,\beta_m)$ order the [I3 settings](../I3_k2_simulation.py) are $A=(0.5,-1,0)$ and $B=(0.5+\rho^*,-1,-2)$. Both give $\beta_1+\beta_m\rho^*/2=0.5$ with $\rho^*=0.7184887036$. Means and standard deviations refer to $X=n(M/N-\rho^*)$. The gap is the mean of A minus the mean of B, divided by $\sqrt{(s_A^2+s_B^2)/2}$.

| n | Mean A | Mean B | SD A | SD B | Gap / pooled SD | TV ± bootstrap SE | TV at widths 0.125 / 0.5 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 60 | -1.0230 | -3.5491 | 0.8312 | 1.1221 | 2.5583 | 0.8109 ± 0.0087 | 0.8109 / 0.7998 |
| 120 | -1.0148 | -3.5365 | 0.8267 | 1.0720 | 2.6344 | 0.8118 ± 0.0098 | 0.8118 / 0.8044 |
| 240 | -1.0084 | -3.4069 | 0.8401 | 1.0647 | 2.5010 | 0.7956 ± 0.0107 | 0.7956 / 0.7806 |
| 480 | -1.0146 | -3.4049 | 0.8276 | 1.0254 | 2.5653 | 0.8014 ± 0.0088 | 0.8014 / 0.7959 |

**The estimates support an interior TV limit for this pair.** TV stays between 0.796 and 0.812, and the standardized gap between 2.50 and 2.64. At 480 vertices, roughly 20% of the histogram mass overlaps. These four sizes cannot establish convergence. The comparison concerns edge counts only. The full graph laws can also differ through the $-\beta_m/n^2$ term in the conditional wedge coefficient.

Each size uses common width-0.25 bins in $X$ with a boundary at zero and the entire observed range. TV is half the sum of absolute bin-probability differences. I resampled 32-draw blocks within each chain and model independently for 2,000 bootstrap replicates. The reported SE measures simulation uncertainty. Binning may hide variation within a bin, and empirical absolute differences can introduce upward bias. The last column checks the bin-width choice. See the [underlying probabilities](histograms.csv) and [results using both individual SDs](edge_count.csv).

![Edge-count laws on a common scale](edge_count.png)

## Mixing and error fits

**All 96 settings passed.** Two chains per setting gave maximum R-hat 1.0066 for both degree variance and wedges, and 1.0051 for free edge counts. The minimum effective sample size estimate was 416.8. No settings were discarded.

[Diagnostics for every setting](mixing.csv) include seeds, burn-in, spacing, acceptance or flip rates, and the larger of rank-normalized and folded split R-hat. I required R-hat at most 1.01 and batch-means effective sample size at least 100 for $s^2$ and $W$, also $M$ for the unconditional runs. At fixed $M$, $W$ and $s^2$ are affinely related. These diagnostics cannot rule out every slow mode. Mean MCSEs use non-overlapping batches of 32 observations per chain. Variance MCSEs apply the same procedure to squared deviations. KS distances are descriptive because the samples are correlated.

[Error fits](errors.csv) use unweighted least squares of log error on log $n$ for each parameter sequence and for the mean of cell errors at each size. A negative exponent indicates decreasing error. With three or four sizes and sampling noise these describe trends over this grid only.

## Literature constants

Both dictionaries give the proposed constants. Here $p=\rho$, $q=p(1-p)$, $N=\binom n2$ and $W=N_{P_3}$. I use the supplied formulas and the sign convention $P(S)\propto\exp(-f(S))$. SymPy was unavailable offline. After clearing denominators, [constants.py](constants.py) also verifies the following hand calculation using exact rational interpolation. That script runs the SymPy identities and limits when SymPy is installed.

**Conditional two-star count.** In [Fang, Liu, Su and Wang, Theorem 1.1, equations (1.1), (1.6) and (1.7)](https://arxiv.org/pdf/2506.15159#page=3), an injective homomorphism labels one edge-subset copy in $|\mathrm{Aut}(O)|$ ways. Extra edges between image vertices are allowed. Thus $n^2 a_O t(O,G)=a_O |\mathrm{Aut}(O)| n^{2-v(O)} N_O$ and $a_O=-\beta_O/|\mathrm{Aut}(O)|$ exactly, including for disconnected orbits. The statistic $V$ counts each wedge once.

Their complement probability is $1-p$. In their sums, $S_0=\sum_O a_O s_O p^{e_O-1}=-pD(p)$ and $S_1=pS_0$. Consequently the denominator is $1-2(1-p)S_0=1+2qD$. For a single wedge coefficient $a=-\beta_w/2$, $s=1$, $e=2$, so $S_0=-\beta_w p/2$ and the denominator is $1+\beta_w q$. Their squared normalizing scale is

$$
\sigma_V^2 = Nn p^2(1-p)^2\tau^2
= (1-1/n)\frac{n^3q^2}{2(1+\beta_w q)^2}.
$$

This matches the proposed leading conditional variance. For the center, (1.6) gives $\mu_V=N(n-2)p^2 + Nq(\tau-1)$. Substituting it for $W$ in the I3 sample variance gives $s^2/(nq)=\tau$. These are the theorem’s CLT center and scale. The exact finite-sample null moments above include lower-order corrections. The theorem assumes positive interaction coefficients in the exponent for all included higher orbits and a compact subcritical parameter region with the edge field calibrated to the conditioned density. Our attractive signs correspond to positive interactions. The algebra alone does not extend the theorem to repulsion or critical points.

**Unconditional degree variance.** In [Mukherjee and Xu, equations (1.1)–(1.2) and Theorem 1.2](https://arxiv.org/pdf/1310.4526#page=4), the exact pure two-star translation is $\omega_1=-(n-1)\beta_w/n$ and $\omega_2=-\beta_1-\omega_1/(n-1)$, including their edge offset. Thus $\theta=\omega_1/4\to-\beta_w/4$. With $t=2p-1$,

$$
1-t^2=4q,\qquad \tau_{MX}=\frac{1-t^2}{1-\theta(1-t^2)}\to 4q\tau.
$$

Their statistic equals $4(n-1)s^2/n^2=4q(1-1/n)R$. Dividing center and standard deviation by $4q$ gives $\tau$ and $\sqrt{2}\tau$ at the CLT scale. The $1/n$ factors vanish at that scale. This is a constants comparison for the unconditional attractive model with fixed limiting density. The theorem itself assumes $\theta>0$ and does not give a conditional CLT or justify arbitrary parameter sequences.

## Sampling, checks and reproducibility

Run the following command at the repository root.

```sh
python3 notes/limits-and-inference/gaussian/run.py
```

The command runs the unit tests and constant checks, simulates all settings, writes the CSVs and PNGs and prints elapsed time. The tables here describe the recorded run. The environment used Python 3.14.4, NumPy 2.3.5, SciPy 1.16.3, Pillow 12.1.1 and DejaVu Sans. Numba was unavailable. [numpy_kernel.py](numpy_kernel.py) implements the sampler with plain NumPy. For this grid I used [kernels.cpp](kernels.cpp) compiled by g++ 15.2 in C++17 mode to accelerate the sequential proposals. The NumPy version runs with `--numpy` or when g++ is absent. Both use the same MT19937-64 stream. The replay test compares recorded counts, ending graphs and move rates on short runs. Use `--resume` only with unchanged settings and code to reuse local traces under `.work/`.

- For fixed $M$, start at the first $M$ pairs in lexicographic order and at an independent uniform $G(n,M)$. Choose one edge and one non-edge uniformly. The proposal is symmetric, so accept with probability $\min(1,e^{-\Delta f})$. Evaluate both insertion costs with the original edge absent. Burn 10 times $N$ proposals, then keep 1,536 draws per chain for order two, spaced by $0.22N$ proposals through 400 vertices and $0.13N$ at 800. For order three keep 1,024 draws per chain spaced by $0.12N$ proposals.
- The [I1–I2 identity](../I1-I2-identifiability-mple.tex) follows by choosing a wedge and a third edge. Each star and triangle appears three times, each path twice and each disconnected wedge once. Thus $N_{P_3+K_2}=(M-2)W-3N_{K_{1,3}}-2N_{P_4}-3N_{K_3}$. For a missing edge $uv$ the path increment is $d_ud_v+\sum_{x\sim u}(d_x-1)+\sum_{x\sim v}(d_x-1)-3|N(u)\cap N(v)|$. Each common neighbor invalidates one choice for each of the three positions of the new edge.
- For C4 the starts are empty and complete. A scan visits each pair in lexicographic order and uses the [I3](../I3_k2_simulation.py) heat-bath probability $1/(1+e^{\Delta f})$. With $uv$ absent, $r=d_u+d_v$ and $m_0$ remaining edges, $\Delta f=\beta_1+\beta_w r/n+\beta_m(m_0-r)/n^2$. Discard 48 scans, then keep one observation per scan for 1,536 scans per chain.
- [Tests](test_sampler.py) enumerate edge subsets independently and compare incremental counts with recounts, including [I4](../I4_test_simulation.py) bitsets. They check all five-vertex graphs for the exact null and compare simulated means with exhaustive tilted laws for both dynamics. The NumPy initial counts use the upper-triangle convention and degree and triangle formulas of [I5](../I5_real_networks.py).
