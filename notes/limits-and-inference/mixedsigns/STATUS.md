# Mixed signs — WIP checkpoint
All seven proof steps and the Corollary 16 supplement are DRAFT in `G2-mixed-signs.tex`.
The note still needs proof review, a bibliography and its closing lines. `REPORT.md` is unwritten.
Next step — audit the four-vertex moment lemma and its use in the signed wedge drift.
All five unit tests passed. Exhaustive checks passed for n = 5, 6, 7 in `exact.csv`.
Vector order is D1 (ρ = 0.3), D2 (0.5), D3 (0.5), CX (0.3). All influence bounds held.
Worst covariance ratio was 0.985521469 (D3, n = 7). Maximum Lemma 15 TV was 1.913 × 10⁻¹⁵.
Spectral gaps at n = 5 were 0.089030, 0.093045, 0.082192, 0.098261.
Spectral gaps at n = 6 were 0.058497, 0.062841, 0.054421, 0.065778. All exceeded their bounds.
All 40 simulation settings finished. Results are in `simulation.csv`, `fits.csv` and six PNGs.

D1–D5 ran at both densities and n = 25, 50, 100, 200 in 940.1 seconds. Nothing is running.
The optional n = 400 and n = 7 eigensolve were omitted. The exhaustive sums took 47.8 seconds.
C5 residuals are in `exact.csv`. A preliminary n = 7 summation alert cleared with pairwise sums.
The latest analysis added rounded-normal noise controls. Their interpretation is pending.
Local traces and logs remain in ignored `.work/`. Run `python3 -B run.py` here for a seeded rebuild
or `python3 -B run.py --resume` with the local cache. Seeds are in `simulate.py` and `analyze.py`.
Treat every proof as DRAFT regardless of internal labels. The final LaTeX build is pending.
