# Mixed signs • 24 December 2026

Resumed from `13e76375e224795b7c91764a2d60e5a834cd3aa1` on `codex/mixed-signs`.
The [working note](G2-mixed-signs.pdf) now contains a full proposed Route B argument for G1 Conjecture 12, the first finite-size corrections and a separate proof for the limiting-zero issue in Corollary 16. The [report](REPORT.md) records the scope and limitations. Conjecture 13 remains open.

The next mathematical review should focus on Lemma 3 (the two generator identities against a rooted average), Lemma 4 (collisions in the signed drift), and Proposition 6 (the comparison with independent graphs). The analytical claims have not received independent peer review.

* Seven tests passed. The exhaustive rerun reproduced [exact.csv](exact.csv) byte for byte for four vectors at 5, 6 and 7 vertices. Maximum C2 ratio 0.985521469, maximum conditional TV discrepancy 1.913 × 10⁻¹⁵. All eight gaps for 5 and 6 exceeded the lower bound.
* All 40 settings finished at 25, 50, 100 and 200 vertices. Reanalysis reproduced every original estimate and added prediction columns to [simulation.csv](simulation.csv). The [fits](fits.csv) include two SE estimates. The edge histograms do not resolve the predicted rates.
* The 17-page note was built twice with pdfLaTeX. The cache and build logs are local in `.work/`. Run `python3 -B run.py` here for a full seeded rebuild of the empirical results.
* The WIP commit is preserved. The final patch spans the branch from `claude/project-thread-0i8yqj`, so apply it to that base in one operation using `git am`. No push was made.
