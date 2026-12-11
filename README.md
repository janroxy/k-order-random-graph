# k-Order Random Graphs

LaTeX sources and compiled PDFs for a series of four papers on $k$-order
dependent random graphs and higher-order percolation, by Giovanni Rossi.

## Papers

| # | Title | Folder |
|---|-------|--------|
| 1 | $k$-Order Random Graphs: Interactions among Edge Subsets via Möbius Inversion and Symmetry Orbits | [`papers/paper-1-k-order-foundations`](papers/paper-1-k-order-foundations) |
| 2 | Triadic Higher-Order Percolation: Submodular Möbius Bounds and FKG Association | [`papers/paper-2-triadic-percolation`](papers/paper-2-triadic-percolation) |
| 3 | Quasi-Native 2-Connectedness in Higher-Order Percolation | [`papers/paper-3-k4-biconnectivity`](papers/paper-3-k4-biconnectivity) |
| 4 | The Strange Logic of Higher Orders: Zero-One Laws via Möbius Irrational Exponents | [`papers/paper-4-strange-logic`](papers/paper-4-strange-logic) |

## Repository structure

```text
k-order-random-graph/
├── LICENSE                             # CC BY 4.0 International License
├── README.md
├── code/
│   └── paper-1/                        # scripts behind Paper 1 (Apache-2.0, see code/paper-1/LICENSE)
└── papers/
    ├── paper-1-k-order-foundations/    # LaTeX source, PDF and references.bib for Paper 1
    ├── paper-2-triadic-percolation/    # LaTeX source & PDF for Paper 2
    ├── paper-3-k4-biconnectivity/      # LaTeX source & PDF for Paper 3
    └── paper-4-strange-logic/          # LaTeX source & PDF for Paper 4
```

## Building

Each paper builds from its own folder, for example:

```sh
cd papers/paper-1-k-order-foundations
latexmk -pdf paper-1-k-order-foundations.tex
```

## Reproducing the numerical results

The numbers and figures in Paper 1, Section 7.2 come from `code/paper-1`:

```sh
cd code/paper-1
pip install -r requirements.txt
python run_experiments.py          # about 25 minutes; add --quick for a smoke test
```

`run_experiments.py` writes CSV tables to `code/paper-1/results/` and the figures to
`papers/paper-1-k-order-foundations/figures/`. In the same folder,
`python orbit_dimensions.py` (about a minute) reproduces the exact orbit counts
of Tables 2 and 3 of Paper 1.
`python exact_mixture.py` (seconds) computes the exact edge-count laws of Figure 1, and
`python exact_checks.py` verifies the finite identities of Sections 3 and 6 in exact
rational arithmetic over all graphs with at most 5 vertices.

## Formal verification

The exact finite results of Paper 1 are proved in Lean 4 with Mathlib in
[janroxy/k-order-random-graphs-lean](https://github.com/janroxy/k-order-random-graphs-lean)
(see Section 8 of the paper).

## Citing

Paper 1, its scripts and the Lean formalization are archived on Zenodo:
[doi:10.5281/zenodo.25101146](https://doi.org/10.5281/zenodo.25101146).

> G. Rossi, *k-Order Random Graphs: Interactions among Edge Subsets via Möbius Inversion
> and Symmetry Orbits*, Version 1, December 2026. doi:10.5281/zenodo.25101146.

## License

The papers are released under the
[Creative Commons Attribution 4.0 International License](LICENSE).
The code in `code/paper-1` is released under the
[Apache License 2.0](code/paper-1/LICENSE).
Please give appropriate credit to Giovanni Rossi (2026).
