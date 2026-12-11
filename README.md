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
│   └── paper-1/                        # samplers and experiments behind Paper 1, Section 8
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

The numbers and figures in Paper 1, Section 8 come from `code/paper-1`:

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

## License

Released under the [Creative Commons Attribution 4.0 International License](LICENSE).
Please give appropriate credit to Giovanni Rossi (2026).
