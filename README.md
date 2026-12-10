# Improved Asymptotic Erdős–Ginzburg–Ziv Bounds in All Dimensions via Free-Argument Contraction and Marked-Face Localization

**Peiwei Wu and Qian Peng** · December 11, 2026  
Corresponding author: [Qian Peng](mailto:qianpeng@student.unimelb.edu.au). Author identifiers: [Peiwei Wu](https://orcid.org/0009-0008-3096-1669) · [Qian Peng](https://orcid.org/0009-0009-2486-2485).

[Manuscript PDF](egz_all_dimensions.pdf) · [LaTeX source](egz_all_dimensions.tex) · [Zenodo DOI (v1.0.0)](https://doi.org/10.5281/zenodo.25068162) · [Zenodo concept DOI](https://doi.org/10.5281/zenodo.25068161)

## Main Results

Let $M_d = \binom{2d-1}{d}$. For every fixed dimension $d \ge 4$:

- **All-Prime Weak Constant:** $\mathfrak{w}(\mathbb{F}_p^d) \le M_d$ for every prime $p$ (via the sharp two-free-argument contraction rank bound $R_2(d) < M_d$, beginning $20, 42, 112, 240, 660$ for $d = 4, 5, 6, 7, 8$).
- **Lattice Constant:** $L(d) \le M_d - 2$ for every $d \ge 4$ (via degree-$(d-1)$ interpolation inside faces, a common-functional argument across all maximal marked faces, and a parity-incidence exclusion).
- **Eventual Weak Constant (Without Full Stabilization):** $\mathfrak{w}(\mathbb{F}_p^d) \le M_d - 2$ for all sufficiently large primes $p$ (and more sharply $L(d) \le \limsup_{p\to\infty} \mathfrak{w}(\mathbb{F}_p^d) \le \max\{L(d), M_d - \binom{d+1}{2} + 4\}$ for $d \ge 5$), via a bounded-projection localization argument and a one-kernel-coordinate rational lift.
- **Asymptotic EGZ Constants in Every Dimension $d \ge 4$:** By Zakharov's Theorem 1.2 and Han–Zhang's Theorem 1.2 (`arXiv:2611.25050v1`),
  $$s(C_p^d) \le (M_d - 2)p + o_d(p) \qquad \text{and} \qquad s(C_n^d) \le (M_d - 2)n + o_d(n),$$
  saving three against the previous uniform coefficient $M_d + 1$ in every dimension $d \ge 4$ (giving $33, 124, 460, 1714, 6433$ in dimensions $4, 5, 6, 7, 8$; for the dedicated refinement $L(4) \le 32$ and full rank-four stabilization see the companion preprint [`doi:10.5281/zenodo.25066650`](https://doi.org/10.5281/zenodo.25066650), and for exact rank-three constants see [`doi:10.5281/zenodo.25061344`](https://doi.org/10.5281/zenodo.25061344)).
- **Quartic Facet Separation & Dimension-Five Stabilization Window:** Every genuine four-dimensional hollow facet admits a quartic separating any exterior or interior test point from its vertices, whereas convexity and flat caps alone do not suffice (shown by an explicit 33-vertex integer configuration). In dimension five, $L(5) \le \limsup_{p\to\infty} \mathfrak{w}(\mathbb{F}_p^5) \le \max\{L(5), 46\}$, confining any failure of stabilization to a recurring size strictly above $L(5)$ in $\{43, 44, 45, 46\}$.

## Reproducing the Verification Scripts

All three verification programs use only the Python standard library, contain **zero `assert` statements** (every check raises `RuntimeError` on failure), and produce byte-identical output under both normal and `-O` isolated execution:

```sh
python3 -I -B contraction_checks.py
python3 -O -I -B contraction_checks.py
python3 -I -B localization_checks.py
python3 -O -I -B localization_checks.py
python3 -I -B projection_checks.py
python3 -O -I -B projection_checks.py
```

- `contraction_checks.py` — Exact matching/polynomial rank witnesses, inequalities through $d = 256$, full-support cube contractions for $p \in \{3, 5, 7, 11\}$ and $d \in \{2, \dots, 7\}$, 1,231 coordinate gradings, and exhaustive small hollow supports.
- `localization_checks.py` — Quartic separation on the 20-vertex facet, the 33-vertex convex flat-cap counterexample (rank 26 with or without origin), zero-sum localization, two-free piecewise-affine contraction, bounded-projection localization, and defect-one parity checks.
- `projection_checks.py` — Exact rational primal/dual LP certificates across all 12 bounded three-dimensional models for plane caps $33, 26, 24, 23$ (exact maxima $(54, 533/10)$, $(54, 99/2)$, $(158/3, 95/2)$, $(154/3, 93/2)$), rank-two $2\Delta_2$ profile exhaustion, tetrahedral exclusions at masses $47, 48, 49, 50$, and the residual arithmetic mass-46 profile.

## Building the Manuscript

```sh
/opt/homebrew/bin/tectonic -X compile egz_all_dimensions.tex --keep-logs
```

## Author Contributions and Use of AI

Peiwei Wu and Qian Peng conceived the research program, posed the problem, directed the proof strategy, and take responsibility for the content of the paper. AI assistants (Codex and Antigravity) contributed to proof exploration, verification scripting, and manuscript drafting.

## License

[MIT license](LICENSE). Copyright 2026 Peiwei Wu and Qian Peng.
