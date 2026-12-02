# Horizon area and curvature from one sprinkled causal set

Read `manuscript.pdf` first.

DOI: [10.5281/zenodo.24759406](https://doi.org/10.5281/zenodo.24759406) (this version, 0.1.1-candidate; all versions:
[10.5281/zenodo.24752580](https://doi.org/10.5281/zenodo.24752580)). Code: https://github.com/ipitchford/horizon-molecules-single-sprinkling.

## Correction (version 0.1.1-candidate, 2 December 2026)

Version 0.1.0-candidate ([10.5281/zenodo.24752581](https://doi.org/10.5281/zenodo.24752581), tag `v0.1.0-candidate`, archived
unchanged) said, in Section 4 after Corollary 1, that in four dimensions the variance of the smoothed contrast is "about
1/(27p)" of the variance of the raw contrast computed on a single random thinning. The correct factor is about p/27. One
random thinning is a Poisson sprinkling of density lambda = p rho, so the raw contrast computed on it has variance
Var_lambda(F) ~ h^-m A w^T S w, while Theorem 2 gives p h^-m A B_w for the smoothed statistic; the ratio is
p B_w/(w^T S w), about p/27, since B_w = 0.659 and w^T S w = 17.52. Version 0.1.1-candidate corrects that sentence and adds
a dated correction note to the paper (after the AI-use statement). No theorem, proof, constant, numerical result or code
depends on the sentence. Code, data, results and figures are byte-identical to 0.1.0-candidate; only the manuscript
(this sentence, the note and the version line), its PDF and the release records changed.

## What this is about

In causal set theory, spacetime at the smallest scales is a random discrete set of events that keeps only their causal
order ("which event can influence which"). A smooth spacetime is modelled by scattering events at random with density
rho, a process called sprinkling. Barton and co-authors (Physical Review D 100, 126008, 2019) defined *horizon molecules*:
small configurations of events straddling a horizon, counted just below a chosen moment of time. They showed that the
*average* number of molecules measures the horizon's area, and asked whether a single random realisation is enough.

This paper answers that question and goes further:

1. **One realisation suffices for the area** (Theorem 1). Given the causal order and the labels saying which side of the
   horizon and of the time slice each event lies on, the molecule counts estimate the area with a relative error that
   shrinks as the discreteness length goes to zero. The counts are jointly Gaussian, with a universal covariance matrix.
2. **Curvature needs smoothing** (Proposition 1, Theorem 2). In four dimensions the sampling noise is as large as the first
   curvature correction, so the curvature contrast proposed by Barton et al. never becomes accurate. Averaging the counts
   over all random thinnings of the causal set, which can be computed exactly, removes most of the noise and recovers the
   integrated curvature consistently.
3. **Two curvature combinations are measurable** (Theorems 3 and 4), in every dimension; a third direction is invisible
   to all first-order means.
4. **A correction to the published first-order constants** (Section 6). The published local integral omits how the area
   of the horizon cut changes along its normals. Restoring it multiplies the null-expansion coefficient by seven and
   changes the extrinsic-curvature coefficients (Table 1).
5. **Evidence.** New direct simulations at an expanding light front (`data/sphere_*.csv`, `data/hyper_*.csv`) exclude the
   published constants; they agree closely with the corrected ones on a flat slice and to within a few per cent on a curved
   slice. On the Schwarzschild black-hole slice simulated by Homsak and
   Veroni (Physical Review D 110, 026015, 2024) the corrected link coefficient is +0.38945, against their fit 0.4 +- 0.2
   and the value -0.0558 obtained from the published constants.

Limits: the results concern Poisson sprinklings of a fixed spacetime with known horizon and slice labels and a spacelike
slice; they do not identify a horizon in an unlabelled causal set or derive black-hole entropy. The Schwarzschild
comparison uses means reconstructed from the authors' archived figures and is retrospective. This is an unrefereed
manuscript.

## Layout

- `manuscript.tex`, `manuscript.pdf`, `molecule.pdf`, `schwarzschild.pdf` - the paper (build: `pdflatex` twice).
- `code/` - scripts (Appendix B of the paper lists what each checks).
- `data/` - one row per simulated realisation, and the figure-reconstructed Schwarzschild means.
- `results/` - archived outputs of the scripts.
- Records: `AI_INDEX.md` (machine-oriented map of claims and evidence), `REVIEW_SUMMARY.md` (internal review),
  `PRIOR_ART.md` and `RESEARCH_GATES.json` (positioning and searches), `REPLAY_RECEIPT.md` and `ENVIRONMENT.txt` (release
  replay and comparison policy), `requirements.txt`, `refs.bib`, `CITATION.cff`, `LICENSE.md`, `MANIFEST.sha256`; CI in `.github/workflows/replay.yml`.

## Reproduction

Python checks were run with `uv run --python 3.12` (CPython 3.12.11), NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0,
Matplotlib 3.10.0 and PyMuPDF (figure extraction only). Run from this folder:

```sh
W() { uv run --python 3.12 --with numpy==2.3.5 --with scipy==1.17.0 --with sympy==1.14.0 python3 -I -B -O "$@"; }
W code/barton_coefficients.py                 # Table 1; ends "ALL CHECKS PASSED"
W code/schwarzschild_check.py                 # Section 8, Table 2; ends "ALL EXACT CHECKS PASSED"
W code/curvature_rank.py                      # Theorem 3 rows, det 307/11440000, null direction
W code/independent_conformal_check.py         # independent check of the first-order rows
W code/independent_spherical_check.py         # sevenfold identity
W code/recheck_sphere.py                      # spherical slopes beta_n by exact lens volumes
W code/check_thinning.py                      # exact thinning identity on an 8-point causal set
OPENBLAS_NUM_THREADS=1 W code/curvature_dimensions.py   # all-d numerical check (d = 3, 5, 6)
W code/first4.py --output results/first4.json # first-response matrix B, B_w = 0.659255
W code/first4_three.py                        # three-count B; variance constants of the X, Y estimators
W code/summarise4.py data/counts4_main.csv 12 data/counts4_sensitivity.csv 10   # planar sprinkling summary
W code/summarise4.py data/counts4_reviewer.csv 10
W code/analyse_sphere.py flat data/sphere_R10.csv data/sphere_R14.csv data/sphere_R20.csv data/sphere_R28.csv data/sphere_R40.csv
W code/analyse_sphere.py hyper data/hyper_R12.csv data/hyper_R16.csv data/hyper_R24.csv data/hyper_R32.csv
uv run --python 3.12 --with numpy==2.3.5 python3 -I -B code/schwarzschild_archive_refit.py   # published-weight refits
uv run --python 3.12 --with matplotlib==3.10.0 python3 -I -B code/figures.py              # figures
```

The exact scripts exit with status 1 if any check fails (they do not rely on `assert`). The quadratures (`palm4*.py`,
`first4*.py`, `curvature_dimensions.py`) are floating-point; their convergence checks are recorded in `results/` and in
the paper. The cone-overlap integration of the covariance matrix S is reproduced with the commands in the header of
`palm4.py` and `palm4_matrix.py` (archived outputs `results/palm4_*.json`).

Comparison policy (also in CI, `ENVIRONMENT.txt` and `REPLAY_RECEIPT.md`): regenerated outputs are compared with
`results/` by `tools/compare_outputs.py`, byte for byte first. Otherwise every token that is not a floating-point number
(integers, exact rationals, symbolic expressions, labels, JSON keys and verdict lines) must be identical, and a printed
float may differ by one unit in its last printed place or by 1e-9 relative (absolute 1e-12 near zero); for the quadrature
output `first4_three.json` the declared relative tolerance is 1e-8. No output prints interpreter, environment or timing
fields (`results/interpreter.txt` records the interpreter and is not compared). The macOS release replay matched every
compared output byte for byte.

### Simulations

The sphere simulations were compiled with Apple clang 21.0.0 (`clang++ -O3 -std=c++17 -o sphere4 code/sphere4.cpp`) and
run with depth T = 3 (units of the discreteness length). Each data file is the output of one command; the realisation
count is the number of data rows, and rerunning with that count reproduces the file row for row on the same standard
library (Poisson sampling is implementation-dependent):

| file | command |
|---|---|
| sphere_R10.csv | `./sphere4 10 2000 3.0 20261202010` |
| sphere_R14.csv | `./sphere4 14 1419 3.0 20261202014` |
| sphere_R20.csv | `./sphere4 20 443 3.0 20261202020` |
| sphere_R28.csv | `./sphere4 28 174 3.0 20261202028` |
| sphere_R40.csv | `./sphere4 40 76 3.0 20261202040` |
| hyper_R12.csv | `./sphere4 12 150 3.0 20261202212 36` |
| hyper_R16.csv | `./sphere4 16 80 3.0 20261202216 48` |
| hyper_R24.csv | `./sphere4 24 30 3.0 20261202224 72` |
| hyper_R32.csv | `./sphere4 32 16 3.0 20261202232 96` |

The flat-slice runs were planned with more realisations and stopped early under heavy machine load (after interim fits had
been inspected); the files hold the complete rows written before the stop. The hyperboloid counts were fixed before their
results were analysed. For the hyperboloid slice the program sizes the radial shell so that every eligible anchor's complete
capped cone lies inside it, and checks this for every scored anchor (exit status 3 otherwise).

The planar runs (`data/counts4_*.csv`) used `code/sprinkle4.cpp` compiled with GCC 14.2.0
(libstdc++): `./sprinkle4 24000 2.6 12 2026112801`, `./sprinkle4 9000 2.2 10 2026112802` and, after the first two runs,
`./sprinkle4 50000 2.3 10 78267499`.

### Schwarzschild figure data

`data/schwarzschild_figure_points.csv` and `data/schwarzschild_6ell_figure_points.csv` hold the means and plotted spreads
read from the vector drawing commands of two archived figures of Homsak and Veroni
(https://github.com/vidh2000/MSci_Schwarzschild_Causets, commit 72eebab99aa505c4a8ac0052c02713437684a0ee, BSD-3-Clause):
`figures/Nlambdas_vs_Area/Links_and_NormUncs_vs_Area.pdf` (SHA-256 752a7c58...f878a) and
`figures/Nlambdas_6ellbounds_vs_Area/Links_and_NormUncs_vs_Area_6ellbounds.pdf` (SHA-256 36813b66...3bdd).
`code/schwarzschild_archive_refit.py --extract <figure.pdf> ...` regenerates them (PyMuPDF). They are figure-derived
means, not individual sprinklings, which are not public.

## Licence

Text: CC0-1.0. Code: MIT. Author: Anonymous.
