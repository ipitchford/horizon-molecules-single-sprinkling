# Prior art and positioning

This note records how the results relate to earlier work and what was searched. It is a literature check of limited
scope, not a priority claim. Dated records are in `RESEARCH_GATES.json`.

## Earlier work this paper builds on

- **Barton, Counsell, Dowker, Gould, Taylor and Jubb (2019)**, Physical Review D 100, 126008 (arXiv:1909.08620): the
  definition of horizon molecules, the mean area law with constants a_n (a_1 = sqrt3/10 in four dimensions), the
  first-order framework and constants, the proposed curvature contrast, and the question (their Section 6.1) whether a
  single sprinkling suffices. Their eqs. 4.16-4.17 are correct; the omitted tube density enters at the coordinate
  replacement before their eq. 4.22. The paper reproduces all nine of their printed constants when that factor is dropped.
- **Homšak and Veroni (2024)**, Physical Review D 110, 026015 (arXiv:2404.11670), with their public archive (commit
  72eebab, BSD-3-Clause): the first Schwarzschild simulations of the link count, the fitted coefficient 0.4 +- 0.2 and
  the value -0.0558 from the published constants, the observed sign discrepancy, and the archived figures from which the
  means were reconstructed.
- **Dou and Sorkin (2003)** and **Marr (2007)**: counting causal links across a horizon; **Dou (2024)**: review of
  horizon-molecule proposals (no variance computation and no independent derivation of the first-order constants).
- **Machet and Wang (2021)**: nonlocal contributions to the mean when the slice has a null segment (not covered here).
- **Buck, Dowker, Jubb and Surya (2015)**: a scaling argument, supported by simulations, that fluctuations of a boundary
  term decay only above three dimensions; no theorem.
- **Moradi, Yazdi and Zilhão (2025)**: tools for fluctuations and correlations of other causal-set quantities.
- **Yukich (2015)**, **Lachièze-Rey, Schulte and Yukich (2019)**: surface-order laws of large numbers and normal
  approximation for stabilising functionals (the area part of Theorem 1 is expected from this theory; the new content is
  the covariance constants, their positivity for area-cancelling contrasts, the critical role of d = 4 and the smoothed
  estimator). **Last and Penrose (2011)**: Fock-space chaos expansion and covariance identities. **Janson (1988)**: normal
  convergence from vanishing higher cumulants.
- **Sorkin (2009)** and **Benincasa and Dowker (2010)**: smoothing causal-set observables with a second length scale.
- **Florides and Synge (1971)**, **Gibbons and Solodukhin (2007)**, **Khetrapal and Surya (2013)**, **Jubb (2017)**:
  coordinates based on a subspace and small causal regions.

## Searches (December 2026)

- Works citing Barton et al. 2019 (Semantic Scholar: seven citing works) and Homšak and Veroni 2024 (one); arXiv and web
  searches for horizon-molecule fluctuations, variance of horizon-molecule counts, single-realisation area estimates and
  corrections to the first-order constants. Nothing found settles the single-realisation question or corrects the
  constants.
- Every load-bearing source was obtained and read for the parts used (`RESEARCH_GATES.json`, `sourcesReadInFull`).
- An unpublished study by N. Tananitaporn, mentioned by Homšak and Veroni (their Sec. VII.A), reported a discrepancy in
  the expansion correction for a dynamical horizon; the sevenfold factor is a candidate explanation that the paper does
  not test, because that study's data are not public.

## Verdicts within these searches

- Single-realisation area law with universal covariance constants and a Gaussian limit for horizon-molecule counts: new
  within the searches (the general surface-order theory is credited).
- Noise of the raw curvature contrast in four dimensions and the consistent thinned estimator with B_w = 0.659: new within
  the searches (smoothing by a second length scale is Sorkin's idea).
- Exactly two measurable first-order curvature combinations in every dimension: new within the searches.
- Correction of the published first-order constants: new within the searches; it is a correction of Barton et al.'s
  calculation, built on their framework.
