# AI index: Horizon area and curvature from one sprinkled causal set (v0.1.1-candidate)

Machine-oriented map of claims, evidence and limits. Human readers should start with [README.md](README.md) ("What this
is about") and the paper [manuscript.pdf](manuscript.pdf) (source [manuscript.tex](manuscript.tex); Section 1 states the
problem, why one realisation matters, what was known, what is new and a roadmap; Section 2 fixes the geometry, the
observable and the hypotheses; Sections 3-5 prove the results; Section 6 derives the correction to the published
constants; Section 7 reports numerical checks and simulations; Section 8 the Schwarzschild comparison; Section 9 the
scope and the AI-use statement; Appendix A the all-dimension rank theorem; Appendix B the code and data). Figures:
[molecule.pdf](molecule.pdf) (Figure 1), [schwarzschild.pdf](schwarzschild.pdf) (Figure 2). DOI 10.5281/zenodo.24759406
(concept 10.5281/zenodo.24752580).
Correction (0.1.1-candidate, 2 December 2026): the sentence after Corollary 1 now says the smoothed contrast has about
p/27 (not 1/(27p)) of the variance of the raw contrast on one random thinning; no theorem, number or code depends on it
(README.md, "Correction"; the paper's correction note). 0.1.0-candidate (DOI 10.5281/zenodo.24752581) is archived unchanged.
Status: unrefereed candidate; internal AI-assisted review (Claude review panel; Codex gpt-6-astra adversarial review and
audits), exact, numerical and simulation checks and clean replays only.

## Notation

Spacetime dimension d >= 3, m = d - 2. Poisson sprinkling of density rho, discreteness length l = rho^(-1/d). A causal
horizon and a spacelike slice Sigma meet in the cut J of area A. An n-molecule (count H_n) is an event outside the horizon
and below Sigma whose causal future below Sigma contains exactly n sprinkled events, all inside the horizon (H_1 counts
single links, the "Links" of Homšak and Veroni). Data assumed: the causal order plus labels giving each event's side of
the horizon and of the slice. Curvature scalars of the cut: K11, K_par and the null expansion Theta (dictionary to the
basis b_1 K + b_2 K11 + b_3 theta of Barton et al.: K11 -> b_1 + b_2, K_par -> b_1, Theta -> b_3/sqrt2). U_n(p): the
average of H_n over independent p-thinnings (density lambda = p rho, smoothing length h = lambda^(-1/d)). Hypotheses
(H1) localisation and (H2a-c) global control: Section 2.

## Claims and where they are proved

| ID | Claim | Location | Status / evidence |
|---|---|---|---|
| AREA | l^m E H_n -> A a_n, l^m Cov(H_i, H_j) -> A S_ij with S positive definite and universal, joint Gaussian limit; A_hat_n = l^m H_n / a_n -> A in mean square | Theorem 1; Lemmas 1-4 (Sec 3) | written proof (exact Mecke covariance, tangent limit, variance lower bound for positivity, cumulant CLT via Janson) |
| SD4 | d = 4: S_11, S_12, S_22 = 0.20282, 0.00854, 0.10177; sd of A_hat_1 about 2.60 l sqrt A; sd of l(H_1/a_1 - H_2/a_2) about 4.19 sqrt A (w^T S w = 17.52) | Sec 7 | cone-overlap integration (`palm4.py`, `palm4_matrix.py`, archived `results/palm4_*.json`); planar sprinklings as a coarse check (`sprinkle4.cpp`, `summarise4.py`, `results/simulation4.json`, `results/reviewer_replication.json`; S_12 about 2.3 standard errors above the integral, reported) |
| RAW | Any area-cancelling contrast T = l^(m-1) sum w_n H_n has Var ~ A w^T S w l^(d-4): consistent for d >= 5, Gaussian with non-vanishing variance at d = 4, unbounded at d = 3 | Proposition 1 (Sec 4) | written proof; flat-slice simulations: raw contrast sd about 1.9-2.0 times its target at every radius (prediction 2.07) |
| THIN | The thinned statistic U has Var = p h^-m (A B_w + o(1)) with a Gaussian limit; B_w = 0.659255 for w = (1/a_1, -1/a_2) in d = 4 (about 1/27 of w^T S w); consistent when h -> 0 and rho h^4 -> infinity; two-sided bound p V_1 <= Var U <= p Var_lambda F for every p; exact chaos identity | Theorem 2, Corollary 1, Proposition 2 (Sec 4) | written proof; `first4.py` (`results/first4.json`), `first4_three.py`; `check_thinning.py` enumerates every thinning of an eight-point causal set |
| JETS | d = 4: rows for n = 1, 2, 3 are independent; every H_n is blind at first order to the direction (-13, 8, 6) in (K11, K_par, Theta); two contrasts estimate the integrated combinations X and Y (variance constants 1330 and 2205, correlation 0.97) | Theorem 3 (Sec 5) | written proof; `curvature_rank.py` (exact, rank-three minor 307/11440000), `independent_conformal_check.py`, `first4_three.py` |
| RANK | Every d >= 3: the first-order means determine exactly the area and the integrals of K11 + (2d+5)/(d+2) Theta and K_par - (d+4)/(d+2) Theta | Theorem 4 (Appendix A) | written proof; `curvature_dimensions.py` numerical check for d = 3, 5, 6 |
| CORR | The published first-order constants omit the tube density 1 + (curvature) x (distance) of the normal planes (lost at the coordinate replacement before eq. 4.22 of Barton et al.). Restored: null-expansion coefficient x 7; corrected n = 1 coefficients c(-21/50, 0, -7 sqrt2/20) with c = Gamma(3/4)/(4 (pi/3)^(3/4)); b_1 + b_2 unchanged; all nine printed constants reproduced without the factor | Sec 6, Table 1 | written derivation; `barton_coefficients.py` (exact SymPy); exact sphere check (`independent_spherical_check.py`, `recheck_sphere.py`: beta_1 = -0.207157 against the published slope -0.029594) |
| SCHW | Schwarzschild slice t* = 0: K11 = 3 sqrt2/(16M), K_par = -sqrt2/(2M); corrected c_1 = +0.38945 (published constants: -0.0558); predicted c_2 = +0.15995, c_3 = +0.08822; refits of figure-reconstructed means: 0.385 +- 0.173 (published weights), 0.385 +- 0.012 (standard-error reading) | Sec 8, Table 2, Figure 2 | `schwarzschild_check.py` (exact), `schwarzschild_archive_refit.py` on `data/schwarzschild_*figure_points.csv`; retrospective |
| SIM | Direct simulations at an expanding null sphere (4D Minkowski): flat slice fits agree with the corrected slopes within 1.2 s.e. and exclude the published ones by >= 23 s.e.; hyperboloid slice excludes the published constants by >= 9 s.e., n = 1 within 1.5 s.e., smoothed n = 2, 3 offsets of 1.2-3.5 s.e. (reported); implied K_par coefficient of H_1 -0.143 +- 0.012 | Sec 7 | `sphere4.cpp`, `analyse_sphere.py` on `data/sphere_R*.csv`, `data/hyper_R*.csv` -> `results/sphere_flat.json`, `results/sphere_hyperboloid.json`; flat runs stopped early after interim fits (disclosed); hyperboloid counts fixed before analysis |

## Evidence

- [code/barton_coefficients.py](code/barton_coefficients.py) -> [results/barton_coefficients.txt](results/barton_coefficients.txt): Table 1, exact.
- [code/schwarzschild_check.py](code/schwarzschild_check.py) -> [results/schwarzschild_check.txt](results/schwarzschild_check.txt); [code/schwarzschild_archive_refit.py](code/schwarzschild_archive_refit.py) -> [results/schwarzschild_archive_refit.txt](results/schwarzschild_archive_refit.txt): Section 8 and Table 2.
- [code/curvature_rank.py](code/curvature_rank.py) -> [results/curvature_rank.txt](results/curvature_rank.txt); [code/independent_conformal_check.py](code/independent_conformal_check.py) -> [results/independent_conformal_check.txt](results/independent_conformal_check.txt); [code/curvature_dimensions.py](code/curvature_dimensions.py) -> [results/curvature_dimensions.txt](results/curvature_dimensions.txt): Theorems 3 and 4.
- [code/independent_spherical_check.py](code/independent_spherical_check.py) -> [results/independent_spherical_check.txt](results/independent_spherical_check.txt); [code/recheck_sphere.py](code/recheck_sphere.py) -> [results/recheck_sphere.txt](results/recheck_sphere.txt): the sevenfold identity and the slopes beta_n.
- [code/check_thinning.py](code/check_thinning.py) -> [results/check_thinning.txt](results/check_thinning.txt), [results/thinning_exact.txt](results/thinning_exact.txt): exact thinning identity.
- [code/first4.py](code/first4.py) -> [results/first4.json](results/first4.json); [code/first4_three.py](code/first4_three.py) -> [results/first4_three.json](results/first4_three.json): B, B_w and the X/Y variance constants.
- [code/palm4.py](code/palm4.py), [code/palm4_matrix.py](code/palm4_matrix.py) -> [results/palm4_matrix.json](results/palm4_matrix.json) and the other `results/palm4_*.json`: the covariance matrix S.
- [code/sprinkle4.cpp](code/sprinkle4.cpp), [code/summarise4.py](code/summarise4.py), [data/counts4_main.csv](data/counts4_main.csv) -> [results/simulation4.json](results/simulation4.json), [results/reviewer_replication.json](results/reviewer_replication.json): planar sprinklings.
- [code/sphere4.cpp](code/sphere4.cpp), [code/analyse_sphere.py](code/analyse_sphere.py), [data/](data/) -> [results/sphere_flat.json](results/sphere_flat.json), [results/sphere_hyperboloid.json](results/sphere_hyperboloid.json): the null-sphere simulations.
- [code/figures.py](code/figures.py): the figures. [results/interpreter.txt](results/interpreter.txt) and [requirements.txt](requirements.txt): interpreter and pins.
- [tools/compare_outputs.py](tools/compare_outputs.py): comparison policy; [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md), [ENVIRONMENT.txt](ENVIRONMENT.txt): release replay; [REVIEW_SUMMARY.md](REVIEW_SUMMARY.md): internal review; [PRIOR_ART.md](PRIOR_ART.md) and [RESEARCH_GATES.json](RESEARCH_GATES.json): positioning, sources and limitation records; [refs.bib](refs.bib): bibliography.

## Credit and limits

- Credit: Barton, Counsell, Dowker, Gould, Taylor and Jubb (horizon molecules, mean area law, first-order framework, the
  single-realisation question; their eqs. 4.16-4.17 are correct); Homšak and Veroni (Schwarzschild simulations, the sign
  discrepancy, public code and figures); Dou and Sorkin (link counting); Sorkin and Benincasa-Dowker (smoothing with a
  second length scale); Yukich and Lachièze-Rey-Schulte-Yukich (stabilisation theory); Last and Penrose (chaos
  expansion); Janson (cumulant CLT).
- Scope: Poisson sprinklings of a fixed spacetime; a spacelike slice; a regular cut; known horizon and slice labels. Not
  covered: locating a horizon in an unlabelled causal set, null slices (Machet-Wang), creases, an unregulated infinite past,
  dynamical causal-set ensembles, and any derivation of black-hole entropy.
- Practice: the curvature estimator needs large sizes; the two combinations separate only asymptotically (variance
  constants 1330 and 2205 against 0.659 for the two-count contrast; at moderate densities only that contrast is
  accurately determined).
- The Schwarzschild comparison is retrospective and uses means read from archived figures (individual sprinklings are not
  public); the new simulations test the constants in flat spacetime; the curved-slice smoothed fits for n = 2, 3 show an
  unexplained 1.2-3.5 standard-error tension.
- Universal statements rest on the written proofs; programs check exact identities, constants, quadratures and
  simulations. No human referee, independent reproduction or proof-assistant formalisation. Literature search of limited
  scope.

## Replay and records

Commands in [README.md](README.md). CI: [.github/workflows/replay.yml](.github/workflows/replay.yml). Hashes:
[MANIFEST.sha256](MANIFEST.sha256). Licences: [LICENSE.md](LICENSE.md); citation: [CITATION.cff](CITATION.cff).
