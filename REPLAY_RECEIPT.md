# Replay receipt (release 0.1.0-candidate, 2 December 2026; reused for 0.1.1-candidate)

Version 0.1.1-candidate changes only manuscript text (one sentence, a dated correction note and the version line), its
PDF and the release records. Its code, data, results and figures are byte-identical to 0.1.0-candidate (checked by hash at
release), so the replay below applies to them unchanged and was not repeated.

Replayed by the Evidence Press publication agent from a fresh copy of the approved candidate (before the DOI line was
added to the title page; code, data and results are byte-identical to the shipped files), working directory = package
root, on a macOS arm64 host. Environment and comparison policy: `ENVIRONMENT.txt`.
Interpreter printed inside the run: CPython 3.12.11 (uv-managed); numpy 2.3.5, scipy 1.17.0, sympy 1.14.0.

| Run (`python3 -I -B -O code/...`) | Exit | Comparison with `results/` |
|---|---|---|
| `barton_coefficients.py` | 0 | byte-identical (nine printed constants reproduced without the tube density; corrected rows, e.g. n = 1: -21/50, 0, -7 sqrt2/20 times c; ALL CHECKS PASSED) |
| `schwarzschild_check.py` | 0 | byte-identical (K11 = 3 sqrt2/(16M), K_par = -sqrt2/(2M); c_1 = +0.3894498835, c_2 = +0.1599526307, c_3 = +0.0882235943; Table 2; ALL EXACT CHECKS PASSED) |
| `curvature_rank.py` | 0 | byte-identical (4 x 4 determinant 0, rank 3, rank-three minor 307/11440000; ALL CHECKS PASSED) |
| `independent_conformal_check.py` | 0 | byte-identical (exact first-order rows; ALL CHECKS PASSED) |
| `independent_spherical_check.py` | 0 | byte-identical (sevenfold identity; ALL CHECKS PASSED) |
| `check_thinning.py` | 0 | byte-identical (exact thinning identity on an eight-point causal set; ALL CHECKS PASSED) |
| `recheck_sphere.py` | 0 | byte-identical (Richardson drift [-0.20715737 -0.16399958]) |
| `first4_three.py` | 0 | byte-identical to `first4_three.json` (var_constant_X 1329.98, var_constant_Y 2204.60, corr_XY 0.9708, B_contrast_12 0.659255) |
| `analyse_sphere.py flat data/sphere_R10.csv ... data/sphere_R40.csv` | 0 | byte-identical to `sphere_flat.json` |
| `analyse_sphere.py hyper data/hyper_R12.csv ... data/hyper_R32.csv` | 0 | byte-identical to `sphere_hyperboloid.json` |
| `schwarzschild_archive_refit.py` (with and without `-O`) | 0 | byte-identical (ALL CHECKS PASSED) |

Every run wrote nothing to standard error.

Negative controls (copies of the programs, each with one exact change; run under `-O`):

| Change | Result |
|---|---|
| `barton_coefficients.py`: corrected n = 1 row `Rational(-21, 50)` -> `Rational(-20, 50)` | exit 1, `CHECK FAILED` |
| `curvature_rank.py`: rank-three minor `307/11440000` -> `306/11440000` | exit 1, `CHECK FAILED: curvature_rank.py:44` |
| `tools/compare_outputs.py`: a changed exact rational in `curvature_rank.txt`; a changed digit of `B_contrast_12` (CI) | exit 1, `COMPARISON FAILED` |

The comparison policy is byte-for-byte first, with the declared float tolerances of `ENVIRONMENT.txt` only if a platform
prints a floating-point value differently; each negative control is an exact change larger than those tolerances. The long
quadratures, the planar summaries and the C++ simulations were not rerun at release (their archived outputs and data were
replayed or regenerated during the internal review; see `REVIEW_SUMMARY.md`). Figures were not regenerated. This is a
producer replay, not independent reproduction.
