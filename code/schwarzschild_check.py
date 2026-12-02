"""First-order horizon-molecule coefficients on the Schwarzschild slice t* = 0 of Homsak and Veroni (2024),
and a secondary refit of their figure-reconstructed Link means.

Part 1 (exact): computes K11 = K(e,e) and K_par = tr_J K for the Eddington-Finkelstein slice t* = 0 at
r = 2M, where Theta = 0, and evaluates c_n = (coefficient of K11) K11 + (coefficient of K_par) K_par times
sqrt(A) = 4 sqrt(pi) M, with the corrected coefficients and with those printed by Barton et al.
Part 2 (secondary statistics): the 83 (main run, 200 sprinklings per mass) and 19 (wider window, 100 per
mass) means and plotted spreads read from the authors' archived vector figures. The plotted spread is the
spread among individual sprinklings; dividing by sqrt(number of sprinklings) treats it as a standard error of
each mean. That assumes independent masses and that the plotted spread approximates the per-sprinkling
standard deviation (the authors' spreads omit covariances between molecule classes). Results are reported
with both weightings. Exit status 0 only if every exact check passes.
"""
import sys
from pathlib import Path
import numpy as np
import sympy as sp

ok = True
r, M = sp.symbols("r M", positive=True)
t, th, ph = sp.symbols("t theta phi", real=True)
x = [t, r, th, ph]
y = 2 * M / r
g = sp.Matrix([[-(1 - y), y, 0, 0], [y, 1 + y, 0, 0], [0, 0, r ** 2, 0], [0, 0, 0, r ** 2 * sp.sin(th) ** 2]])
gi = g.inv()
alpha = 1 / sp.sqrt(-gi[0, 0])
n_low = [-alpha, 0, 0, 0]                     # future unit normal to t* = const
Gam = [[[sum(gi[a, d] * (sp.diff(g[d, b], x[c]) + sp.diff(g[d, c], x[b]) - sp.diff(g[b, c], x[d])) for d in range(4)) / 2
         for c in range(4)] for b in range(4)] for a in range(4)]
def cov_n(a, b):                               # nabla_a n_b
    return sp.diff(n_low[b], x[a]) - sum(Gam[c][a][b] * n_low[c] for c in range(4))
e_up = [0, 1 / sp.sqrt(g[1, 1]), 0, 0]        # unit radial normal to J inside the slice (outward)
K11 = sp.simplify(sum(e_up[a] * e_up[b] * cov_n(a, b) for a in range(4) for b in range(4)))
Kpar = sp.simplify(cov_n(2, 2) / g[2, 2] + cov_n(3, 3) / g[3, 3])
at = {r: 2 * M}
K11h, Kparh = sp.simplify(K11.subs(at)), sp.simplify(Kpar.subs(at))
Kh = sp.simplify(K11h + Kparh)
print("At r = 2M: K11 =", K11h, " K_par =", Kparh, " K =", Kh)
if sp.simplify(Kh + 5 * sp.sqrt(2) / (16 * M)) != 0 or sp.simplify(K11h - 3 * sp.sqrt(2) / (16 * M)) != 0:
    ok = False; print("K or K11 differs from Homsak-Veroni (B16)-(B17): FAIL")
cf = sp.gamma(sp.Rational(3, 4)) / (4 * (sp.pi / 3) ** sp.Rational(3, 4))
corrected = {1: (sp.Rational(-21, 50), sp.Rational(-21, 50)), 2: (sp.Rational(-101, 400), sp.Rational(-81, 400)),
             3: (sp.Rational(-59, 320), sp.Rational(-107, 832))}   # stripped (K11, K_par) coefficients
barton = {1: (-0.0355127, -0.0887817), 2: (-0.019236, -0.0554886), 3: (-0.0132319, -0.0413319)}  # printed (b1, b2)
sqrtA = 4 * sp.sqrt(sp.pi) * M
pred = {}
for n in (1, 2, 3):
    c11, cpar = corrected[n]
    new = float(sp.simplify(cf * (c11 * K11h + cpar * Kparh) * sqrtA))
    b1, b2 = barton[n]
    old = float(sp.simplify((b1 * Kh + b2 * K11h) * sqrtA))
    pred[n] = new
    print(f"n={n}: corrected c_n = {new:+.10f}   with Barton's printed b1,b2: {old:+.6f}")
if abs(pred[1] - 0.3894498834982994) > 1e-12:
    ok = False; print("c_1 differs from 0.3894498834982994: FAIL")

here = Path(__file__).resolve().parent.parent / "data"
def fit(design, resp, err):
    w = design / err[:, None]
    cov = np.linalg.inv(w.T @ w)
    est = cov @ (w.T @ (resp / err))
    return est, cov, float(np.sum(((resp - design @ est) / err) ** 2))
def chi2_fixed(area, mean, err, a1, const):
    cols = [area] + ([np.ones_like(area)] if const else [])
    design = np.column_stack(cols)
    _, _, c2 = fit(design, mean - a1 * np.sqrt(area), err)
    return c2
for name, reps in (("schwarzschild_figure_points.csv", 200), ("schwarzschild_6ell_figure_points.csv", 100)):
    area, mean, spread = np.loadtxt(here / name, delimiter=",", skiprows=1, unpack=True)
    for label, err in (("plotted spread (authors' weights)", spread), (f"spread/sqrt({reps}) (standard-error reading)", spread / np.sqrt(reps))):
        est, cov, c2 = fit(np.column_stack((area, np.sqrt(area))), mean, err)
        est3, cov3, c23 = fit(np.column_stack((area, np.sqrt(area), np.ones_like(area))), mean, err)
        dof = len(area) - 2
        print(f"{name} [{label}] a0 = {est[0]:.6f} +- {np.sqrt(cov[0,0]):.6f}, a1 = {est[1]:.5f} +- {np.sqrt(cov[1,1]):.5f},"
              f" chi2 = {c2:.3f} on {dof} dof; with constant: a1 = {est3[1]:.5f} +- {np.sqrt(cov3[1,1]):.5f}")
        base, base3 = chi2_fixed(area, mean, err, est[1], False), chi2_fixed(area, mean, err, est3[1], True)
        for a1 in (-0.0558, 0.0, pred[1], 0.8):
            print(f"    fixed a1 = {a1:+.5f}: delta chi2 = {chi2_fixed(area, mean, err, a1, False) - base:8.2f}"
                  f" (a0 free), {chi2_fixed(area, mean, err, a1, True) - base3:8.2f} (a0 and constant free)")
print("ALL EXACT CHECKS PASSED" if ok else "CHECK FAILED")
sys.exit(0 if ok else 1)
