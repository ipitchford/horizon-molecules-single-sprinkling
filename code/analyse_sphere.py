"""Summarise the direct Poisson simulations of horizon molecules at an expanding null sphere in
four-dimensional Minkowski space (sphere4.cpp), and compare with the first-order theory.

Geometry: null sphere |x| = R + t (far side: interior), cut r = R at t = 0, unit density (lengths in units
of the discreteness length). Two slices:
  flat       t = 0                                  (K11 = K_par = 0, Theta = 2/R)
  hyperboloid t = sqrt(a^2+r^2) - sqrt(a^2+R^2), a=3R (K11 = 1/a, K_par = 2/a, Theta = 2(sqrt(a^2+R^2)+R)/(aR))
For each R the per-area statistic y_n = (H_n/A - a_n) R estimates the first-order coefficient beta_n plus
O(1/R). We fit y_n = beta_n + gamma_n / R by weighted least squares across R and compare beta_n with
  corrected: c_n = cf * (r11 K11 + rpar K_par + rTheta Theta) * R   (manuscript Theorem, rows below)
  Barton   : the same with Barton's printed constants (K11: b1+b2, K_par: b1, Theta: b3/sqrt 2).
Thinned statistics U_n(p), p = 1/2, 1/4, have mean equal to that of H_n at density p, i.e. length unit
h = p^(-1/4); we fit (h^2 U_n/A - a_n) R/h = beta_n + gamma_n h/R.
A sensitivity fit adds a term in (h/R)^2.
We also report the smoothed curvature contrast C_hat = h (U_1/a_1 - U_2/a_2) (h = 1 for the raw counts),
whose mean tends to C_w = sum_n w_n (first-order coefficient of H_n) with w = (1/a_1, -1/a_2).
Hyperboloid output also gives the implied coefficient of K_par for H_1.
Usage: analyse_sphere.py flat CSV... | analyse_sphere.py hyper CSV...  (prints a JSON summary)
"""
import json
import sys
from math import gamma, pi, sqrt
import numpy as np

kap = pi / 3
cf = gamma(0.75) / (4 * kap ** 0.75)
a = {1: sqrt(3) / 10, 2: 3 * sqrt(3) / 56, 3: 83 * sqrt(3) / 2288}
rows = {1: (-21 / 50, -21 / 50), 2: (-101 / 400, -81 / 400), 3: (-59 / 320, -107 / 832)}  # (X, Y) columns
barton = {1: (-0.0355127, -0.0887817, -0.0209261), 2: (-0.019236, -0.0554886, -0.0165665),
          3: (-0.0132319, -0.0413319, -0.0136321)}


def curvatures(kind, R):
    if kind == "flat":
        return 0.0, 0.0, 2.0 / R
    A_ = 3.0 * R
    return 1.0 / A_, 2.0 / A_, 2.0 * (sqrt(A_ * A_ + R * R) + R) / (A_ * R)


def predicted(kind, n, R=1.0):
    k11, kpar, th = curvatures(kind, R)
    X, Y = rows[n]
    new = cf * (X * k11 + Y * kpar + (13 / 6 * X - 4 / 3 * Y) * th) * R
    b1, b2, b3 = barton[n]
    old = ((b1 + b2) * k11 + b1 * kpar + b3 / sqrt(2) * th) * R
    return new, old


def wls(xs, ys, ses):
    D = np.column_stack((np.ones_like(xs), xs)) / ses[:, None]
    cov = np.linalg.inv(D.T @ D)
    est = cov @ (D.T @ (ys / ses))
    chi2 = float(np.sum(((ys - (est[0] + est[1] * xs)) / ses) ** 2))
    return est, cov, chi2


def main():
    kind, files = sys.argv[1], sys.argv[2:]
    if kind not in ("flat", "hyper") or not files:
        print(__doc__); return 2
    data = {}
    for f in files:
        arr = np.genfromtxt(f, delimiter=",", names=True)
        R = float(arr["R"][0])
        data[R] = arr
    out = {"geometry": kind, "radii": {}, "fits": {}, "contrast": {}}
    Cw_coef = sum(w * predicted(kind, n)[0] for n, w in ((1, 1 / a[1]), (2, -1 / a[2])))
    for R, arr in sorted(data.items()):
        A = 4 * pi * R * R
        out["radii"][str(R)] = {"realisations": int(len(arr))}
    for label, p, cols in (("raw", 1.0, ("H1", "H2", "H3")), ("p=1/2", 0.5, ("U1_p2", "U2_p2", "U3_p2")),
                           ("p=1/4", 0.25, ("U1_p4", "U2_p4", "U3_p4"))):
        h = p ** -0.25
        res = {}
        for n, col in zip((1, 2, 3), cols):
            xs, ys, ses = [], [], []
            for R, arr in sorted(data.items()):
                A = 4 * pi * R * R
                v = (h * h * arr[col] / A - a[n]) * R / h
                xs.append(h / R); ys.append(v.mean()); ses.append(v.std(ddof=1) / sqrt(len(v)))
            est, cov, chi2 = wls(np.array(xs), np.array(ys), np.array(ses))
            # sensitivity: add a quadratic term in h/R
            xq = np.array(xs); Dq = np.column_stack((np.ones_like(xq), xq, xq * xq)) / np.array(ses)[:, None]
            covq = np.linalg.inv(Dq.T @ Dq); estq = covq @ (Dq.T @ (np.array(ys) / np.array(ses)))
            new, old = predicted(kind, n)
            res[f"n={n}"] = {"per_radius_mean": [round(y, 5) for y in ys], "per_radius_se": [round(s, 5) for s in ses],
                             "beta_fit": round(float(est[0]), 5), "beta_se": round(float(np.sqrt(cov[0, 0])), 5),
                             "chi2": round(chi2, 2), "dof": len(xs) - 2,
                             "beta_corrected": round(new, 5), "beta_barton": round(old, 5),
                             "z_corrected": round(float((est[0] - new) / np.sqrt(cov[0, 0])), 2),
                             "z_barton": round(float((est[0] - old) / np.sqrt(cov[0, 0])), 2),
                             "beta_fit_quadratic": round(float(estq[0]), 5), "beta_se_quadratic": round(float(np.sqrt(covq[0, 0])), 5),
                             "z_corrected_quadratic": round(float((estq[0] - new) / np.sqrt(covq[0, 0])), 2)}
        out["fits"][label] = res
        con = {}
        for R, arr in sorted(data.items()):
            A = 4 * pi * R * R
            c1, c2 = cols[0], cols[1]
            C = h * (arr[c1] / a[1] - arr[c2] / a[2])
            target = Cw_coef * A / R
            con[str(R)] = {"mean_over_target": round(float(C.mean() / target), 4),
                           "se_over_target": round(float(C.std(ddof=1) / sqrt(len(C)) / target), 4),
                           "var_per_area": round(float(C.var(ddof=1) / A), 4),
                           "sd_over_target_single_realisation": round(float(C.std(ddof=1) / target), 3)}
        out["contrast"][label] = con
    if kind == "hyper":
        # Implied coefficient of K_par for H_1: subtract the corrected K11 and Theta parts (both tested
        # separately, Theta by the flat-slice run) and divide by K_par R = 2/3.
        k11, kpar, th = curvatures(kind, 1.0)
        X, Y = rows[1]
        rest = cf * (X * k11 + (13 / 6 * X - 4 / 3 * Y) * th)
        out["implied_K_par_coefficient_H1"] = {
            lab: {"value": round((out["fits"][lab]["n=1"]["beta_fit"] - rest) / kpar, 4),
                  "se": round(out["fits"][lab]["n=1"]["beta_se"] / kpar, 4)} for lab in out["fits"]}
        out["K_par_coefficient_H1_corrected"] = round(cf * Y, 5)
        out["K_par_coefficient_H1_barton"] = barton[1][0]
    out["C_w_per_A_over_R_corrected"] = round(Cw_coef, 6)
    out["C_w_per_A_over_R_barton"] = round(sum(w * predicted(kind, n)[1] for n, w in ((1, 1 / a[1]), (2, -1 / a[2]))), 6)
    print(json.dumps(out, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
