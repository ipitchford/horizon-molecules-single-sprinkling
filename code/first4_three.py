"""Three-count extension of first4.py: the first-response matrix B for H1, H2, H3 (d = 4, unit density, per
unit cut area) and the asymptotic variance constants of the two curvature estimators of Theorem 3.

Same quadrature as first4.py (Gauss-Legendre in depth r, inserted normal position b and anchor depth s;
the anchor normal position a is integrated exactly by an 8-point rule, enough for the degree-14
polynomial at n = 3). The estimator of (X, Y) applies rows 2 and 3 of D^{-1} to h(U_1, U_2, U_3), where D
is the 3x3 coefficient matrix of (A, hX, hY) in h^2 E H_n (Theorem 3). Its variance is asymptotic to
r^T B r * A / (rho h^4) for each row r. Float quadrature; refinement differences are printed.
"""
import json
from math import factorial, gamma, pi, sqrt
import numpy as np
from numpy.polynomial.legendre import leggauss

kappa = pi / 3


def rule(order):
    nodes, weights = leggauss(order)
    return (1.0 + nodes) / 2.0, weights / 2.0


def plus_volume(s, a):
    return (pi / 48.0) * (s + a) ** 3 * (5.0 * s - 3.0 * a)


def B_matrix(order, cutoff):
    t, wt = rule(order)
    u, wu = rule(8)
    B = np.zeros((3, 3))
    resp = np.zeros(3)
    for r, weight_r in zip(cutoff * t, cutoff * wt):
        end = 2 * cutoff - r
        for low, high in ((-end, -r), (-r, r), (r, end)):
            b = low + (high - low) * t
            weight_b = (high - low) * wt
            lower_s = np.maximum(r, (abs(b) + r) / 2.0)
            s = lower_s[:, None] + (cutoff - lower_s[:, None]) * t
            weight_s = (cutoff - lower_s[:, None]) * wt
            lower_a = np.maximum(-s, b[:, None] - (s - r))
            upper_a = np.minimum(s, b[:, None] + (s - r))
            width_a = (upper_a - lower_a)[:, :, None]
            a = lower_a[:, :, None] + width_a * u
            disk = pi * ((s[:, :, None] - r) ** 2 - (b[:, None, None] - a) ** 2)
            v = plus_volume(s[:, :, None], a)
            common = disk * width_a * wu * (weight_s * np.exp(-kappa * s ** 4))[:, :, None]
            in_plus = (b > r)[:, None, None]
            own_v = plus_volume(r, b)
            own = (abs(b) < r) * np.exp(-kappa * r ** 4)
            rows = []
            for n in (1, 2, 3):
                rows.append(own * own_v ** n / factorial(n)
                            + np.sum(common * (in_plus * v ** (n - 1) / factorial(n - 1) - v ** n / factorial(n)), axis=(1, 2)))
            g = np.stack(rows)
            B += (g * (weight_b * weight_r)) @ g.T
            resp += g @ (weight_b * weight_r)
    return B, resp


def D_matrix():
    area = gamma(0.5) / (4 * sqrt(kappa))
    curv = gamma(0.75) / (4 * kappa ** 0.75)
    stripped = np.array([[2 / 5, -21 / 50, -21 / 50], [3 / 14, -101 / 400, -81 / 400], [83 / 572, -59 / 320, -107 / 832]])
    return stripped * np.array([area, curv, curv])


def main():
    out = []
    for order, cutoff in ((48, 3.5), (64, 4.0)):
        B, resp = B_matrix(order, cutoff)
        D = D_matrix()
        Dinv = np.linalg.inv(D)
        a = D[:, 0]
        w = np.array([1 / a[0], -1 / a[1], 0.0])
        rX, rY = Dinv[1], Dinv[2]
        vX, vY, cXY = rX @ B @ rX, rY @ B @ rY, rX @ B @ rY
        out.append(dict(order=order, depth_cutoff=cutoff, B=B.tolist(),
                        response_check_max_abs_error=float(np.max(abs(resp - a / 2))),
                        B_contrast_12=float(w @ B @ w), var_constant_X=float(vX), var_constant_Y=float(vY),
                        corr_XY=float(cXY / sqrt(vX * vY)), cond_D=float(np.linalg.cond(D))))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
