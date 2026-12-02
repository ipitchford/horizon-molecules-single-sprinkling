"""Exact first-order horizon-molecule coefficients in d = 4, from the volume expansions printed by
Barton et al. (2019, arXiv:1909.08620), with and without the tubular (normal-coordinate) Jacobian.

Barton's first-order constants are determined from three flat-spacetime set-ups (their Sec. 5.2).
For each, their equations give the first-order changes of the full capped-cone volume V and of the
far-side volume V_+ (eqs. 5.6, 5.12, 5.29, 5.34, 5.47). Their local integral (4.21)-(4.22) uses unit
volume density in the normal plane. The anchors are integrated over a tubular neighbourhood of the cut
J, whose volume density per unit area of J is 1 - <H, x> + O(x^2), with H the mean-curvature vector of J
and x the normal displacement. This script evaluates both versions exactly:
  * without the Jacobian it must reproduce Barton's printed values (5.14)-(5.16), (5.38)-(5.40), (5.51)-(5.53);
  * with the Jacobian it gives the corrected constants in Barton's basis (K, K11, theta).
It then converts to the basis (K11, K_par, Theta) of the manuscript (K_par = K - K11, Theta = sqrt(2) theta)
and checks the result against the coefficient rows of the manuscript's four-dimensional theorem.
Exit status 0 only if every check passes (no use of assert; safe under python -O).
"""
import sys
import sympy as sp

u = sp.symbols("u", real=True)
kappa = sp.pi / 3
f0 = (1 - u) ** 3 * (5 + 3 * u) / 16          # flat far-side fraction of the capped cone, V_+ / V


def coefficient(n, g, phi, psi):
    """First-order coefficient of l * (parameter) in I_n for V_+ = Vt_+ (1 + p X0 g(u)),
    V = Vt (1 + p X0 phi(u)), Jacobian 1 + p X0 psi(u), with X1 = u X0 and |u| < 1."""
    a1 = sp.integrate(sp.expand(sp.cancel(f0 ** n * (psi + n * g))), (u, -1, 1))
    a2 = sp.integrate(sp.expand(sp.cancel(f0 ** n * phi)), (u, -1, 1))
    pref = kappa ** n / sp.factorial(n) / 4
    return sp.nsimplify(0) + pref * (kappa ** (-(n + sp.Rational(3, 4))) * sp.gamma(n + sp.Rational(3, 4)) * a1
                                     - kappa ** (-(n + sp.Rational(3, 4))) * sp.gamma(n + sp.Rational(7, 4)) * a2)


def setups(n, with_jacobian):
    # b1 set-up: Sigma X0 = a R^2, H: X0 = -X1 (K = -4a, K11 = 0, theta = 0). J has mean-curvature vector
    # 4a(1,-1); the tubular density is 1 + 4a(X0 + X1) = 1 + 4a X0 (1 + u).
    g1 = -8 * (8 + 9 * u + 3 * u ** 2) / (5 * (5 + 3 * u))          # eq. (5.12)
    phi1 = sp.Rational(-8, 5)                                          # eq. (5.6) with d = 4
    psi1 = 4 * (1 + u) if with_jacobian else 0
    c1 = coefficient(n, g1, phi1, psi1)          # coefficient of a
    b1 = c1 / (-4)                               # K = -4a
    # b2 set-up: Sigma X0 = a X1^2 (K = K11 = -2a); J is flat, density 1.
    g2 = -8 * (1 - u) * (4 + u) / (5 * (5 + 3 * u))                   # eq. (5.34)
    phi2 = -4 * (1 + 5 * u ** 2) / 5                                   # eq. (5.29)
    c2 = coefficient(n, g2, phi2, 0)
    b2 = c2 / (-2) - b1                          # b1 K + b2 K11 with K = K11 = -2a
    # b3 set-up: Sigma X0 = 0, H the past cone of (r, -r, 0): J is a sphere of radius r, theta = sqrt(2)/r.
    g3 = -2 * (1 + u) ** 2 / (5 + 3 * u)                               # eq. (5.47), parameter 1/r
    psi3 = 2 * u if with_jacobian else 0                               # shell factor (1 + X1/r)^2
    c3 = coefficient(n, g3, 0, psi3)
    b3 = c3 / sp.sqrt(2)
    return [sp.simplify(b1), sp.simplify(b2), sp.simplify(b3)]


printed = {1: (-0.0355127, -0.0887817, -0.0209261), 2: (-0.019236, -0.0554886, -0.0165665),
           3: (-0.0132319, -0.0413319, -0.0136321)}
cf = sp.gamma(sp.Rational(3, 4)) / (4 * kappa ** sp.Rational(3, 4))
# Manuscript rows (stripped by cf) in the basis (K11, K_par): Theorem 3 matrix, columns hX, hY,
# where X = int(K11 + 13 Theta/6), Y = int(K_par - 4 Theta/3).
rows = {1: (sp.Rational(-21, 50), sp.Rational(-21, 50)), 2: (sp.Rational(-101, 400), sp.Rational(-81, 400)),
        3: (sp.Rational(-59, 320), sp.Rational(-107, 832))}
ok = True
print("n | Barton printed (b1,b2,b3) | reproduced without Jacobian | corrected with Jacobian | corrected (b1, b2, b3/sqrt2) / cf, exact")
def exact(x):
    """Exact simplification (gamma recurrences, radicals); no numerical identification."""
    return sp.radsimp(sp.simplify(sp.gammasimp(sp.expand_func(x))))
for n in (1, 2, 3):
    old = setups(n, False)
    new = setups(n, True)
    oldf = [float(x) for x in old]
    newf = [float(x) for x in new]
    rep = all(abs(oldf[i] - printed[n][i]) <= 6e-7 for i in range(3))
    ok &= rep
    ex = [exact(new[0] / cf), exact(new[1] / cf), exact(new[2] / (sp.sqrt(2) * cf))]
    if not all(e.is_Rational for e in ex):
        ok = False; print("  corrected coefficients / cf are not rational: FAIL", ex)
    print(n, printed[n], [round(x, 10) for x in oldf], [round(x, 10) for x in newf], ex, "reproduced" if rep else "MISMATCH")
    # exact consistency: K11 total coefficient b1 + b2 unchanged; theta coefficient multiplied by 7
    if exact((old[0] + old[1] - new[0] - new[1]) / cf) != 0:
        ok = False; print("  b1+b2 changed: FAIL")
    if exact((new[2] - 7 * old[2]) / cf) != 0:
        ok = False; print("  theta factor is not 7: FAIL")
    # manuscript basis: K11 coefficient = b1 + b2, K_par = b1, Theta = b3 / sqrt(2) (exact comparison)
    X, Y = rows[n]
    ms = [X, Y, sp.Rational(13, 6) * X - sp.Rational(4, 3) * Y]
    mine = [ex[0] + ex[1], ex[0], ex[2]]
    same = all(sp.simplify(ms[i] - mine[i]) == 0 for i in range(3))
    print("  manuscript rows / cf (K11, K_par, Theta):", ms, "identical" if same else "DIFFERENT")
    if not same:
        ok = False; print("  manuscript rows: FAIL")
print("ALL CHECKS PASSED" if ok else "CHECK FAILED")
sys.exit(0 if ok else 1)
