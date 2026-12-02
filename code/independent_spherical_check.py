"""Checks the spherical null-expansion term with an exact ball intersection (SymPy)."""
import sys as _sys
_FAILED = []
def check(condition, label):
    """Record a failed check; the script exits with status 1 at the end (works under python -O)."""
    if not condition:
        _FAILED.append(label)
        print("CHECK FAILED:", label)

import sympy as sp
s, t, r = sp.symbols("s t r", positive=True)
x, u = sp.symbols("x u", real=True)
big = r-t
small = s-t
distance = r+x
lens = sp.pi*(big+small-distance)**2*(distance**2+2*distance*(big+small)-3*(big-small)**2)/(12*distance)
volume = sp.factor(sp.integrate(lens,(t,0,(s-x)/2)))
target = sp.pi*(s-x)**3*(5*r*s+3*r*x-2*s**2+s*x+x*x)/(48*(r+x))
check(sp.factor(volume-target)==0, "independent_spherical_check.py:11")
f=(1-u)**3*(5+3*u)/16
one_over_r=sp.symbols("one_over_r")
relative=sp.factor(target.subs({x:u*s,r:1/one_over_r})/(sp.pi*s**4*f/3))
check(sp.factor(sp.diff(relative,one_over_r).subs(one_over_r,0)+2*s*(1+u)**2/(5+3*u))==0, "independent_spherical_check.py:15")
c=sp.pi/3
print("n   volume-only coefficient    full coefficient")
for n in range(1, 8):
    lens_factor=sp.cancel(-2*n*f**n*(1+u)**2/(5+3*u))
    measure_factor=2*u*f**n
    volume_only=sp.integrate(lens_factor,(u,-1,1))
    measure=sp.integrate(measure_factor,(u,-1,1))
    check(measure == 6*volume_only, "independent_spherical_check.py:23")
    common=c**(-sp.Rational(3,4))*sp.gamma(n+sp.Rational(3,4))/(4*sp.sqrt(2)*sp.factorial(n))
    print(n,float(volume_only*common),float((volume_only+measure)*common))

if _FAILED:
    _sys.exit(1)
print("ALL CHECKS PASSED")
