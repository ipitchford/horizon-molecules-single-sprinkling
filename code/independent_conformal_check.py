"""Independent flat-coordinate tests of spacelike and null curvature jets.

The causal order and sides stay fixed as the whole Poisson intensity changes.
The cone moments below integrate directly in original conformal coordinates.
"""
import sys as _sys
_FAILED = []
def check(condition, label):
    """Record a failed check; the script exits with status 1 at the end (works under python -O)."""
    if not condition:
        _FAILED.append(label)
        print("CHECK FAILED:", label)

import sympy as sp
u, w, xi = sp.symbols('u w xi', real=True)
rat=sp.Rational
circle=w**2-(xi-u)**2
q=(1-u)**3*(5+3*u)/16

def cone_moment(integrand, far):
    # w is affine slice time since the anchor, measured in units of its depth.
    top = w-1 if far else u+w
    wmin=(1+u)/2 if far else 0
    section=sp.integrate(integrand*circle,(xi,u-w,top))
    return sp.factor(3*sp.integrate(section,(w,wmin,1)))

check(cone_moment(1,True)==sp.factor(q), "independent_conformal_check.py:19")
check(cone_moment(1,False)==1, "independent_conformal_check.py:20")
print('Conformal jets of total and far-side cone volumes, stripping kappa*s**5')
def average_angular(expr):
    poly=sp.Poly(expr,u)
    return sum(2*c/(k+1) for (k,),c in poly.terms() if k%2==0)
def coefficients(jac, far, full, n):
    integrand=jac*q**n+n*far*q**(n-1)-(n+rat(3,4))*full*q**n
    return sp.rf(rat(3,4),n)/sp.factorial(n)*average_angular(integrand)

# Formula in independent (t,x) coordinates -- no changes of anchor chart.
for label,jet,anchor in [('alpha',4*(w-1),-4),('beta',4*xi,4*u)]:
    full=cone_moment(jet,False)
    far=cone_moment(jet,True)
    print(label,'full =',full,' far =',far)
    print('normalised rows n=1,...,4:',[coefficients(anchor,far,full,n) for n in range(1,5)])

# Independent third calibration. Vary only the spatial boundary cap, t=gamma*x^2/2.
# In original Minkowski coordinates the cap derivative is a Euclidean ball moment.
cap_shape = 1-(xi-u)**2
normal_full=sp.factor(sp.Rational(3,2)*sp.integrate(xi**2*cap_shape,(xi,u-1,u+1)))
normal_far=sp.factor(sp.Rational(3,2)*sp.integrate(xi**2*cap_shape,(xi,u-1,0)))
# Barton et al., accepted version (5.29), (5.34), time reversal and gamma=-2a.
check(sp.factor(normal_full-rat(2,5)*(1+5*u**2))==0, "independent_conformal_check.py:42")
check(sp.factor(normal_far-q*4*(1-u)*(4+u)/(5*(5+3*u)))==0, "independent_conformal_check.py:43")
print('normal slice K11, full and far',normal_full,normal_far)

# Compare all three independent geometric experiments to the general jet calculation
# through an integration-by-parts identity valid for every positive integer n.
import contextlib
import io
import runpy
from pathlib import Path
with contextlib.redirect_stdout(io.StringIO()):
    general=runpy.run_path(str(Path(__file__).with_name('curvature_rank.py')))
target_rows=[]
for name,true_jet,term,anchor in [('alpha',(1,2,2),4*(w-1),-4),('beta',(0,0,2),4*xi,4*u),('normal',(1,0,0),None,0)]:
    far,full = (normal_far,normal_full) if term is None else (cone_moment(term,True),cone_moment(term,False))
    def predicted_component(name):
        values = [sp.sympify(value).subs(general['u'], u) for value in general[name]]
        return sum(weight*value for weight, value in zip(true_jet, values))
    gen_j, gen_b, gen_v = [predicted_component(name) for name in ('jac', 'plus', 'full')]
    dj,db,dv=anchor-gen_j,far-gen_b,full-gen_v
    G=sp.factor((db-dv*q)/sp.diff(q,u))
    check(sp.factor(sp.diff(G,u)-(dj-rat(3,4)*dv)) == 0, "independent_conformal_check.py:63")
    check(G.subs(u,-1)==G.subs(u,1)==0, "independent_conformal_check.py:64")
    vals=sp.Matrix([coefficients(anchor,far,full,n) for n in range(1,5)])
    check(vals==general['M'][:,1:]*sp.Matrix(true_jet), "independent_conformal_check.py:66")
    target_rows.append(vals)
    print('all-n integrated identity for',name,'boundary primitive G:',G)
print('Direct geometric test matrix, rows n=1..4; cols alpha,beta,normal gamma:')
print(sp.Matrix.hstack(*target_rows))

if _FAILED:
    _sys.exit(1)
print("ALL CHECKS PASSED")
