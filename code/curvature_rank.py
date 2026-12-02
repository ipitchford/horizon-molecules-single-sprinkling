"""Exact 4D rank of the flat tangent mean and the three first-curvature jets."""
import sys as _sys
_FAILED = []
def check(condition, label):
    """Record a failed check; the script exits with status 1 at the end (works under python -O)."""
    if not condition:
        _FAILED.append(label)
        print("CHECK FAILED:", label)

import sympy as S
u,x=S.symbols('u x')
R2=1-(x-u)**2
P=S.Poly
Q=S.Rational
# All first variations below divided by kappa=pi/3; normalised s=1.
q=(1-u)**3*(5+3*u)/16
def primitive(poly,top):return S.integrate(poly,x).subs(x,top)-S.integrate(poly,x).subs(x,u-1)
slice1=Q(3,2)*x**2*R2
slice2=Q(3,8)*R2**2
full=[S.expand(primitive(f,u+1)) for f in (slice1,slice2)]+[S.Integer(0)]
plus=[S.expand(primitive(f,0)) for f in (slice1,slice2)]+[-(1-u)**3*(1+u)**2/16]
jac=[S.Integer(0),-1-u,u]
def I(f):
    return sum(2*c/(k+1) for (k,),c in P(f,u).terms() if k%2==0)
rows=[]
for n in range(1,5):
    fac=S.factorial(n)
    mean=S.rf(Q(1,2),n)/fac*I(q**n)
    curvature=[S.rf(Q(3,4),n)/fac*I(j*q**n+n*b*q**(n-1)-(n+Q(3,4))*v*q**n)
               for j,b,v in zip(jac,plus,full)]
    rows.append([mean,*curvature])
M=S.Matrix(rows)
print('Columns stripped respectively of positive factors Gamma(1/2)/(4*kappa^(1/2)) and Gamma(3/4)/(4*kappa^(3/4)) for each of the remaining three.')
print(M)
print('Determinant =',M.det())
print('rank=',M.rank())
D=S.diag(S.gamma(Q(1,2))/(4*(S.pi/3)**Q(1,2)), *([S.gamma(Q(3,4))/(4*(S.pi/3)**Q(3,4))]*3))
full_matrix=M*D
print('Physical matrix:')
print(full_matrix.evalf(10))
print('singular values, unnormalised units:')
import numpy as np
mat=np.array(full_matrix.evalf(16),float)
print(np.linalg.svd(mat,compute_uv=False))

null_direction=(-13,8,6)
jstar,bstar,vstar=[sum(a*b for a,b in zip(null_direction,cols)) for cols in [jac,plus,full]]
G=(u**2-1)*(13*u-2)/2
check(S.expand(G*S.diff(q,u)-(bstar-vstar*q))==0, "curvature_rank.py:41")
check(S.expand(S.diff(G,u)-(jstar-Q(3,4)*vstar))==0, "curvature_rank.py:42")
check(G.subs(u,-1)==G.subs(u,1)==0, "curvature_rank.py:43")
check(M[:3,:3].det()==Q(307,11440000), "curvature_rank.py:44")
print('For every n>=1 the directional integrand is d/du(G*q**n), G=',G)
print('Rank-three minor =',M[:3,:3].det())

if _FAILED:
    _sys.exit(1)
print("ALL CHECKS PASSED")
