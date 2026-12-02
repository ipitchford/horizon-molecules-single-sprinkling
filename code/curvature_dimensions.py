"""Independent angular cubature of cap volumes and curvature fluxes, d=3,5,6.

Compare direct cone slices and moving-boundary integrals to the affine
angular kernels used in the general-dimension proof. No incomplete beta
function, closed cap moment, or symbolic identities are used by the direct
route. All displayed discrepancies are numerical consistency checks.
"""
from math import gamma, pi
import numpy as np
from scipy.special import roots_legendre

def ball(k):
    return pi**(k/2)/gamma(k/2+1)

def run(d,order):
    u,wu=roots_legendre(order)
    nodes,weights=(u+1)/2,wu/2
    norm=ball(d-2)/(ball(d-1)/d)
    m=d-2; a=m/2
    errors=[]; nulls=[]; rows=[]; direct_q=[]
    for uu in u:
        # Depth h and normal coordinate x' of an arbitrary point in the
        # far-side truncated cone. The transverse section is an m-ball.
        hmax=(1-uu)/2
        h=hmax*nodes[:,None]
        xlo=uu-1+h; width=-h-xlo
        xx=xlo+width*nodes[None,:]
        rad2=np.maximum(0,(1-h)**2-(xx-uu)**2)
        frac=norm*hmax*np.dot(weights,(width*rad2**a)@weights)
        direct_q.append(frac)
        def fluxes(lo,hi):
            x=lo+(hi-lo)*nodes
            rr=np.maximum(0,1-(x-uu)**2)
            return norm*(hi-lo)*np.array([np.dot(weights,rr**a*x*x)/2,
                       np.dot(weights,rr**(a+1))/(2*d),0.])
        b=fluxes(uu-1,0);v=fluxes(uu-1,uu+1)
        rr=np.maximum(0,(1-h.ravel())**2-(-h.ravel()-uu)**2)
        b[2]=-norm*hmax*np.dot(weights,rr**(a+1))/(2*d)
        j=np.array([0.,-1-uu,uu])
        R=np.array([-(d+4)/(2*(d+1))-uu/(d+1),
                    -(2*d+5)/(2*(d+1))-(d+2)*uu/(d+1),(d+3)*uu/(d+2)])
        rows.append((b,v,j,R))
    q=np.array(direct_q)
    b,v,j,R=(np.stack(cols) for cols in zip(*rows))
    for n in [1,2,3,4,7]:
        raw=wu@((j-(n+3/d)*v)*q[:,None]**n+n*b*q[:,None]**(n-1))
        integrated=wu@(R*q[:,None]**n)
        direction=np.array([-(2*d+5),d+4,d+2])
        errors.append(float(np.max(np.abs(raw-integrated))))
        nulls.append(float(abs(raw@direction)))
        print(f'd={d} n={n} direct={raw} max_diff={errors[-1]:.3g} '
              f'null_residual={nulls[-1]:.3g}')
    return max(errors),max(nulls)

if __name__=='__main__':
    for d in [3,5,6]:
        for order in [64,128]:run(d,order)
