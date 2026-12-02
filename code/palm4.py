"""Scale-integrated two-Palm calculation of Var(H1) per area in d=4.

Dependencies: numpy, scipy. CLI selects scrambled Sobol sample exponent,
independent scrambles, Gauss--Legendre order per geometric dimension, and seed.
The one-Palm diagonal is exact. The cubature error is empirical; comparison of
different quadrature orders assesses the systematic error of the lens integral.
"""
import argparse
import json
from math import gamma, pi, sqrt
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.stats import qmc


def lens(a, b, sep):
    """Area of intersection of two discs, including containment and tangency."""
    sep = np.broadcast_to(sep, a.shape)
    overlap = np.zeros_like(a)
    inside = sep <= np.abs(a - b)
    overlap[inside] = np.pi * np.minimum(a[inside], b[inside])**2
    lens_mask = (~inside) & (sep < a + b)
    d, x, y = sep[lens_mask], a[lens_mask], b[lens_mask]
    # Zero radii always fall outside lens_mask.
    c1 = np.clip((d*d + x*x-y*y)/(2*d*x), -1, 1)
    c2 = np.clip((d*d + y*y-x*x)/(2*d*y), -1, 1)
    disc = np.maximum(0,(-d+x+y)*(d+x-y)*(d-x+y)*(d+x+y))
    overlap[lens_mask] = x*x*np.arccos(c1)+y*y*np.arccos(c2)-np.sqrt(disc)/2
    return overlap


def plus_overlap(r, u, xq, b, d, nodes, weights):
    """Volume of the intersection of both truncated cones with x'<-h."""
    r,u,xq,b,d = [x[:,None,None] for x in (r,u,xq,b,d)]
    low = np.maximum(u-1,xq-r)
    top = np.maximum(0,np.minimum(np.minimum(r,-low/2),(1+r-d)/2))
    h = top*nodes[None,:,None]
    width = np.maximum(0,-2*h-low)
    x = h+low+width*nodes[None,None,:]
    rp = np.sqrt(np.maximum(0,(1-h)**2-(x-u)**2))
    rq = np.sqrt(np.maximum(0,(r-h)**2-(x-xq)**2))
    integrals = top*width*lens(rp,rq,b)
    return np.einsum('ijk,j,k->i',integrals,weights,weights)


def covariance_integrand(samples, nodes, weights):
    r, u, v, ell = samples.T
    u, v = 2*u-1, 2*v-1
    xq = r*v
    # Uniformly sample squared transverse separation in the actual overlap disk.
    b2max = np.maximum(0, (1+r)**2 - (u-xq)**2)
    b2c = np.maximum(0, (1-r)**2 - (u-xq)**2)
    b = np.sqrt(b2c+(b2max-b2c)*ell)
    d = np.sqrt(b*b+(u-xq)**2)
    endpoints = d <= 1-r
    vp = pi/3
    vq = vp*r**4
    a = pi/48 * (1-u)**3 * (5+3*u)
    bvol = pi/48 * (r-xq)**3 * (5*r+3*xq)
    total = vp+vq
    baseline = a*bvol*gamma(3.5)/total**3.5
    joint = np.zeros_like(r)
    mask = ~endpoints
    if np.any(mask):
        dist, ratio = d[mask], r[mask]
        w=np.maximum(0,1+ratio-dist)
        common=pi/(24*dist)*((dist**2-(1-ratio)**2)*w**3+dist*w**4/2)
        w_union = total[mask]-common
        c = plus_overlap(ratio,u[mask],xq[mask],b[mask],dist,nodes,weights)
        joint[mask]=((a[mask]-c)*(bvol[mask]-c)*gamma(3.5)/w_union**3.5+
                     c*gamma(2.5)/w_union**2.5)
    # 2 for ordering, 2pi for angle, 4 for u,v, b db=bmax^2 d ell/2,
    # and 1/4 from analytic integration over cone scale.
    return 2*pi*r*((b2max-b2c)*joint-b2max*baseline)


def run(m, reps, order, seed):
    nodes, weights = leggauss(order)
    nodes, weights = (nodes+1)/2, weights/2
    vals=[]
    for i in range(reps):
        samples = qmc.Sobol(4,scramble=True,seed=seed+i).random_base2(m)
        off = np.concatenate([covariance_integrand(samples[j:j+512],nodes,weights)
                              for j in range(0,len(samples),512)]).mean()
        vals.append(float(sqrt(3)/10+off))
    return dict(method="scale-integrated two-Palm kernel", exponent=m, replications=reps,
                gauss_order=order, seed=seed, estimates=vals, mean=float(np.mean(vals)),
                standard_error_across_scrambles=float(np.std(vals,ddof=1)/sqrt(reps)))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    for key, default in [('exponent',13),('replications',12),('order',16),('seed',104729)]:
        parser.add_argument('--'+key,default=default,type=int)
    args=parser.parse_args()
    print(json.dumps(run(args.exponent,args.replications,args.order,args.seed),indent=2))
