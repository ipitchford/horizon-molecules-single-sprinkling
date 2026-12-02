"""Joint 4D covariance and optimal unbiased linear area estimator for H1,H2,H3.

Uses identical geometry to palm4.py. The two depth orderings are averaged
when different scores m,n are paired. Runs all nine covariance entries on
the same scrambled grid to retain uncertainty correlations.
"""
import argparse
import json
from math import factorial,gamma,pi,sqrt
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.stats import qmc
from palm4 import plus_overlap


def coefficients():
    t,w=leggauss(8)
    # Polynomial degree 4n <= 12, so this Gauss rule is exact up to floating point.
    f=(1-t)**3*(5+3*t)/16
    return np.array([gamma(n+.5)*np.dot(w,f**n)/(4*sqrt(pi/3)*factorial(n))
                     for n in range(1,4)])


def matrix_integrand(samples,nodes,weights):
    r,u,v,ell=samples.T
    u,v=2*u-1,2*v-1
    xq=r*v
    dx2=(u-xq)**2
    lo=np.maximum(0,(1-r)**2-dx2)
    hi=np.maximum(0,(1+r)**2-dx2)
    sep=np.sqrt(lo+(hi-lo)*ell)
    d=np.sqrt(dx2+sep**2)
    w=np.maximum(0,1+r-d)
    common=pi/(24*d)*((d*d-(1-r)**2)*w**3+d*w**4/2)
    tot=pi/3*(1+r**4)
    union=tot-common
    a=pi/48*(1-u)**3*(5+3*u)
    b=pi/48*(r-xq)**3*(5*r+3*xq)
    c=plus_overlap(r,u,xq,sep,d,nodes,weights)
    pa,pb=a-c,b-c
    ans=np.zeros((3,3))
    for m in range(1,4):
        for n in range(1,m+1):
            base=(a**m*b**n+a**n*b**m)*.5*gamma(m+n+1.5)/(factorial(m)*factorial(n)*tot**(m+n+1.5))
            joint=np.zeros_like(base)
            for j in range(min(n,m)+1):
                degree=n+m-j
                monomial=(pa**(m-j)*pb**(n-j)+pa**(n-j)*pb**(m-j))/2
                joint+=monomial*c**j*gamma(degree+1.5)/(factorial(m-j)*factorial(n-j)*factorial(j)*union**(degree+1.5))
            ans[m-1,n-1]=np.sum(2*pi*r*((hi-lo)*joint-hi*base))
            ans[n-1,m-1]=ans[m-1,n-1]
    return ans


def run(exponent,reps,order,seed):
    a=coefficients()
    h,w=leggauss(order); h=(1+h)/2; w=w/2
    matrices=[]
    for i in range(reps):
        points=qmc.Sobol(4,scramble=True,seed=seed+i).random_base2(exponent)
        off=sum(matrix_integrand(points[j:j+512],h,w) for j in range(0,len(points),512))/len(points)
        matrices.append(off+np.diag(a))
    sigma=np.mean(matrices,axis=0)
    unconstrained=np.linalg.solve(sigma,a)
    var=1/(a@unconstrained)
    return dict(exponent=exponent,replications=reps,gauss_order=order,seed=seed,
                a=a.tolist(),sigma=sigma.tolist(),
                sigma_se=(np.std(matrices,axis=0,ddof=1)/sqrt(reps)).tolist(),
                weights=(var*unconstrained).tolist(),scaled_area_variance=var,
                single_count_scaled_area_variance=sigma[0,0]/a[0]**2,
                all_scrambles=[m.tolist() for m in matrices])


if __name__=='__main__':
    p=argparse.ArgumentParser()
    for key,default in [('exponent',14),('replications',16),('order',16),('seed',467521)]:
        p.add_argument('--'+key,type=int,default=default)
    args=p.parse_args()
    print(json.dumps(run(args.exponent,args.replications,args.order,args.seed),indent=2))
