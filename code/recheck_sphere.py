"""Independent spherical-cap integration in the time-reversed four-dimensional model.

A fixed-time section is the intersection of two spatial three-balls. The
volume is the sum of two elementary spherical caps. This check evaluates
the mean per unit cut area without using the paper's averaged-lens formula.
"""
from math import factorial, gamma, pi, sqrt
from numpy.polynomial.legendre import leggauss
import numpy as np


def compute(radius, order=48):
    z, w = leggauss(order)
    u = z[None,:,None]
    s = 3.5 * (1 + z[:,None,None]) / 2
    a = s * u
    t_max = (s - a) / 2
    t = t_max * (1 + z[None,None,:]) / 2
    q, Q, D = s - t, radius - t, radius + a
    overlap = s - a - 2 * t
    hq = overlap * (2*Q - overlap)/(2*D)
    hQ = overlap * (2*q - overlap)/(2*D)
    # Prism slices vary in time, so integrate the spatial lens over time.
    lens = pi * (hq**2*(q - hq/3) + hQ**2*(Q - hQ/3))
    Vplus = np.sum(lens*t_max*w[None,None,:]/2,axis=2)
    vol = pi*s[:,:,0]**4/3
    outer = (1 + a[:,:,0]/radius)**2 * (3.5/2)*s[:,:,0]*w[:,None]*w[None,:]
    result = []
    for n in (1,2):
        f=(1-z)**3*(5+3*z)/16
        flat = gamma(n+.5)*np.dot(w,f**n)/(4*sqrt(pi/3)*factorial(n))
        per_area = np.sum(outer*np.exp(-vol)*Vplus**n/factorial(n))
        result.append(radius*(per_area-flat))
    return np.array(result)


if __name__ == '__main__':
    for radius in (16,32,64,128,256,512,1024,2048):
        a=compute(radius)
        b=compute(2*radius)
        print(f'{radius:>4} scaled drift = {a}, Richardson drift = {2*b-a}')
