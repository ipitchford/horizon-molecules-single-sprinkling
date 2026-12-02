"""First-response covariance per unit cut area for Barton H1 and H2.

The four-dimensional unit-intensity tangent uses horizon t+b=0, cut t=0.
All integrations are deterministic Gauss-Legendre quadratures. The anchor
normal-coordinate integral is polynomial of degree at most ten.
"""
import argparse
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss


def rule(order):
    nodes, weights = leggauss(order)
    return (1.0 + nodes) / 2.0, weights / 2.0


def plus_volume(s, a):
    return (pi / 48.0) * (s + a)**3 * (5.0 * s - 3.0 * a)


def normalisers():
    # Integral of the flat angular fraction to the first two powers.
    from math import factorial, gamma
    fractions, weights = rule(8)
    a = 2 * fractions - 1
    fraction = plus_volume(1.0, a) / (pi / 3.0)
    return np.array([gamma(n + 0.5) / (4 * sqrt(pi / 3.0) * factorial(n))
                     * np.dot(2 * weights, fraction**n) for n in (1, 2)])


def covariance(order, cutoff):
    t, wt = rule(order)
    # Six nodes integrate degree eleven exactly.
    u, wu = rule(6)
    matrix = np.zeros((2, 2))
    response_integrals = np.zeros(2)
    kappa = pi / 3
    for r, weight_r in zip(cutoff * t, cutoff * wt):
        end = 2 * cutoff - r
        for low, high in ((-end, -r), (-r, r), (r, end)):
            b = low + (high - low) * t
            weight_b = (high - low) * wt
            # Variables of array blocks are b (inserted normal position),
            # s (anchor depth), a (anchor normal position).
            lower_s = np.maximum(r, (abs(b) + r) / 2.0)
            s = lower_s[:, None] + (cutoff - lower_s[:, None]) * t
            weight_s = (cutoff - lower_s[:, None]) * wt
            lower_a = np.maximum(-s, b[:, None] - (s - r))
            upper_a = np.minimum(s, b[:, None] + (s - r))
            width_a = (upper_a - lower_a)[:, :, None]
            a = lower_a[:, :, None] + width_a * u
            disk = pi * ((s[:, :, None] - r)**2 - (b[:, None, None] - a)**2)
            v = plus_volume(s[:, :, None], a)
            common = (disk * width_a * wu *
                      (weight_s * np.exp(-kappa * s**4))[:, :, None])
            in_plus = (b > r)[:, None, None]
            own_v = plus_volume(r, b)
            own = (abs(b) < r) * np.exp(-kappa * r**4)
            g = np.stack([own * own_v + np.sum(common * (in_plus - v), axis=(1, 2)),
                          own * own_v**2/2 + np.sum(common * (in_plus*v - v**2/2), axis=(1, 2))])
            matrix += (g * (weight_b * weight_r)) @ g.T
            response_integrals += g @ (weight_b * weight_r)
    a = normalisers()
    contrast = np.array([1 / a[0], -1 / a[1]])
    return dict(order=order, depth_cutoff=cutoff, B=matrix.tolist(),
                B_area=float(matrix[0, 0] / a[0]**2),
                B_curvature_contrast=float(contrast @ matrix @ contrast),
                response_integral=response_integrals.tolist(), a=a.tolist(),
                response_check_max_abs_error=float(np.max(abs(response_integrals - a/2))))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', default='first4.json')
    args = parser.parse_args()
    records = [covariance(order, S) for order, S in
               ((16, 3.2), (24, 3.2), (32, 3.2), (48, 3.2), (48, 3.5), (64, 4.0))]
    Path(args.output).write_text(json.dumps(records, indent=2) + '\n')
    print(json.dumps(records[-1], indent=2))


if __name__ == '__main__':
    main()
