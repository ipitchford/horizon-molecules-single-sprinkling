"""Exact conditional-expectation identity on a small embedded causal set."""
import sys as _sys
_FAILED = []
def check(condition, label):
    """Record a failed check; the script exits with status 1 at the end (works under python -O)."""
    if not condition:
        _FAILED.append(label)
        print("CHECK FAILED:", label)

from fractions import Fraction as Q
from itertools import product
from math import comb
# Coordinates (backwards depth, horizon-normal position, transverse position).
# Null boundary x=-u. Parent selection includes anchors with prohibited
# successors, several possible plus successors, and comparable potential anchors.
points=[(Q(u),Q(x),Q(y)) for u,x,y in [
    ('3','-1','0'),('2','-3/2','1/2'),('1','-1/4','0'),
    ('1/2','-1','0'),('1/4','-3/4','1/4'),('1/8','-1/4','0'),
    ('1','-3/2','-1/4'),('3/4','1/2','0')]]
anchors=[i for i,(u,x,y) in enumerate(points) if abs(x)<u]
pos=[x < -u for u,x,y in points]

def future(i,j):
    t,x,y=points[i]; s,a,b=points[j]
    return t>s and (t-s)**2>(x-a)**2+(y-b)**2

cones={i:[j for j in range(len(points)) if future(i,j)] for i in anchors}

def raw(kept,n):
    return sum(kept[i] and sum(kept[j] for j in cones[i])==n and
               all(pos[j] for j in cones[i] if kept[j]) for i in anchors)

def analytic(n,p):
    v=Q()
    for i in anchors:
        a=sum(pos[j] for j in cones[i]); b=len(cones[i])-a
        if a>=n: v+=p**(n+1)*comb(a,n)*(1-p)**(b+a-n)
    return v

if __name__=='__main__':
    print('retention n average_over_256_masks binomial_weight')
    for p,n in product((Q(1,5),Q(1,2),Q(4,5),Q(1,1)),range(1,4)):
        ave=sum(raw(bits,n)*p**sum(bits)*(1-p)**(len(bits)-sum(bits))
                for bits in product((0,1),repeat=len(points)))
        ans=analytic(n,p)
        check(ans==ave, "check_thinning.py:38")
        print(p,n,ave,ans)
    if _FAILED:
        _sys.exit(1)
    print("ALL CHECKS PASSED")
