#!/usr/bin/env python3
"""Certify the densities of multiple recurring norms and directions."""
from fractions import Fraction
from math import gcd, isqrt
from spectrum import cores, T, bounds, SCALE, dec


def representations(d):
    # Number of primitive representations in a single closed octant.
    count = 0
    for a in range(1,isqrt(d)+1):
        b = isqrt(d-a*a)
        if 0 < b <= a and a*a+b*b == d and gcd(a,b) == 1:
            count += 1
    return count


def main():
    S = cores(T)
    ans, hs = bounds(S,[25*d for d in S if 25*d<=T])
    print("multiplicity,density_lower,density_upper")
    for name in ('norms','directions'):
        lo,hi = Fraction(0),Fraction(0)
        for d in S:
            target = d if name=='directions' and representations(d)>1 else 25*d
            if target>T:
                hi += ans[T][1]
            else:
                lo += ans[target][0]
                hi += ans[target][1]
        # Any ignored core d>T forces the optimum gain below 1/sqrt(T).
        hi += Fraction(hs[T][2],SCALE)
        print(name,dec(lo),dec(hi,True),sep=',')


if __name__=='__main__':
    main()
