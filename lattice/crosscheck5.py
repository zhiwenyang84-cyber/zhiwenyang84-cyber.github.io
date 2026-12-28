#!/usr/bin/env python3
"""Independent exact width-five sweep, using rational rotations and a
long-edge anchor. Requires only Python 3.9+ and the supplied width5.csv.
Run: python3 crosscheck5.py
"""
import csv
from fractions import Fraction
from math import gcd, isqrt
from pathlib import Path

def points(n):
    r = n*n + 25
    for x in range(-isqrt(r), isqrt(r)+1):
        y0 = isqrt(r-x*x)
        for y in range(-y0, y0+1):
            if x or y:
                yield x, y

def samples(n, cuts, disk):
    # Parameter u = tan(theta/2). The rotation matrix multiplied by 1+u^2
    # has integer polynomials as entries. Include every root in 0..sqrt(2)-1
    # of projections 0, 5 and n and the angle cuts.
    rationals, quadratics = {Fraction(0)}, set()
    def roots(a,b,c):
        if not a:
            if b:
                rationals.add(Fraction(-c,b))
            return
        g = gcd(a,b,c) * (1 if a > 0 else -1)
        a,b,c = a//g,b//g,c//g
        d = b*b-4*a*c
        if d < 0:
            return
        z = isqrt(d)
        if z*z == d:
            rationals.add(Fraction(-b+z,2*a))
            rationals.add(Fraction(-b-z,2*a))
        else:
            quadratics.add((a,b,d))
    for x,y in disk:
        for k in (0,5,n):
            roots(-x-k, 2*y, x-k)
    for p,q in [(1,1),*cuts]:
        roots(p,2*q,-p)
    S = 1 << 14
    while True:
        hi = isqrt(2*S*S)-S
        bins = [r.numerator*S//r.denominator for r in rationals]
        for a,b,d in quadratics:
            z = isqrt(d*S*S)
            bins.extend([(-b*S+z)//(2*a),(-b*S-z-1)//(2*a)])
        bins = sorted(t for t in bins if 0<=t<=hi)
        if all(y-x>=2 for x,y in zip(bins,bins[1:])):
            # The endpoint sqrt(2)-1 is irrational. Separate any accidentally
            # retained root above the endpoint by requiring hi > previous bin
            # and the endpoint itself to have a unique bin.
            assert bins[0] == 0 and bins[-1] == hi
            return S, [(x+1+y)//2 for x,y in zip(bins,bins[1:])]
        S *= 2

def transverse_sweep(n,A,B,D,disk):
    # Lower long edge contains the origin. Count other points in a sliding
    # horizontal window of length n*D containing x=0. All projections exact.
    assert A*A+B*B == D*D
    length = n*D
    coordinates = []
    for x,y in disk:
        v = A*y-B*x
        if 0 < v < 5*D:
            u = A*x+B*y
            if -length < u < length:
                coordinates.append(u)
    incoming = sorted(u-length for u in coordinates if u>0)
    outgoing = sorted(u for u in coordinates if u<0)
    assert len(incoming)+len(outgoing) == len(coordinates)
    count = lo = hi = len(outgoing)
    i = j = 0
    while i < len(incoming) or j < len(outgoing):
        if j == len(outgoing) or (i<len(incoming) and incoming[i]<outgoing[j]):
            count += 1
            i += 1
            hi = max(hi,count)
        else:
            assert i == len(incoming) or incoming[i] != outgoing[j]
            count -= 1
            j += 1
            lo = min(lo,count)
    return lo,hi+1

def run(n,domain):
    cuts = {"all":[],"away_lower":[(37,121),(43,119)],"away_upper":[(19,21)]}[domain]
    disk = tuple(points(n))
    S,slopes = samples(n,cuts,disk)
    lo,hi,cells = n*n+25,0,0
    for a in slopes:
        A,B,D = S*S-a*a,2*a*S,S*S+a*a
        if domain == "away_lower" and 37*A<=121*B and 119*B<=43*A:
            continue
        if domain == "away_upper" and 21*B>=19*A:
            continue
        l,h = transverse_sweep(n,A,B,D,disk)
        lo,hi,cells = min(lo,l),max(hi,h),cells+1
    return lo,hi,cells

def main():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    total = 0
    with Path(__file__).with_name("width5.csv").open() as file:
        rows = list(csv.DictReader(file))
    assert [(row["domain"],int(row["n"])) for row in rows] == (
        [("all",n) for n in range(5,29)]+[("away_lower",21),("away_upper",10)])
    for row in rows:
        expected = tuple(int(row[key]) for key in ("min","max","intervals"))
        obtained = run(int(row["n"]),row["domain"])
        assert obtained == expected, (row,obtained)
        total += obtained[2]
    print(f"Long-edge cross-check passed for {len(rows)} runs, {total} angular intervals.")

if __name__ == "__main__":
    main()
