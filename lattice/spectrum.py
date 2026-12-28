#!/usr/bin/env python3
"""Certified width densities for recurring rectangle directions.

Run  python3 spectrum.py > spectrum.csv
No dependencies. Density bounds use integer and rational arithmetic. Empirical
counts concern slopes in the leading set, not a scan of all lengths or angles.
"""
from collections import Counter
from fractions import Fraction
from math import isqrt
from sys import stderr

LIMIT = 1_000_000
T = 1_200             # tail cutoff for the exact expression
PLACES = 30           # printed precision (absolute)
SCALE = 10**65        # integer enclosure grid for each square root


def cores(t):
    """Squarefree sums of two squares > 1, via the two-square theorem."""
    ok = bytearray(b'\x01') * (t+1)
    for p in range(2,t+1):
        # It is harmless to sieve with composite p. A number congruent to
        # 3 mod 4 has at least one prime factor congruent to 3 mod 4.
        step = p if p % 4 == 3 else p*p
        for k in range(step,t+1,step):
            ok[k] = 0
    return [d for d in range(2,t+1) if ok[d]]


def kernel(D):
    for m in range(isqrt(D),0,-1):
        if D % (m*m) == 0:
            return D//(m*m), m


def bounds(S, targets):
    """Enclose p(D) at each target D by exact telescoping at breakpoints."""
    xs = sorted(set(S) | set(targets) | {T})
    assert xs[0] == 2 and xs[-1] == T
    k, prod, hs = 0, 1, {}
    for x in xs:
        if k < len(S) and S[k] == x:
            prod *= x
            k += 1
        # H(x) = sqrt(prod / x**k). Adjacent grid points enclose H(x).
        h = isqrt((prod*SCALE*SCALE)//(x**k))
        hs[x] = (k, h, h+1)
    # p(T) in [0,H(T)/N(T)]. All values are in units of 1/SCALE.
    lo, hi = Fraction(0), Fraction(hs[T][2],hs[T][0])
    ans = {T: (lo, hi)}
    for a,b in reversed(list(zip(xs,xs[1:]))):
        k, al, ah = hs[a]
        _, bl, bh = hs[b]
        lo += Fraction(al-bh,k)
        hi += Fraction(ah-bl,k)
        ans[a] = (lo,hi)
    return {x:(lo/SCALE,hi/SCALE) for x,(lo,hi) in ans.items()}, hs


def exceeds(h,d,u,D,upper):
    """Strictly compare the incumbent gain to 1/sqrt(D) by squaring."""
    if upper:  # u/sqrt(d) - h > 1/sqrt(D)
        t = D*(u*u-h*h*d)-d
        return t>0 and t*t > 4*h*h*d*d*D
    # h - u/sqrt(d) > 1/sqrt(D)
    t = D*(h*h*d-u*u)-d
    return t>0 and t*t > 4*u*u*d*D


def winners(h,S):
    """Return the two unique winning cores and their rounded row counts."""
    h2 = h*h
    a = b = 2
    u = isqrt(2*h2)
    v = u+1
    for i in range(1,len(S)):
        d = S[i]
        # A gain above the next reciprocal root dominates the whole tail.
        if exceeds(h,a,u,d,False) and exceeds(h,b,v,d,True):
            return (a,u),(b,v)
        w = isqrt(d*h2)
        if w*w*a < u*u*d:
            a,u = d,w
        if (w+1)**2*b > v*v*d:
            b,v = d,w+1
    if not (exceeds(h,a,u,T,False) and exceeds(h,b,v,T,True)):
        raise ArithmeticError("raise the sieve cutoff")
    return (a,u),(b,v)


def ties(h,w,upper):
    """All additional primitive squared lengths sharing the winning core."""
    d,u = w
    result = []
    for m in range(5,isqrt(T//d)+1):
        D = d*m*m
        if exceeds(h,d,u,D,upper):
            return result
        # No factor of 2 or of a 3 (mod 4) prime is allowed in m.
        if m%2 == 1 and all(m%j for j in range(3,m+1,4)):
            # The condition tested via exceeds is equivalent to row equality.
            assert isqrt(D*h*h)+int(upper) == m*u
            result.append(D)
    # Reaching here is harmless if the established cutoff dominates.
    if not exceeds(h,d,u,T,upper):
        raise ArithmeticError("raise the tie cutoff")
    return result


def count_widths(S):
    counts = [Counter(), Counter()]
    firsts = [{},{}]
    pairs = Counter()
    extra = [Counter(), Counter()]
    for h in range(1,LIMIT+1):
        pair = winners(h,S)
        a,b = pair[0][0], pair[1][0]
        assert 2 in (a,b) or {a,b} in ({5,10},{5,13})
        pairs[a,b] += 1
        for side,w in enumerate(pair):
            d,u = w
            counts[side][d] += 1
            firsts[side].setdefault(d,h)
            # Every admissible multiplier m>1 is at least 5.
            if not exceeds(h,d,u,25*d,side):
                for D in ties(h,w,side):
                    extra[side][D] += 1
                    firsts[side].setdefault(D,h)
            assert (d,u) == (d,isqrt(d*h*h)+side)
    for side in (0,1):
        assert sum(counts[side].values()) == LIMIT
    print('Joint frequencies of distinct cores away from the diagonal:',
          {k:v for k,v in sorted(pairs.items()) if 2 not in k},file=stderr)
    print('Additional tied squared lengths:',[dict(sorted(c.items())) for c in extra],file=stderr)
    return [counts[i]+extra[i] for i in range(2)], firsts


def dec(a,up=False):
    n = (a.numerator * 10**PLACES + (a.denominator-1 if up else 0))//a.denominator
    return str(n//10**PLACES)+'.'+str(n%10**PLACES).zfill(PLACES)


def main():
    S = cores(T)
    assert S[:6] == [2,5,10,13,17,26]
    counts, firsts = count_widths(S)
    targets = sorted(set(S[:12]) | {50,125} | set(counts[0]) | set(counts[1]))
    ans, hs = bounds(S,targets)
    print('squared_length,core,multiplier,density_lower,density_upper,lower_count,upper_count,first_lower,first_upper')
    for D in targets:
        d,m = kernel(D)
        assert d in S
        lo,hi = ans[D]
        assert 0 <= lo <= hi <= 1 and hi-lo < Fraction(1,10**(PLACES+1))
        print(D,d,m,dec(lo),dec(hi,True),counts[0][D],counts[1][D],
              firsts[0].get(D,''),firsts[1].get(D,''),sep=',')
    print('Endpoint N(T), H(T) upper bound, p(T) upper bound:',len(S),
          '{:.6g}'.format(hs[T][2]/SCALE),'{:.6g}'.format(float(ans[T][1])),file=stderr)
    # Independent telescoping identities, including ties excluded from core sums.
    assert sum(ans[d][0] for d in S) <= 1 <= sum(ans[d][1] for d in S)+Fraction(hs[T][2],SCALE)
    for x in S[:12]:
        k, hl, hh = hs[x]
        a,b = ans[x]
        lo,hi = Fraction(hl,SCALE)-k*b, Fraction(hh,SCALE)-k*a
        assert lo <= 1-sum(ans[j][0] for j in S[:k])
        assert hi >= 1-sum(ans[j][1] for j in S[:k])
        if x in (13,29,65):
            print('Core tail after',x,dec(lo),dec(hi,True),file=stderr)


if __name__=='__main__':
    main()
