#!/usr/bin/env python3
"""Count leading-model upper-tail events for all pairs 1 <= h <= n <= H.

Run python3 range-pairs.py > range-pairs.csv with standard Python 3.
All counts are exact for P(n,h) in Eq. (14) of the range paper. The
limiting probability is a floating-point check of Eq. (15). Neither column
enumerates the unrestricted finite counts S(n,h).

Given q = 1/10, the two possible orders of indices 2 and 5 are disjoint.
For one order, d_h+(h/n)d_n < (1+h/n)q iff
(d_h-q)/h + (d_n-q)/n < 0. This permits exact O(H log H) pair counting.
"""
from math import isqrt, log, sqrt

Q = 10**40
A0 = isqrt(Q*Q//2)
B0 = isqrt(Q*Q//5)
QDELTA = Q//10


def ordered(H, reverse):
    # With a_j=floor(j sqrt(2)) and b_j=floor(j sqrt(5)),
    # d_j=(a_j+1)/sqrt(2)-b_j/sqrt(5) or the reversed expression.
    # Each root reciprocal times Q is approximated to <1, so the error
    # before division by j is < a_j+b_j+1 < 5j. Integer division adds
    # less than 1. Each score differs from its scaled target by <6.
    scores = []
    for j in range(1, H+1):
        a = isqrt(2*j*j)
        b = isqrt(5*j*j)
        z = (b+1)*B0 - a*A0 if reverse else (a+1)*A0 - b*B0
        scores.append((z-QDELTA)//j)
    scores.sort()
    # Count unordered pairs with replacement. Reject an ambiguous threshold.
    i, k, total = 0, H-1, 0
    while i <= k:
        s = scores[i]+scores[k]
        if s <= -12:
            total += k-i+1
            i += 1
        elif s >= 12:
            k -= 1
        else:
            raise ArithmeticError('raise precision for this H')
    return total


def limit(q):
    # Floating-point illustration only.
    A, B = 1/sqrt(2), 1/sqrt(5)
    assert 0 < q <= B-1/sqrt(10)
    def f(x):
        return x*log(x)
    return q**3/(3*A*A*B*B)*(8*q/3+f(A+B-q)-f(A-q)-f(B-q)-f(q))


if __name__ == '__main__':
    print('model,max_side,all_pairs,order_2_5,order_5_2,total_exceeding,proportion,limit_approx')
    for H in (100,1000,10000,100000,1000000):
        x, y = ordered(H,False), ordered(H,True)
        total = H*(H+1)//2
        print('P_above_A_plus_B_minus_0.1', H, total, x, y, x+y,
              f'{(x+y)/total:.12f}', f'{limit(.1):.12f}', sep=',')
