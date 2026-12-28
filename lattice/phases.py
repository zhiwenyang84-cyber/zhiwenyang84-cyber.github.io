#!/usr/bin/env python3
"""Exact finite phase tables for four examples of tied leading coefficients.

Run  python3 phases.py > phases.csv
Columns 1 and 2 of the comparison refer to the listed directions, respectively.
A positive advantage indicates a strict win by direction 2. These counts concern
the comparison of the exact fixed directions. At most O_h(log N) lengths up to
N can have a global optimum better than every fixed leading direction.
"""
from math import gcd, isqrt
from collections import Counter
from sys import stderr


def leading(h,upper):
    # For these four examples the winning improvement exceeds 1/10.
    # Test this strictly below with integers. Every direction of squared
    # length >=100 then has a smaller leading improvement.
    out, best = {}, None
    for a in range(1,10):
        for b in range(1,a+1):
            D = a*a+b*b
            if D>=100 or gcd(a,b)!=1 or isqrt(D)**2==D:
                continue
            q = isqrt(D*h*h) + int(upper)
            if best is None:
                cmp = 1
            else:
                Q,E = best
                cmp = (q*q*E-Q*Q*D)*(1 if upper else -1)
            if cmp>0:
                out, best = {}, (q,D)
            if cmp>=0:
                out[a,b] = q
    Q,E = best
    if upper:
        assert 100*Q*Q > E*(10*h+1)**2
    else:
        assert 100*Q*Q < E*(10*h-1)**2
    return out


def exact(direction, rows, cols, upper):
    # In the transformed lattice, row Y in column X must satisfy
    # b*Y == a*X mod D. A lattice translation makes the first row 0.
    a,b = direction
    D = a*a+b*b
    step = (a*pow(b,-1,D)) % D
    q,r = divmod(rows,D)
    choose = max if upper else min
    bonus = choose(sum((step*x)%D < r for x in range(start,start+cols))
                   for start in range(D))
    return q*cols+bonus


def table(h,upper,core,multipliers,directions,expected):
    # These examples have either multipliers (1,5) or (1,1).
    # L is the period of differences, M the cell subdivision factor.
    m1,m2 = multipliers
    M = m2
    L = core*M
    assert m1==1
    assert all(a*a+b*b==m*m*core
               for (a,b),m in zip(directions,multipliers))
    lead = leading(h,upper)
    assert set(lead)==set(directions)
    mode = 'max' if upper else 'min'
    rows = tuple(lead[v] for v in directions)
    cells = Counter()
    for j in range(L*M):
        # n*sqrt(core) mod L in (j/M,(j+1)/M). The omitted full periods
        # add the same integer to the two fixed-direction counts.
        cols = [(m*j)//M+upper for m in multipliers]
        u,v = [exact(t,r,c,upper) for t,r,c in zip(directions,rows,cols)]
        advantage = (v-u)*(1 if upper else -1)
        cells[(advantage>0)-(advantage<0)] += 1
        print(h,mode,core,L,M,j,
              *directions[0],*directions[1],*rows,*cols,u,v,advantage,sep=',')
    totals = (cells[-1],cells[0],cells[1])
    assert totals==expected
    print(h,mode,'row counts',rows,'first/tied/second',totals,file=stderr)


if __name__=='__main__':
    print('width,mode,core,period,subdivisions,cell,a1,b1,a2,b2,rows1,rows2,'
          'reduced_cols1,reduced_cols2,reduced_count1,reduced_count2,advantage2')
    table(381,True,2,(1,5),((1,1),(7,1)),(40,3,7))
    table(5232,False,2,(1,5),((1,1),(7,1)),(40,3,7))
    table(6842,False,65,(1,1),((8,1),(7,4)),(13,34,18))
    table(7887,True,65,(1,1),((8,1),(7,4)),(49,16,0))
