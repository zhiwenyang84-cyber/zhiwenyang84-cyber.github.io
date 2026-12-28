"""Exact and rigorously enclosed natural densities of tilt corrections.

Usage: python3 tilt.py > tilt.csv
Only standard Python 3.9+ is needed. All comparisons use integer arithmetic.
"""
from functools import lru_cache
from math import gcd, isqrt, lcm
from fractions import Fraction
from collections import Counter
from operator import sub

T = 240
U = 10**32

def primitive(D):
    for b in range(1, isqrt(D//2)+1):
        a = isqrt(D-b*b)
        if a*a + b*b == D and gcd(a,b)==1:
            yield a,b

def core(d):
    return (all(d % (j*j) for j in range(2,isqrt(d)+1))
            and next(primitive(d),None) is not None)

S = [d for d in range(2,T+1) if core(d)]

def unit(d):
    # A positive continued fraction solution x+y sqrt(d) to norm +/-1.
    base = a = isqrt(d)
    b, u = 1,0
    x,r,y,s = 1,0,0,1
    while True:
        x,r,y,s = a*x+r,x,a*y+s,y
        if abs(x*x-d*y*y)==1:
            return x,y,x*x-d*y*y
        u = b*a-u
        b = (d-u*u)//b
        a = (base+u)//b

def residues(d, period):
    # Reachable (sign, ell mod period) and smallest nonzero |norm|<2d.
    X,Y,nu = unit(d)
    ans = {-1:{}, 1:{}}
    # Normalize abs(ell+n sqrt(d)) to [sqrt(c/unit),sqrt(c*unit)).
    # Both conjugates have absolute value <= sqrt(c*unit).
    # Since unit < 2X+1 and c<2d, |n| <= sqrt(4X+2). Either
    # sign of n is allowed. Enumerate n>=0, both signs of ell,
    # then also the simultaneous negations for n<0.
    for n in range(isqrt(4*X+2)+1):
        p = d*n*n
        for z in range(isqrt(max(0,p-2*d)),isqrt(p+2*d-1)+1):
            c = abs(z*z-p)
            if not 0<c<2*d:
                continue
            sg = 1 if z*z>p else -1
            for j in {z,-z}:
                # Select the positive real embedding before taking the orbit.
                sign = 1 if j>0 or p>j*j else -1
                r,t,e = sign*j % period, sign*n % period, sg
                start = (r,t,e)
                while True:
                    table = ans[e]
                    table[r] = min(c,table.get(r,c))
                    r,t,e = ((r*X+d*t*Y)%period,(r*Y+t*X)%period,e*nu)
                    if (r,t,e)==start:
                        break
    return ans

def window_data(d,m,a,b,Q):
    D = d*m*m
    r = Q % (m*d)
    s = (-b*pow(a,-1,D)) % D
    rows = [j*s % D for j in range(D)]
    A = [int(y < m*r) for y in rows]
    P = [0]
    for k in A+A:
        P.append(P[-1]+k)
    return D,r,m,rows,P

def best_window(w,ell,sg):
    D,r,m,rows,P = w
    d = D//(m*m)
    l = ell % (m*d)
    k = m*l
    V = list(map(sub,P[k:k+D],P))
    top = max(V) if sg>0 else min(V)
    # Evaluate the gap only at winning window starts.
    g = 0
    j = V.index(top)
    while True:
        if V[(j+1)%D]==top:
            g = max(g,abs(rows[j]-rows[(j+k)%D]))
        j += 1
        if j==D:break
        try:
            j = V.index(top,j)
        except ValueError:
            break
    return sg*(d*top-r*l), g

def root(k,up):
    return Fraction(isqrt(k*U*U)+up,U)

@lru_cache(None)
def threshold(d,m,g,c,sg):
    # Return an enclosing interval for the upper endpoint of t.
    if m*m*c >= 2*g+sg:
        return (0,0)
    S = g*g + sg*m*m*c
    return tuple((1+sg*(g-root(S,(sg==1)^up))) / (m*root(d,1-up))
                 for up in (0,1))

def cutoffs(d,vectors,period,reachable,sg):
    # A direction with F <= 1 - m sqrt(d/T) cannot pass if the
    # optimistic threshold from g<=D-1 lies below the band.
    candidates = []
    low = 1/root(T,1)
    for ell,c in reachable.items():
        if any(threshold(d,m,d*m*m-1,c,sg)[1]>low
               for m,a,b in vectors):
            candidates.append((ell,c))
    out = Counter()
    for Q in range(period):
        windows = [window_data(d,m,a,b,Q) for m,a,b in vectors]
        left = right = 0
        for ell,c in candidates:
            opt = [best_window(w,ell,sg) for w in windows]
            baseline = max(v[0] for v in opt)
            for (_,_,m,_,_),(v,g) in zip(windows,opt):
                if v!=baseline:continue
                lo,hi = threshold(d,m,g,c,sg)
                left = max(left,lo)
                right = max(right,hi)
        out[left,right]+=1
    return out

@lru_cache(None)
def cumulative(d,t,up):
    # Integral of r_d times prod_{j != d} min(1,r_j x) over [0,t].
    # Here r_j approximates sqrt(j) from below or above.
    # Each polynomial piece is rounded outward to a 1/U grid.
    other = [isqrt(j*U*U)+up for j in S if j!=d]
    start = Fraction(0)
    z = isqrt(d*U*U)+up
    prod = z
    for j in other:
        prod *= j
    total = 0
    for j in [*reversed(other),0]:
        k = len(other)+1
        stop = min(t,Fraction(U,j)) if j else t
        p,q = start.numerator,start.denominator
        x,y = stop.numerator,stop.denominator
        num = prod * ((q*x)**k-(p*y)**k)
        den = k * U**(k-1) * (q*y)**k
        total += (num+up*(den-1))//den
        if stop==t:break
        start = stop
        last = other.pop()
        assert last==j
        prod //= j
    return total

def contribution(d,M,s,weights):
    # Band where M largest leading multiplier, and s upper norm cutoff.
    bounds = []
    for up in (0,1):
        lo = 1/root(s,up)
        hi = 1/root(d*M*M,1-up)
        start = cumulative(d,lo,1-up)
        total = 0
        for pair,count in weights.items():
            stop = min(hi,pair[up])
            if stop<=lo:continue
            total += (cumulative(d,stop,up)-start)*count
        bounds.append(Fraction(total,U*sum(weights.values())))
    return bounds

def decimal(q,up,k=15):
    n = (q.numerator*10**k+up*(q.denominator-1))//q.denominator
    return f'{n//10**k}.{n%10**k:0{k}}'

def main():
    print('squarefree_part,largest_multiplier,sign,period,reachable_residues,lower,upper')
    sums={-1:[0,0],1:[0,0]}
    for d in S:
        mult = [m for m in range(1,isqrt(T//d)+1) if list(primitive(d*m*m))]
        active = []
        for i,M in enumerate(mult):
            s = d*mult[i+1]**2 if i+1<len(mult) else T
            active.extend((M,a,b) for a,b in primitive(d*M*M))
            L = lcm(*[m*d for m,a,b in active])
            res = residues(d,L)
            for sg in [-1,1]:
                weights = cutoffs(d,active,L,res[sg],sg)
                lo,hi = contribution(d,M,s,weights)
                assert 0 <= lo <= hi
                sums[sg][0]+=lo
                sums[sg][1]+=hi
                print(d,M,sg,L,len(res[sg]),decimal(lo,0),decimal(hi,1),sep=',',flush=True)
    # Omitted widths have every gain <= 1/sqrt(T).
    H = Fraction(1)
    for j in S:
        H *= root(j,1)/root(T,0)
    print('tail,,,',len(S),',,0,',decimal(H,1),sep='')
    for sg in (-1,1):
        a,b=sums[sg]
        print('total,,',sg,',,,',decimal(a,0),',',decimal(b+H,1),sep='')

if __name__=='__main__':
    main()
