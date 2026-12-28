"""Independent test for two-sided recurrence among the first million widths.

Run python3 dual.py > dual.csv in unoptimized mode.
Every possible endpoint residue is tested using the congruence restriction
alone. The survivors are then certified by explicit norm-one Pell families.
"""
from collections import Counter
from functools import lru_cache
from math import gcd, isqrt
from sys import stderr

N = 1_000_000
T = 240
V = sorted((a*a+b*b, a, b) for a in range(1,isqrt(T)+1)
           for b in range(1,a+1) if a*a+b*b<=T and gcd(a,b)==1)


def beats_cut(h,q,d,t,sg):
    # Test sg*(q/sqrt(d)-h)>1/sqrt(t), by rationalizing the difference.
    if sg == 1:
        x = (q*q-h*h*d)*t-d
        return x>0 and x*x > 4*h*h*d*d*t
    x = (h*h*d-q*q)*t-d
    return x>0 and x*x > 4*q*q*d*t


def leading(h):
    # Directly compare all primitive directions until the rest are excluded.
    a = b = 2
    r = isqrt(2*h*h)
    s = r+1
    low,high = [(2,1,1,r)],[(2,1,1,s)]
    for d,u,v in V[1:]:
        if beats_cut(h,r,a,d,-1) and beats_cut(h,s,b,d,1):break
        q = isqrt(d*h*h)
        if q*q==d*h*h:continue
        test = q*q*a-r*r*d
        if test<=0:
            if test<0:
                low = []
                a,r = d,q
            low.append((d,u,v,q))
        test = (q+1)**2*b-s*s*d
        if test>=0:
            if test>0:
                high = []
                b,s = d,q+1
            high.append((d,u,v,q+1))
    else:
        assert beats_cut(h,r,a,T,-1) and beats_cut(h,s,b,T,1)
    return low,high


@lru_cache(None)
def possible(d,a,b,q,sg):
    # q retains one whole period if q>=d. This preserves the order
    # of the window counts and the non-emptiness of each column.
    pos = [a*pow(b,-1,d)*i%d for i in range(d)]
    A = [len(range(y,q,d)) for y in pos]
    result = []
    windows = [0]*d
    for k in range(1,d):
        windows = [w+A[(j+k-1)%d] for j,w in enumerate(windows)]
        best = (max if sg>0 else min)(windows)
        gap = max([0]+[abs(pos[j]-pos[(j+k)%d]) for j in range(d)
                       if windows[j]==windows[(j+1)%d]==best and A[j]>0])
        # A norm c has sign sg and residue sg*k^2 modulo d.
        for c in range((sg*k*k-1)%d+1,2*gap+sg,d):
            result.append((k,c,gap))
    return result


def tests(h,leaders,sg):
    out = []
    for d,a,b,q in leaders:
        J = q-sg
        for k,c,g in possible(d,a,b,min(q,d+q%d),sg):
            # Check A+B sqrt(d)>0 exactly.
            A = sg*(d*h*h+J*J-2*g*J)-c
            B = sg*2*h*(g-J)
            passed = (A>0 and A*A>d*B*B) if B<=0 else (A>=0 or d*B*B>A*A)
            if passed:out.append((d,k,c))
    return out


def main():
    counts = Counter()
    print('width,minimum_D,minimum_q,maximum_D,maximum_q')
    for h in range(1,N+1):
        lo,hi = leading(h)
        p = tests(h,lo,-1)
        if not p:continue
        r = tests(h,hi,1)
        if not r:continue
        # Surviving triples are all genuine. In these two cases
        # the powers of a norm-one unit realize every listed residue.
        assert len(lo)==len(hi)==1
        d = lo[0][0]
        assert set(r)=={(2,1,1)}
        assert d in (5,10)
        w = isqrt(d)
        assert set(p)=={(d,w,1),(d,d-w,1)}
        assert w*w-d==-1
        assert (2*d-1)**2-4*w*w*d==1
        counts[d]+=1
        print(h,d,lo[0][3],2,hi[0][3],sep=',')
    print('Counts by lower squared norm:',dict(counts),file=stderr)


if __name__=='__main__':
    main()
