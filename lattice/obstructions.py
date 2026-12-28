"""Construct witnesses that beat every direction of norm <= sqrt(n).
Run python3 obstructions.py > obstructions.csv. Exact integer checks.
This is an improvement certificate, not a claim about the final optimum.
"""
from math import isqrt
from fractions import Fraction as F
import csv
import sys

def split(w,d):
    a=isqrt(10000*d*w*w)
    return divmod(a,100)

def allowed(h,s):
    j,r=split(h,2)
    if s==1:
        return j%2 and 46<=r<48 and split(h,5)[1]>=50
    a,b=split(h,5)
    return a%5==0 and 80<=b<82 and r<40

def witness(k,n,s):
    d=2 if s==1 else 5
    assert k*k-d*n*n==s and n>=10**7
    for h in range((n+49)//50,n//25+1):
        if allowed(h,s): break
    else:
        raise ValueError('empty interval')
    q=split(h,d)[0]+(s==1)
    assert q%d==0
    t=(F(11,25) if s==1 else F(4,25))/k
    assert t*(q-1)<1
    if s==1:
        assert (k-t)**2<2*n*n*(1+t*t)
        assert (q-1+k*t)**2<2*h*h*(1+t*t)
    else:
        assert k%5 in (2,3)
        assert (k+4*t)**2>5*n*n*(1+t*t)
        # A sufficient upper bound for the full span in Y.
        assert (q+1-(k+1)*t)**2>5*h*h and (k+1)*t<1
    assert F(n,64)>32*(isqrt(n)+1)+1
    baseline=q*k//d
    return s,d,n,h,k,q,str(t),baseline,baseline+s

if __name__=='__main__':
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow('sign,d,n,h,k,q,abs_t,fixed,tilted_bound'.split(','))
    for s,d,k,n,a,b in [(1,2,1,0,3,2),(-1,5,2,1,9,4)]:
        rows=[]
        while len(rows)<5:
            k,n=a*k+b*d*n,b*k+a*n
            if n>=10**7:rows.append(witness(k,n,s))
        out.writerows(rows)
