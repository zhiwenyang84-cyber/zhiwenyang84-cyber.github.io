"""Exact square checks up to 64 and a longer check of the diagonal formula only.
Run python3 records.py > records.csv. No inference about the first threshold.
"""
from pathlib import Path
from math import isqrt
import csv
import sys

def model(n):
    j=isqrt(2*n*n)
    k=j+1
    a=n*n-n-j*j//2
    b=(k*k+1)//2-n*n-n-1
    assert (a>0)==(j*j<2*n*(n-1))
    assert (b>=0)==(k*k>2*n*(n+1))
    assert a==k-n-(k*k-2*n*n+1)//2
    assert (a==j-n)==(k*k-2*n*n in (1,2))
    return a,b

def main():
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow(['scope','upper_n','lower_positive','upper_nonnegative','strict_records','last_record_at','last_value'])
    best=-10
    lo=hi=count=cells=0
    with Path(__file__).with_name('squares.csv').open() as data:
        for r in csv.DictReader(data):
            n=int(r['n'])
            a=n*n-n-int(r['minimum'])
            b=int(r['maximum'])-n*n-n-1
            cells+=int(r['cells'])
            x,y=model(n)
            assert (a>0)==(x>0) and (b>=0)==(y>=0)
            if a>0:assert a==x
            if b>=0:assert b==y
            lo+=a>0
            hi+=b>=0
            if a>best:best=a;where=n;count+=1
            if n in (41,64):out.writerow(['all_angles',n,lo,hi,count,where,best])
    assert n==64 and cells==108907
    best=-10
    lo=hi=count=0
    for n in range(1,1_000_001):
        a,b=model(n)
        if n>=100 and 2*n*n*256*n>(isqrt(2*n*n)+1)**2*256*n-2*(isqrt(2*n*n)+1)*isqrt(256*n)+1:
            # Conservative sufficient comparison with 1/(16 sqrt(n)).
            assert a>best
        lo+=a>0
        hi+=b>=0
        if a>best:best=a;where=n;count+=1
        if n in (100,1000,10000,100000,1000000):
            out.writerow(['diagonal_only',n,lo,hi,count,where,best])
if __name__=='__main__':
    main()
