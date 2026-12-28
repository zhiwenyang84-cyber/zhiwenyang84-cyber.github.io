"""Certificates for the extrema of integer rectangles, especially squares.

Run python3 uniform.py N [H] or python3 uniform.py --table.
A 'candidate' optimizes only the finite direction list. 'certified' uses
the quantitative theorem. Requires Python 3.9+, standard library only.
"""
import argparse
import csv
from fractions import Fraction as F
from math import isqrt, gcd
from pathlib import Path
import sys

def vectors(limit):
    for a in range(1,limit+1):
        for b in range(1,min(a,isqrt(limit*limit-a*a))+1):
            d=a*a+b*b
            if gcd(a,b)==1 and isqrt(d)**2!=d:
                yield a,b,d

def rounded(w,d,sign):
    # d is nonsquare
    return isqrt(w*w*d)+(sign==1)

def fixed(n,h,a,b,sign):
    """Return extremum and first attaining column residue, rows starting at 0."""
    d=a*a+b*b
    q=rounded(h,d,sign)
    k=rounded(n,d,sign)
    step=(-b*pow(a,-1,d))%d
    v=[(q+d-1-(step*j%d))//d for j in range(d)]
    cycles,r=divmod(k,d)
    w=cycles*q+sum(v[:r])
    best,j0=w,0
    for j in range(d-1):
        w+=v[(j+r)%d]-v[j]
        if sign*(w-best)>0:
            best,j0=w,j+1
    return best,j0

def alternative(n,h,a,b,sign):
    """Count using row residues and a direct count in the remainder block."""
    d=a*a+b*b
    u,w=divmod(rounded(h,d,sign),d)
    v,z=divmod(rounded(n,d,sign),d)
    # X == b/a * Y (mod d)
    positions=[(b*y*pow(a,-1,d))%d for y in range(w)]
    opt=max if sign>0 else min
    return u*v*d+u*z+v*w+opt(sum((x-s)%d<z for x in positions)
                              for s in range(d))

def margin(w,d,sign,scale):
    """A strict rational lower enclosure for |rounded(w sqrt(d)) - w sqrt(d)|."""
    u=isqrt(w*w*d*scale*scale)%scale
    return F(scale-u-1 if sign==1 else u,scale)

def certify(n,h,sign,limit=512):
    if not 1<=h<=n or sign not in (1,-1):
        raise ValueError('require N >= H >= 1 and sign = +/-1')
    scale=10**24*n
    B=F(0)
    radius=2
    while True:
        margins={}
        for a,b,d in vectors(radius):
            x,y=margin(h,d,sign,scale),margin(n,d,sign,scale)
            margins[d]=min(x,y)
            lower=(x+F(h,n)*y)*scale/(isqrt(d*scale*scale)+1)
            B=max(B,lower)
        if radius*B>=4:break
        if 2*radius>limit:raise ValueError('radius limit reached, no conclusion')
        radius*=2
    good=n*B**3>=2**17
    if n!=h:
        good=good and all(n*B*B*m>700 for d,m in margins.items() if d*B*B<=16)
    # Include the axis as a control, though it cannot win when certified.
    wins=[(n*h,1,0,0)]
    tried=0
    for a,b,d in vectors(radius):
        if d*B*B>16:continue
        tried+=1
        val,start=fixed(n,h,a,b,sign)
        if sign*(val-wins[0][0])>0:wins=[]
        if not wins or val==wins[0][0]:
            wins.append((val,a,b,start))
    return ('certified' if good else 'candidate',B,tried,wins)

def tables():
    checked=0
    with Path(__file__).with_name('squares.csv').open() as f:
        for row in csv.DictReader(f):
            n=int(row['n'])
            for s,key in [(-1,'minimum'),(1,'maximum')]:
                true=int(row[key])
                for a,b,d in vectors(9):
                    v=fixed(n,n,a,b,s)[0]
                    assert v==alternative(n,n,a,b,s)
                    assert s*(true-v)>=0
                    checked+=1
    print('Two direction counts and unrestricted bounds checked:',checked,file=sys.stderr)
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow(['n','h','sign','status','gain_lower_millionths','tested','value','offset','directions_a:b:start'])
    for n,h in [(10**k,10**k) for k in (6,7,8,9,12,20,30,50,100)]+[(10**12,10**11+1),(10**50,10**50-1)]:
        for s in (-1,1):
            tag,B,tried,wins=certify(n,h,s)
            value=wins[0][0]
            for v,a,b,start in wins:
                if b:assert v==alternative(n,h,a,b,s)
            out.writerow([n,h,s,tag,int(10**6*B),tried,value,value-n*h,
                          ' '.join(f'{a}:{b}:{j}' for v,a,b,j in wins)])

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('n',type=int,nargs='?')
    p.add_argument('h',type=int,nargs='?')
    p.add_argument('--table',action='store_true')
    args=p.parse_args()
    if args.table:tables()
    elif args.n is None:p.error('specify a side length or --table')
    else:
        for s,label in [(-1,'minimum'),(1,'maximum')]:
            tag,B,tried,wins=certify(args.n,args.n if args.h is None else args.h,s)
            print(label,tag,wins[0][0],'tested',tried,'directions plus axis')
            print('attaining (a,b,first_column) within scan:',[w[1:] for w in wins])
