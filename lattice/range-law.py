#!/usr/bin/env python3
"""Rigorous enclosures for the gain law and its finite-width statistics.
Run python3 range-law.py > range-law.csv. Only the standard library is used.
The finite sample is over widths, with the limit in length taken first.
"""
from fractions import Fraction as F
from math import isqrt
from sys import stderr

T = 1200
N = 1_000_000
SCALE = 10**65
PRINT = 24


class Interval:
    """Exact rational endpoints with outward square-root rounding."""
    def __init__(self, a, b=None):
        self.lo = F(a)
        self.hi = F(a if b is None else b)
        assert self.lo <= self.hi

    def __add__(self, other):
        if not isinstance(other, Interval):
            other = Interval(other)
        return Interval(self.lo+other.lo, self.hi+other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        if not isinstance(other, Interval):
            other = Interval(other)
        vals = [x*y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return Interval(min(vals), max(vals))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if not isinstance(other, Interval):
            other = Interval(other)
        assert other.lo > 0
        return self * Interval(1/other.hi, 1/other.lo)

    def __pow__(self, n):
        assert n >= 0 and self.lo >= 0
        return Interval(self.lo**n, self.hi**n)

    def sqrt(self):
        def floor_root(x):
            return isqrt((x.numerator*SCALE**2)//x.denominator)
        return Interval(F(floor_root(self.lo), SCALE),
                        F(floor_root(self.hi)+1, SCALE))


def cores():
    """Squarefree sums of two squares in [2,T]."""
    good = [True]*(T+1)
    for p in range(2, T+1):
        for d in range(p*p, T+1, p*p):
            good[d] = False
        if p % 4 == 3:
            for d in range(p, T+1, p):
                good[d] = False
    return [d for d in range(2, T+1) if good[d]]


def integral_i(j, ds):
    """Integrate t^j times the tail probability of the nondiagonal maximum,
    divided by A. Over r_(k+1) <= t <= r_k its CDF is t^k sqrt(P_k)."""
    total = Interval(F(2,5**(j+1))).sqrt()/(j+1)
    p = 1
    assert ds[0] == 5 and ds[-1] < T
    for k, (a, b) in enumerate(zip(ds, ds[1:]+[T]), 1):
        p *= a
        m = k+j+1
        top = Interval(F(2*p, a**m)).sqrt()
        bot = Interval(F(2*p, b**m)).sqrt()
        total -= (top-bot)/m
    # On the unintegrated interval [0,1/sqrt(T)] extra CDF factors <= 1.
    assert bot.hi/m < F(1, 10**48)
    return total-Interval(0,bot.hi/m)


def stats(ex, ey, exx, eyy, exy, atom, top):
    vx = exx - ex**2
    vy = eyy - ey**2
    cov = exy - ex*ey
    return {
        'mean_lower_gain': ex,
        'mean_upper_gain': ey,
        'mean_range': ex+ey,
        'std_lower_gain': vx.sqrt(),
        'std_upper_gain': vy.sqrt(),
        'std_range': (vx+vy+2*cov).sqrt(),
        'covariance': cov,
        'correlation': cov/(vx*vy).sqrt(),
        'prob_range_eq_A': atom,
        'prob_range_gt_A_plus_B_minus_0.1': top,
    }


def limit(ds):
    A,B,C,D = [Interval(F(1,d)).sqrt() for d in ds[:4]]
    u,v = B+C-A, B+D-A
    i0,i1,i2 = [integral_i(j,ds[1:]) for j in range(3)]
    j0 = (u**3+v**3)/(3*A*B*C)-v**4/(6*A*B*C*D)
    j2 = (u**5+v**5)/(30*A*B*C)-v**6/(90*A*B*C*D)
    ex = A/2 + i1
    exx = A**2/3 + 2*i2
    excess_second = 2*i2 + j2
    range_second = A**2 + 4*A*i1 + excess_second
    exy = range_second/2 - exx
    atom = 1-2*i0+j0
    assert (B-C).lo > F(1,10)
    top = Interval(F(1,100))/(A*B)
    return stats(ex, ex, exx, exx, exy, atom, top)


def sample(ds):
    """Enclose every empirical entry using integer approximations at scale Q.
    For d <= T, replacing 1/sqrt(d) by floor(Q/sqrt(d))/Q changes the
    corresponding gain by at most err/Q. A maximum obeys the same bound.
    """
    Q = 10**40
    err = isqrt(N*N*T)+1
    rs = [(d,isqrt((Q*Q)//d)) for d in ds]
    r2 = rs[0][1]
    cut = r2+rs[1][1]-Q//10
    others = rs[1:] + [(T, isqrt(Q*Q//T))]
    sx = sy = xx = yy = xy = n0 = ntop = 0
    for h in range(1,N+1):
        q = isqrt(2*h*h)
        x2, y2 = h*Q-q*r2, (q+1)*r2-h*Q
        x = y = 0
        for d,r in others:
            if min(max(x,x2), max(y,y2)) > r+1+err:
                break
            assert d < T, 'increase T'
            q = isqrt(h*h*d)
            x = max(x, h*Q-q*r)
            y = max(y, (q+1)*r-h*Q)
        else:
            raise ArithmeticError('increase T')
        gap = min(x2-x, y2-y)
        assert abs(gap) > 2*err
        n0 += (gap > 0)
        x = max(x,x2)
        y = max(y,y2)
        assert abs(x+y-cut) > 2*err+2
        ntop += (x+y > cut)
        assert 0 < x < Q and 0 < y < Q
        sx += x
        sy += y
        xx += x*x
        yy += y*y
        xy += x*y
    # All gains and their approximations lie in (0,1). Thus products
    # and squares have absolute error <= 2*err/Q.
    rad = Interval(F(-err,Q),F(err,Q))
    def mean(z):
        return F(z,N*Q)+rad
    def moment(z):
        return F(z,N*Q*Q)+2*rad
    print('widths, at minimum, in upper tail:',N,n0,ntop,file=stderr)
    return stats(mean(sx),mean(sy),moment(xx),moment(yy),moment(xy),
                 Interval(F(n0,N)),Interval(F(ntop,N)))


def rounded(z):
    unit = 10**PRINT
    a,b = int(z.lo*unit//1),int(-((-z.hi)*unit//1))
    assert b-a <= 1
    def fmt(v):
        s = '-' if v < 0 else ''
        return s+str(abs(v)//unit)+'.'+str(abs(v)%unit).zfill(PRINT)
    return fmt(a),fmt(b)


if __name__ == '__main__':
    ds = cores()
    assert len(ds)==203 and ds[:5]==[2,5,10,13,17]
    law = limit(ds)
    empirical = sample(ds)
    print('statistic,limit_lower,limit_upper,sample_lower,sample_upper')
    for key in law:
        print(key,*rounded(law[key]),*rounded(empirical[key]),sep=',')
