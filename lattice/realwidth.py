"""Reproduce the integer samples in Section 4 of Exceptional lengths.

Run with Python 3.9+ and assertions enabled. No third-party packages required.
All comparisons, including the finite tilted placements, use exact arithmetic.
"""
from fractions import Fraction as Q
from math import gcd, isqrt, lcm

EPS = Q(19, 100)
DS = (2, 5, 10, 13, 17, 26)
LIMIT = 1_000_000


def axis(m, sign):
    """Exact comparisons in (15) for epsilon=19/100."""
    a = 100*m - sign*19
    for d in DS:
        base = isqrt(d*m*m)
        if sign == 1:
            if a*a*d > 10000*base*base:
                return False
        elif a*a*d < 10000*(base+1)**2:
            return False
    return True


def windows(m, n, sign):
    """Return the optimal reference count and the largest eligible gap.

    Gap -1 means there is no adjacent tie. Gap zero counts for the maximum.
    """
    alpha = [7*j % 25 for j in range(25)]
    counts = [(5*m+24-y)//25 for y in alpha]
    loops, r = divmod(5*n, 25)
    vals = [loops*5*m + sum((counts+counts)[j:j+r]) for j in range(25)]
    assert sum(vals) == 25*m*n
    best = (max if sign == 1 else min)(vals)
    # The axial direction has gap zero whenever it ties the best count.
    candidates = [(0, -1)] if best == m*n else [(-1, -1)]
    for j in range(25):
        if vals[j] == vals[(j+1) % 25] == best:
            gap = abs(alpha[j] - alpha[(j+r) % 25])
            candidates.append((gap, j))
    gap, j = max(candidates)
    return best, gap, j, vals.index(best)


def tilted_count(m, n, sign, j, tilt):
    """Count an explicit placement at v=(4,-3), w=(-1,1), X=25i-7Y.

    The chosen transverse center keeps precisely rows 0,...,q-1 throughout
    the full longitudinal interval. Counting each row then takes two floors.
    """
    q, k = 5*m, 5*n
    if tilt:
        f = Q(1)-5*EPS
        u = f-Q(1, k)
        left, right = 7*j % 25, 7*(j+k) % 25
        t = sign*u/k * (1 if left >= right else -1)
        if left < right:
            # The highest pair has the same gap as the lowest pair.
            height = (q-1-left)//25
            assert height == (q-1-right)//25
            left += 25*height
            right += 25*height
        center = j+Q(k, 2)+t*(left+right)/2
    else:
        t = Q(0)
        center = j+Q(k-1, 2)
    # At U=center take the transverse section centered at (q-1)/2.
    hR, drift, factor = q-5*sign*EPS, abs(t)*k, 1+t*t
    assert hR > drift
    assert (hR-drift)**2 > (q-1)**2 * factor
    assert (hR+drift)**2 < (q+1)**2 * factor
    # Clear denominators in |2U-2center| < k sqrt(1+t^2).
    D = lcm(t.denominator, center.denominator)
    bound2 = k*k * (D*D+int(D*t)**2)
    radius = isqrt(bound2-1)
    total = 0
    for y in range(q):
        shift = int(2*D*(center+(7-t)*y))
        step = 50*D
        # No site lies on either short side.
        cap = isqrt(bound2)
        if cap*cap == bound2:
            assert (shift+cap) % step and (shift-cap) % step
        total += (shift+radius)//step - (shift-radius-1)//step
    return t, center, total


def main():
    small = {a*a+b*b for a in range(6) for b in range(a+1)
             if gcd(a, b) == 1 and a*a+b*b < 29}
    assert small == set(DS) | {1, 25}
    for sign, sample in [(1, 22), (-1, 24)]:
        print("sign", sign, "(+1 maximum, -1 minimum)")
        assert axis(sample, sign)
        print("m mod 5, gaps at residues 0..4, qualifying integer residues")
        for m in range(5, 10):
            gaps = []
            for n in (5, 1, 2, 3, 4):
                best, gap, _, _ = windows(m, n, sign)
                assert best == m*n+sign*int(m % 5 != 0 and n % 5 != 0)
                gaps.append(gap)
            good = [j for j, g in enumerate(gaps) if g >= int(sign == -1)]
            expected = set(range(0 if sign == 1 else 1, 5))
            if m % 5 in (2, 3):
                expected.remove(1 if (m % 5 == 2) == (sign == 1) else 4)
            assert set(good) == expected
            print(m % 5, gaps, good)
        freq = [0]*5
        for m in range(5, LIMIT+1):
            if axis(m, sign):
                freq[m % 5] += 1
        print("axis leads, 5 <= m <= 1000000 by residue:", freq, "total", sum(freq))
        print("h, n, t, center in U, reference, constructed")
        for n in range(1000, 1005):
            best, gap, j, start = windows(sample, n, sign)
            tilt = gap >= int(sign == -1)
            if tilt:
                assert j >= 0
            t, center, count = tilted_count(sample, n, sign, j if tilt else start, tilt)
            prediction = (22*n+1+int(n % 5 in {2, 3, 4}) if sign == 1
                          else 24*n-2*int(n % 5 != 0))
            assert count == best+sign*int(tilt) == prediction
            print(sample-sign*EPS, n, t, center, best, count)


if __name__ == "__main__":
    main()
