"""Exact finite checks for the one-point correction formula. Python >= 3.9.

Run python3 verify-correction.py. No packages or network are needed.
Finite searches test local combinatorics, not the asymptotic localization step.
"""
from fractions import Fraction
from math import gcd, isqrt


def require(test, *context):
    if not test:
        raise AssertionError(context)


def rounded(h, d, sigma):
    z = h * h * d
    return isqrt(z - 1) + 1 if sigma == 1 else isqrt(z)


def comparison(a, b, d):
    """Sign of a + b sqrt(d), using only integers."""
    if a == 0 or b == 0 or (a > 0) == (b > 0):
        return (a + b > 0) - (a + b < 0)
    return ((a > 0) - (a < 0)) * ((a*a > b*b*d) - (a*a < b*b*d))


def threshold(h, d, q, sigma, gap, c):
    """Return the sign of 2 F gap + sigma F^2 - c."""
    j = q - sigma
    return comparison(sigma * (d*h*h + j*j - 2*j*gap) - c,
                      sigma * 2*h * (gap-j), d)


def directions(h, sigma):
    """Optimize q/sqrt(d) over all directions. The loop stops by a gain bound."""
    best, norm = rounded(h, 2, sigma), 2
    winners = [(1, 1)]
    for a in range(2, 4*h + 3):
        # For all remaining directions the gain is strictly less than 1/a.
        if sigma * ((h*a + sigma)**2 * norm - best**2 * a*a) <= 0:
            break
        for b in range(1, a):
            if gcd(a, b) != 1:
                continue
            d = a*a + b*b
            q = rounded(h, d, sigma)
            delta = sigma * (q*q*norm - d*best*best)
            if delta > 0:
                winners = []
                best, norm = q, d
            if delta >= 0:
                winners.append((a, b))
    return winners


def window(a, b, q, k, sigma):
    """Return the baseline, gap, a first column, two residue lists and counts."""
    d = a*a + b*b
    residue = (-b * pow(a, -1, d)) % d
    y = [residue * i % d for i in range(d)]
    columns = [list(range(r, q, d)) for r in y]
    periods, s = divmod(k, d)
    pref = [0]
    for col in columns * 2:
        pref.append(pref[-1] + len(col))
    counts = [periods*q + pref[i+s] - pref[i] for i in range(d)]
    opt = max if sigma == 1 else min
    base = opt(counts)
    gap, start = 0, None
    for j, v in enumerate(counts):
        p = (j + s) % d
        if v == base == counts[(j+1) % d] and columns[j] and columns[p]:
            require(len(columns[j]) == len(columns[p]), j, p)
            g = abs(y[j] - y[p])
            if g > gap:
                gap, start = g, j
    return base, gap, start, columns, counts


def subsets(values):
    """All nonempty subsets, without the proposed endpoint structure."""
    return [[x for j, x in enumerate(values) if (mask >> j) & 1]
            for mask in range(1, 1 << len(values))]


def brute_endpoints(a, b, q, k, sigma):
    """Independent construction of columns and exhaustive endpoint search."""
    d = a*a + b*b
    col = [[] for _ in range(d)]
    for y in range(q):
        # Inverse coordinates x=(aX-bY)/d and y_old=(bX+aY)/d.
        for x in range(d):
            if (a*x-b*y) % d == 0 and (b*x+a*y) % d == 0:
                col[x].append(y)
                break
        else:
            raise AssertionError("missing residue")
    opt = max if sigma == 1 else min
    base = opt(sum(len(col[(i+r) % d]) for r in range(k)) for i in range(d))
    groups = list(map(subsets, col))
    best, tests = 0, 0
    for j in range(d):
        p = (j+k) % d
        middle = sum(len(col[(j+r) % d]) for r in range(1, k))
        for left in groups[j]:
            for right in groups[p]:
                tests += 1
                g = max(min(left)-max(right), min(right)-max(left))
                if g <= 0:
                    continue
                marked = len(left) + len(right)
                count = middle + (marked if sigma == 1 else
                                  len(col[j]) + len(col[p]) - marked)
                improvement = sigma * (count-base)
                if improvement > 0:
                    require(improvement == 1 and len(col[j]) == len(col[p]),
                            a, b, q, k, sigma, j, left, right)
                    best = max(best, g)
    return base, best, tests


def search_counterexamples():
    n_vectors = cases = tests = 0
    for a in range(1, 6):
        for b in range(1, a+1):
            d = a*a + b*b
            if gcd(a, b) != 1 or d > 34:
                continue
            n_vectors += 1
            for q in range(1, 3*d+1):
                for k in range(1, d+1):
                    for sigma in [1, -1]:
                        base, gap = window(a, b, q, k, sigma)[:2]
                        x, y, pairs = brute_endpoints(a, b, q, k, sigma)
                        require((base, gap) == (x, y), a, b, q, k, sigma,
                                (base, gap), (x, y))
                        tests += pairs
                        cases += 1
    print("primitive directions d<=34:", n_vectors)
    print("window tests (1<=q<=3d, 1<=k<=d, both signs):", cases)
    print("nonempty pairs of marked subsets:", tests)
    print("counterexamples to the endpoint rule:", 0)


TABLE = {
    1: [[0, 3, 4, 4, 3], [0, 0, 1, 1, 3], [0, 0, 1, 0, 2],
        [0, 2, 0, 1, 0], [0, 3, 1, 1, 0]],
    -1: [[0, 3, 4, 4, 3], [0, 3, 1, 1, 0], [0, 2, 0, 1, 0],
         [0, 0, 1, 0, 2], [0, 0, 1, 1, 3]]
}


def five_table():
    # Once q>=5, adding five rows adds one site to every column.
    for sigma in [1, -1]:
        for q in range(4, 30):
            for k in range(1, 11):
                require(window(2, 1, q, k, sigma)[1] == TABLE[sigma][q % 5][k % 5],
                        q, k, sigma)
        print("d=5 gaps, sign", sigma, "rows q mod 5, columns k mod 5")
        for r in TABLE[sigma]:
            print(*r)
    possible = set()
    for sigma in [1, -1]:
        for row in TABLE[sigma]:
            for s, g in enumerate(row):
                for c in range(1, 9):
                    if ((sigma*c - s*s) % 5 == 0 and sigma*c % 4 != 2
                            and c < 2*g + sigma):
                        possible.add((sigma*c, g))
    require(possible == {(1, 3), (1, 2), (4, 4), (-1, 4), (-4, 3)}, possible)
    print("feasible (signed norm, gap) after congruence tests:", sorted(possible))


def witness(h, n, sigma, u):
    """Build the proposed rectangle and count its sites by row inequalities.

    Use a positive integer A and signed B with t=B/A. Write
    U'=AX+BY and V'=AY-BX, whose scale is sqrt(D), D=5(A^2+B^2).
    The center is given by u2=2U'_0 and v2a=2A V'_0.
    """
    require(directions(h, sigma) == [(2, 1)], h, sigma)
    q, k = rounded(h, 5, sigma), rounded(n, 5, sigma)
    base, g, j, col, _ = window(2, 1, q, k, sigma)
    c = sigma*(k*k - 5*n*n)
    require(threshold(h, 5, q, sigma, g, c) > 0 and g > 0, h, n)
    jl, jr = col[j], col[(j+k) % 5]
    order = 1 if jl[0] > jr[0] else -1
    yl, yr = (jl[0], jr[0]) if order == 1 else (jl[-1], jr[-1])
    t = sigma * order * u/k
    A, B = t.denominator, t.numerator
    D = 5*(A*A + B*B)
    u2 = A*(2*j + k) + B*(yl+yr)
    v2a = (A*A + B*B)*(q-1) - B*u2
    # Irrational side lengths in these coordinates exclude all boundary sites.
    require(isqrt(D)**2 != D, h, n, D)
    long_limit = isqrt(n*n*D - 1)
    short_limit = isqrt(A*A*h*h*D - 1)
    # Y=(A V'+B U')/(A^2+B^2). Bound every possible integer row.
    y_span = isqrt(5*(A*h + abs(B)*n)**2 // (A*A+B*B))
    total = 0
    for y in range(-((y_span-q+1)//2), (q-1+y_span)//2 + 1):
        bounds = []
        for m, z, limit in ((2*A, 2*B*y-u2, long_limit),
                            (-2*A*B, 2*A*A*y-v2a, short_limit)):
            # |m X+z| <= limit.
            if m < 0:
                m, z = -m, -z
            bounds.append((-((limit+z)//m), (limit-z)//m))
        lo, hi = max(x[0] for x in bounds), min(x[1] for x in bounds)
        # X = 3Y modulo 5 for the vector (2,1).
        total += max(0, (hi-3*y)//5 - (lo-1-3*y)//5)
    require(total == base + sigma, h, n, total, base)
    print(h, n, sigma, q, k, sigma*c, g, t, u2, v2a, base, total, sep=",")


def examples():
    print("h,n,sign,q,k,signed_norm,gap,t,u2,v2a,baseline,constructed")
    witness(14, 1292, 1, Fraction(27, 100))
    witness(27, 305, -1, Fraction(1, 4))
    witness(485, 987, 1, Fraction(12, 25))
    witness(485, 1292, 1, Fraction(1, 3))
    # A short-length counterexample to applying the asymptotic rule universally.
    h, n, sigma = 2, 3, 1
    require(directions(h, sigma) == [(2, 1)], "width two")
    q, k = rounded(h, 5, sigma), rounded(n, 5, sigma)
    base, gap = window(2, 1, q, k, sigma)[:2]
    c = k*k-5*n*n
    require((base, gap, c) == (7, 4, 4) and threshold(h, 5, q, sigma, gap, c) == 0)
    diagonal = window(1, 1, rounded(h, 2, 1), rounded(n, 2, 1), 1)[0]
    require(diagonal == 8)
    print("h=2 n=3 equality test fails, baseline 7, diagonal 8")
    # A tie of different squared norms and one of identical squared norms.
    require(directions(381, 1) == [(1, 1), (7, 1)])
    require(directions(6842, -1) == [(7, 4), (8, 1)])
    print("tied winners verified at h=381 (maximum), h=6842 (minimum)")


if __name__ == "__main__":
    five_table()
    examples()
    search_counterexamples()
