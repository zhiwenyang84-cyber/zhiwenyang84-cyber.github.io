"""Exact checks for Fixed-level visits in a family of quadratic rotation walks.

Python 3.9+ with assertions enabled. Run python3 pellwalk.py > pellwalk.csv.
The prefix of length N uses times 0,...,N-1, including the initial zero.
"""
from math import isqrt

LIMIT = 1_000_000
SAMPLES = (1_000, 10_000, 100_000, LIMIT)


def step_poly(b, now, prev):
    """T(z)*now-z^(2b)*prev, in ascending powers."""
    a = 2*b
    T = [b+1]+[a]*(a-1)+[b+1]
    ans = [0]*(len(now)+a)
    for i, c in enumerate(T):
        for j, d in enumerate(now):
            ans[i+j] += c*d
    for j, d in enumerate(prev):
        ans[a+j] -= d
    return ans


def expected_profiles(b):
    a = 2*b
    # U_0, U_1 and V_0, V_1.
    up, u = [1], [b+1]+[a]*(a-1)+[b]
    vp, v = [], [1]*a
    profiles = {1:up}
    while sum(v) <= LIMIT:
        profiles[sum(v)] = v
        if sum(u) <= LIMIT:
            profiles[sum(u)] = u
        up, u = u, step_poly(b, u, up)
        vp, v = v, step_poly(b, v, vp)
    return profiles


def check(b):
    a, d = 2*b, b*b+1
    profiles = expected_profiles(b)
    counts = [1]
    height = 0
    zeros = [0]
    first = [0]
    snapshots = {}
    for N in range(1, LIMIT+1):
        if N in profiles:
            assert counts == profiles[N]
        if N in SAMPLES:
            snapshots[N] = (counts[:5], len(first)-1)
        if N == LIMIT:
            break
        j = isqrt(d*N*N)-b*N
        height += (1 if j % 2 == 0 else -1)
        assert 0 <= height <= len(counts)
        if height == len(counts):
            first.append(N)
            counts.append(0)
        counts[height] += 1
        if height == 0:
            zeros.append(N)
    # First-hit and digit formulas checked up to the full cutoff.
    v, u = 0, 1
    records = []
    sums = [0]
    while v < LIMIT:
        records += [v+j*u for j in range(a) if v+j*u < LIMIT]
        v = a*u+v
        u = a*v+u
        sums = [x+2*j*v for j in range(b+1) for x in sums if x+2*j*v < LIMIT]
    assert records == first
    assert sums == zeros
    for index, w in enumerate(zeros):
        head, digit = divmod(index, b+1)
        z = zeros[head]
        # ceil(lambda*z) with lambda=2b^2+1+2b*sqrt(d).
        shifted = (2*b*b+1)*z + isqrt(4*b*b*d*z*z) + int(z > 0)
        assert w == shifted + 4*b*digit
    for N, (row, highest) in snapshots.items():
        print(b, N, *row, highest, sum(i <= N for i in profiles), sep=',')


if __name__ == "__main__":
    print("b,N,C0,C1,C2,C3,C4,highest_level,complete_profiles_checked")
    for b in (1, 2, 3, 5):
        check(b)
