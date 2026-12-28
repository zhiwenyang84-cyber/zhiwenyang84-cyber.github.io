"""Evaluate the exact formulas in Papers I and IV using integer arithmetic.

Example: python3 count.py 7 5
         python3 count.py 100000000000000000000 14
Usage:   python3 count.py LENGTH WIDTH
Run python3 count.py --test to compare with the supplied finite results.
"""
import argparse
import csv
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
helpers = run_path(str(HERE / "verify-correction.py"))
directions = helpers["directions"]
rounded = helpers["rounded"]
threshold = helpers["threshold"]


def fixed_direction(h, n, a, b, sign):
    """Per-direction corrected count using O(d) space and no list of q rows."""
    d = a*a + b*b
    q = rounded(h, d, sign)
    k = rounded(n, d, sign)
    c = sign * (k*k - d*n*n)
    slope = (-b * pow(a, -1, d)) % d
    rows = [slope*j % d for j in range(d)]
    counts = [(q+d-1-y)//d for y in rows]
    t, s = divmod(k, d)
    windows = [t*q + sum(counts[:s])]
    for j in range(d-1):
        windows.append(windows[-1] - counts[j] + counts[(j+s) % d])
    optimum = (max if sign == 1 else min)(windows)
    gap = 0
    for j in range(d):
        p = (j+s) % d
        if windows[j] == windows[(j+1) % d] == optimum and counts[j] and counts[p]:
            gap = max(gap, abs(rows[j] - rows[p]))
    return optimum + sign * (threshold(h, d, q, sign, gap, c) > 0)


def long_formula(n, h):
    result = []
    for sign, choose in ((-1, min), (1, max)):
        result.append(choose(fixed_direction(h, n, a, b, sign)
                             for a,b in directions(h, sign)))
    return tuple(result)


def extrema(n, h):
    if h < 1 or n < h:
        raise ValueError("Require integer length >= width >= 1.")
    k = isqrt(2*n*n)
    if h == 1:
        return k//2, k+1
    if h == 2:
        R = isqrt(5*n*n)+1
        return k, R+int(R*R-5*n*n == 1 or n in (3,7,8,12))
    if h == 3:
        P = isqrt(5*n*n)
        return P+P//5, (5*(k+1)+1)//2
    if h == 4:
        return 5*k//2, 3*(k+1)+int((k+1)**2-2*n*n == 1)
    if h == 5:
        j,i = divmod(isqrt(10*n*n),10)
        return 15*j+(0,1,2,4,5,6,8,10,11,13)[i]-int(n == 7), 4*(k+1)
    lower = 2**22 * (h+1)**11
    if n < lower:
        raise ValueError(f"Outside the proved range for this calculator. "
                         f"At width {h} the sufficient bound is n >= {lower}.")
    return long_formula(n,h)


def check():
    tested = 0
    for file in ("results.csv","width5.csv"):
        with (HERE/file).open(encoding="utf8") as f:
            for row in csv.DictReader(f):
                if row["domain"] != "all":
                    continue
                n,h = int(row['n']),int(row['h'])
                assert extrema(n,h) == (int(row['min']),int(row['max']))
                tested += 1
    print("Agreement with unrestricted finite enumerations:", tested)
    for h in range(1,6):
        lower = 2**22 * (h+1)**11
        for n in range(lower,lower+500):
            assert long_formula(n,h)==extrema(n,h)
    print("Agreement of the general and short-width formulas: 2500 cases")
    # Test the alternating Pell corrections for width 14, including both branches.
    a,n = 1,0
    discovered = set()
    for _ in range(35):
        a,n = 9*a+20*n,4*a+9*n
        if n >= 2**22 * 15**11:
            assert a*a-5*n*n==1
            assert extrema(n,14)[1] == (32*a+4)//5 + int(a%5==4)
            discovered.add(a%5)
    assert discovered == {1,4}
    print("Both branches of the positive Pell test at width 14 passed.")


if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("length", type=int, nargs="?")
    ap.add_argument("width", type=int, nargs="?")
    ap.add_argument("--test", action="store_true")
    args=ap.parse_args()
    if args.test:
        check()
    elif args.length is None or args.width is None:
        ap.error("Please provide length and width.")
    else:
        try:
            lo,hi=extrema(args.length,args.width)
        except ValueError as error:
            ap.error(str(error))
        print(f"minimum={lo} maximum={hi}")
