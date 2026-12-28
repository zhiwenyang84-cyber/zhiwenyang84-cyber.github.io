"""Independent integer checks of the zero profile and records in Paper IX.

Run python3 walk-check.py > walk-check.csv with assertions enabled.
"""
from math import isqrt


def profile_test(b, limit):
    # Pairs x,y represent x+y*sqrt(d) exactly.
    d = b*b+1
    D = b+1
    l, m = 2*b*b+1, 2*b

    def positive(x, y):
        if y == 0:
            return x > 0
        if y > 0:
            return x >= 0 or d*y*y > x*x
        return x > 0 and x*x > d*y*y

    powers = [(1, 0)]
    while positive(-powers[-1][0], limit-powers[-1][1]):
        p, q = powers[-1]
        powers.append((p*l+q*m*d, p*m+q*l))

    def profile(n):
        # Compare sqrt(d)*n with the prefixes of the Cantor distribution.
        # At scale i, each preceding branch contributes D**(i-1) zeros.
        x, y = 0, n
        count = 0
        for i in range(len(powers)-1, 0, -1):
            p, q = powers[i]
            for _ in range(b):
                if not positive(x-p, y-q):
                    break
                x, y = x-p, y-q
                count += D**(i-1)
        # The remaining threshold exceeds B=(b+sqrt(d))/2.
        assert positive(2*x-b, 2*y-1)
        return count+1

    height = zero_count = 0
    for n in range(1, limit+1):
        zero_count += height == 0
        assert zero_count == profile(n)
        height += (-1)**(isqrt(d*n*n)-b*n)
    return zero_count


def shift_test(b, limit):
    a = 2*b
    pell = [0, 1]
    while pell[-1] < limit:
        pell.append(a*pell[-1]+pell[-2])
    height = [0]
    for j in range(1, limit):
        height.append(height[-1]+(-1)**(isqrt(j*j*(b*b+1))-b*j))
    for i in range(1, len(pell)-1):
        q = pell[i]
        assert height[q] == (1 if i%2 else a*(i//2))
        for j in range(1, min(pell[i+1], limit-q)):
            assert height[q+j] == height[q]+(-1)**(i-1)*height[j]
    zeros = [i for i, h in enumerate(height) if h == 0]
    for index, n in enumerate(zeros):
        j, weight, k = index, 0, 0
        while j:
            j, digit = divmod(j, b+1)
            weight += 2*digit*pell[2*k+2]
            k += 1
        assert weight == n
    highest = -1
    for j, h in enumerate(height):
        if h > highest:
            highest = h
            r, t = divmod(h, a)
            assert pell[2*r]+t*pell[2*r+1] == j
    return len(zeros), highest


if __name__ == '__main__':
    print('b,profile_prefixes,zeros_at_12000,walk_terms,zeros_at_120000,highest')
    for b in range(1, 41):
        zeros = profile_test(b,12000)
        fields = [120000,*shift_test(b,120000)] if b<=25 else [0,'','']
        print(b,12000,zeros,*fields,sep=',')
