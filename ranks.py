"""Joint ranks from Theorem 2. Example: python ranks.py 5 5 5 5 5"""
from itertools import combinations
from math import comb, isqrt
import sys

FIELDS = (1, 2, 3, 7, 11)
THRESHOLDS = (2, 3, 1, 2, 4)


def primes(limit):
    sieve = bytearray(b'\x01') * (limit+1)
    for p in range(2, isqrt(limit)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((limit-p*p)//p+1)
    return [p for p in range(2, limit+1) if sieve[p]]


def splitting(d, p):
    """1 for split, 0 for ramified, -1 for inert."""
    disc = -d if d % 4 == 3 else -4*d
    if disc % p == 0:
        return 0
    if p == 2:
        return 1 if disc % 8 == 1 else -1
    return 1 if pow(disc, (p-1)//2, p) == 1 else -1


def calculate(cutoffs):
    if len(cutoffs) != 5 or min(cutoffs) < 0:
        raise ValueError("Use five nonnegative integer cutoffs, with 0 to omit a field.")
    pool = primes(max(cutoffs))
    sets = []
    minus = remaining = 0
    rows = []
    for d, h, x in zip(FIELDS, THRESHOLDS, cutoffs):
        if not x:
            continue
        data = {p: splitting(d, p) for p in pool if p <= x}
        below = {p for p, sign in data.items() if sign != -1 or p*p <= x}
        e = len(below)
        s = sum(v == 1 for v in data.values())
        b = int(x >= h)
        rows.append((d, x, e, s, b, e*s+b, comb(e+s, 2)+b))
        minus += e*s+b
        remaining += comb(s, 2)
        sets.append(below)
    # Inclusion-exclusion counts shared pairs without enumerating pairs.
    edges = sum((-1)**(k+1)*comb(len(set.intersection(*group)), 2)
                for k in range(1, len(sets)+1) for group in combinations(sets, k))
    return rows, minus, minus + remaining + edges


if __name__ == "__main__":
    try:
        rows, minus, full = calculate([int(x) for x in sys.argv[1:]] or [5]*5)
    except ValueError as exc:
        sys.exit(str(exc))
    print("d X e s b negative full")
    for row in rows:
        print(*row)
    print(f"Joint negative rank = {minus}. Joint full rank = {full}.")
