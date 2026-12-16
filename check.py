"""Exact checks for the finite parts of the S-unit rank theorem.

Use Python 3.10 or later, with assertions enabled. No packages are needed.
Pairs (a,b) represent a+b*w in the integral basis used in the paper.
The code does not check any period conjecture or transcendence claim.
"""
from fractions import Fraction
from ranks import calculate
from itertools import combinations
from math import isqrt


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def wedge(a, b):
    return tuple(a[i]*b[j] - a[j]*b[i] for i, j in combinations(range(len(a)), 2))


def determinant(rows):
    if not rows:
        return 1
    return sum((-1)**j * entry * determinant([r[:j]+r[j+1:] for r in rows[1:]])
               for j, entry in enumerate(rows[0]))


class Ring:
    def __init__(self, d):
        self.d = d
        self.t = int(d % 4 == 3)
        self.n = (d+1)//4 if self.t else d

    def norm(self, z):
        a, b = z
        return a*a + self.t*a*b + self.n*b*b

    def conjugate(self, z):
        a, b = z
        return a+self.t*b, -b

    def mul(self, z, y):
        a, b = z
        c, d = y
        return a*c-self.n*b*d, a*d+b*c+self.t*b*d

    def quotient(self, a, b):
        n = self.norm(b)
        c, d = self.mul(a, self.conjugate(b))
        if c % n or d % n:
            return None
        return c//n, d//n

    def points(self, bound):
        # 4*N = (2a+t*b)^2 + (4n-t^2)*b^2 implies the box bound.
        m = 2*isqrt(bound) + 2
        return sorted(((a, b) for a in range(-m, m+1) for b in range(-m, m+1)
                       if 0 < self.norm((a, b)) <= bound),
                      key=lambda z: (self.norm(z), z))

    def primes(self, bound):
        # Trial division in nondecreasing norm removes all associates and
        # composites. These rings are Euclidean by the geometric argument.
        primes = []
        for z in self.points(bound):
            if self.norm(z) > 1 and all(self.quotient(z, p) is None for p in primes):
                primes.append(z)
        return primes

    def valuations(self, z, primes):
        require(self.norm(z) > 0, "zero has no valuation vector")
        result = []
        for p in primes:
            e = 0
            while (u := self.quotient(z, p)) is not None:
                z = u
                e += 1
            result.append(e)
        require(self.norm(z) == 1, "prime outside the specified set")
        return tuple(result)

    def residue(self, z, pi):
        q = self.norm(pi)
        x, y = self.mul(z, self.conjugate(pi))
        return x % q, y % q

    def verify_step(self, pi, others):
        q = self.norm(pi)
        representatives = {}
        for x in self.points(q-1):
            representatives.setdefault(self.residue(x, pi), x)
        require(len(representatives) == q-1 and (0, 0) not in representatives,
                "incomplete residue system")
        cases, largest = 0, Fraction(0)
        for rho in others:
            for r in representatives.values():
                a = self.mul(rho, r)
                b = representatives[self.residue(a, pi)]
                # If c=0 the multiplicative identity is already exact.
                c = self.quotient(sub(a, b), pi)
                require(c is not None and self.norm(c) < q, (self.d, pi, rho, r))
                require(max(map(self.norm, (a, b, sub(a, b)))) <= q*q, "height")
                cases += 1
                largest = max(largest, Fraction(self.norm(c), q))
        return cases, largest


# Each row lists a, b and the predicted boundary of [a/b].
# The last vector contains nonnegative coefficients annihilating all boundaries.
SEEDS = {
    2: ([(0, 1), (1, 1), (1, -1)], [
        ((-1, 0), (0, 1), (-1, 0, 0)),
        ((-1, 0), (-1, 1), (0, 1, 0)),
        ((-1, 0), (1, 1), (1, 0, -1)),
        ((-1, 0), (-1, 2), (6, 0, 0))], (6, 0, 0, 1)),
    7: ([(1, -1), (0, 1)], [
        ((-1, 0), (-1, 1), (-1,)),
        ((-1, 0), (0, 1), (2,))], (2, 1)),
    11: ([(1, -1), (0, 1), (2, 0)], [
        ((-1, 0), (-1, 1), (-1, 0, 0)),
        ((-1, 0), (3, 2), (6, 0, -3)),
        ((-1, 0), (-6, 2), (6, 3, 0)),
        ((-1, 1), (2, 0), (2, -1, 2))], (24, 2, 1, 3))
}
START = {1: 2, 2: 3, 3: 1, 7: 2, 11: 4}


def check_seed(O, cutoff):
    d = O.d
    initial = O.primes(cutoff)
    if d in (1, 3):
        require(len(initial) == (1 if d == 1 else 0), "initial prime count")
        w = (0, 1)
        require(O.norm(w) == 1 and O.norm(sub((1, 0), w)) == cutoff, "root")
        return
    primes, rows, weights = SEEDS[d]
    require(len(initial) == len(primes), "initial prime count")
    for p in initial:
        require(sum(O.quotient(p, r) is not None for r in primes) == 1, "prime basis")
    vs = []
    for a, b, expected in rows:
        require(O.mul(a, O.conjugate(b))[1] > 0, "wrong half-plane")
        require(max(map(O.norm, (a, b, sub(b, a)))) <= max(36, cutoff**2), "height")
        x, y, z = (O.valuations(v, primes) for v in (a, b, sub(b, a)))
        v = wedge(sub(x, y), sub(z, y))
        require(v == expected, (d, a, b, v, expected))
        vs.append(v)
    require(determinant(vs[:-1]) != 0, "boundary rank")
    require(min(weights) >= 0 and max(weights) > 0, "signs")
    for col in zip(*vs):
        require(sum(c*x for c, x in zip(weights, col)) == 0, "nonzero boundary")


def main():
    for d, first in START.items():
        O = Ring(d)
        check_seed(O, first)
        primes = O.primes(99)
        steps, checks, peak = 0, 0, Fraction(0)
        for j, pi in enumerate(primes):
            if O.norm(pi) <= first:
                continue
            # Check both orders within a tie, even though one order suffices.
            others = [r for k, r in enumerate(primes)
                      if k != j and O.norm(r) <= O.norm(pi)]
            cases, worst = O.verify_step(pi, others)
            steps += 1
            checks += cases
            peak = max(peak, worst)
        print(f"d={d:2d}  prime steps={steps:2d}  products={checks:5d}  max N(c)/q={peak}")
    rows, neg, full = calculate([5]*5)
    require([r[-2:] for r in rows] == [(3, 4), (3, 4), (1, 2), (2, 2), (7, 11)],
            "individual ranks in the example")
    require((neg, full) == (16, 20), "joint ranks in the example")
    # Check the splitting calculation against actual prime generators.
    for d in START:
        O = Ring(d)
        basis = O.primes(99)
        for x in range(1, 100):
            row = calculate([x if k == d else 0 for k in START])[0][0]
            n = [O.norm(pi) for pi in basis if O.norm(pi) <= x]
            require((row[2], row[3]) == (len(set(n)), len(n)-len(set(n))),
                    ("prime counts", d, x))
    print("All seed, residue and example checks passed.")


if __name__ == "__main__":
    main()
