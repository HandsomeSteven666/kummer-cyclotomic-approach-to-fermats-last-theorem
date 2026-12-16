"""Verify the finite chord tests, sextic tail estimates, and class-form examples."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, lcm

from flint import acb, arb, ctx, fmpq, fmpz_poly, nmod_mat, nmod_poly
from sympy import primerange

from verify_common_factors_of_the_two_pollaczek_minors import exponent_blocks


def ball(q):
    return arb(fmpq(q.numerator, q.denominator))


def chord_certificate():
    angles = sorted({Fraction(r, n) for n in range(2, 16) for r in range(1, n) if gcd(r, n) == 1})
    seen, counts = set(), Counter()
    z = fmpz_poly([0, 1])
    for a, b in combinations(angles, 2):
        c = (a-b) % 1
        largest = max(v.denominator for v in (a, b, c))
        if largest > 15:
            continue
        level = lcm(a.denominator, b.denominator)
        actions = [j for j in range(1, level) if gcd(j, level) == 1]
        key = min(tuple(sorted((j*a % 1, j*b % 1))) for j in actions)
        if key in seen:
            continue
        seen.add(key)
        gaps = [min(v, 1-v) for v in (a, b, c)]
        if len(set(gaps)) < 3:
            counts[largest, True] += 1
            continue
        for j in actions:
            w = sorted(min(j*v % 1, -j*v % 1) for v in (a, b, c))
            if (ball(w[-1]).sin_pi() > 2*ball(w[0]).sin_pi()):
                break
            # Equality of squared chord lengths is exact in the cyclotomic ring.
            def squared(v):
                h = int(level*v)
                return 2-z**h-z**(level-h)
            if not (squared(w[-1])-4*squared(w[0])) % fmpz_poly.cyclotomic(level):
                break
        else:
            raise AssertionError((a, b))
        counts[largest, False] += 1
    assert len(seen) == 81 and sum(n for (m, iso), n in counts.items() if not iso) == 56
    print("Chord orbits:", [(m, counts[m, True], counts[m, False]) for m in range(3, 16)])


def sextic(j):
    x = fmpz_poly([0, 1])
    return (x*x-x+1)**3-j*x*x*(x-1)**2


def small_tail_ranks(j):
    f = sextic(j)
    assert len(f.factor()[1]) == 1 and f.factor()[1][0][1] == 1
    checks = set(range(4, 33))
    for q in primerange(7, 5000):
        roots = nmod_poly(f.coeffs(), q).roots()
        if not roots:
            continue
        t = int(roots[0][0])
        for n in sorted(checks):
            _, rows = exponent_blocks(n)
            powers = [pow(t, k, q) for k in range(2*n)]
            if nmod_mat([[powers[k] for k in row] for row in rows], q).det():
                checks.remove(n)
        if not checks:
            return
    raise AssertionError((j, checks))


def convolution_windows(j):
    bounds = {3: (990, 800, 756, 988), 4: (879, 665, 581, 723), 5: (802, 575, 468, 561)}
    left, right = Fraction(1, 4), Fraction(1)
    for _ in range(110):
        v = (left+right)/2
        if (1-v)**3 > j*v*v:
            left = v
        else:
            right = v
    midpoint, error = (left+right)/2, (right-left)/2
    v = arb(fmpq(midpoint.numerator, midpoint.denominator), fmpq(error.numerator, error.denominator))
    R = acb(arb(1)/2, (v-arb(1)/4).sqrt())
    radius = abs(R)
    length = 32
    weights = [acb(0)] + [R**(s-1) for s in range(1, length+1)]
    inverse = {1: acb(1)}
    for d in range(2, 9):
        inverse[d] = -sum(inverse[d//s]*weights[s] for s in range(2, d+1) if d % s == 0)
    for D, limit in zip((1, 2, 4, 8), bounds[j]):
        coefficients = [acb(0) for _ in range(D*length+1)]
        for d in range(1, D+1):
            for s in range(1, length+1):
                coefficients[d*s] += inverse[d]*weights[s]
        residual = sum(abs(v) for v in coefficients[D+1:])
        discount = arb(1) if D == 8 else radius.sqrt()
        bound = discount*residual + radius**length/(1-radius)*sum(abs(inverse[d]) for d in range(1, D+1))
        assert bound < arb(limit)/1000, (j, D, bound)
        print("j, D, bound:", j, D, bound.str(8))
    small_tail_ranks(j)


def check_forms():
    total = 0
    for q in primerange(37, 1200):
        for j, linear, constant in ((-1, 1, 8), (1, 1, 6), (2, 0, 19)):
            # (2a+b)^2+(4c-b0^2)*b^2=4q for the form a^2+b0*a*b+c*b^2.
            disc = 4*constant-linear**2
            represented = False
            for b in range(isqrt(4*q//disc)+1):
                r = 4*q-disc*b*b
                u = isqrt(r)
                if u*u == r and (u-linear*b) % 2 == 0:
                    represented = True
                    break
            split = len(nmod_poly([j, -j, 0, 1], q).roots()) == 3
            original = len(nmod_poly(sextic(j).coeffs(), q).roots()) == 6
            assert represented == split == original
            total += 1
    print("Quadratic form, cubic splitting and six ratios:", total)


if __name__ == "__main__":
    ctx.prec = 140
    chord_certificate()
    for j in (3, 4, 5):
        convolution_windows(j)
    check_forms()
