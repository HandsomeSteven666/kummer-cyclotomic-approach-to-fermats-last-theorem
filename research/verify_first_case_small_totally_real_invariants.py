"""Exhaust the monic irreducible polynomials with every root in the fixed interval."""

import argparse
import csv
from collections import Counter
from fractions import Fraction
from math import ceil, comb, factorial, floor, isqrt
from pathlib import Path

from flint import arb, ctx, fmpq, fmpz_mat, fmpz_poly, nmod_poly
from sympy import Poly, Rational, Symbol, discriminant, expand, factorint, primerange, sqrt, totient


LEFT = fmpq(-651, 500)
RIGHT = fmpq(1339, 500)


def value_at(coefficients, x):
    value = coefficients[0]
    for coefficient in coefficients[1:]:
        value = value*x + coefficient
    return value


def sign_near_root_endpoint(root, poly, endpoint):
    boundary = arb(endpoint)
    if root < boundary:
        return -1
    if root > boundary:
        return 1
    if not value_at(poly, endpoint):
        return 0
    raise ArithmeticError("Insufficient root precision for the rational endpoint")


def interior_simple_roots(coefficients):
    f = fmpz_poly(coefficients[::-1])
    roots = []
    for z, mult in f.complex_roots():
        if mult != 1:
            return None
        if not z.imag.is_zero():
            assert not z.imag.contains(0)
            return None
        point = z.real
        if (sign_near_root_endpoint(point, coefficients, LEFT) <= 0 or
                sign_near_root_endpoint(point, coefficients, RIGHT) >= 0):
            return None
        roots.append(point)
    roots.sort(key=float)
    assert len(roots) == len(coefficients)-1
    assert all(a < b for a, b in zip(roots, roots[1:]))
    return roots


def enumerate_degree(d):
    counts = Counter()
    polynomials = []
    binomials = [[comb(d-i, k-i) for i in range(k+1)] for k in range(d+1)]
    endpoints = arb(LEFT), arb(RIGHT)

    def extend(prefix, critical, moments):
        k = len(prefix)
        coeffs = [c*b for c, b in zip(prefix, binomials[k])] + [0]
        lower, upper = None, None
        # P_k(c) must alternate in sign along the critical points and interval ends.
        for i, x in enumerate([endpoints[0]] + critical + [endpoints[1]]):
            threshold = -value_at(coeffs, x)
            if (k-i) % 2 == 0:
                bound = int(threshold.lower().ceil().unique_fmpz())
                lower = bound if lower is None else max(bound, lower)
            else:
                bound = int(threshold.upper().floor().unique_fmpz())
                upper = bound if upper is None else min(bound, upper)
        assert lower is not None and upper is not None
        # Newton's identity says the next power sum is initial_moment-k*c.
        initial_moment = -sum(prefix[i]*moments[k-i] for i in range(1, k))
        provisional = moments + [initial_moment]
        # Positivity of Gram matrices for 1, (x-left)(right-x), x-left, right-x.
        if k % 2:
            weights = ((651, 500), (1339, -500))
        else:
            weights = ((1,), (651*1339, (1339-651)*500, -500**2))
        for weight in weights:
            size = (k-len(weight)+1)//2 + 1
            local = [sum(c*provisional[h+i] for i, c in enumerate(weight))
                     for h in range(2*size-1)]
            matrix = [[local[i+j] for j in range(size)] for i in range(size)]
            offset = int(fmpz_mat(matrix).det())
            minor = int(fmpz_mat([row[:-1] for row in matrix[:-1]]).det()) if size > 1 else 1
            assert minor > 0
            slope = -k*weight[-1]*minor
            if slope > 0:
                lower = max(lower, (-offset)//slope + 1)
            else:
                upper = min(upper, (offset-1)//(-slope))
        for c in range(lower, upper + 1):
            coeffs[-1] = c
            roots = interior_simple_roots(coeffs)
            if roots is None:
                continue
            counts[k] += 1
            if k < d:
                extend(prefix+[c], roots, moments+[initial_moment-k*c])
            else:
                f = fmpz_poly(coeffs[::-1])
                if len(f.factor()[1]) == 1:
                    polynomials.append(tuple(coeffs))

    extend([1], [], [d])
    return polynomials, [counts[k] for k in range(1, d+1)]


def published_classes():
    base = Path(__file__).with_name("first_case_small_span_representatives_9_15.txt")
    classes = {d: set() for d in range(9, 16)}
    constrained = {d: set() for d in classes}
    for line in base.read_text(encoding="utf-8").splitlines():
        if not line or line.startswith("#"):
            continue
        c = list(map(int, line.split()))
        d = len(c)-1
        f = fmpz_poly(c[::-1])
        factors = f.factor()[1]
        assert c[0] == 1 and len(factors) == 1 and factors[0][1] == 1, c
        roots = f.complex_roots()
        assert all(z.imag.is_zero() and v == 1 for z, v in roots), c
        ends = sorted((z.real for z, _ in roots), key=float)
        assert ends[-1]-ends[0] < 4, c
        mean = fmpq(-c[1], d)
        canonical = []
        for sign in (-1, 1):
            normalized = sign**d*f(fmpz_poly([sign*floor(sign*mean), sign]))
            canonical.append(tuple(map(int, reversed(normalized.coeffs()))))
            for shift in range(floor(LEFT-sign*mean), ceil(RIGHT-sign*mean)+1):
                translated = sign**d*f(fmpz_poly([-sign*shift, sign]))
                coefficients = tuple(map(int, reversed(translated.coeffs())))
                if interior_simple_roots(list(coefficients)) is not None:
                    constrained[d].add(coefficients)
        representative = min(canonical)
        assert representative not in classes[d], c
        classes[d].add(representative)
    target = [21, 18, 11, 16, 4, 10, 7]
    assert [len(classes[d]) for d in range(9, 16)] == target
    assert [n for n in range(1, 801) if totient(n) == 20] == [25, 33, 44, 50, 66]
    return constrained


def check_nonic(candidates):
    f = fmpz_poly([1, -25, -10, 63, 0, -51, 15, 12, -7, 1])
    assert candidates[9] == {tuple(map(int, reversed(f.coeffs())))}
    assert all(not candidates[d] for d in range(10, 16))
    disc = int(f.discriminant())
    assert disc == 9685993193 and 4**9*value_at(list(reversed(f.coeffs())), fmpq(27,4)) == 1915458362911
    assert 179*3779*2831671 == 1915458362911
    for p in (disc, 179, 3779, 2831671):
        assert not any(p % d == 0 for d in range(2, isqrt(p)+1))
    assert f(4) % 31 == 0 and f.derivative()(4) % 31 != 0
    assert all((a**3-4*a+4) % 31 for a in range(31))
    p = 179
    j = 27*pow(4, -1, p) % p
    assert f(j) % p == 0 and f.derivative()(j) % p != 0 and disc % p
    density = 1-sum(Fraction((-1)**k, 6**k*factorial(k)) for k in range(10))
    assert density == Fraction(561415460779, 3656994324480)
    print("Nonic discriminant, unique tame inertia, cubic witness and orbit density verified.")


def certify_cubic_kernels(rows):
    reduced = [(d, list(map(int, text.split())), norm, disc)
               for d, text, norm, disc in rows]
    output = []
    count = 0
    for d, coefficients, norm, disc in reduced:
        if d < 3:
            output.append(("", "", ""))
            continue
        private = next((int(q) for q, v in factorint(norm).items()
                        if q > 3 and v == 1 and
                        all(D % q and (not c[-1] or c[-1] % q) and
                            (c == coefficients or A % q) for _, c, A, D in reduced)), None)
        assert private and not any(private % n == 0 for n in range(2, isqrt(private)+1))
        assert norm % private == 0 and norm % (private**2)
        jprivate = 27*pow(4, -1, private) % private
        assert value_at(coefficients, jprivate) % private == 0
        witness = None
        for p in primerange(3, 100):
            for j, m in nmod_poly(coefficients[::-1], p).roots():
                j = int(j)
                if m == 1 and j and all((r**3-j*r+j) % p for r in range(p)):
                    witness = (int(p), j)
                    break
            if witness:
                break
        assert witness
        output.append((private, *witness))
        count += d
    if len(reduced) == 25:
        assert count == 91
    return output


def check_all_base_fields(rows):
    """Check the private transpositions, the repeated fields, and the two block systems."""
    by_disc = {}
    for d, vector, _, disc in rows:
        if d >= 3:
            by_disc.setdefault(disc, []).append(fmpz_poly(list(map(int, vector.split()))[::-1]))
    tuples = [(1957, 103, 3), (2777, 2777, 2), (36497, 36497, 3),
              (24217, 397, 5), (592661, 592661, 13), (25164057, 8388019, 31),
              (20134393, 283583, 7), (30653489, 21911, 3),
              (1299600812, 324900203, 37), (9685993193, 9685993193, 41)]
    ds = []
    for disc, q, r in tuples:
        f, = by_disc[disc]
        d = f.degree()
        assert q > d and disc % q == 0 and disc % q**2 and disc % r
        assert not any(q % i == 0 for i in range(2, isqrt(q)+1))
        assert all(other == disc or other % q for other in by_disc)
        factors = nmod_poly(list(map(int, f.coeffs())), r).factor()[1]
        assert sorted((g.degree(), e) for g, e in factors) == [(1, 1), (d-1, 1)]
        ds.append(d)
    for disc, transform in [(148, [-1, -1, 1]), (49, [2, 1, -1]),
                            (725, [-1, 1, 2, -1])]:
        f, g = by_disc[disc]
        assert not f(fmpz_poly(transform)) % g
    x = Symbol("x")
    s = sqrt(5)
    half = Rational(1, 2)
    u = x**2-(3+s)*x/2+(-1+s)/2
    v = x**3-(3+s)*x**2/2+(-3+s)*x/2+(1+s)/2
    for disc, h, expected, norm in [(725, u, (11-s)*half, 29),
                                    (485125, v, (127+11*s)*half, 3881)]:
        source = by_disc[disc][0]
        assert list(map(int, reversed(source.coeffs()))) == Poly(expand(h*h.xreplace({s: -s})), x).all_coeffs()
        assert expand(discriminant(h, x)-expected) == 0
        assert expand(expected*expected.xreplace({s: -s})) == norm
        assert not any(norm % i == 0 for i in range(2, isqrt(norm)+1))
    z = Fraction(5, 6)
    def permutation_average(d, t):
        return sum((t-1)**k/factorial(k) for k in range(d+1))
    no_hit = Fraction(1)
    for d in ds:
        no_hit *= permutation_average(d, z)
    no_hit *= permutation_average(3, z**2)*(2+z**3)*(2+z**6)/9
    same_blocks = ((1+z**4)/2)**2 * permutation_average(3, z)**2
    density = 1 - no_hit * (1+same_blocks)/2
    assert Fraction(93516789288285, 10**14) < density < Fraction(93516789288286, 10**14)
    print(f"18-class combined Frobenius density = {float(density):.15f}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-degree", type=int, default=15)
    parser.add_argument("--min-degree", type=int, default=1)
    parser.add_argument("--write", type=Path)
    parser.add_argument("--check-table", type=Path,
                        help="Recheck the split-field arithmetic on an existing interval list.")
    opts = parser.parse_args()
    assert 1 <= opts.min_degree <= opts.max_degree <= 15
    ctx.prec = 120
    if opts.check_table:
        with opts.check_table.open(encoding="utf-8") as data:
            table = list(csv.reader(data))[1:]
        inputs = [(int(d), c, int(n), int(s)) for d, c, n, s, *_ in table]
        assert Counter(d for d, *_ in inputs) == dict(enumerate([4, 3, 5, 4, 2, 2, 3, 1, 1], 1))
        for degree, c, norm, disc in inputs:
            coefficients = list(map(int, c.split()))
            poly = fmpz_poly(coefficients[::-1])
            assert poly.degree() == degree and poly.discriminant() == disc
            assert value_at(coefficients, fmpq(27,4))*4**degree == norm
        certificate = certify_cubic_kernels(inputs)
        assert certificate == [tuple(map(int, row[4:])) if row[4] else ("", "", "")
                               for row in table]
        check_nonic(published_classes())
        check_all_base_fields(inputs)
        print(f"{len(inputs)} interval polynomials; 91 independent cubic splitting fields.")
        return
    all_values = []
    imported = published_classes() if opts.max_degree >= 9 else {}
    if imported:
        check_nonic(imported)
    for degree in range(opts.min_degree, opts.max_degree + 1):
        if degree in imported:
            polynomials = sorted(imported[degree])
            detail = "verified published classes, with all integral shifts and signs"
        else:
            polynomials, counts = enumerate_degree(degree)
            detail = f"simple prefixes {counts}"
        for f in polynomials:
            value = value_at(f, fmpq(27, 4)) * 4**degree
            assert value.denominator == 1 and value > 0
            all_values.append((degree, " ".join(map(str, f)), int(value),
                               int(fmpz_poly(list(reversed(f))).discriminant())))
        print(f"degree {degree}: {len(polynomials)} irreducibles; {detail}",
              flush=True)
    if opts.write:
        certificate = certify_cubic_kernels(all_values)
        if len(all_values) == 25:
            check_all_base_fields(all_values)
        with opts.write.open("w", newline="", encoding="utf-8") as output:
            writer = csv.writer(output, lineterminator="\n")
            writer.writerow(["degree", "monic coefficients descending",
                             "norm(27-4J)", "polynomial discriminant", "private prime",
                             "cubic witness prime", "cubic witness J"])
            writer.writerows((*row, *cert) for row, cert in zip(all_values, certificate))


if __name__ == "__main__":
    main()
