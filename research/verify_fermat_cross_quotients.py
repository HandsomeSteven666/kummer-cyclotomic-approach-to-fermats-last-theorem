"""Exact checks for the common divisor and cross-reciprocity manuscripts."""

from math import gcd

from flint import fmpz_poly
from sympy import Poly, Symbol, factorint, primerange


def phi(u, v, p):
    return sum(u**i * v**(p - 1 - i) for i in range(p))


def homogeneous(degree, *values):
    coefficients = [1] + [0] * degree
    for value in values:
        for i in range(1, degree + 1):
            coefficients[i] += value * coefficients[i - 1]
    return coefficients[-1]


def check_reduced_form(p):
    x = Symbol("x")
    variable = Poly(x, x)
    t = variable**p
    cyclotomic = Poly(sum(x**i for i in range(p)), x)
    linear = cyclotomic - t - 2
    w = linear**p + (t + 1) * cyclotomic**p
    divisor = variable * (variable + 1) * (t + 2) * (2 * t + 1)
    reduced = w.exquo(divisor)
    assert w.degree() == p*p - 1 and w.LC() == 2*p
    assert reduced.degree() == p*(p - 2) - 3
    assert w.diff().eval(0) == 2*p and w.diff().eval(-1) == p
    third_roots = variable**2+variable+1
    generic = reduced.exquo(third_roots) if p % 3 == 1 else reduced
    sum_polynomial = (t-variable).exquo(variable-1)*3
    assert sum_polynomial == (variable+1)*cyclotomic+linear
    assert generic.gcd(sum_polynomial).degree() == 0
    if p % 3 == 1:
        assert (((variable+1)**p-t-1) % third_roots**2).is_zero
    # A degree-preserving squarefree reduction proves squarefreeness over Q.
    for prime in primerange(5, 2000):
        if w.LC() % prime and w.set_modulus(prime).is_sqf:
            break
    else:
        raise AssertionError("no squarefree reduction found")
    if p <= 7:
        assert reduced.count_roots() == 0
    return reduced, prime


def lift_simple_root(poly, root, q):
    value = int(poly.eval(root))
    derivative = int(poly.diff().eval(root))
    return root - q * ((value // q) * pow(derivative, -1, q) % q)


def check_local_intersections(p, reduced):
    # Test genuine points of both equations modulo q^2, including their marks.
    checks = 0
    for q in primerange(5, 500):
        if q == p:
            continue
        for root in range(2, q):
            if reduced.eval(root) % q or reduced.diff().eval(root) % q == 0:
                continue
            if (root + 1) * (root**p + 2) * (2 * root**p + 1) % q == 0:
                continue
            modulus = q*q
            x = lift_simple_root(reduced, root, q) % modulus
            c_ab = phi(1, x, p) % modulus
            if gcd(c_ab, q) != 1:
                continue
            y = (c_ab - 2 - x**p) * pow(c_ab, -1, modulus) % modulus
            assert (1 + x**p + y**p) % modulus == 0
            assert homogeneous(p-2, 1, x, y) % modulus == 0
            assert phi(x, y, p) % modulus == phi(y, 1, p) % modulus == c_ab
            checks += 1
            if checks == 12:
                return checks
    assert checks
    return checks


def check_high_factors(p):
    for q in list(primerange(2, 50)):
        for k in (1, 2, 3):
            a = q**k
            modulus = q**(2*k + 1)
            assert a**p % modulus == 0
            for c in range(1, q):
                if (c**p + 1) % q:
                    continue
                if c == q-1:
                    assert gcd(homogeneous(p-2, a, 1, -1), modulus) == a
                else:
                    assert homogeneous(p-2, a, 1, c) % q


def matrix_rank(rows, p):
    pivots = {}
    for row in rows:
        for column in sorted(pivots):
            if row[column]:
                factor = row[column]
                row = [(u-factor*v) % p for u, v in zip(row, pivots[column])]
        lead = next((i for i, value in enumerate(row) if value % p), None)
        if lead is not None:
            inverse = pow(row[lead], -1, p)
            pivots[lead] = [value * inverse % p for value in row]
    return len(pivots)


def check_cross_ranks(p):
    rows = []
    for pair in range(3):
        for x in range(1, p):
            transformed = (-1-pow(x, -1, p)) % p
            row = [0] * (3*p)
            row[pair*p+x] = 1
            row[((pair-1) % 3)*p+transformed] = -x % p
            rows.append(row)
    assert matrix_rank(rows, p) == 2*p-1
    for pair in range(3):
        rows.append([int(column//p == pair) for column in range(3*p)])
    assert matrix_rank(rows, p) == 2*p+2
    weights = [0] + [(1+pow(s*(s+1), -1, p)) % p for s in range(1, p-1)] + [0]
    assert matrix_rank(rows + [weights + [0]*(2*p)], p) == 2*p+2
    # Set the first table to zero. The unrestricted two tables have zero kernel.
    assert matrix_rank([row[p:] for row in rows], p) == 2*p
    tables = []
    for i in range(3):
        values = [pow(s+2, i+1, p) + (s == i+1) for s in range(p-1)]
        tables.append(values + [-sum(values) % p])
    forcing = [
        [0] + [(tables[i][x]-x*tables[i-1][(-1-pow(x, -1, p)) % p]) % p
               for x in range(1, p)] for i in range(3)
    ]
    for i in range(3):
        following = forcing[(i+1) % 3]
        rhs = -forcing[i][-1]-sum(following)-sum(forcing[i-1])
        rhs += sum(following[s]*pow(s+1, -1, p) for s in range(1, p-1))
        assert (sum(w*v for w, v in zip(weights, tables[i]))-rhs) % p == 0


def tame_row(a, b, c, p):
    row = [0] * p
    for q, multiplicity in factorint(phi(a, b, p)).items():
        if q == p:
            continue
        z = b * pow(a, -1, q) % q
        log = {pow(z, s, q): s for s in range(p)}
        for s in range(p):
            residue = (1 - c * pow(a, -1, q) * pow(z, s, q)) % q
            assert residue
            row[s] += multiplicity * log[pow(residue, (q-1)//p, q)]
    return [v % p for v in row]


def check_tame_examples(p):
    # These are test triples for the tame reciprocity calculation alone.
    # They have the required local classes at p and are not integer FLT points.
    for c in (-p*p-1, p*p-1):
        a, b = 1, p*p
        triples = ((a, b, c), (b, c, a), (c, a, b))
        rows = [tame_row(*triple, p) for triple in triples]
        assert any(any(row) for row in rows)
        for i, (u, v, w) in enumerate(triples):
            reverse = tame_row(v, u, w, p)
            assert all((reverse[s] + rows[i][-1-s]) % p == 0 for s in range(p))
            for x in range(1, p):
                transformed = (-1-pow(x, -1, p)) % p
                assert (rows[i][x] - x*rows[i-1][transformed]) % p == 0


def check_generic_factor(p):
    x = fmpz_poly([0, 1])
    t = x**p
    cyclotomic = fmpz_poly([1]*p)
    w = (cyclotomic - t - 2)**p + (1+t)*cyclotomic**p
    divisor = x*(x+1)*(t+2)*(2*t+1)
    if p % 3 == 1:
        divisor *= x*x+x+1
    generic, remainder = divmod(w, divisor)
    assert remainder.is_zero()
    content, factors = generic.factor()
    assert len(factors) == 1
    irreducible, exponent = factors[0]
    assert exponent == 1 and content*irreducible*divisor == w
    return irreducible.degree()


if __name__ == "__main__":
    for p in (5, 7, 11, 13):
        reduced, prime = check_reduced_form(p)
        local_checks = check_local_intersections(p, reduced)
        print(f"p={p}: degree {reduced.degree()}, squarefree mod {prime}, "
              f"{local_checks} marked intersections mod q^2")
    for p in primerange(5, 101):
        check_high_factors(p)
        check_cross_ranks(p)
    for p in (5, 7):
        check_tame_examples(p)
    print("Valuations and both cross ranks through 97; four tame examples passed.")
    print("Exact generic irreducible degrees for all primes from 5 to 59:")
    for p in primerange(5, 60):
        print(p, check_generic_factor(p), flush=True)
