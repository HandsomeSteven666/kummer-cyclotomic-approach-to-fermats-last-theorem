"""Check the three-edge divisor, the wild leading digit and the residue transfer."""

from itertools import combinations
from math import gcd

from flint import fmpz_mod_poly_ctx, fmpz_poly
from sympy import factorint, isprime, primitive_root


def quadratic(x, y):
    return x*x + x*y + y*y


def teich(x, p, depth):
    modulus = p**depth
    return pow(x % p, p**(depth-1), modulus)


def projected_orders(raw, p, depth):
    modulus = p**depth
    return sum(pow(teich(k, p, depth), -1, modulus) * (raw[k]-raw[-k])
               for k in range(1, p)) * pow(p-1, -1, modulus) % modulus


def phase_rows(p):
    q = next(n for n in range(3*p+1, 10000, 3*p) if isprime(n))
    g = int(primitive_root(q))
    # Lift the actual roots to q^3 before evaluating the integer gcd test.
    modulus = q**3
    g = pow(g, q*q, modulus)
    rho = pow(g, (q-1)//3, modulus)
    z = pow(g, (q-1)//p, modulus)
    tested = 0
    nonzero = 0
    vectors = []
    for ts in [(0, 1, -1)] + [(1, t, -1-t) for t in range(p)]:
        t0, t1, t2 = ts
        rows = []
        b = rho*pow(z, t1, modulus) % modulus
        a = b*rho*pow(z, t0, modulus) % modulus
        triple = (a, b, 1)
        assert sum(pow(x, p, modulus) for x in triple) % modulus == 0
        for i, (x, y) in enumerate(zip(triple, (b, 1, a))):
            raw = [int(quadratic(x*pow(z, k, modulus), y) % modulus == 0)
                   for k in range(p)]
            assert sum(raw) == 1
            projected = projected_orders(raw, p, 3)
            t = ts[i] % p
            expected = 0 if not t else -2*pow((p-1)*teich(t, p, 3), -1, p**3)
            assert (projected-expected) % p**3 == 0
            rows.append(projected)
        vanishes = 0 in [t % p for t in ts] or (t1*t1+t1+1) % p == 0
        assert (sum(rows) % p**3 == 0) == vanishes
        assert (sum(rows) % p != 0) == (not vanishes)
        if all(t % p for t in ts):
            for r in range(p):
                if (r*r+r+1) % p == 0:
                    divisor = gcd(modulus, pow(b, 3*(r+1), modulus)-pow(a, 3*r, modulus))
                    assert divisor == (modulus if r == t1 else 1)
        vectors.append(tuple(x % p for x in rows))
        tested += 1
        nonzero += not vanishes
    for t, s in combinations(range(1, p-1), 2):
        col_t, col_s = vectors[t+1], vectors[s+1]
        determinant = (col_t[1]-col_s[1]) - (col_t[2]-col_s[2])
        assert (determinant % p == 0) == ((1+t+s+2*t*s) % p == 0)
    return tested, nonzero


def full_tame_product(p, depth):
    # Use a=1, b=-1, c=p^depth to retain the wild leading terms. The two
    # varying edges have different norms here. Factor both of them in full.
    c, m = p**depth, p**depth
    cyclotomic = list(fmpz_poly.cyclotomic(m))
    results = []
    for x, sign in [(-1, 1), (1, -1)]:
        total = count = 0
        for prime, w in factorint(quadratic(x**p, c**p)).items():
            q = int(prime)
            if q % p != 1:
                continue
            ring = fmpz_mod_poly_ctx(q)
            X = ring.gen()
            for factor, _ in ring(cyclotomic).factor()[1]:
                z = pow(X, p**(depth-1), factor)
                raw = [int(quadratic(x*pow(z, k, factor), c) % factor == 0)*w
                       for k in range(p)]
                marked = sign*projected_orders(raw, p, depth)
                value = pow(1-X, (q**factor.degree()-1)//m, factor)
                index = next(i for i in range(m) if pow(X, i, factor) == value)
                total += marked*index
                count += 1
        assert total % m == -2*p**(depth-1) % m
        results.append((count, total % m))
    return results


def residue_transfer(p, depth, q):
    # Scale the primitive valuation at each conjugate by its inverse character,
    # then compare the whole product with the prime-field residue of p.
    m = p**depth
    ring = fmpz_mod_poly_ctx(q)
    X = ring.gen()
    g = int(primitive_root(q))
    ref = pow(g, (q-1)//p, q)
    exponent = count = 0
    for factor, _ in ring(list(fmpz_poly.cyclotomic(m))).factor()[1]:
        z = int(pow(X, m//p, factor)[0])
        k = next(i for i in range(1, p) if pow(ref, i, q) == z)
        # At this marking, the phase in z coordinates scales by k^{-1}.
        unit = pow(1-X, (q**factor.degree()-1)//p, factor)
        value = next(i for i in range(p) if pow(ring(z), i, factor) == unit)
        exponent += k*value
        count += 1
    assert pow(ref, exponent, q) == pow(p, (q-1)//p, q)
    return count


def shallow_local_point():
    p, q = 37, 714619
    m = p*p
    assert isprime(q) and primitive_root(q) == 2
    assert pow(p, (q-1)//p, q) == 1
    eta = pow(2, (q-1)//m, q)
    assert eta == 557880
    unit = 1
    for i in range(p):
        conjugate = 1
        for j in range(1, p):
            mark = teich(j, p, 2)*pow(1+p, i, m) % m
            conjugate = conjugate*(1-pow(eta, mark, q)) % q
        unit = unit*pow(conjugate, pow(1+p, p-1-i, m), q) % q
    assert unit == 153437
    assert pow(unit, (q-1)//m, q) == pow(eta, 1184, q)
    a, b = 27074869582, 440536
    modulus = q*q
    assert (pow(a, p, modulus)+pow(b, p, modulus)+1) % modulus == 0
    rho, z = pow(2, (q-1)//3, q), pow(eta, p, q)
    for x, y, t in [(a, b, 1), (b, 1, 2), (1, a, -3)]:
        assert (x-y*rho*pow(z, t, q)) % q == 0
        assert quadratic(pow(x, p, modulus), pow(y, p, modulus)) % modulus == 321926*q
    return q, 1184//p


if __name__ == "__main__":
    phase_counts = [phase_rows(p) for p in [5, 7, 11, 13, 17, 19, 31, 37, 67]]
    print("Projective directions and surviving cyclic products:",
          *(sum(row[i] for row in phase_counts) for i in (0, 1)))
    for p, h in [(5, 2), (5, 3), (7, 2)]:
        print("Tame prime ideals and projected symbol indices:", p, h, full_tame_product(p, h))
    print("Prime ideals in critical-depth residue transfers:",
          sum(residue_transfer(p, h, q) for p, h, q in
              [(5, 2, 11), (5, 2, 151), (5, 3, 101), (7, 2, 29), (7, 2, 197)]))
    print("Local point with multiplicity one; prime and second digit:", shallow_local_point())
