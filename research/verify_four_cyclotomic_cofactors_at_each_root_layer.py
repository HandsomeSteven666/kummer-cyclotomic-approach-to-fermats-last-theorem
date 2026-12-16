"""Wild local Fermat points and exact integer checks of primitive cofactor primes."""

from itertools import product
from math import gcd

from flint import fmpz_mod_poly_ctx
from sympy import factorint, integer_nthroot, n_order, primerange

from verify_second_case_sixth_order_contact_at_three_and_p import principal_root, valuation


def normalized_sum(u, v, p, digits):
    """Evaluate sum(u**i*v**(p-1-i))/p while retaining the digit lost to division."""
    modulus = p**(digits+1)
    value = sum(pow(u, i, modulus)*pow(v, p-1-i, modulus) for i in range(p)) % modulus
    assert value % p == 0
    return value//p


def local_point(p, D, h, sign, g_digit):
    N = p**D
    digits = 2*h+5
    base_digits = digits+D+2
    modulus = p**base_digits
    a, c = 1, sign*p**h
    b = -principal_root(1+c**p, p, p, base_digits)
    assert (a**p+b**p+c**p) % modulus == 0
    # g is a freely chosen local unit; no integer gcd or global Fermat point is assumed.
    g = 1+g_digit*p**(D+1)
    inv_g = pow(g, -1, modulus)
    bases = [(a*a-b*c)*inv_g, (a*a+a*c+c*c)*inv_g,
             (b*b-a*c)*inv_g, (b*b+b*c+c*c)*inv_g]
    roots = [principal_root(w, N, p, digits+1) for w in bases]
    k = ((a*a-g)//p**(D+1))*inv_g % p
    j = ((a*c)//p**(D+1))*inv_g % p
    predicted_digits = [(-k-j) % p, (-k+j) % p, -k % p, -k % p]
    delta = (a+b+c)*(a-b)*inv_g
    m = -(a+b+c)*c*inv_g
    assert valuation(delta, p) == h and valuation(m, p) == 2*h
    tested = 0
    for d in range(1, D+1):
        x, y, z, w = [pow(r, p**(d-1), p**(digits+1)) for r in roots]
        values = [normalized_sum(i, t, p, digits) for i, t in ((x, y), (z, w), (x, z), (y, w))]
        assert all((v-1) % p**d == 0 for v in values)
        assert [(v-1)//p**d % p for v in values] == predicted_digits
        if all((r-1) % (p*p) == 0 for r in roots):
            k2 = ((a*a-g)//p**(D+2))*inv_g % p
            j2 = ((a*c)//p**(D+2))*inv_g % p
            assert all((v-1) % p**(d+1) == 0 for v in values)
            assert [(v-1)//p**(d+1) % p for v in values] == [
                (-k2-j2) % p, (-k2+j2) % p, -k2 % p, -k2 % p
            ]
        for first, second, difference in ((0, 1, delta), (2, 3, m)):
            t = valuation(difference, p)-D+d-1
            change = values[first]-values[second]
            assert valuation(change, p) == t
            assert (change//p**t-(p-1)*(difference//p**valuation(difference, p))) % p == 0
        tested += 1
    return tested


def integer_factors():
    count, detected = 0, 0
    for p, max_d, pairs in ((5, 2, ((6, 1), (11, 1), (16, 1), (11, 6))),
                            (7, 1, ((8, 1), (15, 1), (15, 8)))):
        for (x, y), d in product(pairs, range(1, max_d+1)):
            assert gcd(x, y) == 1
            n = p**d
            # Include one further p-power in the full difference.
            full = x**(p*n)-y**(p*n)
            cyclo = (x**n-y**n)//(p*(x**(n//p)-y**(n//p)))
            primes = factorint(cyclo)
            weight = 0
            seen = False
            for ell, w in primes.items():
                ell, w = int(ell), int(w)
                assert ell != p and n_order((x*pow(y, -1, ell)) % ell, ell) == n
                assert w == valuation(full, ell)
                weight += w*((ell-1)//n)
                seen |= w % p != 0 and valuation(ell-1, p) == d
            digit = ((cyclo-1)//n) % p
            assert weight % p == digit
            if digit:
                assert seen
                detected += 1
            count += 1
    return count, detected


def endpoint_checks():
    ruled_out, allowed, residues = 0, 0, 0
    for p, max_d, auxiliary in ((5, 3, 101), (7, 3, 197), (11, 2, 727), (59, 2, 61)):
        for ell in (2, 3, 13, auxiliary):
            x, y = ell, ell+p
            f = int(n_order(ell, p))
            b = valuation(ell**f-1, p)
            for d in range(1, max_d+1):
                n = p**d
                fd = int(n_order(ell, n))
                assert fd == f*p**max(0, d-b)
                order_depth = valuation(pow(ell, fd, p**(d+b+2))-1, p)
                assert order_depth == max(d, b)
                cyclo = (x**n-y**n)//(p*(x**(n//p)-y**(n//p)))
                e = (p-1)*p**(d-1)
                for s in range(1, 4):
                    # Independently follow the local unit filtration through every power.
                    depth = 1
                    for _ in range(s):
                        depth = min(depth*p, e+depth)
                    assert min(depth, e-1) > p**(min(d, s)-1)
                    assert (order_depth >= d+s) == (b >= d+s)
                    if b < d+s:
                        assert not integer_nthroot(cyclo, p**s)[1]
                        ruled_out += 1
                    else:
                        allowed += 1
                    residues += 1
    return ruled_out, allowed, residues


def auxiliary_symbol(p, q, t):
    f = int(n_order(q, p))
    ring = fmpz_mod_poly_ctx(q)
    X = ring([0, 1])
    modulus = ring([1]*p)
    powers = [ring.one()]
    for _ in range(1, p):
        powers.append(powers[-1].mul_mod(X, modulus))
    num, den = ring.one(), ring.one()
    for u in range(1, p):
        exponent = -pow(u, -1, p) % p
        num = num.mul_mod((ring(t)-powers[u]).pow_mod(exponent, modulus), modulus)
        den = den.mul_mod((ring(t)-powers[-u]).pow_mod(exponent, modulus), modulus)
    character = (powers[-1]*num*den.inverse_mod(modulus)) % modulus
    symbol = character.pow_mod((q**f-1)//p, modulus)
    return f, powers.index(symbol)


def five_checks():
    representatives = {(1, 1, 2): (3, 3, 1, 1),
                       (1, 2, 1): (2, 4, 2, 4),
                       (2, 1, 1): (4, 2, 3, 4)}
    covered = set()
    for triple, expected in representatives.items():
        for t in range(1, 5):
            a, b, c = point = tuple(t*v % 5 for v in triple)
            assert sum(pow(v, -1, 5) for v in point) % 5 == 0
            bases = a*a-b*c, a*a+a*c+c*c, b*b-a*c, b*b+b*c+c*c
            A, B, C, D = [pow(v, -1, 5) for v in bases]
            actual = tuple(x*pow(y, -1, 5) % 5 for x, y in ((A, B), (C, D), (A, C), (B, D)))
            assert actual == expected
            covered.add(point)
    assert covered == {point for point in product(range(1, 5), repeat=3)
                       if sum(pow(v, -1, 5) for v in point) % 5 == 0}
    readings = {}
    for p in primerange(59, 200):
        if p % 4 != 3:
            continue
        f, k = auxiliary_symbol(p, 5, 2)
        assert auxiliary_symbol(p, 5, 3) == (f, -k % p)
        readings[p] = f, k
    assert [readings[p] for p in (59, 67, 71)] == [(29, 37), (22, 61), (5, 64)]
    return len(covered), readings


def simultaneous_auxiliaries():
    p, forced_product = 59, 1
    for q in (5, 7, 11, 13, 31, 61):
        assert (p+1) % (q-1) == 0 and pow(q, p-1, p*p) != 1
        zeros = {t for t in range(2, q) if auxiliary_symbol(p, q, t)[1] == 0}
        assert zeros == ({24, 28, 60} if q == 61 else {q-1})
        assert not zeros.intersection((1-t) % q for t in zeros)
        forced_product *= q
    assert forced_product == 9464455
    return forced_product


def main():
    points, layer_count = 0, 0
    for p, D, sign, base_coefficient in product((59, 61), range(1, 5), (1, -1), (0, 1, -1, 2, 3, 4, 5)):
        g_digit = {3: p, 4: -p, 5: 2*p}.get(base_coefficient, base_coefficient)
        for h in sorted({max(3, D+1), D+2, D+4}):
            layer_count += local_point(p, D, h, sign, g_digit)
            points += 1
    count, detected = integer_factors()
    print(f"lifted local Fermat points: {points}; four-edge layers: {layer_count}")
    print(f"integer factorizations: {count}; nonzero digits with exact witnesses: {detected}")
    rejected, remaining, residues = endpoint_checks()
    print(f"endpoint tests: {rejected} exact nonpowers; {remaining} eligible; "
          f"{residues} residue-degree and wild-filtration comparisons")
    covered, readings = five_checks()
    print(f"unit triples modulo five: {covered}; exact nonzero symbols at "
          f"{sum(k != 0 for f, k in readings.values())} of {len(readings)} test primes")
    print(f"simultaneous conditional divisor at p=59: {simultaneous_auxiliaries()}")


if __name__ == "__main__":
    main()
