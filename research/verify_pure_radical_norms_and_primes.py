"""Check the cyclotomic norm tower and the pure radical field's primes over p."""

from math import gcd

from flint import fmpz_poly, fq_default_ctx

from verify_marked_layer_reciprocity import valuation


def initial_values():
    rows = 0
    for p in (5, 7, 11, 13, 19, 37):
        poly = fmpz_poly.cyclotomic(3*p)
        assert poly(-1) == 1 and poly.derivative()(-1) == -(p-1)
        for depth in (2, 3, 4):
            # Preserve the exact p-adic depth a/b+1 in the polynomial arguments.
            arg = -1 + (p+1)*p**(p*depth-1)
            value = int(poly(arg))
            assert valuation(value-1, p) == p*depth-1
            for t in (depth, p*depth-2, p*depth-1, p*depth):
                modulus = p**(2*t)
                action = pow(value, -(p-1)*p**(t-1), modulus)
                order = 1
                while pow(action, order, modulus) != 1:
                    order *= p
                assert order == p**max(0, t-p*depth+2)
                rows += 1
    return rows


def frobenius_orbits():
    counts = [0, 0]
    for p, q in ((3, 7), (3, 17), (5, 11), (5, 19), (7, 197), (11, 23)):
        f0 = next(f for f in range(1, p) if pow(q, f, p) == 1)
        n = valuation(q**f0-1, p)
        t = n
        f = f0
        upper = q**(p*f)
        lower = q**f
        field = fq_default_ctx(q, p*f, "v")
        one = field.one()
        root = None
        for c in range(q):
            base = field.gen()+c
            test = base**((upper-1)//p**(t+1))
            if test**(p**t) != one:
                root = test
                break
        assert root is not None
        # Vary the actual marked prime, not just conjugates in one Frobenius orbit.
        used = set()
        for i in range(1, p**(t+1)):
            if i % p == 0 or i in used:
                continue
            aa = root**i
            used.update(i*pow(q, f, p**(t+1)) % p**(t+1) for f in range(p*f0))
            bb = aa**p
            hi, lo = one-aa, one-bb
            assert hi**((upper-1)//(lower-1)) == lo
            for w in (1, p, p+1):
                hi_char = hi**(w*((upper-1)//p**(t+1)))
                lo_char = lo**(w*((lower-1)//p**t))
                assert hi_char**p == lo_char
                if lo_char != one:
                    old_order = next(p**l for l in range(t+1)
                                     if lo_char**(p**l) == one)
                    assert hi_char**(p*old_order) == one and hi_char**old_order != one
                    counts[1] += 1
                counts[0] += 1
    assert counts[1] > 0
    return counts


def pure_prime_orbits():
    counts = [0, 0, 0]
    for p in (3, 5, 7, 11, 13):
        for h in range(1, 5):
            order = p**h
            lifts = {pow(i, p**(h-1), order) for i in range(1,p)}
            assert len(lifts) == p-1
            used = set()
            nontrivial = 0
            for i in range(order):
                if i in used:
                    continue
                orbit = {i*u % order for u in lifts}
                if i:
                    assert len(orbit) == p-1
                    nontrivial += 1
                else:
                    assert orbit == {0}
                used.update(orbit)
            assert len(used) == order and nontrivial == (order-1)//(p-1)
            # Restriction to the marked pure field Q(s) groups by exact order.
            for i in range(h+1):
                actual = sum(order//gcd(order, v) == p**i for v in used)
                assert actual == (1 if i == 0 else (p-1)*p**(i-1))
            counts[0] += 1
            counts[1] += len(used)
            counts[2] += 1+nontrivial
    return counts


if __name__ == "__main__":
    print("cyclotomic derivative and wild orders:", initial_values())
    print("inert residue transfers, nonzero lower values:", *frobenius_orbits())
    print("pure radical families, roots, prime orbits:", *pure_prime_orbits())
