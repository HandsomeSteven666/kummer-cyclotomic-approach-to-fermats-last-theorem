"""Check the tame norm image by affine point stabilizers and the two-row kernel."""

from itertools import product
from math import gcd


def valuation(x, p):
    if x == 0:
        return 100
    e = 0
    while x % p == 0:
        x //= p
        e += 1
    return e


def tame_units_from_stabilizers(p, n, q, a, b):
    """Tame Frobenius sends z to q*z+b, inertia sends z to z+a."""
    modulus = p**n
    inertia_gcd = gcd(a, modulus)
    inertia_order = modulus // inertia_gcd
    unit_period = gcd(inertia_order, p**valuation(q-1, p))
    # A stabilizer contains the inertia kernel and one shortest Frobenius lift.
    generators = []
    for point in range(modulus):
        moved = point
        for residue_degree in range(1, modulus+1):
            moved = (q*moved+b) % modulus
            if (moved-point) % inertia_gcd == 0:
                break
        else:
            raise AssertionError("No return to the inertia orbit")
        if inertia_order == 1:
            inertia_lift = 0
        else:
            inertia_lift = ((point-moved)//inertia_gcd
                            * pow(a//inertia_gcd, -1, inertia_order)) % inertia_order
        generators.append((residue_degree, inertia_lift))
    first_degree, first_lift = min(generators)
    for degree, lift in generators:
        assert degree % first_degree == 0
        unit_period = gcd(unit_period, lift-(degree//first_degree)*first_lift)
    return valuation(unit_period, p)


def tame_tests():
    cases = 0
    for p, q in ((3, 7), (3, 19), (3, 109), (5, 11), (5, 101),
                 (5, 251), (7, 43), (7, 197)):
        lam = valuation(q-1, p)
        for n in range(1, 4):
            for a, b in product((0, 1, -1, 2*p, p*p, -p**3), (0, 1, p, p*p, p**3)):
                h = valuation(a, p)
                local_depth = min(h, valuation(b, p), lam)
                expected = min(max(0, n-h), lam-local_depth)
                assert tame_units_from_stabilizers(p, n, q, a, b) == expected
                cases += 1
    return cases


def rank_tests():
    p, checked = 5, 0
    for depths in product(range(3), repeat=3):
        maximum = p**max(1, *depths)
        for active in product((False, True), repeat=3):
            image = set()
            exponent = 1
            for a, b in product(range(maximum), repeat=2):
                z = (a, b, -a-b)
                values = [(t % (p**h), p**h) for t, h in zip(z, depths)]
                for i, present in enumerate(active):
                    if present:
                        values.append(((z[(i+1) % 3]-z[(i+2) % 3]) % p, p))
                image.add(tuple(v for v, _ in values))
                exponent = max(exponent, *(m//gcd(v, m) for v, m in values))
            rows = sum(h > 0 for h in depths)+sum(active)
            d1, d2, _ = sorted(depths, reverse=True)
            d1, d2 = max(d1, int(rows >= 1)), max(d2, int(rows >= 2))
            assert len(image) == p**(d1+d2) and exponent == p**d1
            checked += 1
    return checked


def coordinate_residues():
    checks = 0
    for p, q in ((7, 43), (11, 67), (13, 79)):
        for eta in range(1, q):
            if pow(eta, p, q) != 1:
                continue
            for z in (1, 2, 5):
                zero, side, other = 0, -eta*z, z
                d = [x*x+x*y+y*y for x, y in ((side, other), (other, zero), (zero, side))]
                e = [x*x-y*t for x, y, t in ((zero, side, other), (side, other, zero),
                                              (other, zero, side))]
                for u, v in (((1, -2, 5), (-3, 2, 0)), ((0, 0, 0), (3, -5, 2))):
                    observed = 1
                    for factor, power in zip(d+e, u+v):
                        observed = observed*pow(factor, power, q) % q
                    predicted = (pow(z, 2*(sum(u)+sum(v)), q)
                                 * pow(eta, 2*u[2]+v[0]+2*v[1], q)
                                 * pow(eta*eta-eta+1, u[0], q))
                    assert observed == predicted % q
                    checks += 1
    return checks


def extra_direction():
    """Lift cyclic phase labels modulo q squared and partition actual local supports."""
    checked = outside = 0
    for p, q in ((11, 67), (11, 199), (13, 79)):
        mod = q*q

        def root(order):
            for u in range(2, q):
                value = pow(u, q*(q-1)//order, mod)
                if value % q != 1:
                    return value
            raise AssertionError("nontrivial root required")

        delta, zeta = root(3), root(p)
        for j, i in product(range(p), repeat=2):
            a, b = delta**2*pow(zeta, j, mod) % mod, delta*pow(zeta, i, mod) % mod
            assert (pow(a, p, mod)+pow(b, p, mod)+1) % mod == 0
            assert (pow(a, 2*p, mod)+pow(a*b, p, mod)+pow(b, 2*p, mod)) % mod == 0
            lows = (a*a+a*b+b*b, b*b+b+1, a*a+a+1, a*a-b, b*b-a, 1-a*b)
            divisible = [f for f in lows if f % q == 0]
            assert len(divisible) in (0, 1, 6) and all(f % mod == 0 for f in divisible)
            t = a*pow(b, -5, mod) % mod
            assert pow(t, p, mod) == 1
            if t % q == 1:
                assert t == 1 and ((j-i)-4*i) % p == 0
            if not divisible:
                for natural in (b*pow(a, -2, mod), a*pow(b, -2, mod), a*b):
                    assert natural % q != 1 and pow(natural, p, mod) == 1
                outside += int(t % q != 1)
            checked += 1
    return checked, outside


def two_radical_stabilizers(p, q, m, n, b_unit, a_ram, b_ram):
    """Compute the unit norm index from two compatible affine actions."""
    unit_mod, ram_mod = p**m, p**n
    inertia_gcd = gcd(a_ram, ram_mod)
    inertia_order = ram_mod//inertia_gcd
    local_units = gcd(inertia_order, p**valuation(q-1, p))
    generators = set()
    for z1, z2 in product(range(unit_mod), range(ram_mod)):
        x, y = z1, z2
        for degree in range(1, max(unit_mod, ram_mod)+1):
            x, y = (q*x+b_unit) % unit_mod, (q*y+b_ram) % ram_mod
            if x == z1 and (y-z2) % inertia_gcd == 0:
                break
        else:
            raise AssertionError("no common inertia orbit")
        lift = 0
        if inertia_order != 1:
            lift = (z2-y)//inertia_gcd*pow(a_ram//inertia_gcd, -1, inertia_order)
        generators.add((degree, lift % inertia_order))
    base_degree, base_lift = min(generators)
    for degree, lift in generators:
        local_units = gcd(local_units, lift-(degree//base_degree)*base_lift)
    return valuation(local_units, p)


def two_radical_checks():
    checks = 0
    for p, q in ((3, 7), (3, 19), (5, 11), (5, 101)):
        lam = valuation(q-1, p)
        for m, n in product(range(3), repeat=2):
            for unit_log, ram_val, ram_log in product((0, 1, p), (1, p, -2*p), (0, 1, p)):
                t = max(0, lam-valuation(unit_log, p))
                ext_lam = max(lam, m+t) if t else lam
                a = valuation(ram_val, p)
                r = max(0, lam-valuation(ram_log, p))
                b = ext_lam-r if r else 100
                expected = min(lam, max(0, n-a), ext_lam-min(a, b, ext_lam))
                assert expected == two_radical_stabilizers(p, q, m, n, unit_log, ram_val, ram_log)
                checks += 1
    return checks


def complementary_subgroups():
    """Enumerate the six complementary columns in a seven-factor product."""
    checks = 0
    for p, pattern in ((2, (0, 1, 2, 1, 2, 1, 2)),
                       (2, (1, 2, 1, 1, 2, 1, 2)),
                       (3, (1, 0, 1, 1, 0, 0, 1))):
        for offset in range(7):
            depths = pattern[offset:] + pattern[:offset]
            moduli = tuple(p**h for h in depths)
            image = set()
            for exponents in product(range(max(moduli)), repeat=6):
                total = sum(exponents)
                values = (total,) + tuple(total-x for x in exponents)
                image.add(tuple(x % m for x, m in zip(values, moduli)))
            largest = sorted(depths, reverse=True)[:6]
            for j in range(max(depths)+1):
                multiples = {tuple(p**j*x % m for x, m in zip(y, moduli)) for y in image}
                assert len(multiples) == p**sum(max(0, h-j) for h in largest)
            assert len(image) == moduli[0]*sum(y[0] == 0 for y in image)
            assert p**sum(depths) == len(image)*p**min(depths)
            checks += 1
    return checks


if __name__ == "__main__":
    print("Tame unit norm indices from affine stabilizers:", tame_tests())
    print("Complete two-dimensional quotient checks:", rank_tests())
    print("Coordinate-unit residue substitutions:", coordinate_residues())
    print("Second-order local support partitions and detectable directions outside the six:",
          extra_direction())
    print("Two independent radical columns, exact coordinate-prime indices:", two_radical_checks())
    print("Six complementary columns in the seven-factor norm quotient:", complementary_subgroups())
