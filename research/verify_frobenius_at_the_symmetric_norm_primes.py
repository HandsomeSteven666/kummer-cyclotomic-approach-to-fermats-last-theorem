"""Exact tests for norm-prime residues, local degrees and the reciprocity sum."""

from functools import cache
from itertools import product
from math import gcd, prod

from flint import fmpz, fmpz_poly


@cache
def factors(value):
    fac = [(int(q), int(e)) for q, e in fmpz(value).factor()]
    assert prod(q**e for q, e in fac) == value
    assert all(fmpz(q).is_prime() for q, _ in fac)
    return fac


def valuation(value, p):
    assert value
    exponent = 0
    while value % p == 0:
        exponent += 1
        value //= p
    return exponent


def residual_units():
    checks = 0
    for a, b in product(range(-18, 19), repeat=2):
        c = -a-b
        if not a*b*c or gcd(a, b) != 1:
            continue
        v = a*a + a*b + b*b
        pairs = ((a, b), (b, c), (c, a))
        gs = []
        for x, y in pairs:
            val = x*x-x*y+y*y
            gs.append(val//gcd(val, 3))
        slot = next((i for i, u in enumerate((c, a, b)) if u % 3 == 0), 0)
        other = [i for i in range(3) if i != slot]
        for q, _ in factors(v):
            if q == 3:
                continue
            r = a * pow(b, -1, q) % q
            assert (r*r+r+1) % q == 0
            units = [(x+r*y)*pow(x+r*r*y, -1, q) % q for x, y in pairs]
            assert all(value == (-2*r) % q for value in units)
            for t in (-3, -1, 1):
                exps = [1, 1, 1]
                exps[other[0]], exps[other[1]] = t, -2-t
                regularized = gcd(3, v) * pow(a-r*r*b, -2, q)
                regularized *= prod(pow(g, -e, q) for g, e in zip(gs, exps))
                assert pow(regularized * pow(2, -1, q), 6, q) == 1
                seventh = pow(units[0], 27, q)*pow(units[1]*units[2], -1, q)
                seventh *= pow(regularized, 7, q)
                assert pow(seventh*pow(2, -32, q), 6, q) == 1
                checks += 1
    return checks


def cyclic_order(x, modulus, multiple):
    result = multiple
    for q, _ in factors(multiple):
        while result % q == 0 and pow(x, result//q, modulus) == 1:
            result //= q
    return result


def local_degrees():
    checks = 0
    for p, q in ((5, 7), (5, 11), (5, 31), (5, 101), (7, 29), (7, 197)):
        for n in (1, 2, 3):
            m = p**n
            f = cyclic_order(q, m, m//p*(p-1))
            w = valuation(q**f-1, p)
            r2 = valuation(cyclic_order(2, q, q-1), p)
            for g, unit in product(range(n+1), (1, 2, 3, 4)):
                ru = valuation(cyclic_order(unit, q, q-1), p)
                j = max(0, g+ru-w)
                # Compare against the finite-field power test at successive unramified degrees.
                first = next(s for s in range(g+1)
                             if pow(unit, (q**(f*p**s)-1)//p**g, q) == 1)
                assert first == j
                exponent = (q**(f*p**j)-1)//m
                artin = pow(2, 32*exponent, q)
                assert cyclic_order(artin, q, m) == p**max(0, n+r2-w-j)
                checks += 1
    return checks


def reciprocity():
    checks = nonzero_cancellations = 0
    for p in (5, 7, 11):
        for side in ("numerator", "denominator", "opposite"):
            for delta in (1, 2, 3):
                high = 2*p*p
                x, y = {"numerator": (high, delta),
                        "denominator": (delta, high),
                        "opposite": (delta, high-delta)}[side]
                if gcd(x, y) != 1 or x*y % 2 != (side == "opposite"):
                    continue
                value = (x**(2*p) + (x*y)**p + y**(2*p))//(x*x+x*y+y*y)
                contributions = []
                for q, multiplicity in factors(value):
                    assert q % (3*p) == 1
                    ratio = x*pow(y, -1, q) % q
                    phase = pow(ratio, 3*pow(3, -1, p), q)
                    root = pow(2, (q-1)//p, q)
                    log = next(k for k in range(p) if pow(phase, k, q) == root)
                    contributions.append((multiplicity*log) % p)
                assert sum(contributions) % p == 0
                checks += 1
                nonzero_cancellations += int(any(contributions))
    assert nonzero_cancellations
    return checks, nonzero_cancellations


def shallow_indices():
    candidates = set()
    conductors = set()
    for k in range(6, 601, 6):
        for d in range(1, k+1):
            if k % d:
                continue
            conductors.add(d)
            value = int(fmpz_poly.cyclotomic(d)(2))
            for q, _ in factors(value):
                if (q-1) % k == 0 and fmpz((q-1)//k).is_prime():
                    candidates.add((k, q, (q-1)//k))
    assert all(pow(2, k, q) == 1 and q == k*p+1 for k, q, p in candidates)
    return len(conductors), len(candidates), max(p for _, _, p in candidates)


def phase_and_norm_tests():
    """Local Fermat points, Frobenius ranks, and factor degrees in the pure field."""
    from flint import fmpz_mod_poly_ctx

    points = determinants = degrees = 0
    for p, q in ((5, 31), (5, 151), (7, 43), (11, 67), (11, 199)):
        primitive = next(t for t in range(2, q) if cyclic_order(t, q, q-1) == q-1)
        zeta, delta = pow(primitive, (q-1)//p, q), pow(primitive, (q-1)//3, q)
        lam = valuation(q-1, p)
        rows = []
        ring = fmpz_mod_poly_ctx(q)
        for j, i in ((1, 1), (1, 0), (0, 1)):
            a, b = delta**2*pow(zeta, j, q) % q, delta*pow(zeta, i, q) % q
            assert (a**p+b**p+1) % q == 0
            ratios = (a*pow(b, -1, q) % q, b, pow(a, -1, q))
            orders = [cyclic_order(t, q, q-1) for t in ratios]
            assert sorted(orders) == [3, 3*p, 3*p]
            m = a*b % q
            assert cyclic_order(m, q, q-1) == p
            for x, y, z in ((a, b, 1), (b, 1, a), (1, a, b)):
                oriented = y*z*pow(x, -2, q) % q
                assert cyclic_order(oriented, q, q-1) == p
                assert (x*x-y*z) % q
                assert sum(pow(x*x, i, q)*pow(y*z, p-1-i, q)
                           for i in range(p)) % q == 0
            u, v = (j-i) % p, i
            assert all(pow(t, 3, q) == pow(zeta, 3*s, q)
                       for t, s in zip(ratios, (u, v, -u-v)))
            assert (a**p-b**p) % q and (u+2*v) % p
            rows.append((u, v))
            points += 1
            for n in range(lam, min(lam+2, 3)):
                poly = ring.gen()**(p**n)-m
                _, factorization = poly.factor()
                degree = p**(n+1-lam)
                assert all(term.degree() == degree and exponent == 1
                           for term, exponent in factorization)
                assert len(factorization)*degree == p**n
                degrees += 1
        for i in range(3):
            for j in range(i):
                u, v = rows[i]
                x, y = rows[j]
                # determinant of a conjugate pair and a row with a second label
                assert 2*(u+2*v)*(u*y-v*x) % p
                determinants += 1
    return points, determinants, degrees


def bounded_layers():
    """Differences of the low quadratic forms and prime-power weights in LTE."""
    count = 0
    for p in (5, 7, 11, 13):
        for a, b in product(range(1, 8), range(-9, 9)):
            for s in (1, 2, 3):
                c = p**s-a-b
                if not a*b*c or len({a, b, c}) < 3 or gcd(a, b) != 1:
                    continue
                coords = (a, b, c)
                ds = [x*x+x*y+y*y for x, y in ((b, c), (c, a), (a, b))]
                if any(t % p == 0 for t in ds):
                    continue
                for i, j in ((0, 1), (1, 2), (2, 0)):
                    assert valuation(ds[i]-ds[j], p) == s+valuation(coords[i]-coords[j], p)
                count += 1
    for p, q in ((5, 31), (5, 151), (7, 43), (11, 67)):
        for exponent in (1, 3, p, 2*p, p*p):
            assert valuation(q**exponent-1, p) == valuation(q-1, p)+valuation(exponent, p)
    assert pow(127, 49, 343) == 1 and pow(127, 7, 343) != 1
    return count


def lift_local_coordinates():
    """Lift three labels while keeping the coordinates and their sums p-th powers."""
    checks = 0
    for p, q, a0, b0 in ((5, 19801, 12602, 19179),
                         (7, 97021, 26889, 175),
                         (11, 330331, 277203, 133620)):
        assert fmpz(q).is_prime() and valuation(q-1, p) == 2
        for a, b, c in ((a0, b0, 1), (b0, 1, a0), (1, a0, b0)):
            x0, y0 = a*pow(c, -1, q) % q, b*pow(c, -1, q) % q
            assert cyclic_order(x0*y0 % q, q, q-1) == p
            for d in (1, 2, p):
                x, y, modulus = x0, y0, q
                for _ in range(d+1):
                    f = x**p+y**p+1
                    g = 1-(x*y)**p-q**d
                    assert f % modulus == g % modulus == 0
                    fx, fy = p*pow(x, p-1, q), p*pow(y, p-1, q)
                    gx, gy = -p*y*pow(x*y, p-1, q), -p*x*pow(x*y, p-1, q)
                    inverse = pow(fx*gy-fy*gx, -1, q)
                    dx = ((-f//modulus)*gy+fy*(g//modulus))*inverse % q
                    dy = (gx*(f//modulus)-fx*(g//modulus))*inverse % q
                    x, y = x+modulus*dx, y+modulus*dy
                    modulus *= q
                assert (x**p+y**p+1) % modulus == 0
                assert (1-(x*y)**p-q**d) % modulus == 0
                assert all(pow(t, (modulus//q)*(q-1)//p, modulus) == 1
                           for t in (p, x, y, 1+x, 1+y, x+y))
                checks += 1
    return checks


def universal_norm_comparison():
    checks = third_order_checks = 0
    for p in (5, 7, 11):
        for x, y in ((-2, 1), (2, 1), (3, 2), (-3, 2), (1, -4)):
            factor = (x**p-y**p)//(x-y)
            assert factor > p
            witnesses = [q for q, _ in factors(factor) if q != p]
            assert witnesses
            for q in witnesses:
                t = x*pow(y, -1, q) % q
                assert cyclic_order(t, q, q-1) == p
                for k in range(1, 2*p+1):
                    assert (pow(t, k, q) == 1) == (k % p == 0)
                checks += 1
            phi3 = x*x+x*y+y*y
            phi3p = (x**(2*p)+(x*y)**p+y**(2*p))//phi3
            assert phi3p > p and phi3p % 3 and phi3p % (p*p)
            third_order = [q for q, _ in factors(phi3p) if q != p]
            assert third_order
            for q in third_order:
                t = x*pow(y, -1, q) % q
                assert cyclic_order(t, q, q-1) == 3*p
                for j in (1, 2, 3):
                    raised = pow(t, p**j, q)
                    assert (raised*raised+raised+1) % q == 0
                third_order_checks += 1
    return checks, third_order_checks


def six_quadratic_directions():
    from itertools import combinations

    difference_checks = phase_checks = 0
    for p in (7, 11, 13):
        for a, b in product(range(1, 7), range(-12, 10)):
            for s in (1, 2, 3):
                c = p**s-a-b
                if not a*b*c or len({a, b, c}) < 3 or gcd(a, b) != 1:
                    continue
                low = [y*y+y*z+z*z for y, z in ((b, c), (c, a), (a, b))]
                low += [a*a-b*c, b*b-a*c, c*c-a*b]
                if len(set(low)) != 6 or any(x % p == 0 for x in low):
                    continue
                pairs = [(i, j, valuation(low[i]-low[j], p))
                         for i, j in combinations(range(6), 2)]
                if a*b*c % p:
                    bound = s+max(valuation(x-y, p) for x, y in combinations((a, b, c), 2))
                    assert max(d for _, _, d in pairs) == bound
                elif c % p == 0 and valuation(c, p) == s and (a+b) % (p**(s+1)) == 0:
                    assert sorted(d for _, _, d in pairs) == [s]*12+[2*s]*3
                else:
                    continue
                assert all(any(d == s for i, j, d in pairs if i in triple and j in triple)
                           for triple in combinations(range(6), 3))
                difference_checks += 1
        q = {7: 43, 11: 67, 13: 79}[p]
        primitive = next(t for t in range(2, q) if cyclic_order(t, q, q-1) == q-1)
        zeta, delta = pow(primitive, (q-1)//p, q), pow(primitive, (q-1)//3, q)
        for u, v in product(range(p), repeat=2):
            if u == v == 0:
                continue
            definitions = (u, v, u+v, 2*u+v, u-v, u+2*v)
            if all(x % p for x in definitions):
                continue
            assert sum(x % p == 0 for x in definitions) == 1
            a, b = delta**2*pow(zeta, u+v, q) % q, delta*pow(zeta, v, q) % q
            low = (a*a+a*b+b*b, b*b+b+1, 1+a+a*a,
                   a*a-b, b*b-a, 1-a*b)
            assert sum(x % q == 0 for x in low) == 1
            bases = (a*pow(b, -1, q), b, pow(a, -1, q),
                     b*pow(a, -2, q), a*pow(b, -2, q), a*b)
            for factor, t in zip(low, bases):
                assert (factor % q == 0) == (cyclic_order(t % q, q, q-1) % p != 0)
            assert cyclic_order(a*pow(b, -5, q) % q, q, q-1) == p
            phase_checks += 1
    return difference_checks, phase_checks


if __name__ == "__main__":
    print("six quadratic factors, local differences and labelled points",
          six_quadratic_directions(), flush=True)
    print("comparison theorem, primitive finite-field witnesses", universal_norm_comparison(),
          flush=True)
    print("simultaneous Hensel lifts with all linear roots", lift_local_coordinates(), flush=True)
    print("low quadratic valuations", bounded_layers(), flush=True)
    print("local Fermat labels, rank determinants, pure-field factorizations",
          phase_and_norm_tests(), flush=True)
    print("regularized residues", residual_units(), flush=True)
    print("tame local degrees and orders", local_degrees(), flush=True)
    print("reciprocity tests and nonzero cancellations", reciprocity(), flush=True)
    print("conductors, exceptional triples and maximum exponent", shallow_indices(), flush=True)
