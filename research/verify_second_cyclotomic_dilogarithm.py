"""Finite-field checks for the second cyclotomic dilogarithm at primes of V."""

from itertools import product
from math import gcd

from sympy import isprime, primitive_root


def powers(base, count, modulus):
    result = [1]
    for _ in range(1, count):
        result.append(result[-1] * base % modulus)
    return result


def weighted_product(factors, weights, modulus):
    value = 1
    for factor, weight in zip(factors, weights, strict=True):
        value = value * pow(factor, weight, modulus) % modulus
    return value


def at_prime(p, ell, conjugate=False, orientation=1):
    n = p * p
    assert isprime(ell) and (ell - 1) % (6 * n) == 0
    g = int(primitive_root(ell))
    s = pow(g, (ell - 1) // 6 * (5 if conjugate else 1), ell)
    s2 = pow(s, pow(p, -1, 6), ell)
    xi = pow(g, (ell - 1) // n * orientation, ell)
    orbit = powers(xi, n, ell)
    logs = {root: exp for exp, root in enumerate(orbit)}
    assert len(logs) == n

    def symbol(value):
        return logs[pow(value, (ell - 1) // n, ell)]

    teich = [pow(j, p, n) for j in range(p)]
    base = [(1 - s * orbit[p * j]) % ell for j in range(p)]
    upper = [(1 - s2 * r) % ell for r in orbit]
    residues = [symbol(x) % p for x in base]
    c = weighted_product(base, teich, ell)
    plus = weighted_product(upper, range(n), ell)
    abelian_weights = [
        teich[u % p] ** 2 * pow(u, -1, n) % n if u % p else 0
        for u in range(n)
    ]
    minus = weighted_product(upper, abelian_weights, ell)
    ds = weighted_product(upper[::p], range(p), ell)
    z, f_plus, f_minus = map(symbol, (c, plus, minus))
    assert (f_plus + f_minus - 2 * z - p * symbol(ds)) % n == 0
    assert z % p == f_plus % p == f_minus % p
    assert sum(residues) % p == 0

    # Polynomial interpolation by finite-field power sums, independent of row shifts.
    coeffs = [
        -sum(pow(j, p - 1 - m, p) * residues[j] for j in range(p)) % p
        for m in range(p - 1)
    ]
    coeffs[0] = residues[0]
    assert all(sum(a * pow(j, m, p) for m, a in enumerate(coeffs)) % p == y
               for j, y in enumerate(residues))
    integrals = []
    for t in range(p):
        carry = [
            (teich[(j - t) % p] - teich[j] + teich[t]) // p % p
            for j in range(p)
        ]
        for j in range(p):
            assert carry[j] == sum(
                pow(j, k, p) * pow(t, p - k, p) * pow(k, -1, p)
                for k in range(1, p)
            ) % p
        unit = weighted_product(base, carry, ell)
        integral = sum(a * pow(t, m + 1, p) * pow(m + 1, -1, p)
                       for m, a in enumerate(coeffs)) % p
        assert symbol(unit) % p == integral
        shifted = weighted_product(base[t:] + base[:t], teich, ell)
        assert (symbol(shifted) - z - p * integral) % n == 0
        integrals.append(integral)

    possible = set()
    if z % p == 0:
        assert symbol(ds) % p == 0
        for t, v in product(range(p), repeat=2):
            w = (-t - v) % p
            total = integrals[t] + integrals[v] + integrals[w]
            value = (f_plus - 3 * z - p * total) % n
            assert int(value == 0) == int((f_minus + z + p * total) % n == 0)
            if value == 0:
                possible.add((t, v))
    return (p, ell, g, s, xi, z, f_plus, f_minus, residues, len(possible))


def check_exact_shift():
    tests = 0
    for p, ell in ((5, 151), (7, 883), (11, 727)):
        n = p * p
        g = int(primitive_root(ell))
        roots = powers(pow(g, (ell - 1) // n, ell), n, ell)
        for x in (g, pow(g, 2, ell), pow(g, 3, ell)):
            factors = [(1 - x * z) % ell for z in roots]
            original = weighted_product(factors, range(n), ell)
            prefix = 1
            for t in range(n):
                shifted = weighted_product(factors[t:] + factors[:t], range(n), ell)
                claimed = original * pow(1 - pow(x, n, ell), -t, ell) * pow(prefix, n, ell)
                assert shifted == claimed % ell
                prefix = prefix * factors[t] % ell
                tests += 1
    return tests


def check_tame_symbols():
    checks = 0
    for a, b, c in ((-16, 729, 625), (25, -81, 49), (125, 343, -512)):
        assert gcd(a, b) == gcd(a, c) == gcd(b, c) == 1
        for ell in (2, 3, 5, 7, 11):
            def unit_and_valuation(d):
                exponent = 0
                while d % ell == 0:
                    d //= ell
                    exponent += 1
                return d % ell, exponent

            seen = set()
            for A, B, C in ((a, b, c), (b, c, a), (c, a, b)):
                x, vx = unit_and_valuation(A)
                y, vy = unit_and_valuation(B)
                z, vz = unit_and_valuation(C)
                u, v = -x * pow(y, -1, ell), -z * pow(y, -1, ell)
                first, second = vx - vy, vz - vy
                tame = (-1 if first * second % 2 else 1) * pow(u, second, ell) * pow(v, -first, ell)
                direct = 1
                if vx:
                    direct = pow(-y * pow(z, -1, ell), vx, ell)
                if vy:
                    direct = pow(-z * pow(x, -1, ell), vy, ell)
                if vz:
                    direct = pow(-x * pow(y, -1, ell), vz, ell)
                assert tame % ell == direct
                seen.add(direct)
                checks += 1
            assert len(seen) == 1
    return checks


def complementary_families(p, ell):
    n = p*p
    g = int(primitive_root(ell))
    orbit = powers(pow(g, (ell-1)//n, ell), n, ell)
    log_n = {r: j for j, r in enumerate(orbit)}
    teich = [pow(j, p, n) for j in range(p)]
    weights = [teich[j % p]**2 * pow(j, -1, n) % n if j % p else 0 for j in range(n)]

    def symbol(x):
        return log_n[pow(x % ell, (ell-1)//n, ell)]

    def central(x):
        return weighted_product([(1-x*r) % ell for r in orbit[::p]], teich, ell)

    p_roots = {pow(x, p, ell): x for x in range(1, ell)}
    checks = 0
    for order in (3, 4):
        s = pow(g, (ell-1)//order, ell)
        s2 = pow(s, pow(p, -1, order), ell)
        w = p_roots.get((1-pow(s, p, ell)) % ell)
        if w is None:
            continue
        upper = [(1-s2*r) % ell for r in orbit]
        c = symbol(central(s))
        plus = symbol(weighted_product(upper, range(n), ell))
        minus = symbol(weighted_product(upper, weights, ell))
        ds = symbol(weighted_product(upper[::p], range(p), ell))
        assert (minus+plus-2*c-p*ds) % n == 0
        for t, r in product(range(p), repeat=2):
            u1 = s*orbit[p*t] % ell
            u2 = pow(w, -1, ell)*orbit[p*r] % ell
            u3 = -pow(u1*u2, -1, ell) % ell
            assert (pow(u1,p,ell)+pow(u2,-p,ell)) % ell == 1
            values = [symbol(central(u)) for u in (u1,u2,u3)]
            assert [v % p for v in values] == [c % p]*3
            d = p_roots[u1]
            direct = symbol(weighted_product([(1-d*x) % ell for x in orbit], range(n), ell))
            predicted = (plus-t*symbol(1-pow(s,p,ell))) % n
            assert direct == predicted
            for further in (u2,u3):
                if further in p_roots:
                    d_other = p_roots[further]
                    assert direct == symbol(weighted_product(
                        [(1-d_other*x) % ell for x in orbit], range(n), ell))
            if c % p == 0:
                dt = symbol(pow(u2,-1,ell)) % p
                angular = (values[0]-c+p*t*dt) % n // p
                rhs = 2*(values[0]//p)-sum(v//p for v in values)+t*dt-2*angular
                assert ((direct-sum(values)) % n == 0) == ((minus//p-rhs) % p == 0)
            checks += 1
    return checks


def negative_prime(p, ell):
    """Evaluate all noncuspidal points over F_ell using the quadratic residue field."""
    n = p * p
    assert isprime(ell) and (ell + 1) % n == 0
    delta = next(d for d in range(2, ell) if pow(d, (ell - 1) // 2, ell) == ell - 1)
    inverses = [0] + [pow(i, -1, ell) for i in range(1, ell)]

    def multiply(x, y):
        a, b = x
        c, d = y
        return ((a * c + delta * b * d) % ell, (a * d + b * c) % ell)

    def power(x, exponent):
        value = (1, 0)
        while exponent:
            if exponent % 2:
                value = multiply(value, x)
            x = multiply(x, x)
            exponent //= 2
        return value

    def raw_symbol(x):
        return power(x, (ell * ell - 1) // n)

    for a in range(1, ell):
        xi = raw_symbol((a, 1))
        if power(xi, p) != (1, 0):
            break
    else:
        raise AssertionError("no primitive root")
    upper = [(1, 0)]
    for _ in range(1, n):
        upper.append(multiply(upper[-1], xi))
    index = {value: i for i, value in enumerate(upper)}
    assert len(index) == n
    # A scalar in F_ell^* has symbol zero, so the symbol depends only on the slope.
    slopes = [index[raw_symbol((1, j))] for j in range(ell)]
    infinity = index[raw_symbol((0, 1))]

    def linear_symbol(x, root):
        a, b = root
        re, im = (1 - x * a) % ell, -x * b % ell
        if not re:
            assert im
            return infinity
        return slopes[im * inverses[re] % ell]

    root_power = pow(p, -1, ell - 1)
    teich = [pow(j, p, n) for j in range(p)]
    first, second = {}, {}
    for u in range(2, ell):
        first[u] = sum(teich[j] * linear_symbol(u, upper[p*j]) for j in range(1, p)) % n
        if p <= 17 or first[u] % p == 0:
            root = pow(u, root_power, ell)
            second[u] = sum(j * linear_symbol(root, upper[j]) for j in range(1, n)) % n
            assert first[u] % p == second[u] % p
    old, passed, diagonal = set(), set(), set()
    for u in first:
        v = pow((1 - pow(u, p, ell)) % ell, root_power, ell)
        rows = (u, inverses[v], -v * inverses[u] % ell)
        assert first[u] % p == first[rows[1]] % p == first[rows[2]] % p
        if first[u] % p == 0:
            old.add(u)
        if u in second:
            assert second[u] == second[rows[1]] == second[rows[2]]
            if (second[u] - sum(first[t] for t in rows)) % n == 0:
                passed.add(u)
        if u == v or u == ell-1 or v == ell-1:
            diagonal.add(u)
    assert diagonal <= passed <= old
    return len(old), len(passed), len(diagonal), sorted(passed - diagonal)


def direct_quadratic_products(p, ell):
    """Independent calculation, without discrete logs or the slope lookup."""
    n = p*p
    nonsquare = next(x for x in range(ell//3, ell) if pow(x,(ell-1)//2,ell) == ell-1)
    one = (1, 0)

    def times(x, y):
        a, b = x
        c, d = y
        return (a*c+b*d*nonsquare) % ell, (a*d+b*c) % ell

    def power(x, exponent):
        answer = one
        while exponent:
            if exponent & 1:
                answer = times(answer, x)
            x = times(x, x)
            exponent //= 2
        return answer

    for a in range(2, ell):
        xi = power((a, 1), (ell*ell-1)//n)
        if power(xi,p) != one:
            break
    roots = [one]
    for _ in range(1, n):
        roots.append(times(roots[-1], xi))
    lower = roots[::p]
    teich = [pow(j,p,n) for j in range(p)]

    def factor(u, root):
        return (1-u*root[0]) % ell, -u*root[1] % ell

    def dilog(u, orbit):
        result = tail = one
        for unit in reversed(orbit[1:]):
            tail = times(tail, factor(u, unit))
            result = times(result, tail)
        return result

    old = {u for u in range(2,ell) if power(dilog(u,lower),(ell*ell-1)//p) == one}
    root_exp = pow(p,-1,ell-1)
    c = {}
    for u in old:
        product_value = one
        for j in range(1,p):
            product_value = times(product_value, power(factor(u,lower[j]),teich[j]))
        c[u] = power(product_value,(ell*ell-1)//n)
    accepted = []
    for u in old:
        v = pow((1-pow(u,p,ell)) % ell,root_exp,ell)
        rhs = times(c[u], times(c[pow(v,-1,ell)], c[-v*pow(u,-1,ell) % ell]))
        lhs = power(dilog(pow(u,root_exp,ell),roots),(ell*ell-1)//n)
        if lhs == rhs:
            accepted.append(u)
    return len(old), sorted(accepted)


def check_cm_types():
    checked = 0
    for p in (5, 7, 11, 13, 17, 19, 23):
        half = (p-1)//2
        for signs in product((-1,1),repeat=half):
            cm_type = [i*sign % p for i, sign in enumerate(signs, 1)]
            assert any(sum(pow(j,m,p) for j in cm_type) % p
                       for m in range(2,p-1))
            checked += 1
    return checked


def main():
    print("exact shift identities:", check_exact_shift())
    print("oriented rational tame residues:", check_tame_symbols())
    print("CM types with a nonzero local moment:", check_cm_types())
    for p in (5, 7, 11, 13, 17):
        results = []
        for m in range(1, 251):
            ell = 6 * p * p * m + 1
            if isprime(ell):
                results.append(at_prime(p, ell))
        split = [r for r in results if r[5] % p == 0]
        abelian = [r for r in split if r[7] == 0]
        excluded = [r for r in split if r[-1] == 0]
        print(f"p={p}: primes={len(results)}, first_split={len(split)}, "
              f"abelian_second_split={len(abelian)}, all_phases_excluded={len(excluded)}")
        for sample in (next(iter(excluded), None),
                       next((r for r in excluded if r[7] == 0), None),
                       next((r for r in split if 0 < r[-1] < p * p), None)):
            if sample:
                print("  (p, ell, generator, s, xi, C, D+, D-, P, allowed)", sample)
                original = sample[-1]
                for conjugate, orientation in ((True, 1), (False, 2), (True, 1+p)):
                    assert at_prime(p, sample[1], conjugate, orientation)[-1] == original
    for p, ell, expected in ((5, 866851, 0), (37, 197137, 54)):
        row = at_prime(p, ell)
        assert row[-1] == expected
        print("selected positive prime:", p, ell, "symbols", row[5:8], "phases", row[-1])
    auxiliary_count = 0
    for p in (5, 7, 11):
        for m in range(1, 30):
            ell = 12*p*p*m+1
            if isprime(ell):
                auxiliary_count += complementary_families(p, ell)
    print("third- and fourth-root phases checked:", auxiliary_count)
    for p, ell, old_expected, new_expected in (
        (5, 149, 39, 3), (7, 97, 9, 3), (11, 241, 21, 3), (13, 337, 33, 3),
        (17, 577, 21, 3), (37, 16427, 501, 3), (59, 6961, 123, 3),
        (67, 35911, 489, 9), (157, 49297, 261, 9),
    ):
        old, count, diagonal, extra = negative_prime(p, ell)
        assert (old, count, diagonal) == (old_expected, new_expected, 3)
        print("negative prime:", p, ell, "old, new, diagonal", (old, count, diagonal),
              "additional u", extra[:45])
        if p in (37,59):
            direct_old, direct = direct_quadratic_products(p, ell)
            diag_root = pow((-2) % ell,pow(p,-1,ell-1),ell)
            required = sorted((ell-1, -diag_root % ell, -pow(diag_root,-1,ell) % ell))
            assert direct_old == old and direct == required
            print("  independent product check, three u:", direct)


if __name__ == "__main__":
    main()
