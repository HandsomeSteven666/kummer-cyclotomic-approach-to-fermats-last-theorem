"""Finite residue and local branch checks for the marked norm and circular unit manuscripts."""
from itertools import product
from math import comb, factorial, prod

from sympy import bernoulli, isprime, n_order, primitive_root

from verify_fermat_linear_root_sum import power_root
from verify_fermat_ordinary_coordinate_characters import CyclotomicRing


def root_mod_prime(order, prime):
    assert (prime - 1) % order == 0
    return pow(int(primitive_root(prime)), (prime - 1) // order, prime)


def residue_symbol(value, n, prime):
    assert value % prime and (prime - 1) % n == 0
    return pow(value % prime, (prime - 1) // n, prime)


def lift_simple_root(value, exponent, target, prime, digits):
    precision = 1
    while precision < digits:
        precision = min(2 * precision, digits)
        modulus = prime**precision
        derivative = exponent * pow(value, exponent - 1, modulus)
        value = (value - (pow(value, exponent, modulus) - target)
                 * pow(derivative, -1, modulus)) % modulus
    assert pow(value, exponent, prime**digits) == target % prime**digits
    return value


def verify_fibers():
    cases = 0
    for p, primes, multiplicities in [
        (5, (101, 251), (1, 2)), (5, (101, 251), (5, 1)),
        (7, (197, 491), (3, 7)), (7, (197, 491), (7, 14)),
    ]:
        n = p*p
        number = prod(q**m for q, m in zip(primes, multiplicities))
        canonical = (number - 1) // n % n
        values = set()
        for marks in product(range(p), repeat=len(primes)):
            exponent = 0
            for prime, multiple, mark in zip(primes, multiplicities, marks):
                u = root_mod_prime(n, prime)
                index = 1 + p*mark
                eta = pow(u, pow(index, -1, n), prime)
                logs = {pow(eta, a, prime): a for a in range(n)}
                exponent += multiple * logs[residue_symbol(u, n, prime)]
            values.add(exponent % n)
        flexible = any(m*((q-1)//n) % p for q, m in zip(primes, multiplicities))
        expected = {(canonical + p*j) % n for j in range(p if flexible else 1)}
        assert values == expected
        cases += p**len(primes)

    u, prime, n = 16, 101, 25
    assert n_order(u, prime) == n
    # Reduce the same rational u at three different embeddings of eta.
    for i in (1, 6, -1):
        eta = pow(u, pow(i, -1, n), prime)
        assert residue_symbol(u, n, prime) == pow(eta, 4*i, prime)
    for i, order in ((-1, 25), (6, 5)):
        assert n_order(pow(u, 4*(1-i), prime), prime) == order
    return cases


def circular_units(p, xi, prime):
    denominator = pow(1 - xi, -1, prime)
    return {a: (1 - pow(xi, a, prime)) * denominator % prime for a in range(1, p)}


def verify_branches():
    checks = 0
    for p, depth, prime in [(5, 1, 31), (5, 2, 101), (5, 3, 251),
                            (7, 2, 197), (11, 1, 23), (13, 1, 53)]:
        n = p**depth
        m = p**(depth-1)
        x = prime**m
        digits = p*m + 1
        modulus = prime**digits
        base_xi = root_mod_prime(p, prime)
        for label in range(1, p):
            xi0 = pow(base_xi, label, prime)
            xi = lift_simple_root(xi0, p, 1, prime, digits)
            units = circular_units(p, xi0, prime)
            for kappa in (1, p):
                # Choose S=1 in the residue field and x with the required multiplicity.
                z = pow(kappa*(1-xi0), -1, prime)
                y = lift_simple_root(-xi0*z % prime, p, -(x**p+z**p), prime, digits)
                assert kappa*(y+z) % prime == 1
                leading = (y + xi*z) % modulus
                assert leading % (x**p) == 0 and leading != 0
                for k in range(2, p-2, 2):
                    # e E_(1-k) has coefficients omega(j)^(k-1).
                    weights = {j: pow(j, p**(depth-1)*(k-1), n) for j in range(1, p)}
                    left = leading // (x**p)
                    eps = pow(1-xi0, p-1, prime)*pow(p, -1, prime) % prime
                    for j in range(2, p):
                        left = left * pow(y + pow(xi0, j, prime)*z, weights[j], prime) % prime
                        eps = eps * pow(units[j-1], weights[j], prime) % prime
                    assert residue_symbol(left, n, prime) == residue_symbol(eps*kappa**p, n, prime)
                    if depth == 1:
                        right = 1
                        for l in range(2, k-1, 2):
                            unit = prod(pow(val, pow(a, l, p), prime) for a, val in units.items())
                            right = right * pow(unit, comb(k-1, l), prime) % prime
                        assert residue_symbol(eps, p, prime) == residue_symbol(right, p, prime)
                    checks += 1
    return checks


def certify_37():
    p = 37
    assert all(bernoulli(k).p % p for k in range(4, 31, 2))
    assert bernoulli(32).p % p == 0
    assert bernoulli(34).p % p
    missing = set(range(2, 33, 2))
    witnesses = {}
    scanned = rejected = 0
    for multiplier in range(2, 1 + 10_000_000 // (p*p), 2):
        q = multiplier*p*p + 1
        if q > 10_000_000 or not isprime(q):
            continue
        scanned += 1
        xi = root_mod_prime(p, q)
        units = circular_units(p, xi, q)
        logs = {pow(xi, j, q): j for j in range(p)}
        symbols = {a: logs[residue_symbol(val, p, q)] for a, val in units.items()}
        failures = {l: sum(pow(a, l, p)*v for a, v in symbols.items()) % p
                    for l in range(2, 33, 2)}
        rejected += any(failures[l] for l in range(2, 29, 2))
        for l in sorted(missing):
            if failures[l]:
                witnesses[l] = (q, xi, failures[l])
                missing.remove(l)
    assert not missing
    # Enumerate the conjugates of the last regular row after its first 14 columns vanish.
    accepted = {(x, y) for x, y in product(range(p), repeat=2)
                if any((comb(33, 30)*x*pow(a, 30, p) + 33*y*pow(a, 32, p)) % p == 0
                       for a in range(1, p))}
    assert len(accepted) == 649
    return scanned, rejected, dict(sorted(witnesses.items()))


def verify_local_coefficients():
    count = 0
    for p in (13, 17, 37):
        for l in range(2, p-4, 2):
            depth = p-1-l
            def multiply(left, right):
                return [sum(left[i]*right[k-i] for i in range(k+1)) % p
                        for k in range(depth+1)]
            unit = [1] + [0]*depth
            for a in range(1, p):
                # C_a/a = ((1+X)^a-1)/(a X).
                base = [comb(a, k+1)*pow(a, -1, p) % p for k in range(depth+1)]
                exponent = pow(a, l, p)
                while exponent:
                    if exponent % 2:
                        unit = multiply(unit, base)
                    base = multiply(base, base)
                    exponent //= 2
            bern = bernoulli(depth)
            expected = -int(bern.p)*pow(int(bern.q)*depth*factorial(depth), -1, p) % p
            assert unit == [1] + [0]*(depth-1) + [expected]
            count += 1
    return count


def compare_fixed_second_layer():
    p, k = 7, 4
    n = p*p
    weights = {j-1: (pow(j, p*(k-1), n) - pow(j, p, n)) % n for j in range(2, p)}

    def value(root, order, q):
        units = circular_units(p, root, q)
        result = 1
        for a, weight in weights.items():
            phase = pow(root, ((1-a)*pow(2, -1, order)) % order, q)
            result = result*pow(phase*units[a], weight, q) % q
        return result

    for multiplier in range(2, 3000, 2):
        q = multiplier*n + 1
        if not isprime(q):
            continue
        eta = root_mod_prime(n, q)
        for mark in range(1, p):
            lift = pow(eta, mark, q)
            xi = pow(lift, p, q)
            v1 = value(xi, p, q)
            if residue_symbol(v1, n, q) != 1:
                continue
            orbit = [value(pow(lift, (1+p)**j, q), n, q) for j in range(p)]
            assert prod(orbit) % q == v1
            correction = prod(pow(v, -j, q) for j, v in enumerate(orbit)) % q
            weighted = prod(pow(v, pow(1+p, -j, n), q) for j, v in enumerate(orbit)) % q
            actual = residue_symbol(weighted, n, q)
            assert actual == residue_symbol(correction, p, q)
            if actual != 1:
                return q, lift, v1, correction, actual
    raise AssertionError("No split first construction with a nonzero second-layer correction")


def fixed_tower_depths():
    cases = 0
    for p in (5, 7, 11):
        e = p-1
        for h in (2, 3, 4):
            digits = p*h + 3
            ring = CyclotomicRing(p, p**digits)
            c = p**h
            b = -power_root(1+c**p, p, digits)
            assert (1+b) % p == 0
            x = c
            y = c*pow(b, -1, ring.modulus) % ring.modulus
            side_a = ring.add(ring.one, ring.monomial(1), y)
            side_b = ring.add(ring.one, ring.monomial(-1), x)
            central = ring.one
            for j in range(1, p):
                central = ring.add(central, ring.monomial(j+1), -j*((1+b)//p))
            pi = ring.add(ring.one, ring.monomial(1), -1)
            assert ring.mul(pi, central) == ring.add(ring.one, ring.monomial(1), b)

            def project(unit):
                result = ring.one
                for j in range(1, p):
                    teich = pow(j, p**(digits-1), ring.modulus)
                    result = ring.mul(result, ring.power(ring.sigma(unit, j), teich))
                return result  # e times the idempotent, which does not affect depth

            left, right, middle = (project(v) for v in (side_a, side_b, central))
            for value, reference, expected in ((left, ring.one, h-1), (right, ring.one, h-1),
                                               (left, right, 2*h-1), (middle, ring.one, p*h-3)):
                val = ring.pi_valuation(ring.add(value, reference, -1))
                assert val == (e-1) + e*(expected+1)
            cases += 1
    return cases


if __name__ == "__main__":
    print("Marked choices:", verify_fibers())
    print("Hensel branch checks:", verify_branches())
    print("Local Bernoulli coefficient checks:", verify_local_coefficients())
    print("Fixed second layer (q, eta, V, Z, symbol):", compare_fixed_second_layer())
    print("Three-coordinate fixed-tower depth models:", fixed_tower_depths())
    count, excluded, witnesses = certify_37()
    print("p=37 primes 1 mod 1369, up to 10^7:", count, "excluded:", excluded)
    print("l -> (q, xi, nonzero residue exponent):", witnesses)
