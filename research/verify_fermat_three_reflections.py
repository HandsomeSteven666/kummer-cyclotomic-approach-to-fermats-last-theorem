"""Check the three Jacobi residue rows, marked reflections, and field-degree bounds."""

from math import factorial

from flint import nmod_poly
from sympy import bernoulli, primerange, primitive_root, sieve

from verify_fermat_joint_jacobi_weights import missing_weights


def bern_mod(n, p):
    b = bernoulli(n)
    return int(b.p)*pow(int(b.q), -1, p) % p


def tail_sums(p):
    inv = [0, 1]
    for j in range(2, p):
        inv.append(-((p//j)*inv[p % j]) % p)
    weight = 1
    half = (p+1)//2
    sums = [0, 0, 0]
    for x in inv[1:]:
        weight = weight*half % p
        term = weight
        for i in range(3):
            term = term*x % p
            sums[i] += term
    return [s % p for s in sums]


def rank_bounds():
    examples = {}
    count = 0
    for p in primerange(11, 10000):
        missing = missing_weights(p)
        if not missing:
            continue
        q = (pow(2, p-1, p*p)-1)//p
        s1, s2, s3 = tail_sums(p)
        assert s1 == q and (2*s2+q*q) % p == 0
        b_top = (6*s3-q**3)*8*pow(7, -1, p) % p
        assert (not b_top) == (3 in missing)
        assert b_top and (2*q*s2+6*s3-7*b_top*pow(8, -1, p)) % p == 0
        if p <= 157:
            assert b_top == bern_mod(p-3, p)
        bad_even = {p-t for t in missing}
        good = [k for k in range(2, p-1, 2)
                if k not in bad_even and k-1 not in missing and pow(2, k, p) != 1]
        correction = int(any(t+1 not in bad_even and pow(2, t+1, p) != 1 for t in missing))
        exponent = len(good)+p-3-2*len(missing)+correction
        assert exponent > 0
        if p in (37, 59, 157, 257, 683, 3511, 8101, 8317):
            examples[p] = (len(good), len(missing), correction, exponent)
        count += 1
    assert count == 497
    return count, examples


def exclude_small_prime_factors(limit=10**7):
    """Every candidate exponent is tested, without an irregular-prime cutoff."""
    sieve.extend(limit)
    ordered = list(sieve.primerange(2, limit+1))
    primes = set(ordered)
    counts = [0, 0, 0, 0]
    for p in ordered:
        if p < 37:
            continue
        if 2*p+1 > limit:
            break
        for ell in range(2*p+1, limit+1, 2*p):
            if ell not in primes:
                continue
            counts[0] += 1
            k = (ell-1)//p
            if pow(2, k, ell) != 1:
                continue
            counts[1] += 1
            for base in range(2, ell):
                z = pow(base, k, ell)
                if z != 1:
                    break
            powers = [1]
            for i in range(1, p):
                powers.append(powers[-1]*z % ell)
            logs = {v: i for i, v in enumerate(powers)}
            e = [logs[pow(powers[(-i*((p+1)//2)) % p]*(1+powers[i]) % ell, k, ell)]
                 for i in range(1, (p+1)//2)]
            if sum(i*i*v for i, v in enumerate(e, 1)) % p:
                continue
            counts[2] += 1
            if not sum(pow(i, 4, p)*v for i, v in enumerate(e, 1)) % p:
                counts[3] += 1
    assert counts == [906429, 4269, 65, 0]
    return counts


def interpolate_odd(row, p):
    return {t: (-sum(row[i]*pow(i, -t, p) for i in range(1, p))) % p
            for t in range(1, p-1, 2)}


def field_test(p, ell, z, beta):
    assert pow(z, p, ell) == 1 and z != 1 and pow(beta, p, ell) == 2
    residues = {pow(z, j, ell): j for j in range(p)}

    def symbol(x):
        return residues[pow(x % ell, (ell-1)//p, ell)]

    def divide(x, y):
        return x*pow(y, -1, ell) % ell

    a = symbol(z)
    g = [symbol(1-beta*pow(z, i, ell)) for i in range(p)]
    eta = [symbol(pow(z, -(i*pow(2, -1, p) % p), ell)*(1+pow(z, i, ell))) for i in range(p)]
    assert not eta[0] and sum(eta) % p == sum(g) % p == 0
    odd = [[0] for _ in range(3)]
    normalized = [[1] for _ in range(3)]
    for i in range(1, p):
        zi, zb = pow(z, i, ell), pow(z, -i, ell)
        # The coordinates are (1, z, -beta); the second is modeled as p-divisible at p.
        values = (divide(1+z*zi, 1+z*zb),
                  divide((1-beta*zi)*(1-zb), (1-beta*zb)*(1-zi)),
                  pow(zi, -2, ell)*divide(z-beta*zi, z-beta*zb))
        formula = (a*i+eta[(i+1) % p]-eta[(i-1) % p],
                   g[i]-g[-i]-a*i, g[(i-1) % p]-g[(-i-1) % p]-2*a*i)
        for row, base, value, digit in zip(odd, normalized, values, formula):
            base.append(value % ell)
            row.append(symbol(value))
            assert row[-1] == digit % p
    missing = missing_weights(p)
    coeffs = [interpolate_odd(row, p) for row in odd]
    spectral = all(not v for coeff in coeffs for t, v in coeff.items() if t not in missing)
    actual = True
    for b in range(1, p-1):
        indices = [pow(i, -1, p) for i in range(1, p) if i+(b*i % p) < p]
        multipliers = {t: sum(pow(j, t, p) for j in indices) % p for t in range(1, p-1, 2)}
        for row, coeff in zip(normalized, coeffs):
            for d in range(1, p):
                value = 1
                for j in indices:
                    value = value*row[d*j % p] % ell
                expected = sum(v*pow(d, t, p)*multipliers[t] for t, v in coeff.items())
                assert symbol(value) == expected % p
                actual &= not symbol(value)
    assert spectral == actual
    earlier = (symbol(divide(z-beta, 1+z)) == symbol(divide(p*(1-beta), 1+z)) == 0)
    if earlier and spectral:
        h = sum(pow(2, t, p)*sum(pow(j, t, p) for j in range(1, (p+1)//2))*
                (coeffs[1][t]+coeffs[2][t]) for t in missing)
        assert (symbol(p)-a*pow(4, -1, p)-h) % p == 0
    if (p, ell, z, beta) == (37, 11471, 9574, 8978):
        assert earlier and [coeff[1] for coeff in coeffs] == [32, 0, 4]

    # First case: three ordinary normalizations at a mock p-adic residue triple (1, 2, -3).
    ratios = [2*pow(3, -1, p), (-3)*pow(-2, -1, p), 3]
    for i in range(1, p):
        zi, zb = pow(z, i, ell), pow(z, -i, ell)
        plain = (divide(1+z*zi, 1+z*zb), divide(1-beta*zi, 1-beta*zb),
                 divide(z-beta*zi, z-beta*zb))
        actual_rows = [symbol(value*pow(zi, -2*r, ell)) for value, r in zip(plain, ratios)]
        assert actual_rows == [(eta[(i+1) % p]-eta[(i-1) % p]+(1-2*ratios[0])*a*i) % p,
                               (g[i]-g[-i]-2*ratios[1]*a*i) % p,
                               (g[(i-1) % p]-g[(-i-1) % p]-2*ratios[2]*a*i) % p]
    return earlier, spectral


def check_local_units(p):
    x = nmod_poly([0, 1], p)
    xi = x+1
    modulus = x**(p-1)
    units = [xi.pow_mod((-i*pow(2, -1, p)) % p, modulus)*
             (1+xi.pow_mod(i, modulus))*pow(2, -1, p) % modulus for i in range(1, p)]
    for k in range(2, p-1, 2):
        val = nmod_poly([1], p)
        for i, unit in enumerate(units, 1):
            val = val*unit.pow_mod((-pow(i, -k, p)) % p, modulus) % modulus
        coefficient = (pow(2, k, p)-1)*bern_mod(k, p)*pow(k*factorial(k), -1, p) % p
        assert (val-1-coefficient*x**k) % (x**(k+1)) == 0


def reflection_test(p):
    # Reconstruct all p entries directly from the two odd reflection rows.
    missing = missing_weights(p)
    for a in range(4):
        u = {t: (t*t+a+1) % p for t in missing}
        v = {t: (2*t+a+3) % p for t in missing}
        def centered(i, digits, linear):
            return (linear*i+sum(c*pow(i, t, p) for t, c in digits.items())) % p
        g = [0]*p
        for k in range(p-1):
            i = 2*k % p
            g[(i+2) % p] = (g[i]+centered(i+2, u, a)-centered(i+1, v, 2*a)) % p
        assert all((g[i]-g[-i]-centered(i, u, a)) % p == 0 and
                   (g[(i-1) % p]-g[(-i-1) % p]-centered(i, v, 2*a)) % p == 0 for i in range(p))
        rhs = -3*a*pow(4, -1, p)
        for t in missing:
            s = (1-pow(2, t+1, p))*bern_mod(t+1, p)*pow(t+1, -1, p)
            rhs += s*(u[t]+v[t])
        assert (g[-1]-g[0]-rhs) % p == 0


if __name__ == "__main__":
    tests = []
    for p, ell in ((5, 151), (5, 178501), (5, 185951), (7, 631), (11, 331)):
        generator = int(primitive_root(ell))
        z = pow(generator, (ell-1)//p, ell)
        beta = next(i for i in range(2, ell) if pow(i, p, ell) == 2)
        for j in range(p):
            tests.append((p, ell, j, *field_test(p, ell, z, beta*pow(z, j, ell) % ell)))
    for p in (5, 7, 11, 37, 59, 67, 157, 257):
        reflection_test(p)
    for p in (5, 7, 11, 37, 59, 67):
        check_local_units(p)
    tests.append((37, 11471, 8978, *field_test(37, 11471, 9574, 8978)))
    assert any(p == 5 and ell == 185951 and old and new for p, ell, _, old, new in tests)
    print("Finite-field marked tests:", len(tests), "pass both:", sum(old and new for _, _, _, old, new in tests))
    print("Old two-root tests alone:", [row[:3] for row in tests if row[3] and not row[4]])
    print("Irregular exponent checks and examples (g, r, epsilon, exponent):", rank_bounds())
    print("All possible (p, ell) with p >= 37, ell <= 10^7, successive survivors:", exclude_small_prime_factors())
