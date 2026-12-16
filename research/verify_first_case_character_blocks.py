"""Check the character blocks against finite derivatives on split samples."""
from math import gcd, isqrt

from sympy import Symbol, cyclotomic_poly, factorint, isprime, primitive_root, resultant


def unit_characters(modulus, p):
    """Extend each character from a subgroup across one cyclic quotient."""
    units = [k for k in range(1, modulus) if gcd(k, modulus) == 1]
    rows = [{1: 1}]
    for g in units:
        if g in rows[0]:
            continue
        powers = [1]
        x = g
        while x not in rows[0]:
            powers.append(x)
            x = x * g % modulus
        extended = []
        for row in rows:
            for value in range(1, p):
                if pow(value, len(powers), p) == row[x]:
                    extended.append({a*b % modulus: v*pow(value, i, p) % p
                                     for a, v in row.items()
                                     for i, b in enumerate(powers)})
        rows = extended
    assert len(rows) == len(units)
    return rows


def check(p, n, d):
    assert isprime(p) and n % d == 0 and (p-1) % d == 0
    modulus = n*d
    t = pow(int(primitive_root(p)), (p-1)//d, p)
    rows = unit_characters(modulus, p)
    units = sorted(rows[0])
    h = [0]
    for i in range(1, p):
        h.append((h[-1]+pow(i, -1, p)) % p)
    coefficients = [sum(pow(row[k], -1, p)*h[k*p//modulus] for k in units)
                    * pow(len(units), -1, p) % p for row in rows]
    labels = {pow(t, s, p): s for s in range(d)}
    count = 0
    for a in range(1, d):
        if gcd(a, d) != 1:
            continue
        v = pow(t, a, p)
        w = {j: sum(pow(v, i, p)*pow((j+n*i) % p, p-2, p) for i in range(p))
             * pow(1-v, -1, p) % p for j in range(n) if gcd(j, n) == 1}
        for k in units:
            b, j = divmod((-p*k) % modulus, n)
            projected = sum(c*row[k] for c, row in zip(coefficients, rows)
                            if labels[row[1+n]] == a*k % d)
            assert (projected+n*pow(v, -b, p)*w[j]) % p == 0
            count += 1
    if (p, n, d) == (401, 5, 5):
        z = pow(int(primitive_root(p)), 20, p)
        scaled = {r[2]: len(units)*c % p for r, c in zip(rows, coefficients)}
        assert (scaled[z*z % p], scaled[-z*z % p]) == (188, 213)
    return count


def check_orbit_orders():
    x = Symbol("x")
    expected = {5: [11, 31], 7: [29, 127], 8: [17], 9: [19, 37, 73],
                10: [11], 12: [13], 14: [29, 43], 18: [19, 37, 73, 109]}
    for d, primes in expected.items():
        bound = abs(int(resultant(cyclotomic_poly(d, x), (1-x)**(2*d)-1, x)))
        factors = factorint(bound)
        product = 1
        for q, e in factors.items():
            assert all(q % j for j in range(2, isqrt(q)+1))
            product *= q**e
        assert product == bound
        assert sorted(q for q in factors if q % d == 1) == primes
        assert all(pow(2, q-1, q*q) != 1 for q in primes)


if __name__ == "__main__":
    samples = [(97, 6, 3), (97, 8, 4), (109, 12, 6), (401, 5, 5),
               (41, 10, 5), (17, 8, 8), (73, 9, 3)]
    print(sum(check(*sample) for sample in samples), "character projections verified")
    check_orbit_orders()
    print("All eight orbit-order resultants verified")
