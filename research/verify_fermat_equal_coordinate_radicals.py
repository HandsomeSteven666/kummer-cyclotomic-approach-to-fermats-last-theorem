"""Exact checks of diagonal factors, residue tests and Kummer rank certificates."""

from fractions import Fraction
from math import comb, gcd

from sympy import isprime, nthroot_mod, primitive_root
from sympy.ntheory.modular import crt


def phi(p, x, y):
    return sum(x**j * y**(p - 1 - j) for j in range(p))


def check_factors():
    checked = 0
    for p in (5, 7, 11):
        for u in range(-5, 6):
            for v in range(-5, 6):
                if not u or not v or u == v or gcd(u, v) != 1:
                    continue
                factor = phi(p, v, u)
                for offset in range(-3, 4):
                    left, right = factor + v*offset, factor + u*offset
                    difference = v*right - u*left
                    if gcd(left * u, right * v) != 1:
                        continue
                    assert difference == v**p - u**p
                    assert gcd(difference, left - right) == abs(v - u)
                    assert phi(p, left, right) % factor == 0
                    checked += 1
    return checked


def split_data(p, q):
    assert isprime(q) and (q - 1) % p == 0
    exponent = (q - 1) // p
    root = int(nthroot_mod(2, p, q))
    zeta = pow(int(primitive_root(q)), exponent, q)
    roots = [root * pow(zeta, j, q) % q for j in range(p)]
    assert len(set(roots)) == p and all(pow(t, p, q) == 2 for t in roots)
    logs = {pow(zeta, j, q): j for j in range(p)}
    values = [logs[pow(1 - t, exponent, q)] for t in roots]
    return exponent, roots, values


def check_certificates():
    for p, q in ((37, 11471), (59, 11447), (157, 958957)):
        _, _, values = split_data(p, q)
        moments = [sum(j**i * h for j, h in enumerate(values)) % p for i in range(3)]
        assert moments[:2] == [0, 0] and moments[2]
        print("Residue rank certificate", p, q, moments)
    for p, expected in ((1093, 440), (3511, 2467)):
        assert isprime(p) and pow(2, p - 1, p*p) == 1
        # g' = 1 + sum_{j=0}^{p-1} 2^j exp(jT) to the required precision.
        derivatives = [sum(pow(2, j, p) * pow(j, k - 1, p) for j in range(p)) % p
                       for k in (p - 2, p - 3)]
        assert derivatives == [0, expected]
        print("Local rank certificate", p, derivatives)
    for p, ordinary, central in ((37, 18797, 11471), (59, 11447, 926183),
                                 (157, 958957, 958957)):
        for gamma, q in ((1, ordinary), (p, central)):
            exponent, roots, _ = split_data(p, q)
            target = pow(2 * gamma, exponent, q)
            assert all(pow(1 - t, exponent, q) != target for t in roots)
    for p, ordinary, central in ((37, 1853627, 2250637), (59, 1956323, 6091751),
                                 (157, 138379487, 263251321)):
        for gamma, q in ((1, ordinary), (p, central)):
            assert q % (p*p) == 1
            exponent, roots, _ = split_data(p, q)
            target = pow(2 * gamma, exponent, q)
            assert all(pow(1 - t, exponent, q) != target for t in roots)
    for p in (5, 7, 37, 59):
        probability = sum(Fraction((-1)**i * comb(p, i), p**min(i, p - 2))
                          for i in range(p + 1))
        formula = Fraction(p - 1, p)**p + Fraction(p - 2, p**(p - 2)) + Fraction(1, p**p)
        assert probability == formula


def lift_unit(root, target, p, q, modulus):
    while (pow(root, p, modulus) - target) % modulus:
        derivative = p * pow(root, p - 1, modulus)
        assert gcd(derivative, q) == 1
        root = (root - (pow(root, p, modulus) - target) * pow(derivative, -1, modulus)) % modulus
    return root


def local_roots(p, q, exponent, i, j):
    k = 3 - i - j
    modulus = q**(exponent + 3)
    power, possible, _ = split_data(p, q)
    theta = next(t for t in possible if pow((1-t)*pow(2, -1, q), power, q) == 1)
    coords = [0]*3
    coords[j] = pow(2, -1, modulus)
    coords[i] = coords[j] + q**exponent
    target = (-pow(coords[i], p, modulus) - pow(coords[j], p, modulus)) % modulus
    coords[k] = lift_unit(-theta*coords[j] % q, target, p, q, modulus)
    sums = [(sum(coords) - a) % modulus for a in coords]
    roots = [int(nthroot_mod(s, p, q)) for s in sums]
    roots[j] = roots[i] * pow(int(primitive_root(q)), power, q) % q
    roots = [lift_unit(r, s, p, q, modulus) for r, s in zip(roots, sums)]
    assert sum(pow(a, p, modulus) for a in coords) % modulus == 0
    return modulus, coords, roots


def check_local_to_global():
    p = 5
    # Choose the first three eligible split primes in a fixed finite range.
    samples = []
    for q in range(11, 10000, 10):
        if not isprime(q) or pow(2, (q - 1)//p, q) != 1:
            continue
        power, roots, _ = split_data(p, q)
        if any(pow((1-t)*pow(2, -1, q), power, q) == 1 for t in roots):
            samples.append(q)
        if len(samples) == 3:
            break
    assert len(samples) == 3
    points = [local_roots(p, q, i + 1, i, (i + 1) % 3) for i, q in enumerate(samples)]
    moduli = [4, p] + [m for m, _, _ in points]
    roots = [int(crt(moduli, [r, 1] + [v[i] for _, _, v in points])[0])
             for i, r in enumerate((0, 1, 3))]
    period = 1
    for modulus in moduli:
        period *= modulus
    base = roots[2]
    for offset in range(1000):
        roots[2] = base + offset*period
        sums = [n**p for n in roots]
        coords = [(sum(sums) - 2*s)//2 for s in sums]
        if all(gcd(coords[i], coords[(i + 1) % 3]) == 1 for i in range(3)):
            break
    else:
        raise AssertionError("demonstration interval contains no coprime triple")
    defect = sum(a**p for a in coords)
    assert defect and all(sum(coords)-a == s for a, s in zip(coords, sums))
    for i, (q, (modulus, local, _)) in enumerate(zip(samples, points)):
        j = (i + 1) % 3
        assert all((a-b) % modulus == 0 for a, b in zip(coords, local))
        assert defect % modulus == 0
        for value in (coords[i] - coords[j], phi(p, roots[i], roots[j])):
            assert value % q**(i+1) == 0 and value % q**(i+2) != 0
    print("Three simultaneous local diagonals", samples, "CRT offset", offset,
          "coordinate digits", [len(str(abs(x))) for x in coords])


if __name__ == "__main__":
    print("Coprime integer identities", check_factors())
    check_certificates()
    check_local_to_global()
