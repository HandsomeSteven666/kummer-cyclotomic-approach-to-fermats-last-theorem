"""Exact small Pollaczek determinants and common-root certificates."""

from math import factorial, gcd

from flint import fmpz_poly


T = fmpz_poly([0, 1])
ONE = fmpz_poly([1])
PHI6 = T**2 - T + 1


def tail_minor(n):
    units = [j for j in range(1, n) if gcd(j, n) == 1]
    # Expand by rows. Each mask records exactly the columns already used.
    states = {0: ONE}
    for b in units:
        modulus = n + b
        inverse = pow(n, -1, modulus)
        exponents = [j * inverse % modulus for j in units]
        assert exponents[units.index(b)] == modulus - 1
        assert exponents[units.index(n - b)] == 2
        next_states = {}
        for used, polynomial in states.items():
            for col, exponent in enumerate(exponents):
                bit = 1 << col
                if used & bit:
                    continue
                sign = -1 if (used >> (col + 1)).bit_count() % 2 else 1
                term = sign * polynomial * T ** (exponent - 2)
                target = used | bit
                next_states[target] = next_states.get(target, fmpz_poly()) + term
        states = next_states
    minor = states[(1 << len(units)) - 1]
    assert minor.degree() * 2 == 3 * (n - 2) * len(units)
    assert minor.leading_coefficient() == 1 and abs(minor[0]) == 1
    assert sum(map(abs, minor.coeffs())) <= factorial(len(units))
    assert list(reversed(minor.coeffs())) == [minor[0] * v for v in minor.coeffs()]
    assert minor(-2) and minor(2)
    return minor


def prime(r):
    return r >= 2 and all(r % j for j in range(2, int(r**0.5) + 1))


def squarefree(poly):
    return poly // poly.gcd(poly.derivative())


def check():
    minors = {n: tail_minor(n) for n in range(2, 13)}
    cumulant = T
    factors = {}
    for k in range(2, 18):
        cumulant = T * (1 - T) * cumulant.derivative()
        if k % 2:
            factors[k] = cumulant // (T * (1 - T))
            for p in (7, 11, 17, 19, 23):
                if k > p - 2:
                    continue
                for w in range(2, p):
                    z = w * pow(w - 1, -1, p) % p
                    mirimanoff = sum(pow(i, k - 1, p) * pow(w, i, p) for i in range(1, p))
                    assert (mirimanoff + (1 - w) * cumulant(z)) % p == 0
    for limit in (7, 11, 17, 23):
        poly = ONE
        for n in range(2, (limit - 1) // 2 + 1):
            poly *= minors[n]
        for r in range(3, limit + 1):
            if prime(r):
                poly *= T ** (r - 1) - 1
        rad = squarefree(poly)
        reflected = (-1) ** rad.degree() * rad(1 - T)
        common = rad.gcd(reflected)
        loss = abs((rad // common).resultant(reflected // common))
        assert loss != 0
        for k, factor in factors.items():
            assert common.resultant(factor) != 0
            assert rad.resultant(factor) != 0
        assert rad(2) and rad.resultant(T**2 - 3 * T + 1)
        print(
            f"L={limit}, deg(U,P,H)=({poly.degree()}, {rad.degree()}, {common.degree()}), "
            f"H={common}, bad-resultant bits={int(loss).bit_length()}"
        )
        # At every tested prime, a common root missing from H must divide loss.
        for p in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53):
            for t in range(2, p):
                if rad(t) % p == 0 and rad(1 - t) % p == 0 and common(t) % p:
                    assert loss % p == 0
        if limit == 23:
            assert common == PHI6


if __name__ == "__main__":
    check()
