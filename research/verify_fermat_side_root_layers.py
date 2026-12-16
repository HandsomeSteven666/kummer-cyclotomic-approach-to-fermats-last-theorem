"""Exact checks for the second-case cyclotomic layers and excluded overlap primes."""

from math import gcd, prod

from flint import fmpq, fmpz, fmpz_poly as Poly
from sympy import primerange, totient


def full_row(p, ell):
    m = (ell-1)//p
    a = 2
    while (u := pow(a, m, ell)) == 1:
        a += 1
    a = 2
    while (delta := pow(a, (ell-1)//3, ell)) == 1:
        a += 1
    return all(pow(1+delta*pow(u, j, ell), m, ell) == 1 for j in range(p))


def check_collisions():
    for p in primerange(5, 72):
        even = {k for k in range(2, p-2, 2) if fmpq.bernoulli(k).numerator % p == 0}
        assert even == {37: {32}, 59: {44}, 67: {58}}.get(p, set())
        odd = {p-k for k in even}
        spectrum = even | odd
        assert all(d-1 not in spectrum for d in spectrum)
        assert all(d-2 not in spectrum for d in odd)
        assert all((pow(2, k, p)-1)*(pow(3, k, p)-1) % p for k in even)
        variable = Poly([0, 1])
        cyclotomic = Poly.cyclotomic(3*p)
        powers = [variable**i % cyclotomic for i in range(3*p)]

        def root(i):
            return powers[i % (3*p)]

        orbits = [(j, i, 1) for j in range(p) for i in range(p)]
        orbits += [(j, 1, 0) for j in range(p)]+[(1, 0, 0), (0, 0, 0)]
        norms = set()
        for j, i, k in orbits:
            for e in (0, p, 2*p):
                for sign in (1, -1):
                    diff = 1+root(2*p+3*j)-sign*(root(e+3*k)+root(e+3*k+p+3*i))
                    assert bool(diff) != (sign == 1 and e == 2*p and k == j and (i+j) % p == 0)
                    if diff:
                        norms.add(abs(int(cyclotomic.resultant(diff))))
        candidates = set()
        for norm in norms:
            factors = fmpz(norm).factor()
            assert prod(int(q)**int(v) for q, v in factors) == norm
            for q, _ in factors:
                assert q.is_prime()
                if (q-1) % (3*p*p) == 0:
                    candidates.add(int(q))
        assert not any(full_row(p, q) for q in candidates)
        if p in {37, 59, 67}:
            assert (len(norms), len(candidates)) == {37: (1431, 59), 59: (3738, 97), 67: (4848, 106)}[p]
            print(f"p={p}: {len(norms)} distinct norms, {len(candidates)} progression primes, zero full rows", flush=True)


def vp(value, p):
    assert value
    count = 0
    while value % p == 0:
        value //= p
        count += 1
    return count


def hom_value(poly, u, t, mod):
    # Horner evaluation of the homogeneous polynomial without division.
    ans, t_power = int(poly.leading_coefficient()), 1
    for j in reversed(range(poly.degree())):
        t_power = t_power*t % mod
        ans = (ans*u+int(poly[j])*t_power) % mod
    return ans


def normalized_value(p, m, n, u, t, central, precision):
    exceptional = central and m == 2
    mod = p**(precision+int(exceptional))
    r = p**(n-1)
    raw = hom_value(Poly.cyclotomic(m*p), pow(u, r, mod), pow(t, r, mod), mod)
    if exceptional:
        assert raw % p == 0 and raw % (p*p)
        raw //= p
    assert raw % p and 0 < raw < p**precision
    return raw


def check_layers():
    tests = transfers = 0
    for p in (5, 7, 11, 37):
        for h in (3, 4, 5):
            for x in (1+p*p, 1+p**(h-1), 1+p**h):
                y, z = -x+2*p**(h-1), 3*p**h
                precision = h+8
                mod = p**precision
                # These local data enforce only the depth relations used in (1)-(5).
                # They are not asserted to come from a global Fermat solution.
                small = ((z, x), (z, y), (x, y))
                a, b, c = x**p, y**p, z**p//p
                side = ((c, a), (c, b), (a, b))
                targets = [vp(pow(t, p-1, mod)-1, p) for t in (x, y, x*y)]
                for m in (1, 2, 3, 4, 6, 8, 9, 10, 12):
                    if (m*int(totient(m))) % p == 0:
                        continue
                    for n in (1, 2, 3):
                        for i, ti in enumerate(targets):
                            if ti > h-1:
                                continue
                            for shift, pairs in enumerate((small, side)):
                                value = normalized_value(p, m, n, *pairs[i], i == 2, precision)
                                assert vp(pow(value, p-1, mod)-1, p) == n-1+ti+shift
                                tests += 1
                # The exact depth in (5) can be large: test small layers with
                # full required precision instead of silently truncating it.
                for m, k in ((1, 1), (2, 1), (4, 2), (6, 1), (9, 3)):
                    for n in (1, 2) if p <= 7 else (1,):
                        depth = k*p**(n-1)*(p*h-1)
                        for i in (0, 1):
                            high = normalized_value(p, m, n+1, *small[i], False, depth+2)
                            low = normalized_value(p, m, n, *side[i], False, depth+2)
                            assert vp(high-low, p) == depth
                            transfers += 1
    print(f"{tests} exact layer valuations; {transfers} adjacent-layer comparisons")


def check_gcd_transfer():
    for p in (5, 7):
        for m in (1, 2, 3, 4, 6):
            for z, x in ((p, 2), (2*p, 3), (3*p, 1+p)):
                if gcd(z, x) != 1:
                    continue
                c, a = z**p//p, x**p
                f, g = Poly.cyclotomic(m*p), Poly.cyclotomic(m*p*p)
                left = sum(int(v)*c**j*a**(f.degree()-j) for j, v in enumerate(f.coeffs()))
                right = sum(int(v)*z**j*x**(g.degree()-j) for j, v in enumerate(g.coeffs()))
                assert (p**(m*p)-1) % gcd(left, right) == 0
    print("adjacent-layer gcd divisibility checked on integer inputs")


def check_root_comparison():
    count = 0
    for p in primerange(5, 72):
        for h in (3, 4, 5, 6, 7):
            mod = p**(2*h)
            for x in (1, 2, 1+p*p):
                for leading_digit in (1, 2, p-1):
                    y = -x+leading_digit*p**(h-1)
                    u = -x*pow(y, -1, mod) % mod
                    # F(log u) = u + u^{-1} - 1 on 1 + p Z_p.
                    def f(v):
                        return (v+pow(v, -1, mod)-1) % mod

                    ratio = f(pow(u, p, mod))*pow(f(u), -p, mod) % mod
                    residue = -p*(u-1)**2 % mod
                    assert (ratio-1) % mod == residue and vp(residue, p) == 2*h-1
                    count += 1
    print(f"{count} exact leading digits in the small-root comparison")


if __name__ == "__main__":
    check_layers()
    check_gcd_transfer()
    check_root_comparison()
    check_collisions()
