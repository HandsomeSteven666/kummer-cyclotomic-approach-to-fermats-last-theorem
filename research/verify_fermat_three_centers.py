"""Exact certificates for the three-center and one-third harmonic criteria."""

from math import comb

import sympy as sy
from flint import fmpz_mod_ctx, fmpz_mod_mat, fmpz_mod_poly_ctx


def harmonic(p, n):
    return sum(pow(a, -n, p) for a in range(1, p//3+1)) % p


def check_resultants():
    x, y, delta = sy.symbols("x y delta")
    phi = sy.Poly(x*x+x+1, x)
    cubic = sy.Poly(delta**2+delta+1, delta)
    punctures = (sy.Poly(x, x), sy.Poly(x+1, x), phi)
    expected = {2: set(), 4: set(), 6: {19}, 8: {4231}, 10: {43, 211}}

    def rotate(poly):
        return sy.Poly(sum(c*(-1)**k*(1+x)**(poly.degree()-k)
                           for (k,), c in poly.terms()), x)

    def remove_punctures(poly):
        for cut in punctures:
            while poly.rem(cut).is_zero:
                poly = poly.exquo(cut)
        return poly

    cumulant = sy.Poly(y, y)
    for n in range(2, 11):
        cumulant = sy.Poly(y*(1-y)*cumulant.diff().as_expr(), y)
        if n % 2:
            continue

        def numerator(d, conjugate):
            return (x-conjugate)**n*sum(
                c*(-d)**k*(x-d)**(n-k) for (k,), c in cumulant.terms())

        other = -1-delta
        diff = numerator(delta, other)-numerator(other, delta)
        remainder = sy.Poly(diff, delta).rem(cubic)
        part = sy.Poly(remainder.coeff_monomial(delta)/2, x)
        assert part.get_domain() == sy.ZZ and part.content() == 1
        assert sy.expand(remainder.as_expr()-(2*delta+1)*part.as_expr()) == 0
        rot = rotate(part)
        polynomials = list(map(remove_punctures, (part, rot, rotate(rot))))
        result = abs(polynomials[0].resultant(polynomials[1]))
        primes = sy.factorint(result)
        assert result and all(sy.isprime(p) for p in primes)
        bad = set()
        for p in primes:
            if p < 13:
                continue
            f, g, h = (v.set_modulus(p) for v in polynomials)
            common = f.gcd(g).gcd(h)
            if common.degree() <= 0:
                continue
            roots = [(-int(v.nth(0))*pow(int(v.nth(1)), -1, p)) % p for v, _ in common.monic().factor_list()[1]
                     if v.degree() == 1]
            if any(t not in (0, p-1) and (t*t+t+1) % p for t in roots):
                bad.add(p)
        assert bad == expected[n]
        print("ordinary pair eliminant", n, sorted(primes), "common-root primes", sorted(bad))
    exceptions = {13, 19, 43, 211, 757, 1093, 4231}
    for n in expected:
        for v in (3**(n-1)-1, 2**(n-1)+1):
            assert {p for p in sy.factorint(v) if p >= 13} <= exceptions
    assert all(harmonic(p, 2) for p in exceptions)
    print("second moments at all exceptions", [(p, harmonic(p, 2)) for p in sorted(exceptions)])
    p = 205129
    assert sy.isprime(p)
    assert [harmonic(p, n) for n in expected] == [0, 111177, 67397, 122091, 156165]


def check_residues(p, ell):
    xi = pow(int(sy.primitive_root(ell)), (ell-1)//p, ell)
    delta = pow(int(sy.primitive_root(ell)), (ell-1)//3, ell)
    table = {pow(xi, t, ell): t for t in range(p)}

    def symbol(a):
        return table[pow(a % ell, (ell-1)//p, ell)]

    f = [symbol((1+delta**2*pow(xi, t, ell))*pow(1+delta**2, -1, ell)) for t in range(p)]
    z = symbol(xi)
    assert sum(f) % p == 0
    for i in range(p):
        for j in range(p):
            a, b = delta**2*pow(xi, j, ell) % ell, delta*pow(xi, i, ell) % ell
            for r in range(p):
                tw = pow(xi, r, ell)
                direct = [symbol((b+tw)*pow(b+1, -1, ell)), symbol((a+tw)*pow(a+1, -1, ell)),
                          symbol((a+tw*b)*pow(a+b, -1, ell))]
                shifted = [f[(r-i) % p]-f[-i % p], f[(j-r) % p]-f[j]+r*z,
                           f[(r+i-j) % p]-f[(i-j) % p]]
                assert direct == [s % p for s in shifted]
                if r:
                    beta = symbol((a+tw*b)*pow(1-tw, -1, ell))
                    assert (shifted[2]+symbol(a+b)-symbol(1-tw)-beta) % p == 0
    print("direct phase profiles", p, ell, p**3)


def check_harmonic_derivatives():
    # Evaluate the cumulant recurrence in F_p[d]/(d^2+d+1).
    # Coefficients of log(1+q exp Z)' are (q exp Z + exp(2Z))/(1-exp Z+exp(2Z)).
    for p in sy.primerange(5, 512):
        ctx = fmpz_mod_poly_ctx(p)
        inv_fact = [1]
        for t in range(1, p-2):
            inv_fact.append(inv_fact[-1]*pow(t, -1, p) % p)
        exp = ctx(inv_fact)
        inv = (1-exp+exp**2).inverse_series_trunc(p-2)
        c1, c0 = exp*inv, exp**2*inv
        for n in range(2, min(p-2, 11), 2):
            k = p-n
            zero = c0[k-1] == c1[k-1] == 0
            assert zero == ((2**(n-1)+1)*harmonic(p, n) % p == 0)
    print("formal derivatives versus harmonic sums, all primes 5..509")


def check_translations():
    p, ctx = 37, fmpz_mod_ctx(37)
    irregular = [k for k in range(2, p-2, 2) if sy.bernoulli(k).p % p == 0]
    assert irregular == [32]
    degrees = (5, 32)
    for j, i in [(s, 1) for s in range(p)]+[(1, 0)]:
        # Q=P_b. Unknowns are Q_5, Q_32 and z. Impose the full first side
        # and the odd part of the third side, eliminating the even part of D.
        rows = []
        for n in range(1, 33):
            if n in degrees:
                continue
            def jet(d, v):
                return comb(d, n)*pow(v, d-n, p) % p if d >= n else 0
            rows.append([(-1)**n*jet(d, j+i) for d in degrees]+[int(n == 1)])
            if n % 2:
                rows.append([jet(d, 2*i-j) for d in degrees]+[-pow(2, -1, p)*int(n == 1)])
        assert fmpz_mod_mat(rows, ctx).rank() == 3
    print("second case p=37, complete side profiles vanish on all 38 projective directions")


def check_irregular_indices():
    count, irregular_count, close = 0, 0, {}
    for p in sy.primerange(5, 10000):
        # Invert (exp(Z)-1)/Z to compute B_k/k! through degree p-3.
        inv_fact = [1]*(p-1)
        for n in range(2, p-1):
            inv_fact[n] = inv_fact[n-1]*n % p
        inv = pow(inv_fact[-1], -1, p)
        for n in range(p-2, 0, -1):
            inv_fact[n] = inv
            inv = inv*n % p
        series = fmpz_mod_poly_ctx(p)(inv_fact[1:]).inverse_series_trunc(p-2)
        even = {k for k in range(2, p-2, 2) if series[k] == 0}
        odd = {p-k for k in even}
        spectrum = even | odd
        assert all(d-1 not in spectrum for d in spectrum)
        assert all((pow(2, k, p)-1)*(pow(3, k, p)-1) % p for k in even)
        for d in odd:
            if d-2 in odd:
                obstruction = (3*(pow(2, d-1, p)-1)*(pow(3, d-1, p)-1)-2) % p
                assert obstruction
                close[p] = (d, obstruction)
        count += 1
        irregular_count += bool(even)
    assert (count, irregular_count) == (1227, 497) and set(close) == {491, 587}
    print("second-case spacing and median obstruction", count, irregular_count, close)


def check_auxiliary_traces():
    p, x = 205129, 123941
    ctx = fmpz_mod_poly_ctx(p)
    y = ctx([0, 1])
    inv_fact = [1]*(p-1)
    for n in range(2, p-1):
        inv_fact[n] = inv_fact[n-1]*n % p
    scale = inv_fact[p-3]
    inv = pow(inv_fact[-1], -1, p)
    for n in range(p-2, 0, -1):
        inv_fact[n] = inv
        inv = inv*n % p
    exp = ctx(inv_fact)

    def derivatives(w):
        return (w*exp*(1-w+w*exp).inverse_series_trunc(p-1)).truncate(p-1)

    a, b = derivatives(pow(x+1, -1, p)), derivatives(pow(2, -1, p))
    assert a[p-3] == a[p-2] == 0
    residue_polynomial = ctx([0]+[scale*(p-s-1)*int(a[p-s-1])*int(b[s-1]) % p
                                  for s in range(1, p-1)])
    for m, expected in ((5, 58763), (7, 10475), (11, 99627)):
        divisor = y**m-1
        coeff = [0]*m
        for t in range(1, p):
            coeff[(p-t) % m] += (1 if t % 2 else -1)*pow(t, -2, p)
        cumulant = ctx(coeff)*(1+pow(y, p, divisor)).inverse_mod(divisor)
        quotient = (-x*y*cumulant*((x-y)**2).inverse_mod(divisor)) % divisor
        assert m*int(quotient[0]) % p == int(residue_polynomial(m)) == expected
    print("auxiliary traces at 205129 independently verified for orders 5, 7, 11")


if __name__ == "__main__":
    check_resultants()
    check_harmonic_derivatives()
    check_translations()
    check_irregular_indices()
    check_auxiliary_traces()
    for pair in ((5, 31), (7, 43), (13, 79), (37, 223)):
        check_residues(*pair)
