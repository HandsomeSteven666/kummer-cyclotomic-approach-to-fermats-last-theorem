"""Exact checks on local Fermat triples, cyclotomic comparison signs and integer bounds."""

from fractions import Fraction
from math import gcd, prod

from flint import fmpz_mod_poly_ctx
from sympy import expand, n_order, primerange, symbols

from verify_fermat_joint_jacobi_weights import E2, height, interval_table, missing_weights


def valuation(n, ell, cap):
    n = int(n)
    if not n:
        return cap
    depth = 0
    while depth < cap and n % ell == 0:
        depth += 1
        n //= ell
    return depth


def local_check(p, ell, k):
    precision = k+5
    modulus = ell**precision
    a = 1
    if ell == 2:
        c = 2
        b = -pow(1+c**p, pow(p, -1, modulus//2), modulus)
    else:
        b = 1+ell**k
        target = -1-b**p
        c = next(t for t in range(1, ell) if (t**p-target) % ell == 0)
        for j in range(1, precision):
            digit = ((target-c**p)//ell**j)*pow(p*c**(p-1), -1, ell)
            c += (digit % ell)*ell**j
    assert (a**p+b**p+c**p) % modulus == 0
    delta = (a-b)*(b-c)*(c-a)
    depth = valuation(delta, ell, precision)
    assert 0 < depth < precision
    if ell == 3:
        assert sorted(valuation(t, ell, precision) for t in (a-b, b-c, c-a)) == [1, 1, k]
    ctx = fmpz_mod_poly_ctx(modulus)
    gen = ctx.gen()
    cyclo = sum((gen**j for j in range(p)), ctx(0))
    period = (ell**int(n_order(ell, p))-1)*ell**(precision-1)
    z = [gen**j % cyclo for j in range(p)]

    def power(unit, exponent):
        return unit.pow_mod(exponent % period, cyclo)

    def order(poly):
        return min((valuation(v, ell, precision) for v in poly.coeffs()), default=precision)

    def mul(values):
        result = ctx(1)
        for value in values:
            result = (result*value) % cyclo
        return result

    ds = range(1, p)
    pairs = [(a, b), (b, c), (c, a)]
    numer = mul(u+z[1]*v for u, v in pairs)
    denom = mul(v+z[1]*u for u, v in pairs)
    assert mul((denom, power(denom, -1))) == 1
    assert order(mul((numer, power(denom, -1)))-1) == depth
    count = 0
    for residues in [(1, 1, -2), (0, 1, -1), (1, 0, -1), (1, -1, 0)]:
        wild = int(0 in residues)
        gauss_sign = (-1 if pow(2, (p-1)//2, p) != 1 else 1)**wild
        halves = [[pow(i, -1, p) for i in ds if i+bjac*i % p < p] for bjac in (1, 2)]
        triples = []
        for idx, (u, v) in enumerate(pairs):
            nu = int(residues[(idx+2) % 3] != 0)
            r = residues[(idx+1) % 3]*pow(-residues[(idx+2) % 3], -1, p) % p if nu else 0
            alpha = {j: mul((u+v*z[j], power(1-z[j], nu-1))) for j in ds}
            triples.append({d: mul([z[(-r*sum(halves[1])*d) % p]]+
                                  [alpha[j*d % p] for j in halves[1]]) for d in ds})
            if idx == 0:
                norm = mul(alpha.values())
                single = {d: mul([z[(-r*sum(halves[0])*d) % p]]+
                                 [alpha[j*d % p] for j in halves[0]]) for d in ds}
                sign = -1 if not nu and pow(-3, (p-1)//2, p) != 1 else 1
                for d in ds:
                    val = mul((power(single[d], 3), power(single[3*d % p], -1), power(norm, -1)))
                    assert order(val-sign) >= valuation(a-b, ell, precision)
                    count += 1
        joint = {d: mul(triple[d] for triple in triples) for d in ds}
        for d in ds:
            assert order(mul((joint[2*d % p], power(joint[d], -1)))-gauss_sign) >= depth
            count += 1
    return count


def exceeds(base, exponent, rhs):
    return exponent > 0 and base**exponent.numerator > rhs**exponent.denominator


def log_unit(u, p, digits):
    modulus = p**digits
    b = pow(u, p-1, modulus)-1
    total = 0
    for j in range(1, 2*digits+1):
        den = p**valuation(j, p, digits)
        term = (b**j//den)*pow(j//den, -1, modulus)
        total += term if j % 2 else -term
    return total*pow(p-1, -1, modulus) % modulus


def check_local_logs():
    count = 0
    for p in (5, 7, 11, 13):
        for h in (3, 4, 5):
            digits = p*h-1
            modulus = p**digits
            for seed in (1, 2, 3):
                u = pow(seed, p**digits, modulus)+p**4*seed
                w = (seed+1)*p**h
                s = -w**p//p*pow(u, 1-p, p*modulus)
                v = s-u
                assert (u**p+v**p+w**p) % (p*p*modulus) == 0
                t = w*pow(u, -1, modulus)
                rhs = -2*sum(pow(t, i, modulus)*pow(i, -1, modulus) for i in range(1, p, 2))
                logs = [log_unit(D-w, p, digits) for D in (u, v)]
                assert (logs[0]-logs[1]-rhs) % modulus == 0
                assert valuation(logs[0]-logs[1], p, digits) == h
                if h == 3:
                    assert all((value+w*pow(D, -1, p**4)) % p**4 == 0 for value, D in zip(logs, (u, v)))
                count += 1
    return count


def check_bounds():
    irregular = 0
    fallback = []
    examples = {}
    small_bases = {2: [], 3: []}
    real_split = []
    for p in primerange(37, 10000):
        e = p-1
        m = e//2
        m1 = 2*((p-1)//3-p//6)
        m2 = 2*((p-1)//4-p//6)
        delta = Fraction(m2, 2*e)
        tau = (1+Fraction(m1, e))/2+3*delta
        if p < 200:
            assert pow(2, e, p*p) != 1 and exceeds(5, e*(1-tau), 4)
        else:
            assert e*(1-tau) >= Fraction(p-54, 12)
        absent = missing_weights(p)
        if not absent:
            continue
        irregular += 1
        for base, cases in small_bases.items():
            if pow(base, e, p*p) == 1:
                cases.append(p)
        if p < 200:
            assert (3*p-2)*(1-Fraction(1, p)-tau) > 2
        b0 = next(i for i in range(1, p) if 5**(2*i) >= 4*p)
        r = int(m*(1-3*delta))-b0
        term = ball = 1
        for j in range(r):
            term = term*2*(m-j)*(r-j)//(j+1)**2
            ball += term
        bad = {t for t in range(1, p-1, 2) if t in absent or pow(2, t-1, p) == 1
               or pow(3, t-1, p) == 1 or pow(2, t+1, p) == 1
               or (pow(3, t, p)-1-pow(2, t, p)) % p == 0}
        if ball <= p**len(bad):
            fallback.append(p)
        extra = {t for t in range(1, p-1, 2) if gcd((t-1)//2, m) != 1}
        if ball > p**len(bad | extra):
            real_split.append(p)
        if p in (37, 157, 683, 8101, 8317):
            lo, hi = len(bad), m
            while hi-lo > 1:
                mid = (lo+hi)//2
                if p**mid >= ball:
                    hi = mid
                else:
                    lo = mid
            examples[p] = hi-len(bad)
        if p == 257:
            d = height(p, interval_table(E2, 48))+3*delta
            assert exceeds(5, e*(1-d), 4*p) and [n_order(b, p) for b in (2, 3)] == [16, 256]
    assert irregular == 497 and fallback == [257]
    assert small_bases == {2: [3511], 3: []} and pow(2, 3510, 3511**3) != 1
    assert examples == {37: 3, 157: 14, 683: 6, 8101: 509, 8317: 629}
    assert len(real_split) == 91 and {59, 131, 683, 1091, 9923} <= set(real_split)
    # Lower all p >= 200 to the linear exponent (p-54)/12 - 1.
    assert exceeds(5, Fraction(200-54, 12)-1, 8*200**2)
    assert 5*200**24 > 201**24
    return irregular, examples, len(real_split)


if __name__ == "__main__":
    a, b, c, z = symbols("a b c z")
    pairs = ((a, b), (b, c), (c, a))
    assert expand(prod(u+z*v for u, v in pairs)-prod(v+z*u for u, v in pairs)
                  -z*(z-1)*(a-b)*(b-c)*(c-a)) == 0
    tests = [(5, 2, 2), (7, 2, 2), (5, 3, 3), (7, 3, 2), (11, 3, 4),
             (13, 3, 2), (5, 7, 3), (7, 5, 3), (5, 151, 2), (7, 631, 2)]
    count = sum(local_check(*case) for case in tests)
    logs = check_local_logs()
    total, examples, split = check_bounds()
    print(f"{len(tests)} local Fermat triples, {count} conjugate and sign checks, {logs} p-adic log tests; "
          f"{total} irregular primes below 10000, fallback 257; weight bounds {examples}; "
          f"{split} yield real splitting with all four weight filters")
