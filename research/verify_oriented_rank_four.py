"""Triple-phase resultant sieve and checks of the three local directions."""

import argparse
from math import gcd, prod

from flint import fmpz, fmpz_poly
from sympy import factorint, primerange

from verify_oriented_log_determinant import conjugate, fermat_value
from verify_oriented_trace_ray import lambda_valuation, valuation
from verify_second_case_side_sum_denominator import principal_root


def poly_power(base, n, phi):
    result = fmpz_poly([1])
    while n:
        if n & 1:
            result = result*base % phi
        base = base*base % phi
        n //= 2
    return result


def triple_sieve(p):
    X = fmpz_poly([0, 1])
    phi = fmpz_poly([1]*p)
    powers = [X**i for i in range(p)]
    common = set()
    pairs = 0
    for k in range(2, p):
        if k > pow(k, -1, p):
            continue
        v = powers[k]
        f = sum(poly_power(t, p, phi) for t in (2*X*v-X-v, 2-X-v, v-X)) % phi
        norm = abs(int(phi.resultant(f)))
        assert norm
        while norm % p == 0:
            norm //= p
        for j in range(2, p):
            if j == k:
                continue
            eq = powers[j] - powers[(j+1) % p] - X + powers[(k+1) % p]
            divisor = gcd(norm, int(phi.resultant(eq)))
            pairs += 1
            if divisor > 1:
                common.add(divisor)
    possible = set()
    for divisor in common:
        factors = factorint(divisor)
        assert prod(q**n for q, n in factors.items()) == divisor
        assert all(fmpz(q).is_prime() for q in factors)
        possible.update(q for q in factors if q % (p*p) == 1)
    surviving = []
    for q in sorted(possible):
        seed = 2
        while pow(seed, (q-1)//p, q) == 1:
            seed += 1
        root = pow(seed, (q-1)//p, q)
        phases = {pow(root, i, q) for i in range(1, p)}
        for u in phases:
            for v in phases - {u}:
                w = u*(1-v)*pow(1-u, -1, q) % q
                if w in phases - {u, v} and fermat_value(p, u, v, q) == 0:
                    surviving.append((q, u, v, w))
    return pairs, sorted(possible), surviving


def local_test(p, h, unit):
    # Compute the exact first three normalised odd coefficients as rationals
    # modulo a p-power, and evaluate the full odd series independently in K_p.
    e = p-1
    A = p*h-1
    digits = 2*A+6*h+16
    modulus = p**digits
    phi = fmpz_poly([1]*p)
    s = unit*p**h
    x = 1-principal_root(1+pow(s, p, modulus*p**4), p, digits+4)
    assert valuation(x, p) == A
    work = p**(digits+2*A+8)
    def ratio(a, b):
        return a*pow(b, -1, work) % work
    def Z(t):
        return ratio(t, 2-t)
    z = Z(x)
    zeta = [Z(ratio(x+2*s, 1+s)), Z(ratio(x, 1-s)), Z(ratio(x, 1+s))]
    def coefficient(t, k):
        den = k*(p*t-z)
        div = p**valuation(den, p)
        num = (p*pow(t, k, work*div)-pow(z, k, work*div)) % (work*div)
        assert num % div == 0
        return ratio(num//div, den//div)
    c3 = [coefficient(t, 3) for t in zeta]
    c5 = [coefficient(t, 5) for t in zeta]
    assert valuation(c3[1]-c3[2], p) == 2*A+h+1
    assert valuation(c3[0]-c3[2], p) == 2*h
    def next_coefficient(i):
        n, den = c5[i]-c5[2], c3[i]-c3[2]
        div = p**valuation(den, p)
        assert n % div == 0
        return ratio(n//div, den//div)
    slope = next_coefficient(0)-next_coefficient(1)
    assert valuation(slope, p) == 2*h

    # p*d = -2*sum i*xi^i-p in the integral power basis.
    pd = fmpz_poly([-p]+[-2*i for i in range(1, p)]) % phi
    def red(poly):
        return fmpz_poly([int(c) % modulus for c in (poly % phi)])
    # Return p times the normalised vector. The k-th term has integral
    # coefficients since the coefficient of d^k contains p^((k-1)*h-v_p(k)).
    vectors = []
    for t in zeta:
        col = fmpz_poly([])
        power = pd
        for k in range(1, 2*digits+3, 2):
            if (k-1)*(h-1) - k//(p-1) >= digits:
                break
            coeff = coefficient(t, k)
            div = p**(k-1)
            assert coeff % div == 0 and work >= modulus*div
            col = red(col + (coeff//div % modulus)*power)
            power = red(power*pd*pd)
        vectors.append(col)

    def det(l, m, r):
        return red(l[0]*red(m[1]*r[2]-m[2]*r[1])
                   -l[1]*red(m[0]*r[2]-m[2]*r[0])
                   +l[2]*red(m[0]*r[1]-m[1]*r[0]))
    columns = [{i: [red(conjugate(col, k*i, p)) for k in (1, 2, 3)]
                for i in range(1, e//2+1)} for col in vectors]
    count = 0
    for i in columns[1]:
        for j in columns[2]:
            result = det(columns[0][1], columns[1][i], columns[2][j])
            if i == j == 1:
                predicted = (2*A+h+1+2*h+2*h)*e-9
            elif i == j:
                predicted = (2*A+h+1)*e-3
            elif i == 1 or j == 1:
                predicted = 2*h*e-3
            else:
                predicted = 3
            assert lambda_valuation(list(map(int,result)),p) == predicted+3*e
            count += 1
    return count


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--limit", type=int, default=251)
    parser.add_argument("--only-sieve", action="store_true")
    args = parser.parse_args()
    q, p = 5477, 37
    u, v, w = 3203, 2977, 2043
    assert fmpz(q).is_prime() and q % (p*p) == 1
    assert len({u,v,w,1}) == 4 and all(pow(t,p,q) == 1 for t in (u,v,w))
    assert (w*(1-u)-u*(1-v)) % q == 0
    assert fermat_value(p,u,v,q) == 1928
    if not args.only_sieve:
        count = sum(local_test(p,h,unit) for p in (7,11,13,17,37)
                    for h,unit in ((3,1),(4,-2)))
        print("three-column determinants", count, flush=True)
    count = 0
    for p in primerange(7,args.limit+1):
        pairs, candidates, surviving = triple_sieve(p)
        count += pairs
        print(p, pairs, candidates, surviving, flush=True)
        if p <= 251:
            assert not surviving
    print("phase exponent pairs", count)
