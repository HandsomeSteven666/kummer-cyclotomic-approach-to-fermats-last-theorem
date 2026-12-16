"""Check the odd-prime layers, their signs and the local cross-edge condition."""

from math import comb, gcd
from sympy import Matrix, Poly, Symbol, legendre_symbol, n_order, primerange, resultant


def odd_power_coefficients(degree, even, odd):
    """Coefficients of sqrt(odd), sqrt(even) in (sqrt(odd)+sqrt(even))^degree."""
    k = (degree - 1)//2
    plus = minus = 0
    for r in range(k+1):
        weight = even**r * odd**(k-r)
        plus += comb(degree,2*r) * weight
        minus += comb(degree,2*r+1) * weight
    return plus, minus


def quadratic_power(value, exponent, radicand, q):
    def multiply(left, right):
        a,b = left
        c,d = right
        return (a*c+b*d*radicand) % q, (a*d+b*c) % q
    out = (1,0)
    while exponent:
        if exponent % 2:
            out = multiply(out,value)
        exponent //= 2
        value = multiply(value,value)
    return out


def check_layers(p, depth):
    checked = readings = 0
    primes = [q for q in primerange(3,3000) if q % p in (1,p-1)]
    for even in range(2,15,2):
        for odd in range(1,14,2):
            if gcd(even,odd) != 1 or even*odd*(odd-even) % p == 0:
                continue
            prior_plus = prior_minus = 1
            for j in range(1,depth+1):
                plus,minus = odd_power_coefficients(p**j, even, odd)
                block_plus,block_minus = plus//prior_plus,minus//prior_minus
                assert (block_plus,block_minus) == odd_power_coefficients(
                    p, even*prior_minus**2, odd*prior_plus**2)
                assert (block_plus*block_minus) % 2 == 1 and min(block_plus,block_minus)>1
                if p % 4 == 3:
                    assert block_minus % 4 == (even-odd) % 4
                for sign,block in ((1,block_minus),(-1,block_plus)):
                    for q in primes:
                        if block % q:
                            continue
                        inv = pow(odd-even,-1,q)
                        value = ((odd+even)*inv % q, 2*inv % q)
                        assert quadratic_power(value,p**j,odd*even,q) == (sign % q,0)
                        assert quadratic_power(value,p**(j-1),odd*even,q) != (sign % q,0)
                        frobenius = pow(odd*even,(q-1)//2,q)
                        epsilon = 1 if frobenius == 1 else -1
                        assert (q-epsilon) % (p**j) == 0
                        readings += 1
                prior_plus,prior_minus = plus,minus
                checked += 1
    return checked,readings


def check_shared_prime_filter():
    counts = {1:0,3:0}
    for p in (7,11,19):
        for q in primerange(3,300):
            if q % p not in (1,p-1):
                continue
            for root in range(1,q):
                if pow(root,p,q) != 1:
                    continue
                for b in range(1,q):
                    c = -b*root % q
                    # Removing the even valuation leaves a common unit factor
                    # in both Legendre symbols, so their equality is unchanged.
                    if pow(b,(q-1)//2,q) == pow(c,(q-1)//2,q):
                        assert q % 4 == 1
                        counts[1] += 1
                    else:
                        assert q % 4 == 3
                        counts[3] += 1
    return counts


def check_vandermonde_integer():
    """Index determinant and independent discriminant ratio for conjugate tuples."""
    t = Symbol("t")
    z = Symbol("z")
    checked = 0
    for ell in (3,5,7):
        for p in (11,13,17):
            for x,y in ((1,2),(2,3),(-3,1)):
                # The conjugates of x+y*zeta^i comprise the complete root tuple.
                f = Poly((t-x)**ell-y**ell,t)
                columns = []
                for j in range(ell):
                    rema = Poly(t**(p*j),t).rem(f)
                    columns.append([rema.nth(k) for k in range(ell)])
                quotient = int(Matrix(columns).det())
                power_polynomial = Poly(resultant(f.as_expr(),z-t**p,t),z)
                assert power_polynomial.discriminant() == f.discriminant()*quotient**2
                assert quotient % p == int(legendre_symbol(p,ell)) % p
                checked += 1
    return checked


def check_affine_orders_and_intersection():
    tested = lifts = 0
    for ell in (3,5,7,11):
        for k in range(ell):
            for s in range(1,ell):
                permutation = [(k+s*j) % ell for j in range(ell)]
                image = list(range(ell))
                for order in range(1,ell+1):
                    image = [permutation[i] for i in image]
                    if image == list(range(ell)):
                        break
                assert image == list(range(ell)) and (ell % order == 0 or (ell-1) % order == 0)
                inversions = sum(a>b for i,a in enumerate(permutation) for b in permutation[i+1:])
                assert (-1)**inversions == legendre_symbol(s,ell)
                tested += 1
    for p in primerange(7,200):
        for a in range(1,p):
            f = int(n_order(a,p))
            if f in (1,2,3) and f in (1,2,4,5):
                assert pow(a,p,p**2) in (1,p**2-1)
                lifts += 1
    return tested,lifts


if __name__ == "__main__":
    for p,depth in ((7,3),(11,2),(13,2),(19,2)):
        print(p,depth,check_layers(p,depth))
    print("Cross-edge sign comparisons by q mod 4:",check_shared_prime_filter())
    print("Vandermonde determinant/discriminant and Frobenius:",check_vandermonde_integer())
    print("Affine orders/signs and simultaneous 3-5 lifts:",check_affine_orders_and_intersection())
