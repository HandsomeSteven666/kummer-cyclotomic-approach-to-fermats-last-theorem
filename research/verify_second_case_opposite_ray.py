"""Verify projected ray digits by direct logarithms and by Jacobi sums at split primes."""

from math import gcd

from flint import fmpz_mod_poly_ctx, fmpz_poly
from sympy import factorint, primitive_root

from verify_second_case_side_sum_denominator import principal_root


def verify(p, h, multiplier, integer_pair=None):
    target = 3*h+2
    precision = target+5
    modulus = p**precision
    teich = [pow(j, p**(precision-1), modulus) for j in range(p)]
    chi = [0]+[pow(z, -1, modulus) for z in teich[1:]]
    moment = sum(j*chi[j] for j in range(1,p))
    alpha = pow(-2*moment, -1, modulus)
    one = [1]+[0]*(p-1)

    def multiply(left, right):
        result = [0]*p
        for i, x in enumerate(left):
            for j, y in enumerate(right):
                result[(i+j)%p] += x*y
        return [z % modulus for z in result]

    def projection(vector):
        return sum(a*b for a,b in zip(vector,chi)) % modulus

    def log_projection(increment):
        # Work in the integral augmentation model. Each caller supplies p-divisible
        # coefficients, so terms above 2*precision vanish at the required accuracy.
        assert all(x % p == 0 for x in increment)
        power = one
        result = 0
        for j in range(1, 2*precision+1):
            power = multiply(power, increment)
            part, unit = 1, j
            while unit % p == 0:
                part *= p
                unit //= p
            gain = projection(power)
            assert gain % part == 0
            result += (-1)**(j-1)*(gain//part)*pow(unit, -1, modulus)
        return result % (p**target)

    if integer_pair is None:
        c = multiplier*p**h
        # A true local Fermat family; b, m, v are obtained independently by lifting.
        b = -principal_root(1+pow(c,p,modulus*p**2), p, precision+2)
        m = principal_root(1+c, p, precision+1)
        v = -principal_root((-b-c) % (modulus*p), p, precision+1)
    else:
        m,v = integer_pair
    t = (m+v)*pow(v, -1, modulus) % modulus
    u = (m+v)*pow(v-m, -1, modulus) % modulus
    assert gcd(u, modulus) == p**(h-1)
    first = alpha*log_projection([(t//p)*i for i in range(p)])
    half = pow(2,-1,modulus)
    second = alpha*log_projection([-t*half*(-1)**i for i in range(p)])
    correction = 2*chi[2]-1
    assert (p*first+u) % p**(3*(h-1)) == 0
    assert (6*(second-correction*first)-u**3) % p**(3*(h-1)+1) == 0
    if integer_pair is not None:
        return first, second, alpha, chi, teich

    def side_log(denominator):
        d = c*pow(denominator, -1, modulus) % modulus
        return log_projection([-d,d]+[0]*(p-2))

    raw = side_log(1+c)-side_log(b+c)
    assert raw % p == 0
    mixed = half*(raw//p)-p*first+p*teich[2]*pow(6,-1,modulus)*(second-correction*first)
    assert (3*mixed-p*p*(1-chi[3])*u**3) % p**(3*(h-1)+3) == 0
    assert gcd(mixed, modulus) == p**(3*h-1)


def jacobi_counts(p, prime, z):
    generator = int(primitive_root(prime))
    powers = {pow(z, j, prime): j for j in range(p)}
    root_log = powers[pow(generator, (prime-1)//p, prime)]
    logs = [0]*prime
    residue = 1
    for i in range(prime-1):
        logs[residue] = i*root_log % p
        residue = residue*generator % prime
    counts = [0]*p
    for x in range(2, prime):
        counts[(logs[x]+logs[(1-x) % prime]) % p] += 1
    return counts


def conjugate(poly, index, p):
    coefficients = [0]*p
    for i, coefficient in enumerate(poly.coeffs()):
        coefficients[i*index % p] += int(coefficient)
    return fmpz_poly(coefficients) % fmpz_poly.cyclotomic(p)


def check_exact_product(p, m, v, sign, normalized):
    cyclotomic = fmpz_poly.cyclotomic(p)
    if sign == -1:
        inverse_lambda_times_p = fmpz_poly([-i for i in range(p)])
        generator = -v + ((m+v)//p)*inverse_lambda_times_p
    else:
        inverse_plus_times_two = fmpz_poly([(-1)**i for i in range(p)])
        numerator = ((m+v)*inverse_plus_times_two) % cyclotomic
        assert all(int(x) % 2 == 0 for x in numerator.coeffs())
        generator = -v + fmpz_poly([int(x)//2 for x in numerator.coeffs()])
    image = fmpz_poly([1])
    for i in range(1, (p+1)//2):
        image = image*conjugate(generator, pow(i,-1,p), p) % cyclotomic
    sign_factor = 1 if pow(-v,(p-1)//2,p) == 1 else -1
    assert normalized == sign_factor*image
    if sign == -1:
        rational_part = (-v)**((p-1)//2)
        zeta = fmpz_poly([0,1])
        numerator = (1-zeta)*(image-rational_part)*v*8 - (m+v)*rational_part
        norm = abs(int(cyclotomic.resultant(numerator)))
        total = m+v
        depth = 0
        while total % p == 0:
            total //= p
            depth += 1
        assert norm % p**((p-1)*depth+1) == 0


def check_jacobi():
    # A coprime integer pair with the right p-depth, independent of a Fermat solution.
    p, h, m, v = 5, 3, 24, 1
    first, second, alpha, chi, teich = verify(p,h,1,(m,v))
    levels = 7
    modulus = p**levels
    upper = p**(levels+3)
    e = p-1
    cyclic_modulus = [1]*p
    ring = fmpz_mod_poly_ctx(upper)
    cyclotomic = ring(cyclic_modulus)
    exact_modulus = fmpz_poly.cyclotomic(p)
    jacobi_multiplier = sum(teich[1:(p+1)//2])
    for sign, predicted in ((-1,first),(1,second)):
        quotient = (m**p-sign*v**p)//(m-sign*v)
        if sign == -1:
            quotient //= p
        result = 0
        normalized = fmpz_poly([1])
        for q, weight in factorint(quotient).items():
            z = sign*m*pow(v,-1,q) % q
            counts = jacobi_counts(p, q, z)
            normalized = normalized*(-fmpz_poly(counts))**weight % exact_modulus
            # Raising to p(p-1) removes residue-field and first-layer torsion.
            increment = ring(counts).pow_mod(p*e,cyclotomic)-1
            assert all(int(c)%p==0 for c in increment.coeffs())
            power = ring([1])
            value = 0
            for j in range(1,2*(levels+3)+1):
                power = (power*increment) % cyclotomic
                projected = sum(int(c)*chi[i] for i,c in enumerate(power.coeffs())) % upper
                prime_part, unit = 1,j
                while unit%p==0:
                    unit //= p
                    prime_part *= p
                assert projected % prime_part == 0
                value += (-1)**(j-1)*(projected//prime_part)*pow(unit,-1,upper)
            assert value % p == 0
            result += weight*(value//p)*alpha*pow(e*jacobi_multiplier,-1,modulus)
        assert (result-predicted) % modulus == 0
        check_exact_product(p,m,v,sign,normalized)
    # This pair has negative Legendre sign in (5a); the exact identity only
    # requires v_p(m+v) >= 1. Neither integer pair is a global Fermat input.
    p,m,v = 7,5,2
    assert pow(-v,(p-1)//2,p) == p-1
    cyclotomic = fmpz_poly.cyclotomic(p)
    for sign in (-1,1):
        quotient = (m**p-sign*v**p)//(m-sign*v)
        if sign == -1:
            quotient //= p
        normalized = fmpz_poly([1])
        for prime,weight in factorint(quotient).items():
            z = sign*m*pow(v,-1,prime) % prime
            factor = -fmpz_poly(jacobi_counts(p,prime,z))
            normalized = normalized*factor**weight % cyclotomic
        check_exact_product(p,m,v,sign,normalized)


def check_primitive_detection():
    # Use two independent split primes with different multiplicities. The
    # resultant computes an integer norm without p-adic approximations.
    from sympy import isprime
    for p in (5,7,13,19,31,37,43):
        e = p-1
        cyclotomic = fmpz_poly.cyclotomic(p)
        g = int(primitive_root(p))
        coefficients = {1: 1}
        for divisor in factorint(e):
            phase = pow(g, e//divisor, p)
            shifted = {i*phase % p: -v for i,v in coefficients.items()}
            assert set(shifted).isdisjoint(coefficients)
            coefficients.update(shifted)
        selected = [i for i,value in coefficients.items() if value == 1]
        assert len(selected) == 2**(len(factorint(e))-1)
        primes = [k*p+1 for k in range(1,100) if isprime(k*p+1)][:2]
        assert len(primes) == 2
        jstar = fmpz_poly([1])
        J = 1
        for weight, prime in enumerate(primes, 1):
            z = pow(int(primitive_root(prime)), (prime-1)//p, prime)
            jstar = jstar*fmpz_poly(jacobi_counts(p, prime, z))**weight % cyclotomic
            J *= prime**weight
        x = fmpz_poly([1])
        for i in selected:
            x = x*conjugate(jstar, i, p) % cyclotomic
        difference = x-conjugate(x, p-1, p)
        norm = abs(int(cyclotomic.resultant(difference)))
        assert 0 < norm <= 2**e * J**(len(selected)*e//2)
        depth = 0
        while norm % p == 0:
            norm //= p
            depth += 1
        assert depth >= 2 and gcd(depth,e) == 1


if __name__ == "__main__":
    for p in (5,7,11,13,17,19):
        for h in (3,4,5):
            for multiplier in (1,2,-1):
                if p == 5:
                    # Only the first cubic congruence is asserted at p=5 here.
                    verify(p,h,multiplier,(multiplier*p**(h-1)-1,1))
                else:
                    verify(p,h,multiplier)
    check_jacobi()
    check_primitive_detection()
    print("Verified 54 pairs of opposite ray digits, 45 mixed Fermat digits,"
          " both integer ideal sums modulo 5^7, four exact Jacobi products,"
          " and seven primitive-character norm bounds.")
