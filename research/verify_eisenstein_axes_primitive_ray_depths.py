"""Verify the local valuations and ray lattice on p-adic Fermat triples."""

from math import gcd

from sympy import isprime

from verify_anticyclotomic_endpoint import conjugate, multiply, norm, power


def quotient(x, y, modulus):
    inverse = multiply(conjugate(y), (pow(norm(y), -1, modulus), 0), modulus)
    return multiply(x, inverse, modulus)


def anti_power(x, p, modulus):
    m = p-1 if p % 3 == 1 else p+1
    return power(quotient(x, conjugate(x), modulus), m, modulus)


def valuation(x, p):
    if not x:
        raise ValueError("insufficient p-adic precision")
    result = 0
    while x % p == 0:
        x //= p
        result += 1
    return result


def depth(x, p, modulus):
    a, b = anti_power(x, p, modulus)
    return valuation(gcd(a-1, b), p)


def initial_ray_pair(x, p, h, modulus):
    # These inputs have logarithms of depth at least h. Powers eliminate
    # the Teichmüller factors before reading the two leading coefficients.
    m = p-1 if p % 3 == 1 else p+1
    denominator = p**h
    positive = (pow(norm(x), p-1, modulus)-1) % modulus
    assert positive % denominator == 0
    a, b = anti_power(x, p, modulus)
    assert (a-1) % denominator == b % denominator == 0
    negative = (a-1)//denominator
    assert b//denominator % p == 2*negative % p
    return (positive//denominator * pow(p-1, -1, p) % p,
            negative * pow(m, -1, p) % p)


def check_model(p, h, a, unit):
    modulus = p**(p*h+3)
    c = p**h*unit
    # b=-a(1+(c/a)^p)^(1/p). Its quadratic term vanishes at this precision.
    b = (-a - (c**p//p)*pow(a, 1-p, modulus)) % modulus
    assert (pow(a,p,modulus)+pow(b,p,modulus)+pow(c,p,modulus)) % modulus == 0
    beta_plus, beta_minus, beta_centre = (a, -c), (b+c, c), (b, -a)
    rho_p = power((0, 1), p, modulus)
    ca, cb = multiply(rho_p, (c**p, 0), modulus)
    alpha = ((pow(a,p,modulus)-ca) % modulus, -cb % modulus)
    assert depth(alpha, p, modulus) == p*h
    for beta, expected in ((beta_plus,h), (beta_minus,h), (beta_centre,p*h-1)):
        assert depth(beta, p, modulus) == expected
        assert depth(quotient(alpha, beta, modulus), p, modulus) == expected
    assert depth(quotient(beta_plus,beta_minus,modulus), p, modulus) == 2*h
    first = initial_ray_pair(quotient(beta_plus,beta_centre,modulus),p,h,modulus)
    second = initial_ray_pair(quotient(beta_minus,beta_centre,modulus),p,h,modulus)
    initial = unit * pow(a,-1,p) % p
    assert first == (initial, -initial % p)
    assert second == (-initial % p, -initial % p)
    return first, second


def principal_root(value, p, k, precision):
    """Lift the unique root with residue one, using one p-adic digit per step."""
    exponent = p**k
    root = (1, 0)
    for digit in range(1, precision):
        test_modulus = p**(digit+k+1)
        test = power(root, exponent, test_modulus)
        correction = []
        for source, target, previous in zip(test, value, root):
            error = (target-source) % test_modulus
            assert error % (p**(digit+k)) == 0
            correction.append(previous + (error//p**(digit+k))*p**digit)
        root = tuple(correction)
    assert power(root, exponent, p**(precision+k)) == tuple(
        value_i % p**(precision+k) for value_i in value)
    return root


def check_root_strata(p, h, e):
    # Normalize the local common factor a/gamma to one. Here u=p^h
    # and s=(a+b)/a vanishes at the working precision.
    precision = h+3
    modulus = p**precision
    u = p**h
    unit_parts = [(1,-u), (1,0), (1-u,-u)]
    assert p*h-1 >= precision+e
    all_sums = []
    for k in range(e+1):
        alpha = (0,1) if pow(p,k,3) == 1 else (-1,-1)
        roots = [multiply(factor, principal_root(value,p,k,precision),modulus)
                 for factor, value in zip((alpha,power(alpha,2,modulus),(1,0)),unit_parts)]
        sums = [tuple((a+b)%modulus for a,b in zip(roots[i-1],roots[i-2]))
                for i in range(3)]
        all_sums.append(sums)
    for j in range(e+1):
        factors = all_sums[e] if j == 0 else [
            quotient(x,y,modulus) for x,y in zip(all_sums[e-j],all_sums[e-j+1])]
        depth_j = h-e+max(j-1,0)
        columns = [initial_ray_pair(quotient(factors[i],factors[1],modulus),
                                    p,depth_j,modulus) for i in (0,2)]
        (c1,a1),(c2,a2) = columns
        assert c1*c2*(c1-c2) % p
        assert (c1*a2-c2*a1) % p
    return e+1


def check_general_trace_directions(p, e):
    # Test every first nonzero direction of z in O_F/p, including zero
    # divisors at split primes, in the common two-case trace calculation.
    w = 2*e+2
    precision = w+3
    modulus = p**precision
    checked = 0
    for direction in [(1,i) for i in range(p)]+[(0,1)]:
        a,b = (p**w*i for i in direction)
        # If z=a+b*rho, rho*z=-b+(a-b)*rho.
        units = ((1-a,-b),(1-b,a-b))
        sums = []
        for k in (e-1,e):
            alpha = (0,1) if pow(p,k,3) == 1 else (-1,-1)
            y = multiply(power(alpha,2,modulus),principal_root(units[0],p,k,precision),modulus)
            z = multiply(alpha,principal_root(units[1],p,k,precision),modulus)
            sums.append([((y[0]+z[0])%modulus,(y[1]+z[1])%modulus),
                         ((1+z[0])%modulus,z[1]),((1+y[0])%modulus,y[1])])
        factors = [quotient(x,y,modulus) for x,y in zip(*sums)]
        traces = [initial_ray_pair(quotient(x,factors[0],modulus),p,w-e,modulus)[0]
                  for x in factors[1:]]
        assert any(traces)
        checked += 1
    return checked


def check_two_place_example():
    p, q = 5, 11311801
    rho, zeta = 2996562, 2419141
    a0, b0 = 10261642, 8315238
    xbar, zbar = 5217984, 6297687
    assert isprime(q) and (q-1) % 25 == 0 and (q-1) % 125
    assert (rho*rho+rho+1) % q == 0 and zeta != 1 and pow(zeta,5,q) == 1
    assert a0 == rho*zeta*zeta % q and b0 == rho*rho % q

    def is_fifth(t):
        return pow(t % q,(q-1)//5,q) == 1

    for eta in (rho,b0):
        assert all(is_fifth(1+eta*pow(zeta,i,q)) for i in range(p))
    assert all(is_fifth(t) for t in (a0+1,b0+1,5*(a0+b0)))
    assert all(is_fifth(t) for t in (1,-zeta,1-zeta,xbar+1,zbar+1,xbar+zbar))
    denominator = (b0-b0*a0) % q
    assert pow(xbar,5,q)*denominator % q == b0*(a0-b0) % q
    assert pow(zbar,5,q)*denominator % q == -(b0-rho) % q
    pi = (-2499,1325)
    assert norm(pi) == q and (pi[0]+pi[1]*rho) % q == 0
    assert anti_power(pi,p,125) == (76,25)

    # Lift the marked root and the rational Fermat coordinates independently.
    precision = q**7
    rho_lift = rho
    a = a0
    for _ in range(3):
        rho_lift = (rho_lift-(rho_lift**2+rho_lift+1)
                    *pow(2*rho_lift+1,-1,precision)) % precision
    slope = rho_lift*q**5*pow(1+q**5,-1,precision) % precision
    def other_coordinate(a):
        return (rho_lift*rho_lift*pow(1+q**5,-1,precision)+slope*a) % precision
    for _ in range(3):
        b = other_coordinate(a)
        residual = (a**5+b**5+1) % precision
        derivative = 5*(a**4+slope*b**4)
        a = (a-residual*pow(derivative,-1,precision)) % precision
    b = other_coordinate(a)
    assert (a**5+b**5+1) % precision == 0
    assert (b-rho_lift**2+q**5*(b-rho_lift*a)) % precision == 0
    V = (a**10+a**5*b**5+b**10) % precision
    assert valuation(V,q) == 5
    return q


if __name__ == "__main__":
    checked = 0
    for p in (5, 7, 11, 13, 17, 19):
        for h in (2, 3, 4, 5):
            for a, unit in ((1,1), (2,-1), (-3,2)):
                columns = check_model(p,h,a,unit)
                checked += 1
                if (p,h,a,unit) == (7,3,2,-1):
                    print(f"p=7,h=3,a=2,c=-343: reduced columns {columns}")
    print(f"local triples checked = {checked}")
    strata = 0
    for p in (5,7,11,13,17,19):
        for e in range(5):
            for h in (e+2,e+4):
                strata += check_root_strata(p,h,e)
    print(f"local root strata checked = {strata}")
    general_traces = sum(check_general_trace_directions(p,e)
                         for p in (11,13,17,19,31) for e in (1,2,3))
    print(f"general semilocal trace directions checked = {general_traces}")
    print(f"two-place example with original valuation 5: q = {check_two_place_example()}")
