"""Check the local radical computation, finite residue examples, and Bernoulli interpolation."""
from math import comb, gcd

from flint import fmpz_mod_poly_ctx, nmod_poly
from sympy import Rational, bernoulli, isprime, kronecker_symbol, primerange, primitive_root


def truncate_eval(coefficients, x, length):
    value = nmod_poly([], x.modulus())
    for c in reversed(coefficients):
        value = (value*x + c).truncate(length)
    return value


def difference_value(p, k, beta, xi, length):
    """Evaluate (sigma-1)^k [1-beta] multiplicatively, without logarithms."""
    value = nmod_poly([1], p)
    for j in range(k+1):
        factor = 1-beta*xi.pow_trunc(j, length)
        exponent = (-1)**(k-j)*comb(k, j)
        if exponent < 0:
            factor = factor.inverse_series_trunc(length)
        value = (value*factor.pow_trunc(abs(exponent), length)).truncate(length)
    return value


def local_checks():
    checks = 0
    ordered_bell = [1]
    for n in range(1, 12):
        ordered_bell.append(sum(comb(n, j)*ordered_bell[j] for j in range(n)))
    coefficients = {k: 2*(-1)**(k+1)*ordered_bell[k-1] for k in range(2, 13)}
    for k in range(2, 11):
        det = (k+1)*coefficients[k+1]**2-k*coefficients[k]*coefficients[k+2]
        assert det % 8 == 4
    for p in (*primerange(5, 160), 1093, 3511):
        q = (pow(2, p-1, p*p)-1)//p
        t = nmod_poly([0, 1], p)
        if q == 0:
            value = difference_value(p, 2, nmod_poly([2], p), 1+t, 3)
            assert int(value[2]) == -2 % p
            checks += 1
            continue
        last = min(9, p-2) if p <= 43 else 3
        length = (last+1)*p
        c = [-2*q] + [-(comb(p, i)//p) * 2**(p-i) for i in range(1, min(last+2, p))]
        s = [comb(p, i+1)//p for i in range(min(last+2, p-1))]
        gamma = nmod_poly([], p)
        for _ in range(last+4):
            pi = (t*gamma).truncate(length)
            numerator = truncate_eval(c, gamma, length)
            denominator = truncate_eval(s, pi, length)
            gamma = (-t**(p-1)*numerator*denominator.inverse_series_trunc(length)).truncate(length)
        pi = (t*gamma).truncate(length)
        assert (gamma*truncate_eval(s, pi, length)
                + t**(p-1)*truncate_eval(c, gamma, length)).truncate(length) == 0
        detected = []
        for k in range(2, last+1):
            value_at_two, deriv = coefficients[k], coefficients[k+1]//2
            end = (k+1)*p
            value = difference_value(p, k, 2+gamma, 1+pi, end)
            lead = (-c[0])**k
            marker = (-c[0])**(k+1)*(deriv + k*c[1]*value_at_two*pow(c[0], -1, p))
            expected = 1 + (lead*value_at_two % p)*t**(k*p) + (marker % p)*t**(end-1)
            assert value == expected, (p, k)
            detected.append(marker % p != 0)
            checks += 1
        assert any(detected)
        if p == 53:
            assert detected == [False, True]
    print(f'{checks} multiplicative local expansions checked')


def check_split_examples():
    for ell, z, b, expected in ((178501, 915, 17513, [2]), (185951, 72285, 29588, [0, 1, 2, 3, 4])):
        p = 5
        assert isprime(ell) and (ell-1) % (p*p) == 0
        e = (ell-1)//p
        assert pow(b, p, ell) == 2 and pow(p, e, ell) == 1
        assert z != 1 and pow(z, p, ell) == 1
        roots = [pow(z, j, ell) for j in range(p)]
        assert all(pow(1+v, e, ell) == 1 for v in roots[1:])
        hits = [j for j, v in enumerate(roots) if pow(1-b*v, e, ell) == 1]
        assert hits == expected
        print(f'fully split base, p=5, ell={ell}: hits {hits}')


def residue_example(p, limit):
    for ell in primerange(3, limit):
        if (ell-1) % (p*p) or any(pow(a, (ell-1)//p, ell) != 1 for a in (2, p)):
            continue
        xi = pow(int(primitive_root(ell)), (ell-1)//p, ell)
        beta = next(b for b in range(1, ell) if pow(b, p, ell) == 2)
        roots = [pow(xi, i, ell) for i in range(p)]
        powers = {pow(b, p, ell) for b in range(1, ell)}
        allowed = 0
        for z in roots[1:]:
            denominator = pow(1+z, -1, ell)
            for v in roots:
                b = beta*v % ell
                if ((z-b)*denominator % ell in powers
                        and p*(1-b)*denominator % ell in powers):
                    allowed += 1
        if not allowed:
            return ell, xi, beta
    raise AssertionError((p, limit))


def mod_rational(a, modulus):
    x = Rational(a)
    return int(x.p)*pow(int(x.q), -1, modulus) % modulus


def bernoulli_checks():
    checked = 0
    for f in (5, 8, 12, 13, 17, 21, 24, 28):
        chi = [int(kronecker_symbol(f, a)) for a in range(f)]
        for p in (5, 7, 11, 13, 17, 19, 23, 31):
            if gcd(p, f) != 1:
                continue
            r = 3
            modulus = p**r
            big = p*modulus
            total = sum(a*chi[a % f]*pow(pow(a % p, modulus, big), -1, big)
                        for a in range(1, f*p) if gcd(a, f*p) == 1) % big
            assert total % p == 0
            target = total//p*pow(f, -1, modulus) % modulus
            values = []
            for j in range(1, r+1):
                k = j*(p-1)
                b = f**(k-1)*sum(chi[a % f]*bernoulli(k, Rational(a, f)) for a in range(1, f+1))
                values.append(mod_rational(b*(1-chi[p % f]*p**(k-1))/k, modulus))
            second = (3*values[0]-2*values[1]) % (p*p)
            assert target % (p*p) == second
            x = Rational(1, p-1)
            third = (values[0] + (x-1)*(values[1]-values[0])
                     + (x-1)*(x-2)/2*(values[2]-2*values[1]+values[0]))
            assert target == mod_rational(third, modulus)
            if (f, p) in ((8, 13), (8, 31), (24, 7)):
                print(f'f={f}, p={p}: B*={second}, ordinary B residues '
                      f'{(p-1)*values[0] % (p*p)}, {2*(p-1)*values[1] % (p*p)}')
            checked += 1
    print(f'{checked} character-prime pairs checked through three digits')


def irregular_examples():
    p = 37
    for ell, z, b, expected in ((11471, 1305, 43, [(31, 14)]), (13099, 3584, 142, [])):
        assert isprime(ell) and (ell-1) % (p*p) != 0
        assert z != 1 and pow(z, p, ell) == 1 and pow(b, p, ell) == 2
        exponent = (ell-1)//p
        assert pow(p, exponent, ell) != 1
        roots = [pow(z, i, ell) for i in range(p)]
        pairs = []
        for i in range(1, p):
            den = pow(1+roots[i], -1, ell)
            for j in range(p):
                beta = b*roots[j] % ell
                if (pow((roots[i]-beta)*den, exponent, ell) == 1
                        and pow(p*(1-beta)*den, exponent, ell) == 1):
                    pairs.append((i, j))
        assert pairs == expected
        print(f'p=37, ell={ell}, admissible labelled pairs {pairs}')


def ray_checks():
    """Project a high power in the cyclotomic quotient, then compare with the series."""
    checks = 0
    for p in (5, 7, 11, 13, 17, 19):
        for h in (3, 4):
            precision = 2*h
            modulus = p**precision
            log_modulus = p*modulus
            power = p**(precision+1)
            large = power*log_modulus
            ring = fmpz_mod_poly_ctx(large)
            phi = ring([1]*p)
            for a, c in ((1, p**h), (2, -3*p**h)):
                values = []
                for coordinate in (a, -a+p**(p*h-1)):
                    z = c*pow(coordinate, -1, large) % large
                    projected = 0
                    for d in range(1, p):
                        unit = 1 - ring([0]*(p-d)+[z])
                        constant = (int(unit.pow_mod(power, phi)[0])-1) % large
                        assert constant % power == 0
                        omega_inv = pow(pow(d, log_modulus, log_modulus), -1, log_modulus)
                        projected += omega_inv*(constant//power)
                    assert projected % p == 0
                    value = projected//p % modulus
                    series = sum(pow(n, log_modulus, log_modulus)*pow(n, -1, log_modulus)
                                 *pow(z, n, log_modulus) for n in range(1, precision+2) if n % p)
                    assert (series % log_modulus)//p == value
                    values.append(value)
                z = c*pow(a, -1, large) % large
                w2 = pow(2, log_modulus, log_modulus)
                assert (values[0]-values[1]-2*(z//p)) % p**h == 0
                assert (sum(values)-w2*(z*z//p)) % modulus == 0
                checks += 2
    print(f'{checks} projected cyclotomic logarithms checked')


if __name__ == '__main__':
    local_checks()
    check_split_examples()
    irregular_examples()
    for exponent, bound in ((5, 100000), (7, 100000)):
        print(f'p={exponent}: excluded residue example {residue_example(exponent, bound)}')
    bernoulli_checks()
    ray_checks()
