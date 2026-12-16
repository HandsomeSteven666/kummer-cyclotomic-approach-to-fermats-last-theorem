"""Check the full conjugate determinants and the common rational primes."""

from math import prod

from flint import fmpz, fmpz_poly
from sympy import factorint

from verify_oriented_trace_ray import lambda_valuation, valuation
from verify_second_case_side_sum_denominator import principal_root


def conjugate(poly, index, p):
    entries = [0]*p
    for degree, value in enumerate(poly):
        entries[degree*index % p] += value
    return fmpz_poly(entries) % fmpz_poly([1]*p)


def determinant_test(p, h, unit):
    e = p-1
    A = p*h-1
    digits = 4*A+h+9
    modulus = p**digits
    phi = fmpz_poly([1]*p)
    s = unit*p**h
    x = 1-principal_root(1+pow(s, p, modulus*p**3), p, digits+3)
    assert valuation(x, p) == A

    def reduce(poly):
        return fmpz_poly([int(v) % modulus for v in (poly % phi)])

    def log_value(t):
        # Independent additive logarithm of 1-t/lambda in the power basis.
        # t is known modulo p^(digits+2); division by p loses one digit.
        step = t//p
        basis = fmpz_poly(list(range(p))) % phi
        basis_power = fmpz_poly([1])
        total = fmpz_poly([])
        k = 1
        gain = valuation(step, p)
        while k*gain - k//(p-1) < digits:
            basis_power = reduce(basis_power*basis)
            exponent = valuation(k, p) if k % p == 0 else 0
            divisor = p**exponent
            factor = pow(step, k, modulus*divisor)//divisor
            inverse = pow(k//p**exponent, -1, modulus)
            total = reduce(total + (-1)**(k-1)*(factor*inverse % modulus)*basis_power)
            k += 1
        return reduce(total-conjugate(total, -1, p))

    base = log_value(x)
    logs = []
    for denominator in (1-s, 1+s):
        t = x*pow(denominator, -1, modulus*p**2) % (modulus*p**2)
        logs.append(reduce(p*log_value(t)-base))
    # The third direction is shallower; extend its log sum to its own precision.
    y = (x+2*s)*pow(1+s, -1, modulus*p**2) % (modulus*p**2)
    third = reduce(p*log_value(y)-base)
    plus, minus = logs
    two_plus = conjugate(plus, 2, p)
    for i in range(1, p):
        det = reduce(plus*conjugate(minus, 2*i, p)-two_plus*conjugate(minus, i, p))
        expected = 4*(e*A-1)+e*(h+1) if i in (1, p-1) else 2*e*A
        assert lambda_valuation(list(map(int, det)), p) == expected < e*digits
        for shifted in logs:
            mixed = reduce(third*conjugate(shifted, 2*i, p)
                           -conjugate(third, 2, p)*conjugate(shifted, i, p))
            expected = e*(1+3*h+A)-4 if i in (1, p-1) else e*(1+h+A)
            assert lambda_valuation(list(map(int, mixed)), p) == expected < e*digits


def fermat_value(p, u, v, modulus):
    return (pow(2*u*v-u-v, p, modulus) + pow(2-u-v, p, modulus)
            + pow(v-u, p, modulus)) % modulus


def shared_primes(p, indices):
    X = fmpz_poly([0, 1])
    phi = fmpz_poly([1]*p)
    best = {1: {}, p: {}}
    for k in indices:
        V = X**k
        form = ((2*X*V-X-V)**p+(2-X-V)**p+(V-X)**p) % phi
        norm = abs(int(phi.resultant(form)))
        if p == 37:
            assert k == p-1 and valuation(norm, p) == p
            rest = norm//p**p
            assert len(str(rest)) == 342
            factors = {p: p, rest: 1}
        else:
            factors = factorint(norm, limit=100000)
        assert prod(q**a for q, a in factors.items()) == norm
        for q, power in factors.items():
            assert fmpz(q).is_prime()
            if q % p != 1:
                continue
            seed = 2
            while pow(seed, (q-1)//p, q) == 1:
                seed += 1
            root = pow(seed, (q-1)//p, q)
            # Lift the roots modulo one power beyond the norm exponent.
            modulus = q**(power+1)
            root = pow(root, q**power, modulus)
            assert pow(root, p, modulus) == 1
            for i in range(1, p):
                u = pow(root, i, modulus)
                v = pow(u, k, modulus)
                value = fermat_value(p, u, v, modulus)
                if value % q:
                    continue
                assert value
                depth = valuation(value, q)
                ratio = u*(1-v)*pow(1-u, -1, q)
                if pow(ratio, (q-1)//p, q) != 1:
                    continue
                for kappa, accepted in best.items():
                    if pow(kappa*(1-v), (q-1)//p, q) == 1:
                        accepted[q] = max(accepted.get(q, 0), depth)
                        # One fixed coordinate, three precisions beyond contact.
                        a, b, c = 2*u*v-u-v, 2-u-v, v-u
                        du = p*((2*v-1)*pow(a, p-1, q)-pow(b, p-1, q)-pow(c, p-1, q))
                        dv = p*((2*u-1)*pow(a, p-1, q)-pow(b, p-1, q)+pow(c, p-1, q))
                        assert du % q or dv % q
                        target = q**(depth+3)
                        U = pow(u, q**(depth+2), target)
                        V0 = pow(v, q**(depth+2), target)
                        good_u, good_v = U, V0
                        if du % q:
                            good_v += q**(depth+1)
                        else:
                            good_u += q**(depth+1)
                        for n in range(depth, depth+3):
                            error = fermat_value(p, good_u, good_v, q**(n+1))
                            if du % q:
                                good_u -= error*pow(du, -1, q)
                            else:
                                good_v -= error*pow(dv, -1, q)
                        assert fermat_value(p, good_u, good_v, target) == 0
                        assert sorted((valuation(good_u-U, q), valuation(good_v-V0, q))) == [depth, depth+1]
    return best


if __name__ == "__main__":
    tests = 0
    for p in (5, 7, 11, 13, 17, 19, 37):
        for h in (3, 4, 5):
            for unit in (1, -2, 3):
                determinant_test(p, h, unit)
                tests += 3*(p-1)
    print("conjugate determinants", tests)
    for p in (5, 7, 11):
        certificate = shared_primes(p, range(2, p))
        expected = {480866809837: 1} if p == 7 else {}
        assert certificate == {1: expected, p: expected}
        print(p, certificate)
    certificate = shared_primes(37, [36])
    assert certificate[1] == {} and list(certificate[37].values()) == [1]
    print("37, inverse phase, second-case prime", next(iter(certificate[37])))
