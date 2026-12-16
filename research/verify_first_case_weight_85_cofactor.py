"""Exact unit tests in Z/C, where C is the remaining cofactor of F_84."""

from argparse import ArgumentParser
from gc import collect
from math import comb, gcd, prod
from time import monotonic

from flint import ctx, fmpq, fmpz_mod_poly_ctx


C = int("615845482375306048439364647527108935052747532812654984814456515895"
        "938368912130785683069041676660092425822685929886109819986116409")
LIMIT = 1000000
BELL_PRODUCT = int("330690268894640606014715107710074228605700702406414308462944370366"
                   "216102312768772491998601192598395932855871498883044149901961188")
BERNOULLI_PRODUCT = int("604907180384600079110477832876253743351076003879079351614292477727"
                       "018294571432089562369121950330706073841509881663667759991660970")
SLOPE_DENOMINATORS = int("90168268578477196168435748806098858286031757491521029035035913566"
                         "702013454571841388351313966344827981153124396809316771428372170")
SLOPE_DIFFERENCES = int("118902342522504523647864782124367672233167869228941745796123817815"
                        "843432446635182920355097131095143424608938968423820566194241215")
FACTORIAL_RESIDUE = int("125322958962613143866894661232027182808526955398396859119264360825"
                       "061532944557760079940942312776995093270567732476626621842084027")


def ordered_bells(last):
    bells = [1]
    for n in range(1, last+1):
        bells.append(sum(comb(n, j)*value for j, value in enumerate(bells)))
    return bells


def slope(m, bells):
    k = m+1
    return -2*k*bells[m]/((2**k-1)*fmpq.bernoulli(k))


def reduce_fraction(value, modulus):
    return int(value.numer())*pow(int(value.denom()), -1, modulus) % modulus


def second_bell_digit(m, p):
    exponent = m*p-1
    modulus = p*p
    half = pow(2, -1, modulus)
    z = pow(half, p, modulus)
    geometric = pow(1-z, -1, modulus)
    correction = exponent*p*z*geometric**2 % modulus
    acc = 0
    power = 1
    for i in range(1, p):
        power = power*half % modulus
        acc += power*(pow(i, exponent, modulus)*geometric
                      + pow(i, exponent-1, p)*correction)
    return acc*half % modulus


def independent_derivatives(bells):
    checks = 0
    for q in (89, 97, 101, 103, 107, 109, 127, 131, 149, 173, 10709):
        for m in (3, 5, 85):
            vals = []
            for y in (pow(2,-1,q), q-1):
                # J_m(zeta^i)=i^m and the inverse geometric series.
                digit = -2 * sum(pow(i,m,q)*pow(y,i-1,q) for i in range(1,q))
                vals.append(digit*pow(1-pow(y,q,q),-1,q) % q)
            if vals[1]:
                value = -vals[0]*pow(2*vals[1],-1,q) % q
                assert value == reduce_fraction(slope(m, bells), q)
                checks += 1
    assert checks >= 25


def series_certificate():
    small_bells = ordered_bells(128)
    assert slope(3, small_bells) == 208
    assert slope(5, small_bells) == -4328
    assert slope(3, small_bells)-slope(5, small_bells) == 2**3*3**4*7
    independent_derivatives(small_bells)
    for p in (5, 7, 11, 13):
        for m in range(3, min(p-1, 9), 2):
            assert second_bell_digit(m, p) == small_bells[m*p-1] % (p*p)
    assert second_bell_digit(85, 10709) == 72992544 == 6816*10709
    assert C * 3*5**2*7*13*29*43*10709 == small_bells[84]
    # A Fermat witness proves compositeness; no factorization of C is used.
    assert pow(2, C-1, C) != 1
    factorial = 1
    for j in range(1, LIMIT+3):
        factorial = factorial*j % C
    assert gcd(factorial, C) == 1
    inv_factorials = [0] * (LIMIT+3)
    inv_factorials[-1] = pow(factorial, -1, C)
    for j in range(LIMIT+2, 0, -1):
        inv_factorials[j-1] = inv_factorials[j]*j % C
    ring = fmpz_mod_poly_ctx(C)
    reference = reduce_fraction(slope(85, small_bells), C)
    for bell in (True, False):
        if bell:
            denominator = ring([1]+[-v for v in inv_factorials[1:LIMIT+1]])
        else:
            denominator = ring(inv_factorials[1:LIMIT+2])
        coefficients = denominator.inverse_series_trunc(LIMIT+1)
        assert denominator.mul_low(coefficients, LIMIT+1) == ring(1)
        for j in range(len(small_bells)):
            if bell:
                expected = small_bells[j]
            else:
                value = fmpq.bernoulli(j)
                expected = int(value.numer())*pow(int(value.denom()), -1, C)
            assert int(coefficients[j]) == expected*inv_factorials[j] % C
        acc = 1
        for j in (range(LIMIT) if bell else range(2, LIMIT+1, 2)):
            if bell and j == 84:
                assert coefficients[j] == 0
                continue
            acc = acc*int(coefficients[j]) % C
        assert acc == (BELL_PRODUCT if bell else BERNOULLI_PRODUCT)
        assert gcd(acc, C) == 1
        print("Bell" if bell else "Bernoulli", "product", acc, "gcd 1", flush=True)
        if bell:
            odd_bells = [int(coefficients[j]) for j in range(3, LIMIT, 2)]
        else:
            power_two = 16
            denominators = differences = 1
            for j, fj in zip(range(3, LIMIT, 2), odd_bells):
                denominator_j = (power_two-1)*int(coefficients[j+1]) % C
                denominators = denominators * denominator_j % C
                if j != 85:
                    differences = differences*(-2*fj-reference*denominator_j) % C
                else:
                    assert (-2*fj-reference*denominator_j) % C == 0
                power_two = 4*power_two % C
            assert denominators == SLOPE_DENOMINATORS and gcd(denominators,C) == 1
            assert differences == SLOPE_DIFFERENCES and gcd(differences,C) == 1
            print("All 499998 other odd rows give a unit determinant with row 85", flush=True)
        del denominator, coefficients
        collect()


def factorial_by_blocks(power):
    side = 1 << power
    ring = fmpz_mod_poly_ctx(C)

    def offsets(lo, hi):
        if hi-lo == 1:
            return ring([lo, 1])
        mid = (lo+hi)//2
        return offsets(lo, mid) * offsets(mid, hi)

    polynomial = offsets(1, side+1)
    value = 1
    chunk = max(1, side//4)
    for start in range(0, side, chunk):
        points = [i*side for i in range(start, min(side, start+chunk))]
        for block in polynomial.multipoint_evaluate(points):
            value = value * int(block) % C
    return value


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--small-factor-bound", action="store_true")
    options = parser.parse_args()
    ctx.threads = 2
    start = monotonic()
    series_certificate()
    if options.small_factor_bound:
        assert factorial_by_blocks(4) == prod(range(1,257)) % C
        residue = factorial_by_blocks(18)
        assert residue == FACTORIAL_RESIDUE and gcd(residue, C) == 1
        print("Factorial of 2^36 modulo C", residue, "gcd 1", flush=True)
    print("Verified in", round(monotonic()-start, 2), "seconds", flush=True)
