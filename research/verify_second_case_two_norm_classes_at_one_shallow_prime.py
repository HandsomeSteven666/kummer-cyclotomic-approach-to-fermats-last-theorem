"""Exact tests of the rational rank criterion at q = kp+1."""

from math import isqrt
from sympy import Poly, Symbol, factorint, isprime, primitive_root, totient


def prime_trial(number):
    return number >= 2 and all(number % d for d in range(2, isqrt(number) + 1))


def fractions(k):
    constants = [(3, 1), (7, 3), (21, 1)]
    if k % 3 == 0:
        constants.extend([(2, 1), (2, 3), (7, 2), (21, 2)])
    return constants


def normalize(values, index, q):
    return [v * (pow(3, -1, q) if i == index else 1) % q
            for i, v in enumerate(values)]


def check_local(k, p):
    q = k * p + 1
    assert prime_trial(q) and prime_trial(p) and k % p
    generator = pow(int(primitive_root(q)), p, q)
    subgroup = {pow(generator, j, q) for j in range(k)}
    assert len(subgroup) == k
    triangles = {r for r in subgroup if (-1-r) % q in subgroup}
    condition = all((r*r+r+1) % q == 0 for r in triangles)
    for r in triangles | {q-1}:
        c = -1-r
        forms = [(1-r+r*r) % q, (r*r-r*c+c*c) % q,
                 (c*c-c+1) % q, (1+r+r*r) % q]
        if r == q-1:
            assert forms == [3, 1, 1, 1]
        elif condition:
            assert forms[3] == 0
        else:
            continue
        for index in range(4):
            normalized = normalize(forms, index, q)
            if r == q-1:
                wanted = normalize([3, 1, 1, 1], index, q)
            else:
                wanted = normalize([2, 2, 2, 0], index, q)
            assert [pow(v, k, q) for v in normalized] == [
                pow(v, k, q) for v in wanted]
    return condition, len(triangles)


def exceptional(k):
    exceptions = set()
    for a, b in fractions(k):
        integer = abs(a**k-b**k)
        prime_factors = factorint(integer)
        product = 1
        for q_, exponent in prime_factors.items():
            q = int(q_)
            assert prime_trial(q)
            product *= q**exponent
            if (q-1) % k == 0:
                p = (q-1)//k
                if p >= 7 and prime_trial(p) and k % p:
                    exceptions.add(p)
        assert product == integer
    for p in range(7, (3**int(totient(k))-1)//k+1):
        if prime_trial(p) and k % p and prime_trial(k*p+1):
            if not check_local(k, p)[0]:
                exceptions.add(p)
    return sorted(exceptions)


def v3(number):
    assert number
    result = 0
    while number % 3 == 0:
        result += 1
        number //= 3
    return result


def three_digit(p):
    precision = 2
    while True:
        remainder = (pow(p, p-1, 3**precision)+2) % (3**precision)
        if remainder:
            depth = v3(remainder)
            return depth, (remainder//3**depth) % 3
        precision += 1


def local_s(p, t, precision=11):
    # a=1; compute the actual three roots over the 3-adic axis neighborhood.
    w = v3(t)
    modulus = 3**(precision+w)
    unit_exponent = 2*(modulus//3)
    inverse = pow(p, -1, unit_exponent)
    z = pow((1+pow(t, p, modulus)) % modulus, inverse, modulus)
    m = pow((1+t) % modulus, inverse, modulus)
    negative_v = pow((z-t) % modulus, inverse, modulus)
    geometric = 0
    for _ in range(p):
        geometric = (geometric*z+1) % modulus
    u = pow(geometric*pow(p, -1, modulus) % modulus, inverse, modulus)
    diff = (m-negative_v) % modulus
    assert diff % 3**w == 0
    lower_modulus = 3**precision
    x = (p*u*(diff//3**w)*pow(2*(t//3**w), -1, lower_modulus)) % lower_modulus
    return (pow(p, p-1, lower_modulus)+2*pow(x, p, lower_modulus)) % lower_modulus


def check_three_axis():
    cases = 0
    for p in (7, 11, 13, 17, 19, 23, 29, 43, 47, 59, 83, 101, 137):
        e, digit = three_digit(p)
        for w in range(1, 5):
            for unit in (1, 2, 4, 5, 7, 8):
                value = local_s(p, 3**w*unit)
                if e == 2*w and digit == 1:
                    assert value % 3**(e+1) == 0
                else:
                    assert v3(value) == min(e, 2*w)
                cases += 1
    p = 47
    assert three_digit(p) == (2, 1)
    attainable = set()
    for unit in range(1, 3**6):
        if unit % 3:
            value = local_s(p, 3*unit)
            if value:
                attainable.add(v3(value))
    assert set(range(3, 8)).issubset(attainable)
    for e in range(2, 9, 2):
        modulus = 3**(e+1)
        # Use an odd representative so (-P)**(P-1)=P**(P-1).
        accepted = []
        for r in range(2, modulus, 3):
            odd = r if r % 2 else r+modulus
            if (pow(odd, odd-1, modulus)+2) % modulus == 3**e:
                accepted.append(r)
        assert len(accepted) == 1
    print(f"3-adic triples checked={cases}; p=47 realizes all depths 3..7")


def chord_bound(q, whole, radical, degree):
    # Compare q with (whole + radical*sqrt(3))**degree without rounding.
    real, irrational = 1, 0
    for _ in range(degree):
        real, irrational = (real*whole+3*irrational*radical,
                            real*radical+irrational*whole)
    return q <= real or (q-real)**2 <= 3*irrational**2


def check_single_zero_points():
    totals = [0, 0]
    locations = set()
    for p, k in [(11, 6), (17, 18), (23, 36), (61, 30), (7, 126), (3511, 6)]:
        q = p*k+1
        assert prime_trial(q)
        g = pow(int(primitive_root(q)), p, q)
        subgroup = {pow(g, j, q) for j in range(k)}
        degree = int(totient(k))
        half = pow(2, -1, q)
        for case in (1, 2):
            pair_sum = 1 if case == 1 else pow(p, -1, q)
            for s in subgroup:
                for t in subgroup:
                    a, b, c = ((v*half) % q for v in
                               (pair_sum+s-t, pair_sum-s+t, s+t-pair_sum))
                    if a*b*c % q == 0:
                        continue
                    A, B, C = (pow(v, p, q) for v in (a, b, c))
                    if (A+B+C) % q or (A*A+A*B+B*B) % q:
                        continue
                    edges = [(a, b), (b, c), (c, a)]
                    zero = [i for i, (x, y) in enumerate(edges) if (x*x+x*y+y*y) % q == 0]
                    if len(zero) != 1:
                        continue
                    index = zero[0]
                    totals[case-1] += 1
                    locations.add((case, index))
                    x, y = edges[index]
                    if case == 1:
                        z = (a+b+c-x-y) % q
                        scale = pow((x+y) % q, -1, q)
                        left, right = (x+z)*scale % q, (y+z)*scale % q
                        r = x*pow(y, -1, q) % q
                        assert (left-right-r+r*r) % q == 0
                        assert (left, right) not in [(r, r*r % q), (-r*r % q, -r % q)]
                        assert chord_bound(q, 2, 1, degree)
                    elif index == 0:
                        r = a*pow(b, -1, q) % q
                        assert (s-t+k*(r-r*r)) % q == 0
                        assert chord_bound(q, 2, k, degree)
                    else:
                        low, other = (b, a) if index == 1 else (a, b)
                        r = low*pow(c, -1, q) % q
                        scale = pow((low+c) % q, -1, q)
                        left = p*(a+b)*scale % q
                        right = (other+c)*scale % q
                        assert (-k*left-right-r+r*r) % q == 0
                        assert chord_bound(q, k+1, 1, degree)
    assert locations == {(case, index) for case in (1, 2) for index in range(3)}
    print(f"single-zero normalized points, all three positions: {totals}")


def check_pure_field():
    x = Symbol("x")
    cases = []
    for p in (5, 7, 11):
        for k in range(6, 133, 6):
            q = k*p+1
            if not prime_trial(q):
                continue
            inert = pow(2, k, q) != 1
            symbol = Poly(x**p-2, x, modulus=q)
            assert symbol.is_irreducible == inert
            if not inert:
                assert sum(pow(j, p, q) == 2 for j in range(1, q)) == p
            cases.append(inert)
    assert set(cases) == {True, False}
    print(f"binomials in the pure-field test: {len(cases)}, inert: {sum(cases)}")


def main():
    expected = {2: [], 4: [7], 6: [11, 13], 8: [], 10: [], 12: [13]}
    for k, row in expected.items():
        actual = exceptional(k)
        assert actual == row, (k, actual, row)
        print(f"k={k}, exceptions={actual}")
    for p, k in [(11, 2), (1093, 4), (3511, 6), (1006003, 12)]:
        q = k*p+1
        assert isprime(p)
        if p in (11, 1006003):
            assert pow(3, p-1, p*p) == 1
        ok, n = check_local(k, p)
        assert ok and all(pow(a, k, q) != pow(b, k, q) for a, b in fractions(k))
        e, digit = three_digit(p)
        assert e < p and (e % 2 or digit == 2)
        print(f"p={p}, q={q}, non-axis normalized triangles={n}, 3-adic e={e}")
    check_three_axis()
    check_single_zero_points()
    check_pure_field()


if __name__ == "__main__":
    main()
