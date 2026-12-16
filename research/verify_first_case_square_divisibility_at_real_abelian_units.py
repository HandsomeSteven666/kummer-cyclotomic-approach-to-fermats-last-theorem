"""Check the cyclic cubic Frobenius tests by arithmetic in a monic quotient."""

from math import gcd, isqrt


def multiply(a, b, m, modulus):
    product = [0] * 5
    for i, left in enumerate(a):
        for j, right in enumerate(b):
            product[i + j] += left * right
    for k in (4, 3):
        coefficient = product[k]
        product[k - 1] += m * coefficient
        product[k - 2] -= (m - 3) * coefficient
        product[k - 3] -= coefficient
    return tuple(value % modulus for value in product[:3])


def power_x(k, m, modulus):
    result = (1, 0, 0)
    base = (0, 1, 0)
    while k:
        if k & 1:
            result = multiply(result, base, m, modulus)
        base = multiply(base, base, m, modulus)
        k //= 2
    return result


def trace(k, m, modulus):
    values = [3, m, m * m - 2 * (m - 3)]
    for _ in range(3, k + 1):
        values.append((m * values[-1] - (m - 3) * values[-2] - values[-3]) % modulus)
    return values[k] % modulus


def test_cubic(p, m):
    assert gcd(m * m - 3 * m + 9, p) == 1
    options = [(0, 1, 0), (2, m - 1, -1), (m - 2, -m, 1)]
    power = power_x(p, m, p * p)
    hits = [j for j, option in enumerate(options)
            if all((a - b) % p == 0 for a, b in zip(power, option))]
    assert len(hits) == 1
    j = hits[0]
    defect = tuple(((a - b) // p) % p for a, b in zip(power, options[j]))
    trace_defect = (3 * defect[0] + m * defect[1]
                    + (m * m - 2 * (m - 3)) * defect[2]) % p
    modulus = p * p
    direct = trace(p, m, modulus)
    inverse = trace(p, 3 - m, modulus)
    assert ((direct - m) // p) % p == trace_defect
    traces = [trace(i, m, modulus) for i in range(3)]
    square_trace = sum(c * tr for c, tr in zip(multiply(power, power, m, modulus), traces))
    assert (direct ** 2 - square_trace + 2 * inverse) % modulus == 0
    pair = trace_defect, ((inverse - (3 - m)) // p) % p
    assert (pair == (0, 0)) == (defect == (0, 0, 0))
    return j, defect, pair


def prime(n):
    return n >= 2 and all(n % k for k in range(2, isqrt(n) + 1))


def interpolate(values, p):
    """Newton interpolation at 0,...,p-1."""
    answer = [0] * p
    basis = [1]
    factorial = 1
    differences = list(values)
    for k in range(p):
        scalar = differences[0] * pow(factorial, -1, p) % p
        for j, value in enumerate(basis):
            answer[j] = (answer[j] + scalar * value) % p
        basis = [((basis[j - 1] if j else 0) - k * (basis[j] if j < len(basis) else 0)) % p
                 for j in range(len(basis) + 1)]
        differences = [(b - a) % p for a, b in zip(differences, differences[1:])]
        factorial = factorial * (k + 1) % p
    return answer


def check_invariant(p):
    values = [((3 - trace(p, m, p * p) - trace(p, 3 - m, p * p)) // p) % p
              for m in range(p)]
    poly = interpolate(values, p)
    assert poly[-1] == p - 1
    coeff = []
    while len(poly) > 1:
        quotient = [0] * (len(poly) - 2)
        for j in range(len(poly) - 1, 1, -1):
            quotient[j - 2] = scalar = poly[j]
            poly[j - 1] = (poly[j - 1] + 3 * scalar) % p
            poly[j - 2] = (poly[j - 2] - 9 * scalar) % p
        assert poly[1] == 0
        coeff.append(poly[0])
        poly = quotient
    coeff.extend(poly)
    e = (p + 2) // 3
    assert coeff[:e] == [0] * e and coeff[e] and len(coeff) - 1 == (p - 1) // 2
    for x in range(2, p):
        denominator = pow(x * (x - 1) % p, -1, p)
        m = (x ** 3 - 3 * x + 1) * denominator % p
        logarithm = sum(pow(x, i, p) * pow(i, -1, p) for i in range(1, p)) % p
        assert values[m] == logarithm * (x * x - x + 1) * denominator % p
    for m in range(p):
        if (m * m - 3 * m + 9) % p == 0:
            continue
        candidate = trace(p, m, p * p)
        assert (test_cubic(p, candidate)[2] == (0, 0)) == (values[m] == 0)
        if values[m] == 0:
            assert test_cubic(p, candidate + p)[2] == (p - 1, 1)


if __name__ == "__main__":
    examples = [(p, m, test_cubic(p, m)) for p in (1093, 3511) for m in (0, 1, 4)]
    for example in examples:
        print(example)
    assert test_cubic(5, 7)[2] == (0, 4)
    assert test_cubic(13, 74)[:2] == (1, (0, 0, 0))
    assert test_cubic(13, 98)[:2] == (2, (0, 0, 0))
    assert test_cubic(79, -293)[:2] == (0, (0, 0, 0))
    checked = 0
    for p in filter(prime, range(5, 140)):
        check_invariant(p)
        for m in range(-30, 31):
            if (m * m - 3 * m + 9) % p == 0:
                continue
            test_cubic(p, m)
            checked += 1
    print("quotient and Newton recurrence checks", checked, "invariant checks for all primes 5..139")
