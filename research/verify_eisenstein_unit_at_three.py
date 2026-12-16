"""Check the first digit of the explicit unit over Q(rho, 3^(1/p))."""

from math import factorial, isqrt


def verify(p):
    # A pair represents a + b*rho in F_p[rho]/(rho^2+rho+1).
    def add(x, y):
        return ((x[0] + y[0]) % p, (x[1] + y[1]) % p)

    def scale(n, x):
        return ((n * x[0]) % p, (n * x[1]) % p)

    def mul(x, y):
        a, b = x
        c, d = y
        return ((a * c - b * d) % p, (a * d + b * c - b * d) % p)

    def conjugate(x):
        return ((x[0] - x[1]) % p, -x[1] % p)

    def inverse(x):
        z = conjugate(x)
        norm, imaginary = mul(x, z)
        assert imaginary == 0 and norm
        return scale(pow(norm, -1, p), z)

    def power(x, n):
        result = one
        while n:
            if n % 2:
                result = mul(result, x)
            x = mul(x, x)
            n //= 2
        return result

    def polylog(m, x):
        total, term = zero, one
        for j in range(1, p):
            term = mul(term, x)
            total = add(total, scale(pow(j, -m, p), term))
        return total

    def coefficient(x, k):
        # Logarithmic derivative recurrence on 1 - x*exp(k*T).
        n = p - 2
        first = add(one, scale(-1, x))
        f = [first]
        for j in range(1, n + 1):
            f.append(scale(-pow(k, j, p) * pow(factorial(j), -1, p), x))
        logs = [zero]
        for j in range(1, n + 1):
            value = scale(j, f[j])
            for a in range(1, j):
                value = add(value, scale(-a, mul(logs[a], f[j - a])))
            logs.append(scale(pow(j, -1, p), mul(value, inverse(first))))
        return logs[-1]

    zero, one, rho = (0, 0), (1, 0), (0, 1)
    xi = rho if p % 3 == 1 else conjugate(rho)
    y = power(xi, p)
    assert y == rho
    x = add(one, scale(-1, xi))
    a, b = polylog(1, xi), polylog(2, xi)
    c = add(mul(polylog(2, x), inverse(y)), scale(-1, mul(y, polylog(2, conjugate(x)))))
    identity = add(scale(pow(2, -1, p), mul(y, mul(a, a))), scale(-2, b))
    assert c == mul(identity, inverse(add(one, scale(-1, y))))
    third_sum = sum(pow(j, -2, p) for j in range(1, p // 3 + 1)) % p
    assert b == scale(-pow(3, -1, p) * third_sum, inverse(y))
    k = (1 - p) // 2
    direct = add(coefficient(x, k), scale(-1, coefficient(conjugate(x), k)))
    assert direct == scale(-pow(k, p - 2, p) * pow(factorial(p - 2), -1, p), c)
    wieferich = pow(3, p - 1, p * p) == 1
    if wieferich:
        assert a == zero and ((c == zero) == (third_sum == 0))
    return wieferich, third_sum, c


if __name__ == "__main__":
    primes = [n for n in range(5, 201) if all(n % d for d in range(2, isqrt(n) + 1))]
    for prime in primes:
        wieferich, third_sum, digit = verify(prime)
        if wieferich:
            print(f"p={prime}: third sum={third_sum}, unit expression={digit}")
    print(f"Checked all {len(primes)} primes from 5 through 199.")
