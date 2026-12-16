"""Check the local branch expansion against the normalized secant polynomial."""

from math import comb, factorial
from flint import nmod_poly
from sympy import bernoulli, isprime, primerange


def verify(p, m):
    # Using the full separable residue algebra checks every root at once.
    def scalar(n):
        return nmod_poly([int(n) % p], p)
    theta = nmod_poly([0, 1], p)
    modulus = theta**(p - 1) - 2
    zero = scalar(0)
    one = [scalar(1)] + [zero] * m

    def mul(a, b):
        return [sum((a[j]*b[i-j] for j in range(i+1)), zero) % modulus
                for i in range(m+1)]

    def powers(a):
        result = [one]
        for _ in range(max(p - 1, m)):
            result.append(mul(result[-1], a))
        return result

    b = 1 - 2*theta
    logarithm = [zero] * (m+1)
    for j in range(2, m+1, 2):
        value = 2**j * (2-2**j) * bernoulli(j) / (j*factorial(j))
        coefficient = int(value.p) * pow(int(value.q), -1, p) % p
        logarithm[j] = coefficient * ((b**j - 1) % modulus)
    # exp(logarithm) by differentiating the exponential, with s as parameter.
    unit = [scalar(1)]
    for i in range(1, m+1):
        unit.append(pow(i, -1, p) * sum(
            (j*logarithm[j]*unit[i-j] for j in range(1, i+1)), zero) % modulus)
    y = [((one[i] - b*unit[i]) * pow(2, -1, p)) % modulus for i in range(m+1)]
    lam = [zero] + [scalar(-(-2)**i * pow(factorial(i), -1, p)) for i in range(1, m+1)]
    yp, lp = powers(y), powers(lam)
    # Evaluate the original normalized G, using integral binomial coefficients
    # before reduction, independently of the logarithmic expression.
    correction = [zero] * (m+1)
    denominator = [zero] * (m+1)
    for j in range(1, m+2):
        c = (comb(p, j)//p) % p
        for i in range(m+1):
            denominator[i] += (-1)**(j-1) * c * lp[j-1][i]
        # zeta**(-j) = exp(2*j*s)
        factor = [scalar(1-(-1)**j)] + [
            scalar((2*j)**i * pow(factorial(i), -1, p)) for i in range(1, m+1)]
        term = mul(mul(factor, lp[j-1]), yp[j-1])
        correction = [a+c*t for a,t in zip(correction, term)]
    assert mul(denominator, yp[p-1]) == [c % modulus for c in correction]


def verify_pair_certificates(p, witnesses):
    n = (p - 1) // 2
    assert isprime(p) and any(bernoulli(k).p % p == 0 for k in range(2, p-1, 2))
    for test, (q, zeta) in enumerate(witnesses):
        assert isprime(q) and zeta != 1 and pow(zeta, p, q) == 1
        x = nmod_poly([0, 1], q)
        s = zeta + 1
        older, previous = 0*x + 2, 0*x + s
        for _ in range(2, p+1):
            older, previous = previous, s*previous - x*older
        h = previous - 1
        coefficients = [comb(p,j)*(pow(zeta,-j,q)-(-1)**j) for j in range(1,p)]
        g = nmod_poly(coefficients + [1], q)
        assert h.degree() == n and g.degree() == 2*n
        assert all(poly.gcd(poly.derivative()).degree() == 0 for poly in (g, h))
        if test < 2:
            degrees = sorted(poly.degree() for poly, _ in h.factor()[1])
            assert degrees == ([n] if test == 0 else [1, n-1])
        else:
            even = [poly.degree() for poly, _ in g.factor()[1] if poly.degree() % 2 == 0]
            assert even == [2]


if __name__ == "__main__":
    count = 0
    for p in primerange(5, 54):
        m = min(12, p-3)
        verify(p, m)
        count += p-1
    print(f"Checked all {count} residual branches for primes from 5 to 53.")
    for p, prime, zeta, expected in [
        (5, 11, 4, [1, 1, 2]), (11, 23, 2, [1, 1, 2, 2, 2, 2]),
        (13, 79, 18, [1]*8 + [4]), (19, 191, 52, [2, 2, 7, 7]),
    ]:
        assert next(j for j in range(1, p) if pow(2, j, p) == 1) == p-1
        m = p-3
        assert int(bernoulli(m).p) * (2-2**m) % p
        assert zeta != 1 and pow(zeta, p, prime) == 1
        coefficients = [comb(p,j)*(pow(zeta,-j,prime)-(-1)**j) for j in range(1,p)]
        factors = nmod_poly(coefficients+[1], prime).factor()[1]
        assert all(exponent == 1 for _, exponent in factors)
        assert sorted(f.degree() for f,_ in factors) == expected
    print("Verified four certificates requiring every complementary branch.")
    certificates = {
        37: ((593,232), (1481,1011), (2221,650)),
        59: ((1181,1137), (4721,3682), (3187,2154)),
        67: ((269,169), (1609,951), (1609,1172)),
        101: ((8081,6968), (5051,4261), (4243,2337)),
        103: ((7211,3925), (2267,261), (2267,1583)),
        131: ((2621,1482), (12577,6349), (787,161)),
        149: ((13709,6108), (1193,727), (1193,727)),
        157: ((14759,3028), (24179,12108), (11933,1797)),
    }
    for p, witnesses in certificates.items():
        verify_pair_certificates(p, witnesses)
    irregular = {p for p in primerange(3, 158)
                 if any(bernoulli(k).p % p == 0 for k in range(2,p-1,2))}
    assert set(certificates) == irregular
    print("Verified the three paired-root tests for every irregular prime through 157.")
