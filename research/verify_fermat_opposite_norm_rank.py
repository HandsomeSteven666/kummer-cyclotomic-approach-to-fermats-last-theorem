"""Verify opposite-sign trace ranks and the characteristic-p leading coefficients."""

from math import comb, factorial

from flint import fmpq_poly, fmpz_poly, nmod_mat
from sympy import isprime, primerange, primitive_root

from verify_fermat_integer_norm_jet_rank import reduction, trace_rows


def check_rational_traces(p):
    z = fmpq_poly([0, 1])
    phi = fmpq_poly([1] * p)
    one = fmpq_poly([1])

    def inverse(poly):
        gcd, bezout, _ = poly.xgcd(phi)
        assert gcd == one
        return bezout % phi

    u = ((1 + z) * inverse(1 - z)) % phi
    slopes = [((1 - z**k) * inverse(1 + z**k)) % phi for k in range(1, p)]
    q = 2*p + 1
    while not isprime(q):
        q += 2*p
    generator = int(primitive_root(p))
    rows = trace_rows(p, q, p-2, opposite=True)
    # Derivatives of tanh at zero, computed in its own variable Y=tanh X.
    derivative = z
    tangent = [0]
    for order in range(1, 2*p):
        derivative = (1 - z*z) * derivative.derivative()
        tangent.append(int(derivative[0]))
    # (1-p^2 U^2 X^2)E'=U E for E=exp(H(UX)).
    exp_coeff = [one, u]
    for m in range(1, p-2):
        exp_coeff.append(((u*exp_coeff[m] + p*p*(m-1)*u*u*exp_coeff[m-1]) / (m+1)) % phi)
    exact = [[] for _ in range(p-1)]
    for slope in slopes:
        series = [(slope*v) % phi if m % 2 else v for m, v in enumerate(exp_coeff)]
        log_derivative = []
        for n in range(1, p-1):
            coeff = n*series[n]
            for j in range(1, n):
                coeff -= series[j]*log_derivative[n-1-j]
            coeff %= phi
            log_derivative.append(coeff)
            exact[n].append((p*coeff[0]-coeff(1)) / n)
    for n in range(1, p-1):
        values = [reduction(v, p) for v in exact[n]]
        coefficients = [-sum(v*pow(k, -j, p) for k, v in enumerate(values, 1)) % p
                        for j in range(p-1)]
        assert not any(coefficients[n+1:])
        assert coefficients[n] == -tangent[2*n-1]*pow(factorial(n), -2, p) % p
        assert rows[n] == [reduction(exact[n][pow(generator, j, p)-1], q) for j in range(p-1)]


def check_ordinary_digits(p, h):
    """Lift the two local roots by contraction and take integer resultants."""
    z = fmpz_poly([0, 1])
    one = fmpz_poly([1])
    phi = fmpz_poly([1]*p)
    precision = 2*h+2
    modulus = p**precision

    def reduce(poly):
        return fmpz_poly([int(v) % modulus for v in (poly % phi).coeffs()])

    roots = []
    c = p**h
    for a in (1, -1):
        # a+b=0 is used only as a local model of high cancellation.
        s = a*c
        denom_inverse = one
        term = one
        for _ in range(precision//h+1):
            term = reduce(-s*z**(p-1)*term)
            denom_inverse = reduce(denom_inverse+term)
        target = reduce((1+s*z)*denom_inverse)
        datum = reduce(target-one)
        assert all(int(v) % (p*p) == 0 for v in datum.coeffs())
        datum = fmpz_poly([int(v)//(p*p) for v in datum.coeffs()])
        coord = datum
        for _ in range(precision):
            remainder = fmpz_poly()
            for j in range(p, 1, -1):
                remainder = reduce(remainder*coord + comb(p, j)*p**(j-2))
            coord = reduce(datum - coord**2*remainder)
        root = reduce(one+p*coord)
        assert reduce(root**p) == target
        roots.append(root)
    for root, first, depth, numerator in ((roots[0], c//p, h, 1),
                                          (roots[1], -c//p, h, 1),
                                          (reduce(roots[0]*roots[1]), -c*c//p, 2*h, 2)):
        for k in range(1, p):
            actual = int(phi.resultant(root-z**k))
            expected = 1+first*(2*(numerator*pow(k, -1, p) % p)-p)
            assert (actual-p*expected) % p**(depth+1) == 0


def certify(p):
    q = 1
    for attempt in range(1, 12):
        q += 2*p
        while not isprime(q):
            q += 2*p
        rows = trace_rows(p, q, p-2, opposite=True)
        if nmod_mat(rows, q).rank() == p-1:
            return attempt
    raise ValueError(f"No full rank certificate for {p}")


if __name__ == "__main__":
    for p in (7, 11, 13, 17, 19):
        check_rational_traces(p)
    for p in (7, 11, 13):
        for h in (2, 3, 4):
            check_ordinary_digits(p, h)
    primes = list(primerange(7, 1000))
    attempts = [certify(p) for p in primes]
    print(f"Independent rational traces for 5 exponents; full rank on {len(primes)} "
          f"primes through {primes[-1]}, at most {max(attempts)} auxiliary primes.")
