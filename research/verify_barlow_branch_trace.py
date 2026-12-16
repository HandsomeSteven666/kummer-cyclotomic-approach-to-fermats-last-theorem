"""Finite local trace and Galois checks for the Barlow branch manuscript."""

from flint import fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx
from sympy import isprime, n_order, primerange, primitive_root


def leading_trace_checks(p, order):
    """Test the first possible coefficient of each trace in (12)."""
    ring = fmpz_mod_poly_ctx(p)
    one, u = ring([1]), ring([0, 1])
    v = u * pow(2, -1, p)
    h0 = ring([
        -((-1)**j - 1 + 3 * int(j % 3 == 2)) * pow(j * pow(2, j, p), -1, p) % p
        for j in range(1, p)
    ])
    h_inverse = h0.inverse_series_trunc(p)
    log_derivative = (one + u).inverse_series_trunc(p)
    j_series = (v*v + v - one) * (
        2 * (one + v) * (one + v + v*v)
    ).inverse_series_trunc(p)

    for m in range(order, p - 1, order):
        sign = pow(-2, m, p)
        assert sign in (1, p - 1)
        if sign == 1:
            polynomial = log_derivative * h_inverse.pow_trunc(m, m)
        else:
            polynomial = log_derivative * j_series * h_inverse.pow_trunc(m + 1, m)
        yield m, 1 if sign == 1 else -1, bool(polynomial[m - 1])


def trace_polynomial(p, order, m):
    """Return (11) truncated at t^order, using (10) directly."""
    base = fmpz_mod_poly_ctx(p)
    field = fq_default_ctx(modulus=base([1, 1, 1]), var="w")
    ring = fq_default_poly_ctx(field)
    w = field.gen()
    one, t = ring([1]), ring([0, 1])
    modulus = t**order
    x = one + t
    inverse_x = x.inverse_series_trunc(order)
    half = field(2).inverse()
    b1 = (one + w * inverse_x**2) * half % modulus
    b2 = (one + w**2 * x**2) * half % modulus
    b3 = -(w*x + w**2 * inverse_x) * half % modulus
    h = [
        -w.inverse() * field((-1)**(j-1)) / field(j) * (
            -b1.pow_mod(j, modulus)
            -w**2 * b2.pow_mod(j, modulus)
            -w * b3.pow_mod(j, modulus)
        ) % modulus
        for j in range(1, m + 1)
    ]
    assert h[0][0] == field(1)

    inverse_constant = h[0].inverse_series_trunc(order)
    inverse_h = [inverse_constant]
    for j in range(1, m):
        coefficient = sum((h[i] * inverse_h[j-i] for i in range(1, j+1)), ring([]))
        inverse_h.append(-inverse_constant * coefficient % modulus)

    power = [one] + [ring([]) for _ in range(m - 1)]
    for _ in range(m):
        power = [
            sum((inverse_h[i] * power[j-i] for i in range(j+1)), ring([])) % modulus
            for j in range(m)
        ]
    projected = sum(((-1)**(m-1-j) * power[j] for j in range(m)), ring([])) / field(m)
    sign = field(pow(-2, m, p))
    return [
        projected[j] + sign * projected[j].frobenius()
        for j in range(order)
    ]


def cycle_witnesses(p):
    """Find Frobenius permutations with cycle types (p-1) and (1,p-2)."""
    target = {(p - 1,), (1, p - 2)}
    witnesses = {}
    for v in range(1, 1500):
        ell = 6*p*v + 1
        if not isprime(ell):
            continue
        generator = int(primitive_root(ell))
        r = pow(generator, (ell - 1)//3 + (ell - 1)//p, ell)
        tau = r * pow(1+r, -1, ell) % ell
        ring = fmpz_mod_poly_ctx(ell)
        x = ring([0, 1])
        f = (r-x)**p + (1-x)**p + x**p
        complement, remainder = divmod(-f, x-tau)
        assert not remainder
        if complement(tau) == 0:
            continue
        _, factors = complement.factor()
        if any(multiplicity != 1 for _, multiplicity in factors):
            continue
        degrees = tuple(sorted(factor.degree() for factor, _ in factors))
        if degrees in target and degrees not in witnesses:
            witnesses[degrees] = (ell, r)
        if len(witnesses) == len(target):
            return witnesses
    raise AssertionError((p, witnesses))


def main():
    counts = {1: 0, -1: 0}
    repaired = []
    primes = 0
    for p in primerange(5, 10_000):
        if p % 3 != 2:
            continue
        primes += 1
        order = int(n_order(4, p))
        for m, sign, leading_nonzero in leading_trace_checks(p, order):
            counts[sign] += 1
            if not leading_nonzero or p <= 50:
                polynomial = trace_polynomial(p, order, m)
                depth = next(
                    (j for j, coefficient in enumerate(polynomial) if not coefficient.is_zero()),
                    None,
                )
                assert depth is not None
                if leading_nonzero:
                    assert depth == (0 if sign == 1 else 1)
                else:
                    repaired.append((p, order, m, sign, depth, polynomial[depth].to_list()))
                if p == 5:
                    assert 2 < m + depth < p
    print("primes", primes, "first coefficients", counts)
    print("higher coefficients", repaired)
    assert primes == 616 and counts == {1: 1623, -1: 1385}
    assert repaired == [(11, 5, 5, 1, 2, [4, 0]), (41, 10, 10, -1, 3, [6, 12])]

    for p in primerange(5, 100):
        print("Frobenius cycle witnesses", p, cycle_witnesses(p))


if __name__ == "__main__":
    main()
