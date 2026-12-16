"""Exact finite-field checks for the wild third obstruction on the S3 quotient."""

from argparse import ArgumentParser
from math import comb, factorial


def multiply(left, right):
    out = [0] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            out[i+j] += a*b
    return out


def laurent_rows():
    # Laurent coefficient vectors are centered at exponent zero.
    h_powers = [[1]]
    for _ in range(6):
        h_powers.append(multiply(h_powers[-1], [1, -2, 1]))
    shapes = ((1, 2, 1), (0, 0, 9, 7, 1), (0, 0, 0, 27, 27, 9, 1))
    rows = []
    for coefficients in shapes:
        row = [0] * 13
        for degree, scalar in enumerate(coefficients):
            for j, value in enumerate(h_powers[degree]):
                row[6-degree+j] += scalar*value
        rows.append(row)
    return rows


def log_derivative_polynomial(p):
    # d^n(log F)/dX^n at zero. Each d^r F/dX^r has Z-degree at most two.
    m = p-3
    rows = laurent_rows()
    derivatives = {n: [sum(c*pow(j-6, n, p) for j, c in enumerate(row)) % p
                       for row in rows] for n in range(2, m+1, 2)}
    logs = {}
    for n in range(2, m+1, 2):
        result = derivatives[n].copy() + [0]*(n//2)
        for j in range(2, n, 2):
            coeff = comb(n-1, j-1) % p
            for k, c in enumerate(multiply(logs[j], derivatives[n-j])):
                result[k] -= coeff*c
        result = [v % p for v in result]
        while result and result[-1] == 0:
            result.pop()
        logs[n] = result
    return logs[m]


def eval_poly(coeffs, x, p):
    acc = 0
    for c in reversed(coeffs):
        acc = (acc*x+c) % p
    return acc


def carry_polynomial(p):
    n = (p-3)//2
    return [comb(n-i, 2*i)*pow(2*i+1, -1, p) % p for i in range(n//3+1)]


def finite_log(x, d, p):
    acc = 0
    for j in range(p-1, 0, -1):
        acc = x*(acc+pow(j, -d, p)) % p
    return acc


def bernoulli_coordinate(p):
    # L_3(-1) = -B_{p-3}/2, and B in the manuscript is B_{p-3}/(p-3).
    return -2*finite_log(-1, 3, p)*pow(p-3, -1, p) % p


def harmonic_polynomial(p, bern):
    maximum = (p-3)//3
    harmonic, quadratic = [0], [0]
    for j in range(1, 2*maximum+1):
        inv = pow(j, -1, p)
        harmonic.append((harmonic[-1]+inv) % p)
        quadratic.append((quadratic[-1]+inv**2) % p)
    result = [bern]
    binomial = 1
    for k in range(1, maximum+1):
        step = (3*k)*(3*k-1)*(3*k-2)*pow(k*(2*k)*(2*k-1), -1, p)
        binomial = binomial*step % p
        value = (harmonic[2*k]-harmonic[k])**2 + quadratic[k] + quadratic[2*k]
        result.append(-binomial*value*pow(6*k, -1, p) % p)
    return result


def d_value(s, p, bern):
    s %= p
    if s == 1:
        return -8*bern*pow(9, -1, p) % p
    if pow(s, 3, p) == 1:
        return 5*bern*pow(9, -1, p) % p
    return (finite_log(pow(s, 3, p), 3, p)*pow(9*(s**3-1), -1, p)
            - finite_log(s, 3, p)*pow(s-1, -1, p)) % p


def direct_numerator(t, p, bern):
    args = (-t, t-1, t*pow(1-t, -1, p))
    return (5*bern*pow(3, -1, p) - sum(d_value(s, p, bern) for s in args)) % p


def carry(t, p):
    return ((1 - pow(t, p, p*p) - pow(1-t, p, p*p)) // p) % p


def orbit(t, p):
    return {t, (1-t) % p, pow(t, -1, p), pow(1-t, -1, p),
            t*pow(t-1, -1, p) % p, (t-1)*pow(t, -1, p) % p}


def small_quotients():
    count = 0
    for p in (7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
              67, 71, 73, 79, 83, 89, 97, 101):
        m = p-3
        bern = bernoulli_coordinate(p)
        trace = log_derivative_polynomial(p)
        harmonic_coeffs = harmonic_polynomial(p, bern)
        direct_coeffs = [-c*pow(2, -1, p) % p for c in trace]
        direct_coeffs[0] = (direct_coeffs[0]+5*bern*pow(3, -1, p)) % p
        assert direct_coeffs == harmonic_coeffs
        diagonal = (-bern*pow(6, -1, p) + 2*finite_log(-2, 3, p)*pow(3, -1, p)
                    - finite_log(2, 1, p)**3*pow(18, -1, p)) % p
        assert eval_poly(harmonic_coeffs, 4*pow(27, -1, p) % p, p) == diagonal
        first_carry = carry_polynomial(p)
        degree = m//3
        if p % 6 == 1:
            k = p//6
            lead = (-1)**(k-1)*9*27**(k-1)
        else:
            k = (p-5)//6
            lead = (-1)**(k+1)*27**k*pow(2, -1, p)
        assert len(trace) == degree+1 and trace[-1] == factorial(m)*lead % p
        diff = [(i*c) % p for i, c in enumerate(first_carry)][1:]
        multiple_values = {z for z in range(p) if eval_poly(first_carry, z, p) == 0
                           and eval_poly(diff, z, p) == 0}
        ordinary_values = set()
        for t in range(2, p):
            q = (t*t-t+1) % p
            if not q:
                assert direct_numerator(t, p, bern) == 0
                continue
            z = t*t*(1-t)**2 * pow(q, -3, p) % p
            polynomial_numerator = (5*bern*pow(3, -1, p)
                                    - eval_poly(trace, z, p)*pow(2, -1, p)) % p
            assert direct_numerator(t, p, bern) == polynomial_numerator
            coords = (t, 1-t, -1)
            weighted = sum(i*i*finite_log(
                coords[(j+1) % 3]*coords[(j+2) % 3]*pow(i, -2, p) % p, 3, p)
                for j, i in enumerate(coords))
            assert polynomial_numerator == (bern+weighted*pow(3*q, -1, p)) % p
            assert carry(t, p) == t*(1-t)*pow(q, m//2, p)*eval_poly(first_carry, z, p) % p
            if carry(t, p) == 0 and len(orbit(t, p)) == 6:
                ordinary_values.add(z)
            count += 1
        assert multiple_values == ordinary_values
    print(f"Verified the quotient polynomials at {count} non-equilateral residues.")


def exceptional_primes(primes):
    for p in primes:
        roots = [t for t in range(2, p) if carry(t, p) == 0]
        expected = {16843: [6423, 10421], 2124679: [786724, 1337956]}[p]
        assert roots == expected and all((t*t-t+1) % p == 0 for t in roots)
        # At a sixth root, sum the inverse squares once, then weight by its six powers.
        residues = [0]*6
        for j in range(1, p):
            residues[j % 6] = (residues[j % 6] + pow(j, -2, p)) % p
        dilogs = [eval_poly(residues, t, p) for t in roots]
        harmonic = sum(pow(j, -2, p) for j in range(1, (p-1)//3+1)) % p
        predicted = [(1+t)*harmonic*pow(6, -1, p) % p for t in roots]
        reference = {16843: [2109, 14617], 2124679: [1962866, 1866514]}[p]
        assert dilogs == predicted == reference
        print(f"p={p}: all carry roots {roots}; L2={dilogs}", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--full", action="store_true", help="also scan all residues at p=2124679")
    args = parser.parse_args()
    small_quotients()
    for p in (1093, 3511):
        assert all(carry(t, p) == finite_log(t, 2, p) == 0 for t in orbit(2, p))
        values = {direct_numerator(t, p, bernoulli_coordinate(p)) for t in orbit(2, p)}
        assert values == {1093: {169}, 3511: {3164}}[p]
        print(f"p={p}: ordinary diagonal orbit (8) numerator {values.pop()}")
    exceptional_primes((16843, 2124679) if args.full else (16843,))
