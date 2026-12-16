"""Exact ranks of the rational norm logarithm coefficients at the integer start."""

from fractions import Fraction
from math import factorial

from flint import fmpq_poly, nmod_mat, nmod_poly
from sympy import bernoulli, isprime, primerange, primitive_root


def trace_rows(p, q, count, *, opposite=False):
    """Columns are indexed by successive powers of a generator modulo p."""
    period = p-1
    gen = int(primitive_root(p))
    zeta = pow(int(primitive_root(q)), (q-1)//p, q)
    units = []
    for j in range(period):
        z = pow(zeta, pow(gen, j, p), q)
        units.append((1+z)*pow(1-z, -1, q) % q)
    inv = [0]+[pow(n, -1, q) for n in range(1, count+1)]
    # E = exp(atanh(p*w)/p), so (1-p^2 w^2)E' = E.
    exp_h = [1, 1]
    for n in range(1, count):
        exp_h.append(inv[n+1]*(exp_h[n]+p*p*(n-1)*exp_h[n-1]) % q)
    derivatives = []
    slopes = [pow(u, -1, q) for u in units] if opposite else units
    for u in slopes:
        series = nmod_poly([v*u % q if i % 2 else v for i, v in enumerate(exp_h)], q)
        logarithmic = series.derivative()*series.inverse_series_trunc(count)
        derivatives.append([int(logarithmic[n-1])*inv[n] % q for n in range(1, count+1)])
    weights = [1]*period
    rows = [[1]*period]
    for n in range(count):
        weights = [v*u % q for v, u in zip(weights, units)]
        coeffs = [entry[n] for entry in derivatives]
        convolution = nmod_poly([weights[0]]+weights[:0:-1], q)*nmod_poly(coeffs, q)
        row = [int(convolution[k]+convolution[k+period]) % q for k in range(period)]
        if p <= 19:
            assert row == [sum(weights[j]*coeffs[(k+j) % period] for j in range(period)) % q
                           for k in range(period)]
        rows.append(row)
    return rows


def certify(p):
    q = 1
    for attempt in range(1, 9):
        q += 2*p
        while not isprime(q):
            q += 2*p
        rows = trace_rows(p, q, p-2)
        if nmod_mat(rows, q).rank() == p-1:
            return attempt
    raise AssertionError(f"full trace rank not certified at p={p}")


def reduction(value, prime):
    return int(value.numerator)*pow(int(value.denominator), -1, prime) % prime


def pivot_data(p):
    """Two diagonal coefficient lists, without choosing auxiliary primes."""
    g = (p-1)//2
    exp = [1]
    for i in range(1, p):
        exp.append(exp[-1]*pow(i, -1, p) % p)
    quot = (nmod_poly([2]+exp[1:], p)*nmod_poly(exp[1:], p).inverse_series_trunc(p-2)).truncate(p-2)
    even = nmod_poly([quot[2*i] for i in range(g)], p)
    power = nmod_poly([1], p)
    data = [None]
    for n in range(1, p-1):
        power = (power*even).truncate(g)
        data.append(int(power[n if n < g else n-g]))
    return data


def check_local(p):
    """Compare exact cyclotomic traces with the Laurent formula and auxiliary reduction."""
    g = (p-1)//2
    var = fmpq_poly([0, 1])
    phi = fmpq_poly([1]*p)
    # R = (u+tanh H)/(1+u*tanh H), (1-p^2 w^2)R' = 1-R^2.
    ratios, jets = [var], [fmpq_poly()]
    for n in range(1, p-1):
        value = ratios[n-1]
        if n >= 3:
            value += p*p*(n-2)*jets[n-2]
        jets.append(value/n)
        term = fmpq_poly([int(n == 1)])
        for i in range(n):
            term -= ratios[i]*ratios[n-1-i]
        if n >= 3:
            term += p*p*(n-2)*ratios[n-2]
        ratios.append(term/n)
    units = []
    for b in range(1, p):
        coeffs = [-p]+[0]*(p-1)
        for a in range(1, p):
            coeffs[a*b % p] = -2*a
        units.append((fmpq_poly(coeffs)/p) % phi)
    q = 2*p+1
    while not isprime(q):
        q += 2*p
    rows = trace_rows(p, q, g)
    gen = int(primitive_root(p))
    integral = (3+var+var**(p-1)) % phi
    inverse_eta = ((1-units[0]**2)/4) % phi
    shapes = ((fmpq_poly([1]), 1, 0), (integral, 5, 0),
              ((integral*inverse_eta) % phi, -5, 2),
              ((integral*inverse_eta**2) % phi, 5, 4))
    pivots = pivot_data(p)
    for shape, residue, pole in shapes:
        power = fmpq_poly([1])
        cutoff = p-2 if residue == 1 else (p-1)//(pole+2)
        for n in range(1, cutoff+1):
            power = (power*shape*units[0]) % phi
            traces = []
            for unit in units:
                poly = fmpq_poly()
                for coeff in reversed(jets[n].coeffs()):
                    poly = ((poly*unit) % phi) + coeff
                element = (power*poly) % phi
                traces.append(p*element[0]-element(1))
            if residue == 1 and n <= g:
                assert rows[n] == [reduction(traces[pow(gen, j, p)-1], q) for j in range(p-1)]
            high, weight = (pole+1)*n, (pole+2)*n
            if residue == 1 and n >= g:
                factor = (-1)**(n+1)*pow(2, n, p)*pow(n, -1, p)*pivots[n]
                assert all(reduction(p*v, p) == factor*pow(b, -n, p) % p
                           for b, v in enumerate(traces, 1))
                continue
            if weight == p-1:
                factor = (-1)**(n+1)*pow(4*residue, n, p)*pow(n, -1, p)
                assert all(reduction(p*v, p) == factor*pow(b, -n, p) % p
                           for b, v in enumerate(traces, 1))
                continue
            reduced = [reduction(v, p) for v in traces]
            coeffs = [-sum(v*pow(b, -k, p) for b, v in enumerate(reduced, 1)) % p
                      for k in range(p-1)]
            allowed = {k % (p-1) for k in range(-n, high+1)}
            assert all(not v or k in allowed for k, v in enumerate(coeffs))
            if residue == 1:
                assert coeffs[p-1-n] == (-2)**n*pow(n, -1, p)*pivots[n] % p
                assert all(not coeffs[p-1-j] for j in range(1, g) if j != n)
            expected = -Fraction(bernoulli(weight))*(4*residue)**n/(weight*factorial(n)*factorial(high))
            assert coeffs[high] == reduction(expected, p), (p, n, residue, pole)


if __name__ == "__main__":
    for p in (7, 11, 13, 17, 19, 37):
        check_local(p)
    primes = list(primerange(7, 1000))
    attempts = [certify(p) for p in primes]
    print(f"Full trace rank on {len(primes)} primes through {primes[-1]}; "
          f"at most {max(attempts)} auxiliary primes per exponent.")
