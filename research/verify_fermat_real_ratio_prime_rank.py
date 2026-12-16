"""Exact coefficient ranks for real norm ratios and their order-two symmetry."""

from math import factorial, gcd

import numpy as np
from flint import fmpq_poly, nmod_mat, nmod_poly
from sympy import bernoulli, isprime, primerange, primitive_root


def signed_class(a, p):
    a %= p
    return min(a, p-a)


def roots(p, q):
    z = pow(int(primitive_root(q)), (q-1)//p, q)
    return [pow(z, d, q) for d in range(p)]


def coefficients(p, j, q, stop):
    g = (p-1)//2
    z = roots(p, q)
    x = [0]+[pow((2-z[d]-z[-d]) % q, -1, q) for d in range(1, p)]
    r = np.array(x[1:g+1], dtype=np.int64)[:, None]
    t = np.array([x[s*j % p] for s in range(1, g+1)], dtype=np.int64)[:, None]
    a = np.array([[pow(s, -1, p)*d % p for d in range(1, p)] for s in range(1, g+1)],
                 dtype=np.int64)
    first = (a*(r-t)-p*r) % q
    linear, quadratic = p*(r+t) % q, p*p*(r*t % q) % q
    current = np.ones_like(a)
    previous = np.zeros_like(a)
    rows = [[1]*g]
    for n in range(stop):
        nxt = ((first-n*linear) % q*current - ((n*quadratic) % q)*previous) % q
        nxt = nxt*pow(n+1, -1, q) % q
        sums = nxt.sum(axis=0)
        rows.append(((sums[:g]+sums[g:][::-1]) % q).tolist())
        previous, current = current, nxt
    return rows, x, z


def direct(p, j, q, rows, x, z):
    """Independent norm logarithms from Z^p=(1+p*r*X)/(1+p*t*X)."""
    g, stop = (p-1)//2, len(rows)-1
    actual = [[0]*g for _ in range(stop+1)]
    one = nmod_poly([1], q)
    for s in range(1, g+1):
        r, t = x[s], x[s*j % p]
        series = [1]
        for n in range(stop):
            value = (r-t-n*p*(r+t))*series[n]
            if n:
                value -= (n-1)*p*p*r*t*series[n-1]
            series.append(value*pow(n+1, -1, q) % q)
        root = nmod_poly(series, q)
        delta = root+root.inverse_series_trunc(stop+1)-2*one
        for k in range(1, g+1):
            factor = one+x[s*k % p]*delta
            derivative = factor.derivative()*factor.inverse_series_trunc(stop)
            for n in range(1, stop+1):
                actual[n][k-1] += p*int(derivative[n-1])
    for n in range(1, stop+1):
        transformed = [sum(v*(z[k*d % p]+z[-(k*d % p)]) for d, v in enumerate(rows[n], 1))
                       for k in range(1, g+1)]
        assert len({(a-b) % q for a, b in zip(actual[n], transformed)}) == 1


def certify(p, j):
    g = (p-1)//2
    target = g//2 if j*j % p == p-1 else g
    q = 1
    for attempt in range(1, 9):
        q += 2*p
        while not isprime(q):
            q += 2*p
        stop = min(p-2, target+4)
        rows, x, z = coefficients(p, j, q, stop)
        if p <= 17:
            direct(p, j, q, rows, x, z)
        if nmod_mat(rows, q).rank() == target:
            return attempt
    raise AssertionError((p, j))


def check_laurent(p, j):
    """Compute rational traces in Q[T]/Phi_p and check both rows of (4)."""
    g, cutoff = (p-1)//2, (p-10)//6
    involution = j*j % p == p-1
    last = cutoff+int(involution)
    stop = 2*last+1
    phi = fmpq_poly([1]*p)
    var = fmpq_poly([0, 1])
    one = fmpq_poly([1])
    xs = [None]
    for k in range(1, g+1):
        denominator = 2-var**k-var**(p-k)
        unit, inverse, _ = denominator.xgcd(phi)
        assert unit == one
        xs.append(inverse % phi)
    r, t = xs[1], xs[j]
    def root_series(r, t):
        result = [one]
        for n in range(stop):
            v = ((r-t-n*p*(r+t))*result[n]) % phi
            if n:
                v -= ((n-1)*p*p*r*t*result[n-1]) % phi
            result.append(v/(n+1))
        return result
    root, inverse = root_series(r, t), root_series(t, r)
    traces = [[] for _ in range(stop+1)]
    for k in range(1, g+1):
        factor = [one]+[(xs[k]*(root[n]+inverse[n])) % phi for n in range(1, stop+1)]
        logs = [fmpq_poly()]
        for n in range(1, stop+1):
            v = n*factor[n]
            for i in range(1, n):
                v -= logs[i]*factor[n-i]
            v %= phi
            logs.append(v)  # n times the coefficient of log
            traces[n].append((p*v[0]-v(1))/(2*n))
    def residue(x):
        return int(x.numerator)*pow(int(x.denominator), -1, p) % p
    def check(vector, bottom, top, expected):
        data = [residue(x) for x in vector]
        coeffs = {d: sum(v*pow(k, -d, p) for k,v in enumerate(data, 1))*pow(g,-1,p) % p
                  for d in range(0,p-1,2)}
        allowed = {d % (p-1) for d in range(bottom,top+1,2)}
        assert all(d in allowed or not v for d,v in coeffs.items())
        assert coeffs[top] == expected % p, (p, j, bottom, top)
    lead = pow(j,-2,p)-1
    for q in range(1, cutoff+1):
        def top_coefficient(m, d):
            return (2*residue(bernoulli(m+d))*pow(factorial(m)*(m+d)*factorial(d),-1,p)) % p
        m = 2*q
        check(traces[m], -m, 2*m, g*pow(lead,m,p)*top_coefficient(m,2*m))
        q2 = q+int(involution)
        m = 2*q2
        d = 2*m-4 if involution else 2*m+2
        b = 2*pow(6048,-1,p) if involution else -1-pow(j,-2,p)
        row = [odd/p+q2*even/6 for odd,even in zip(traces[m+1], traces[m])]
        check(row, -m, d, -q2*g*pow(lead,m,p)*b*top_coefficient(m,d))


def forced_bounds(primes):
    result = []
    for p in primes:
        g = (p-1)//2
        spectrum = [w for w in range(2,p-1,2) if bernoulli(w).p % p == 0]
        stabilizer = gcd(g, *(w//2 for w in spectrum))
        if spectrum and stabilizer > 1:
            result.append((p,spectrum,stabilizer,(g//2 if stabilizer == 2 else g)-1))
    return result


def check_subfield_degrees(primes):
    """Check quotient residue degrees and the covering sets used in (10)."""
    examples = {67: (3,11), 149: (37,), 157: (3,13)}
    for p in primes:
        g = (p-1)//2
        generator = int(primitive_root(p))
        spec = [w//2 for w in range(2,p-1,2) if bernoulli(w).p % p == 0]
        admissible = [d for d in range(2,g) if g % d == 0 and all(w % d for w in spec)]
        for d in admissible:
            e = g//d
            for power in range(p-1):
                residue = pow(generator,power,p)
                order = (p-1)//gcd(p-1,power)
                residue_degree = e//gcd(e,power)
                assert (pow(residue,residue_degree,p) == 1) == (order % 2 == 1 and gcd(order,d) == 1)
        if p in examples:
            choices = examples[p]
            assert set(choices) <= set(admissible)
            for power in range(p-1):
                order = (p-1)//gcd(p-1,power)
                assert (order == 1) == all(order % 2 == 1 and gcd(order,d) == 1 for d in choices)


if __name__ == "__main__":
    primes = list(primerange(7, 258))
    for p,j in ((17,2),(17,4),(31,3),(37,2),(37,6)):
        check_laurent(p,j)
    check_subfield_degrees(primes)
    print("Bernoulli-forced odd-order support:", forced_bounds(primes))
    cases = [(p, j) for p in primes for j in range(2, (p+1)//2)
             if j <= signed_class(pow(j, -1, p), p)]
    attempts = [certify(p, j) for p, j in cases]
    print(f"{len(primes)} primes, {len(cases)} ratio classes up to inversion, "
          f"{sum(j*j % p == p-1 for p,j in cases)} involutions; "
          f"maximum {max(attempts)} auxiliary primes.")
