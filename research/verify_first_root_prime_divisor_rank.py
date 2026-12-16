"""Cross-check the trace jets of an actual first root in cyclotomic polynomial arithmetic."""

from collections import Counter
from math import comb, factorial, gcd

from flint import fmpq, fmpq_poly, nmod_mat, nmod_poly


def residue(value, p):
    return (int(value.p) % p) * pow(int(value.q), -1, p) % p


def xs_local(label, degree, p):
    values = [-pow(label, -2, p)]
    for n in range(1, degree + 1):
        b = residue(fmpq.bernoulli(2*n), p)
        values.append((2*n-1)*b*pow(label, 2*n-2, p)*pow(factorial(2*n), -1, p))
    return nmod_poly([a % p for a in values], p)


def local_rows(p, i, j, limit):
    """Use the Laurent coefficients, independent of the exact norm recurrence below."""
    g = (p-1)//2
    degree = 3*limit+1
    xi, xj = (xs_local(label, degree, p) for label in (i, j))
    delta, total = xi-xj, xi+xj
    cutoff = nmod_poly([0]*(degree+1) + [1], p)
    delta_power = nmod_poly([1], p)
    delta_square = delta*delta % cutoff
    rows = []
    for m in range(1, limit+1):
        delta_power = delta_power*delta_square % cutoff
        odd_power = delta_power*total % cutoff
        even, odd = [], []
        # Coefficients of t^m c_m(x(W)), t=W^2, without the label scaling.
        data = {0: -pow(m, -1, p)}
        for s in range(2*m+2):
            w = 2*m+2*s
            b = residue(fmpq.bernoulli(w), p)
            data[m+s] = 2*b*pow(factorial(2*m)*w*factorial(2*s), -1, p) % p
        for k in range(1, g+1):
            e = o = 0
            for pos, c in data.items():
                scale = c*pow(k, 2*(pos-m), p) % p
                if pos <= 3*m:
                    e += scale*int(delta_power[3*m-pos])
                o += scale*int(odd_power[3*m+1-pos])
            even.append(g*e % p)
            odd.append(-m*g*o % p)
        rows.extend((even, odd))
    return rows


def exact_rows(p, i, j, limit):
    g = (p-1)//2
    modulus = fmpq_poly([1]*p)
    one = fmpq_poly([1])
    x = fmpq_poly([0, 1])
    labels = []
    for k in range(1, g+1):
        divisor = 2-x**k-x**(p-k)
        unit, inverse, _ = divisor.xgcd(modulus)
        assert unit == one
        labels.append(inverse % modulus)
    xi, xj = labels[i-1], labels[j-1]
    delta, total, product = xi-xj, xi+xj, xi*xj % modulus
    nmax = 2*limit+1
    root_sum = [fmpq_poly() for _ in range(nmax+1)]
    for sign in (-1, 1):
        derivatives = [one, sign*delta]
        for n in range(2, nmax+1):
            value = ((sign*delta-p*(n-1)*total)*derivatives[n-1]
                     - p**2*(n-1)*(n-2)*product*derivatives[n-2])
            derivatives.append(value % modulus)
        for n in range(1, nmax+1):
            root_sum[n] += derivatives[n]
    rows = [[] for _ in range(2*limit)]
    for xk in labels:
        H = [one] + [xk*a % modulus for a in root_sum[1:]]
        log = [fmpq_poly()]
        for n in range(1, nmax+1):
            value = H[n]
            for b in range(1, n):
                value = value - comb(n-1, b)*H[b]*log[n-b]
            value = value % modulus
            log.append(value)
            if n >= 2:
                trace = (p*value[0]-sum(value.coeffs())) / 2
                assert trace.q == 1
                coefficient = trace/factorial(n)
                if n % 2:
                    coefficient /= p
                rows[n-2].append(residue(coefficient, p))
    return rows


def predicted_count(p, i, j, limit):
    non_involution = (i*i+j*j) % p != 0
    return sum(residue(fmpq.bernoulli(6*m), p) != 0 for m in range(1, limit+1)) + (
        sum(residue(fmpq.bernoulli(6*m+2), p) != 0 for m in range(1, limit+1))
        if non_involution else 0)


if __name__ == "__main__":
    entries = 0
    for p in (11, 13, 17, 19, 23, 29, 31, 37):
        g, m = (p-1)//2, (p-5)//6
        for j in range(2, g+1):
            local = local_rows(p, 1, j, m)
            assert local == exact_rows(p, 1, j, m), (p, j)
            assert max(Counter(local[0]).values()) <= 3
            matrix = nmod_mat([[1]*g, *local], p)
            assert matrix.rank() >= 1 + predicted_count(p, 1, j, m)
            entries += 2*m*g
    print("Exact cyclotomic trace entries matched:", entries)
    p = 421
    g, m = (p-1)//2, (p-5)//6
    irregular = [w for w in range(2, p-1, 2) if not residue(fmpq.bernoulli(w), p)]
    assert irregular == [240] and gcd(g, 120) == 30
    j = next(k for k in range(2, g+1) if pow(k, 240, p) == 1 and (k*k+1) % p)
    count = predicted_count(p, 1, j, m)
    assert count == 137
    rank = nmod_mat([[1]*g, *local_rows(p, 1, j, m)], p).rank()
    assert j == 12 and rank == 139
    print("p=421, label ratio, analytic bound, actual rank minus one:", j, count, rank-1)
