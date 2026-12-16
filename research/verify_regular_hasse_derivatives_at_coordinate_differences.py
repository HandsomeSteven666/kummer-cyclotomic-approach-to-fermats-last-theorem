"""Check marked residue symbols, two-centre interpolation, and the wild degree bound."""

from math import comb
from sympy import isprime, primerange
from verify_fermat_equal_coordinate_radicals import split_data


def hasse(coefficients, j, x, p):
    return sum(v * comb(i, j) * pow(x, i-j, p)
               for i, v in enumerate(coefficients) if i >= j) % p


def rank(rows, p):
    pivots = {}
    for original in rows:
        row = original[:]
        for i in range(len(row)):
            if not row[i]:
                continue
            if i not in pivots:
                inv = pow(row[i], -1, p)
                pivots[i] = [c*inv % p for c in row]
                break
            t = row[i]
            row = [(a-t*b) % p for a, b in zip(row, pivots[i])]
    return len(pivots)


def check_centres():
    tested = 0
    for p in primerange(7, 100):
        h = (p-1)//2
        js = list(range(3, h+1, 2))
        for b in range(1, p):
            rows = [[0 if i < j else comb(i, j)*pow(x, i-j, p) % p
                     for i in range(h+2)] for j in js for x in (0, b)]
            assert rank(rows, p) == 2*len(js)
            tested += 1
    return tested


def log_degree(p):
    # Q=g' satisfies Q'=Q-Q², with Q(0)=2.
    q = [2]
    for n in range(p-3):
        q.append((q[n]-sum(q[i]*q[n-i] for i in range(n+1)))
                 * pow(n+1, -1, p) % p)
    return 1+max(i for i, value in enumerate(q) if value)


def check_symbols(p, q):
    exponent, _, values = split_data(p, q)
    coeffs = [0]*p
    # The indicator for a single x=a is 1-(X-a)^(p-1).
    for a, value in enumerate(values):
        coeffs[0] += value
        for i in range(p):
            coeffs[i] -= value*comb(p-1, i)*pow(-a, p-1-i, p)
    coeffs = [v % p for v in coeffs]
    assert coeffs[-1] == coeffs[-2] == 0
    count = 0
    for m in range(p):
        for k in range(2, p-2, 2):
            moment = sum(pow(u, k-1, p)*values[(m+u) % p]
                         for u in range(1, p))
            assert -moment % p == hasse(coeffs, p-k, m, p)
            count += 1
    old_marks = [m for m in range(p) if not values[m] and not hasse(coeffs, 1, m, p)]
    return count, [(m, hasse(coeffs, 3, m, p)) for m in old_marks]


if __name__ == "__main__":
    primes = list(primerange(7, 300))
    assert all(log_degree(p) >= (p+1)//2 for p in primes)
    print("Truncated logarithm degree checks:", len(primes))
    print("Two-centre ranks with all odd orders in the window:", check_centres())
    total = 0
    for p, q in ((13, 53), (37, 11471), (59, 11447), (157, 958957)):
        if pow(2, (q-1)//p, q) != 1:
            continue
        count, marks = check_symbols(p, q)
        total += count
    print("Actual finite-field character and derivative identities:", total)
    p = 13
    for a in range(2, 100000, 2):
        q = 1+a*p*p
        if not isprime(q) or pow(2, (q-1)//p, q) != 1:
            continue
        _, marks = check_symbols(p, q)
        if marks and all(value for _, value in marks):
            print("Old zero and first derivative, new third derivative:", p, q, marks)
            break
    else:
        raise AssertionError("missing marked-prime certificate")
