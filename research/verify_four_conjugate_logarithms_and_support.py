"""Check mixed-label cyclotomic logarithms, exact minors, and the three-prime example."""
from functools import lru_cache
from itertools import combinations, product
from math import comb, gcd, isqrt

from flint import fmpz_mat
import sympy as sp

from verify_inverse_teichmuller_cofactor import cyclic_product
from verify_true_cofactor_cusp_corrections import lift_root, valuation, wild_unit_root


def minors():
    t, a, b = sp.symbols("t a b", nonzero=True)
    w = -sp.coth(t/2)
    first = sp.series(w, t, 0, 10).removeO()
    third = sp.series(w**3-w, t, 0, 8).removeO()

    def row(k):
        return [first.coeff(t, k)*(a**k-b**(k+1)/a),
                third.coeff(t, k)*(a**k-b**(k+3)/a**3)]

    common = (a*a-b*b)**2 / a**4
    values = [common*(79*a**4+58*a*a*b*b+79*b**4)/226800,
              -common*(a*a+b*b)*(19*a**4-2*a*a*b*b+19*b**4)/907200]
    for k, expected in zip((3, 5), values):
        assert sp.factor(sp.Matrix([row(1), row(k)]).det() - expected) == 0
    tests = 0
    for p in sp.primerange(11, 140):
        for a0, b0 in combinations(range(1, (p+1)//2), 2):
            x, y = a0*a0, b0*b0
            v = 79*x*x + 58*x*y + 79*y*y
            w0 = (x+y)*(19*x*x-2*x*y+19*y*y)
            assert v % p or w0 % p
            tests += 1
    return tests


@lru_cache(None)
def log_column(p, a, z, prec):
    """Power series in Q_p[X]/Phi_p, using no character or endpoint expansion."""
    mod = p**prec
    limit = 2*prec+3
    work = mod * p**4
    # p*w_a = -p - 2*sum(j*zeta^(aj)); z is a multiple of p.
    base = [0]*p
    base[0] = -z
    for j in range(1, p):
        base[(a*j) % p] = -2*(z//p)*j
    square = cyclic_product(base, base, work)
    power = base
    total = [0]*(p-1)
    for k in range(1, limit+1, 2):
        den = k
        while den % p == 0:
            den //= p
        scale = k//den
        inverse = pow(den, -1, mod)
        for i in range(p-1):
            coefficient = (power[i]-power[-1]) % work
            assert coefficient % scale == 0
            total[i] = (total[i] + (coefficient//scale)*inverse) % mod
        power = cyclic_product(power, square, work)
    assert (limit+1)*(p-3) >= prec*(p-1)
    return total


def mixed_logs():
    count = 0
    for p in (11, 13, 17):
        prec = 65
        for marks in ((1,1,1,1), (1,1,1,2), (1,1,2,3),
                      (1,2,3,4), (1,1,2,2), (1,p-1,3,p-3)):
            for zs in ((p, p+p**2, p+p**4, -p+p**3),
                       (p, p**2, -2*p, p**3)):
                cols = [log_column(p, a, z, prec) for a, z in zip(marks, zs)]
                found = False
                for rows in combinations(range(p-1), 4):
                    matrix = fmpz_mat([[col[i] for col in cols] for i in rows])
                    if int(matrix.det()) % (p**prec):
                        found = True
                        break
                assert found, (p, marks, zs)
                count += 1
    return count


def support_and_labels():
    p = 11
    examples = [(9,-2,259347617), (13,-9,7535295263), (15,-7,35750963579)]
    for x, y, q in examples:
        assert gcd(x,y) == 1 and (x-y) % p == 0 and (x-y) % (p*p) != 0
        assert x**p-y**p == (x-y)*p*q
        assert q % 2 and all(q % d for d in range(3, isqrt(q)+1, 2))
        source = x * pow(y,-1,q) % q
        assert source != 1 and pow(source,p,q) == 1
        for a in range(1,p):
            target = pow(source,pow(a,-1,p),q)
            assert pow(target,a,q) == source
    tests = 0
    for a,b in combinations(range(1,p),2):
        if (a+b) % p == 0:
            continue
        for x,y in product(range(1,p), repeat=2):
            pair = ((x*pow(a,-1,p)+y*pow(b,-1,p)) % p, (x*a+y*b) % p)
            assert pair != (0,0)
            tests += 1
    return tests


def rank_columns(columns, p):
    basis = {}
    for column in columns:
        row = list(column)
        for i, bit in enumerate(row):
            if not bit:
                continue
            other = basis.get(i)
            if other is None:
                inv = pow(bit,-1,p)
                basis[i] = [x*inv % p for x in row]
                break
            for j in range(i,len(row)):
                row[j] = (row[j]-bit*other[j]) % p
    return len(basis)


def mul_series(left, right, p):
    n = len(left)
    return [sum(left[i]*right[j-i] for i in range(j+1)) % p for j in range(n)]


@lru_cache(None)
def scaled_jet(p, a, k, pole):
    """t^pole w_a^k in F_p[t]/t^(p-1), t = zeta - 1."""
    n = p-1
    # t*w_a = (1+(1+t)^a) / ((1-(1+t)^a)/t).
    bot = [-comb(a,i+1) % p for i in range(n)]
    top = [(comb(a,i) + int(i==0)) % p for i in range(n)]
    series = []
    for j in range(n):
        prev = sum(bot[i]*series[j-i] for i in range(1,j+1))
        series.append((top[j]-prev)*pow(bot[0],-1,p) % p)
    result = [1] + [0]*(n-1)
    for _ in range(k):
        result = mul_series(result,series,p)
    return ([0]*(pole-k)+result)[:n]


def five_column_cases():
    total = 0
    failed = []
    # All other partitions are triangular followed by a Vandermonde.
    # Minkowski covers 3+2 and 2+2+1 once p >= 59; check the smaller primes.
    for p in sp.primerange(11,59):
        h = (p-1)//2
        for case in ((3,2),(2,2,1)):
            pole = 2*case[0]-1
            for b in range(2,h+1):
                for c in ([0] if len(case)==2 else range(2,h+1)):
                    if c==b:
                        continue
                    marks = (1,b,c)[:len(case)]
                    cols = [scaled_jet(p,a,2*j+1,pole)
                            for a,m in zip(marks,case) for j in range(m)]
                    total += 1
                    if rank_columns(cols,p) != 5:
                        failed.append((p,case,marks))
    return total, failed


def compression():
    count = 0
    for p in (127, 131, 151, 257, 727):
        for marks, weights in (((1, 7, 13, 17, 23), (1,1,1,1,1)),
                               ((1,9,14), (3,3,1)),
                               ((2,5,12), (5,1,1))):
            def objective(c):
                vals = [(c*a) % p for a in marks]
                return sum(b*min(x,p-x) for x,b in zip(vals,weights))
            c = min(range(1,p),key=objective)
            assert objective(c) < p-1
            count += 1
    return count


def cusp_selector(p, value, modulus):
    total = sum(pow(value, j, p * modulus) for j in range(p))
    if modulus % p == 0:
        assert total % p == 0
        average = total // p
    else:
        average = total * pow(p, -1, modulus)
    return (1 - pow(1 - average, 4, modulus)) % modulus


def rational_companion(p, m, v, central, b, t, modulus):
    d = (p - 1) // 2
    exponent = 6 * p**2
    epsilon = -v * pow(m, -1, modulus) % modulus
    y = central * pow(-m * v, -d, modulus) % modulus
    side = pow(b, exponent, modulus)
    factor = side * pow(side + pow(t, 2 * exponent, modulus), -1, modulus)
    selector = cusp_selector(p, epsilon, modulus)
    selector *= cusp_selector(p, pow(epsilon, p, modulus * p), modulus)
    return (1 + (y - 1) * selector * factor) % modulus


def companion_cusps():
    wild = 0
    marked = 0
    for p in (11, 13, 17):
        for h in (3, 4, 6):
            precision = 4 * h + 5
            modulus = p**precision
            t = p**h
            base = wild_unit_root(1 + t**p, p, precision + 3)
            m = wild_unit_root(1 + t, p, precision + 2)
            minus_v = wild_unit_root(base - t, p, precision + 2)
            avg = sum(pow(base, j, modulus * p**3) for j in range(p)) // p
            central = wild_unit_root(avg, p, precision)
            z = rational_companion(p, m, -minus_v, central, -base, t, modulus)
            assert valuation(z - 1, p, precision) == 2 * h - 1
            wild += 1
        q = next(int(q) for q in sp.primerange(2*p, 12*p) if q % p == 1)
        for w in (1, 2, 3):
            precision = 6 * w + 5
            modulus = q**precision
            t = q**w
            first = next(i for i in range(2, q) if pow(i, p, q) == 1)
            root = lift_root(1, first, p, q, precision)
            marks = [pow(root, j, modulus) for j in range(p)]
            base = lift_root(1 + t**p, 1, p, q, precision)
            m = lift_root(1 + t, 1, p, q, precision)
            minus_v = lift_root(base - t, 1, p, q, precision)
            avg = sum(pow(base, j, modulus) for j in range(p)) * pow(p, -1, modulus)
            unit = lift_root(avg, 1, p, q, precision)
            for e, epsilon in enumerate(marks):
                v = -epsilon * minus_v
                for r, rho in enumerate(marks):
                    central = rho * unit
                    z = rational_companion(p, m, v, central, -base, t, modulus)
                    if e or not r:
                        assert z % q == 1
                    else:
                        x_num = p * central * (m + v)
                        assert x_num % t == 0
                        x = (x_num // t) * pow(2, -1, modulus) % modulus
                        assert valuation(x - rho, q, precision) == 2 * w
                        assert valuation(z - rho, q, precision) == 2 * w
                        px = sum(pow(x, j, modulus) for j in range(p))
                        pz = sum(pow(z, j, modulus) for j in range(p))
                        assert (3*p*px - (2*p-1)*pz) % q**(4*w) == 0
                    marked += 1
    return wild, marked


if __name__ == "__main__":
    print("Exact 2+2 minors / distinct mark pairs:", minors())
    print("Four independent logarithms via cyclotomic arithmetic:", mixed_logs())
    print("Three prime representations and two-mark residue tests:", support_and_labels())
    total, failed = five_column_cases()
    assert total == 2778 and not failed
    print("Five-column modular tests and failures:", total, failed)
    print("Mark compression examples:", compression())
    print("Rational companion, wild depths and marked cusp data:", companion_cusps())
