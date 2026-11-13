"""Verify the slope tables, quadratic norms, and a single-prime descent."""

import json
from math import isqrt
from pathlib import Path

from flint import nmod_poly
from sympy import divisors, isprime, n_order, primitive_root, symbols, expand

from verify_second_case_binary_seed import (
    circular_value, log_setup, log_symbol, quotient_power, trace_factor,
)
from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_sparse_dilation_seed import relative_sum


def slopes(ell):
    generator = int(primitive_root(ell))
    log = {pow(generator, j, ell): j for j in range(ell-1)}
    rows = []
    for a in range(2, ell-1):
        c = (1-a) % ell
        if not a <= c < ell-1 or a*c % ell == 1:
            continue
        values = (-a*pow(c, -1, ell) % ell, pow(c, -1, ell), pow(a, -1, ell))
        indices = tuple(min(log[v], -log[v] % (ell-1)) for v in values)
        rows.append((a, c, indices))
    return rows


def check_slope_tables():
    expected = {
        3: [],
        5: [(3, 3, (2, 1, 1))],
        7: [(4, 4, (3, 2, 2))],
        11: [(3, 9, (3, 4, 2)), (4, 8, (4, 3, 2)), (5, 7, (2, 3, 4)), (6, 6, (5, 1, 1))],
        13: [(3, 11, (3, 5, 4)), (5, 9, (5, 4, 3)), (6, 8, (4, 3, 5)), (7, 7, (6, 1, 1))],
        19: [(3, 17, (6, 8, 5)), (4, 16, (7, 4, 2)), (5, 15, (4, 7, 2)),
             (6, 14, (2, 7, 4)), (7, 13, (8, 5, 6)), (9, 11, (5, 6, 8)), (10, 10, (9, 1, 1))],
    }
    assert not slopes(2)
    for ell, rows in expected.items():
        assert slopes(ell) == rows
    assert slopes(23)[0] == (3, 21, (8, 9, 6))
    return expected


def check_formal_obstruction():
    A, B, e = symbols("A B e")
    c = (B-1)/2
    v10 = c-A*A-A-1
    even = [1, A**3-v10, A*A, -1, A, A*v10, 0, 0, 1, 0, v10, A-1]
    odd = [0, -2*e, -e, -2*e, 0, -e, -e, 0, 0, -e, 0, 0]
    even += even[-2:0:-1]
    odd += [-v for v in odd[-2:0:-1]]
    for d in divisors(22):
        multiplier = {1: 1, 2: A, 11: B, 22: A*B}[d]
        for a in range(22//d):
            for profile, m in ((even, multiplier), (odd, d)):
                assert expand(sum(profile[(a+j*22//d) % 22] for j in range(d))
                              - m*profile[a*d % 22]) == 0
    generator = int(primitive_root(23))
    log = {pow(generator, j, 23): j for j in range(22)}
    indices = [log[r] for r in (-3*pow(21,-1,23)%23, pow(21,-1,23), pow(3,-1,23))]
    assert [even[i] for i in indices] == [1, 0, 0]
    assert [odd[i] for i in indices] == [0, -e, -e]


def quadratic_norm(p, ell):
    """Find a generator of a power of the split prime by 2D lattice reduction."""
    c = (p+1)//4

    def norm(v):
        a, b = v
        return a*a+a*b+c*b*b

    def shortest(x, y):
        while True:
            if norm(x) > norm(y):
                x, y = y, x
            a, b = x
            u, v = y
            twice_dot = 2*a*u+a*v+b*u+2*c*b*v
            d = norm(x)
            q = (twice_dot+d)//(2*d)
            if q == 0:
                return x
            y = u-q*a, v-q*b

    roots = [r for r in range(ell) if (r*r-r+c) % ell == 0]
    assert len(roots) == 2
    r, modulus = roots[0], 1
    for d in range(1, p):
        if d > 1:
            correction = -(r*r-r+c)//modulus * pow(2*r-1, -1, ell) % ell
            r += correction*modulus
        modulus *= ell
        assert (r*r-r+c) % modulus == 0
        a, b = shortest((modulus, 0), (-r, 1))
        if norm((a, b)) == modulus:
            return d, 2*a+b, b
    raise AssertionError("No principal power below p")


def check_field(p, ell, indices):
    assert isprime(p) and isprime(ell)
    f = int(n_order(ell, p))
    g = int(primitive_root(p))
    M = trace_factor(p, ell, f, g)
    X = nmod_poly([0, 1], ell)
    log = log_setup(X, p, M) if ell < 256 else None
    e = (ell**f-1)//p
    result = {}
    for k in indices:
        assert (k-1) % f == 0 and f % 2 == 1
        V = circular_value(p, ell, f, g, k, M)
        if log is None:
            value = V.pow_mod(e, M)
            result[k] = next(j for j in range(p) if X.pow_mod(j, M) == value)
            continue
        value = quotient_power(V, M, p, ell, f)
        if f < 2000:
            assert V.pow_mod(e, M) == value
        result[k] = log_symbol(value, log, p)
    return result


def main():
    slope_rows = check_slope_tables()
    check_formal_obstruction()
    norm_rows = []
    for p, ell in [(11, 3), (3511, 2), (20771, 5), (491531, 7), (67, 19), (7, 347)]:
        d, a, b = quadratic_norm(p, ell)
        assert p % 4 == 3 and p >= 7 and a % 2 == b % 2
        assert a*a+p*b*b == 4*ell**d and b % ell and d % p
        f = int(n_order(ell, p))
        e = (pow(ell, f, p*p)-1)//p
        k = (p+1)//2
        digit = check_field(p, ell, [k])[k]
        assert (digit != 0) == (b % p != 0)
        assert (b % p != 0) == (p != 7)
        row = {"p": p, "ell": ell, "f": f, "k": k, "e_mod_p": e, "d": d,
               "a": str(a), "b": str(b), "b_mod_p": b % p, "field_digit": digit}
        norm_rows.append(row)
        print(p, ell, d, b % p, digit, flush=True)
    p, ell, k, k0 = 3083, 7, 1450, 24
    f = int(n_order(ell, p))
    assert bernoulli_indices(p) == [k] and k % f != 0
    digits = check_field(p, ell, [k, k0])
    assert all(digits.values()) and (pow(2,k0,p), pow(3,k0,p)) != (2,1)
    descent = {"p": p, "ell": ell, "f": f, "k": k, "k0": k0,
               "digits": digits, "relative_sum_mod_p_cubed": relative_sum(p,k)}
    result = {"slope_rows": slope_rows, "quadratic_norms": norm_rows, "descent": descent}
    path = Path(__file__).with_name("second_case_even_distribution_checks.json")
    path.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print("Checked both distribution profiles and the 3083 descent inputs.")


if __name__ == "__main__":
    main()
