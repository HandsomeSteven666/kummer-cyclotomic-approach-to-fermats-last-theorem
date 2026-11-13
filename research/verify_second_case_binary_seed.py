"""Certify p-th power residue symbols at small primes with large residue degree."""

import argparse
import json
from pathlib import Path

import numpy as np
from flint import nmod_poly
from sympy import factorint, isprime, n_order, primitive_root


def add_shift(a, shift, p, mask):
    return a ^ ((a << shift) & mask) ^ (a >> (p - shift))


def binary_power(p, e):
    """(1+X)^e in F_2[X]/(X^p-1), as a bit vector."""
    power, shift, mask = 1, 1, (1 << p) - 1
    for bit in reversed(bin(e)[2:]):
        if bit == "1":
            power = add_shift(power, shift, p, mask)
        shift = 2 * shift % p
    return np.unpackbits(np.frombuffer(power.to_bytes((p+7)//8, "little"), dtype=np.uint8),
                         bitorder="little")[:p]


def cyclic_mul(a, b, p):
    raw = a * b
    return raw.truncate(p) + raw.right_shift(p)


def poly(a):
    return nmod_poly(a.tolist(), 2)


def word(a, p):
    w = bytes(map(int, a.coeffs()))
    return w + bytes(p - len(w))


def symbols(p, verbose=False):
    f = int(n_order(2, p))
    assert f % 2 == 1
    e, rem = divmod((1 << f) - 1, p)
    assert rem == 0 and e % p != 0
    g = int(primitive_root(p))
    b = (p - 1) // f
    orbit = np.empty(f, dtype=np.int64)
    a = 1
    for i in range(f):
        orbit[i] = a
        a = 2 * a % p
    assert a == 1

    # Discard X=1; then cut the primitive-root components using traces.
    selector = np.ones(p, dtype=np.uint8)
    selector[0] = 0
    S = poly(selector)
    choices = []
    for j in range(b):
        r = pow(g, j, p)
        v = np.zeros(p, dtype=np.uint8)
        v[r * orbit % p] = 1
        candidate = cyclic_mul(S, poly(v), p)
        if candidate:
            S = candidate
            choices.append(j)
    assert S and S(1) == 0
    if verbose:
        print(f"p={p}, f={f}: selector completed", flush=True)
    C = binary_power(p, e)
    if verbose:
        print(f"p={p}, f={f}: power completed", flush=True)

    # For each multiplier r, the shift identity certifies the symbol on
    # every primitive root selected by S. No root polynomial is needed.
    base = word(S, p)
    doubled = base + base[:-1]
    exponents = np.arange(p, dtype=np.int64)
    digits = []
    for j in range(b // 2):
        r = pow(g, j, p)
        P = poly(C[pow(r, -1, p) * exponents % p])
        projected = word(cyclic_mul(S, P, p), p)
        shift = doubled.find(projected)
        assert 0 <= shift < p
        digits.append((-shift) % p)
    residues = {}
    for k in range(f+1, p-2, 2*f):
        D = 0
        for j, digit in enumerate(digits):
            r = pow(g, j, p)
            D += pow(r, -k, p) * (digit - e % p * r * pow(2, -1, p))
        residues[k] = f * D % p
    return {"p": p, "degree": f, "index": b, "generator": g, "trace_ones": choices,
            "fermat_quotient": e % p, "orbit_digits": digits, "fourier_symbols": residues}


def verify_direct(row):
    """Independent computation in a small degree-f field."""
    from flint import fq_default_ctx

    p, f, b, g = (row[k] for k in ("p", "degree", "index", "generator"))
    field = fq_default_ctx(2, f)
    e = ((1 << f) - 1) // p
    # Sample deterministically from the polynomial basis, including sums.
    theta = field.gen()
    xi = next(x for j in range(1, 2**min(f, 10))
              if (x := sum((theta**i for i in range(j.bit_length()) if (j >> i) & 1), field(0))**e) != 1)
    T = [xi**i for i in range(p)]
    assert len(set(T)) == p
    for w in range(b):
        root = T[pow(g, w, p)]
        traces = []
        for j in range(b):
            x = root**pow(g, j, p)
            tr = sum((x**(1 << k) for k in range(f)), field(0))
            assert tr == 0 or tr == 1
            if tr == 1:
                traces.append(j)
        if traces == row["trace_ones"]:
            assert [root**digit for digit in row["orbit_digits"]] == [
                (1 + root**pow(g, j, p))**e for j in range(b // 2)]
            break
    else:
        raise AssertionError("No primitive root has the indicated traces")


def trace_factor(p, ell, f, g):
    """Select a cyclotomic factor using traces instead of generic factoring."""
    full = nmod_poly([1]*p, ell)
    orbit = np.empty(f, dtype=np.int64)
    a = 1
    for j in range(f):
        orbit[j] = a
        a = ell*a % p
    assert a == 1
    modulus = full
    for j in range((p-1)//f):
        if modulus.degree() == f:
            break
        v = np.zeros(p, dtype=np.uint8)
        v[pow(g,j,p)*orbit % p] = 1
        trace = nmod_poly(v.tolist(), ell) % modulus
        for c in range(ell):
            part = modulus.gcd(trace-c)
            if part.degree() > 0:
                modulus = part
                break
    assert modulus.degree() == f and full % modulus == 0
    return modulus


def log_setup(xi, p, modulus):
    from math import isqrt

    m = isqrt(p)+1
    t = xi**0
    baby = {}
    for i in range(m):
        baby[bytes(map(int, t.coeffs()))] = i
        t = (t*xi) % modulus
    assert len(baby) == m
    return baby, m, xi.pow_mod(p-m, modulus), modulus


def log_symbol(u, data, p):
    baby, m, giant, modulus = data
    for j in range(m):
        key = bytes(map(int, u.coeffs()))
        if key in baby:
            return (baby[key]+j*m) % p
        u = (u*giant) % modulus
    raise AssertionError("Symbol outside the p-th roots")


def quotient_power(base, modulus, p, ell, f, radix=2):
    """Raise base to floor(ell^f/p) using O(log f) Frobenius maps."""
    low_indices = np.arange(modulus.degree(), dtype=np.int64)

    def frobenius(value, residue):
        coeffs = np.array([int(c) for c in value.coeffs()], dtype=np.uint8)
        v = np.zeros(p, dtype=np.uint8)
        v[low_indices[:len(coeffs)]*residue % p] = coeffs
        return nmod_poly(v.tolist(), ell) % modulus

    def power(n):
        if n == 0:
            return nmod_poly([1], ell), 1
        Y, r = power(n//radix)
        c, rr = divmod(r**radix, p)
        value = Y.pow_mod(r**(radix-1), modulus)
        for j in range(1, radix):
            part = frobenius(Y, pow(r, j, p)).pow_mod(r**(radix-1-j), modulus)
            value = (value*part) % modulus
        if c:
            value = (value * base.pow_mod(c, modulus)) % modulus
        tail = n % radix
        if tail:
            c, rr = divmod(ell**tail*rr, p)
            value = frobenius(value, pow(ell, tail, p))
            if c:
                value = (value * base.pow_mod(c, modulus)) % modulus
        return value, rr

    Y, r = power(f)
    assert r == 1
    return Y


def circular_value(p, ell, f, g, k, modulus):
    """The product in formula (4) of SECOND_CASE_LARGE_RESIDUE_SEEDS.md."""
    X = nmod_poly([0, 1], ell)
    prod = nmod_poly([1], ell)
    half = pow(2, -1, p)
    for j in range((p-1)//(2*f)):
        r = pow(g, j, p)
        center = X.pow_mod(-r*half % p, modulus)
        factor = ((1-X.pow_mod(r, modulus))*center) % modulus
        assert factor
        prod = (prod*factor.pow_mod(f*pow(r, -k, p) % p, modulus)) % modulus
    return prod


def verify_odd_seed(p, ell, k, double_check=False):
    import hashlib
    from verify_second_case_involution_descent import bernoulli_indices
    from verify_second_case_sparse_dilation_seed import relative_sum

    f, g = int(n_order(ell, p)), int(primitive_root(p))
    assert isprime(p) and isprime(ell) and 2 < ell < 256
    assert 1 < f and f % 2 == 1 and (k-1) % f == 0 and k % f != 0
    assert pow(ell, f, p) == 1 and all(pow(ell, f//q, p) != 1 for q in factorint(f))
    assert tuple(bernoulli_indices(p)) == (k,)
    relative = relative_sum(p, k)
    assert relative % (p*p) == 0 and relative != 0
    M = trace_factor(p, ell, f, g)
    e = (ell**f-1)//p
    assert e % p
    X = nmod_poly([0, 1], ell)
    log = log_setup(X, p, M)
    b = (p-1)//f

    def poly_symbol(poly):
        y = quotient_power(poly, M, p, ell, f)
        if f < 400:
            assert y == poly.pow_mod(e, M)
        elif double_check:
            assert y == quotient_power(poly, M, p, ell, f, radix=3)
        d = log_symbol(y, log, p)
        assert X.pow_mod(d, M) == y
        return d

    def circ_symbol(k):
        return poly_symbol(circular_value(p, ell, f, g, k, M))

    target = circ_symbol(k)
    assert target
    regular = circ_symbol(f+1 if k != f+1 else 3*f+1)
    assert regular
    print(f"p={p}, ell={ell}, f={f}: both circular symbols checked", flush=True)

    # At the integer start all odd symbols are zero, since f does not
    # divide the only irregular weight. The two reorders must have odd
    # symbol zero; the original pair must have unnormalized odd symbol e.
    def odd(r):
        c = (1+r*X.pow_mod(p-1, M)) % M
        assert c
        d, u, _ = c.xgcd(M)
        assert d == 1
        poly = ((1+r*X)*u) % M
        return poly_symbol(poly)

    odd_values = {}
    inv = pow(p, -1, ell-1)
    rows = []
    for a in range(2, ell-1):
        c = (1-a) % ell
        if not a <= c < ell-1 or a*c % ell == 1:
            continue
        s,t,u = (pow(v,inv,ell) for v in (a*pow(c,-1,ell) % ell, -pow(c,-1,ell) % ell, -pow(a,-1,ell) % ell))
        for r,want in ((t,0),(u,0),(s,e%p)):
            if r not in odd_values:
                odd_values[r] = odd(r)
                ri = pow(r,-1,ell)
                other = (2*e-odd_values[r]) % p
                assert ri not in odd_values or odd_values[ri] == other
                odd_values[ri] = other
            if odd_values[r] != want:
                rows.append({"a":a,"b":c,"ratio":r,"expected":want,"actual":odd_values[r]})
                break
        else:
            raise AssertionError(f"Unresolved pair {(a,c)}")
    return {"p":p,"ell":ell,"degree":f,"index":b,"irregular_weight":k,"generator":g,
            "fermat_quotient":e%p,"target_symbol":target,"regular_symbol":regular,
            "regular_weight":f+1 if k != f+1 else 3*f+1,"relative_sum_mod_p_cubed":relative,
            "factor_sha256":hashlib.sha256(bytes(map(int,M.coeffs()))).hexdigest(),"excluded_pairs":rows}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("primes", nargs="*", type=int, default=[631, 3664249])
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--odd", action="store_true")
    parser.add_argument("--double-check", action="store_true")
    args = parser.parse_args()
    rows = []
    if args.odd:
        for p,ell,k in [(11743,11,9580),(357787,23,16264)]:
            row = verify_odd_seed(p,ell,k,args.double_check)
            rows.append(row)
            print(json.dumps(row, ensure_ascii=False), flush=True)
        if args.write:
            path = Path(__file__).with_name("second_case_large_residue_seed_checks.json")
            path.write_text(json.dumps(rows, indent=2)+"\n", encoding="utf-8", newline="\n")
        return
    for p in args.primes:
        assert isprime(p)
        row = symbols(p, verbose=True)
        assert all(pow(2, row["degree"] // q, p) != 1 for q in factorint(row["degree"]))
        if p < 1000:
            verify_direct(row)
        rows.append(row)
        print(json.dumps(row, ensure_ascii=False), flush=True)
    if args.write:
        path = Path(__file__).with_name("second_case_binary_seed_checks.json")
        path.write_text(json.dumps(rows, indent=2) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
