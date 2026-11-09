"""Certify projected auxiliary seeds and the dimensions they detect."""

import hashlib
import json
from pathlib import Path

from flint import fmpz_mod_poly_ctx, fq_default_ctx
from sympy import isprime, primitive_root

from verify_second_case_involution_descent import bernoulli_indices


ROOT = Path(__file__).resolve().parent


def relative_class_number_checks(p, indices):
    modulus = p**3
    g = int(primitive_root(p))
    n = p-1
    inverse_lift = pow(g, -p*p, modulus)
    chirp = [pow(inverse_lift, j*(j-1)//2, modulus) for j in range(2*n-1)]
    coefficients = [pow(g, j, p)*pow(chirp[j], -1, modulus) % modulus for j in range(n)]
    ring = fmpz_mod_poly_ctx(modulus)
    product = ring(coefficients[::-1])*ring(chirp)
    sums = {m: int(product[n-1+m])*pow(chirp[m], -1, modulus) % modulus
            for m in range(1, n, 2)}
    lifts = [pow(u, p*p, modulus) for u in range(1, p)]
    assert sums[1] % p
    assert all(value % p == 0 for m, value in sums.items() if m != 1)
    exceptional = {m: value for m, value in sums.items() if value % (p*p) == 0}
    assert set(exceptional) == {p-k for k in indices}
    assert all(exceptional.values())
    samples = sums if p < 1000 else {m: sums[m] for m in (1, 3, p-2, *exceptional)}
    for m, value in samples.items():
        assert value == sum(u*pow(w, -m, modulus)
                            for u, w in enumerate(lifts, 1)) % modulus
    return {"valuation": len(exceptional), "odd_sums_checked": len(sums),
            "direct_checks": len(samples), "exceptional_sums": exceptional,
            "sums_sha256": hashlib.sha256(json.dumps(sums).encode()).hexdigest()}


def circular_symbols(p, roots, symbol):
    inverse_two = pow(2, -1, p)
    return [None]+[symbol(roots[(1-i)*inverse_two % p]*(1-roots[i])/(1-roots[1]))
                   for i in range(1, p)]


def seed_checks(p, ell, a, root, expected_detection, polynomial=None):
    assert isprime(p) and isprime(ell)
    assert p % 4 == 1 and a*a % p == p-1
    if polynomial is None:
        degree = 1
        field = fq_default_ctx(ell, 1)
        xi = field(root)
    else:
        modulus = fmpz_mod_poly_ctx(ell)(polynomial)
        assert modulus.is_irreducible()
        degree = len(polynomial)-1
        field = fq_default_ctx(modulus=modulus, var="w")
        xi = field(root)
    assert all(pow(ell, j, p) != 1 for j in range(1, degree))
    assert (ell**degree-1) % p == 0 and xi != 1 and xi**p == 1
    e = (ell**degree-1)//p
    assert e % p
    indices = bernoulli_indices(p)
    assert indices == sorted(expected_detection)
    assert all(k % 4 != 0 or k % degree for k in indices)
    roots = [xi**i for i in range(p)]
    logs = {root: i for i, root in enumerate(roots)}
    pairs = [(i, a*i % p) for i in range(1, p)
             if i == min(i, (-i) % p, a*i % p, (-a*i) % p)]

    def symbol(value):
        return logs[value**e]

    def reordering_row(t, i):
        numerator = 1+t*roots[i]
        denominator = 1+t*roots[-i]
        if numerator == 0 or denominator == 0:
            return None
        return (symbol(numerator)-symbol(denominator)) % p

    def allowed(t, i, j):
        u, v = reordering_row(t, i), reordering_row(t, j)
        return u is not None and v is not None and (v+a*u) % p == 0

    def reordering_power(t, i):
        numerator = 1+t*roots[i]
        denominator = 1+t*roots[-i]
        if numerator == 0 or denominator == 0:
            return None
        return (numerator/denominator)**e

    def allowed_by_powers(t):
        for i in range(1, p):
            u, v = reordering_power(t, i), reordering_power(t, a*i % p)
            if u is None or v is None or v != u**(-a % p):
                return False
        return True

    candidates = [t for t in range(1, ell) if all(allowed(t, i, j) for i, j in pairs)]
    assert candidates == [t for t in range(1, ell) if allowed_by_powers(t)] == []
    eta_symbols = circular_symbols(p, roots, symbol)
    assert all(eta_symbols[i] == eta_symbols[-i] for i in range(1, p))

    def support_row(r, i):
        return (eta_symbols[(i-r) % p]-eta_symbols[(i+r) % p]) % p

    def support_power(r, i):
        numerator = roots[r]-roots[i]
        denominator = 1-roots[(r+i) % p]
        return (numerator/denominator)**e

    witnesses = hashlib.sha256()
    witness_count = 0
    for r in range(1, p):
        for sign in (1, -1):
            for i, j in pairs:
                if i in (r, p-r) or j in (r, p-r):
                    continue
                u, v = support_row(r, i), support_row(r, j)
                if (v+sign*a*u) % p:
                    x, y = support_power(r, i), support_power(r, j)
                    assert logs[x] == u and logs[y] == v and y != x**(-sign*a % p)
                    witnesses.update(f"{r} {sign} {i} {(v+sign*a*u) % p}\n".encode())
                    witness_count += 1
                    break
            else:
                raise AssertionError((p, ell, r, sign))

    detection = {k: sum(pow(i, -k, p)*eta_symbols[i] for i in range(1, (p+1)//2)) % p
                 for k in indices}
    assert detection == expected_detection and all(v for k, v in detection.items() if k % 4 == 2)
    return {"p": p, "ell": ell, "a": a, "xi": root, "e": e, "polynomial": polynomial,
            "candidates": candidates, "witness_count": witness_count,
            "witnesses_sha256": witnesses.hexdigest(), "detection": detection,
            "relative_class_number": relative_class_number_checks(p, indices)}


def missed_direction_check():
    p, ell, xi, k = 16069, 289243, 262144, 1460
    assert isprime(ell) and (ell-1) % p == 0 and xi != 1 and pow(xi, p, ell) == 1
    field = fq_default_ctx(ell, 1)
    roots = [field(xi)**i for i in range(p)]
    logs = {root: i for i, root in enumerate(roots)}
    e = (ell-1)//p
    eta_symbols = circular_symbols(p, roots, lambda value: logs[value**e])
    value = sum(pow(i, -k, p)*eta_symbols[i] for i in range(1, (p+1)//2)) % p
    assert value == 6482
    return {"p": p, "ell": ell, "xi": xi, "k": k, "symbol": value}


def main():
    rows = [
        seed_checks(149, 1193, 44, 596, {130: 133}),
        seed_checks(157, 1571, 28, 1024, {62: 4, 110: 99}),
        seed_checks(593, 1187, 77, 4, {22: 319}),
        seed_checks(16069, 1951, 1022, [348, 774, 1365], {1460: 0, 5470: 14403},
                    polynomial=[1948, 9, 0, 1]),
    ]
    sources = (Path(__file__).name, "SECOND_CASE_PROJECTED_PRIME_DESCENT.md",
               "SECOND_CASE_INVOLUTION_DESCENT.md", "verify_second_case_involution_descent.py")
    result = {"rows": rows, "missed_direction": missed_direction_check(),
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT/"second_case_projected_prime_descent_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    for row in rows:
        print(row["p"], row["ell"], row["witness_count"], row["detection"])


if __name__ == "__main__":
    main()
