"""Check the projected polynomial tests and the first uncovered exponent."""

import argparse
import hashlib
import json
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from math import isqrt, prod
from pathlib import Path

from flint import fmpz_mod_poly_ctx
from sympy import discrete_log, isprime, primitive_root


ROOT = Path(__file__).resolve().parent
P, ELL, XI, K = 163_600_181, 981_601_087, 46_656, 12_059_742


def polynomial_checks(p, ell, xi, n, m):
    assert isprime(p) and isprime(ell) and m*m+n*n == p
    assert (ell-1) % p == 0 and xi != 1 and pow(xi, p, ell) == 1
    e = (ell-1)//p
    assert e % p
    a = m*pow(n, -1, p) % p
    ring = fmpz_mod_poly_ctx(ell)
    x = ring([0, 1])

    def equation(i, sign, retention):
        j = a*i % p
        factors = {k: ring([1, pow(xi, k % p, ell)]) for k in (i, -i, j, -j)}
        numerator = factors[j]**(n*e)*factors[sign*i]**(m*e)
        denominator = factors[-j]**(n*e)*factors[-sign*i]**(m*e)
        constant = pow(xi, e*(1+sign)*m*i % p, ell) if retention else 1
        result = numerator-constant*denominator
        assert result
        if retention:
            result *= prod(factors.values())
        return result

    degrees = {}
    candidates = {}
    for label, sign, retention in (("initial", 1, False), ("fixed", 1, True),
                                   ("reciprocal", -1, True)):
        remaining = equation(1, sign, retention)
        steps = [remaining.degree()]
        if retention:
            remaining = remaining.gcd(x.pow_mod(p, remaining)+1)
            remaining //= remaining.gcd(x+1)
        else:
            remaining = remaining.gcd(x.pow_mod(ell-1, remaining)-1)
            if remaining.degree():
                remaining //= remaining.gcd(x.pow_mod(p, remaining)+1)
        steps.append(remaining.degree())
        roots = sorted(int(root) for root, multiplicity in remaining.roots()
                       if multiplicity == 1)
        assert len(roots) == remaining.degree()
        candidates[label] = roots
        second = equation(2, sign, retention)
        if p == P:
            assert all(second(root) != 0 for root in roots)
        for i in range(2, 8):
            if remaining.degree() == 0:
                break
            remaining = remaining.gcd(second if i == 2 else equation(i, sign, retention))
            steps.append(remaining.degree())
        assert remaining.degree() == 0
        degrees[label] = steps
    return degrees, candidates


def run_arithmetic(binary, pool, workers, p, k, ell, xi, g):
    e = (ell-1)//p
    modulus = p**3
    step = pow(g, -p*p*(p-k), modulus)

    def digits(value):
        return [value//p**j % p for j in range(3)]

    def chunks(mode, length, args_for):
        intervals = [(length*j//workers, length*(j+1)//workers) for j in range(workers)]

        def run(interval):
            start, stop = interval
            values = [p, g, start, stop, *args_for(start)]
            result = subprocess.run([str(binary), mode], input=" ".join(map(str, values)),
                                    text=True, capture_output=True, check=True)
            return [int(token) for token in result.stdout.split()]

        return list(pool.map(run, intervals))

    circle = chunks("circular", (p-1)//2, lambda _: [k, ell, xi])
    assert sum(row[1] for row in circle) % p == 0
    index = sum(row[2] for row in circle) % p
    symbol = pow(prod(row[0] for row in circle) % ell, e, ell)
    symbol = symbol*pow(xi, -e*index*pow(2, -1, p) % p, ell) % ell
    relative = chunks("relative", p-1,
                      lambda start: digits(step)+digits(pow(step, start, modulus)))
    total = sum(sum(digit*p**j for j, digit in enumerate(row)) for row in relative) % modulus
    return symbol, total


def small_reference(p, k, ell, xi):
    e = (ell-1)//p
    product = 1
    for i in range(1, (p+1)//2):
        eta = pow(xi, (1-i)*pow(2, -1, p) % p, ell)
        eta = eta*(1-pow(xi, i, ell))*pow(1-xi, -1, ell) % ell
        product = product*pow(eta, e*pow(i, -k, p), ell) % ell
    modulus = p**3
    relative = sum(u*pow(pow(u, p*p, modulus), k-p, modulus)
                   for u in range(1, p)) % modulus
    return product, relative


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cxx", default="g++")
    parser.add_argument("--workers", type=int, default=12)
    args = parser.parse_args()
    assert args.workers > 0
    small_gcds = {149: polynomial_checks(149, 1193, 596, 7, 10)[0],
                  593: polynomial_checks(593, 1187, 4, 8, 23)[0]}
    previous = json.loads((ROOT/"second_case_involution_descent_checks.json").read_text(
        encoding="utf-8"
    ))
    assert previous["continuous_prime_bound"] == P
    rows = previous["published_band"]["rows"]
    position = next(i for i, row in enumerate(rows) if row[0] == P)
    assert rows[position] == [P, K]
    assert K % 4 == 2
    next_prime = rows[position+1][0]
    assert isprime(P) and isprime(ELL) and isprime(next_prime)
    assert not any(isprime(p) for p in range(P+1, next_prime))
    g = int(primitive_root(P))
    with tempfile.TemporaryDirectory() as temp, ThreadPoolExecutor(args.workers) as pool:
        binary = Path(temp)/"projected.exe"
        subprocess.run([args.cxx, "-std=c++17", "-O3", "-Wall", "-Wextra",
                        str(ROOT/"second_case_projected_boundary.cpp"), "-o", str(binary)],
                       check=True)
        for p, k, ell, xi in ((149, 130, 1193, 596), (593, 22, 1187, 4)):
            assert run_arithmetic(binary, pool, args.workers, p, k, ell, xi,
                                  int(primitive_root(p))) == small_reference(p, k, ell, xi)
        print("Small circular and relative class sums checked directly.", flush=True)
        symbol, relative = run_arithmetic(binary, pool, args.workers, P, K, ELL, XI, g)
        print("Boundary arithmetic:", symbol, relative, flush=True)
        inverse = pow(g, -1, P)
        assert run_arithmetic(binary, pool, args.workers, P, K, ELL, XI, inverse) == (symbol, relative)
    assert symbol != 1 and pow(symbol, P, ELL) == 1
    assert relative % (P*P) == 0 and relative != 0
    digit = int(discrete_log(ELL, symbol, XI, order=P))
    assert 0 < digit < P and pow(XI, digit, ELL) == symbol
    print("Both primitive-root sweeps agree. Computing the polynomial gcds.", flush=True)
    degrees, candidates = polynomial_checks(P, ELL, XI, 7255, 10534)
    assert degrees == {"initial": [106734, 2, 0], "fixed": [106738, 4, 0],
                       "reciprocal": [106737, 4, 0]}
    sources = (Path(__file__).name, "second_case_projected_boundary.cpp",
               "SECOND_CASE_PROJECTED_POLYNOMIAL_TEST.md", "second_case_involution_descent_checks.json")
    certificate = {"p": P, "ell": ELL, "xi": XI, "irregular_index": K, "next_prime": next_prime,
                   "primitive_roots": [g, inverse], "square_decomposition": [7255, 10534],
                   "symbol": symbol, "symbol_digit": digit, "relative_sum_mod_p_cubed": relative,
                   "gcd_degrees": degrees, "first_constraint_roots": candidates,
                   "small_gcd_checks": small_gcds,
                   "previous_archive_rows_sha256": previous["published_band"]["sha256"],
                   "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                              for name in sources}}
    (ROOT/"second_case_projected_boundary_checks.json").write_text(
        json.dumps(certificate, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(f"D_{K} = {digit}; polynomial tests: {degrees}; next prime {next_prime}", flush=True)


if __name__ == "__main__":
    main()
