"""Verify the small-prime norm classifications and concrete circular symbols."""

import hashlib
import json
from math import gcd
from pathlib import Path

from flint import fmpz_mod_poly_ctx, fq_default_ctx
from sympy import isprime, n_order

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_projected_prime_descent import circular_symbols


ROOT = Path(__file__).resolve().parent


def candidates(ell, exponent):
    inverse = pow(exponent, -1, ell-1)
    for a in range(2, ell-1):
        b = (1-a) % ell
        if a > b or b in (0, 1, ell-1) or a*b % ell == 1:
            continue
        s = pow(a*pow(b, -1, ell) % ell, inverse, ell)
        t = pow(-pow(b, -1, ell) % ell, inverse, ell)
        u = pow(-pow(a, -1, ell) % ell, inverse, ell)
        yield a, b, (s, t, u)


def obstruction(ell, ratios):
    s, t, u = ratios
    if s == 1:
        return [0], "diagonal"
    orders = [int(n_order(v, ell)) for v in ratios]
    if ell == 11:
        chosen = [j for j, order in enumerate(orders) if order == 10]
        assert len(chosen) == 2
        pairs = [{ratios[j], pow(ratios[j], -1, ell)} for j in chosen]
        assert len(pairs[0] | pairs[1]) == 4
        return chosen, "phi5"
    assert ell == 13
    j = next(j for j in (1, 2) if orders[j] in (4, 6))
    return [j], "phi4" if orders[j] == 4 else "phi3"


def check_classifications():
    classifications = {}
    expected = {5: [(3, 3)], 7: [(4, 4)], 11: [(3, 9), (4, 8), (5, 7), (6, 6)],
                13: [(3, 11), (5, 9), (6, 8), (7, 7)]}
    for ell, pairs in expected.items():
        counts = {}
        for exponent in range(1, ell-1):
            if gcd(exponent, ell-1) != 1:
                continue
            rows = list(candidates(ell, exponent))
            assert [(a, b) for a, b, _ in rows] == pairs
            counts[exponent] = [obstruction(ell, ratios)[1] for _, _, ratios in rows]
        classifications[ell] = counts
    return classifications


def check_seed(ell, p, f, k, expected_detection, sparse_modulus):
    assert isprime(p) and isprime(ell) and ell != p and int(n_order(ell, p)) == f > 1
    e = (ell**f-1)//p
    assert e % p and k % 2 == 0 and 2 <= k <= p-3
    indices = bernoulli_indices(p)
    assert k not in indices
    coefficients = [sparse_modulus.get(i, 0) for i in range(f)]+[1]
    modulus = fmpz_mod_poly_ctx(ell)(coefficients)
    assert modulus.is_irreducible()
    field = fq_default_ctx(modulus=modulus, var="w")
    xi = field.gen()**e
    assert xi != 1 and xi**p == 1
    roots = [xi**i for i in range(p)]
    logs = {root: i for i, root in enumerate(roots)}

    def symbol(value):
        return logs[value**e]

    circle = circular_symbols(p, roots, symbol)
    half = range(1, (p+1)//2)
    weights = [pow(i, -k, p) for i in half]
    detection = sum(w*circle[i] for w, i in zip(weights, half)) % p
    assert detection == expected_detection and detection

    def odd(t, i):
        return symbol((1+t*roots[i])/(1+t*roots[-i]))

    for t in range(1, ell):
        for i in half:
            assert (odd(t, i)+odd(pow(t, -1, ell), i)-2*e*i) % p == 0
    assert all(odd(1, i) == odd(ell-1, i) == e*i % p for i in half)

    checked = []
    for a, b, ratios in candidates(ell, p):
        chosen, name = obstruction(ell, ratios)
        if name == "diagonal":
            factor = 2*(pow(2, k, p)-2)
        elif name == "phi5":
            factor = pow(5, k, p)-1-2*int(0 in chosen)
        elif name == "phi4":
            factor = pow(4, k, p)-pow(2, k, p)
        else:
            factor = pow(3, k, p)-1
        weighted = 0
        for w, i in zip(weights, half):
            value = sum(symbol((1+ratios[j]*roots[i])*(1+ratios[j]*roots[-i])) for j in chosen)
            if 0 in chosen:
                value -= symbol((1-roots[i])*(1-roots[-i]))
            weighted += w*value
        assert weighted % p == factor*detection % p != 0
        odd_moments = [sum(pow(i, -1, p)*odd(ratios[j], i) for i in half) % p for j in (1, 2)]
        checked.append({"a": a, "b": b, "ratios": ratios, "test": name,
                        "odd_weight_one_moments": odd_moments, "even_value": weighted % p})
    return {"ell": ell, "p": p, "f": f, "index": k, "irregular_indices": indices,
            "detection": detection, "modulus": coefficients, "root": list(map(int, xi.to_list())),
            "branches": checked}


def main():
    rows = [
        check_seed(5, 101, 25, 26, 18, {0: 3, 1: 4, 2: 2, 3: 4, 5: 1, 6: 3}),
        check_seed(7, 37, 9, 10, 5, {0: 4, 1: 6, 3: 1, 4: 6}),
        check_seed(11, 157, 39, 40, 25, {0: 1, 1: 1}),
        check_seed(13, 103, 17, 18, 93, {0: 11, 1: 6, 2: 10}),
    ]
    sources = (Path(__file__).name, "SECOND_CASE_SMALL_PRIME_EVEN_SEED.md",
               "verify_second_case_involution_descent.py", "verify_second_case_projected_prime_descent.py")
    result = {"prime_field_classifications": check_classifications(), "seeds": rows,
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT/"second_case_small_prime_even_seed_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    for row in rows:
        print(row["p"], row["ell"], row["detection"], len(row["branches"]))


if __name__ == "__main__":
    main()
