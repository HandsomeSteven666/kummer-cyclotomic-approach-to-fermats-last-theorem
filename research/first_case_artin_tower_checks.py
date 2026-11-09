"""Check twisted weights and the first failed lift's local depth."""

import hashlib
import json
from pathlib import Path

from flint import nmod_poly

from first_case_explicit_artin_lift_checks import first_term


ROOT = Path(__file__).resolve().parent


def check_weights(p, n):
    modulus = p**n
    q = p**(n-1)
    weights = [pow(1+p, -j, modulus) for j in range(q)]
    assert weights[0] == 1
    assert all(weights[j-1] == (1+p)*weights[j] % modulus for j in range(q))
    assert all(weights[j] % (modulus//p) == weights[j % (q//p)] % (modulus//p)
               for j in range(q))
    return q


def power_depths(p, n):
    q = p**(n-1)
    e = (p-1)*q
    depths = []
    excluded = {p**j for j in range(n)}
    for d in range(1, q):
        if d in excluded:
            continue
        depth = d
        for _ in range(n):
            assert depth != q
            depth = p*depth if depth < q else depth+e
        depths.append((depth, d))
    depths.sort()
    assert len({depth for depth, _ in depths}) == len(depths)
    assert all(depth <= n*e+q-p for depth, _ in depths)
    return depths


def local_case(p, n, k):
    modulus = p**(n+1)
    q = p**(n-1)
    x = nmod_poly([0, 1], modulus)
    phi = sum(x**(q*j) for j in range(p)).compose(x+1)
    e = phi.degree()
    cutoff = n*e+q+1
    inv = phi.reverse().inverse_series_trunc(e+1)
    # This descends from the base local field, with Kummer depth k.
    lam = (1+x)**q-1
    v = (1+lam.pow_mod(k, phi, inv)) % phi
    target = v.pow_mod(q, phi, inv)
    # Independently verify all proposed generator depths in the same ring.
    generators = []
    for expected, d in power_depths(p, n):
        generator = (1+x**d).pow_mod(p**n, phi, inv)
        depth, digit = first_term(generator-1, p, e, cutoff)
        assert depth == expected and digit
        generators.append((depth, digit, generator))
    # A true p^n power at the deepest generator tests acceptance as well.
    control = generators[-1][2]
    endings = []
    for unit in (target, control):
        for expected, basis_digit, generator in generators:
            depth, digit = first_term(unit-1, p, e, cutoff)
            assert depth >= expected
            if depth == expected:
                coefficient = digit*pow(basis_digit, -1, p) % p
                unit = unit * generator.pow_mod(p-coefficient, phi, inv) % phi
        endings.append(first_term(unit-1, p, e, cutoff)[0])
    assert endings == [n*e+q-p+k, cutoff]
    return {"p": p, "n": n, "k": k, "tested_generator_depths": len(generators),
            "obstruction_depth": endings[0], "power_control_reached_depth": endings[1]}


def main():
    weights = sum(check_weights(p, n) for p in (3, 5, 7) for n in range(2, 6))
    rows = [local_case(p, n, k) for p, n, k in (
        (5, 2, 2), (5, 3, 2), (5, 4, 2), (7, 3, 2), (7, 3, 4)
    )]
    sources = (Path(__file__).name, "FIRST_CASE_ARTIN_TOWER.md",
               "first_case_explicit_artin_lift_checks.py", "FIRST_CASE_EXPLICIT_ARTIN_LIFT.md")
    result = {"twisted_weight_checks": weights, "local_models": rows,
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT/"first_case_artin_tower_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(rows)


if __name__ == "__main__":
    main()
