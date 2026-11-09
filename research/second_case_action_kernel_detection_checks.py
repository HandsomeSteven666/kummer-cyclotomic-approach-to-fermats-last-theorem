"""Check the quotient prime patterns and actual shallow character symbols."""

import hashlib
import json
from math import gcd
from pathlib import Path

from flint import fmpz_mod_poly_ctx, fq_default_ctx
from sympy import divisors, primitive_root

from second_case_spectral_auxiliary_checks import irregular_indices, prime


ROOT = Path(__file__).resolve().parent


def check_group(p, a):
    d = (p - 1) // a
    generator = int(primitive_root(p))
    action = pow(generator, d, p)
    affine_checks = 0
    inertia_orbits = set()
    for x in range(p):
        inertia_orbits.add(min(x * pow(action, i, p) % p for i in range(a)))
    assert p - len(inertia_orbits) == (p - 1) - d
    for i in range(p - 1):
        multiplier = pow(action, i, p)
        f = (p - 1) // gcd(p - 1, i)
        for v in range(p):
            fixed = sum((v + multiplier*x) % p == x for x in range(p))
            trace = p*a*int(i % a == 0 and v == 0) - a*int(i % a == 0)
            assert a*(fixed - 1) == trace
            power = 0
            for _ in range(f):
                power = (v + multiplier*power) % p
            assert (power != 0) == (fixed == 0)
            affine_checks += 1

    # Use the cyclic cyclotomic coordinate modulo p(p-1). Its generator
    # need not lift the chosen generator modulo p for the count to agree.
    period = p * (p - 1)
    subgroup = [(v, i) for i in range(0, period, a) for v in range(p)]

    def multiply(left, right):
        v, i = left
        w, j = right
        return (v + pow(action, i, p)*w) % p, (i + j) % period

    translation, cyclotomic = (1, 0), (0, a)
    for h in subgroup:
        assert multiply(h, translation) == multiply(translation, h)
        assert multiply(h, cyclotomic) == multiply(cyclotomic, h)
    assert len(subgroup) == p*p*d
    wild_coordinate = p - 1
    target = (1, wild_coordinate)
    conjugates = set()
    for i in range(period):
        g, inverse = (0, i), (0, -i % period)
        conjugates.add(multiply(multiply(g, target), inverse))
    assert len(conjugates) == a
    assert all(v != 0 and i == wild_coordinate for v, i in conjugates)
    return {"p": p, "a": a, "d": d, "affine_checks": affine_checks,
            "inertia_orbits": len(inertia_orbits), "abelian_subgroup_size": len(subgroup),
            "target_class_size": len(conjugates)}


def check_character(ell, modulus, root):
    p, k = 67, 58
    assert prime(p) and prime(ell) and irregular_indices(p) == [k]
    f = 1 if modulus is None else len(modulus) - 1
    assert pow(ell, f, p) == 1 and all(pow(ell, j, p) != 1 for j in range(1, f))
    assert (k - 1) % f == 0
    if modulus is None:
        field = fq_default_ctx(ell, 1)
    else:
        field = fq_default_ctx(modulus=fmpz_mod_poly_ctx(ell)(modulus), var="w")
    xi = field(root)
    assert xi != 1 and xi**p == 1
    e = (ell**f - 1) // p
    logs = {xi**j: j for j in range(p)}
    half = range(1, (p+1) // 2)
    units = [xi**((1-j)*pow(2, -1, p) % p) * (1-xi**j)/(1-xi) for j in half]
    weights = [pow(j, -k, p) for j in half]
    direct = sum(w*logs[u**e] for w, u in zip(weights, units)) % p
    product = field(1)
    for w, u in zip(weights, units):
        product *= u**w
    assert direct == logs[product**e] and direct != 0
    return {"p": p, "k": k, "ell": ell, "f": f, "modulus": modulus, "root": root,
            "character_symbol": direct}


def main():
    models = [check_group(p, int(a)) for p in (7, 13, 17, 19, 31, 37, 43, 67)
              for a in divisors(p - 1) if ((p - 1) // a) % 2]
    split_root = [pow(int(primitive_root(269)), 4, 269)]
    rows = [check_character(269, None, split_root),
            check_character(29, [27, 2, 0, 1], [27, 26, 11])]
    assert rows[1]["character_symbol"] == 42
    sources = (Path(__file__).name, "SECOND_CASE_ACTION_KERNEL_DETECTION.md",
               "second_case_spectral_auxiliary_checks.py")
    result = {"group_models": models, "actual_shallow_characters": rows,
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT/"second_case_action_kernel_detection_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(len(models), "group models;", sum(row["affine_checks"] for row in models),
          "Frobenius checks;", [row["character_symbol"] for row in rows])


if __name__ == "__main__":
    main()
