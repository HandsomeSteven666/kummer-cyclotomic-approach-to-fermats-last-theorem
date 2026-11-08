"""Check the three-pair seed and six monomial relations at finite points."""

import hashlib
import json
from pathlib import Path

from flint import fmpz_mod_poly_ctx, fq_default_ctx

from second_case_spectral_auxiliary_checks import irregular_indices, prime


ROOT = Path(__file__).resolve().parent


def symbol_system(field, xi, p, e):
    roots = [xi**j for j in range(p)]
    logs = {str(root): j for j, root in enumerate(roots)}
    assert xi**p == 1 and len(logs) == p

    def symbol(value):
        return logs[str(value**e)]

    return roots[1:], symbol


def joint_seed():
    p, ell, f = 631, 47, 45
    assert prime(p) and prime(ell)
    assert pow(ell, f, p) == 1 and all(pow(ell, j, p) != 1 for j in range(1, f))
    e = (ell**f - 1) // p
    assert e % p == 26
    modulus = [3, 1] + [0] * 43 + [1]
    field = fq_default_ctx(modulus=fmpz_mod_poly_ctx(ell)(modulus), var="a")
    xi = field.gen()**e
    roots, symbol = symbol_system(field, xi, p, e)
    indices = irregular_indices(p)
    assert indices == [80, 226]
    half = (p - 1) // 2
    inverse_two = pow(2, -1, p)
    units = [xi**(((1-j) * inverse_two) % p) * (1-root)/(1-xi)
             for j, root in enumerate(roots[:half], 1)]
    detection = {k: sum(pow(j, -k, p) * symbol(unit)
                        for j, unit in enumerate(units, 1)) % p for k in indices}
    assert detection == {80: 0, 226: 506}
    mode = [pow(j, 226, p) for j in range(1, p)]

    def allowed(row):
        return all(x == row[0]*y % p for x, y in zip(row, mode))

    old, new, asymmetric = [], [], None
    for u in range(1, ell):
        total = (pow(u, p, ell) + 1) % ell
        w_values = [w for w in range(1, ell) if pow(w, p, ell) == total]
        if not w_values:
            continue
        row = [symbol((field(u)+root)/((1-root)*field(p*(u+1)))) for root in roots]
        if not allowed(row):
            continue
        for w in w_values:
            old.append([u, w, row[0]])
            rows = [[symbol((field(t)-root*w)/field(t-w)) for root in roots]
                    for t in (u, 1)]
            if all(allowed(row) for row in rows):
                new.append([u, w])
            else:
                asymmetric = next((j, rows[1][j-1], rows[1][p-1-j])
                                  for j in range(1, half+1)
                                  if rows[1][j-1] != rows[1][p-1-j])
    assert old == [[1, 34, 0]] and new == [] and asymmetric is not None
    return {"p": p, "ell": ell, "f": f, "e_mod_p": e % p, "field_modulus": modulus,
            "detection": detection, "old_survivors": old, "new_survivors": new,
            "asymmetric_j_and_two_symbols": asymmetric}


def monomial_relations(p, ell):
    assert prime(p) and prime(ell) and (ell - 1) % p == 0
    field = fq_default_ctx(ell, 1)
    e = (ell - 1) // p
    xi = next(z for a in range(2, ell) if (z := field(a)**e) != 1)
    roots, symbol = symbol_system(field, xi, p, e)
    points = 0
    for u in range(1, ell):
        total = (pow(u, p, ell) + 1) % ell
        if not total or pow(total, e, ell) != 1:
            continue
        for w in range(1, ell):
            if pow(w, p, ell) != total:
                continue
            points += 1
            a, b, c = (
                [(symbol((field(u)+root)/((1-root)*field(p*(u+1))))) for root in roots],
                [symbol((field(u)-root*w)/field(u-w)) for root in roots],
                [symbol((1-root*w)/field(1-w)) for root in roots],
            )
            assert all(sum(row) % p == 0 for row in (a,b,c))
            assert sum(j*(x+y) for j, (x,y) in enumerate(zip(a,b),1)) % p == 0
            assert sum(j*(x-y) for j, (x,y) in enumerate(zip(a,c),1)) % p == 0
            assert sum(j*j*(x+y+z) for j, (x,y,z) in enumerate(zip(a,b,c),1)) % p == 0
    assert points > 0
    return {"p": p, "ell": ell, "noncuspidal_affine_points": points}


def main():
    sources = ("SECOND_CASE_THREE_PAIR_SPECTRA.md", Path(__file__).name,
               "second_case_spectral_auxiliary_checks.py")
    result = {
        "seed": joint_seed(),
        "finite_field_relation_checks": [
            monomial_relations(7, 127), monomial_relations(11, 67),
        ],
        "input_sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
                         for name in sources},
    }
    (ROOT / "second_case_three_pair_spectra_checks.json").write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    print(json.dumps(result))


if __name__ == "__main__":
    main()
