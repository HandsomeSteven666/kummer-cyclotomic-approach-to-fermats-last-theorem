"""Recompute the odd-residue-degree seed, retention and detection examples."""

import json
from pathlib import Path

from flint import fmpz_mod_poly_ctx, fq_default_ctx
from sympy import Poly, cyclotomic_poly, isprime, n_order, symbols

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_projected_prime_descent import circular_symbols
from verify_second_case_sparse_dilation_seed import relative_sum


ROOT = Path(__file__).resolve().parent
CASES = (
    (9463, 607, 3, [3760], {0: 78, 1: 31}, [(1, 1)]),
    (147073, 383, 3, [46536], {0: 384, 1: -1},
     [(2, -1), (4, -1), (6, 1), (7, 1), (8, -1), (9, 1), (11, 1)]),
    (757, 3, 9, [514], {0: 28, 3: -1}, [(1, 1)]),
)
DETECTION = {
    9463: (3760, [4, 1, 0, 1], [510, 314, 77], 2408),
    757: (514, [1, 1, 2, 2, 0, 0, 0, 0, 0, 1], [1, 2, 1, 0, 0, 1, 0, 0, 2], 86),
}


def check_detection(p, ell, f, e, powers, reps, d, delta):
    index, coefficients, root, expected = DETECTION[p]
    assert (index-1) % f == 0
    modulus = fmpz_mod_poly_ctx(ell)(coefficients)
    assert modulus.is_irreducible()
    field = fq_default_ctx(modulus=modulus, var="w")
    xi = field(root)
    assert xi != 1 and xi**p == 1
    roots = [xi**i for i in range(p)]
    logs = {x: i for i, x in enumerate(roots)}
    circle = circular_symbols(p, roots, lambda x: logs[x**e])
    detection = sum(pow(i, -index, p)*circle[i] for i in range(1, (p+1)//2)) % p
    assert detection == expected != 0

    t, phase = field(2), roots[7]
    phase_inverse = phase**(-1)
    seed_count = keep_count = 0
    for i, y in enumerate(roots):
        x = roots[reps[0]*i % p]
        if ell > 3:
            seed = y**(delta % p)
            for j, coefficient in powers.items():
                yj = roots[reps[j]*i % p]
                g = (1+t*yj)/(yj+t)
                seed *= g**(d*coefficient)
            assert seed == (x*(1+t*x)/(x+t))**e
            seed_count += 1
        if x not in (phase, phase_inverse):
            keep = field(1)
            for j, coefficient in powers.items():
                yj = roots[reps[j]*i % p]
                tj = phase**(ell**j)
                g = (tj-yj)/(1-tj*yj)
                keep *= g**(d*coefficient)
            assert keep == ((phase-x)/(1-phase*x))**e
            keep_count += 1
    assert keep_count == p-2
    return {"index": index, "modulus_ascending": coefficients, "root_ascending": root,
            "symbol_digit": detection, "relative_sum_mod_p_cubed": relative_sum(p, index),
            "seed_identity_points": seed_count, "retention_identity_points": keep_count}


def main():
    Z = symbols("Z")
    result = []
    for p, ell, f, indices, reps, terms in CASES:
        assert isprime(p) and isprime(ell) and int(n_order(ell, p)) == f
        assert bernoulli_indices(p) == indices
        visible = [index for index in indices if index % f == 0]
        assert len({b for b, c in terms}) == len(terms)
        assert all(1 <= b < p and b % ell and c for b, c in terms)
        assert all(sum(c*pow(b, p-index, p) for b, c in terms) % p == 0 for index in visible)
        phi = Poly(cyclotomic_poly(f, Z), Z)
        quotient = Poly(Z**f-1, Z).exquo(phi)
        powers = {j[0]: int(coefficient) for j, coefficient in quotient.terms()}
        assert set(reps) == set(powers)
        assert reps[0] % p and all(m % ell and (m-reps[0]*pow(ell, j, p)) % p == 0
                                    for j, m in reps.items())
        assert len({abs(m) for m in reps.values()}) == len(reps)
        phi_value = int(phi.eval(ell))
        d, e = phi_value//p, (ell**f-1)//p
        assert phi_value % p == 0 and e == d*int(quotient.eval(ell)) and e % p
        B = sum(abs(c)*b for b, c in terms)
        A = sum(c*b for b, c in terms)
        W = sum(abs(c*reps[j]) for j, c in powers.items())
        D = d*B*W
        delta = (reps[0]*A*e+p//2) % p-p//2
        assert D+abs(delta) < p and D < p-2*len(terms)
        row = {"p": p, "ell": ell, "f": f, "irregular_indices": indices,
               "visible_odd_indices": visible, "terms": terms, "d": d, "e": e,
               "C_f": powers, "frobenius_exponents": reps, "B": B, "W": W,
               "retention_degree_bound": D, "seed_degree_bound": D+abs(delta),
               "uncompressed_retention_degree_bound": e*B, "delta": delta}
        if p in DETECTION:
            row["detection"] = check_detection(p, ell, f, e, powers, reps, d, delta)
        if p == 9463:
            assert e*B >= p-2*len(terms)
        result.append(row)
        print(f"p={p}, ell={ell}, f={f}: seed degree {D+abs(delta)}, retention degree {D}.")
    (ROOT/"second_case_frobenius_compressed_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )


if __name__ == "__main__":
    main()
