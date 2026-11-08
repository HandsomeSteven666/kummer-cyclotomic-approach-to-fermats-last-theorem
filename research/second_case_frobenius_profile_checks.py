"""Check Frobenius profile ranks and enumerate actual finite-field profiles."""

from collections import Counter
import hashlib
import json
from pathlib import Path

from flint import fq_default_ctx, nmod_mat

from second_case_three_pair_spectra_checks import symbol_system
from second_case_spectral_auxiliary_checks import prime


ROOT = Path(__file__).resolve().parent
RELATIONS = ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0),
             (1, 1, 0, 1), (1, 0, -1, 1), (1, 1, 1, 2))


def matrix(p, modes):
    return [[rel[group] * sum(pow(j, k + rel[3], p) for j in range(1, p)) % p
             for group, group_modes in enumerate(modes) for k in group_modes]
            for rel in RELATIONS]


def codimension(p, modes):
    if not any(modes):
        return 0
    return nmod_mat(matrix(p, modes), p).rank()


def rank_checks():
    cases = 0
    for p in range(7, 104):
        if not prime(p):
            continue
        for f in range(1, p):
            if (p - 1) % f:
                continue
            active = tuple(a for a in range(p-1) if (a-1) % f == 0)
            expected = 3 * (p-1)//f - 3*(f == 1) - 2*(2 % f == 0) - (3 % f == 0)
            assert 3*len(active) - codimension(p, (active,)*3) == expected
            even = tuple(a for a in active if a % 2 == 0 and a > 0)
            for sets in ((even,)*3, ((), even, even), (even[::2], even[1::2], even)):
                assert codimension(p, sets) == any(p-3 in modes for modes in sets)
            # For any root of unity b of order f, a basis vector j^a has
            # conjugation eigenvalue b^(1-a). The norm is zero or f.
            b = next(b for b in range(1, p) if pow(b, f, p) == 1
                     and all(pow(b, j, p) != 1 for j in range(1, f)))
            for a in range(p-1):
                factor = pow(b, 1-a, p)
                assert sum(pow(factor, j, p) for j in range(f)) % p == (
                    f if a in active else 0)
            cases += 1
    return cases


def actual_profiles(p, ell, f):
    assert prime(p) and prime(ell)
    assert pow(ell, f, p) == 1 and all(pow(ell, j, p) != 1 for j in range(1, f))
    field = fq_default_ctx(ell, f, "a")
    e = (ell**f-1)//p
    if f == 1:
        candidates = (field(i) for i in range(2, ell))
    else:
        candidates = (field.gen()+field(i) for i in range(ell))
    xi = next(root for value in candidates if (root := value**e) != 1)
    roots, symbol = symbol_system(field, xi, p, e)
    powers = {}
    for w in range(1, ell):
        powers.setdefault(pow(w,p,ell), []).append(w)
    inv = [symbol((1-root)*p) for root in roots]
    counts = Counter()
    for u in range(1, ell):
        w_values = powers.get((pow(u,p,ell)+1)%ell, ())
        if not w_values:
            continue
        row_a = [(symbol(field(u)+root)-d-symbol(field(u+1))) % p
                 for root,d in zip(roots,inv)]
        for w in w_values:
            rows = (row_a,
                    [(symbol(field(u)-root*w)-symbol(field(u-w))) % p for root in roots],
                    [(symbol(1-root*w)-symbol(field(1-w))) % p for root in roots])
            for row in rows:
                assert all(row[ell*j % p-1] == ell*row[j-1] % p for j in range(1,p))
            for rel in RELATIONS:
                assert sum(rel[i]*pow(j,rel[3],p)*row[j-1]
                           for i,row in enumerate(rows) for j in range(1,p)) % p == 0
            counts[tuple(x for row in rows for x in row)] += 1
    assert counts
    d_f = 3*(p-1)//f - 3*(f == 1) - 2*(2 % f == 0) - (3 % f == 0)
    return {"p":p, "ell":ell, "f":f, "dimension":d_f,
            "points":sum(counts.values()), "distinct_profiles":len(counts),
            "compatible_profiles":p**d_f,
            "min_count_among_observed":min(counts.values()),
            "max_count_among_observed":max(counts.values())}


def main():
    examples = [actual_profiles(*case) for case in
                ((7,127,1), (7,67,3), (7,5003,6), (7,10009,2))]
    assert examples[2]["distinct_profiles"] == 343
    sources = ("SECOND_CASE_FROBENIUS_PROFILE_QUOTIENT.md", Path(__file__).name,
               "second_case_three_pair_spectra_checks.py")
    result = {
        "rank_and_norm_cases": rank_checks(),
        "finite_field_examples": examples,
        "input_sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources},
    }
    (ROOT/"second_case_frobenius_profile_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
