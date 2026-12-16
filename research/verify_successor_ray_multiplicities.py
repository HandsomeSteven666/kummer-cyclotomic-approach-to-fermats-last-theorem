"""Verify the ray class rank at 37 and the disjoint-support bound in finite groups."""

import json
from itertools import combinations_with_replacement
from math import comb
from pathlib import Path

from flint import fmpz_poly, nmod_mat


ROOT = Path(__file__).resolve().parent


def check_ray_group():
    p, ell, xi = 37, 149, 16
    global_data = json.loads((ROOT / "global37_certificates.json").read_bytes())
    local_data = json.loads((ROOT / "unit37_logarithm_certificate.json").read_bytes())
    verification = json.loads((ROOT / "unit37_logarithm_verification.json").read_bytes())
    logarithms = {pow(xi, k, ell): k for k in range(p)}
    residue_rows = []
    for b in range(1, 18):
        t = pow(xi, b, ell)
        row = []
        for a in range(2, 19):
            exponent = ((1-a) * pow(2, -1, p)) % p
            unit = pow(t, exponent, ell) * (1-pow(t, a, ell)) * pow(1-t, -1, ell) % ell
            row.append(logarithms[pow(unit, 4, ell)])
        residue_rows.append(row)
    assert residue_rows == global_data["residue_log_matrix"]
    assert nmod_mat(residue_rows, p).rank() == 17

    columns = local_data["logarithms_kappa_basis_mod_p_squared"]
    assert len(columns) == 17 and all(len(c) == 18 and c[0] % p == 0 for c in columns)
    minor = [[c[i] for c in columns] for i in range(1, 18)]
    assert minor == verification["matrix"]
    scaled_inverse = verification["scaled_left_inverse"]
    for i in range(17):
        for j in range(17):
            assert sum(scaled_inverse[i][k]*minor[k][j] for k in range(17)) % (p*p) == p*(i == j)
    principal_unit_images = [[c[0]//p, *c[1:]] for c in columns]
    assert nmod_mat(principal_unit_images, p).rank() == 16
    # In the kappa power basis sigma_2 sends kappa to 4*kappa-kappa**2.
    x = fmpz_poly([0, 1])
    previous, current = fmpz_poly([2]), 2-x
    relation = fmpz_poly([1])
    for _ in range(18):
        relation += current
        previous, current = current, (2-x)*current-previous
    assert relation.degree() == 18 and relation[18] == 1
    images = [[1]+[0]*17]
    for j in range(1, 18):
        image = ((4*x-x*x)**j) % relation
        assert image[0] % p == 0
        images.append([int(image[0])//p, *[int(image[k]) for k in range(1, 18)]])
    surviving = []
    for weight in range(0, 36, 2):
        eigenvalue = pow(2, weight, p)
        differences = [[value - eigenvalue*(i == j) for j, value in enumerate(row)]
                       for i, row in enumerate(images)]
        codimension = 18 - nmod_mat(principal_unit_images + differences, p).rank()
        surviving.extend([weight]*codimension)
    assert surviving == [0, 32]


def least_number_of_marks(types, labels):
    if types == 0:
        return 0 if labels <= 1 else float("inf")
    remaining, weight, degree = labels, 0, 0
    while remaining:
        count = min(remaining, comb(types+degree-1, degree))
        weight += degree*count
        remaining -= count
        degree += 1
    return weight


def distinct_sums_possible(values, modulus, labels):
    # Each marked prime can be unused or assigned to exactly one label.
    states = {(0,)*labels}
    for value in values:
        enlarged = set(states)
        for state in states:
            for i in range(labels):
                entry = (state[i]+value) % modulus
                enlarged.add(state[:i]+(entry,)+state[i+1:])
        states = enlarged
    return any(len(set(state)) == labels for state in states)


def check_multiplicities():
    count = 0
    for size in range(6):
        for values in combinations_with_replacement(range(1, 5), size):
            for labels in (2, 3, 4):
                if size < least_number_of_marks(len(set(values)), labels):
                    assert not distinct_sums_possible(values, 5, labels)
                    count += 1
    assert least_number_of_marks(1, 18) == 153
    assert not distinct_sums_possible([1]*5, 25, 4)
    assert distinct_sums_possible([1]*6, 25, 4)
    for j in range(10):
        for value in (1, 2, 5, 10):
            assert distinct_sums_possible([2**j*value]*6, 25, 4)
    # For one value of order 25, four distinct sums with equal fivefold
    # multiples need 30 marks. Enumerate the least nonnegative residues.
    for value in (1, 2, 3, 4):
        choices = [state for state in combinations_with_replacement(range(25), 4)
                   if len(set(state)) == 4 and len({5*value*x % 25 for x in state}) == 1]
        assert min(map(sum, choices)) == 30
    return count


if __name__ == "__main__":
    check_ray_group()
    cases = check_multiplicities()
    print(f"At 37 the global/local ranks are 17/16 and the ray weights are 0 and 32. "
          f"Verified {cases} disjoint-sum exclusions and the one-type boundary.")
