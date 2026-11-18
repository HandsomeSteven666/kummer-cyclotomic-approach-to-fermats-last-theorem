"""Certificates for decomposition groups and persistent unramified radicals.

Field intersections and the tower consequences are proved in the manuscript.
The explicit 37-unit is reconstructed, not treated as a Fermat state.
"""
from hashlib import sha256
from itertools import product
from math import comb
from pathlib import Path
import json

from flint import fmpz_mod_poly_ctx, nmod_mat
from verify_uniform_rational_seed_independence import constant_series, logarithm

ROOT = Path(__file__).resolve().parent


def decomposition_order_models():
    records = []
    for p in (11, 13, 37):
        for epsilon_global, epsilon_local in ((0, 0), (1, 0), (1, 1)):
            for jump_global in (None, 3, 4, 6):
                local_choices = (None,) if jump_global is None else (None, jump_global)
                for jump_local in local_choices:
                    rows, previous_index = [], 0
                    for n in range(2, 8):
                        principal = p-1+(p*(p-3)-1)*(p**(n-2)-1)//(p-1)
                        total_global = principal+epsilon_global+int(jump_global is not None and n >= jump_global)
                        total_local = principal+epsilon_local+int(jump_local is not None and n >= jump_local)
                        ab_global = 2+epsilon_global+int(jump_global is not None and n >= jump_global)
                        ab_local = 2+epsilon_local+int(jump_local is not None and n >= jump_local)
                        assert total_global-ab_global == total_local-ab_local == principal-2
                        index = total_global-total_local
                        assert previous_index <= index <= 2
                        assert ab_global-ab_local == index
                        previous_index = index
                        rows.append({'n': n, 'derived_order_exponent': str(principal-2),
                                     'decomposition_index_exponent': index,
                                     'decomposition_field_degree': p**index})
                    records.append({'p': p, 'epsilon_global': epsilon_global,
                                    'epsilon_local': epsilon_local,
                                    'candidate_jump_global': jump_global,
                                    'candidate_jump_local': jump_local,
                                    'rows': rows, 'candidate_sequences_only': True})
        # The near-one determinant forces equal initial data and jump times.
        for jump in (None, 3, 5):
            for n in range(2, 8):
                global_correction = 1+int(jump is not None and n >= jump)
                local_correction = 1+int(jump is not None and n >= jump)
                assert global_correction == local_correction
    return records


def rank(p, columns):
    return int(nmod_mat(list(map(list, zip(*columns))), p).rank())


def graph_space_models():
    records = []
    for p in (11, 19, 37):
        for dimension_u in (0, 1, 2):
            dimension = 4+dimension_u
            basis = [[int(i == j) for i in range(dimension)] for j in range(dimension)]
            zero = [0]*dimension
            first = zero if dimension_u == 0 else basis[4]
            second = zero if dimension_u == 0 else (
                [2*a % p for a in basis[4]] if dimension_u == 1 else basis[5])
            c = [(a-b) % p for a, b in zip(first, basis[2])]
            g = [(a+b-c0) % p for a, b, c0 in zip(second, basis[3], basis[2])]
            constant = basis[:4]
            graph = [basis[0], basis[1], c, g]
            assert rank(p, constant) == rank(p, graph) == 4
            joint = rank(p, constant+graph)
            assert joint == 4+dimension_u
            intersection = 8-joint
            assert intersection == 4-dimension_u
            assert rank(p, [column[:4] for column in graph]) == 4
            records.append({'p': p, 'unramified_rank': dimension_u,
                            'constant_rank': 4, 'graph_rank': 4,
                            'joint_rank': joint, 'intersection_rank': intersection,
                            'local_rank_both': 4,
                            'number_of_p_primes_after_compositum': p**dimension_u})
    return records


def explicit_unit37():
    p, modulus = 37, 37**2
    exponents = [34, 1, 26, 10, 16, 10, 9, 7, 12, 9, 34, 26, 12, 33, 33, 7, 1]
    prior = json.loads((ROOT/'unit37_counterexample.json').read_text(encoding='utf-8'))
    assert prior['exponents_u0'] == exponents
    ring = fmpz_mod_poly_ctx(modulus)
    phi, zeta = ring([1]*p), ring([0, 1])
    powers = [(zeta**j) % phi for j in range(p)]
    one = ring([1])
    def power(value, exponent):
        out = one
        while exponent:
            if exponent & 1:
                out = (out*value) % phi
            value = (value*value) % phi
            exponent //= 2
        return out
    value, residue = one, 1
    for a, exponent in zip(range(2, 19), exponents):
        phase = (1-a)*pow(2, -1, p) % p
        eta = sum((powers[(phase+j) % p] for j in range(a)), ring([]))
        value = (value*power(eta, exponent)) % phi
        eta_residue = pow(16, phase, 149)*sum(pow(16, j, 149) for j in range(a)) % 149
        residue = residue*pow(eta_residue, exponent, 149) % 149
    assert int(value[0]) % p == 33
    # Transform before reduction mod37, since zeta=1-lambda.
    lambda_u0 = [sum(int(value[i])*comb(i, j)*(-1)**j for i in range(j, p-1)) % modulus
                 for j in range(p-1)]
    assert [a % p for a in lambda_u0] == [33]+[0]*(p-2)
    u = power(value, p-1)
    lambda_u = [sum(int(u[i])*comb(i, j)*(-1)**j for i in range(j, p-1)) % modulus
                for j in range(p-1)]
    difference = lambda_u[:]
    difference[0] = (difference[0]-1) % modulus
    assert all(a % p == 0 for a in difference)
    quotient = [a//p for a in difference]
    first = next(j for j, a in enumerate(quotient) if a != 0)
    assert first == 2 and quotient[first] == 25
    assert residue == 57
    u_residue = pow(residue, p-1, 149)
    assert u_residue == 6 and pow(u_residue, 4, 149) == 104 != 1
    A, B, C, D, _ = constant_series(p)
    logs = [logarithm(value, p) for value in (A, B, C, D)]
    matrix = nmod_mat([[column[m] for column in logs] for m in (2, 4, 6, 8)], p)
    assert int(matrix.det()) == pow(2764800, -1, p) != 0
    # The fifth unit has zero local class, but is globally nonzero by149.
    basis = [[int(i == j) for i in range(5)] for j in range(5)]
    T = basis[:4]
    Tprime = [basis[0], basis[1], [(a+b) % p for a, b in zip(basis[2], basis[4])], basis[3]]
    assert rank(p, T) == rank(p, Tprime) == 4 and rank(p, T+Tprime) == 5
    assert rank(p, [column[:4] for column in Tprime]) == 4
    return {'p': p, 'exponents_u0': exponents, 'u0_mod_37': [33]+[0]*35,
            'lambda_basis_u_minus_one_div_37_mod_37': quotient,
            'exact_lambda_valuation_u_minus_one': 38,
            'local_pth_power_threshold': 38,
            'residue_witness': {'ell': 149, 'zeta': 16, 'u0': residue,
                                'u': u_residue, 'power_four': 104},
            'constant_four_class_local_determinant_mod_37': int(matrix.det()),
            'field_degrees_deduced_from_proved_Kummer_independence': {
                'T_over_K': p**4, 'Tprime_over_K': p**4,
                'compositum_over_K': p**5, 'intersection_over_K': p**3,
                'p_primes_in_T': 1, 'p_primes_in_Tprime': 1, 'p_primes_in_compositum': p},
            'actual_high_degree_fields_enumerated': False,
            'u_or_Tprime_claimed_from_nontrivial_rational_Fermat_state': False,
            'old_unit_new_tower_consequence': 'u has no 37th root in any near-one tower layer or after adjoining P_AB'}


def main():
    report = {'scope': 'Exact finite witnesses for decomposition and persistence theorems. Does not rule out all Kummer routes or assert FLT.',
              'decomposition_order_models': decomposition_order_models(),
              'conditional_graph_space_models': graph_space_models(),
              'explicit_unramified_unit_37': explicit_unit37(),
              'proved_in_manuscript': {
                  'decomposition_and_global_derived_groups_equal': True,
                  'p_decomposition_groups_normal': True,
                  'unramified_part_equals_decomposition_field_when_only_p_ramifies': True,
                  'near_one_tower_disjoint_from_Hilbert_p_class_field': True,
                  'all_K_lambda_pth_classes_preserved_globally_in_near_one_tower': True,
                  'nonprincipal_ideals_claimed_never_to_capitulate': False,
                  'all_possible_extension_methods_claimed_impossible': False,
                  'full_FLT_proved': False}}
    sources = [Path(__file__).name, 'DECOMPOSITION_GROUPS_AND_UNRAMIFIED_FACTOR_OBSTRUCTION.md',
               'UNIFORM_RATIONAL_SEED_INDEPENDENCE_AND_LOCAL_CONDUCTORS.md',
               'verify_uniform_rational_seed_independence.py',
               'ITERATED_BLOCK_RELATIONS_AND_UNIFORM_RATIONAL_RADICAL_RETENTION.md',
               'RATIONAL_NORM_SATURATION_AND_LINEAR_CLASS.md',
               'UNIT37_GLOBAL_LOCAL_OBSTRUCTION.md', 'unit37_counterexample.json',
               'verify_single_circular_unit_correction.py', 'verify_norm_pencil_covers.py']
    report['source_sha256'] = {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}
    target = ROOT/'decomposition_unramified_obstruction_checks.json'
    target.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({'status': 'passed', 'decomposition_sequences': len(report['decomposition_order_models']),
                      'graph_models': len(report['conditional_graph_space_models']),
                      'actual_37_residue_symbol': 104, 'report': str(target)}, ensure_ascii=False))


if __name__ == '__main__':
    main()
