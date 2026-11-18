"""Finite certificates for the third-layer diagonal relation theorem.

Actual arithmetic independence and the abelian intersection are proved in
the manuscript. No high-degree third-layer number field is enumerated, and
the actual class [D] and eta remain undetermined.
"""
from hashlib import sha256
from itertools import combinations, permutations
from math import comb
from pathlib import Path
import json

import sympy as sp
from flint import nmod_mat, nmod_poly
from verify_single_circular_unit_correction import difference

ROOT = Path(__file__).resolve().parent


def branch_vectors(p, i, j, t, epsilon):
    di, dt = difference(p, i, j), difference(p, t, j)
    d, e = (i*i-j*j) % p, (t*t-j*j) % p
    pairs = []
    for s in range(p):
        a = [di[(k-s) % p] for k in range(p)]
        b = [dt[(k-s) % p] for k in range(p)]
        a = [(a[k]-a[-1]) % p for k in range(p-1)]
        b = [(b[k]-b[-1]) % p for k in range(p-1)]
        # epsilon=0 kills e[A]-d[B]. epsilon=1 retains both constants.
        if epsilon:
            a += [1, 0]
            b += [0, 1]
        else:
            a += [1]
            b += [e*pow(d, -1, p) % p]
        pairs.append((a, b))
    return pairs


def wedge_columns(p, pairs):
    coordinates = list(combinations(range(len(pairs[0][0])), 2))
    return [[(a[u]*b[v]-a[v]*b[u]) % p for u, v in coordinates]
            for a, b in pairs]


def rank_columns(p, columns):
    return int(nmod_mat(list(map(list, zip(*columns))), p).rank())


def finite_difference(columns, order, p):
    return [sum((-1)**(order-s)*comb(order, s)*columns[s][k]
                for s in range(order+1)) % p for k in range(len(columns[0]))]


def P(p, degree, u, j):
    return nmod_poly([2*comb(degree, k)*(pow(u, degree-k, p)-pow(j, degree-k, p))
                      if (degree-k) % 2 == 0 else 0
                      for k in range(degree+1)], p)


def moment_check(p, i, j, t):
    d, e = (i*i-j*j) % p, (t*t-j*j) % p
    q = p-2
    polynomial = P(p, 6, i, j)*P(p, q, t, j)-P(p, 6, t, j)*P(p, q, i, j)
    expected = 120*d*e*(t*t-i*i) % p
    assert polynomial.degree() == p-2 and int(polynomial[p-2]) == expected != 0
    assert (int(sp.factorial(p-2)) % p)*expected % p != 0
    # The two moment restrictions of chi_s are (2d,6ds).
    # b_s*chi_s=lambda for all s has only the zero solution.
    rows = []
    for s in range(p):
        row2, row3 = [0]*(p+2), [0]*(p+2)
        row2[s], row2[p] = 2*d, -1
        row3[s], row3[p+1] = 6*d*s, -1
        rows.extend([row2, row3])
    assert int(nmod_mat(rows, p).rank()) == p+2
    assert all((12*d*d*(s-r)) % p != 0 for r, s in combinations(range(p), 2))
    return {'degree': p-2, 'leading_coefficient': expected,
            'second_socle_layer_constraint_rank': p+2}


def all_exterior_checks():
    records, count = [], 0
    for p in (7, 11, 13, 17, 19, 23, 29, 37, 59, 101):
        triples = list(permutations(range(1, (p+1)//2), 3)) if p <= 19 else [
            (1, 2, 3), (2, 4, 5), ((p-5)//2, (p-3)//2, (p-1)//2)]
        saved = None
        for i, j, t in triples:
            for epsilon in (0, 1):
                pairs = branch_vectors(p, i, j, t, epsilon)
                columns = wedge_columns(p, pairs)
                rank = rank_columns(p, columns)
                assert rank == (4 if p == 7 else p-1)
                assert not any(finite_difference(columns, rank, p))
                assert any(finite_difference(columns, rank-1, p))
                assert all(sum(column[k] for column in columns) % p == 0
                           for k in range(len(columns[0])))
                if p == 7:
                    for power in (0, 1, 2):
                        assert all(sum(pow(s, power, p)*columns[s][k] for s in range(p)) % p == 0
                                   for k in range(len(columns[0])))
                if p >= 11:
                    saved = moment_check(p, i, j, t)
            count += 1
        records.append({'p': p, 'triples': len(triples), 'epsilon_values': [0, 1],
                        'exterior_rank': 4 if p == 7 else p-1,
                        'relation_dimension': 3 if p == 7 else 1,
                        'relation_basis_as_coefficients_in_s': ['1', 's', 's^2'] if p == 7 else ['1'],
                        'last_moment_certificate': saved,
                        'third_layer_unique_relation_theorem_applied': p >= 11})
    return {'triples': count, 'records': records}


def heisenberg_checks():
    records = []
    for p in (7, 11, 13, 19, 37):
        def multiply(a, b):
            return ((a[0]+b[0]) % p, (a[1]+b[1]) % p,
                    (a[2]+b[2]+a[0]*b[1]) % p)
        def inverse(a):
            return (-a[0] % p, -a[1] % p, (-a[2]+a[0]*a[1]) % p)
        checks = 0
        for seed in range(1, 13):
            a = (seed % p, (seed*seed+1) % p, (3*seed+2) % p)
            b = ((2*seed+1) % p, (seed**3+1) % p, (seed+4) % p)
            commutator = multiply(multiply(multiply(a, b), inverse(a)), inverse(b))
            expected = (a[0]*b[1]-a[1]*b[0]) % p
            assert commutator == (0, 0, expected)
            power = (0, 0, 0)
            for _ in range(p):
                power = multiply(power, a)
            assert power == (0, 0, 0)
            checks += 1
        for epsilon in (0, 1):
            pairs = branch_vectors(p, 1, 2, 3, epsilon)
            length = len(pairs[0][0])
            for seed in range(1, 8):
                h = [(seed*k+k*k+1) % p for k in range(length)]
                h2 = [(seed*k*k+3*k+2) % p for k in range(length)]
                dot = lambda u, v: sum(a*b for a, b in zip(u, v)) % p
                centers = [(dot(h, a)*dot(h2, b)-dot(h2, a)*dot(h, b)) % p
                           for a, b in pairs]
                assert sum(centers) % p == 0
                checks += 1
        records.append({'p': p, 'explicit_group_checks': checks,
                        'commutator_is_exterior_pairing': True,
                        'diagonal_central_commutator_sum': 0,
                        'group_exponent': p})
    return records


def symbolic_and_degree_consequences():
    I, J, T = sp.symbols('I J T')
    coefficient = sp.expand(30*(T+J)*10+30*(I+J)*6
                            -30*(I+J)*10-30*(T+J)*6)
    assert coefficient == 120*(T-I)
    records = []
    for p in (11, 13, 19, 37, 59, 101):
        base_rank = p*(p-3)-1
        for eta in (0, 1):
            for epsilon in (0, 1):
                second_degree_exponent = p-1+epsilon
                third_relative_exponent = base_rank+eta
                records.append({'p': p, 'epsilon': epsilon, 'eta': eta,
                                'rank_after_first_point_abelian_closure': base_rank,
                                'third_relative_degree_exponent': third_relative_exponent,
                                'third_degree_over_original_base_exponent': second_degree_exponent+third_relative_exponent,
                                'abelian_intersection_relative_degree': p**eta,
                                'maximal_original_base_abelian_field_growth_bound': p**eta,
                                'candidate_only_actual_eta_not_computed': True})
    return {'highest_coefficient_after_factoring_d_e': str(coefficient),
            'degree_candidates_from_proved_theorem': records,
            'actual_D_class_computed': False,
            'actual_eta_computed': False,
            'third_layer_rational_kernel_zero_proved': False,
            'maximal_abelian_field_over_original_K_identified': False,
            'high_degree_number_fields_enumerated': False,
            'full_FLT_proved': False}


def main():
    report = {'scope': 'Finite checks of the p>=11 actual-arithmetic theorem proved in the manuscript. No actual diagonal class computation or new FLT coverage.',
              'exterior_and_socle_checks': all_exterior_checks(),
              'heisenberg_group_checks': heisenberg_checks(),
              'symbolic_and_degree_consequences': symbolic_and_degree_consequences()}
    sources = [Path(__file__).name,
               'THIRD_LAYER_DIAGONAL_RELATION_AND_ABELIAN_INTERSECTION.md',
               'verify_single_circular_unit_correction.py',
               'SINGLE_CIRCULAR_UNIT_CORRECTION_AND_SECOND_LAYER_ABELIANIZATION.md',
               'JOINT_NORM_INDEPENDENCE_AND_ITERATED_SUPPORT.md',
               'NORM_ORBIT_NORMAL_CLOSURE_AND_MAXIMAL_CLASS.md',
               'FIRST_LAYER_RAMIFICATION_AND_RATIONAL_RADICAL_KERNEL.md',
               'ODD_DEGREE_ANCESTOR_RECOVERY_AND_POINT_FIELDS.md']
    report['source_sha256'] = {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}
    target = ROOT/'third_layer_diagonal_relation_checks.json'
    target.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({'status': 'passed', 'triples': report['exterior_and_socle_checks']['triples'],
                      'epsilon_cases_per_triple': 2,
                      'report': str(target)}, ensure_ascii=False))


if __name__ == '__main__':
    main()
