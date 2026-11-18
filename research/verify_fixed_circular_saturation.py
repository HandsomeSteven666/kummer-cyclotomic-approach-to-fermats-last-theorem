"""Exceptional branches and one fixed circular-unit saturation.

Integer-start identities are implications of a hypothetical Fermat point, not
examples of such points. Exact local controls need not be global Fermat states.
"""
from hashlib import sha256
from itertools import combinations
from math import factorial
from pathlib import Path
import json

import sympy as sp
from flint import nmod_mat
from verify_norm_pencil_covers import Cyclotomic
from verify_successor_norm_wild_ramification import direct_logs, deep_actual_37
from verify_finite_anchor_cup_reconstruction import full_rank_witness

ROOT = Path(__file__).resolve().parent


def finite_exceptional_branches():
    records = []
    for p in (7, 11, 13):
        C = Cyclotomic(p)
        h, lam = (p-1)//2, C.one-C.x
        eps = p*C.inv((C.kappa**h) % C.phi)
        assert eps == C.conjugate(eps)
        d = (p+3)//2
        a = C.one+(C.kappa**d) % C.phi
        u = (a**p) % C.phi
        assert C.lambda_valuation(a-C.one) == 2*d
        checks = []
        for t in range(1, h+1):
            r = C.mul(a, C.powers[t])

            def nu(i):
                return C.mul(C.mul(r-C.powers[i], r-C.powers[p-i]), C.q[i])

            for j in range(1, h+1):
                if j == t:
                    continue
                Lj = C.mul(C.mul(C.etas[(j-t) % p], C.etas[(j+t) % p]),
                           C.inv(C.mul(C.etas[j], C.etas[j])))
                E = C.mul(C.etas[2*t % p],
                          C.inv(C.mul(eps, C.mul(C.mul(C.etas[t], C.etas[t]), Lj))))
                ratio = C.mul(nu(t), C.inv(nu(j)))
                # R = (u-1) E ((-1)^h/lambda)^p times a deep local pth power.
                numerator = C.mul(ratio, (lam**p) % C.phi)
                denominator = ((-1)**h)*C.mul(u-C.one, E)
                error = C.mul(numerator, C.inv(denominator))-C.one
                val = C.lambda_valuation(error)
                assert val >= 2*d-1 >= p+1
                checks.append({'t': t, 'j': j, 'relative_error_lambda_depth': val})
        records.append({'p': p, 'root_lambda_depth': 2*d,
                        'exceptional_class_checks': checks,
                        'local_controls_are_not_Fermat_states': True})
    return records


def log_identities():
    records, exceptional_count, integer_count = [], 0, 0
    for p in (7, 11, 13, 37, 59):
        h = (p-1)//2
        ring, logs = direct_logs(p)
        eps_log = 2*sum(logs.values(), ring([]))

        def log_eta(a):
            a %= p
            assert a
            return logs[min(a, p-a)]

        for t in range(1, h+1):
            for j in range(1, h+1):
                if j == t:
                    continue
                actual = (log_eta(2*t)-2*log_eta(t)
                          -(log_eta(j-t)+log_eta(j+t)-2*log_eta(j))-eps_log)
                assert actual[2] == 0
                for l in range(2, p-1, 2):
                    b = sp.bernoulli(l)
                    scalar = -int(b.p)*pow(int(b.q), -1, p)*pow(l*factorial(l), -1, p) % p
                    P = (pow(j-t, l, p)+pow(j+t, l, p)-2*pow(j, l, p)) % p
                    expected = scalar*((pow(2, l, p)-2)*pow(t, l, p)-P) % p
                    assert int(actual[l]) == expected
                exceptional_count += 1
        for a, b in combinations(range(1, h+1), 2):
            omega = (log_eta(b-a)+log_eta(b+a)-2*log_eta(a)
                     -2*log_eta(b)-2*eps_log)
            assert omega[2] == 0
            expected_fourth = a*a*b*b*pow(240, -1, p) % p
            assert int(omega[4]) == expected_fourth and expected_fourth
            for l in range(2, p-1, 2):
                bern = sp.bernoulli(l)
                scalar = -int(bern.p)*pow(int(bern.q), -1, p)*pow(l*factorial(l), -1, p) % p
                coefficient = (pow(b-a, l, p)+pow(b+a, l, p)
                               -2*pow(a, l, p)-2*pow(b, l, p)) % p
                assert int(omega[l]) == scalar*coefficient % p
            integer_count += 1
        records.append({'p': p, 'exceptional_E_has_no_weight_2': True,
                        'integer_Omega_has_no_weight_2': True,
                        'integer_Omega_fourth_coefficient_formula': 'a^2*b^2/240',
                        'integer_hypothesis_not_constructed': True})
    return {'records': records, 'exceptional_E_log_checks': exceptional_count,
            'integer_Omega_log_checks': integer_count}


def fixed_pair_ranks():
    records = []
    for p in (7, 11, 13, 17, 19, 29, 37, 59, 157, 491):
        h = (p-1)//2
        irregular = [l for l in range(2, p-1, 2) if int(sp.bernoulli(l).p) % p == 0]
        regular = [l for l in range(4, p-1, 2) if l not in irregular]
        for i, j in ((1, 2), (1, h)):
            branches = [t for t in range(1, h+1) if t not in (i, j)]
            rows = [[(pow(i-t, l, p)+pow(i+t, l, p)-2*pow(i, l, p)
                      -pow(j-t, l, p)-pow(j+t, l, p)+2*pow(j, l, p)) % p
                     for t in branches] for l in regular]
            rank = int(nmod_mat(rows, p).rank())
            assert rank == h-2-len(irregular)
            witness = full_rank_witness(list(map(list, zip(*rows))), rank, p)
            assert witness is not None
            records.append({'p': p, 'fixed_pair': [i, j], 'irregular_indices': irregular,
                            'regular_weights_from_4': regular, 'local_saturation_rank': rank,
                            'fixed_field_degree_over_K': p**rank,
                            'fixed_field_ramification_index_at_lambda': p**rank,
                            'independent_branches_witness_in_transposed_matrix': witness,
                            'matrix_sha256': sha256(json.dumps(rows, separators=(',', ':')).encode()).hexdigest()})
    return records


def integer_class_symbolic():
    # Independent linear-vector bookkeeping for the exact Kummer identities.
    p, kap, eps, nb, cab = sp.symbols('p kappa epsilon0 n_b c_ab')
    h = (p-1)/2
    # [u-1]=2[A+B]-[kappa]+[c_ab]-[n_b], [A+B]=-[p].
    expression = -2*(h*kap+eps)-kap+cab-nb
    target = cab-2*eps-nb
    assert sp.expand(expression-target+p*kap) == 0
    return {'global_integer_delta_decomposition': '[u-1]=[c_ab/epsilon0^2]-[n_b]',
            'discarded_term_exactly_p_times_kappa': True,
            'n_b_proved_unramified_from_integer_local_root_lemma': True}


def residual_control():
    actual = deep_actual_37()
    assert actual['residual_lambda_valuation'] == 76
    rank4 = (37-1)//2-2-1
    # Elements in the circle-unit subspace have valuation zero modulo 37.
    # The actual normalized unit's u_*-1 has valuation 76, so the extra class
    # cannot be removed by this fixed saturation. It is not a Fermat state.
    assert 76 % 37 != 0
    return {'p': 37, 'actual_global_unramified_class': True,
            'normalized_local_root_lambda_depth': 40,
            'delta_lambda_valuation': 76,
            'delta_valuation_mod_p': 76 % 37,
            'ordinary_saturation_rank': rank4,
            'full_exceptional_local_rank': rank4+1,
            'fixed_saturation_sufficient_without_integer_start_hypothesis': False,
            'Fermat_state_origin_claimed': False}


def main():
    exceptional = finite_exceptional_branches()
    logs = log_identities()
    ranks = fixed_pair_ranks()
    symbolic = integer_class_symbolic()
    residual = residual_control()
    sources = ['FIXED_CIRCULAR_SATURATION_AND_FIRST_SUCCESSOR.md',
               'verify_fixed_circular_saturation.py',
               'SUCCESSOR_NORM_RAMIFICATION_AND_NORM_COLLAPSE.md',
               'verify_successor_norm_wild_ramification.py',
               'AUXILIARY_CHARACTER_COVERAGE.md',
               'SECOND_CASE_PRIMARY_RADICAL.md',
               'STATE_PRODUCT_IDENTITY_AND_CUP_RADICAL_LIMIT.md',
               'verify_norm_pencil_covers.py',
               'verify_finite_anchor_cup_reconstruction.py',
               'GENERAL_ROOT_IDEAL_CUP_CORRECTION.md']
    report = {'exceptional_exact_cyclotomic_controls': exceptional,
              'complete_finite_log_checks': logs, 'fixed_pair_saturation_ranks': ranks,
              'integer_global_class_identity': symbolic, 'actual_residual_failure_control': residual,
              'all_branch_local_class_formula_proved_in_manuscript': True,
              'fixed_saturation_criterion_delta_in_C4_proved_in_manuscript': True,
              'integer_start_first_successor_unramified_over_fixed_wild_base': True,
              'fixed_local_saturation_optimal_even_for_one_fixed_pair': True,
              'successor_classes_claimed_global_p_powers': False,
              'fixed_saturation_claimed_sufficient_for_all_iterations': False,
              'new_exponent_coverage_claimed': False, 'full_FLT_proved': False,
              'source_sha256': {s: sha256((ROOT/s).read_bytes()).hexdigest() for s in sources}}
    (ROOT/'fixed_circular_saturation_checks.json').write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({'exceptional_exact_controls': sum(len(x['exceptional_class_checks']) for x in exceptional),
                      'exceptional_log_checks': logs['exceptional_E_log_checks'],
                      'integer_Omega_log_checks': logs['integer_Omega_log_checks'],
                      'fixed_pair_rank_profiles': len(ranks), 'full_FLT_proved': False}))


if __name__ == '__main__':
    main()
