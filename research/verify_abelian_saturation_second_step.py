"""Exact witnesses for a second-step nonabelian obstruction.

The abstract no-root result is proved in the manuscript by commuting lifts.
Finite checks cover circle-unit arithmetic and integer reindexing identities.
"""
from hashlib import sha256
from itertools import combinations
from math import factorial
from pathlib import Path
import json

import sympy as sp
from verify_norm_pencil_covers import Cyclotomic
from verify_successor_norm_wild_ramification import direct_logs

ROOT = Path(__file__).resolve().parent


def polynomials():
    i, j, t = sp.symbols('i j t')

    def Q(l):
        return sp.expand((i-t)**l+(i+t)**l-2*i**l
                         -(j-t)**l-(j+t)**l+2*j**l)

    def T(l):
        return sp.expand(2*t**l+(j-i)**l+(j+i)**l
                         -2*i**l-(j-t)**l-(j+t)**l)

    assert Q(2) == T(2) == 0
    assert sp.expand(Q(4)-12*t*t*(i*i-j*j)) == 0
    assert sp.expand(T(4)-12*j*j*(i*i-t*t)) == 0
    determinant = sp.factor(Q(4)*T(8)-T(4)*Q(8))
    expected = 1008*t*t*i*i*j*j*(i*i-t*t)*(j*j-t*t)*(i*i-j*j)
    assert sp.expand(determinant-expected) == 0
    assert sp.expand(Q(4)*T(6)-T(4)*Q(6)) == 0
    return {'quartic_Q': str(sp.factor(Q(4))), 'quartic_T': str(sp.factor(T(4))),
            'weight_4_6_determinant': '0',
            'weight_4_8_determinant': str(determinant)}


def actual_circle_identities():
    records = []
    for p in (11, 13, 17, 37):
        field = Cyclotomic(p)
        eta, h = field.etas, (p-1)//2
        checked = 0
        for i, j in ((1, 2), (1, h)):
            for t in range(1, min(h+1, 5)):
                if t in (i, j):
                    continue
                Li = field.mul(field.mul(eta[(i-t) % p], eta[(i+t) % p]),
                               field.inv(field.mul(eta[i], eta[i])))
                Lj = field.mul(field.mul(eta[(j-t) % p], eta[(j+t) % p]),
                               field.inv(field.mul(eta[j], eta[j])))
                C = field.mul(Li, field.inv(Lj))
                D = field.mul(field.mul(field.mul(eta[t], eta[t]),
                                        field.mul(eta[(j-i) % p], eta[(j+i) % p])),
                              field.inv(field.mul(field.mul(eta[i], eta[i]),
                                                  field.mul(eta[(j-t) % p], eta[(j+t) % p]))))
                assert C+D == field.one
                assert field.conjugate(C) == C and field.conjugate(D) == D
                checked += 1
        records.append({'p': p, 'exact_C_plus_D_equals_one': checked})
    return records


def local_independence():
    records, count = [], 0
    actual_37 = None
    for p in (11, 13, 17, 19, 23, 29, 37, 43, 59):
        h = (p-1)//2
        ring, logs = direct_logs(p)

        def log_eta(a):
            a %= p
            assert a
            return logs[min(a, p-a)]

        b4, b8 = sp.bernoulli(4), sp.bernoulli(8)
        scalar4 = -int(b4.p)*pow(int(b4.q)*4*factorial(4), -1, p) % p
        scalar8 = -int(b8.p)*pow(int(b8.q)*8*factorial(8), -1, p) % p
        assert scalar4 and scalar8
        local_count = 0
        for i, j in combinations(range(1, h+1), 2):
            for t in range(1, p):
                if t in (i, p-i, j, p-j):
                    continue
                logC = (log_eta(i-t)+log_eta(i+t)-2*log_eta(i)
                        -log_eta(j-t)-log_eta(j+t)+2*log_eta(j))
                logD = (2*log_eta(t)+log_eta(j-i)+log_eta(j+i)
                        -2*log_eta(i)-log_eta(j-t)-log_eta(j+t))
                assert logC[2] == logD[2] == 0
                actual = (int(logC[4])*int(logD[8])-int(logD[4])*int(logC[8])) % p
                expected = (scalar4*scalar8*1008*t*t*i*i*j*j
                            *(i*i-t*t)*(j*j-t*t)*(i*i-j*j)) % p
                assert actual == expected and actual
                if p == 37 and (i, j, t) == (1, 2, 3):
                    c0 = j*j*(i*i-t*t)*pow(i*i*(j*j-t*t), -1, p) % p
                    actual_37 = {'p': p, 'i': i, 'j': j, 't': t,
                                 'C_residue': c0, 'one_minus_C_residue': (1-c0) % p,
                                 'finite_log_rows_weights_4_and_8': [
                                     [int(logC[4]), int(logD[4])],
                                     [int(logC[8]), int(logD[8])]],
                                 'nonzero_determinant': actual,
                                 'local_arithmetic_not_Fermat_counterexample': True}
                local_count += 1
        records.append({'p': p, 'all_ordinary_triplets_checked': local_count,
                        'all_local_Kummer_ranks_two': True})
        count += local_count
    assert actual_37 is not None
    return {'records': records, 'triplets_checked': count, 'actual_37': actual_37}


def integer_reindexing():
    records, coefficient_checks, pair_checks = [], 0, 0
    for p in (7, 11, 13, 17, 19, 23, 29, 37, 43, 59, 73, 97):
        f1 = list(range(p))
        f2 = [k*k for k in range(p)]
        shift1 = [f1[(k-1) % p]-f1[k] for k in range(p)]
        shift2 = [f2[(k-1) % p]-f2[k] for k in range(p)]
        assert shift1 == [p*int(k == 0)-1 for k in range(p)]
        assert shift2 == [-2*k+1+p*(p-2)*int(k == 0) for k in range(p)]
        total4 = sum(s**4 for s in range(p))
        assert total4 % p == 0
        quotient_hashes = []
        for i, j in combinations(range(1, (p+1)//2), 2):
            A, B = 12*(i*i-j*j), 2*(i**4-j**4)
            assert A % p
            actual = [((k-i) % p)**4+((k+i) % p)**4
                      -((k-j) % p)**4-((k+j) % p)**4 for k in range(p)]
            remainder = [a-A*k*k-B for k, a in enumerate(actual)]
            assert all(x % p == 0 for x in remainder)
            quotient_hashes.append(sha256(json.dumps([x//p for x in remainder]).encode()).hexdigest())
            coefficient_checks += p
            pair_checks += 1
        records.append({'p': p, 'all_pairs': len(quotient_hashes),
                        'sum_s_fourth_over_p': total4//p,
                        'shift_identities_F1_F2_integer_exact': True,
                        'quartic_orbit_quotient_hashes': quotient_hashes})
    return {'records': records, 'all_pair_orbit_checks': pair_checks,
            'integer_coefficient_checks': coefficient_checks}


def main():
    symbolic = polynomials()
    circle = actual_circle_identities()
    independence = local_independence()
    orbit = integer_reindexing()
    sources = ['SECOND_STEP_NONABELIAN_OBSTRUCTION.md',
               'verify_abelian_saturation_second_step.py',
               'FIXED_CIRCULAR_SATURATION_AND_FIRST_SUCCESSOR.md',
               'SUCCESSOR_NORM_RAMIFICATION_AND_NORM_COLLAPSE.md',
               'EXPLICIT_THIRD_NILPOTENT_COVER_AND_TWISTS.md',
               'ODD_REGULAR_HEISENBERG_LIFT.md',
               'AUXILIARY_CHARACTER_COVERAGE.md',
               'verify_successor_norm_wild_ramification.py',
               'verify_norm_pencil_covers.py']
    report = {'symbolic_character_determinants': symbolic,
              'actual_cyclotomic_C_plus_D': circle,
              'actual_local_independence': independence,
              'integer_function_reindexing_and_quartic_orbits': orbit,
              'abstract_no_root_in_abelian_closure_proved_in_manuscript': True,
              'every_distinct_second_successor_pair_obstructed_at_ordinary_branches': True,
              'fixed_abelian_saturation_claimed_iterable': False,
              'all_nonabelian_or_other_methods_claimed_excluded': False,
              'new_exponent_coverage_claimed': False, 'full_FLT_proved': False,
              'source_sha256': {s: sha256((ROOT/s).read_bytes()).hexdigest() for s in sources}}
    (ROOT/'abelian_saturation_second_step_checks.json').write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({'actual_C_plus_D': sum(x['exact_C_plus_D_equals_one'] for x in circle),
                      'independent_local_triplets': independence['triplets_checked'],
                      'quartic_orbit_pairs': orbit['all_pair_orbit_checks'],
                      'integer_exponent_coefficients': orbit['integer_coefficient_checks'],
                      'actual_37': independence['actual_37'], 'full_FLT_proved': False}))


if __name__ == '__main__':
    main()
