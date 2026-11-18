"""Exact finite witnesses for joint norm independence and iterated support.

The infinite arithmetic tower is proved in the manuscript. Finite module
and residue models are not presented as number-field enumerations.
"""
from fractions import Fraction
from hashlib import sha256
from math import gcd, comb
from pathlib import Path
import json

from flint import fq_default_ctx
import sympy as sp
from verify_norm_pencil_covers import Cyclotomic
from verify_norm_orbit_normal_closure import rank_mod

ROOT = Path(__file__).resolve().parent
PRIMES = (7, 11, 13, 17, 19, 23, 29, 37, 43, 59, 73, 97)


def joint_module_ranks():
    records, anchors = [], 0
    for p in PRIMES:
        h = (p-1)//2
        p1_at_one = [sum(a*comb(a, n) for a in range(n, p)) % p for n in range(p)]
        assert next(n for n, v in enumerate(p1_at_one) if v) == p-2
        assert p1_at_one[p-2] == p-1

        def divisor(i, j):
            out = [0]*p
            for a, scalar in ((i, 1), (-i, 1), (j, -1), (-j, -1)):
                out[a % p] += scalar
            return [x % p for x in out]

        def quotient(v):
            return [(v[a]-v[-1]) % p for a in range(p-1)]

        for j in range(1, h+1):
            rows = [quotient(divisor(i, j)) for i in range(1, h+1) if i != j]
            assert rank_mod(rows, p) == h-1
            for i in range(1, h+1):
                if i == j:
                    continue
                row = divisor(i, j)
                taylor = [sum(row[a]*comb(a, n) for a in range(n, p)) % p
                          for n in range(3)]
                assert taylor == [0, 0, (i*i-j*j) % p]
            anchors += 1
        d = divisor(1, 2)
        shifts = [quotient(d[-s:]+d[:-s] if s else d) for s in range(p)]
        assert rank_mod(shifts, p) == p-3
        records.append({'p': p, 'all_anchors': h,
                        'fixed_norm_family_rank': h-1,
                        'full_linear_factor_rank_by_manuscript_injectivity': p-1,
                        'P1_socle_order': p-2,
                        'whole_orbit_rank': p-3,
                        'formal_injection_into_arithmetic_uses_manuscript_F1_lemma': True})
    return {'records': records, 'anchors_checked': anchors}


def exact_factor_norms():
    records = []
    for p in (7, 11, 13, 37):
        field = Cyclotomic(p)
        x = 2*field.one
        for i in range(1, (p+1)//2):
            product = field.one
            for s in range(p):
                r = field.mul(field.powers[s], x)
                f = field.mul(r-field.powers[i], r-field.powers[-i % p])
                product = field.mul(product, f)
            assert product == (2**p-1)**2*field.one
        records.append({'p': p, 'all_nonzero_square_classes': (p-1)//2,
                        'norm_of_f_i_equals_x_p_minus_one_squared': True,
                        'x_equals_2_is_only_an_identity_control': True})
    return records


def rational_parameter_controls():
    records = []
    count = 0
    for p in PRIMES:
        checked = 0
        for a in range(-9, 10):
            for b in range(1, 10):
                if not a or abs(a) == b or gcd(a, b) != 1:
                    continue
                numerator = a**p-b**p
                assert numerator % (a-b) == 0
                phi = numerator//(a-b)
                assert phi > p
                residue, exponent = phi, 0
                while residue % p == 0:
                    residue //= p
                    exponent += 1
                assert exponent in (0, 1) and residue > 1
                checked += 1
        assert ((-1)**p-1)//(-2) == 1
        count += checked
        records.append({'p': p, 'primitive_nonexceptional_pairs': checked,
                        'all_phi_have_non_p_factor': True,
                        'r_minus_one_exception_phi': 1})
    return {'records': records, 'integer_pairs_checked': count}


def characteristic_two_labels():
    records = []
    for p in (7, 11, 13, 17, 37, 59):
        f = int(sp.n_order(2, p))
        field = fq_default_ctx(2, f, 'a')
        generator = field.gen()
        exponent = (2**f-1)//p
        zeta = None
        for candidate in range(2, 66):
            value = field(0)
            for bit in range(candidate.bit_length()):
                if candidate & (1 << bit):
                    value += generator**bit
            if value != 0:
                root = value**exponent
                if root != 1:
                    zeta = root
                    break
        assert zeta is not None and zeta**p == 1
        i, j, t = 1, 2, 3
        traces = {b: field(2)-zeta**b-zeta**(-b % p) for b in (i, j, t)}
        ti, tj, tt = [traces[b] for b in (i, j, t)]
        C = tj*(ti-tt)/(ti*(tj-tt))
        D = 1-C
        A, B = tj/(ti*C), D*tj/(C*tt)
        assert all(v != 0 for v in (C, D, A, B)) and A-B == 1
        positive_z, all_boundary, rows = [], [], []
        for s in range(p):
            r = zeta**s
            fi = (r-zeta**i)*(r-zeta**(-i % p))
            fj = (r-zeta**j)*(r-zeta**(-j % p))
            ft = (r-zeta**t)*(r-zeta**(-t % p))
            coords = [A*fi, B*ft, fj]
            assert coords[0]-coords[1] == coords[2]
            assert sum(v == 0 for v in coords) <= 1
            if coords[1] == 0:
                positive_z.append(s)
                # Exact derivative ratio: new z^p / old z^p at this boundary.
                derivative = field(2)*r-zeta**t-zeta**(-t % p)
                coefficient = B*derivative/(fj*field(p)*r**(p-1))
                assert coefficient != 0
            if any(v == 0 for v in coords):
                all_boundary.append(s)
            rows.append({'s': s, 'zero_coordinates': [n for n, v in enumerate(coords) if v == 0]})
        assert positive_z == [t, p-t]
        assert len(all_boundary) == 6
        # The actual C_p orbit is s -> s+1; the extra root phases split each
        # retained place into p^2 places when the constants lie in P.
        for shift in range(p):
            assert sum((s+shift) % p in positive_z for s in range(p)) == 2
        first_children = [(s, a, b) for s in positive_z for a in range(p) for b in range(p)]
        second_retained = [row for row in first_children if row[1] in positive_z]
        first_count = len(first_children)
        second_count = len(second_retained)*p*p
        assert first_count == 2*p*p and second_count == 4*p**3
        assert Fraction(first_count, p) == Fraction(second_count, first_count) == 2*p
        records.append({'p': p, 'residue_characteristic': 2, 'base_residue_degree': f,
                        'all_p_actual_roots_checked': p, 'positive_z_labels': positive_z,
                        'all_six_boundary_labels': sorted(all_boundary),
                        'first_split_support_count_per_initial_orbit': first_count,
                        'second_split_support_count_per_initial_orbit': second_count,
                        'local_constant_root_existence_in_P_proved_not_enumerated': True,
                        'rows': rows})
    return records


def seed_and_infinite_recursions():
    # Rows are the 2- and 3-adic valuations of c=3 and 1-c=-2.
    valuation_rows = [[0, 1], [1, 0]]
    records = []
    for p in PRIMES:
        assert rank_mod(valuation_rows, p) == 2
        for n in range(7):
            degree = p**(2*n+2)  # relative to P
            positive_norm_exponent = p*(2*p)**n  # log norm / ([P:Q] log 2)
            b_over_log_2 = Fraction(positive_norm_exponent, degree)
            assert b_over_log_2 == Fraction(2**n, p**(n+1))
            if n:
                prev = Fraction(2**(n-1), p**n)
                assert b_over_log_2/prev == Fraction(2, p)
            records.append({'p': p, 'n': n, 'degree_over_P': str(degree),
                            'positive_ideal_norm_exponent_over_P_degree': str(positive_norm_exponent),
                            'normalized_b_over_log_2': str(b_over_log_2),
                            'bad_prime_count_over_initial_count': str((2*p)**n),
                            'new_ramification_outside_p_claimed': False,
                            'huge_number_field_enumeration_claimed': False})
    return {'seed_valuation_rows_at_2_and_3': valuation_rows, 'records': records,
            'infinite_arithmetic_realization_and_exact_degrees_proved_in_manuscript': True}


def main():
    ranks = joint_module_ranks()
    norms = exact_factor_norms()
    rational = rational_parameter_controls()
    labels = characteristic_two_labels()
    tower = seed_and_infinite_recursions()
    sources = ['JOINT_NORM_INDEPENDENCE_AND_ITERATED_SUPPORT.md',
               'verify_joint_norm_iterated_support.py',
               'NORM_ORBIT_NORMAL_CLOSURE_AND_MAXIMAL_CLASS.md',
               'verify_norm_orbit_normal_closure.py',
               'CIRCULAR_CENTERING_FERMAT_CORRESPONDENCE.md',
               'SECOND_STEP_NONABELIAN_OBSTRUCTION.md',
               'GALOIS_STATE_AND_RATIONALITY.md',
               'verify_norm_pencil_covers.py']
    report = {'joint_norm_cyclic_module_ranks': ranks,
              'exact_cyclotomic_factor_norms': norms,
              'primitive_rational_parameter_controls': rational,
              'actual_characteristic_two_phase_labels': labels,
              'actual_tower_seed_and_theorem_consequences': tower,
              'joint_independence_and_indefinite_iteration_proved_in_manuscript': True,
              'rational_parameter_preserved_under_iteration': False,
              'a_decreasing_normalized_support_claimed_well_ordered': False,
              'nonunit_seed_claimed_absolutely_unramified_outside_p': False,
              'strict_global_descent_proved': False,
              'new_exponent_coverage_claimed': False, 'full_FLT_proved': False,
              'source_sha256': {s: sha256((ROOT/s).read_bytes()).hexdigest() for s in sources}}
    (ROOT/'joint_norm_iterated_support_checks.json').write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({'joint_norm_anchors': ranks['anchors_checked'],
                      'exact_factor_norms': sum(r['all_nonzero_square_classes'] for r in norms),
                      'rational_parameter_pairs': rational['integer_pairs_checked'],
                      'actual_characteristic_2_roots': sum(r['all_p_actual_roots_checked'] for r in labels),
                      'tower_consequence_records': len(tower['records']),
                      'full_FLT_proved': False}))


if __name__ == '__main__':
    main()
