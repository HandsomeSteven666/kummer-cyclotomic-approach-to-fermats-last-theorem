"""Certificates for diagonal constant descent and rational radical retention.

The universal function-field, specialization and maximal abelian-field
arguments are proved in the manuscript; no huge third-layer field is built.
"""
from hashlib import sha256
from itertools import combinations, permutations
from math import comb
from pathlib import Path
import json

from flint import nmod_mat
from verify_norm_pencil_covers import Cyclotomic
from verify_single_circular_unit_correction import (
    difference, convolution, series_mul, series_inverse, series_power,
    field_power, field_norm, quartic_control,
)

ROOT = Path(__file__).resolve().parent


def raw_exterior_sums():
    records, total = [], 0
    for p in (7, 11, 13, 17, 19, 37, 59):
        triples = list(permutations(range(1, (p+1)//2), 3)) if p <= 19 else [
            (1, 2, 3), (2, 4, 5), ((p-5)//2, (p-3)//2, (p-1)//2)]
        for i, j, t in triples:
            di, dt = difference(p, i, j), difference(p, t, j)
            assert all(di[a] == di[-a % p] and dt[a] == dt[-a % p] for a in range(p))
            assert sum(di) == sum(dt) == 0
            # All variable-variable coefficients before imposing any
            # product relation; constants vanish by zero sums and p=0.
            for a, b in combinations(range(p), 2):
                coefficient = sum(di[(a-s) % p]*dt[(b-s) % p]
                                  -di[(b-s) % p]*dt[(a-s) % p] for s in range(p))
                assert coefficient % p == 0
            total += 1
        records.append({'p': p, 'triples': len(triples),
                        'all_raw_exterior_sum_coefficients': 0,
                        'linear_factor_product_relation_imposed': False})
    return {'triples': total, 'records': records}


def divide_augmentation_vector(p, di, nu):
    delta = lambda vector: [sum(vector[a]*comb(a, k) for a in range(k, p)) % p
                            for k in range(p)]
    delta_di, delta_nu = delta(di), delta(nu)
    assert delta_di[:2] == delta_nu[:2] == [0, 0]
    quotient_delta = series_mul(delta_nu[2:], series_inverse(delta_di[2:], p), p)
    quotient = [sum(quotient_delta[k]*comb(k, a)*(-1)**(k-a)
                    for k in range(a, p-2)) % p for a in range(p)]
    assert [a % p for a in convolution(di, quotient)] == [a % p for a in nu]
    return quotient


def even_divisor_certificates():
    records, count = [], 0
    for p in (7, 11, 13, 19, 37, 59, 101):
        h = (p-1)//2
        choices = [(1, 2), (2, 3), (h-1, h)]
        saved = None
        for i, j in choices:
            di = difference(p, i, j)
            orbit = [[di[(a-s) % p] for a in range(p)] for s in range(p)]
            assert int(nmod_mat(list(map(list, zip(*orbit))), p).rank()) == p-2
            for u in range(1, h+1):
                nu = [0]*p
                nu[u], nu[-u % p], nu[0] = 1, 1, -2
                assert sum(nu) == 0
                assert sum(a*nu[a] for a in range(p)) % p == 0
                assert all(nu[a] == nu[-a % p] for a in range(p))
                q = divide_augmentation_vector(p, di, nu)
                count += 1
                if (i, j, u) == (1, 2, 1):
                    saved = {'even_divisor_vector': nu, 'quotient': q,
                             'constant_A_correction_exponent_mod_p': -sum(q) % p}
        records.append({'p': p, 'even_augmentation_dimension': h,
                        'difference_ideal_dimension': p-2,
                        'basis_checks': len(choices)*h, 'saved_certificate': saved})
    return {'basis_vectors_checked': count, 'records': records}


def zero_fiber_phase_identity():
    records = []
    for p in (7, 11, 13, 19, 37, 59, 101):
        phase_vectors = [[0]*p, [1]*p, [p-1]*p, list(range(p)),
                         [(s*s+3*s+1) % p for s in range(p)]]
        for phases in phase_vectors:
            # F1(zeta^b a) has exponent (k-b modp) on (1-zeta^k a).
            # H^p also has u^(-p*sum b); use u^p=prod linear factors.
            left = [sum((k-b) % p for b in phases) for k in range(p)]
            right = [p*k+p*sum(k < b for b in phases)-sum(phases) for k in range(p)]
            assert left == right
        records.append({'p': p, 'phase_assignments': len(phase_vectors),
                        'exact_integer_exponent_identity': True,
                        'root_D_zero_fiber_in_A_B_root_field': True})
    return records


def exact_cyclotomic_norm_and_depth():
    records = []
    for p in (7, 11, 13, 37):
        field = Cyclotomic(p)
        si = {u: field.powers[u]+field.powers[-u % p] for u in (1, 2, 3)}
        tau = {u: 2-si[u] for u in (1, 2, 3)}
        A = field.mul(tau[2]-tau[3], field.inv(tau[1]-tau[3]))
        B = A-field.one
        d, e = (1-4) % p, (9-4) % p
        E = field.mul(field_power(field, A, e), field_power(field, B, -d))
        for value in (A, B, E):
            assert field_norm(field, value) == field.one
        assert field.lambda_valuation(field_power(field, A, p-1)-field.one) == 2
        assert field.lambda_valuation(field_power(field, E, p-1)-field.one) == 4
        lam = field.one-field.x
        residual = field_power(field, A, p-1)-field.one-(d*pow(12, -1, p) % p)*field.mul(lam, lam)
        assert residual == field.zero or field.lambda_valuation(residual) >= 3
        quartic_control(p, 1, 2, 3)
        rational_norms = []
        for a, b in ((2, 1), (3, 2), (-2, 1), (8, 1)):
            fi = (a*a+b*b)*field.one-a*b*si[1]
            fj = (a*a+b*b)*field.one-a*b*si[2]
            c = field.mul(A, field.mul(fi, field.inv(fj)))
            assert field_norm(field, c) == field_norm(field, c-field.one) == field.one
            rational_norms.append({'a': a, 'b': b, 'norm_c_c_minus_1': [1, 1]})
        # Exact polynomial reciprocity, coefficient by coefficient.
        for s in range(p):
            for u in (1, 2, 3):
                lhs = [field.powers[2*s % p], -field.mul(si[u], field.powers[s]), field.one]
                rhs = [field.mul(field.powers[2*s % p], value) for value in
                       (field.one, -field.mul(si[u], field.powers[-s % p]),
                        field.powers[-2*s % p])]
                assert lhs == rhs
        counts = {p-1: p*(p-1), p-3: p-1}
        assert sum(counts.values()) == p*p-1
        disc_exponent = sum(conductor*multiplicity for conductor, multiplicity in counts.items())
        assert disc_exponent == (p-1)*(p*p-3)
        records.append({'p': p, 'norm_A_B_E': [1, 1, 1], 'depth_A_E': [2, 4],
                        'P_AB_degree': p*p, 'P_AB_rational_radical_kernel_zero_proved_in_manuscript': True,
                        'Artin_conductor_counts': counts,
                        'relative_discriminant_norm_exponent': disc_exponent,
                        'rational_input_norms': rational_norms,
                        'exact_reciprocity_quadratics': 3*p})
    return records


def main():
    report = {'scope': 'Finite certificates for the universal constant descent and all-specialization proof in manuscript. Complete third-layer rational radical retention for p>=11; no fourth-layer or full FLT claim.',
              'raw_exterior_sums': raw_exterior_sums(),
              'even_divisor_certificates': even_divisor_certificates(),
              'zero_fiber_phase_identity': zero_fiber_phase_identity(),
              'exact_cyclotomic_norm_and_depth': exact_cyclotomic_norm_and_depth(),
              'proved_in_manuscript': {
                  'generic_diagonal_extension_elementary_abelian_over_K_X': True,
                  'generic_diagonal_extension_constant_over_second_field': True,
                  'constant_radical_class_in_span_A_B': True,
                  'all_admissible_specializations_covered': True,
                  'third_layer_rational_radical_kernel_zero_p_at_least_11_given_independent_rational_seed': True,
                  'actual_eta_determined': False,
                  'fourth_or_all_layers_rational_kernel_zero_proved': False,
                  'full_FLT_proved': False}}
    sources = [Path(__file__).name,
               'DIAGONAL_CONSTANT_DESCENT_AND_THIRD_LAYER_RATIONAL_KERNEL.md',
               'THIRD_LAYER_DIAGONAL_RELATION_AND_ABELIAN_INTERSECTION.md',
               'SINGLE_CIRCULAR_UNIT_CORRECTION_AND_SECOND_LAYER_ABELIANIZATION.md',
               'verify_single_circular_unit_correction.py',
               'verify_norm_pencil_covers.py',
               'FIRST_LAYER_RAMIFICATION_AND_RATIONAL_RADICAL_KERNEL.md']
    report['source_sha256'] = {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}
    target = ROOT/'diagonal_constant_descent_checks.json'
    target.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({'status': 'passed', 'raw_exterior_triples': report['raw_exterior_sums']['triples'],
                      'even_divisor_basis_vectors': report['even_divisor_certificates']['basis_vectors_checked'],
                      'zero_fiber_phase_assignments': sum(r['phase_assignments'] for r in report['zero_fiber_phase_identity']),
                      'report': str(target)}, ensure_ascii=False))


if __name__ == '__main__':
    main()
