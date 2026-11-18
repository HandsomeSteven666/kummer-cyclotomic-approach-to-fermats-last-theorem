"""Certificates for the single circular-unit correction and abelianization.

Formal matrices check universal function identities and group consequences.
Actual specialization nonvanishing and maximal abelian fields are proved in
the manuscript using the prior arithmetic commutator theorem.
"""
from hashlib import sha256
from itertools import permutations
from math import comb
from pathlib import Path
import json

import sympy as sp
from flint import nmod_mat
from verify_norm_pencil_covers import Cyclotomic

ROOT = Path(__file__).resolve().parent


def series_mul(a, b, p):
    return [sum(a[j]*b[k-j] for j in range(k+1)) % p for k in range(len(a))]


def series_inverse(a, p):
    out = [pow(a[0], -1, p)]+[0]*(len(a)-1)
    for k in range(1, len(a)):
        out[k] = -out[0]*sum(a[j]*out[k-j] for j in range(1, k+1)) % p
    return out


def series_power(a, n, p):
    if n < 0:
        return series_power(series_inverse(a, p), -n, p)
    out = [1]+[0]*(len(a)-1)
    while n:
        if n & 1:
            out = series_mul(out, a, p)
        a = series_mul(a, a, p)
        n //= 2
    return out


def difference(p, u, j):
    out = [0]*p
    for a, sign in ((u, 1), (-u, 1), (j, -1), (-j, -1)):
        out[a % p] += sign
    return out


def convolution(a, b):
    p = len(a)
    return [sum(a[j]*b[(k-j) % p] for j in range(p)) for k in range(p)]


def correction_certificate(p, i, j, t):
    di, dt = difference(p, i, j), difference(p, t, j)
    delta_i = [sum(di[a]*comb(a, k) for a in range(k, p)) % p for k in range(p)]
    delta_t = [sum(dt[a]*comb(a, k) for a in range(k, p)) % p for k in range(p)]
    d, e = (i*i-j*j) % p, (t*t-j*j) % p
    assert delta_i[:2] == delta_t[:2] == [0, 0]
    assert delta_i[2] == d and delta_t[2] == e
    quotient_delta = series_mul(delta_t[2:], series_inverse(delta_i[2:], p), p)
    q = [sum(quotient_delta[k]*comb(k, a)*(-1)**(k-a)
             for k in range(a, p-2)) % p for a in range(p)]
    assert sum(q) % p == e*pow(d, -1, p) % p
    product = convolution(di, q)
    assert all((product[a]-dt[a]) % p == 0 for a in range(p))
    v = pow(d, -1, p)
    assert (e*v-sum(q)) % p == 0 and (1-d*v) % p == 0
    return {'p': p, 'labels': [i, j, t], 'd': d, 'e': e, 'v': v,
            'q': q, 'H_A_exponent': (e*v-sum(q))//p,
            'H_B_exponent': (1-d*v)//p,
            'H_linear_exponents': [(dt[a]-product[a])//p for a in range(p)]}


def exponent_ranks(p, i, j, t):
    # p linear factors have the one product relation (c-1 is a pth power).
    # Last two ambient coordinates retain independent formal A,B constants.
    di, dt = difference(p, i, j), difference(p, t, j)
    columns = []
    for family in range(2):
        base = di if family == 0 else dt
        for s in range(p):
            vector = [base[(a-s) % p] for a in range(p)]
            columns.append([vector[a]-vector[-1] for a in range(p-1)]
                           +[int(family == 0), int(family == 1)])
    rank = lambda cols: int(nmod_mat(list(map(list, zip(*cols))), p).rank())
    d, e = (i*i-j*j) % p, (t*t-j*j) % p
    e_column = [0]*(p-1)+[e, -d]
    assert rank(columns[:p]) == p-3
    assert rank(columns) == rank(columns[:p]+[e_column]) == p-2
    return [p-3, p-2]


def quartic_control(p, i, j, t):
    eta = {}
    for a in {(j-t) % p, (j+t) % p, (i-t) % p, (i+t) % p,
              (j-i) % p, (j+i) % p}:
        phase = (1-a)*pow(2, -1, p) % p
        eta[a] = [(-1)**k*sum(comb(phase+r, k) for r in range(a)) % p
                  for k in range(5)]
    common_inverse = series_inverse(series_mul(eta[(i-t) % p], eta[(i+t) % p], p), p)
    A = series_mul(series_mul(eta[(j-t) % p], eta[(j+t) % p], p), common_inverse, p)
    B = series_mul(series_mul(eta[(j-i) % p], eta[(j+i) % p], p), common_inverse, p)
    d, e = (i*i-j*j) % p, (t*t-j*j) % p
    E = series_mul(series_power(A, e, p), series_power(B, -d, p), p)
    coefficient = d*e*(i*i-t*t)*pow(288, -1, p) % p
    assert coefficient != 0
    assert series_power(E, p-1, p) == [1, 0, 0, 0, coefficient]
    return coefficient


def uniform_certificates():
    records, count, saved = [], 0, []
    for p in (7, 11, 13, 17, 19, 37, 59, 101):
        labels = list(permutations(range(1, (p+1)//2), 3)) if p <= 19 else [
            (1, 2, 3), (2, 4, 5), ((p-5)//2, (p-3)//2, (p-1)//2)]
        for i, j, t in labels:
            certificate = correction_certificate(p, i, j, t)
            quartic_control(p, i, j, t)
            exponent_ranks(p, i, j, t)
            if (i, j, t) == (1, 2, 3):
                saved.append(certificate)
        count += len(labels)
        records.append({'p': p, 'triples_checked': len(labels),
                        'group_ring_identity': True, 'scalar_formal_rank': p-3,
                        'joint_formal_rank': p-2, 'quartic_degree': 4,
                        'nonzero_quartic_coefficient': True})
    return {'records': records, 'triples_checked': count, 'saved_integer_certificates': saved}


def field_power(field, a, exponent):
    if exponent < 0:
        return field_power(field, field.inv(a), -exponent)
    out = field.one
    while exponent:
        if exponent & 1:
            out = field.mul(out, a)
        a = field.mul(a, a)
        exponent //= 2
    return out


def field_norm(field, a):
    out = field.one
    for k in range(1, field.p):
        conjugate = sum((coefficient*field.powers[k*j % field.p]
                         for j, coefficient in enumerate(a)), field.zero)
        out = field.mul(out, conjugate)
    return out


def exact_cyclotomic_checks():
    records = []
    for p in (7, 11, 37):
        field = Cyclotomic(p)
        i, j, t = 1, 2, 3
        tau = {u: 2-field.powers[u]-field.powers[-u % p] for u in (i, j, t)}
        A = field.mul(tau[j]-tau[t], field.inv(tau[i]-tau[t]))
        B = A-field.one
        eta_product = lambda a, b: field.mul(field.etas[a % p], field.etas[b % p])
        denominator = eta_product(i-t, i+t)
        assert A == field.mul(eta_product(j-t, j+t), field.inv(denominator))
        assert B == field.mul(eta_product(j-i, j+i), field.inv(denominator))
        d, e = (i*i-j*j) % p, (t*t-j*j) % p
        E = field.mul(field_power(field, A, e), field_power(field, B, -d))
        assert field_norm(field, A) == field_norm(field, B) == field_norm(field, E) == field.one
        epsilon = field_power(field, E, p-1)
        assert field.lambda_valuation(epsilon-field.one) == 4
        coefficient = quartic_control(p, i, j, t)
        # Check an actual specialization of the full integer certificate,
        # not just a modular polynomial identity.
        if p == 7:
            certificate = correction_certificate(p, i, j, t)
            linear = [field.one-2*field.powers[a] for a in range(p)]
            f_values = [field.mul(A, field.mul(
                field.mul(linear[(s-i) % p], linear[(s+i) % p]),
                field.inv(field.mul(linear[(s-j) % p], linear[(s+j) % p]))))
                for s in range(p)]
            g = field.mul(B, field.mul(field.mul(linear[-t % p], linear[t]),
                                      field.inv(field.mul(linear[-j % p], linear[j]))))
            H = field.mul(field_power(field, A, certificate['H_A_exponent']),
                          field_power(field, B, certificate['H_B_exponent']))
            for value, exponent in zip(linear, certificate['H_linear_exponents']):
                H = field.mul(H, field_power(field, value, exponent))
            product = field_power(field, E, -certificate['v'])
            for value, exponent in zip(f_values, certificate['q']):
                product = field.mul(product, field_power(field, value, exponent))
            assert g == field.mul(product, field_power(field, H, p))
        records.append({'p': p, 'labels': [i, j, t], 'A_B_eta_identities': True,
                        'norm_A_B_E': [1, 1, 1], 'v_lambda_E_power_p_minus_1_minus_1': 4,
                        'quartic_coefficient': coefficient, 'P0_degree': p,
                        'P0_artin_conductor': p-3,
                        'P0_relative_discriminant_norm_exponent': (p-1)*(p-3),
                        'rational_p_root_artin_conductor': p+1,
                        'exact_X_equals_2_full_identity_checked': p == 7,
                        'E_coefficients': [str(a) for a in E]})
    return records


def symbolic_and_group_checks():
    i, j, t = sp.symbols('i j t')
    d, e = i*i-j*j, t*t-j*j
    def a(l):
        return (j-t)**l+(j+t)**l-(i-t)**l-(i+t)**l
    def b(l):
        return (j-i)**l+(j+i)**l-(i-t)**l-(i+t)**l
    assert sp.expand(e*a(2)-d*b(2)) == 0
    quartic = sp.factor(e*a(4)-d*b(4))
    assert sp.expand(quartic-10*d*e*(i*i-t*t)) == 0
    records = []
    for p in (7, 11, 13, 19, 37):
        length = p-2
        J = nmod_mat([[int(a == b)+int(a == b+1) for b in range(length)]
                      for a in range(length)], p)
        identity = nmod_mat([[int(a == b) for b in range(length)] for a in range(length)], p)
        L = J-identity
        assert int(L.rank()) == p-3
        assert L**(p-2) == L**(p-1)
        assert int((L**(p-3)).rank()) == 1
        assert J**p == identity
        norm = identity
        for k in range(1, p):
            norm += J**k
        assert norm == nmod_mat(length, length, p)
        records.append({'p': p, 'scalar_group_order': str(p**(p-1)),
                        'joint_group_order_when_epsilon_one': str(p**p),
                        'scalar_abelianization_rank': 2, 'joint_abelianization_rank': 3,
                        'derived_rank': p-3, 'nilpotency_class': p-2, 'exponent': p})
    seed = json.loads((ROOT/'ancestor_recovery_point_fields_checks.json').read_text(encoding='utf-8'))[
        'actual_rational_parameter_seed_7']
    actual_rows = [witness['exact_valuation_row'] for witness in seed['witnesses']]
    assert seed['ell'] == 127 and actual_rows == [[1, 0], [0, 1]]
    assert seed['rational_source_Y7_equals_127_impossible_by_valuation'] is True
    return {'quadratic_character': 0, 'quartic_character': str(quartic),
            'group_matrix_consequences': records,
            'actual_7_rational_parameter_2': {
                'phi': seed['ell'], 'first_input_valuation_rows': actual_rows,
                'E_quartic_coefficient': 1, 'epsilon': 1,
                'scalar_normal_closure_degree': 117649,
                'point_history_normal_closure_degree': 823543,
                'rational_radical_kernel_first_and_second_layer': 0,
                'source_Y_rational': False},
            'higher_closure_equalities_proved_in_manuscript': {
                'from_n_2': 'N_T(n)=N_M(n)=N_E(n)*K(root_p(E))',
                'from_n_3': 'root_p(E) in N_E(n); N_E(n)=N_T(n)=N_M(n)',
                'third_layer_rational_kernel_zero_proved': False,
                'higher_number_fields_enumerated': False}}


def main():
    report = {'scope': 'Single-unit functional identity, exact arithmetic witnesses, and conditional group consequences. No new FLT exponent coverage.',
              'uniform_certificates': uniform_certificates(),
              'exact_cyclotomic_checks': exact_cyclotomic_checks(),
              'symbolic_and_group_checks': symbolic_and_group_checks()}
    sources = [Path(__file__).name,
               'SINGLE_CIRCULAR_UNIT_CORRECTION_AND_SECOND_LAYER_ABELIANIZATION.md',
               'verify_norm_pencil_covers.py',
               'NORM_ORBIT_NORMAL_CLOSURE_AND_MAXIMAL_CLASS.md',
               'JOINT_NORM_INDEPENDENCE_AND_ITERATED_SUPPORT.md',
               'ODD_DEGREE_ANCESTOR_RECOVERY_AND_POINT_FIELDS.md',
               'FIRST_LAYER_RAMIFICATION_AND_RATIONAL_RADICAL_KERNEL.md',
               'SUCCESSOR_NORM_RAMIFICATION_AND_NORM_COLLAPSE.md',
               'ancestor_recovery_point_fields_checks.json']
    report['source_sha256'] = {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}
    target = ROOT/'single_circular_unit_correction_checks.json'
    target.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({'status': 'passed', 'triples': report['uniform_certificates']['triples_checked'],
                      'exact_cyclotomic_primes': len(report['exact_cyclotomic_checks']),
                      'report': str(target)}, ensure_ascii=False))


if __name__ == '__main__':
    main()
