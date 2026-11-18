"""Exact certificates for uniform rational-seed Kummer independence.

The three p-adic parameter cases are proved in the manuscript. Finite
parameter checks, symbolic identities and exact field expansions support
that proof and do not themselves prove FLT.
"""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import comb, factorial
from pathlib import Path
import json

import sympy as sp
from flint import nmod_mat
from verify_norm_pencil_covers import Cyclotomic
from verify_single_circular_unit_correction import (
    series_mul, series_inverse, field_power,
)

ROOT = Path(__file__).resolve().parent
LENGTH = 9


def symbolic_identities():
    I, J, T, q = sp.symbols('I J T q')
    def pair_sum(m, U, V):
        return sp.expand(sum(2*comb(m, 2*k)*U**((m-2*k)//2)*V**k
                             for k in range(m//2+1)))
    bernoulli = {2: sp.Rational(1, 6), 4: -sp.Rational(1, 30),
                 6: sp.Rational(1, 42), 8: -sp.Rational(1, 30)}
    H = {2: -q, 4: -(q+6*q*q)/12,
         6: -(q+30*q*q+120*q**3)/360,
         8: -(q+126*q*q+1680*q**3+5040*q**4)/20160}
    a, b, C, D = {}, {}, {}, {}
    for m in H:
        k = bernoulli[m]/(m*factorial(m))
        a[m] = sp.expand(k*(pair_sum(m, J, T)-pair_sum(m, I, T))
                         +H[m]*(I**(m//2)-J**(m//2)))
        b[m] = sp.expand(k*(pair_sum(m, J, I)-pair_sum(m, I, T))
                         +H[m]*(T**(m//2)-J**(m//2)))
        C[m] = sp.expand(k*(pair_sum(m, I, T)-pair_sum(m, J, T)
                            +2*J**(m//2)-2*I**(m//2)))
        D[m] = sp.expand(k*(2*T**(m//2)+pair_sum(m, J, I)
                            -2*I**(m//2)-pair_sum(m, J, T)))
    delta = (I-J)*(I-T)*(J-T)
    generic = sp.factor(a[2]*b[4]-a[4]*b[2])
    assert sp.expand(generic-delta*(1+12*q)**3/3456) == 0
    critical = sp.factor((a[4]*b[8]-a[8]*b[4]).subs(q, -sp.Rational(1, 12)))
    assert sp.expand(critical+delta*(I+J+T)**3/27648000) == 0
    assert sp.expand((a[4]*b[6]-a[6]*b[4]).subs(q, -sp.Rational(1, 12))) == 0
    near = sp.factor(-C[4]*D[8]+C[8]*D[4])
    assert sp.expand(near+I*J*T*delta/27648000) == 0
    assert sp.expand(C[4]*D[6]-C[6]*D[4]) == 0
    assert C[2] == D[2] == 0
    fixed = {I: 1, J: 4, T: 9}
    assert sp.factor(generic.subs(fixed)) == -sp.Rational(5, 144)*(1+12*q)**3
    assert critical.subs(fixed) == sp.Rational(343, 28800)
    assert near.subs(fixed) == sp.Rational(1, 6400)
    near_four = sp.Matrix([[a[m].subs(q, 0), b[m].subs(q, 0), -C[m], D[m]-C[m]]
                          for m in (2, 4, 6, 8)]).subs(fixed).det()
    assert sp.factor(near_four) == -sp.Rational(1, 2764800)
    return {'general_det_2_4': str(generic), 'general_critical_det_4_8': str(critical),
            'general_near_1_det_4_8': str(near),
            'critical_det_4_6': 0, 'near_1_det_4_6': 0,
            'fixed_critical_det_4_8': '343/28800', 'fixed_near_1_det_4_8': '1/6400',
            'fixed_near_1_joint_A_B_f_g_determinant': '-1/2764800',
            'general_log_coefficients': {
                str(m): {'f': str(sp.factor(a[m])), 'g': str(sp.factor(b[m]))} for m in H}}


def constant_series(p):
    eta = {}
    for u in range(1, p):
        phase = (1-u)*pow(2, -1, p) % p
        eta[u] = [sum(pow((phase+r) % p, k, p) for r in range(u))
                  *pow(factorial(k), -1, p) % p for k in range(LENGTH)]
    pair = lambda a, b: series_mul(eta[a % p], eta[b % p], p)
    A = series_mul(pair(2-3, 2+3), series_inverse(pair(1-3, 1+3), p), p)
    B = [(A[k]-int(k == 0)) % p for k in range(LENGTH)]
    assert B == series_mul(pair(2-1, 2+1), series_inverse(pair(1-3, 1+3), p), p)
    C = series_mul(series_mul(pair(2, 2), series_inverse(pair(1, 1), p), p),
                   series_inverse(A, p), p)
    D = [(int(k == 0)-C[k]) % p for k in range(LENGTH)]
    tau = {u: [((2 if k == 0 else 0)-pow(u, k, p)*pow(factorial(k), -1, p)
                 -pow(-u, k, p)*pow(factorial(k), -1, p)) % p
               for k in range(LENGTH)] for u in (1, 2, 3)}
    return A, B, C, D, tau


def logarithm(value, p):
    theta = [(a*pow(value[0], -1, p)-int(k == 0)) % p for k, a in enumerate(value)]
    assert theta[0] == theta[1] == 0
    out, term = [0]*LENGTH, [1]+[0]*(LENGTH-1)
    for m in range(1, LENGTH):
        term = series_mul(term, theta, p)
        scalar = (-1)**(m+1)*pow(m, -1, p) % p
        out = [(a+scalar*b) % p for a, b in zip(out, term)]
    assert all(out[k] == 0 for k in (0, 1, 3, 5, 7))
    return out


def inputs_from_q(q, p, data):
    A, B, _, _, tau = data
    factors = {u: [(int(k == 0)+q*tau[u][k]) % p for k in range(LENGTH)]
               for u in (1, 2, 3)}
    inverse = series_inverse(factors[2], p)
    f = series_mul(A, series_mul(factors[1], inverse, p), p)
    g = series_mul(B, series_mul(factors[3], inverse, p), p)
    assert [(a-b) % p for a, b in zip(f, g)] == [1]+[0]*(LENGTH-1)
    return logarithm(f, p), logarithm(g, p)


def near_one_logs(p, data):
    _, _, C, D, _ = data
    inverse = series_inverse(C, p)
    f, g = inverse, series_mul(D, inverse, p)
    return logarithm(f, p), logarithm(g, p)


def determinant(logs, a, b, p):
    left, right = logs
    return (left[a]*right[b]-left[b]*right[a]) % p


def finite_parameter_checks():
    records, total_q, total_r = [], 0, 0
    for p in (11, 13, 17, 19, 23, 29, 31, 37, 43, 59, 67, 101):
        data = constant_series(p)
        all_logs = {}
        for q in range(p):
            logs = inputs_from_q(q, p, data)
            expected = -5*pow(144, -1, p)*pow(1+12*q, 3, p) % p
            assert determinant(logs, 2, 4, p) == expected
            if (1+12*q) % p:
                assert expected != 0
            else:
                assert logs[0][2] == logs[1][2] == 0
                assert determinant(logs, 4, 6, p) == 0
                assert determinant(logs, 4, 8, p) == 343*pow(28800, -1, p) % p != 0
            all_logs[q] = logs
        near = near_one_logs(p, data)
        assert determinant(near, 4, 6, p) == 0
        assert determinant(near, 4, 8, p) == pow(6400, -1, p) != 0
        log_A, log_B = logarithm(data[0], p), logarithm(data[1], p)
        joint_matrix = nmod_mat([[log_A[m], log_B[m], near[0][m], near[1][m]]
                                 for m in (2, 4, 6, 8)], p)
        assert int(joint_matrix.det()) == -pow(2764800, -1, p) % p != 0
        critical_r = []
        for r in range(p):
            if r == 1:
                continue
            q = r*pow((r-1)**2, -1, p) % p
            logs = all_logs[q]
            assert determinant(logs, 2, 4, p) != 0 or determinant(logs, 4, 8, p) != 0
            if (1+12*q) % p == 0:
                assert (r*r+10*r+1) % p == 0
                critical_r.append(r)
        total_q += p
        total_r += p+1
        records.append({'p': p, 'q_values_checked': p, 'projective_residue_parameters': p+1,
                        'actual_critical_r_residues': critical_r,
                        'near_one_det_4_8': pow(6400, -1, p),
                        'critical_det_4_8': 343*pow(28800, -1, p) % p,
                        'near_1_joint_A_B_f_g_rank': 4,
                        'all_parameters_have_rank_two': True})
    return {'q_values': total_q, 'projective_parameters': total_r, 'records': records}


def exact_field_series(field, value):
    p = field.p
    coefficients = [Fraction(str(a)) for a in value]
    assert all(a.denominator % p != 0 for a in coefficients)
    out = []
    for k in range(LENGTH):
        out.append(sum(a.numerator*pow(a.denominator, -1, p)*pow(j, k, p)
                       for j, a in enumerate(coefficients))*pow(factorial(k), -1, p) % p)
    return out


def exact_cyclotomic_models():
    records = []
    for p in (11, 13, 19, 37):
        field = Cyclotomic(p)
        s = {u: field.powers[u]+field.powers[-u % p] for u in (1, 2, 3)}
        tau = {u: 2-s[u] for u in (1, 2, 3)}
        A = field.mul(tau[2]-tau[3], field.inv(tau[1]-tau[3]))
        B = A-field.one
        near_f = field.mul(A, field.mul(tau[1], field.inv(tau[2])))
        near_g = field.mul(B, field.mul(tau[3], field.inv(tau[2])))
        data = constant_series(p)
        critical_r = [r for r in range(p) if (r*r+10*r+1) % p == 0]
        models = [(2, 1), (1, p), (1, 1), (1+p, 1), (1+p*p, 1)]
        models += [(r, 1) for r in critical_r]
        cases = []
        for a, b in models:
            f_i = (a*a+b*b)*field.one-a*b*s[1]
            f_j = (a*a+b*b)*field.one-a*b*s[2]
            f_t = (a*a+b*b)*field.one-a*b*s[3]
            f = field.mul(A, field.mul(f_i, field.inv(f_j)))
            g = field.mul(B, field.mul(f_t, field.inv(f_j)))
            assert f-g == field.one
            actual = (logarithm(exact_field_series(field, f), p),
                      logarithm(exact_field_series(field, g), p))
            if (a-b) % p == 0:
                expected = near_one_logs(p, data)
            else:
                q = a*b*pow((a-b)**2, -1, p) % p
                expected = inputs_from_q(q, p, data)
            assert actual == expected
            error_depth = None
            if a != b and (a-b) % p == 0:
                depth = 0
                difference = a-b
                while difference % p == 0:
                    depth += 1
                    difference //= p
                error_depth = 2*(p-1)*depth-2
                assert field.lambda_valuation(field.mul(f, field.inv(near_f))-field.one) == error_depth
                assert field.lambda_valuation(field.mul(g, field.inv(near_g))-field.one) == error_depth
                assert error_depth >= p+1
            cases.append({'a': a, 'b': b, 'exact_log_coefficients_f': actual[0],
                          'exact_log_coefficients_g': actual[1],
                          'near_one_relative_error_depth': error_depth})
        records.append({'p': p, 'exact_models': cases})
    return records


def conductor_counts():
    records = []
    for p in (11, 19, 37):
        data = constant_series(p)
        examples = [('ordinary_r_2', inputs_from_q(2, p, data), (2, 4)),
                    ('near_one', near_one_logs(p, data), (4, 8))]
        roots = [r for r in range(p) if (r*r+10*r+1) % p == 0]
        if roots:
            examples.append(('critical_r_'+str(roots[0]),
                             inputs_from_q(-pow(12, -1, p) % p, p, data), (4, 8)))
        for label, logs, depths in examples:
            counts = Counter()
            for a in range(p):
                for b in range(p):
                    if a == b == 0:
                        continue
                    coefficients = [(a*x+b*y) % p for x, y in zip(*logs)]
                    depth = next(k for k in (2, 4, 6, 8) if coefficients[k])
                    counts[p-depth+1] += 1
            expected = Counter({p-depths[0]+1: p*(p-1), p-depths[1]+1: p-1})
            assert counts == expected
            disc = sum(conductor*number for conductor, number in counts.items())
            assert disc == ((p-1)*(p*p-3) if depths == (2, 4) else (p-1)*(p*p-2*p-7))
            records.append({'p': p, 'case': label, 'depths': depths,
                            'conductor_counts': dict(counts),
                            'relative_local_discriminant_exponent': disc})
    return records


def main():
    report = {'scope': 'Uniform local independence for all rational p-adic parameters, fixed labels 1,2,3 and p>=11. No FLT nonexistence claim.',
              'symbolic_identities': symbolic_identities(),
              'finite_parameter_checks': finite_parameter_checks(),
              'exact_cyclotomic_models': exact_cyclotomic_models(),
              'conductor_counts': conductor_counts(),
              'proved_in_manuscript': {
                  'first_pair_independent_for_all_rational_seeds_fixed_1_2_3': True,
                  'all_layer_theorem_independence_hypothesis_discharged_for_these_seeds': True,
                  'local_extension_degree_and_ramification_index': 'p^2',
                  'all_local_normal_layers_totally_ramified': True,
                  'global_number_of_primes_above_p_at_most_p_squared': True,
                  'global_p_prime_unique_and_totally_ramified_when_r_mod_p_is_1': True,
                  'general_original_field_strict_descent_proved': False,
                  'full_FLT_proved': False}}
    sources = [Path(__file__).name,
               'UNIFORM_RATIONAL_SEED_INDEPENDENCE_AND_LOCAL_CONDUCTORS.md',
               'ITERATED_BLOCK_RELATIONS_AND_UNIFORM_RATIONAL_RADICAL_RETENTION.md',
               'verify_norm_pencil_covers.py', 'verify_single_circular_unit_correction.py',
               'DIAGONAL_CONSTANT_DESCENT_AND_THIRD_LAYER_RATIONAL_KERNEL.md',
               'SUCCESSOR_NORM_RAMIFICATION_AND_NORM_COLLAPSE.md']
    report['source_sha256'] = {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}
    target = ROOT/'uniform_rational_seed_independence_checks.json'
    target.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({'status': 'passed', 'q_values': report['finite_parameter_checks']['q_values'],
                      'projective_parameters': report['finite_parameter_checks']['projective_parameters'],
                      'exact_cyclotomic_models': sum(len(r['exact_models']) for r in report['exact_cyclotomic_models']),
                      'conductor_models': len(report['conductor_counts']), 'report': str(target)}, ensure_ascii=False))


if __name__ == '__main__':
    main()
