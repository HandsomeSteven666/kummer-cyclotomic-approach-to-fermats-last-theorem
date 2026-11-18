"""Exact cyclotomic ancestor recovery and compressed point-field witnesses.

Irreducibility, number-field degrees, normal closures and height bounds are
proved in the manuscript, not inferred from finite reductions.
"""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json

from flint import nmod_poly
import sympy as sp
from verify_norm_pencil_covers import Cyclotomic

ROOT = Path(__file__).resolve().parent


def exact_model_7():
    p = 7
    field = Cyclotomic(p)
    zero, one = field.zero, field.one
    si = field.powers[1]+field.powers[-1 % p]
    sj = field.powers[2]+field.powers[-2 % p]
    ti, tj, tt = [2-field.powers[b]-field.powers[-b % p] for b in (1, 2, 3)]
    A = field.mul(tj-tt, field.inv(ti-tt))
    C = field.mul(field.mul(tj, field.inv(ti)), field.mul(ti-tt, field.inv(tj-tt)))
    c = field.mul(A, field.mul(5-2*si, field.inv(5-2*sj)))
    assert c not in (zero, one, -one)

    def trim(poly):
        out = list(poly)
        while len(out) > 1 and out[-1] == zero:
            out.pop()
        return out

    def add(left, right):
        return trim([(left[k] if k < len(left) else zero)
                     +(right[k] if k < len(right) else zero)
                     for k in range(max(len(left), len(right)))])

    def scale(poly, scalar):
        return trim([field.mul(scalar, a) for a in poly])

    def mul(left, right):
        out = [zero]*(len(left)+len(right)-1)
        for i, a in enumerate(left):
            for j, b in enumerate(right):
                out[i+j] = out[i+j]+field.mul(a, b)
        return trim(out)

    def power(poly, exponent):
        result = [one]
        for _ in range(exponent):
            result = mul(result, poly)
        return result

    V = [-A, one]
    B = [-field.mul(A, si), sj]
    h0, h1 = [2*one], B
    for _ in range(1, p):
        h0, h1 = h1, add(mul(B, h1), scale(mul(mul(V, V), h0), -one))
    denominator = field.mul(c-one, c-one)
    Q = scale(add(scale(power(V, p), field.mul(c, c)+one), scale(h1, -c)),
              field.inv(denominator))
    assert len(Q) == p+1 and Q[-1] == one
    assert Q[0] == -power([A], p)[0]

    # Independent evaluation in the actual cyclotomic Kummer algebra
    # K[r]/(r^7-c), with no decimal embeddings.
    def reduce_r(poly):
        out = list(poly)
        for k in range(len(out)-1, p-1, -1):
            out[k-p] = out[k-p]+field.mul(out[k], c)
            out[k] = zero
        return trim(out[:p])

    def rmul(a, b):
        return reduce_r(mul(a, b))

    r = [zero, one]
    fi, fj = [one, -si, one], [one, -sj, one]
    product, inverse_numerator = [one], [one]
    for s in range(p):
        fs = [one, -field.mul(sj, field.powers[s]), field.powers[2*s % p]]
        product = rmul(product, fs)
        if s:
            inverse_numerator = rmul(inverse_numerator, fs)
    assert product == [denominator]
    inverse_fj = scale(inverse_numerator, field.inv(denominator))
    assert rmul(fj, inverse_fj) == [one]
    u = scale(rmul(fi, inverse_fj), A)
    value = [zero]
    for coefficient in reversed(Q):
        value = add(rmul(value, u), [coefficient])
    assert value == [zero]

    inverse_r = [zero]*(p-1)+[field.inv(c)]
    assert rmul(r, inverse_r) == [one]
    S = add(r, inverse_r)
    left = rmul(add(u, [-A]), S)
    right = add(scale(u, sj), [-field.mul(A, si)])
    assert left == right
    a0, a1 = [zero], [one]
    for _ in range(1, p):
        a0, a1 = a1, add(rmul(S, a1), scale(a0, -one))
    assert add(rmul(a1, r), scale(a0, -one)) == [c]
    assert a1 != [zero]

    def encode(a):
        return [str(a[k]) if k < len(a) else '0' for k in range(p-1)]

    model = {'p': p, 'basis': ['1']+['zeta^'+str(k) for k in range(1, p-1)],
             'i': 1, 'j': 2, 't': 3, 'rational_parameter_ancestor': '2',
             'A_coefficients': encode(A), 'C_coefficients': encode(C),
             'c1_coefficients': encode(c),
             'Q_coefficients_low_to_high': [encode(a) for a in Q],
             'P2_definition': 'Q(Y^7)', 'P2_degree': 49,
             'Q_f_r_zero_in_exact_Kummer_algebra': True,
             'ancestor_recovery_cross_products_exact': True,
             'Q0_equals_minus_A_to_p': True,
             'source_sha256': {s: sha256((ROOT/s).read_bytes()).hexdigest() for s in
                               ('ODD_DEGREE_ANCESTOR_RECOVERY_AND_POINT_FIELDS.md',
                                'verify_ancestor_recovery_point_fields.py')}}
    (ROOT/'ancestor_recovery_exact_model_7.json').write_text(
        json.dumps(model, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    return model


def valuation_witnesses_127():
    p, ell, modulus = 7, 127, 127**2
    assert sp.isprime(ell) and 2**p-1 == ell
    records = []

    def valuation(a):
        a %= modulus
        assert a
        return int(a % ell == 0)

    for index in (1, 3):
        root = pow(2, pow(index, -1, p), ell)
        error = ((pow(root, p, modulus)-1)//ell) % ell
        step = -error*pow(p*pow(root, p-1, ell), -1, ell) % ell
        zeta = root+ell*step
        assert pow(zeta, p, modulus) == 1
        trace = lambda b: (pow(zeta, b, modulus)+pow(zeta, (-b) % p, modulus)) % modulus
        ti, tj, tt = [(2-trace(b)) % modulus for b in (1, 2, 3)]
        A = (tj-tt)*pow(ti-tt, -1, modulus) % modulus
        c = A*(5-2*trace(1))*pow(5-2*trace(2), -1, modulus) % modulus
        row = [valuation(c), valuation(1-c)]
        assert row == ([1, 0] if index == 1 else [0, 1])
        records.append({'zeta_residue': root, 'zeta_hensel_lift_mod_127_squared': zeta,
                        'c_and_1_minus_c_values_mod_127_squared': [c, (1-c) % modulus],
                        'exact_valuation_row': row})
    return {'ell': ell, 'witnesses': records,
            'rational_source_Y7_equals_127_impossible_by_valuation': True,
            'absolute_only_7_ramification_claimed': False}


def finite_polynomial_factorizations(model):
    p, X, U = 7, sp.symbols('X'), sp.symbols('U')
    records = []

    def evaluate(coeffs, zeta, ell):
        value = 0
        for k, entry in enumerate(coeffs):
            q = Fraction(entry)
            value += q.numerator*pow(q.denominator, -1, ell)*pow(zeta, k, ell)
        return value % ell

    for ell in range(2, 501):
        if not sp.isprime(ell) or (ell-1) % p or ell == 127:
            continue
        primitive = pow(int(sp.primitive_root(ell)), (ell-1)//p, ell)
        for conjugate in range(1, p):
            zeta = pow(primitive, conjugate, ell)
            A = evaluate(model['A_coefficients'], zeta, ell)
            c = evaluate(model['c1_coefficients'], zeta, ell)
            Q = [evaluate(coeffs, zeta, ell) for coeffs in model['Q_coefficients_low_to_high']]
            assert c not in (0, 1, ell-1) and A
            coeffs = [0]*(p*p+1)
            for k, coefficient in enumerate(Q):
                coeffs[p*k] = coefficient
            polynomial = nmod_poly(coeffs, ell)
            unit, factors = polynomial.factor()
            assert int(unit) == 1
            assert all(f.degree() in (1, p) and exponent == 1 for f, exponent in factors)
            product = nmod_poly([1], ell)
            for f, exponent in factors:
                product *= f**exponent
            assert product == polynomial
            if conjugate == 1:
                si = (zeta+pow(zeta, p-1, ell)) % ell
                sj = (zeta*zeta+pow(zeta, p-2, ell)) % ell
                resultant = sp.Poly(sp.resultant(X**p-c,
                    (U-A)*(X**2+1)+(A*si-U*sj)*X, X), U)
                coefficients = [int(resultant.nth(k))*pow((c-1)**2, -1, ell) % ell
                                for k in range(p+1)]
                assert coefficients == Q
            histogram = Counter(f.degree() for f, exponent in factors)
            records.append({'ell': ell, 'zeta_residue': zeta,
                            'factor_degree_counts': dict(histogram),
                            'no_degree_49_inert_factor': True,
                            'polynomial_sha256': sha256(json.dumps(coeffs).encode()).hexdigest()})
    assert records
    return records


def degree_formulas_and_recovery_polynomials():
    S, R = sp.symbols('S R')
    remainders = []
    for p in (7, 11, 13, 17, 37):
        u0, u1 = 0, 1
        for _ in range(1, p):
            u0, u1 = u1, sp.expand(S*u1-u0)
        remainder = sp.rem(R**p, R**2-S*R+1, R)
        assert sp.expand(remainder-(u1*R-u0)) == 0
        remainders.append({'p': p, 'U_p_coefficients': [str(a) for a in sp.Poly(u1, S).all_coeffs()],
                           'power_reduction_identity_exact': True})
    degrees = []
    for p in (7, 11, 37):
        for n in range(1, 7):
            scalar, point, history = p**n, p**(n+1), p**(2*n)
            assert history//scalar == p**n and history//point == p**(n-1)
            degrees.append({'p': p, 'n': n, 'parameter_degree': str(scalar),
                            'current_point_degree': str(point), 'history_degree': str(history),
                            'degrees_are_theorem_consequences_not_field_enumerations': True})
    return {'exact_power_remainders': remainders, 'degree_records': degrees}


def main():
    model = exact_model_7()
    witnesses = valuation_witnesses_127()
    factors = finite_polynomial_factorizations(model)
    formulas = degree_formulas_and_recovery_polynomials()
    sources = ['ODD_DEGREE_ANCESTOR_RECOVERY_AND_POINT_FIELDS.md',
               'verify_ancestor_recovery_point_fields.py',
               'ancestor_recovery_exact_model_7.json',
               'JOINT_NORM_INDEPENDENCE_AND_ITERATED_SUPPORT.md',
               'BASE_IDEAL_TRANSPORT_AND_NORMAL_TOWER_FROBENIUS.md',
               'NORM_ORBIT_NORMAL_CLOSURE_AND_MAXIMAL_CLASS.md',
               'verify_norm_pencil_covers.py']
    report = {'actual_rational_parameter_seed_7': witnesses,
              'exact_cyclotomic_model_file': 'ancestor_recovery_exact_model_7.json',
              'finite_good_prime_factorizations': factors,
              'recovery_and_degree_formulas': formulas,
              'odd_degree_recovery_and_point_field_degrees_proved_in_manuscript': True,
              'normal_closure_equality_requires_fixed_constant_saturation': True,
              'uniform_height_bound_proved_by_placewise_inequality_in_manuscript': True,
              'rational_second_source_coordinate_constructed': False,
              'fixed_degree_Northcott_claimed_applicable': False,
              'strict_global_descent_proved': False,
              'new_exponent_coverage_claimed': False, 'full_FLT_proved': False,
              'source_sha256': {s: sha256((ROOT/s).read_bytes()).hexdigest() for s in sources}}
    (ROOT/'ancestor_recovery_point_fields_checks.json').write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({'exact_cyclotomic_P2_degree': model['P2_degree'],
                      'actual_127_independence_witnesses': len(witnesses['witnesses']),
                      'finite_prime_conjugate_factorizations': len(factors),
                      'exact_remainder_identities': len(formulas['exact_power_remainders']),
                      'point_field_degree_records': len(formulas['degree_records']),
                      'full_FLT_proved': False}))


if __name__ == '__main__':
    main()
