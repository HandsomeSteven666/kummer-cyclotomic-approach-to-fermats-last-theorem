"""Exact local and group checks for opening real unramified radicals.

The field-theoretic statements are proved in the companion manuscript.
Combinatorial rank models are not assertions about actual radical ranks.
"""
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import comb, factorial
from pathlib import Path
import json

from flint import fmpz_mod_poly_ctx
from verify_norm_pencil_covers import Cyclotomic

ROOT = Path(__file__).resolve().parent


def vp(value, p):
    assert value
    value, out = abs(int(value)), 0
    while value % p == 0:
        value //= p
        out += 1
    return out


def lambda_valuation_mod(poly, p, precision):
    modulus, degree = p**precision, p-1
    zeta = [int(poly[i]) for i in range(degree)]
    coefficients = [sum(zeta[i]*comb(i, j)*(-1)**j for i in range(j, degree)) % modulus
                    for j in range(degree)]
    candidates = [(p-1)*vp(c, p)+j for j, c in enumerate(coefficients) if c]
    assert candidates and min(candidates) < (p-1)*precision
    assert candidates.count(min(candidates)) == 1
    return min(candidates), coefficients


def affine_involution_models():
    models, checked_points = [], 0
    for p, z in [(p, 1) for p in (5, 7, 11, 13, 17, 19, 23, 29, 37, 41)] + [(p, 2) for p in (5, 7, 11, 13)] + [(5, 3)]:
        labels = list(product(range(p), repeat=z))
        expected = p**z
        assert len(labels) == expected
        for shift in labels:
            fixed = 0
            for x in labels:
                y = tuple((b-a) % p for a, b in zip(x, shift))
                assert tuple((b-a) % p for a, b in zip(y, shift)) == x
                fixed += y == x
                checked_points += 1
            assert fixed == 1
        h = (p-1)//2
        paired = (expected-1)//2
        # Tame inertia has one orbit of size 1 and all others of size 2.
        assert 1+2*paired == expected
        absolute_exponent = expected*(h-1)+paired
        L_exponent = expected*(p-2)
        assert L_exponent - 2*absolute_exponent == 1
        # A nonzero Kummer root defines a surjective linear functional on A.
        # After quotienting by t -> -t, the e=1 place and e=2 places have
        # different normalized valuations; do not assign depth d to both.
        deep_kernel_size = sum(x[0] == 0 for x in labels)
        assert deep_kernel_size == expected//p
        deep_ramified = (deep_kernel_size-1)//2
        shallow_ramified = (expected-deep_kernel_size)//2
        assert 1+deep_ramified+shallow_ramified == 1+paired
        for d in (1, 2, 8, 37):
            norm_depth = d + deep_ramified*(2*d) + shallow_ramified
            assert norm_depth == (expected//p)*(h+d)
        models.append({'p': p, 'rank_model': z, 'relative_degree': expected,
                       'real_embeddings': h, 'complex_pairs': h*paired,
                       'p_primes_e1_f1': 1, 'p_primes_e2_f1': paired,
                       'relative_discriminant_exponent': paired,
                       'absolute_discriminant_exponent': absolute_exponent,
                       'one_root_deep_ramified_p_primes': deep_ramified,
                       'one_root_shallow_ramified_p_primes': shallow_ramified,
                       'one_root_fraction_deep_primes_in_L': f'1/{p}',
                       'L_over_E_discriminant_norm_exponent': 1,
                       'actual_radical_rank_claimed': False})
    return {'models': models, 'affine_involution_points_checked': checked_points}


def cyclotomic_local_controls():
    records, branch_checks, quadratic_checks = [], 0, 0
    for p in (5, 7, 11, 13, 37):
        field = Cyclotomic(p)
        h = (p-1)//2
        # Product of quadratic factors in T, with exact Q(zeta_p) coefficients.
        coefficients = [field.one]
        for j in range(1, h+1):
            theta = field.powers[j] + field.powers[p-j]
            factor = [field.one, -theta, field.one]
            expanded = [field.zero for _ in range(len(coefficients)+2)]
            for a, left in enumerate(coefficients):
                for b, right in enumerate(factor):
                    expanded[a+b] += field.mul(left, right)
            coefficients = expanded
            assert field.lambda_valuation(theta*theta % field.phi-4) == 2
            quadratic_checks += 1
        assert coefficients == [field.one]*p
        depths = []
        for d in (1, 2, 3, 8):
            a = field.one + (field.kappa**d) % field.phi
            val_a = field.lambda_valuation(a-field.one)
            val_u = field.lambda_valuation((a**p) % field.phi-field.one)
            assert val_a == 2*d and val_u == p-1+2*d
            branches = []
            for j in range(p):
                val = field.lambda_valuation(field.mul(a, field.powers[j])-field.one)
                assert val == (2*d if j == 0 else 1)
                branches.append(val)
                branch_checks += 1
            # The first completion is F_kappa; other paired completions are K_lambda.
            norm_valuation = val_a//2 + sum(branches[j] for j in range(1, h+1))
            assert norm_valuation == val_u//2
            depths.append({'local_F_kappa_depth': d, 'root_lambda_depths': branches,
                           'norm_kappa_depth': norm_valuation})
        records.append({'p': p, 'quadratic_factor_product_equals_Phi_p': True,
                        'quadratic_discriminants_have_kappa_valuation_one': True,
                        'local_controls': depths,
                        'local_controls_not_nontrivial_global_extensions': True})
    return {'records': records, 'branch_checks': branch_checks,
            'quadratic_discriminant_checks': quadratic_checks}


def actual_unit37():
    p, precision = 37, 6
    definition = json.loads((ROOT/'unit37_counterexample.json').read_text(encoding='utf-8'))
    modulus_hi = p**(precision+1)
    ctx_hi = fmpz_mod_poly_ctx(modulus_hi)
    phi_hi, x_hi = ctx_hi([1]*p), ctx_hi([0, 1])

    def mul_hi(a, b):
        return (a*b) % phi_hi

    def pow_hi(a, n):
        return a.pow_mod(n, phi_hi)

    u0 = ctx_hi([1])
    for a, phase, exponent in zip(definition['a_values'], definition['eta_phases'], definition['exponents_u0']):
        eta = sum((pow_hi(x_hi, (phase+j) % p) for j in range(a)), ctx_hi([]))
        u0 = mul_hi(u0, pow_hi(eta, exponent))
    u_hi = pow_hi(u0, p-1)
    numerator = [int(u_hi[i])-int(i == 0) for i in range(p-1)]
    assert all(x % p == 0 for x in numerator)
    modulus = p**precision
    ctx = fmpz_mod_poly_ctx(modulus)
    phi, one = ctx([1]*p), ctx([1])
    u, b = ctx([int(u_hi[i]) % modulus for i in range(p-1)]), ctx([x//p for x in numerator])

    def mul(a, c):
        return (a*c) % phi

    def power(a, n):
        return a.pow_mod(n, phi)

    assert lambda_valuation_mod(u-one, p, precision)[0] == 38
    assert lambda_valuation_mod(b, p, precision)[0] == 2
    # Independently rebuild its nonzero finite residue class.
    ell, xi, u0_residue = 149, 16, 1
    for a, phase, exponent in zip(definition['a_values'], definition['eta_phases'], definition['exponents_u0']):
        eta = sum(pow(xi, (phase+j) % p, ell) for j in range(a)) % ell
        u0_residue = u0_residue * pow(eta, exponent, ell) % ell
    u_residue = pow(u0_residue, p-1, ell)
    assert u_residue == 6 and pow(u_residue, 4, ell) == 104
    b_residue = (u_residue-1)*pow(p, -1, ell) % ell
    profiles = []
    for cutoff in (2, 4, 8, 12, 18):
        t, b_power, numerator_coefficient = ctx([]), one, 1
        t_residue, b_power_residue = 0, 1
        for k in range(cutoff):
            if k:
                numerator_coefficient *= 1-(k-1)*p
            coefficient = numerator_coefficient*pow(factorial(k), -1, modulus) % modulus
            t += coefficient*b_power
            t_residue = (t_residue + (numerator_coefficient % ell)*pow(factorial(k), -1, ell)*b_power_residue) % ell
            b_power = mul(b_power, b)
            b_power_residue = b_power_residue*b_residue % ell
        residual = (u-power(t, p)) % phi
        val, vector = lambda_valuation_mod(residual, p, precision)
        assert val == (p-1)+2*cutoff
        assert lambda_valuation_mod(t-one, p, precision)[0] == 2
        symbol = None
        if t_residue:
            normalized = u_residue*pow(pow(t_residue, p, ell), -1, ell) % ell
            symbol = pow(normalized, (ell-1)//p, ell)
            assert symbol == 104
        # A leading term below precision is a nonzero exact valuation witness.
        leading = min((j for j, c in enumerate(vector) if c and (p-1)*vp(c, p)+j == val))
        profiles.append({'binomial_cutoff': cutoff, 'first_prime_root_kappa_depth': cutoff,
                         'other_18_primes_root_valuation': 1,
                         'normalized_u_minus_one_kappa_depth': val//2,
                         'norm_identity_kappa_depth': cutoff+18,
                         'residual_lambda_valuation': val,
                         'lambda_coefficient_index_witness': leading,
                         'lambda_coefficient_residue_witness': vector[leading],
                         't_residue_mod_149': t_residue,
                         'normalized_p_power_symbol_mod_149': symbol})
    return {'p': p, 'global_unit_definition_source': 'unit37_counterexample.json',
            'global_non_p_power_witness': {'ell': ell, 'xi': xi, 'u_mod_ell': u_residue,
                                         'u_to_4_mod_ell': 104},
            'normalized_representatives_same_Kummer_class': True,
            'relative_degree_E_over_F': 37, 'degree_E_over_Q': 666,
            'signature': [18, 324], 'p_primes_e1_f1': 1, 'p_primes_e2_f1': 18,
            'relative_discriminant_exponent': 18,
            'absolute_discriminant_exponent': 647,
            'modular_coefficient_precision_p_power': precision,
            'normalization_profiles': profiles,
            'u_claimed_from_a_Fermat_state': False,
            'field_signature_and_splitting_from_proved_theorem_not_black_box_field_solver': True}


def main():
    group = affine_involution_models()
    local = cyclotomic_local_controls()
    actual = actual_unit37()
    sources = ['REAL_RADICAL_BASE_CHANGE_AND_CUSP_DEPTH.md',
               'verify_radical_base_change_cusp_depth.py',
               'UNIT37_GLOBAL_LOCAL_OBSTRUCTION.md', 'unit37_counterexample.json',
               'unit37_deep_congruence.json', 'verify_norm_pencil_covers.py',
               'NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md',
               'GENERAL_JOINT_CUP_RADICAL.md', 'STATE_PRODUCT_IDENTITY_AND_CUP_RADICAL_LIMIT.md',
               'GENERAL_CYCLIC_CUP_RIGIDITY_AND_BLIND_SUBSPACE.md']
    report = {'affine_involution_controls': group, 'exact_local_controls': local,
              'actual_unramified_radical_37': actual,
              'CM_base_change_injectivity_proved_in_manuscript': True,
              'mixed_real_field_signature_and_p_splitting_proved_in_manuscript': True,
              'root_descent_fails_original_uniform_p_depth_condition': True,
              'all_field_extension_strategies_claimed_impossible': False,
              'curve_global_points_computed': False,
              'prior_exact_cup_kernel_and_boundary_identified_as_preexisting': True,
              'new_exponent_coverage_claimed': False, 'full_FLT_proved': False,
              'source_sha256': {s: sha256((ROOT/s).read_bytes()).hexdigest() for s in sources}}
    (ROOT/'radical_base_change_cusp_depth_checks.json').write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({'group_models': len(group['models']),
                      'involution_points': group['affine_involution_points_checked'],
                      'local_root_branches': local['branch_checks'],
                      'actual_normalizations_37': len(actual['normalization_profiles']),
                      'full_FLT_proved': False}))


if __name__ == '__main__':
    main()
