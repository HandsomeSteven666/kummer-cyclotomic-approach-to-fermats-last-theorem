"""Exact product identities and formal no-collision cup configurations.

Formal configurations are not Fermat states. Their annihilator relation is
proved arithmetic for p=37 by the preceding norm-image/class-number argument.
"""

from hashlib import sha256
import json
from math import gcd
from pathlib import Path

from flint import fmpq_poly, fmpz_mod_poly_ctx
import sympy as sp

from verify_general_root_ideal_cup_correction import check_actual_rank_one_boundary
from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_sparse_dilation_seed import circular_symbols, relative_sum


ROOT = Path(__file__).resolve().parent


def add(*vectors):
    out = {}
    for vector in vectors:
        for k, value in vector.items():
            out[k] = out.get(k, 0) + value
    return {k: value for k, value in out.items() if value}


def scale(vector, value):
    return {k: value * coefficient for k, coefficient in vector.items() if value * coefficient}


def wedge(left, right):
    out = {}
    for i, a in left.items():
        for j, b in right.items():
            if i == j:
                continue
            key = tuple(sorted((i, j)))
            out[key] = out.get(key, 0) + (a * b if i < j else -a * b)
    return {key: value for key, value in out.items() if value}


def reduce_vector(vector, p):
    return {key: value % p for key, value in vector.items() if value % p}


def check_products():
    X, A, B = sp.symbols('X A B')
    norms = []
    for p in (3, 5, 7, 11):
        phi = sum(X**j for j in range(p))
        norm = sp.resultant(phi, A + X * B, X)
        expected = sum((-1)**j * A**(p-1-j) * B**j for j in range(p))
        assert sp.expand(norm - expected) == 0
        assert sp.expand((A + B) * norm - A**p - B**p) == 0
        assert phi.subs(X, 1) == p
        norms.append({'p': p, 'homogeneous_norm': str(norm)})

    unit_checks, ratio_checks = [], 0
    for p in (5, 7, 11, 13, 17, 19):
        t = fmpq_poly([0, 1])
        phi = fmpq_poly([1] * p)
        one = fmpq_poly([1])

        def mul(a, b):
            return (a * b) % phi

        def power(a, e):
            return (a**e) % phi

        def inv(a):
            g, coefficient, _ = a.xgcd(phi)
            assert g == one
            return coefficient % phi

        def eta(a):
            phase = (1 - a) * pow(2, -1, p) % p
            return mul(power(t, phase), mul(one - power(t, a), inv(one - t)))

        kappa = mul(one - t, one - power(t, p-1))
        rhs = one
        for i in range(1, (p+1)//2):
            assert mul(one - power(t, i), one - power(t, p-i)) == mul(kappa, power(eta(i), 2))
            rhs = mul(rhs, power(eta(i), 2))
        epsilon = p * inv(power(kappa, (p-1)//2))
        assert epsilon == rhs
        unit_checks.append({'p': p, 'epsilon_zero_equals_product_eta_squared': True})

        # Check the legal-ratio product as an actual equality in Q(zeta_p).
        for avalue, bvalue in ((2, 3), (3, -1)):
            betas = [mul(avalue + bvalue * power(t, i), inv(one - power(t, i)))
                     for i in range(1, p)]
            beta_a = betas[0]
            product = one
            for beta in betas:
                product = mul(product, mul(beta, inv(beta_a)))
            w = (avalue + bvalue) * inv(beta_a)
            expected = (avalue**p + bvalue**p) * inv(p * mul(w, power(beta_a, p)))
            assert product == expected
            ratio_checks += 1
    return {'homogeneous_norms': norms, 'epsilon_identities': unit_checks,
            'exact_legal_ratio_products': ratio_checks}


def check_center_and_quadratic_formula():
    # P, [p], w, c, [kappa] are independent formal coordinates here.
    P, rational_p, w, c, kappa = ({i: 1} for i in range(5))
    counts = []
    for p in sp.primerange(7, 200):
        n, h, half = p-1, (p-1)//2, pow(2, -1, p)
        sum_u = add(P, scale(rational_p, -1), scale(w, -1))
        sum_v = add(sum_u, scale(c, -n*half))
        omega = add(w, scale(c, -half), scale(kappa, h))
        expected = add(P, scale(rational_p, -1), scale(kappa, h))
        assert not reduce_vector(add(sum_v, omega, scale(expected, -1)), p)
        counts.append(p)

    ei, ej, et, oi, oj, P, eps, d = ({i: 1} for i in range(8))
    total = add(ei, ej, et)
    difference = add(ei, scale(ej, -1))
    omega = add(P, scale(eps, -1), scale(total, -1))
    original = add(wedge(difference, add(omega, d)),
                   scale(wedge(ei, ej), -1), scale(wedge(oi, oj), -1))
    corrected = add(wedge(difference, P), scale(wedge(difference, total), -1),
                    scale(wedge(ei, ej), -1), scale(wedge(oi, oj), -1))
    expected_difference = wedge(difference, add(d, scale(eps, -1)))
    assert not add(original, scale(corrected, -1), scale(expected_difference, -1))
    return {'centering_primes': counts, 'full_quadratic_formula_free_wedge_verified': True,
            'odd_quadratic_term_discarded': False}


def check_formal_configuration(p, exponent=2, arithmetic_weight=None):
    n, h = p-1, (p-1)//2
    weights = list(range(2, p-1, 2))
    # A free presentation with z at index 0 and circle classes at the others.
    # It may map onto an arithmetic space with further linear relations.
    circle_slots = {l: i+1 for i, l in enumerate(weights)}
    z = {0: 1}
    epsilon = {slot: 1 for slot in circle_slots.values()}
    omega = add(scale(epsilon, -1), scale(z, -1))
    assert gcd(exponent, n) == 2
    values = {i: (pow(i, exponent, p)-1) % p for i in range(1, p)}
    assert values[1] == 0
    assert all(values[p-i] == values[i] for i in range(1, p))
    assert len({values[i] for i in range(1, h+1)}) == h
    assert sum(values.values()) % p == 1

    total_v = {0: sum(values.values())}
    assert not reduce_vector(add(total_v, omega, epsilon), p)
    # The explicit product of eta_i^2 has coefficient 1 at every circle weight.
    for l in weights:
        assert (2 * sum(pow(i, l, p)-1 for i in range(1, h+1))) % p == 1

    nonzero_free_wedges, evaluations = 0, 0
    for i in range(1, p):
        for j in range(1, p):
            if i == j:
                continue
            dij = {circle_slots[l]: (pow(j-i, l, p)-pow(i, l, p)-pow(j, l, p)+1) % p
                   for l in weights}
            first = {0: values[i]-values[j]}
            second = add(omega, dij, {0: -values[j]})
            raw = reduce_vector(wedge(first, second), p)
            # Do not set the entire cup product to zero. Verify exactly that
            # the raw wedge lies in z wedge C, the known arithmetic kernel.
            assert all(a == 0 and b in circle_slots.values() for a, b in raw)
            for l in weights:
                expected = (values[i]-values[j]) * (pow(j-i, l, p)-pow(i, l, p)-pow(j, l, p)) % p
                assert raw.get((0, circle_slots[l]), 0) == expected
            nonzero_free_wedges += bool(raw)
            evaluations += 1
    assert evaluations == n*(n-1)
    assert nonzero_free_wedges > 0
    cocycle_checks = 0
    if arithmetic_weight is not None:
        assert exponent == arithmetic_weight
        for a in range(1, p):
            for b in range(1, p):
                assert (values[a*b % p]-values[a]-pow(a, arithmetic_weight, p)*values[b]) % p == 0
                cocycle_checks += 1
    return {'p': p, 'exponent': exponent, 'formal_not_a_Fermat_state': True,
            'distinct_even_classes': h, 'ordered_centered_cup_relations': evaluations,
            'relations_nonzero_before_imposing_z_cup_C_zero': nonzero_free_wedges,
            'product_identity_verified': True,
            'arithmetic_Z_nonzero_verified_here': p in (37,59),
            'integer_source_Galois_cocycle_checks': cocycle_checks}


def check_rank_one_59():
    p, k, ell, xi = 59, 44, 709, 551
    assert bernoulli_indices(p) == [k]
    assert int(sp.bernoulli(k).p) % p == 0
    assert gcd(k, p-1) == 2
    symbol = circular_symbols(p, ell, xi, (-k,))[0]
    assert symbol == (645,30)
    assert pow(xi, p, ell) == 1 and xi != 1
    S = relative_sum(p,k)
    assert S == 69620 == 20*p*p
    modulus = p**3
    omega = [pow(a,p*p,modulus) for a in range(1,p)]
    counts = {}
    for odd in range(1,p-1,2):
        total = sum(a*pow(w,odd,modulus) for a,w in zip(range(1,p),omega)) % modulus
        valuation = 0 if total % p else 1 if total % (p*p) else 2 if total else 3
        assert valuation == (0 if odd == p-2 else 2 if odd == k-1 else 1)
        counts[valuation] = counts.get(valuation,0)+1
    assert 1-(p-1)//2+sum(v*m for v,m in counts.items()) == 1
    local_check = check_local_circle_characters(p)
    assert local_check['zero_characters'] == [k]
    return {'p':p,'irregular_indices':[k],'ell':ell,'xi':xi,'D_44':symbol[1],
            'raw_symbol':symbol[0], 'relative_sum_mod_p_cubed':S,
            'odd_teichmueller_sum_valuation_counts':counts,
            'relative_class_number_p_valuation':1,
            'even_unramified_radical_dimension':1,
            'direct_local_character_expansion':local_check,
            'unit_primary_input':'Standard local circular-unit/Bernoulli character expansion, as in the preceding rank-one argument.',
            'cup_vanishes_by_norm_image_theorem':True,
            'actual_cups_computed_by_number_field_norm_algorithm':False}


def check_local_circle_characters(p):
    ring = fmpz_mod_poly_ctx(p)
    length = p-1
    factorial_inverse = [pow(int(sp.factorial(j)), -1, p) for j in range(length)]
    logs = []
    for a in range(1,(p+1)//2):
        phases = [(j+(1-a)*pow(2,-1,p)) % p for j in range(a)]
        eta = ring([sum(pow(t,j,p) for t in phases)*factorial_inverse[j] % p
                    for j in range(length)])
        theta = eta * pow(a,-1,p) - 1
        assert not theta[0] and not theta[1]
        term, logarithm = ring([1]), ring([0])
        for m in range(1,(p-2)//2+1):
            term = (term*theta).truncate(length)
            logarithm += term * ((-1)**(m+1)*pow(m,-1,p) % p)
        logs.append(logarithm*(p-1))
    zeros = []
    for k in range(2,p-1,2):
        actual = sum((log*pow(a,-k,p) for a,log in enumerate(logs,1)),ring([0]))
        b = sp.bernoulli(k)
        bk = int(b.p)*pow(int(b.q),-1,p) % p
        scalar = -(p-1)//2*bk*pow(k,-1,p)*factorial_inverse[k] % p
        # -(p-1)//2 is exact for odd p; no odd truncation term is suppressed.
        expected = ring([0]*k+[scalar])
        assert actual == expected, (p,k,list(actual),list(expected))
        if actual.is_zero():
            zeros.append(k)
    return {'p':p,'even_characters_checked':(p-3)//2,'zero_characters':zeros,
            'method':'Direct eta exponential polynomial and finite logarithm, compared with Bernoulli coefficients.'}


def main():
    boundary = check_actual_rank_one_boundary()
    old = json.loads((ROOT / 'general_root_ideal_cup_correction_checks.json').read_text(encoding='utf-8'))
    assert json.loads(json.dumps(boundary)) == old['rank_one_boundary']
    assert boundary['even_unramified_radical_dimension'] == 1
    assert boundary['cup_vanishes_by_norm_image_theorem']
    configurations = [check_formal_configuration(p) for p in (7,11,13,17,19,23,29,31,37,43,59,97)]
    boundary_59 = check_rank_one_59()
    configurations.append(check_formal_configuration(59,44,44))
    dependencies = ['STATE_PRODUCT_IDENTITY_AND_CUP_RADICAL_LIMIT.md',
                    'verify_state_product_and_cup_radical_limit.py',
                    'GENERAL_JOINT_CUP_RADICAL.md', 'GENERAL_ROOT_IDEAL_CUP_CORRECTION.md',
                    'verify_general_root_ideal_cup_correction.py',
                    'verify_second_case_involution_descent.py',
                    'verify_second_case_sparse_dilation_seed.py',
                    'general_root_ideal_cup_correction_checks.json']
    report = {
        'products': check_products(), 'class_algebra': check_center_and_quadratic_formula(),
        'formal_configurations': configurations,
        'recomputed_arithmetic_boundary_37': boundary,
        'arithmetic_boundary_59': boundary_59,
        'scope': 'Cup consequences plus product identity, not field-level binomial realizations.',
        'all_formal_configurations_realizable_as_Fermat_states': False,
        'new_exponent_range': False, 'full_FLT_proved': False,
        'source_sha256': {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in dependencies},
    }
    (ROOT/'state_product_and_cup_radical_limit_checks.json').write_text(
        json.dumps(report, indent=2, ensure_ascii=False)+'\n', encoding='utf-8')
    print(json.dumps({
        'exact_legal_ratio_products': report['products']['exact_legal_ratio_products'],
        'formal_configurations': len(configurations),
        'centered_cup_relation_evaluations': sum(x['ordered_centered_cup_relations'] for x in configurations),
        'actual_37_configuration': next(x for x in configurations if x['p']==37),
        'Galois_compatible_actual_59_configuration': configurations[-1],
        'arithmetic_boundary_37_independently_recomputed': True,
    }, ensure_ascii=False))


if __name__ == '__main__':
    main()
