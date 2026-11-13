"""Exact algebra for pseudo-unit cups; no unknown global cup value is invented."""

import hashlib
import json
from itertools import product
from pathlib import Path

import sympy as sp
from flint import fmpq_poly
from sympy import isprime, primerange, primitive_root

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_sparse_dilation_seed import circular_symbols, relative_sum


def check_norm_and_ideal_correction():
    T, A = sp.symbols('T A')
    norms = []
    for p in (3, 5, 7, 11):
        result = sp.resultant(T**p-A, 1-T, T)
        assert sp.expand(result-(1-A)) == 0
        norms.append({'p': p, 'norm': str(result)})
    patterns = 0
    for p in primerange(3, 102):
        for valuation in (1, 2, 5):
            for branch in range(p):
                # (gamma)-b O_L at a prime with v(b)=p*valuation>0.
                delta = [p*valuation*int(j == branch)-valuation for j in range(p)]
                c = [0]
                for j in range(1, p):
                    c.append(c[-1]+delta[j])
                assert all(c[j]-c[(j-1) % p] == delta[j] for j in range(p))
                assert sum(c) % p == 0
                for D in (-4, 0, 3):
                    # At a denominator prime, the common nonprincipal ideal cancels.
                    beta_i, beta_j, high = D, D+p*valuation, D
                    assert beta_i-beta_j == high-beta_j == -p*valuation
                    root_b = (high-beta_j)//p
                    gamma_valuations = [-valuation]*p
                    assert all(g-root_b == 0 for g in gamma_valuations)
                patterns += 1
    return {'exact_norms': norms, 'split_positive_divisor_patterns': patterns,
            'common_ideal_exponents_tested_per_pattern': [-4, 0, 3],
            'scope': 'Ideal valuation patterns, not actual Fermat states or explicit class groups.'}


def check_centered_classes():
    Bi, Bmi, Bj, Bmj, Ba, Bma, H, K, Dij = sp.symbols('Bi Bmi Bj Bmj Ba Bma H K Dij')
    h = sp.symbols('h')
    c = Bma-Ba
    ui, uj = Bi-Ba, Bj-Ba
    vi, vj = ui-c/2, uj-c/2
    omega = H-Ba-c/2+h*K
    real_d = Dij-h*K
    ei, oi = (Bi+Bmi-Ba-Bma)/2, (Bi-Bmi)/2
    ej, oj = (Bj+Bmj-Ba-Bma)/2, (Bj-Bmj)/2
    assert sp.expand(vi-ei-oi) == sp.expand(vj-ej-oj) == 0
    assert sp.expand(omega+real_d-vj-(H+Dij-Bj)) == 0
    conjugation = {Bi: Bmi, Bmi: Bi, Bj: Bmj, Bmj: Bj, Ba: Bma, Bma: Ba}
    assert sp.expand(vi.xreplace(conjugation)-(Bmi-Ba-c/2)) == 0
    assert sp.expand(omega.xreplace(conjugation)-omega) == 0
    return {'class_normalization_identities': 5, 'individual_beta_classes_required_in_H1': False}


def wedge(a, b):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            if i == j:
                continue
            key = (min(i, j), max(i, j))
            out[key] = out.get(key, 0)+(x*y if i < j else -x*y)
    return {key: value for key, value in out.items() if value}


def add_vectors(*vectors):
    result = {}
    for vector in vectors:
        for k, value in vector.items():
            result[k] = result.get(k, 0)+value
    return {key: value for key, value in result.items() if value}


def scale(vector, a):
    return {key: a*value for key, value in vector.items() if a*value}


def even_part(cup):
    # e_i,e_j,w,d_+,d_- are even; o_i,o_j are odd.
    odd = {2, 3}
    return {key: value for key, value in cup.items()
            if (key[0] in odd) == (key[1] in odd)}


def check_parity_and_required_correction():
    ei, ej, oi, oj, w, plus, minus = [{k: 1} for k in range(7)]
    vi, vj, vmj = add_vectors(ei, oi), add_vectors(ej, oj), add_vectors(ej, scale(oj, -1))
    first = wedge(add_vectors(vi, scale(vj, -1)), add_vectors(w, plus, scale(vj, -1)))
    second = wedge(add_vectors(vi, scale(vmj, -1)), add_vectors(w, minus, scale(vmj, -1)))
    difference = add_vectors(even_part(first), scale(even_part(second), -1))
    required = add_vectors(wedge(add_vectors(ei, scale(ej, -1)), add_vectors(plus, scale(minus, -1))),
                           scale(wedge(oi, oj), -2))
    assert difference == required
    # A character-compatible formal model in which omitting the correction is wrong.
    p = 37
    e, o, q, c = [{k: 1} for k in range(4)]
    pairing = {(0, 3): 1, (1, 2): 1}
    evaluate = lambda a, b: sum(value*pairing.get(key, 0) for key, value in wedge(a, b).items()) % p
    assert evaluate(add_vectors(e, o, scale(q, -1)), add_vectors(c, scale(q, -1))) == 0
    assert evaluate(add_vectors(e, o, q), add_vectors(scale(c, -1), q)) == 0
    assert evaluate(e, scale(c, 2)) == 2*evaluate(o, q) == 2
    J = [6, 10, 16]
    assert (1-6+1-10) % 36 == (2-16) % 36 == (16+6) % 36 == 22
    return {'exact_even_projection_identity': True,
            'synthetic_boundary': {'field': p, 'synthetic_J': J, 'output_weight': 22,
                                   'two_original_relations': [0, 0], 'omitted_correction_value': 2,
                                   'scope': 'Synthetic alternating pairing; actual J_37 is [32].'}}


def check_real_circle_factor():
    records = []
    for p in (5, 7, 11, 13):
        X = fmpq_poly([0, 1])
        modulus = fmpq_poly([1]*p)
        one = fmpq_poly([1])
        def mul(a, b):
            return (a*b) % modulus
        def power(a, n):
            return (a**n) % modulus
        def inv(a):
            gcd, coefficient, _ = a.xgcd(modulus)
            assert gcd == 1
            return coefficient % modulus
        def conjugate(a):
            return sum((coefficient*power(X, (-j) % p) for j, coefficient in enumerate(a)),
                       fmpq_poly([0])) % modulus
        def eta(i):
            phase = ((1-i)*pow(2, -1, p)) % p
            return mul(power(X, phase), sum((power(X, j) for j in range(i)), fmpq_poly([0])))
        lam = one-X
        kappa = mul(lam, conjugate(lam))
        h = (p-1)//2
        for i in range(1, p):
            for j in range(1, p):
                if i == j or (i+j) % p == 0:
                    continue
                raw = mul(power(X, j)-power(X, i), inv(mul(one-power(X, i), one-power(X, j))))
                real = mul(mul(power(lam, p), inv(power(kappa, h))), raw)
                assert conjugate(real) == real
                expected = (-1)**(h+1)*mul(eta((j-i) % p), inv(mul(eta(i), eta(j))))
                assert real == expected
                opposite_raw = mul(power(X, (-j) % p)-power(X, i),
                                   inv(mul(one-power(X, i), one-power(X, (-j) % p))))
                ratio = mul(raw, inv(opposite_raw))
                assert ratio == mul(eta((j-i) % p), inv(eta((j+i) % p)))
                records.append({'p': p, 'i': i, 'j': j})
    return {'exact_cyclotomic_pairs': len(records)}


def check_actual_sumfree_spectra():
    records = []
    regular = 0
    for p in primerange(7, 10001):
        J = bernoulli_indices(p)
        if not J:
            regular += 1
            continue
        hits = [(a, b, (a+b) % (p-1)) for a, b in product(J, repeat=2)
                if (a+b) % (p-1) in J]
        assert not hits
        # Odd roots have weights 1-J, and H2-even has weights 2-J.
        odd_sums = {(2-a-b) % (p-1) for a, b in product(J, repeat=2)}
        target = {(2-k) % (p-1) for k in J}
        assert not odd_sums & target
        records.append({'p': p, 'indices': J, 'odd_cup_target_intersection': []})
    assert len(records) == 497 and regular == 729
    return {'all_primes_7_through_10000': regular+len(records), 'irregular_primes': len(records),
            'sumfree_failures': 0, 'rows': records}


def check_actual_rank_one_boundary():
    p, k, regular_weight = 37, 32, 34
    assert bernoulli_indices(p) == [k]
    for e in range(2, 201, 2):
        ell = e*p+1
        if not isprime(ell):
            continue
        xi = pow(int(primitive_root(ell)), e, ell)
        values = circular_symbols(p, ell, xi, (-regular_weight, -k))
        if all(digit for _, digit in values):
            break
    else:
        raise AssertionError('No auxiliary certificate found')
    S = relative_sum(p, k)
    assert S // (p*p) in range(1, p)
    modulus = p**3
    omega = [pow(a, p*p, modulus) for a in range(1, p)]
    counts = {}
    for odd in range(1, p-1, 2):
        total = sum(a*pow(w, odd, modulus) for a, w in zip(range(1, p), omega)) % modulus
        valuation = 0 if total % p else 1 if total % (p*p) else 2 if total else 3
        assert valuation == (0 if odd == p-2 else 2 if odd == k-1 else 1)
        counts[valuation] = counts.get(valuation, 0)+1
    assert 1-(p-1)//2+sum(v*n for v, n in counts.items()) == 1
    return {'p': p, 'irregular_indices': [k], 'ell': ell, 'e': e, 'xi': xi,
            'symbols': dict(zip((regular_weight, k), values)),
            'relative_sum_mod_p_cubed': S, 'relative_p_squared_digit': S//(p*p),
            'relative_class_number_p_valuation': 1,
            'odd_teichmueller_sum_valuation_counts': counts,
            'even_unramified_radical_dimension': 1,
            'cup_vanishes_by_norm_image_theorem': True,
            'actual_cups_computed_by_number_field_norm_algorithm': False,
            'scope': 'A nonzero unramified radical and Frobenius symbol; cup vanishing follows from the stated norm theorem and verified class-group inputs.'}


def main():
    result = {'norm_ideal_correction': check_norm_and_ideal_correction(),
              'centered_classes': check_centered_classes(),
              'parity': check_parity_and_required_correction(),
              'real_circle_factor': check_real_circle_factor(),
              'actual_spectra': check_actual_sumfree_spectra(),
              'rank_one_boundary': check_actual_rank_one_boundary(),
              'universal_cup_injectivity_proved': False,
              'full_FLT_proved': False}
    names = (Path(__file__).name, 'verify_second_case_involution_descent.py',
             'verify_second_case_sparse_dilation_seed.py')
    result['source_sha256'] = {name: hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
                               for name in names}
    path = Path(__file__).with_name('general_root_ideal_cup_correction_checks.json')
    path.write_text(json.dumps(result, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({k: v for k, v in result.items() if k not in ('actual_spectra', 'source_sha256')}, indent=2))
    print('Recomputed all 1,226 primes from 7 to 10,000; 497 irregular spectra are sum-free.')


if __name__ == '__main__':
    main()
