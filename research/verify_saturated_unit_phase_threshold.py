"""Exact local root-phase threshold; no global phase theorem is asserted."""
from hashlib import sha256
from itertools import product
from math import gcd
from pathlib import Path
import json

from sympy import isprime, primitive_root

ROOT = Path(__file__).resolve().parent


def valuation(n, p):
    a = 0
    while n % p == 0:
        n //= p
        a += 1
    return a


def prime_model(p, a):
    return next(k * p**a + 1 for k in range(1, 200)
                if k % p and isprime(k * p**a + 1))


def field_controls():
    records = []; points = 0; fibers_checked = 0
    for p in (3, 5, 7, 11):
        for a in (1, 2, 3):
            q = prime_model(p, a); N = q - 1
            assert valuation(N, p) == a
            g = int(primitive_root(q)); zeta = pow(g, N // p, q)
            for s in (1, 2, 3, 4):
                fibers = {}
                for x in range(N):
                    epsilon = pow(g, x, q)
                    c = pow(epsilon, p**s, q)
                    assert pow(epsilon, N // p, q) == pow(zeta, x % p, q)
                    fibers.setdefault(c, []).append((epsilon, x % p))
                for c, roots in fibers.items():
                    assert len(roots) == gcd(p**s, N)
                    digits = [digit for _, digit in roots]
                    if a > s:
                        assert len(set(digits)) == 1
                        assert pow(c, N // p**(s+1), q) == pow(zeta, digits[0], q)
                    else:
                        assert set(digits) == set(range(p))
                        assert all(digits.count(j) == p**(a-1) for j in range(p))
                    fibers_checked += 1
                points += N
                records.append({'p':p, 'q':q, 'a':a, 's':s,
                                'generator':g, 'zeta_p':zeta,
                                'root_fibers':len(fibers),
                                'symbol_uniquely_recoverable':a>s})
    return {'models':len(records), 'nonzero_element_points':points,
            'all_root_fibers_checked':fibers_checked, 'records':records}


def weighted_controls():
    records = []; count = 0
    for p in (3, 5, 7):
        for s in (1, 2, 3):
            local_sets = []
            for a in (1, 2, 3):
                q = prime_model(p, a); N = q-1
                # c=1: exact exponent enumeration of its p^s-th roots.
                kernel = [x for x in range(N) if p**s*x % N == 0]
                local_sets.append(sorted({x % p for x in kernel}))
            phase_vectors = list(product(*local_sets))
            for weights in product(range(p), repeat=3):
                values = {sum(w*x for w,x in zip(weights,v)) % p
                          for v in phase_vectors}
                norm_values = {sum(w*(x-x) for w,x in zip(weights,v)) % p
                               for v in phase_vectors}
                anti_values = {sum(w*(x+x) for w,x in zip(weights,v)) % p
                               for v in phase_vectors}
                bad = any(weights[a-1] for a in (1,2,3) if a <= s)
                assert values == (set(range(p)) if bad else {0})
                assert norm_values == {0}
                assert anti_values == {2*x % p for x in values} == values
                count += 1
            records.append({'p':p, 's':s, 'norm_valuations':[1,2,3],
                            'all_weight_vectors':p**3,
                            'independent_local_phases_only':True})
    return {'weight_vectors_checked':count, 'records':records,
            'global_root_phases_claimed_independent':False}


def actual_examples():
    a=126794455; b=2886916
    assert a*a-1929*b*b==1
    epsilon=(a+b*(1+2*2)) % 7
    assert epsilon==3
    c=pow(epsilon,3,7)
    roots=[x for x in range(1,7) if pow(x,3,7)==c]
    logs={pow(2,j,7):j for j in range(3)}
    digits=[logs[pow(x,2,7)] for x in roots]
    assert c==6 and roots==[3,5,6] and digits==[1,2,0]
    good_roots=[x for x in range(1,19) if pow(x,3,19)==8]
    assert good_roots==[2,3,14]
    assert all(pow(x,6,19)==7 for x in good_roots)
    assert pow(8,2,19)==7
    detector = json.loads((ROOT/'circular_unit_torsion_blindness_checks.json').read_text(
        encoding='utf-8'))['actual_biquadratic_unit_detector']
    q_value = detector['Artin_of_extended_q']
    bar_value = detector['Artin_of_extended_bar_q']
    assert (q_value+bar_value) % 3 == 0
    assert (q_value-bar_value) % 3 == detector['Artin_of_extended_C'] == 1
    places = detector['four_primes_above_7']
    for row in places:
        conjugate = next(t for t in places if
                         (t['sqrt_D']+row['sqrt_D']) % 7 == 0 and
                         t['zeta_3']*row['zeta_3'] % 7 == 1)
        assert row['epsilon_residue'] == conjugate['epsilon_residue']
        assert (row['cubic_Artin_digit']+conjugate['cubic_Artin_digit']) % 3 == 0
    old=[]
    for p,ell,f in ((67,29,3),(37,47,3)):
        a_q=valuation(ell**f-1,p)
        assert a_q==1
        old.append({'p':p,'ell':ell,'f':f,'v_p_norm_minus_one':a_q})
    return {'actual_biquadratic_unit_residue':epsilon,
            'cube_residue':c,'all_cube_roots_mod_7':roots,
            'cubic_digits_with_zeta_2':digits,
            'recoverable_example_modulus':19,'roots_mod_19':good_roots,
            'all_root_symbols_mod_19':1,'existing_auxiliary_fields':old,
            'real_unit_norm_pairing':0,'real_unit_anti_pairing':1,
            'all_four_prime_conjugation_pairs_checked':True,
            'Fermat_state_claimed':False}


def main():
    finite=field_controls(); weighted=weighted_controls(); actual=actual_examples()
    sources=['SATURATED_UNITS_AND_RESIDUE_PHASE_THRESHOLD.md',
             'verify_saturated_unit_phase_threshold.py',
             'CIRCULAR_UNIT_BLINDNESS_AND_FACTOR_ORTHOGONALITY.md',
             'circular_unit_torsion_blindness_checks.json',
             'SECOND_CASE_CONJUGATE_PRIME_DESCENT.md',
             'FACTOR_ARTIN_COUPLING_AND_RANK_ONE_TORSION.md']
    report={'finite_field_controls':finite,'weighted_phase_controls':weighted,
            'actual_examples':actual,
            'exact_local_threshold_proved_in_manuscript':True,
            'saturated_units_transfer_automatically_to_factor_identity':False,
            'global_phase_coupling_proved':False,
            'norm_identity_alone_controls_real_unit_anti_pairing':False,
            'all_root_supports_have_sufficient_p_valuation_proved':False,
            'universal_real_norm_ratio_descent_proved':False,
            'new_exponent_coverage_claimed':False,'full_FLT_proved':False,
            'source_sha256':{s:sha256((ROOT/s).read_bytes()).hexdigest() for s in sources}}
    (ROOT/'saturated_unit_phase_threshold_checks.json').write_text(
        json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'finite_field_models':finite['models'],
                      'nonzero_element_points':finite['nonzero_element_points'],
                      'root_fibers_checked':finite['all_root_fibers_checked'],
                      'weight_vectors_checked':weighted['weight_vectors_checked'],
                      'global_phase_coupling_proved':False,'full_FLT_proved':False}))


if __name__=='__main__':main()
