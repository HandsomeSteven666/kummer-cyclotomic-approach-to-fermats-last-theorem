"""Rational norm valuation saturation and the missing rational Kummer line.

Herbrand and the pseudo-unit exact sequence are written mathematical inputs,
not replaced by these finite checks. No global FLT solution is constructed.
"""

from fractions import Fraction
from hashlib import sha256
import json
from math import gcd
from pathlib import Path

import sympy as sp

from verify_norm_pencil_covers import Cyclotomic, vp


ROOT = Path(__file__).resolve().parent


def phi_value(x,y,p):
    assert x+y
    numerator = x**p+y**p
    assert numerator % (x+y) == 0
    result = numerator//(x+y)
    assert result > 0
    assert result == sum((-1)**j*x**(p-1-j)*y**j for j in range(p))
    return result


def lift_unity(p,ell,root,precision):
    assert root != 1 and pow(root,p,ell) == 1
    modulus = ell
    for _ in range(1,precision):
        next_modulus = modulus*ell
        error = (pow(root,p,next_modulus)-1) % next_modulus
        assert error % modulus == 0
        derivative = p*pow(root,p-1,ell) % ell
        digit = -(error//modulus)*pow(derivative,-1,ell) % ell
        root += digit*modulus
        modulus = next_modulus
    assert pow(root,p,modulus) == 1
    return root,modulus


def prime_norm_pattern(x,y,p,ell,exponent):
    assert sp.isprime(ell) and ell != p and ell % p == 1
    assert (x+y) % ell and x % ell and y % ell
    root = -x*pow(y,-1,ell) % ell
    root,modulus = lift_unity(p,ell,root,exponent+1)
    norms = []
    for i in range(1,(p+1)//2):
        z = pow(root,i,modulus)
        zi = pow(z,-1,modulus)
        beta = (x+y*z)*pow(1-z,-1,modulus) % modulus
        conjugate = (x+y*zi)*pow(1-zi,-1,modulus) % modulus
        value = beta*conjugate % modulus
        assert value
        valuation = vp(value,ell)
        assert valuation == (exponent if i == 1 else 0)
        norms.append(valuation)
    assert exponent == vp(phi_value(x,y,p),ell)
    return {'p':p,'x':x,'y':y,'ell':ell,'v_ell_Phi':exponent,
            'norm_valuations_at_selected_split_prime':norms,
            'ratio_valuation_is_multiple_of_p':exponent % p == 0}


def check_prime_valuations():
    rows = []
    sample_pairs = []
    for p,bound in ((5,22),(7,14),(11,18),(13,20)):
        count = 0
        for y in range(1,bound+1):
            for x in range(-bound,bound+1):
                if not x or not x+y or gcd(x,y)!=1 or x*y % p == 0 or (x+y) % p:
                    continue
                phi = phi_value(x,y,p)
                assert vp(phi,p) == 1
                assert gcd(abs(x+y),phi) == p
                sample_pairs.append({'p':p,'x':x,'y':y})
                factors = sp.factorint(phi)
                for ell,exponent in factors.items():
                    ell,exponent = int(ell),int(exponent)
                    if ell != p:
                        rows.append(prime_norm_pattern(x,y,p,ell,exponent))
                count += 1
                if count == 16:
                    break
            if count == 16:
                break
        assert count == 16

    # Exercise nonzero exponents divisible by p at one genuine split prime.
    # The other prime factors are NOT asserted to satisfy a global norm equation.
    constructed = []
    for p in (5,7,11,13):
        ell = next(e*p+1 for e in range(2,100,2) if sp.isprime(e*p+1))
        root = pow(int(sp.primitive_root(ell)),(ell-1)//p,ell)
        root,modulus = lift_unity(p,ell,root,p+1)
        x = -root+ell**p
        x += (-(x+1)*pow(modulus,-1,p) % p)*modulus
        assert (x+1) % p == 0
        assert vp(phi_value(x,1,p),ell) == p
        constructed.append(prime_norm_pattern(x,1,p,ell,p))
    return {'sample_primitive_pairs':sample_pairs,'actual_prime_ideal_patterns':rows,
            'constructed_p_divisible_valuation_patterns':constructed,
            'constructed_global_norm_equation_solutions':False}


def pth_unit_root_mod_p_power(value,p,precision):
    assert value % (p*p) == 1
    root = 1
    for accuracy in range(2,precision):
        modulus = p**(accuracy+1)
        error = (pow(root,p,modulus)-value) % modulus
        assert error % (p**accuracy) == 0
        digit = -(error//(p**accuracy))*pow(pow(root,p-1,p),-1,p) % p
        root = (root+digit*p**(accuracy-1)) % (p**accuracy)
    assert (pow(root,p,p**precision)-value) % (p**precision) == 0
    return root


def uniform_local_pair(p):
    x,y = p*p+p-1,p+1
    assert gcd(x,y) == 1 and x*y % p
    s = x+y
    assert s == p*(p+2) and vp(s,p) == 1
    phi = phi_value(x,y,p)
    assert vp(phi,p) == 1
    quotient = phi//p
    assert quotient % (p*p) == 1
    precision = 10
    root = pth_unit_root_mod_p_power(quotient,p,precision)
    assert pow(x,p-1,p*p) == 1+p
    assert pow(y,p-1,p*p) == (1-p) % (p*p)
    assert 2*p-4 >= p+1
    assert vp(p*s,p) == 2 and 2 % p
    row = {'p':p,'x':x,'y':y,'v_p_x_plus_y':1,
           'quotient_mod_p_squared':quotient % (p*p),
           'quotient_pth_root_residue':root,
           'root_equation_verified_mod_p_exponent':precision,
           'norm_ratios_local_power_depth':2*p-4,
           'global_norm_equation_excluded_by_character_p_minus_2':True,
           'original_local_Fermat_equation_satisfied':False}
    if p in (5,7):
        factors = {int(q):int(v) for q,v in sp.factorint(phi).items()}
        assert all(sp.isprime(q) for q in factors)
        row['exact_Phi_factorization'] = factors
    return row


def check_local_odd_character(p):
    x,y = p*p+p-1,p+1
    field = Cyclotomic(p)
    labels = range(1,p) if p <= 19 else (1,2,3,p-1)
    actual = []
    for a in labels:
        z = field.powers[a]
        Q = -field.mul(x+y*z,field.inv(y+x*z))
        delta = Q-field.one
        assert field.lambda_valuation(delta) == p-2
        # lambda^(p-2) coefficient in the Eisenstein basis is minus the
        # coefficient of zeta^(p-2), since p-2 is odd.
        leading = -Fraction(str(delta[p-2]))
        assert leading.denominator % p
        digit = leading.numerator*pow(leading.denominator,-1,p) % p
        assert digit == 4*pow(a,-1,p) % p
        actual.append({'a':a,'lambda_valuation':p-2,'leading_digit':digit})
    projections = []
    for weight in range(p-1):
        digit = sum(pow(p-1,-1,p)*pow(a,-weight,p)*4*pow(a,-1,p)
                    for a in range(1,p)) % p
        assert digit == (4 if weight == p-2 else 0)
        projections.append(digit)
    assert p > 3 and 6 % p and p-2 != 1
    return {'p':p,'actual_number_field_leading_terms':actual,
            'all_character_projection_digits':projections,
            'surviving_character':p-2,
            'global_vanishing_input':'Herbrand for B_2=1/6 plus the pseudo-unit exact sequence.',
            'Herbrand_proved_by_this_finite_calculation':False}


def check_recovery_identity():
    # Algebraic reconstruction is parameter-level, not a constructed x,y pair.
    rows = []
    for prime in (5,7,11,13,37,59):
        for m in (1,2,3):
            for A,Bvalue in ((1,2),(-2,3),(3,5)):
                s = prime**(prime*m-1)*A**prime
                reconstructed_z = prime**m*A*Bvalue
                assert prime*s*Bvalue**prime == reconstructed_z**prime
                assert vp(prime*s,prime) % prime == 0
                rows.append({'p':prime,'m':m,'A':A,'B':Bvalue})
    return {'integer_factor_reconstruction_identities':len(rows),
            'these_parameters_claimed_to_realize_x_y':False}


def main():
    prime_data = check_prime_valuations()
    uniform = [uniform_local_pair(p) for p in (5,7,11,13,17,19,37,59,101)]
    odd = [check_local_odd_character(p) for p in (5,7,11,13,19,37,59)]
    dependencies = ['RATIONAL_NORM_SATURATION_AND_LINEAR_CLASS.md','verify_rational_norm_saturation.py',
                    'verify_norm_pencil_covers.py','NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md',
                    'FIRST_CASE_LOCAL_GLOBAL_PAIRING.md','GENERAL_ROOT_IDEAL_CUP_CORRECTION.md']
    report = {'prime_ideal_valuation_checks':prime_data,'uniform_local_pairs':uniform,
              'regular_character_obstruction_checks':odd,'recovery':check_recovery_identity(),
              'scope':'Exact valuation patterns, local quotient roots, odd character, and linear-factor reconstruction.',
              'quotient_equation_universally_insoluble_proved':False,
              'original_deep_local_Fermat_points_excluded':False,
              'new_continuous_exponent_range':False,'full_FLT_proved':False,
              'source_sha256':{name:sha256((ROOT/name).read_bytes()).hexdigest() for name in dependencies}}
    (ROOT/'rational_norm_saturation_checks.json').write_text(
        json.dumps(report,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    print(json.dumps({'primitive_integer_pairs':len(prime_data['sample_primitive_pairs']),
                      'split_prime_patterns':len(prime_data['actual_prime_ideal_patterns']),
                      'p_divisible_patterns':len(prime_data['constructed_p_divisible_valuation_patterns']),
                      'uniform_local_pair_examples':len(uniform),
                      'actual_odd_number_field_checks':sum(len(x['actual_number_field_leading_terms']) for x in odd),
                      'character_projector_checks':sum(len(x['all_character_projection_digits']) for x in odd),
                      'reconstruction_identities':report['recovery']['integer_factor_reconstruction_identities']}))


if __name__ == '__main__':
    main()
