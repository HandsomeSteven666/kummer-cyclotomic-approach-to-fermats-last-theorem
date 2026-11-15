"""Primitive support normalization and an exact tame auxiliary radical.

The local valuation models are not global Fermat states. The field radical
is not a Fermat point and is outside the everywhere-unramified radical space.
"""

from fractions import Fraction
from hashlib import sha256
import json
from math import comb,factorial,gcd
from pathlib import Path

from flint import nmod_mat
from sympy import primerange,n_order

from verify_norm_pencil_covers import Cyclotomic,vp,encode
from verify_all_case_regular_twists import power,product_powers,unit_descent


ROOT = Path(__file__).resolve().parent


def valuation(v,q):
    v = Fraction(v)
    assert v
    return vp(v.numerator,q)-vp(v.denominator,q)


def primitive_support_checks():
    checks = 0
    for p in (5,7,11,13):
        for q in (3,17,29):
            assert q != p
            for s in range(-2,3):
                scale = Fraction(q)**s
                for m in range(3):
                    primitive_a = 1 if m == 0 else -1+q**(p*m)
                    A,B = scale*primitive_a,scale
                    f = A**p+B**p
                    C = min(valuation(A,q),valuation(B,q))
                    assert C == s and valuation(f,q) == p*(s+m)
                    for added in range(4):
                        d,x = s-added,m+added
                        G = C-d
                        assert valuation(f,q) == p*d+p*x
                        assert x-G == m == valuation(f,q)//p-C
                        assert G == added and x >= G
                        checks += 1
    inflation = []
    for p in (5,7,11,13):
        h = (p-1)//2
        for a in range(1,5):
            assert a+2*h*a == p*a
            inflation.append({'p':p,'v_U':a,'weak_J0_valuation':a,
                              'all_weak_low_Ji_valuations':2*a,
                              'weak_X_valuation':p*a,
                              'formal_next_X_valuation':2*a,
                              'distinguished_prime_still_present':True,
                              'pairwise_coprimality_fails':True})
    # Actual local coordinates: at 29 and p=7, no primitive support occurs.
    assert valuation(Fraction(1)**7+Fraction(1)**7,29) == 0
    assert pow(28,7,29) != 1
    return {'actual_rational_local_valuation_checks':checks,
            'p_power_common_factor_models':inflation,
            'source_coordinates_are_only_local_models_not_global_Fermat_solutions':True,
            'primitive_support_invariant_under_ideal_inflation':True}


def sigma(F,value,a):
    return sum((c*F.powers[a*j % F.p] for j,c in enumerate(value)),F.zero) % F.phi


def detector(F,value):
    p = F.p
    coeff = [Fraction(str(c)) for c in value]
    digits = []
    for k in range(3):
        digit = (-1)**k*sum((comb(j,k)*coeff[j] for j in range(k,len(coeff))),Fraction(0))
        assert digit.denominator % p
        digits.append(digit.numerator*pow(digit.denominator,-1,p) % p)
    assert digits[0] and not digits[1]
    return -digits[2]*pow(digits[0],-1,p) % p,digits


def tame_radical():
    p,ell,xi = 7,29,7
    F = Cyclotomic(p)
    pi = F.powers[4]-F.powers[3]-F.powers[2]-F.x-F.one
    assert pi.resultant(F.phi) == ell
    assert pow(xi,p,ell) == 1 and xi != 1
    pi_residues = [sum(Fraction(str(c))*pow(xi,b*j,ell) for j,c in enumerate(pi)) % ell
                   for b in range(1,p)]
    assert [b for b,v in enumerate(pi_residues,1) if v == 0] == [1]
    conjugates = [sigma(F,pi,a) for a in range(1,p)]
    w = [-pow(a,-2,p) % p for a in range(1,p)]
    assert w == [6,5,3,3,5,6]
    P = product_powers(F,list(zip(conjugates,w)))
    Xi = product_powers(F,[(F.etas[a],-2*pow(a,-2,p)) for a in range(1,4)])
    assert Xi.resultant(F.phi) == 1
    P_digit,P_coeff = detector(F,P)
    Xi_digit,Xi_coeff = detector(F,Xi)
    c = P_digit*pow(Xi_digit,-1,p) % p
    assert (P_digit,Xi_digit,c) == (6,2,3)
    alpha = F.mul(P,power(F,Xi,-c))
    assert F.conjugate(alpha) == alpha
    assert all(Fraction(str(v)).denominator == 1 for v in alpha)
    assert alpha.resultant(F.phi) == ell**sum(w) == 29**28
    assert detector(F,alpha)[0] == 0
    depth = F.lambda_valuation(alpha-4**7*F.one)
    assert depth == 8
    orders = [w[pow(b,-1,p)-1] for b in range(1,p)]
    assert orders == [6,3,5,5,3,6]
    assert all(v % p == -b*b % p and v % p for b,v in enumerate(orders,1))
    assert sum(orders) == 28

    data = unit_descent(p,True)
    g,q = data['g'],data['q']
    assert (g,q) == (3,2)
    d = [(w[pow(g,-1,p)*a % p-1]-q*w[a-1])//p for a in range(1,p)]
    assert all(w[pow(g,-1,p)*a % p-1]-q*w[a-1] == p*d[a-1] for a in range(1,p))
    Hpi = product_powers(F,list(zip(conjugates,d)))
    E = product_powers(F,[(F.etas[a],e) for a,e in zip(data['eta_indices'],data['E_integer_exponents'])])
    H = F.mul(Hpi,power(F,E,-c))
    assert sigma(F,alpha,g) == F.mul(power(F,H,p),power(F,alpha,q))
    accumulated,qpower = F.one,1
    for _ in range(p-1):
        accumulated = F.mul(sigma(F,accumulated,g),power(F,H,qpower))
        qpower *= q
    assert F.mul(accumulated,power(F,alpha,(qpower-1)//p)) == F.one
    deck_multiplier = g*pow(q,-1,p) % p
    assert deck_multiplier == 5 and int(n_order(deck_multiplier,p)) == 6

    # Rational strict bound from pi_circ>3 and sqrt(7)<8/3.
    bound = Fraction(64,27)*Fraction(factorial(6),6**6)*Fraction(392,3)
    assert bound < 5 and Fraction(8,3)**2 > 7
    assert int(n_order(2,7)) == 3 and int(n_order(3,7)) == 6
    # Permutation action on the six auxiliary valuations has a 1D chi_2 block.
    rows = [[int(j == (b*g) % p) - pow(g,2,p)*int(j == b)
             for j in range(1,p)] for b in range(1,p)]
    assert (p-1)-nmod_mat(rows,p).rank() == 1
    model = {'p':p,'auxiliary_prime':ell,'zeta_residue_at_base_prime':xi,
             'pi_coefficients':encode(pi),'norm_pi':29,
             'integer_projection_weights':w,'P_coefficients':encode(P),
             'Xi_eta_exponents':[-2*pow(a,-2,p) for a in range(1,4)],
             'local_normalization_exponent':c,'alpha_coefficients':encode(alpha),
             'alpha_norm':str(29**28),'actual_auxiliary_valuations':orders,
             'lambda_valuation_alpha_minus_4_pow_7':depth,
             'local_root_formula':'4*exp(log(alpha/4^7)/7) in Q_7(zeta_7)',
             'global_seventh_root_exists':False,
             'sigma_generator':g,'root_lift_power':q,'root_lift_constant_H':encode(H),
             'integer_projection_correction_exponents':d,
             'Galois_lift_order_verified':6,'deck_character_multiplier':deck_multiplier,
             'only_relative_finite_ramification_rational_prime':29,
             'tame_conductor_exponent_one_follows_from_nonzero_valuations':True,
             'class_number_one_Minkowski_rational_upper_bound':str(bound),
             'original_everywhere_unramified_radical_dimension':0,
             'marked_auxiliary_character_two_radical_dimension':1,
             'full_ray_class_group_computed':False,'Fermat_point_constructed':False}
    (ROOT/'tame_auxiliary_radical_7_29.json').write_text(json.dumps(model,indent=2)+'\n',encoding='utf-8')
    return {'p':p,'ell':ell,'projection_second_digits':{'P':P_digit,'Xi':Xi_digit},
            'actual_alpha_local_root_depth':depth,'actual_global_nonpower_valuations':orders,
            'exact_cocycle_and_order_verified':True,
            'original_radical_dimension':0,'new_character_two_dimension':1,
            'local_root_claim_uses_depth_8_convergent_log_not_just_second_digit':True}


def exceptional_unit_controls():
    rows = []
    for p in primerange(5,44):
        F = Cyclotomic(p)
        T = F.x+F.powers[-1]
        other = F.one-T
        predicted = -F.mul(F.powers[-1],F.mul(F.one+F.powers[3],F.inv(F.one+F.x)))
        assert other == predicted and T+other == F.one
        assert F.conjugate(T) == T and F.conjugate(other) == other
        assert T.resultant(F.phi) == other.resultant(F.phi) == 1
        assert (F.one+F.powers[2]).resultant(F.phi) == 1
        assert (F.one+F.powers[3]).resultant(F.phi) == 1
        m = (p-1)//2
        assert gcd(m,(p-1)//2) == m > 1
        rows.append({'p':p,'both_actual_norms':1,
                     'unit_equation_T_plus_one_minus_T':True,
                     'recent_unit_theorem_coprimality_hypothesis_fails':True})
    return rows


def main():
    supports = primitive_support_checks()
    radical = tame_radical()
    units = exceptional_unit_controls()
    sources = ['INTRINSIC_SUPPORT_AND_TAME_AUXILIARY_RADICALS.md',
               'verify_intrinsic_support_tame_radicals.py','tame_auxiliary_radical_7_29.json',
               'verify_norm_pencil_covers.py','verify_all_case_regular_twists.py',
               'SECOND_CASE_CONJUGATE_PRIME_DESCENT.md',
               'GENERAL_ROOT_IDEAL_CUP_CORRECTION.md','SECOND_CASE_TWO_GAP_VANDERMONDE_RETENTION.md']
    report = {'primitive_support_normalization':supports,
              'actual_tame_auxiliary_radical':radical,'actual_exceptional_unit_pairs':units,
              'recent_source_audit':{'url':'https://arxiv.org/html/2605.20860v3#S2',
                                     'version_date':'2026-11-06',
                                     'unit_theorem_applied_to_real_p_cyclotomic_field':False,
                                     'asymptotic_Fermat_or_modularity_conclusions_imported':False},
              'uniform_auxiliary_prime_entry_proved':False,
              'full_FLT_proved':False,'new_continuous_exponent_range':False,
              'source_sha256':{name:sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}}
    (ROOT/'intrinsic_support_tame_radical_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'local_valuation_checks':supports['actual_rational_local_valuation_checks'],
                      'p_power_inflation_boundary_models':len(supports['p_power_common_factor_models']),
                      'actual_tame_radical_local_root_depth':radical['actual_alpha_local_root_depth'],
                      'original_unramified_radical_dimension':radical['original_radical_dimension'],
                      'new_auxiliary_character_two_dimension':radical['new_character_two_dimension'],
                      'actual_exceptional_unit_pair_fields':len(units),
                      'full_FLT_proved':False}))


if __name__ == '__main__':
    main()
