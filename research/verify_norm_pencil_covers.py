"""Exact norm-pencil models, geometric invariants, and local lifting checks.

No global point set of any covering curve is computed or assumed here.
"""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import comb, gcd
from pathlib import Path

from flint import fmpq_poly, nmod_mat
import sympy as sp


ROOT = Path(__file__).resolve().parent


class Cyclotomic:
    def __init__(self, p):
        self.p = p
        self.phi = fmpq_poly([1]*p)
        self.one = fmpq_poly([1])
        self.zero = fmpq_poly([0])
        self.x = fmpq_poly([0,1])
        self.powers = [(self.x**j) % self.phi for j in range(p)]
        self.kappa = self.mul(self.one-self.x,self.one-self.powers[p-1])
        self.etas = {a:self.mul(self.powers[((1-a)*pow(2,-1,p)) % p],
                     self.mul(self.one-self.powers[a],self.inv(self.one-self.x)))
                     for a in range(1,p)}
        self.q = {i:self.inv(2-self.powers[i]-self.powers[p-i])
                  for i in range(1,(p+1)//2)}

    def mul(self, a,b):
        return (a*b) % self.phi

    def inv(self,a):
        g, coefficient, _ = a.xgcd(self.phi)
        assert g == self.one
        return coefficient % self.phi

    def conjugate(self,a):
        return sum((c*self.powers[-j % self.p] for j,c in enumerate(a)),self.zero) % self.phi

    def lambda_valuation(self,a):
        # In the Eisenstein basis 1,lambda,...,lambda^(p-2), distinct terms
        # have valuations in distinct residue classes modulo p-1.
        coeffs = [Fraction(str(c)) for c in a]
        values = []
        for j in range(len(coeffs)):
            c = (-1)**j*sum((coeffs[k]*comb(k,j) for k in range(j,len(coeffs))),Fraction(0))
            if c:
                values.append((self.p-1)*(vp(c.numerator,self.p)-vp(c.denominator,self.p))+j)
        assert values
        assert values.count(min(values)) == 1
        return min(values)


def vp(a,p):
    assert a
    a = abs(a)
    out = 0
    while a % p == 0:
        a //= p
        out += 1
    return out


def encode(a):
    return [str(c) for c in a]


def check_norm_pencil(p):
    field = Cyclotomic(p)
    h = (p-1)//2
    circle_pairs = 0
    for i,j in combinations(range(1,h+1),2):
        actual = field.mul(field.kappa,field.q[i]-field.q[j])
        denominator = field.mul(field.etas[i]**2,field.etas[j]**2)
        expected = field.mul(field.mul(field.etas[(j-i) % p],field.etas[(j+i) % p]),field.inv(denominator))
        assert actual == expected
        assert field.lambda_valuation(field.q[i]-field.q[j]) == -2
        circle_pairs += 1
    norm_checks, triangle_checks = 0,0
    for A,B in ((2,3),(3,-1),(5,2)):
        norms = {}
        for i in range(1,h+1):
            beta = field.mul(A+B*field.powers[i],field.inv(field.one-field.powers[i]))
            value = field.mul(beta,field.conjugate(beta))
            assert value == (A+B)**2*field.q[i]-A*B
            norms[i] = value
            norm_checks += 1
        for i,j,k in combinations(range(1,h+1),3):
            total = sum((field.mul(q,n) for q,n in (
                (field.q[j]-field.q[k],norms[i]),
                (field.q[k]-field.q[i],norms[j]),
                (field.q[i]-field.q[j],norms[k]))),field.zero)
            assert total == field.zero
            triangle_checks += 1
    return {'p':p,'exact_circle_difference_pairs':circle_pairs,
            'actual_norm_checks':norm_checks,'exact_additive_triangle_checks':triangle_checks}


def check_rational_maps():
    tau,W,q,a,u,r = sp.symbols('tau W q a u r')
    reconstructed = (1-2*tau+W)/(2*tau)
    numerator = sp.together(tau*reconstructed**2+(2*tau-1)*reconstructed+tau).as_numer_denom()[0]
    assert sp.rem(numerator, W**2-(1-4*tau),W) == 0
    assert sp.factor(sp.together(1-4*r/(r+1)**2-((r-1)/(r+1))**2)) == 0
    recovered_tau = (q-u*a)/(1-u)
    assert sp.cancel((q-recovered_tau)/(a-recovered_tau)-u) == 0
    polynomial = (1-u)*((1-4*q)-u*(1-4*a))
    assert sp.cancel(polynomial-(1-u)**2*(1-4*recovered_tau)) == 0
    assert sp.Poly(sp.expand(polynomial),u).all_coeffs() == [1-4*a,4*a+4*q-2,1-4*q]
    return {'square_discriminant_criterion':True,'hyperelliptic_quotient_and_inverse':True,
            'all_norms_realizable_from_one_ratio_alone':False}


def check_geometry(p):
    h = (p-1)//2
    rows = [[-1]*(h-1)]+[[int(i==j) for j in range(h-1)] for i in range(h-1)]
    assert nmod_mat(rows,p).rank() == h-1
    assert all(any(x % p for x in row) for row in rows)
    N = p**(h-1)
    gc = 1+p**(h-2)*((h-2)*p-h)//2
    gd = 1+p**(h-2)*((2*h-2)*p-2*h)//2
    assert (2*gc-2)*p == N*(-2*p+h*(p-1))
    assert gd == 2*gc-1+N
    assert (2*gd-2)*p == N*(-2*p+2*h*(p-1))
    assert gcd(2,N) == 1
    return {'p':p,'geometric_Kummer_degree':N,'norm_parameter_branch_points':h,
            'ratio_parameter_branch_points':2*h,'inertia_order':p,
            'g_C':gc,'g_D':gd,'single_pair_hyperelliptic_genus':p-1}


def root_at_minus_one(p,depth):
    z = p**depth
    target = z**p-1
    precision = p*depth+6
    root = -1
    for accuracy in range(2,precision):
        modulus = p**(accuracy+1)
        error = (pow(root,p,modulus)-target) % modulus
        assert error % (p**accuracy) == 0
        digit = -(error//(p**accuracy))*pow(pow(root,p-1,p),-1,p) % p
        root = (root+digit*p**(accuracy-1)) % (p**accuracy)
    assert (pow(root,p,p**precision)+1-z**p) % (p**precision) == 0
    assert vp(root+1,p) == p*depth-1
    ratio_precision = 2*(p-1)*(p*depth-1)-2
    assert ratio_precision > 2*(p-1)
    return {'p':p,'v_p_z':depth,'root_modulus_exponent':precision-1,
            'Fermat_equation_verified_mod_p_exponent':precision,
            'r_residue':str(root),'v_p_r_plus_one':p*depth-1,
            'norm_ratio_minus_one_lambda_valuation':ratio_precision,
            'strict_Hensel_threshold':2*(p-1)}


def model_59():
    p,k,ell,xi = 59,44,709,551
    field = Cyclotomic(p)
    previous = json.loads((ROOT/'state_product_and_cup_radical_limit_checks.json').read_text(encoding='utf-8'))
    boundary = previous['arithmetic_boundary_59']
    assert boundary['irregular_indices'] == [44]
    assert boundary['even_unramified_radical_dimension'] == 1
    assert boundary['direct_local_character_expansion']['zero_characters'] == [44]
    for i in range(2,(p+1)//2):
        assert field.lambda_valuation(field.q[i]-field.q[1]) == -2
        assert field.conjugate(field.q[i]) == field.q[i]
    factors = [{'eta_index':a,'exponent':pow(a,-k,p)} for a in range(1,(p+1)//2)]
    U = 1
    for factor in factors:
        a = factor['eta_index']
        eta = pow(xi,((1-a)*pow(2,-1,p)) % p,ell)*(1-pow(xi,a,ell))*pow(1-xi,-1,ell) % ell
        assert eta
        U = U*pow(eta,factor['exponent'],ell) % ell
    table = {pow(xi,j,ell):j for j in range(p)}
    assert table[pow(U,(ell-1)//p,ell)] == 30
    q1,q2 = field.q[1],field.q[2]
    assert q1 != q2 and 1-4*q1 != field.zero and 1-4*q2 != field.zero
    coefficient_blocks = {'0':encode(1-4*q2),
                          '59':encode(4*q1+4*q2-2),
                          '118':encode(1-4*q1)}
    character_delta = (pow(2,k,p)-1) % p
    assert character_delta
    twists = []
    for s in range(p):
        exponent = 2*s*character_delta
        value = pow(U,exponent,ell)
        digit = table[pow(value,(ell-1)//p,ell)]
        assert digit == 2*s*character_delta*30 % p
        twists.append({'s':s,'rho_equals_U_to_integer_power':exponent,
                       'rho_Kummer_exponent_mod_59':exponent % p,
                       'Frobenius_digit_at_709':digit})
    assert len({x['rho_Kummer_exponent_mod_59'] for x in twists}) == p
    assert len({x['Frobenius_digit_at_709'] for x in twists}) == p
    model = {
        'p':p,'field':{'polynomial':'1+T+...+T^58','chosen_root':'zeta_59',
                       'coefficient_order':'ascending powers T^0,T^1,...,T^57',
                       'coefficients_are_exact_rational_strings':True},
        'q_1':encode(q1),'q_2':encode(q2),
        'U':{'description':'product eta_a^exponent; eta_a=zeta^((1-a)/2)*(1-zeta^a)/(1-zeta)',
             'factors':factors,'residue_mod_709':U,'D_44_at_709':30},
        'curve':'Z^2 = (1-rho*Y^59)*((1-4*q_2)-rho*(1-4*q_1)*Y^59)',
        'coefficient_blocks':coefficient_blocks,
        'coefficient_rule':'at degree 0 multiply by 1; degree 59 by rho; degree 118 by rho^2',
        'character_delta_2_to_44_minus_1':character_delta,
        'twists':twists,'smooth_projective_genus':58,
        'full_global_point_sets_computed':False,
        'pairwise_nonisomorphic_curves_proved':False,
        'all_twists_have_second_case_p_adic_points':True,
    }
    (ROOT/'norm_pencil_models_59.json').write_text(json.dumps(model,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    return {'p':59,'twist_classes':59,'single_pair_genus':58,
            'all_frobenius_digits_distinct':True,'character_delta':character_delta,
            'all_28_q_differences_have_lambda_valuation_minus_two':True}


def main():
    pencil = [check_norm_pencil(p) for p in (5,7,11,13,17,19)]
    geometry = [check_geometry(p) for p in (7,11,13,17,19,37,59)]
    local = [root_at_minus_one(p,m) for p in (7,11,13,37,59) for m in (1,2,3)]
    model = model_59()
    dependencies = ['NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md','verify_norm_pencil_covers.py',
                    'GENERAL_JOINT_CUP_RADICAL.md','STATE_PRODUCT_IDENTITY_AND_CUP_RADICAL_LIMIT.md',
                    'state_product_and_cup_radical_limit_checks.json','norm_pencil_models_59.json']
    report = {'exact_pencil_checks':pencil,'rational_map_identities':check_rational_maps(),
              'geometric_invariants':geometry,'p_adic_source_roots':local,'model_59':model,
              'scope':'Norm-profile realization, geometry, finite twist classes, and p-adic local points.',
              'original_ideal_state_conditions_automatically_satisfied':False,
              'global_cover_points_determined':False,'full_FLT_proved':False,
              'source_sha256':{name:sha256((ROOT/name).read_bytes()).hexdigest() for name in dependencies}}
    (ROOT/'norm_pencil_cover_checks.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    print(json.dumps({'circle_difference_pairs':sum(x['exact_circle_difference_pairs'] for x in pencil),
                      'norm_checks':sum(x['actual_norm_checks'] for x in pencil),
                      'additive_triangles':sum(x['exact_additive_triangle_checks'] for x in pencil),
                      'geometric_models':len(geometry),'p_adic_source_lifts':len(local),
                      'model_59':model}))


if __name__ == '__main__':
    main()
