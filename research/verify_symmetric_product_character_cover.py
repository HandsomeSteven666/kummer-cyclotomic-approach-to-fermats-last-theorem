"""Exact symmetric product-cover controls, not a global FLT proof.

The quotient cubic must split over Q to reconstruct rational Fermat coordinates.
Finite checks supplement, rather than replace, the proofs and named foundations.
"""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import sympy as sp
from sympy import primerange, primitive_root

from verify_all_case_regular_twists import (
    family, theta, unit_descent, power, quadratic_point_check,
)
from verify_norm_pencil_covers import Cyclotomic
from verify_three_pencil_character_covers import weights, geometric_rank


ROOT = Path(__file__).resolve().parent
r,s,T = sp.symbols('r s T')


def newton_polynomials(n):
    polys = [sp.Poly(3,r,s),sp.Poly(1,r,s),sp.Poly(1-2*r,r,s)]
    for k in range(3,n+1):
        polys.append(polys[-1]-sp.Poly(r,r,s)*polys[-2]+sp.Poly(s,r,s)*polys[-3])
    return polys


def numerator(t,R,S):
    return R*R-t*R**3-t*S+(t*t+t-2)*R*S+(1-t)**3*S*S


def exact_symbolic_controls():
    a,b,c,t = sp.symbols('a b c t')
    e1,e2,e3 = a+b+c,a*b+a*c+b*c,a*b*c
    actual = sp.prod((u+v)**2-t*u*v for u,v in ((a,b),(a,c),(b,c)))
    predicted = (e1**2*e2**2-t*e2**3-t*e1**3*e3
                 +(t*t+t-2)*e1*e2*e3+(1-t)**3*e3**2)
    assert sp.expand(actual-predicted) == 0
    assert sp.expand((a+b)*(a+c)*(b+c)-(e1*e2-e3)) == 0

    j = (t*t-t+1)**3/(t*t*(1-t)**2)
    summed = 12*t*(1-t)-1+12*(t-1)/t**2-12*t/(1-t)**2
    assert sp.cancel(summed-(35-12*j)) == 0
    cubic = T**3-T**2+r*T-s
    disc = r*r-4*r**3-4*s-27*s*s+18*r*s
    assert sp.discriminant(cubic,T) == disc
    example = sp.Poly(T**3-T**2-2*T+1,T)
    assert example.is_irreducible and sp.discriminant(example) == 49

    polys = newton_polynomials(19)
    nchecks = 0
    # Homogenize in polynomial rings before expanding: avoid rational-expression
    # cancellation whose intermediate denominators grow unnecessarily.
    E1,E2,E3 = [sp.Poly(v,a,b,c) for v in (e1,e2,e3)]
    p1 = [E1**k for k in range(20)]
    p2 = [E2**k for k in range(10)]
    p3 = [E3**k for k in range(7)]
    for n in range(1,20):
        expression = sp.Poly(0,a,b,c)
        for (i,k),coefficient in polys[n].terms():
            expression += coefficient*p1[n-2*i-3*k]*p2[i]*p3[k]
        assert expression == sp.Poly(a**n+b**n+c**n,a,b,c)
        nchecks += 1
    # The degree-six invariant fiber, including multiplicities at special t.
    z = sp.symbols('z')
    orbit = [t,1-t,1/t,1/(1-t),(t-1)/t,t/(t-1)]
    fiber = (z*z-z+1)**3-j*z*z*(1-z)**2
    assert sp.cancel(fiber-sp.prod(z-v for v in orbit)) == 0
    return {'generic_symmetric_numerator_identity':True,
            'Newton_identities_checked_symbolically':nchecks,
            'summed_twist_equals_35_minus_12_j':True,
            'degree_six_invariant_fiber_identity':True,
            'cubic_discriminant_identity':True,
            'irreducible_square_discriminant_example_not_claimed_on_Fermat_quotient':True}


def scalar_family(p,include_vectors=False):
    previous = family(p,True)
    images = {}
    for o in previous['orbits']:
        values = {sum(theta(p,t)) % p for t in o}
        assert len(values) == 1
        e = values.pop()
        assert e not in images
        images[e] = o
    data = unit_descent(p,True)
    g,q = data['g'],data['q']
    h = (p-1)//2
    w = weights(p,2)[:h]
    inverse = pow(g,-1,p)
    def index(x):
        x %= p
        return min(x,p-x)-1
    d = [(w[index(inverse*a)]-q*w[a-1])//p for a in range(1,h+1)]
    assert all(w[index(inverse*a)]-q*w[a-1] == p*d[a-1] for a in range(1,h+1))
    accumulated = [0]*h
    qpower = 1
    for _ in range(p-1):
        accumulated = [accumulated[index(inverse*a)]+qpower*d[a-1] for a in range(1,h+1)]
        qpower *= q
    assert all(x+(qpower-1)//p*y == 0 for x,y in zip(accumulated,w))
    N = {0,*images}
    assert len(N) == 1+len(images)-int(0 in images)
    out = {'p':p,'scalar_twists':sorted(N),
           'first_case_orbit_to_scalar_twist':[{'e':e,'t_representative':o[0],'orbit':o}
                                               for e,o in sorted(images.items())],
           'zero_twist_shared_with_first_case':0 in images,
           'half_index_exact_descent_order':p-1}
    if include_vectors:
        out.update({'g':g,'q':q,'half_indices':list(range(1,h+1)),
                    'half_weights':w,'half_function_correction_exponents':d,
                    'Xi_eta_indices':data['eta_indices'],
                    'Xi_integer_exponents':data['Xi_integer_exponents'],
                    'E_integer_exponents':data['E_integer_exponents']})
    return out


def genus_controls(p):
    base = (p-1)*(p-2)//2
    quotient = (p-1)*(p-5)//12
    assert 12*quotient == (p-1)*(p-5)
    differential_count = sum((p-6-3*k)//2+1 for k in range((p-6)//3+1))
    assert differential_count == quotient
    assert 2*base-2 == 6*(2*quotient-2)+3*(p+1)+4
    lower = 1+p*(quotient-1)
    assert lower == 1+p*(p*p-6*p-7)//12
    return {'p':p,'Fermat_genus':base,'symmetric_quotient_genus':quotient,
            'invariant_differential_count':differential_count,
            'single_root_pullback_genus':1+p*p*(p-3)//2,
            'symmetric_product_cover_degree':p,'symmetric_product_cover_genus':lower,
            'three_root_cover_to_symmetric_product_degree':6*p*p}


def exact_cyclotomic_product_check(p):
    F = Cyclotomic(p)
    w = weights(p,2)
    checks = 0
    def constant(v):
        v = Fraction(v)
        return F.one*v.numerator/v.denominator
    samples = [(1,2,3),(2,3,-1),(3,5,-2),(1,-2,4)]
    for a,b,c in samples:
        e1,e2,e3 = a+b+c,a*b+a*c+b*c,a*b*c
        assert e1*(a+b)*(a+c)*(b+c)
        R,S = Fraction(e2,e1*e1),Fraction(e3,e1**3)
        direct,predicted = F.one,F.one
        for j in range(1,p):
            z = F.powers[j]
            Fj = F.mul(constant(a)+b*z,F.inv(p*(F.one-z)*(a+b)))
            Gj = F.mul(constant(a)+c*z,F.inv(constant(a+c)))
            Hj = F.mul(constant(b)+c*z,F.inv(constant(b+c)))
            direct = F.mul(direct,power(F,F.mul(F.mul(Fj,Gj),Hj),w[j-1]))
        for j in range(1,(p+1)//2):
            tj = F.mul(F.one-F.powers[j],F.one-F.powers[-j % p])
            rr,ss = constant(R),constant(S)
            N = (rr*rr-F.mul(tj,power(F,rr,3))-F.mul(tj,ss)
                 +F.mul(F.mul(tj,tj)+tj-constant(2),F.mul(rr,ss))
                 +F.mul(power(F,F.one-tj,3),F.mul(ss,ss)))
            M = F.mul(N,F.inv(p*p*F.mul(tj,constant((R-S)**2))))
            predicted = F.mul(predicted,power(F,M,w[j-1]))
        assert direct == predicted
        checks += 1
    # The geometric class is nonzero, assuming the explicitly named Rohrlich kernel.
    assert geometric_rank(p,[2])['geometric_rank'] == 3
    return {'p':p,'exact_actual_cyclotomic_product_identities':checks,
            'three_geometric_classes_independent_relative_to_Rohrlich':True,
            'samples_are_ambient_function_controls_not_rational_Fermat_points':True}


def finite_field_quotient_fibers(p,ell):
    assert ell > 3 and ell != p
    polys = newton_polynomials(p)
    terms = polys[p].terms()
    def evaluate(R,S):
        return sum(int(c)*pow(R,m[0],ell)*pow(S,m[1],ell) for m,c in terms) % ell
    source = {}
    for a in range(ell):
        for b in range(ell):
            c = (1-a-b) % ell
            if (pow(a,p,ell)+pow(b,p,ell)+pow(c,p,ell)) % ell:continue
            R,S = (a*b+a*c+b*c) % ell,a*b*c % ell
            source.setdefault((R,S),set()).add((a,b,c))
    rational_quotient = split_fibers = 0
    irreducible_or_partially_split = 0
    for R in range(ell):
        for S in range(ell):
            if evaluate(R,S):continue
            rational_quotient += 1
            # Exhaustive roots with synthetic division, including multiplicities.
            coefficients = [1,ell-1,R,(-S) % ell]
            roots = []
            for root in range(ell):
                while len(coefficients)>1:
                    reduced = [coefficients[0]]
                    for v in coefficients[1:-1]:
                        reduced.append((v+root*reduced[-1]) % ell)
                    if (coefficients[-1]+root*reduced[-1]) % ell:
                        break
                    coefficients = reduced
                    roots.append(root)
            fully_split = len(coefficients) == 1
            assert fully_split == ((R,S) in source)
            if fully_split:
                split_fibers += 1
                from itertools import permutations
                assert source[(R,S)] == set(permutations(roots))
            else:
                irreducible_or_partially_split += 1
    return {'p':p,'ell':ell,'affine_quotient_points':rational_quotient,
            'fully_split_cubic_fibers':split_fibers,
            'quotient_points_without_F_ell_source':irreducible_or_partially_split,
            'every_split_fiber_equals_all_coordinate_permutations':True}


def model_59():
    p = 59
    data = scalar_family(p,True)
    assert data['scalar_twists'] == [0,15,24]
    assert {row['t_representative']:row['e'] for row in data['first_case_orbit_to_scalar_twist']} == {4:24,5:15}
    poly = newton_polynomials(p)[p]
    info = {'p':p,'base_quotient_equation':'P_59(r,s)=0 with Newton recurrence',
            'P_59_monomials':[{'r_degree':m[0],'s_degree':m[1],'integer_coefficient':int(c)}
                               for m,c in poly.terms()],
            'N_T':'r^2-T*r^3-T*s+(T^2+T-2)*r*s+(1-T)^3*s^2',
            'M_T':'N_T/(59^2*T*(r-s)^2)',
            'root_equation':'U^59=product(M_tj^w_j,j=1..29)/Xi^e',
            't_j':'(1-zeta^j)*(1-zeta^(-j))',
            'genera_and_degrees':genus_controls(p),'exact_descent_data':data,
            'sigma_U':'product(M_tj^d_j)*E^(-e)*U^q',
            'rational_reconstruction':'T^3-T^2+r*T-s splits over Q with three nonzero roots',
            'necessary_real_region':'s<r<-1 and discriminant>0',
            'affine_non_cuspidal_rational_points_computed':False,
            'full_FLT_proved':False}
    (ROOT/'symmetric_product_cover_59.json').write_text(json.dumps(info,indent=2)+'\n',encoding='utf-8')
    return info


def first_case_59_local_exclusion():
    """All noncuspidal F_709 sources plus every cusp family, two embeddings.

    This closes only p=59 first case. The zero twist still has cusp lifts.
    """
    p,ell = 59,709
    assert sp.isprime(ell) and (ell-1) % p == 0
    inverses = [0]+[pow(a,-1,ell) for a in range(1,ell)]
    powers_p = [pow(a,p,ell) for a in range(ell)]
    buckets = {}
    for x in range(1,ell):
        buckets.setdefault(powers_p[x],[]).append(x)
    points = sorted((x,y) for u,xs in buckets.items()
                    for y in buckets.get((1-u) % ell,[]) for x in xs)
    assert len(points) == sum((powers_p[x]+powers_p[y]-1) % ell == 0
                              for x in range(1,ell) for y in range(1,ell)) == 6962
    templates = [(32,17,34),(54,9,11),(0,0,0)]
    scalar_e = [0,15,24]
    reports = []
    second_case_cusp_refinement = None
    xi = pow(int(primitive_root(ell)),(ell-1)//p,ell)
    assert xi == 551 and pow(xi,p,ell) == 1 and xi != 1
    root_logs = {pow(xi,a,ell):a for a in range(p)}
    character = [None]+[root_logs[pow(v,(ell-1)//p,ell)] for v in range(1,ell)]
    w = weights(p,2)
    previous_rows = None
    for embedding in (1,2):
        zetas = [pow(xi,embedding*j,ell) for j in range(p)]
        Xi = 1
        for a in range(1,(p+1)//2):
            eta = pow(zetas[1],(1-a)*pow(2,-1,p) % p,ell)
            eta = eta*(1-zetas[a])*inverses[(1-zetas[1]) % ell] % ell
            Xi = Xi*pow(eta,-2*pow(a,-2,p),ell) % ell
        chiXi = character[Xi]
        assert chiXi == 47*embedding**2 % p and chiXi
        counts = [0]*3
        scalar_counts = {e:0 for e in scalar_e}
        rows = []
        for x,y in points:
            assert (x+y) % ell and x != 1 and y != 1
            inv_common = inverses[p*(x+y) % ell]
            inv_x,inv_y = inverses[(x-1) % ell],inverses[(y-1) % ell]
            cls = [0,0,0]
            products = [1,1,1]
            for j in range(1,p):
                z = zetas[j]
                factors = [((x+z*y)*inv_common*inverses[(1-z) % ell]) % ell,
                           ((x-z)*inv_x) % ell,((y-z)*inv_y) % ell]
                assert all(factors)
                for k in range(3):
                    cls[k] += w[j-1]*character[factors[k]]
                    if embedding == 1:
                        products[k] = products[k]*pow(factors[k],w[j-1],ell) % ell
            cls = tuple(c % p for c in cls)
            if embedding == 1:
                assert cls == tuple(character[v] for v in products)
            rows.append((x,y,*cls))
            for k,delta in enumerate(templates):
                counts[k] += all(a == b*chiXi % p for a,b in zip(cls,delta))
            for e in scalar_e:
                scalar_counts[e] += sum(cls) % p == e*chiXi % p
        assert counts == [0,0,0]
        assert scalar_counts == {0:108,15:96,24:138}
        if previous_rows is not None:
            assert all(a[:2] == b[:2] and all(v*embedding**2 % p == w for v,w in zip(a[2:],b[2:]))
                       for a,b in zip(previous_rows,rows))
        else:
            previous_rows = rows
        # At C_j both A_x,A_y are 1; at B_j A_y=1; at A_j A_x=1.
        # Only these nonvanishing functions are needed, even at j=0.
        assert sum(j*w[j-1] for j in range(1,p)) % p == 0
        assert pow(zetas[1],sum(j*w[j-1] for j in range(1,p)),ell) == 1
        assert all(delta[1]*chiXi % p and delta[2]*chiXi % p for delta in templates[:2])
        if embedding == 1:
            cusp_classes = {}
            for k in (2,4):
                wk = weights(p,k)
                values = []
                for j in range(1,p):
                    leading = 1
                    for i in range(1,p):
                        if i == j:
                            coefficient = zetas[j]*inverses[p*p*(1-zetas[j])**2 % ell] % ell
                        else:
                            coefficient = (zetas[i]-zetas[j])*inverses[p*(1-zetas[i])*(1-zetas[j]) % ell] % ell
                        leading = leading*pow(coefficient,wk[i-1],ell) % ell
                    values.append(character[leading])
                cusp_classes[k] = values
            admitted2 = [j for j in range(1,p) if cusp_classes[2][j-1] == 0]
            assert admitted2 == [17,42]
            assert [cusp_classes[4][j-1] for j in admitted2] == [3,3]
            assert not [j for j in admitted2 if cusp_classes[4][j-1] == 0]
            # At either A_j or B_j, A_0,2=(p^sum(w)*Lambda)^(-1),
            # hence its class is -[Xi], nonzero. Only C_0 survives both characters.
            constant_F = 1
            for i in range(1,p):
                constant_F = constant_F*pow(inverses[p*(1-zetas[i]) % ell],w[i-1],ell) % ell
            assert character[constant_F] == -chiXi % p
            assert sp.bernoulli(4) == -sp.Rational(1,30)
            second_case_cusp_refinement = {
                'C_j_character_two_leading_logs':cusp_classes[2],
                'nonzero_cusp_indices_after_character_two':admitted2,
                'character_four_leading_logs_at_these_indices':[3,3],
                'A_or_B_cusp_character_two_log':character[constant_F],
                'only_C_0_survives_characters_two_and_four':True,
                'integer_second_case_consequence':'709 divides x+y and z; v_709(x+y)=59*v_709(z)',
                'iterated_support_preservation_or_contradiction_proved_by_this_check':False}
        reports.append({'zeta_embedding_power':embedding,'Xi_residue':Xi,'Xi_Kummer_log':chiXi,
                        'noncuspidal_source_points_enumerated':len(points),
                        'full_three_class_pass_counts':counts,
                        'scalar_pass_counts':scalar_counts,
                        'all_three_cusp_families_excluded_for_both_first_case_twists':True,
                        'source_and_character_table_sha256':sha256(json.dumps(rows).encode()).hexdigest()})
    return {'p':p,'ell':ell,'fixed_Kummer_log_root':xi,'first_case_templates':templates[:2],
            'embedding_controls':reports,
            'second_case_integer_start_refinement':second_case_cusp_refinement,
            'first_case_59_closed_relative_to_global_character_two_lemma':True,
            'second_case_59_closed_by_this_local_test':False,
            'new_exponent_range':False,
            'geometric_Rohrlich_rank_theorem_needed_for_arithmetic_exclusion':False}


def main():
    symbolic = exact_symbolic_controls()
    primes = list(primerange(7,202))
    families = [scalar_family(p) for p in primes+[1093]]
    genera = [genus_controls(p) for p in primes+[1093]]
    products = [exact_cyclotomic_product_check(p) for p in (7,11,13)]
    quadratic = [quadratic_point_check(p) for p in (7,11,13)]
    fibers = [finite_field_quotient_fibers(p,ell)
              for p in (7,11,13) for ell in (5,17,19,23)]
    assert sum(row['quotient_points_without_F_ell_source'] for row in fibers) > 0
    actual = model_59()
    exclusion = first_case_59_local_exclusion()
    sources = ['SYMMETRIC_PRODUCT_CHARACTER_COVER.md','verify_symmetric_product_character_cover.py',
               'symmetric_product_cover_59.json','ALL_CASE_REGULAR_TWISTS_AND_QUADRATIC_POINTS.md',
               'verify_all_case_regular_twists.py','THREE_PENCIL_REGULAR_CHARACTER_COVERS.md',
               'verify_three_pencil_character_covers.py','verify_norm_pencil_covers.py']
    report = {'symbolic_controls':symbolic,'scalar_twist_families':families,
              'genus_and_invariant_differential_controls':genera,
              'exact_cyclotomic_product_controls':products,
              'quadratic_source_global_root_controls':quadratic,
              'finite_field_split_cubic_reconstruction':fibers,
              'actual_59_summary':actual['genera_and_degrees'],
              'first_case_59_local_exclusion':exclusion,
              'latest_related_source':{'url':'https://arxiv.org/html/2611.08176v1#S2',
                                       'submitted':'2026-11-05',
                                       'global_point_exclusion_imported':False},
              'scope':'Lower-genus unramified product covers with explicit descent and necessary cubic splitting; global point exclusion still missing.',
              'full_FLT_proved':False,'new_continuous_exponent_range':False,
              'source_sha256':{name:sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}}
    (ROOT/'symmetric_product_character_cover_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'symbolic_Newton_controls':symbolic['Newton_identities_checked_symbolically'],
                      'parameter_and_genus_families':len(families),
                      'exact_cyclotomic_product_identities':sum(x['exact_actual_cyclotomic_product_identities'] for x in products),
                      'finite_field_reconstruction_models':len(fibers),
                      'finite_field_quotient_points_checked':sum(x['affine_quotient_points'] for x in fibers),
                      'nonliftable_finite_field_quotient_points':sum(x['quotient_points_without_F_ell_source'] for x in fibers),
                      'actual_59_scalar_twists':actual['exact_descent_data']['scalar_twists'],
                      'actual_59_genus':actual['genera_and_degrees']['symmetric_product_cover_genus'],
                      'first_case_59_closed_by_two_full_twists_at_709':exclusion['first_case_59_closed_relative_to_global_character_two_lemma'],
                      'full_FLT_proved':False}))


if __name__ == '__main__':
    main()
