"""Both FLT cases in regular-character twists, with exact arithmetic controls.

No global noncuspidal rational point set is computed. Quadratic points below
are over Q(sqrt(-3)), not rational FLT counterexamples.
"""

from hashlib import sha256
from fractions import Fraction
import json
from math import comb
from pathlib import Path

import sympy as sp
from sympy import primerange

from verify_norm_pencil_covers import Cyclotomic, root_at_minus_one, vp
from verify_three_pencil_character_covers import descent_data


ROOT = Path(__file__).resolve().parent


def theta(p,t):
    assert t % p not in (0,1)
    return ((12*t*(1-t)-1) % p,
            12*(t-1)*pow(t,-2,p) % p,
            -12*t*pow(1-t,-2,p) % p)


def orbit(p,t):
    return {t % p,(1-t) % p,pow(t,-1,p),pow(1-t,-1,p),
            (t-1)*pow(t,-1,p) % p,t*pow(t-1,-1,p) % p}


def family(p, include_lists=False):
    parameters = [t for t in range(2,p)
                  if (pow(t,p,p*p)+pow(1-t,p,p*p)-1) % (p*p) == 0]
    parameter_set = set(parameters)
    images = {}
    for t in range(2,p):
        images.setdefault(theta(p,t),[]).append(t)
    duplicates = [values for values in images.values() if len(values)>1]
    cubic = [t for t in range(2,p) if (t*t-t+1) % p == 0]
    assert duplicates == ([cubic] if cubic else [])
    assert all(t in parameter_set for t in cubic)
    assert len(cubic) == (2 if p % 3 == 1 else 0)
    zero = (0,0,0)
    assert zero not in images

    # Check the affine S3 action on twist parameters, not only t-orbits.
    for t in range(2,p):
        a,b,c = theta(p,t)
        assert theta(p,1-t) == (a,c,b)
        assert theta(p,pow(t,-1,p)) == ((b-1) % p,(a+1) % p,c)
    remaining = set(parameters)
    orbits = []
    while remaining:
        representative = min(remaining)
        values = orbit(p,representative)
        assert values <= parameter_set
        orbits.append(sorted(values))
        remaining -= values
    harmonic = int(pow(2,p-1,p*p) == 1)
    expected_orbits = (len(parameters)+3*harmonic+4*int(p % 3 == 1))//6
    assert 6*expected_orbits == len(parameters)+3*harmonic+4*int(p % 3 == 1)
    assert len(orbits) == expected_orbits
    assert sum(len(o)==3 for o in orbits) == harmonic
    assert sum(len(o)==2 for o in orbits) == int(p % 3 == 1)
    assert all(len(o) in (2,3,6) for o in orbits)
    selected_images = {theta(p,t) for t in parameters}
    assert len(selected_images) == len(parameters)-int(p % 3 == 1)
    out = {'p':p,'first_case_local_parameter_count':len(parameters),
           'distinct_first_case_templates':len(selected_images),
           'first_case_S3_orbit_count':len(orbits),
           'known_symmetry_cover_representatives_with_second_case':1+len(orbits),
           'harmonic_orbit_present':bool(harmonic),
           'cubic_orbit_present':p % 3 == 1,
           'cubic_twist_has_Q_p_point_by_complete_local_classification':p % 3 == 1}
    if include_lists:
        out['first_case_parameters'] = parameters
        out['orbits'] = orbits
        out['representatives'] = [{'t':o[0],'delta':theta(p,o[0]),'orbit':o} for o in orbits]
    return out


def eta_action(p,g,vector):
    """Even exponents on eta_2,...,eta_h: all signs are genuine pth powers."""
    h = (p-1)//2
    assert len(vector) == h-1 and all(x % 2 == 0 for x in vector)
    out = [0]*(h-1)
    cg = min(g % p,(-g) % p)
    for a,e in enumerate(vector,2):
        residue = g*a % p
        ca = min(residue,p-residue)
        if ca != 1:
            out[ca-2] += e
        if cg != 1:
            out[cg-2] -= e
    return out


def unit_descent(p, include_vectors=False):
    data = descent_data(p,2,True)
    g,q = data['g'],data['q']
    b = [-2*pow(a,-2,p) for a in range(2,(p+1)//2)]
    transformed = eta_action(p,g,b)
    difference = [x-q*y for x,y in zip(transformed,b)]
    assert all(x % p == 0 for x in difference)
    e = [x//p for x in difference]
    assert all(x % 2 == 0 for x in e)

    # Constant-unit contribution in sigma^n(T), for a unit twist delta=1.
    accumulated = [0]*len(b)
    qpower = 1
    for _ in range(p-1):
        accumulated = [x-qpower*y for x,y in zip(eta_action(p,g,accumulated),e)]
        qpower *= q
    assert (qpower-1) % p == 0
    L = (qpower-1)//p
    assert all(x-L*y == 0 for x,y in zip(accumulated,b))

    # Direct second-order eta logarithms identify the global basis locally.
    local_digit = sum((-2*pow(a,-2,p))*(-(a*a-1)*pow(24,-1,p))
                      for a in range(1,(p+1)//2)) % p
    assert local_digit == -pow(24,-1,p) % p and local_digit
    for t in range(2,p):
        local_parameters = [t,pow(t,-1,p),pow(1-t,-1,p)]
        digits = [(-v*pow(2,-1,p)+v*v*pow(2,-1,p)) % p for v in local_parameters]
        recovered = [a*pow(local_digit,-1,p) % p for a in digits]
        recovered[0] = (recovered[0]-1) % p
        assert tuple(recovered) == theta(p,t)
    out = {'p':p,'g':g,'q':q,'Xi_log_second_coefficient':local_digit,
           'twisted_constant_cocycle_order_verified':p-1,
           'first_case_local_coefficient_tests':p-2}
    if include_vectors:
        out['eta_indices'] = list(range(2,(p+1)//2))
        out['Xi_integer_exponents'] = b
        out['E_integer_exponents'] = e
        out['function_descent_data'] = data
    return out


def power(field,a,e):
    if e < 0:
        a,e = field.inv(a),-e
    result = field.one
    while e:
        if e & 1:
            result = field.mul(result,a)
        a = field.mul(a,a)
        e >>= 1
    return result


def product_powers(field,items):
    result = field.one
    for a,e in items:
        result = field.mul(result,power(field,a,e))
    return result


def quadratic_point_check(p):
    field = Cyclotomic(p)
    h = (p-1)//2
    w = descent_data(p,2,True)['integer_w_j']
    S,B = sum(w),sum(w[:h])
    assert S % p == 0 and S % 2 == 0
    assert sum(j*w[j-1] for j in range(1,p)) % p == 0
    Xi = product_powers(field,[(field.etas[a],-2*pow(a,-2,p)) for a in range(1,h+1)])
    lam = field.one-field.x
    Lambda = product_powers(field,[(field.one-field.powers[j],w[j-1]) for j in range(1,p)])
    R = (-1)**B*field.mul(power(field,lam,S//p),
                        product_powers(field,[(field.etas[a],2) for a in range(1,h+1)]))
    assert Lambda == field.mul(Xi,power(field,R,p))

    A0,Ax = field.one,field.one
    for j in range(1,h+1):
        z = field.powers[j]
        Dj = field.one-z+field.powers[2*j % p]
        f0 = -field.mul(Dj,field.inv(p*p*power(field,field.one-z,2)))
        fx = field.mul(field.powers[-j % p],Dj)
        A0 = field.mul(A0,power(field,f0,w[j-1]))
        Ax = field.mul(Ax,power(field,fx,w[j-1]))

    Ea = {}
    for a in (2,3,6):
        inva = pow(a,-1,p)
        exponents = []
        for j in range(1,p):
            d = w[inva*j % p-1]-a*a*w[j-1]
            assert d % p == 0
            exponents.append(d//p)
        Ea[a] = product_powers(field,[(field.one-field.powers[j],exponents[j-1]) for j in range(1,p)])
    D = field.mul(Ea[6],field.inv(field.mul(Ea[3],Ea[2])))
    Vx = field.mul(Ax,power(field,Xi,-12))
    V0 = field.mul(A0,power(field,Xi,-11))
    Wx = field.mul(power(field,R,24),D)
    W0 = field.mul(field.mul(power(field,R,22),D),
                   field.inv(field.one*(p**(2*S//p))))
    assert power(field,Vx,2) == power(field,Wx,p)
    assert power(field,V0,2) == power(field,W0,p)
    rootx = field.mul(power(field,Wx,(p+1)//2),field.inv(Vx))
    root0 = field.mul(power(field,W0,(p+1)//2),field.inv(V0))
    assert power(field,rootx,p) == Vx
    assert power(field,root0,p) == V0
    J = (p**(S//p))*R
    assert field.mul(Xi,power(field,J,p)) == (p**S)*Lambda
    return {'p':p,'Lambda_to_Xi_exact_pth_power':True,
            'quadratic_point_A0_and_Ax_exact_global_roots_verified':True,
            'S3_exchange_constant_exact_pth_power_verified':True,
            'point_field':'Q(sqrt(-3))','point_degree':2,
            'rational_point_claimed':False,
            'root_coefficient_sha256':sha256((str(root0)+'\n'+str(rootx)).encode()).hexdigest()}


def pth_root_unit(value,residue,p,precision=9):
    assert (pow(residue,p,p*p)-value) % (p*p) == 0
    root = residue
    for accuracy in range(2,precision):
        modulus = p**(accuracy+1)
        error = (pow(root,p,modulus)-value) % modulus
        assert error % (p**accuracy) == 0
        digit = -(error//p**accuracy)*pow(pow(root,p-1,p),-1,p) % p
        root = (root+digit*p**(accuracy-1)) % (p**accuracy)
    assert (pow(root,p,p**precision)-value) % (p**precision) == 0
    return root


def first_case_local_points(p):
    rows = []
    for t in family(p,True)['first_case_parameters']:
        x = 1-t
        value = 1-x**p
        y = pth_root_unit(value,t,p)
        assert x % p and y % p
        assert (pow(x,p,p**9)+pow(y,p,p**9)-1) % (p**9) == 0
        rows.append({'t':t,'delta':theta(p,t),'x':x,'y_residue':y,
                     'equation_precision':9,'selected_twist_locally_split_by_character_two':True})
    return {'p':p,'first_case_local_source_points':rows}


def variable_reordering_identities():
    X,Y,Z,z,P = sp.symbols('X Y Z z P')
    F = (X+z*Y)/(P*(1-z)*(X+Y))
    G = (X-z*Z)/(X-Z)
    H = (Y-z*Z)/(Y-Z)
    swap = {X:Y,Y:X,Z:Z}
    reciprocal = {X:-X,Y:Z,Z:Y}
    assert sp.cancel(F.xreplace(swap)+F.subs(z,1/z)) == 0
    assert sp.cancel(G.xreplace(swap)-H) == 0
    assert sp.cancel(H.xreplace(swap)-G) == 0
    assert sp.cancel(F.xreplace(reciprocal)-G/(P*(1-z))) == 0
    assert sp.cancel(G.xreplace(reciprocal)-P*(1-z)*F) == 0
    assert sp.cancel(H.xreplace(reciprocal)-z*H.subs(z,1/z)) == 0
    S = sp.Matrix([[0,1,0],[1,0,0],[0,0,1]])
    R = sp.Matrix([[-1,0,0],[0,0,1],[0,1,0]])
    assert S*S == R*R == sp.eye(3)
    assert (S*R)**3 == -sp.eye(3)
    affine_S = sp.Matrix([[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1]])
    affine_R = sp.Matrix([[0,1,0,-1],[1,0,0,1],[0,0,1,0],[0,0,0,1]])
    assert affine_S**2 == affine_R**2 == sp.eye(4)
    assert (affine_S*affine_R)**3 == sp.eye(4)
    return {'exact_rational_function_identities':6,'projective_S3_relations':True}


def boundary_local_checks(p,m):
    field = Cyclotomic(p)
    z0 = p**m
    cpoint = root_at_minus_one(p,m)
    r = int(cpoint['r_residue'])
    assert vp(r+1,p) == p*m-1
    y = pth_root_unit(1-z0**p,1,p,p*m+6)
    assert vp(y-1,p) == p*m-1
    checks = 0
    for j in range(1,p):
        lam = field.one-field.powers[j]
        tj = field.mul(lam,field.one-field.powers[-j % p])
        # z divisible by p: raw G may have nonzero odd character one at m=1.
        raw_G = z0*field.mul(lam,field.inv(field.one*(r-z0)))
        assert field.lambda_valuation(raw_G) == (p-1)*m+1
        norm_G = r*z0*field.mul(tj,field.inv(field.one*((r-z0)**2)))
        norm_H = z0*field.mul(tj,field.inv(field.one*((1-z0)**2)))
        beta_error = (r+1)*field.inv(lam)
        assert field.lambda_valuation(norm_G) == field.lambda_valuation(norm_H) == (p-1)*m+2
        assert field.lambda_valuation(beta_error) == (p-1)*(p*m-1)-1
        assert field.lambda_valuation(norm_G) >= p+1
        assert field.lambda_valuation(beta_error) >= p+1
        # x divisible by p, z=1: F contributes -Xi and H contributes +Xi.
        F_norm_error = z0*y*field.mul(tj,field.inv(field.one*((z0+y)**2)))
        G_norm_error = z0*field.mul(tj,field.inv(field.one*((z0-1)**2)))
        H_small_factor = (y-1)**2*field.inv(y*tj)
        assert field.lambda_valuation(F_norm_error) == field.lambda_valuation(G_norm_error) == (p-1)*m+2
        assert field.lambda_valuation(H_small_factor) == 2*(p-1)*(p*m-1)-2
        assert field.lambda_valuation(H_small_factor) >= p+1
        checks += 7
    return {'p':p,'small_coordinate_p_valuation':m,
            'exact_lambda_valuation_checks':checks,
            'z_branch_even_template':[0,0,0],
            'x_branch_even_template':[-1,0,1],
            'y_branch_from_exact_swap':[-1,1,0],
            'raw_reordered_class_not_a_local_pth_power_when_m_is_one':m==1,
            'even_character_two_still_zero_on_z_branch':True}


def direct_character_two_check(p):
    field = Cyclotomic(p)
    h = (p-1)//2
    w = descent_data(p,2,True)['integer_w_j']
    Xi = product_powers(field,[(field.etas[a],-2*pow(a,-2,p)) for a in range(1,h+1)])

    def detector(unit):
        assert field.lambda_valuation(unit) == 0
        coeffs = [Fraction(str(a)) for a in unit]
        digits = []
        for j in range(3):
            coefficient = (-1)**j*sum((coeffs[k]*comb(k,j) for k in range(j,len(coeffs))),Fraction(0))
            assert coefficient.denominator % p
            digits.append(coefficient.numerator*pow(coefficient.denominator,-1,p) % p)
        c0,c1,c2 = digits
        assert c0 and c1 == 0
        return -c2*pow(c0,-1,p) % p

    Xi_digit = detector(Xi)
    assert Xi_digit == -pow(24,-1,p) % p
    checks = []
    for t in family(p,True)['first_case_parameters']:
        x,z = 1-t,1
        y = pth_root_unit(1-x**p,t,p)
        A0,Ax,Ay = field.one,field.one,field.one
        for j in range(1,h+1):
            tj = field.mul(field.one-field.powers[j],field.one-field.powers[-j % p])
            Fnorm = field.mul(field.one-x*y*field.mul(tj,field.inv(field.one*((x+y)**2))),
                              field.inv(p*p*tj))
            Gnorm = field.one+x*z*field.mul(tj,field.inv(field.one*((x-z)**2)))
            Hnorm = field.one+y*z*field.mul(tj,field.inv(field.one*((y-z)**2)))
            A0 = field.mul(A0,power(field,Fnorm,w[j-1]))
            Ax = field.mul(Ax,power(field,Gnorm,w[j-1]))
            Ay = field.mul(Ay,power(field,Hnorm,w[j-1]))
        # Remove the valuation by an actual pth power before taking the log.
        A0 = field.mul(A0,power(field,field.kappa,p*sum(w[:h])))
        expected = theta(p,t)
        observed = tuple(detector(a)*pow(Xi_digit,-1,p) % p for a in (A0,Ax,Ay))
        assert observed == expected
        assert all(detector(field.mul(a,power(field,Xi,-delta))) == 0
                   for a,delta in zip((A0,Ax,Ay),expected))
        checks.append({'t':t,'observed_character_two_coefficients':observed,
                       'expected_template':expected,
                       'all_three_twisted_local_classes_zero':True})
    return {'p':p,'actual_cyclotomic_field_character_checks':checks,
            'source_points_are_Q_p_approximations_not_global_Fermat_points':True}


def model_59():
    p = 59
    data = unit_descent(p,True)
    params = family(p,True)
    assert [x['t'] for x in params['representatives']] == [4,5]
    assert [tuple(x['delta']) for x in params['representatives']] == [(32,17,34),(54,9,11)]
    model = {'p':59,'base_curve':'X^59+Y^59=Z^59 over Q',
             'regular_character':2,'unit_basis':'Xi=product(eta_a^b_a,a=2..29)',
             'unit_and_descent_data':data,'parameter_family':params,
             'root_equations':'T_t^59=A_t/Xi^delta_t for t=0,x,y',
             'Galois_lift':'sigma(T_t)=D_t*E^(-delta_t)*T_t^4; sigma(zeta)=zeta^2',
             'first_case_representative_twists':params['representatives'],
             'uniform_second_case_twist':[0,0,0],
             'uniform_cover_degree':59**3,'uniform_cover_genus':1+59**4*56//2,
             'lower_degree_second_case_model':'three_pencil_regular_cover_59.json',
             'hybrid_representative_count':3,
             'global_non_cuspidal_rational_points_computed':False,
             'expanded_Q_plane_equations_computed':False}
    (ROOT/'all_case_regular_twists_59.json').write_text(json.dumps(model,indent=2)+'\n',encoding='utf-8')
    return params


def main():
    families = [family(p, p in (7,11,13,37,59,83,1093))
                for p in list(primerange(7,202))+[1093]]
    units = [unit_descent(p) for p in (7,11,13,19,37,59,83)]
    quadratic = [quadratic_point_check(p) for p in (7,11,13)]
    local = [first_case_local_points(p) for p in (7,11,13,37,59,83)]
    boundary = [boundary_local_checks(p,m) for p in (7,11,13) for m in (1,2)]
    direct = [direct_character_two_check(p) for p in (7,13)]
    actual = model_59()
    names = ['ALL_CASE_REGULAR_TWISTS_AND_QUADRATIC_POINTS.md','verify_all_case_regular_twists.py',
             'THREE_PENCIL_REGULAR_CHARACTER_COVERS.md','FIRST_CASE_LOCAL_GLOBAL_PAIRING.md',
             'AUXILIARY_CHARACTER_COVERAGE.md','verify_norm_pencil_covers.py',
             'verify_three_pencil_character_covers.py','all_case_regular_twists_59.json',
             'three_pencil_regular_cover_59.json']
    report = {'parameter_and_S3_families':families,'exact_twisted_unit_descent':units,
              'exact_variable_reordering':variable_reordering_identities(),
              'actual_quadratic_point_checks':quadratic,'first_case_local_source_points':local,
              'all_local_boundary_branch_checks':boundary,
              'direct_cyclotomic_character_two_checks':direct,
              'actual_59':actual,
              'scope':'Both-case finite-cover reduction, exact unit cocycles, S3 symmetries and quadratic points; not global rational-point exclusion.',
              'full_FLT_proved':False,'all_non_cuspidal_rational_points_excluded':False,
              'new_continuous_exponent_range':False,
              'source_sha256':{name:sha256((ROOT/name).read_bytes()).hexdigest() for name in names}}
    (ROOT/'all_case_regular_twist_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'prime_parameter_families':len(families),
                      'exact_twisted_unit_cocycles':len(units),
                      'local_character_coefficient_tests':sum(x['first_case_local_coefficient_tests'] for x in units),
                      'exact_global_quadratic_point_checks':len(quadratic),
                      'first_case_local_source_points':sum(len(x['first_case_local_source_points']) for x in local),
                      'exact_boundary_valuation_checks':sum(x['exact_lambda_valuation_checks'] for x in boundary),
                      'direct_source_character_checks':sum(3*len(x['actual_cyclotomic_field_character_checks']) for x in direct),
                      'actual_59_first_case_orbits':actual['orbits'],
                      'actual_59_total_representative_covers':1+actual['first_case_S3_orbit_count']}))


if __name__ == '__main__':
    main()
