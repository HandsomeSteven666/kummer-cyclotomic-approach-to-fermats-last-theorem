"""Persistent odd ray torsion and an actual Jacobi-sum boundary at p=67.

Checks finite group presentations, integral cyclotomic identities, all local
embeddings at 29, and a safe p-adic logarithm truncation. Not a full FLT proof.
"""
from hashlib import sha256
from itertools import product
from pathlib import Path
import json

from flint import fmpz_poly, fmpz_mod_poly_ctx
from sympy import primitive_root

from verify_odd_residue_support_descent import ResidueModel

ROOT = Path(__file__).resolve().parent


def presentation_controls():
    records = []
    point_checks = 0
    # u generates the injected Z_p; p^s_i x_i = a_i u.
    for p in (3, 5, 7):
        for orders in ((), (1,), (2,), (1, 1), (1, 2), (2, 2)):
            rank = len(orders)
            for coeffs in product((0, 1, p), repeat=rank):
                kernel = [z for z in product(range(p), repeat=rank)
                          if sum(a*b for a, b in zip(coeffs, z)) % p == 0]
                delta_rank = int(any(a % p for a in coeffs))
                assert len(kernel) == p**(rank-delta_rank)
                stable = {}
                for s in (1, 2, 3):
                    stable[s] = set()
                    for z in kernel:
                        total = sum(a*b for a, b in zip(coeffs, z))
                        xs = tuple(p**(e-1)*b for e, b in zip(orders, z))
                        stable[s].add(((-total//p) % p**s, xs))
                    assert len(stable[s]) == len(kernel)
                for q in (1, 2, 3, 4):
                    torsion = set()
                    for z in kernel:
                        total = sum(a*b for a, b in zip(coeffs, z))
                        xs = tuple(p**(e-1)*b for e, b in zip(orders, z))
                        for c in range(p):
                            u = (-total//p+c*p**(q-1)) % p**q
                            assert (p*u+total) % p**q == 0
                            torsion.add((u, xs))
                    assert len(torsion) == p*len(kernel)
                    # Independent enumeration of the whole group when small.
                    if q+sum(orders) <= 5:
                        brute = set()
                        for xs in product(*(range(p**e) for e in orders)):
                            if any((p*x) % p**e for x, e in zip(xs, orders)):
                                continue
                            carry = sum((p*x//p**e)*a
                                        for x, e, a in zip(xs, orders, coeffs))
                            for u in range(p**q):
                                if (p*u+carry) % p**q == 0:
                                    brute.add((u, xs))
                        assert brute == torsion
                    for s in range(1, q):
                        reduced = {(u % p**s, xs) for u, xs in torsion}
                        assert reduced == stable[s]
                        point_checks += len(torsion)
                records.append({'p':p, 'ordinary_exponent_powers':list(orders),
                                'extension_coefficients':list(coeffs),
                                'boundary_rank':delta_rank,
                                'persistent_torsion_p_rank':rank-delta_rank})
    return {'presentation_models':len(records), 'torsion_reduction_points':point_checks,
            'records':records, 'one_extra_level_always_suffices':True}


def relative_class_numbers():
    rows=[];Z=fmpz_poly([0,1])
    for p in (5,7,11,13,17,19,23,29,31,37,59,67,101):
        h=(p-1)//2;g=int(primitive_root(p))
        assert len({pow(g,j,p) for j in range(p-1)})==p-1
        P=fmpz_poly([2*pow(g,j,p)-p for j in range(h)])
        numerator=abs(int((Z**h+1).resultant(P)));denominator=(2*p)**(h-1)
        assert numerator % denominator == 0
        number=numerator//denominator;remaining=number;length=0
        while remaining % p == 0:remaining//=p;length+=1
        assert number < p**h and length <= h-1
        rows.append({'p':p,'primitive_root':g,'relative_class_number':number,
                     'odd_p_class_length':length})
    actual=next(r for r in rows if r['p']==67)
    assert actual['relative_class_number']==853513
    assert actual['odd_p_class_length']==1
    return rows


def actual_jacobi_boundary():
    p=67;ell=29;f=3;a=22
    model=ResidueModel(p,ell,f,require_entry_top=False);F=model.F
    counts=[0]*p
    for index in range(ell**f):
        x=F([index%ell,index//ell%ell,index//(ell**2)])
        if x==0 or x==1:continue
        counts[model.symbol(x*(1-x))]+=1
    assert sum(counts)==ell**f-2
    assert all(counts[i]==counts[ell*i%p] for i in range(p))
    assert sum(i*counts[i] for i in range(p)) % p == 0
    Z=fmpz_poly([0,1]);Phi=fmpz_poly([1]*p)
    J=fmpz_poly(counts)
    Jbar=fmpz_poly([counts[-i%p] for i in range(p)])
    assert (J*Jbar-ell**f) % Phi == 0
    old=json.loads((ROOT/'primitive_ideal_projection_checks.json').read_text(encoding='utf-8'))
    old=old['actual_degree_twenty_two_trace_certificate']
    assert old['minimum_ratio_exact']==[201,154]
    assert model.J==[58]
    assert [int(c) for c in F.modulus()]==old['field_data']['field_modulus']
    assert [int(c) for c in model.xi.to_list()]==old['field_data']['xi']
    ev=list(map(int,old['lifted_evaluation']))
    table=old['period_table'];mod=ell**4
    assert (sum(ev)+1)%mod==0
    assert len({tuple(ev[(j-r)%a]%ell for j in range(a)) for r in range(a)})==a
    # Replay the exact period ring and every evaluation at this precision.
    periods=[]
    for j in range(a):
        row=[0]*p
        for h in (1,29,37):row[pow(2,j,p)*h%p]=1
        periods.append(fmpz_poly(row))
    for i in range(a):
        for j in range(a):
            predicted=fmpz_poly([])
            for k,c in enumerate(table[(j-i)%a]):predicted+=int(c)*periods[(i+k)%a]
            assert (periods[i]*periods[j]-predicted) % Phi == 0
            assert (ev[i]*ev[j]-sum(int(c)*ev[(i+k)%a]
                    for k,c in enumerate(table[(j-i)%a]))) % mod == 0
    bs=[counts[pow(2,j,p)]-counts[0] for j in range(a)]
    assert (J-sum((bs[j]*periods[j] for j in range(a)),fmpz_poly([]))) % Phi == 0
    exps=[];evaluations=[]
    for r in range(a):
        value=sum(bs[j]*ev[(j-r)%a] for j in range(a)) % mod
        evaluations.append(value);v=0;remaining=value
        while remaining % ell == 0 and v<4:remaining//=ell;v+=1
        assert v<4;exps.append(v)
    assert all(exps[r]+exps[(r+11)%a]==3 for r in range(a))
    assert sum(exps)==33
    level=p**2;w=pow(2,p,level)
    def center(x):return x if x<=level//2 else x-level
    d=[center(pow(w,-9*r,level)) for r in range(11)]
    d += [-x for x in d]
    assert sum(d)==0 and pow(w,33,level)==level-1
    weights=[]
    for t in range(1,22,2):
        value=sum(d[r]*pow(w,3*t*r,level) for r in range(a)) % level
        # Characters of the degree 22 field are weights 3*t in K.
        assert value==(22 if 3*t==9 else 0)
        weights.append([3*t,value])
    convolution=[sum(d[r]*exps[(j-r)%a] for r in range(a)) for j in range(a)]
    assert all(c%p==0 for c in convolution)
    root=[c//p for c in convolution]
    assert all(root[(j+11)%a]==-root[j] for j in range(a))
    coordinate=sum(c*pow(2,9*j,p) for j,c in enumerate(root)) % p
    assert coordinate==49
    R=fmpz_mod_poly_ctx(p);T=R([0,1]);trunc=T**10
    logarithm=R([]);conjugate_truncations=[]
    for r in range(a):
        jr=R([])
        for i,c in enumerate(counts):jr+=c*(1-T)**(i*pow(2,r,p)%p)
        jr=jr%trunc
        assert jr[0]==p-1 and jr[1]==0  # -J_r really is in U_2.
        conjugate_truncations.append([int(jr[k]) for k in range(10)])
        u=(-jr-1)%trunc;log=R([]);term=R([1])
        for k in range(1,10):
            term=term*u%trunc
            log+=pow(k,-1,p)*((-1)**(k+1))*term
        logarithm=(logarithm+d[r]*log)%trunc
    assert logarithm==24*T**9
    # Direct multiplication is independent of the logarithm computation.
    gamma=R([1])
    for r in range(a):
        jr=R(conjugate_truncations[r])
        if d[r]>=0:factor=pow(jr,d[r],trunc)
        else:factor=pow(jr.inverse_mod(trunc),-d[r],trunc)
        gamma=gamma*factor%trunc
    assert gamma==1+24*T**9
    # For k>=10, 2k-66*v_67(k)>=10: k<67 is immediate;
    # k>=67^v, v>=1 gives 2*67^v-66v>=68, increasing in v.
    for k in range(10,20001):
        v=0;z=k
        while z%p==0:z//=p;v+=1
        assert 2*k-66*v>=10
    boundary=24*pow(coordinate,-1,p)%p
    assert boundary==21
    return {'p':p,'ell':ell,'residue_degree':f,'odd_weight':9,
            'finite_field_modulus':[int(c) for c in F.modulus()],
            'xi':[int(c) for c in model.xi.to_list()],
            'jacobi_sum_coefficients':counts,'period_coefficients':bs,
            'J_times_conjugate_exact':ell**f,
            'prime_evaluations_mod_29_to_4':evaluations,
            'actual_ideal_valuations':exps,
            'Teichmuller_2_mod_p_squared':w,'integral_anti_projector':d,
            'projector_character_values_mod_p_squared':weights,
            'Gamma_ideal_exponents':convolution,'root_ideal_exponents':root,
            'root_class_coordinate_normalized_at_q0':coordinate,
            'Gamma_lambda_coefficients_through_9':[int(gamma[k]) for k in range(10)],
            'log_Gamma_lambda_coefficients_through_9':[int(logarithm[k]) for k in range(10)],
            'normalized_boundary_at_q0':boundary,
            'ordinary_component_order':67,'persistent_weight_9_torsion_zero':True,
            'ray_group_at_local_length_q':'C_(67^(q+1))',
            'p_adic_log_starts_in_U2_verified':True,
            'preceding_nonprincipal_ideal_certificate_reused':True}


def main():
    controls=presentation_controls();numbers=relative_class_numbers()
    actual=actual_jacobi_boundary()
    sources=['IRREGULAR_RAY_TORSION_AND_FINITE_STABILIZATION.md',
             'verify_irregular_ray_stabilization.py',
             'ROOT_IDEALS_AND_DEEP_REGULAR_RAY_CONSTRAINTS.md',
             'PRIMITIVE_IDEAL_PROJECTION_AND_SATURATED_DETECTION.md',
             'primitive_ideal_projection_checks.json','verify_odd_residue_support_descent.py',
             'verify_second_case_involution_descent.py']
    report={'finite_presentation_controls':controls,'relative_class_numbers':numbers,
            'actual_irregular_boundary_at_67':actual,
            'persistent_torsion_obtained_with_one_extra_ray_level':True,
            'universal_Vandiver_vanishing_proved':False,
            'new_exponent_coverage_claimed':False,'full_FLT_proved':False,
            'source_sha256':{s:sha256((ROOT/s).read_bytes()).hexdigest() for s in sources}}
    (ROOT/'irregular_ray_stabilization_checks.json').write_text(
        json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'presentation_models':controls['presentation_models'],
                      'torsion_reduction_points':controls['torsion_reduction_points'],
                      'actual_root_class':actual['root_class_coordinate_normalized_at_q0'],
                      'actual_local_coefficient':24,'boundary_at_q0':21,
                      'persistent_weight_9_torsion_zero':True,'full_FLT_proved':False}))


if __name__=='__main__':main()
