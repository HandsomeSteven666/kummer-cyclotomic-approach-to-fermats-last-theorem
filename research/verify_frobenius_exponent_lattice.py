"""Universal Frobenius exponent lattice, exact optimum and finite-field replay."""
from hashlib import sha256
from fractions import Fraction
from pathlib import Path
import json

from flint import fmpz_mat
from sympy import n_order, primerange

from verify_odd_residue_support_descent import ResidueModel
from verify_primitive_character_blocks import period_data
from verify_second_case_octic_ideal import gaussian_period_table

ROOT=Path(__file__).resolve().parent


def centered(x,p):
    return (x+p//2)%p-p//2


def exponent_value(a,ell):
    return sum(c*ell**j for j,c in enumerate(a))


def normalize(a,ell,weights):
    a=list(a);steps=0
    initial=sum(abs(c)*w for c,w in zip(a,weights))
    while any(abs(c)>=ell for c in a):
        i=next(i for i,c in enumerate(a) if abs(c)>=ell)
        sign=1 if a[i]>0 else -1
        before=sum(abs(c)*w for c,w in zip(a,weights))
        l1=sum(map(abs,a))
        a[i]-=ell*sign;a[(i+1)%len(a)]+=sign
        assert sum(map(abs,a))<=l1-(ell-1)
        assert sum(abs(c)*w for c,w in zip(a,weights))<=before
        steps+=1
    final=sum(abs(c)*w for c,w in zip(a,weights))
    assert final<=initial
    return a,steps


def carry_coordinates(a,p,ell):
    f=len(a);N=ell**f-1
    numerators=[p*sum(ell**(f-1-t)*a[(i-t)%f] for t in range(f))
                for i in range(f)]
    assert all(z%N==0 for z in numerators)
    z=[x//N for x in numerators]
    assert all(ell*z[i]-z[(i-1)%f]==p*a[i] for i in range(f))
    assert all(x%p for x in z) and max(map(abs,z))<=p-1
    return z


def small_lattice_controls():
    models=norms=steps=0;digest=sha256()
    for p in primerange(5,150):
        for ell in primerange(2,20):
            if ell==p:
                continue
            f=int(n_order(ell,p))
            if f<=1 or f%2==0 or f>9:
                continue
            N=ell**f-1;e=N//p
            B=fmpz_mat([[ell*int(i==j)-int((i-1)%f==j)
                         for j in range(f)] for i in range(f)])
            assert int(B.det())==N
            for u in range(1,min(p,8)):
                value=u*e;a=[]
                for _ in range(f):
                    a.append(value%ell);value//=ell
                assert value==0 and exponent_value(a,ell)==u*e
                for n in (1,2,p//2):
                    ms=[centered(n*pow(ell,j,p),p) for j in range(f)]
                    ws=list(map(abs,ms));assert len(set(ws))==f
                    assert all(ws[(j+1)%f]<=ell*ws[j] for j in range(f))
                    # Add signed multiples of tautological carry vectors.
                    raw=a.copy();raw[0]+=2*ell;raw[1]-=2
                    raw[-1]-=3*ell;raw[0]+=3
                    assert (exponent_value(raw,ell)-u*e)%N==0
                    normal,count=normalize(raw,ell,ws);steps+=count
                    assert (exponent_value(normal,ell)-u*e)%N==0
                    z=carry_coordinates(normal,p,ell)
                    L=0;power=1
                    while power*ell<=p-1:
                        power*=ell;L+=1
                    K=(f+L)//(L+1);support=sum(bool(x) for x in normal)
                    cost=sum(abs(c)*w for c,w in zip(normal,ws))
                    assert support>=K and cost>=K*(K+1)//2
                    for start in range(f):
                        zero_run=0
                        while zero_run<f and normal[(start+zero_run)%f]==0:
                            zero_run+=1
                        assert zero_run<=L
                    digest.update(json.dumps([p,ell,f,u,n,normal,z,cost],
                                             separators=(',',':')).encode())
                    norms+=1
            models+=1
    return {'exact_cyclic_lattice_models':models,'normalized_vectors_checked':norms,
            'one_step_carries_checked':steps,'all_vector_digest':digest.hexdigest()}


def optimum_67():
    p,ell,f=67,29,3;N=ell**f-1;e=N//p
    checks=0;valid=[];digest=sha256()
    # Exhaust every normal-form vector of weighted cost <=38 and every n up
    # to sign. Carry normalization proves this covers arbitrary integer digits.
    for n in range(1,(p+1)//2):
        ms=[centered(n*pow(ell,j,p),p) for j in range(f)]
        ws=list(map(abs,ms));bound=38
        a0max=min(ell-1,bound//ws[0])
        for a0 in range(-a0max,a0max+1):
            rem=bound-abs(a0)*ws[0]
            a1max=min(ell-1,rem//ws[1])
            for a1 in range(-a1max,a1max+1):
                rem2=rem-abs(a1)*ws[1]
                a2max=min(ell-1,rem2//ws[2])
                for a2 in range(-a2max,a2max+1):
                    a=[a0,a1,a2];A=exponent_value(a,ell)
                    cost=sum(abs(c)*w for c,w in zip(a,ws))
                    assert cost<=38
                    checks+=1
                    digest.update(f'{n},{a0},{a1},{a2},{cost},{A};'.encode())
                    if A%e==0 and A//e%p:
                        assert cost==38
                        valid.append({'n':n,'lifts':ms,'digits':a,
                                      'character_multiplier':A//e%p,'cost':cost})
    witness={'n':2,'lifts':[2,-9,7],'digits':[-4,1,3],
             'character_multiplier':7,'cost':38}
    assert witness in valid and valid
    z=carry_coordinates(witness['digits'],p,ell)
    assert z==[-9,2,7]
    assert exponent_value(witness['digits'],ell)==7*e==2548
    return {'p':p,'ell':ell,'f':f,'e':e,'proved_weighted_minimum':38,
            'all_normal_vectors_up_to_38':checks,'all_optimal_vectors':valid,
            'complete_search_digest':digest.hexdigest(),'selected_witness':witness,
            'integer_carry_coordinates':z,'previous_single_cofactor_budget':117,
            'root_count_threshold':65,
            'minimum_is_for_weighted_budget_not_all_possible_proof_methods':True}


def mobius(F,r,x):
    if r is None:return x**(-1)
    if r==F(0):return x
    if r==F(1):return F(1)
    if r==F(-1):return F(-1)
    if r+x==F(0) or 1+r*x==F(0):return None
    return (r+x)/(1+r*x)


def replay_ideal_trace_67():
    data=json.loads((ROOT/'primitive_ideal_projection_checks.json').read_text(encoding='utf-8'))
    ideal=data['actual_degree_twenty_two_trace_certificate']
    p,ell,a=67,29,22
    assert period_data(p,a)['normalized_integer_norm']==67
    assert period_data(p,2)['normalized_integer_norm']==-1
    table=gaussian_period_table(p,a);assert table==ideal['period_table']
    ev=list(map(int,ideal['lifted_evaluation']));modulus=ell**40
    assert sum(ev)%modulus==(-1)%modulus
    homomorphisms=0
    for i in range(a):
        for j in range(a):
            assert (sum(table[(j-i)%a][k]*ev[(i+k)%a] for k in range(a))
                    -ev[i]*ev[j])%modulus==0
            homomorphisms+=1
    residual=fmpz_mat([[ev[(j-t)%a]%ell for j in range(a)] for t in range(a)])
    assert int(residual.det())%ell
    B=fmpz_mat([[int(x) for x in row] for row in ideal['exact_ideal_basis']])
    weights=ideal['local_ideal_exponents']
    assert sum(weights)==440 and abs(int(B.det()))==ell**440
    congruences=0
    for row in B.tolist():
        for t,w in enumerate(weights):
            assert sum(int(x)*ev[(j-t)%a] for j,x in enumerate(row))%(ell**w)==0
            congruences+=1
    base=fmpz_mat([[p*int(i==j)-3 for j in range(a)] for i in range(a)])
    assert int(base.det())==p**21
    G=B*base*B.transpose();previous=1;ratios=[];target=a*ell**40
    for k in range(1,a+1):
        leading=int(fmpz_mat([[G[i,j] for j in range(k)] for i in range(k)]).det())
        ratio=Fraction(leading,previous*target)
        assert ratio>1
        ratios.append(ratio);previous=leading
    minimum=min(ratios)
    assert minimum==Fraction(201,154)
    return {'relative_class_number_block_order':67,
            'exact_ring_homomorphism_checks':homomorphisms,
            'complete_local_basis_congruences':congruences,
            'basis_determinant_power_of_29':440,
            'all_exact_orthogonal_length_bounds':len(ratios),
            'minimum_ratio':[minimum.numerator,minimum.denominator]}


def actual_field_67():
    model=ResidueModel(67,29,3,require_entry_top=False);F=model.F;roots=model.powers
    p,ell,e=67,29,364
    assert model.J==[58] and model.D[64]==60 and 58%3
    multiplier=(pow(2,64,p)-2)*(pow(2,64,p)-1)%p
    assert multiplier==39 and 2*64%66!=2*58%66
    first_moment=(-4*(pow(2,64,p)-2)*model.D[64])%p
    assert first_moment==18
    ideal_replay=replay_ideal_trace_67()
    infinity_symbol=model.symbol(roots[1]**(-1))
    assert infinity_symbol==(-e)%p==38
    # Each field parameter receives either a nonzero odd-symbol witness or
    # survives all tests. Exhaust the actual field; no heuristic sampling.
    witnesses=[];survivors=[];identity_points=0;bad=0
    for index in range(ell**3):
        coords=[index%ell,index//ell%ell,index//(ell*ell)]
        r=F(coords);failed=None
        for i in range(1,p):
            value=mobius(F,r,roots[i])
            if value is None:
                bad+=1;continue
            symbol=model.symbol(value)
            if symbol:
                failed=[i,symbol];break
        if failed is None:
            assert r in (F(1),F(-1))
            survivors.append(coords)
            use=1
        else:
            use=failed[0]
        # H(Y^2)^(7e) equals the signed Frobenius expression at this Y.
        Y=roots[use*pow(2,-1,p)%p]
        original=mobius(F,r,Y**2)
        terms=[mobius(F,r,Y**2),mobius(F,r**ell,Y**9),
               mobius(F,r**(ell*ell),Y**7)]
        assert original is not None and all(v is not None for v in terms)
        V=terms[0]**(-4)*terms[1]**(-1)*terms[2]**3
        assert V==original**(7*e)
        if failed is not None:assert V!=F(1)
        if r not in (F(0),F(1),F(-1)):
            assert F(-4)*(r**(-1)-r)!=F(0)
        witnesses.append(failed);identity_points+=1
    assert len(survivors)==2
    profiles=[F.gen(),F.gen()+1,-roots[7],F(0),F(1),F(-1),None]
    profile_rows=[]
    for r in profiles:
        checked=removed=0
        for Y in roots:
            original=mobius(F,r,Y**2)
            if original is None:
                removed+=1;continue
            r1=None if r is None else r**ell
            r2=None if r is None else r**(ell*ell)
            V=mobius(F,r,Y**2)**(-4)*mobius(F,r1,Y**9)**(-1)*mobius(F,r2,Y**7)**3
            assert V==original**(7*e)
            checked+=1;identity_points+=1
        assert checked>=65
        profile_rows.append({'parameter':None if r is None else list(map(int,r.to_list())),
                             'checked':checked,'removed':removed})
    first_case=[-pow(2,9,p),1]
    assert (first_case[0]+first_case[1]*pow(2,9,p))%p==0
    return {'field_modulus':list(map(int,F.modulus())),
            'xi':list(map(int,model.xi.to_list())),
            'finite_parameters_exhausted':ell**3,'infinity_control_retained':True,
            'infinity_nonzero_odd_symbol':[1,infinity_symbol],
            'first_nonzero_odd_symbol_witness_for_each_parameter':witnesses,
            'finite_survivors':survivors,'skipped_zero_or_pole_tests':bad,
            'compressed_identity_points':identity_points,'full_root_profiles':profile_rows,
            'fresh_full_irregular_set':model.J,'regular_weight':64,
            'regular_symbol':60,'square_moment_multiplier':39,
            'first_moment_nonzero_multiplier':first_moment,
            'global_detection_by_previous_ideal_trace':[201,154],
            'global_detection_ideal_trace_replayed':ideal_replay,
            'first_case_relation_on_support_1_2':first_case,
            'old_finite_polynomial_gcd_not_used_for_local_force':True,
            'new_exponent_coverage_claimed':False}


def budget_obstructions():
    rows=[]
    for p,ell,f in ((11743,11,309),(357787,23,16263),(3664249,2,152677),
                    (3664249,None,458031)):
        if ell is not None:assert int(n_order(ell,p))==f
        L2=(p-1).bit_length()-1;K2=(f+L2)//(L2+1)
        row={'p':p,'ell':ell,'f':f,'uniform_zero_run_bound':L2,
             'uniform_support_bound':K2,'uniform_cost_bound':K2*(K2+1)//2}
        if ell is not None:
            L=0;power=1
            while power*ell<=p-1:power*=ell;L+=1
            K=(f+L)//(L+1)
            row.update({'specific_zero_run_bound':L,'specific_support_bound':K,
                        'specific_cost_bound':K*(K+1)//2})
        if p==11743:
            unused=set(range(1,p));orbit_rows=[]
            while unused:
                n=min(unused)
                orbit={n*pow(ell,j,p)%p for j in range(f)}
                signed=orbit|{p-x for x in orbit}
                assert len(signed)==2*f
                unused.difference_update(signed)
                weights=sorted(min(x,p-x) for x in orbit)
                assert len(set(weights))==f
                orbit_rows.append({'n':n,'sum_of_smallest_K_weights':sum(weights[:K])})
            assert len(orbit_rows)==19
            row['all_signed_Frobenius_orbits']=orbit_rows
            row['orbit_refined_cost_bound']=min(t['sum_of_smallest_K_weights'] for t in orbit_rows)
            assert row['orbit_refined_cost_bound']==48575>p
        else:
            assert row['uniform_cost_bound']>=p
        row['only_standard_weighted_degree_budget_excluded']=True
        rows.append(row)
    return rows


def main():
    lattice=small_lattice_controls();optimum=optimum_67();actual=actual_field_67()
    obstructions=budget_obstructions()
    names=['FROBENIUS_EXPONENT_LATTICE_AND_CARRY_BOUNDS.md',
           'verify_frobenius_exponent_lattice.py',
           'UNRESTRICTED_FROBENIUS_COMPRESSION_AND_CHARACTERISTIC_BARRIER.md',
           'unrestricted_frobenius_compression_checks.json',
           'PRIMITIVE_IDEAL_PROJECTION_AND_SATURATED_DETECTION.md',
           'primitive_ideal_projection_checks.json',
           'RAY_CLASS_PROJECTION_AND_AFFINE_TRACE_DETECTION.md',
           'INTEGER_ANNIHILATORS_AND_WEIGHTED_LOCALIZATION.md',
           'SECOND_CASE_LARGE_RESIDUE_SEEDS.md',
           'FIRST_CASE_SHORT_SUPPORT_AND_GEOMETRIC_SPECTRA.md',
           'verify_odd_residue_support_descent.py',
           'verify_primitive_character_blocks.py',
           'verify_second_case_octic_ideal.py']
    result={'cyclic_exponent_lattice':lattice,'exact_weighted_optimum_67':optimum,
            'actual_complete_residue_field_67':actual,'large_degree_budget_bounds':obstructions,
            'all_universal_nontrivial_character_exponents_characterized':True,
            'old_single_cofactor_actual_degree_barrier_applied_to_new_family':False,
            'weighted_budget_bound_claimed_as_actual_reduced_degree_bound':False,
            'new_uniform_admissible_auxiliary_prime_theorem_proved':False,
            'full_FLT_proved':False,
            'source_sha256':{n:sha256((ROOT/n).read_bytes()).hexdigest() for n in names}}
    (ROOT/'frobenius_exponent_lattice_checks.json').write_text(
        json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'lattice_models':lattice['exact_cyclic_lattice_models'],
                      'normalized_vectors':lattice['normalized_vectors_checked'],
                      'weighted_optimum_67':38,
                      'all_field_parameters':actual['finite_parameters_exhausted'],
                      'identity_points':actual['compressed_identity_points'],
                      'full_FLT_proved':False}))


if __name__=='__main__':main()
