"""Exact local identities for arbitrary state coordinates, not Fermat solutions."""
from hashlib import sha256
from math import gcd
from pathlib import Path
import json

from flint import fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx
from sympy import Poly, cyclotomic_poly, factorint, n_order, primerange, symbols, totient

from verify_second_case_frobenius_compressed import DETECTION
from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_projected_prime_descent import circular_symbols
from verify_second_case_sparse_dilation_seed import relative_sum

ROOT=Path(__file__).resolve().parent


def mobius(F,r,x):
    if r is None:
        return x**(-1)
    if r==F(0):
        return x
    if r==F(1):
        return F(1)
    if r==F(-1):
        return F(-1)
    numerator=r+x;denominator=1+r*x
    if numerator==F(0) or denominator==F(0):
        return None
    return numerator/denominator


def reduced_base_degree(F,terms,n,m,j,ell):
    P=fq_default_poly_ctx(F);T=P.gen();num=P.one();den=P.one()
    for b,c,z in terms:
        for index,t,h in ((0,n,-1),(j,m,1)):
            zj=None if z is None else z**(ell**index)
            X=T**(abs(t)*b)
            if zj is None:
                A,B=P.one(),X
            elif zj==F(0):
                A,B=X,P.one()
            elif zj in (F(1),F(-1)):
                A,B=P([zj]),P.one()
            else:
                A,B=X+zj,X*zj+1
            exponent=h*c*(1 if t>0 else -1)
            if exponent<0:
                A,B=B,A
            num*=A**abs(exponent);den*=B**abs(exponent)
    common=num.gcd(den)
    num=num//common;den=den//common
    degree=max(num.degree(),den.degree())
    assert degree>0
    return int(degree)


def local_cases():
    records=[];points=0
    specifications=[(9463,607,3,78,31,1,4,6646),
                    (757,3,9,28,-1,3,10,236)]
    for p,ell,f,n,m,j,k,expected in specifications:
        irregular,cs,rs,target=DETECTION[p]
        assert int(n_order(ell,p))==f
        assert bernoulli_indices(p)==[irregular]
        assert irregular%f and (k-1)%f==0 and k!=irregular
        assert 2*k%(p-1)!=2*irregular%(p-1)
        modulus=fmpz_mod_poly_ctx(ell)(cs)
        assert modulus.is_irreducible()
        F=fq_default_ctx(modulus=modulus,var='w');w=F.gen();xi=F(rs)
        assert xi!=1 and xi**p==1
        roots=[xi**i for i in range(p)];logs={x:i for i,x in enumerate(roots)}
        e=(ell**f-1)//p
        L=ell**j;r=next(iter(factorint(f)))
        d=sum(L**v for v in range(r))//p
        assert (m-n*pow(ell,j,p))%p==0
        assert abs(n)!=abs(m) and gcd(n*m,ell)==1
        assert e==d*(L-1)
        circle=circular_symbols(p,roots,lambda x:logs[x**e])
        U1=logs[((1-roots[1])*(1-roots[-1]))**e]
        U=[None]+[(2*circle[i]+U1)%p for i in range(1,p)]
        assert all(U[ell*i%p]==ell*U[i]%p for i in range(1,p))
        regular=sum(pow(i,-k,p)*circle[i] for i in range(1,(p+1)//2))%p
        detected=sum(pow(i,-irregular,p)*circle[i] for i in range(1,(p+1)//2))%p
        assert regular==expected!=0 and detected==target!=0
        fourier=sum(pow(i,-k,p)*U[i] for i in range(1,p))*pow(p-1,-1,p)%p
        assert fourier==(-4*regular)%p
        norm_points=0
        for b in range(1,p):
            z0=roots[b];z1=roots[2*b%p]
            den0=(1-z0)*(1-z0**(-1));den1=(1-z1)*(1-z1**(-1))
            for special in (None,F(0),F(1),F(-1)):
                if special is None:
                    ratio=den0/den1;delta,epsilon=1,0
                else:
                    n0=(special+z0)*(special+z0**(-1))/den0
                    n1=(special+z1)*(special+z1**(-1))/den1
                    ratio=n1/n0
                    delta=int(special==F(0));epsilon=int(special==F(1))
                expected_norm=(-delta*(U[2*b%p]-U[b])
                               +epsilon*(U[4*b%p]-U[2*b%p]
                                         -2*(U[2*b%p]-U[b])))%p
                assert logs[ratio**e]==expected_norm
                norm_points+=1
        multiplier=(pow(2,k,p)-2)*(pow(2,k,p)-1)%p
        assert multiplier
        odd=p-irregular
        first_case_c1=(-pow(2,odd,p)+p//2)%p-p//2
        assert (first_case_c1+pow(2,odd,p))%p==0 and first_case_c1%p
        assert 2*(1+2)<=p-1
        rel=relative_sum(p,irregular)
        assert rel% (p*p)==0 and rel% (p*p*p)!=0
        # Varying coefficients in the full residue field: these are not
        # restricted to rational starting values or p-th roots of unity.
        generic=[w,w+1,w*w+2]
        assert all(z**ell!=z and z**p!=1 for z in generic)
        profiles=[[(1,1,generic[0]),(2,-2,generic[1]),(4,1,generic[2])],
                  [(1,1,F(0)),(2,-2,None),(4,1,generic[1])],
                  [(1,1,F(1)),(2,-2,F(-1)),(4,1,generic[2])],
                  [(1,1,-roots[7]),(2,-2,-roots[11]),(4,1,-roots[13])]]
        rows=[]
        for terms in profiles:
            assert all(c%ell for b,c,z in terms)
            active=[b for b,c,z in terms if z is not None
                    and z not in (F(0),F(1),F(-1))]
            first=min(active)*min(abs(n),abs(m))
            first_pairs=[(b,t) for b,c,z in terms if b in active
                         for t in (n,m) if b*abs(t)==first]
            assert len(first_pairs)==1
            b,t=first_pairs[0]
            c,z=next((c,z) for bb,c,z in terms if bb==b)
            index,h=(0,-1) if t==n else (j,1)
            zj=z**(ell**index)
            first_coefficient=F(d*h*c*(1 if t>0 else -1))*(zj**(-1)-zj)
            assert first_coefficient!=F(0)
            base_degree=reduced_base_degree(F,terms,n,m,j,ell)
            C=sum(abs(c)*b for b,c,z in terms)
            assert d*base_degree<=d*C*(abs(n)+abs(m))
            checked=skipped=unit_values=0
            for i,y in enumerate(roots):
                x=roots[n*i%p];H=F(1);V=F(1);bad=False
                for b,c,z in terms:
                    original=mobius(F,z,x**b)
                    if original is None:
                        bad=True;break
                    H*=original**c
                    for index,t,h in ((0,n,-1),(j,m,1)):
                        zj=None if z is None else z**(ell**index)
                        folded=mobius(F,zj,y**(abs(t)*b))
                        assert folded is not None
                        V*=folded**(d*h*c*(1 if t>0 else -1))
                if bad:
                    skipped+=1;continue
                assert V==H**e
                unit_values+=int(V==1)
                checked+=1
            assert checked>=p-2*len(terms)
            if d*base_degree<p-2*len(terms):
                assert unit_values<checked
            points+=checked
            rows.append({'terms':[[b,c,None if z is None else str(z)] for b,c,z in terms],
                         'verified_points':checked,'removed_points':skipped,
                         'unit_value_points':unit_values,
                         'exact_reduced_base_degree':base_degree,
                         'exact_reduced_compressed_degree':d*base_degree,
                         'unique_first_active_exponent':first,
                         'nonzero_normalized_first_coefficient':str(first_coefficient)})
        W=abs(n)+abs(m);D=d*W
        assert D<p-2
        assert D>ell
        records.append({'p':p,'ell':ell,'f':f,'unit_root_modulus':cs,'unit_root':rs,
                        'irregular_indices':[irregular], 'visible_odd_indices':[],
                        'frobenius_lifts':[n,m],'C_f_exponents':[0,j],
                        'd':d,'W':W,'arbitrary_state_degree_bound_for_single_term':D,
                        'root_count_threshold':p-2,'uncompressed_degree_bound':e,
                        'regular_weight':k,'regular_symbol':regular,
                        'regular_U_fourier_coefficient':fourier,
                        'all_four_special_coordinate_norm_checks':norm_points,
                        'square_moment_multiplier':multiplier,
                        'first_case_short_relation':[[1,first_case_c1],[2,1]],
                        'target_weight':irregular,'target_symbol':detected,
                        'exceptional_relative_sum_mod_p_cubed':rel,
                        'arbitrary_coordinate_identity_profiles':rows,
                        'fixed_exponent_already_covered':True,
                        'finite_coordinate_profiles_not_claimed_as_Fermat_states':True})
    return {'complete_identity_points':points,'actual_arithmetic_cases':records}


def prime_power_obstruction():
    models=pairs=0;digest=sha256();rows=[]
    for p in primerange(5,1000):
        for ell in primerange(2,50):
            if ell==p:
                continue
            f=int(n_order(ell,p));fac=factorint(f)
            if f<=1 or f%2==0 or len(fac)!=1 or f>27:
                continue
            r=int(next(iter(fac)));s=f//r;L=ell**s
            Phi=sum(L**v for v in range(r))
            assert Phi%p==0
            d=Phi//p;best=None
            for n in range(1,(p+1)//2):
                m=(n*pow(ell,s,p)+p//2)%p-p//2
                assert m and (m-n*L)%p==0
                norm=sum(m**v*n**(r-1-v) for v in range(r))
                W=n+abs(m)
                assert norm>0 and norm%p==0 and norm<=W**(r-1)
                assert W**(r-1)>=p and d*W>L>=ell
                if d*W<p-2:
                    assert ell**(f-s)<p*p
                best=W if best is None else min(best,W)
                digest.update(f'{p},{ell},{f},{n},{m},{norm},{W};'.encode())
                pairs+=1
            rows.append({'p':p,'ell':ell,'f':f,'prime_base':r,
                         'Frobenius_step':s,'L':L,'d':d,
                         'minimum_centered_lift_W':best,'minimum_centered_dW':d*best})
            models+=1
    # Actual joint detector from the preceding ideal/ray certificates.
    p,ell,f=67,29,3;d=(ell*ell+ell+1)//p
    values=[(n+abs((ell*n+p//2)%p-p//2),n,(ell*n+p//2)%p-p//2)
            for n in range(1,(p+1)//2)]
    W,n,m=min(values)
    assert (d,W,n,m)==(13,9,7,2) and d*W>=p-2
    return {'prime_power_models':models,'all_centered_lift_pairs':pairs,
            'exact_norm_digest':digest.hexdigest(),'records':rows,
            'actual_joint_prime_67':{'p':p,'ell':ell,'f':f,'d':d,
                                   'optimal_centered_lifts':[n,m],'W':W,
                                   'compressed_degree_budget':d*W,'root_threshold':p-2,
                                   'detected_but_not_admitted_by_this_degree_bound':True},
            'CZ_characteristic_term_dropped':False}


def general_cofactor_barrier():
    X=symbols('X');count=0;digest=sha256()
    for f in range(3,502,2):
        phi=int(totient(f));assert phi*phi>=f
        P=Poly(cyclotomic_poly(f,X),X)
        for ell in (2,3,5,7,11,13,17,23):
            value=int(P.eval(ell))
            assert 32*value>=9*ell**phi
            digest.update(f'{f},{ell},{value};'.encode());count+=1
    large=[]
    for p,ell,f in ((11743,11,309),(357787,23,16263),(3664249,2,458031)):
        assert (p-1)%f==0
        if (p,ell)!=(3664249,2):
            assert int(n_order(ell,p))==f
        phi=int(totient(f))
        assert 9*ell**phi>32*p*p
        large.append({'p':p,'ell_for_lower_bound':ell,'odd_residue_degree_parameter':f,
                      'phi_f':phi,'cofactor_strictly_greater_than_p':True,
                      'other_descent_methods_not_excluded':True,
                      'actual_order_claimed_for_this_ell':(p,ell)!=(3664249,2)})
    return {'exact_cyclotomic_bounds':count,'all_values_digest':digest.hexdigest(),
            'large_degree_controls':large,
            'barrier_applies_to_actual_reduced_degree_in_this_cofactor_construction':True}


def main():
    local=local_cases();obstruction=prime_power_obstruction();general=general_cofactor_barrier()
    sources=['UNRESTRICTED_FROBENIUS_COMPRESSION_AND_CHARACTERISTIC_BARRIER.md',
             'verify_unrestricted_frobenius_compression.py',
             'SHORT_ODD_RELATIONS_AND_UNRESTRICTED_STATE_LOCALIZATION.md',
             'INTEGER_ANNIHILATORS_AND_WEIGHTED_LOCALIZATION.md',
             'SECOND_CASE_FROBENIUS_COMPRESSED_DESCENT.md',
             'verify_second_case_frobenius_compressed.py',
             'second_case_frobenius_compressed_checks.json',
             'SINGLE_REGULAR_SYMBOL_AND_HIGHER_MOMENTS.md',
             'JOINT_ARTIN_CHARACTERS_AND_CONDUCTOR_COST.md',
             'RAY_CLASS_PROJECTION_AND_AFFINE_TRACE_DETECTION.md',
             'SECOND_CASE_LARGE_RESIDUE_SEEDS.md',
             'FIRST_CASE_SHORT_SUPPORT_AND_GEOMETRIC_SPECTRA.md',
             'verify_second_case_involution_descent.py',
             'verify_second_case_projected_prime_descent.py',
             'verify_second_case_sparse_dilation_seed.py']
    result={'arbitrary_state_compression':local,'prime_power_characteristic_barrier':obstruction,
            'general_actual_degree_barrier':general,
            'general_state_root_count_theorem_proved_in_manuscript':True,
            'prime_power_budget_barrier_proved_in_manuscript':True,
            'new_uniform_admissible_auxiliary_prime_theorem_proved':False,
            'full_FLT_proved':False,
            'source_sha256':{s:sha256((ROOT/s).read_bytes()).hexdigest() for s in sources}}
    (ROOT/'unrestricted_frobenius_compression_checks.json').write_text(
        json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'identity_points':local['complete_identity_points'],
                      'prime_power_models':obstruction['prime_power_models'],
                      'lift_pairs':obstruction['all_centered_lift_pairs'],
                      'cyclotomic_bounds':general['exact_cyclotomic_bounds'],
                      'full_FLT_proved':False}))


if __name__=='__main__':
    main()
