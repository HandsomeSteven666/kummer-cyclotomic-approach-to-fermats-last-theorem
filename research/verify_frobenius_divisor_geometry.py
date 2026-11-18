"""Exact divisor heights, independent of residue-field parameter enumeration."""
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from math import gcd
from pathlib import Path
import json

from flint import fq_default_poly_ctx
from sympy import divisors, factorint, totient

from verify_frobenius_exponent_lattice import centered, exponent_value, budget_obstructions
from verify_odd_residue_support_descent import ResidueModel

ROOT=Path(__file__).resolve().parent


def primitive_terms(p,ell,f,n,a):
    ms=[centered(n*pow(ell,j,p),p) for j in range(f)]
    c=[0]*f
    for j,coefficient in enumerate(a):
        m=ms[j];v=0;scale=1
        while m%ell==0:
            m//=ell;scale*=ell;v+=1
        target=(j-v)%f
        assert ms[target]==m
        c[target]+=scale*coefficient
    N=ell**f-1
    assert (exponent_value(c,ell)-exponent_value(a,ell))%N==0
    assert sum(abs(x)*abs(m) for x,m in zip(c,ms))<=sum(abs(x)*abs(m) for x,m in zip(a,ms))
    return [(j,ms[j],c[j]) for j in range(f) if c[j]]


def divisor_vector(ell,M,j,m):
    K=abs(m);sgn=1 if m>0 else -1;alpha=pow(ell,j,M)
    result=defaultdict(int)
    for h in range(K):
        result[Fraction((alpha+M*h)%(M*K),M*K)]+=sgn
        result[Fraction((-alpha+M*h)%(M*K),M*K)]-=sgn
    return {k:v for k,v in result.items() if v}


def exact_divisor(p,ell,f,n,a,M):
    result=defaultdict(int)
    for j,m,c in primitive_terms(p,ell,f,n,a):
        assert m%ell
        for point,v in divisor_vector(ell,M,j,m).items():
            result[point]+=c*v
    assert sum(result.values())==0
    degree=sum(v for v in result.values() if v>0)
    assert degree==sum(-v for v in result.values() if v<0)
    return degree,{point:v for point,v in result.items() if v}


def polynomial_degree(F,r,p,ell,f,n,a):
    P=fq_default_poly_ctx(F);T=P.gen();num=P.one();den=P.one()
    for j,m,c in primitive_terms(p,ell,f,n,a):
        K=abs(m);parameter=r**(ell**j);power=c*(1 if m>0 else -1)
        A=T**K+parameter;B=parameter*T**K+1
        if power<0:A,B=B,A
        num*=A**abs(power);den*=B**abs(power)
    common=num.gcd(den)
    return int(max((num//common).degree(),(den//common).degree()))


def exact_height_search_67(M,R=38):
    p,ell,f=67,29,3;e=(ell**f-1)//p
    checked=0;digest=sha256();solutions=[];minimum=R
    for n in range(1,(p+1)//2):
        ms=[centered(n*pow(ell,j,p),p) for j in range(f)]
        js=sorted((j for j in range(f) if ms[j]%ell),
                  key=lambda j:abs(ms[j]),reverse=True)
        vectors=[divisor_vector(ell,M,j,ms[j]) for j in js]
        points=sorted(set().union(*(v.keys() for v in vectors)))
        matrix=[[v.get(point,0) for point in points] for v in vectors]
        primitive_counts=[int(totient(M*abs(ms[j]))//totient(M)) for j in js]
        def visit(index,allow,coefficients,offset):
            nonlocal checked,minimum
            j=js[index];bound=allow//primitive_counts[index]
            if index==len(js)-1:
                residue=(-offset*pow(pow(ell,j,e),-1,e))%e
                first=(-bound-residue+e-1)//e;last=(bound-residue)//e
                choices=(residue+e*t for t in range(first,last+1))
            else:
                choices=range(-bound,bound+1)
            for c in choices:
                value=offset+c*ell**j
                if index+1<len(js):
                    visit(index+1,allow+abs(c)*abs(ms[j]),coefficients+[c],value)
                elif value%e==0 and value//e%p:
                    cs=coefficients+[c]
                    degree=sum(max(0,sum(x*row[t] for x,row in zip(cs,matrix)))
                               for t in range(len(points)))
                    checked+=1
                    digest.update(json.dumps([n,js,cs,value,degree],separators=(',',':')).encode())
                    if degree<=R:
                        a=[0]*f
                        for jj,cc in zip(js,cs):a[jj]=cc
                        solutions.append({'n':n,'digits':a,'exact_degree':degree,
                                          'character_multiplier':value//e%p})
                        minimum=min(minimum,degree)
        visit(0,R,[],0)
    assert solutions
    expected=30 if M==67 else 38
    assert minimum==expected
    # A fixed construction attains the minimum for this entire order class.
    assert exact_divisor(p,ell,f,2,[-4,1,3],M)[0]==minimum
    return {'multiplicative_order_of_minus_r':M,'parameters_in_order_class':int(totient(M)),
            'minimum_over_all_integer_character_exponents_and_n':minimum,
            'variable_exponents_fixed_to_centered_lifts':True,
            'all_height_bounded_lattice_candidates':checked,
            'height_search_digest':digest.hexdigest(),
            'attaining_vectors':[s for s in solutions if s['exact_degree']==minimum]}


def actual_order_classes_67():
    p,ell,f=67,29,3;N=ell**f-1
    model=ResidueModel(p,ell,f,require_entry_top=False);F=model.F
    generator=None
    for c in range(ell):
        candidate=F.gen()+c
        if candidate!=F(0) and all(candidate**(N//int(d))!=F(1) for d in factorint(N)):
            generator=candidate;break
    assert generator is not None and generator**N==1
    records=[];polynomials=0;total_candidates=0
    for M0 in divisors(N):
        M=int(M0)
        if M<=2:continue
        beta=generator**(N//M);r=-beta
        assert beta**M==1 and all(beta**(M//int(d))!=1 for d in factorint(M))
        new_abstract=exact_divisor(p,ell,f,2,[-4,1,3],M)[0]
        assert polynomial_degree(F,r,p,ell,f,2,[-4,1,3])==new_abstract
        polynomials+=1
        old=[]
        for n in range(1,34):
            abstract=exact_divisor(p,ell,f,n,[-13,13,0],M)[0]
            dense=polynomial_degree(F,r,p,ell,f,n,[-13,13,0])
            assert abstract==dense
            old.append(abstract);polynomials+=1
        assert min(old)==(91 if M==67 else 117)
        search=exact_height_search_67(M)
        total_candidates+=search['all_height_bounded_lattice_candidates']
        search.update({'representative_r':list(map(int,r.to_list())),
                       'old_fixed_exponent_minimum_over_n':min(old),
                       'new_witness_degree':new_abstract})
        records.append(search)
    assert len(records)==22
    assert sum(r['parameters_in_order_class'] for r in records)==24386
    distribution={str(d):sum(r['parameters_in_order_class'] for r in records
                             if r['new_witness_degree']==d) for d in (30,38)}
    assert distribution=={'30':66,'38':24320}
    return {'field_modulus':list(map(int,F.modulus())),
            'full_multiplicative_generator':list(map(int,generator.to_list())),
            'order_classes':records,'all_nonzero_nonspecial_parameters':24386,
            'minimum_degree_distribution':distribution,
            'independent_dense_polynomial_gcd_checks':polynomials,
            'all_integer_height_search_candidates':total_candidates,
            'unbounded_integer_exponents_covered_by_recursive_height_bounds':True}


def high_order_controls():
    records=[]
    old={(row['p'],row['ell'],row['f']):row for row in budget_obstructions()}
    for p,ell,f,lower in ((11743,11,309,48575),(357787,23,16263,366796),
                          (3664249,2,152677,24085270)):
        N=ell**f-1;B=(p-1)//2
        assert pow(ell,f,p)==1
        assert all(pow(ell,f//int(d),p)!=1 for d in factorint(f))
        assert N>B*(ell**((f-1)//2)+1)
        source=old[(p,ell,f)]
        assert source.get('orbit_refined_cost_bound',source['uniform_cost_bound'])==lower
        assert lower>=p
        records.append({'p':p,'ell':ell,'f':f,'field_group_order_bit_length':N.bit_length(),
                        'primitive_minus_r_exceeds_no_collision_threshold':True,
                        'true_degree_of_every_nontrivial_universal_exponent_at_least':lower,
                        'specific_high_order_parameter_class_not_all_parameters':True})
    # Independent exact binomial collision tests in a tiny field.
    N=29**3-1
    checks=0
    for M0 in divisors(N):
        M=int(M0)
        if M<=2:continue
        # Abstract root intersections and the integer criterion must agree.
        ms=[centered(2*pow(29,j,67),67) for j in range(3)]
        for i in range(3):
            for j in range(i+1,3):
                K,L=abs(ms[i]),abs(ms[j])
                g=gcd(K,L)
                for si in (-1,1):
                    for sj in (-1,1):
                        left={Fraction((si*pow(29,i,M)+M*t)%(M*K),M*K) for t in range(K)}
                        right={Fraction((sj*pow(29,j,M)+M*t)%(M*L),M*L) for t in range(L)}
                        criterion=(si*pow(29,i)* (L//g)-sj*pow(29,j)*(K//g))%M==0
                        assert len(left&right)==(g if criterion else 0)
                        if M>9*(29+1):assert not criterion
                        checks+=1
    return {'large_degree_high_order_cases':records,'exact_binomial_collision_controls':checks}


def main():
    actual=actual_order_classes_67();high=high_order_controls()
    names=['FROBENIUS_DIVISOR_GEOMETRY_AND_EXACT_HEIGHTS.md',
           'verify_frobenius_divisor_geometry.py',
           'FROBENIUS_EXPONENT_LATTICE_AND_CARRY_BOUNDS.md',
           'frobenius_exponent_lattice_checks.json',
           'verify_frobenius_exponent_lattice.py',
           'UNRESTRICTED_FROBENIUS_COMPRESSION_AND_CHARACTERISTIC_BARRIER.md',
           'PRIMITIVE_IDEAL_PROJECTION_AND_SATURATED_DETECTION.md',
           'SECOND_CASE_LARGE_RESIDUE_SEEDS.md',
           'verify_odd_residue_support_descent.py']
    result={'exact_parameter_order_classes_67':actual,'no_collision_and_high_order_controls':high,
            'single_parameter_nonconstancy_without_digit_normalization_proved':True,
            'high_order_true_degree_equality_proved_in_manuscript':True,
            'high_order_statement_extended_to_all_parameter_orders':False,
            'noncentered_lift_true_height_optimality_claimed':False,
            'height_lower_bound_claimed_for_numerator_of_V_minus_1':False,
            'single_parameter_family_only':True,
            'new_uniform_admissible_auxiliary_prime_theorem_proved':False,
            'full_FLT_proved':False,
            'source_sha256':{n:sha256((ROOT/n).read_bytes()).hexdigest() for n in names}}
    (ROOT/'frobenius_divisor_geometry_checks.json').write_text(
        json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'order_classes':len(actual['order_classes']),
                      'non_special_parameters':actual['all_nonzero_nonspecial_parameters'],
                      'dense_gcd_checks':actual['independent_dense_polynomial_gcd_checks'],
                      'all_integer_candidates':actual['all_integer_height_search_candidates'],
                      'true_degree_distribution':actual['minimum_degree_distribution'],
                      'full_FLT_proved':False}))


if __name__=='__main__':main()
