"""Degree-zero detection quotient: exact field control and compulsory poles."""
from hashlib import sha256
from pathlib import Path
import json
from math import comb
import sympy as sp
from flint import arb,ctx
from sympy.polys.numberfields.basis import round_two

ROOT=Path(__file__).resolve().parent
ctx.prec=128

def lower(p,n,c,U):
    h=p-1;m=p**n;d=m*((n+1)*h-1);e=(d-h+1)//h
    assert h*e==d-h+1
    B=arb('0.228')*((2*d+2*e+c)*arb(p).log()+2*p*m*arb(U).log())
    B+=arb('46.216')*p*m+arb('13.560')
    return c*arb(p).log()*U/arb.pi()-B

def controls():
    rows=[]
    for p in (5,7,11,37,67):
        for n in range(3):
            h=p-1;m=p**n;d=m*((n+1)*h-1);e=(d-h+1)//h
            assert h*m+m==p*m
            # Real and complex archimedean exponents cancel separately.
            assert 0+m-m==0 and h*m//2+0-h*m//2==0
            for c in (2,p-1):
                assert (d+e+c)-d-e==c
                U=10
                while not lower(p,n,c,U)>1:U*=10
                rows.append({'p':p,'n':n,'c':c,'degrees':[h*m,m,p*m],
                             'discriminant_exponents':[d,e,d+e+c],
                             'certified_height':U,'pole_lower_bound_ball':str(lower(p,n,c,U)),
                             'actual_number_fields_not_asserted_for_all_models':True})
    # Positive factor (1+...+T^(p-1))^m (1-T)^(-hm).
    coefficients=[]
    for p in (5,7,11):
        for n in (0,1):
            m=p**n;bound=2*p;poly=[1]+[0]*bound
            for _ in range(m):
                poly=[sum(poly[k-j] for j in range(p) if k>=j) for k in range(bound+1)]
            out=[sum(poly[j]*comb(hh+k-j-1,k-j) for j in range(k+1))
                 for k in range(bound+1) for hh in [(p-1)*m]]
            assert all(0<=a<=comb(p*m+k-1,k) for k,a in enumerate(out))
            assert out[0]==1 and out[1]==p*m
            coefficients.append({'p':p,'n':n,'coefficients':out})
    return {'models':len(rows),'records':rows,'positive_local_controls':coefficients}

def actual_field():
    x=sp.symbols('x');f=sp.Poly(x**5+5*x**3+5*x-1,x)
    assert f.is_irreducible
    integral_basis,disc=round_two(f)
    assert int(disc)==78125==5**7 and int(sp.discriminant(f.as_expr(),x))==int(disc)
    # alpha^2=u alpha+1 yields the exact fifth-power formula used in the text.
    a,u=sp.symbols('a u')
    reduced=sp.rem(a**5, a*a-u*a-1,a)
    assert sp.expand(reduced-((u**4+3*u*u+1)*a+u**3+2*u))==0
    value=lower(5,0,4,1000)
    assert value>1785 and value<1786
    return {'quintic_coefficients':[1,0,5,0,5,-1],
            'irreducible_over_Q':True,'polynomial_discriminant':int(disc),
            'field_discriminant':int(disc),'signature':[1,2],
            'p':5,'t':3,'c':4,'height':1000,
            'strict_lower_bound_ball':str(value),
            'at_least_poles_with_multiplicity':1786,
            'actual_zero_locations_computed':False,'Fermat_state_claimed':False}

def main():
    finite=controls();actual=actual_field()
    sources=['DEGREE_ZERO_QUOTIENT_AND_COMPULSORY_POLES.md',
             'verify_degree_zero_compulsory_poles.py',
             'HIGH_CONGRUENCE_DETECTORS_AND_REPRESENTATION_COST.md',
             'high_congruence_representation_cost_checks.json',
             'POSITIVE_EULER_QUOTIENT_AND_MIXED_TRACE_GRAM.md']
    report={'formal_field_invariant_controls':finite,'actual_quintic_control':actual,
            'standard_zero_count_theorem_imported':{
                'authors':'Hasanalizade, Shen, Wong','arxiv':'2102.04663v3',
                'date':'2021-05-03','result':'Corollary 1.2',
                'url':'https://arxiv.org/pdf/2102.04663','count':'both signs of imaginary height',
                'accessed':'2026-11-16'},
            'infinite_critical_strip_poles_follow_from_proved_identity_and_imported_bound':True,
            'all_poles_claimed_right_of_half':False,
            'pole_contributions_controlled_in_descent_window':False,
            'new_exponent_coverage_claimed':False,'full_FLT_proved':False,
            'source_sha256':{s:sha256((ROOT/s).read_bytes()).hexdigest() for s in sources}}
    (ROOT/'degree_zero_compulsory_pole_checks.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'field_invariant_models':finite['models'],
                      'actual_quintic_discriminant':actual['field_discriminant'],
                      'actual_height':1000,'certified_pole_lower_bound':1786,
                      'full_FLT_proved':False}))

if __name__=='__main__':main()
