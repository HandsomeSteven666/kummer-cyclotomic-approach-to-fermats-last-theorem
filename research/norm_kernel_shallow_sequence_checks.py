"""Norm-one cocycles in genuine local rings; explicit circular norm matrices."""
from pathlib import Path
import hashlib
import json
from irregular_wild_cocycle_checks import (
    RelativeRing, theta_power, power, bar, divide_pi, cocycle_x,
    to_theta, mul, rank, B, factorial,
)

ROOT=Path(__file__).resolve().parent

def inverse_unit(R,u):
    residue=sum(sum(row) for row in u)%R.p
    assert residue
    inv_c=pow(residue,-1,R.mod)
    q=R.sub(R.one,R.scale(u,inv_c))
    total=R.zero
    term=R.one
    for _ in range(3*R.p*(R.p-1)):
        total=R.add(total,term)
        term=R.mul(term,q)
    assert term==R.zero
    out=R.scale(total,inv_c)
    assert R.mul(u,out)==R.one
    return out

def norm(R,u):
    out=R.one
    for j in range(R.p):
        out=R.mul(out,R.sigma(u,j))
    return out

def psi(R,u):
    r=R.mul(R.sigma(u),inverse_unit(R,u))
    q=power(R,r,R.p)
    assert norm(R,q)==R.one
    # log(q) and q-1 agree after dividing pi^p and reducing mod pi.
    return [sum(divide_pi(R.C,row,R.p,R.p))%R.p
            for row in R.sub(q,R.one)]

local=[]
for p in (3,5,7):
    R=RelativeRing(p,3)
    theta=theta_power(R,1)
    Pi=R.sub(theta,R.one)
    alpha=R.zero
    for j in range(p+1):
        alpha=R.add(alpha,theta_power(R,j))
    assert R.mul(Pi,alpha)==R.sigma(Pi)
    assert norm(R,alpha)==R.one
    e=(-p*pow(2,-1,p*p))%(p*p)
    phase=theta_power(R,e)
    assert R.sigma(phase)==phase
    eta=R.mul(phase,alpha)
    assert bar(R,eta)==eta and norm(R,eta)==R.one
    top=to_theta(cocycle_x(p+1,p),p)
    assert any(top) and psi(R,alpha)==top and psi(R,eta)==top
    samples=[]
    for j in (1,2,3):
        u=R.add(R.one,power(R,Pi,j))
        delta=R.mul(R.sigma(u),inverse_unit(R,u))
        assert norm(R,delta)==R.one
        assert psi(R,delta)==[0]*p
        for k in range(p):
            epsilon=R.mul(power(R,alpha,k),delta)
            assert norm(R,epsilon)==R.one
            value=psi(R,epsilon)
            assert value==[k*x%p for x in top]
            coefficients=[R.one]
            epsilon_inv=inverse_unit(R,epsilon)
            for ell in range(1,p):
                coefficients.append(R.mul(coefficients[-1],R.sigma(epsilon_inv,ell-1)))
            nonzero_h90=False
            for ell in range(p):
                a=theta_power(R,ell)
                w=R.zero
                for t,c in enumerate(coefficients):
                    w=R.add(w,R.mul(c,R.sigma(a,t)))
                if w!=R.zero:
                    assert R.sigma(w)==R.mul(epsilon,w)
                    nonzero_h90=True
                    break
            assert nonzero_h90
            samples.append(dict(unit_Pi_degree=j,cochain_valuation=k,class_theta=value))
    local.append(dict(p=p,alpha_real_phase_verified=True,top_class=top,samples=samples))

profiles=[]
coefficient_checks=norm_kernel_checks=0
for p in (3,5,7,37,103,157):
    h=(p-1)//2
    indices=list(range(2,h+1))
    x_of_s=[0]+[pow(factorial(j),-1,p) for j in range(1,p)]
    powers=[[1]+[0]*(p-1)]
    for _ in range(1,p):
        powers.append(mul(powers[-1],x_of_s,p))
    def s_class(a):
        c=cocycle_x(a,p)
        return [sum(c[j]*powers[j][i] for j in range(p))%p for i in range(p)]
    classes=[s_class(a) for a in indices]
    for a,c in zip(indices,classes):
        for n in range(2,p-1,2):
            q=-B[n]/(n*factorial(n))
            m=q.numerator*pow(q.denominator,-1,p)*(pow(a,n,p)-1)%p
            assert c[n-1]==n*m%p
            coefficient_checks+=1
        # Norm eta_(a+p) = Norm eta_a = base eta_a, so difference is norm one.
        d=[(x-y)%p for x,y in zip(s_class(a+p),c)]
        assert all(x==0 for i,x in enumerate(d) if i!=p-2)
        norm_kernel_checks+=1
    top=s_class(p+1)
    assert top==[int(i==p-2) for i in range(p)]
    low_rows=[[c[n-1] for c in classes] for n in range(2,p-1,2)]
    actual_rank=rank(low_rows,p) if indices else 0
    irregular=[n for n in range(2,p-1,2) if B[n].numerator%p==0]
    assert actual_rank==h-1-len(irregular)
    profiles.append(dict(p=p,base_unit_dimension=h-1,shallow_kernel_dimension=len(irregular),
                         norm_quotient_image_rank=actual_rank,relative_image_dimension=1,
                         explicit_circular_image_rank=actual_rank+1,
                         full_unit_upgrade_requires_base_index=True))

names=['NORM_KERNEL_AND_SHALLOW_EXACT_SEQUENCE.md','norm_kernel_shallow_sequence_checks.py',
       'IRREGULARITY_IN_WILD_UNIT_COCYCLES.md','irregular_wild_cocycle_checks.py',
       'AUXILIARY_CHARACTER_COVERAGE.md','ONE_PRIME_CLASS_PROPAGATION.md']
report=dict(scope='Unconditional local norm kernel and conditional global norm exact sequence',
            local_cases=local,local_norm_one_samples=sum(len(x['samples']) for x in local),
            hilbert90_sum_checks=sum(len(x['samples']) for x in local),
            derivative_coefficient_checks=coefficient_checks,
            circular_norm_kernel_checks=norm_kernel_checks,profiles=profiles,
            high_class_number_input_needed_for_new_proof=False,
            W2_vanishing_proved=False,base_index_for_all_primes_proved=False,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'norm_kernel_shallow_sequence_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps({k:report[k] for k in ['local_norm_one_samples','derivative_coefficient_checks',
                                     'circular_norm_kernel_checks','W2_vanishing_proved']}))
