"""Direct truncated derivatives and independent small conductor-p^2 unit checks."""
from fractions import Fraction
from math import comb, factorial
from pathlib import Path
import hashlib
import json
from global_unit_deep_cocycle_checks import RelativeRing, theta_power, power, bar, divide_pi

ROOT=Path(__file__).resolve().parent


def mul(A,B,p):
    C=[0]*p
    for i,a in enumerate(A):
        if a:
            for j in range(p-i):
                C[i+j]=(C[i+j]+a*B[j])%p
    return C


def inv(A,p):
    B=[pow(A[0],-1,p)]+[0]*(p-1)
    for i in range(1,p):
        B[i]=-B[0]*sum(A[j]*B[i-j] for j in range(1,i+1))%p
    assert mul(A,B,p)==[1]+[0]*(p-1)
    return B


def cocycle_x(a,p):
    P=[comb(a,j+1)%p for j in range(p)]
    derivative=[(j+1)*P[j+1]%p for j in range(p-1)]+[0]
    logarithmic=mul(derivative,inv(P,p),p)
    D=[(logarithmic[j]+(logarithmic[j-1] if j else 0))%p for j in range(p)]
    D[0]=(D[0]+(1-a)*pow(2,-1,p))%p
    return [-x%p for x in D]


def to_theta(A,p):
    return [sum(A[j]*comb(j,i)*(-1)**(j-i) for j in range(i,p))%p for i in range(p)]


def theta_to_x(A,p):
    return [sum(A[j]*comb(j,i) for j in range(i,p))%p for i in range(p)]


def rank(A,p):
    A=[row[:] for row in A]
    k=0
    for j in range(len(A[0])):
        i=next((i for i in range(k,len(A)) if A[i][j]%p),None)
        if i is None:
            continue
        A[k],A[i]=A[i],A[k]
        u=pow(A[k][j],-1,p)
        A[k]=[x*u%p for x in A[k]]
        for i in range(k+1,len(A)):
            c=A[i][j]%p
            A[i]=[(x-c*y)%p for x,y in zip(A[i],A[k])]
        k+=1
    return k


B=[Fraction(1)]
for n in range(1,157):
    B.append(-sum(Fraction(comb(n+1,j))*B[j] for j in range(n))/Fraction(n+1))
profiles=[]
bernoulli_checks=equivariance_checks=0
for p in (3,5,7,37,103,157):
    h=(p-1)//2
    a_values=list(range(2,h+1))+[p+1]
    x_of_s=[0]+[pow(factorial(j),-1,p) for j in range(1,p)]
    powers=[[1]+[0]*(p-1)]
    for j in range(1,p):
        powers.append(mul(powers[-1],x_of_s,p))
    columns=[]
    for a in a_values:
        c=cocycle_x(a,p)
        s=[sum(c[j]*powers[j][i] for j in range(p))%p for i in range(p)]
        assert all(s[i]==0 for i in range(0,p,2))
        for n in range(2,p-1,2):
            q=-B[n]/factorial(n)
            assert q.denominator%p
            expected=q.numerator*pow(q.denominator,-1,p)*(pow(a,n,p)-1)%p
            assert s[n-1]==expected
            bernoulli_checks+=1
        if a==p+1:
            assert s==[int(i==p-2) for i in range(p)]
        if p<=7:
            theta=to_theta(c,p)
            assert theta[0]==0
            for b in range(1,p):
                acted=[0]*p
                for i,x in enumerate(theta):
                    acted[b*i%p]=(acted[b*i%p]+b*x)%p
                ab=(a*b)%(p*p)
                expected_x=[(x-y)%p for x,y in zip(cocycle_x(ab,p),cocycle_x(b,p))]
                assert theta_to_x(acted,p)==expected_x
                equivariance_checks+=1
        columns.append(s)
    matrix=[list(row) for row in zip(*columns)]
    irregular=[n for n in range(2,p-1,2) if B[n].numerator%p==0]
    actual_rank=rank(matrix,p)
    assert actual_rank==h-len(irregular)
    profiles.append(dict(p=p,real_H1_dimension=h,irregular_indices=irregular,
                         source_unit_indices=a_values,cohomology_columns_S=columns,
                         image_rank=actual_rank,cokernel_dimension=len(irregular),
                         scope='Explicit circular-unit cocycles; not the image of all global units'))


def eta_value(R,a,argument=1):
    e=((1-a)*pow(2,-1,R.p*R.p))%(R.p*R.p)
    value=R.zero
    for j in range(a):
        value=R.add(value,theta_power(R,argument*j))
    return R.mul(theta_power(R,argument*e),value)


actual=[]
for p in (3,5,7):
    for a in sorted(set(list(range(2,(p+1)//2))+[2,p+1])):
        R=RelativeRing(p,3)
        eta=eta_value(R,a)
        eta_inv=eta_value(R,pow(a,-1,p*p),a)
        assert R.mul(eta,eta_inv)==R.one
        assert bar(R,eta)==eta
        cocycle=power(R,R.mul(R.sigma(eta),eta_inv),p)
        norm=R.one
        for j in range(p):
            norm=R.mul(norm,R.sigma(cocycle,j))
        assert norm==R.one
        delta=R.sub(cocycle,R.one)
        computed=[sum(divide_pi(R.C,row,p,p))%p for row in delta]
        expected=to_theta(cocycle_x(a,p),p)
        assert computed==expected
        actual.append(dict(p=p,a=a,class_theta=computed,unit_inverse_verified=True,
                           norm_one=True,real_unit=True))

names=['IRREGULARITY_IN_WILD_UNIT_COCYCLES.md','irregular_wild_cocycle_checks.py',
       'GLOBAL_UNIT_DEEP_COCYCLE.md','global_unit_deep_cocycle_checks.py',
       'WILD_CYCLOTOMIC_COHOMOLOGY_AUDIT.md','wild_cyclotomic_cohomology_checks.py',
       'AUXILIARY_CHARACTER_COVERAGE.md','stabilizer_subfield_checks.py']
report=dict(scope='General written rank proof, direct derivative matrices, independent small global unit cocycles',
            profiles=profiles,low_Bernoulli_coefficient_checks=bernoulli_checks,
            equivariance_checks=equivariance_checks,actual_unit_checks=actual,
            full_global_unit_image_computed=False,nonzero_W2_example_found=False,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'irregular_wild_cocycle_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(ranks={x['p']:x['image_rank'] for x in profiles},
                      irregularities={x['p']:len(x['irregular_indices']) for x in profiles},
                      Bernoulli_checks=bernoulli_checks,equivariance_checks=equivariance_checks,
                      actual_global_unit_checks=len(actual),full_global_unit_image_computed=False)))
