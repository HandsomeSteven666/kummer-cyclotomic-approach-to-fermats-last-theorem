"""Actual cyclotomic real-unit cocycles, modulo p^3; not new W2 examples."""
from pathlib import Path
import hashlib
import json
from wild_cyclotomic_cohomology_checks import RelativeRing

ROOT=Path(__file__).resolve().parent


def power(R,x,n):
    out=R.one
    while n:
        if n&1:
            out=R.mul(out,x)
        x=R.mul(x,x)
        n//=2
    return out


def theta_power(R,n):
    n%=R.p**2
    out=list(R.zero)
    out[n%R.p]=R.C.power(R.z,n//R.p)
    return R.reduce(tuple(out))


def bar(R,x):
    out=list(R.zero)
    zi=R.C.power(R.z,R.p-1)
    out[0]=R.C.sigma(x[0],R.p-1)
    for i in range(1,R.p):
        out[R.p-i]=R.C.mul(R.C.sigma(x[i],R.p-1),zi)
    return R.reduce(tuple(out))


def divide_pi(C,coeff,p,count):
    # pi * (-sum_{j=1}^{p-1}sum_{i=0}^{j-1} zeta^i) = p.
    numerator=tuple(-(p-1-i) for i in range(p-1))
    pi=C.sub(C.reduce([0,1]),C.one)
    assert C.mul(pi,numerator)==C.scale(C.one,p)
    result=tuple(coeff)
    for _ in range(count):
        assert sum(result)%p==0
        candidate=C.mul(result,numerator)
        assert all(x%p==0 for x in candidate)
        result=tuple(x//p for x in candidate)
    return result


cases=[]
for p in (3,5,7):
    R=RelativeRing(p,3)
    theta=theta_power(R,1)
    assert power(R,theta,p*p)==R.one
    plus=R.add(R.one,theta)
    # Exact global polynomial inverse: (Phi_{p^2}(X)-1)/(X+1).
    degree=p*(p-1)
    q=[0]
    for j in range(1,degree):
        q.append(int(j%p==0)-q[-1])
    assert q[-1]==1
    inv_plus=R.zero
    for j,c in enumerate(q):
        inv_plus=R.add(inv_plus,R.scale(theta_power(R,j),-c))
    assert R.mul(plus,inv_plus)==R.one
    e=(p*p-1)//2
    eta=R.mul(theta_power(R,e),plus)
    eta_inv=R.mul(theta_power(R,-e),inv_plus)
    assert R.mul(eta,eta_inv)==R.one
    assert bar(R,eta)==eta
    r=R.mul(R.sigma(eta),eta_inv)
    u=power(R,r,p)
    assert bar(R,r)==r and bar(R,u)==u
    source=power(R,eta,p)
    source_inv=power(R,eta_inv,p)
    assert sum(a for row in source for a in row)%p==2
    assert R.mul(R.sigma(source),source_inv)==u
    norm_r=R.one
    norm_u=R.one
    for j in range(p):
        norm_r=R.mul(norm_r,R.sigma(r,j))
        norm_u=R.mul(norm_u,R.sigma(u,j))
    assert norm_r==R.one and norm_u==R.one
    delta=R.sub(u,R.one)
    coordinates=[]
    for coeff in delta:
        normalized=divide_pi(R.C,coeff,p,p)
        coordinates.append(sum(normalized)%p)
    expected=[0]+[pow(-1,i,p)*pow(2,-1,p)%p for i in range(1,p)]
    assert coordinates==expected
    assert coordinates[0]==0 and all(coordinates[i] for i in range(1,p))
    assert sum(coordinates)%p==0
    derivative=sum(i*x for i,x in enumerate(coordinates))%p
    assert derivative==(-pow(4,-1,p))%p
    cases.append(dict(p=p,precision=3,real_circular_unit_exponent=e,
                      eta=eta,eta_inverse=eta_inv,cocycle_u=u,
                      normalized_log_class=coordinates,expected_class=expected,
                      norm_u_one=True,real_unit=True,
                      exact_Pi_depth_u_minus_one=p*p+1,
                      global_unit_coboundary_source_is_deep=False,
                      is_global_pth_power=True,
                      zero_in_global_unit_mod_p_class=True,
                      nonzero_in_deep_group_H1=True,
                      residue_derivative_at_one=derivative))

names=['GLOBAL_UNIT_DEEP_COCYCLE.md','global_unit_deep_cocycle_checks.py',
       'WILD_CYCLOTOMIC_COHOMOLOGY_AUDIT.md','wild_cyclotomic_cohomology_checks.py',
       'stabilizer_subfield_checks.py']
report=dict(scope='Actual conductor-p^2 global circular units with nonzero deep-group H1; not nonzero W2 or Fermat examples',
            cases=cases,global_deep_vanishing_refuted_in_written_argument=True,
            new_base_field_W2_example_found=False,vandiver_conjecture_resolved=False,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'global_unit_deep_cocycle_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(actual_real_circular_unit_cases=len(cases),
                      normalized_H1_classes={c['p']:c['normalized_log_class'] for c in cases},
                      nonzero_W2_example_found=False,vandiver_conjecture_resolved=False)))
