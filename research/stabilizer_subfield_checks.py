"""Exact cyclotomic integer checks; no existence of a Fermat state or U is tested."""
from pathlib import Path
import hashlib
import json

ROOT = Path(__file__).resolve().parent


class Cyclotomic:
    def __init__(self, p):
        self.p = p
        self.one = (1,)+(0,)*(p-2)
        self.zero = (0,)*(p-1)

    def reduce(self, row):
        c = [0]*self.p
        for i, a in enumerate(row):
            c[i % self.p] += a
        top = c.pop()
        return tuple(a-top for a in c)

    def add(self, a, b):
        return tuple(x+y for x,y in zip(a,b))

    def scale(self, a, c):
        return tuple(c*x for x in a)

    def sub(self, a, b):
        return self.add(a,self.scale(b,-1))

    def mul(self, a, b):
        row = [0]*(2*self.p-3)
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                row[i+j] += x*y
        return self.reduce(row)

    def power(self, a, n):
        out = self.one
        while n:
            if n & 1:
                out = self.mul(out,a)
            a = self.mul(a,a)
            n //= 2
        return out

    def sigma(self, a, b):
        row = [0]*self.p
        for i,x in enumerate(a):
            row[i*b % self.p] += x
        return self.reduce(row)

    def eta(self, a):
        row = [0]*self.p
        phase = ((1-a)*pow(2,-1,self.p)) % self.p
        for j in range(a):
            row[(phase+j) % self.p] += 1
        return self.reduce(row)

    def norm(self, x, a, d):
        out = self.one
        for j in range(d):
            out = self.mul(out,self.sigma(x,pow(a,j,self.p)))
        return out


cases=[]
for p,a,d in [(7,2,3),(13,3,3),(17,4,2)]:
    C = Cyclotomic(p)
    assert pow(a,d,p) in (1,p-1)
    assert all(pow(a,j,p) not in (1,p-1) for j in range(1,d))
    base = C.eta(2)
    eta = C.eta(3)
    subfield_unit = C.norm(base,a,d)
    assert C.sigma(subfield_unit,a) == subfield_unit
    assert C.sigma(subfield_unit,p-1) == subfield_unit
    epsilon = C.mul(subfield_unit,C.power(eta,p))
    c = pow(d,-1,p)
    q = (c*d-1)//p
    normalized = C.power(C.norm(epsilon,a,d),c)
    assert C.sigma(normalized,a) == normalized
    assert C.sigma(normalized,p-1) == normalized
    # normalized/epsilon = (subfield_unit^q Norm(eta)^c/eta)^p,
    # cross-multiplied so no unverified inverse is needed.
    root_numerator = C.mul(C.power(subfield_unit,q),C.power(C.norm(eta,a,d),c))
    assert C.mul(normalized,C.power(eta,p)) == C.mul(epsilon,C.power(root_numerator,p))
    if d == (p-1)//2:
        assert subfield_unit[0] in (-1,1) and not any(subfield_unit[1:])
    else:
        assert any(subfield_unit[1:])

    kappa = C.reduce([2,-1]+[0]*(p-3)+[-1])
    kappas = [C.sigma(kappa,pow(a,j,p)) for j in range(d)]
    identities=[]
    for x,y in [(1,2),(2,-1),(-3,1)]:
        s=x+y
        Q = C.sub(C.scale(C.one,s*s),C.scale(kappa,x*y))
        Qa = C.sigma(Q,a)
        ka = kappas[1]
        lhs = C.sub(C.mul(Qa,kappa),C.mul(Q,ka))
        rhs = C.scale(C.sub(kappa,ka),s*s)
        assert lhs == rhs
        identities.append(dict(x=x,y=y,affine_cross_identity=True,
                               scope='Radicand identity only; no p-th root U asserted'))
    # Relative trace of the reciprocal difference, cleared by product(kappas).
    telescope=C.zero
    for i in range(d):
        num=C.sub(kappas[i],kappas[(i+1)%d])
        for j in range(d):
            if j not in (i,(i+1)%d):
                num=C.mul(num,kappas[j])
        telescope=C.add(telescope,num)
    assert telescope == C.zero
    cases.append(dict(p=p,subgroup_generator=a,subgroup_order=d,
                      fixed_field_degree=(p-1)//(2*d),subfield_unit=subfield_unit,
                      norm_exponent=c,quotient_exponent=q,
                      exact_unit_p_power_identity=True,affine_checks=identities,
                      relative_trace_telescope=True,
                      scope='Actual units, synthetic invariant class chosen as subfield_unit * eta^p'))

names=['STABILIZER_SUBFIELD_NORMAL_FORM.md','stabilizer_subfield_checks.py',
       'INTEGER_START_THIRD_LAYER.md','GALOIS_STATE_AND_RATIONALITY.md',
       'SECOND_CASE_PAIR_COLLISION.md','NORM_DEPTH_TRANSFER.md',
       'LOCAL_POWER_FILTRATION.md']
report=dict(scope='Exact actual-unit normalization and radicand identities only; no actual U or Fermat state',
            cases=cases,collision_existence_proved=False,
            relative_p_power_exclusion_proved=False,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'stabilizer_subfield_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(actual_unit_normalizations=len(cases),
                      radicand_cross_checks=sum(len(c['affine_checks']) for c in cases),
                      relative_trace_checks=len(cases),
                      actual_Fermat_root_constructed=False)))
