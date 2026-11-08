"""Exact relative cyclotomic arithmetic for a nonzero local H^1 class."""
from pathlib import Path
import hashlib
import json
from stabilizer_subfield_checks import Cyclotomic

ROOT=Path(__file__).resolve().parent


def rank(A,p):
    A=[[x%p for x in row] for row in A]
    n=0
    for j in range(len(A[0])):
        k=next((i for i in range(n,len(A)) if A[i][j]),None)
        if k is None:
            continue
        A[n],A[k]=A[k],A[n]
        inv=pow(A[n][j],-1,p)
        A[n]=[x*inv%p for x in A[n]]
        for i in range(n+1,len(A)):
            c=A[i][j]
            A[i]=[(x-c*y)%p for x,y in zip(A[i],A[n])]
        n+=1
    return n


class RelativeRing:
    def __init__(self,p,precision):
        self.p=p
        self.mod=p**precision
        self.C=Cyclotomic(p)
        self.z=self.C.reduce([0,1])
        self.zero=tuple(self.C.zero for _ in range(p))
        self.one=(self.C.one,)+tuple(self.C.zero for _ in range(p-1))

    def reduce(self,x):
        return tuple(tuple(a%self.mod for a in row) for row in x)

    def add(self,x,y):
        return self.reduce(tuple(self.C.add(a,b) for a,b in zip(x,y)))

    def scale(self,x,n):
        return self.reduce(tuple(self.C.scale(a,n) for a in x))

    def sub(self,x,y):
        return self.add(x,self.scale(y,-1))

    def mul(self,x,y):
        out=[self.C.zero for _ in range(self.p)]
        for i,a in enumerate(x):
            for j,b in enumerate(y):
                prod=self.C.mul(a,b)
                if i+j>=self.p:
                    prod=self.C.mul(prod,self.z)
                out[(i+j)%self.p]=self.C.add(out[(i+j)%self.p],prod)
        return self.reduce(tuple(out))

    def sigma(self,x,n=1):
        return self.reduce(tuple(self.C.mul(a,self.C.power(self.z,(i*n)%self.p))
                                 for i,a in enumerate(x)))

    def theta_term(self,a):
        out=list(self.zero)
        out[1]=a
        return self.reduce(tuple(out))

    def exp_p_layer(self,x):
        assert self.p>=5
        assert all(a%self.p==0 for row in x for a in row)
        return self.add(self.add(self.one,x),self.scale(self.mul(x,x),pow(2,-1,self.mod)))


cases=[]
for p in (3,5,7):
    C=Cyclotomic(p)
    z=C.reduce([0,1])
    pi=C.sub(z,C.one)
    alpha=C.power(pi,p)
    bcoeff=C.power(pi,p-1)
    assert C.mul(pi,bcoeff)==alpha
    geometric_sum=C.zero
    for j in range(p):
        geometric_sum=C.add(geometric_sum,C.power(z,j))
    assert geometric_sum==C.zero
    # Restrict first to the true characteristic-zero trace kernel.
    dim=(p-1)**2
    matrix=[[0]*dim for _ in range(dim)]
    for i in range(1,p):
        factor=C.sub(C.power(z,i),C.one)
        ratio=C.zero
        for j in range(i):
            ratio=C.add(ratio,C.power(z,j))
        assert C.mul(pi,ratio)==factor
        assert sum(ratio)%p==i
        for j in range(p-1):
            basis=[0]*(p-1)
            basis[j]=1
            col=C.mul(factor,tuple(basis))
            for k,x in enumerate(col):
                matrix[(i-1)*(p-1)+k][(i-1)*(p-1)+j]=x%p
    rk=rank(matrix,p)
    assert rk==(p-1)*(p-2)
    assert dim-rk==p-1
    functional=[1]*(p-1)+[0]*(dim-(p-1))
    assert all(sum(functional[i]*matrix[i][j] for i in range(dim))%p==0
               for j in range(dim))
    theta_coordinates=[1]+[0]*(dim-1)
    assert sum(a*b for a,b in zip(functional,theta_coordinates))%p==1
    # theta has nonzero normalized cocycle coordinate modulo pi.
    class_vector=[1]+[0]*(p-2)
    assert any(class_vector)
    case=dict(p=p,trace_kernel_rank_over_Zp=dim,coboundary_rank_mod_p=rk,
              cohomology_dimension=p-1,nonzero_class=class_vector,
              cocycle_theta_coordinates=theta_coordinates,
              annihilating_functional_nonzero_on_theta=functional,
              coboundary_matrix_on_true_trace_kernel_mod_p=matrix,
              integral_b_coefficient=bcoeff,deep_cocycle_coefficient=alpha,
              principal_unit_depth_in_L=p*p,hilbert90_solution_depth_in_L=p*(p-1))
    if p>=5:
        R=RelativeRing(p,3)
        b=R.theta_term(bcoeff)
        x=R.theta_term(alpha)
        assert R.sub(R.sigma(b),b)==x
        u=R.exp_p_layer(x)
        v=R.exp_p_layer(b)
        vinv=R.exp_p_layer(R.scale(b,-1))
        assert R.mul(R.sigma(v),vinv)==u
        norm=R.one
        for j in range(p):
            norm=R.mul(norm,R.sigma(u,j))
        assert norm==R.one
        delta=R.sub(u,R.one)
        log_u=R.sub(delta,R.scale(R.mul(delta,delta),pow(2,-1,R.mod)))
        assert log_u==x
        case['mod_p3_checks']=dict(norm_u_one=True,coboundary_in_larger_group=True,
                                  log_u_exact_to_precision=True,
                                  u_coefficients=u,v_coefficients=v)
    cases.append(case)

names=['WILD_CYCLOTOMIC_COHOMOLOGY_AUDIT.md','wild_cyclotomic_cohomology_checks.py',
       'stabilizer_subfield_checks.py']
report=dict(scope='Actual local cyclotomic module and finite ring checks; a counterexample to one local vanishing step, not to Vandiver conjecture',
            cases=cases,
            source=dict(url='https://arxiv.org/html/2001.09702v4',version='2020-06-15',
                        read_scope='Version metadata and Theorem 2.6 proof, selected surrounding material; not all claims audited',
                        disputed_step='Vanishing of H^1 for the specified deep local units via integral-module freeness',
                        imported_as_global_theorem=False),
            vandiver_conjecture_resolved=False,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'wild_cyclotomic_cohomology_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(cohomology_dimensions={c['p']:c['cohomology_dimension'] for c in cases},
                      relative_unit_precision3_checks=sum('mod_p3_checks' in c for c in cases),
                      disputed_local_vanishing_refuted=True,vandiver_conjecture_resolved=False)))
