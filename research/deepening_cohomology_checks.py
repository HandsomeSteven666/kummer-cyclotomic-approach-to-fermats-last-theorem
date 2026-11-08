"""Exact cyclotomic blocks, transition maps, and finite-precision trace artefacts."""
from pathlib import Path
from itertools import product
import hashlib
import json
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form
from stabilizer_subfield_checks import Cyclotomic

ROOT=Path(__file__).resolve().parent
blocks=[]
inclusion_checks=rescaling_checks=constant_transition_checks=0
for p in (3,5,7,11):
    C=Cyclotomic(p)
    z=C.reduce([0,1])
    pi=C.sub(z,C.one)
    dim=p-1
    def multiplication_matrix(x):
        cols=[]
        for j in range(dim):
            e=[0]*dim
            e[j]=1
            cols.append(C.mul(x,tuple(e)))
        return Matrix.hstack(*(Matrix(c) for c in cols))
    pi_power=C.power(pi,p-1)
    uvec=multiplication_matrix(pi_power).inv()*Matrix(C.scale(C.one,p))
    assert all(x.q==1 for x in uvec)
    u=tuple(int(x) for x in uvec)
    assert C.mul(pi_power,u)==C.scale(C.one,p)
    assert sum(u)%p==p-1
    for m in range(1,7):
        assert sum(C.power(u,m-1))%p==pow(-1,m-1,p)
        rescaling_checks+=1
    for i in range(1,p):
        ai=C.sub(C.power(z,i),C.one)
        inv_i=pow(i,-1,p)
        bi=C.zero
        for j in range(inv_i):
            bi=C.add(bi,C.power(z,i*j))
        assert C.mul(ai,bi)==pi
        snf=smith_normal_form(multiplication_matrix(ai),domain=ZZ)
        diagonal=[abs(int(snf[j,j])) for j in range(dim)]
        assert diagonal==[1]*(dim-1)+[p]
        for d in range(1,5):
            boundary=C.mul(C.power(pi,d-1),bi)
            assert C.mul(ai,boundary)==C.power(pi,d)
            inclusion_checks+=1
        blocks.append(dict(p=p,index=i,smith_diagonal=diagonal))
    for m in range(1,5):
        for j in range(dim):
            # A constant-block cocycle at precision m+1 has p^m times a basis vector.
            basis_cocycle=[0]*dim
            basis_cocycle[j]=p**m
            assert any(x%(p**(m+1)) for x in basis_cocycle)
            assert all(p*x%(p**(m+1))==0 for x in basis_cocycle)
            assert all(x%(p**m)==0 for x in basis_cocycle)
            constant_transition_checks+=1

finite=[]
for p,m in ((3,1),(3,2),(3,3),(5,1)):
    C=Cyclotomic(p)
    z=C.reduce([0,1])
    q=p**m
    dim=p-1
    vectors=list(product(range(q),repeat=dim))
    const_kernel=[v for v in vectors if all(p*x%q==0 for x in v)]
    assert len(const_kernel)==p**dim
    sizes=[]
    for i in range(1,p):
        ai=C.sub(C.power(z,i),C.one)
        image={tuple(x%q for x in C.mul(ai,v)) for v in vectors}
        index=len(vectors)//len(image)
        assert index==p
        sizes.append(index)
    h1_size=len(const_kernel)
    for size in sizes:
        h1_size*=size
    assert h1_size==p**(2*dim)
    finite.append(dict(p=p,precision=m,constant_trace_kernel_size=len(const_kernel),
                       nonconstant_block_indices=sizes,H1_dimension_over_Fp=2*dim,
                       true_integral_H1_dimension=dim))

names=['DEEPENING_MAPS_AND_FINITE_PRECISION_COHOMOLOGY.md','deepening_cohomology_checks.py',
       'WILD_CYCLOTOMIC_COHOMOLOGY_AUDIT.md','stabilizer_subfield_checks.py',
       'NORM_KERNEL_AND_SHALLOW_EXACT_SEQUENCE.md']
report=dict(scope='Fixed first wild cyclotomic layer; arbitrary written depth and precision formulas',
            smith_blocks=blocks,inclusion_boundary_checks=inclusion_checks,
            power_rescaling_checks=rescaling_checks,
            finite_constant_transition_basis_checks=constant_transition_checks,
            enumerated_finite_quotients=finite,
            iterated_power_maps_supply_new_W2_information=False,
            all_possible_deeper_arithmetic_methods_excluded=False,
            new_global_Fermat_constraint_obtained=False,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'deepening_cohomology_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(smith_blocks=len(blocks),inclusion_checks=inclusion_checks,
                      rescaling_checks=rescaling_checks,finite_quotients=len(finite),
                      new_global_Fermat_constraint=False)))
