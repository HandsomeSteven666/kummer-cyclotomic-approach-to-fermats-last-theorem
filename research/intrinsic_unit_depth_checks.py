from pathlib import Path
from math import comb
import json,hashlib

ROOT=Path(__file__).resolve().parent
cases=[]
for p in (37,103,157):
    data=json.loads((ROOT/f'generic_unit_log_{p}.json').read_text())
    h=(p-1)//2;r=h-1;mod=p*p
    M=data['full_log_matrix']
    trace=[h]+[p*(comb(2*i,i)//2) for i in range(1,h)]
    assert trace[1]==p
    assert all(sum(trace[i]*M[i][j] for i in range(h))%mod==0 for j in range(r))
    # Explicit unimodular row operation eliminates the constant row.
    top=[(M[0][j]+sum(trace[i]*pow(h,-1,mod)*M[i][j] for i in range(1,h)))%mod
         for j in range(r)]
    assert top==[0]*r
    A=M[1:]
    # Recover a square scaled inverse from the verified rectangular one.
    W=data['saturation']['scaled_left_inverse']
    V=[[(W[i][j]-W[i][0]*trace[j]*pow(h,-1,mod))%mod for j in range(1,h)]
       for i in range(r)]
    assert all(sum(V[i][k]*A[k][j] for k in range(r))%mod==p*int(i==j)
               for i in range(r) for j in range(r))
    rank=data['saturation']['rank_mod_p']
    assert rank<r
    cases.append(dict(p=p,unit_rank=r,trace_row_mod_p2=[x%mod for x in trace],
                      row_elimination_verified=True,square_scaled_inverse=V,
                      max_depth=1,total_depth=r-rank,
                      unit_index_global_hypothesis='proved separately' if p in (37,103) else 'not yet supplied here'))
models=[]
for p,N in [(5,1),(5,2),(5,4)]:
    c=N;n=N+2
    # A one-dimensional Smith direction verifies the exact least constant.
    assert all((p**N*f)%(p**(n+c))!=0 or f%(p**n)==0 for f in range(p**n))
    smaller=N-1;f=p**(n+smaller-N)
    assert (p**N*f)%(p**(n+smaller))==0 and f%(p**n)!=0
    models.append(dict(p=p,depth=N,least_c=c,smaller_c_counterexample_exponent=f,
                       scope='Synthetic Smith coordinate, not an actual number field'))
sources=[dict(url='https://arxiv.org/html/1701.06857v2',version_date='2017-04-03',
              read_scope='Definition 2.1, Theorem 2.1 and adjacent proof excerpts; not entire article'),
         dict(url='https://arxiv.org/html/1904.09850v6',version_date='2026-07-31',
              read_scope='Opening erratum, local Theorem 1.4 statement and adjacent discussion; not entire 31 pages')]
names=['INTRINSIC_UNIT_DEPTH_AND_SOURCE_AUDIT.md','intrinsic_unit_depth_checks.py',
       'generic_unit_log_37.json','generic_unit_log_103.json','generic_unit_log_157.json',
       'MIXED_DEPTH_RESIDUE_CRITERION.md','LOCAL_POWER_FILTRATION.md']
report=dict(scope='Exact trace row operations and finite Smith examples; no universal depth bound',
            cases=cases,synthetic=models,sources=sources,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'intrinsic_unit_depth_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(primes=[x['p'] for x in cases],canonical_square_reductions=len(cases),
                     total_depths=[x['total_depth'] for x in cases],
                     max_depths=[x['max_depth'] for x in cases],universal_bound_proved=False)))
