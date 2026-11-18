"""Finite anchors from projectively reconstructed ACTUAL cup products.

Sharifi's p<1000 partial surjectivity theorem is explicitly imported.
The verifier does not reprove that theorem or any complete FLT proof.
"""
from pathlib import Path
from hashlib import sha256
from itertools import combinations
import json
from flint import nmod_mat
import sympy as sp
from verify_second_case_sparse_dilation_seed import circular_symbols
from verify_short_odd_state_localization import class_certificate

ROOT=Path(__file__).resolve().parent

def candidate(p,r):
    odds=list(range(1,p-1,2));ix={i:j for j,i in enumerate(odds)};rows=[]
    for a in range(4,p,2):
        rows.append([((1+pow(a,p-i,p)-pow(2,p-i,p))
                      *(1-pow(2,(p-r+i)%(p-1),p))
                      *(1-pow(a-1,(p-r+i)%(p-1),p)))%p for i in odds])
    for i in odds:
        row=[0]*len(odds);row[ix[i]]+=1;row[ix[(r-i)%(p-1)]]+=1;rows.append(row)
    M=nmod_mat(rows,p);N,dim=M.nullspace();assert dim==1
    v=[int(N[i,0]) for i in range(len(odds))]
    assert v[0];iv=pow(v[0],-1,p);v=[a*iv%p for a in v]
    assert M*nmod_mat([[a] for a in v],p)==nmod_mat([[0] for _ in rows],p)
    return {'r':r,'rank':len(odds)-1,'normalized_vector':v,
            'matrix_sha256':sha256(json.dumps(rows,separators=(',',':')).encode()).hexdigest()}

def unit_certificate(p):
    ks=list(range(2,p-1,2))
    for a in range(2,1000,2):
        ell=a*p+1
        if not sp.isprime(ell):continue
        xi=pow(int(sp.primitive_root(ell)),a,ell)
        half=[v for _,v in circular_symbols(p,ell,xi,tuple(p-1-k for k in ks))]
        if not all(half):continue
        logs={pow(xi,j,ell):j for j in range(p)};full=[]
        for k,hh in zip(ks,half):
            value=1
            for b in range(1,p):
                eta=pow(xi,(1-b)*pow(2,-1,p)%p,ell)*(1-pow(xi,b,ell))*pow(1-xi,-1,ell)%ell
                value=value*pow(eta,pow(b,-k,p),ell)%ell
            digit=logs[pow(value,a,ell)]
            assert digit==2*hh%p and digit
            full.append(digit)
        return {'ell':ell,'xi':xi,'even_indices':ks,'full_unit_digits':full,
                'half_orbit_digits':half,'rank':len(ks)}
    raise AssertionError('unit certificate not found')

def full_rank_witness(rows,cols,p):
    if not rows:return None
    M=nmod_mat(rows,p)
    T,rank=M.transpose().rref()
    if rank!=cols:return None
    selected=[next(j for j in range(T.ncols()) if T[i,j]) for i in range(cols)]
    determinant=int(nmod_mat([rows[j] for j in selected],p).det())
    assert determinant
    return {'selected_rows':selected,'minor_determinant':determinant,'rank':cols}

def reconstruct_and_anchor(p,J,records):
    r=len(J);ix={i:j for j,i in enumerate(range(1,p-1,2))}
    vectors={row['r']:row['normalized_vector'] for row in records}
    V=[[0 if a==b else vectors[J[b]][ix[p-J[a]]] for b in range(r)] for a in range(r)]
    weights=[[(2-a-b)%(p-1) for b in J] for a in J]
    relations=[]
    for a,b in combinations(range(r),2):
        assert weights[a][b] and bool(V[a][b])==bool(V[b][a])
        row=[0]*r;row[a]=V[b][a];row[b]=V[a][b];relations.append(row)
    N,dim=nmod_mat(relations,p).nullspace();assert dim==1
    beta=[int(N[i,0]) for i in range(r)];assert all(beta)
    scale=pow(beta[0],-1,p);beta=[a*scale%p for a in beta]
    alpha=[[beta[b]*V[a][b]%p for b in range(r)] for a in range(r)]
    assert all((alpha[a][b]+alpha[b][a])%p==0 for a in range(r) for b in range(r))
    assert all(alpha[a][b] for a,b in combinations(range(r),2))
    def M(i,j):
        return [[alpha[a][b]*(pow((j-i)%p,weights[a][b],p)-pow((j+i)%p,weights[a][b],p))%p
                 if a!=b else 0 for b in range(r)] for a in range(r)]
    H=list(range(1,(p+1)//2))
    for size in range(2,5):
        for others in combinations(range(2,min(9,H[-1]+1)),size-1):
            A=[1]+list(others);pos={a:i for i,a in enumerate(A[1:])};rows=[]
            for i,j in combinations(A,2):
                mat=M(i,j)
                for aa in range(r):
                    row=[0]*(r*(size-1))
                    for b in range(r):
                        if i!=1:row[pos[i]*r+b]=mat[aa][b]
                        if j!=1:row[pos[j]*r+b]=-mat[aa][b]%p
                    rows.append(row)
            inner=full_rank_witness(rows,r*(size-1),p)
            if inner is None:continue
            external=[]
            for i in H:
                if i in A:continue
                stack=[row for a in A for row in M(a,i)]
                witness=full_rank_witness(stack,r,p)
                if witness is None:break
                external.append({'i':i,**witness})
            if len(external)!=len(H)-size:continue
            return {'cross_candidate_matrix':V,'projective_scale_vector':beta,
                    'normalized_actual_trilinear_matrix':alpha,'anchors':A,
                    'anchor_block_witness':inner,'external_witnesses':external,
                    'absolute_Artin_coordinate_scale_not_computed':True}
    raise AssertionError(('no small-anchor certificate',p))

def main():
    B={k:int(sp.bernoulli(k).p) for k in range(2,998,2)}
    cases=[]
    for pp in sp.primerange(5,1000):
        p=int(pp);J=[k for k in range(2,p-1,2) if B[k]%p==0]
        if len(J)<2:continue
        assert all((a+b)%(p-1) not in J for a in J for b in J)
        cls=class_certificate(p,set(J));assert cls['relative_class_number_p_valuation']==len(J)
        units=unit_certificate(p)
        records=[candidate(p,r) for r in J]
        cert=reconstruct_and_anchor(p,J,records)
        cases.append({'p':p,'irregular_indices':J,'relative_class_certificate':cls,
                      'unit_index_certificate':units,'candidate_pairings':records,
                      'finite_anchor_certificate':cert})
        print(json.dumps({'p':p,'dimension':len(J),'anchors':cert['anchors'],
                          'external_witnesses':len(cert['external_witnesses'])}),flush=True)
    assert len(cases)==14
    sources=['FINITE_ANCHOR_CUP_RECONSTRUCTION.md','verify_finite_anchor_cup_reconstruction.py',
             'ACTUAL_CUP_CERTIFICATION_FOR_491.md','actual_cup_certification_491_checks.json',
             'THREE_ANCHOR_CUP_RIGIDITY.md','GENERAL_ROOT_IDEAL_CUP_CORRECTION.md',
             'verify_short_odd_state_localization.py','verify_second_case_sparse_dilation_seed.py']
    data={'range':{'p_less_than':1000,'index_of_irregularity_at_least':2},'cases':cases,
          'finite_anchor_theorem_proved_in_manuscript':True,
          'actual_pairings_reconstructed_up_to_irrelevant_common_scale':True,
          'Sharifi_partial_surjectivity_theorem_imported':True,
          'Sharifi_theorem_reproved_here':False,
          'complete_range_second_case_branch_closed_with_listed_inputs':True,
          'single_irregular_direction_claimed_detectable_by_this_cup_method':False,
          'all_prime_generalization_proved':False,'new_exponent_coverage_claimed':False,
          'full_FLT_proved':False,
          'source_sha256':{s:sha256((ROOT/s).read_bytes()).hexdigest() for s in sources}}
    (ROOT/'finite_anchor_cup_reconstruction_checks.json').write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'actual_primes':len(cases),'full_FLT_proved':False}))

if __name__=='__main__':main()
