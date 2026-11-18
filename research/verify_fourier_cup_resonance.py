"""Exact Fourier blocks and an infinite formal connected-graph obstruction."""
from pathlib import Path
from hashlib import sha256
from math import comb
import json
from flint import nmod_mat
from verify_finite_anchor_cup_reconstruction import full_rank_witness

ROOT=Path(__file__).resolve().parent

def matrices(p,J,alpha,u):
    h=p-1;r=len(J);m=[(k+u)%h for k in J]
    ls=[[(2-a-b)%h for b in J]for a in J]
    Cs={l:[(-2*comb(l,j))%p if j%2 and j<l else 0 for j in range(h)]
        for l in {ls[a][b]for a in range(r)for b in range(r)if a!=b}}
    rows=[]
    for a in range(r):
        for j in range(1,h,2):
            rows.append([alpha[a][b]*(Cs[ls[a][b]][j]-Cs[ls[a][b]][(j-m[b])%h])%p
                         if a!=b and ls[a][b] else 0 for b in range(r)])
    return rows,m,ls

def actual_blocks():
    old=json.loads((ROOT/'finite_anchor_cup_reconstruction_checks.json').read_text(encoding='utf-8'))
    records=[];count=0
    for case in old['cases']:
        p=case['p'];J=case['irregular_indices'];r=len(J)
        alpha=case['finite_anchor_certificate']['normalized_actual_trilinear_matrix'];blocks=[]
        nullity=0
        for u in range(0,p-1,2):
            rows,m,ls=matrices(p,J,alpha,u)
            zero=[b for b,mm in enumerate(m)if mm==0]
            assert len(zero)<=1
            keep=[b for b in range(r)if b not in zero]
            witness=full_rank_witness([[row[b]for b in keep]for row in rows],len(keep),p)
            assert witness is not None
            rank=int(nmod_mat(rows,p).rank());assert rank==r-len(zero)
            nullity+=r-rank;count+=1
            blocks.append({'u':u,'monomial_exponents':m,'constant_columns':zero,
                           'rank':rank,'retained_columns':keep,'full_rank_minor':witness})
        assert nullity==r
        records.append({'p':p,'weights':J,'total_kernel_dimension':nullity,
                        'nonconstant_kernel_dimension':0,'blocks':blocks})
    return {'cases':len(records),'blocks':count,'records':records}

def formal_controls():
    records=[];points=0;mode_checks=0
    for p in (13,17,29,37,41,53,61,73,89,97):
        h=p-1;c=h//2;J=[c-2,c,c+2];a,b=2,5
        alpha=[[0,a,b],[-a%p,0,0],[-b%p,0,0]]
        ratio=-2*a*pow(b,-1,p)%p
        u=(-J[0])%h;rows,m,ls=matrices(p,J,alpha,u)
        v=nmod_mat([[0],[1],[ratio]],p)
        assert m==[0,2,4] and nmod_mat(rows,p)*v==nmod_mat([[0]for _ in rows],p)
        assert nmod_mat(rows,p).rank()<2
        H=list(range(1,(p+1)//2));values=[(0,i*i%p,ratio*pow(i,4,p)%p)for i in H]
        assert len(set(values))==len(H)
        for ia,i in enumerate(H):
            for jb,j in enumerate(H):
                if jb<=ia:continue
                diff=[(values[ia][b]-values[jb][b])%p for b in range(3)]
                for aa in range(3):
                    value=sum(alpha[aa][bb]*(pow((j-i)%p,ls[aa][bb],p)-pow((j+i)%p,ls[aa][bb],p))*diff[bb]
                              for bb in range(3)if aa!=bb and ls[aa][bb])%p
                    assert value==0
                points+=1
        # Independently compare coefficient/evaluation ranks in every mode.
        for mode in range(0,h,2):
            coeff,ms,ls=matrices(p,J,alpha,mode)
            evaluations=[]
            for aa in range(3):
                for t in range(1,p):
                    evaluations.append([alpha[aa][bb]*(pow((t-1)%p,ls[aa][bb],p)-pow((t+1)%p,ls[aa][bb],p))*(1-pow(t,ms[bb],p))%p
                                        if aa!=bb and ls[aa][bb] else 0 for bb in range(3)])
            assert nmod_mat(coeff,p).rank()==nmod_mat(evaluations,p).rank()
            mode_checks+=1
        records.append({'p':p,'formal_weights':J,'resonant_mode':u,
                        'mode_vector':[0,1,ratio],'rank_in_resonant_mode':int(nmod_mat(rows,p).rank()),
                        'connected_effective_graph_edges':[[0,1],[0,2]],
                        'pairwise_distinct_state_values':True,
                        'actual_irregular_spectrum_or_Fermat_state_claimed':False})
    return {'models':len(records),'factor_pair_points':points,
            'independent_coefficient_evaluation_modes':mode_checks,'records':records}

def main():
    actual=actual_blocks();formal=formal_controls()
    sources=['FOURIER_BLOCKS_AND_CONNECTED_CUP_RESONANCE.md','verify_fourier_cup_resonance.py',
             'FINITE_ANCHOR_CUP_RECONSTRUCTION.md','finite_anchor_cup_reconstruction_checks.json',
             'verify_finite_anchor_cup_reconstruction.py','GENERAL_ROOT_IDEAL_CUP_CORRECTION.md']
    report={'actual_arithmetic_block_checks':actual,'formal_resonance_controls':formal,
            'exact_block_decomposition_proved_in_manuscript':True,
            'infinite_formal_connected_graph_resonance_proved_in_manuscript':True,
            'connected_graph_alone_claimed_sufficient':False,
            'resonance_claimed_realized_by_actual_class_groups':False,
            'uniform_actual_block_rank_theorem_proved':False,
            'new_exponent_coverage_claimed':False,'full_FLT_proved':False,
            'source_sha256':{s:sha256((ROOT/s).read_bytes()).hexdigest()for s in sources}}
    (ROOT/'fourier_cup_resonance_checks.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'actual_cases':actual['cases'],'actual_character_blocks':actual['blocks'],
                      'formal_resonance_models':formal['models'],
                      'formal_factor_pair_points':formal['factor_pair_points'],
                      'independent_evaluation_modes':formal['independent_coefficient_evaluation_modes'],
                      'full_FLT_proved':False}))

if __name__=='__main__':main()
