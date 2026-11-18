"""Preserved involution removes some genuine formal resonance blocks."""
from pathlib import Path
from hashlib import sha256
import json
from flint import nmod_mat
import sympy as sp
from verify_fourier_cup_resonance import matrices

ROOT=Path(__file__).resolve().parent

def filtered(p,J,alpha):
    r=len(J);minus=[b for b,k in enumerate(J)if k%4==2]
    P=[[int(b==k)for b in range(r)]for k in minus]
    rows=[]
    for u in range(0,p-1,4):
        Q,m,ls=matrices(p,J,alpha,u)
        rank=int(nmod_mat(Q,p).rank());aug=int(nmod_mat(Q+P,p).rank())
        rows.append({'u':u,'rank':rank,'augmented_rank':aug,'passes':rank==aug})
    return {'anti_involution_coordinates':minus,'blocks':rows,
            'passes_all':all(row['passes']for row in rows)}

def actual_controls():
    data=json.loads((ROOT/'finite_anchor_cup_reconstruction_checks.json').read_text(encoding='utf-8'))
    records=[]
    for case in data['cases']:
        p=case['p']
        if p%4!=1:continue
        J=case['irregular_indices'];alpha=case['finite_anchor_certificate']['normalized_actual_trilinear_matrix']
        result=filtered(p,J,alpha);assert result['passes_all']
        records.append({'p':p,'weights':J,**result})
    assert [r['p']for r in records]==[157,353,617,673,809,929]
    return records

def formal_controls():
    records=[];count=0
    for p in (13,17,29,37,41,53,61,73,89,97):
        h=p-1;c=h//2;J=[c-2,c,c+2];aa,bb=2,5
        alpha=[[0,aa,bb],[-aa%p,0,0],[-bb%p,0,0]]
        ratio=-2*aa*pow(bb,-1,p)%p
        result=filtered(p,J,alpha)
        assert result['passes_all']==(p%8==1)
        action=pow(int(sp.primitive_root(p)),h//4,p)
        assert action*action%p==p-1
        def value(i):return [0,i*i%p,ratio*pow(i,4,p)%p]
        e1=value(1);ea=value(action);compatible=True
        for i in range(1,p):
            lhs=[(v-w)%p for v,w in zip(value(action*i%p),ea)]
            rhs=[pow(action,k,p)*(v-w)%p for k,v,w in zip(J,value(i),e1)]
            if lhs!=rhs:compatible=False
            count+=1
        assert compatible==(p%8==5)
        # Full mode nullities are constants plus precisely one resonance.
        extra=[]
        for u in range(0,h,2):
            Q,m,ls=matrices(p,J,alpha,u)
            excess=3-int(nmod_mat(Q,p).rank())-int((-u)%h in J)
            if excess:extra.append([u,excess])
        assert extra==[[c+2,1]]
        records.append({'p':p,'formal_weights':J,'resonance_mode':c+2,
                        'resonance_vector':[0,1,ratio],
                        'relative_Galois_compatibility':compatible,
                        'actual_arithmetic_realization_claimed':False,**result})
    return records,count

def main():
    s=sp.symbols('s',nonzero=True)
    assert sp.simplify(s+1/s+2-(1/s+s+2))==0
    x,y,z=sp.symbols('x y z');fx,fy,fz=sp.symbols('fx fy fz')
    cycle=(x+y)*(fx-fy)+(y+z)*(fy-fz)-(x+z)*(fx-fz)
    assert sp.expand(cycle-((y-z)*fx+(z-x)*fy+(x-y)*fz))==0
    actual=actual_controls();formal,count=formal_controls()
    sources=['INVOLUTION_FILTERED_CUP_DESCENT.md','verify_involution_filtered_cup_descent.py',
             'FOURIER_BLOCKS_AND_CONNECTED_CUP_RESONANCE.md','fourier_cup_resonance_checks.json',
             'finite_anchor_cup_reconstruction_checks.json','verify_fourier_cup_resonance.py',
             'SECOND_CASE_INVOLUTION_DESCENT.md','SECOND_CASE_CONJUGATE_PRIME_DESCENT.md']
    report={'actual_filtered_controls':actual,'formal_resonance_controls':formal,
            'relative_Galois_evaluation_points':count,
            'filtered_general_descent_criterion_proved_in_manuscript':True,
            'full_formal_resonance_kernel_classification_proved_in_manuscript':True,
            'coordinate_involution_preserved_in_descent':True,
            'full_Galois_symmetry_claimed_preserved':False,
            'formal_spectra_claimed_actual':False,
            'universal_cup_arithmetic_inputs_proved':False,
            'new_exponent_coverage_claimed':False,'full_FLT_proved':False,
            'source_sha256':{s:sha256((ROOT/s).read_bytes()).hexdigest()for s in sources}}
    (ROOT/'involution_filtered_cup_descent_checks.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'actual_primes':len(actual),'actual_filtered_blocks':sum(len(r['blocks'])for r in actual),
                      'formal_models':len(formal),'relative_Galois_points':count,
                      'formal_mod_8_split_certified':True,'full_FLT_proved':False}))

if __name__=='__main__':main()
