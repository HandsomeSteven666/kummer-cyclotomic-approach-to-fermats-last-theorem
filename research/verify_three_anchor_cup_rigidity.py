"""Three-anchor rigidity; actual cup-product scalars remain unknown."""
from pathlib import Path
from hashlib import sha256
from itertools import combinations
import json
from flint import nmod_mat
from sympy import primitive_root
from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_sparse_dilation_seed import circular_symbols
from verify_short_odd_state_localization import class_certificate

ROOT=Path(__file__).resolve().parent

def anchor_certificate(p,J):
    H=list(range(1,(p+1)//2))
    weights=[(2-J[1]-J[2])%(p-1),(2-J[0]-J[2])%(p-1),(2-J[0]-J[1])%(p-1)]
    def d(i,j):return [s*(pow((j-i)%p,l,p)-pow((j+i)%p,l,p))%p
                       for s,l in zip((1,-1,1),weights)]
    def cross(u,v):return [(u[(i+1)%3]*v[(i+2)%3]-u[(i+2)%3]*v[(i+1)%3])%p for i in range(3)]
    base={i:d(1,i) for i in H[1:]}
    assert all(any(v) for v in base.values())
    a,b=2,3
    determinant=int(nmod_mat([d(1,a),d(1,b),d(a,b)],p).det())
    assert determinant
    witnesses=[]
    for i in H:
        if i in (1,a,b):continue
        first=cross(base[i],d(a,i));second=cross(base[i],d(b,i))
        assert any(first) or any(second)
        witnesses.append({'i':i,'base_direction':base[i],
                          'cross_with_anchor_2':first,'cross_with_anchor_3':second})
    # Every nonzero triple is removed by the SAME fixed diagonal rescaling.
    for alpha in ((1,1,1),(2,3,5),(p-1,7,11)):
        if any(v%p==0 for v in alpha):continue
        a12,a13,a23=alpha
        for i,j in ((1,2),(1,3),(2,3),(2,H[-1])):
            fs=d(i,j);F23,F13,F12=fs[0],-fs[1]%p,fs[2]
            M=nmod_mat([[0,a12*F12,a13*F13],[-a12*F12,0,a23*F23],[-a13*F13,-a23*F23,0]],p)
            actual=nmod_mat([[a23*fs[0]],[a13*fs[1]],[a12*fs[2]]],p)
            assert M*actual==nmod_mat([[0],[0],[0]],p)
    return {'p':p,'weights':list(J),'unit_weights_23_13_12':weights,
            'anchors':[1,a,b],'determinant':determinant,
            'nonzero_base_directions':len(base),'remaining_witnesses':witnesses}

def main():
    p=491;J=list(bernoulli_indices(p));assert J==[292,336,338]
    cls=class_certificate(p,set(J));assert cls['relative_class_number_p_valuation']==3
    assert all((a+b)%(p-1) not in J for a in J for b in J)
    ell=983;xi=pow(int(primitive_root(ell)),2,ell)
    symbols=[digit for _,digit in circular_symbols(p,ell,xi,tuple(p-1-k for k in J))]
    assert symbols==[254,121,269]
    actual=anchor_certificate(p,J);assert actual['determinant']==266
    models=[anchor_certificate(pp,JJ) for pp,JJ in ((17,[2,4,6]),(37,[2,4,6]),(67,[2,4,6]))]
    # If only alpha_12 survives, any third-coordinate variation is invisible.
    for i in range(1,9):
        for j in range(i+1,9):
            M=nmod_mat([[0,1,0],[-1,0,0],[0,0,0]],17)
            diff=nmod_mat([[0],[0],[(i*i-j*j)%17]],17)
            assert M*diff==nmod_mat([[0],[0],[0]],17)
    sources=['THREE_ANCHOR_CUP_RIGIDITY.md','verify_three_anchor_cup_rigidity.py',
             'GENERAL_ROOT_IDEAL_CUP_CORRECTION.md','CUP_CHARACTER_MATRIX_AND_TWO_DIRECTION_CRITERION.md',
             'AUXILIARY_CHARACTER_COVERAGE.md','verify_short_odd_state_localization.py',
             'verify_second_case_sparse_dilation_seed.py']
    report={'actual_character_and_class_data':{'p':p,'irregular_indices':J,
                'relative_class_certificate':cls,'ell':ell,'xi':xi,'primary_unit_symbols':symbols},
            'actual_character_three_anchor_certificate':actual,
            'synthetic_character_controls':models,
            'three_anchor_lemma_and_conditional_descent_proved_in_manuscript':True,
            'actual_three_cup_scalars_computed':False,
            'actual_three_cup_scalars_nonzero_proved_by_this_verifier':False,
            'global_primary_unit_torsion_blindness_claimed':False,
            'new_exponent_coverage_claimed':False,'full_FLT_proved':False,
            'source_sha256':{s:sha256((ROOT/s).read_bytes()).hexdigest() for s in sources}}
    (ROOT/'three_anchor_cup_rigidity_checks.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'actual_p':p,'actual_irregular_indices':J,'anchor_determinant':266,
                      'nonzero_base_directions':actual['nonzero_base_directions'],
                      'propagation_witnesses':len(actual['remaining_witnesses']),
                      'actual_cup_nonvanishing_proved':False,'full_FLT_proved':False}))

if __name__=='__main__':main()
