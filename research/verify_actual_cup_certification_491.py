"""Actual cup nonvanishing via exact relations plus explicit Sharifi input."""
from pathlib import Path
from hashlib import sha256
import json
from flint import nmod_mat
from sympy import primitive_root
from verify_second_case_sparse_dilation_seed import circular_symbols

ROOT=Path(__file__).resolve().parent

def relations(r):
    p=491;odds=list(range(1,p-1,2));ix={i:j for j,i in enumerate(odds)};rows=[]
    for a in range(4,p,2):
        rows.append([((1+pow(a,p-i,p)-pow(2,p-i,p))
                      *(1-pow(2,(p-r+i)%(p-1),p))
                      *(1-pow(a-1,(p-r+i)%(p-1),p)))%p for i in odds])
    for i in odds:
        row=[0]*len(odds);row[ix[i]]+=1;row[ix[(r-i)%(p-1)]]+=1;rows.append(row)
    A=nmod_mat(rows,p);N,nullity=A.nullspace()
    assert nullity==1 and A.rank()==244
    v=[int(N[j,0]) for j in range(len(odds))]
    assert v[0]
    scale=pow(v[0],-1,p);v=[a*scale%p for a in v]
    assert A*nmod_mat([[a] for a in v],p)==nmod_mat([[0] for _ in rows],p)
    assert all((v[ix[i]]+v[ix[(r-i)%(p-1)]])%p==0 for i in odds)
    selected={str(i):v[ix[i]] for i in (1,155,199)}
    expected={336:{'1':1,'155':0,'199':206},338:{'1':1,'155':257,'199':112}}
    assert selected==expected[r]
    digest=sha256(json.dumps(rows,separators=(',',':')).encode()).hexdigest()
    return {'projection_r':r,'rows':len(rows),'columns':len(odds),'rank':244,
            'nullity':nullity,'odd_indices':odds,'normalized_null_vector':v,
            'selected_coordinates':selected,'relation_matrix_sha256':digest,
            'actual_scale_nonzero_requires_imported_theorem':True}

def unit_index_control():
    p=491;ell=983;xi=pow(int(primitive_root(ell)),2,ell)
    ks=list(range(2,p-1,2))
    half=[d for _,d in circular_symbols(p,ell,xi,tuple(p-1-k for k in ks))]
    logs={pow(xi,j,ell):j for j in range(p)}
    full=[]
    for k,hh in zip(ks,half):
        product=1
        for a in range(1,p):
            eta=pow(xi,(1-a)*pow(2,-1,p)%p,ell)*(1-pow(xi,a,ell))*pow(1-xi,-1,ell)%ell
            product=product*pow(eta,pow(a,-k,p),ell)%ell
        dd=logs[pow(product,2,ell)]
        assert dd==2*hh%p and dd!=0
        full.append(dd)
    return {'p':p,'ell':ell,'xi':xi,'even_character_indices':ks,
            'half_orbit_digits':half,'full_real_unit_digits':full,
            'nonzero_character_count':len(full),'real_unit_rank':244,
            'circular_unit_index_prime_to_p':True,
            'real_class_number_not_divisible_by_p_via_standard_index_formula':True}

def main():
    candidates=[relations(r) for r in (336,338)];units=unit_index_control()
    anchor=json.loads((ROOT/'three_anchor_cup_rigidity_checks.json').read_text(encoding='utf-8'))
    cert=anchor['actual_character_three_anchor_certificate']
    assert cert['determinant']==266 and len(cert['remaining_witnesses'])==242
    assert anchor['actual_character_and_class_data']['relative_class_certificate']['relative_class_number_p_valuation']==3
    source_list=['ACTUAL_CUP_CERTIFICATION_FOR_491.md','verify_actual_cup_certification_491.py',
                 'THREE_ANCHOR_CUP_RIGIDITY.md','three_anchor_cup_rigidity_checks.json',
                 'GENERAL_ROOT_IDEAL_CUP_CORRECTION.md',
                 'verify_second_case_sparse_dilation_seed.py','AUXILIARY_CHARACTER_COVERAGE.md']
    data={'unit_index_certificate':units,'exact_candidate_pairings':candidates,
          'imported_partial_theorem':{'author':'Romyar T. Sharifi',
              'title':'Iwasawa theory and the Eisenstein ideal',
              'arxiv':'math/0501236v4','version_date':'2007-03-17',
              'result':'Theorem 1.2; proof endpoint Corollary 5.9',
              'range':'odd primes p < 1000',
              'url':'https://arxiv.org/pdf/math/0501236',
              'theorem_independently_reproved_here':False,
              'original_Hecke_computation_rerun_here':False,'accessed':'2026-11-16'},
          'relation_source':{'url':'https://math.ucla.edu/~sharifi/pairing.pdf',
                             'section':5,'equation':21},
          'three_actual_cup_nonvanishing_certified_using_imported_partial_theorem':True,
          'absolute_class_group_coordinate_scales_computed':False,
          'three_anchor_second_case_descent_for_491_closed_with_listed_inputs':True,
          'new_exponent_coverage_claimed':False,'full_FLT_proved':False,
          'source_sha256':{s:sha256((ROOT/s).read_bytes()).hexdigest() for s in source_list}}
    (ROOT/'actual_cup_certification_491_checks.json').write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'p':491,'unit_characters_certified':244,
                      'relation_ranks':[r['rank'] for r in candidates],
                      'normalized_nonzero_candidate_entries':[206,112,257],
                      'Sharifi_partial_surjectivity_theorem_imported':True,
                      'second_case_491_three_anchor_descent_closed':True,'full_FLT_proved':False}))

if __name__=='__main__':main()
