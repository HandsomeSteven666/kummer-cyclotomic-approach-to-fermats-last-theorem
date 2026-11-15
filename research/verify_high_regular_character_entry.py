"""High regular-character entry and a finite test of simultaneous conditions.

The general theorems are proved in the manuscript; finite data are controls.
No universal auxiliary-prime existence or full FLT proof is asserted.
"""

from hashlib import sha256
import json
from math import comb,isqrt
from pathlib import Path
from random import Random

from flint import nmod_mat
import sympy as sp
from sympy import primerange,isprime

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_sparse_dilation_seed import circular_symbols


ROOT = Path(__file__).resolve().parent


def polynomial_degree_controls():
    rng = Random(2026111459)
    checks = dense = 0
    examples = []
    for p in primerange(11,102):
        candidates = list(range(4,p-3,2))
        for mode in range(24):
            E = set(candidates if mode == 0 else
                    rng.sample(candidates,rng.randrange(len(candidates)+1)))
            if not E:continue
            M = max(E)
            S = sorted(E | {p-k for k in E})
            # P(-X-1)-P(-1)+e*X has the same allowed positive spectrum.
            rows = [[((-1)**d*comb(d,j) if d >= j else 0) % p for d in S]
                    +[int(j == 1)] for j in range(1,p) if j not in S]
            rank = nmod_mat(rows,p).rank()
            for i,d in enumerate(S):
                if d > M+1:
                    coordinate = [int(j == i) for j in range(len(S)+1)]
                    assert nmod_mat(rows+[coordinate],p).rank() == rank
                    checks += 1
            if len(E)>10:
                dense += 1
                if len(examples)<4:examples.append({'p':p,'E':sorted(E),'M':M})
    return {'high_coefficient_kernel_eliminations':checks,
            'models_with_more_than_ten_allowed_even_weights':dense,
            'dense_synthetic_examples_not_asserted_actual_Bernoulli_spectra':examples}


def finite_function_identities(p,ell):
    assert isprime(ell) and (ell-1) % p == 0 and (ell-1) % 3 == 0
    e = (ell-1)//p
    xi = next(pow(a,e,ell) for a in range(2,ell) if pow(a,e,ell) != 1)
    rho = next(v for v in range(2,ell) if pow(v,3,ell) == 1)
    logs = {pow(xi,j,ell):j for j in range(p)}
    def chi(a):
        assert a % ell
        return logs[pow(a % ell,e,ell)]
    def F(v):
        return [(chi(1+v*pow(xi,i,ell))-chi(1+v)) % p for i in range(p)]
    one,H,Hinv = F(1),F(rho),F(pow(rho,-1,ell))
    eta = {}
    for i in range(1,p):
        value = pow(xi,(1-i)*pow(2,-1,p) % p,ell)*(1-pow(xi,i,ell))*pow(1-xi,-1,ell) % ell
        eta[i] = chi(value)
    def coefficients(values):
        return [values[0]]+[-sum((values[i]-values[0])*pow(i,-j,p)
                                for i in range(1,p)) % p for j in range(1,p)]
    c1,cH = coefficients(one),coefficients(H)
    V = [0]*p
    for k in range(2,p-1,2):
        V[k] = -sum(eta[i]*pow(i,-k,p) for i in range(1,p)) % p
        assert c1[k] == (pow(2,k,p)-1)*V[k] % p
        assert 2*cH[k] % p == (pow(3,k,p)-1)*(pow(2,k,p)-1)*V[k] % p
    for i in range(p):
        assert (one[i]-one[-i % p]-e*i) % p == 0
        assert (Hinv[i]-H[-i % p]-e*i) % p == 0
        assert (H[i]+Hinv[i]-one[3*i % p]+one[i]) % p == 0
    d = p-3
    assert (pow(2,d,p)-1) % p == -3*pow(4,-1,p) % p
    assert (pow(3,d,p)-1) % p == -8*pow(9,-1,p) % p
    assert cH[d] == V[d]*pow(3,-1,p) % p
    return {'p':p,'ell':ell,'e':e,'xi':xi,'rho':rho,
            'all_finite_function_relations_checked':True,
            'V_top':V[d],'F_1_top':c1[d],'H_top':cH[d],
            'even_character_coefficients_checked':(p-3)//2}


def reduced_resultant_controls():
    X = sp.symbols('X')
    records = []
    for e in (2,4,6,8,10,12,18,24):
        denominator = X+1
        if e % 6 == 0:denominator *= X**2-X+1
        A,remainder = sp.div(X**e-1,denominator,X)
        assert remainder == 0
        W = int(sp.resultant(A,A.subs(X,1-X),X))
        assert W
        records.append({'e':e,'degree':int(sp.degree(A,X)),
                        'resultant':W,'prime_factors':{int(k):v for k,v in sp.factorint(abs(W)).items()}})
    return records


def hasse_weil_bound_controls():
    p = sp.symbols('p',positive=True)
    a = (p-1)*(p-2)
    count = sp.expand((a+8)**2+1-a*(a+8))
    difference = sp.expand(count-(4*p*p+3*p))
    assert difference == 4*p*p-27*p+81
    assert sp.discriminant(difference,p) < 0
    return {'threshold':'ell >= ((p-1)*(p-2)+8)^2',
            'exceptional_source_points_upper_bound':'4*p^2+3*p',
            'strict_excess_at_threshold':'4*p^2-27*p+81',
            'quadratic_strict_excess_positive_for_all_real_p':True}


def progress_prime_sieve(p,bound):
    # Independent arithmetic-progression sieve; index t corresponds ell=2*p*t+1.
    tmax = (bound-2)//(2*p)
    flags = bytearray(b'\x01')*(tmax+1)
    flags[0] = 0
    limit = isqrt(bound-1)
    small = bytearray(b'\x01')*(limit+1)
    small[:2] = b'\x00\x00'
    for q in range(2,isqrt(limit)+1):
        if small[q]:
            small[q*q:limit+1:q] = b'\x00'*(((limit-q*q)//q)+1)
    for q in range(2,limit+1):
        if not small[q] or (2*p) % q == 0:continue
        residue = -pow(2*p,-1,q) % q
        lower = max(1,(q*q-1+2*p-1)//(2*p))
        start = residue+max(0,(lower-residue+q-1)//q)*q
        for t in range(start,tmax+1,q):flags[t] = 0
    primes = []
    for t in range(1,tmax+1):
        ell = 2*p*t+1
        assert bool(flags[t]) == bool(isprime(ell)),ell
        if flags[t]:primes.append(ell)
    return primes,tmax


def zero_symbol(p,ell,xi,k):
    # Compare sine and raw-product character formulas at every evaluated prime.
    e = (ell-1)//p
    half = pow(2,-1,p)
    weights = [pow(i,-k,p) for i in range(1,(p+1)//2)]
    assert sum(weights) % p == 0
    raw,sine,index_sum = 1,1,0
    for i,w in enumerate(weights,1):
        z = pow(xi,i,ell)
        raw = raw*pow((1-z) % ell,w,ell) % ell
        base = (pow(xi,i*half % p,ell)-pow(xi,-i*half % p,ell)) % ell
        sine = sine*pow(base,w,ell) % ell
        index_sum = (index_sum+i*w) % p
    a = pow(raw,e,ell)*pow(xi,-e*index_sum*half % p,ell) % ell
    b = pow(sine,e,ell)
    assert a == b
    return a == 1,a


def complete_two_gap_wendt_audit_59():
    p = 59
    assert bernoulli_indices(p) == [44]
    bound = ((p-1)*(p-2)+8)**2
    assert bound == 10982596
    primes,candidates = progress_prime_sieve(p,bound)
    stages = {48:0,54:0,56:0}
    survivors = []
    evaluations = 0
    for ell in primes:
        e = (ell-1)//p
        xi = next(pow(a,e,ell) for a in range(2,ell) if pow(a,e,ell) != 1)
        alive = True
        for k in (48,54,56):
            zero,symbol = zero_symbol(p,ell,xi,k)
            evaluations += 1
            if not zero:
                alive = False
                break
            stages[k] += 1
        if alive:survivors.append({'ell':ell,'xi':xi})
    # These three zeros are necessary for every detecting two-gap pattern for 59.
    # S=50,L<=44 has zero set containing 48,54,56;
    # S=52,L<=46 has the same three common zero weights.
    patterns = []
    for S in range(2,p-1,2):
        if (p-3-S)//2 < 2:continue
        for L in range(44,S,2):
            if (S-L)//2-1 < 2:continue
            zeros = list(range(L+2,S,2))+list(range(S+2,p-1,2))
            assert {48,54,56} <= set(zeros)
            patterns.append({'L':L,'S':S,'zero_weights':zeros})
    assert {(row['L'],row['S']) for row in patterns} == {(44,50),(44,52),(46,52)}
    assert 44+4*2+9 > p  # Larger allowed dimensions have no two-gap window.
    admitted = []
    for candidate in survivors:
        ell,xi = candidate['ell'],candidate['xi']
        ks = [44,46,48,50,52,54,56]
        pairs = circular_symbols(p,ell,xi,[-k for k in ks])
        digits = {k:digit for k,(symbol,digit) in zip(ks,pairs)}
        for k in ks:
            is_zero,symbol = zero_symbol(p,ell,xi,k)
            assert is_zero == (digits[k] == 0)
            assert symbol == pairs[ks.index(k)][0]
        candidate['actual_D_by_weight'] = digits
        candidate['failed_zero_weights_by_pattern'] = [
            {'L':pattern['L'],'S':pattern['S'],
             'nonzero_required_zero_weights':[k for k in pattern['zero_weights'] if digits[k]]}
            for pattern in patterns]
        e = (ell-1)//p
        generator = int(sp.primitive_root(ell))
        step = pow(generator,p,ell)
        subgroup = {pow(step,j,ell) for j in range(e)}
        assert len(subgroup) == e
        a = next(a for a in sorted(subgroup)
                 if (1-a) % ell in subgroup and a != ell-1
                 and (1-a) % ell != ell-1 and a*(1-a) % ell != 1)
        b = (1-a) % ell
        assert pow(a,e,ell) == pow(b,e,ell) == 1
        candidate['nonexceptional_Wendt_common_root_witness'] = {'a':a,'b':b,
                                                                'a_plus_b':(a+b) % ell,
                                                                'ab':a*b % ell}
        for pattern in patterns:
            if all(digits[k] == 0 for k in pattern['zero_weights']):
                admitted.append({'ell':ell,'L':pattern['L'],'S':pattern['S']})
    assert not admitted,admitted
    return {'p':p,'Hasse_Weil_cutoff':bound,
            'all_even_progression_candidates_checked':candidates,
            'independently_certified_progression_primes':len(primes),
            'first_prime':primes[0],'last_prime':primes[-1],
            'prime_list_sha256':sha256(json.dumps(primes).encode()).hexdigest(),
            'common_zero_filter_survivors':stages,'double_formula_symbol_evaluations':evaluations,
            'three_common_zero_survivors':survivors,
            'full_two_gap_zero_pattern_survivors':admitted,
            'all_eligible_detecting_two_gap_patterns':patterns,
            'no_prime_satisfies_two_gap_detection_pattern_and_reduced_Wendt_condition':True,
            'all_larger_primes_fail_reduced_Wendt_by_Hasse_Weil':True,
            'other_auxiliary_patterns_or_other_proofs_excluded':False}


def high_weight_census():
    c = json.loads((ROOT/'second_case_two_gap_vandermonde_checks.json').read_text())
    rows = []
    for row in c['actual_spectrum_census']['rows']:
        p,J = row['p'],row['irregular_indices']
        d = p-3
        if d not in J:
            assert (pow(2,d,p)-1)*(pow(3,d,p)-1) % p
        if row['two_gap_eligible']:
            S = row['chosen_regular_S']
            rows.append({'p':p,'S':S,'M':max(J),'r':len(J),
                         'high_entry_multipliers_nonzero':bool((pow(2,S,p)-1)*(pow(3,S,p)-1) % p)})
    boundary = bernoulli_indices(16843)
    assert boundary == [16840]
    return {'source':'Fresh Bernoulli census of the two-gap certificate; not recomputed in this subcheck.',
            'two_gap_families':len(rows),
            'multiplier_exceptions':[row for row in rows if not row['high_entry_multipliers_nonzero']],
            'actual_boundary_16843_indices':boundary,
            'highest_irregular_boundary_16843_not_covered_by_high_weight_theorem':True}


def main():
    degree = polynomial_degree_controls()
    identities = [finite_function_identities(p,ell) for p,ell in ((7,43),(13,79),(19,229),(59,709))]
    resultants = reduced_resultant_controls()
    bound = hasse_weil_bound_controls()
    audit = complete_two_gap_wendt_audit_59()
    census = high_weight_census()
    sources = ['HIGH_REGULAR_CHARACTER_INTEGER_ENTRY.md','verify_high_regular_character_entry.py',
               'SECOND_CASE_WENDT_TRANSLATION.md','SECOND_CASE_REDUCED_WENDT_SEED.md',
               'THREE_PENCIL_REGULAR_CHARACTER_COVERS.md',
               'SECOND_CASE_TWO_GAP_VANDERMONDE_RETENTION.md','second_case_two_gap_vandermonde_checks.json',
               'verify_second_case_involution_descent.py','verify_second_case_sparse_dilation_seed.py']
    report = {'polynomial_degree_controls':degree,'finite_function_coefficient_identities':identities,
              'exact_reduced_resultants':resultants,'finite_Wendt_window':bound,
              'complete_two_gap_Wendt_intersection_59':audit,'high_weight_census':census,
              'universal_auxiliary_prime_intersection_exists':False,
              'uniform_second_case_proof_completed':False,'full_FLT_proved':False,
              'new_continuous_exponent_range':False,
              'source_sha256':{name:sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}}
    (ROOT/'high_regular_character_entry_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'high_degree_kernel_checks':degree['high_coefficient_kernel_eliminations'],
                      'dense_synthetic_models_over_ten_weights':degree['models_with_more_than_ten_allowed_even_weights'],
                      'finite_function_models':len(identities),
                      'Wendt_cutoff_59':audit['Hasse_Weil_cutoff'],
                      'progression_primes_checked':audit['independently_certified_progression_primes'],
                      'common_zero_survivors':audit['common_zero_filter_survivors'],
                      'all_two_gap_Wendt_intersections_for_59_empty':True,
                      'two_gap_multiplier_exceptions':len(census['multiplier_exceptions']),
                      'full_FLT_proved':False}))


if __name__ == '__main__':
    main()
