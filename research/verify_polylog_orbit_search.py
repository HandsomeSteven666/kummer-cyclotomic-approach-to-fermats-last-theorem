"""Independent checks of a bounded-search report; not a formal proof certificate."""
from hashlib import sha256
from math import comb, isqrt
from pathlib import Path
import json
from polylog_checks import case


def mul(a, b, p):
    out = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j] = (out[i+j]+x*y) % p
    return out


def identity_check(p):
    a=[0]+[pow(j,-1,p) for j in range(1,p)]
    b=[0]+[pow(j,-2,p) for j in range(1,p)]
    reflected=[0]*p
    for j in range(1,p):
        for k in range(j+1):
            reflected[k]=(reflected[k]+b[j]*comb(j,k)*(-1)**k)%p
    h=[x*pow(2,-1,p)%p for x in mul(a,a,p)]+[0]
    for k in range(p):
        h[k]=(h[k]+reflected[k])%p
        h[p+k]=(h[p+k]+b[k]-reflected[k])%p
    assert not any(h)


if __name__=='__main__':
    folder=Path(__file__).resolve().parent
    source=folder/'polylog_orbit_search_50000.json'
    report=json.loads(source.read_text(encoding='utf-8'))
    bound=report['prime_bound_inclusive']
    # Trial division is independent of the compiled search's prime sieve.
    primes=[p for p in range(7,bound+1)
            if all(p%d for d in range(2,isqrt(p)+1))]
    assert len(primes)==report['prime_count']
    assert sum(p-2 for p in primes)==report['parameter_count']
    small_checked=[]
    for p in primes:
        if p>200:break
        r=case(p)
        assert not r['Li2_full_orbit_candidates']
        small_checked.append(p)
    identities=[5,7,11,37]
    for p in identities:identity_check(p)
    independently_reproduced=[]
    for row in report['Li2_orbits']:
        r=case(row['p'])
        assert r['Li2_full_orbit_candidates']==row['orbit']
        assert [x['Li4'] for x in r['values_on_orbit_of_2']]==row['Li4_values']
        assert row['passes_Li2_Li4']==bool(r['Li2_Li4_full_orbit_candidates'])
        independently_reproduced.append(r)
    assert report['Li2_orbit_count']==len(report['Li2_orbits'])
    assert report['Li2_Li4_orbit_count']==sum(r['passes_Li2_Li4'] for r in report['Li2_orbits'])
    result={
        'scope':'Independent arithmetic cross-checks of a bounded exact search, not Lean or a theorem for all primes',
        'prime_bound':bound,'prime_count':len(primes),
        'parameter_count':sum(p-2 for p in primes),
        'polynomial_square_identity_coefficient_checks':identities,
        'independent_full_parameter_checks_for_primes_up_to_200':small_checked,
        'independent_reproductions_of_all_reported_Li2_orbits':independently_reproduced,
        'source_sha256':sha256((folder/'polylog_orbit_search.cpp').read_bytes()).hexdigest(),
        'report_sha256':sha256(source.read_bytes()).hexdigest(),
        'compiled_program_sha256':sha256((folder/'polylog_orbit_search.exe').read_bytes()).hexdigest(),
        'result':'all specified cross-checks passed'}
    (folder/'polylog_search_verification.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print('Prime count:',len(primes),'parameters:',sum(p-2 for p in primes))
    print('Polynomial coefficient identities:',identities)
    print('Independent small-prime checks:',len(small_checked))
    print('Independent full-root reproductions:',[r['p'] for r in independently_reproduced])
