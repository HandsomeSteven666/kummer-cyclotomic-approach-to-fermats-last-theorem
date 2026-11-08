from pathlib import Path
from math import gcd
import hashlib,json
from exact_cyclotomic_checks import bernoulli

root=Path(__file__).resolve().parent
p=59; representatives=range(1,30)
assert gcd(44,58)==2
values={pow(j,44,p) for j in representatives}
assert len(values)==29 and sum(values)%p==0
for a in representatives:
    for j in representatives:
        assert pow(a*j,44,p)==pow(a,44,p)*pow(j,44,p)%p
assert bernoulli(44)[44].numerator%p==0
names=['SECOND_CASE_STABILIZER_CRITERION.md','stabilizer_collision_checks.py',
       'SECOND_CASE_PAIR_COLLISION.md','GALOIS_STATE_AND_RATIONALITY.md']
report={'scope':'Abstract representation model only, not actual deep units or a Fermat state',
        'p':59,'distinct_values':29,'mean_mod_p':0,'covariance_checks':29**2,
        'B44_numerator_divisible_by_59':True,
        'sha256':{n:hashlib.sha256((root/n).read_bytes()).hexdigest() for n in names}}
(root/'stabilizer_collision_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps({'abstract_distinct_values':29,'covariance_checks':841,'actual_deep_unit_claim':False}))
