from pathlib import Path
from math import isqrt
import hashlib
import json

ROOT = Path(__file__).resolve().parent

def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))

def eta(z, a, p, q):
    return (pow(z, ((1-a)*pow(2, -1, p)) % p, q)
            * (1-pow(z, a, q)) * pow(1-z, -1, q)) % q

def allowed(a, b, p, q, z, e):
    for j in range(1, p):
        w = pow(z, j, q)
        left, right = (a+b*w) % q, (a*w+b) % q
        if left and right and pow(left, e, q) != pow(right, e, q):
            return False
    return True

rows = []
for p, q, g in [(7, 71, 7), (7, 113, 3), (37, 1481, 3)]:
    assert prime(p) and prime(q) and (q-1) % p == 0
    # Verify the generator directly, without relying on a library's primitive_root.
    assert len({pow(g, k, q) for k in range(q-1)}) == q-1
    e = (q-1)//p
    z = pow(g, e, q)
    assert pow(z, p, q) == 1 and z != 1 and e % p
    H = sorted({pow(x, p, q) for x in range(1, q)})
    Hg = sorted({pow(g, p*k, q) for k in range(e)})
    assert H == Hg and len(H) == e
    intersection = sorted(set(H) & {(1-h) % q for h in H})
    assert not intersection
    witnesses = [[a, pow(eta(z, a, p, q), e, q)]
                 for a in range(2, (p+1)//2)]
    assert any(s != 1 for a, s in witnesses)
    assert not allowed(0, 1, p, q, z, e)
    assert not allowed(1, 0, p, q, z, e)
    supported = []
    recurrences = 0
    for a in range(p):
        r = pow(z, a, q)
        if allowed(-r, 1, p, q, z, e):
            supported.append(r)
        if a:
            v = {n: pow(eta(r, n, p, q), e, q) for n in range(1, p)}
            for k in range(2, p-1):
                # The recurrence is exactly the corresponding ratio condition,
                # not an assumption that these actual residue symbols all agree.
                ratio = ((pow(r, k, q)-r)
                         * pow(1-pow(r, k+1, q), -1, q)) % q
                assert (pow(ratio, e, q) == 1) == (v[k-1] == v[k+1])
                recurrences += 1
            assert all(v[p-n] == v[n] for n in range(1, p))
    assert supported == [1]
    # Independent graph check of the written all-p connectivity argument.
    edges = [(k-1, k+1) for k in range(2, p-1)] + [(1, p-1)]
    seen = {1}
    while True:
        enlarged = seen | {b for a,b in edges if a in seen} | {a for a,b in edges if b in seen}
        if enlarged == seen:
            break
        seen = enlarged
    assert len(seen) == p-1
    rows.append(dict(p=p, q=q, g=g, z=z, e=e, old_bound=p-1,
                     H=H, additive_intersection=intersection,
                     circular_symbols=witnesses, supported_r=supported,
                     recurrence_checks=recurrences))

p, q, z, e = 37, 1481, 1217, 40
exponents = [34,1,26,10,16,10,9,7,12,9,34,26,12,33,33,7,1]
u0 = 1
for a, power in zip(range(2,19), exponents):
    u0 = u0 * pow(eta(z,a,p,q),power,q) % q
u = pow(u0,36,q)
assert (u0,u,pow(u,e,q)) == (684,831,1011)
names = ['SECOND_CASE_CIRCULAR_RESIDUE_CRITERION.md', 'circular_residue_checks.py',
         'SECOND_CASE_AUXILIARY_GENERATORS.md', 'UNIT37_GLOBAL_LOCAL_OBSTRUCTION.md',
         'SECOND_CASE_PAIR_COLLISION.md', 'SECOND_CASE_ARTIN_COLLISION.md']
report = dict(scope='Finite cross-checks; general proof is written, no full FLT or class field formal verification',
              examples=rows, unit37=dict(u0=u0,u=u,symbol=1011),
              source=dict(url='https://isa-afp.org/browser_info/current/AFP/Sophie_Germain/SG_Generalization.html',
                          accessed='2026-11-05',read_scope='Opening NC, PPP and aux_prime definitions only; external project not built'),
              sha256={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in names})
(ROOT/'circular_residue_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(examples=len(rows),recurrence_checks=sum(row['recurrence_checks'] for row in rows),
                      new_q37=1481, e37=40, symbol37=1011, all_p_inputs_proved=False)))
