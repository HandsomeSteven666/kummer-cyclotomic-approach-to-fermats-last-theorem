"""Exact rational checks of the written all-order finite-difference argument."""
from fractions import Fraction
from math import comb
from pathlib import Path
import hashlib
import json

ROOT = Path(__file__).resolve().parent
B = [Fraction(1)]
for n in range(1, 467):
    B.append(-sum(Fraction(comb(n+1, j))*B[j] for j in range(n))/Fraction(n+1))


def residue(q, p, m):
    assert q.denominator % p
    return q.numerator * pow(q.denominator, -1, p**m) % (p**m)


def q_exact(p, k, j):
    n = k+j*(p-1)
    return (1-p**(n-1))*B[n]/n


def low_t(p, k, m):
    J = k*sum(p**a for a in range(m-1))
    row = [residue(q_exact(p, k, i), p, m) for i in range(m)]
    result = 0
    for r in range(m):
        result += comb(J, r)*row[0] if r <= J else 0
        row = [b-a for a, b in zip(row, row[1:])]
    return result % (p**m)


def limit_t(p, k, m):
    x = Fraction(k, 1-p)
    coefficient = Fraction(1)
    row = [q_exact(p, k, i) for i in range(m)]
    result = Fraction(0)
    for r in range(m):
        if r:
            coefficient *= (x-r+1)/r
        result += coefficient*row[0]
        row = [b-a for a, b in zip(row, row[1:])]
    return residue(result, p, m)


newton_checks = difference_checks = 0
max_order = 8
for p in (5, 7, 11):
    for k in range(2, p-1, 2):
        values = [q_exact(p, k, j) for j in range(29)]
        differences = []
        row = values[:]
        for r in range(max_order+1):
            assert all(residue(q, p, max(1, r)) % (p**r) == 0 for q in row)
            difference_checks += len(row)
            differences.append(row[0])
            row = [b-a for a, b in zip(row, row[1:])]
        for m in range(1, max_order+1):
            assert low_t(p, k, m) == limit_t(p, k, m)
            for J in range(21):
                predicted = sum(comb(J, r)*differences[r]
                                for r in range(min(m-1, J)+1))
                assert residue(values[J]-predicted, p, m) == 0
                newton_checks += 1

bridge_checks = []
for p, max_m in [(5, 4), (7, 3), (11, 2)]:
    for k in range(2, p-1, 2):
        for m in range(1, max_m+1):
            n = k*p**(m-1)
            expected = residue(B[n]/n, p, m)
            actual = low_t(p, k, m)
            assert expected == actual
            bridge_checks.append(dict(p=p,k=k,m=m,high_index=n,value=actual,
                                      largest_low_index=k+(m-1)*(p-1)))

old = json.loads((ROOT/'one_log_character_depth_checks.json').read_text())
profiles = []
character_checks = 0
for p in (37, 103, 157):
    previous = next(c for c in old['cases'] if c['p'] == p)['scalars_mod_p2']
    scalars = {}
    for k_str, previous_t in previous.items():
        k = int(k_str)
        value = low_t(p, k, 3)
        assert value % (p*p) == previous_t
        assert low_t(p, k, 2) == previous_t
        scalars[k_str] = value
        character_checks += 1
    profiles.append(dict(p=p,scalars_mod_p3=scalars,
                         deep_indices=[int(k) for k,v in scalars.items() if v%(p*p)==0],
                         third_layer_indices=[int(k) for k,v in scalars.items() if v==0],
                         scope='Actual low-index Bernoulli values; global-unit interpretation needs the index hypothesis'))

# Independent direct local-log mod-p^3 values previously constructed in small rings.
bridge_old = json.loads((ROOT/'bernoulli_depth_bridge_checks.json').read_text())
local_comparisons = []
for case in bridge_old['precision3_small_cases']:
    p = case['p']
    for k, local_t, _ in case['comparisons']:
        value = low_t(p, k, 3)
        assert value == local_t
        local_comparisons.append([p,k,value])

names = ['ALL_ORDER_LOW_INDEX_DEPTH.md','all_order_low_index_checks.py',
         'BERNOULLI_DEPTH_BRIDGE.md','SECOND_ORDER_LIFT_DIGIT.md',
         'one_log_character_depth_checks.json','bernoulli_depth_bridge_checks.json']
report = dict(scope='Exact finite checks of general written proof; no universal nonvanishing claim',
              max_difference_order=max_order,difference_entries=difference_checks,
              newton_checks=newton_checks,limit_argument_checks=7*max_order,
              high_index_bridge_checks=bridge_checks,
              previous_local_log_comparisons=local_comparisons,
              full_character_checks=character_checks,profiles=profiles,
              uniform_depth_bound_proved=False,
              sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'all_order_low_index_checks.json').write_text(
    json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(difference_entries=difference_checks,newton_checks=newton_checks,
                      limit_argument_checks=7*max_order,
                      high_index_comparisons=len(bridge_checks),
                      independent_local_log_comparisons=len(local_comparisons),
                      full_character_checks=character_checks,uniform_depth_bound_proved=False)))
