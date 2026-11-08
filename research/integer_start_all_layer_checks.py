"""Finite synthetic lattice verification; no actual Fermat state is asserted."""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
scalar_checks = 0
examples = []
for p in (5, 7):
    for r in range(1, 6):
        mod = p**r
        for depth in range(6):
            for unit in (1, 2):
                t_k = p**depth*unit
                # Directly enumerate the image of every allowed scaling exponent.
                scaling_image = {t_k*g % mod for g in range(mod)}
                # Representatives obey the input's second-layer condition.
                for a in (0, 1, 2, p-1, p, p+1, p*p, p*p+1):
                    f = a*p**max(0, 2-depth)
                    assert t_k*f % (p*p) == 0
                    output = -2*(t_k*f//p) % mod
                    solvable = (-output) % mod in scaling_image
                    in_next_layer = (f % p == 0) or (depth >= r+1)
                    assert solvable == in_next_layer
                    scalar_checks += 1
                    if depth in (2, 3) and a == 1 and unit == 1:
                        examples.append(dict(p=p,r=r,depth=depth,f=f,
                                             output=output,restores=solvable))

# Rational norm component has Tr(kappa O)=p Z_p, and no scaling image.
norm_checks = 0
for p in (5, 7, 11):
    for r in range(1, 7):
        for delta in range(2, 9):
            b = 1+p**delta
            q = b**(p-1)-1
            valuation = 0
            while q % p == 0:
                q //= p
                valuation += 1
            assert valuation == delta
            assert ((b-1) % (p**(r+1)) == 0) == (delta >= r+1)
            norm_checks += 1

windows = []
for p in (5, 7, 11, 37):
    h = (p-1)//2
    for t in range(2, 6):
        m = h*t
        E = p*(2*m-1)
        R = E//(p-1)-1
        assert R == p*t-3
        high_out = p*(4*m-3)+1
        for r in range(1, R+1):
            assert E >= (r+1)*(p-1)
            assert high_out >= r*(p-1)+2
        windows.append(dict(p=p,t=t,m=m,R=R,error_lambda_depth=E,
                            output_high_lambda_depth=high_out))

# Joint maximum: test nested layer criteria directly, not only the min expression.
maximum_checks = 0
for R in range(2, 10):
    for support_depth in range(2, 11):
        for delta in range(3, 12):
            allowed = [r for r in range(1, R+1)
                       if support_depth >= r+1 and delta >= r+1]
            assert max(allowed) == min(R, support_depth-1, delta-1)
            maximum_checks += 1

# Outside the precision window, an omitted error can cancel the main term.
p, depth, r = 5, 3, 3
t_k, f, omitted_error = p**depth, 1, p**3
assert (-2*t_k*f//p) % (p**r) != 0
assert (2*(omitted_error-t_k*f)//p) % (p**r) == 0
precision_negative_control = dict(p=p,r=r,depth=depth,error_valuation=3,
                                  scope='Synthetic scalar cancellation only; not a historical factor')

names = ['INTEGER_START_ALL_LAYER_RESTORATION.md','integer_start_all_layer_checks.py',
         'INTEGER_START_THIRD_LAYER.md','UNIT_SCALING_AND_DEPTH_OBSTRUCTION.md',
         'NORM_DEPTH_TRANSFER.md','LOCAL_POWER_FILTRATION.md',
         'ALL_ORDER_LOW_INDEX_DEPTH.md']
report = dict(scope='Synthetic Smith lattices and rational norm arithmetic; no actual deep field or Fermat solution',
              scalar_checks=scalar_checks,norm_checks=norm_checks,
              maximum_checks=maximum_checks,windows=windows,examples=examples,
              precision_negative_control=precision_negative_control,
              actual_initial_unit_class_constrained_by_this_script=False,
              sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'integer_start_all_layer_checks.json').write_text(
    json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(scalar_checks=scalar_checks,norm_checks=norm_checks,
                      maximum_checks=maximum_checks,precision_windows=len(windows),
                      actual_initial_unit_class_constrained=False)))
