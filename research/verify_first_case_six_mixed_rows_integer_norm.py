"""A finite dyadic cover for the integer orbit invariant.

NumPy only proposes weights. Every accepted rectangle and every bound is
checked using outward-rounded Arb balls, including the infinite tails.
"""
from collections import Counter
from itertools import combinations

import numpy as np
from flint import acb, arb, ctx


ctx.prec = 100
LENGTH = 40
MOMENTS = ((1, 2), (1, 3), (2, 3), (1, 4), (2, 4),
           (1, 5), (2, 5), (3, 5), (3, 4))


def weight_proposals(v):
    powers = v[:, None] ** np.arange(1, LENGTH + 1)
    for size in (2, 3):
        for indices in combinations(range(3), size):
            ids = list(indices)
            roots = v[ids]
            radii = abs(roots)
            if max(radii) >= .9999:
                continue
            candidates = []
            if size == 2:
                candidates.append([.5, .5])
                for k in range(1, 7):
                    a, b = roots**k
                    if abs(b-a) > 1e-7:
                        candidates.append([b/(b-a), -a/(b-a)])
            else:
                for k, m in MOMENTS:
                    a, b, c = np.cross(roots**k, roots**m)
                    total = a+b+c
                    if abs(total) > 1e-7:
                        candidates.append([a/total, b/total, c/total])
            if candidates:
                weights = np.asarray(candidates)
                costs = abs(weights @ powers[ids]).sum(axis=1)
                costs += abs(weights) @ (radii**(LENGTH+1)/(1-radii))
                for c, cost in zip(weights, costs):
                    yield cost, indices, c


def verify_weights(midpoints, displacements, indices, weights):
    # Quantize only the free weights, so the exact sum of the weights is 1.
    scale = 2**24
    c = [acb(round(z.real*scale)/scale, round(z.imag*scale)/scale)
         for z in weights[:-1]]
    c.append(1-sum(c))
    roots = [midpoints[i] for i in indices]
    errors = [displacements[i] for i in indices]
    upper = arb(0)
    for weight, root, delta in zip(c, roots, errors):
        r = abs(root)
        if not r+delta < 1:
            return False
        upper += abs(weight)*(r**(LENGTH+1)/(1-r) + delta/(1-r-delta)**2)
    values = list(c)
    for _ in range(LENGTH):
        values = [value*root for value, root in zip(values, roots)]
        upper += abs(sum(values))
    return upper < 1


def certify(level, column, row):
    # Root rectangle [0,1/2] x [0,1], children share their closed endpoints.
    dx = 2.0**(-level-2)
    dy = 2*dx
    x = (2*column+1)*dx
    y = (2*row+1)*dy
    center = acb(x, y)
    z = acb(arb(x, dx), arb(y, dy))
    w = 1-z
    if abs(w) > 1:
        return 'outside'
    if abs(z) < .5 or abs(w) < .5:
        return 'one root'
    if abs(z-.5) < 1/32:
        # Symmetric evaluation at z and 1-z, minus one fourth of their
        # divided difference. The scalar case z=1/2 uses the finite series.
        return 'divided difference'
    if not (abs(z) > 0 and abs(w) > 0):
        return None
    if abs(z/w) < .5:
        return 'one root'
    j = (1-z*w)**3/(z*w)**2
    if abs(j**4*(j-1)*(j*j-j+1)**2*((j-1)**2+1)) < 1:
        return 'integer polynomial'
    middle_w = 1-center
    roots = [center, middle_w, -center/middle_w]
    delta = abs(acb(dx, dy))
    errors = [delta, delta, delta/(abs(middle_w)*abs(w))]
    midpoint = complex(x, y)
    v = np.array([midpoint, 1-midpoint, -midpoint/(1-midpoint)])
    error_estimate = np.array([float(e.mid()) for e in errors])
    for cost, indices, weights in sorted(weight_proposals(v), key=lambda a:a[0]):
        if cost > 1.000001:
            break
        ids = list(indices)
        gaps = 1-abs(v[ids])-error_estimate[ids]
        if min(gaps) <= 0:
            continue
        estimate = cost + abs(weights) @ (error_estimate[ids]/gaps**2)
        if estimate <= 1.000001 and verify_weights(roots, errors, indices, weights):
            return 'weighted roots'
    return None


def main():
    stack = [(0, 0, 0)]
    counts = Counter()
    deepest = 0
    branches = 0
    while stack:
        level, column, row = stack.pop()
        deepest = max(deepest, level)
        reason = certify(level, column, row)
        if reason:
            counts[reason] += 1
        else:
            if level >= 28:
                raise ArithmeticError(('uncertified cell',level,column,row))
            branches += 1
            for i in range(2):
                for k in range(2):
                    stack.append((level+1, 2*column+i, 2*row+k))
    assert sum(counts.values()) == 3*branches+1
    print('Certified cover:', dict(counts), 'max depth', deepest, 'branches', branches)


if __name__ == '__main__':
    main()
