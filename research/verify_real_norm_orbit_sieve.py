"""Exact local norm profiles for the real cyclotomic descent."""

from math import gcd, isqrt, prod

from sympy import bernoulli, isprime, numer, primitive_root
from verify_second_case_support_matrix import check_relative_class_number


def norm_table(p, ell):
    g = int(primitive_root(ell))
    assert isprime(p) and isprime(ell) and (ell-1) % p == 0
    step = (ell-1)//p
    z = pow(g, step, ell)
    log = [None]*ell
    value = 1
    for i in range(ell-1):
        log[value] = i % p
        value = value*g % ell
    h = (p-1)//2
    nodes = [pow(2-pow(z, i, ell)-pow(z, -i, ell), -1, ell) for i in range(1, h+1)]
    assert len(set(nodes)) == h
    direct = {pow(z, i, ell): i for i in range(p)}
    assert all(log[i] == direct[pow(i, step, ell)] for i in range(1, ell))
    return z, log, nodes


def normalize(values, p):
    reduced = [(x-values[0]) % p for x in values]
    return bytes(reduced) if p < 256 else tuple(reduced)


def profiles(p, ell, nodes, log):
    h = len(nodes)
    zero = normalize([0]*h, p)
    table = {zero}
    squares = {x*x % ell for x in range((ell+1)//2)}
    ordinary = exceptional = 0
    for y in range(ell):
        if (1-4*y) % ell not in squares:
            continue
        values = [log[(a-y) % ell] for a in nodes]
        if None in values:
            exceptional += 1
            j = values.index(None)
            for fill in range(p):
                values[j] = fill
                table.add(normalize(values, p))
        else:
            ordinary += 1
            table.add(normalize(values, p))
    assert exceptional == h and ordinary+exceptional == (ell+1)//2
    return table


def transform(word, b, k, p):
    inverse = pow(b, -1, p)
    factor = pow(b, k, p)
    values = []
    for i in range(1, len(word)+1):
        j = inverse*i % p
        values.append(factor*word[min(j, p-j)-1])
    return normalize(values, p)


def local_check(p, ell, weights):
    z, log, nodes = norm_table(p, ell)
    words = profiles(p, ell, nodes, log)
    # The same generator permutes index classes and acts on the global row.
    k = weights[0]
    order = p-1
    for other in weights[1:]:
        order = gcd(order, other-k)
    b = pow(int(primitive_root(p)), (p-1)//order, p)
    assert len({pow(b, j, p) for j in range(order)}) == order
    assert len({pow(b, j, p) for j in weights}) == 1
    source = words
    survivors = [len(source)]
    for j in range(1, order//2):
        action = pow(b, j, p)
        source = {w for w in source if transform(w, action, k, p) in words}
        survivors.append(len(source))
        if len(source) == 1:
            break
    symbols = [sum(pow(i, -weight, p)*log[(1-pow(z, i, ell)) % ell]
                   for i in range(1, p)) % p for weight in weights]
    print(f"p={p} ell={ell} z={z} weights={weights} b={b} orbit={survivors} symbols={symbols}",
          flush=True)
    return survivors, symbols


def parameter_matrices(p, ell, nodes, log, g, count):
    import numpy as np

    h = len(nodes)
    squares = {x*x % ell for x in range((ell+1)//2)}
    parameters = [y for y in range(ell) if (1-4*y) % ell in squares]
    high = len(parameters)
    matrix = np.zeros((high+1, h), dtype=np.int64)
    for j, y in enumerate(parameters):
        matrix[j] = [-1 if v == y else log[(v-y) % ell] for v in nodes]

    def columns(j):
        return [min(i, p-i)-1 for i in (u*pow(g, j, p) % p for u in range(1, h+1))]

    return high, [matrix[:, columns(j)] for j in range(count)]


def recurrence_two(p, ell, weights):
    """Two visible characters, possibly distinct on every nontrivial subgroup."""
    import numpy as np

    z, log, nodes = norm_table(p, ell)
    g = int(primitive_root(p))
    roots = [pow(g, k, p) for k in weights]
    a, b = sum(roots) % p, roots[0]*roots[1] % p
    assert len(roots) == 2 and roots[0] != roots[1] and len(nodes) >= 20
    high, matrices = parameter_matrices(p, ell, nodes, log, g, 3)
    # Four disjoint blocks guarantee one misses all three possible holes.
    pool = set()
    place = np.array([p**j for j in range(4)], dtype=np.int64)
    assert p**4 < 2**62
    for start in range(0, 20, 5):
        reduced, ids = [], []
        for mat in matrices:
            rows = mat[:, start:start+5]
            keep = np.flatnonzero((rows >= 0).all(axis=1))
            ids.append(keep)
            reduced.append((rows[keep, 1:]-rows[keep, :1]) % p)
        keys = reduced[2] @ place
        order = np.argsort(keys)
        sorted_keys = keys[order]
        weighted = a*reduced[1]
        for row, v in zip(ids[0], reduced[0]):
            candidates = ((weighted-b*v) % p) @ place
            left = np.searchsorted(sorted_keys, candidates)
            hit = np.flatnonzero((left < len(order)) &
                                 (sorted_keys[np.minimum(left, len(order)-1)] == candidates))
            for j in hit:
                right = np.searchsorted(sorted_keys, candidates[j], side="right")
                for k in order[left[j]:right]:
                    pool.add((int(row), int(ids[1][j]), int(ids[2][k])))
    valid = []
    for row_ids in pool:
        v0, v1, v2 = (mat[i] for mat, i in zip(matrices, row_ids))
        good = (v0 >= 0) & (v1 >= 0) & (v2 >= 0)
        diff = (v2-a*v1+b*v0)[good] % p
        if np.all(diff == diff[0]):
            valid.append(row_ids)
    symbols = [sum(pow(i, -k, p)*log[(1-pow(z, i, ell)) % ell]
                   for i in range(1, p)) % p for k in weights]
    print(f"p={p} ell={ell} z={z} g={g} rec=({a},{b}) "
          f"labels={high+1} triples={len(pool)} -> {len(valid)} symbols={symbols}", flush=True)
    assert valid == [(high, high, high)], valid[:10]
    return len(pool), symbols


def recurrence_three(p, ell, weights):
    import numpy as np

    z, log, nodes = norm_table(p, ell)
    g = int(primitive_root(p))
    x, y, w = [pow(g, k, p) for k in weights]
    coeff = [-x*y*w % p, (x*y+x*w+y*w) % p, -(x+y+w) % p, 1]
    high, matrices = parameter_matrices(p, ell, nodes, log, g, 4)
    place = np.array([p**j for j in range(5)], dtype=np.int64)
    assert len(nodes) >= 30 and p**5 < 2**62
    pool = set()
    for start in range(0, 30, 6):
        vectors, ids = [], []
        for c, mat in zip(coeff, matrices):
            rows = mat[:, start:start+6]
            keep = np.flatnonzero((rows >= 0).all(axis=1))
            ids.append(keep)
            vectors.append(c*(rows[keep, 1:]-rows[keep, :1]) % p)
        def pair_keys(i, j, sign):
            vec = (sign*(vectors[i][:, None, :]+vectors[j][None, :, :])) % p
            return (vec @ place).ravel()
        left, right = pair_keys(0, 1, 1), pair_keys(2, 3, -1)
        order = np.argsort(right)
        ordered = right[order]
        found = np.searchsorted(ordered, left)
        hits = np.flatnonzero((found < len(order)) &
                              (ordered[np.minimum(found, len(order)-1)] == left))
        for idx in hits:
            end = np.searchsorted(ordered, left[idx], side="right")
            u, v = divmod(idx, len(ids[1]))
            for other in order[found[idx]:end]:
                s, t = divmod(other, len(ids[3]))
                pool.add(tuple(map(int, (ids[0][u], ids[1][v], ids[2][s], ids[3][t]))))
    valid = []
    for indices in pool:
        rows = [mat[i] for mat, i in zip(matrices, indices)]
        good = np.all(np.array(rows) >= 0, axis=0)
        result = sum(c*v[good] for c, v in zip(coeff, rows)) % p
        if np.all(result == result[0]):
            valid.append(indices)
    symbols = [sum(pow(i, -k, p)*log[(1-pow(z, i, ell)) % ell]
                   for i in range(1, p)) % p for k in weights]
    print(f"p={p} ell={ell} z={z} g={g} ann={coeff} labels={high+1} "
          f"quadruples={len(pool)} -> {len(valid)} symbols={symbols}", flush=True)
    assert valid == [(high,)*4], valid[:10]
    return len(pool), symbols


def first_case_even(p, ell, weights=(2, 4, 6)):
    import numpy as np

    z, log, _ = norm_table(p, ell)
    factors = np.array([pow(z, i, ell) for i in range(1, p)], dtype=np.int64)
    exponents = np.array([[pow(i, -k, p) for k in weights] for i in range(1, p)],
                         dtype=np.int64)
    units = np.array([log[(1-int(v)) % ell] for v in factors]) @ exponents % p
    assert units[0] != 0
    targets = {}
    for x in range(2, p):
        u = x*pow(x-1, -1, p) % p
        values = [0, 1]
        # Differentiate each cumulant polynomial before evaluating at u.
        target = []
        for k in range(1, max(weights)+1):
            if k in weights:
                bk = bernoulli(k)
                scale = k*int(bk.q)*pow(int(bk.p), -1, p)
                cumulant = sum(v*pow(u, j, p) for j, v in enumerate(values))
                target.append(int(units[weights.index(k)])*scale*cumulant % p)
            updated = [0]*(len(values)+1)
            for j in range(1, len(values)):
                updated[j] += j*values[j]
                updated[j+1] -= j*values[j]
            values = updated
        targets[x] = tuple(target)
    powers = {pow(r, p, ell) for r in range(1, ell)}
    allowed = {t for t in powers if (1-t) % ell in powers}
    symbols = np.array([-1]+log[1:], dtype=np.int64)
    tables = [{} for _ in weights]
    for r in range(1, ell):
        t = pow(r, p, ell)
        if t not in allowed:
            continue
        values = symbols[(1-r*factors) % ell]
        assert np.all(values >= 0)
        row = values @ exponents % p
        for k in range(1, len(weights)+1):
            tables[k-1].setdefault((t, tuple(row[:k])), []).append(r)
    stages, residual = [], set()
    for k, table in enumerate(tables, 1):
        count = 0
        for t in allowed:
            for x, target in targets.items():
                nr = len(table.get((t, target[:k]), ()))
                ns = len(table.get(((1-t) % ell, targets[(1-x) % p][:k]), ()))
                count += nr*ns
                if k == len(weights) and nr and ns:
                    residual.update((x, r, s) for r in table[t, target[:k]]
                                    for s in table[(1-t) % ell, targets[(1-x) % p][:k]])
        stages.append(count)
    if (p, ell) == (379, 4549):
        assert residual == {(x, r, s) for x in (52, 328)
                            for r, s in ((1745, 2805), (2805, 1745))}
        for root in (1745, 2805):
            values = symbols[(1-root*factors) % ell]
            for k in range(2, p-1, 2):
                exps = [pow(i, -k, p) for i in range(1, p)]
                row = sum(a*int(v) for a, v in zip(exps, values))
                unit = sum(a*log[(1-int(v)) % ell] for a, v in zip(exps, factors))
                assert (2*row-(pow(2,k,p)-1)*(pow(3,k,p)-1)*unit) % p == 0
    print(f"first case p={p} ell={ell} t={len(allowed)} units={list(map(int,units))} "
          f"models={(p-2)*len(allowed)*p*p} -> {stages}", flush=True)
    return len(allowed), stages


def spectrum_bound():
    p, ell = 10000000000000061, 100000000000001410000000000004881
    p_factors = {2: 2, 5: 1, 53: 1, 349: 1, 27031410499: 1}
    ell_factors = {2: 4, 3: 2, 5: 1, 7: 1, 2381: 1, 833316667: 1, p: 1}
    # Complete factorization and a full-order witness certify the two primes.
    for n, factors, witness in ((p, p_factors, 2), (ell, ell_factors, 11)):
        assert prod(q**j for q, j in factors.items()) == n-1
        for q in factors:
            if q != p:
                assert all(q % t for t in range(2, isqrt(q)+1))
        assert pow(witness, n-1, n) == 1
        assert all(gcd(pow(witness, (n-1)//q, n)-1, n) == 1 for q in factors)
    e = (ell-1)//p
    for size in (3688, 3689):
        cost = size*(size+1)//2
        allowed = (216*p*e*cost**2 < (p-1)**3 and 24*p*e*cost < ell*(p-1))
        assert allowed == (size == 3688)
    assert p**69 < 2**3688 <= p**70
    print("Small-prime spectrum bound: N=3688, at least 70 nonresonant even weights.")


if __name__ == "__main__":
    for p, ell, size, expected in [(37, 5477, 3388, [35]), (59, 20887, 12127, [24]),
                                   (67, 17957, 11158, [11]), (157, 1571, 12955, [8, 41])]:
        weights = [k for k in range(2, p-1, 2) if numer(bernoulli(k)) % p == 0]
        assert local_check(p, ell, weights) == ([size, 1], expected)
        check_relative_class_number(p, weights)
    for p, ell, expected in [(353, 4943, (7, [269, 235])), (379, 4549, (2, [355, 354]))]:
        weights = [k for k in range(2, p-1, 2) if numer(bernoulli(k)) % p == 0]
        assert recurrence_two(p, ell, weights) == expected
        check_relative_class_number(p, weights)
    weights = [k for k in range(2, 490, 2) if numer(bernoulli(k)) % 491 == 0]
    assert recurrence_three(491, 983, weights) == (1, [17, 242, 47])
    check_relative_class_number(491, weights)
    for p, ell in [(37, 5477), (67, 17957), (157, 1571), (353, 4943), (491, 983)]:
        assert first_case_even(p, ell) == (0, [0, 0, 0])
    assert first_case_even(59, 20887) == (8, [556, 0, 0])
    assert first_case_even(379, 4549) == (2, [574, 4, 4])
    assert first_case_even(379, 53819) == (6, [2272, 0, 0])
    spectrum_bound()
