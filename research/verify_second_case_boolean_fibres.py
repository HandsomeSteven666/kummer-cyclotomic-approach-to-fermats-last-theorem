"""Check multiaffine character cubes, full symbol matrices and a finite descent.

Finite audits support the written proof; they do not prove FLT for all exponents.
"""

import hashlib
import json
from itertools import product
from pathlib import Path

from flint import fmpz_mod_poly_ctx, nmod_mat
from sympy import divisors, isprime, primitive_root
from sympy.polys.domains import GF
from sympy.polys.rings import ring

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_paired_residue_fibres import full_matrix_with_high_positions
from verify_second_case_progression_modules import admissible as progression_admissible
from verify_second_case_progression_modules import residues as progression_residues
from verify_second_case_sparse_dilation_seed import circular_symbols, relative_sum


def cube(N, steps):
    assert sum(steps) % N == 5 % N
    K = {(-2+sum(a*d for a, d in zip(v, steps))) % N
         for v in product(range(2), repeat=len(steps))}
    proper = len({sum(a*d for a, d in zip(v, steps)) % N
                  for v in product(range(4), repeat=len(steps))}) == 4**len(steps)
    twice = {(a+b) % N for a in K for b in K}
    separated = not {(k-4) % N for k in K} & twice
    assert {(1-k) % N for k in K} == K
    return K, proper, separated


def check_multiaffine_division():
    R, x, y = ring('x,y', GF(3))
    basis = [R.one, x, y, x*y]
    polynomials = [sum((c*m for c, m in zip(v, basis)), R.zero)
                   for v in product(range(3), repeat=4)]
    pairs = solutions = zero_branch = 0
    def multiaffine(P):
        return not P or all(d <= 1 for d in P.degrees())
    for Q, A in product(polynomials[1:], repeat=2):
        pairs += 1
        C, remainder = divmod(Q*(Q-1), A)
        if remainder or not multiaffine(C):
            continue
        W, remainder = divmod(Q*Q*(Q-2), A*A)
        if remainder or not multiaffine(W):
            continue
        T, remainder = divmod(Q, A)
        assert not remainder and T.is_ground
        assert C == (Q-1)*T and W == (Q-2)*T*T
        solutions += 1
    # Q=0 is a separate branch; its square must lift before degrees are compared.
    for C in polynomials:
        W = -2*C*C
        if multiaffine(W):
            assert C.is_ground
            zero_branch += 1
    assert solutions and zero_branch == 3
    return {'nonzero_pairs': pairs, 'solutions': solutions,
            'constant_zero_branch_solutions': zero_branch}


def check_arbitrary_rank_family():
    records = []
    for r in range(1, 9):
        first = [17**i for i in range(1, r)]
        steps = first+[5-sum(first)]
        L = sum(abs(d) for d in steps)
        N = 3*L+2
        K, proper, separated = cube(N, steps)
        assert proper and separated and 4 % N not in K
        records.append({'rank': r, 'N': N, 'steps': steps,
                        'character_count': len(K), 'triple_box_characters': 4**r})
    return records


def fast_full_matrix(p, V, t, corrections):
    """Two independent full discrete transforms, accelerated by finite-field matrices."""
    n = p-1
    F = nmod_mat([[-pow(i, -j, p) % p for i in range(1, p)]
                  for j in range(n)], p)
    values = [sum(a*pow(x, s, p) for s, a in V.items()) % p for x in range(p)]
    columns = []
    for b in range(1, p):
        if not t[b]:
            assert not corrections[b]
            columns.append([0]*n)
            continue
        raw = [(values[b*(i-t[b]) % p]-values[b*i % p]
                +corrections[b]*int(i == t[b])) % p for i in range(1, p)]
        mean = -sum(raw) % p
        columns.append([(a-mean) % p for a in raw])
    raw_matrix = nmod_mat([list(v) for v in zip(*columns)], p)
    matrix = F*raw_matrix*F.transpose()
    return [[int(matrix[j, k]) for k in range(n)] for j in range(n)]


def check_full_models():
    records = []
    for p, N, steps, middle in ((83, 41, (8, 38), 6),
                                (131, 65, (9, 61), 72),
                                (521, 65, (9, 61), 72),
                                (719, 359, (11, 43, 310), 52)):
        assert isprime(p) and (p-1) % N == 0
        K, proper, separated = cube(N, steps)
        assert proper and separated and 4 % N not in K
        n, d = p-1, p-3
        E = {k for k in range(6, d+1, 2) if k % N in K}
        O = {(1-k) % n for k in E}
        assert middle in E and d in E
        # Audit the distinction from the previous one-dimensional progression theorem.
        old_progressions = []
        for old_N in divisors(n):
            for m in range(1, int(n**0.5)+1):
                if progression_admissible(old_N, m):
                    _, old_K = progression_residues(old_N, m)
                    if all(k % old_N in old_K for k in E):
                        old_progressions.append((old_N, m))
        assert not old_progressions
        V = {0: p-2, d: 1, middle: 1}
        t = {b: (pow(b, N, p)+pow(b, 3*N, p)) % p if p == 521
             else pow(b, N, p) for b in range(1, p)}
        high = sum(not value for value in t.values())
        squares = sorted({value*value % p for value in t.values()})
        if p == 521:
            assert high == 130 and len(squares) > 2
        for L in (0, 1):
            corrections = {b: -L*pow(b, d, p) % p if t[b] else 0 for b in t}
            matrix = fast_full_matrix(p, V, t, corrections)
            if p == 83:
                assert matrix == full_matrix_with_high_positions(p, V, t, corrections)
            for j, row in enumerate(matrix):
                allowed = set() if j == 0 else E if j % 2 == 0 else O
                assert all(not value or k in allowed for k, value in enumerate(row)), (p, j)
            repaired = fast_full_matrix(p, {**V, 0: p-3, 4: 1}, t, corrections)
            forbidden = (N+4) % n
            assert forbidden not in O and repaired[3][forbidden] == p-4
            records.append({'p': p, 'N': N, 'steps': steps, 'residues': sorted(K),
                            'even_weights': sorted(E), 'extra_circle_degree': middle,
                            'correction_nonzero': bool(L),
                            'high_positions': high, 'coordinate_squares': squares,
                            'full_matrix_entries_checked': n*n,
                            'old_progression_covers': old_progressions,
                            'forbidden_V4_frequency': forbidden,
                            'forbidden_V4_coefficient': p-4,
                            'scope': 'Full formal symbol model, not a Fermat state or actual irregular spectrum.'})
    return records


def check_cube_boundaries():
    # With a short relation, an apparently multiaffine square wraps back into the cube.
    p, N, steps = 31, 15, (5, 0)
    K, proper, _ = cube(N, steps)
    assert not proper
    g = int(primitive_root(p))
    H = [pow(g, 2*j, p) for j in range(N)]
    coordinates = set()
    for b in H:
        Y = pow(b, 5, p)
        A, Q, C, W = Y, 1, 0, -Y % p
        assert (A*C-Q*(Q-1)) % p == 0
        assert (A*A*W-Q*Q*(Q-2)) % p == 0
        coordinates.add(pow(Y, -1, p))
    assert len(coordinates) == 3
    # Restoration at Q=0, including high positions, for an actual proper square.
    p, N, steps, D = 83, 41, (8, 38), 3
    _, proper, _ = cube(N, steps)
    assert proper
    zeros = 0
    for b in range(1, p):
        Q = (pow(b, steps[0], p)-1)*(pow(b, steps[1], p)-1) % p
        for tau in (0, 2):
            # tau=0 uses the Q=0 branch, not an inconsistent nonzero Q.
            q = Q if tau else 0
            if tau:
                A, C = q*pow(tau, -1, p) % p, (q-D)*tau % p
                restored = q*pow(A, -1, p) % p if q else -C*pow(D, -1, p) % p
            else:
                C = 0
                restored = -C*pow(D, -1, p) % p
            assert restored == tau
            zeros += int(not q)
    return {'failed_properness_model': {'p': 31, 'N': 15, 'steps': [5, 0],
                                       'coordinate_values': sorted(coordinates),
                                       'scope': 'Highest-four model only.'},
            'restored_zero_positions': zeros}


def check_actual_descent():
    p, N, steps = 673, 56, (18, 43)
    K, proper, separated = cube(N, steps)
    assert proper and separated and 4 % N not in K
    J = bernoulli_indices(p)
    assert J == [408, 502] and all(k % N in K for k in J)
    weights = [p-3, 4]+J
    found = None
    for e in range(2, 401, 2):
        ell = e*p+1
        if not isprime(ell):
            continue
        ring_mod = fmpz_mod_poly_ctx(ell)
        X = ring_mod([0, 1])
        common = (X**e-1).gcd((1-X)**e-1).monic()
        if common != 1:
            continue
        xi = pow(int(primitive_root(ell)), e, ell)
        symbols = circular_symbols(p, ell, xi, tuple(-k for k in weights))
        if all(digit for _, digit in symbols):
            found = (ell, e, xi, symbols)
            break
    assert found is not None
    ell, e, xi, symbols = found
    relative = [relative_sum(p, k) for k in J]
    digits = [s//(p*p) for s in relative]
    assert all(0 < d < p for d in digits)
    g = int(primitive_root(p))
    detection = [[symbols[j+2][1]*pow(pow(g, b, p), k, p) % p
                  for j, k in enumerate(J)] for b in range(2)]
    assert nmod_mat(detection, p).rank() == 2
    # Directly check every odd Teichmueller sum, not just the irregular positions.
    modulus = p**3
    teich = [pow(a, p*p, modulus) for a in range(1, p)]
    valuations = {}
    for odd in range(1, p-1, 2):
        total = sum(a*pow(w, odd, modulus)
                    for a, w in zip(range(1, p), teich)) % modulus
        valuation = 0 if total % p else 1 if total % (p*p) else 2 if total else 3
        expected = 0 if odd == p-2 else 2 if odd+1 in J else 1
        assert valuation == expected, (odd, total, valuation, expected)
        valuations[valuation] = valuations.get(valuation, 0)+1
    assert sum(v*c for v, c in valuations.items())+1-(p-1)//2 == len(J)
    return {'p': p, 'N': N, 'steps': steps, 'residues': sorted(K),
            'irregular_indices': J, 'ell': ell, 'e': e, 'xi': xi,
            'symbols': dict(zip(weights, symbols)), 'wendt_gcd_coefficients': [1],
            'relative_sums_mod_p_cubed': dict(zip(J, relative)),
            'relative_valuation_two_digits': dict(zip(J, digits)),
            'odd_sum_valuation_counts': valuations, 'relative_class_number_valuation': len(J),
            'detection_matrix': detection,
            'scope': 'Finite second-case descent inside the previously established bounded coverage.'}


def main():
    results = {'multiaffine_division': check_multiaffine_division(),
               'arbitrary_rank_family': check_arbitrary_rank_family(),
               'cube_boundaries': check_cube_boundaries(),
               'full_formal_models': check_full_models(),
               'actual_descent': check_actual_descent()}
    names = (Path(__file__).name, 'verify_second_case_paired_residue_fibres.py',
             'verify_second_case_progression_modules.py',
             'verify_second_case_involution_descent.py',
             'verify_second_case_sparse_dilation_seed.py')
    results['source_sha256'] = {name: hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
                                for name in names}
    target = Path(__file__).with_name('second_case_boolean_fibres_checks.json')
    target.write_text(json.dumps(results, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({k: v for k, v in results.items()
                      if k not in ('full_formal_models', 'source_sha256')}, indent=2))
    print('Verified eight full Boolean-cube models, eight V4 repairs and the 673 descent.')


if __name__ == '__main__':
    main()
