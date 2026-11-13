"""Audit mixed linear/quadratic character boxes and a short-relation repair."""

import hashlib
import json
from itertools import product
from math import prod
from pathlib import Path

from flint import fmpz_mod_poly_ctx, nmod_mat
from sympy import divisors, isprime, primitive_root
from sympy.polys.domains import GF
from sympy.polys.rings import ring

from verify_second_case_boolean_fibres import fast_full_matrix
from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_progression_modules import admissible, residues
from verify_second_case_sparse_dilation_seed import circular_symbols, relative_sum


def box(bounds):
    return product(*(range(q+1) for q in bounds))


def data(N, widths, steps):
    assert all(q in (1, 2) for q in widths)
    assert sum(q*a for q, a in zip(widths, steps)) % N == 5 % N
    def phi(v):
        return sum(a*b for a, b in zip(v, steps)) % N
    K = {(phi(v)-2) % N for v in box(widths)}
    lifted = {phi(v) for v in box([3*q for q in widths])}
    proper = len(lifted) == prod(3*q+1 for q in widths)
    e = [q//2 for q in widths]
    forbidden = {phi(v) for v in box([3*q for q in e])
                 if any(a > q for a, q in zip(v, widths))}
    lower = {(phi(v)-2) % N for v in box(e)}
    separated = not {(k-4) % N for k in K} & {(a+b) % N for a in K for b in K}
    assert {(1-k) % N for k in K} == K
    return K, proper, not forbidden & lower, separated


def check_polynomial_division():
    R, x, y = ring('x,y', GF(3))
    basis = [x**i*y**j for i, j in box((2, 1))]
    polys = [sum((a*m for a, m in zip(v, basis)), R.zero)
             for v in product(range(3), repeat=len(basis))]
    def fits(P):
        return not P or all(a <= b for a, b in zip(P.degrees(), (2, 1)))
    solutions = pairs = nonconstant_zero = 0
    for Q, A in product(polys[1:], repeat=2):
        pairs += 1
        C, rem = divmod(Q*(Q-1), A)
        if rem or not fits(C):
            continue
        W, rem = divmod(Q*Q*(Q-2), A*A)
        if rem or not fits(W):
            continue
        T, rem = divmod(Q, A)
        assert not rem and T.is_ground
        assert C == (Q-1)*T and W == (Q-2)*T*T
        solutions += 1
    zero_solutions = 0
    for C in polys:
        if fits(-2*C*C):
            assert not C or C.degrees()[0] <= 1 and C.degrees()[1] == 0
            zero_solutions += 1
            nonconstant_zero += int(not C.is_ground)
    assert pairs == 728**2 and solutions == 1456
    assert zero_solutions == 9 and nonconstant_zero == 6
    return {'pairs': pairs, 'nonzero_branch_solutions': solutions,
            'zero_branch_candidates': len(polys), 'zero_branch_solutions': zero_solutions,
            'nonconstant_zero_branch_solutions': nonconstant_zero}


def check_parameter_family():
    records = []
    for r in range(1, 7):
        widths = [2]*(r-1)+[1]
        first = [17**i for i in range(1, r)]
        steps = first+[5-sum(q*a for q, a in zip(widths, first))]
        L = sum(q*abs(a) for q, a in zip(widths, steps))
        N = 3*L+2
        K, proper, fifth, lower = data(N, widths, steps)
        assert proper and fifth and lower and 4 % N not in K
        records.append({'rank': r, 'widths': widths, 'steps': steps, 'N': N,
                        'character_count': len(K), 'triple_box_count': prod(3*q+1 for q in widths)})
    return records


def old_cube_obstruction(n, E):
    """Necessary obstructions for any proper, reflection-stable Boolean cube."""
    records = []
    for N in divisors(n):
        if N < 4:
            continue
        K = {k % N for k in E} | {(1-k) % N for k in E}
        fixed = next((k for k in K if (2*k-1) % N == 0), None)
        collision = next(((x, y, (2*x-y) % N) for x in K for y in K
                          if x != y and (2*x-y) % N in K), None)
        assert fixed is not None or collision is not None, (n, N, E)
        records.append({'N': N, 'reflection_fixed_point': fixed,
                        'nontrivial_midpoint_relation': collision})
    return records


def check_full_models():
    records = []
    cases = ((281, 35, (2, 1), (13, 14), 24),
             (383, 191, (2, 1), (17, 162), 32),
             (521, 65, (2, 2), (38, 62), 74),
             (983, 491, (2, 2), (17, 231), 246))
    for p, N, widths, steps, middle in cases:
        assert isprime(p) and (p-1) % N == 0
        K, proper, fifth, lower = data(N, widths, steps)
        assert proper and fifth and lower and 4 % N not in K
        n, d = p-1, p-3
        if p == 983:
            # Three distinct generators with an internal relation, not repeated generators.
            cube_steps = (*steps, sum(steps) % N)
            assert sum(cube_steps) % N == 5
            K_actual = {(-2+sum(a*b for a, b in zip(v, cube_steps))) % N
                        for v in product(range(2), repeat=3)}
            assert len(K_actual) == 7 and K_actual <= K
        else:
            K_actual = K
        E = {k for k in range(6, d+1, 2) if k % N in K_actual}
        O = {(1-k) % n for k in E}
        assert middle in E and d in E
        obstruction = old_cube_obstruction(n, E)
        old_progressions = []
        for old_N in divisors(n):
            for m in range(1, int(n**0.5)+1):
                if admissible(old_N, m):
                    _, old_K = residues(old_N, m)
                    if all(k % old_N in old_K for k in E):
                        old_progressions.append((old_N, m))
        assert not old_progressions, (p, old_progressions)
        t = {b: (pow(b, N, p)+pow(b, 3*N, p)) % p if n//N % 4 == 0
             else pow(b, N, p) for b in range(1, p)}
        high = sum(not v for v in t.values())
        squares = sorted({v*v % p for v in t.values()})
        if n//N % 4 == 0:
            assert high > 0 and len(squares) > 2
        V = {0: p-2, d: 1, middle: 1}
        for L in (0, 1):
            corrections = {b: -L*pow(b, d, p) % p if t[b] else 0 for b in t}
            matrix = fast_full_matrix(p, V, t, corrections)
            for j, row in enumerate(matrix):
                allowed = set() if not j else E if j % 2 == 0 else O
                assert all(not value or k in allowed for k, value in enumerate(row)), (p, j)
            repaired = fast_full_matrix(p, {**V, 0: p-3, 4: 1}, t, corrections)
            freq = (N+4) % n
            assert freq not in O and repaired[3][freq] == p-4
            records.append({'p': p, 'N': N, 'widths': widths, 'steps': steps,
                            'box_residues': sorted(K), 'used_residues': sorted(K_actual),
                            'even_weights': sorted(E), 'middle_circle_degree': middle,
                            'high_positions': high, 'coordinate_squares': squares,
                            'correction_nonzero': bool(L), 'matrix_entries': n*n,
                            'forbidden_V4_frequency': freq, 'forbidden_V4_coefficient': p-4,
                            'old_cube_obstructions': obstruction,
                            'old_progression_covers': old_progressions,
                            'scope': 'Full formal symbol model, not an actual Fermat state.'})
    return records


def check_fifth_row_boundary():
    p, N, widths, steps = 383, 191, (2, 1), (17, 162)
    K, proper, fifth, lower = data(N, widths, steps)
    assert proper and fifth and lower
    d, D = p-3, p-3
    g = int(primitive_root(p))
    H = [pow(g, 2*j, p) for j in range(N)]
    values = set()
    for b in H:
        t, Delta = pow(b, 17, p), D*pow(b, -2, p) % p
        c, w = -Delta*t % p, -2*Delta*t*t % p
        assert (w+2*Delta*t*t) % p == 0
        assert (-2+17) % N in K and (-2+34) % N in K
        # With v_d=1 and v_{d-2}=0 the fifth row has coefficient 10.
        assert 10*pow(b, -2, p)*t**3 % p != 0
        values.add(t)
    assert len(values) == N and 49 % N not in K
    E = {k for k in range(6, d+1, 2) if k % N in K}
    O = {(1-k) % (p-1) for k in E}
    t = {b: pow(b, 17, p) for b in range(1, p)}
    matrix = fast_full_matrix(p, {0: p-1, d: 1}, t, {b: 0 for b in t})
    for j in (p-2, d, d-1, d-2):
        allowed = E if j % 2 == 0 else O
        assert all(not value or k in allowed for k, value in enumerate(matrix[j]))
    assert 49 not in O and matrix[d-3][49] == 10
    # A lower circular coefficient contributes exactly five in its other frequency.
    with_lower = fast_full_matrix(p, {0: p-2, d: 1, d-2: 1}, t, {b: 0 for b in t})
    assert with_lower[d-3][49] == 10 and with_lower[d-3][13] == 5
    return {'p': p, 'N': N, 'nonconstant_coordinate_values': len(values),
            'forbidden_fifth_row_frequency': 49, 'coefficient': 10,
            'lower_circle_frequency_if_nonzero': 13, 'lower_coefficient': 5,
            'direct_full_interpolations_for_boundary': 2,
            'scope': 'Highest-four model satisfying the new parameters; the fifth row excludes it.'}


def check_actual_descent():
    p, N, widths, steps = 3511, 90, (2, 1), (79, 27)
    K, proper, fifth, lower = data(N, widths, steps)
    assert proper and fifth and lower and 4 % N not in K
    J = bernoulli_indices(p)
    assert J == [1416, 1724] and all(k % N in K for k in J)
    weights = [p-3, 4]+J
    for e in range(2, 401, 2):
        ell = e*p+1
        if not isprime(ell):
            continue
        ring_mod = fmpz_mod_poly_ctx(ell)
        X = ring_mod([0, 1])
        if (X**e-1).gcd((1-X)**e-1).monic() != 1:
            continue
        xi = pow(int(primitive_root(ell)), e, ell)
        symbols = circular_symbols(p, ell, xi, tuple(-k for k in weights))
        if all(digit for _, digit in symbols):
            break
    else:
        raise AssertionError('No finite auxiliary certificate found')
    relative = [relative_sum(p, k) for k in J]
    digits = [s//(p*p) for s in relative]
    assert all(0 < d < p for d in digits)
    g = int(primitive_root(p))
    detection = [[symbols[j+2][1]*pow(pow(g, b, p), k, p) % p
                  for j, k in enumerate(J)] for b in range(2)]
    assert nmod_mat(detection, p).rank() == 2
    return {'p': p, 'N': N, 'widths': widths, 'steps': steps,
            'residues': sorted(K), 'irregular_indices': J,
            'ell': ell, 'e': e, 'xi': xi, 'symbols': dict(zip(weights, symbols)),
            'wendt_gcd_coefficients': [1], 'relative_sums': dict(zip(J, relative)),
            'nonzero_p_squared_digits': dict(zip(J, digits)),
            'relative_class_number_valuation': 2, 'detection_matrix': detection,
            'scope': 'Regular odd sums use the full Bernoulli spectrum and standard mod-p congruence; existing bounded second-case coverage.'}


def main():
    results = {'polynomial_division': check_polynomial_division(),
               'parameter_family': check_parameter_family(),
               'fifth_row_boundary': check_fifth_row_boundary(),
               'full_models': check_full_models(), 'actual_descent': check_actual_descent()}
    names = (Path(__file__).name, 'verify_second_case_boolean_fibres.py',
             'verify_second_case_progression_modules.py',
             'verify_second_case_involution_descent.py',
             'verify_second_case_sparse_dilation_seed.py')
    results['source_sha256'] = {name: hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
                                for name in names}
    target = Path(__file__).with_name('second_case_quadratic_boxes_checks.json')
    target.write_text(json.dumps(results, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({'polynomial_division': results['polynomial_division'],
                      'fifth_row_boundary': results['fifth_row_boundary'],
                      'actual_descent': results['actual_descent']}, indent=2))
    print('Verified mixed quadratic boxes, eight full models and eight V4 repairs.')


if __name__ == '__main__':
    main()
