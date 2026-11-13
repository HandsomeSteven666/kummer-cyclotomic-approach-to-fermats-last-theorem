"""Audit two cubic identities, affine boxes and regular high-symbol retention."""

import hashlib
import json
from itertools import permutations, product
from math import comb, prod
from pathlib import Path
from random import Random

from flint import fmpz_mod_poly_ctx, nmod_mat
from sympy import Rational, expand, isprime, primerange, primitive_root, symbols

from verify_second_case_boolean_fibres import fast_full_matrix
from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_sparse_dilation_seed import circular_symbols, relative_sum


def boxes(bounds):
    return list(product(*(range(m+1) for m in bounds)))


def phi(v, steps, N):
    return sum(a*b for a, b in zip(v, steps)) % N


def proper(N, widths, steps):
    return len({phi(v, steps, N) for v in boxes([3*m for m in widths])}) == prod(3*m+1 for m in widths)


def cubics(a, b, c, d, e, f):
    return (a*a*d-2*a*b*c+b**3,
            a*a*f-3*a*b*e+a*c*d+3*b*b*d-2*b*c*c)


def symbolic_identities():
    P, t, v, w = symbols('P t v w')
    row = (P, P*t, P*(t*t+v), P*(t**3+2*v*t),
           P*(t**4+Rational(10, 3)*v*t*t+w),
           P*(t**5+5*v*t**3+3*w*t))
    assert all(expand(F) == 0 for F in cubics(*row))
    S = symbols('S')
    choose = lambda a, k: prod(a-j for j in range(k))/__import__('math').factorial(k)
    # The coefficients 1,2,10/3,5 and 1,3 are independent of the highest S.
    from sympy import cancel
    assert cancel(choose(S-2, 2)/choose(S, 4)/( (S-2)/choose(S, 3))) == 2
    assert cancel(choose(S-2, 3)/choose(S, 5)/( (S-2)/choose(S, 3))) == Rational(10, 3)
    assert cancel(choose(S-2, 4)/choose(S, 6)/( (S-2)/choose(S, 3))) == 5
    assert cancel(choose(S-4, 2)/choose(S, 6)/( (S-4)/choose(S, 5))) == 3
    return {'symbolic_cubic_identities': 2, 'highest_degree_ratio_identities': 4}


def check_quadratic_lemma():
    p = 5
    ring = fmpz_mod_poly_ctx(p)
    X = ring([0, 1])
    polys = [ring(list(v)) for v in product(range(p), repeat=3)]
    pairs = first_solutions = 0
    for A in polys[1:]:
        for B in polys:
            T, rem = divmod(B, A)
            if not rem and T.degree() <= 0:
                continue
            for C in polys:
                pairs += 1
                D, rem = divmod(2*A*B*C-B**3, A*A)
                if rem or D.degree() > 2:
                    continue
                first_solutions += 1
                # Second cubic is linear in the last two quadratic polynomials.
                rhs = 2*B*C*C-A*C*D-3*B*B*D
                columns = [A*A*X**j for j in range(3)]+[-3*A*B*X**j for j in range(3)]
                rows = [[int(poly[k]) for poly in columns] for k in range(7)]
                augmented = [row+[int(rhs[k])] for k, row in enumerate(rows)]
                assert nmod_mat(rows, p).rank() < nmod_mat(augmented, p).rank()
    assert first_solutions > 0
    # Five entries admit a genuine nonconstant quotient; the sixth has a pole.
    A, B, C, D, E = X*X, X, ring([3]), ring([0]), ring([0])
    assert A*A*D-2*A*B*C+B**3 == 0
    needed = 2*B*C*C-A*C*D-3*B*B*D+3*A*B*E
    _, rem = divmod(needed, A*A)
    assert rem
    return {'field': p, 'nonconstant_quotient_triples_tested': pairs,
            'first_cubic_solutions': first_solutions, 'six_polynomial_extensions': 0}


def direct_rows(p, V, b, t, correction):
    n = p-1
    if not t:
        assert not correction
        return [0]*n
    def value(x):
        return sum(a*pow(x % p, k, p) for k, a in V.items()) % p
    raw = [(value(b*(i-t))-value(b*i)+correction*int(i == t)) % p for i in range(1, p)]
    mean = -sum(raw) % p
    return [-sum((a-mean)*pow(i, -j, p) for i, a in enumerate(raw, 1)) % p
            for j in range(n)]


def check_actual_coefficient_identities():
    random = Random(20261113)
    top_checks = lower_checks = 0
    for p in primerange(19, 102):
        d = p-3
        for trial in range(5):
            V = {k: random.randrange(p) for k in range(2, d+1, 2)}
            V[0] = -sum(V.values()) % p
            for b in (1, 2, p-1):
                t = 0 if trial == 0 else random.randrange(1, p)
                correction = random.randrange(p) if t else 0
                C = direct_rows(p, V, b, t, correction)
                six = [C[p-1-h] for h in range(1, 7)]
                assert all(F % p == 0 for F in cubics(*six))
                top_checks += 1
        for S in range(8, d+1, 2):
            V = {k: random.randrange(p) for k in range(2, S, 2)}
            V[S] = 1
            V[0] = -sum(V.values()) % p
            b, t = 2, random.randrange(1, p)
            C = direct_rows(p, V, b, t, 0)
            six = [C[S-h]*pow((-1)**h*comb(S, h), -1, p) % p for h in range(1, 7)]
            assert all(F % p == 0 for F in cubics(*six))
            assert six[1] == six[0]*t % p
            lower_checks += 1
    return {'top_six_interpolations': top_checks, 'lower_highest_six_interpolations': lower_checks}


def check_shift_lifting():
    records = []
    for N, widths, steps in ((19, (2,), (12,)), (35, (2, 1), (13, 14)),
                              (191, (2, 1), (17, 162))):
        assert proper(N, widths, steps)
        source = boxes(widths)
        target = {phi(v, steps, N): v for v in boxes([2*m for m in widths])}
        checks = lifts = 0
        for bits in product(range(2), repeat=len(source)):
            support = [v for v, bit in zip(source, bits) if bit]
            if not support:
                continue
            for shift in range(N):
                checks += 1
                translated = [(shift+phi(v, steps, N)) % N for v in support]
                if not all(k in target for k in translated):
                    continue
                vectors = {tuple(a-b for a, b in zip(target[k], v))
                           for k, v in zip(translated, support)}
                assert len(vectors) == 1
                lifts += 1
        records.append({'N': N, 'widths': widths, 'steps': steps,
                        'support_shift_pairs': checks, 'unique_monomial_lifts': lifts})
    return records


def check_mixed_radix_family():
    records = []
    total = 0
    for r in range(1, 6):
        for widths in product((1, 2), repeat=r):
            steps = [1]
            for m in widths[:-1]:
                steps.append(steps[-1]*(3*m+1))
            N = prod(3*m+1 for m in widths)
            assert proper(N, widths, steps)
            assert sum(a*b for a, b in zip(widths, steps)) == (N-1)//3
            offset = (N+2)//3 if N % 2 else (4-N)//6
            assert (2*offset+sum(a*b for a, b in zip(widths, steps))) % N == 1
            K = {(offset+phi(v, steps, N)) % N for v in boxes(widths)}
            assert {(1-k) % N for k in K} == K
            for x, y in product(K, repeat=2):
                if x != y:
                    difference = (y-x) % N
                    assert not ((x+2*difference) % N in K and (x+3*difference) % N in K)
            total += N
            records.append({'widths': widths, 'N': N, 'offset': offset,
                            'steps': steps, 'character_count': len(K)})
    assert len(records) == 62 and total == 177155
    return {'parameter_sets': len(records), 'triple_box_characters': total, 'rows': records}


def cube_embedding(n, E):
    r = len(E)
    for reflected in product(range(2), repeat=r):
        chosen = [(1-k) % n if bit else k for k, bit in zip(E, reflected)]
        for values in permutations(chosen):
            offset = values[0]
            first = [(k-offset) % n for k in values[1:]]
            steps = first+[(1-2*offset-sum(first)) % n]
            if proper(n, [1]*r, steps):
                K = {(offset+phi(v, steps, n)) % n for v in boxes([1]*r)}
                assert set(E) | {(1-k) % n for k in E} <= K
                return {'N': n, 'offset': offset, 'widths': [1]*r, 'steps': steps,
                        'residues': sorted(K)}
    return None


def check_actual_spectra():
    catalogue = Path(__file__).with_name('second_case_support_elimination_checks.json')
    rows = json.loads(catalogue.read_text())['rows']
    records = []
    for row in rows:
        p, E = row['p'], row['indices']
        assert isprime(p) and bernoulli_indices(p) == E
        embedding = cube_embedding(p-1, E)
        s = None
        if embedding:
            K = set(embedding['residues'])
            s = next(k for k in range(p-3, p-10, -2) if k not in K)
            assert s >= 8 and s not in E
        records.append({'p': p, 'indices': E, 'embedding': embedding, 'regular_retention_weight': s})
    failed = [r['p'] for r in records if r['embedding'] is None]
    assert failed == [809]
    assert sum(len(r['indices']) == 3 and r['embedding'] is not None for r in records) == 16
    return {'independently_recomputed_spectra': len(records), 'affine_cube_passes': len(records)-len(failed),
            'failures': failed, 'rows': records}


def check_full_models_and_boundaries():
    records = []
    for p, N, offset, widths, steps in ((29, 7, 5, (2,), (6,)),
                                       (191, 19, 17, (2,), (12,)),
                                       (983, 491, 489, (2, 2), (17, 231))):
        assert isprime(p) and (p-1) % N == 0 and proper(N, widths, steps)
        n, d = p-1, p-3
        K = {(offset+phi(v, steps, N)) % N for v in boxes(widths)}
        E = {k for k in range(6, d+1, 2) if k % N in K}
        O = {(1-k) % n for k in E}
        s = next(k for k in range(d, d-7, -2) if k % N not in K)
        assert s >= 8
        t = {b: pow(b, N, p) for b in range(1, p)}
        for L in (0, 1):
            correction = {b: -L*pow(b, d, p) % p for b in t}
            matrix = fast_full_matrix(p, {0: p-1, d: 1}, t, correction)
            for j, row in enumerate(matrix):
                allowed = set() if not j else E if j % 2 == 0 else O
                assert all(not value or k in allowed for k, value in enumerate(row)), (p, j)
            repaired = fast_full_matrix(p, {0: p-2, d: 1, s: 1}, t, correction)
            freq = (s+N) % n
            assert freq not in O and repaired[s-1][freq] == (-s) % p
            records.append({'p': p, 'N': N, 'offset': offset, 'widths': widths,
                            'steps': steps, 'residues': sorted(K), 'contains_weight_four': 4 % N in K,
                            'correction_nonzero': bool(L), 'regular_retention_weight': s,
                            'forbidden_frequency': freq, 'forbidden_coefficient': (-s) % p,
                            'matrix_entries': n*n,
                            'scope': 'Full formal symbol model; the regular high-symbol repair excludes it.'})
    # Low highest degree cannot simply be omitted from the theorem.
    p, N, offset, widths, steps = 179, 89, -2, (2, 1), (-6, 17)
    assert proper(N, widths, steps)
    E = {92, 104, 170}
    K = {(offset+phi(v, steps, N)) % N for v in boxes(widths)}
    assert {k % N for k in E} | {(1-k) % N for k in E} <= K and 4 not in K
    t = {b: pow(b, 83, p) for b in range(1, p)}
    matrix = fast_full_matrix(p, {0: p-1, 4: 1}, t, {b: 0 for b in t})
    O = {(1-k) % (p-1) for k in E}
    for j, row in enumerate(matrix):
        allowed = set() if not j else E if j % 2 == 0 else O
        assert all(not value or k in allowed for k, value in enumerate(row))
    # Six quadratic entries on a five-point torus are insufficient for ordinary-ring inference.
    p = 11
    ring = fmpz_mod_poly_ctx(p)
    X = ring([0, 1])
    six = (X*X, X, ring([6]), ring([0]), ring([0]), 6*X*X)
    F, G = cubics(*six)
    assert F == 0 and G and G % (X**5-1) == 0
    return {'full_highest_models': records,
            'low_degree_countermodel': {'p': 179, 'N': 89, 'even_weights': sorted(E),
                                        'highest_circle_degree': 4, 'coordinate_exponent': 83,
                                        'scope': 'Full formal matrix, not a Fermat state.'},
            'failed_lift_boundary': {'field': 11, 'torus_order': 5,
                                    'scope': 'Two cubics hold in the character quotient but not in the ordinary polynomial ring.'}}


def check_actual_descent(spectra):
    p, E = 1217, [784, 866, 1118]
    row = next(r for r in spectra['rows'] if r['p'] == p)
    embedding, s = row['embedding'], row['regular_retention_weight']
    weights = [s]+E
    for e in range(2, 501, 2):
        ell = e*p+1
        if not isprime(ell):
            continue
        ring = fmpz_mod_poly_ctx(ell)
        X = ring([0, 1])
        if (X**e-1).gcd((1-X)**e-1).monic() != 1:
            continue
        xi = pow(int(primitive_root(ell)), e, ell)
        digits = circular_symbols(p, ell, xi, tuple(-k for k in weights))
        if all(digit for _, digit in digits):
            break
    else:
        raise AssertionError('No finite auxiliary certificate found')
    relative = [relative_sum(p, k) for k in E]
    g = int(primitive_root(p))
    detection = [[digits[j+1][1]*pow(pow(g, b, p), k, p) % p
                  for j, k in enumerate(E)] for b in range(3)]
    assert nmod_mat(detection, p).rank() == 3
    return {'p': p, 'irregular_indices': E, 'embedding': embedding,
            'regular_retention_weight': s, 'ell': ell, 'e': e, 'xi': xi,
            'symbols': dict(zip(weights, digits)), 'wendt_gcd_coefficients': [1],
            'relative_sums_mod_p_cubed': dict(zip(E, relative)),
            'relative_valuation_two_digits': dict(zip(E, [x//(p*p) for x in relative])),
            'relative_class_number_valuation': 3, 'detection_matrix': detection,
            'scope': 'Regular sums use the full Bernoulli spectrum and mod-p congruence; existing bounded coverage.'}


def main():
    results = {'symbolic': symbolic_identities(), 'quadratic_lemma': check_quadratic_lemma(),
               'actual_coefficient_identities': check_actual_coefficient_identities(),
               'shift_lifting': check_shift_lifting(), 'mixed_radix': check_mixed_radix_family(),
               'actual_spectra': check_actual_spectra(),
               'formal_models': check_full_models_and_boundaries()}
    results['actual_descent'] = check_actual_descent(results['actual_spectra'])
    names = (Path(__file__).name, 'verify_second_case_boolean_fibres.py',
             'verify_second_case_involution_descent.py', 'verify_second_case_sparse_dilation_seed.py',
             'second_case_support_elimination_checks.json')
    results['source_sha256'] = {name: hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
                                for name in names}
    target = Path(__file__).with_name('second_case_six_coefficient_rigidity_checks.json')
    target.write_text(json.dumps(results, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({k: v for k, v in results.items()
                      if k not in ('actual_spectra', 'formal_models', 'source_sha256', 'mixed_radix')}, indent=2))
    print('Verified six-coefficient rigidity; 117/118 spectra have a proper affine cube.')


if __name__ == '__main__':
    main()
