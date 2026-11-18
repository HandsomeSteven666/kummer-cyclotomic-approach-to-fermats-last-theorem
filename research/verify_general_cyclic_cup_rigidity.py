"""Exact finite checks for cyclic constraints on general radical spaces.

Arithmetic input is imported from an already certified finite report. Synthetic
forms below are not asserted to be realized by a cyclotomic field.
"""
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations
from pathlib import Path
import json

import sympy as sp
from flint import nmod_mat

from finite_field_cup_row_checks import check_single_rows
from verify_finite_anchor_cup_reconstruction import full_rank_witness

ROOT = Path(__file__).resolve().parent


def skew_forms(p, weights, edges):
    r = len(weights)
    forms = {}
    for a, b, coefficient in edges:
        l = (2 - weights[a] - weights[b]) % (p - 1)
        assert l != 0 and l % 2 == 0
        form = forms.setdefault(l, [[0] * r for _ in range(r)])
        form[a][b] = coefficient % p
        form[b][a] = -coefficient % p
    return forms


def detection_rows(p, weights, forms):
    r = len(weights)
    rows, labels = [], []
    for l, form in sorted(forms.items()):
        for a, row in enumerate(form):
            for b, coefficient in enumerate(row):
                if coefficient:
                    assert (weights[a] + weights[b] + l - 2) % (p - 1) == 0
                assert (coefficient + form[b][a]) % p == 0
            rows.append(row)
            labels.append([l, a])
    assert all(len(row) == r for row in rows)
    return rows, labels


def direct_system(p, weights, forms):
    r = len(weights)
    H = list(range(1, (p + 1) // 2))
    columns = (len(H) - 1) * r

    def canonical(a):
        a %= p
        return min(a, p - a)

    def edge(test, a, b):
        row = [0] * columns
        for l, form in forms.items():
            g = (pow(b - a, l, p) - pow(a, l, p)
                 - pow(b, l, p) + 1) % p
            for coordinate, coefficient in enumerate(form[test]):
                for point, sign in ((a, 1), (b, -1)):
                    point = canonical(point)
                    if point != 1:
                        slot = (point - 2) * r + coordinate
                        row[slot] = (row[slot] + sign * coefficient * g) % p
        return row

    difference, cycle = [], []
    for test in range(r):
        for a, b in combinations(H, 2):
            forward, reflected = edge(test, a, b), edge(test, a, -b)
            difference.append([(x - y) % p for x, y in zip(forward, reflected)])
            if a != 1:
                sides = [edge(test, 1, a), edge(test, a, b), edge(test, b, 1)]
                cycle.append([sum(x) % p for x in zip(*sides)])
    rank_difference = int(nmod_mat(difference, p).rank())
    rank_joint = int(nmod_mat(difference + cycle, p).rank())
    detector, _ = detection_rows(p, weights, forms)
    detector_rank = int(nmod_mat(detector, p).rank())
    assert rank_joint == (len(H) - 1) * detector_rank
    return {
        'p': p, 'weights_with_multiplicity': weights, 'columns': columns,
        'difference_rank': rank_difference, 'joint_rank': rank_joint,
        'detector_rank': detector_rank, 'blind_dimension': r - detector_rank,
        'anchored_kernel_dimension': columns - rank_joint,
        'synthetic_not_actual_arithmetic': True,
    }


def cyclic_symbolic_identity():
    e = sp.symbols('e0:3')
    o = sp.symbols('o0:3')
    w = sp.Symbol('omega')

    # A separate polynomial encoding assigns independent coefficients to all
    # even-even and odd-odd pairs and all shared-omega terms.
    symbols = list(e) + list(o) + [w]
    pairs = list(combinations(symbols, 2))
    basis = {pair: sp.Symbol('b' + str(i)) for i, pair in enumerate(pairs)}
    position = {x: i for i, x in enumerate(symbols)}

    def B(x, y):
        result = 0
        for a, aa in x.items():
            for b, bb in y.items():
                if a == b:
                    continue
                if position[a] < position[b]:
                    result += aa * bb * basis[(a, b)]
                else:
                    result -= aa * bb * basis[(b, a)]
        return result

    even = sum(B({e[i]: 1}, {e[j]: 1}) for i, j in ((0, 1), (1, 2), (2, 0)))
    collapsed = B({e[0]: 1, e[2]: -1}, {e[1]: 1, e[2]: -1})
    shared = sum(B({e[i]: 1, e[j]: -1}, {w: 1})
                 for i, j in ((0, 1), (1, 2), (2, 0)))
    assert sp.expand(even - collapsed) == 0
    assert sp.expand(shared) == 0
    odd = sum(B({o[i]: 1}, {o[j]: 1}) for i, j in ((0, 1), (1, 2), (2, 0)))
    assert odd != 0 and even != 0  # They must not be discarded by linearity.
    s, t, u, a = sp.symbols('s t u a')

    def path_edge(x, y):
        return a * (x - y) * (1 + 6 * x * y) - 2 * a * (x*x - y*y)

    residual = sp.expand(path_edge(s, t) + path_edge(t, u) + path_edge(u, s))
    assert sp.expand(residual - 6*a*(s-t)*(s-u)*(t-u)) == 0
    return {'full_exterior_cyclic_identity': True,
            'even_and_odd_quadratic_terms_not_identically_zero': True,
            'path_cyclic_residual_factorization': str(sp.factor(residual))}


def multiplicity_controls():
    p, weights = 17, [4, 4, 8]
    forms = skew_forms(p, weights, [(0, 2, 1), (1, 2, 2)])
    blind = [-2, 1, 0]
    rows, _ = detection_rows(p, weights, forms)
    assert all(sum(a*b for a, b in zip(row, blind)) % p == 0 for row in rows)
    failed = direct_system(p, weights, forms)
    assert failed['blind_dimension'] == 1 and failed['anchored_kernel_dimension'] == 7
    failed['blind_vector'] = [v % p for v in blind]
    failed['all_coordinate_vertices_nonisolated'] = True
    points = list(range(1, (p+1)//2))
    values = [[(i*i-1)*v % p for v in blind] for i in points]
    assert len(set(map(tuple, values))) == len(points)
    for a, b in combinations(range(len(points)), 2):
        i, j = points[a], points[b]
        delta = [(x-y) % p for x, y in zip(values[a], values[b])]
        for form in forms.values():
            assert all(sum(x*y for x, y in zip(row, delta)) % p == 0 for row in form)
        for test in range(len(weights)):
            raw = sum(
                (pow(j-i, l, p)-pow(i, l, p)-pow(j, l, p)+1)
                * sum(form[test][k]*delta[k] for k in range(len(weights)))
                for l, form in forms.items()) % p
            # omega=0 and B(U,U)=0 in this synthetic model. Thus this is the
            # whole centered equation, including its e_j term, not only a
            # difference or cyclic projection.
            assert raw == 0
    failed['injective_blind_configuration_satisfies_full_centered_cup_relations'] = True
    failed['common_Fermat_factors_or_integer_Galois_covariance_claimed'] = False
    p, weights = 29, [4, 4, 8, 12]
    forms = skew_forms(p, weights, [(0, 2, 1), (1, 2, 2), (0, 3, 1), (1, 3, 3)])
    passed = direct_system(p, weights, forms)
    assert passed['blind_dimension'] == 0
    return [failed, passed]


def path_controls():
    records = []
    for p in (13, 17, 29, 37, 41, 53, 61, 73, 89, 97):
        c = (p - 1) // 2
        weights = [c-2, c, c+2]
        forms = skew_forms(p, weights, [(0, 1, 2), (0, 2, 5)])
        result = direct_system(p, weights, forms)
        assert result['difference_rank'] == result['columns'] - 1
        assert result['joint_rank'] == result['columns']
        assert sum(weights) % (p-1) != 2
        s, t, u = 1, 4, 9
        residual = 6*2*(s-t)*(s-u)*(t-u) % p
        assert residual
        result.update({'triangle_1_2_3_residual': residual,
                       'three_distinct_character_sum_mod_p_minus_1': sum(weights) % (p-1),
                       'cyclic_exclusion_for_both_mod_8_classes': True})
        records.append(result)
    return records


def nonisotropic_control():
    p, weights, r = 37, [4, 12, 22], 3
    volume = {}
    for perm in permutations(range(r)):
        inversions = sum(perm[a] > perm[b] for a in range(r) for b in range(a+1, r))
        volume[perm] = -1 if inversions % 2 else 1

    def T(a, b, c):
        return volume.get((a, b, c), 0) % p

    forms = {weights[c]: [[T(b, c, a) for b in range(r)] for a in range(r)]
             for c in range(r)}
    rows, _ = detection_rows(p, weights, forms)
    assert int(nmod_mat(rows, p).rank()) == 3
    quadratic_rows = [[T(a, b, c) for c in range(r)] for a, b in combinations(range(r), 2)]
    assert int(nmod_mat(quadratic_rows, p).rank()) == 3
    # Z(U)=0, so no test row can be linearized by this procedure initially.
    return {'p': p, 'weights': weights, 'N_dimension': 0, 'Z_U_dimension': 0,
            'peeling_stalls_in_dimension': 3, 'fully_alternating': True,
            'arithmetic_realization_claimed': False,
            'full_Fermat_configuration_claimed': False}


def kernel_basis(rows, ncols, p):
    """Small independent RREF; empty row sets have the full kernel."""
    matrix = [[v % p for v in row] for row in rows]
    pivots, pivot_row = [], 0
    for column in range(ncols):
        selected = next((i for i in range(pivot_row, len(matrix)) if matrix[i][column]), None)
        if selected is None:
            continue
        matrix[pivot_row], matrix[selected] = matrix[selected], matrix[pivot_row]
        inverse = pow(matrix[pivot_row][column], -1, p)
        matrix[pivot_row] = [v * inverse % p for v in matrix[pivot_row]]
        for i in range(len(matrix)):
            if i != pivot_row and matrix[i][column]:
                coefficient = matrix[i][column]
                matrix[i] = [(a - coefficient*b) % p
                             for a, b in zip(matrix[i], matrix[pivot_row])]
        pivots.append(column)
        pivot_row += 1
    basis = []
    for free in range(ncols):
        if free in pivots:
            continue
        vector = [0] * ncols
        vector[free] = 1
        for i, column in enumerate(pivots):
            vector[column] = -matrix[i][free] % p
        assert all(sum(a*b for a, b in zip(row, vector)) % p == 0 for row in rows)
        basis.append(vector)
    return basis


def peeling_control():
    p, weights, r = 37, [4, 12, 22, 24], 4
    volume = {}
    for perm in permutations(range(3)):
        sign = (-1) ** sum(perm[a] > perm[b] for a in range(3) for b in range(a+1, 3))
        volume[perm] = sign
    forms = {weights[c]: [[volume.get((b, c, a), 0) % p for b in range(r)]
                          for a in range(r)] for c in range(3)}
    forms.update(skew_forms(p, weights, [(0, 3, 5)]))
    detector, _ = detection_rows(p, weights, forms)
    assert int(nmod_mat(detector, p).rank()) == 4
    standard = [[int(a == b) for b in range(r)] for a in range(r)]

    def T(x, y, z):
        return sum(x[a]*y[b]*z[c]*coefficient
                   for (a, b, c), coefficient in volume.items()) % p

    W, dimensions, tests, witnesses = standard, [r], [], []
    while W:
        z_rows = [[T(x, y, e) for e in standard] for x, y in combinations(W, 2)]
        Z = kernel_basis(z_rows, r, p)
        tests.append(len(Z))
        equations = [[sum(v[a]*form[a][b]*w[b] for a in range(r) for b in range(r)) % p
                      for w in W] for form in forms.values() for v in Z]
        coefficients = kernel_basis(equations, len(W), p)
        new_W = [[sum(c[i]*W[i][j] for i in range(len(W))) % p for j in range(r)]
                 for c in coefficients]
        witnesses.append({'W_basis': W, 'Z_basis': Z, 'next_W_basis': new_W})
        dimensions.append(len(new_W))
        if len(new_W) == len(W):
            break
        W = new_W
    assert dimensions == [4, 3, 1, 0] and tests == [1, 3, 4]
    return {'p': p, 'weights': weights, 'W_dimensions': dimensions, 'Z_dimensions': tests,
            'nonzero_U_cup_U_retained': True, 'N_dimension': 0,
            'exact_basis_witnesses': witnesses, 'arithmetic_realization_claimed': False}


def actual_controls():
    previous = json.loads((ROOT/'finite_anchor_cup_reconstruction_checks.json').read_text(encoding='utf-8'))
    assert previous['Sharifi_partial_surjectivity_theorem_imported']
    assert previous['complete_range_second_case_branch_closed_with_listed_inputs']
    for source, digest in previous['source_sha256'].items():
        assert sha256((ROOT/source).read_bytes()).hexdigest() == digest
    records = []
    for case in previous['cases']:
        p, J = case['p'], case['irregular_indices']
        assert case['relative_class_certificate']['upper_bound_R_plus_dimension'] == len(J)
        alpha = case['finite_anchor_certificate']['normalized_actual_trilinear_matrix']
        r, forms = len(J), {}
        assert all((a+b) % (p-1) not in J for a in J for b in J)
        resonant_triples = [list(t) for t in combinations_with_replacement(J, 3)
                            if sum(t) % (p-1) == 2]
        assert not resonant_triples
        for a in range(r):
            for b in range(a+1, r):
                if alpha[a][b]:
                    l = (2 - J[a] - J[b]) % (p-1)
                    assert l
                    form = forms.setdefault(l, [[0]*r for _ in range(r)])
                    form[a][b], form[b][a] = alpha[a][b], alpha[b][a]
        rows, labels = detection_rows(p, J, forms)
        witness = full_rank_witness(rows, r, p)
        assert witness is not None
        assert int(nmod_mat(rows, p).rank()) == r
        records.append({'p': p, 'weights': J,
                        'odd_cup_spectral_condition': True,
                        'even_cup_spectral_condition_including_repetitions': True,
                        'N_dimension': 0, 'detector_row_labels': labels,
                        'detector_full_rank_minor': witness,
                        'anchored_joint_rank_from_theorem': ((p-1)//2-1)*r,
                        'actual_cup_values_imported_from_prior_certificate': True,
                        'new_coverage': False})
    assert len(records) == 14
    return records


def main():
    symbolic = cyclic_symbolic_identity()
    rows = [check_single_rows(p) for p in (31, 41, 43)]
    multiplicity = multiplicity_controls()
    paths = path_controls()
    nonisotropic = nonisotropic_control()
    peeling = peeling_control()
    actual = actual_controls()
    sources = [
        'GENERAL_CYCLIC_CUP_RIGIDITY_AND_BLIND_SUBSPACE.md',
        'verify_general_cyclic_cup_rigidity.py',
        'GENERAL_ROOT_IDEAL_CUP_CORRECTION.md',
        'GENERAL_JOINT_CUP_RADICAL.md',
        'STATE_PRODUCT_IDENTITY_AND_CUP_RADICAL_LIMIT.md',
        'FINITE_FIELD_CUP_ROW_RIGIDITY.md', 'finite_field_cup_row_checks.py',
        'CYCLIC_CUP_ELIMINATION_AND_ISOTROPIC_DEEP_SPACE.md',
        'QUADRATIC_CUP_ROW_PEELING.md',
        'JOINT_CUP_CONFIGURATION_AND_FOURIER_BLOCKS.md',
        'finite_anchor_cup_reconstruction_checks.json',
        'verify_finite_anchor_cup_reconstruction.py',
        'FOURIER_BLOCKS_AND_CONNECTED_CUP_RESONANCE.md',
        'INVOLUTION_FILTERED_CUP_DESCENT.md',
    ]
    report = {
        'symbolic_cyclic_checks': symbolic, 'single_row_profiles': rows,
        'multiplicity_controls': multiplicity, 'formal_path_controls': paths,
        'nonisotropic_failure_control': nonisotropic,
        'nonisotropic_peeling_success_control': peeling,
        'actual_arithmetic_controls': actual,
        'general_nonprincipal_cyclic_identity_proved_in_manuscript': True,
        'exact_linear_kernel_U_mod_N_proved_in_manuscript': True,
        'nonprincipal_subspace_peeling_proved_in_manuscript': True,
        'proof_requires_P_plus_or_unit_basis_for_U': False,
        'all_arithmetic_blind_spaces_claimed_zero': False,
        'formal_controls_claimed_actual': False,
        'prior_Fourier_and_path_results_identified_as_preexisting': True,
        'exact_kernel_and_complete_cup_boundary_previously_proved_2026_11_13': True,
        'this_report_claimed_a_new_exact_kernel_theorem': False,
        'external_global_cup_ideal_formula_imported': True,
        'new_exponent_coverage_claimed': False, 'full_FLT_proved': False,
        'source_sha256': {s: sha256((ROOT/s).read_bytes()).hexdigest() for s in sources},
    }
    (ROOT/'general_cyclic_cup_rigidity_checks.json').write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({'actual_primes_reused': len(actual), 'formal_paths': len(paths),
                      'multiplicity_models': len(multiplicity),
                      'single_row_blocks': sum(len(x['blocks']) for x in rows),
                      'reflection_identities': sum(x['reflection_identities'] for x in rows),
                      'full_FLT_proved': False}))


if __name__ == '__main__':
    main()
