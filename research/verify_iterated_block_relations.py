"""Linear certificates and degree recurrences for the uniform tower theorem.

Finite models test the two block lemmas and exact formulas. The actual
arithmetic induction and rational-radical theorem are proved in the text.
No large normal field, infinite group, or actual jump index is computed.
"""
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json

from flint import nmod_mat

ROOT = Path(__file__).resolve().parent


def rref(rows, p, length):
    rows = [[a % p for a in row] for row in rows]
    pivots, rank = [], 0
    for j in range(length):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][j] != 0), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        scale = pow(rows[rank][j], -1, p)
        rows[rank] = [a*scale % p for a in rows[rank]]
        for i in range(len(rows)):
            if i != rank and rows[i][j]:
                scale = rows[i][j]
                rows[i] = [(a-scale*b) % p for a, b in zip(rows[i], rows[rank])]
        pivots.append(j)
        rank += 1
        if rank == len(rows):
            break
    return rows[:rank], pivots


def projection_certificate(p, family_size, families, block_dimension, relation_coefficients):
    blocks = family_size*families
    dimension = blocks*block_dimension
    diagonals = []
    for family in range(families):
        vector = [0]*dimension
        for block in range(family*family_size, (family+1)*family_size):
            vector[block*block_dimension] = 1
        diagonals.append(vector)
    rows = [[sum(coefficient*diagonals[g][k] for g, coefficient in enumerate(coefficients)) % p
             for k in range(dimension)] for coefficients in relation_coefficients]
    reduced, pivots = rref(rows, p, dimension)
    pivot_set = set(pivots)
    free = [i for i in range(dimension) if i not in pivot_set]
    position = {a: i for i, a in enumerate(free)}
    pivot_rows = {j: row for j, row in zip(pivots, reduced)}
    projected = []
    for basis_index in range(dimension):
        if basis_index in position:
            projected.append({position[basis_index]: 1})
        else:
            projected.append({position[j]: -pivot_rows[basis_index][j] % p
                              for j in free if pivot_rows[basis_index][j] != 0})
    coordinates = list(combinations(range(len(free)), 2))
    coordinate_index = {pair: i for i, pair in enumerate(coordinates)}
    local_pairs = [(block*block_dimension+a, block*block_dimension+b)
                   for block in range(blocks) for a, b in combinations(range(block_dimension), 2)]
    matrix = nmod_mat(len(coordinates), len(local_pairs), p)
    for column, (a, b) in enumerate(local_pairs):
        for i, x in projected[a].items():
            for j, y in projected[b].items():
                if i == j:
                    continue
                pair, sign = ((i, j), 1) if i < j else ((j, i), -1)
                row = coordinate_index[pair]
                matrix[row, column] = (int(matrix[row, column])+sign*x*y) % p
    actual_rank = int(matrix.rank())
    expected_rank = blocks*block_dimension*(block_dimension-1)//2
    assert actual_rank == expected_rank
    # Individual blocks and any two sibling blocks survive the quotient.
    for selected in ([0], [0, 1], [blocks-1]):
        columns = [projected[block*block_dimension+k]
                   for block in selected for k in range(block_dimension)]
        dense = [[column.get(j, 0) for column in columns] for j in range(len(free))]
        assert int(nmod_mat(dense, p).rank()) == len(selected)*block_dimension
    return {'p': p, 'family_size': family_size, 'families': families,
            'block_dimension': block_dimension, 'relation_coefficient_rows': relation_coefficients,
            'actual_relation_rank': len(pivots), 'quotient_dimension': len(free),
            'block_exterior_rank': actual_rank,
            'expected_full_block_exterior_rank': expected_rank,
            'matrix_shape': [len(coordinates), len(local_pairs)]}


def block_lemma_certificates():
    cases = [
        (11, 11, 1, 8, [[1]]),
        (13, 13, 1, 3, [[1]]),
        (11, 11, 2, 2, []),
        (11, 11, 2, 2, [[1, 2]]),
        (11, 11, 2, 2, [[1, 0], [0, 1]]),
        (11, 11, 3, 2, [[1, 2, 3], [2, 1, 1]]),
        (13, 13, 3, 2, [[1, 2, 1], [0, 1, 2]]),
    ]
    return [projection_certificate(*case) for case in cases]


def multisocle_certificates():
    records = []
    for p in (11, 13, 19, 37):
        for families in (1, 2, 3):
            # b_(g,s)*(1,s)=lambda_g. Each family must vanish separately.
            variables = families*(p+2)
            rows = []
            for g in range(families):
                offset = g*(p+2)
                for s in range(p):
                    row1, row2 = [0]*variables, [0]*variables
                    row1[offset+s], row1[offset+p] = 1, -1
                    row2[offset+s], row2[offset+p+1] = s, -1
                    rows.extend([row1, row2])
            rank = int(nmod_mat(rows, p).rank())
            assert rank == variables
            assert all((s-r) % p != 0 for r, s in combinations(range(p), 2))
            records.append({'p': p, 'families': families, 'constraint_rank': rank,
                            'unknowns': variables, 'higher_kernel_vectors': 0})
    return records


def degree_recurrences():
    records = []
    for p in (11, 13, 37):
        coefficient = p*(p-3)-1
        for epsilon in (0, 1):
            for jump in (None, 3, 4, 7):
                exponent = p-1+epsilon
                cumulative_jump = 0
                for n in range(3, 10):
                    q = p**(n-3)
                    eta = int(n == jump)
                    cumulative_jump += eta
                    relation_rank = q-eta
                    relative_exponent = p**(n-2)*(p-3)-relation_rank
                    assert relative_exponent == q*coefficient+eta > 0
                    exponent += relative_exponent
                    closed = p-1+epsilon+coefficient*(p**(n-2)-1)//(p-1)+cumulative_jump
                    assert exponent == closed and cumulative_jump <= 1
                    assert relation_rank >= 0
                    records.append({'p': p, 'epsilon': epsilon, 'candidate_jump_layer': jump,
                                    'n': n, 'eta_n': eta,
                                    'relation_rank': str(relation_rank),
                                    'relative_degree_exponent': str(relative_exponent),
                                    'total_degree_exponent': str(exponent),
                                    'candidate_sequence_only': True})
    # The two displayed p=11 fourth-layer candidates include epsilon=1.
    candidates = {int(row['total_degree_exponent']) for row in records
                  if row['p'] == 11 and row['epsilon'] == 1 and row['n'] == 4}
    assert candidates == {1055, 1056}
    return records


def main():
    report = {'scope': 'Finite linear certificates and candidate degree recurrences. Universal arithmetic induction in manuscript. No actual jump layer, large normal field, or full FLT proof computed.',
              'block_exterior_injection_certificates': block_lemma_certificates(),
              'multifamily_socle_constraints': multisocle_certificates(),
              'candidate_degree_recurrences': degree_recurrences(),
              'proved_in_manuscript': {
                  'all_layers_block_relation_induction_p_at_least_11': True,
                  'uniform_maximal_base_abelian_subfield_bound_m_P': True,
                  'all_layers_rational_kernel_zero_given_independent_rational_seed': True,
                  'infinite_union_rational_kernel_zero_given_independent_rational_seed': True,
                  'extra_constant_absorption_occurs_at_most_once': True,
                  'actual_absorption_layer_determined': False,
                  'independence_of_every_original_Fermat_seed_proved_here': False,
                  'strict_original_field_descent_proved': False,
                  'full_FLT_proved': False}}
    sources = [Path(__file__).name,
               'ITERATED_BLOCK_RELATIONS_AND_UNIFORM_RATIONAL_RADICAL_RETENTION.md',
               'DIAGONAL_CONSTANT_DESCENT_AND_THIRD_LAYER_RATIONAL_KERNEL.md',
               'THIRD_LAYER_DIAGONAL_RELATION_AND_ABELIAN_INTERSECTION.md',
               'SINGLE_CIRCULAR_UNIT_CORRECTION_AND_SECOND_LAYER_ABELIANIZATION.md',
               'JOINT_NORM_INDEPENDENCE_AND_ITERATED_SUPPORT.md',
               'NORM_ORBIT_NORMAL_CLOSURE_AND_MAXIMAL_CLASS.md',
               'ODD_DEGREE_ANCESTOR_RECOVERY_AND_POINT_FIELDS.md']
    report['source_sha256'] = {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}
    target = ROOT/'iterated_block_relation_checks.json'
    target.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({'status': 'passed',
                      'block_quotient_models': len(report['block_exterior_injection_certificates']),
                      'socle_constraint_models': len(report['multifamily_socle_constraints']),
                      'candidate_degree_rows': len(report['candidate_degree_recurrences']),
                      'report': str(target)}, ensure_ascii=False))


if __name__ == '__main__':
    main()
