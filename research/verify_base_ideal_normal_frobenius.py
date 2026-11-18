"""Exact witnesses for base ideal transport and normal-tower Frobenius.

Includes all projective cusps with normalization multiplicities. Finite
graphs do not by themselves prove arithmetic realization of the full tower.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json

import sympy as sp
from verify_norm_orbit_normal_closure import rank_mod

ROOT = Path(__file__).resolve().parent
PRIMES = (7, 11, 13, 17, 19, 23, 29, 37, 43, 59, 73, 97)


def geometric_degrees_and_divisors():
    records = []
    for p in PRIMES:
        i, j, t = 1, 2, 3
        # Columns: X^p-1, R_ij/C, (D/C)R_tj; rows at all p roots.
        rows = [[1, int(s in (i, p-i))-int(s in (j, p-j)),
                 int(s in (t, p-t))-int(s in (j, p-j))] for s in range(p)]
        assert rank_mod(rows, p) == 3
        g = (p-1)*(p-2)//2
        g_cover = 1+p**3*(p-3)//2
        assert 2*g_cover-2 == p*p*(2*g-2)
        assert Fraction(2*p**3, p*p) == 2*p
        records.append({'p': p, 'three_radicand_valuation_rank': 3,
                        'degree_to_X_line': p**3, 'source_projection_degree': p*p,
                        'target_projection_degree': 2*p, 'Fermat_genus': g,
                        'cover_genus': g_cover, 'source_projection_unramified_RH': True})
    return records


def base_ideal_exponents():
    records = []
    for p in PRIMES:
        # Several base primes, different depths and residue degrees, multiple
        # independent C_p orbits over each base prime. Read ideal exponents,
        # rather than only an absolute norm.
        original, selected = Counter(), Counter()
        orbits = [(2, 1, 1), (2, 3, 2), (5, 2, 3), (11, 5, 4)]
        for base_prime, depth, residue_degree in orbits:
            for s in range(p):
                original[base_prime] += depth*residue_degree
                if s in (3, p-3):
                    selected[base_prime] += depth*residue_degree
        assert all(p*selected[q] == 2*original[q] for q in original)
        next_norm = {q: p*p*selected[q] for q in selected}
        assert next_norm == {q: 2*p*original[q] for q in original}
        # Product of all conjugate partial supports gives exponent exactly 2
        # at EVERY old label, independently of the chosen t.
        for t in range(1, (p+1)//2):
            multiplicities = [sum((s+a) % p in (t, p-t) for a in range(p))
                              for s in range(p)]
            assert multiplicities == [2]*p
        records.append({'p': p, 'base_ideal_exponents_before': dict(original),
                        'base_ideal_exponents_after': next_norm,
                        'all_base_prime_supports_preserved': True,
                        'conjugate_partial_support_multiplicities': [2]*p,
                        'model_is_not_claimed_an_actual_Fermat_state': True})
    return records


def correspondence_graph(p, ell):
    assert sp.isprime(ell) and (ell-1) % p == 0
    zeta = pow(int(sp.primitive_root(ell)), (ell-1)//p, ell)
    roots = defaultdict(list)
    for a in range(ell):
        roots[pow(a, p, ell)].append(a)
    i, j, t = 1, 2, 3

    def inv(a):
        return pow(a % ell, -1, ell)

    def trace(b):
        return (2-pow(zeta, b, ell)-pow(zeta, (-b) % p, ell)) % ell

    ti, tj, tt = [trace(a) for a in (i, j, t)]
    C = tj*(ti-tt)*inv(ti*(tj-tt)) % ell
    D = (1-C) % ell
    A, B = tj*inv(ti*C) % ell, D*tj*inv(C*tt) % ell
    assert all(v % ell for v in (C, D, A, B)) and (A-B) % ell == 1
    unity = [pow(zeta, s, ell) for s in range(p)]
    label = {v: s for s, v in enumerate(unity)}
    vertices = [(x, z, 1) for x in range(ell)
                for z in roots[(pow(x, p, ell)-1) % ell]]
    vertices += [(1, rho, 0) for rho in unity]
    vertex_set = set(vertices)
    assert len(vertices) == len(vertex_set)
    edges = {}
    cusp_multiplicity_examples = []

    def add_unit_fibre(a, b):
        if a not in roots or b not in roots:
            return {}
        return {(v, w, 1): 1 for v in roots[a] for w in roots[b]}

    for P in vertices:
        x, z, h = P
        if h == 0 or x == 0:
            targets = add_unit_fibre(A, B)
        else:
            fi = (x-unity[i])*(x-unity[-i % p]) % ell
            fj = (x-unity[j])*(x-unity[-j % p]) % ell
            ft = (x-unity[t])*(x-unity[-t % p]) % ell
            if z != 0:
                assert fi and fj and ft
                targets = add_unit_fibre(A*fi*inv(fj) % ell, B*ft*inv(fj) % ell)
            else:
                s = label[x]
                if s in (i, p-i):
                    derivative = (2*x-unity[i]-unity[-i % p]) % ell
                    leading = A*derivative*x*inv(p*fj) % ell
                    targets = ({(0, w, 1): p for w in roots[ell-1]}
                               if leading in roots else {})
                elif s in (t, p-t):
                    derivative = (2*x-unity[t]-unity[-t % p]) % ell
                    leading = B*derivative*x*inv(p*fj) % ell
                    targets = ({(v, 0, 1): p for v in unity}
                               if leading in roots else {})
                elif s in (j, p-j):
                    derivative = (2*x-unity[j]-unity[-j % p]) % ell
                    leading = A*fi*p*inv(derivative*x) % ell
                    targets = ({(1, rho, 0): p for rho in unity}
                               if leading in roots else {})
                else:
                    targets = add_unit_fibre(A*fi*inv(fj) % ell, B*ft*inv(fj) % ell)
                if targets and any(wt > 1 for wt in targets.values()):
                    cusp_multiplicity_examples.append({'source': P,
                                                       'distinct_targets': len(targets),
                                                       'weight_per_target': p,
                                                       'normalization_fibre_size': sum(targets.values())})
        assert set(targets).issubset(vertex_set)
        assert sum(targets.values()) in (0, p*p)
        edges[P] = targets
    incoming = Counter()
    for targets in edges.values():
        for Q, weight in targets.items():
            incoming[Q] += weight
    assert max(incoming.values(), default=0) <= 2*p
    allowed = {P for P in vertices if sum(edges[P].values()) == p*p}
    prune_counts = [len(allowed)]
    while allowed:
        next_allowed = {P for P in allowed if set(edges[P]).issubset(allowed)}
        assert len(next_allowed) < len(allowed)
        allowed = next_allowed
        prune_counts.append(len(allowed))
    canonical = sorted((P, sorted(targets.items())) for P, targets in edges.items())
    return {'p': p, 'ell': ell, 'Fermat_projective_points': len(vertices),
            'fully_split_source_vertices': prune_counts[0],
            'weighted_edges': sum(incoming.values()),
            'max_incoming_cover_points': max(incoming.values(), default=0),
            'forward_closed_split_set_pruning_sizes': prune_counts,
            'maximal_full_fibre_closed_set_empty': True,
            'normalization_cusp_examples': cusp_multiplicity_examples[:4],
            'weighted_graph_sha256': sha256(json.dumps(canonical).encode()).hexdigest()}


def finite_graph_checks():
    records = []
    for p in (7, 11, 13, 17, 37):
        nonempty = 0
        checked = 0
        for e in range(2, 200, 2):
            ell = e*p+1
            if not sp.isprime(ell):
                continue
            row = correspondence_graph(p, ell)
            records.append(row)
            checked += 1
            if row['fully_split_source_vertices']:
                nonempty += 1
            if nonempty >= 2 and checked >= 3:
                break
            if checked >= 16:
                break
        assert nonempty
    assert any(r['normalization_cusp_examples'] for r in records)
    return records


def exact_residue_degree_bounds():
    records = []
    for p, Q in ((7, 29), (11, 23), (13, 53), (17, 103), (37, 149), (59, 709)):
        for n in (0, 1, 2, 5, 10, 25, 100, 500, 1000):
            lhs, scale = p**n, p*2**n
            f = 1
            while lhs > scale*(Q**f+1):
                f *= p
            if f > 1:
                assert lhs > scale*(Q**(f//p)+1)
            assert lhs <= scale*(Q**f+1)
            records.append({'p': p, 'base_residue_size_Q': Q, 'levels': n,
                            'minimum_admissible_p_power_residue_degree': f,
                            'actual_number_field_residue_degree_computation_claimed': False})
    return records


def main():
    geometry = geometric_degrees_and_divisors()
    ideals = base_ideal_exponents()
    graphs = finite_graph_checks()
    bounds = exact_residue_degree_bounds()
    sources = ['BASE_IDEAL_TRANSPORT_AND_NORMAL_TOWER_FROBENIUS.md',
               'verify_base_ideal_normal_frobenius.py',
               'JOINT_NORM_INDEPENDENCE_AND_ITERATED_SUPPORT.md',
               'CIRCULAR_CENTERING_FERMAT_CORRESPONDENCE.md',
               'NORM_ORBIT_NORMAL_CLOSURE_AND_MAXIMAL_CLASS.md',
               'verify_norm_orbit_normal_closure.py',
               'verify_norm_pencil_covers.py']
    report = {'geometric_cover_degrees_and_divisors': geometry,
              'primewise_base_ideal_norm_models': ideals,
              'actual_finite_field_normalized_correspondence_graphs': graphs,
              'exact_full_tower_residue_degree_lower_bounds': bounds,
              'arithmetic_unbounded_residue_degree_proved_in_manuscript': True,
              'single_selected_chain_residue_degree_claimed_unbounded': False,
              'full_normal_tower_claimed_to_contain_cyclotomic_Zp_extension': False,
              'only_p_ramified_nonunit_seed_constructed': False,
              'strict_global_descent_proved': False,
              'new_exponent_coverage_claimed': False, 'full_FLT_proved': False,
              'source_sha256': {s: sha256((ROOT/s).read_bytes()).hexdigest() for s in sources}}
    (ROOT/'base_ideal_normal_frobenius_checks.json').write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({'geometric_models': len(geometry), 'base_ideal_models': len(ideals),
                      'finite_normalized_graphs': len(graphs),
                      'fully_split_vertices_checked': sum(r['fully_split_source_vertices'] for r in graphs),
                      'weighted_edges_checked': sum(r['weighted_edges'] for r in graphs),
                      'residue_degree_bound_records': len(bounds), 'full_FLT_proved': False}))


if __name__ == '__main__':
    main()
