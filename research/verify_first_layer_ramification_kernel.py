"""Exact witnesses for first-layer ramification and rational radical kernels.

Universal Kummer kernel and inertia statements are proved in the accompanying
manuscript. Finite computations below check their inputs and consequences;
they neither enumerate global points nor certify a complete FLT proof.
"""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import gcd
from pathlib import Path
import json

import sympy as sp
from verify_norm_pencil_covers import Cyclotomic

ROOT = Path(__file__).resolve().parent


def valuation(value, prime):
    assert value != 0
    out = 0
    while value % prime == 0:
        value //= prime
        out += 1
    return out


def hensel_root(value, degree, prime, precision, initial):
    """Lift a simple root of X^degree-value, using exact integer arithmetic."""
    root, modulus = initial % prime, prime
    assert (root**degree-value) % prime == 0
    derivative = degree*pow(root, degree-1, prime) % prime
    assert derivative != 0
    for _ in range(1, precision):
        correction = -((pow(root, degree)-value)//modulus)*pow(derivative, -1, prime)
        root += (correction % prime)*modulus
        modulus *= prime
        assert (pow(root, degree, modulus)-value) % modulus == 0
    return root


def circular_data(p, zeta, modulus, labels=(1, 2, 3)):
    i, j, t = labels
    s = {u: (pow(zeta, u, modulus)+pow(zeta, -u, modulus)) % modulus
         for u in labels}
    tau = {u: (2-s[u]) % modulus for u in labels}
    A = (tau[j]-tau[t])*pow((tau[i]-tau[t]) % modulus, -1, modulus) % modulus
    return s, A


def homogeneous_f(a, b, s, modulus):
    return (a*a-s*a*b+b*b) % modulus


def exact_norms():
    results = []
    for p in (7, 11, 13, 37):
        field = Cyclotomic(p)
        s = {u: field.powers[u]+field.powers[-u % p] for u in (1, 2, 3)}
        t = {u: 2-s[u] for u in s}
        A = field.mul(t[2]-t[3], field.inv(t[1]-t[3]))
        C = field.mul(field.mul(t[2], field.inv(t[1])), field.inv(A))
        D = field.one-C
        alpha = field.mul(A, field.mul(5-2*s[1], field.inv(5-2*s[2])))
        beta = alpha-field.one

        def norm(value):
            out = field.one
            for k in range(1, p):
                conjugate = sum((coefficient*field.powers[k*j % p]
                                 for j, coefficient in enumerate(value)), field.zero)
                out = field.mul(out, conjugate)
            return out

        for value in (alpha, beta, C, D, field.x):
            assert norm(value) == field.one
        product = field.one
        for u in range(1, p):
            factor = field.one-field.powers[u]
            assert norm(factor) == p*field.one
            product = field.mul(product, factor)
        assert product == p*field.one
        results.append({'p': p, 'r': '2', 'norm_alpha': 1, 'norm_beta': 1,
                        'norm_C_D_zeta': [1, 1, 1], 'circular_factor_norm': p,
                        'circular_product': p})
    return results


def ramification_samples():
    results = []
    inputs = [(7, a, b) for a, b in ((2, 1), (3, 1), (3, 2), (8, 1), (-2, 1))]
    inputs += [(p, 2, 1) for p in (11, 13, 17, 19, 23, 29, 37)]
    for p, a, b in inputs:
        assert gcd(a, b) == 1 and a not in (0, b, -b)
        phi = (a**p-b**p)//(a-b)
        factors = {int(prime): int(e) for prime, e in sp.factorint(phi).items()}
        assert factors.get(p, 0) in (0, 1)
        records = []
        for ell, e in factors.items():
            if ell == p:
                continue
            assert ell % p == 1 and (a*b*(a-b)) % ell != 0
            modulus = ell**(e+1)
            residue = pow(int(sp.primitive_root(ell)), (ell-1)//p, ell)
            zeta = hensel_root(1, p, ell, e+1, residue)
            label_options = [(1, 2, 3)]
            if p >= 11:
                label_options.append((2, 4, 5))
            label_checks = []
            for labels in label_options:
                rows = []
                for k in range(1, p):
                    sk, _ = circular_data(p, pow(zeta, k, modulus), modulus, labels)
                    vf = {u: valuation(homogeneous_f(a, b, sk[u], modulus), ell)
                          for u in labels}
                    rows.append((vf[labels[0]]-vf[labels[1]],
                                 vf[labels[2]]-vf[labels[1]]))
                actual = Counter(rows)
                expected = Counter({(e, 0): 2, (0, e): 2, (-e, -e): 2})
                if p > 7:
                    expected[(0, 0)] = p-7
                assert actual == expected
                label_checks.append({'labels': labels,
                                     'valuation_rows': {str(k): v for k, v in actual.items()},
                                     'ramified_scalar_primes': 4 if e % p else 0,
                                     'ramified_point_primes': 6 if e % p else 0,
                                     'ordinary_unit_primes_preserved_through_tower': p-7,
                                     'tower_rational_kernel_witness_available': p > 7})
            records.append({'ell': ell, 'v_phi': e, 'label_checks': label_checks})
        results.append({'p': p, 'a': a, 'b': b, 'phi': str(phi),
                        'factorization': factors, 'primes': records})
    return results


def divisible_valuation_controls():
    """Local data with v(alpha)=p: split and nontrivial unramified examples."""
    records = []
    for p, ell in ((7, 29), (11, 23), (13, 53), (37, 149)):
        modulus = ell**(p+1)
        residue = pow(int(sp.primitive_root(ell)), (ell-1)//p, ell)
        zeta = hensel_root(1, p, ell, p+1, residue)
        s, A = circular_data(p, zeta, modulus)
        found = {}
        for k in range(1, ell):
            a = (zeta+k*ell**p) % modulus
            numerator = homogeneous_f(a, 1, s[1], modulus)
            if numerator == 0 or valuation(numerator, ell) != p:
                continue
            denominator = homogeneous_f(a, 1, s[2], modulus)
            assert denominator % ell != 0
            unit = A*(numerator//ell**p)*pow(denominator, -1, ell) % ell
            split = pow(unit, (ell-1)//p, ell) == 1
            kind = 'split' if split else 'unramified_degree_p'
            found.setdefault(kind, {'a_mod_ell_power': str(a), 'k': k,
                                    'v_alpha': p, 'unit_residue': unit})
            if len(found) == 2:
                break
        assert set(found) == {'split', 'unramified_degree_p'}
        records.append({'p': p, 'ell': ell, 'local_controls_only': True,
                        'precision': p+1, 'examples': found})
    return records


def actual_127_lift():
    p, ell, precision = 7, 127, 4
    modulus = ell**precision
    # t=3 prime of the actual r=2 source: zeta^3=2 mod127.
    residue = pow(2, pow(3, -1, p), ell)
    assert residue == 32
    zeta = hensel_root(1, p, ell, precision, residue)
    s, A = circular_data(p, zeta, modulus)
    c1 = A*homogeneous_f(2, 1, s[1], modulus)*pow(
        homogeneous_f(2, 1, s[2], modulus), -1, modulus) % modulus
    assert c1 % ell == 1 and valuation((c1-1) % modulus, ell) == 1
    root = hensel_root(c1, p, ell, precision, 1)
    rows = []
    for phase in range(p):
        r = root*pow(zeta, phase, modulus) % modulus
        v = {u: valuation(homogeneous_f(r, 1, s[u], modulus), ell)
             for u in (1, 2, 3)}
        rows.append((v[1]-v[2], v[3]-v[2]))
    assert Counter(rows) == Counter({(1, 0): 2, (-1, -1): 2, (0, 1): 2, (0, 0): 1})
    # v(q0)=1 at all three selected primes. No nonzero combination of
    # alpha,beta,127 has zero valuation at all three places modulo7.
    matrix = sp.Matrix([[1, 0, 1], [0, 1, 1], [-1, -1, 1]])
    assert matrix.det() == 3 and matrix.det() % p != 0
    return {'p': p, 'ell': ell, 'precision': precision,
            'zeta_residue': residue, 'c1': str(c1), 'x1_root': str(root),
            'second_layer_valuation_rows': rows,
            'second_layer_parameter_counts': {'moved': 28, 'active': 14, 'ordinary': 7},
            'rational_127_independence_determinant': 3,
            'source_q0': 127, 'source_q0_rational_pth_power': False}


def cycle_lengths(permutation):
    visited = bytearray(len(permutation))
    lengths = Counter()
    for start in range(len(permutation)):
        if visited[start]:
            continue
        current, length = start, 0
        while not visited[current]:
            visited[current] = 1
            length += 1
            current = permutation[current]
        assert current == start
        lengths[length] += 1
    assert sum(k*v for k, v in lengths.items()) == len(permutation)
    return lengths


def inertia_trees():
    records = []
    for p, depth in ((7, 5), (11, 4), (13, 3), (37, 2)):
        states = [('active', s) for s in range(p)]
        permutation = list(range(p))
        for n in range(1, depth+1):
            m = 4*p*(p**(n-1)-2**(n-1))//(p-2)
            active = p*2**(n-1)
            counts = Counter(kind for kind, _ in states)
            assert len(states) == p**n
            assert counts['moved'] == m and counts['active'] == active
            assert counts['ordinary'] == p**n-m-active
            cycles = cycle_lengths(permutation)
            assert set(cycles) <= {1, p}
            d_parameter = len(states)-sum(cycles.values())
            assert d_parameter == m*(p-1)//p
            point_permutation = []
            for index, (kind, _) in enumerate(states):
                for phase in range(p):
                    image = (phase+1) % p if kind == 'active' else phase
                    point_permutation.append(permutation[index]*p+image)
            point_cycles = cycle_lengths(point_permutation)
            assert set(point_cycles) <= {1, p}
            d_point = len(point_permutation)-sum(point_cycles.values())
            assert d_point == (p-1)*(m+active)
            theta_e = Fraction(4, p)+Fraction(8, p*(p-2))*(1-Fraction(2, p)**(n-1))
            theta_t = theta_e+Fraction(2, p)*Fraction(2, p)**(n-1)
            from_discriminants_e = Fraction(4*p**(n-1)*(p-1)+2*d_parameter, (p-1)*p**n)
            from_discriminants_t = Fraction(4*p**n*(p-1)+2*d_point, (p-1)*p**(n+1))
            assert theta_e == from_discriminants_e and theta_t == from_discriminants_t
            limit = Fraction(4, p-2)
            assert theta_e < limit < theta_t
            if p == 7 and n == 2:
                assert theta_e == Fraction(36, 49) and theta_t == Fraction(40, 49)
            records.append({'p': p, 'n': n, 'counts': dict(counts),
                            'parameter_cycles': dict(cycles), 'point_cycles': dict(point_cycles),
                            't_prime_parameter_discriminant_exponent': d_parameter,
                            't_prime_point_discriminant_exponent': d_point,
                            'outside_p_root_discriminant_exponents': {
                                'parameter': str(theta_e), 'point': str(theta_t),
                                'history': str(Fraction(6, p)), 'limit': str(limit)}})
            if n == depth:
                break
            next_states, next_permutation = [], []
            for index, (kind, label) in enumerate(states):
                for phase in range(p):
                    if kind == 'moved':
                        next_states.append(('moved', None))
                        image_parent, image_phase = permutation[index], phase
                    elif kind == 'ordinary':
                        next_states.append(('ordinary', None))
                        image_parent, image_phase = index, phase
                    elif label in (1, 2, p-1, p-2):
                        next_states.append(('moved', None))
                        image_parent, image_phase = index, (phase+1) % p
                    elif label in (3, p-3):
                        next_states.append(('active', phase))
                        image_parent, image_phase = index, phase
                    else:
                        next_states.append(('ordinary', None))
                        image_parent, image_phase = index, phase
                    next_permutation.append(image_parent*p+image_phase)
            states, permutation = next_states, next_permutation
    return records


def main():
    report = {'scope': 'Exact finite witnesses; universal kernel and tame inertia proofs in manuscript. No FLT exponent coverage added.',
              'exact_norm_checks': exact_norms(),
              'rational_parameter_ramification': ramification_samples(),
              'valuation_divisible_by_p_local_controls': divisible_valuation_controls(),
              'actual_127_second_layer': actual_127_lift(),
              'inertia_permutation_models': inertia_trees()}
    sources = ['FIRST_LAYER_RAMIFICATION_AND_RATIONAL_RADICAL_KERNEL.md',
               Path(__file__).name, 'verify_norm_pencil_covers.py',
               'ODD_DEGREE_ANCESTOR_RECOVERY_AND_POINT_FIELDS.md',
               'BASE_IDEAL_TRANSPORT_AND_NORMAL_TOWER_FROBENIUS.md',
               'JOINT_NORM_INDEPENDENCE_AND_ITERATED_SUPPORT.md',
               'CIRCULAR_CENTERING_FERMAT_CORRESPONDENCE.md',
               'RATIONAL_NORM_SATURATION_AND_LINEAR_CLASS.md']
    report['source_sha256'] = {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}
    target = ROOT/'first_layer_ramification_kernel_checks.json'
    target.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({'status': 'passed', 'report': str(target),
                      'norm_primes': len(report['exact_norm_checks']),
                      'rational_parameter_samples': len(report['rational_parameter_ramification']),
                      'local_control_pairs': len(report['valuation_divisible_by_p_local_controls']),
                      'inertia_tree_layers': len(report['inertia_permutation_models'])}, ensure_ascii=False))


if __name__ == '__main__':
    main()
