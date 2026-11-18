"""Exact witnesses for circle-centered Fermat correspondences.

The manuscript, rather than finite samples, proves the general local
independence, no-root statement, and transport in arbitrary number fields.
"""
from hashlib import sha256
from itertools import combinations
from math import factorial
from pathlib import Path
import json

import sympy as sp
from verify_norm_pencil_covers import Cyclotomic
from verify_successor_norm_wild_ramification import direct_logs

ROOT = Path(__file__).resolve().parent


def symbolic_identities():
    X, I, J, T = sp.symbols('X I J T')
    fi, fj, ft = [(X-1)**2+a*X for a in (I, J, T)]
    C = J*(I-T)/(I*(J-T))
    D = T*(J-I)/(I*(J-T))
    assert sp.cancel(C+D-1) == 0
    assert sp.cancel(J*fi/(I*fj)-C-D*J*ft/(T*fj)) == 0
    i, j, s, t = sp.symbols('i j s t')

    def Q(m):
        return sp.expand((i-s)**m+(i+s)**m+(j-t)**m+(j+t)**m
                         -(j-s)**m-(j+s)**m-(i-t)**m-(i+t)**m)

    def B(m):
        return sp.expand((j-i)**m+(j+i)**m+(s-t)**m+(s+t)**m
                         -(j-s)**m-(j+s)**m-(i-t)**m-(i+t)**m)

    assert Q(2) == B(2) == 0
    assert sp.expand(Q(4)-12*(i*i-j*j)*(s*s-t*t)) == 0
    assert sp.expand(B(4)-12*(i*i-s*s)*(j*j-t*t)) == 0
    det = sp.factor(Q(4)*B(8)-B(4)*Q(8))
    expected = (1008*(i*i-j*j)*(i*i-s*s)*(i*i-t*t)
                *(j*j-s*s)*(j*j-t*t)*(s*s-t*t))
    assert sp.expand(det-expected) == 0
    assert sp.expand(Q(4)*B(6)-B(4)*Q(6)) == 0
    return {'quadratic_norm_triangle_exact': True,
            'Q4': str(sp.factor(Q(4))), 'T4': str(sp.factor(B(4))),
            'weight_4_6_determinant': '0',
            'weight_4_8_determinant': str(det)}


def mul_all(field, factors):
    result = field.one
    for factor in factors:
        result = field.mul(result, factor)
    return result


def eta_cross_ratio(field, i, j, s, t):
    p, eta = field.p, field.etas
    denominator = mul_all(field, [eta[a % p] for a in (j-s, j+s, i-t, i+t)])
    c = mul_all(field, [eta[a % p] for a in (i-s, i+s, j-t, j+t)])
    d = mul_all(field, [eta[a % p] for a in (j-i, j+i, s-t, s+t)])
    inverse = field.inv(denominator)
    return field.mul(c, inverse), field.mul(d, inverse)


def exact_cyclotomic_cross_ratios():
    records = []
    for p in (11, 13, 17, 37):
        field = Cyclotomic(p)
        indices = list(combinations(range((p+1)//2), 4))
        if p == 37:
            indices = indices[:12]+[(1, 2, 4, 3), (1, 2, 0, 3)]
        traces = {a: 2-field.powers[a]-field.powers[-a % p]
                  for a in range((p+1)//2)}
        for i, j, s, t in indices:
            c, d = eta_cross_ratio(field, i, j, s, t)
            assert c+d == field.one
            assert field.conjugate(c) == c and field.conjugate(d) == d
            ti, tj, ts, tt = [traces[a] for a in (i, j, s, t)]
            denominator = field.mul(tj-ts, ti-tt)
            assert field.mul(c, denominator) == field.mul(ti-ts, tj-tt)
            assert field.mul(d, denominator) == field.mul(tj-ti, ts-tt)
            assert field.lambda_valuation(c) == field.lambda_valuation(d) == 0
        records.append({'p': p, 'exact_four_point_circle_identities': len(indices)})
    return records


def actual_four_point_logs():
    records, witnesses, total = [], [], 0
    for p in (11, 13, 17, 19, 23, 29, 37, 43, 59):
        ring, logs = direct_logs(p)

        def log_eta(a):
            a %= p
            assert a
            return logs[min(a, p-a)]

        def calculate(i, j, s, t):
            common = log_eta(j-s)+log_eta(j+s)+log_eta(i-t)+log_eta(i+t)
            c = log_eta(i-s)+log_eta(i+s)+log_eta(j-t)+log_eta(j+t)-common
            d = log_eta(j-i)+log_eta(j+i)+log_eta(s-t)+log_eta(s+t)-common
            assert c[2] == d[2] == 0
            b4, b8 = sp.bernoulli(4), sp.bernoulli(8)
            z4 = -int(b4.p)*pow(int(b4.q)*4*factorial(4), -1, p) % p
            z8 = -int(b8.p)*pow(int(b8.q)*8*factorial(8), -1, p) % p
            delta = (int(c[4])*int(d[8])-int(d[4])*int(c[8])) % p
            expected = (z4*z8*1008*(i*i-j*j)*(i*i-s*s)*(i*i-t*t)
                        *(j*j-s*s)*(j*j-t*t)*(s*s-t*t)) % p
            assert delta == expected and delta
            assert (int(c[4])*int(d[6])-int(d[4])*int(c[6])) % p == 0
            return {'p': p, 'i': i, 'j': j, 's': s, 't': t,
                    'finite_log_rows_weights_4_8': [[int(c[4]), int(d[4])],
                                                   [int(c[8]), int(d[8])]],
                    'determinant': delta}

        count = 0
        for quad in combinations(range((p+1)//2), 4):
            calculate(*quad)
            count += 1
        if p == 37:
            witnesses = [calculate(1, 2, s, 3) for s in (0, 4, 5)]
        records.append({'p': p, 'all_unordered_four_square_sets': count,
                        'all_actual_local_ranks_two': True})
        total += count
    return {'records': records, 'four_square_sets_checked': total,
            'actual_37_centered_witnesses': witnesses}


def exact_all_branch_depths():
    records, total = [], 0
    for p in (11, 13, 37):
        field = Cyclotomic(p)
        i, j, t = 1, 2, 3
        trace = {b: 2-field.powers[b]-field.powers[-b % p] for b in (i, j, t)}
        ti, tj, tt = [trace[b] for b in (i, j, t)]
        Ct, Dt = eta_cross_ratio(field, i, j, t, 0)
        # c(i,j,t,0)=C_t. Independently check the constants from traces.
        assert field.mul(Ct, field.mul(ti, tj-tt)) == field.mul(tj, ti-tt)
        A = field.mul(tj, field.inv(field.mul(ti, Ct)))
        B = field.mul(field.mul(Dt, tj), field.inv(field.mul(Ct, tt)))
        assert field.lambda_valuation(A) == field.lambda_valuation(B) == 0
        for D in (p+2, 5*p+1):
            a = field.one
            lambda_power = field.one
            for _ in range(D):
                lambda_power = field.mul(lambda_power, field.one-field.x)
            a += lambda_power
            upow = field.one
            for _ in range(p):
                upow = field.mul(upow, a)
            assert field.lambda_valuation(upow-field.one) == D+p-1
            branch = []
            for s in range(p):
                r = field.mul(a, field.powers[s])

                def f(b):
                    return field.mul(r-field.powers[b], r-field.powers[-b % p])

                fi, fj, ft = f(i), f(j), f(t)
                assert field.mul(A, fi)-field.mul(B, ft) == fj
                vals = [field.lambda_valuation(z) for z in
                        (field.mul(A, fi), field.mul(B, ft), fj)]
                normalized = [v-min(vals) for v in vals]
                expected = [0, 0, 0]
                index = (0 if s in (i, p-i) else 1 if s in (t, p-t)
                         else 2 if s in (j, p-j) else None)
                if index is not None:
                    expected[index] = D-1
                assert normalized == expected
                branch.append({'s': s, 'pth_power_normalized_coordinate_valuations': normalized})
                total += 1
            records.append({'p': p, 'D': D, 'source_pth_power_depth': D+p-1,
                            'target_pth_power_cusp_depth': D-1,
                            'cuspidal_branches': 6, 'ordinary_branches': p-6,
                            'branches': branch,
                            'constructed_a_is_not_claimed_a_legal_Fermat_state': True})
    return {'records': records, 'exact_cyclotomic_branches_checked': total}


def outside_p_support():
    records = []
    for p in (11, 13, 17, 37, 59):
        ell = next(e*p+1 for e in range(2, 150, 2) if sp.isprime(e*p+1))
        zeta = pow(int(sp.primitive_root(ell)), (ell-1)//p, ell)
        i, j, t = 1, 2, 3

        def trace(b, z=zeta, modulus=ell):
            return (2-pow(z, b, modulus)-pow(z, (-b) % p, modulus)) % modulus

        ti, tj, tt = [trace(b) for b in (i, j, t)]
        C = tj*(ti-tt)*pow(ti*(tj-tt), -1, ell) % ell
        D = (1-C) % ell
        assert C and D
        A = tj*pow(ti*C, -1, ell) % ell
        B = D*tj*pow(C*tt, -1, ell) % ell
        root_labels = {pow(zeta, s, ell): s for s in range(p)}
        selected = {i, p-i, j, p-j, t, p-t}
        retained = []
        for r in range(ell):
            fs = [(r*r-(2-trace(b))*r+1) % ell for b in (i, t, j)]
            values = [A*fs[0] % ell, B*fs[1] % ell, fs[2]]
            assert (values[0]-values[1]-values[2]) % ell == 0
            assert any(values)
            target_bad = 0 in values
            expected = r in root_labels and root_labels[r] in selected
            assert target_bad == expected
            if target_bad:
                retained.append(root_labels[r])
        assert len(retained) == 6
        assert A and B and (A-B) % ell == 1  # infinity has no zero coordinate
        # Lift zeta to an exact pth root modulo ell^5, then test three depths.
        z = zeta
        modulus = ell
        for _ in range(4):
            next_modulus = modulus*ell
            error = ((pow(z, p, next_modulus)-1)//modulus) % ell
            step = -error*pow(p*pow(z, p-1, ell), -1, ell) % ell
            z += step*modulus
            modulus = next_modulus
        assert pow(z, p, modulus) == 1

        def valuation_mod(value):
            value %= modulus
            assert value
            n = 0
            while value % ell == 0:
                value //= ell
                n += 1
            return n

        lifted = 0
        for s in range(p):
            for m in (1, 2, 3):
                r = (pow(z, s, modulus)+ell**m) % modulus
                fs = [((r-pow(z, b, modulus))*(r-pow(z, (-b) % p, modulus))) % modulus
                      for b in (i, t, j)]
                vals = [valuation_mod(v) for v in fs]
                assert sum(vals) == (m if s in selected else 0)
                assert valuation_mod((pow(r, p, modulus)-1) % modulus) == m
                lifted += 1
        records.append({'p': p, 'ell': ell, 'all_affine_residues': ell,
                        'retained_labels': sorted(retained), 'infinity_deleted': True,
                        'three_depth_lifts_checked': lifted})
    return records


def actual_fermat_support_family():
    X = sp.symbols('X')
    discriminants = []
    for m in (3, 5, 7, 9, 11, 25, 27, 49):
        polynomial = X**m-2
        assert sp.Poly(polynomial, X).eval(1) == -1
        disc = int(sp.discriminant(polynomial, X))
        assert abs(disc) == m**m*2**(m-1)
        discriminants.append({'degree': m, 'absolute_discriminant': str(abs(disc)),
                              'norm_of_a_minus_one_absolute': 1})
    records = []
    for p in (7, 11, 37, 59):
        for n in range(4):
            m = p**n
            # These coefficient evaluations are exact for arbitrarily large m.
            assert sp.Poly(X**m-2, X).eval(0) == -2
            assert sp.Poly(X**m-2, X).eval(1) == -1
            records.append({'p': p, 'n': n, 'degree_of_a_by_Eisenstein': m,
                            'normalized_B_over_log_2': '1/'+str(p**(n+1)),
                            'only_finite_bad_rational_prime': 2,
                            'ramification_primes_contained_in': [2, p],
                            'obtained_by_iterating_this_correspondence_claimed': False})
    return {'direct_discriminant_checks': discriminants, 'actual_point_family': records,
            'all_n_norm_formula_and_no_least_positive_B_proved_in_manuscript': True}


def main():
    symbolic = symbolic_identities()
    circle = exact_cyclotomic_cross_ratios()
    logs = actual_four_point_logs()
    depths = exact_all_branch_depths()
    support = outside_p_support()
    support_family = actual_fermat_support_family()
    sources = ['CIRCULAR_CENTERING_FERMAT_CORRESPONDENCE.md',
               'verify_circular_centering_correspondence.py',
               'NORM_ORBIT_NORMAL_CLOSURE_AND_MAXIMAL_CLASS.md',
               'SECOND_STEP_NONABELIAN_OBSTRUCTION.md',
               'NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md',
               'FIXED_CIRCULAR_SATURATION_AND_FIRST_SUCCESSOR.md',
               'verify_successor_norm_wild_ramification.py',
               'verify_norm_pencil_covers.py']
    report = {'symbolic_identities': symbolic, 'actual_circle_cross_ratios': circle,
              'actual_four_point_local_logs': logs, 'all_branch_depths': depths,
              'outside_p_support_transport': support,
              'non_well_ordered_actual_fermat_support_family': support_family,
              'geometric_correspondence_genus_formula': '(2*p-1)*(p-1)',
              'geometric_degree_over_Fermat': 2,
              'ordinary_branch_no_root_and_exact_group_proved_in_manuscript': True,
              'old_norm_triangle_claimed_new': False,
              'strict_well_ordered_global_descent_proved': False,
              'nonempty_global_unit_locus_preservation_proved_in_manuscript': True,
              'new_exponent_coverage_claimed': False, 'full_FLT_proved': False,
              'source_sha256': {s: sha256((ROOT/s).read_bytes()).hexdigest() for s in sources}}
    (ROOT/'circular_centering_correspondence_checks.json').write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({'exact_circle_cross_ratios': sum(x['exact_four_point_circle_identities'] for x in circle),
                      'actual_four_square_log_checks': logs['four_square_sets_checked'],
                      'exact_p_branches': depths['exact_cyclotomic_branches_checked'],
                      'outside_p_residues': sum(x['all_affine_residues'] for x in support),
                      'outside_p_depth_lifts': sum(x['three_depth_lifts_checked'] for x in support),
                      'support_family_records': len(support_family['actual_point_family']),
                      'actual_37_centered_witnesses': logs['actual_37_centered_witnesses'],
                      'full_FLT_proved': False}))


if __name__ == '__main__':
    main()
