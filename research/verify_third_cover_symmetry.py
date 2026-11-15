"""Exact quadratic cusp relation and rational S3 action on third-layer twists.

The general proof is separate; one computed root is not a universal proof.
No rational-point classification or complete FLT proof is claimed.
"""

from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import product, permutations
import json
from math import isqrt
from pathlib import Path

from flint import fmpq, fmpq_mat
import sympy as sp
from sympy import primerange, primitive_root

from verify_norm_pencil_covers import Cyclotomic
from verify_all_case_regular_twists import power
from verify_third_nilpotent_cover import FiniteCover
from verify_symmetric_heisenberg_quotient import phases_exact
from verify_second_case_involution_descent import bernoulli_indices


ROOT = Path(__file__).resolve().parent


@lru_cache(None)
def binomial_coefficient(a, p, r):
    out = fmpq(1)
    for i in range(r):
        out *= fmpq(a-p*i, p*(i+1))
    return out*((-1)**r)


def riemann_roch_root(p):
    """Solve for H/u^s, with all imposed local orders and normalization."""
    F = Cyclotomic(p)
    s = (p-1)*(2*p-1)//6
    N = 3*s
    monomials = [(a, b) for a in range(p) for b in range(N-a+1)]
    rows = []
    for family in ("A", "B", "C"):
        for j in range(1, p):
            for m in range(j*j):
                row = []
                for a, b in monomials:
                    if family == "A":
                        offset, numerator, phase, sign = a, b, -j*b, 1
                    elif family == "B":
                        offset, numerator, phase, sign = b, a, -j*a, 1
                    else:
                        offset, numerator, phase, sign = N-a-b, a, j*a, (-1)**a
                    if m < offset or (m-offset) % p:
                        row.append(F.zero)
                    else:
                        r = (m-offset)//p
                        row.append(sign*binomial_coefficient(numerator, p, r)*F.powers[phase % p])
                if any(row):
                    rows.append((row, F.zero))
    rows.append(([F.one if a == 0 else F.zero for a, b in monomials], F.one))
    rational_rows = []
    dimension = p-1
    for row, target in rows:
        blocks = [[F.mul(value, F.powers[k]) for k in range(dimension)] for value in row]
        for coordinate in range(dimension):
            rational_rows.append(
                [entry[coordinate] for block in blocks for entry in block]+[target[coordinate]])
    matrix = fmpq_mat(rational_rows)
    reduced, rank = matrix.rref()
    unknowns = dimension*len(monomials)
    assert rank == unknowns
    for i in range(unknowns):
        assert reduced[i, i] == 1
    vector = [reduced[i, unknowns] for i in range(unknowns)]
    for row in rational_rows:
        assert sum((a*b for a, b in zip(row[:-1], vector)), fmpq(0)) == row[-1]
    H = {}
    for i, monomial in enumerate(monomials):
        coefficient = sum((vector[dimension*i+k]*F.powers[k] for k in range(dimension)), F.zero)
        if coefficient:
            H[monomial] = coefficient
    assert sum((value for (a, b), value in H.items() if a == 0), F.zero) == F.one
    return F, H, {"p": p, "s": s, "homogeneous_degree": N,
                  "normal_form_monomials": len(monomials),
                  "K_linear_rows_with_normalization": len(rows),
                  "Q_linear_rows": len(rational_rows), "Q_unknowns": unknowns,
                  "Q_rank": rank, "nonzero_H_monomials": len(H)}


def polynomial_mul(F, a, b):
    out = {}
    def add(key, value):
        out[key] = out.get(key, F.zero)+value
    for (i, j), x in a.items():
        for (k, l), y in b.items():
            value = F.mul(x, y)
            # Both input u exponents are below p.
            if i+k >= F.p:
                add((i+k-F.p, j+l), value)
                add((i+k-F.p, j+l+F.p), -value)
            else:
                add((i+k, j+l), value)
    return {key: value for key, value in out.items() if value}


def polynomial_power(F, a, exponent):
    out = {(0, 0): F.one}
    while exponent:
        if exponent & 1:
            out = polynomial_mul(F, out, a)
        a = polynomial_mul(F, a, a)
        exponent >>= 1
    return out


def exact_polynomial_identity(F, H):
    p = F.p
    left = polynomial_power(F, H, p)
    right = {(0, 0): F.one}
    Cp = F.one
    linear_multiplications = 0
    for j in range(1, p):
        z = F.powers[j]
        Cp = F.mul(Cp, power(F, F.one-z, j*j))
        factors = [{(0, 0): F.one, (1, 0): -z},
                   {(0, 0): F.one, (0, 1): -z},
                   {(1, 0): F.one, (0, 1): z}]
        for factor in factors:
            for _ in range(j*j):
                right = polynomial_mul(F, right, factor)
                linear_multiplications += 1
    inv = F.inv(Cp)
    right = {key: F.mul(value, inv) for key, value in right.items()}
    assert left == right
    return {"exact_coefficient_identity_H_p": True,
            "normal_form_terms_after_power": len(left),
            "integer_weight_linear_multiplications": linear_multiplications}


def finite_root_symmetry(F, H, ell):
    p = F.p
    s = (p-1)*(2*p-1)//6
    g = int(primitive_root(p))
    q = pow(g, -2, p)
    xi = pow(int(primitive_root(ell)), (ell-1)//p, ell)
    phases = phases_exact(p)
    tests, heis, base_models = 0, 0, 0

    def coefficient_mod(value, zeta):
        return sum(int(c.p)*pow(int(c.q), -1, ell)*pow(zeta, i, ell)
                   for i, c in enumerate(value)) % ell

    def evaluate_H(u, v, zeta):
        return sum(coefficient_mod(c, zeta)*pow(u, a, ell)*pow(v, b, ell)
                   for (a, b), c in H.items()) % ell

    def root_g(u, v, zeta):
        return evaluate_H(u, v, zeta)*pow(u, -s, ell) % ell

    def inversion_I(z, zeta):
        acc = (-1)**s*pow(z, -s, ell)
        for j in range(1, p):
            acc = acc*pow((1-pow(zeta, j, ell)*z) % ell, p-2*j, ell) % ell
        return acc

    def D2(z, zeta):
        acc = 1
        for j in range(1, p):
            dj = (((pow(g, -1, p)*j) % p)**2-q*j*j)//p
            acc = acc*pow((1-pow(zeta, j, ell)*z) % ell, dj, ell) % ell
        return acc

    roots = {}
    for z in range(1, ell):
        roots.setdefault(pow(z, p, ell), []).append(z)
    for embedding in (1, 2):
        zeta = pow(xi, embedding, ell)
        C = FiniteCover(p, ell, zeta)
        Cp = C.f(1, 2)
        assert inversion_I(1, zeta) == inversion_I(-1, zeta) == 1
        for u in range(1, ell):
            for v in roots.get((1-pow(u, p, ell)) % ell, []):
                base_models += 1
                w = -v*pow(u, -1, ell) % ell
                G = root_g(u, v, zeta)
                assert pow(G, p, ell) == C.f(u, 2)*C.f(v, 2)*C.f(w, 2)*pow(Cp, -1, ell) % ell
                assert root_g(v, u, zeta) == inversion_I(w, zeta)*G % ell
                assert root_g(pow(u, -1, ell), w, zeta) == inversion_I(u, zeta)*G % ell
                assert root_g(u, v, pow(zeta, g, ell)) == (
                    D2(u, zeta)*D2(v, zeta)*D2(w, zeta)*pow(D2(1, zeta), -1, ell)
                    *pow(G, q, ell)) % ell
                assert inversion_I(u, pow(zeta, g, ell))*D2(u, zeta) % ell == (
                    D2(pow(u, -1, ell), zeta)*pow(inversion_I(u, zeta), q, ell)) % ell
                tests += 5
                if C.f(u, 1) not in roots:
                    continue
                heis += 1
                V = roots[C.f(u, 1)][0]
                alpha, beta = C.f(u, 2), C.f(v, 2)
                gamma = Cp*pow(alpha*beta, -1, ell) % ell
                point = (u, v, V, 1, 1, alpha, beta, gamma)

                def S(point):
                    u0, v0, V0, A, B, a, b, c = point
                    return (v0, u0, pow(zeta, phases["a_S"], ell)*C.Q(u0, v0)*pow(V0, -1, ell) % ell,
                            B, A, b, a, c)

                def R(point):
                    u0, v0, V0, A, B, a, b, c = point
                    h = (p-1)//2
                    Fr = (-1)**h*(pow(u0, p, ell)-1)*pow(u0-1, -1, ell)*pow(u0, -h, ell) % ell
                    return (pow(u0, -1, ell), -v0*pow(u0, -1, ell) % ell,
                            pow(zeta, phases["a_R"], ell)*Fr*pow(V0, -1, ell) % ell,
                            inversion_I(u0, zeta)*A % ell,
                            root_g(u0, v0, zeta)*pow(A*B, -1, ell) % ell, a, c, b)

                def check(point):
                    uu, vv, VV, A, B, a, b, c = point
                    assert a*b*c % ell == Cp
                    assert pow(VV, p, ell) == C.f(uu, 1)
                    assert pow(A, p, ell)*a % ell == C.f(uu, 2)
                    assert pow(B, p, ell)*b % ell == C.f(vv, 2)

                assert S(S(point)) == R(R(point)) == point
                current = point
                for _ in range(3):
                    current = S(R(current))
                    check(current)
                assert current == point
                tests += 6
    assert base_models and heis
    return {"p": p, "ell": ell, "two_cyclotomic_embeddings": True,
            "actual_non_cuspidal_geometric_base_models": base_models,
            "root_symmetry_descent_and_groupoid_checks": tests,
            "H_split_geometric_base_models": heis,
            "actual_constants_asserted_pseudo_units_globally": False}


def combinatorial_and_trilog_controls():
    rows, evaluations, defect_tests = [], 0, 0
    for p in list(primerange(5, 1000))+[16843]:
        p = int(p)
        g, k = int(primitive_root(p)), p-3
        q, gi = pow(g, -2, p), pow(g, -1, p)
        ds = [(((gi*j) % p)**2-q*j*j)//p for j in range(1, p)]
        phase = sum(j*ds[j-1] for j in range(1, p)) % p
        assert phase == 0
        if p == 16843:
            assert bernoulli_indices(p) == [p-3]
            b = -2*sum((-1)**n*pow(n, -3, p) for n in range(1, p)) % p
            assert b == 0
        else:
            bern = sp.bernoulli(k)
            b = int(bern.p)*pow(int(bern.q), -1, p) % p
        parameters = [t for t in range(2, p)
                      if (pow(t, p, p*p)+pow(1-t, p, p*p)-1) % (p*p) == 0]
        @lru_cache(None)
        def R(t):
            return sum(pow(t, n, p)*pow(n, -3, p) for n in range(1, p))*pow(1-t, -1, p) % p
        triples = set()
        for t in parameters:
            w = t*pow(t-1, -1, p) % p
            rs = [R(t), R(1-t), R(w)]
            assert sum(rs) % p == b*pow(3, -1, p) % p
            assert R(pow(t, -1, p)) == R(t)
            evaluations += 4
            if b:
                a, c = [3*r*pow(b, -1, p) % p for r in rs[:2]]
                d = (1-a-c) % p
                assert d == 3*rs[2]*pow(b, -1, p) % p
                triples.add(tuple(sorted((a, c, d))))
        samples = range(2, p) if p < 200 else sorted(set(parameters+[2, 3, (p+1)//2, p-2, p-1]))
        nonzero_defect = 0
        for t in samples:
            w = t*pow(t-1, -1, p) % p
            L1 = sum(pow(t, n, p)*pow(n, -1, p) for n in range(1, p)) % p
            defect = pow(L1, 3, p)*pow(6*t*(1-t), -1, p) % p
            assert (R(t)+R(1-t)+R(w)-b*pow(3, -1, p)) % p == defect
            nonzero_defect += bool(defect)
            defect_tests += 1
        if p == 59:
            assert len(parameters) == 12 and len(triples) == 2
            assert triples == {(5, 13, 42), (29, 35, 55)}
        rows.append({"p": p, "B_p_minus_3_mod_p": b, "phase": phase,
                     "local_first_case_parameters": len(parameters),
                     "actual_first_case_parameters_if_16843": parameters if p == 16843 else None,
                     "nonzero_cubic_defect_samples": nonzero_defect,
                     "regular_local_first_case_triple_orbits": len(triples) if b else None})
    orbit_rows = []
    for p, d in ((5, 1), (7, 1), (5, 2)):
        vectors = list(product(range(p), repeat=d))
        c0 = (1,)+(0,)*(d-1)
        def sub(a, b, c):
            return tuple((x-y-z) % p for x, y, z in zip(a, b, c))
        orbits = {tuple(sorted((a, b, sub(c0, a, b)))) for a in vectors for b in vectors}
        n = p**d
        assert len(orbits) == (n+1)*(n+2)//6
        sizes = Counter(len(set(permutations(t))) for t in orbits)
        assert sizes[1] == 1 and sizes[3] == n-1 and sizes[6] == (n-1)*(n-2)//6
        orbit_rows.append({"p": p, "dimension": d, "number_of_classes": n,
                           "S3_orbits": len(orbits), "orbits_by_size": dict(sizes)})
    return {"primes": rows, "trilog_value_and_inversion_checks": evaluations,
            "general_parameter_cubic_defect_checks": defect_tests,
            "full_finite_vector_space_orbit_enumerations": orbit_rows}


def actual_irregular_unit_witness():
    p, ell, xi = 16843, 370547, 118287
    assert all(p % d for d in range(2, isqrt(p)+1))
    assert all(ell % d for d in range(2, isqrt(ell)+1))
    e, k = (ell-1)//p, p-3
    assert e == 22 and pow(xi, p, ell) == 1 and xi != 1
    assert bernoulli_indices(p) == [k]
    alternating = sum((-1)**n*pow(n, -3, p) for n in range(1, p)) % p
    assert alternating == 0
    digits, current = {}, 1
    for j in range(p):
        digits[current] = j
        current = current*xi % ell
    models = []
    s2 = sum(j*j for j in range(1, p))
    assert s2 % p == 0
    for a in (1, 2, 3):
        zeta = pow(xi, a, ell)
        value, zj = 1, zeta
        for j in range(1, p):
            value = value*pow((1-zj) % ell, j*j, ell) % ell
            zj = zj*zeta % ell
        unit = value*pow(1-zeta, -s2, ell) % ell
        symbol = pow(value, e, ell)
        assert pow(unit, e, ell) == symbol != 1
        digit = digits[symbol]
        if a == 1:
            assert (value, symbol, digit) == (329538, 168587, 5124)
            initial = digit
        else:
            assert digit == initial*pow(a, k, p) % p
        models.append({"cyclotomic_embedding_exponent": a, "C_p_residue": value,
                       "actual_unit_residue": unit, "symbol": symbol,
                       "symbol_digit_fixed_base_xi": digit,
                       "symbol_digit_own_base": digit*pow(a, -1, p) % p})
    return {"p": p, "ell": ell, "xi": xi, "e": e,
            "primality_verified_by_complete_trial_division": True,
            "irregular_indices_independently_recomputed": [k],
            "unit_definition": "epsilon=C_p/(1-zeta)^(sum j^2); C_p=product((1-zeta^j)^(j^2))",
            "C_p_lambda_valuation": s2, "lambda_power_removed_is_actual_pth_power": True,
            "local_Kummer_class_zero_reason": "Even character p-3 has one local unit line, detected injectively by its coefficient; that coefficient vanishes by the Bernoulli computation.",
            "actual_finite_symbol_witnesses": models,
            "nonzero_global_unit_line_detected_without_Vandiver": True,
            "whole_W_p_basis_with_stated_K4_input": True,
            "complete_scalar_twists": p*p,
            "coordinate_permutation_orbits": (p+1)*(p+2)//6,
            "everywhere_unramified_degree_p_Kummer_extension": True,
            "entire_class_group_computed": False}


def main():
    F, H, rr = riemann_roch_root(5)
    rr.update(exact_polynomial_identity(F, H))
    finite = [finite_root_symmetry(F, H, ell) for ell in (151, 251, 431)]
    combined = combinatorial_and_trilog_controls()
    boundary = actual_irregular_unit_witness()
    root_name = "quadratic_cusp_root_5.json"
    (ROOT/root_name).write_text(json.dumps({
        "p": 5, "curve": "u^5+v^5=1", "g": "H(u,v)/u^6",
        "H_homogeneous_degree": 18, "H_at_0_1": 1,
        "coefficient_basis": ["1", "zeta_5", "zeta_5^2", "zeta_5^3"],
        "terms": [{"u_exponent": a, "v_exponent": b, "coefficient": [str(x) for x in c]}
                  for (a, b), c in sorted(H.items())],
        "exact_identity_checked": "H^5=product(((1-zeta^j*u)*(1-zeta^j*v)*(u+zeta^j*v))^(j^2))/C_5",
    }, indent=2)+"\n", encoding="utf-8")
    sources = ["THIRD_COVER_SYMMETRY_AND_QUADRATIC_ROOT.md", "verify_third_cover_symmetry.py",
               root_name, "EXPLICIT_THIRD_NILPOTENT_COVER_AND_TWISTS.md",
               "verify_third_nilpotent_cover.py", "verify_symmetric_heisenberg_quotient.py",
               "SYMMETRIC_HEISENBERG_QUOTIENT.md",
               "verify_norm_pencil_covers.py", "verify_all_case_regular_twists.py",
               "verify_second_case_involution_descent.py",
               "FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md", "FIRST_CASE_PAIRED_SPECTRUM.md",
               "FIRST_CASE_LOCAL_GLOBAL_PAIRING.md"]
    report = {
        "exact_root_construction": rr, "actual_finite_root_and_S3_controls": finite,
        "phase_trilog_and_twist_orbit_controls": combined,
        "actual_irregular_third_character_unit": boundary,
        "proved_literature_input_not_computer_verified": {
            "source": "https://www.numdam.org/item/CM_1992__81_2_223_0.pdf",
            "location": "Proposition 3.7, Corollary 3.8, Remark 3.10",
            "statement": "Cl(Q(zeta_p)){p}^(p-3)=0 for every p>=5.",
            "underlying_partial_theorems": ["Lee-Szczarba: K4(Z) is finite 2,3-primary torsion",
                                          "Soule: surjectivity of mod-p Chern map"],
            "consequence": "dim W_p=1 for all p>=5; p^2 full twists, (p+1)(p+2)/6 coordinate orbits.",
            "complete_FLT_proof_imported": False},
        "general_root_proof_uses_Rohrlich_classification": False,
        "general_root_proof_foundation": "Free two-generator geometric pro-p fundamental group and universal class-three exponent-p quotient.",
        "new_continuous_exponent_range": False, "all_global_non_cuspidal_points_excluded": False,
        "full_FLT_proved": False,
        "source_sha256": {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources},
    }
    (ROOT/"third_cover_symmetry_checks.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    print(json.dumps({"exact_root": rr,
                      "finite_root_and_group_checks": sum(x["root_symmetry_descent_and_groupoid_checks"] for x in finite),
                      "primes_checked": len(combined["primes"]),
                      "finite_trilog_checks": combined["trilog_value_and_inversion_checks"],
                      "general_parameter_defect_checks": combined["general_parameter_cubic_defect_checks"],
                      "actual_16843_unit_detector": {"ell": boundary["ell"], "symbol_digit": 5124},
                      "full_FLT_proved": False}, ensure_ascii=False))


if __name__ == "__main__":
    main()
