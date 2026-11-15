"""Explicit odd regular-character Heisenberg lift: controls, not full FLT."""

from hashlib import sha256
import json
from pathlib import Path
from random import Random

from flint import nmod_mat
import sympy as sp
from sympy import isprime, primerange, primitive_root

from verify_norm_pencil_covers import Cyclotomic, root_at_minus_one, vp
from verify_all_case_regular_twists import power, product_powers


ROOT = Path(__file__).resolve().parent


def data(p, vectors=False):
    g, n = int(primitive_root(p)), p-1
    q = pow(g, -1, p)
    w = list(range(1, p))
    d = [(q*j % p-q*j)//p for j in w]
    assert all((q*j % p)-q*j == p*d[j-1] for j in w)
    E, qpower = [0]*n, 1
    for _ in range(n):
        E = [E[q*j % p-1]+qpower*d[j-1] for j in w]
        qpower *= q
    assert all(e+(qpower-1)//p*j == 0 for e, j in zip(E, w))
    lam = g*pow(q, -1, p) % p
    assert lam == g*g % p != 1
    at_zero = sum(j*d[j-1] for j in w) % p
    root_digit = at_zero*pow(g-q, -1, p) % p
    assert (g*root_digit-at_zero-q*root_digit) % p == 0
    out = {
        "p": p, "g": g, "q": q, "deck_action": lam,
        "degree_over_Fermat": p, "genus": 1+p*p*(p-3)//2,
        "cusp_A0_root_digit": root_digit,
        "exact_integer_sigma_order": n,
    }
    if vectors:
        out.update({"j": w, "integer_w_j": w, "integer_d_j": d})
    return out


def character_and_fibre_checks():
    all_characters = affine = 0
    models = []
    for p in primerange(5, 102):
        d = data(p)
        n = p-1
        coefficients = [sum(j*pow(j, k, p) for j in range(1, p)) % p
                        for k in range(n)]
        assert [k for k, c in enumerate(coefficients) if c] == [p-2]
        for a in range(1, p):
            for j in range(1, p):
                assert (pow(a, -1, p)*j % p) == (pow(a, p-2, p)*j % p)
        all_characters += n
        # Every translation part of a semilinear split fibre has one Q point.
        for c in range(p):
            roots = [j for j in range(p) if (c+(d["g"]-d["q"])*j) % p == 0]
            assert roots == [-c*pow(d["g"]-d["q"], -1, p) % p]
            affine += 1
        # Linear cusp relations leave exactly one of the three odd directions.
        j = list(range(1, p))
        relations = [[int(i//n == t) for i in range(3*n)] for t in range(3)]
        relations += [j+j+[0]*n, j+[0]*n+[-x for x in j], [x*x for x in j]*3]
        rank = lambda rows: nmod_mat([[x % p for x in row] for row in rows], p).rank()
        assert rank(relations) == 6
        selected = []
        for t in range(3):
            row = [0]*(3*n)
            row[t*n:(t+1)*n] = j
            selected.append(row)
        assert rank(relations+selected)-6 == 1
        models.append(d)
    return {"models": models, "Fourier_character_positions": all_characters,
            "all_affine_translation_parts": affine,
            "linear_relation_rank_controls": len(models),
            "geometric_nontriviality_proof_is_commutator_argument_not_this_matrix": True}


def cyclotomic_cusp_controls():
    out = []
    for p in (5, 7, 11, 13, 17, 19):
        F, h = Cyclotomic(p), (p-1)//2
        Lambda = product_powers(F, [(F.one-F.powers[j], j) for j in range(1, p)])
        sign_exponent = h*p-h*(h+1)//2
        root = (-1)**sign_exponent*product_powers(
            F, [(F.one-F.powers[j], 1) for j in range(1, h+1)])
        assert Lambda == power(F, root, p)
        assert sum(j*j for j in range(1, h+1)) % p == 0
        assert F.powers[sum(j*j for j in range(1, p)) % p] == F.one
        # Actual local source points in three positions, not global FLT points.
        local_positions = 0
        local_cover_depths = []
        for m in (2, 3):
            # At the C0 cusp choose X=1,Z=p^m; Y exists in Q_p.
            Gvalues = [(F.mul(F.one-p**m*F.powers[j],
                             F.inv((1-p**m)*F.one)), j) for j in range(1, p)]
            local_A = product_powers(F, Gvalues)
            depth_A = F.lambda_valuation(local_A-F.one)
            assert depth_A >= p+1
            local_cover_depths.append({"v_p_Z_over_X": m, "v_lambda_A_minus_1": depth_A,
                                       "local_pth_root_by_U2_p_equals_U_p_plus_1": True})
            lifted = root_at_minus_one(p, m)
            r, small = int(lifted["r_residue"]), p**m
            for label, x, y, z in (
                ("p_divides_z", r, 1, small),
                ("p_divides_x", small, -r, 1),
                ("p_divides_y", -r, small, 1),
            ):
                N = lifted["Fermat_equation_verified_mod_p_exponent"]
                assert (pow(x, p, p**N)+pow(y, p, p**N)-pow(z, p, p**N)) % (p**N) == 0
                denominator_valuation = (p-1)*vp(x-z, p) if (x-z) % p == 0 else 0
                for j in range(1, p):
                    numerator = x*F.one-z*F.powers[j]
                    value = F.lambda_valuation(numerator)-denominator_valuation
                    expected = p*(1-(p-1)*m) if label == "p_divides_y" else 0
                    assert value == expected and value % p == 0
                    local_positions += 1
        out.append({"p": p, "Lambda_explicit_pth_root_checked": True,
                    "lambda_valuation_checks_on_actual_local_points": local_positions,
                    "actual_local_cover_root_checks": local_cover_depths})
    return out


def local_integrality_distinction():
    rows = []
    for p in (5, 7, 11, 19):
        for ell in (2, 3, 5):
            if ell == p:
                continue
            t, root, N = ell**p, 1, p+4
            target = 1-t
            for accuracy in range(1, N):
                error = (pow(root, p, ell**(accuracy+1))-target) % ell**(accuracy+1)
                assert error % ell**accuracy == 0
                digit = -(error//ell**accuracy)*pow(p*pow(root, p-1, ell), -1, ell) % ell
                root += digit*ell**accuracy
            assert (pow(root, p, ell**N)-target) % ell**N == 0
            assert vp(t, ell) == p and vp(root-1, ell) == p
            rows.append({"p": p, "ell": ell, "t": t, "local_root_mod_ell_power": str(root),
                         "precision": N, "v_ell_t": p, "is_Z_ell_integral_point": False,
                         "asserted_global_Fermat_point": False})
    return rows


def finite_field_models():
    records = []
    for p, ell in ((5, 31), (5, 101), (5, 3001), (7, 43), (7, 1009),
                   (11, 67), (13, 79), (19, 229), (59, 709)):
        assert isprime(ell) and (ell-1) % p == 0
        xi = next(pow(a, (ell-1)//p, ell) for a in range(2, ell)
                  if pow(a, (ell-1)//p, ell) != 1)
        h = (p-1)//2
        roots = {}
        for v in range(1, ell):
            roots.setdefault(pow(v, p, ell), []).append(v)
        def f(u):
            a = 1
            for j in range(1, p):
                a = a*pow(1-pow(xi, j, ell)*u, j, ell) % ell
            return a
        def A(u):
            a = 1
            for j in range(1, p):
                a = a*pow((u-pow(xi, j, ell))*pow(u-1, -1, ell) % ell, j, ell) % ell
            return a
        checks = lift_points = 0
        for u in range(1, ell):
            ypower = (1-pow(u, p, ell)) % ell
            if not ypower or ypower not in roots:
                continue
            v = roots[ypower][0]
            f0, A0 = f(u), A(u)
            assert f0 and A0
            Phi = (pow(u, p, ell)-1)*pow(u-1, -1, ell) % ell
            R = (-1)**h*Phi*pow(u-1, -h, ell) % ell
            assert f0*A0 % ell == pow(R, p, ell)
            B, C = 1, pow(u-1, -h, ell)
            for j in range(1, h+1):
                positive, negative = u-pow(xi, j, ell), u-pow(xi, -j, ell)
                B = B*pow(positive*pow(negative, -1, ell) % ell, j, ell) % ell
                C = C*negative % ell
            assert A0 == B*pow(C, p, ell) % ell
            assert f(xi*u % ell)*pow(f0, -1, ell) % ell == pow((1-u)*pow(v, -1, ell) % ell, p, ell)
            # Product of the S multipliers: S^p(V)=V.
            product = 1
            for j in range(p):
                product = product*(1-pow(xi, j, ell)*u)*pow(v, -1, ell) % ell
            assert product == 1
            # As function field maps, ST(V)/(TS(V))=xi.
            multiplier = (1-u)*pow(v, -1, ell) % ell
            multiplier_after_T = (1-u)*pow(xi*v, -1, ell) % ell
            assert multiplier*pow(multiplier_after_T, -1, ell) % ell == xi
            if f0 in roots:
                V = roots[f0][0]
                newV = multiplier*V % ell
                assert pow(newV, p, ell) == f(xi*u % ell)
                lift_points += 1
            checks += 1
        records.append({"p": p, "ell": ell, "xi": xi,
                        "noncuspidal_u_models_checked": checks,
                        "models_with_actual_V_root_in_base_field": lift_points})
    assert sum(x["models_with_actual_V_root_in_base_field"] for x in records) > 0
    return records


def heisenberg_group_controls():
    rng, orders, associates = Random(20261114), 0, 0
    for p in (5, 7, 11, 13):
        def mul(x, y):
            return ((x[0]+y[0]) % p, (x[1]+y[1]) % p,
                    (x[2]+y[2]+x[0]*y[1]) % p)
        elements = [(a, b, c) for a in range(p) for b in range(p) for c in range(p)]
        for x in elements:
            val = (0, 0, 0)
            for _ in range(p):
                val = mul(val, x)
            assert val == (0, 0, 0)
            orders += 1
        for _ in range(256):
            x, y, z = (rng.choice(elements) for j in range(3))
            assert mul(mul(x, y), z) == mul(x, mul(y, z))
            associates += 1
        S, T, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
        assert mul(S, T) == mul(Z, mul(T, S))
    return {"all_element_pth_powers": orders, "associativity_controls": associates}


def rational_trace_specialization(p, u):
    F, meta = Cyclotomic(p), data(p)
    q = meta["q"]
    G = [F.mul(u-F.powers[j], F.inv((u-1)*F.one)) for j in range(1, p)]
    A = product_powers(F, list(zip(G, range(1, p))))
    theta = [F.zero for _ in range(p)]
    for r in range(p-1):
        a = pow(q, r, p)
        exponents = [((a*j) % p-a*j)//p for j in range(1, p)]
        theta[a] = product_powers(F, list(zip(G, exponents)))
    assert all(theta[a] != F.zero for a in range(1, p))
    def mul(v, w):
        out = [F.zero for _ in range(p)]
        for i, x in enumerate(v):
            for j, y in enumerate(w):
                term = F.mul(x, y)
                if i+j >= p:
                    term = F.mul(term, A)
                out[(i+j) % p] += term
        return out
    vector = [F.one]+[F.zero]*(p-1)
    sums = [F.zero]
    for k in range(1, p+1):
        vector = mul(vector, theta)
        sums.append(p*vector[0])
    # Newton identities give the monic degree-p resultant over Q(u).
    coefficients = [F.one]
    for k in range(1, p+1):
        value = -sum((F.mul(coefficients[k-i], sums[i]) for i in range(1, k+1)), F.zero)/k
        assert len(value) <= 1
        coefficients.append(value)
    rational_coefficients = [str(c[0]) for c in coefficients]
    X = sp.symbols("X")
    polynomial = sp.Poly.from_list([sp.Rational(c) for c in rational_coefficients], X)
    assert polynomial.is_irreducible
    assert polynomial.count_roots(-sp.oo, sp.oo) == p
    finite_checks = 0
    checked_fields = []
    for ell in primerange(2*p+1, 5000):
        if (ell-1) % p:
            continue
        xi = next(pow(a, (ell-1)//p, ell) for a in range(2, ell)
                  if pow(a, (ell-1)//p, ell) != 1)
        values = [(u-pow(xi, j, ell))*pow(u-1, -1, ell) % ell
                  for j in range(1, p)]
        if not all(values):
            continue
        Avalue = 1
        for j, val in enumerate(values, 1):
            Avalue = Avalue*pow(val, j, ell) % ell
        if pow(Avalue, (ell-1)//p, ell) != 1:
            continue
        for w in range(1, ell):
            if pow(w, p, ell) != Avalue:
                continue
            Tvalue = 0
            for r in range(p-1):
                a, coefficient = pow(q, r, p), 1
                for j, val in enumerate(values, 1):
                    coefficient = coefficient*pow(val, ((a*j) % p-a*j)//p, ell) % ell
                Tvalue = (Tvalue+coefficient*pow(w, a, ell)) % ell
            # Independent finite-field substitution in the rational polynomial.
            check = 0
            for coefficient in polynomial.all_coeffs():
                check = (check*Tvalue+int(coefficient.p)*pow(int(coefficient.q), -1, ell)) % ell
            assert check == 0
            finite_checks += 1
        checked_fields.append(ell)
        if len(checked_fields) == 2:
            break
    assert finite_checks
    return {"p": p, "u": u,
            "monic_polynomial_coefficients_descending": rational_coefficients,
            "all_trace_resultant_coefficients_exactly_rational": True,
            "irreducible_over_Q": True, "all_roots_real": True,
            "independent_finite_field_root_substitutions": finite_checks,
            "finite_field_primes": checked_fields,
            "specialized_point_asserted_rational_Fermat_point": False}


def main():
    characters = character_and_fibre_checks()
    cusps = cyclotomic_cusp_controls()
    finite = finite_field_models()
    group = heisenberg_group_controls()
    integrality = local_integrality_distinction()
    traces = [rational_trace_specialization(p, 2) for p in (5, 7)]
    actual = data(59, True)
    assert actual["degree_over_Fermat"] == 59 and actual["genus"] == 97469
    model = {
        "base_curve": "X^59+Y^59=Z^59 over Q",
        "coefficient_field": "Q(zeta_59)",
        "G_j": "(X-zeta_59^j*Z)/(X-Z)",
        "root_equation": "W^59=product(G_j^j,j=1..58)",
        "sigma": {"zeta": "zeta^g", "W": "product(G_j^d_j)*W^q", "X_Y_Z": "fixed"},
        "Q_model": "fixed field of this explicit order-58 sigma",
        "data": actual,
        "both_FLT_cases_lift_without_twists": True,
        "global_non_cuspidal_rational_points_determined": False,
    }
    model_path = ROOT/"odd_regular_heisenberg_cover_59.json"
    model_path.write_text(json.dumps(model, indent=2)+"\n", encoding="utf-8")
    sources = [
        "ODD_REGULAR_HEISENBERG_LIFT.md", "verify_odd_regular_heisenberg_lift.py",
        "odd_regular_heisenberg_cover_59.json",
        "RATIONAL_NORM_SATURATION_AND_LINEAR_CLASS.md",
        "verify_norm_pencil_covers.py", "verify_all_case_regular_twists.py",
    ]
    report = {
        "odd_character_and_Q_descent": characters, "actual_cyclotomic_cusp_checks": cusps,
        "finite_field_function_models": finite, "Heisenberg_group": group,
        "local_pth_power_does_not_imply_S_integrality": integrality,
        "exact_rational_trace_specializations": traces, "model_59": actual,
        "model_16843_invariants": {"p": 16843, "degree": 16843,
                                 "genus": 1+16843**2*(16843-3)//2},
        "recent_primary_source_review": {
            "Kim_Li_Luedtke": "https://arxiv.org/html/2609.01128v1",
            "scope": "Q(zeta_8), fixed prime set above 2; not a uniform FLT rational-point theorem.",
            "Banerjee_Merel": "https://arxiv.org/pdf/2210.04439",
            "cover_already_known_in_literature": True,
        },
        "geometric_foundations_do_not_require_Rohrlich_full_cusp_rank": True,
        "all_global_non_cuspidal_points_excluded": False,
        "new_continuous_exponent_range": False, "full_FLT_proved": False,
        "source_sha256": {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources},
    }
    (ROOT/"odd_regular_heisenberg_lift_checks.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    print(json.dumps({
        "odd_character_models": len(characters["models"]),
        "affine_translation_parts": characters["all_affine_translation_parts"],
        "local_source_valuations": sum(x["lambda_valuation_checks_on_actual_local_points"] for x in cusps),
        "finite_field_u_models": sum(x["noncuspidal_u_models_checked"] for x in finite),
        "actual_V_lift_models": sum(x["models_with_actual_V_root_in_base_field"] for x in finite),
        "trace_specializations": traces,
        "p59_degree": 59, "p59_genus": 97469, "full_FLT_proved": False,
    }))


if __name__ == "__main__":
    main()
