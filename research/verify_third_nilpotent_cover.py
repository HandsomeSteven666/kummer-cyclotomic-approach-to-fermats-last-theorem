"""Explicit third nilpotent Kummer cover, exact identities and finite controls.

The general proofs and the finite global-twist theorem are in the manuscript.
Finite-field models below are not rational FLT counterexamples.
"""

from collections import Counter, deque
from hashlib import sha256
from itertools import product
import json
from math import factorial
from pathlib import Path

import sympy as sp
from flint import nmod_poly
from sympy import primerange, primitive_root

from verify_norm_pencil_covers import Cyclotomic
from verify_all_case_regular_twists import power, product_powers


ROOT = Path(__file__).resolve().parent


def integer_identities(p):
    g = int(primitive_root(p))
    w1, w2 = list(range(p)), [j*j for j in range(p)]
    d1 = [w1[(j-1) % p]-w1[j] for j in range(p)]
    d2 = [w2[(j-1) % p]-w2[j] for j in range(p)]
    assert d1 == [p-1]+[-1]*(p-1)
    assert d2 == [(p-1)**2]+[1-2*j for j in range(1, p)]
    assert d2 == [-2*j+1+p*(p-2)*int(j == 0) for j in range(p)]
    assert sum(w1) % p == sum(w2) % p == 0
    descent = []
    for r in (1, 2):
        q, gi = pow(g, -r, p), pow(g, -1, p)
        w = [j**r for j in range(1, p)]
        d = []
        for j in range(1, p):
            delta = ((gi*j) % p)**r-q*j**r
            assert delta % p == 0
            d.append(delta//p)
        e, qpower = [0]*(p-1), 1
        for _ in range(p-1):
            e = [e[gi*j % p-1]+qpower*d[j-1] for j in range(1, p)]
            qpower *= q
        assert all(x+(qpower-1)//p*y == 0 for x, y in zip(e, w))
        descent.append({"r": r, "q": q, "deck_multiplier": g*pow(q, -1, p) % p,
                        "sigma_exact_order": p-1,
                        "d_j_if_p_le_19": d if p <= 19 else None})
    assert pow(g, 2, p) != 1 and pow(g, 3, p) != 1
    R = sp.Matrix([[0, -1], [1, -1]])
    assert R*R+R+sp.eye(2) == sp.zeros(2)
    assert int((R-sp.eye(2)).det()) == 3
    return {"p": p, "g": g, "descent": descent,
            "degree_over_F": p**3, "degree_over_H": p**2,
            "genus": 1+p**4*(p-3)//2, "group_order": p**5,
            "lower_central_ranks": [2, 1, 2]}


def rational_phase_controls():
    rows = []
    for p in (5, 7, 11, 13, 19):
        F, g = Cyclotomic(p), int(primitive_root(p))
        q, h, u = pow(g, -1, p), (p-1)//2, 2*F.one
        ds = [((q*j) % p-q*j)//p for j in range(1, p)]
        raw = product_powers(F, [
            (F.one-F.mul(F.powers[j], u), ds[j-1]) for j in range(1, p)])
        DG = product_powers(F, [
            (F.mul(u-F.powers[j], F.inv(u-F.one)), ds[j-1]) for j in range(1, p)])
        R0 = ((-1)**h*(2**p-1))*F.one
        prior = F.mul(power(F, R0, 1-q), F.inv(DG))
        c0 = sum(j*ds[j-1] for j in range(1, p)) % p
        assert F.mul(F.powers[-c0 % p], raw) == prior
        rows.append({"p": p, "c0": c0, "same_previously_fixed_Q_model": True})
    return rows


def truncated_power(a, exponent, precision, p):
    out = nmod_poly([1], p)
    while exponent:
        if exponent & 1:
            out = (out*a).truncate(precision)
        a = (a*a).truncate(precision)
        exponent >>= 1
    return out


def truncated_unit_log(a, p):
    precision = p-1
    theta = truncated_power(a, p-1, precision, p)-1
    assert int(theta[0]) == int(theta[1]) == 0
    out, term = nmod_poly([], p), nmod_poly([1], p)
    for m in range(1, p-1):
        term = (term*theta).truncate(precision)
        out += term*((-1)**(m+1)*pow(m, -1, p) % p)
    return out.truncate(precision)


def regular_local_templates(p):
    k, precision = p-3, p-1
    bern = sp.bernoulli(k)
    bern_mod = int(bern.p)*pow(int(bern.q), -1, p) % p
    assert bern_mod
    exp = nmod_poly([pow(factorial(m), -1, p) for m in range(precision)], p)
    powers = [nmod_poly([1], p)]
    for _ in range(p-1):
        powers.append((powers[-1]*exp).truncate(precision))
    # Direct geometric-sum units avoid division by a zero constant term.
    eps = nmod_poly([1], p)
    for j in range(1, p):
        beta = sum(powers[:j], nmod_poly([], p))
        eps = (eps*truncated_power(beta, j*j, precision, p)).truncate(precision)
    eps_log = truncated_unit_log(eps, p)
    cp_coeff = bern_mod*pow(k*factorial(k), -1, p) % p
    assert eps_log == nmod_poly([0]*k+[cp_coeff], p)
    z = nmod_poly([0, 1], p)
    P = z
    for m in range(1, k):
        P = z*((1-z)*P.derivative()+m*P)
    theta = {}
    coefficient_tests = 0
    for t in range(p):
        if t == 1:
            continue
        gamma = nmod_poly([1], p)
        for j in range(1, p):
            factor = 1-powers[j]*t
            gamma = (gamma*truncated_power(factor, j*j, precision, p)).truncate(precision)
        actual = truncated_unit_log(gamma, p)
        R = int(P(t))*pow(1-t, -k, p) % p
        li3 = sum(pow(t, n, p)*pow(n, -3, p) for n in range(1, p)) % p
        assert R == li3*pow(1-t, -1, p) % p
        expected = -R*pow(factorial(k), -1, p) % p
        assert actual == nmod_poly([0]*k+[expected], p)
        a = expected*pow(cp_coeff, -1, p) % p
        assert a == 3*li3*pow(bern_mod*(1-t), -1, p) % p
        theta[t] = a
        coefficient_tests += precision
    parameters = [t for t in range(2, p)
                  if (pow(t, p, p*p)+pow(1-t, p, p*p)-1) % (p*p) == 0]
    templates = {(0, 0), (1, 0), (0, 1)}
    templates |= {(theta[t], theta[1-t if 1-t >= 0 else 1-t+p]) for t in parameters}
    assert len(templates) <= p+1
    if p == 5:
        assert parameters == [] and len(templates) == 3
    if p == 7:
        assert parameters == [3, 5]
    return {"p": p, "k": k, "B_k_mod_p": bern_mod,
            "actual_unit_log_nonzero_coefficient": cp_coeff,
            "direct_product_log_coefficient_checks": coefficient_tests,
            "finite_trilog_formula_checks": p-1,
            "first_case_local_parameters": parameters,
            "complete_regular_template_pairs": [list(pair) for pair in sorted(templates)],
            "number_of_templates": len(templates), "full_unpruned_family_size": p*p}


def bracket(a, b, p=None):
    out = (0, 0, a[0]*b[1]-a[1]*b[0],
           a[0]*b[2]-a[2]*b[0], a[1]*b[2]-a[2]*b[1])
    return tuple(x % p for x in out) if p else out


def bch(a, b, p=None):
    c = bracket(a, b, p)
    ac = bracket(a, c, p)
    bc = bracket(b, c, p)
    h, t = (pow(2, -1, p), pow(12, -1, p)) if p else (sp.Rational(1, 2), sp.Rational(1, 12))
    out = tuple(a[i]+b[i]+h*c[i]+t*(ac[i]-bc[i]) for i in range(5))
    return tuple(x % p for x in out) if p else out


def exact_group_controls():
    a, b, c = [sp.symbols(f"{name}0:5") for name in ("a", "b", "c")]
    left, right = bch(bch(a, b), c), bch(a, bch(b, c))
    assert all(sp.expand(x-y) == 0 for x, y in zip(left, right))
    rows = []
    zero, x, y = (0,)*5, (1, 0, 0, 0, 0), (0, 1, 0, 0, 0)
    for p in (5, 7):
        elements = list(product(range(p), repeat=5))
        for a in elements:
            acc = zero
            for _ in range(p):
                acc = bch(acc, a, p)
            assert acc == zero
        seen, queue = {zero}, deque([zero])
        while queue:
            a = queue.popleft()
            for z in (x, y):
                v = bch(a, z, p)
                if v not in seen:
                    seen.add(v)
                    queue.append(v)
        assert len(seen) == p**5
        rows.append({"p": p, "all_group_elements_checked": len(elements),
                     "all_pth_powers_identity": True, "two_generator_BFS_order": len(seen)})
    return {"symbolic_BCH_associativity_in_15_variables": True, "finite_groups": rows,
            "three_cycle_central_norm_matrix": [[0, 0], [0, 0]],
            "three_cycle_fixed_space_dimension_for_p_at_least_5": 0,
            "linearly_disjoint_real_cyclic_cubic_unit_tensor_invariants_dimension": 2}


class FiniteCover:
    def __init__(self, p, ell, xi):
        self.p, self.ell, self.xi = p, ell, xi
        self.h = (p-1)//2
        assert (ell-1) % p == 0 and pow(xi, p, ell) == 1 and xi != 1
        self.L = (-1)**(self.h*p-self.h*(self.h+1)//2)
        for j in range(1, self.h+1):
            self.L = self.L*(1-pow(xi, j, ell)) % ell

    def inv(self, a):
        return pow(a, -1, self.ell)

    def f(self, z, r):
        acc = 1
        for j in range(1, self.p):
            acc = acc*pow((1-pow(self.xi, j, self.ell)*z) % self.ell,
                          j**r, self.ell) % self.ell
        return acc

    def Q(self, u, v):
        acc = 0
        for a in range(self.p):
            term = (-1)**a*pow(self.xi, -a*(a+1)//2, self.ell)*pow(u, a, self.ell)
            for j in range(1, self.p-a):
                term = term*(v-pow(self.xi, j, self.ell)) % self.ell
            acc = (acc+term) % self.ell
        return acc*self.L*self.inv(self.p) % self.ell

    def S(self, point):
        u, v, V, A, B = point
        ell = self.ell
        return (self.xi*u % ell, v, (1-u)*self.inv(v)*V % ell,
                v*pow(1-u, self.p-2, ell)*self.inv(V*V)*A % ell, B)

    def T(self, point):
        u, v, V, A, B = point
        ell, Q = self.ell, self.Q(u, v)
        return (u, self.xi*v % ell, V, A,
                u*pow(1-v, self.p-2, ell)*V*V*self.inv(Q*Q)*B % ell)

    def D(self, point, a, b, c):
        u, v, V, A, B = point
        return (u, v, V*pow(self.xi, a, self.ell) % self.ell,
                A*pow(self.xi, b, self.ell) % self.ell,
                B*pow(self.xi, c, self.ell) % self.ell)

    def check_point(self, point, alpha, beta):
        u, v, V, A, B = point
        p, ell = self.p, self.ell
        assert (pow(u, p, ell)+pow(v, p, ell)) % ell == 1
        assert pow(V, p, ell) == self.f(u, 1)
        assert pow(A, p, ell)*alpha % ell == self.f(u, 2)
        assert pow(B, p, ell)*beta % ell == self.f(v, 2)
        Q = self.Q(u, v)
        assert pow(Q, p, ell) == self.f(u, 1)*self.f(v, 1) % ell
        assert self.Q(self.xi*u % ell, v) == (1-u)*self.inv(v)*Q % ell
        assert self.Q(u, self.xi*v % ell) == (1-v)*self.inv(u)*Q % ell


def finite_point_controls(p, ell, xi):
    F = FiniteCover(p, ell, xi)
    e = (ell-1)//p
    digits = {pow(xi, j, ell): j for j in range(p)}
    roots = {}
    for a in range(1, ell):
        roots.setdefault(pow(a, p, ell), []).append(a)
    total, heis, checked = 0, 0, 0
    histogram, witnesses = Counter(), {}
    for u in range(1, ell):
        for v in roots.get((1-pow(u, p, ell)) % ell, []):
            total += 1
            if pow(F.f(u, 1), e, ell) != 1:
                continue
            heis += 1
            pair = (digits[pow(F.f(u, 2), e, ell)], digits[pow(F.f(v, 2), e, ell)])
            histogram[pair] += 1
            witnesses.setdefault(pair, [u, v])
            # One representative per pair, in each of two cyclotomic embeddings.
            if histogram[pair] != 1:
                continue
            V = roots[F.f(u, 1)][0]
            point = (u, v, V, 1, 1)
            alpha, beta = F.f(u, 2), F.f(v, 2)
            F.check_point(point, alpha, beta)
            for action in (F.S, F.T):
                current = point
                for _ in range(p):
                    current = action(current)
                    F.check_point(current, alpha, beta)
                    checked += 1
                assert current == point
            # Function-field composition acts on coordinate values in reverse order.
            assert F.T(F.S(point)) == F.S(F.T(F.D(point, 1, 1, -1)))
            for a, b, c in product(range(p), repeat=3):
                assert F.D(F.S(point), a, b, c) == F.S(F.D(point, a, b+2*a, c))
                assert F.D(F.T(point), a, b, c) == F.T(F.D(point, a, b, c-2*a))
                checked += 2
    assert heis and sum(histogram.values()) == heis
    if p == 5 and ell == 151 and xi == 59:
        assert heis == 75 and set(histogram) == {(1, 2), (1, 1), (2, 1)}
    cp = F.f(1, 2)
    return {"p": p, "ell": ell, "xi": xi,
            "noncuspidal_F_points": total, "passing_H_points": heis,
            "square_weight_symbol_pairs": [
                {"digits": list(pair), "count": count, "example_u_v": witnesses[pair]}
                for pair, count in sorted(histogram.items())],
            "untwisted_third_cover_passing_base_points": histogram[(0, 0)],
            "actual_root_and_group_checks": checked,
            "circular_pseudo_unit_f2_at_1_symbol_digit": digits[pow(cp, e, ell)],
            "models_asserted_global_Q_Fermat_points": False}


def main():
    integers = [integer_identities(int(p)) for p in primerange(5, 102)]
    phases = rational_phase_controls()
    groups = exact_group_controls()
    local = [regular_local_templates(int(p)) for p in list(primerange(5, 44))+[59]]
    finite = []
    for p, ell, xi in ((5, 151, 59), (7, 379, 125), (11, 331, 270), (13, 911, 900)):
        for a in (1, 2):
            finite.append(finite_point_controls(p, ell, pow(xi, a, ell)))
    model = {
        "all_primes_p_at_least": 5,
        "base": "u^p+v^p=1",
        "f_r": "product((1-zeta^j*z)^(j^r),j=1..p-1)",
        "root_equations": ["V^p=f_1(u)", "A^p=f_2(u)/alpha", "B^p=f_2(v)/beta"],
        "twist_space": "(V_K^(p-3))^2",
        "twist_space_dimension": "2+2*dim(Cl(K)[p]^(p-3))",
        "number_of_Q_models": "p^(2+2*dim(Cl(K)[p]^(p-3)))",
        "geometric_degree_over_F": "p^3", "geometric_degree_over_H": "p^2",
        "genus": "1+p^4*(p-3)/2",
        "geometric_group_over_three_punctured_line": "free two-generator class-three exponent-p group",
        "group_order": "p^5", "lower_central_ranks": [2, 1, 2],
        "Q_deck_arithmetic_multipliers": ["g^2", "g^3", "g^3"],
        "when_B_p_minus_3_regular": {
            "actual_basis": "C_p=f_2(1); unit representative C_p/(1-zeta)^(sum j^2)",
            "theta": "3*li_(3,p)(t)/(B_(p-3)*(1-t))",
            "templates": "{(0,0),(1,0),(0,1)} union {(theta(t),theta(1-t)):t in T_p}",
            "number_of_models_at_most": "p+1",
            "irregular_boundary_uses_full_family": True},
        "noncuspidal_Q_points_partitioned_by_twists": True,
        "all_nontrivial_twists_discarded": False,
        "source_theorem_proves_global_point_exclusion": False,
        "regular_example_59": next(x for x in local if x["p"] == 59),
    }
    model_name = "third_nilpotent_cover_models.json"
    (ROOT/model_name).write_text(json.dumps(model, indent=2)+"\n", encoding="utf-8")
    sources = [
        "EXPLICIT_THIRD_NILPOTENT_COVER_AND_TWISTS.md", "verify_third_nilpotent_cover.py", model_name,
        "SYMMETRIC_HEISENBERG_QUOTIENT.md", "ODD_REGULAR_HEISENBERG_LIFT.md",
        "CYCLIC_NORM_TRANSFER_AND_GLOBAL_LIFT.md", "verify_norm_pencil_covers.py",
        "verify_all_case_regular_twists.py", "AUXILIARY_CHARACTER_COVERAGE.md",
    ]
    report = {
        "integer_weight_controls": integers, "same_rational_H_model_phase_checks": phases,
        "actual_class_three_group": groups, "finite_root_and_symbol_controls": finite,
        "regular_character_actual_local_products_and_finite_trilog_templates": local,
        "global_theorem": "Noncuspidal rational Fermat points partition among p^(2*d_p) third-layer twists.",
        "geometric_independence_uses_Rohrlich": False,
        "geometric_independence_general_proof": "Two coordinate differences reduce quadratic weights to the independent linear class.",
        "global_unit_and_class_group_twists_kept": True,
        "new_continuous_exponent_range": False, "all_global_non_cuspidal_points_excluded": False,
        "full_FLT_proved": False,
        "source_sha256": {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources},
    }
    (ROOT/"third_nilpotent_cover_checks.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    print(json.dumps({
        "integer_parameter_families": len(integers), "phase_checks": len(phases),
        "symbolic_BCH_associativity": True,
        "finite_group_elements_checked": sum(x["all_group_elements_checked"] for x in groups["finite_groups"]),
        "actual_finite_cover_models": len(finite),
        "actual_root_and_group_checks": sum(x["actual_root_and_group_checks"] for x in finite),
        "direct_local_product_log_coefficient_checks": sum(x["direct_product_log_coefficient_checks"] for x in local),
        "finite_trilog_formula_checks": sum(x["finite_trilog_formula_checks"] for x in local),
        "regular_template_counts": {x["p"]: x["number_of_templates"] for x in local},
        "F_151_square_weight_pairs": finite[0]["square_weight_symbol_pairs"],
        "full_FLT_proved": False}, ensure_ascii=False))


if __name__ == "__main__":
    main()
