"""Prime-to-p cyclic norm transfer and a global lift on the A3 quotient.

The manuscript supplies the all-fields valuation and global cohomology proofs.
The examples below are not rational FLT counterexamples.
"""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from flint import fq_default_ctx, fq_default_poly_ctx
import sympy as sp
from sympy import factorint, isprime, primerange, primitive_root

from verify_norm_pencil_covers import Cyclotomic, vp
from verify_symmetric_heisenberg_quotient import count_Z5


ROOT = Path(__file__).resolve().parent


class EisensteinExtension:
    """Exact K[t]/(t^e-(1-zeta)); t has local valuation one."""

    def __init__(self, p, e):
        self.F, self.e = Cyclotomic(p), e
        self.lam = self.F.one-self.F.x
        self.zero = tuple(self.F.zero for _ in range(e))
        self.one = self.embed(self.F.one)
        self.t = self.embed(self.lam) if e == 1 else tuple(
            self.F.one if j == 1 else self.F.zero for j in range(e))

    def embed(self, value):
        return (value,)+tuple(self.F.zero for _ in range(self.e-1))

    def add(self, a, b):
        return tuple(x+y for x, y in zip(a, b))

    def neg(self, a):
        return tuple(-x for x in a)

    def sub(self, a, b):
        return self.add(a, self.neg(b))

    def mul(self, a, b):
        out = [self.F.zero for _ in range(self.e)]
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                term = self.F.mul(x, y)
                if i+j >= self.e:
                    term = self.F.mul(term, self.lam)
                out[(i+j) % self.e] += term
        return tuple(out)

    def power(self, a, n):
        out = self.one
        while n:
            if n & 1:
                out = self.mul(out, a)
            a = self.mul(a, a)
            n >>= 1
        return out

    def valuation(self, a):
        terms = [self.e*self.F.lambda_valuation(c)+j for j, c in enumerate(a)
                 if c != self.F.zero]
        assert terms
        # Different residue classes modulo e prevent cancellation.
        assert terms.count(min(terms)) == 1
        return min(terms)


def local_cluster_checks():
    rows, comparisons, regimes = [], 0, Counter()
    for p in (5, 7, 11, 13, 19):
        for e in (1, 3):
            E = EisensteinExtension(p, e)
            samples = [("a=2", E.embed(2*E.F.one))]
            samples += [
                (f"a=1+t^{s}", E.add(E.one, E.power(E.t, s)))
                for s in range(1, 2*e+3)
            ]
            for r in (1, 2):
                for s in (e+1, 2*e+1, e+p):
                    samples.append((f"a=zeta^{r}+t^{s}",
                                    E.add(E.embed(E.F.powers[r]), E.power(E.t, s))))
            for label, a in samples:
                c = E.sub(E.one, E.power(a, p))
                assert c != E.zero
                vc = E.valuation(c)
                vals = [E.valuation(E.sub(a, E.embed(E.F.powers[j]))) for j in range(p)]
                assert sum(vals) == vc
                d = vals[0]
                regime = "below" if d < e else "equal" if d == e else "above"
                regimes[regime] += 1
                if d < e:
                    assert vals == [d]*p
                elif d > e:
                    assert vals[1:] == [e]*(p-1)
                else:
                    assert sum(v > e for v in vals) <= 1
                # In adjoining y^p=c, vc not in pZ forces ramification p.
                # Otherwise the G_j valuations already pass in the base field;
                # we do NOT claim the extension is then unramified.
                multiplier = p if vc % p else 1
                assert all((v-d)*multiplier % p == 0 for v in vals[1:])
                comparisons += p-1
                rows.append({"p": p, "Eisenstein_e": e, "a": label,
                             "v_base_c": vc, "linear_factor_valuations": vals,
                             "forced_ramification_if_needed": multiplier,
                             "asserted_rational_Fermat_point": False})
    assert all(regimes[k] for k in ("below", "equal", "above"))
    return {"exact_algebraic_base_fields": 10, "models": rows,
            "valuation_comparisons": comparisons, "cluster_regimes": dict(regimes)}


def tame_factor_controls():
    rows = []
    for p in (5, 7, 11, 13, 19, 29, 43):
        for a in (2, 3, 5):
            c = 1-a**p
            factors = factorint(abs(c))
            for ell, v in factors.items():
                ell, v = int(ell), int(v)
                if ell == p:
                    continue
                d = vp(a-1, ell) if (a-1) % ell == 0 else 0
                if d:
                    assert d == v
                    vector = [-d]*(p-1)
                else:
                    assert ell % p == 1 and pow(a, p, ell) == 1 and a % ell != 1
                    vector = [v]+[0]*(p-2)
                multiplier = p if v % p else 1
                assert all(x*multiplier % p == 0 for x in vector)
                rows.append({"p": p, "a": a, "ell": ell, "v_ell_c": v,
                             "G_valuations_at_a_chosen_K_prime": vector,
                             "forced_relative_ramification_if_needed": multiplier})
    return rows


def norm_identity_controls():
    a, b, c, q = sp.symbols("a b c q")
    e1 = a+b+c
    r, s = (a*b+b*c+c*a)/e1**2, a*b*c/e1**3
    d = (a-b)*(b-c)*(c-a)/e1**3
    M = 1+q**3+(q+q*q)*(r-3*s)/(2*s)+(q*q-q)*d/(2*s)
    direct = (c+q*a)*(b+q*c)*(a+q*b)/(a*b*c)
    assert sp.cancel(M-direct) == 0
    x, y, z, t = sp.symbols("r s d t")
    formula = lambda u, v: 1+u**3+(u+u*u)*(x-3*y)/(2*y)+(u*u-u)*v/(2*y)
    assert sp.cancel(formula(t, -z)-t**3*formula(1/t, z)) == 0
    records = []
    for p, ell in ((5, 31), (7, 43), (11, 67), (13, 79), (19, 229), (59, 709)):
        xi = pow(int(primitive_root(ell)), (ell-1)//p, ell)
        powers = {pow(v, p, ell): v for v in range(1, ell)}
        count = 0
        for u in range(1, ell):
            yp = (1-pow(u, p, ell)) % ell
            if not yp or yp not in powers:
                continue
            v = powers[yp]
            E1 = (u+v-1) % ell
            if not E1:
                continue
            r = (u*v-u-v)*pow(E1, -2, ell) % ell
            s = -u*v*pow(E1, -3, ell) % ell
            d = (u-v)*(v+1)*(-1-u)*pow(E1, -3, ell) % ell
            directN, formulaN, reflectedN, productM = 1, 1, 1, 1
            for j in range(1, p):
                zeta = pow(xi, j, ell)
                m = (1+zeta**3+(zeta+zeta*zeta)*(r-3*s)*pow(2*s, -1, ell)
                     +(zeta*zeta-zeta)*d*pow(2*s, -1, ell)) % ell
                mr = (1+zeta**3+(zeta+zeta*zeta)*(r-3*s)*pow(2*s, -1, ell)
                      -(zeta*zeta-zeta)*d*pow(2*s, -1, ell)) % ell
                factors = [(1-zeta*w) % ell for w in
                           (u, pow(v, -1, ell), -v*pow(u, -1, ell) % ell)]
                assert m == factors[0]*factors[1]*factors[2] % ell
                directN = directN*pow(factors[0]*factors[1]*factors[2] % ell, j, ell) % ell
                formulaN = formulaN*pow(m, j, ell) % ell
                reflectedN = reflectedN*pow(mr, j, ell) % ell
                productM = productM*m % ell
            Kvalue = -s*pow(r-s, -1, ell) % ell
            assert directN == formulaN
            assert productM == Kvalue
            assert formulaN*reflectedN % ell == pow(Kvalue, p, ell)
            count += 1
            if count == 16:
                break
        assert count
        records.append({"p": p, "ell": ell, "actual_Fermat_residue_models": count})
    return {"exact_symbolic_cyclic_product_and_reflection": True,
            "finite_function_models": records}


def base_residue_sieve(ell, degree):
    F = fq_default_ctx(ell, degree, "a")
    R = fq_default_poly_ctx(F)
    X = R([0, 1])
    q = ell**degree
    xi = F(pow(int(primitive_root(ell)), (ell-1)//5, ell))
    elements = [F(a) for a in range(ell)] if degree == 1 else [
        F([a, b]) for a in range(ell) for b in range(ell)]
    # The single rational cusp at infinity lifts, by the proved cusp splitting.
    total, passed, finite_passes = 1, 1, []
    for r in elements:
        FB = -100*r**5+200*r**3-180*r*r+60*r-7
        if FB.is_zero():
            ys = [F.zero()]
        elif FB.is_square():
            y0 = FB.sqrt()
            ys = [y0, -y0]
        else:
            continue
        for y in ys:
            total += 1
            cusp = False
            if r == F.one():
                omega = (X*X+X+1).roots()[0][0]
                value = F.one()
                for j in range(1, 5):
                    value *= (1+xi**j*omega)**j
                value = value**3
                ok = (value**((q-1)//5)).is_one()
                mode = "A3_fixed_branch"
            else:
                s = (5*r-5*r*r-1)/(5*(1-r))
                if s.is_zero():
                    ok, cusp, mode = True, True, "finite_cusp_leading_unit"
                else:
                    d = y/(5*(1-r))
                    value = F.one()
                    for j in range(1, 5):
                        z = xi**j
                        M = 1+z**3+(z+z*z)*(r-3*s)/(2*s)+(z*z-z)*d/(2*s)
                        value *= M**j
                    assert not value.is_zero()
                    ok = (value**((q-1)//5)).is_one()
                    mode = "direct_norm_M"
            passed += ok
            if ok and degree == 1:
                finite_passes.append({"r": int(r.to_list()[0]), "Y": int(y.to_list()[0]),
                                      "mode": mode, "is_geometric_cusp": cusp})
    previous = count_Z5(ell, degree)
    assert total == previous["N_B_direct_hyperelliptic"]
    assert 5*passed == previous["N_U"]
    if ell == 11 and degree == 1:
        assert passed == 5 and all(x["is_geometric_cusp"] for x in finite_passes)
        assert {(x["r"], x["Y"]) for x in finite_passes} == {
            (2, 2), (2, 9), (10, 4), (10, 7)}
    return {"ell": ell, "degree": degree, "q": q, "base_points": total,
            "liftable_base_points": passed, "excluded_residues": total-passed,
            "finite_passes_if_prime_field": finite_passes,
            "independent_match_to_cubic_field_point_count": True}


def higher_weight_and_norm_boundary():
    F = Cyclotomic(5)
    eta = F.mul(F.powers[2], F.one+F.x)
    sigma_eta = F.mul(F.powers[4], F.one+F.powers[2])
    assert F.mul(eta, sigma_eta) == -F.one
    assert pow(3, 5, 11) == 1 and pow(3, 1, 11) != 1
    eta_residue = pow(3, 2, 11)*(1+3) % 11
    assert eta_residue == 3 and pow(eta_residue, 2, 11) == 9 != 1
    witnesses = []
    for p in (5, 7, 11, 19):
        for ell in primerange(p+2, 10000):
            e = (ell-1)//p
            if (ell-1) % p or e % p == 0 or pow(2, e, ell) != 1:
                continue
            xi = pow(int(primitive_root(ell)), e, ell)
            root2 = next(a for a in range(1, ell) if pow(a, p, ell) == 2)
            assert pow(xi, p, ell) == 1 and xi != 1 and pow(xi, e, ell) != 1
            witnesses.append({"p": p, "ell": ell, "xi": xi, "pth_root_of_2": root2,
                              "zeta_residue_symbol": pow(xi, e, ell),
                              "symbol_digit": e % p,
                              "norm_of_zeta_in_degree_p_extension": 1})
            break
        else:
            raise AssertionError("finite witness missing")
    return {"actual_weight_three_unit_witness": {
                "p": 5, "ell": 11, "xi": 3, "eta_2_residue": 3,
                "symbol": 9, "Kummer_character": 2, "Tate_weight": 3},
            "degree_p_norm_noninjectivity_witnesses": witnesses,
            "all_local_models_claimed_global_rational_Fermat_points": False}


def main():
    local = local_cluster_checks()
    tame = tame_factor_controls()
    identities = norm_identity_controls()
    residues = [base_residue_sieve(ell, degree)
                for ell in (11, 31, 41, 61, 71, 151) for degree in (1, 2)]
    boundary = higher_weight_and_norm_boundary()
    model = {
        "all_primes_p_at_least": 5,
        "base": ["P_p(r,s)=0", "d^2=r^2-4*r^3-4*s-27*s^2+18*r*s"],
        "M_z": "1+z^3+(z+z^2)*(r-3*s)/(2*s)+(z^2-z)*d/(2*s)",
        "root_equation_over_K": "T^p=product(M_(zeta^j)^j,j=1..p-1)",
        "root_geometric_description": "T=V*C(V)*C^2(V)",
        "Q_descent": "sigma(T)=product(E(u),E(1/v),E(-v/u))*T^q0; q0=g^(-1) mod p",
        "all_Q_base_points_lift_uniquely": True,
        "geometric_degree": "p",
        "base_genus": "(p-1)*(p-2)/6",
        "new_global_rational_point_exclusion_claimed": False,
    }
    model_name = "cyclic_norm_cover_models.json"
    (ROOT/model_name).write_text(json.dumps(model, indent=2)+"\n", encoding="utf-8")
    sources = [
        "CYCLIC_NORM_TRANSFER_AND_GLOBAL_LIFT.md", "verify_cyclic_norm_transfer.py", model_name,
        "SYMMETRIC_HEISENBERG_QUOTIENT.md", "verify_symmetric_heisenberg_quotient.py",
        "ODD_REGULAR_HEISENBERG_LIFT.md", "verify_norm_pencil_covers.py",
    ]
    report = {
        "exact_algebraic_cluster_models": local, "non_p_prime_factor_models": tame,
        "norm_function_identities": identities, "direct_norm_residue_sieves": residues,
        "higher_weight_and_norm_boundary": boundary,
        "global_theorem": "U_p(Q) -> B_p(Q) is bijective; not an isomorphism of curves.",
        "H1_Tate2_vanishing_proof": "Kummer, prime-to-p descent, Herbrand B2; manuscript section 4.",
        "H1_Tate3_nonzero": True, "automatic_infinite_tower_proved": False,
        "all_recoverable_non_cuspidal_points_excluded": False,
        "new_continuous_exponent_range": False, "full_FLT_proved": False,
        "source_sha256": {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources},
    }
    (ROOT/"cyclic_norm_transfer_checks.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    print(json.dumps({
        "local_models": len(local["models"]), "valuation_comparisons": local["valuation_comparisons"],
        "cluster_regimes": local["cluster_regimes"], "tame_prime_models": len(tame),
        "residue_sieves": len(residues),
        "F11_base_and_liftable": (residues[0]["base_points"], residues[0]["liftable_base_points"]),
        "F11_finite_allowed": residues[0]["finite_passes_if_prime_field"],
        "norm_boundary_witnesses": boundary["degree_p_norm_noninjectivity_witnesses"],
        "full_FLT_proved": False,
    }, ensure_ascii=False))


if __name__ == "__main__":
    main()
