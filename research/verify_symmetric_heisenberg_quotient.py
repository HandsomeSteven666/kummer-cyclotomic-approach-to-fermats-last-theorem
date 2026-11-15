"""Symmetric Heisenberg quotients and exact finite arithmetic controls.

General proofs are in SYMMETRIC_HEISENBERG_QUOTIENT.md.
No complete FLT theorem or rational-point classification is imported.
"""

from hashlib import sha256
import json
from math import gcd
from pathlib import Path

from flint import fq_default_ctx, fq_default_poly_ctx
import sympy as sp
from sympy import isprime, primerange, primitive_root

from verify_norm_pencil_covers import Cyclotomic
from verify_all_case_regular_twists import power, product_powers
from verify_odd_regular_heisenberg_lift import data as odd_data


ROOT = Path(__file__).resolve().parent


def symmetric_root_polynomial(F):
    """Return b(u,v) as a triangular array of exact cyclotomic coefficients."""
    p, n = F.p, F.p-1
    rows = []
    for a in range(p):
        P = [F.one]
        for j in range(1, p-a):
            out = [F.zero]*(len(P)+1)
            for k, value in enumerate(P):
                out[k] -= F.mul(value, F.powers[j])
                out[k+1] += value
            P = out
        ca = (-1)**a*F.powers[-a*(a+1)//2 % p]
        rows.append([F.mul(ca, c) for c in P])
    for a in range(p):
        for b in range(p-a):
            assert rows[a][b] == rows[b][a]
    for i in range(1, p):
        for a in range(i):
            value = sum((F.mul(c, F.powers[-i*b % p])
                         for b, c in enumerate(rows[a])), F.zero) % F.phi
            assert value == F.zero
    assert rows[n][0] == F.one and sum(rows[0], F.zero) == p*F.one
    return rows


def phases_exact(p):
    F, meta = Cyclotomic(p), odd_data(p, True)
    h, g, q = (p-1)//2, meta["g"], meta["q"]
    d = meta["integer_d_j"]
    C = sum(j*d[j-1] for j in range(1, p)) % p
    sign = (-1)**(h*p-h*(h+1)//2)
    L = sign*product_powers(F, [(F.one-F.powers[j], 1) for j in range(1, h+1)])
    sigmaL = sign*product_powers(F, [(F.one-F.powers[g*j % p], 1) for j in range(1, h+1)])
    M = product_powers(F, [(F.one-F.powers[j], d[j-1]) for j in range(1, p)])
    E1 = F.mul(power(F, ((-1)**h*p)*F.one, 1-q), F.inv(M))
    denominator = F.mul(F.powers[-C % p], F.mul(E1, power(F, L, q)))
    Hs = F.mul(sigmaL, F.inv(denominator))
    cs = next(j for j in range(p) if Hs == F.powers[j])
    aS, aR = -cs*pow(g-q, -1, p) % p, -C*pow(g-q, -1, p) % p
    assert (cs+(g-q)*aS) % p == 0 and (C+(g-q)*aR) % p == 0
    return {"p": p, "g": g, "q": q, "c_S": cs, "c_R": C,
            "a_S": aS, "a_R": aR, "deck_arithmetic_multiplier": g*g % p}


def finite_lift_controls(p, ell, phases):
    xi0 = pow(int(primitive_root(ell)), (ell-1)//p, ell)
    h, q, g = (p-1)//2, phases["q"], phases["g"]
    checked = 0
    for xi in (xi0, pow(xi0, 2, ell)):
        def L(z):
            ans = (-1)**(h*p-h*(h+1)//2)
            for j in range(1, h+1):
                ans = ans*(1-pow(z, j, ell)) % ell
            return ans
        def b(u, v, z):
            ans = 0
            for a in range(p):
                value = 1
                for j in range(1, p-a):
                    value = value*(v-pow(z, j, ell)) % ell
                ans = (ans+(-1)**a*pow(z, -a*(a+1)//2, ell)*pow(u, a, ell)*value) % ell
            return ans
        def Fs(u, v, z):
            return L(z)*pow(p, -1, ell)*b(u, v, z) % ell
        def Fr(u):
            return (-1)**h*(pow(u, p, ell)-1)*pow(u-1, -1, ell)*pow(u, -h, ell) % ell
        def R0(u):
            return (-1)**h*(pow(u, p, ell)-1)*pow(u-1, -h-1, ell) % ell
        def E(u):
            D = 1
            for j in range(1, p):
                Gj = (u-pow(xi, j, ell))*pow(u-1, -1, ell) % ell
                dj = ((q*j) % p-q*j)//p
                D = D*pow(Gj, dj, ell) % ell
            return pow(R0(u), 1-q, ell)*pow(D, -1, ell) % ell
        def f(u):
            ans = 1
            for j in range(1, p):
                ans = ans*pow(1-pow(xi, j, ell)*u, j, ell) % ell
            return ans
        def S(point):
            u, v, w = point
            return (v, u, pow(xi, phases["a_S"], ell)*Fs(u, v, xi)*pow(w, -1, ell) % ell)
        def R(point):
            u, v, w = point
            return (pow(u, -1, ell), -v*pow(u, -1, ell) % ell,
                    pow(xi, phases["a_R"], ell)*Fr(u)*pow(w, -1, ell) % ell)
        powers = {pow(v, p, ell): v for v in range(1, ell)}
        samples = 0
        for u in range(1, ell):
            t = (1-pow(u, p, ell)) % ell
            if not t or t not in powers:
                continue
            v = powers[t]
            fs, fr = Fs(u, v, xi), Fr(u)
            assert fs == Fs(v, u, xi)
            assert pow(fs, p, ell) == f(u)*f(v) % ell
            assert pow(fr, p, ell) == f(u)*f(pow(u, -1, ell)) % ell
            assert Fr(pow(u, -1, ell)) == fr
            cs = Fs(u, v, pow(xi, g, ell))*pow(E(u)*E(v)*pow(fs, q, ell), -1, ell) % ell
            cr = fr*pow(E(u)*E(pow(u, -1, ell))*pow(fr, q, ell), -1, ell) % ell
            assert cs == pow(xi, phases["c_S"], ell)
            assert cr == pow(xi, phases["c_R"], ell)
            assert cs*pow(xi, (g-q)*phases["a_S"], ell) % ell == 1
            assert cr*pow(xi, (g-q)*phases["a_R"], ell) % ell == 1
            # w is a formal nonzero coordinate: the even-length identities
            # cancel it without asserting that w=1 is on the covering.
            point = (u, v, 1)
            assert S(S(point)) == point and R(R(point)) == point
            image = point
            for _ in range(3):
                image = S(R(image))
            assert image == point
            samples += 1
            checked += 1
            if samples == 16:
                break
        assert samples
    return {"p": p, "ell": ell, "two_embeddings_function_models": checked}


def genera_and_cusps():
    models = []
    for p in primerange(5, 1001):
        gF = (p-1)*(p-2)//2
        gH = 1+p*p*(p-3)//2
        gD = (p-1)*(p-5)//12
        gB = (p-1)*(p-2)//6
        gU = 1+(p*p*(p-3)-4*p)//6
        gZ = (p-1)*(p*p-2*p-9)//12
        assert 2*gH-2 == 6*(2*gZ-2)+3*(p+1)+4*p
        assert gU == 1+p*(gB-1)
        assert 2*gZ-2 == p*(2*gD-2)+(p*p-1)//2
        assert gU+2*gD == gB+2*gZ
        # Galois action at the cusp on nonzero labels modulo +/-.
        remaining = {min(a, p-a) for a in range(1, p)}
        scale = pow(int(primitive_root(p)), 2, p)
        sizes = []
        while remaining:
            a = min(remaining)
            orbit = set()
            v = a
            while min(v, p-v) not in orbit:
                orbit.add(min(v, p-v))
                v = v*scale % p
            remaining -= orbit
            sizes.append(len(orbit))
        expected = [(p-1)//4]*2 if p % 4 == 1 else [(p-1)//2]
        assert sorted(sizes) == expected
        # Regular + 2*trivial = Ind_Cp(1) + 2*Ind_C2(1).
        for epsilon in (1, -1):
            for a in range(p):
                fixed = sum((epsilon*x+a) % p == x for x in range(p))
                regular = 2*p if (epsilon, a) == (1, 0) else 0
                assert regular+2 == 2*int(epsilon == 1)+2*fixed
        models.append({"p": p, "g_F": gF, "g_H": gH, "g_D": gD,
                       "g_B": gB, "g_U": gU, "g_Z": gZ,
                       "cusp_ramified_residue_degrees": sorted(sizes),
                       "geometric_cusps": (p*p+1)//2,
                       "rational_cusps": 1+sum(x == 1 for x in sizes)})
        assert models[-1]["rational_cusps"] == (3 if p == 5 else 1)
    return models


def f_value_in_quotient(p, xi, u, modulus, ring):
    ans = ring([1])
    for j in range(1, p):
        term = ring([1])-pow(xi, j)*u
        ans = (ans*term.pow_mod(j, modulus)) % modulus
    return ans


def count_Z5(ell, degree):
    """Count via the proved degree-five dihedral fibres over D5=P1."""
    assert isprime(ell) and ell % 5 == 1 and ell > 5
    F = fq_default_ctx(ell, degree, "a")
    R = fq_default_poly_ctx(F)
    X = R([0, 1])
    q = ell**degree
    xi = F(pow(int(primitive_root(ell)), (ell-1)//5, ell))
    elements = [F(i) for i in range(ell)] if degree == 1 else [
        F([a, b]) for a in range(ell) for b in range(ell)]
    assert len(elements) == q
    # Infinity is the transposition cusp: 1+2 ramified rational points.
    NZ, NU = 3, 5
    breakdown = {"split": 0, "transposition": 0, "irreducible": 0,
                 "repeated": 0, "finite_cusp": 0,
                 "split_pass": 0, "irreducible_pass": 0}
    NB_direct = 1  # unique point at infinity on the odd-degree model B5.
    for r in elements:
        FB = -100*r**5+200*r**3-180*r*r+60*r-7
        NB_direct += 1 if FB.is_zero() else 2*int(FB.is_square())
        if r == F.one():
            # The two A3-fixed points, outside the e1!=0 chart.
            if q % 3 == 2:
                NZ += 1
            else:
                omega = (X*X+X+1).roots()[0][0]
                u = -omega
                value = F.one()
                for j in range(1, 5):
                    value *= (1-xi**j*u)**j
                passes = (value**((q-1)//5)).is_one()
                NZ += 5*int(passes)
                NU += 10*int(passes)
            continue
        s = (5*r-5*r*r-1)/(5*(1-r))
        P = R([-s, r, -F.one(), F.one()])
        delta = r*r-4*r**3-4*s-27*s*s+18*r*s
        if s.is_zero():
            # These are non-rational geometric Fermat cusps. At ell=1 mod 5
            # all cusp fibres split; evaluate leading units, not f(1)=0.
            roots = P.roots()
            assert len(roots) == 3 and any(a.is_zero() for a, m in roots)
            breakdown["finite_cusp"] += 1
            NZ += 5
            NU += 10
            continue
        if delta.is_zero():
            breakdown["repeated"] += 1
            NZ += 3
            NU += 5
        elif not delta.is_square():
            breakdown["transposition"] += 1
            NZ += 1
        else:
            roots = P.roots()
            if roots:
                assert len(roots) == 3 and all(m == 1 for a, m in roots)
                breakdown["split"] += 1
                a, b, c = [a for a, m in roots]
                assert not any(x.is_zero() for x in (a, b, c))
                u = -a/c
                value = F.one()
                for j in range(1, 5):
                    value *= (1-xi**j*u)**j
                passes = (value**((q-1)//5)).is_one()
                breakdown["split_pass"] += passes
            else:
                assert P.is_irreducible()
                breakdown["irreducible"] += 1
                a, b, c = X, X.pow_mod(q, P), X.pow_mod(q*q, P)
                u = (-a*c.inverse_mod(P)) % P
                value = f_value_in_quotient(5, xi, u, P, R)
                passes = value.pow_mod((q**3-1)//5, P) == R([1])
                breakdown["irreducible_pass"] += passes
            NZ += 5*int(passes)
            NU += 10*int(passes)
    assert NU+2*(q+1) == NB_direct+2*NZ
    return {"ell": ell, "degree": degree, "q": q, "N_Z": NZ,
            "N_U": NU, "N_B_direct_hyperelliptic": NB_direct,
            "dihedral_point_count_identity_checked": True,
            "finite_fibre_types": breakdown}


def main():
    phase_rows = [phases_exact(p) for p in (5, 7, 11, 13, 19, 59)]
    polynomial_controls = []
    for p in (5, 7, 11, 13, 19):
        rows = symmetric_root_polynomial(Cyclotomic(p))
        polynomial_controls.append({"p": p, "triangular_coefficients": sum(map(len, rows)),
                                    "symmetry_and_all_cusp_vanishing_conditions": True})
    fields = [finite_lift_controls(p, ell, phase) for (p, ell), phase in zip(
        ((5, 31), (7, 43), (11, 67), (13, 79), (19, 229), (59, 709)), phase_rows)]
    geometry = genera_and_cusps()
    counts, orders = [], []
    for ell in (11, 31, 41, 61, 71, 151):
        first, second = count_Z5(ell, 1), count_Z5(ell, 2)
        counts += [first, second]
        order = (first["N_Z"]**2+second["N_Z"])//2-ell
        assert (first["N_Z"]**2+second["N_Z"]) % 2 == 0
        orders.append({"ell": ell, "Jac_Z5_order": order})
    torsion_bound = 0
    for row in orders:
        torsion_bound = gcd(torsion_bound, row["Jac_Z5_order"])
    assert torsion_bound == 25
    assert any(x["finite_fibre_types"]["repeated"] for x in counts)
    assert all(x["finite_fibre_types"]["finite_cusp"] == 2 for x in counts)
    r = sp.symbols("r")
    s = (5*r-5*r*r-1)/(5*(1-r))
    delta = r*r-4*r**3-4*s-27*s*s+18*r*s
    B5 = -100*r**5+200*r**3-180*r*r+60*r-7
    assert sp.cancel(25*(1-r)**2*delta) == B5
    assert sp.discriminant(B5, r) == 2**8*5**9
    model59 = {
        "p": 59, "coefficient_field": "Q(zeta_59)",
        "base": "u^59+v^59=1", "centre_root": "V^59=product((1-zeta^i*u)^i,i=1..58)",
        "b": "sum((-1)^a*zeta^(-a*(a+1)/2)*u^a*product(v-zeta^j,j=1..58-a),a=0..58)",
        "L": "(-1)^(29*59-29*30/2)*product(1-zeta^j,j=1..29)",
        "F_S": "L*b/59", "F_R": "(-1)^29*Phi_59(u)/u^29",
        "phase_data": phase_rows[-1],
        "S_Q": {"u": "v", "v": "u", "V": "zeta^11*F_S/V"},
        "R_Q": {"u": "1/u", "v": "-v/u", "V": "zeta^54*F_R/V"},
        "Q_descent": "sigma(zeta)=zeta^2,sigma(V)=R0(u)^(-29)/D(u)*V^30; sigma(u)=u,sigma(v)=v",
        "D": "product(((u-zeta^j)/(u-1))^((((30*j) mod 59)-30*j)/59),j=1..58)",
        "R0": "(-1)^29*Phi_59(u)/(u-1)^29",
        "H_Q_field": "fixed field of sigma",
        "Z_Q_field": "fixed field of sigma,S_Q,R_Q",
        "g_Z": 16211, "g_B": 551, "g_U": 32451, "g_D": 261,
        "degree_Z_to_D": 59,
        "global_point_set_computed": False,
    }
    model_name = "symmetric_heisenberg_quotient_59.json"
    (ROOT/model_name).write_text(json.dumps(model59, indent=2)+"\n", encoding="utf-8")
    sources = [
        "SYMMETRIC_HEISENBERG_QUOTIENT.md", "verify_symmetric_heisenberg_quotient.py",
        model_name, "ODD_REGULAR_HEISENBERG_LIFT.md",
        "verify_odd_regular_heisenberg_lift.py", "verify_norm_pencil_covers.py",
        "verify_all_case_regular_twists.py", "SYMMETRIC_PRODUCT_CHARACTER_COVER.md",
    ]
    output = {"phase_data": phase_rows, "symmetric_polynomial": polynomial_controls,
              "finite_S3_lift_controls": fields, "quotient_geometry": geometry,
              "Z5_point_counts": counts, "Jac_Z5_orders": orders,
              "Jac_Z5_torsion_gcd_bound": torsion_bound,
              "B5_exact_hyperelliptic_discriminant": str(2**8*5**9),
              "isogeny_field_is_K_not_asserted_Q": True,
              "Mordell_Weil_rank_computed": False,
              "Jac_Z5_torsion_order_proved_equal_25": False,
              "all_rational_points_computed": False,
              "full_FLT_proved": False, "new_continuous_exponent_range": False,
              "source_sha256": {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}}
    path = ROOT/"symmetric_heisenberg_quotient_checks.json"
    path.write_text(json.dumps(output, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    print(json.dumps({"phase_data": phase_rows, "finite_models": sum(x["two_embeddings_function_models"] for x in fields),
                      "point_counts": [(x["q"], x["N_Z"]) for x in counts],
                      "Jac_Z5_orders": orders, "torsion_gcd": torsion_bound}))


if __name__ == "__main__":
    main()
