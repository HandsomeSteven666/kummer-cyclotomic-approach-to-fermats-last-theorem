"""Canonical third Soulé unit, explicit descent fields and cubic detectors.

Primitivity for all primes is a stated proved literature input, not inferred
from these finite controls. No complete FLT theorem is imported.
"""

from hashlib import sha256
from itertools import product
from math import gcd, isqrt
from pathlib import Path
import json

from flint import fmpq, fmpq_poly, fq_default_ctx, nmod_poly
import sympy as sp
from sympy import primerange, primitive_root

from verify_norm_pencil_covers import Cyclotomic
from verify_all_case_regular_twists import eta_action, power, product_powers
from verify_second_case_involution_descent import bernoulli_indices


ROOT = Path(__file__).resolve().parent


def unit_vectors(p):
    h, g = (p-1)//2, int(primitive_root(p))
    q = pow(g, -2, p)
    weights = [2*a*a for a in range(2, h+1)]
    difference = [a-q*b for a, b in zip(eta_action(p, g, weights), weights)]
    assert all(x % (2*p) == 0 for x in difference)
    e = [x//p for x in difference]
    # Full integer iteration is useful for small controls, but O(p^2) vector
    # operations on growing integers are unnecessary in the large example.
    # For every p the proved telescoping identity is:
    # sum(q^(n-1-i)*A^i*d) = (A^n-q^n)*weights/p, A^n=I.
    full_iteration = p <= 200
    if full_iteration:
        accumulated, qpower = [0]*len(weights), 1
        for _ in range(p-1):
            accumulated = [x+qpower*y for x, y in zip(eta_action(p, g, accumulated), e)]
            qpower *= q
        assert all(x+(qpower-1)//p*y == 0 for x, y in zip(accumulated, weights))
    assert pow(g, p-1, p) == pow(q, p-1, p) == 1
    d = gcd(3, p-1)
    return {"p": p, "g": g, "q": q, "eta_indices": list(range(2, h+1)),
            "U_integer_exponents": weights, "E_integer_exponents": e,
            "exact_descent_order": p-1, "Q_degree_p_field_signature": [1, h],
            "full_integer_period_iteration": p-1 if full_iteration else None,
            "period_proof_for_all_parameters": "integer telescoping with A^(p-1)=I",
            "Galois_closure_degree": p*(p-1)//d,
            "regular_absolute_field_discriminant_exponent": p+2,
            "irregular_absolute_field_discriminant_exponent": p-1-d,
            "absolute_discriminant_sign": (-1)**h,
            "regular_Galois_closure_discriminant_exponent": (p*p+2*p-3-d)//d,
            "irregular_Galois_closure_discriminant_exponent": p*(p-1-d)//d,
            "allowed_detector_residue_degrees": [1, 3] if d == 3 else [1],
            "rational_detector_density": f"{d}/{p}"}


def exact_unit_control(p):
    F, data = Cyclotomic(p), unit_vectors(p)
    U = product_powers(F, [(F.etas[a], 2*a*a) for a in range(1, (p+1)//2)])
    Cp = product_powers(F, [(F.one-F.powers[j], j*j) for j in range(1, p)])
    s = (p-1)*(2*p-1)//6
    sign = (-1)**sum((p-a)**2 for a in range(1, (p+1)//2))
    R0 = sign*F.mul(power(F, F.one-F.x, s), product_powers(
        F, [(F.etas[a], p-2*a) for a in range(1, (p+1)//2)]))
    assert Cp == F.mul(power(F, R0, p), U)
    E = product_powers(F, [(F.etas[a], e) for a, e in zip(data["eta_indices"], data["E_integer_exponents"])])
    def sigma(value):
        return sum((c*F.powers[data["g"]*j % p] for j, c in enumerate(value)), F.zero) % F.phi
    assert sigma(U) == F.mul(power(F, E, p), power(F, U, data["q"]))
    assert F.conjugate(U) == U
    return F, U, E, sigma, {"p": p, "C_p_equals_R0_p_U_exact": True,
                           "U_real_exact": True, "integer_unit_sigma_identity": True}


class KummerRing:
    def __init__(self, F, U):
        self.F, self.U, self.p = F, U, F.p
        self.zero = tuple(F.zero for _ in range(self.p))
        self.one = (F.one,)+self.zero[1:]
        self.z = (F.zero, F.one)+self.zero[2:]

    def add(self, a, b):
        return tuple(x+y for x, y in zip(a, b))

    def mul(self, a, b):
        F, p = self.F, self.p
        out = [F.zero]*p
        for i, x in enumerate(a):
            if not x:
                continue
            for j, y in enumerate(b):
                if not y:
                    continue
                value = F.mul(x, y)
                if i+j >= p:
                    value = F.mul(value, self.U)
                out[(i+j) % p] += value
        return tuple(out)

    def pow(self, a, n):
        out = self.one
        while n:
            if n & 1:
                out = self.mul(out, a)
            a = self.mul(a, a)
            n >>= 1
        return out


def exact_period_field(p):
    F, U, E, sigma, unit_check = exact_unit_control(p)
    R, data = KummerRing(F, U), unit_vectors(p)
    q = data["q"]
    sigma_z = tuple(F.mul(E, c) for c in R.pow(R.z, q))
    sigma_z_powers = [R.one]
    for _ in range(1, p):
        sigma_z_powers.append(R.mul(sigma_z_powers[-1], sigma_z))
    def semilinear(a):
        out = R.zero
        for i, c in enumerate(a):
            if c:
                value = sigma(c)
                out = R.add(out, tuple(F.mul(value, x) for x in sigma_z_powers[i]))
        return out
    trace, current = R.zero, R.z
    half = None
    for i in range(p-1):
        if i == (p-1)//2:
            half = current
        trace = R.add(trace, current)
        current = semilinear(current)
    assert half == R.z and current == R.z and semilinear(trace) == trace
    assert trace[0] == F.zero and any(trace[1:])
    # Trace over the Kummer degree-p extension is p times the constant coefficient.
    powersums, current = [], R.one
    for _ in range(1, p+1):
        current = R.mul(current, trace)
        powersums.append(p*current[0])
    coefficients = [F.one]
    for m in range(1, p+1):
        value = -sum((F.mul(coefficients[m-i], powersums[i-1])
                      for i in range(1, m+1)), F.zero)/m
        assert all(value[j] == 0 for j in range(1, p-1))
        assert value[0].q == 1
        coefficients.append(value)
    x = sp.Symbol("x")
    integer_coefficients = [int(c[0]) for c in coefficients]
    polynomial = sp.Poly.from_list(integer_coefficients, x)
    witness = None
    for ell in primerange(2, 5000):
        if ell == p:
            continue
        if sp.Poly(polynomial, modulus=ell).is_irreducible:
            witness = int(ell)
            break
    assert witness is not None
    assert pow(witness, 3, p) == 1
    assert polynomial.count_roots(-sp.oo, sp.oo) == 1
    independent_field_disc = None
    if p == 5:
        _, independent_field_disc = sp.polys.numberfields.round_two(polynomial)
        assert independent_field_disc == p**(p+2)
    return {"p": p, "minimal_polynomial_coefficients_descending": integer_coefficients,
            "rational_period_proved_invariant_exactly": True,
            "conjugation_fixes_unit_root_exactly": True,
            "period_nonconstant_Kummer_exponents": [i for i, c in enumerate(trace) if c],
            "irreducible_mod_prime": witness,
            "actual_real_root_count": 1,
            "field_discriminant_from_general_local_proof": (-1)**((p-1)//2)*p**(p+2),
            "independent_maximal_order_field_discriminant_if_p_5": int(independent_field_disc) if independent_field_disc else None,
            "polynomial_discriminant_factorization": {str(q): int(e) for q, e in sp.factorint(
                abs(int(sp.discriminant(polynomial.as_expr(), x)))).items()},
            "unit_control": unit_check}


def norm_tower_controls(p, level):
    order = p**level
    base_order = order//p
    phi = fmpq_poly([int(i % base_order == 0) for i in range((p-1)*base_order+1)])
    x = fmpq_poly([0, 1])
    one = fmpq_poly([1])
    tests = 0
    for a in range(1, base_order):
        if a % p == 0:
            continue
        value = one
        for b in range(p):
            value = (value*(one-pow(x, a+b*base_order) % phi)) % phi
        assert value == (one-pow(x, a*p) % phi) % phi
        for b in range(p):
            assert (a+b*base_order)**2-a*a == base_order*(2*a*b+b*b*base_order)
        tests += 1
    return {"p": p, "tower_level": level, "actual_cyclotomic_degree": phi.degree(),
            "exact_norm_identities": tests, "integer_twist_weight_compatibility": True}


def finite_symbol(p, ell, residue_degree):
    assert all(p % d for d in range(2, isqrt(p)+1))
    assert all(ell % d for d in range(2, isqrt(ell)+1))
    assert ell != p and pow(ell, residue_degree, p) == 1
    assert all(pow(ell, f, p) != 1 for f in range(1, residue_degree))
    F = fq_default_ctx(ell, residue_degree, "a")
    modulus = nmod_poly([int(c) for c in F.modulus()], ell)
    X = nmod_poly([0, 1], ell)
    assert (X.pow_mod(ell**residue_degree, modulus)-X) % modulus == 0
    for divisor in sp.factorint(residue_degree):
        assert (X.pow_mod(ell**(residue_degree//divisor), modulus)-X).gcd(modulus).degree() == 0
    q = ell**residue_degree
    e = (q-1)//p
    if residue_degree == 1:
        xi = F(pow(int(primitive_root(ell)), (ell-1)//p, ell))
        seed = None
    else:
        for seed in range(100):
            xi = (F.gen()+seed)**e
            if xi != 1:
                break
        else:
            # Complete finite fallback, not a conjectural bound on generator search.
            for coefficients in product(range(ell), repeat=residue_degree):
                element = F(list(coefficients))
                if element == 0:
                    continue
                xi = element**e
                if xi != 1:
                    seed = list(coefficients)
                    break
            else:
                raise AssertionError("finite-field power map would be trivial")
    assert xi**p == 1 and xi != 1
    value, z = F.one(), xi
    for j in range(1, p):
        value *= (1-z)**(j*j)
        z *= xi
    symbol = value**e
    z = F.one()
    for digit in range(p):
        if z == symbol:
            break
        z *= xi
    else:
        raise AssertionError("symbol not in mu_p")
    allowed = pow(ell, 3, p) == 1
    if not allowed:
        assert digit == 0
    return {"p": p, "ell": ell, "residue_degree": residue_degree,
            "field_modulus_coefficients": [int(c) for c in F.modulus()],
            "mu_p_seed_shift": seed, "xi_coefficients": [int(c) for c in xi.to_list()],
            "C_p_residue_coefficients": [int(c) for c in value.to_list()],
            "symbol_coefficients": [int(c) for c in symbol.to_list()],
            "symbol_digit": digit, "allowed_by_cubic_character": allowed}


def cubic_source_sieve(p, ell):
    bern = sp.bernoulli(p-3)
    bern_mod = int(bern.p)*pow(int(bern.q), -1, p) % p
    assert bern_mod != 0
    data = finite_symbol(p, ell, 3)
    assert data["symbol_digit"]
    F = fq_default_ctx(ell, 3, "a")
    xi, e = F(data["xi_coefficients"]), (ell**3-1)//p
    digits, current = {}, F.one()
    for j in range(p):
        digits[tuple(current.to_list())] = j
        current *= xi
    values = {}
    for a in range(1, ell):
        v1, v2, z = F.one(), F.one(), xi
        for j in range(1, p):
            factor = 1-z*a
            v1 *= factor**j
            v2 *= factor**(j*j)
            z *= xi
        values[a] = (v1, v2)
    inverse_delta = pow(data["symbol_digit"], -1, p)
    passing, total, histogram = [], 0, {}
    for u in range(1, ell):
        v = pow((1-pow(u, p, ell)) % ell, pow(p, -1, ell-1), ell)
        if v == 0:
            continue
        total += 1
        assert values[u][0]**e == values[v][0]**e == 1
        a = digits[tuple((values[u][1]**e).to_list())]*inverse_delta % p
        b = digits[tuple((values[v][1]**e).to_list())]*inverse_delta % p
        key = f"{a},{b}"
        histogram[key] = histogram.get(key, 0)+1
        if (a, b) == (0, 0):
            passing.append([u, v])
    assert total == ell-2
    if (p, ell) == (7, 11):
        assert passing == [[7, 7]]
    else:
        assert not passing
    return {"p": p, "ell": ell, "B_top_mod_p": bern_mod, "unit_detector": data["symbol_digit"],
            "noncuspidal_F_ell_source_points": total,
            "Heisenberg_classes_automatically_split_in_cubic_field": True,
            "untwisted_third_layer_passing_source_points": passing,
            "twist_parameter_pair_histogram": histogram,
            "integer_XYZ_support_entry_if_B_top_regular": not passing,
            "global_FLT_proved_by_this_sieve": False}


def simple_quintic_control():
    x = sp.Symbol("x")
    f = x**5+5*x**3+5*x+1
    shifted = sp.Poly(sp.expand(f.subs(x, x-1)), x)
    coefficients = shifted.all_coeffs()
    assert all(int(c) % 5 == 0 for c in coefficients[1:])
    assert int(coefficients[-1]) % 25 != 0
    assert sp.discriminant(f, x) == 5**7
    assert sp.expand(5*(x**4+3*x*x+1)-sp.diff(f, x)) == 0
    return {"polynomial": "x^5+5*x^3+5*x+1", "shifted_Eisenstein_at_5": True,
            "polynomial_and_field_discriminant": 5**7, "signature": [1, 2],
            "relation": "r^5=eta_2, eta_2^2+eta_2-1=0, x=r-r^(-1)",
            "unique_real_root_by_positive_derivative": True}


def main():
    vectors = [unit_vectors(int(p)) for p in primerange(5, 200)]
    unit_checks = [exact_unit_control(p)[4] for p in (5, 7, 11, 13, 19)]
    periods = [exact_period_field(p) for p in (5, 7)]
    towers = [norm_tower_controls(p, n) for p, n in ((5, 2), (5, 3), (7, 2))]
    symbols = [finite_symbol(p, ell, f) for p, ell, f in
               ((7, 11, 3), (13, 3, 3), (19, 7, 3),
                (7, 13, 2), (13, 5, 4),
                (16843, 56951, 3), (16843, 370547, 1))]
    assert symbols[-2]["symbol_digit"] == 3981
    assert symbols[-1]["symbol_digit"] == 5124
    general_symbols = []
    for p in (7, 13, 19):
        for ell in (2, 3, 5, 7, 11):
            if ell == p:
                continue
            f = next(f for f in range(1, p) if pow(ell, f, p) == 1)
            general_symbols.append(finite_symbol(p, ell, f))
    sieves = [cubic_source_sieve(p, ell) for p, ell in ((7, 11), (13, 3), (19, 7), (37, 47), (67, 29))]
    assert bernoulli_indices(16843) == [16840]
    quintic = simple_quintic_control()
    model_name = "canonical_third_unit_models.json"
    (ROOT/model_name).write_text(json.dumps({
        "U_3_p": "product(eta_a^(2*a^2), a=1..(p-1)/2)",
        "global_primitive_unit_class_for_all_p_at_least_5": True,
        "primitivity_foundation": "Kurihara Proposition 4.2 and Remark 4.3, with the explicit corestriction definition.",
        "root_relation": "C_p=R0^p*U_3_p; R0=(-1)^sum((p-a)^2)*(1-zeta)^s*product(eta_a^(p-2*a))",
        "Q_degree_p_field": "Q(zeta_p, U_3_p^(1/p))^(sigma); sigma(zeta)=zeta^g, sigma(root)=E*root^(g^(-2) mod p)",
        "period_polynomials": periods, "simple_quintic": quintic,
        "uniform_discriminant_and_detector_data": vectors,
        "large_irregular_example": unit_vectors(16843),
        "actual_cubic_integer_entry_sieves": sieves,
    }, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    sources = ["CANONICAL_THIRD_UNIT_AND_CUBIC_FROBENIUS.md", "verify_canonical_third_unit.py",
               model_name, "THIRD_COVER_SYMMETRY_AND_QUADRATIC_ROOT.md",
               "EXPLICIT_THIRD_NILPOTENT_COVER_AND_TWISTS.md", "verify_norm_pencil_covers.py",
               "verify_all_case_regular_twists.py", "verify_second_case_involution_descent.py"]
    report = {"integer_unit_descent_vectors": vectors, "exact_unit_controls": unit_checks,
              "actual_period_fields": periods, "actual_cyclotomic_norm_towers": towers,
              "actual_frobenius_symbols": symbols, "explicit_quintic_field": quintic,
              "general_residue_degree_vanishing_controls": general_symbols,
              "actual_cubic_integer_entry_sieves": sieves,
              "literature_input_primitive_c3_not_proved_by_computation": True,
              "canonical_basis_for_every_p_at_least_5": True,
              "auxiliary_detector_search_terminates_by_Chebotarev": True,
              "detector_implies_Fermat_support_entry_automatically": False,
              "new_continuous_exponent_range": False, "full_FLT_proved": False,
              "source_sha256": {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}}
    (ROOT/"canonical_third_unit_checks.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    print(json.dumps({"unit_descent_parameters": len(vectors), "exact_unit_fields": len(unit_checks),
                      "period_degrees": [x["p"] for x in periods],
                      "exact_tower_norms": sum(x["exact_norm_identities"] for x in towers),
                      "finite_symbol_models": len(symbols), "cubic_16843_digit": symbols[-2]["symbol_digit"],
                      "general_residue_degree_models": len(general_symbols),
                      "actual_source_sieves": len(sieves),
                      "split_16843_digit": symbols[-1]["symbol_digit"],
                      "full_FLT_proved": False}, ensure_ascii=False))


if __name__ == "__main__":
    main()
