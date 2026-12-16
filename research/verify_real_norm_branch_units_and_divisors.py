"""Verify the branch-unit formulas, the conjugate divisor, and five fixed exponents."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import combinations
from math import comb, factorial, gcd, prod
from pathlib import Path
from tempfile import TemporaryDirectory
import json

from flint import nmod_mat, nmod_poly
from sympy import bernoulli, euler, factorint, isprime, primerange, primitive_root

from verify_high_irregularity_spectrum import full_spectrum
from verify_kummer_point_count_descent import build_engine, read_unit, trial_prime
from verify_restricted_cup_16843 import projected_unit
from verify_real_norm_conjugate_sieve import spectrum


@dataclass(frozen=True)
class Case:
    p: int
    ell: int
    prime_witness: int
    xi: int
    generator: int
    outer: int
    even: tuple
    odd: tuple
    units: tuple


DOUBLING = ((1, -1), (2, 1))
WEIGHT_ONE = ((1, -2), (2, 1))
CASES = (
    Case(130811, 4277781323, 2, 3550199824, 6, 127,
         ((1, -44), (2, 47), (4, -3)), ((1, 6), (2, -47), (4, 22)),
         ((52324, 636504909, 1108838002), (88910, 757437008, 1596953307))),
    Case(599479, 359399650081, 14, 326160746568, 6, 341,
         ((1, 32), (2, -32), (4, -1), (8, 1)),
         ((1, 2), (2, -1), (4, -16), (8, 8)),
         ((359568, 160295252167, 100814465929),
          (471754, 192322973246, 297732849244))),
    Case(2010401, 1983755478872567, 5, 805890424464041, 3, 718,
         DOUBLING, WEIGHT_ONE, ((1234960, 88614952851446, 1169066720912148),)),
    Case(355011619, 126033264180477541, 2, 28709856784385915, 7, 10811,
         DOUBLING, WEIGHT_ONE,
         ((280274852, 61351560160878590, 77356712976286221),)),
    Case(358350581, 128415167929434623, 5, 89751640187938330, 3, 12535,
         ((1, -1598), (2, 1424), (3, -513), (4, -496),
          (6, 1024), (8, 670), (12, -511)),
         ((1, 35276), (2, -11824), (3, 4472), (4, -417), (6, -2236), (8, -1245)),
         ((20268884, 90269748553404291, 25015128153320155),
          (232032460, 83534136199547622, 47581339705400937),
          (238135062, 46476608436955664, 28624364380300539))),
)


def branch_checks():
    """Specialize at an actual tame local factor of exact valuation p."""
    congruences = 0
    symbols = 0
    nonzero = 0
    omitted_weight = 0
    triangular = 0
    adjacent_sums = 0
    for p in primerange(5, 74):
        half = (p - 1) // 2
        e = next(e for e in range(2, 2000, 2) if isprime(e * p + 1))
        ell = e * p + 1
        xi = pow(int(primitive_root(ell)), e, ell)
        log = {pow(xi, j, ell): j for j in range(p)}
        even_weights = range(2, p - 2, 2)
        coefficient = bernoulli_matrix(p)
        euler_coefficient = {
            (k, w): (half * factorial(w) * pow(factorial(k)*factorial(w-k), -1, p)
                     * int(euler(w-k))) % p
            for k in even_weights for w in even_weights if w >= k
        }
        for k in range(4, p-2, 2):
            assert coefficient[k, k] == pow(12, -1, p)
            assert coefficient[k, k-2] == -pow(k*(k-1), -1, p) % p
        precision = ell**p
        modulus = ell * precision
        root = pow(xi, precision, modulus)
        assert root % ell == xi and pow(root, p, modulus) == 1
        t = [(2 - pow(root, i, modulus) - pow(root, -i, modulus)) % modulus
             for i in range(p)]
        x = [0] + [pow(value, -1, modulus) for value in t[1:]]
        for m in range(1, half + 1):
            a = (precision - pow(root, m, modulus)) % modulus
            assert (pow(a, p, modulus) + 1) % precision == 0
            assert (pow(a, p, modulus) + 1) % modulus != 0
            n = [((a + 1)**2 * value - a) % modulus for value in x]
            assert n[m] % precision == 0 and n[m] != 0
            labels = range(2, half + 1)
            units = {s: t[m] * (x[s*m % p] - x[m]) % modulus for s in labels}
            for j in labels:
                # The square removes precisely the real sign in the integral basis.
                rebuilt = prod(pow(u, -2 * (min(j, s) - 1), modulus)
                               for s, u in units.items()) % modulus
                assert rebuilt == t[j*m % p] * x[m] % modulus
                exponent_sum = -sum(min(j, s) - 1 for s in labels)
                assert 2 * exponent_sum == (j - 1) * (j + 1 - p)
                ratio = n[j*m % p] * pow(n[2*m % p], -1, modulus) % modulus
                reference = units[j] * pow(units[2], -1, modulus) % modulus
                assert (ratio - reference) % precision == 0
                if j != 2:
                    assert (ratio - reference) % modulus != 0
                congruences += 1
            local_symbols = {s: pow(n[s*m % p] * pow(n[2*m % p], -1, ell), e, ell)
                             for s in labels}
            phase_readings = [log[pow(n[j]//precision if j == m else n[j], e, ell)]
                              for j in range(1, half+1)]
            fourier = {w: sum(pow(j, -w, p)*value for j, value in enumerate(phase_readings, 1))
                           * pow(half, -1, p) % p for w in even_weights}
            # On a p-unit side set A+B=1. Adjust the marked unit so the full
            # norm, after removing ell^p, has residue one, as at a local Fermat point.
            def side_values(leading):
                ratio = (leading*precision - pow(root, m, modulus)) % modulus
                scale = pow(ratio+1, -1, modulus)
                ab = ratio * scale**2 % modulus
                norm = [(1-ab*t[j]) % modulus for j in range(1, half+1)]
                assert norm[m-1] % precision == 0
                norm[m-1] //= precision
                assert norm[m-1] % ell != 0
                return [v % ell for v in norm]

            preliminary = side_values(1)
            normalized = side_values(pow(prod(preliminary), -1, ell))
            assert prod(normalized) % ell == 1
            side_logs = [log[pow(v, e, ell)] for v in normalized]
            side_spectrum = {w: sum(pow(j, -w, p)*value for j, value in enumerate(side_logs, 1))
                                * pow(half, -1, p) % p for w in even_weights}
            for k in range(2, p - 2, 2):
                weights = [pow(j, -k, p) for j in range(1, half + 1)]
                d = {s: (-2 * pow(m, -k, p) *
                         sum((min(j, s) - 1) * weights[j-1] for j in labels)) % p
                     for s in labels}
                value = prod(pow(t[j], pow(j, -k, p), ell)
                             for j in range(1, half + 1)) % ell
                symbol = pow(value, e, ell)
                side_prediction = sum(pow(m, w-k, p)*euler_coefficient[k, w]*side_spectrum[w]
                                      for w in even_weights if w >= k) % p
                assert side_prediction == log[symbol]
                adjacent_sums += 1
                reconstructed = prod(pow(local_symbols[s], d[s], ell) for s in labels) % ell
                if k == 2:
                    assert sum(d.values()) % p == half * pow(m, -2, p) % p
                    omitted_weight += reconstructed != symbol
                else:
                    assert sum(d.values()) % p == 0 and reconstructed == symbol
                    symbols += 1
                    nonzero += symbol != 1
                    # Include the marked center's actual normalized residue in this DFT.
                    # The left side was computed independently as a cyclotomic product.
                    predicted = sum(pow(m, w-k, p)*coefficient[k, w]*fourier[w]
                                    for w in even_weights if w >= k-2) % p
                    assert predicted == log[symbol]
                    triangular += 1
    assert nonzero and omitted_weight
    print(f"{congruences} branch congruences, {symbols} projected symbol identities "
          f"({nonzero} nontrivial), {omitted_weight} weight-two discrepancies.")
    print(f"{triangular} Bernoulli triangular identities against local cyclotomic products.")
    print(f"{adjacent_sums} Euler triangular identities at normalized local Fermat points.")


def bernoulli_matrix(p):
    entries = {}
    for k in range(4, p-2, 2):
        for w in range(2, p-2, 2):
            n = w + 2 - k
            if n >= 0:
                bn = bernoulli(n)
                denominator = int(bn.q) * factorial(n) * factorial(k)
                entries[k, w] = (n-1)*int(bn.p)*factorial(w)*pow(denominator, -1, p) % p
    return entries


def principal_minors():
    count = 0
    for p in primerange(7, 38):
        weights = list(range(4, p-2, 2))
        entries = bernoulli_matrix(p)
        for mask in range(1, 1 << len(weights)):
            subset = [k for i, k in enumerate(weights) if mask & (1 << i)]
            expected = 1
            run = 0
            for i, k in enumerate(subset):
                run += 1
                if i+1 == len(subset) or subset[i+1] != k+2:
                    expected = 2*expected*pow(factorial(2*run+2), -1, p) % p
                    run = 0
            matrix = nmod_mat([[entries.get((k, w), 0) for w in subset] for k in subset], p)
            assert int(matrix.det()) == expected != 0
            count += 1
    print(f"{count} principal minors, including every subset for p=37.")


def splitting_example():
    p, ell, xi, w = 37, 149, 16, 32
    entries = bernoulli_matrix(p)
    regular = [k for k in range(4, p-2, 2) if k != w]
    inverse = pow(entries[w, w], -1, p)
    graph = {(y, *(entries.get((k, w), 0) * pow(m, w-k, p) * inverse * y % p
                   for k in regular))
             for y in range(p) for m in range(1, (p+1)//2)}
    assert len(graph) == 649
    # Old regular rows k=4 and 6 force the pure readings at 34 and 32 to vanish.
    assert {v for v in graph if v[0] == 0 and v[1+regular.index(34)] == 0} == {
        (0,) * (len(regular)+1)}
    log = {pow(xi, j, ell): j for j in range(p)}
    observed = {k: log[pow(projected_unit(p, ell, xi, k), 4, ell)]
                for k in range(4, p-2, 2)}
    assert (observed[w], *(observed[k] for k in regular)) not in graph
    assert (observed[30], observed[32], observed[34]) == (35, 26, 3)
    centers = [m for m in range(1, (p+1)//2)
               if entries[34, w] * pow(m, -2, p) * inverse * observed[w] % p == observed[34]]
    assert centers == [4] and entries[30, w]*4**2*inverse*observed[w] % p == 5
    print("p=37: union size 649, intersection size 1, and 149 fails all branches.")


def joint_rows(p):
    """Closed mixed odd/even rows, using two independently inverted series."""
    half = (p-1)//2
    fact = [1]
    for j in range(1, p):
        fact.append(fact[-1]*j % p)
    reciprocal = [pow(n, -1, p) for n in fact]
    bern = nmod_poly(reciprocal[1:], p).inverse_series_trunc(p-2)
    sinh = nmod_poly([x if j % 2 else 0 for j, x in enumerate(reciprocal)], p)
    cosh = nmod_poly([x if j % 2 == 0 else 0 for j, x in enumerate(reciprocal)], p)
    tanh = sinh*cosh.inverse_series_trunc(p-1)
    weights = list(range(4, p-2, 2))
    central, side = {}, {}
    for h in weights:
        for w in weights:
            scale = fact[w]*reciprocal[h-1] % p
            degree = w+2-h
            coefficient = int(bern[degree]) if degree >= 0 else 0
            correction = reciprocal[p-h] if w == p-3 else 0
            central[h,w] = scale*(coefficient-correction) % p
            side[h,w] = -half*scale*int(tanh[degree-1]) % p if degree >= 1 else 0
    return weights, central, side


def check_joint_formulas():
    entries = 0
    for p in primerange(7, 74):
        weights, central, side = joint_rows(p)
        bern = bernoulli_matrix(p)
        odd = nmod_mat([[comb(p-h, p-1-j) if j >= h else 0 for j in weights]
                        for h in weights], p)
        first = nmod_mat([[bern.get((j, w), 0) for w in weights] for j in weights], p)
        second = nmod_mat([[(p-1)//2*comb(w,j)*int(euler(w-j)) % p if w >= j else 0
                            for w in weights] for j in weights], p)
        for matrix, formula in ((odd*first, central), (odd*second, side)):
            assert matrix == nmod_mat([[formula[h,w] for w in weights] for h in weights], p)
            entries += len(weights)**2
    print(f"{entries} mixed odd/even matrix coefficients, including every upper endpoint.")


def check_sparse_support():
    cases = 0
    for p in (59, 193, 631):
        weights, central, side = joint_rows(p)
        allowed = [w for w in weights if w >= 12]
        spectra = [(w,) for w in allowed]
        if p <= 193:
            spectra.extend(combinations(allowed, 2))
        else:
            # Include reflected weights, the very top index, and both sizes of gap.
            spectra.extend((w, p-1-w, p-3) for w in (12, 28, 120, 126, 300))
            spectra.extend((w, p+1-w, p-3) for w in (12, 28, 120, 126, 300))
            spectra.extend(((502, 506, 508), (506, 508, 628), (12, 506, 628)))
        for mask in spectra:
            bound = 8*(4**len(mask)-1)+2
            lower = [w for w in mask if w < bound]
            tested = [h for h in weights if p+1-h not in mask]
            for rows in (central, side):
                def rank(columns):
                    return nmod_mat([[rows[h,w] for w in columns] for h in tested], p).rank() if columns else 0
                assert rank(mask)-rank(lower) == len(mask)-len(lower)
                if len(mask) == 1:
                    assert rank(mask) == 1
                cases += 1
    print(f"{cases} kernel checks for sparse spectra, including reflected and terminal indices.")


def published_spectra():
    table = json.loads(Path(__file__).with_name("second_case_depth_sparse_checks.json").read_text())
    data = defaultdict(set)
    for p, w, _ in table["residues_mod_p_squared"]:
        data[p].add(w)
    assert len(data) == 16194 and max(data) < 500000
    opposite_c = {p for p, js in data.items() if p-3 in js or any(p-1-w in js for w in js)}
    opposite_s = {p for p, js in data.items() if any(p+1-w in js for w in js)}
    assert opposite_c == {16843} and data[16843] == {16840} and not opposite_s
    for p in primerange(5, 10000):
        assert set(spectrum(p)) == data.get(p, set())
    assert sum(p < 10000 for p in data) == 497
    print("All 16194 recorded spectra satisfy the joint splitting criterion; "
          "every spectrum below 10000 was independently recomputed.")


def rational_splitting_test():
    identities = tests = central_hits = side_hits = 0
    for p in (5, 7, 11, 13, 37):
        weights = list(range(2, p-2, 2))
        ordinary = 0
        for ell in primerange(p+1, 40000):
            if (ell-1) % p:
                continue
            e = (ell-1)//p
            if e % p and ordinary >= 12:
                continue
            ordinary += e % p != 0
            xi = next(y for a in range(2, ell) if (y := pow(a, e, ell)) != 1)
            t = [(2-pow(xi, j, ell)-pow(xi, -j, ell)) % ell for j in range(1, (p+1)//2)]
            unit_symbols = {k: pow(prod(pow(v, pow(j, -k, p), ell)
                                        for j, v in enumerate(t, 1)), e, ell) for k in weights}
            for m in range(1, p):
                right = pow(xi, e*(m*pow(2,-1,p) % p), ell)
                for k in weights:
                    right = right*pow(unit_symbols[k], -pow(m,k,p), ell) % ell
                assert right == pow(p*(1-pow(xi,m,ell)), e, ell)
                identities += 1
            if e % p:
                continue
            x = nmod_poly([0,1], ell)
            phi = nmod_poly([1]*p, ell)
            central = pow(p*(1-x), e, phi) == 1
            side = pow(1-x, e, phi) == 1
            assert central == all(y == 1 for y in unit_symbols.values())
            assert side == (central and pow(p, e, ell) == 1)
            central_hits += central
            side_hits += side
            tests += 1
    assert 0 < side_hits < central_hits < tests
    print(f"{identities} root-of-unity identities and {tests} rational polynomial tests "
          f"({central_hits} central, {side_hits} side split primes).")


def prescribed_integer_support():
    p, height = 5, 3
    marks = ((1151, "c", 1), (13451, "a", 2), (15901, "b", 3))
    places = []

    def root(target, ell, digits, start=None):
        if start is None:
            start = next(x for x in range(1,ell) if pow(x,p,ell) == target % ell)
        value = start % ell
        power = ell**2 if ell == p else ell
        assert (value**p-target) % power == 0
        while power < ell**digits:
            divisor = power//p if ell == p else power
            derivative = value**(p-1) if ell == p else p*value**(p-1)
            correction = ((target-value**p)//power) * pow(derivative,-1,ell) % ell
            value += divisor*correction
            power *= ell
        assert pow(value,p,power) == target % power
        return value

    def lift_parameters(ell, digits, a, b, c):
        modulus = ell**digits
        sa = root(b+c, ell, digits)
        sb = root(a+c, ell, digits)
        t = -p**(height-1) if ell == p else root(p*(a+b),ell,digits)*pow(p,-1,modulus)
        assert (p**(p-1)*t**p-a-b) % modulus == 0
        places.append((modulus, sa, sb, t % modulus, (a,b,c)))

    for ell, side, multiplicity in marks:
        x = nmod_poly([0,1],ell)
        phi = nmod_poly([1]*p,ell)
        assert pow(p*(1-x),(ell-1)//p,phi) == 1
        assert (pow(1-x,(ell-1)//p,phi) == 1) == (side != "c")
        xi = pow(int(primitive_root(ell)),(ell-1)//p,ell)
        omitted = ell**multiplicity
        digits = p*multiplicity + 2
        other = root(-1-omitted**p,ell,digits,-xi)
        lifted_xi = root(1,ell,digits,xi)
        assert (other+lifted_xi) % ell**(p*multiplicity) == 0
        assert (other+lifted_xi) % ell**(p*multiplicity+1) != 0
        if side == "c":
            coordinates = (other,1,omitted)
        elif side == "a":
            coordinates = (omitted,other,1)
        else:
            coordinates = (other,omitted,1)
        lift_parameters(ell,digits,*coordinates)
    lift_parameters(p, 22, 1, -1-p**(p*height-1), p**height)

    def combine(conditions):
        value, modulus = 0, 1
        for residue, factor in conditions:
            if factor > 1:
                step = (residue-value)*pow(modulus,-1,factor) % factor
                value += modulus*step
                modulus *= factor
        return value, modulus

    def local_column(index):
        return [(row[index],row[0]) for row in places]

    sa, period = combine([*local_column(1),(1,4)])
    sa -= period
    sb, period = combine([*local_column(2),(3,4),(1,abs(sa))])
    sb -= period
    difference = abs(sa**p-sb**p)
    for ell in (2, p, *(ell for ell, _, _ in marks)):
        while difference % ell == 0:
            difference //= ell
    t, step = combine([*local_column(3),(0,2),(0,abs(sa*sb)),(1,difference)])
    t += step
    w = p**(p-1)*t**p
    a, b, c = (w+sb**p-sa**p)//2, (w+sa**p-sb**p)//2, (sa**p+sb**p-w)//2
    assert a+c == sb**p and b+c == sa**p and p*(a+b) == (p*t)**p
    assert min(a,b)>0 and -c>max(a,b) and a**p+b**p+c**p>0
    assert gcd(a,b) == gcd(a,c) == gcd(b,c) == 1
    for modulus, _, _, _, local in places:
        assert all((actual-reference) % modulus == 0 for actual,reference in zip((a,b,c),local))
        assert sum(pow(value,p,modulus) for value in (a,b,c)) % modulus == 0
    for ell, side, multiplicity in marks:
        omitted = {"a":a, "b":b, "c":c}[side]
        assert omitted % ell**multiplicity == 0 and omitted % ell**(multiplicity+1) != 0
    assert c % p**height == 0 and c % p**(height+1) != 0
    print("One pairwise coprime integer example realizes all three prescribed split primes, "
          "multiplicities 1, 2, 3, and the three exact linear powers.")


def torus_divisor(z, b, ell):
    variable = nmod_poly([0, 1], ell)
    yb = variable**b
    # F_infinity(Y^b) = -Y^b / (Y^b-1)^2; constants do not enter the divisor.
    numerator = yb if z is None else (z + yb) * (z * yb + 1)
    denominator = (yb - 1)**2
    divisor = Counter()
    for polynomial, sign in ((numerator, 1), (denominator, -1)):
        for irreducible, exponent in polynomial.factor()[1]:
            if irreducible != variable:
                divisor[tuple(map(int, irreducible.coeffs()))] += sign * exponent
    return divisor


def conjugate_divisors():
    # The last two rows test merging tags related by the residue characteristic.
    cases = ((7, 29, (1, 3), (-1, 1)), (11, 23, (1, 2, 4), (1, -2, 1)),
             (13, 53, (1, 2, 3, 6), (2, -2, 1, -1)),
             (7, 2, (1, 2, 3), (-2, 1, 1)), (7, 2, (1, 2), (-2, 1)))
    for p, ell, labels, coefficients in cases:
        points = {}
        for a in range(1, p):
            if a in points:
                continue
            # Projective points are constant on the Frobenius and conjugation orbits.
            z = (0, None, ell - 1, 1, 2 % ell)[len(points) % 5]
            i = a
            while i not in points:
                points[i] = points[-i % p] = z
                i = i * ell % p
        grouped = Counter()
        left = Counter()
        for b, coefficient in zip(labels, coefficients):
            d, factor = b, 1
            while d % ell == 0:
                d //= ell
                factor *= ell
            grouped[d] += factor * coefficient
            for a in range(1, p):
                for place, v in torus_divisor(points[a*b % p], b, ell).items():
                    left[place] += coefficient * v
        right = Counter()
        for d, coefficient in grouped.items():
            for z in points.values():
                for place, v in torus_divisor(z, d, ell).items():
                    right[place] += coefficient * v
        assert left == right
        assert any(v % p for v in left.values()) == any(v % p for v in grouped.values())
    print(f"{len(cases)} factorizations of conjugate products over finite fields.")


def certificate(case):
    p, ell = case.p, case.ell
    assert trial_prime(p) and (ell - 1) % p == 0
    e = (ell - 1) // p
    assert e % p
    factors = factorint(e)
    assert all(trial_prime(r) for r in factors) and prod(r**a for r, a in factors.items()) == e
    witness = case.prime_witness
    assert pow(witness, ell - 1, ell) == 1
    assert all(pow(witness, (ell - 1)//r, ell) != 1 for r in {*factors, p})
    assert 1 < case.xi < ell and pow(case.xi, p, ell) == 1
    weights = [k for k, _, _ in case.units]
    assert sum(pow(2, k, p) == 1 for k in weights) == 1
    assert weights == sorted(set(weights))
    for relation, odd in ((case.even, False), (case.odd, True)):
        tags = [b for b, _ in relation]
        assert len(set(tags)) == len(tags) and all(1 <= b < p for b in tags)
        assert all(c % p for _, c in relation)
        targets = [1, *(p-k for k in weights)] if odd else weights
        assert all(sum(c * pow(b, w, p) for b, c in relation) % p == 0 for w in targets)
        total = sum(tags)
        cost = sum(b * abs(c) for b, c in relation)
        if odd:
            m = p - 2*len(tags)
            assert 108*(ell-1)*total*cost < m**3 and 12*(ell-1)*cost < ell*m
        else:
            m = p - 1 - 2*len(tags)
            assert 324*(ell-1)*total*cost < m**3 and 24*(ell-1)*cost < ell*m
            assert sum(c for _, c in relation) == 0
            assert all((ell-1) % b == 0 or any(v != b and v % b == 0 for v in tags)
                       for b in tags if isprime(b))
    for k, value, symbol in case.units:
        assert k % 2 == 0 and 2 <= k <= p-3
        assert 1 < symbol < ell and pow(value, e, ell) == symbol and pow(symbol, p, ell) == 1


def recompute(case, binary, workers):
    p, ell, generator = case.p, case.ell, case.generator
    weights, controls = full_spectrum(p, generator, case.outer, workers)
    assert weights == [k for k, _, _ in case.units]
    for k, bernoulli in ((2, pow(6, -1, p)), (4, -pow(30, -1, p))):
        expected = (pow(generator, k, p) - 1) * bernoulli * pow(k*pow(generator, k-1, p), -1, p)
        assert dict(controls)[k] == expected % p
    width = ((p-1).bit_length() + 1)//2
    for k, expected, _ in case.units:
        assert read_unit(binary, p, ell, case.xi, k, generator, width) == expected
        assert read_unit(binary, p, ell, case.xi, k, pow(generator, -1, p), 16) == expected
    print(f"{p}: full spectrum {weights} and both orders of each product verified.", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--cxx", default="g++")
    args = parser.parse_args()
    branch_checks()
    principal_minors()
    splitting_example()
    check_joint_formulas()
    check_sparse_support()
    published_spectra()
    rational_splitting_test()
    prescribed_integer_support()
    conjugate_divisors()
    for row in CASES:
        certificate(row)
    print("Five exact prime, weight-relation, degree and unit-symbol certificates.", flush=True)
    if args.full:
        with TemporaryDirectory() as temp:
            engine = build_engine(temp, args.cxx)
            for row in CASES:
                recompute(row, engine, args.workers)
