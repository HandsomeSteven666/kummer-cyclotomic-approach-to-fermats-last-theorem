"""Rebuild both finite base matrices and verify the local and density constants."""

from functools import cache
from itertools import accumulate, combinations, groupby
from math import comb, prod
from fractions import Fraction

from flint import arb, ctx, fmpz, fmpz_poly, nmod_mat


def compositions(n):
    if n == 0:
        yield ()
        return
    for a in range(1, n + 1):
        for remaining in compositions(n - a):
            yield (a, *remaining)


@cache
def stuffle(u, v):
    if not u or not v:
        return (u + v,)
    merged = []
    for first, a, b in ((u[0], u[1:], v), (v[0], u, v[1:]),
                        (u[0] + v[0], u[1:], v[1:])):
        merged.extend((first, *rest) for rest in stuffle(a, b))
    return tuple(merged)


def hoffman_dual(k):
    n = sum(k)
    cuts = set(range(1, n)) - set(accumulate(k))
    points = [0, *sorted(cuts), n]
    return [b - a for a, b in zip(points, points[1:])]


@cache
def moment(k, n):
    if not k:
        return 0
    exponents = hoffman_dual(k)
    sign = (-1)**(n + sum(k) - 1)
    return sign * sum(
        prod(pow(j, -a, 17) for j, a in zip((*terms, n + 1), exponents))
        for terms in combinations(range(1, n + 1), len(exponents) - 1)
    ) % 17


def base_determinant(symmetric=False):
    columns = [v for w in range(5) for v in compositions(w)]
    rows = columns if symmetric else [u for w in range(4) for u in compositions(w)]
    assert sum(map(sum, columns)) == 49 and sum(v.count(1) for v in columns) == 20
    assert sum(map(sum, rows)) == (49 if symmetric else 17)
    row_blocks, column_blocks = (5, 5) if symmetric else (8, 4)
    entries = []
    for i in range(row_blocks):
        for u in rows:
            for j in range(column_blocks):
                for v in columns:
                    entries.append(sum(comb(l, i) * comb(i, i + j - l) *
                                       sum(moment(k, l) for k in stuffle(u, v))
                                       for l in range(max(i, j), i + j + 1)) % 17)
    size = row_blocks * len(rows)
    return int(nmod_mat(size, size, entries, 17).det())


def check_denominator_blocks():
    indices = [u for w in range(5) for u in compositions(w)]
    for u in indices:
        for v in indices:
            for k in stuffle(u, v):
                if not k:
                    continue
                dual = hoffman_dual(k)
                assert k.count(1) <= u.count(1) + v.count(1)
                assert longest_ones(k) <= longest_ones(u) + longest_ones(v)
                for b, exponent in enumerate(dual):
                    assert exponent <= k.count(1) + (b > 0) + (b + 1 < len(dual))
                    assert exponent <= longest_ones(k) + (b > 0) + (b + 1 < len(dual))


@cache
def longest_ones(k):
    return max((sum(1 for _ in group) for value, group in groupby(k)
                if value == 1), default=0)


def check_scaling_totals():
    columns = [k for w in range(5) for k in compositions(w)]
    assert sum(longest_ones(v) for v in columns) == 19
    assert sum(1 in v for v in columns) == 11
    for symmetric in (False, True):
        rows = columns if symmetric else [k for k in columns if sum(k) < 4]
        for m in (29, 47):
            row_count = m if symmetric else 2*m
            cutoff = Fraction(1, 2) if symmetric else Fraction(2, 3)
            for p in range(int(cutoff*m) + 1, row_count + m + 2):
                single = 2*p > row_count + m
                shifted = not symmetric and 8*p > 13*m
                def blocks(index):
                    return longest_ones(index) if single else index.count(1)
                row_sum = sum((blocks(u) + shifted) * (i + m >= p) + i//p +
                              max(0, (i + m)//p - 1)
                              for i in range(row_count) for u in rows)
                col_sum = sum(max(0, blocks(v) - shifted) * (j + row_count >= p) +
                              j//p for j in range(m) for v in columns)
                pos = lambda z: max(z, 0)
                if symmetric:
                    if p <= m:
                        expected = 40*m + 32*(m-p) + 16*(2*m-2*p) + 16*pos(2*m-3*p)
                    else:
                        expected = 38*pos(2*m-p)
                else:
                    expected = (28*pos(3*m-p) - 12*pos(2*m-p) +
                                48*pos(m-p) + 8*pos(3*m-2*p) + 8*pos(3*m-4*p))
                    if single:
                        expected -= min(m, pos(3*m-p))
                    if shifted:
                        expected -= 11*min(m, pos(3*m-p)) - 8*pos(3*m-p)
                assert row_sum + col_sum == expected, (symmetric, m, p)


def area_linear(lo, hi, slope, intercept):
    return (hi-lo) * (intercept + slope*(hi+lo)/2)


def improved_densities():
    half, two_thirds, three_quarters = Fraction(1, 2), Fraction(2, 3), Fraction(3, 4)
    skew_savings = [
        area_linear(two_thirds, three_quarters, 112, -73),
        area_linear(Fraction(3, 2), 2, 0, 1) + area_linear(2, Fraction(3), -1, 3),
        area_linear(Fraction(13, 8), 2, 8, -13) + area_linear(2, Fraction(3), -3, 9),
    ]
    sym_savings = [
        area_linear(half, two_thirds, 112, -38),
        area_linear(two_thirds, Fraction(1), 64, -6),
        area_linear(Fraction(1), 2, -2, 4),
    ]
    assert skew_savings == [Fraction(19, 36), 1, Fraction(33, 16)]
    assert sym_savings == [Fraction(41, 9), Fraction(142, 9), 1]
    skew_gap = Fraction(193, 2) - (Fraction(519, 4) - sum(skew_savings))
    sym_gap = Fraction(209, 2) - (118 - sum(sym_savings))
    assert skew_gap == Fraction(-4271, 144) and sym_gap == Fraction(47, 6)
    skew = 16*(arb(16)/3).log() + 8*(arb(8)/3).log() - arb(4271)/144
    sym = 16*arb(4).log() + arb(47)/6
    for w, a, gap in ((5, arb(2)/3, skew), (7, arb(1)/2, sym)):
        u = 1 - a
        log_density = gap / (16*u + arb(225)/2)
        if w == 5:
            assert gap < 16*u
            mass = gap/16
        else:
            assert gap > 16*u
            mass = u + 15 - (225 - 2*(gap-16*u)).sqrt()
        natural_density = mass/(16-a)
        bounds = (2026, 4218) if w == 5 else (13209, 24907)
        assert natural_density > arb(bounds[0])/100_000
        assert log_density > arb(bounds[1])/100_000
        print(f"Improved indices through {w}, natural:", natural_density)
        print(f"Improved indices through {w}, logarithmic:", log_density)


def main():
    t = fmpz_poly([0, 1])
    factor = t * (1 - t)
    cumulant = t
    for _ in range(6):
        cumulant = factor * cumulant.derivative()
    seventh = cumulant // factor
    assert seventh.coeffs() == [1, -62, 540, -1560, 1800, -720]
    resultant = seventh.resultant(fmpz_poly(list(reversed(seventh.coeffs()))))
    factors = ((3, 1), (7, 5), (43, 2), (223, 3), (20521, 2))
    assert all(fmpz(p).is_prime() for p, _ in factors)
    assert resultant == prod(p**e for p, e in factors) == 435371499700322207780163
    quotients = [(pow(2, p-1, p*p) - 1)//p for p, _ in factors if p > 7]
    assert quotients == [25, 189, 1011]
    print("All weight-seven resultant exceptions above seven fail base two:", quotients)
    assert base_determinant() == 6
    assert base_determinant(symmetric=True) == 2
    check_denominator_blocks()
    check_scaling_totals()
    a = Fraction(3, 4)
    integral_e = 83 * a + sum(c * (b - a)**2 / 2 for c, b in
                              ((28, 3), (-12, 2), (48, 1), (16, Fraction(3, 2))))
    assert integral_e == Fraction(519, 4)
    integral_h = Fraction(15**2 - 8 * 2**2, 2)
    assert integral_h == Fraction(193, 2)
    ctx.prec = 120
    delta = 24 * arb(4).log() - arb(133) / 4
    assert delta / (99 * 16) > arb(13) / 1_000_000
    print("det(K_4) modulo 17 = 6; both prime integrals verified.")
    print("Lower relative density constant:", delta / (99 * 16))
    integral_e_symmetric = 98 + 40 * Fraction(1, 2)
    integral_h_symmetric = Fraction(15**2 - 16, 2)
    assert integral_h_symmetric - integral_e_symmetric == Fraction(-27, 2)
    symmetric_surplus = 16 * arb(4).log() - arb(27) / 2
    # Integral of 16/u**2 - 1/u**3 for 1/16 <= u <= 1.
    def antiderivative(u):
        return -16 / u + 1 / (2 * u**2)
    kernel_integral = antiderivative(Fraction(1)) - antiderivative(Fraction(1, 16))
    assert kernel_integral == Fraction(225, 2)
    log_density = 2 * symmetric_surplus / 225
    natural_density = 1 - (1 - log_density).sqrt()
    assert natural_density > arb(3935) / 100_000
    assert log_density > arb(7716) / 100_000
    print("Symmetric 80-by-80 determinant modulo 17 = 2; denominator blocks verified.")
    print("Three-index lower relative natural density:", natural_density)
    print("Three-index lower relative logarithmic density:", log_density)
    improved_densities()


if __name__ == "__main__":
    main()
