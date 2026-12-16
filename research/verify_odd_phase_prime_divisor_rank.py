"""Exact cyclotomic and Laurent computations for the odd conjugate-ratio root.

A pair (i,j) means the quotient of the roots for i and j. The value j=None
means a single root. All p-1 nonzero k are columns, including both orientations.
"""

from argparse import ArgumentParser
from collections import Counter
from math import factorial, gcd

from flint import fmpq, fmpq_poly, fmpz_mod_poly_ctx, nmod_mat, nmod_poly
from sympy import isprime, primitive_root


def residue(value, p):
    return int(value.p) * pow(int(value.q), -1, p) % p


def cyclotomic_data(p):
    x, one = fmpq_poly([0, 1]), fmpq_poly([1])
    phi = fmpq_poly([1] * p)
    delta, multiplier = {}, {}
    for k in range(1, p):
        power = x**k
        gcd, inv, _ = (one-power).xgcd(phi)
        assert gcd == one
        delta[k] = (one+power)*inv % phi
        multiplier[k, False] = -power*inv % phi
        gcd, inv, _ = (one+power).xgcd(phi)
        assert gcd == one
        multiplier[k, True] = power*inv % phi
    return phi, delta, multiplier


def root_coefficients(p, degree):
    # (1-p^2 T^2) r'(T) = 2r(T).
    coefficients = [fmpq(1), fmpq(2)]
    for n in range(2, degree+1):
        coefficients.append((2*coefficients[-1] + p*p*(n-2)*coefficients[-2])/n)
    return coefficients


def exact_rows(p, i, j, data, *, extra=(), plus=False, degree=None, reduce_at=None):
    phi, delta, multiplier = data
    degree = (p-3)//2 if degree is None else degree
    scalars = root_coefficients(p, degree)
    one = fmpq_poly([1])
    factors = []
    labels = (i,) + ((-j,) if j else ()) + extra
    for label in labels:
        d = delta[label % p]
        power = one
        factor = []
        for c in scalars:
            factor.append(c*power)
            power = power*d % phi
        factors.append(factor)
    root = factors[0]
    for other in factors[1:]:
        root = [sum((root[v] * other[n-v] for v in range(n+1)),
                    fmpq_poly()) % phi for n in range(degree+1)]
    rows = [[] for _ in range(degree)]
    for k in range(1, p):
        H = [one] + [multiplier[k, plus]*a % phi for a in root[1:]]
        log = [fmpq_poly()]
        for n in range(1, degree+1):
            value = H[n]
            for t in range(1, n):
                value -= fmpq(t, n)*log[t]*H[n-t]
            value %= phi
            log.append(value)
            # Tr(1)=p-1 and Tr(zeta^b)=-1 for 1<=b<=p-2.
            trace = p*value[0] - sum(value.coeffs())
            if reduce_at is None and not plus and n >= (p-1)//2:
                trace *= p
            if reduce_at is None:
                assert (factorial(n)*trace).q == 1
                rows[n-1].append(residue(trace, p))
            else:
                rows[n-1].append(residue(n*trace, reduce_at))
    return rows


def laurent_rows(p, i, j=None, *, extra=(), plus=False, degree=None):
    degree = (p-3)//2 if degree is None else degree
    assert 1 <= degree <= (p-2 if plus else (p-3)//2)
    fact = [factorial(n) % p for n in range(2*degree+1)]
    # With the + sign f has no pole, so only nonpositive powers in delta^n
    # enter the CT. The expansion of W*delta is only needed to W^degree.
    regular_degree = degree//2 if plus else degree
    bern = {n: residue(fmpq.bernoulli(n), p) for n in range(0, 2*regular_degree+1, 2)}
    # For t=p-1 the separate Bernoulli number has a p denominator. The entire
    # product (2^t-1)*B_t is p-integral; reduce it only after multiplying.
    deriv_bern = {t: residue((2**t-1 if plus else 1) * fmpq.bernoulli(t), p)
                  for t in range(2, 2*degree+1, 2)}
    # Powers in x=W^2. regular(x)=W*(delta_i(W)-delta_j(W)).
    def regular_at(k, a):
        return -2 * bern[2*a] * pow(k, 2*a-1, p) * pow(fact[2*a], -1, p)

    labels = (i,) + ((-j,) if j else ()) + extra
    regular = nmod_poly([sum(regular_at(label, a) for label in labels) % p
                         for a in range(regular_degree+1)], p)
    cutoff = nmod_poly([0]*(regular_degree+1) + [1], p)
    power = nmod_poly([1], p)
    rows = []
    leading = []
    for n in range(1, degree+1):
        power = power*regular % cutoff
        prefactor = (p-1) * pow(2, n, p) * pow(fact[n], -1, p) % p
        # [W^-n] f^(n)(W) is the logarithmic pole; the rest has no poles.
        terms = {-n: 0 if plus else prefactor * int(power[n]) * (-1)**(n-1) * fact[n-1] % p}
        for s in range(n % 2, n+1, 2):
            # log(1+exp(z)) = log(1-exp(2z)) - log(1-exp(z)).
            terms[s] = (prefactor * int(power[(n-s)//2]) * deriv_bern[n+s]
                        * pow((n+s)*fact[s], -1, p)) % p
        # The z/2 term of log((exp(z)-1)/z) at n=1 multiplies odd delta,
        # so gives no constant term. All terms above have parity n in k.
        expected = (prefactor * pow(int(regular[0]), n, p) * deriv_bern[2*n]
                    * pow(2*n*fact[n], -1, p)) % p
        assert terms[n] == expected
        leading.append(expected)
        # Multiply the Laurent row by k^n for evaluation as a polynomial.
        coeffs = [0]*(2*n+1)
        for exponent, coeff in terms.items():
            coeffs[n+exponent] = coeff
        row = nmod_poly(coeffs, p)
        rows.append([int(row(k)) * pow(k, -n, p) % p for k in range(1, p)])
    return rows, leading


def rank_with_constant(p, rows):
    return nmod_mat([[1]*(p-1), *rows], p).rank()


def higher_pole_rows(p, i, j=None):
    """For g<=n<=p-2, compute [Y^n] of p times the negative-phase trace modulo p."""
    g = (p-1)//2
    b = [residue(fmpq.bernoulli(2*a)/factorial(2*a), p) for a in range(g)]
    regular = nmod_poly([(-2*c*(pow(i, 2*a-1, p)-(pow(j, 2*a-1, p) if j else 0))) % p
                         for a,c in enumerate(b)], p)
    cut = nmod_poly([0]*g+[1], p)
    power = pow(regular, g, cut)
    rows, absent = [], []
    for n in range(g, p-1):
        # p/W^(p-1) is -1 and summation over all p-1 conjugates gives -1.
        scale = int(power[n-g]) * (-1)**(n-1) * pow(2, n, p) * pow(n, -1, p) % p
        if not scale:
            absent.append(n)
        rows.append([scale*pow(k, -n, p) % p for k in range(1, p)])
        power = power*regular % cut
    return rows, absent


def small_irregular_negative_pivots(limit=300):
    # For a single root the lowest-power pivot is a nonzero elementary factor
    # times [x^n](sum B_(2a) x^a/(2a)!)^n. Test all admissible primes at once.
    b = [fmpq.bernoulli(2*a)/factorial(2*a) for a in range(limit+1)]
    for n in range(1, limit+1):
        m, small = abs(int(fmpq.bernoulli(2*n).p)), factorial(2*n+1)
        while (common := gcd(m, small)) > 1:
            m //= common
        if m == 1:
            continue
        ring = fmpz_mod_poly_ctx(m)
        series = ring([residue(x, m) for x in b[:n+1]])
        pivot = pow(series, n, ring([0]*(n+1) + [1]))[n]
        assert gcd(int(pivot), m) == 1, n
    print("Single-root negative pivots verified through Bernoulli weight", 2*limit)


def all_pairs_421():
    p, n = 421, 120
    b = [residue(fmpq.bernoulli(2*a)/factorial(2*a), p) for a in range(n+1)]
    cut = nmod_poly([0]*(n+1)+[1], p)
    exceptional = []
    for j in range(2, p):
        reg = nmod_poly([-2*c*(1-pow(j, 2*a-1, p)) % p for a, c in enumerate(b)], p)
        if not pow(reg, n, cut)[n]:
            exceptional.append(j)
    assert exceptional == [52, 209, 251, 280]
    for j in exceptional:
        rows, _ = laurent_rows(p, 1, j)
        assert rank_with_constant(p, rows) == 210
    print("All 419 oriented ratios at 421 have rank 210, including the four vanishing negative pivots.")


def split_prime_matrix(p, labels, plus):
    """Reduce the exact (n*a_n) matrix at a split prime q>p, independently of Laurent expansions."""
    q = 2*p+1
    while not isprime(q):
        q += 2*p
    xi = pow(int(primitive_root(q)), (q-1)//p, q)
    roots = [pow(xi, a, q) for a in range(p)]
    delta = [0] + [(1+u)*pow(1-u, -1, q) % q for u in roots[1:]]
    degree = p-2
    one = nmod_poly([1], q)
    circle = []
    for a in range(1, p):
        num, den = one, one
        for label in labels:
            d = p*delta[(a*label) % p]
            num = num*nmod_poly([1, d], q)
            den = den*nmod_poly([1, -d], q)
        base = (num*den.inverse_series_trunc(degree+1)).truncate(degree+1)
        r = base.pow_trunc(pow(p, -1, q), degree+1)
        assert r.pow_trunc(p, degree+1) == base
        circle.append((r, r.derivative()))
    columns = []
    sign = 1 if plus else -1
    for k in range(1, p):
        total = nmod_poly([], q)
        for a, (r, der) in enumerate(circle, start=1):
            factor = sign*roots[(a*k) % p]
            inverse = (one + factor*r).inverse_series_trunc(degree)
            total += ((factor*der)*inverse).truncate(degree)
        columns.append([1] + [int(total[n]) for n in range(degree)])
    return q, nmod_mat(columns, q).transpose()


def auxiliary_checks():
    for p, labels, plus in ((11, (1,), False), (13, (1, 2, -3), True)):
        q, matrix = split_prime_matrix(p, labels, plus)
        data = cyclotomic_data(p)
        # At small p compare every entry with the rational ring, reducing at q.
        rows = exact_rows(p, 1, None, data, extra=labels[1:], plus=plus,
                          degree=p-2, reduce_at=q)
        assert matrix == nmod_mat([[1]*(p-1), *rows], q)
    for p, labels, plus in ((347, (1, 7, -8), True), (421, (1, 12, -13), True),
                            (347, (1,), False), (421, (1, -2), False)):
        q, matrix = split_prime_matrix(p, labels, plus)
        rank = matrix.rank()
        assert q == {347: 2083, 421: 4211}[p] and rank == p-1
        print(f"Full rational jet rank {rank}: p={p}, auxiliary {q}, "
              f"labels {labels}, plus={plus}.", flush=True)


def main():
    entries = high_entries = 0
    for p in (5, 7, 11, 13, 17, 19, 23, 29):
        data = cyclotomic_data(p)
        # Delta_{-j}=-delta_j. Include the opposite label in the pair tests.
        for j in [None, *range(2, p)]:
            local, leading = laurent_rows(p, 1, j)
            high, _ = higher_pole_rows(p, 1, j)
            assert local+high == exact_rows(p, 1, j, data, degree=p-2), (p, j)
            assert rank_with_constant(p, local) >= 1 + sum(bool(a) for a in leading)
            assert max(Counter(local[0]).values()) <= 2
            if j is None:
                plus_row = exact_rows(p, 1, None, data, plus=True, degree=1)[0]
                assert len(set(plus_row)) == p-1
            entries += len(local)*(p-1)
            high_entries += len(high)*(p-1)
    print("Exact negative-phase ordinary and p-scaled coefficients matched:", entries, high_entries)
    p = 421
    for j in (None, 2, 12, 420):
        rows, leading = laurent_rows(p, 1, j)
        failed = [2*n for n, v in enumerate(leading, start=1) if not v]
        assert failed == [240]
        rank = rank_with_constant(p, rows)
        bound = 1 + sum(bool(a) for a in leading)
        assert rank >= bound
        print(f"p=421, i=1, j={j}: rank with constant {rank}; leading-term bound {bound}.")
    all_pairs_421()
    for (p, j), expected in [((347, None), 344), ((421, None), 420), ((421, 2), 418),
                             ((421, 12), 420), ((421, 420), 420)]:
        low, _ = laurent_rows(p, 1, j)
        high, absent = higher_pole_rows(p, 1, j)
        rank = rank_with_constant(p, low+high)
        assert rank == expected
        print(f"p={p}, negative j={j}, full degree: rank {rank}, "
              f"absent upper rows {absent}.")
    small_irregular_negative_pivots()
    triple_entries = extended_entries = 0
    for p in (5, 7, 11, 13, 17, 19, 23, 29):
        data = cyclotomic_data(p)
        for j in range(1, p-1):
            extra = (j, -1-j)
            rows, leading = laurent_rows(p, 1, extra=extra, plus=True, degree=p-2)
            assert rows == exact_rows(p, 1, None, data, extra=extra, plus=True, degree=p-2), (p, j)
            assert rank_with_constant(p, rows) >= 1 + sum(bool(x) for x in leading)
            if (1 + pow(j, -1, p) + pow(-1-j, -1, p)) % p:
                assert len(set(rows[0])) == p-1
            triple_entries += ((p-3)//2)*(p-1)
            extended_entries += len(rows)*(p-1)
    print("Positive-phase triple exact trace entries, half/full window:", triple_entries, extended_entries)
    expected_ranks = {347: (172, 344), 421: (209, 419)}
    for p, j in ((347, 7), (421, 12)):
        rows, leading = laurent_rows(p, 1, extra=(j, -1-j), plus=True, degree=p-2)
        g = (p-1)//2
        fermat_quotient = (pow(2, p-1, p*p)-1)//p
        expected_bound = (1 + 2*sum(bool(residue(fmpq.bernoulli(2*r), p)) and pow(4, r, p) != 1
                                    for r in range(1, g)) + bool(fermat_quotient % p))
        assert 1 + sum(bool(v) for v in leading) == expected_bound
        for degree, expected_rank in zip(((p-3)//2, p-2), expected_ranks[p]):
            rank = rank_with_constant(p, rows[:degree])
            bound = 1 + sum(bool(x) for x in leading[:degree])
            assert rank == expected_rank and rank >= bound
            missing = [2*n for n,v in enumerate(leading[:degree], start=1) if not v]
            print(f"p={p}, positive triple (1,{j},{-1-j}), degree {degree}: "
                  f"rank {rank}, leading bound {bound}, zeros {missing}.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--auxiliary", action="store_true",
                        help="compute full-window rank witnesses at split auxiliary primes")
    if parser.parse_args().auxiliary:
        auxiliary_checks()
    else:
        main()
