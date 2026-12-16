"""Certificates for p=16843 and the split-prime descent at p=2124679."""

from argparse import ArgumentParser
from hashlib import sha256
from math import isqrt

from flint import nmod_mat, nmod_poly

from verify_fifth_layer_functions import irregular_indices


class SingularHeckeLinearization(ValueError):
    """The selected operator does not isolate the normalized residual eigenline."""


def verify_prime_inputs(p):
    assert p > 3 and all(p % d for d in range(2, isqrt(p) + 1))
    spectrum = irregular_indices(p)
    assert spectrum == [16840]
    modulus = p**3
    sums = [sum(a * pow(a, (exponent % (p - 1)) * p**2, modulus)
                for a in range(1, p)) % modulus for exponent in (-3, 3)]
    assert sums == [4094165718368, 3732907319114]
    assert all(value % p == 0 for value in sums)
    b1 = [value // p for value in sums]
    assert b1[0] % p == 0 and b1[0] % (p * p) != 0 and b1[1] % p != 0
    print(f"p={p} irregular indices={spectrum}; generalized B_1 mod p^2={b1}", flush=True)


def projected_unit(p, q, zeta, weight):
    assert weight % 2 == 0
    exponent = (-weight) % (p - 1)
    value, zi = 1, zeta
    for i in range(1, p):
        value = value * pow(1 - zi, pow(i, exponent, p), q) % q
        zi = zi * zeta % q

    half_value, zi = 1, zeta
    zeta_inverse = pow(zeta, -1, q)
    zi_inverse = zeta_inverse
    for i in range(1, (p + 1) // 2):
        half_value = half_value * pow(2 - zi - zi_inverse, pow(i, exponent, p), q) % q
        zi = zi * zeta % q
        zi_inverse = zi_inverse * zeta_inverse % q
    assert value == half_value
    return value


def verify_higher_spectrum():
    p, q, d = 2124679, 50992297, 24
    for prime in (p, q):
        assert all(prime % d for d in range(2, isqrt(prime) + 1))
    assert q == d * p + 1 and 2 * d < p - 2
    spectrum = irregular_indices(p)
    assert spectrum == [701898, 2124676]
    zeta = pow(2, d, q)
    assert zeta != 1 and pow(zeta, p, q) == 1
    fermat_quotient = (pow(2, p - 1, p * p) - 1) // p
    assert fermat_quotient == 1913833
    print(f"p={p} irregular indices={spectrum}, q={q}, zeta={zeta}, "
          f"d={d}, q_p(2)={fermat_quotient}", flush=True)
    for weight, expected, expected_symbol in (
        (701898, 39714815, 17848876),
        (2124676, 6772762, 32509487),
    ):
        value = projected_unit(p, q, zeta, weight)
        symbol = pow(value, d, q)
        assert (value, symbol) == (expected, expected_symbol)
        print(f"weight={weight}, unit={value}, symbol={symbol}", flush=True)


def divisor_series(exponent, length, modulus):
    coeffs = [0] * length
    for d in range(1, length):
        term = pow(d, exponent, modulus)
        for n in range(d, length, d):
            coeffs[n] += term
    return [term % modulus for term in coeffs]


def modular_series(weight, length, modulus):
    assert weight >= 12 and weight % 2 == 0
    e4 = nmod_poly(divisor_series(3, length, modulus), modulus) * 240 + 1
    e6 = nmod_poly(divisor_series(5, length, modulus), modulus) * (-504) + 1
    e4_cube = e4.pow_trunc(3, length)
    delta = (e4_cube - e6.pow_trunc(2, length)) * pow(1728, -1, modulus)
    ratio = (delta * e4_cube.inverse_series_trunc(length)).truncate(length)
    if weight % 4 == 0:
        base = e4.pow_trunc(weight // 4, length)
    else:
        base = (e6 * e4.pow_trunc((weight - 6) // 4, length)).truncate(length)
    return base, ratio


def delta_product(length, modulus):
    # Euler's pentagonal identity gives the product without dividing by an index.
    euler = [0] * length
    euler[0] = 1
    n = 1
    while n * (3 * n - 1) // 2 < length:
        for index in (n * (3 * n - 1) // 2, n * (3 * n + 1) // 2):
            if index < length:
                euler[index] = (-1)**n
        n += 1
    q = nmod_poly([0, 1], modulus)
    return (q * nmod_poly(euler, modulus).pow_trunc(24, length)).truncate(length)


def lift_eisenstein_line(p, hecke_prime, weight=None):
    if weight is None:
        weight = {16843: 16840, 691: 12, 37: 32}[p]
    rank = weight // 12 - int(weight % 12 == 2)
    modulus = p * p
    length = hecke_prime * rank + 1
    base, ratio = modular_series(weight, length, modulus)
    eigenvalue = (1 + pow(hecke_prime, weight - 1, modulus)) % modulus
    factor = (eigenvalue - 1) % modulus
    eisenstein = divisor_series(weight - 1, rank + 1, p)[1:]
    basis = nmod_mat(rank, rank, p)
    operator = nmod_mat(rank, rank, modulus)
    for j in range(rank):
        base = (base * ratio).truncate(length)
        for i in range(j, rank):
            basis[i, j] = int(base[i + 1]) % p
        for n in range(1, rank + 1):
            coefficient = int(base[n * hecke_prime]) - eigenvalue * int(base[n])
            if n % hecke_prime == 0:
                coefficient += factor * int(base[n // hecke_prime])
            operator[n - 1, j] = coefficient
    initial = basis.solve(nmod_mat(rank, 1, eisenstein, p))
    v0 = [int(initial[i, 0]) for i in range(rank)]
    assert v0[0] == 1
    remainder = operator * nmod_mat(rank, 1, v0, modulus)
    assert all(int(remainder[i, 0]) % p == 0 for i in range(rank))

    linearization = nmod_mat(rank, rank, p)
    for i in range(rank):
        for j in range(rank - 1):
            linearization[i, j] = int(operator[i, j + 1]) % p
        linearization[i, rank - 1] = -eisenstein[i]
    determinant = int(linearization.det())
    if not determinant:
        raise SingularHeckeLinearization(f"p={p}, weight={weight}, T_{hecke_prime}")
    rhs = nmod_mat(rank, 1, [-(int(remainder[i, 0]) // p) for i in range(rank)], p)
    correction = linearization.solve(rhs)
    v1 = [0] + [int(correction[i, 0]) for i in range(rank - 1)]
    eigencorrection = int(correction[rank - 1, 0])
    lifted = [a + p * b for a, b in zip(v0, v1)]
    assert lifted[0] == 1

    lifted_eigenvalue = (eigenvalue + p * eigencorrection) % modulus
    print(f"p={p} weight={weight} rank={rank} T_{hecke_prime} "
          f"linearization determinant={determinant}, eigenvalue mod p^2={lifted_eigenvalue}",
          flush=True)
    length = max(p + 1, length)
    base, ratio = modular_series(weight, length, modulus)
    # Evaluate the supported polynomial in X(q) modulo q^(p+1).
    polynomial = nmod_poly([0] + lifted, modulus)
    cutoff = nmod_poly([0] * length + [1], modulus)
    q_series = (base * polynomial.compose_mod(ratio, cutoff)).truncate(length)
    assert int(q_series[0]) == 0 and int(q_series[1]) == 1
    eisenstein_full = divisor_series(weight - 1, length, p)
    assert all(int(q_series[n]) % p == eisenstein_full[n] for n in range(1, length))
    for n in range(1, rank + 1):
        lhs = int(q_series[hecke_prime * n])
        if n % hecke_prime == 0:
            lhs += factor * int(q_series[n // hecke_prime])
        assert (lhs - lifted_eigenvalue * int(q_series[n])) % modulus == 0

    e4 = nmod_poly(divisor_series(3, length, modulus), modulus) * 240 + 1
    ratio_product = (delta_product(length, modulus) *
                     e4.pow_trunc(3, length).inverse_series_trunc(length)).truncate(length)
    assert ratio_product == ratio
    horner = nmod_poly([], modulus)
    for coefficient in reversed(lifted):
        horner = (horner * ratio_product).truncate(length) + coefficient
    assert (base * horner * ratio_product).truncate(length) == q_series
    a_p = int(q_series[p])
    assert a_p % p == 1
    previous = {(16843, 16840): 199976940, (691, 12): 374523, (37, 32): 667}
    if hecke_prime == 2 and (p, weight) in previous:
        assert a_p == previous[p, weight]
    print(f"a_p={a_p}, (a_p-1)/p mod p={(a_p - 1) // p}", flush=True)
    return a_p


def paired_indices(p, r):
    e = p - 1
    return [(i, (r - i) % e) for i in range(1, e, 2) if i < (r - i) % e]


def even_powers(a, p):
    values = [1]
    a2 = a * a % p
    for _ in range((p - 1) // 2):
        values.append(values[-1] * a2 % p)
    return values


def cup_relations(p, r):
    e = p - 1
    pairs = paired_indices(p, r)
    two = even_powers(2, p)
    # McCallum–Sharifi (21), with the antisymmetry x_j = -x_i built in.
    indices = [
        (
            (p - i) // 2, ((p - r + i) % e) // 2,
            (p - j) // 2, ((p - r + j) % e) // 2,
        )
        for i, j in pairs
    ]
    prepared = [(a, b, c, d, 1 - two[b], 1 - two[d]) for a, b, c, d in indices]
    rows = range(4, p, 2)
    matrix = nmod_mat(len(rows), len(pairs), p)
    for i, a in enumerate(rows):
        aa, ab = even_powers(a, p), even_powers(a - 1, p)
        for j, (ai, bi, aj, bj, ti, tj) in enumerate(prepared):
            first = (1 + aa[ai] - two[ai]) * ti * (1 - ab[bi])
            second = (1 + aa[aj] - two[aj]) * tj * (1 - ab[bj])
            matrix[i, j] = (first - second) % p
    return matrix, pairs


def normalized_candidate(p, r):
    cols = len(paired_indices(p, r))
    matrix, pairs = cup_relations(p, r)
    kernel, nullity = matrix.nullspace()
    print(f"p={p} r={r} rows={matrix.nrows()} cols={cols} nullity={nullity}", flush=True)
    assert nullity == 1
    x1 = int(kernel[0, 0])
    assert pairs[0][0] == 1 and x1
    result = {}
    for j, (i, other) in enumerate(pairs):
        value = int(kernel[j, 0]) * pow(x1, -1, p) % p
        result[i], result[other] = value, -value % p
    vector = [result[i] for i, _ in pairs]
    zero = matrix * nmod_mat(cols, 1, vector, p)
    assert all(int(zero[i, 0]) == 0 for i in range(matrix.nrows()))
    for a in (4, 6, p - 3, p - 1):
        total = 0
        for i, value in result.items():
            j = (r - i) % (p - 1)
            coefficient = ((1 + pow(a, p - i, p) - pow(2, p - i, p)) *
                           (1 - pow(2, p - j, p)) * (1 - pow(a - 1, p - j, p)))
            total += value * coefficient
        assert total % p == 0
    digest = sha256(b"".join(value.to_bytes(2, "little") for value in vector)).hexdigest()
    if p == 16843:
        assert [result[i] for i in (1, 3, 5)] == [1, 0, 15204]
        assert digest == "6a21843f4239d69fca3456b7ff63f5f69547732196a3d6a77174cdacf75bc0bd"
    if p == 491:
        assert result[199] == 206
    print(f"normalized coordinates 1,3,5: {[result.get(i, 0) for i in (1, 3, 5)]}", flush=True)
    print(f"normalized vector (uint16 LE) sha256={digest}", flush=True)
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("hecke", "pairing", "higher-spectrum"))
    parser.add_argument("--prime", type=int, default=16843)
    parser.add_argument("--hecke-prime", type=int, default=2)
    args = parser.parse_args()
    if args.mode == "higher-spectrum":
        verify_higher_spectrum()
    else:
        if args.prime == 16843:
            verify_prime_inputs(args.prime)
        if args.mode == "hecke":
            lift_eisenstein_line(args.prime, args.hecke_prime)
        else:
            r = {37: 32, 491: 336, 16843: 16840}[args.prime]
            normalized_candidate(args.prime, r)
