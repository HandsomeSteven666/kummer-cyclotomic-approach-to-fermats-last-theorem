"""Check the oriented reciprocity formula and its five zero-phase identities."""

from math import gcd

from sympy import Poly, factorint, symbols


x = symbols("x")


def wild_index(u, v, p):
    if (u - v) % p == 0:
        return 1
    return -2 * v * pow(u - v, -1, p) % p


def fermat_quotient(ell, p):
    return (pow(ell, p - 1, p * p) - 1) // p


def tame_character(u, v, ell, p):
    assert gcd(u, v) == 1 and u != v
    value = 0
    for q, weight in factorint(abs((u**p - v**p) // (u - v))).items():
        if q == p:
            continue
        assert ell != q and q % p == 1
        base = u * pow(v, -1, q) % q
        power = pow(ell, (q - 1) // p, q)
        value += weight * next(k for k in range(p) if pow(base, k, q) == power)
    return value % p


def residue_trace(u, v, ell, p):
    def residue_power(base, exponent, modulus):
        result = Poly(1, x, modulus=ell)
        while exponent:
            if exponent % 2:
                result = (result * base) % modulus
            base = (base * base) % modulus
            exponent //= 2
        return result

    cyclotomic = Poly(sum(x**j for j in range(p)), x, modulus=ell)
    answer = 0
    for modulus, _ in cyclotomic.factor_list()[1]:
        z = Poly(x, x, modulus=ell)
        numerator = Poly(u, x, modulus=ell) - z * v
        denominator = Poly(u, x, modulus=ell) - z.invert(modulus) * v
        ratio = (numerator * denominator.invert(modulus)) % modulus
        value = residue_power(ratio, (ell**modulus.degree() - 1) // p, modulus)
        answer += next(k for k in range(p) if residue_power(z, k, modulus) == value)
    return answer % p


def test_reciprocity():
    count = 0
    for p in (5, 7, 11):
        for u, v in ((2, 1), (-2, 3), (1 - p, 1), (2, -1), (1, p), (p, 1)):
            phi = (u**p - v**p) // (u - v)
            for ell in (2, 3, 5, 7, 11, 13, 19, 31):
                if ell == p or phi % ell == 0:
                    continue
                left = 2 * tame_character(u, v, ell, p)
                right = residue_trace(u, v, ell, p)
                right -= wild_index(u, v, p) * fermat_quotient(ell, p)
                assert (left - right) % p == 0, (p, u, v, ell, left, right)
                count += 1
    return count


def test_zero_phase():
    count = 0
    for p, ell, r in ((5, 7, 2), (7, 13, 3), (11, 7, 2), (5, 13, 3), (7, 19, 7)):
        a = (1, r, -r - 1)
        assert (r * r + r + 1) % ell == 0
        quotient = fermat_quotient(ell, p)
        differences = []
        for i in range(3):
            j, k = (i + 1) % 3, (i + 2) % 3
            u, v = -a[i] ** 2, a[j] * a[k]
            value = 2 * tame_character(u, v, ell, p)
            assert (value + (wild_index(u, v, p) - 1) * quotient) % p == 0
            u, v = a[j], a[k]
            value = 2 * tame_character(u, v, ell, p)
            differences.append((value + wild_index(u, v, p) * quotient) % p)
        assert len(set(differences)) == 1
        count += 1
    return count


def test_ordinary_difference():
    count = 0
    for p, ell in ((5, 7), (5, 13), (7, 13), (11, 7), (11, 13)):
        a = (1, 2, 2 - ell)
        quotient = fermat_quotient(ell, p)
        differences, midpoints = [], []
        for i in range(3):
            j, k = (i + 1) % 3, (i + 2) % 3
            for rows, u, v in (
                (differences, a[j], a[k]),
                (midpoints, -a[i] ** 2, a[j] * a[k]),
            ):
                value = 2 * tame_character(u, v, ell, p)
                rows.append((value + wild_index(u, v, p) * quotient) % p)
        assert (sum(differences) - 3 * differences[0]) % p == 0
        assert midpoints[1] == midpoints[2]
        count += 1
    return count


if __name__ == "__main__":
    print("Reciprocity tests:", test_reciprocity())
    print("Five-character zero-phase tests:", test_zero_phase())
    print("Ordinary-difference tests:", test_ordinary_difference())
