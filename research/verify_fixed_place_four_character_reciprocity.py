"""p=5 reciprocity certificate in Q(zeta_5), not a global Fermat point.

For (a,b,c)=(1,120683800,c), the literal first-case linear forms are
1+b, 1+c, b+c. Since 5 divides b, the second-case forms are 1+b,
5*(1+c), b+c. Both conventions work locally at 31; neither full
linear model works at 11 for this b. At 11 there is a nonzero local
Fermat triple. The fixed-place equality uses none of these point tests.
"""

from math import prod

from sympy import isprime


P = 5
B_COORD = 120_683_800
FACTORS = (61, 181, 225221, 20322690541, 4197564835801)


def residue_log(q, zeta, unit):
    assert unit % q and zeta % q != 1 and pow(zeta, P, q) == 1
    value = pow(unit, (q-1)//P, q)
    return [pow(zeta, power, q) for power in range(P)].index(value)


def fixed_place(q, argument):
    """Positive contribution v(R)*psi(1-b*zeta), transferred across equality."""
    rows = []
    for zeta in range(2, q):
        if pow(zeta, P, q) != 1:
            continue
        vanishing = [j for j in range(1, P) if (1-argument*pow(zeta, j, q)) % q == 0]
        assert len(vanishing) == 1
        j = vanishing[0]
        # N(1-2*zeta)=31 and N(1+2*zeta)=11: the sole linear zero is simple.
        assert (1-argument**P)//(1-argument) == q
        reading = residue_log(q, zeta, 1-B_COORD*zeta)
        rows.append((zeta, j, reading, j*reading % P))
    assert len(rows) == 4
    sums = tuple(sum(row[index] for row in rows) % P for index in (2, 3))
    return rows, sums


def marked_place(q):
    zeta = pow(B_COORD, -1, q)
    assert (1-B_COORD*zeta) % q == 0
    def moment(t):
        return prod(pow(1-t*pow(zeta, j, q), j, q) for j in range(1, P)) % q
    return zeta, tuple(residue_log(q, zeta, u) for u in (31, 11, moment(2), moment(-2)))


def local_models():
    b = B_COORD
    assert b % 25 == 0  # 1-b*zeta is a fifth power by the local logarithm.
    value = -(1+b**5)
    assert value % 11**5 == 0 and (value//11**5) % 11 == 1
    # A root c/11 congruent to 1 exists by simple-root Hensel lifting.
    assert b % 11 == 6
    subgroup_11 = {1, 10}
    assert (1+b) % 11 not in subgroup_11
    assert 5**2 % 11 != 1
    # When c=0 in the residue field and b != -1, the corrected local
    # classes would require both b and 1+b in the coset {5,-5}.
    assert not [u for u in range(1, 10)
                if pow(u, 5, 11) == 10 and u in {5, 6} and (1+u) % 11 in {5, 6}]
    assert b % 31 == 25
    c = 5
    assert (1+b**5+c**5) % 31 == 0 and (5*c**4) % 31
    assert all(pow(form, 6, 31) == 1 for form in (1+b, 1+c, 5*(1+c), b+c))


if __name__ == "__main__":
    norm = sum(B_COORD**j for j in range(P))
    assert norm == prod(FACTORS) and len(FACTORS) == len(set(FACTORS))
    assert all(q < 2**64 and isprime(q) for q in FACTORS)
    print("b =", B_COORD, "norm =", norm)
    fixed_11, (h, dm) = fixed_place(11, -2)
    fixed_31, (b, d) = fixed_place(31, 2)
    fixed_total = (b, h, d, dm)
    print("fixed rows (zeta, j, psi(A), j*psi(A)):", fixed_11, fixed_31)
    marked = [marked_place(q) for q in FACTORS]
    for q, (zeta, row) in zip(FACTORS, marked):
        print("marked q, zeta, (B,H,D,D-):", q, zeta, row)
    external_total = tuple(sum(row[i] for _, row in marked) % P for i in range(4))
    assert fixed_total == external_total == (0, 4, 3, 2)
    determinant = (b*dm-h*d) % P
    assert determinant == 3
    print("fixed total = marked total =", fixed_total, "determinant =", determinant)
    local_models()
    print("Bare local Fermat at 11; both linear conventions at 31; no global point claimed.")
