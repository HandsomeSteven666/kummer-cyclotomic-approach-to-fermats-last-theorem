"""Exact identities and local specializations for the six rational factors."""

from itertools import combinations
from math import gcd

from sympy import Matrix, Poly, expand, isprime, resultant, symbols


def cyclic_values(a):
    v = a[0]**2 + a[0]*a[1] + a[1]**2
    w = [2*x**2-v for x in a]
    differences = [a[(i+1) % 3]-a[(i+2) % 3] for i in range(3)]
    return v, w, differences


def verify_polynomials():
    x, y = symbols("x y")
    a = [x,y,-x-y]
    v, w, differences = cyclic_values(a)
    for i in range(3):
        j, k = (i+1) % 3, (i+2) % 3
        assert expand(w[i] - a[i]**2 - a[j]*a[k]) == 0
        assert expand(w[i]+w[j]+2*a[i]*a[j]) == 0
        assert expand(differences[i]**2-v+3*a[j]*a[k]) == 0
        assert expand(w[i]-differences[i]**2-5*a[j]*a[k]) == 0
    assert expand(sum(differences)) == 0
    successor = [d/3 for d in differences]
    assert expand(cyclic_values(successor)[0] - v/3) == 0
    assert cyclic_values(differences)[2] == [-3*z for z in a]


def verify_degenerate_wild_classes():
    z = symbols("z")
    a = [1,z,-1-z]
    v, w, differences = cyclic_values(a)
    golden = Poly(z*z+z-1,z)

    def vanishes(expr):
        return Poly(expr,z).rem(golden).is_zero

    assert vanishes(w[0]) and vanishes(v-2)
    assert vanishes(w[1]+2*a[1]) and vanishes(w[2]+2*a[2])
    assert vanishes(differences[0]**2-5)
    assert vanishes(differences[1]+a[2]**2) and vanishes(differences[2]-a[1]**2)
    v, w, differences = cyclic_values([-2,1,1])
    assert (v,w,differences) == (3,[5,-1,-1],[0,3,-3])


def verify_norm_signs():
    x, a, b, v = symbols("x a b v")
    for exponent in (3,5,7):
        assert expand(resultant(x**exponent-2, a+b*x, x)-a**exponent-2*b**exponent) == 0
        assert expand(resultant(x**exponent-v, x-a*b, x)-v+(a*b)**exponent) == 0


def verify_supports():
    counts = {1: 0, 3: 0}
    shared_five = 0
    for x in range(1,90):
        for y in range(-86,90):
            a = [x,y,-x-y]
            if gcd(x,y) != 1 or len(set(a)) != 3 or 0 in a:
                continue
            v, w, differences = cyclic_values(a)
            divisor = gcd(differences[0], differences[1])
            assert divisor == (3 if all(t % 3 for t in a) else 1)
            j_values = [d//divisor for d in differences]
            assert gcd(v,9) == divisor
            for family in (w,j_values):
                assert all(gcd(family[i],family[j]) == 1 for i,j in combinations(range(3),2))
            for i, value in enumerate(w):
                assert gcd(value,v) == 1
                for j, difference in enumerate(j_values):
                    g = gcd(value,difference)
                    assert g == 1 or (g == 5 and i == j and value % 25 != 0)
                    shared_five += int(g == 5)
            counts[divisor] += 1
    return counts, shared_five


def verify_four_special_minor_values():
    projected = Matrix([[9,0,-9,3,-3,0],[-6,0,3,-4,-1,4],
                        [0,6,3,4,1,-4],[0,-9,-9,0,3,3]])
    determinants = [abs(projected[:, cols].det()) for cols in combinations(range(6),4)]
    assert set(determinants) == {486,972,1458}
    assert len(determinants) == 15


def verify_local_difference_obstruction():
    p, q = 59, 1509457
    z, theta = 1248912, 1470362
    assert isprime(q) and pow(z,p,q) == 1 and z != 1 and pow(theta,p,q) == 2
    v = pow(z,15,q)
    assert v == 1410970
    norm_test = (q-1)//p
    assert [pow(k,norm_test,q) for k in (2,v-theta,v+1,1-theta,3)] == [1,1,1,1,842703]


if __name__ == "__main__":
    verify_polynomials()
    verify_degenerate_wild_classes()
    verify_norm_signs()
    verify_four_special_minor_values()
    verify_local_difference_obstruction()
    count, shared = verify_supports()
    print("Polynomial and wild identities verified.")
    print("Primitive zero-sum triples by difference gcd:", count, "diagonal overlaps at five:", shared)
