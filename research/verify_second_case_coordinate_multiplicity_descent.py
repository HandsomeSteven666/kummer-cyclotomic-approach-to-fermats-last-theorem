"""Check the Eisenstein trace identities and wild valuation loss in the descent."""

from itertools import product
from verify_anticyclotomic_endpoint import multiply, norm, power


def rotations(x):
    a, b = x
    return [(a, b), (-b, a-b), (b-a, -a)]


def three_values(x, branch):
    return [b if branch == 0 else 2*a-b for a, b in rotations(x)]


def check_integers():
    count = 0
    for a, b, branch in product(range(-8, 9), range(-8, 9), range(2)):
        triple = three_values((a,b),branch)
        assert sum(triple) == 0
        assert sum(t*t for t in triple) == 2 * 3**branch * (a*a-a*b+b*b)
        alpha = (a,b) if branch == 0 else (a+b,2*b-a)
        # For alpha=B-rho*A the old triple is (-coeff_rho, const, coeff_rho-const).
        original = [-alpha[1],alpha[0],alpha[1]-alpha[0]]
        assert sorted(original) in [sorted(triple),sorted(-t for t in triple)]
        count += 1
    print("integer trace and norm identities",count)


def check_wild_values():
    count = 0
    for p in (5,7,11,13,17):
        for k in (0,1,2,p,p+1):
            for depth in (1,3,6):
                precision = p**(depth+k+2)
                for branch in (0,1):
                    x = (1,p**depth) if branch == 0 else (1+p**depth,2)
                    x_m = power(x,p**k,precision)
                    values = three_values(x_m,branch)
                    assert sum(t % p == 0 for t in values) == 1
                    central = next(t for t in values if t % p == 0)
                    assert central % p**(depth+k) == 0
                    assert central % p**(depth+k+1) != 0
                    count += 1
    print("wild valuations in both three-adic branches",count)


def check_local_decomposition():
    """Compare orders with actual finite subgroups of the multiplicative units."""
    count = 0
    for p, n, d, t in product((5,7),range(1,5),range(4),range(4)):
        modulus = p**(n+1)
        w = (1+p**(t+1)) % modulus
        subgroup = set()
        value = 1
        while value not in subgroup:
            subgroup.add(value)
            value = value*w % modulus
        if p % 3 == 1:
            # One prime of F above p, with completion Q_p.
            gamma = ((1+p**(d+1)) % modulus,0)
            expected = max(0,min(n,t)-d)
        else:
            eta = (1,p**(d+1))
            gamma = multiply(multiply(eta,eta,modulus),
                             (pow(norm(eta),-1,modulus),0),modulus)
            expected = max(0,n-d)
        for k in range(n+1):
            if gamma[1] == 0 and gamma[0] in subgroup:
                assert k == expected
                break
            gamma = power(gamma,p,modulus)
        else:
            raise AssertionError("order outside the unit quotient")
        count += 1
    print("finite unit quotients for the split and inert local formulas",count)


if __name__ == "__main__":
    check_integers()
    check_wild_values()
    check_local_decomposition()
