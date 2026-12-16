"""Check critical root levels and their traces in the Eisenstein semilocal algebra."""

from itertools import combinations

from verify_anticyclotomic_endpoint import conjugate, multiply, norm, power
from verify_eisenstein_axes_primitive_ray_depths import principal_root, quotient


def add(a, b, modulus):
    return tuple((x+y) % modulus for x,y in zip(a,b))


def negate(a, modulus):
    return tuple(-x % modulus for x in a)


def first_digit(x, p, depth):
    # Killing all Teichmüller factors allows direct division before reduction.
    modulus = p**(depth+1)
    exponent = p*p-1
    a,b = power(x,exponent,modulus)
    assert (a-1) % p**depth == b % p**depth == 0
    inverse = pow(exponent,-1,p)
    return (a-1)//p**depth*inverse % p,b//p**depth*inverse % p


def trace(x,p):
    return (2*x[0]-x[1])%p


def check_model(p, t, shared, pair):
    h = t+2
    precision = h+3
    modulus = p**precision
    unit = (1+shared[0]*p**h,shared[1]*p**h)
    # These equal the units of a/γ times the actual local axis ratios
    # to the working precision, where a=1,c=p^h.
    twists = ((1,-p**h),(1,0),(1-p**h,-p**h))
    initial = ((0,-1),(0,0),(-1,-1))
    kappas = ((0,1),(-1,-1),(1,0))
    i,j = pair
    li,lj = add(shared,initial[i],p),add(shared,initial[j],p)
    root_sums = []
    expected = []
    for k in range(t+1):
        roots = []
        factors = []
        for row in pair:
            factor = kappas[row]
            if pow(p,k,3) == 2:
                factor = conjugate(factor)
            factors.append(factor)
            value = multiply(unit,twists[row],p**(precision+k))
            roots.append(multiply(factor,principal_root(value,p,k,precision),modulus))
        root_sums.append(add(*roots,modulus))
        numerator = add(multiply(factors[0],li,p),multiply(factors[1],lj,p),p)
        expected.append(quotient(numerator,add(*factors,p),p))
        assert first_digit(root_sums[-1],p,h-k) == expected[-1]
    for level in range(t+1):
        value = root_sums[t] if level == 0 else quotient(
            root_sums[t-level],root_sums[t-level+1],modulus)
        leading = first_digit(value,p,2+max(level-1,0))
        predicted = expected[-1] if level == 0 else negate(expected[t-level+1],p)
        assert leading == predicted
        if level and level%2 == 0 and not any(expected[-1]) and p%3 == 2:
            assert norm(leading)%p
            assert bool(trace(leading,p)) == (1 in pair)
    if not any(expected[-1]):
        assert (li[0]*lj[1]-li[1]*lj[0]) % p
        assert trace(li,p) and trace(lj,p)
        # D is the leading digit of log(gamma/a), the negative of 'shared'.
        expected_gcd = {
            (0,1): ((-1,-1),(2,0)),
            (1,2): ((1,-1),(-2,0)),
            (0,2): ((0,0),(0,-2)),
        }[i,j][int(pow(p,t,3) == 2)]
        gcd_digit = negate(shared,p)
        assert (trace(gcd_digit,p),gcd_digit[1]) == tuple(v%p for v in expected_gcd)
    if not any(li) or not any(lj):
        assert trace(expected[-1],p)
    return not any(expected[-1])


if __name__ == "__main__":
    checked = cancelled = 0
    for p in (5,7,11,13,17,19):
        for t in (1,2,3,4):
            for i,j in combinations(range(3),2):
                # First and second coordinates range independently, including
                # both zero divisors when the rational prime splits.
                for a in range(p):
                    for b in range(p):
                        cancelled += check_model(p,t,(a,b),(i,j))
                        checked += 1
    print(f"semilocal choices = {checked}; vanishing final root digits = {cancelled}")
