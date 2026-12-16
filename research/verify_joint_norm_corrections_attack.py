"""Finite checks for the joint norm witnesses and the two algebraic barriers."""

from math import comb, prod

from sympy import primitive_root

from verify_side_angular_ray_and_branch_transfer import lift_simple_root
from verify_side_linear_branch_reciprocity import valuation


def check_actual_local_witnesses(p, ell, weight):
    precision = p*weight+2
    modulus = ell**precision
    zeta0 = pow(int(primitive_root(ell)), (ell-1)//p, ell)
    zeta = lift_simple_root(
        zeta0, lambda z: z**p-1, lambda z: p*z**(p-1), ell, precision
    )
    n = ell**weight
    inverse_p = pow(p,-1,modulus)
    s = n**p*inverse_p % modulus
    a, b = 1, s-1
    target = sum(comb(p,j)*(-a)**(p-j)*s**(j-1) for j in range(1,p+1))
    target = target*inverse_p % modulus

    def root(value, residue):
        return lift_simple_root(
            residue, lambda t: t**p-value, lambda t: p*t**(p-1), ell, precision
        )

    R = root(target,1)
    c = -n*R % modulus
    m_a, m_b = root(a+c,1), root(b+c,-1 % ell)
    assert (a**p+b**p+c**p) % modulus == 0
    assert (m_a**p-a-c) % modulus == (m_b**p-b-c) % modulus == 0
    assert (p*(a+b)-n**p) % modulus == (c+n*R) % modulus == 0
    powers = [pow(zeta,i,modulus) for i in range(p)]
    central = [(a+powers[i]*b)*pow(1-powers[i],-1,modulus) for i in (1,2,3)]
    left = [a+powers[i]*c for i in (1,2,3)]
    right = [b+powers[i]*c for i in (1,2,3)]
    for vertices, residue, depth in ((central,1,p*weight), (left,1,weight),
                                       (right,-1 % ell,weight)):
        roots = [root(vertex,residue) for vertex in vertices]
        assert all(valuation((roots[i]-roots[j]) % modulus,ell) == depth
                   for i,j in ((0,1),(0,2),(1,2)))
        for i,j in ((0,1),(0,2),(1,2)):
            ratio = roots[j]*pow(roots[i],-1,modulus) % modulus
            conjugates = [(1-z*ratio) % modulus for z in powers]
            want = (1-vertices[j]*pow(vertices[i],-1,modulus)) % modulus
            assert prod(conjugates) % modulus == want
            assert [valuation(t,ell) for t in conjugates] == [depth]+[0]*(p-1)
    return 9


def line_sums(p, slope, coefficients):
    result = [0]*p
    for x,y,value in coefficients:
        offset = x if slope == p else (y-slope*x) % p
        result[offset] += value
    return result


def check_line_lattices(p):
    chosen = (0,1,p)
    for weight in (-3,-1,1,3,p):
        transversal = [(x,2*x % p,weight) for x in range(p)]
        assert all(line_sums(p,slope,transversal) == [weight]*p for slope in chosen)
    test = [(x,y,x-2*y) for x in range(p) for y in range(p)]
    paths = [line_sums(p,slope,test) for slope in range(p+1)]
    for x,y,value in test:
        observed = sum(paths[m][(y-m*x) % p] for m in range(p)) + paths[p][x]
        assert observed == p*value + sum(v for _,_,v in test)


def check_transfer(p):
    modulus = p**3

    def multiply(first, second):
        a,b = first
        c,d = second
        return ((a+(1+b*p*p)*c) % modulus, (b+d) % p)

    def inverse(g):
        a,b = g
        return (-(1-b*p*p)*a % modulus,-b % p)

    def power(g, exponent):
        result = (0,0)
        for _ in range(exponent):
            result = multiply(result,g)
        return result

    for a in range(modulus):
        for b in range(p):
            g = (a,b)
            want = power(g,p)
            for slope in range(p+1):
                in_subgroup = a % p == 0 if slope == p else (b-slope*a) % p == 0
                if not in_subgroup:
                    continue
                t = (1,0) if slope == p else (0,1)
                left = (0,0)
                for i in range(p):
                    z = power(t,i)
                    left = multiply(left,multiply(multiply(z,g),inverse(z)))
                assert left == want
    assert power((p,0),p) == (p*p,0)
    assert power((0,1),p) == (0,0)


if __name__ == "__main__":
    checks = sum(check_actual_local_witnesses(p,ell,weight)
                 for p,ell in ((5,11),(7,29),(11,23),(13,53))
                 for weight in (1,2,4))
    for p in (5,7,11,13):
        check_line_lattices(p)
    for p in (3,5,7):
        check_transfer(p)
    print(f"checked {checks} full phase weights, four line lattices and three transfer groups")
