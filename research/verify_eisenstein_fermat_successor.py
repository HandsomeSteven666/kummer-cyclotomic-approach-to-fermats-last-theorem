"""Integer identities, local trace growth and inert-prime tests for the quadratic successor."""
from itertools import combinations_with_replacement, product
from math import gcd, isqrt
from sympy import isprime, primerange


ONE, OMEGA, OMEGA2 = (1, 0), (0, 1), (-1, -1)


def plus(a, b):
    return (a[0]+b[0], a[1]+b[1])


def minus(a, b):
    return (a[0]-b[0], a[1]-b[1])


def times(a, b):
    x, y = a
    u, v = b
    return (x*u-y*v, x*v+y*u-y*v)


def conj(z):
    x, y = z
    return (x-y, -y)


def norm(z):
    return times(z, conj(z))[0]


def mod(z, n):
    return (z[0] % n, z[1] % n)


def power(z, k, n=None):
    result = ONE
    while k:
        if k & 1:
            result = times(result, z)
            if n:
                result = mod(result, n)
        z = times(z, z)
        if n:
            z = mod(z, n)
        k //= 2
    return result


def triangle(a, b, c):
    return ((b, -c), (a, c+a), (-a-b, -a))


def products_and_lucas():
    for a,b,c in product(range(-6,7), repeat=3):
        first, second, third = triangle(a,b,c)
        assert plus(plus(first,second),third) == (0,0)
        s, sym = a+b+c, a*b+b*c+c*a
        for z,w,i in ((first,second,c),(second,third,a),(third,first,b)):
            assert times(z,conj(w)) == (-i*s,-sym)
        assert minus(second,times(OMEGA2,first)) == (s,s)
        assert minus(third,times(OMEGA,first)) == (-s,-s)

    from sympy import factorint
    samples = 0
    for p in (11,13,17):
        for x,y in ((2,1),(3,1),(1,4),(5,2),(4,-1)):
            if gcd(x,y) != 1 or norm((x,y)) % 3 == 0:
                continue
            for unit in (ONE, OMEGA, OMEGA2):
                root = times(unit,(x,y))
                a,b = power(root,p)
                u,v = root
                for large,small in ((b,v),(2*a-b,2*u-v)):
                    if not small:
                        continue
                    assert large % small == 0
                    quotient = abs(large//small)
                    assert p % gcd(abs(small),quotient) == 0
                    assert quotient % (p*p)
                    assert all(q == p or q % (3*p) in (1,3*p-1)
                               for q in factorint(quotient))
                    samples += 1
    return samples


def inert_points(p):
    """Compare six lines with actual p-power tests on all pairs in F_(q^2)."""
    q = 6*p-1
    assert isprime(p) and isprime(q)
    roots = [None]*q
    for x in range(q):
        roots[pow(x,p,q)] = x
    assert all(x is not None for x in roots)
    counts = [0,0,0]
    for t in range(q):
        a,b,c = roots[t],1,roots[(-1-t) % q]
        assert a == pow(t,3,q)*pow(t,(q-1)//2,q) % q
        # The test includes the two boundary points with b=1.
        s, sym = a+b+c, a*b+b*c+c*a
        rows = triangle(a,b,c)
        passes = []
        for z,w,i in zip(rows,rows[1:]+rows[:1],(c,a,b)):
            value = times(z,conj(w))
            assert norm(value) % q
            actual = power(value,(q*q-1)//p,q) == ONE
            x,y = i*s,sym
            assert actual == any(f % q == 0 for f in (x,y,x-y,2*x-y,x+y,x-2*y))
            passes.append(actual)
        assert all(passes) == (s*sym % q == 0)
        if p % 5 == 2 and all(passes):
            assert not (a*b*c) % q
        if a*c:
            counts = [n+ok for n,ok in zip(counts,passes)]
    assert len(set(counts)) == 1
    return counts[0]


def local_trace_tests():
    """Expand genuine local roots in both split and inert quadratic algebras.

    Construct the powers first and lift roots by inversion on principal units.
    The pair of trace differences must detect every nonzero leading coefficient.
    """
    checks = 0
    for p in (11,13,17,19,37):
        for t in (1,2,3):
            delta = OMEGA if p**t % 3 == 1 else OMEGA2
            delta2 = conj(delta)
            coefficients = (delta, minus((0,0),times(delta2,OMEGA)),
                            minus(delta2,times(delta,OMEGA)))
            left, right = (minus(coefficients[0],w) for w in coefficients[1:])
            trace = lambda z: 2*z[0]-z[1]
            determinant = (trace(left)*trace(times(right,OMEGA))
                           - trace(right)*trace(times(left,OMEGA)))
            assert determinant % p
            for k in range(1,2*t+2):
                prec = k+2
                modulus = p**(prec+t)
                # A p^t-th root of 1+p^t u to precision p^prec.
                # Lift in the binomial equation, one base-p digit at a time.
                for direction in (ONE,OMEGA,(1,1),(1,2),(3,-2)):
                    u = times((p**k,0),direction)
                    z = times((p**t,0),u)
                    def principal_root(target):
                        root = ONE
                        for digit in range(1,prec):
                            error = mod(minus(target,power(root,p**t,modulus)),modulus)
                            scale = p**(t+digit)
                            assert all(v % scale == 0 for v in error)
                            root = plus(root,tuple((v//scale % p)*p**digit for v in error))
                        assert power(root,p**t,modulus) == mod(target,modulus)
                        return root
                    b = times(delta2,principal_root(minus(ONE,z)))
                    c = times(delta,principal_root(plus(ONE,times(OMEGA,z))))
                    norm_sums = [norm(plus(v,w)) for v,w in ((ONE,b),(ONE,c),(b,c))]
                    expected = [1+trace(times(K,u)) for K in coefficients]
                    assert [(x-y) % p**(k+1) for x,y in zip(norm_sums,expected)] == [0]*3
                    assert len({x % p**(k+1) for x in norm_sums}) > 1
                    assert len({x % p**k for x in norm_sums}) == 1
                    checks += 1
    return checks


def split_exponents(bound):
    failures = []
    tested = 0
    for p in primerange(11,bound+1):
        if p % 3 != 1:
            continue
        # A generator (trace+b*sqrt(-3))/2 of norm p. Check every
        # unit multiple and conjugate produced by this parametrization.
        outcomes = set()
        for b in range(1,isqrt(4*p//3)+1):
            remainder = 4*p-3*b*b
            trace = isqrt(remainder)
            if trace*trace != remainder or (trace-b) % 2:
                continue
            w = (trace-p*pow(trace,-1,p*p)) % (p*p)
            assert (w*w-trace*w+p) % (p*p) == 0 and w % p
            outcomes.add(pow(w,p-1,p*p) == 1)
        assert len(outcomes) == 1
        tested += 1
        if True in outcomes:
            failures.append(p)
    return tested, failures


def cubic_slope_symmetry():
    from verify_fermat_coordinate_sum_and_exterior_factors import forms, evaluate
    for p in (13,19,37,67):
        form = forms(p)[1]
        w = next(n for n in range(2,p) if (n*n+n+1) % p == 0)
        assert int(form.eval(w)) % p == (p-1)//6
        for v in (2,4,6):
            s = p**v
            a,b,c = 1,w,s-w-1
            values = [evaluate(form,j,l,p*s) for j,l in ((b,c),(c,a),(a,b))]
            assert all(f % p for f in values) and len({f % s for f in values}) == 1


def inert_norm_and_angle():
    """Keep the whole q^k when the residue p-phase is scalar or has norm one."""
    checked = 0
    for p in (11,13,37):
        for q in primerange(5,1800):
            if q % 3 != 2 or q == p or (q-1) % p and (q+1) % p:
                continue
            for a in range(1,q):
                residue = power((a,1),(q*q-1)//p,q)
                if residue != ONE:
                    break
            assert power(residue,p,q) == ONE and residue != ONE
            for k in (1,2,4):
                cut = q**k
                modulus = q*cut
                lift = power(residue,q**(2*k),modulus)
                unit = plus(lift,(0,cut))
                for n in (p,p*p):
                    value = power(unit,n,modulus)
                    assert mod(value,cut) == ONE and value != ONE
                    if q % p == 1:
                        assert unit[1] % cut == 0
                    else:
                        assert (norm(unit)-1) % cut == 0
                    checked += 1
    return checked


def main():
    triples = [s for s in combinations_with_replacement((-2,1,2,4),3)
               if 2*sum(s) == s[0]*s[1]+s[1]*s[2]+s[2]*s[0]]
    assert triples == [(-2,-2,2),(1,2,4),(2,2,2)]
    print('six Lucas forms:', products_and_lucas(), 'integer factor checks')
    print('cyclotomic trace precision:', local_trace_tests(), 'local configurations')
    tested, failures = split_exponents(20000)
    assert (tested,failures) == (1123,[13,181,2521])
    print('split prime local phase test:', tested, 'indices; zero values', failures)
    cubic_slope_symmetry()
    print('cubic-slope unit and symmetry checked at 12 precisions')
    print('full prime-power norm/angle tests:', inert_norm_and_angle())
    table = {}
    for p in primerange(11,200):
        if isprime(6*p-1):
            table[p] = inert_points(p)
    assert {p for p,count in table.items() if count == 0} == {47,59,107,157,197}
    print('single-pair point counts for all eligible exponents below 200:', table)


if __name__ == '__main__':
    main()
