"""Independent finite checks for the two comparisons. Run with Python and SymPy."""
from sympy import factorint, primerange, primitive_root


def valuation(n, p):
    assert n != 0
    e = 0
    while n % p == 0:
        e += 1
        n //= p
    return e


def indices(p, k):
    return [i for i in range(1, p) if i + k*i % p < p]


def multiply(left, right, p):
    # Integral group ring modulo X^p-1; quotient by Phi_p only at readout.
    result = [0]*p
    for i, a in enumerate(left):
        if a:
            for j, b in enumerate(right):
                result[(i+j) % p] += a*b
    return result


def linear(c, a, j, p):
    f = [0]*p
    f[0], f[j % p] = c, a
    return f


def packet(a, b, c, js, p):
    value = [1]+[0]*(p-1)
    for j in js:
        value = multiply(value, linear(c, -a, j, p), p)
        value = multiply(value, linear(c, b, -j, p), p)
    return value


def difference_depth(left, right, ell):
    diff = [a-b for a, b in zip(left, right)]
    return min(valuation(v-diff[-1], ell) for v in diff if v != diff[-1])


def check_global():
    count = 0
    for p in [5, 7, 11, 13]:
        for ell in [2, 3, 5, 7, 11, 29]:
            if ell == p:
                continue
            for a, b, c in [(1, ell**3-1, ell**2), (1, 1+ell**2, ell)]:
                for k in range(1, p-1):
                    js = [pow(i, -1, p) for i in indices(p, k)]
                    n1, n2 = packet(a,b,c,js,p), packet(b,a,c,js,p)
                    d1, d2 = n1[:1]+n1[:0:-1], n2[:1]+n2[:0:-1]
                    assert difference_depth(n1, d1, ell) == valuation(c*(a+b), ell)
                    assert difference_depth(multiply(n1,d2,p), multiply(d1,n2,p), ell) == valuation(c*c*(a+b)*(a-b), ell)
                    count += 1
    return count


def check_jacobi():
    count = 0
    for p, ell in [(5,11), (7,29), (11,23), (13,53), (37,149)]:
        g = int(primitive_root(ell))
        root = pow(g, (ell-1)//p, ell)
        exp = {pow(g,j,ell): j % p for j in range(ell-1)}
        for k in range(1, p-1):
            jac = [0]*p
            for x in range(2, ell):
                jac[(k*exp[x]+exp[(1-x) % ell]) % p] += 1
            assert sum(j*coef for j, coef in enumerate(jac)) % p == 0
            norms = multiply(jac, jac[:1]+jac[:0:-1], p)
            assert norms[0]-norms[-1] == ell and len(set(norms[1:])) == 1
            detected = [i for i in range(1,p) if sum(a*pow(root,i*j,ell) for j,a in enumerate(jac)) % ell == 0]
            assert detected == indices(p,k)
            count += 1
    return count


def check_reciprocity():
    # Only the local hypotheses of the last row are used. Construct c with p^2|c
    # and a labelled nonlinear coordinate prime ell, without assuming an integer solution.
    results = []
    for p, ell in [(5,101), (5,151), (5,251), (7,197), (7,491)]:
        root = pow(int(primitive_root(ell)), (ell-1)//p, ell)
        for exponent in range(1,p):
            u = pow(root,exponent,ell)
            t = (-u*pow(p*p,-1,ell)) % ell
            c = p*p*(t if t <= ell//2 else t-ell)
            norm = (c**p-1)//(c-1)
            lhs = 0
            for prime, multiplicity in factorint(norm).items():
                prime = int(prime)
                assert prime % p == 1
                value = pow(ell,(prime-1)//p,prime)
                index = next(i for i in range(p) if pow(c,i,prime) == value)
                lhs += index*multiplicity
            unit = 1
            for d in range(1,p):
                unit = unit*pow(1+pow(u,d-1,ell),pow(d,-1,p),ell) % ell
            rhs = pow(unit,(ell-1)//p,ell)
            assert pow(u,lhs,ell) == rhs
            results.append(rhs != 1)
    assert all(x in results for x in (False, True))
    return len(results), sum(results)


def check_first_index():
    for p in list(primerange(5, 200))+[1093,3511]:
        q = [0]+[(pow(t,p-1,p*p)-1)//p for t in range(1,p)]
        first = next(j for j in range(2,p) if q[j])
        inverses = [0]+[pow(i,-1,p) for i in range(1,p)]
        # Check the whole family at small p and both sides of the first success at large p.
        for k in range(1, (p-1 if p < 200 else first)):
            value = sum(inverses[i] for i in indices(p,k)) % p
            assert value == (k*q[k]-(k+1)*q[k+1]) % p
            if k < first:
                assert bool(value) == (k == first-1)


def check_ray():
    count = 0
    for p in [5,7,11,13,17,37]:
        for h in [2,3,4]:
            for a in [1,2]:
                c = p**h
                precision = (p+2)*h+3
                modulus = p**precision
                z = c*pow(a,-1,modulus) % modulus
                # Second binomial term has valuation 2ph-2, beyond this precision.
                assert 2*p*h-2 >= precision
                b = -a*(1+z**p//p) % modulus
                assert (a**p+b**p+c**p) % modulus == 0
                v = -c*pow(b,-1,modulus) % modulus

                def series(x):
                    values = []
                    for n in range(1, precision//h+1):
                        if n % p:
                            # Principal component of n is killed by p^(precision-1).
                            omega = pow(n, p**(precision-1), modulus)
                            values.append(omega*pow(n,-1,modulus)*pow(x,n,modulus))
                    return sum(values) % modulus

                da = (series(z)-series(v)) % modulus
                db = (series(-v)-series(-z)) % modulus
                expected = (p+1)*h-1
                assert [valuation(x % modulus,p) for x in (da,db,da+db,da-db)] == [expected]*3+[expected+h]
                assert valuation((series(-z)+series(v)) % modulus,p) == 2*h
                count += 1
    return count


if __name__ == '__main__':
    print('Jacobi ideal factorizations:', check_jacobi())
    print('Integral conjugate depth comparisons:', check_global())
    print('Fixed radical reciprocity (tests, nontrivial symbols):', check_reciprocity())
    check_first_index()
    print('First nonzero selector and Fermat quotients verified')
    print('Ray comparisons on p-adic Fermat points:', check_ray())
