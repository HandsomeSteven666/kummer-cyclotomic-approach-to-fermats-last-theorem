"""Finite checks of cyclotomic reciprocity and trace reconstruction; no FLT solutions assumed."""
from sympy import factorint, isprime, n_order, primerange, primitive_root


def geometric(u, q, ell):
    if u == 1:
        return q % ell
    return (pow(u, q, ell)-1)*pow(u-1, -1, ell) % ell


def disk_unit(u, p, q, ell):
    value = 1
    for d in range(1, p):
        value = value*pow(geometric(pow(u, d-1, ell), q, ell), pow(d, -1, p), ell) % ell
    return value


def symbol_log(value, root, p, ell):
    power = pow(value % ell, (ell-1)//p, ell)
    return next(i for i in range(p) if pow(root, i, ell) == power)


def check_orders():
    # A labelled prime ell with -c/a of order p and ell=1 mod p^2.
    cases = [(5,1,6,101), (5,5,7,151), (7,1,6,197), (11,3,4,727), (11,4,3,727)]
    total = active = 0
    for p, a, c, ell in cases:
        orientation = -c*pow(a, -1, ell) % ell
        assert n_order(orientation, ell) == p and ell % (p*p) == 1
        for q in (2,3,5,7):
            if p == q:
                continue
            # Value of the homogeneous cyclotomic polynomial by exact quotients.
            num = ((-c)**(p*q)-a**(p*q))*(-c-a)
            den = ((-c)**p-a**p)*((-c)**q-a**q)
            norm, remainder = divmod(num, den)
            assert remainder == 0
            if norm % p == 0 or norm % q == 0:
                # These local test inputs need not satisfy p|c.
                continue
            lhs = 0
            for prime, power in factorint(abs(norm)).items():
                ratio = -c*pow(a,-1,prime) % prime
                assert n_order(ratio, prime) == p*q, (p,a,c,q,prime,ratio,n_order(ratio,prime))
                root = pow(ratio, q*pow(q,-1,p), prime)
                assert n_order(root, prime) == p
                lhs += power*symbol_log(ell, root, p, prime)
            rhs = symbol_log(disk_unit(orientation,p,q,ell),orientation,p,ell)
            assert lhs % p == rhs
            total += 1
            active += bool(rhs)
    return total, active


# Z[X]/Phi_p with the standard power basis. Direct reduction keeps every calculation integral.
def product(x, y):
    p = len(x)+1
    coeff = [0]*p
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            coeff[(i+j) % p] += a*b
    return [v-coeff[-1] for v in coeff[:-1]]


def monomial(p, j):
    value = [int(i == j % p) for i in range(p)]
    return [t-value[-1] for t in value[:-1]]


def power(x, n):
    y = monomial(len(x)+1, 0)
    while n:
        if n % 2:
            y = product(y,x)
        x = product(x,x)
        n //= 2
    return y


def recover_trace_phase(p, norm, radicand):
    root = monomial(p,0)
    mod = p
    while mod <= 2*(p-1)*norm:
        discrepancy = [a-b for a,b in zip(radicand,power(root,p))]
        assert all(v % (p*mod) == 0 for v in discrepancy)
        root = [a+mod*((v//(p*mod)) % p) for a,v in zip(root,discrepancy)]
        mod *= p
    traces = []
    for j in range(p):
        tr = (p*(root[j] if j < p-1 else 0)-sum(root)) % mod
        if tr > mod//2:
            tr -= mod
        assert abs(tr) <= (p-1)*norm
        traces.append(tr)
    even = [j for j,tr in enumerate(traces) if tr % 2 == 0]
    assert len(even) == 1
    return -even[0]*pow(4,-1,p) % p


def check_principal_ideals():
    tests = 0
    for p in (5,7,11,13):
        u = p*p
        norm = (u**p+(1-u)**p)  # g=1-u+u*zeta^j, and the omitted linear factor is 1.
        primes = factorint(norm)
        quotient = (pow(2,p-1,p*p)-1)//p
        values = set()
        for j in range(1,p):
            target = two = 0
            for ell, multiplicity in primes.items():
                root = pow((u-1)*pow(u,-1,ell) % ell, pow(j,-1,p), ell)
                assert n_order(root,ell) == p
                two += multiplicity*symbol_log(2,root,p,ell)
                target += multiplicity*symbol_log(disk_unit(root,p,2,ell),root,p,ell)
            assert target % p == two % p == (j*quotient) % p
            # The half product of g, squared, is primary. Build its radicand using g^p.
            radicand = monomial(p,0)
            for i in range(1,(p+1)//2):
                g = [u*v for v in monomial(p,j*pow(i,-1,p))]
                g[0] += 1-u
                radicand = product(radicand,power(g,2*p))
            assert recover_trace_phase(p,norm,radicand) == two % p
            values.add(two % p)
            tests += 1
        assert values == set(range(1,p))
        assert recover_trace_phase(p,1,monomial(p,0)) == 0
        tests += 1
    return tests


def check_folded_jacobi():
    tests = 0
    for p,ell in [(5,11),(7,29),(11,23),(13,53),(17,103)]:
        gen = int(primitive_root(ell))
        root = pow(gen,(ell-1)//p,ell)
        chars = {pow(gen,k,ell): k % p for k in range(ell-1)}
        jac = []
        for k in range(1,p-1):
            coeff = [0]*p
            for x in range(2,ell):
                coeff[(k*chars[x]+chars[(1-x) % ell]) % p] += 1
            jac.append([v-coeff[-1] for v in coeff[:-1]])
        for q in primerange(2,p):
            value = monomial(p,0)
            for factor in jac[:q-1]:
                value = product(value,factor)
            square = product(value,value)
            expected = monomial(p,-2*q*chars[q])
            assert all((a-b) % q == 0 for a,b in zip(square,expected))
            for i in range(1,p):
                count = sum(i + i*k % p < p for k in range(1,q))
                assert count == q-1-q*i//p
            conjugate = [0]*(p-1)
            for i,coef in enumerate(value):
                for j,v in enumerate(monomial(p,-i)):
                    conjugate[j] += coef*v
            assert product(value,conjugate) == [ell**(q-1)]+[0]*(p-2)
            tests += 1
    return tests


def check_quadratic_phases():
    count = 0
    for p in [5,7,11,13,17,31,37,1093,3511]:
        m = (p-1)//2
        # Split auxiliary evaluations verify the half product, signed Gauss sum, and trace rows.
        js = [pow(i,-1,p) for i in range(1,m+1)]
        S = sum(js) % p
        assert (S+2*((pow(2,p-1,p*p)-1)//p)) % p == 0
        ell = next(t*p+1 for t in range(2,2000,2) if isprime(t*p+1))
        w = pow(int(primitive_root(ell)), (ell-1)//p, ell)
        char = [0]+[1 if pow(t,m,p) == 1 else -1 for t in range(1,p)]
        pstar = (-1)**m*p
        gauss = sum(char[t]*pow(w,t,ell) for t in range(1,p)) % ell
        assert gauss**2 % ell == pstar % ell
        half = pow(w,-S,ell)
        for j in js:
            half = half*(pow(w,j,ell)-1) % ell
        assert half**2 % ell == pstar*pow(w,-S,ell) % ell
        if not S:
            assert half in (gauss, -gauss % ell)
        assert sum(range(1,m+1)) % p and sum(t for t in range(1,p) if char[t] == 1) % p == 0
        for offset in [0,1,3]:
            for t in [0,1,3,p-1]:
                tr = sum(char[s]*gauss*pow(w,s*(offset-t),ell) for s in range(1,p)) % ell
                assert tr == p*char[(t-offset) % p] % ell
                count += 1
    return count


def check_next_digit():
    for p, b in [(1093,487),(3511,51)]:
        e = p-1
        f = int(n_order(2,p))
        assert (pow(2,e,p**3)-1)//(p*p) == b
        digit = (pow(2,f,p**3)-1)//(p*p)
        for d in range(p):
            assert d*b*pow(2,-1,p) % p == d*digit*(e//f)*pow(2,-1,p) % p
    return 1093+3511


if __name__ == '__main__':
    print('Oriented reciprocity (comparisons, nonzero):', check_orders())
    print('Principal ideals with residues, dyadic phases and recovered traces:', check_principal_ideals())
    print('Next-digit phase comparisons:', check_next_digit())
    print('Multi-variable Jacobi sums:', check_folded_jacobi())
    print('Quadratic trace rows:', check_quadratic_phases())
