"""Finite checks for multi-prime Jacobi comparisons. All local points are test inputs."""
from fractions import Fraction
from itertools import combinations_with_replacement
from flint import fmpz_mod_poly_ctx
from sympy import divisors, n_order, primerange, primitive_root


def cosets(p, group):
    remaining = set(range(1,p))
    classes = {}
    while remaining:
        a = min(remaining)
        orbit = {a*d % p for d in group}
        classes.update({i: a for i in orbit})
        remaining -= orbit
    return classes


def test_local(p, ell, nu):
    k = 2
    precision = 2*k+1
    modulus = ell**precision
    f = int(n_order(ell,p))
    assert pow(ell,f,p*p) == 1 and f > 1
    ff = fmpz_mod_poly_ctx(ell)
    polynomial = ff([int(i % p == 0) for i in range(p*(p-1)+1)])
    factor = polynomial.factor()[1][0][0]
    assert factor.degree() == f
    ring = fmpz_mod_poly_ctx(modulus)
    defining = ring([int(x) for x in factor.coeffs()])

    def pw(x,n):
        return x.pow_mod(n,defining)

    period = (ell**f-1)*ell**(precision-1)

    def inv(x):
        return pw(x,period-1)

    def divisible(x,k):
        return all(int(t) % ell**k == 0 for t in x.coeffs())

    w = pw(ring.gen(), (ell**f)**precision)
    assert pw(w,p*p) == 1 and pw(w,p) != 1
    xi = [pw(w,p*i) for i in range(p)]
    m = (p-1)//2
    chi = {i:(1 if pow(i,m,p)==1 else -1) for i in range(1,p)}
    gauss = sum((chi[i]*xi[i] for i in chi),ring.zero())
    assert pw(gauss,2) == ((-1)**m*p) % modulus
    js = [pow(i,-1,p) for i in range(1,m+1)]
    r = 2 if nu else 0
    group = {pow(ell,i,p) for i in range(f)}
    signed = group | {-i % p for i in group}
    tags = cosets(p,signed)
    lift = {d:pow(d,p,p*p) for d in chi}
    def branches(q, js_used):
        weight = (q-1)*nu
        kappa = ((pow(2,-1,p)-r)*sum(js_used) % p) if nu else 0
        base = xi[-r*sum(js_used) % p]
        for j in js_used:
            base = base*(xi[j]-1) % defining if nu else -base
        base = base*inv(pw(gauss,weight)*xi[kappa] % defining) % defining
        assert base.degree() <= 0
        rational = int(base[0])*pow(((-1)**m*p) % modulus,-m*weight,modulus) % modulus
        b = pow(rational,pow(p,-1,(ell-1)*ell**(precision-1)),modulus)
        Y = {}
        for d in chi:
            val = xi[-r*sum(js_used)*d % p]
            for j in js_used:
                root = xi[d*j % p]
                lin = root-1+ell**k
                if not nu:
                    lin = lin*inv(1-root) % defining
                val = val*lin % defining
            start = b*pw(chi[d]*gauss,weight)*pw(w,(kappa*lift[d]+p*d*tags[d]) % (p*p)) % defining
            ratio = val*inv(pw(start,p)) % defining
            assert divisible(ratio-1,k)
            Y[d] = start*pw(ratio,pow(p,-1,ell**precision)) % defining
            assert pw(Y[d],p) == val
        return Y, kappa

    Y,kap = branches(2,js)
    js3 = [pow(i,-1,p) for i in chi for _ in range(2-3*i//p)]
    Y3,kap3 = branches(3,js3)
    shift = (kap*((3-lift[3])//p)) % p
    assert shift == kap3*((2-lift[2])//p) % p
    checked = 0
    for row, degree in [(Y,3),(Y3,2)]:
        if degree not in signed:
            continue
        values = {d:xi[-shift*d%p]*pw(row[d],degree)*inv(row[d*degree%p]) % defining for d in chi}
        assert all(divisible(z-values[1],k) for z in values.values())
        traces = [values[d]+values[-d%p] for d in chi]
        assert all(divisible(z-traces[0],2*k) for z in traces)
        checked += 1

    norms = [Y[d]*Y[-d%p] % defining for d in chi]
    assert all(t == norms[0] for t in norms)
    pairs = {}
    count = twists = 0
    for a,b0 in combinations_with_replacement(sorted(signed),2):
        key = (a+b0) % p
        if not key:
            continue
        for c,d in pairs.setdefault(key,[]):
            angle = kap*((lift[a]+lift[b0]-lift[c]-lift[d])//p) % p
            sign = (chi[a]*chi[b0]*chi[c]*chi[d])**nu
            left = Y[a]*Y[b0] % defining
            right = Y[c]*Y[d] % defining
            assert divisible((left-sign*xi[angle]*right) % defining,k)
            count += 1
            twists += not divisible(left-right,k)
        pairs[key].append((a,b0))
    triples = tight = 0
    for a,b0 in combinations_with_replacement(sorted(signed),2):
        c = (-a-b0)%p
        if c < b0 or c not in signed:
            continue
        shift = -kap*((lift[a]+lift[b0]+lift[c])//p) % p
        values = {d:xi[d*shift%p]*Y[d*a%p]*Y[d*b0%p]*Y[d*c%p] % defining for d in chi}
        real = {d:(chi[d]**nu)*(values[d]+chi[p-1]**nu*values[-d%p]) for d in chi}
        assert all(divisible(real[d]-real[1],2*k) for d in chi)
        tight += any(not divisible(real[d]-real[1],2*k+1) for d in chi)
        triples += 1
    return count,twists,triples,tight,len(set(tags.values())),checked


def test_subgroups():
    tested = sumfree = equalfree = 0
    for p in primerange(5,400):
        gen = int(primitive_root(p))
        half = {pow(i,-1,p) for i in range(1,(p+1)//2)}
        for order in divisors(p-1):
            H = {pow(gen,j*(p-1)//order,p) for j in range(order)}
            pairs = {}
            collision = False
            for h in H:
                if (1+h) % p == 0:
                    continue
                # (1+h)^|H| labels the H-coset of the sum 1+h.
                key = pow(1+h,order,p)
                if key in pairs and h not in (pairs[key],pow(pairs[key],-1,p)):
                    collision = True
                    break
                pairs[key] = h
            if not collision:
                assert (order**2//2 if order % 2 == 0 else order*(order-1)) <= p-1
                equalfree += 1
            sums = {(1+h) % p for h in H}
            if H.isdisjoint(sums):
                sumfree += 1
            elif -1 % p in H:
                # Verify at least one zero-sum triple, and how its valuations transform.
                a = next(h for h in H if (1+h)%p in H)
                ds = [1,a,(-1-a)%p]
                vals = [sum(d*t%p in half for d in ds) for t in range(1,p)]
                if p>=11 or ds.count(1)>=2:
                    square = pow(gen,2,p)
                    assert any(vals[t-1] != vals[t*square%p-1] for t in range(1,p))
            tested += 1
    return tested, equalfree, sumfree


def test_mixed_jacobi():
    # Actual Jacobi sums at split primes, evaluated integrally in Z[zeta_p].
    from verify_fermat_circular_cancellation import product, power
    tests = 0
    for p,ell in [(5,11),(7,29),(11,23),(13,53),(17,103),(37,149)]:
        gen = int(primitive_root(ell))
        logs = {pow(gen,i,ell):i % p for i in range(ell-1)}
        def jac(k):
            row = [0]*p
            for x in range(2,ell):
                row[(k*logs[x]+logs[(1-x)%ell])%p] += 1
            return [v-row[-1] for v in row[:-1]]
        def act(value,d):
            result = [0]*p
            for i,v in enumerate(value):
                result[i*d%p] += v
            return [v-result[-1] for v in result[:-1]]
        for j in range(1,p):
            Y = act(jac(1),j)
            Y3 = product(Y,act(jac(2),j))
            lhs = product(power(Y,3),act(Y3,2))
            rhs = product(power(Y3,2),act(Y,3))
            assert lhs == rhs
            W = product(power(Y,3),act(Y,-3))
            assert all((x-y) % 6 == 0 for x,y in zip(W,[ell]+[0]*(p-2)))
            assert product(W,act(W,-1)) == [ell**4]+[0]*(p-2)
            tests += 1
    return tests


def test_denominators():
    count = 0
    for p in primerange(5,600):
        e = p-1
        row = {i:3*int(2*i<p)-int(2*(3*i%p)<p) for i in range(1,p)}
        assert all(v+row[p-i] == 2 for i,v in row.items())
        E = {i for i,v in row.items() if min(v,2-v) < 0}
        m = 2*(p//3-p//6)
        assert len(E) == m
        bound = 2*((2*m-Fraction(m*(m-2),e-2))//2)
        sizes = [len(E | {i*d%p for i in E}) for d in range(2,p-1)]
        assert min(sizes) <= bound <= e
        assert sum(sizes) == (e-2)*2*m-m*(m-2)
        if p==37:
            assert Fraction(1,2)+Fraction(bound,2*e) == Fraction(7,9)
        count += 1
    return count


def test_small_local(p, q):
    # Model of the factor (x+zeta*y)/(1-zeta), y=1 and x+y=q^p.
    k = p
    modulus = q**(2*k+1)
    ring = fmpz_mod_poly_ctx(modulus)
    pol = ring([1]*p)
    X = ring.gen()
    xi = [X.pow_mod(i,pol) for i in range(p)]
    invp = pow(p,-1,modulus)
    n = [0]+[q-1-q*i//p for i in range(1,p)]
    power = ring.one()
    for i in range(1,p):
        d = pow(i,-1,p)
        z = sum((a*xi[a*d%p] for a in range(1,p)),ring.zero())
        lin = 1+q**k*invp*z
        power = power*lin.pow_mod(n[i],pol) % pol
    # power is rationally normalized and is 1 mod q^k; pick a common nonzero phase.
    inverse_exponent = pow(p,-1,q**(2*k+1))
    J = xi[1]*power.pow_mod(inverse_exponent,pol) % pol
    assert J.pow_mod(p,pol) == power
    def act(a,i):
        return a.compose_mod(xi[i%p],pol)
    def close(a,exp):
        return all(int(v) % q**exp == 0 for v in a.coeffs())
    degree = 5-q
    # Use the conjugate for the inverse, omitting its rational norm denominator.
    W = J.pow_mod(degree,pol)*act(J,-degree) % pol
    assert close(act(W,2)-W,k)
    real = W+act(W,-1)
    assert all(close(act(real,i)-real,2*k) for i in range(1,p))
    T = xi[-1]*J % pol
    other = T+act(T,-1)
    assert all(close(act(other,i)-other,2*k) for i in range(1,p))


def test_split_local(p):
    # Choose a fully split rational prime with p a p-th power in its residue field.
    ell = next(q for q in primerange(p*p+1,200000) if (q-1) % (p*p)==0 and pow(p,(q-1)//p,q)==1)
    for j in (1,2):
        mod = ell**(p*j+2)
        z = ell**j
        y = -(1-z**p*pow(p,-1,mod)) % mod
        assert (1+y**p-z**p) % mod == 0
        assert (1+y) % ell**(p*j)==0
        assert (1+y)//ell**(p*j) % ell == pow(p,-1,ell)
    return ell


def test_wild(p):
    # Use the true principal p-adic branch in the cyclotomic ring; y=1, x=p^k-1.
    k = 3*p-1
    precision = k+2
    mod = p**precision
    R = fmpz_mod_poly_ctx(mod)
    pol = R([1]*p)
    xi = R.gen()
    m = (p-1)//2
    roots = [xi.pow_mod(j,pol) for j in range(p)]
    # (1-z)^-1 = -sum(i*z^i)/p at a primitive pth root.
    Js = [pow(i,-1,p) for i in range(1,m+1)]
    s = p**k
    samples = 0
    for a,b,c,d in [(1,3,2,2),(1,4,2,3),(1,p-2,2,p-3)]:
        if (a+b)%p==0 or sorted([a,b]) == sorted([c,d]):
            continue
        def get_root(t):
            inverse_sum = sum((i*roots[t*j*i%p] for j in Js for i in range(1,p)),R.zero())
            # Y_t=1+(s/p^2)*sum_{i,j} i xi^(tji), with the next term beyond precision.
            y = 1+(s//(p*p))*inverse_sum
            actual = R.one()
            for j in Js:
                z = sum((i*roots[t*j*i%p] for i in range(1,p)),R.zero())
                actual = actual*(1+(s//p)*z) % pol
            assert y.pow_mod(p,pol) == actual
            return y
        delta = (get_root(a)*get_root(b)-get_root(c)*get_root(d)) % pol
        coeff = [int(t) for t in delta.coeffs()]
        assert all(t % p**(k-2) == 0 for t in coeff)
        reduced = [t//p**(k-2) % p for t in coeff]
        small = fmpz_mod_poly_ctx(p)
        # Exact ramified valuation (p-1)(k-1)-1: remaining multiplicity is p-2.
        f = small(reduced)
        for j in range(p-2):
            f,rem = divmod(f,small.gen()-1)
            assert rem.is_zero()
        assert f(1) != 0
        samples += 1
    return samples


if __name__ == '__main__':
    print('Finite rings (comparisons, nontrivial twists, triples, sharp doubles, cosets, mixed expressions)')
    for p,ell in [(5,7),(7,67),(11,3),(13,23),(13,191),(17,179),(19,293),(31,587)]:
        for nu in [0,1]:
            print(p,ell,nu,test_local(p,ell,nu))
    print('Subgroups (total, no nonzero-sum collision, sum-free):', test_subgroups())
    print('Exact wild valuations:', sum(test_wild(p) for p in (5,7,11,13,17)))
    print('Exact mixed Jacobi identities:', test_mixed_jacobi())
    print('Denominator support and averaging bounds:', test_denominators())
    for p in (5,7,11,13,17,31):
        for q in (2,3):
            test_small_local(p,q)
    print('Uniform two- and three-adic tests: 12')
    print('Split local primes for p=5,7,11,13:', [test_split_local(p) for p in (5,7,11,13)])
