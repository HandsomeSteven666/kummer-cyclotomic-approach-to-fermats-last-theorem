"""Independent local power sums, rational jets, and grid interpolation checks."""

from math import factorial
from itertools import combinations, product
import sympy as sp
from sympy.polys.matrices import DomainMatrix


def val(x,q):
    assert x
    k = 0
    while x % q == 0:
        x //= q
        k += 1
    return k


def hensel_root(a, poly, deriv, q, prec):
    for j in range(1,prec):
        qj = q**j
        a -= (poly(a, q*qj)//qj*pow(deriv(a),-1,q) % q)*qj
    return a % (q**prec)


def power_sums():
    checks = 0
    prec = 11
    for p, q in product((59,61,97,127,191), (3,7,13,19,31)):
        mod = q**prec
        rho = 1
        if q > 3:
            seed = pow(int(sp.primitive_root(q)),(q-1)//3,q)
            rho = hensel_root(seed, lambda x,M:(x*x+x+1)%M, lambda x:2*x+1,q,prec)
        for k in (1,2) if q > 3 else (1,):
            b = rho*rho*(1+q**k) % mod
            a = hensel_root(rho%q,lambda x,M:(pow(x,p,M)+pow(b,p,M)+1)%M,
                            lambda x:p*pow(x,p-1,q),q,prec)
            pp = a*b+b+a
            s = a+b+1
            assert min(val(s,q),val(pp,q)) == k
            if p%3 == 2:
                assert val(s*s-3*pp,q) == 2*k+(val(p-1,q) if q>3 else 0)
            cubic = (p+1)*s*s-6*pp if p%3 == 2 else 6*a*b*s+(p-1)*pp*pp
            assert cubic % q**(5*k+(q==3)) == 0
            for m in list(range(-9,15))+[p+3*q**2,p-3*q**3,3*p,q*q,2-p]:
                if m in (0,p):
                    continue
                out = (pow(a,m,mod)+pow(b,m,mod)+1) % mod
                if q == 3:
                    expected = 1+val(m-p,q)
                elif m%3 == 0:
                    expected = 0
                elif (m-p)%3:
                    expected = k+val(m,q)
                else:
                    expected = 2*k+val(m,q)+val(m-p,q)
                assert expected < prec and val(out,q) == expected
                checks += 1
    return checks


F = sp.QQ.cyclotomic_field(3)
rho = F.unit


def multiply(a,b):
    return [sum((a[h]*b[k-h] for h in range(k+1)),F.zero) for k in range(len(a))]


def power_one(a,r):
    """Generalized power in the truncated series ring with constant term one."""
    assert a[0] == F.one
    y = [F.one]
    for k in range(1,len(a)):
        # A Y' = r A' Y.
        y.append(sum(((r*h-k+h)*a[h]*y[k-h] for h in range(1,k+1)),F.zero)/k)
    return y


def implicit_coefficients(p,N):
    # Build the first coefficients of the Fourier equation independently.
    w = [F.zero]*(N+1)
    for k in range(2,N+1):
        w_powers = [[F.one]+[F.zero]*N]
        for j in range(k):
            w_powers.append(multiply(w_powers[-1],w))
        coef = F.zero
        for i in range(k+1):
            for j in range(k-i+1):
                if i+j == 0 or (p-i-2*j) % 3:
                    continue
                a,b = (i,j) if p%3 == 2 else (j,i)
                weight = sp.QQ(factorial(p),p*factorial(p-i-j)*factorial(i)*factorial(j))
                coef += F.convert(weight)*w_powers[b][k-a]
        w[k] = -coef
    assert w[2] == F.convert(sp.QQ(1-p,2))
    return w


def at_p(x,p,root=None):
    coeffs = []
    for key in ((0,),(1,)):
        c = sp.QQ.to_sympy(x.to_dict().get(key,sp.QQ.zero))
        coeffs.append(int(c.p)*pow(int(c.q),-1,p) % p)
    if root is None:
        return tuple(coeffs)
    return (coeffs[0]+root*coeffs[1]) % p


def interpolation_residuals(nodes,readings,t):
    dd = readings[:t]
    for k in range(1,t):
        for z in range(t-1,k-1,-1):
            dd[z] = (dd[z]-dd[z-1])/(nodes[z]-nodes[z-k])
    residuals = []
    for node,actual in zip(nodes,readings):
        v = dd[-1]
        for k in range(t-2,-1,-1):
            v = dd[k]+(node-nodes[k])*v
        residuals.append(actual-v)
    return residuals


def check_local_form(p,n,t,grid,columns,weights):
    checks = 0
    for q,k in product((7,13),(1,2)):
        assert (q-1)%p
        prec = max(t*k,2*(k+val(p-1,q)))+k+2
        mod = q**prec
        seed = pow(int(sp.primitive_root(q)),(q-1)//3,q)
        root = hensel_root(seed,lambda x,M:(x*x+x+1)%M,lambda x:2*x+1,q,prec)
        b = root*root*(1+q**k) % mod
        a = hensel_root(root%q,lambda x,M:(pow(x,p,M)+pow(b,p,M)+1)%M,
                        lambda x:p*pow(x,p-1,q),q,prec)
        S,P = a+b+1,a*b+a+b
        values = [(S*c-P)//q**k for c in (a,b,1)]
        assert all((S*c-P) % q**k == 0 for c in (a,b,1))
        base = mod//q**k
        exponent = pow(n,-1,(q-1)*(base//q))
        u,v = [pow(v*pow(values[2],-1,base),exponent,base) for v in values[:2]]
        other_side = (2 if p%3==1 else 1)*(k+val(p-1,q))
        for emb,required in [(root,t*k),(root**2,other_side)]:
            z = sum(at_p(c,base,emb)*pow(u,grid[i][0],base)*pow(v,grid[i][1],base)
                    for c,i in zip(weights,columns))
            assert z % q**required == 0
            checks += 1
    return checks


def wild_checks(p,n,d,check_forms=False):
    t = d*(d+1)//2
    w = implicit_coefficients(p,t)
    beta, slope, f = [], [], []
    for eta in (rho,rho**2,F.one):
        b = eta if p%3 == 2 else F.one
        beta.append(b**(n % 3))
        s = [(eta**(-1)*w[k] + w[k+1] if p%3 == 2
              else eta*w[k+1]+eta**(-1)*w[k]) for k in range(t)]
        s[0] = b
        f.append([z/b for z in s])
        slope.append((eta**(-1)-1)/2 if p%3 == 2 else (eta-1)/2)
    grid = [(i,j) for i in range(d+1) for j in range(d-i+1)]
    nodes, readings, inverse_character, jets = [], [], [], []
    comparisons = 0
    for i,j in grid:
        b = beta[0]**i*beta[1]**j
        s = multiply(power_one(f[0],sp.QQ(i,n)),power_one(f[1],sp.QQ(j,n)))
        s = multiply(s,power_one(f[2],sp.QQ(-i-j,n)))
        node = slope[0]*i+slope[1]*j
        jets.append([b*s[k]*factorial(k)*n**k for k in range(t)])
        for k in range(t):
            assert at_p(b*(s[k]*factorial(k)*n**k-node**k),p) == (0,0)
            comparisons += 1
        nodes.append(node)
        readings.append(F.one/b if p%3 == 2 else F.convert((4*i+5*j)**2)) # (1,2,-3)
        inverse_character.append(F.one/b)
    residuals = interpolation_residuals(nodes,readings,t)
    roots = [None] if p%3==2 else [r for r in range(2,p) if (r*r+r+1)%p==0]
    forms = 0
    for root in roots:
        extra = range(t,len(grid))
        def nonzero(y):
            return at_p(y,p,root) != at_p(F.zero,p,root)
        rows = list(zip(*jets))
        constraint = inverse_character if p%3 == 2 else [F.convert(i) for i,_ in grid]
        other = interpolation_residuals(nodes,[c*b for c,b in zip(constraint,inverse_character)],t)
        i,j = next((i,j) for i,j in combinations(extra,2)
                   if nonzero(other[i]*residuals[j]-other[j]*residuals[i]))
        columns = list(range(t))+[i,j]
        rows.append(constraint)
        if check_forms:
            m = len(rows)
            weights = []
            for i in range(m+1):
                minor = [[row[c] for c in columns[:i]+columns[i+1:]] for row in rows]
                weights.append((-1)**i * DomainMatrix(minor,(m,m),F).det())
            assert all(sum((r[j]*w for j,w in zip(columns,weights)),F.zero)==F.zero for r in rows)
            if p%3 == 1:
                root5 = hensel_root(root,lambda x,M:(x*x+x+1)%M,lambda x:2*x+1,p,5)
                u,v = 1+4*p*p+p**3,1+5*p*p+2*p**3
                evaluation = sum(at_p(w,p**5,root5)*pow(u,grid[c][0],p**5)*pow(v,grid[c][1],p**5)
                                 for c,w in zip(columns,weights))
                assert val(evaluation,p)==4
            forms += check_local_form(p,n,t,grid,columns,weights)
    return comparisons,forms


def check_six_root_orders():
    """Test simultaneous orders, full prime powers and reduction of the five columns."""
    checks = 0
    for p in (7, 11, 13):
        twist = 1 if p % 3 == 1 else 6
        for n in (p, p * p):
            ell = 6 * n + 1
            while not sp.isprime(ell):
                ell += 6 * n
            modulus = ell**3
            phi = (ell - 1) * ell**2
            generator = int(sp.primitive_root(modulus))
            zeta = pow(generator, phi // n, modulus)
            sixth = pow(generator, phi // 6, modulus)
            rows = []
            for swap in range(5):
                labels = [1, 2, 3, 4, 5, 0]
                labels[0], labels[swap] = labels[swap], labels[0]
                roots = [2 * pow(zeta, label, modulus) *
                         (pow(sixth, i, modulus) if twist == 6 else 1) % modulus
                         for i, label in enumerate(labels)]
                rows.append([twist * label % n for label in labels[:5]])
                assert len({pow(root, twist * n, modulus) for root in roots}) == 1
                for left, right in combinations(roots, 2):
                    ratio = left * pow(right, -1, ell) % ell
                    assert int(sp.n_order(pow(ratio, twist, ell), ell)) == n
                    checks += 1
                # A relation imposed only on the last p-th roots also lifts modulo ell cubed.
                first, second = labels[:2]
                left = pow(roots[0], twist * second * (n // p), modulus)
                right = pow(roots[1], twist * first * (n // p), modulus)
                adjust = pow(roots[-1], twist * abs(second-first) * (n // p), modulus)
                if second > first:
                    right = right * adjust % modulus
                else:
                    left = left * adjust % modulus
                assert left == right
            assert int(sp.Matrix(rows).det()) % p != 0
    assert not [p for p in sp.primerange(59, 191) if pow(2, p-1, p*p) == 1]
    return checks


if __name__ == "__main__":
    print("Six-root orders at shared primes:", check_six_root_orders())
    print("Exact Hensel power-sum valuations checked:",power_sums())
    reports = [wild_checks(p,p**e,d,forms) for p,e,d,forms in
               [(59,1,3,True),(61,1,3,True),(59,2,3,False),(73,1,4,False),(197,1,2,True)]]
    print("Exact rational jet coefficients against diagonal reductions:",sum(x for x,_ in reports))
    print("Cofactor polynomial at both local embeddings:",sum(y for _,y in reports))
