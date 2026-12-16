"""Independent arithmetic checks for the general first-case wild-symbol test."""

from math import gcd, isqrt

from flint import nmod_poly, nmod_mat
from sympy import bernoulli, divisors, isprime, n_order, primerange, primitive_root

from verify_first_case_paired_reciprocity import direct_symbol


def quotient(x,p):
    return (pow(x,p-1,p*p)-1)//p


def symbol_table(p):
    qpoly = nmod_poly([0]+[quotient(j,p) for j in range(1,p)],p)
    logpoly = nmod_poly([0]+[pow(j,-1,p) for j in range(1,p)],p)
    result = {}
    for k in range(1,p-1):
        t = -pow(k,-1,p) % p
        inv = pow(1-t,-1,p)
        result[k] = (-int(qpoly(t))*inv+t*int(logpoly(t))*inv*inv) % p
    return result


def verify_local(p):
    coefficients = [0,1]
    for _ in range(1,p):
        new = [0]*(len(coefficients)+1)
        for j in range(1,len(coefficients)):
            new[j] += j*coefficients[j]
            new[j+1] -= j*coefficients[j]
        coefficients = [c % (p*p) for c in new]
    poly = nmod_poly(coefficients,p*p)
    table = symbol_table(p)
    for h in range(p*p):
        val = int(poly(h))
        assert val % p == 0
        m = h % p
        base = direct_symbol(p,m,1-m,p) if m else 0
        assert val//p == (base + (h-m)//p) % p
    for k,computed in table.items():
        h = pow(1+pow(k,p,p*p),-1,p*p)
        assert int(poly(h))//p == computed


def check_jacobi(p):
    generator = int(primitive_root(p))
    table = symbol_table(p)
    rows_checked = 0
    factorial, harmonic = 1,0
    digits = [0]
    for j in range(1,p):
        factorial=factorial*j%(p*p)
        harmonic=(harmonic+pow(j,-1,p))%p
        digits.append((quotient(factorial,p)-j*harmonic)%p)
    for n in divisors(p-1):
        if n <= 2:
            continue
        m = (p-1)//n
        k = pow(generator,m,p)
        units = [j for j in range(1,n) if gcd(j,n)==1]
        h = {j: pow(1+pow(k,j,p),-1,p) for j in units}
        direct = {j: table[pow(k,j,p)] for j in units}
        # At the chosen split prime, the character of x is Teich(x)^m.
        powers = {j: [pow(x,p*m*j,p*p) for x in range(p)] for j in range(1,n)}
        def jac(r,s):
            return sum(powers[r][x]*powers[s][(1-x)%p] for x in range(2,p)) % (p*p)
        matrix = []
        half = [j for j in units if j<n-j]
        for r in range(1,n):
            for s in range(r,n):
                if (r+s)%n == 0:
                    continue
                left, right, row = 0,0,{}
                for j in units:
                    a,b = j*r%n,j*s%n
                    nonunit = a+b<n
                    value = jac(a,b)
                    assert (value%p==0) == nonunit
                    unit_q = -quotient(jac(n-a,n-b),p) if nonunit else quotient(value,p)
                    if not nonunit:
                        t=p-1-a*m
                        assert unit_q%p == (digits[b*m]-digits[t]-digits[b*m-t])%p
                    left += int(nonunit)*direct[j]
                    right += h[j]*unit_q
                    row[j] = int(nonunit)
                assert (left-right)%p == 0
                matrix.append([row[j]-row[n-j] for j in half])
                rows_checked += 1
        assert nmod_mat(matrix,p).rank() == len(half)
    return rows_checked


def verify_defect():
    n,p = 241,2359873
    assert isprime(n) and isprime(p) and (p-1)%n == 0 and n_order(7,n) == n-1
    coeff = [pow(7,j,n) for j in range(n-1)]
    x = nmod_poly([0,1],p)
    assert (x**120+1).gcd(nmod_poly(coeff,p)) == x+1769216


def check_quintic():
    survivors = {5:[],10:[]}
    count=0
    for p in primerange(11,20001):
        if p%5!=1:
            continue
        count+=1
        m=(p-1)//5
        # Differentiate prod(j+Z) at Z=0 to avoid individual modular inverses.
        factorial,derivative=1,0
        digits={}
        for j in range(1,p):
            if j<=2*m:
                derivative=(j*derivative+factorial)%p
            factorial=factorial*j%(p*p)
            if j in (m,2*m,p-1):
                harmonic=derivative*pow(factorial,-1,p) if j!=p-1 else 0
                digits[j]=(quotient(factorial,p)-j*harmonic)%p
        x=(digits[2*m]-2*digits[m])%p
        y=(digits[p-1]-2*digits[2*m]-digits[m])%p
        for n,sign in ((5,-1),(10,1)):
            zero = (x*x+sign*x*y-y*y)%p==0
            if zero:
                survivors[n].append((p,x,y))
            if p<=200 or zero:
                table=symbol_table(p)
                k=pow(int(primitive_root(p)),(p-1)//n,p)
                roots=[pow(k,j,p) for j in range(1,n) if gcd(j,n)==1]
                assert zero == any(table[z]==0 for z in roots)
                for z in roots:
                    l=z if n==5 else (-z)%p
                    c=1+l+pow(l,-1,p)
                    assert (table[z]==0) == ((x+sign*c*y)%p==0)
    assert count==563 and survivors=={5:[(11,10,4),(811,167,621)],10:[(131,27,96)]}


def check_lucas():
    for p in primerange(11,160):
        for n,P in ((5,3),(12,4)):
            if (p-1)%n:
                continue
            mod=p**7
            k=pow(int(primitive_root(p)),(p-1)//n,p)
            k=pow(k,p**6,mod)
            C= (1+k)**2*pow(k,-1,mod)%mod
            u0,u1=0,1
            for _ in range(p-1):
                u0,u1=u1,(P*u1-u0)%mod
            T=(1+k-pow(1+k,p**6,mod))%mod
            assert gcd(T,mod)==gcd(u0,mod)
            assert (u0*(C-pow(C,-1,mod))-(pow(C,p-1,mod)-pow(C,1-p,mod)))%mod==0
    for n,D,trace,unit_trace in ((8,2,4,6),(10,5,5,3)):
        for p in primerange(7,200):
            if (p-1)%n:
                continue
            modulus = p**5
            k = pow(int(primitive_root(p)),(p-1)//n,p)
            k = pow(k,p**4,modulus)
            c = (1+k)**2*pow(k,-1,modulus)%modulus
            unit = c*c*pow(D,-1,modulus)%modulus
            assert (c*c-trace*c+D)%modulus==0
            assert (unit*unit-unit_trace*unit+1)%modulus==0
            triangle = (1+k-pow(1+k,p**4,modulus))%modulus
            difference = (pow(unit*D,p-1,modulus)-1)%modulus
            assert gcd(triangle,modulus)==gcd(difference,modulus)


def quadratic_checks(limit):
    primes = [p for p in primerange(5,limit+1) if p%8==1 or p%12==1]
    wanted = set(primes)
    quotients = {}
    for d in (1,2,3,6):
        data = {}
        for a in range(1,isqrt(limit)+1):
            for b in range(1,isqrt((limit-a*a)//d)+1):
                p = a*a+d*b*b
                if p not in wanted:
                    continue
                trace = 2*a
                v = (quotient(trace,p)+pow(trace,-2,p)) % p
                if p in data:
                    assert data[p]==v
                data[p]=v
        quotients[d]=data
    counts = []
    for n in (8,12,24):
        candidates = [p for p in primes if (p-1)%n==0]
        counts.append(len(candidates))
        for p in candidates:
            v1 = quotients[1][p]
            if n==8:
                norm = v1**2-2*quotients[2][p]**2
            elif n==12:
                norm = 4*v1**2-3*quotients[3][p]**2
            else:
                a,b,c,d = -2*v1,quotients[2][p],-quotients[3][p],quotients[6][p]
                norm = (a*a+2*b*b-3*c*c-6*d*d)**2-2*(2*a*b-6*c*d)**2
            assert norm%p
            if p <= 350:
                table = symbol_table(p)
                k = pow(int(primitive_root(p)),(p-1)//n,p)
                for j in range(1,n):
                    if gcd(j,n)!=1:
                        continue
                    z = pow(k,j,p)
                    i = pow(z,n//4,p)
                    if n==8:
                        raw = -i*v1 + (z+z**3)*quotients[2][p]
                    elif n==12:
                        raw = 2*i*v1 - (1+2*z**4)*quotients[3][p]
                    else:
                        d2,d3 = z**3+z**9,1+2*z**8
                        raw = (-2*i*v1+d2*quotients[2][p]-d3*quotients[3][p]
                               +d2*d3*pow(i,-1,p)*quotients[6][p])
                    assert table[z]==raw%p
    assert counts == [19552,19564,9732]
    return counts


def check_quadratic_class_quotient():
    signs = {5: (0,1,-1,-1,1), 8: (0,1,0,-1,0,-1,0,1)}
    for f,p,c,expected in ((5,11,2,2),(5,811,2,671),(5,131,2,6),(8,31,3,0)):
        modulus = f*p
        value = sum((c*a//modulus)*signs[f][a%f]*pow(a,-1,p)
                    for a in range(1,modulus) if gcd(a,modulus)==1)
        assert value%p==expected
    u,v=0,1
    for _ in range(30):
        u,v=v,(6*v-u)%(31**2)
    assert u==0


def check_fourier():
    for p in primerange(5,100):
        # Check the discrete Fourier coefficients without assuming any Fermat congruence.
        q = [0]+[quotient(j,p) for j in range(1,p)]
        for m in range(2,p-2,2):
            value = bernoulli(m)/m
            predicted = int(value.p)*pow(int(value.q),-1,p)
            actual = -sum(pow(j,m,p)*q[j] for j in range(1,p))
            assert (predicted-actual)%p == 0
        assert all((q[p-j]-q[j]-pow(j,-1,p))%p==0 for j in range(1,p))


def irregular_survivor():
    p = 489061
    assert isprime(p) and quotient(2,p)
    k = pow(int(primitive_root(p)),(p-1)//3,p)
    for t in {(-k)%p,(-k*k)%p}:
        assert sum(quotient(j,p)*pow(t,j,p) for j in range(1,p))%p == 0
        assert (t*t-t+1)%p==0 and t*(1+t)%p!=0
        mod = p**4
        assert (pow(t,p**3,mod)+pow((1-t)%p,p**3,mod)-1)%mod == 0
    # Independent coefficients of X/(exp(X)-1) in the two required weights.
    index = p-3
    fac = 1
    for j in range(1,index+2):
        fac = fac*j%p
    inv = pow(fac,-1,p)
    coeff = [0]*(index+1)
    for j in range(index,-1,-1):
        coeff[j]=inv
        inv=inv*(j+1)%p
    series = nmod_poly(coeff,p).inverse_series_trunc(index+1)
    assert series[165526]==0
    assert int(series[index])*fac*pow(index+1,-1,p)%p == 122904


if __name__ == "__main__":
    for p in (5,7,11,13,17,19):
        verify_local(p)
    rows = sum(check_jacobi(p) for p in (7,11,13,17,19,29,31,41))
    verify_defect()
    print(f"Local polynomial verified modulo p^2 and {rows} Jacobi rows verified; rank defect confirmed.")
    print("Quadratic tests through one million:",quadratic_checks(10**6))
    check_quintic()
    check_lucas()
    check_quadratic_class_quotient()
    check_fourier()
    print("Verified the quintic factorial tests on 563 split primes and both Lucas identities.")
    irregular_survivor()
    print("Verified the weight decomposition and both Bernoulli residues at p=489061.")
