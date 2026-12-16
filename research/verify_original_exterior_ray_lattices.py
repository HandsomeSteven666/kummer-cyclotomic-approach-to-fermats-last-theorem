"""Check the ray lattices using direct arithmetic in the local cyclotomic ring."""
from flint import fmpz_mod_poly_ctx
from sympy import Matrix, Rational, det, diff, expand, factor, symbols


def symbolic_minors():
    x, t = symbols('x t')
    h = [1+t,-1/t,t/(1+t)]
    moment = x
    rows, harmonic = [], []
    for k in range(1,8):
        if k in [3,5,7]:
            rows.append([factor(moment.subs(x,v)) for v in h])
            harmonic.append([moment.subs(x,2),-2*diff(moment,x).subs(x,2)
                             +diff(moment,x).subs(x,Rational(1,2))/2])
        moment = expand(x*(1-x)*diff(moment,x))
    q, d = t*t+t+1, (t-1)*(t+2)*(2*t+1)
    assert factor(det(Matrix(rows))+4320*d*d*q**3/(t*(1+t))**4)==0
    sub = Matrix([[r[2]-r[1],r[0]-r[2]] for r in rows[:2]])
    assert factor(det(sub)-84*d*q**3/(t*(1+t))**3)==0
    assert 2*det(Matrix(harmonic[:2])) == -5103


def vp(a,p,cap):
    if not a:
        return cap
    n = 0
    while n<cap and a%p==0:
        a//=p
        n+=1
    return n


def local_table(p,a,b,c,precision,weights):
    n = precision
    residue = p**n
    modulus = p**(2*n+2)
    ring = fmpz_mod_poly_ctx(modulus)
    f = ring([1]*p)
    zeta = ring([0,1])
    one = ring([1])
    pinv = -ring(list(range(p))) % f   # p/(1-zeta)
    s = a+b+c
    def scalar(num,den):
        return num*pow(den,-1,modulus)%modulus
    def correction(num,den):
        assert num%p==0
        return pinv*scalar(num//p,den)
    g = [one-correction(s,x) for x in [a,b]]
    roots = [b+c*zeta,c+a*zeta]
    if c%p:
        g.append(one-correction(s,c))
        roots.append(a+b*zeta)
    else:
        depth = vp(c,p,n)
        assert (a+b)%p**depth==0
        g.append(one+(zeta**(p-1))*scalar((a+b)//p**depth,c//p**depth))
        roots.append(one+zeta*correction(a+b,a))
    teich = [0]+[pow(i,p**n,residue) for i in range(1,p)]
    def project(x):
        y = (x % f).pow_mod((p-1)*p**n,f)-one
        assert all(int(i)%p**n==0 for i in y)
        coeff = [int(y[i])//p**n*pow(p-1,-1,residue)%residue for i in range(p-1)]
        return {k:sum(coeff[r]*pow(teich[r],k,residue) for r in range(1,p-1))%residue
                for k in weights}
    rootlogs, glogs = list(map(project,roots)),list(map(project,g))
    rt = {k:[x[k] for x in rootlogs] for k in weights}
    jt = {k:[(p*glogs[i][k]-rt[k][(i+1)%3]+rt[k][(i+2)%3])%residue
             for i in range(3)] for k in weights}
    return rt,jt


def second_checks():
    for p,h in [(11,1),(11,2),(13,1),(17,2),(37,1),(37,2)]:
        c = p**h
        m = p*h-2
        # delta has the required valuation, and the triple can be lifted locally.
        from verify_non_cubic_kummer_branches import lift_simple
        step = p**(p*h-1)
        defect = lambda y: (1+(-1+step*y)**p+c**p)//c**p
        digit = lift_simple(-1,p,2*h+4,defect,lambda y:(-1+step*y)**(p-1))
        b = -1+step*digit
        assert (1+b**p+c**p)%p**(p*h+2*h+4)==0
        weights = list(range(1,p-1,2))
        precision = m+(p+1)*h+3
        rt,jt = local_table(p,1,b,c,precision,weights)
        for k in weights:
            last = int(k==p-2)
            factor = pow(2,k,p)
            ra,rb,rc = rt[k]
            ja,jb,jc = jt[k]
            def digit_at(x,index):
                assert x%p**index==0
                return x//p**index%p
            assert digit_at(ra,h)==p-1
            assert digit_at(rb-ra,2*h)==factor
            assert digit_at(rc,m)==last*digit%p
            assert digit_at(ja,h)==1-last
            assert digit_at(jc,2*h)==factor
            assert digit_at(ja+jb+jc,2*h)==(-last)%p
        normal_r = normal_coefficients(rt,p,precision)
        normal_j = normal_coefficients(jt,p,precision)
        for j in range(1,(p-1)//2+1):
            de = j if j%2==0 else p-j
            assert [vp(x,p,precision) for x in normal_r[j]] == [j*h,j*h,m]
            assert [vp(x,p,precision) for x in normal_j[j]] == [h,h,de*h]
            assert normal_j[j][2]//p**(de*h)%p == (
                3 if j==1 else 2*(1 if j==de else -1)*pow(de,-1,p)%p)
        if p>=13:
            rows = [rt[k]+jt[k] for k in weights]
            assert smith_mod(rows,p,precision)==[h,h,2*h,4*h,(p+1)*h,m+4*h]
            projected = pivot_block(rows,p,precision,3)[1]
            assert smith_mod(projected,p,precision-m)==[3*h,6*h,(p+1)*h]
        print('second case',p,h,'checked',len(weights),'weights')


def normal_coefficients(data,p,n):
    modulus = p**n
    return {j:[sum(2*pow(pow(j,p**n,modulus),-k,modulus)*row[i]
                   for k,row in data.items())*pow(p-1,-1,modulus)%modulus
               for i in range(3)] for j in range(1,(p+1)//2)}


def pivot_block(rows,p,n,columns):
    """Diagonalize the leading block and project the trailing columns off its span."""
    a = [line.copy() for line in rows]
    modulus = p**n
    orders = []
    for k in range(min(len(a),columns)):
        d,i,j = min((vp(a[i][j],p,n),i,j) for i in range(k,len(a))
                    for j in range(k,columns))
        if d==n:
            break
        orders.append(d)
        a[k],a[i]=a[i],a[k]
        for row in a:
            row[k],row[j] = row[j],row[k]
        unit_inverse = pow(a[k][k]//p**d,-1,modulus)
        for i in range(k+1,len(a)):
            multiplier = a[i][k]//p**d*unit_inverse
            for j in range(k+1,len(a[0])):
                a[i][j] = (a[i][j]-multiplier*a[k][j])%modulus
    return orders,[row[columns:] for row in a[len(orders):]]


def smith_mod(rows,p,n):
    return pivot_block(rows,p,n,len(rows[0]))[0]


def first_checks():
    count = 0
    for p in [11,17,37]:
        for t in range(1,p-1):
            if (t*t+t+1)%p==0:
                continue
            # Put the congruent pair first whenever the slope is harmonic.
            b = t+p**2
            a,c = 1,p**3-1-b
            if (a-c)%p==0:
                b,c = c,b
            elif (b-c)%p==0:
                a,c = c,a
            r = vp(b-a,p,30)
            v = vp(a+b+c,p,30)
            n = max(12,5*v+r+3)
            weights = list(range(1,p-1,2))
            rt,jt = local_table(p,a,b,c,n,weights)
            orig = det(Matrix([rt[k] for k in (3,5,7)]))
            minor = det(Matrix([jt[k][:2] for k in (3,5)]))
            exterior = det(Matrix([jt[k] for k in (3,5,p-2)]))
            assert vp(int(orig),p,n)==2*r
            assert vp(int(minor),p,n)==r
            assert vp(int(exterior),p,n)==3+r
            if p>=17:
                full = [rt[k]+jt[k] for k in weights]
                assert smith_mod(full,p,n)==sorted([0,r,r,v,3*v,5*v+r])
                projected = pivot_block(full,p,n,3)[1]
                assert smith_mod(projected,p,n-r)==[v,3*v,5*v+r]
            count+=1
    print('first-case slope and determinant checks:',count)
    for p,v,r in [(17,1,6),(37,2,7),(19,4,1)]:
        b = 1+p**r
        n = 5*v+2*r+4
        rt,jt = local_table(p,1,b,p**v-1-b,n,range(1,p-1,2))
        full = [rt[k]+jt[k] for k in rt]
        assert smith_mod(full,p,n)==sorted([0,r,r,v,3*v,5*v+r])
        projected = pivot_block(full,p,n,3)[1]
        assert smith_mod(projected,p,n-r)==[v,3*v,5*v+r]
    print('three additional near-coincident slope and quotient checks passed')


if __name__=='__main__':
    symbolic_minors()
    second_checks()
    first_checks()
