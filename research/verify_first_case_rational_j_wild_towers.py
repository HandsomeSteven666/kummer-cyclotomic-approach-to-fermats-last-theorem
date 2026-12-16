"""Exact residual-character and derivative checks for the rational invariant sextics."""

from math import gcd

from flint import nmod_mat, nmod_poly


def power_list(generator, modulus, order):
    powers = [1]
    for _ in range(1,order):
        powers.append(generator*powers[-1] % modulus)
    assert len(set(powers))==order and (powers[-1]*generator) % modulus==1
    return powers


def four_point_rank(n, p):
    # Write eta^2=-1-eta and replace each F_{p^2} equation by two F_p equations.
    units = [u for u in range(1,n) if gcd(u,n)==1]
    h = len(units)
    rows = []
    for b in units:
        s = [(j*pow(b,-1,n)) % n for j in units]
        for c in range(3):
            block = [int(k%3==c) for k in s]
            rows.extend((block+[0]*h,[0]*h+block))
        values = [((1,0),(0,1),(-1,-1))[((b+n)*k)%3] for k in s]
        A = [(k*a)%p for k,(a,beta) in zip(s,values)]
        B = [(k*beta)%p for k,(a,beta) in zip(s,values)]
        rows.extend((A+[(-v)%p for v in B], B+[(a-beta)%p for a,beta in zip(A,B)]))
    assert nmod_mat(rows,p).rank()==2*h, (p,n)


def cubic_bins(p, q, g, level, cofactor=True):
    n = q**level
    h = (q-1)*q**(level-1)
    Y = nmod_poly([0,1],p)
    support = Y**h-1 if level==1 else (Y**h-1)//(Y**(h//q)-1)
    powers = power_list(g,n,h)
    result = []
    for e in range(p-1 if cofactor else 1):
        coeff = [[],[]]
        for k in range(3*p):
            bins = [0]*3
            for t in range(p if cofactor else 1):
                m = k+t*n
                bins[m%3] += pow(m,e or (p-1),p) if cofactor else 1
            coeff[0].append((bins[0]-bins[2])%p)
            coeff[1].append((bins[1]-bins[2])%p)
        divisor = support
        for column in coeff:
            divisor = divisor.gcd(nmod_poly([column[r%(3*p)] for r in powers],p))
        result.append(divisor)
    return result


def seven_tower_at_five():
    p,q,Q = 5,7,7
    assert (5**6-1)%Q==0 and (5**6-1)%Q**2!=0
    threshold = 4*(3*p)**2*Q**3
    assert 7**6 <= threshold < 7**7
    Y = nmod_poly([0,1],p)
    for b in range(1,7):
        for mixed in (False,True):
            ds = cubic_bins(p,q,3,b,mixed)
            expected = [Y-1] + [nmod_poly([1],p)]*(len(ds)-1) if b==1 else [nmod_poly([1],p)]*len(ds)
            assert ds==expected, (b,mixed,ds)
    assert (7**4-1)%25==0 and (7**4-1)%125!=0
    for e in range(4):
        bins = [sum(pow(r,e,5) for r in range(1,5) if r%3==i)%5 for i in range(3)]
        assert len(set(bins))>1
    four_point_rank(175,5)
    print('j=1: high 7-adic threshold, pure and mixed low conductors, and the 175 derivative matrix verified')


def signed_tower_at_23():
    p,q,Q = 23,5,5
    assert (23**4-1)%5==0 and (23**4-1)%25!=0
    threshold = 8*p*p*Q**3
    assert 5**8 <= threshold < 5**9
    Y = nmod_poly([0,1],p)
    assert all(sum((-1)**s*pow(s,k,p) for s in range(1,p))%p for k in range(1,p-1,2))
    for b in range(1,9):
        n = q**b
        h = 4*n//5
        powers = power_list(2,n,h)
        for e in range(p-1):
            table = [sum((-1)**(r+t*n)*pow(r+t*n,e or (p-1),p) for t in range(p))%p for r in range(2*p)]
            sign = 1 if e%2==0 else -1
            modulus = Y**(h//2)+sign
            if b>1:
                modulus //= Y**(h//10)+sign
            poly = nmod_poly([table[r%(2*p)] for r in powers],p)
            assert poly.gcd(modulus).degree()==0, (b,e)
    print('j=1: all 176 signed conductor checks for the 5--23 tower verified')


def wild_component_gcd(p, q, generator, a):
    # q=1 denotes the absence of the extra tame factor.
    n = p**a*q
    L = p**(a-1)
    h = 1 if q==1 else q-1
    Y = nmod_poly([0,1],p)
    qlog = {0:0} if q==1 else {r:j for j,r in enumerate(power_list(generator,q,h))}
    wlog = {v:i for i,v in enumerate(power_list(1+p,p**a,L))}
    labels = [(s%p,s%3,qlog[s%q],wlog[pow(s,p-1,p**a)]) for s in range(1,n) if gcd(s,n)==1]
    gcds = []
    for e in range(p-1):
        rows = [[[0]*h for _ in range(2)] for _ in range(L)]
        for u,b,j,w in labels:
            value = pow(u,e,p)
            if b<2:
                rows[w][b][j]+=value
            else:
                rows[w][0][j]-=value
                rows[w][1][j]-=value
        divisor = Y**h-1
        for pair in rows:
            for coefficients in pair:
                divisor = divisor.gcd(nmod_poly(coefficients,p))
        gcds.append(divisor)
    return gcds


def eleven_towers():
    p=11
    for q,g in ((1,1),(5,2)):
        bottom = wild_component_gcd(p,q,g,1)
        assert any(d.degree()>0 for d in bottom)
        assert all(d.gcd(bottom[(e+1)%(p-1)]).degree()==0 for e,d in enumerate(bottom))
        assert all(d.degree()==0 for d in wild_component_gcd(p,q,g,2))
        for a in (1,2):
            four_point_rank(q*p**a,p)
    print('j=-1: wild-component units, adjacent twists and four low denominators verified')


def extra_cofactors():
    lists = {
        5: ((19,2),(23,5),(29,2),(47,5),(59,2),(67,2),(83,2),(103,5),(127,3),(139,2),(167,5)),
        11: ((5,2),(17,3),(53,2),(113,3),(137,3),(149,2),(173,2),(197,2)),
    }
    for p, pairs in lists.items():
        for q,g in pairs:
            assert gcd(p,q-1)==1 and all(q%d for d in range(2,int(q**0.5)+1))
            ds = wild_component_gcd(p,q,g,1)
            assert all(d.gcd(ds[(e+1)%(p-1)]).degree()==0 for e,d in enumerate(ds))
            assert all(d.degree()==0 for d in wild_component_gcd(p,q,g,2))
        print(f'characteristic {p}: certified all {len(pairs)} listed fixed cofactors')


def pure_fifth_powers():
    p=3
    Y = nmod_poly([0,1],p)
    assert (3**4-1)%5==0 and (3**4-1)%25!=0
    assert 5**5 <= 2*4**2*5**3 < 5**6
    for a in range(1,6):
        n=5**a
        h=4*n//5
        powers = power_list(2,n,h)
        d = Y**h-1 if a==1 else (Y**h-1)//(Y**(h//5)-1)
        for c in range(4):
            d = d.gcd(nmod_poly([int(s%4==c) for s in powers],p))
        assert d.degree()==0
    assert all(sum((-1)**s*pow(s,k,19) for s in range(1,19))%19 for k in range(1,18,2))
    print('j=-1,2: fourth-root reduction on every 5-power and the signed moments at 19 certified')


if __name__=='__main__':
    seven_tower_at_five()
    signed_tower_at_23()
    eleven_towers()
    extra_cofactors()
    pure_fifth_powers()
