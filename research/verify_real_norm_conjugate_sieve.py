"""Local tests for the real norm ratios of the integer start and every retained real state."""

from itertools import combinations, product
from flint import fq_default_ctx, nmod_poly
from sympy import isprime, n_order, primitive_root


def inverse(matrix, p):
    n = len(matrix)
    rows = [row[:] + [int(i == j) for j in range(n)] for i, row in enumerate(matrix)]
    for j in range(n):
        pivot = next((i for i in range(j, n) if rows[i][j] % p), None)
        if pivot is None:
            return None
        rows[j], rows[pivot] = rows[pivot], rows[j]
        rows[j] = [v*pow(rows[j][j], -1, p) % p for v in rows[j]]
        for i in range(n):
            if i != j:
                c = rows[i][j]
                rows[i] = [(v-c*w) % p for v, w in zip(rows[i], rows[j])]
    return [row[n:] for row in rows]


def dot(a, b, p):
    return sum(x*y for x, y in zip(a, b)) % p


class LocalNorms:
    def __init__(self, p, q, weights):
        assert isprime(p) and isprime(q) and (q-1) % p == 0
        self.p, self.q, self.weights = p, q, weights
        self.g = (p-1)//2
        gamma = int(primitive_root(q))
        self.xi = pow(gamma, (q-1)//p, q)
        self.log = [-1]*q
        v = 1
        for i in range(q-1):
            self.log[v] = i % p
            v = v*gamma % q
        self.trace = [(pow(self.xi,i,q)+pow(self.xi,-i,q)) % q for i in range(p)]
        self.points = [0]+[pow(2-self.trace[i], -1, q) for i in range(1,self.g+1)]
        self.characters = [[1]+[pow(i,k,p) for k in weights] for i in range(self.g+1)]

    def initial(self):
        p, q, g = self.p, self.q, self.g
        n = len(self.weights)+1
        missing = {self.points[i]:i for i in range(1,g+1)}
        bases, passed = {}, []
        for t in range(q):
            bad = missing.get(t, 0)
            key = bad if 0 < bad <= 2*n+2 else 0
            if key not in bases:
                for ids in combinations((i for i in range(1,2*n+3) if i != key), n):
                    mat = inverse([self.characters[i] for i in ids], p)
                    if mat:
                        bases[key] = ids, mat
                        break
            ids, mat = bases[key]
            values = [self.log[(self.points[i]-t) % q] for i in ids]
            coeff = [dot(row,values,p) for row in mat]
            if all(i == bad or self.log[(self.points[i]-t) % q] == dot(self.characters[i],coeff,p)
                   for i in range(1,g+1)):
                passed.append(t)
        return passed

    def relation(self):
        p, w = self.p, self.weights
        for bs in combinations(range(1,2*len(w)+6),len(w)+1):
            if bs[0] != 1:
                continue
            mat = inverse([[pow(b,k,p) for b in bs[:-1]] for k in w],p)
            if mat:
                tail = [-pow(bs[-1],k,p) for k in w]
                coeff = [dot(row,tail,p) for row in mat]+[1]
                if all(coeff):
                    assert all(dot(coeff,[pow(b,k,p) for b in bs],p)==0 for k in w)
                    return bs, coeff
        raise AssertionError("No relation with all entries nonzero")

    def retained(self):
        p, q, g = self.p, self.q, self.g
        bs, coeff = self.relation()
        def columns(b, c, ids):
            rows = []
            for a in range(g+1):
                vals = []
                for i in ids:
                    if a == i:
                        vals.append(None)
                    else:
                        s = self.trace[b*i % p]
                        v = (self.log[(self.trace[b*a % p]-s) % q]-self.log[(2-s) % q])*c
                        vals.append(v % p)
                rows.append(vals)
            return rows

        # At most one unusable label per conjugate row; one whole disjoint block survives.
        possible = set()
        candidates_per_block = []
        split = len(bs)//2
        for block in range(len(bs)+1):
            ids = list(range(1+5*block,6+5*block))
            assert ids[-1] <= g
            groups = []
            for pos,(b,c) in enumerate(zip(bs,coeff)):
                vals = columns(b,c,ids)
                groups.append([(a,tuple((x-v[0]) % p for x in v[1:]))
                               for a,v in enumerate(vals) if None not in v and (pos or a)])
            def partial(tables, sign):
                for entries in product(*tables):
                    labels, vs = zip(*entries)
                    key = tuple(sign*sum(xs) % p for xs in zip(*vs))
                    yield key, labels
            table = {}
            for key, aa in partial(groups[:split],1):
                table.setdefault(key,[]).append(aa)
            count = 0
            for key, aa in partial(groups[split:],-1):
                for left in table.get(key,()):
                    possible.add(left+aa)
                    count += 1
            candidates_per_block.append(count)
        survivors = []
        for labels in sorted(possible):
            values = set()
            for i in range(1,g+1):
                if i in labels:
                    continue
                val = 0
                for a,b,c in zip(labels,bs,coeff):
                    s = self.trace[b*i % p]
                    val += c*(self.log[(self.trace[b*a % p]-s) % q]-self.log[(2-s) % q])
                values.add(val % p)
                if len(values)>1:
                    break
            if len(values)<=1:
                survivors.append(labels)
        return bs, coeff, candidates_per_block, sorted(possible), survivors

    def unit_symbols(self):
        p, q = self.p, self.q
        return [sum(pow(i,-k,p)*self.log[(1-pow(self.xi,i,q)) % q] for i in range(1,p)) % p
                for k in self.weights]


def spectrum(p):
    coeff = [1]
    for j in range(2,p):
        coeff.append(coeff[-1]*pow(j,-1,p) % p)
    expansion = nmod_poly(coeff,p).inverse_series_trunc(p-2)
    return [k for k in range(2,p-1,2) if not expansion[k]]


def run(p,q,weights):
    assert spectrum(p) == weights
    local = LocalNorms(p,q,weights)
    starts = local.initial()
    data = local.retained()
    print(p,q,weights,"xi",local.xi,"unit logs",local.unit_symbols(),"finite starts",starts,
          "retained relation, block hits, candidates, survivors",data,
          "Fermat quotient",(pow(2,p-1,p*p)-1)//p,flush=True)
    assert not starts and not data[-1] and all(local.unit_symbols())
    assert pow(2,p-1,p*p) != 1
    return starts,data


def extension_certificate(p,ell,weights):
    assert isprime(p) and isprime(ell) and spectrum(p) == weights
    f = int(n_order(ell,p))
    e = (ell**f-1)//p
    field = fq_default_ctx(ell,f,'w')
    def encode(v):
        result = 0
        for x in reversed(v.to_list()):
            result = result*ell+int(x)
        return result
    for seed in range(ell):
        xi = (field.gen()+seed)**e
        if xi != 1:
            break
    assert xi != 1 and xi**p == 1
    roots = [field.one()]
    for i in range(1,p):
        roots.append(roots[-1]*xi)
    logs = {encode(v):i for i,v in enumerate(roots)}
    def symbol(v):
        return logs[encode(v**e)]
    m = [0]+[symbol(1-x) for x in roots[1:]]
    def unit(j):
        return sum(pow(i,-j,p)*m[i] for i in range(1,p)) % p
    visible = [k for k in weights if (k-1)%f == 0 and unit(k)]
    assert visible and f > 2*len([k for k in weights if (k-1)%f == 0])+1
    regular = next(j for j in range(f+1,p-1,2*f) if j not in weights and unit(j))
    # For finite f>1 every finite theta in the prime field avoids 1/t_i:
    # z+1/z rational would give f<=2.  The rational parameter theta is
    # invariant under r -> 1/r; only its realizable values must be tested.
    thetas = {r*pow((1+r)**2,-1,ell) % ell for r in range(ell-1)} | {0}
    exps = [0]+[k for k in weights if (k-1)%f == 0]
    def chars(i):
        return [pow(i,k,p) for k in exps]
    for ids in combinations(range(1,2*len(exps)+3),len(exps)):
        mat = inverse([chars(i) for i in ids],p)
        if mat:
            break
    theta_points = {}
    def at(i,t):
        if i not in theta_points:
            theta_points[i] = ((1-roots[i])*(1-roots[-i]))**(-1)
        return symbol(theta_points[i]-t)
    fail = []
    last = 0
    for t in sorted(thetas):
        vals = [at(i,t) for i in ids]
        coeff = [dot(row,vals,p) for row in mat]
        for i in range(1,(p+1)//2):
            if i not in ids and at(i,t) != dot(chars(i),coeff,p):
                last = max(last,i)
                break
        else:
            fail.append(t)
    quotient = (pow(2,p-1,p*p)-1)//p
    print("extension",p,ell,f,"xi packed",encode(xi),"visible",[(k,unit(k)) for k in visible],
          "regular",regular,unit(regular),"tested theta, last index, survivors",len(thetas),last,fail,
          "Fermat quotient",quotient,
          flush=True)
    assert not fail and quotient
    return visible,fail,quotient


def high_branch_checks():
    for p,q in [(7,29),(11,23),(13,53)]:
        local = LocalNorms(p,q,[])
        modulus = q**(p+1)
        u = q**p
        w = pow(local.xi,u,modulus)
        assert pow(w,p,modulus) == 1
        a = p**(p-1)*u-1
        for b in range(1,p):
            wb = pow(w,b,modulus)
            rhs = -(a+wb)*pow(1+a*wb,-1,modulus) % modulus
            assert (rhs-1) % u == 0
            for s in range(p):
                v = pow(wb,s,modulus)
                lift = v+u*(((rhs-1)//u)*v*pow(p,-1,q) % q)
                assert pow(lift,p,modulus) == rhs
                reads = [0]*p
                for i in range(1,p):
                    wi = pow(wb,i,modulus)
                    value = (lift-wi)*pow(1-wi,-1,modulus) % modulus
                    if i == s:
                        assert value % u == 0
                        value //= u
                    reads[i] = local.log[value % q]
                    assert reads[i] >= 0
                coeffs = [sum(pow(i,-j,p)*local.log[(1-pow(local.xi,i,q)) % q]
                              for i in range(1,p)) % p for j in range(2,p-1,2)]
                predicted = [-sum(m*pow(b,j,p)*(pow(i-s,j,p)-pow(i,j,p)
                             +(pow(2,j,p)-2)*int(i==s)) for j,m in zip(range(2,p-1,2),coeffs)) % p
                             for i in range(1,p)]
                assert len({(x-y) % p for x,y in zip(reads[1:],predicted)}) == 1
    for p,k,j,l,t,h in [(491,336,292,338,2,3),(617,338,20,174,2,4),(647,554,236,242,2,3)]:
        def opposite(i,w,v):
            return ((pow(2,w,p)-1)*pow(i-v,w,p)-pow(i,w,p)) % p
        row = [None]+[((pow(i-1,k,p)-pow(i,k,p)+(pow(2,k,p)-2)*int(i==1)) % p,
                       opposite(i,j,t),opposite(i,l,h)) for i in range(1,p)]
        assert len(set(row[1:])) == p-1
        for c in range(p):
            seen = set()
            for i in range(1,p):
                ix = (c-i) % p
                if ix < i:
                    continue
                v = tuple((x+y)%p for x,y in zip(row[i],row[ix]))
                assert v not in seen
                seen.add(v)
    print("High-branch singular values and three full joint rows verified")


def independent_controls():
    for p,q,weights in [(37,149,[32]),(43,173,[8,14])]:
        local = LocalNorms(p,q,weights)
        bs,cs,_,_,actual = local.retained()
        residues = [pow(local.xi,i,q) for i in range(p)]
        rows = {}
        for b in bs:
            for a in range(local.g+1):
                root = -residues[b*a % p]
                row = []
                for i in range(1,local.g+1):
                    x = residues[b*i % p]
                    y = residues[-b*i % p]
                    value = (root+x)*(root+y)*pow((1-x)*(1-y),-1,q) % q
                    row.append(None if not value else local.log[value])
                rows[b,a] = row
        reference = []
        for labels in product(range(local.g+1),repeat=len(bs)):
            if labels[0] == 0:
                continue
            vals = {dot(cs,row,p) for row in zip(*(rows[b,a] for b,a in zip(bs,labels)))
                    if None not in row}
            if len(vals) <= 1:
                reference.append(labels)
        assert actual == reference
    p,ell = 7,1033
    assert n_order(ell,p) == 3 and (ell+1-2*p)**2 > (2+(p-3)*p)**2*ell
    field = fq_default_ctx(ell,3,'w')
    e = (ell**3-1)//p
    xi = next(v for s in range(ell) if (v := (field.gen()+s)**e) != 1)
    points = [((1-xi**i)*(1-xi**(-i)))**(-1) for i in range(1,4)]
    survivors = []
    for r in range(ell-1):
        t = r*pow((1+r)**2,-1,ell) % ell
        if all((v-t)**e == 1 for v in points):
            survivors.append(r)
    unit = field.one()
    for i in range(1,p):
        unit *= (1-xi**i)**pow(i,-4,p)
    assert unit**e == xi**6 and len(survivors) == 151 and {16,23} <= set(survivors)
    print("Direct norm controls and 151 surviving rational parameters verified")


if __name__ == "__main__":
    independent_controls()
    high_branch_checks()
    for args in [(491,983,[292,336,338]),(617,4937,[20,174,338]),(647,9059,[236,242,554])]:
        run(*args)
    for args in [(683,3,[32]),(757,53,[514]),(1153,97,[802]),(2663,37,[1244]),
                 (3083,7,[1450]),(631,2,[80,226]),(491,101,[292,336,338]),
                 (19531,5,[1376,7820]),(19531,13763,[1376,7820]),
                 (22051,9377,[10086,12748]),(22051,117841,[10086,12748]),
                 (48539,11471,[23612,40720]),(70489,1117,[32932,35272])]:
        actual,_,_ = extension_certificate(*args)
        assert actual == [k for k in args[2] if (k-1) % int(n_order(args[1],args[0])) == 0]
    detected,_,_ = extension_certificate(27361,5801,[1540,10900,24528])
    assert detected == [1540,10900]
    tail = LocalNorms(27361,328333,[24528])
    starts = tail.initial()
    result = tail.retained()
    print("27361 residual weight",tail.unit_symbols(),"finite starts",starts,"retained",result)
    assert all(tail.unit_symbols()) and not starts and not result[-1]
