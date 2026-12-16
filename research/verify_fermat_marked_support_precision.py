"""Exact affine Jacobi logarithm systems at a fixed marked support, including high digits."""

from functools import lru_cache
from itertools import product

from flint import fmpz_mat, nmod_mat

from sympy import isprime
from verify_fermat_single_cofactor_logarithms import columns_and_targets, jacobi, local_marks, odd_inverse, smooth_support


P = 37
POOL = (5477, 30119, 82141, 106783, 161543, 197137, 202613, 210827, 238207,
        251897, 301181, 410701, 435343, 451771, 490103, 646169, 673549)
MARKS = (4, 17, 18, 16, 18, 11, 8, 14, 9, 15, 13, 9, 14, 1, 5, 6, 6)


@lru_cache(None)
def reference_system(q,pool):
    return columns_and_targets(P,q,pool)


def residue_system(q, marks, pool=POOL):
    index = pool.index(q)
    t = marks[index]
    families, targets = reference_system(q,pool)
    columns = []
    for family,u in zip(families,marks):
        shift = t*pow(u,-1,P) % P
        sign = 1 if 2*shift < P else -1
        columns.append(sign*family[min(shift,P-shift)-1] % q)
    matrix = nmod_mat([list(row) for row in zip(*(v.tolist() for v in columns))],q)
    target = nmod_mat([[int(x)] for x in targets[t-1]],q)
    return matrix,target


def solve_local(matrix, target, q, modulus):
    size = len(target)
    rows = [list(row)+[b] for row,b in zip(matrix,target)]
    for col in range(size):
        pivot = next(i for i in range(col,size) if rows[i][col] % q)
        rows[pivot],rows[col] = rows[col],rows[pivot]
        inv = pow(rows[col][col],-1,modulus)
        rows[col] = [value*inv % modulus for value in rows[col]]
        for i in range(size):
            if i != col:
                factor = rows[i][col]
                rows[i] = [(x-factor*y) % modulus for x,y in zip(rows[i],rows[col])]
    answer = [row[-1] for row in rows]
    assert all((sum(x*y for x,y in zip(row,answer))-b) % modulus == 0
               for row,b in zip(matrix,target))
    return answer


@lru_cache(None)
def lifted_data(q, digits, pool):
    modulus = q**digits
    unit_modulus = modulus*q
    work_modulus = unit_modulus*q
    z = jacobi(P,q)[0]
    precision = 1
    while precision < digits+2:
        precision = min(digits+2,2*precision)
        m = q**precision
        z = z*(1-(pow(z,P,m)-1)*pow(P,-1,m)) % m
    assert pow(z,P,work_modulus) == 1
    roots = [pow(z,s,work_modulus) for s in range(P)]
    assert digits+1 < q
    coeff = [(-1)**(n+1)*pow(n,-1,modulus) for n in range(1,digits+1)]

    def logarithm(u):
        assert u % q
        w = pow(u,q-1,unit_modulus)-1
        assert w % q == 0
        value = 0
        for c in reversed(coeff):
            value = (c+w*value) % modulus
        return value*(w//q) % modulus

    d,w = odd_inverse(P)
    logs = []
    for ell in pool:
        _,counts = jacobi(P,ell)
        local,orders = [0]*P,[0]*P
        for h in range(1,P):
            val = sum(c*roots[h*k % P] for k,c in enumerate(counts)) % work_modulus
            if val % q == 0:
                assert ell == q and val % (q*q)
                orders[h] = 1
                val //= q
            local[h] = logarithm(val)
        log = []
        for h in range(P):
            if h:
                assert sum(w[s]*orders[s*h % P] for s in range(1,P)) == (
                    d*(int(h==1)-int(h==P-1)) if ell == q else 0)
            log.append(P*sum(w[s]*local[s*h % P] for s in range(1,P)) % modulus)
        logs.append(log)
    targets = {t:[d*(logarithm(roots[t*j % P]-roots[t])-logarithm(roots[-t*j % P]-roots[t])) % modulus
                  for j in range(2,(P+1)//2)] for t in set(local_marks(P,q,0)+local_marks(P,q,1))}
    return logs,targets


def lifted_system(q,digits,marks,pool):
    modulus = q**digits
    t = marks[pool.index(q)]
    logs,targets = lifted_data(q,digits,pool)
    columns = [[log[t*pow(u,-1,P)*j % P] for j in range(2,(P+1)//2)] for log,u in zip(logs,marks)]
    matrix = list(zip(*columns))
    target = targets[t]
    low,rhs = residue_system(q, marks,pool)
    assert all(matrix[i][j] % q == int(low[i,j]) for i in range(len(matrix)) for j in range(len(matrix)))
    assert all(b % q == int(rhs[i,0]) for i,b in enumerate(target))
    return matrix,target


def affine_line(matrix,target,q,mod):
    size = len(target)
    base = [row[:size] for row in matrix]
    center = solve_local(base,target,q,mod)
    direction = solve_local(base,[-row[size] for row in matrix],q,mod)
    return center,direction


def certify_distance(center,direction,mod,bound):
    a,b = center[:2]
    u,v = direction[:2]
    lattice = fmpz_mat([[mod,0,0,0],[0,mod,0,0],[u,v,1,0],[a,b,0,bound]])
    reduced = lattice.lll()
    assert abs(reduced.det()) == bound*mod**2
    for row in reduced.tolist():
        x,y,t,w = map(int,row)
        assert w % bound == 0
        assert (x-u*t-a*(w//bound)) % mod == (y-v*t-b*(w//bound)) % mod == 0
    gram = reduced*reduced.transpose()
    prev = 1
    for k in range(1,5):
        cur = fmpz_mat([[gram[i,j] for j in range(k)] for i in range(k)]).det()
        assert cur > 4*bound**2*prev
        prev = cur


def rectangular_cover(delta):
    limit = 851519
    pool = tuple(q for q in range(2*P*P+1,limit+1,2*P*P)
                 if isprime(q) and local_marks(P,q,delta))
    assert len(pool) == 18
    options = list(product(*(local_marks(P,q,delta) for q in pool)))
    for marks in options:
        for q in pool:
            mat,rhs = residue_system(q,marks,pool)
            rows = [[int(v) for v in row] for row in mat.tolist()]
            center,direction = affine_line(rows,[int(rhs[i,0]) for i in range(17)],q,q)
            i = next(i for i in range(3) if direction[i])
            for small in range(-8,9):
                t = (small-center[i])*pow(direction[i],-1,q) % q
                residues = [(center[j]+t*direction[j]) % q for j in range(3)]
                assert any(min(x,q-x)>8 for x in residues)
    bound = 10**530
    depths = []
    for q in pool[:3]:
        digits = 1
        while q**digits <= 100*bound**2:
            digits += 1
        assert digits <= 37*9-1
        depths.append(digits)
        for marks in options:
            rows,rhs = lifted_system(q,digits,marks,pool)
            center,direction = affine_line(rows,rhs,q,q**digits)
            certify_distance(center,direction,q**digits,bound)
    return pool[:3],depths,len(options)


if __name__ == "__main__":
    primes = [q for q in range(2*P*P+1,POOL[-1]+1,2*P*P) if isprime(q)]
    assert POOL == tuple(q for q in primes if local_marks(P,q,1))
    print("Unramified coordinate:",smooth_support(P,POOL[-1],0))
    for marks in product(*(local_marks(P,r,1) for r in POOL)):
        residues = []
        for q in POOL:
            matrix,target = residue_system(q,marks)
            assert matrix.rank() == len(POOL)
            solution = matrix.solve(target)
            assert all(solution[i,0] for i in range(len(POOL)))
            residues.append(int(solution[POOL.index(q),0]))
        if marks == MARKS:
            print("Diagonal first digits:",residues)
        q,digits = POOL[0],144
        matrix,rhs = lifted_system(q,digits,marks,POOL)
        exponent = solve_local(matrix,rhs,q,q**digits)[0]
        assert exponent % q == residues[0] and P*residues[0]-1 >= digits
        assert exponent > 10**510
        print("Variable marks, first digit, decimal length and end digits:",
              marks[12],marks[15],residues[0],len(str(exponent)),str(exponent)[:20],str(exponent)[-20:])
    for delta in (0,1):
        print("18-column cover, delta and observations:",delta,rectangular_cover(delta),flush=True)
