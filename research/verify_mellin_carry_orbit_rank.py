"""Certify a lower bound on distinct six-point carry orbits for every characteristic."""

from itertools import combinations
from math import prod

from flint import fmpz, fmpz_poly


T = fmpz_poly([0, 1])
ONE = T**0
Q = 1-T+T*T


def invariant(u, v):
    return (u*v*(u-v))**2, (u*u-u*v+v*v)**3


def parameter_charts():
    a,b,c = T,1-T,-ONE
    ratios = [(a,ONE)]
    for u,v,w in ((a,b,c),(b,c,a),(c,a,b)):
        r,s = v*w,u*u
        ratios.extend([(r,s),(-r,s),(s+r,s-r),(r+s,r-s)])
    ratios.append((8*(a*b*c)**2,Q**3))
    return [invariant(r,s) for r,s in ratios]


def atoms():
    charts = parameter_charts()
    # Reject cusp zero, the cubic orbit at infinity, and the three-point value 4/27.
    vertices = [n*d*(27*n-4*d) for n,d in charts]
    edges = {(i,j):charts[i][0]*charts[j][1]-charts[j][0]*charts[i][1]
             for i,j in combinations(range(len(charts)),2)}
    return vertices,edges


def certificates(rank):
    vertices,edges=atoms()
    # A candidate surviving fewer than 'rank' ordinary orbits annihilates
    # every size-rank witness. Begin with one generic witness.
    nz = next(S for S in combinations(range(len(vertices)),rank)
              if all(vertices[i] for i in S) and
              all(edges[pair] for pair in combinations(S,2)))
    anchor_factors = {}
    content_primes = set()
    for f in [vertices[i] for i in nz]+[edges[pair] for pair in combinations(nz,2)]:
        content,factors = f.factor()
        content_primes.update(int(p) for p,_ in abs(content).factor())
        anchor_factors.update((str(factor),factor) for factor,_ in factors)
    for excluded in (T, T-1, Q):
        anchor_factors.pop(str(excluded),None)
    survivors = set(content_primes)
    exceptional = []
    for factor in sorted(anchor_factors.values(), key=lambda f:(f.degree(),str(f))):
        vnorms = [abs(factor.resultant(v)) for v in vertices]
        enorms = {k:abs(factor.resultant(v)) for k,v in edges.items()}
        g=fmpz(0)
        for chosen in combinations([i for i,n in enumerate(vnorms) if n],rank):
            vals=[enorms[pair] for pair in combinations(chosen,2)]
            if not all(vals):
                continue
            # If p divides g, all rank-sized witness products vanish mod p.
            # Once one product is known, it suffices to take later products modulo g.
            if not g:
                g = prod(vnorms[i] for i in chosen)*prod(vals)
            else:
                w=fmpz(1)
                for m in [vnorms[i] for i in chosen]+vals:
                    w=(w*m)%g
                    if not w:
                        break
                g=g.gcd(w)
            if g==1:
                break
        if not g:
            exceptional.append(str(factor))
            continue
        factors=g.factor()
        assert prod(q**e for q,e in factors)==g
        assert all(q.is_prime() for q,_ in factors)
        survivors.update(int(q) for q,_ in factors)
    return nz, len(anchor_factors), sorted(survivors), exceptional


if __name__=='__main__':
    import sys
    golden={str(f) for f in (T*T-T-1,T*T+T-1,T*T-3*T+1)}
    third={str(f) for f in (T*T+T+1,T*T-3*T+3,3*T*T-3*T+1)}
    diagonal={str(f) for f in (T+1,T-2,2*T-1)}
    expected={3:(18,19,set()),5:(40,43,golden),8:(100,233,golden|third|diagonal)}
    for rank in (list(map(int,sys.argv[1:])) or [3,5,8]):
        nz,number,primes,exceptional=certificates(rank)
        if rank in expected:
            assert (number,max(primes),set(exceptional))==expected[rank]
        print('rank',rank,'anchor',nz,'factors',number,'exceptional primes <=',
              max(primes),'persistent factors',exceptional,flush=True)
