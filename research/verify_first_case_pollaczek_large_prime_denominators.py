"""Mixed Pollaczek rank certificates for prime denominators from 59 to 97."""

from argparse import ArgumentParser
from math import gcd, isqrt, prod

from flint import fmpz, fmpz_mat, fmpz_poly

from verify_common_factors_of_the_two_pollaczek_minors import exponent_blocks, polynomial_determinant


GCD_FACTORIZATIONS = {
    59: {3:10, 11:1, 29:26, 59:6, 233:6, 523:2, 3789257:2,
         9988553613691393812358794271:2},
    61: {2:81, 3:17, 5:24, 7:9, 11:10, 19:2, 31:12, 41:4,
         211:2, 1861:4, 2081:2, 2801:2, 40231:2, 411241:2, 514216621:2},
    67: {2:20, 3:18, 5:2, 7:2, 11:27, 19:1, 23:11, 67:15, 193:2, 661:8, 2861:2,
         8009:2, 11287:2, 12739:4, 189817:2, 9383200455691459:2},
    71: {3:6, 5:21, 7:36, 13:1, 23:1, 31:2, 41:2, 43:2, 73:4, 113:2, 211:2, 281:5,
         421:2, 701:8, 12713:2, 25621:2, 79241:4, 13070849919225655729061:2},
    73: {2:195, 3:63, 11:2, 17:8, 37:2, 73:4, 79:2, 89:10, 181:2, 241:2, 23917:2,
         46549:2, 134353:4, 11596933:2, 3341773:2, 31964959893317833:2},
    79: {2:6, 3:14, 5:7, 7:3, 11:1, 13:33, 53:4, 157:4, 199:2, 521:8, 1249:2, 3433:2,
         4421:2, 4447:2, 6007:2, 1130429:2, 377911:4, 323623:2, 68438648614508149381:2},
    83: {2:6, 3:9, 11:3, 41:38, 17210653:2, 279405653:4, 151251379:2, 18934761332741:2,
         16581575906876567:2, 48833370476331324749419:2},
    89: {2:92, 3:13, 5:14, 7:2, 11:36, 13:5, 23:3, 37:2, 113:4, 397:2, 1123:2, 4027:2,
         5237:2, 26687:2, 53681:2, 262504573:2, 118401449:4, 15354699728897:2,
         49135060828995551670374357:2},
    97: {2:188, 3:25, 5:14, 7:19, 13:8, 17:12, 149:2, 241:2, 367:2, 421:2, 577:4, 1489:2,
         2753:2, 3457:4, 5641:2, 147689:2, 206209:4, 41481169:2, 651997:2, 8531233:2,
         21205889:2, 5429704177:2, 2758053952369:2},
}
RESULTANT_BITS = {
    59: [62980,65407], 61: [72830,75059], 67: [101325,103924],
    71: [124116,129280], 73: [140914,142161], 79: [183982,190621],
    83: [220302,224247], 89: [282824,290907], 97: [385505,393650],
}
LUCAS_CERTIFICATES = {
    9988553613691393812358794271: (7, {2:1, 3:3, 5:1, 19:2, 29:1, 3533732258446062559429:1}),
    3533732258446062559429: (6, {2:2, 3:1, 294477688203838546619:1}),
    294477688203838546619: (2, {2:1, 1307123:1, 1323337:1, 85120759:1}),
    9383200455691459: (10, {2:1, 3:2, 11:1, 229:1, 206942800399:1}),
    206942800399: (3, {2:1, 3:1, 2417:1, 14269949:1}),
    13070849919225655729061: (3, {2:2, 5:1, 7:1, 896537:1, 104137602473467:1}),
    104137602473467: (2, {2:1, 3:3, 1093:1, 1764386203:1}),
    1764386203: (2, {2:1, 3:1, 73:1, 4028279:1}),
    31964959893317833: (5, {2:3, 3:3, 37:1, 181:1, 22097345891:1}),
    22097345891: (2, {2:1, 5:1, 2209734589:1}),
    2209734589: (2, {2:2, 3:1, 184144549:1}),
    68438648614508149381: (2, {2:2, 3:1, 5:1, 13:1, 87741857198087371:1}),
    87741857198087371: (2, {2:1, 3:2, 5:1, 109:1, 12659:1, 706542703:1}),
}


def certify_prime(p):
    if p<=10**9:
        assert 2<=p and all(p%d for d in range(2,isqrt(p)+1))
        return
    if p in LUCAS_CERTIFICATES:
        generator, factors = LUCAS_CERTIFICATES[p]
    else:
        factors = {int(r):e for r,e in fmpz(p-1).factor()}
        generator = next(g for g in range(2,10000) if pow(g,p-1,p)==1 and
                         all(gcd(pow(g,(p-1)//r,p)-1,p)==1 for r in factors))
    assert prod(r**w for r,w in factors.items())==p-1
    for r in factors:
        certify_prime(r)
        assert gcd(pow(generator,(p-1)//r,p)-1,p)==1
    assert pow(generator,p-1,p)==1


def reciprocal_trace(poly):
    degree = poly.degree()
    while not poly[0]:
        poly = poly.right_shift(1)
        degree -= 1
    assert degree % 2 == 0 and all(poly[i]==poly[degree-i] for i in range(degree+1))
    x = fmpz_poly([0,1])
    low, high = fmpz_poly([2]), x
    middle = degree//2
    result = fmpz_poly([poly[middle]])
    for i in range(1,middle+1):
        result += poly[middle+i]*high
        low, high = high, x*high-low
    assert result.degree()==middle
    return result


def independent_determinant(rows):
    # Use a negative radix and reverse both row and column order, preserving the sign.
    h = len(rows)
    bound = h**(h//2)
    assert h%2==0
    base = 1 << ((2*bound).bit_length()+1)
    powers = [(-base)**i for i in range(1+max(map(max,rows)))]
    value = int(fmpz_mat([[powers[e] for e in reversed(row)] for row in reversed(rows)]).det())
    coefficients = []
    while value:
        digit = value % base
        if 2*digit>base:
            digit -= base
        assert abs(digit)<=bound
        coefficients.append(digit)
        value = (value-digit)//(-base)
    poly = fmpz_poly(coefficients)
    assert poly(3)==fmpz_mat([[3**e for e in row] for row in rows]).det()
    return poly


def independent_exponent_blocks(n):
    columns = list(range(1,n))
    blocks = []
    for offset in (0,n):
        rows = []
        for b in columns:
            m = offset+b
            representatives = {n*a % m:a for a in range(1,m+1)}
            assert len(representatives)==m
            row = [representatives[j % m] for j in columns]
            least = min(row)
            rows.append([a-least for a in row])
        blocks.append(rows)
    return blocks


def verify(n, verbose, independent=False):
    assert n in (59,61,67,71,73,79,83,89,97)
    blocks = independent_exponent_blocks(n) if independent else exponent_blocks(n)
    head_rows, tail_rows = blocks
    support = fmpz_poly([1])
    for i in range(1,(n-1)//2+1):
        support *= fmpz_poly.cyclotomic(i)
    def trace(rows):
        poly = independent_determinant(rows) if independent else polynomial_determinant(rows)
        assert poly
        for i in range(1,(n-1)//2+1):
            phi = fmpz_poly.cyclotomic(i)
            while True:
                quo, rem = divmod(poly,phi)
                if rem:
                    break
                poly = quo
        assert poly.gcd(support).degree()==0
        return reciprocal_trace(poly)
    head = trace(head_rows)
    g = 0
    from time import monotonic
    start = monotonic()
    degrees = [head.degree()]
    bits = []
    for j, selection in enumerate(((0,),(-1,))):
        mixed = head_rows.copy()
        for i in selection:
            mixed[i] = tail_rows[i]
        other = trace(mixed)
        degrees.append(other.degree())
        if verbose:
            print(f"n={n}, mask={selection}, computing resultant of degrees {head.degree()},{other.degree()}",flush=True)
        value = int(other.resultant(head) if independent else head.resultant(other))
        bits.append(value.bit_length())
        g = gcd(g,value)
        print(f"n={n}, step {j+1}, gcd bits {g.bit_length()}, elapsed {monotonic()-start:.1f}",flush=True)
    factors = GCD_FACTORIZATIONS[n]
    assert g==prod(p**e for p,e in factors.items())
    assert bits==RESULTANT_BITS[n]
    for p in factors:
        certify_prime(p)
        if p>3:
            assert pow(2,p-1,p*p)!=1
    assert degrees==({59:[457,468,489],61:[492,521,537],67:[599,622,641],
                      71:[678,695,733],73:[723,758,765],79:[851,874,915],
                      83:[949,966,987],89:[1097,1120,1162],97:[1308,1349,1386]}[n])
    print(f"n={n}, degrees {degrees}; resultant bits {bits}; certified gcd {g}; "
          f"all {len(factors)} prime factors certified.",flush=True)


if __name__=="__main__":
    cli = ArgumentParser()
    cli.add_argument("n",type=int,choices=(59,61,67,71,73,79,83,89,97))
    cli.add_argument("--verbose",action="store_true")
    cli.add_argument("--independent",action="store_true")
    args = cli.parse_args()
    verify(args.n,args.verbose,args.independent)
