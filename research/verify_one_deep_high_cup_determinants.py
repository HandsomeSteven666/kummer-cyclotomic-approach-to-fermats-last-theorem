"""Verify cup minors and high-rank saturation against Sharifi's published rows."""

from argparse import ArgumentParser
import csv
import gzip
from itertools import permutations
from math import factorial, isqrt
from pathlib import Path
import re

from flint import fmpz, nmod_mat, nmod_poly
from verify_restricted_cup_16843 import cup_relations, irregular_indices


def published(path, wanted=None):
    if path is None:
        return None
    source = path.read_text(encoding="ascii")
    rows = re.findall(r"p = (\d+), r = (\d+), dim = 1,\s*\[\s*\(([\d\s]+)\)\s*\]", source)
    return {(int(p), int(r)): list(map(int, row.split())) for p, r, row in rows
            if wanted is None or (int(p), int(r)) in wanted}


def reconstructed_row(p, r):
    relations, pairs = cup_relations(p, r)
    basis, dimension = relations.nullspace()
    assert dimension == 1 and pairs[0][0] == 1
    scale = pow(int(basis[0, 0]), -1, p)
    coordinates = [0] * (p-1)
    for n, (i, j) in enumerate(pairs):
        x = int(basis[n, 0]) * scale % p
        coordinates[i], coordinates[j] = x, -x % p
    return coordinates[1::2]


def true_column(p, r, rank, stored):
    row = reconstructed_row(p, r)
    if stored is not None:
        assert stored[p, r] == row, (p, r)
    return [row[(r+2*l-2)//2] * pow(factorial(r+2*l-2), -1, p) % p
            for l in range(1, rank+1)]


def check_complete_vector(p, r, row):
    e = p-1
    assert len(row) == e//2 and row[0] == 1 and all(0 <= x < p for x in row)
    coeff = [0]*e
    for position, x in enumerate(row):
        i = 2*position+1
        j = (r-i) % e
        assert (x+row[(j-1)//2]) % p == 0
        coeff[i] = x*(1-pow(2,p-j,p)) % p
    factors = [int(q) for q,_ in fmpz(e).factor()]
    g = next(a for a in range(2,p) if all(pow(a,e//q,p) != 1 for q in factors))
    power = [1]
    for _ in range(1,e):
        power.append(power[-1]*g % p)
    def triangle(i):
        return i*(i-1)//2
    # Chirp convolution evaluates the same H at every nonzero residue.
    first = nmod_poly([x*power[triangle(i)%e] % p for i,x in enumerate(coeff)],p)
    chirp = nmod_poly([power[-triangle(-i)%e] for i in range(1-e,e)],p)
    conv = first*chirp
    H = {v: int(conv[e-1+t])*power[triangle(-t)%e] % p for t,v in enumerate(power)}
    for v in (1,2,3):
        assert H[v] == sum(x*pow(v,i,p) for i,x in enumerate(coeff)) % p
    half = (p+1)//2
    for a in range(4,p,2):
        b, inv = a-1, pow(a,-1,p)
        total = (H[1]+a*H[inv]-2*H[half] -
                 pow(b,(1-r)%e,p)*(H[b]+a*H[b*inv%p]-2*H[b*half%p]))
        assert total % p == 0, (p, r, a)


def high_rank_survey(args):
    paths = (args.pairs, args.pairs2, args.pairs3, args.pairs4)
    assert args.buhler and all(paths)
    listed = {}
    with gzip.open(args.buhler, "rt", encoding="ascii") as source:
        for line in source:
            p = int(line.split()[0])
            if p >= 25000:
                break
            listed[p] = list(map(int, re.findall(r"(\d+):", line)))
    spectra = {}
    prime_count = 0
    for p in range(3,25000,2):
        if any(p%a == 0 for a in range(3,isqrt(p)+1,2)):
            continue
        prime_count += 1
        rs = irregular_indices(p)
        assert rs == listed[p], p
        if len(rs) >= 3:
            spectra[p] = rs
    assert prime_count == 2761
    assert len(spectra) == 37 and sum(map(len, spectra.values())) == 113
    wanted = {(p,r) for p, rs in spectra.items() for r in rs}
    rows = {}
    for path in paths:
        rows.update(published(path, wanted))
    missing = wanted-rows.keys()
    for p,r in sorted(missing):
        rows[p,r] = reconstructed_row(p,r)
    print("missing original dimension-one rows, reconstructed:", sorted(missing), flush=True)
    records = []
    for p, rs in spectra.items():
        for r in rs:
            check_complete_vector(p, r, rows[p,r])
        e, m = p-1, len(rs)-1
        assert not {p-3,p-5,p-7} <= set(rs)
        heads = [p-r for r in rs[:m]]
        fact = [1]
        for i in range(1, p):
            fact.append(fact[-1]*i % p)
        b = 2 if p % 3 == 1 else 0
        min_head = p-max(rs)
        def minor(weights):
            if max(weights) >= e+min_head or min(weights) < max(heads)+3:
                return None
            nu = min(sum((h-w)%3 for h,w in zip(perm,weights))
                     for perm in permutations(heads))
            deg = sum(weights)-sum(heads)-3*m-2*nu
            if deg >= p+1-b:
                return None
            matrix = []
            for w in weights:
                line = []
                for r, head in zip(rs, heads):
                    j = w-head
                    assert 3 <= j < e and j%2 == 1
                    line.append(rows[p,r][(j-1)//2]*pow(fact[j-1],-1,p) % p)
                matrix.append(line)
            determinant = int(nmod_mat(matrix,p).det())
            return (determinant, deg, nu) if determinant else None
        standard = [e+2*l for l in range(1,m+1)]
        local = [max(heads)+3+2*l for l in range(m)]
        for weights in (standard, local):
            result = minor(weights)
            if result:
                break
        assert result is not None, (p, rs)
        det, deg, nu = result
        x3 = [rows[p,r][1] for r in rs]
        excess = int(p%3 == 2 or sum(r%3 == 1 for r in rs) >= 2)
        records.append((p,len(rs),rs,x3,rs[:m],weights,nu,deg,det,excess))
    fields = ("p","rank","r","x3","minor_columns_r","absolute_rows","nu",
              "adjusted_degree","det_mod_p","outside_class_rank_and_cubic_tests")
    def normalized(record):
        return tuple(" ".join(map(str,v)) if isinstance(v,list) else str(v) for v in record)
    if args.csv:
        with args.csv.open("w", newline="", encoding="ascii") as f:
            writer = csv.writer(f,lineterminator="\n")
            writer.writerow(fields)
            writer.writerows(map(normalized,records))
    for record in records:
        print(*normalized(record), sep=" | ")
    print("nonzero x3",sum(x != 0 for record in records for x in record[3]),
          "distinct primes outside previous tests",sum(record[-1] for record in records))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pairs", type=Path, help="Sharifi's original under-10000 table")
    parser.add_argument("--higher-ranks", action="store_true",
                        help="verify selected rank-three indices using two deep classes")
    parser.add_argument("--index", type=int, action="append",
                        help="limit the higher-rank run to these selected primes")
    parser.add_argument("--pairs2", type=Path, help="Sharifi table for 10000<p<15000")
    parser.add_argument("--pairs3", type=Path, help="Sharifi table for 15000<p<20000")
    parser.add_argument("--pairs4", type=Path, help="Sharifi table for 20000<p<25000")
    parser.add_argument("--published-range", action="store_true",
                        help="verify every rank-three or higher index below 25000")
    parser.add_argument("--buhler", type=Path, help="Buhler–Harvey To163 text in gzip format")
    parser.add_argument("--csv", type=Path, help="write the finite high-rank certificates")
    args = parser.parse_args()
    if args.published_range:
        high_rank_survey(args)
        return
    if args.higher_ranks:
        from verify_cup_saturation_1000_to_2003 import generalized_bernoulli
        from verify_restricted_cup_16843 import lift_eisenstein_line
        targets = ((8831, [1552,2620,3830], args.pairs),
                   (9011, [4052,4294,5444], args.pairs),
                   (10463, [158,1862,9500], args.pairs2),
                   (10589, [80,1182,10116], args.pairs2),
                   (17681, [140,1368,11826], args.pairs3))
        for p, rs, path in targets:
            if args.index is not None and p not in args.index:
                continue
            assert irregular_indices(p) == rs and p % 3 == 2 and sum(rs[:2]) <= p+1
            selected = rs[:2]
            stored = published(path, {(p, r) for r in selected})
            columns = []
            for r in selected:
                vals = [generalized_bernoulli(p, b) for b in (r-1,1-r)]
                assert vals[0] % p == 0 and vals[1] % p and 2*(r-1) % (p-1)
                aps = [lift_eisenstein_line(p, ell, r) for ell in (2,3)]
                assert aps[0] == aps[1] and aps[0] % p == 1 and aps[0] != 1
                columns.append(true_column(p, r, 2, stored))
                print(p, r, vals, (aps[0]-1)//p, columns[-1], flush=True)
            result = int(nmod_mat(columns,p).det())
            assert result != 0
            print("minor", p, result, flush=True)
        return
    stored = published(args.pairs)
    for p in [*range(37, 2004, 2), 4003]:
        if any(p % q == 0 for q in range(2, isqrt(p)+1)):
            continue
        rs = irregular_indices(p)
        rank = len(rs)
        if rank < 2 or 2*rank >= p-max(rs):
            continue
        if sum(rs) >= p-1 + 3*rank + 2 - rank**2:
            continue
        columns = [true_column(p, r, rank, stored) for r in rs]
        result = int(nmod_mat(columns, p).det())
        assert result != 0, (p, rs, columns)
        print(p, rs, result)


if __name__ == "__main__":
    main()
