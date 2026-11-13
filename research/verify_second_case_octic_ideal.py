"""Certify the octic 2-Artin class by a positive-definite ideal lattice."""

import argparse
import hashlib
import json
from itertools import product
from pathlib import Path

from flint import fmpz, fmpz_mat, nmod_poly
from sympy import isprime, primitive_root

from verify_second_case_exact_order import octic_class_number
from verify_second_case_binary_seed import circular_value, trace_factor


def gaussian_period_table(p, b):
    g, f = int(primitive_root(p)), (p-1)//b
    coset = bytearray([b])*p
    subgroup = []
    a = 1
    for j in range(p-1):
        coset[a] = j % b
        if j % b == 0:
            subgroup.append(a)
        a = a*g % p
    assert a == 1 and len(subgroup) == f
    table = [[0]*b for _ in range(b)]
    for k in range(b):
        target = pow(g,k,p)
        for a in subgroup:
            j = coset[(target-a) % p]
            if j != b:
                table[j][k] += 1
        table[b//2][k] -= f
    return table


def mul(x, y, table, modulus):
    b = len(table)
    out = [fmpz(0) for _ in range(b)]
    for i, xi in enumerate(x):
        for j, yj in enumerate(y):
            if xi and yj:
                term = xi*yj
                row = table[(j-i) % b]
                for k in range(b):
                    out[(i+k) % b] += term*row[k]
    return [v % modulus for v in out]


def residue_rows(table):
    b = len(table)
    rows = []
    for v in product(range(2), repeat=b):
        if sum(v) % 2 != 1:
            continue
        if all((sum(table[(j-i) % b][k]*v[(i+k) % b] for k in range(b))
                - v[i]*v[j]) % 2 == 0 for i in range(b) for j in range(i,b)):
            rows.append(v)
    assert len(rows) == b and fmpz_mat(rows).det() % 2
    return rows


def lift_idempotent(rows, index, table, bits):
    b = len(rows)
    vector = [fmpz(x) for x in next(
        v for v in product(range(2), repeat=b)
        if all(sum(x*y for x,y in zip(v,row)) % 2 == (i == index)
               for i,row in enumerate(rows))
    )]
    precision = 1
    while precision < bits:
        precision = min(2*precision, bits)
        modulus = fmpz(2)**precision
        square = mul(vector, vector, table, modulus)
        cube = mul(square, vector, table, modulus)
        vector = [(3*x-2*y) % modulus for x,y in zip(square,cube)]
    assert mul(vector, vector, table, fmpz(2)**bits) == vector
    return vector


def eval_row(idempotent, table, bits):
    b = len(table)
    pivot = next(i for i,x in enumerate(idempotent) if x % 2)
    modulus = fmpz(2)**bits
    scale = fmpz(pow(int(idempotent[pivot]), -1, int(modulus)))
    ev = []
    for j in range(b):
        basis = [int(i == j) for i in range(b)]
        image = mul(idempotent,basis,table,modulus)
        value = image[pivot]*scale % modulus
        assert image == [x*value % modulus for x in idempotent]
        ev.append(value)
    return ev


def scaled_lattice(bar, ev, m):
    # I = 2^m (q/qbar)^m. First require divisibility by 2^m at
    # every prime except qbar, then another 2^m at q.
    b = len(bar)
    scale = fmpz(2)**m
    pivot = next(i for i,x in enumerate(bar) if x % 2)
    inv = fmpz(pow(int(bar[pivot]), -1, int(scale)))
    B = [[(bar[j]*inv % scale if i == pivot else scale*int(i == j))
          for j in range(b)] for i in range(b)]
    residues = []
    for row in B:
        t, r = divmod(sum(x*y for x,y in zip(row,ev)), scale)
        assert r == 0
        residues.append(t % scale)
    j = next(j for j,x in enumerate(residues) if x % 2)
    inv = fmpz(pow(int(residues[j]), -1, int(scale)))
    basis = []
    for i,row in enumerate(B):
        if i == j:
            basis.append([x*scale for x in row])
        else:
            coeff = residues[i]*inv % scale
            basis.append([(x-coeff*y) for x,y in zip(row,B[j])])
    return fmpz_mat(basis)


def trace_gram(p, f, b):
    return fmpz_mat([[p*int(i == j)-f for j in range(b)] for i in range(b)])


def reduce_basis(B, base_gram, cut):
    # Rounding chooses a unimodular transform only. All lattice and
    # Gram-Schmidt checks use the resulting exact basis.
    factor = fmpz(2)**cut
    approx = fmpz_mat([[x//factor for x in row] for row in B.tolist()])
    G = approx*base_gram*approx.transpose()
    _, T = G.lll(transform=True, rep="gram", gram="exact")
    assert abs(T.det()) == 1
    return T*B


def progressive_lattice(ev, p, f, m, step):
    b = len(ev)
    form = trace_gram(p,f,b)
    rotation = [0, *range(1,b//2), *range(b//2+1,b)]
    B = fmpz_mat([[int(i == j) for j in range(b)] for i in range(b)])
    done = 0
    while done < m:
        width = min(step,m-done)
        rows = B.tolist()
        loc = []
        sizes = []
        for t in rotation:
            weight = 2 if t == 0 else 1
            base = fmpz(2)**(weight*done)
            size = fmpz(2)**(weight*width)
            modulus = base*size
            at = [ev[(j-t) % b] % modulus for j in range(b)]
            values = []
            for row in rows:
                q, r = divmod(sum(a*z for a,z in zip(row,at)) % modulus, base)
                assert r == 0
                values.append(q)
            loc.append(values)
            sizes.append(size)
        for c, size in enumerate(sizes):
            i = next(i for i,x in enumerate(loc[c]) if x % 2)
            inv = fmpz(pow(int(loc[c][i]),-1,int(size)))
            for j in range(b):
                if j == i:
                    continue
                mult = loc[c][j]*inv % size
                rows[j] = [x-mult*y for x,y in zip(rows[j],rows[i])]
                for u in range(c+1,len(sizes)):
                    loc[u][j] = (loc[u][j]-mult*loc[u][i]) % sizes[u]
            rows[i] = [x*size for x in rows[i]]
            for u in range(c+1,len(sizes)):
                loc[u][i] = loc[u][i]*size % sizes[u]
        B = reduce_basis(fmpz_mat(rows),form,max(0,done-2*b*step-64))
        done += width
        if (done//step) % 32 == 0:
            print(f"Reduced lattice at ideal exponent {done}/{m}.",flush=True)
    return B


def gram_lower_bound(B, p, f, m):
    b = B.nrows()
    base_gram = trace_gram(p,f,b)
    L = B*base_gram*B.transpose()
    target = b*fmpz(2)**(2*m)
    previous = fmpz(1)
    floors = []
    for i in range(1,b+1):
        leading = fmpz_mat([[L[r,c] for c in range(i)] for r in range(i)]).det()
        assert leading > 0
        floors.append(int(leading//(previous*target)))
        assert leading > previous*target
        previous = leading
    assert previous == p**(b-1)*fmpz(2)**(2*m*b)
    return floors


def quartic_ray_checks():
    p, b, f = 13, 4, 3
    g = int(primitive_root(p))
    table = gaussian_period_table(p,b)
    precision = p*p
    one = [precision-1]*b  # 1 = -sum(eta_i).

    def power(x,n):
        y = one
        while n:
            if n % 2:
                y = mul(y,x,table,precision)
            n //= 2
            x = mul(x,x,table,precision)
        return y

    results = []
    for ell, alpha in [(3,(-1,0,0,0)), (373,(-3,1,0,-1))]:
        assert isprime(ell) and pow(ell,f,p) == 1 and ell % p != 1
        matrix = fmpz_mat([
            [sum(alpha[i]*table[(j-i) % b][(k-i) % b] for i in range(b))
             for k in range(b)] for j in range(b)
        ])
        assert matrix.det() == ell
        n = [(x-y) % precision for x,y in zip(power(alpha,p-1),one)]
        assert not any(power(n,2*b))
        terms = [power(n,i) for i in range(1,2*b)]
        log = [sum((-1)**(i+1)*pow(i,-1,precision)*terms[i-1][j]
                   for i in range(1,2*b)) % precision
               for j in range(b)]
        M = trace_factor(p,ell,f,g)
        X = nmod_poly([0,1],ell)
        for k in (4,10):
            projected = [
                int(sum(pow(g,p*(k-1)*a,precision)*log[(j-a) % b] for a in range(b))
                    *pow(b,-1,precision) % precision)
                for j in range(b)
            ]
            root = circular_value(p,ell,f,g,k,M).pow_mod((ell**f-1)//p,M)
            digit = next(i for i in range(p) if X.pow_mod(i,M) == root)
            assert any(x % p for x in projected) == (digit != 0)
            results.append({"p":p,"ell":ell,"k":k,"alpha":alpha,
                            "projected_log_of_alpha_to_p_minus_1_mod_p_squared":projected,
                            "circular_symbol":digit})
    row = results[-1]
    assert row["circular_symbol"] == 0
    assert row["projected_log_of_alpha_to_p_minus_1_mod_p_squared"] == [156,104,13,65]
    return results


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--step", type=int, default=384)
    parser.add_argument("--direct", action="store_true")
    args = parser.parse_args()
    p, b, ell = 3664249, 8, 2
    assert isprime(p) and pow(ell,(p-1)//b,p) == 1
    result = octic_class_number()
    # Squaring removes a possible real-unit factor from a principal generator.
    m = 2*(result["relative_class_number"]//p)
    assert m % p
    table = gaussian_period_table(p,b)
    rows = residue_rows(table)
    conj_row = rows[0][b//2:]+rows[0][:b//2]
    conj = rows.index(conj_row)
    assert conj != 0
    print("Integral period table and eight dyadic primes checked.", flush=True)
    e = lift_idempotent(rows,0,table,2*m)
    bar = e[b//2:]+e[:b//2]
    ev = eval_row(e,table,2*m)
    assert [int(x % 2) for x in ev] == list(rows[0])
    print("Lifted the local factors.",flush=True)
    if args.direct:
        B = reduce_basis(scaled_lattice(bar,ev,m),trace_gram(p,(p-1)//b,b),0)
    else:
        assert args.step > 0
        B = progressive_lattice(ev,p,(p-1)//b,m,args.step)
    for t in range(b):
        if t == b//2:
            continue
        modulus = fmpz(2)**(2*m if t == 0 else m)
        at = [ev[(j-t) % b] % modulus for j in range(b)]
        assert all(sum(x*y for x,y in zip(row,at)) % modulus == 0 for row in B.tolist())
    assert abs(B.det()) == fmpz(2)**(m*b)
    floors = gram_lower_bound(B,p,(p-1)//b,m)
    print(f"Gram-Schmidt squared lengths divided by the target: {floors}", flush=True)
    result.update({"p":p,"ell":ell,"degree":b,"ideal_exponent":m,
                   "period_products":table,"residue_rows":rows,"conjugate_index":conj,
                   "gram_schmidt_ratios_floor":floors,"quartic_ray_checks":quartic_ray_checks()})
    if args.write:
        path = Path(__file__).with_name("second_case_octic_ideal_checks.json")
        path.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")


if __name__ == "__main__":
    main()
