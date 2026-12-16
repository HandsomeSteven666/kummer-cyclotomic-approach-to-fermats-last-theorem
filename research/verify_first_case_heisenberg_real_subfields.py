"""Count forced regular weights, check two-step descent, and certify a cubic example."""

from argparse import ArgumentParser
from itertools import product
from shutil import which
from subprocess import run


def weights(last, anchors, missing=None, bad=None):
    usable = set(range(3, last+1, 2)) - set(anchors) - {missing}
    candidates = {k+m for k in anchors for m in usable if k+m <= 5050}
    return {w for w in candidates if w != bad and all(w-k in usable for k in anchors)}


def window_checks():
    for last, expected, lower, upper in ((305,(150,148),12,308),
                                          (5049,(2520,2517),12,5050)):
        single = weights(last,(3,))
        double = weights(last,(3,5))
        assert double == set(range(lower, upper+1, 2))
        assert min(single) == 8
        if last == 305:
            assert len(single)-1 == expected[0] and len(double)-1 == expected[1]
        else:
            assert len(single)-1-1 == expected[0] and len(double)-2-1 == expected[1]
        for missing in (None,7,9,63,199,303,last):
            for irregular in (None,208,212,306,5048):
                if last == 305 and missing is not None:
                    continue
                assert len(weights(last,(3,),missing,irregular)) >= expected[0]
                assert len(weights(last,(3,5),missing,irregular)) >= expected[1]
        print("last odd weight/single and double lower bounds",last,*expected)


def group_checks():
    # Four coordinates correspond, in order, to two anchors and two outside lines.
    count = 0
    for p in (3,5,7,11,17):
        for ratio in range(p+1):
            a,b = ((1,ratio) if ratio < p else (0,1))
            def mul(g,h):
                u,v,y,z,c = g
                U,V,Y,Z,C = h
                return tuple(t % p for t in
                             (u+U,v+V,y+Y,z+Z,c+C+a*u*Y+b*v*Z))
            def inv(g):
                u,v,y,z,c = g
                return tuple(t % p for t in (-u,-v,-y,-z,-c+a*u*y+b*v*z))
            def conj(g):
                return tuple(-x % p for x in g[:4])+(g[4],)
            x1,x2,y1,y2 = [tuple(int(i==j) for i in range(5)) for j in range(4)]
            for i,g in enumerate((x1,x2)):
                for j,h in enumerate((y1,y2)):
                    c = mul(mul(g,h),mul(inv(g),inv(h)))
                    assert c[:4] == (0,0,0,0) and c[4] == ((a,b)[i] if i==j else 0)
                    assert conj(c) == c
            for y,z in product(range(p), repeat=2):
                g,h = (0,0,y,z,1),(0,0,z,1,y)
                assert mul(g,h) == mul(h,g)
                assert conj(mul(g,h)) == mul(conj(g),conj(h))
                assert mul(g,conj(g)) == (0,0,0,0,2 % p)
                count += 1
    return count


def real_example(executable):
    polynomials = ("x^2-x+1007", "x^3-8*x-15", "x^3+10*x-1",
                   "x^3-x^2+7*x+8", "x^3-x^2-7*x-12")
    code = (
        "L=["+",".join(polynomials)+"];\n"
        "for(i=1,#L,b=bnfinit(L[i],1);print([b.disc,b.cyc,bnfcertify(b)]))\n"
        "b=bnfinit(L[2],1); "
        "print(vector(2,k,[idealprimedec(b,2)[k][4],"
        "bnfisprincipal(b,idealprimedec(b,2)[k],0)]))\nquit\n"
    )
    result = run([str(executable),"-q","-f"],input=code,text=True,capture_output=True,check=True)
    lines = result.stdout.splitlines()
    assert not result.stderr.strip()
    assert lines[:5] == ["[-4027, [3, 3], 1]", "[-4027, [3], 1]",
                         "[-4027, [6], 1]", "[-4027, [6], 1]", "[-4027, [3], 1]"]
    assert lines[5] in ("[[1, [1]~], [2, [2]~]]","[[1, [2]~], [2, [1]~]]")
    return lines


def bernoulli_spectrum(p):
    from flint import nmod_poly

    factorial = [1]
    for k in range(1,p):
        factorial.append(factorial[-1]*k % p)
    den = nmod_poly([pow(n, -1, p) for n in factorial[1:]],p)
    series = den.inverse_series_trunc(p-1)
    irregular = [k for k in range(2,p-1,2) if not int(series[k])]
    return irregular, series, factorial


def positive_layers():
    import json
    from collections import defaultdict
    from itertools import combinations
    from pathlib import Path

    fixtures = ((1217, [784,866,1118], [784,532,450]),
                (7069, [1478,2570], [3022]),
                (9829, [4562,7548], [7548]))
    for p, expected, centers in fixtures:
        irregular, _, _ = bernoulli_spectrum(p)
        assert irregular == expected
        weights = [(2*p-a-b) % (p-1) for a,b in combinations(irregular,2)]
        assert weights == centers and 0 not in weights and len(set(weights)) == len(weights)
        print("nonabelian published prime/irregular indices/possible commutator weights",
              p,irregular,weights)
    assert sum(p+1 for p, _, _ in fixtures[1:]) == 16900
    assert sum(p+1 for p, _, _ in fixtures) == 18118
    table = Path(__file__).with_name("second_case_depth_sparse_checks.json")
    data = defaultdict(set)
    for p,a,_ in json.loads(table.read_text())["residues_mod_p_squared"]:
        data[p].add(a)
    assert len(data) == 16194 and max(data) < 500000
    self_norm_pairs = sorted((p,a,b) for p,indices in data.items() for a in indices
                             if (b := (2-2*a) % (p-1)) in indices and b != a)
    assert self_norm_pairs == [(1217,784,866),(9829,7548,4562)]
    print("self-norm pairs in the stored spectra through 500000", self_norm_pairs)
    # In this class-two group the abelianization has exponent p^2,
    # the commutator has exponent p, and the involution is negative on generators.
    for p in (3,5,7):
        pp = p*p
        def times(g,h):
            a,b,c = g
            A,B,C = h
            return ((a+A) % pp, (b+B) % pp, (c+C+a*B) % p)
        def j(g):
            a,b,c = g
            return (-a % pp, -b % pp, c)
        powers = set()
        for g in product(range(pp), range(pp), range(p)):
            value = (0,0,0)
            for _ in range(p):
                value = times(value,g)
            powers.add(value)
            assert times(value,j(value)) == (0,0,0)
        assert powers == {(p*a,p*b,0) for a,b in product(range(p),repeat=2)}
        assert powers.intersection({(0,0,z) for z in range(p)}) == {(0,0,0)}
        for a,b in product(range(p),repeat=2):
            def ia(g):
                x,y,z = g
                return (x,y,(z+a*x+b*y) % p)
            # Equality on the two generators tests equality of the automorphisms.
            commutes = all(ia(j(g)) == j(ia(g)) for g in ((1,0,0),(0,1,0)))
            assert commutes == (a == b == 0)


def actual_spectra():
    from collections import Counter
    from itertools import permutations
    from flint import fmpz
    spectra = {}
    unordered_lines = 0
    ordered_pairs = 0
    witnesses = []
    max_aux = 0
    for p in range(5,1000):
        if not fmpz(p).is_prime():
            continue
        irregular, series, factorial = bernoulli_spectrum(p)
        if not irregular:
            continue
        spectra[p] = irregular
        unordered_lines += (p**len(irregular)-1)//(p-1)
        if len(irregular) == 1:
            continue
        pairs = [(2*p-a-b) % (p-1) for a,b in permutations(irregular,2)]
        assert all(w and w not in irregular for w in pairs)
        ordered_pairs += len(pairs)
        observed_weights = sorted(set(irregular+pairs))
        if p == 157:
            assert irregular == [62,110] and int(series[142])*factorial[142] % p == 148
        for h in range(2,1000,2):
            q = 1+h*p
            if not fmpz(q).is_prime():
                continue
            xi = next(z for a in range(2,q) if (z := pow(a,h,q)) != 1)
            logs = {pow(xi,k,q):k for k in range(p)}
            values = []
            for w in observed_weights:
                total = 1
                for k in range(1,p):
                    eta = (1-pow(xi,k,q))*pow(1-xi,-1,q)*pow(xi,(1-k)*pow(2,-1,p)%p,q) % q
                    total = total*pow(eta,pow(k,-w,p),q) % q
                values.append(logs[pow(total,h,q)])
            if all(values):
                if p == 157:
                    assert (q,xi,observed_weights,values) == (1571,1024,[62,110,142],[8,41,36])
                witnesses.append(p)
                max_aux = max(q,max_aux)
                break
        else:
            raise AssertionError(f"missing finite residue witness at {p}")
    assert Counter(map(len,spectra.values())) == {1:50,2:11,3:3}
    assert (len(witnesses),ordered_pairs,unordered_lines) == (14,40,1048421)
    print("irregular spectra/single subfields/ordered unit tests/largest auxiliary prime",
          len(spectra),unordered_lines,ordered_pairs,max_aux)


if __name__ == "__main__":
    opts = ArgumentParser()
    opts.add_argument("--gp",help="Path to PARI/GP for the certified ordinary class groups.")
    args = opts.parse_args()
    window_checks()
    print("explicit nonabelian/positive descent checks",group_checks())
    actual_spectra()
    positive_layers()
    if args.gp or which("gp"):
        print("PARI certifications",real_example(args.gp or which("gp")))
