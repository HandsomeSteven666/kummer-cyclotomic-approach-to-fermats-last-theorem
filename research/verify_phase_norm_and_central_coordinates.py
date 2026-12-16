"""Check the normalized phase radicands and their character-space criterion."""

from math import comb

from flint import fmpz_mod_poly_ctx, nmod_mat

from verify_central_cofactor_branch_norms import cyclotomic_depth


def check_unit_depths(p):
    modulus = p**4
    ring = fmpz_mod_poly_ctx(modulus)
    lam = ring([0, 1])
    zeta = 1-lam
    relation = sum((-1)**j * comb(p,j+1) * lam**j for j in range(p))
    r_inverse = sum((-1)**j * (comb(p,j+1)//p) * lam**j for j in range(p-1))

    def inverse(unit):
        result = ring([pow(int(unit[0]), -1, p)])
        for _ in range((4*(p-1)).bit_length()+1):
            result = result*(2-result*unit) % relation
        assert result*unit % relation == 1
        return result

    def check_at_depth(value, depth, coefficient):
        assert cyclotomic_depth(value,p) == depth
        error = (value-coefficient*lam**depth) % relation
        assert cyclotomic_depth(error,p) > depth

    j0 = pow(2,-1,p)
    normalized = (zeta*r_inverse*pow(zeta,-j0 % p,relation)-1) % relation
    check_at_depth(normalized, 2, -pow(24,-1,p))
    for i in range(1,p):
        ratio = sum(pow(zeta,j,relation) for j in range(i))
        unit = -zeta*r_inverse**2*inverse(ratio) % relation
        teichmuller = pow(-i % p,p**4,modulus)
        j = (1-i)*pow(2,-1,p) % p
        normalized = (teichmuller*unit*pow(zeta,-j % p,relation)-1) % relation
        if (1+i*i) % p:
            check_at_depth(normalized, 2, -(1+i*i)*pow(24,-1,p))
        elif p == 5:
            assert cyclotomic_depth(normalized,p) > p
            sign = -1 if i == 2 else 1
            known = sign*pow(zeta,j,relation)*pow(inverse(1+zeta),5,relation)
            assert (known-unit) % relation == 0
        else:
            check_at_depth(normalized, 4, pow(1440,-1,p))


def check_character_criterion(p):
    e = p-1
    weights = [0,1] + [k for k in range(2,e) for _ in range(2)]
    q = [1]+[0]*(len(weights)-1)
    z = [0,1]+[0]*(len(weights)-2)
    runs = 0
    for active_weight in range(2,e,2):
        for unit_shift, ideal_shift in ((0,0),(-1,0),(2,0),(0,1),(-1,1)):
            for unit_present in (True,False):
                ell, beta = [-1,pow(2,-1,p)], [0,0]
                for k in range(2,e):
                    ell.extend((int(k % 2 == 0 and (k != active_weight or unit_present)),0))
                    beta.extend((unit_shift,ideal_shift) if k == active_weight else (0,0))
                rows = [z]
                for i in range(1,p):
                    rows.append([
                        (zz-ll-pow(i,k,p)*(ll+bb)) % p
                        for k, zz, ll, bb in zip(weights,z,ell,beta)
                    ])
                actual = nmod_mat(rows,p).rank() == nmod_mat(rows+[q],p).rank()
                predicted = not unit_present or (ideal_shift == 0 and unit_shift != -1)
                assert actual == predicted
                runs += 1
    return runs


if __name__ == "__main__":
    primes = (5,7,11,13,17,19,29)
    for prime in primes:
        check_unit_depths(prime)
    cases = sum(check_character_criterion(prime) for prime in primes)
    print(f"checked {sum(primes)} normalized phase classes and {cases} coordinate models")
