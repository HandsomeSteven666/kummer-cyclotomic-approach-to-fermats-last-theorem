"""Check norm elimination and relative ideal bookkeeping."""

import hashlib
import json
from itertools import combinations
from math import gcd
from pathlib import Path

from sympy import Poly, cyclotomic_poly, symbols


ROOT = Path(__file__).resolve().parent
X, A, B = symbols("X A B")


def check_norms():
    count = expansions = 0
    for p in (5, 7, 11, 13, 17, 19):
        phi = Poly(cyclotomic_poly(p, X), X)
        for j, k in combinations(range(1, (p+1)//2), 2):
            tj = 2-X**j-X**(p-j)
            tk = 2-X**k-X**(p-k)
            factored = (X**j-X**k)*(1-X**(p-j-k))
            assert Poly(tk-tj-factored, X).rem(phi).is_zero
            qj = (A+B)**2-tj*A*B
            qk = (A+B)**2-tk*A*B
            assert Poly(tk*qj-tj*qk-(A+B)**2*factored, X).rem(phi).is_zero
            count += 1
        exponent = (-pow(2, -1, p)) % p
        actual = Poly((1-X)**exponent*(2-X), X, modulus=p).rem(Poly(X**3, X, modulus=p))
        assert actual == Poly(2+pow(4, -1, p)*X**2, X, modulus=p)
        expansions += 1
    return {"norm_eliminations": count, "local_unit_expansions": expansions}


def check_relative_ideals():
    # Entries are valuations of J0, Jj, Jk and a fourth factor at five primes.
    j0 = (2, 0, 0, 0, 1)
    jj = (0, 3, 0, 0, 0)
    jk = (0, 0, 4, 0, 0)
    other = (0, 0, 0, 5, 0)
    relative_right = tuple(sum(column) for column in zip(j0, jj, jk, other))
    new_d = tuple(-k for k in jk)
    r = tuple(j-k for j, k in zip(jj, jk))
    w = tuple(2*a-k for a, k in zip(j0, jk))
    assert tuple(x-d for x, d in zip(r, new_d)) == jj
    assert tuple(-d for d in new_d) == jk
    new_right = tuple(x-d for x, d in zip(w, new_d))
    assert new_right == tuple(2*a for a in j0)
    support_before = {i for i, valuation in enumerate(relative_right) if valuation}
    support_after = {i for i, valuation in enumerate(new_right) if valuation}
    assert support_after < support_before
    return {"support_before": len(support_before), "support_after": len(support_after)}


def check_class_lifts():
    count = 0
    for p in (5, 7, 11):
        for exponent in (1, 2, 3):
            modulus = p**exponent
            for next_class in range(modulus):
                previous = next_class*p*pow(2, -1, modulus) % modulus
                if previous == 0:
                    continue
                # Additive orders in this cyclic synthetic p-group.
                order_before = modulus//gcd(previous, modulus)
                order_after = modulus//gcd(next_class, modulus)
                assert order_after == p*order_before
                count += 1
    return count


def main():
    sources = (Path(__file__).name, "SECOND_CASE_NORM_IDEAL_DESCENT.md",
               "REAL_REFLECTION_PRINCIPALIZATION.md", "SUPPORT_CLASS_INVARIANT.md")
    result = {"norm_checks": check_norms(), "relative_ideal_model": check_relative_ideals(),
              "class_lift_checks": check_class_lifts(),
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT/"second_case_norm_ideal_descent_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(result["norm_checks"], result["relative_ideal_model"], result["class_lift_checks"])


if __name__ == "__main__":
    main()
