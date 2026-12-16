"""Compute the HHO coverage supplied by four local classes on generic quotients."""

import argparse
import gzip
import hashlib
import json
from itertools import combinations
from pathlib import Path

from verify_hho_interior_cup_minors import (
    PREVIOUS_CONTIGUOUS_BOUND, block_cost, degree_tests, early_bound, separated,
)
from verify_hho_filtered_row_bounds import filtered_cost, passes as old_filtered


def thresholds(p, h, k):
    cubic = 2 if p % 3 == 1 else 0
    generic = p - 5 - cubic
    return (max(0, k-h+4)*generic + 6*max(0, k-h+2)
            + cubic*max(0, k-h+1))


def certify(p, rs, bound=early_bound):
    h = len(rs)
    upper = {r:bound(r) for r in rs}
    for k in range(h-3,h+1):
        cutoff = thresholds(p,h,k) + 3*k
        for cols in combinations(rs,k):
            cost = sum(upper[r] for r in cols)
            if cost < cutoff and separated(cols,upper):
                return [k,"disjoint_first_rows",list(cols),cost,cutoff]
        for cols in combinations(rs,k):
            cost = block_cost(cols,upper,p,5)
            if cost is not None and cost < cutoff:
                return [k,"block",list(cols),cost,cutoff]
            if k <= 5 and filtered_cost(p,cols,upper,cutoff):
                return [k,"sorted",list(cols),None,cutoff]
    return None


def dyadic_bound(r):
    return 1+max(2,2*((r-2)//12))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache",type=Path)
    parser.add_argument("--output",type=Path)
    args = parser.parse_args()
    old = json.loads(Path(__file__).with_name("hho_filtered_row_bounds.json").read_text(encoding="utf8"))
    raw = json.loads(Path(__file__).with_name("hho_interior_cup_minors.json").read_text(encoding="utf8"))
    digest = hashlib.sha256()
    rows = {}
    residual, dyadic = [], []
    for h in range(4,10):
        prior = old["by_rank"][str(h)]["remaining"]
        rows[h] = {"previous_remaining":prior, "additional":prior if h <= 5 else 0,
                   "remaining":0,"first_remaining":None,"new_by_k":{}}
    high_counts = {h:0 for h in range(6,10)}
    with gzip.open(args.cache,"rt",encoding="ascii") as table:
        for line in table:
            p,*rs = map(int,line.split())
            h = len(rs)
            if h < 6:
                continue
            high_counts[h] += 1
            if p < PREVIOUS_CONTIGUOUS_BOUND or (p%3==1 and sum(r%3==1 for r in rs)<=1):
                continue
            if degree_tests(p,rs) or old_filtered(p,rs):
                continue
            row = rows[h]
            cert = certify(p,rs)
            if cert is None:
                cert = certify(p,rs,dyadic_bound)
                if cert is not None:
                    dyadic.append({"p":p,"rank":h,"certificate":cert})
            if cert is not None:
                row["additional"] += 1
                k = cert[0]
                row["new_by_k"][k] = row["new_by_k"].get(k,0)+1
            else:
                row["remaining"] += 1
                if row["first_remaining"] is None:
                    row["first_remaining"] = [p,*rs]
                residual.append([p,*rs])
                digest.update(f"{p}\n".encode("ascii"))
    assert list(high_counts.values()) == [1384,86,4,1]
    for row in rows.values():
        assert row["additional"]+row["remaining"] == row["previous_remaining"]
    extra = sum(row["additional"] for row in rows.values())
    data = {"source_author_md5":"1058f8add5f70c71d578c7cd87e00a7e",
            "source_prime_count":raw["covered"]+raw["remaining"],
            "previous_remaining":old["remaining"],"additional":extra,
            "covered":old["covered"]+extra,"remaining":len(residual),
            "remaining_ascii_lf_sha256":digest.hexdigest(),"by_rank":rows,
            "dyadic_additions":dyadic,"remaining_rows":residual}
    result = json.dumps(data,indent=2)+"\n"
    if args.output:
        args.output.write_text(result,encoding="utf8")
    print(result)


if __name__ == "__main__":
    main()
