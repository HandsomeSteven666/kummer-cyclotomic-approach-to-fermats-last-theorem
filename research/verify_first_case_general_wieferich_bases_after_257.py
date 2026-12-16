"""Verify the common-orbit order and disk steps for prime bases 263, 269, 271."""
from collections import Counter
from itertools import combinations_with_replacement

from verify_first_case_orders_and_general_wieferich_bases import exclude
from verify_first_case_collision_pollaczek_integers import signed_disk_endpoint


PREVIOUS_BOUND = 122204863959751338448016688817314
STEPS = {
    263: (306352531790492409583520931615642,11),
    269: (761586159102352750968539908185202,12),
    271: (1890497025391940893463742561400970,14),
}


def main():
    triples = set()
    for r, expected in STEPS.items():
        allowed = (set(range(5,126)) | {d for d in range(5,r) if (r-1)%d==0}) - {6}
        triples.update(combinations_with_replacement(sorted(allowed),3))
        actual = signed_disk_endpoint((r-1)//2,PREVIOUS_BOUND,160)
        assert actual == expected
        print(r,"signed disk endpoint and steps",actual)
    reasons = Counter(exclude(*triple,PREVIOUS_BOUND) for triple in triples)
    assert reasons == {"group":339043,"norm":839,"pair":10}
    print(len(triples),"order triples",reasons)


if __name__ == "__main__":
    main()
