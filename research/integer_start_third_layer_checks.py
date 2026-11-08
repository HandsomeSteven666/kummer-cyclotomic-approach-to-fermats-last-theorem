"""Finite synthetic module checks, not number-field existence evidence."""
import hashlib
import itertools
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def primitive_root(p):
    for g in range(2, p):
        if len({pow(g, a, p) for a in range(p - 1)}) == p - 1:
            return g
    raise AssertionError(p)


cases = []
vector_count = 0
projector_checks = 0
for p, indices in [(7, [2, 4]), (11, [2, 4, 8]), (13, [2, 4, 6, 8])]:
    h = (p - 1) // 2
    g = primitive_root(p)
    # These assigned Smith depths are synthetic, not field computations.
    depths = [2 + i % 2 for i in range(len(indices))]
    alpha = [(i + 1) % p if depth == 2 else 0
             for i, depth in enumerate(depths)]
    for k in range(2, p - 1, 2):
        # e_k applied to an arbitrary rational scalar, through exact characters.
        assert sum(pow(g, -a * k, p) for a in range(p - 1)) % p == 0
        projector_checks += 1
    collision_vectors = restored_collision_vectors = 0
    examples = {}
    for v in itertools.product(range(p), repeat=len(indices)):
        orbit = [tuple(pow(g, a * k, p) * c % p
                       for k, c in zip(indices, v)) for a in range(h)]
        d = math.gcd(h, *(k // 2 for k, c in zip(indices, v) if c))
        stabilizer = sum(row == v for row in orbit)
        assert stabilizer == d
        assert len(set(orbit)) == h // d
        assert all(orbit.count(row) == d for row in set(orbit))
        pairs = [(a, b) for a in range(h) for b in range(a + 1, h)
                 if orbit[a] == orbit[b]]
        assert len(pairs) == h * (d - 1) // 2
        in_W3 = all(c == 0 for c, depth in zip(v, depths) if depth == 2)
        obstruction = [tuple(-2 * a * c % p for a, c in zip(alpha, row))
                       for row in orbit]
        assert all(all(c == 0 for c in obs) == in_W3 for obs in obstruction)
        restores = [all(c == 0 for c in obstruction[b]) for a, b in pairs]
        assert any(restores) == (d > 1 and in_W3)
        if pairs:
            collision_vectors += 1
            restored_collision_vectors += int(in_W3)
        key = ('collision' if pairs else 'no_collision') + ('_W3' if in_W3 else '_outside_W3')
        if any(v) and key not in examples:
            examples[key] = dict(vector=v, stabilizer_order=d,
                                 unordered_pairs=len(pairs), obstructions=obstruction)
        vector_count += 1
    cases.append(dict(p=p,indices=indices,synthetic_depths=depths,
                      vectors=p**len(indices),collision_vectors=collision_vectors,
                      restored_collision_vectors=restored_collision_vectors,
                      nonzero_examples=examples))

names = ['INTEGER_START_THIRD_LAYER.md', 'integer_start_third_layer_checks.py',
         'DEEP_RESTORATION_TRANSFER.md', 'GALOIS_STATE_AND_RATIONALITY.md',
         'LOCAL_POWER_FILTRATION.md', 'NORM_DEPTH_TRANSFER.md',
         'BERNOULLI_DEPTH_BRIDGE.md']
report = dict(scope='Synthetic character modules and rational projector sums only; no actual deep field or Fermat solution',
              vectors=vector_count, projector_checks=projector_checks, cases=cases,
              universal_initial_W3_membership_proved=False,
              sha256={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in names})
(ROOT/'integer_start_third_layer_checks.json').write_text(
    json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(vectors=vector_count,projector_checks=projector_checks,
                      all_checks_passed=True,universal_initial_W3_membership_proved=False)))
