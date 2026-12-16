"""Rebuild the circular-unit and Bernoulli certificates at p = 2,154,412,019."""

from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from math import factorial, isqrt, prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from flint import fmpq

from verify_high_irregularity_spectrum import full_spectrum
from verify_kummer_point_count_descent import hasse_window, trial_prime


P = 2154412019
ELL = 81867656723
XI = 29274936775
K = 360
HALF = (P - 1) // 2
CONTROL = [(0, 1543898835), (2, 1346507512), (4, 1986098580),
           (718137338, 2101927888), (1077206008, 789352775), (2154412016, 934859598)]
CONTROL_EIGHT = [(0, 1291489868), (2, 605928381), (4, 1066160440),
                 (718137338, 1850915059), (1077206008, 854585224), (2154412016, 969373548)]
ENGINE_SHA256 = "197ba7cf18f21a49233dd8c280ef069186671369ce4ab448da37495fedabe4df"


def check_density_at_37():
    p, g, w = 37, 18, 32
    central = [0] + [-2*sum((min(j,s)-1)*pow(s,w,p) for s in range(2,g+1)) % p
                     for j in range(1,g+1)]
    other_candidates = []
    for initial in range(p):
        values = [0, 0, initial]
        for j in range(2, g+1):
            values.append((pow(j,w,p) - values[j-1]) % p)
        if values[g+1] == values[g]:
            other_candidates.append(values)
    assert len(other_candidates) == 1
    other = other_candidates[0]
    central_row = {k: sum(pow(j,-k,p)*central[j] for j in range(1,g+1)) % p
                   for k in range(4,p-1,2)}
    other_row = {k: 2*sum(pow(j,-k,p)*other[j] for j in range(1,g+1)) % p
                 for k in range(2,p-1,2)}
    for k, value in central_row.items():
        n = w + 2 - k
        coefficient = (n-1) * fmpq.bernoulli(n) * factorial(w) / (factorial(n) * factorial(k))
        assert value == int(coefficient.p) * pow(int(coefficient.q), -1, p) % p
    regular = [k for k in range(2, p-1, 2) if k != w]
    central_correction = {k: central_row[k] * pow(central_row[w], -1, p) % p
                          for k in regular if k != 2}
    central_correction[2] = (-1 - sum(central_correction.values())) % p
    side_correction = {k: other_row[k] * pow(other_row[w], -1, p) % p for k in regular}
    assert [central_correction[k] for k in regular if k != 2] == [
        19, 20, 32, 17, 27, 12, 8, 22, 7, 34, 8, 8, 28, 17, 36]
    assert side_correction[2] == 4 and central_correction[34] != side_correction[34]
    assert all(central_correction[k] or side_correction[k] for k in regular)
    central_group, other_group = set(), set()
    for m in range(1, g+1):
        for z in range(p):
            centers = tuple(v*pow(m,w-k,p)*z % p for k,v in central_row.items())
            central_group.update((y2, *centers) for y2 in range(p))
            other_group.add(tuple(v*pow(m,w-k,p)*z % p for k,v in other_row.items()))
    assert len(central_group) == 24013 and len(other_group) == 649
    assert len(central_group & other_group) == 1 and len(central_group | other_group) == 24661


def build_large_unit_engine(folder, cxx):
    # The earlier band certificate identifies the source file by its original bytes.
    source = Path(__file__).with_name("kummer_point_count_units.cpp").read_bytes()
    assert sha256(source).hexdigest() == ENGINE_SHA256
    old_limit = b"p >= (Word(1) << 31)"
    new_limit = b"p >= (Word(1) << 32)"
    assert source.count(old_limit) == 1
    source_file = Path(folder) / "point_count_units_32.cpp"
    source_file.write_bytes(source.replace(old_limit, new_limit))
    binary = Path(folder) / "point_count_units_32.exe"
    run([cxx, "-std=c++17", "-O3", "-Wall", "-Wextra", source_file, "-o", binary], check=True)
    return binary


def unit_value(binary, generator, workers):
    def partial(j):
        start = j * HALF // workers
        stop = (j + 1) * HALF // workers
        fields = [P, ELL, XI, K, generator, start, stop, 16]
        value = run([binary], input=" ".join(map(str, fields)), text=True,
                    capture_output=True, check=True)
        return int(value.stdout)

    with ThreadPoolExecutor(max_workers=workers) as pool:
        return prod(pool.map(partial, range(workers))) % ELL


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="enumerate all even Bernoulli indices")
    parser.add_argument("--generator", type=int, choices=(2, 8), default=2,
                        help="primitive root for the full spectrum (8 also transposes its blocks)")
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--cxx", default="g++")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")

    check_density_at_37()
    assert trial_prime(P) and trial_prime(ELL) and ELL == 38 * P + 1
    assert P - 1 == 2 * 11**2 * 337 * 26417
    for q in (2, 11, 337, 26417):
        assert trial_prime(q) and pow(2, (P - 1) // q, P) != 1
    assert XI == pow(2, 38, ELL) and XI != 1 and pow(XI, P, ELL) == 1
    assert fmpq.bernoulli(K).p % P == 0
    assert (pow(2, P-1, P*P) - 1) // P == 1849155427
    assert (1488603008 + pow(2, K, P)) % P == 0
    assert (843253202 + pow(2, P-K, P)) % P == 0
    assert hasse_window(P, ELL, P-5, 7) and hasse_window(P, ELL, P-4, 6)
    assert isqrt(ELL) == 286125

    if args.full:
        assert HALF == 26417 * 40777
        generator = args.generator
        outer, expected_control = (26417, CONTROL) if generator == 2 else (40777, CONTROL_EIGHT)
        found, control = full_spectrum(P, generator, outer, args.workers)
        assert found == [K] and control == expected_control
        for k, bernoulli_mod in ((2, pow(6, -1, P)), (4, -pow(30, -1, P))):
            denominator = k * pow(generator, k-1, P)
            expected = (pow(generator, k, P)-1) * bernoulli_mod * pow(denominator, -1, P) % P
            assert dict(control)[k] == expected
        print(f"Generator {generator}: {HALF-1} even indices checked. Irregular indices {found}.", flush=True)

    with TemporaryDirectory() as folder:
        binary = build_large_unit_engine(folder, args.cxx)
        for generator in (2, pow(2, -1, P)):
            value = unit_value(binary, generator, args.workers)
            assert value == 40949417104 and pow(value, 38, ELL) == 60914602039
    assert pow(60914602039, P, ELL) == 1
    print("Both unit products, the two point-count inequalities, and the fixed arithmetic inputs verified.")


if __name__ == "__main__":
    main()
