// Check that the least split rational prime fits the auxiliary support bound.
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

using Word = std::uint64_t;
using Wide = unsigned __int128;

Word multiply(Word a, Word b, Word modulus) {
    if (modulus <= (Word(1) << 32)) return a * b % modulus;
    return static_cast<Word>(Wide(a) * b % modulus);
}

Word power(Word a, Word exponent, Word modulus) {
    Word value = 1;
    while (exponent != 0) {
        if (exponent % 2 != 0) value = multiply(value, a, modulus);
        a = multiply(a, a, modulus);
        exponent /= 2;
    }
    return value;
}

bool prime_candidate(Word p, Word e) {
    const Word q = e * p + 1;
    for (Word divisor : {3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47}) {
        if (q % divisor == 0) return false;
    }
    for (Word base : {2, 3, 5, 7, 11, 13}) {
        const Word u = power(base, e, q);
        if (u == 1) continue;
        if (power(u, p, q) != 1) return false;
        // A witness gives an element of order p modulo every prime divisor of q.
        // As p*p > q, this forces q itself to be prime.
        return std::gcd(u - 1, q) == 1;
    }
    for (Word d = 49; d * d <= q; d += 2) {
        if (q % d == 0) return false;
    }
    return true;
}

int main() {
    constexpr Word lower = 500000;
    constexpr Word upper = 163577356;
    constexpr Word cap = 1024;
    static_assert(cap + 1 < lower);
    std::vector<bool> composite((upper + 1) / 2);
    for (Word p = 3; p * p < upper; p += 2) {
        if (composite[p / 2]) continue;
        for (Word q = p * p; q < upper; q += 2 * p) composite[q / 2] = true;
    }

    Word count = 0, max_e = 0, max_e_p = 0, last = 0;
    Word checksum = 14695981039346656037ULL;
    for (Word p = lower + 1; p < upper; p += 2) {
        if (composite[p / 2]) continue;
        Word e = 2;
        while (e <= cap && !prime_candidate(p, e)) e += 2;
        if (e > cap || e % p == 0 || 120 * Wide(e) > Wide(p) * p) {
            throw std::runtime_error("Least split prime outside the certified range");
        }
        ++count;
        last = p;
        if (e > max_e) {
            max_e = e;
            max_e_p = p;
        }
        checksum = (checksum ^ p) * 1099511628211ULL;
        checksum = (checksum ^ (e * p + 1)) * 1099511628211ULL;
    }
    std::cout << "{\n  \"lower_inclusive\": " << lower << ",\n  \"upper_exclusive\": " << upper
              << ",\n  \"prime_count\": " << count << ",\n  \"last_prime\": " << last
              << ",\n  \"maximum_least_multiplier\": " << max_e
              << ",\n  \"first_prime_at_maximum\": " << max_e_p
              << ",\n  \"least_split_prime_at_maximum\": " << max_e * max_e_p + 1
              << ",\n  \"rolling_checksum\": \"" << std::hex << checksum << "\"\n}\n";
}
