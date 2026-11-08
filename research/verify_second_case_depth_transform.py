"""Check the carry transform against the earlier Fermat quotient transform."""

from teichmuller_depth_scan import depth, primitive_root, transform


def carry_depth(p, g):
    h = (p - 1) // 2
    modulus = p * p
    inv_g = pow(g, -1, modulus)
    inverse_two = pow(2, -1, p)
    weights = [0] * h
    a = r = inverse_r = 1
    for j in range(1, p):
        q, b = divmod(g * a, p)
        r = g * r % modulus
        c = r // p
        assert r % p == b
        inverse_r = inv_g * inverse_r % modulus
        quadratic = (inverse_two * q * (2*c - q) * inverse_r**2) % p
        weights[j % h] = (weights[j % h] + q * inverse_r + p * quadratic) % modulus
        a = b
    theta = pow(g, 2*p, modulus)
    assert pow(theta, h, modulus) == 1
    result = transform(weights, theta, modulus)
    theta_power = theta
    for ell in range(1, h):
        result[ell] = result[ell] * pow(theta_power - 1, -1, modulus) % modulus
        theta_power = theta_power * theta % modulus
    result[1] = (result[1] - p * pow(6, -1, modulus)) % modulus
    return result[1:]


def main():
    count = 0
    for p in (5, 7, 37, 103, 157, 10007, 49999):
        g = primitive_root(p)
        values = carry_depth(p, g)
        assert values == depth(p, g)[1:]
        count += len(values)
    print(f"Checked {count} character residues, including the k=2 correction")


if __name__ == "__main__":
    main()
