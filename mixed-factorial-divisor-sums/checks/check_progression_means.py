"""Check the progression means for every residue of the first thirty moduli."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, gcd, lcm, prod


def factor(n):
    factors = Counter()
    p = 2
    while p * p <= n:
        while n % p == 0:
            factors[p] += 1
            n //= p
        p += 1
    if n > 1:
        factors[n] += 1
    return factors


def divisor_sums(factors):
    tau = prod(a + 1 for a in factors.values())
    sigma = prod((p**(a + 1) - 1) // (p - 1) for p, a in factors.items())
    return tau, sigma


def primitive_kernel(row1, row2):
    cross = [row1[(i + 1) % 3] * row2[(i + 2) % 3]
             - row1[(i + 2) % 3] * row2[(i + 1) % 3] for i in range(3)]
    denominator = lcm(*(x.denominator for x in cross))
    values = [int(x * denominator) for x in cross]
    divisor = gcd(*values)
    assert divisor > 0
    return [x // divisor for x in values]


def add_congruence(a, q, b, p):
    step = (b - a) * pow(q, -1, p) % p
    return a + q * step, q * p


def normalized_mean(factors, a):
    """Compute mu(q,a)/zeta(2) from the prime powers of q at K=1."""
    value = Fraction(1)
    for p, alpha in factors.items():
        coprime_factor = 1 - Fraction(1, p**2)
        # Valuations below alpha only contribute if p**v divides a.
        local = sum(Fraction(1, p**v) for v in range(alpha) if a % p**v == 0)
        value *= local * coprime_factor + (Fraction(1, p**alpha) if a % p**alpha == 0 else 0)
    return value


def check_endpoint():
    residue_count = comparisons = composites = nonsquarefree = 0
    for m in range(1, 31):
        d = 24 * m
        b = 1 + 2 * d
        ps = [b + e * d for e in range(3)]
        offsets = [e * d for e in range(3)]
        q_factors = factor(m)
        columns = []
        for p in ps:
            factors = factor(p)
            assert q_factors.keys().isdisjoint(factors)
            composites += sum(factors.values()) > 1
            nonsquarefree += any(a > 1 for a in factors.values())
            for prime, exponent in factors.items():
                q_factors[prime] = 2 * exponent
            tau, sigma = divisor_sums(factors)
            columns.append((Fraction(p, tau), Fraction(p, sigma), Fraction(p*p, sigma)))
        row0, row1, top = zip(*columns)
        u = primitive_kernel(row0, row1)
        for row in (row0, row1):
            assert sum(x * y for x, y in zip(u, row)) == 0
        shifts = [2*p - offset for p, offset in zip(ps, offsets)]
        assert [p - offset for p, offset in zip(ps, offsets)] == [b]*3
        assert shifts == [2*b + e*d for e in range(3)]
        ell = max(shifts) + 1
        while factor(ell) != {ell: 1} or ell in q_factors:
            ell += 1
        ext_factors = dict(q_factors)
        ext_factors[ell] = 1
        for r in range(m):
            # The class r+2 can be the sole support of the highest weight.
            a, q = r, m
            for p, offset in zip(ps, offsets):
                a, q = add_congruence(a, q, offset, p*p)
            a += q
            assert q == prod(p**k for p, k in q_factors.items())
            for p, offset in zip(ps, offsets):
                n, remainder = divmod(a-offset, p)
                assert remainder == 0 and n % p == 0 and n % m == r
                assert gcd(p, n+1) == gcd(p, n+2) == 1
            residue_count += 1
            ref, _ = add_congruence(a, q, 0, ell)
            for i, shift in enumerate(shifts):
                second, _ = add_congruence(a, q, -shift, ell)
                diff = [normalized_mean(ext_factors, second+s) - normalized_mean(ext_factors, ref+s)
                        for s in shifts]
                assert all(x == 0 for j, x in enumerate(diff) if j != i)
                expected = normalized_mean(q_factors, a+shift) / ell
                assert expected == diff[i] > 0
                observed = sum(x*y*z for x, y, z in zip(u, top, diff))
                assert observed == u[i]*top[i]*expected
                comparisons += 1
        if m == 1:
            print("m=1: p =", ps, "; primitive u =", u, "; fresh prime =", ell)
            # Reducing the CRT condition from p^2 to p can destroy coprimality.
            n_bad = ps[0] - 1
            n_global = offsets[0] + ps[0]*n_bad
            assert (n_global - offsets[0]) % ps[0] == 0 and gcd(n_bad+1, ps[0]) == ps[0]
    print(residue_count, "residue classes;", comparisons, "isolated mean differences;")
    print(composites, "composite multiplier occurrences;", nonsquarefree, "with a repeated prime factor.")


def check_radix():
    for k in range(1, 4):
        side = comb(k+2, 3) + comb(k+1, 2) + 1
        radix = k*(side-1) + 1
        powers = [radix**a for a in range(k)]
        height = (side-1)*sum(powers)
        tops = set()
        for e in product(range(side), repeat=k):
            for j in range(k+1):
                shift_digit = sum((j-a)*digit*v for a, (digit, v) in enumerate(zip(e, powers)))
                assert (j+1)*k*height + shift_digit >= 0
                if j == k:
                    quotient = shift_digit
                    for a, digit in enumerate(e):
                        quotient, recovered = divmod(quotient, radix)
                        assert recovered == (k-a)*digit
                    assert quotient == 0 and shift_digit not in tops
                    tops.add(shift_digit)
        print("K =", k, "has", len(tops), "distinct terminal digit sums.")
    # In degree two the tempting radix L=8 confounds (4,0) with (0,1).
    assert 2*4 + 8*0 == 2*0 + 8*1
    assert 2*4 + 15*0 != 2*0 + 15*1


if __name__ == "__main__":
    check_endpoint()
    check_radix()
