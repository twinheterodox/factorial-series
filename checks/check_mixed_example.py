"""Exact 7-by-5 factorial-tail grid for sigma_1, J_1, sigma_2 and J_2."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt, lcm, prod


def prime_divisors(n):
    primes = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            primes.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        primes.append(n)
    return primes


def arithmetic_values(n):
    divisors = set()
    for d in range(1, isqrt(n) + 1):
        if n % d == 0:
            divisors.update((d, n // d))
    primes = prime_divisors(n)
    radical = prod(primes)
    return (sum(divisors), (n // radical) * prod(p - 1 for p in primes),
            sum(d * d for d in divisors),
            (n // radical) ** 2 * prod(p * p - 1 for p in primes))


def normalized_kernel(rows):
    """Set the first weight to one and solve the remaining square system over Q."""
    n = len(rows)
    assert all(len(row) == n + 1 for row in rows)
    system = [row[1:] + [-row[0]] for row in rows]
    determinant = Fraction(1)
    for j in range(n):
        pivot = next(k for k in range(j, n) if system[k][j])
        if pivot != j:
            system[j], system[pivot] = system[pivot], system[j]
            determinant = -determinant
        determinant *= system[j][j]
        for row in system[j + 1:]:
            if row[j]:
                scale = row[j] / system[j][j]
                for k in range(j, n + 1):
                    row[k] -= scale * system[j][k]
    weights = [Fraction(0)] * n
    for j in reversed(range(n)):
        row = system[j]
        remainder = row[-1] - sum(row[k] * weights[k] for k in range(j + 1, n))
        weights[j] = remainder / row[j]
    return determinant, [Fraction(1)] + weights


def check_progressions(ps, offsets, shifts):
    ell = 261581
    target = shifts[2][0]
    all_shifts = set().union(*shifts)
    assert prime_divisors(ell) == [ell] and min(all_shifts) > 0
    assert max(all_shifts) < ell and all(gcd(ell, p) == 1 for p in ps)
    assert all(gcd(p, q) == 1 for p, q in combinations(ps, 2))
    moduli = [2] + [p * p for p in ps] + [ell ** 3]
    base_modulus = prod(moduli[:-1])
    period = prod(moduli)
    crt_factors = []
    for q in moduli:
        other = period // q
        crt_factors.append(other * pow(other, -1, q))
    for parity in (0, 1):
        for v, residue in enumerate((0, ell - target, ell ** 2 - target)):
            residues = [parity] + offsets + [residue]
            N = sum(c * r for c, r in zip(crt_factors, residues)) % period + period
            # This gcd determines every forced local factor at the target.
            assert gcd(N + target, base_modulus) == ps[0] * (1 + parity)
            for p, offset in zip(ps, offsets):
                n, rem = divmod(N - offset, p)
                assert rem == 0 and n > 0 and n % p == 0 and n % 2 == parity
                assert all(gcd(p, n + t) == 1 for t in (1, 2, 3))
            assert (N + target) % ell ** v == 0 and (N + target) % ell ** (v + 1)
            assert all((N + s) % ell for s in all_shifts - {target})
    return period


def main():
    vertices = list(product(range(7), range(5)))
    ps = [64793 + 210 * (a + 77 * b) for a, b in vertices]
    offsets = [210 * (a + 154 * b) for a, b in vertices]
    shifts = [[t * p - offset for p, offset in zip(ps, offsets)] for t in (1, 2, 3)]
    values = [arithmetic_values(p) for p in ps]
    assert len(set(shifts[2])) == 35 and set(shifts[2]).isdisjoint(shifts[0] + shifts[1])
    rows = []
    for b, f in product(range(5), range(4)):
        rows.append([Fraction(p, fs[f]) if e[1] == b else Fraction(0)
                     for e, p, fs in zip(vertices, ps, values)])
    for a, f in product(range(7), (2, 3)):
        rows.append([Fraction(p * p, fs[f]) if e[0] == a else Fraction(0)
                     for e, p, fs in zip(vertices, ps, values)])
    assert len(rows) == 34
    det, weights = normalized_kernel(rows)
    prime = 1000000007
    residue = det.numerator * pow(det.denominator, -1, prime) % prime
    assert residue == 423522710
    scale = lcm(*(w.denominator for w in weights))
    integers = [int(w * scale) for w in weights]
    assert weights[0] == 1 and gcd(*integers) == 1

    # Regroup the actual rescaled coefficients by numerical shift.
    for depth, functions in ((1, range(4)), (2, (2, 3))):
        for f in functions:
            by_shift = defaultdict(Fraction)
            for s, w, p, fs in zip(shifts[depth - 1], integers, ps, values):
                by_shift[s] += Fraction(w * p ** depth, fs[f])
            assert all(value == 0 for value in by_shift.values())
    assert shifts[2][0] == 194379 and prime_divisors(ps[0]) == [ps[0]]
    pair = [weights[0] * Fraction(ps[0] ** 3, values[0][f]) for f in (2, 3)]
    period = check_progressions(ps, offsets, shifts)
    print(f"34 equations, 35 unknowns; minor modulo {prime} = {residue}.")
    print(f"Primitive integer kernel: {sum(bool(w) for w in integers)} nonzero weights, "
          f"maximum magnitude has {len(str(max(map(abs, integers))))} digits.")
    print(f"Normalized top shift {shifts[2][0]} has multipliers {pair[0]}, {pair[1]}.")
    print(f"Both parities and all three valuation classes verified, "
          f"refined period has {len(str(period))} digits.")


if __name__ == "__main__":
    main()
