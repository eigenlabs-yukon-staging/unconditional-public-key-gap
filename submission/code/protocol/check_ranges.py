"""Exact bounds for Sections 10 to 14, for the instance selected in paired.py."""
from fractions import Fraction
from functools import lru_cache
from itertools import permutations
from math import ceil, floor, gcd, isqrt, log2

from parameters import (Parameters, first_difference, interval, large_parameters, load, member,
                        message_bound, nodes, size_bound, transcript_bits)

PHI = Fraction(2, 3)
LG_E_ABOVE = Fraction("1.4427")
TWO = Fraction(2)
LENGTH_FACTOR = Fraction("1.0001")

def require(condition, name):
    if not condition:
        raise SystemExit("FAILED: " + name)


def round_up(x):
    return Fraction(ceil(x * 2 ** 120), 2 ** 120)


def round_down(x):
    return -round_up(-x)


def sqrt_above(x):
    return Fraction(isqrt(floor(x * 4 ** 120)) + 1, 2 ** 120)


@lru_cache(None)
def exp_below(x):
    """A lower bound for exp(x), where x >= 0."""
    total, term = 0, 2 ** 120
    for k in range(1, 100):
        total, term = total + term, term * x.numerator // (k * x.denominator)
    return Fraction(total, 2 ** 120)


@lru_cache(None)
def tail(sign, nu, x, theta):
    """An upper bound for tail^+ if sign = 1 and for tail^- if sign = -1."""
    scale = nu.denominator * x.denominator
    nu, x = int(nu * scale), int(x * scale)
    previous, current, norm, total = 0, 1, 1, 1  # current = scale^h Psi_h(x)
    for h in range(theta // 2):
        previous, current = current, (nu + h * scale - x) * current - h * nu * scale * previous
        if (-sign) ** (h + 1) * current <= 0:
            return 1
        norm *= (h + 1) * nu * scale
        total += current ** 2 // norm
    return round_up(Fraction(1, total))


@lru_cache(None)
def lg_M_above(r, lam, k0, chi):
    """An upper bound for lg M(k0, chi). Terms are scaled so that the first is 'one'."""
    power = isqrt(isqrt(isqrt(2 ** floor(8 * chi))))  # at most 2^chi
    positions, one = 2 ** r - k0, 2 ** 4096
    total, term, k = 0, one, 0
    # When the loop ends, each further term is at most half of the one before it.
    while (positions - k) * 2 ** (lam + 1) > (k + 1) * power:
        total += term
        growth = 2 ** lam if (k0 + k).bit_count() > 2 else 1
        term = term * (positions - k) * growth // ((k + 1) * power) + 1
        k += 1
    total += 2 * term
    lg_first_term = lam * sum(i.bit_count() > 2 for i in range(k0))
    return lg_first_term + LG_E_ABOVE * round_up(Fraction(total, one) - 1)


def windows(p, stage, groups):
    return ceil(Fraction(groups * stage.buckets_per_group, stage.mu * 2 ** p.kappa))


def is_complete_prefix_code(words):
    return (len(words) >= 2 and set("".join(words)) == {"0", "1"}
            and not any(x.startswith(y) for x, y in permutations(words, 2))
            and sum(TWO ** -len(y) for y in words) == 1)


def check_valid(p, groups):
    """Validity, apart from the base code and the fields (see check_algebra.py)."""
    require(is_complete_prefix_code(p.classes), "classes")
    require(all(len(x) >= len(y) for x, y in zip(p.classes, p.classes[1:])), "order of the classes")
    require(all(is_complete_prefix_code(p.labels[y]) for y in p.classes), "labels")
    require(0 <= p.g < p.r and min(p.c0, p.W, p.kappa, p.k1) >= 0 and p.d0 >= 1, "signs")
    require(p.theta >= 2 and p.theta % 2 == 0 and p.key_bits == 128, "theta and key length")
    require(2 ** p.e_max * groups <= 2 ** p.W, "number of buckets")
    for s in p.stages:
        d = ceil(Fraction(p.lam * 2 ** p.kappa * windows(p, s, groups), s.m))
        require(len(s.label) <= 2, "length of a label")
        require(min(s.mu, s.f, s.m, s.v, Fraction(s.chi), Fraction(s.nu)) > 0, "signs in a stage")
        require(s.w >= max(s.mask_bits, p.W - s.e), "field of the sampler")
        require(s.C >= 3 and d * gcd(2 * s.C // 3, s.m) <= 2 * s.C // 3, "condenser")
        require(s.v + s.output_bits <= s.f * s.m and 0 <= s.eta <= s.m, "hash function")


def advantage(p, groups):
    """An upper bound for eps + 2 eps^id."""
    total = TWO ** -45
    for s in p.stages:
        chi, nu = Fraction(s.chi), Fraction(s.nu)
        overflow = 0
        if s.mu > 1:
            mean = ceil(s.mu * TWO ** (p.kappa - s.e - len(s.label)))
            overflow = windows(p, s, groups) * tail(1, mean, 2 ** p.kappa + 1, p.theta)
        lg_iota = -45 if s is p.stages[-1] else -4
        T = s.f * s.m - s.v + (ceil(Fraction(s.output_bits, s.v)) - 1).bit_length() - 2 - lg_iota
        error = sum(TWO ** -k * tail(-1, nu, (T + k) / chi, p.theta) for k in range(1, 61))
        error += TWO ** -60  # the terms with k > 60
        error += overflow + s.C * (s.f - 1) * TWO ** -s.eta + TWO ** -59
        error += 84 * s.C * TWO ** (T + (s.f - 1) * s.eta - s.f * s.m)
        total += round_up(error + overflow + TWO ** -49)
    return Fraction(17, 16) * total + 2 * TWO ** (p.e_max - p.W - p.k1 - 1) * p.a * groups


def excluded(p, stage, groups):
    """delta_j and an upper bound for Delta_j."""
    mean = 2 ** stage.index // 2
    squares = (0, 1, 2, 12)[stage.index] * 4 ** stage.e * stage.buckets_per_group
    for s in p.stages:
        if s.word in stage.earlier_classes:
            shared = first_difference(s.word, stage.word)
            mean += TWO ** (2 * (shared - s.e) - len(s.label))
            squares += 4 ** shared * s.buckets_per_group
    return mean * TWO ** -p.a, 2 ** p.g * p.row_bits * sqrt_above(18 * squares * groups)


def entropies(p, groups):
    """Upper bounds for the least possible E_j / q."""
    q = groups * p.group_bits
    upsilon = Fraction(load("blocks.json")[str(p.r)].get("upsilon", 0))
    sampled = [(Fraction(groups * s.buckets_per_group, s.mu) + 2 ** p.kappa) * p.row_bits
               for s in p.stages]
    result = []
    for s, sampled_next in zip(p.stages, sampled[1:] + [0]):
        chi, nu = Fraction(s.chi), Fraction(s.nu)
        delta, Delta = excluded(p, s, groups)
        lg_M = lg_M_above(p.r, p.lam, min(2 ** p.r, 2 ** s.index // 2 * 2 ** p.g), chi)
        H = nu * chi * 2 ** (s.mask_bits - p.c0) + q // p.row_bits * lg_M
        H += upsilon * q / p.code.b + 120
        E = H + p.first_seed_bits + 52 + Delta + sampled_next + delta * q / 2
        result.append(round_up(E / q))
    return result
