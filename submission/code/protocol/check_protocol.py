"""Exact verification of the protocol Pi_{40.7} in data/protocol.json (Section 14).

Every claim and inequality is checked in exact integer or rational arithmetic
with rounding strictly in the safe direction. Floating-point numbers appear
only in the printed human-readable summary.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import permutations
from math import ceil, floor, gcd, isqrt, log2

from parameters import (Parameters, first_difference, load, message_bound,
                        nodes, size, transcript_bits)

PHI = Fraction(2, 3)
LG_E_ABOVE = Fraction("1.4427")  # log2(e) = 1.44269504... < 1.4427
TWO = Fraction(2)

# The constants c and Lambda of the monotone rule (Table 2 / code/monotone/constants.json).
CONSTANTS = {rule["row"]: (Fraction(rule["c_millionths"], 10 ** 6), rule["Lambda"])
             for rule in load("../../monotone/constants.json")}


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
    """A rational lower bound for exp(x), where x >= 0."""
    require(x >= 0, "exp_below domain")
    total, term = 0, 2 ** 120
    for k in range(1, 100):
        total, term = total + term, term * x.numerator // (k * x.denominator)
    return Fraction(total, 2 ** 120)


def remainder(x, y):
    while x.bit_length() >= y.bit_length():
        x ^= y << (x.bit_length() - y.bit_length())
    return x


def irreducible(modulus):
    """Rabin's irreducibility test over F_2; bit i is the coefficient of X^i."""
    degree = modulus.bit_length() - 1
    if degree < 1 or not (modulus & 1):
        return False
    lower_terms = [i for i in range(degree) if modulus >> i & 1]
    power = 2  # X^(2^i)
    for i in range(1, degree + 1):
        power = int(format(power, "b"), 4)
        while power >> degree:
            high = power >> degree
            power ^= high << degree
            for exponent in lower_terms:
                power ^= high << exponent
        if i < degree and degree % i == 0:
            x, y = modulus, power ^ 2
            while y:
                x, y = y, remainder(x, y)
            if x != 1:
                return False
    return power == 2


@lru_cache(None)
def tail(sign, nu, x, theta):
    """An upper bound for tail^+ (sign = +1) or tail^- (sign = -1), Eq. (10.1) & Lemma 10.1.

    - tail^+(nu, x) (sign = +1) requires (-1)^k * Psi_k(x) > 0 for all 1 <= k <= theta/2.
    - tail^-(nu, x) (sign = -1) requires Psi_k(x) > 0 for all 1 <= k <= theta/2.
    Returns 1 if the sign condition fails for any k.
    """
    scale = nu.denominator * x.denominator
    nu_s, x_s = int(nu * scale), int(x * scale)
    psi_prev, psi_curr, norm, total = 0, 1, 1, 1  # psi_curr = scale^0 * Psi_0(x) = 1
    for k in range(1, theta // 2 + 1):
        # Charlier recurrence: Psi_k(x) = (nu + (k-1) - x) * Psi_{k-1}(x) - (k-1) * nu * Psi_{k-2}(x).
        psi_prev, psi_curr = (
            psi_curr,
            (nu_s + (k - 1) * scale - x_s) * psi_curr - (k - 1) * nu_s * scale * psi_prev,
        )
        if sign == 1:
            if ((-1) ** k) * psi_curr <= 0:
                return Fraction(1)
        elif sign == -1:
            if psi_curr <= 0:
                return Fraction(1)
        else:
            raise ValueError("sign must be +1 or -1")
        norm *= k * nu_s * scale
        total += psi_curr ** 2 // norm
    return round_up(Fraction(1, total))


@lru_cache(None)
def lg_M_above(r, lam, k0, chi):
    """A rational upper bound for log2 M(k0, chi) in Eq. (10.6)."""
    power = isqrt(isqrt(isqrt(2 ** floor(8 * chi))))  # integer <= 2^chi
    positions, one = 2 ** r - k0, 2 ** 4096
    total, term, k = 0, one, 0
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


def check_valid_and_algebra(p, groups):
    """Checks Definition 8.2 (validity), base code shape, and field irreducibility."""
    require(len(p.code.formulas) >= 2, "number of formulas")
    for left, right in p.code.formulas:
        require(left and right and len(left + right) <= p.r - 2, "formula leaves")
        require(all(0 <= leaf < len(p.code.forms) for leaf in left + right), "linear form index")
    require(is_complete_prefix_code(p.classes), "classes prefix code")
    require(all(len(x) >= len(y) for x, y in zip(p.classes, p.classes[1:])), "class length order")
    require(all(is_complete_prefix_code(p.labels[y]) for y in p.classes), "labels prefix code")
    require(0 <= p.g < p.r and min(p.c0, p.W, p.kappa, p.k1) >= 0 and p.d0 >= 1, "parameter signs")
    require(p.theta >= 2 and p.theta % 2 == 0 and p.key_bits == 128, "theta and key_bits")
    require(2 ** p.e_max * groups <= 2 ** p.W, "number of buckets <= 2^W")

    moduli = set()
    for s in p.stages:
        d = ceil(Fraction(p.lam * 2 ** p.kappa * windows(p, s, groups), s.m))
        require(len(s.label) <= 2, "label length <= 2")
        require(min(s.mu, s.f, s.m, s.v, Fraction(s.chi), Fraction(s.nu)) > 0, "stage signs")
        require(s.w >= max(s.mask_bits, p.W - s.e), "sampler field degree")
        require(s.C >= 3 and d * gcd(2 * s.C // 3, s.m) <= 2 * s.C // 3, "condenser degree")
        require(s.v + s.output_bits <= s.f * s.m and 0 <= s.eta <= s.m, "hash parameters")
        require(0 < s.m_middle < s.m and 0 < s.v_middle < s.v, "trinomial middle exponents")
        moduli.add(s.sampler_modulus)
        moduli.add(2 ** s.m + 2 ** s.m_middle + 1)
        moduli.add(2 ** s.v + 2 ** s.v_middle + 1)
    require(all(irreducible(modulus) for modulus in moduli), "field polynomial irreducibility")
    return len(moduli)


def advantage(p, groups):
    """A rational upper bound for eps + 2 eps^id (Theorem 13.4(b))."""
    total = TWO ** -45
    for s in p.stages:
        chi, nu = Fraction(s.chi), Fraction(s.nu)
        overflow = Fraction(0)
        if s.mu > 1:
            mean = ceil(s.mu * TWO ** (p.kappa - s.e - len(s.label)))
            overflow = windows(p, s, groups) * tail(1, mean, 2 ** p.kappa + 1, p.theta)
        lg_iota = -45 if s is p.stages[-1] else -4
        T = s.f * s.m - s.v + (ceil(Fraction(s.output_bits, s.v)) - 1).bit_length() - 2 - lg_iota
        error = sum(TWO ** -k * tail(-1, nu, (T + k) / chi, p.theta) for k in range(1, 61))
        error += TWO ** -60  # terms with k > 60
        error += overflow + s.C * (s.f - 1) * TWO ** -s.eta + TWO ** -59
        error += 84 * s.C * TWO ** (T + (s.f - 1) * s.eta - s.f * s.m)
        total += round_up(error + overflow + TWO ** -49)
    return Fraction(17, 16) * total + 2 * TWO ** (p.e_max - p.W - p.k1 - 1) * p.a * groups


def excluded(p, stage, groups):
    """Exact delta_j and a rational upper bound for Delta_j (Eq. (8.9))."""
    mean = 2 ** stage.index // 2
    squares = (0, 1, 2, 12)[stage.index] * 4 ** stage.e * stage.buckets_per_group
    for s in p.stages:
        if s.word in stage.earlier_classes:
            shared = first_difference(s.word, stage.word)
            mean += TWO ** (2 * (shared - s.e) - len(s.label))
            squares += 4 ** shared * s.buckets_per_group
    return mean * TWO ** -p.a, 2 ** p.g * p.row_bits * sqrt_above(18 * squares * groups)


def stage_entropies(p, groups):
    """Rational upper bounds E_j on the left-hand side of Eq. (13.8)."""
    q = groups * p.group_bits
    upsilon = Fraction(load("blocks.json")[str(p.r)].get("upsilon", 0))
    sampled = [(Fraction(groups * s.buckets_per_group, s.mu) + 2 ** p.kappa) * p.row_bits
               for s in p.stages]
    result = []
    for s, sampled_next in zip(p.stages, sampled[1:] + [0]):
        chi, nu = Fraction(s.chi), Fraction(s.nu)
        delta, Delta = excluded(p, s, groups)
        lg_M = lg_M_above(p.r, p.lam, min(2 ** p.r, 2 ** s.index // 2 * 2 ** p.g), chi)
        H = nu * chi * 2 ** (s.mask_bits - p.c0) + Fraction(q, p.row_bits) * lg_M
        H += upsilon * q / p.code.b + 120
        E_j = round_up(H + p.first_seed_bits + 52 + Delta + sampled_next + delta * q / 2)
        result.append(E_j)
    return result


def check_criterion_exact(p, data, groups, S):
    """Directly checks all hypotheses of Theorem 13.4 for the exact integer S."""
    q = groups * p.group_bits
    q_prime = q + p.first_seed_bits
    c, Lambda = CONSTANTS[data["row"]]
    S1 = Fraction(data["S1"])
    S_plus = S + ceil(S1 * q)
    s_gap = S_plus - S
    vartheta = [Fraction(0)] + [Fraction(x) * q for x in data["vartheta"]]
    alphas = [Fraction(1, x) for x in data["inverse_alpha"]]
    betas = [Fraction(x, 10) for x in data["ten_beta"]]
    deltas = [excluded(p, st, groups)[0] for st in p.stages]
    E_bits = stage_entropies(p, groups)

    K, Q = len(p.stages), len(vartheta) - 1
    require(K >= 2 and Q >= 1 and all(x < y for x, y in zip(vartheta, vartheta[1:])), "K, Q, vartheta")
    require(len(alphas) == len(betas) == K and min(betas) >= 0, "alphas, betas")
    require(c <= Fraction("0.135") and all(0 < al <= c / 6 for al in alphas), "c and alpha")
    require(max(deltas) <= Fraction(1, 20) and all(E_j <= Fraction(q, 2) for E_j in E_bits), "delta and E_j")
    require(S_plus > S > q_prime, "S^+ > S > q'")
    require((E_bits[-1] - deltas[-1] * q / 2) / (1 - 4 * deltas[-1]) <= s_gap <= Fraction(q, 10), "S^+ - S")
    for j, (al, dl) in enumerate(zip(alphas, deltas), start=1):
        gamma = 4 * c / 3 - 15 * al / 4
        phi = PHI + 9 * al / 4
        require(0 < gamma <= Fraction(26, 100) * phi <= Fraction(2, 10), f"gamma/phi bound j={j}")
        require(dl + 13 * al + 2 * c - gamma <= Fraction(1, 2), f"u_{{j+1}} coefficient j={j}")

    B_0 = Fraction(3 * S_plus + 17 * q_prime + 3, 6)
    variance = Lambda * B_0
    factor = min(Fraction(1, 4), 2 / exp_below(1 + vartheta[Q] ** 2 / (2 * variance)))
    Theta_0 = round_up(variance / vartheta[Q] * factor + max(deltas) / 2 * sqrt_above(6 * Lambda * q_prime))
    Theta_0 += Q * sum(round_up(Lambda / al / exp_below(1 + be)) for al, be in zip(alphas, betas))
    lg_S_above = S.bit_length()  # exact integer upper bound for log2(S)

    Xi_K1 = None
    y0_values = []
    for k in range(1, Q + 1):
        y_next, y = Fraction(0), Fraction(0)
        for j in range(K, 0, -1):
            al, be, E_j = alphas[j - 1], betas[j - 1], E_bits[j - 1]
            gamma = 4 * c / 3 - 15 * al / 4
            phi = PHI + 9 * al / 4
            Theta_jk = Theta_0 + Lambda * be / (2 * al) + lg_S_above
            Theta_jk += vartheta[k] if (K - j) % 2 else -vartheta[k - 1]
            Xi_jk = q - 2 * c * (S_plus - q) + gamma * s_gap - Theta_jk - lg_S_above - 2
            if j == K and k == 1:
                Xi_K1 = Xi_jk
            require(2 * E_j <= Xi_jk + gamma * min(y_next, S), f"empty interval j={j}, k={k}")
            y_prev = round_down(y + (Xi_jk + gamma * y - 2 * E_j) / phi)
            require(y_prev >= y, f"monotone y j={j}, k={k}")
            require(phi * (y_prev - y) <= Xi_jk + gamma * y - 2 * E_j, f"recurrence j={j}, k={k}")
            y_next, y = y, y_prev
        y0_values.append(y)

    needed = S + Fraction(26, 100) * q_prime
    require(min(y0_values) >= needed, "y_0 >= S + 0.26 q'")
    return S_plus, Theta_0, Xi_K1, min(y0_values), needed, E_bits


def ceil_rho_pow2(rho_num, rho_den, a_num, a_den):
    """Exact integer ceiling of (rho_num / rho_den) * 2^(a_num / a_den)."""
    target = (rho_num ** a_den) << a_num
    lo = 0
    hi = (rho_num * (1 << (a_num // a_den + 1)) + rho_den - 1) // rho_den
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if (mid * rho_den) ** a_den >= target:
            hi = mid
        else:
            lo = mid
    return hi


def main():
    data = load("protocol.json")
    p = Parameters(data)
    groups = data["Gamma"]
    a_num, a_den = data["a"]
    rho_num, rho_den = data["rho"]
    require(a_den >= 1 and gcd(a_num, a_den) == 1 and a_num >= 7 * a_den, "reduced rational a >= 7")
    require(rho_den >= 1 and gcd(rho_num, rho_den) == 1 and rho_num >= rho_den, "reduced rational rho >= 1")
    rho = Fraction(rho_num, rho_den)

    # Claim 0: validity, field irreducibility, and exact node count N <= 2^(a_num/a_den)
    # checked in exact integer arithmetic as N^a_den <= 2^a_num.
    num_polys = check_valid_and_algebra(p, groups)
    alice_nodes, bob_nodes = nodes(p, groups)
    exact_size = alice_nodes + bob_nodes
    require(exact_size == size(p, groups), "exact size formula")
    require(exact_size ** a_den <= (1 << a_num), "size^a_den <= 2^a_num")

    # Claim 1: advantage <= 2^-40 and security criterion for S = ceil(rho * 2^a).
    error = advantage(p, groups)
    require(error <= TWO ** -40, "advantage <= 2^-40")
    S = ceil_rho_pow2(rho_num, rho_den, a_num, a_den)
    require((S * rho_den) ** a_den >= (rho_num ** a_den) << a_num, "S >= rho * 2^a")
    require(((S - 1) * rho_den) ** a_den < (rho_num ** a_den) << a_num, "S is exact ceil(rho * 2^a)")
    S_plus, Theta_0, Xi_K1, min_y0, needed, E_bits = check_criterion_exact(p, data, groups, S)

    q = groups * p.group_bits
    t_bits = transcript_bits(p, groups)
    a_str = f"{a_num}" if a_den == 1 else f"{a_num}/{a_den}"
    print(f"Protocol Pi_{{{a_str}}}: r = {p.r}, lambda = {p.lam}, b = {p.code.b}, "
          f"K = {len(p.stages)} stages, Gamma = {groups} groups, <= {message_bound(p)} messages")
    print(f"  r = {p.r} base code: {len(p.code.sums)} sums, {len(p.code.formulas)} formulas, "
          f"{p.code.and_gates} inner vertices, b = {p.code.b}, upsilon <= {load('blocks.json')[str(p.r)]['upsilon']} (see ../collisions)")
    print(f"  {num_polys} distinct field polynomials: all irreducible")
    print(f"  public string q = {q} bits ({q / 8e9:.2f} GB), first seed = {p.first_seed_bits} bits, "
          f"transcript = {t_bits} bits")
    print(f"  Alice = {alice_nodes} nodes ({alice_nodes / q:.5f} q), "
          f"Bob = {bob_nodes} nodes ({bob_nodes / q:.5f} q)")
    print(f"  exact size = {exact_size} nodes ({exact_size / q:.6f} q), "
          f"exact check N^{a_den} <= 2^{a_num}: PASS (log2(N) = {log2(exact_size):.6f} <= {a_num / a_den:.6f})")
    print(f"  advantage <= 2^{log2(error):.4f} <= 2^-40")
    print(f"  gap rho = {rho.numerator}/{rho.denominator} ({float(rho):.6f}), "
          f"threshold S = {S} ({S / q:.6f} q), S^+ = {S_plus} ((S^+-S)/q = {(S_plus - S) / q:.6f})")
    print(f"  Theta_0/q = {float(Theta_0 / q):.6f}, Xi_{{K,1}}/q = {float(Xi_K1 / q):.6f}, "
          f"min(y_0)/q = {float(min_y0 / q):.6f} >= needed/q = {float(needed / q):.6f}")
    print("  E_j/q:", " ".join(f"{float(e / q):.5f}" for e in E_bits))
    print("All conditions hold.")


if __name__ == "__main__":
    main()
