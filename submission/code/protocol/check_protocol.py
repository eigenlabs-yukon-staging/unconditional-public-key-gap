"""Exact integer and rational verification of Pi_525500 (Claims 0 and 1).

Usage: python3 -B check_protocol.py

All assertions use exact integers and Fractions (no floating-point arithmetic is
used in any proof inequality).
"""
from fractions import Fraction
from math import gcd

from parameters import (
    Parameters,
    ceil_div,
    first_difference,
    message_bound,
    nodes,
    pi_525500_spec,
    size,
    transcript_bits,
)

# Claimed Pareto point:
L_EXP = 525500
RHO_NUM = 8063
RHO_DEN = 6250   # 8063 / 6250 = 1.29008 (exact reduced fraction)

# Local-rule constants from Section 10 (verified by code/tree_cut/check.py):
#   cut probability <= 0.0801184 + 2^-160 < 0.0801185 = NU_CUT
#   bias <= 0.0000018 + 2^-160 < 0.00000185 => |mu| <= 0.0000037 = MU0
#   radius R = 2^18 + 241 = 262385 => M <= 3 * 2^(2R + 2) < 2^(2R + 4) = 2^524774
R_CUT = (1 << 18) + 241
LAMBDA_EXP = 2 * R_CUT + 4  # 524774
NU_CUT = Fraction(801185, 10**7)
C_CUT = Fraction(3, 2) * NU_CUT  # 0.12017775
MU0 = Fraction(37, 10**7)        # 0.0000037


def remainder(dividend, divisor):
    """Polynomial remainder over F_2 (used by test_circuit.py)."""
    degree = divisor.bit_length() - 1
    while dividend.bit_length() > degree:
        dividend ^= divisor << (dividend.bit_length() - degree - 1)
    return dividend


def require(condition, message):
    if not condition:
        raise SystemExit("FAILED: " + message)


def find_largest_gamma(p, target):
    """Exact largest Gamma >= 1 such that size(p, Gamma) <= target."""
    s1 = size(p, 1)
    s2 = size(p, 2)
    # Exact size(p, Gamma) is linear in Gamma except for ceil(lam * Gamma / m) in each stage.
    m = p.stages[0].m
    K = len(p.stages)
    # Use s(m+1) - s(1) which equals exact slope * m with zero rounding error!
    slope_times_m = size(p, m + 1) - s1
    const_approx = s1 - slope_times_m // m
    gamma = ((target - const_approx) * m) // slope_times_m
    while size(p, gamma) > target:
        gamma -= 1
    while size(p, gamma + 1) <= target:
        gamma += 1
    require(gamma >= 1, "Gamma >= 1")
    require(size(p, gamma) <= target < size(p, gamma + 1), "maximal Gamma")
    return gamma


def main():
    require(gcd(RHO_NUM, RHO_DEN) == 1, "rho is reduced")
    p = Parameters(pi_525500_spec(), single_formula=True)
    target = 1 << L_EXP
    K = len(p.stages)

    # 1. Exact largest Gamma with size(p, Gamma) <= 2^525500 (Claim 0):
    Gamma = find_largest_gamma(p, target)
    alice_nodes, bob_nodes = nodes(p, Gamma)
    total_size = alice_nodes + bob_nodes
    q = Gamma * p.group_bits
    q_prime = q + p.first_seed_bits
    t_bits = transcript_bits(p, Gamma)
    msg_bound = message_bound(p)

    require(total_size == size(p, Gamma), "exact size identity")
    require(total_size <= target, "Claim 0: size <= 2^525500")
    require(size(p, Gamma + 1) > target, "Gamma is maximal")

    # 2. Definition 2.2 (Valid parameters):
    m = p.stages[0].m
    log3_C = p.stages[0].log3_C
    C = p.stages[0].C
    require(m == 2 * (3 ** 14), "m = 2 * 3^14 (cyclotomic trinomial irreducible)")
    require(C > target and C // 3 <= target, "C is least power of 3 above 2^525500")
    require((Gamma << p.e_max) <= (1 << p.W), "Def 2.2: 2^e_max * Gamma <= 2^W")
    for j, s in enumerate(p.stages, 1):
        require(s.w >= max(s.mask_bits, p.W - s.e), f"Def 2.2(a) stage {j}")
        dj = ceil_div(Gamma * s.buckets_per_group * p.lam, s.m)
        # Since C = 3^331554 and m = 2*3^14, gcd(2*C/3, m) = m.
        require(dj * m <= 2 * C // 3, f"Def 2.2(b) stage {j}")
        require(s.v + s.output_bits <= s.f * s.m, f"Def 2.2(c) length stage {j}")
        require(0 <= s.eta <= s.m, f"Def 2.2(c) eta stage {j}")

    # 3. Exact adversary threshold S = ceil((RHO_NUM / RHO_DEN) * 2^525500):
    S = ceil_div(RHO_NUM * target, RHO_DEN)
    require(S * RHO_DEN >= RHO_NUM * target, "S >= rho * 2^525500")
    require(S > q_prime, "S > q'")

    # Exact rational bounds S0_lb <= S / q <= S0_ub:
    S0_lb = Fraction(5, 1)
    S0_ub = Fraction(516045, 100000)  # 5.16045
    require(S * S0_lb.denominator >= S0_lb.numerator * q, "S >= S0_lb * q")
    require(S * S0_ub.denominator <= S0_ub.numerator * q, "S <= S0_ub * q")

    # 4. Advantage bound (Theorem 6.3 and Theorem 7.4): eps + 2 * eps_id <= 2^-40
    # Base code: single formula with r - 2 distinct coordinate leaves => Upsilon = 0 (Corollary 4.4).
    # List decoding (Corollary 4.7): k_0 <= 4, chi = lam + r => M(k_0, chi) < 4 => log2(M) < 2.
    chi = p.lam + p.r  # 500000
    nu_samp = L_EXP << 50
    # For theta = 2: tail^-(nu, x) = 1 / (1 + (nu - x)^2 / nu) = nu / (nu + (nu - x)^2) for 0 < x < nu.
    # For each stage j: T_j = f*m - v + ceil(log2(d' / (4 * iota_j)))
    #   j < K: d' = ceil(l_j / v), iota_j = 2^-4
    #   j = K: d' = ceil(128 / v) = 1, iota_K = 2^-45
    eps_sum = Fraction(0)
    for j, s in enumerate(p.stages, 1):
        dp = ceil_div(s.output_bits, s.v)
        # Exact ceil(log2(d' / (4 * iota_j))):
        if j < K:
            # 1 / (4 * iota_j) = 4
            ratio_int = 4 * dp
        else:
            # 1 / (4 * iota_K) = 2^43
            ratio_int = dp << 43
        log_term = (ratio_int - 1).bit_length()
        T_j = s.f * s.m - s.v + log_term
        # Bound sum_{k>=1} 2^-k tail^-(nu_samp, (T_j + k)/chi):
        # Split at k = L_EXP: for 1 <= k <= L_EXP, x <= (T_j + L_EXP)/chi < nu_samp;
        # for k > L_EXP, sum_{k > L_EXP} 2^-k = 2^-L_EXP.
        x_max = Fraction(T_j + L_EXP, chi)
        require(x_max < nu_samp, f"x_max < nu_samp stage {j}")
        tail_k_le = Fraction(nu_samp, nu_samp + (nu_samp - x_max) ** 2)
        tail_total = tail_k_le + Fraction(1, 1 << L_EXP)
        # eps'_j = C * (f - 1) * 2^-eta_j; since C < 3 * 2^L_EXP and eta_j = L_EXP + 70:
        require(C < 3 * target, "C < 3 * 2^L_EXP")
        eps_prime_ub = Fraction(3 * (s.f - 1), 1 << (s.eta - L_EXP))
        # 84 * 2^T_j * eps''_j = 84 * C * 2^(T_j + (f - 1)*eta_j - f*m):
        # Check exponent: C < 3 * 2^L_EXP => 84 * C < 256 * 2^L_EXP = 2^(L_EXP + 8)
        exp_dprime = (L_EXP + 8) + T_j + (s.f - 1) * s.eta - s.f * s.m
        require(exp_dprime <= -100, f"eps''_j exponent <= -100 stage {j}")
        eps_dprime_ub = Fraction(1, 1 << 100)
        # eps_ov_j = 0 since mu_j = 1 (Lemma 4.2 / eq:overflow).
        require(s.mu == 1, f"mu_j == 1 stage {j}")
        eps_j_ub = tail_total + eps_prime_ub + eps_dprime_ub + Fraction(1, 1 << 59)
        eps_sum += eps_j_ub + Fraction(1, 1 << 49)

    eps_ub = Fraction(17, 16) * (Fraction(1, 1 << 45) + eps_sum)
    # eps_id = 2^(e_max - W - k1 - 1) * a * Gamma:
    # Since 2^e_max * Gamma <= 2^W, eps_id <= a * 2^(-k1 - 1).
    eps_id_ub = Fraction(p.a, 1 << (p.k1 + 1))
    # Verify exact eps_id <= eps_id_ub:
    require(((p.a * Gamma) << p.e_max) <= (p.a << p.W), "exact eps_id bound")
    total_adv_ub = eps_ub + 2 * eps_id_ub
    require(total_adv_ub <= Fraction(1, 1 << 40), "advantage <= 2^-40")

    # 5. Security criterion (Theorem 7.4):
    # Check 3 * 2^(2*R_CUT + 2) < 2^LAMBDA_EXP:
    require(3 < (1 << (LAMBDA_EXP - (2 * R_CUT + 2))), "Lambda > 3 * 2^(2R+2)")

    # Exact upper bound on delta_j (eq:delta):
    delta_num_max = 0
    Delta_sq_max = 0
    for j, s in enumerate(p.stages, 1):
        hull_pts = (1 << (s.index - 1)) if s.index >= 1 else 0
        # Earlier stages k of earlier classes:
        earlier_delta = Fraction(0)
        earlier_Delta_sum = 0
        for y_prev in s.earlier_classes:
            sh = first_difference(y_prev, s.word)
            for lbl in p.labels[y_prev]:
                earlier_delta += Fraction(1, 1 << len(lbl)) * Fraction(1, 1 << (2 * (len(y_prev) - sh)))
                earlier_Delta_sum += (1 << (2 * sh)) * Gamma
        delta_j = Fraction(hull_pts + earlier_delta, 1 << p.a)
        require(delta_j <= Fraction(1, 20), f"delta_j <= 1/20 stage {j}")
        if delta_j > delta_num_max:
            delta_num_max = delta_j
        # Delta_j^2 = 18 * (2^g * L)^2 * (i_j * ceil(i_j/2)^2 * 4^e_j * N_j + sum_k 4^sh * N_k)
        c_i = ceil_div(s.index, 2)
        inner_sum = s.index * (c_i ** 2) * (1 << (2 * s.e)) * Gamma + earlier_Delta_sum
        Delta_sq = 18 * (p.row_bits ** 2) * inner_sum
        if Delta_sq > Delta_sq_max:
            Delta_sq_max = Delta_sq

    delta_ub = Fraction(1, 1 << 249990)
    require(delta_num_max <= delta_ub, "delta_j <= 2^-249990")

    # Verify E_j <= E_bar * q for E_bar = 10^-10:
    E_bar = Fraction(1, 10**10)
    # Components of E_j / q:
    # (a) nu_samp * chi / (p_j * q), where p_j = 2^(-mask_bits):
    mask_bits = p.stages[0].mask_bits
    require(((nu_samp * chi) << mask_bits) * (10**15) <= q, "nu*chi/(p_j*q) <= 10^-15")
    # (b) (q / L) * log2(M(k_0, chi)) / q < 2 / L:
    require(2 * (10**10) < p.row_bits, "2/L < 10^-10")
    # (c) (l_0 + 172) / q <= 10^-15:
    require((p.first_seed_bits + 172) * (10**15) <= q, "(l0+172)/q <= 10^-15")
    # (d) Delta_j / q <= 10^-15  <=>  Delta_j^2 * 10^30 <= q^2:
    require(Delta_sq_max * (10**30) <= q * q, "Delta_j / q <= 10^-15")
    # (e) s_{j+1} / q = (Gamma + 1) * L / q <= 10^-15:
    require((Gamma + 1) * p.row_bits * (10**15) <= q, "s_{j+1} / q <= 10^-15")
    # (f) delta_j / 2 <= 10^-15:
    require(delta_ub <= Fraction(2, 10**15), "delta_j / 2 <= 10^-15")
    # Sum of all bounds: 2/L + 5*10^-15 <= E_bar:
    require(Fraction(2, p.row_bits) + Fraction(5, 10**15) <= E_bar, "E_j / q <= E_bar")

    # S^+ = S + ceil(S1 * q) with S1 = 10^-9:
    S1 = Fraction(1, 10**9)
    S_plus = S + ceil_div(S1.numerator * q, S1.denominator)
    # Check eq:entropy-local: (E_K - delta_K q / 2)/(1 - 4*delta_K) <= S^+ - S <= q / 10
    require(E_bar <= (1 - 4 * delta_ub) * S1, "E_K / (1 - 4*delta_K) <= S1")
    require(S_plus - S <= q // 10, "S^+ - S <= q / 10")

    # S_plus_ub >= S_plus / q:
    S_plus_ub = S0_ub + S1 + Fraction(1, 10**12)
    require(S_plus * S_plus_ub.denominator <= S_plus_ub.numerator * q, "S^+ <= S_plus_ub * q")

    # Check q' / q <= 1 + 10^-15:
    q_prime_ratio_ub = Fraction(10**15 + 1, 10**15)
    require(q_prime * q_prime_ratio_ub.denominator <= q_prime_ratio_ub.numerator * q, "q'/q bound")

    # Criterion constants:
    alpha = Fraction(1, 10**12)
    beta = 100
    Q = 1
    theta1_bar = Fraction(1, 10**10)
    gamma = Fraction(4, 3) * C_CUT - Fraction(27, 2) * alpha
    phi_j = (1 + MU0) * Fraction(2, 3) + 10 * alpha

    # Check Theorem 7.4 auxiliary inequalities:
    require(alpha > 0 and alpha <= 2 * C_CUT / 27, "0 < alpha <= 2c/27")
    require(delta_ub + 24 * alpha + MU0 + 2 * C_CUT - gamma <= Fraction(1, 2), "u_{j+1} coeff <= 1/2")
    require(0 < gamma <= Fraction(26, 100) * phi_j <= Fraction(2, 10), "0 < gamma <= 0.26*phi_j <= 0.2")

    # Bound Theta_0 / q, (Lambda * beta)/(2*alpha*q), and (log2(S) + 2)/q:
    # We use exact integer comparisons with Lambda = 2^LAMBDA_EXP and B_0 = (3*S^+ + 17*q' + 3)/6 <= 6*q.
    require(3 * S_plus + 17 * q_prime + 3 <= 36 * q, "B_0 <= 6*q")
    # Term 1 of Theta_0: (Lambda * B_0) / (4 * theta1) <= (6 * Lambda * q) / (4 * theta1_bar * q) = (3/2) * Lambda / theta1_bar
    # Check ((3/2) * Lambda / theta1_bar) / q <= 10^-15:
    require((3 * theta1_bar.denominator * (10**15)) << LAMBDA_EXP <= 2 * theta1_bar.numerator * q, "Theta_0 term 1")
    # Term 2 of Theta_0: (delta*/2) * sqrt(6 * Lambda * q') <= 10^-15 * q  <=>  delta_ub^2 * 6 * Lambda * q' <= 4 * 10^-30 * q^2
    require((6 * (delta_ub.numerator ** 2) * q_prime * (10**30)) << LAMBDA_EXP
            <= 4 * (delta_ub.denominator ** 2) * q * q, "Theta_0 term 2")
    # Term 3 of Theta_0: Q * K * (Lambda / alpha) * exp(-1 - beta) <= Q * K * (Lambda / alpha) (since exp(-101) < 1):
    # Even dropping exp(-101) < 1 completely, Lambda / (alpha * q) < 2^-680!
    require((Q * K * alpha.denominator * (10**15)) << LAMBDA_EXP <= alpha.numerator * q, "Theta_0 term 3")
    # Term (Lambda * beta) / (2 * alpha) <= 10^-15 * q:
    require((beta * alpha.denominator * (10**15)) << LAMBDA_EXP <= 2 * alpha.numerator * q, "Lambda*beta/(2*alpha)")
    # Term (2 * log2(S) + 2) / q <= 10^-15 (note S < 2^(L_EXP + 3) => log2(S) < L_EXP + 3):
    require(S < (1 << (L_EXP + 3)), "S < 2^(L_EXP + 3)")
    require((2 * (L_EXP + 3) + 2) * (10**15) <= q, "(2*log2(S) + 2) / q <= 10^-15")

    # Therefore (Theta_{j,1} + log2(S) + 2) / q <= theta1_bar + 5 * 10^-15:
    Xi_bar = (1
              - 2 * C_CUT * (S_plus_ub - 1)
              + gamma * S1
              - (1 + delta_ub / 2) * MU0 * q_prime_ratio_ub
              - theta1_bar
              - Fraction(5, 10**15))
    require(Xi_bar > 2 * E_bar, "Xi_bar > 2 * E_bar")

    # Downward induction for y_j = y_bar_j * q:
    y_bar = [Fraction(0)] * (K + 2)
    for j in range(K, 0, -1):
        y_bar[j - 1] = y_bar[j] + (Xi_bar + gamma * y_bar[j] - 2 * E_bar) / phi_j
        require(y_bar[j - 1] >= y_bar[j], f"y_{j-1} >= y_{j}")
        require(2 * E_bar <= Xi_bar + gamma * min(y_bar[j + 1], S0_lb), f"second criterion stage {j}")

    need_y0 = S0_ub + Fraction(26, 100) * q_prime_ratio_ub
    require(y_bar[0] >= need_y0, "y_0 >= S + 0.26*q'")

    # Human-readable summary (using exact integer shifts for bit lengths and ratios):
    sh = q.bit_length() - 60
    print(f"Protocol Pi_{L_EXP}:")
    print(f"  r = {p.r}, lambda = {p.lam}, b = {p.code.b}, L = {p.row_bits}, K = {K}, theta = {p.theta}, kappa = {p.kappa}")
    print(f"  m = v = w = 2 * 3^14 = {m}, C = 3^{log3_C}, eta = {p.stages[0].eta}")
    print(f"  Gamma bit_length = {Gamma.bit_length()}, q bit_length = {q.bit_length()}")
    print(f"  exact size <= 2^{L_EXP}: True (bit_length = {total_size.bit_length()})")
    print(f"  Alice / q ~= {(alice_nodes >> sh) / (q >> sh):.9f}, Bob / q ~= {(bob_nodes >> sh) / (q >> sh):.9f}")
    print(f"  size / q ~= {(total_size >> sh) / (q >> sh):.9f}, 2^{L_EXP} / q ~= {(target >> sh) / (q >> sh):.9f}")
    print(f"  transcript / q ~= {(t_bits >> sh) / (q >> sh):.9f}, message bound = {msg_bound}")
    print(f"  claimed gap rho = {RHO_NUM}/{RHO_DEN} = {float(Fraction(RHO_NUM, RHO_DEN)):.5f}")
    print(f"  S / q ~= {(S >> sh) / (q >> sh):.9f} <= {float(S0_ub):.5f}")
    print(f"  total advantage upper bound = {float(total_adv_ub):.6e} <= 2^-40 ({2**-40:.6e})")
    print(f"  Xi_bar = {float(Xi_bar):.9f}, y_bar[0] = {float(y_bar[0]):.6f} >= {float(need_y0):.6f}")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
