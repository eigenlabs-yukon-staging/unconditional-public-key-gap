# Verification Code for `Pi_32500`

This directory contains the computer-assisted verification scripts supporting
`proof.md`, establishing an explicit key-agreement protocol `Pi_32500` of exact
size at most `2^32500` (Claim 0: `log2_honest_cost = 32500/1`) and security
gap `12797/10000 = 1.2797` at advantage `2^-40` (Claim 1: `eavesdropper_gap =
12797/10000`).

All proof-critical computations use exact integer and rational (`fractions.Fraction`)
arithmetic, and every standalone script executes sequentially in under 20 s
and under 40 MB memory (~14 MB static arrays, ~38 MB measured peak RSS).

## Components

1. `tree_cut/` — Certifies the 10-label (`M = 5`) local rule on the infinite cubic
   tree (Section 10): cut probability at most `0.0808832` and bias at most
   `0.0000175` before the `< 2^-29 < 10^-8` truncation at `k < 15900` (hence
   `nu <= 0.0808833`, `c = 3*nu/2 = 0.12132495`, `|mu| <= 0.0000352`).
   - Run: `sh code/tree_cut/run.sh` (~9 s sequential single-process, ~14 MB static arrays /
     ~38 MB measured peak RSS; compiles `sums.c` into a temporary directory)
   - Expected output: `code/tree_cut/expected-output.txt`

2. `subfunctions/` — Certifies the `4 * 13^2 = 676` rational inequalities in Step 5
   of Lemma 9.8 (proving Lemma 6.1: at most `2^(2D/3 + w)` subfunctions).
   - Run: `python3 -B code/subfunctions/check.py` (< 1 s, ~15 MB RSS)
   - Expected output: `code/subfunctions/expected-output.txt`

3. `protocol/` — Exact verification of `Pi_32500` and circuit-builder tests:
   - `python3 -B code/protocol/check_protocol.py` (~0.3 s, ~25 MB RSS): verifies exact
     size `size(p, Gamma) <= 2^32500` (Lemma 3.1), Definition 2.2 validity, advantage
     bound `eps + 2*eps_id <= 2^-40` (Theorem 6.3), and every inequality of the
     security criterion (Theorem 7.4) for `S = ceil((12797/10000) * 2^32500)`.
     Expected output: `code/protocol/expected/check_protocol.txt`.
   - `python3 -B code/protocol/test_circuit.py` (~15 s, ~25 MB RSS): builds explicit
     Boolean circuits for six toy parameter sets (including a single-formula,
     `theta = 2`, `kappa = 0`, cyclotomic-trinomial `X^18 + X^9 + 1` example mirroring
     `Pi_32500`) and checks exact Alice/Bob node counts, transcript length,
     message bound, and key agreement over 60 random runs each.
     Expected output: `code/protocol/expected/test_circuit.txt`.
