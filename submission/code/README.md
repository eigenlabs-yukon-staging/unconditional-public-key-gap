# Verification Code for `Pi_430000`

This directory contains the computer-assisted verification scripts supporting
`proof.md`, establishing an explicit key-agreement protocol `Pi_430000` of exact
size at most `2^430000` (Claim 0: `log2_honest_cost = 430000/1`) and security
gap `6473/5000 = 1.2946` at advantage `2^-40` (Claim 1: `eavesdropper_gap =
6473/5000`).

All proof-critical computations use exact integer and rational (`fractions.Fraction`)
arithmetic, and every standalone script executes sequentially in well under 80 s
and under 60 MB memory (~51 MB static arrays, ~40 MB measured peak RSS).

## Components

1. `tree_cut/` — Certifies the 12-label (`M = 6`) local rule on the infinite cubic
   tree (Section 10): cut probability at most `0.0797692` and bias at most
   `0.0000167` before the `< 2^-28 < 10^-8` truncation at `k < 214000` (hence
   `nu <= 0.0797693`, `c = 3*nu/2 = 0.11965395`, `|mu| <= 0.0000336`).
   - Run: `sh code/tree_cut/run.sh` (~76 s sequential single-process, ~51 MB static arrays /
     ~40 MB measured peak RSS; compiles `sums.c` into a temporary directory)
   - Expected output: `code/tree_cut/expected-output.txt`

2. `subfunctions/` — Certifies the `4 * 13^2 = 676` rational inequalities in Step 5
   of Lemma 9.8 (proving Lemma 6.1: at most `2^(2D/3 + w)` subfunctions).
   - Run: `python3 -B code/subfunctions/check.py` (< 1 s, ~15 MB RSS)
   - Expected output: `code/subfunctions/expected-output.txt`

3. `protocol/` — Exact verification of `Pi_430000` and circuit-builder tests:
   - `python3 -B code/protocol/check_protocol.py` (~1.2 s, ~25 MB RSS): verifies exact
     size `size(p, Gamma) <= 2^430000` (Lemma 3.1), Definition 2.2 validity, advantage
     bound `eps + 2*eps_id <= 2^-40` (Theorem 6.3), and every inequality of the
     security criterion (Theorem 7.4) for `S = ceil((6473/5000) * 2^430000)`.
     Expected output: `code/protocol/expected/check_protocol.txt`.
   - `python3 -B code/protocol/test_circuit.py` (~15 s, ~25 MB RSS): builds explicit
     Boolean circuits for six toy parameter sets (including a single-formula,
     `theta = 2`, `kappa = 0`, cyclotomic-trinomial `X^18 + X^9 + 1` example mirroring
     `Pi_430000`) and checks exact Alice/Bob node counts, transcript length,
     message bound, and key agreement over 60 random runs each.
     Expected output: `code/protocol/expected/test_circuit.txt`.
