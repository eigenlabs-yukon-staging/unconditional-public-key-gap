# Verification Code for `Pi_525500`

This directory contains the computer-assisted verification scripts supporting
`proof.md`, establishing an explicit key-agreement protocol `Pi_525500` of exact
size at most `2^525500` (Claim 0: `log2_honest_cost = 525500/1`) and security
gap `8063/6250 = 1.29008` at advantage `2^-40` (Claim 1: `eavesdropper_gap =
8063/6250`).

All proof-critical computations use exact integer and rational (`fractions.Fraction`)
arithmetic.

## Components

1. `tree_cut/` — Certifies the local rule on the infinite cubic tree (Section 10):
   cut probability at most `0.0801184` and bias at most `0.0000018` before the
   `< 2^-160` truncation at `k < 2^18` (hence `nu <= 0.0801185`, `c = 3*nu/2 =
   0.12017775`, `|mu| <= 0.0000037`).
   - Run: `sh code/tree_cut/run.sh` (~45 s; compiles `sums.c` into a temporary directory)
   - Expected output: `code/tree_cut/expected-output.txt`

2. `subfunctions/` — Certifies the `4 * 13^2 = 676` rational inequalities in Step 5
   of Lemma 9.8 (proving Lemma 6.1: at most `2^(2D/3 + w)` subfunctions).
   - Run: `python3 -B code/subfunctions/check.py` (< 1 s)
   - Expected output: `code/subfunctions/expected-output.txt`

3. `protocol/` — Exact verification of `Pi_525500` and circuit-builder tests:
   - `python3 -B code/protocol/check_protocol.py` (< 1 s): verifies exact size
     `size(p, Gamma) <= 2^525500` (Lemma 3.1), Definition 2.2 validity, advantage
     bound `eps + 2*eps_id <= 2^-40` (Theorem 6.3), and every inequality of the
     security criterion (Theorem 7.4) for `S = ceil((8063/6250) * 2^525500)`.
     Expected output: `code/protocol/expected/check_protocol.txt`.
   - `python3 -B code/protocol/test_circuit.py` (~15 s): builds explicit Boolean
     circuits for six toy parameter sets (including a single-formula, `theta = 2`,
     `kappa = 0`, cyclotomic-trinomial `X^18 + X^9 + 1` example mirroring
     `Pi_525500`) and checks exact Alice/Bob node counts, transcript length,
     message bound, and key agreement over 60 random runs each.
     Expected output: `code/protocol/expected/test_circuit.txt`.
