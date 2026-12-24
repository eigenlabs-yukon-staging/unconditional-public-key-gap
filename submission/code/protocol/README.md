# Protocol Verification and Circuit Builder

- `parameters.py` — Shared exact node-counting formulas of Lemma 3.1 (`nodes`,
  `size`, `transcript_bits`, `message_bound`) and the explicit parameter
  specification `pi_32500_spec()` of `Pi_32500` (Section 8).
- `check_protocol.py` — Exact integer and rational verification of Claim 0
  (`size <= 2^32500`) and Claim 1 (`eavesdropper_gap = 12797/10000`) for
  `Pi_32500`. Run with `python3 -B check_protocol.py` and compare with
  `expected/check_protocol.txt`.
- `gates.py`, `circuit.py`, `test_circuit.py`, `data/blocks.json`,
  `data/toys.json` — Explicit Boolean circuit generator implementing
  Construction 2.6 and Section 3, together with end-to-end verification on six
  toy examples (examples 0–4 from the general protocol suite and example 5
  mirroring `Pi_32500`'s single-formula, `theta = 2`, `kappa = 0`,
  cyclotomic-trinomial structure). Run with `python3 -B test_circuit.py` and
  compare with `expected/test_circuit.txt`.
