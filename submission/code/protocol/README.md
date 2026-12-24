# The protocol: parameters, size and circuits

| Command | What it does |
|:-|:-|
| `python3 check_protocol.py` | Verifies the exact node count ($N^{10} \le 2^{407}$), parameter validity, field polynomial irreducibility, advantage ($\le 2^{-40}$) and every hypothesis of Theorem 13.4 for the explicit protocol $\Pi_{40.7}$ in `data/protocol.json`. |
| `python3 circuit.py toy 0` | Prints a toy instance of the protocol, gate by gate. |
| `python3 test_circuit.py` | Builds and runs seven toy instances, compares their sizes with formula (9.1), and recomputes their keys from the transcript alone. |

`check_protocol.py` is part of the proof of Proposition 14.1 and stops with `FAILED` if any condition does not hold. It takes the Row 1 ($R = 6$) constants $c = 0.131938$ and $\Lambda = 4{,}980{,}000$ from [../monotone](../monotone) and the $r = 8$ base code entropy loss $\Upsilon \le 1/50$ from `data/blocks.json` (verified by [../collisions](../collisions)). Expected outputs are in `expected/`.

The exact size formula (9.1) is in `parameters.py`.

## Data

- `data/blocks.json` has the $r = 8$ base code used by $\Pi_{40.7}$ and small toy codes for $r \in \{2, 3, 5\}$.
- `data/protocol.json` has the complete parameter set of $\Pi_{40.7}$ ($\Gamma = 165{,}117$, $r = 8$, $\lambda = 12$, $K = 15$ stages, $\theta = 24$, $\kappa = 10$, classes `["00", "01", "10", "11"]`, labels `4, 4, 4, 3`), the claimed scores $a = 407/10$ and $\rho = 10003/10000$, and the criterion parameters for Row 1.
- `data/toys.json` has seven toy instances verifying the circuit generator and exact size count.
