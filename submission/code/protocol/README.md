# The protocol: parameters, size and circuits

| Command | What it does |
|:-|:-|
| `python3 check_protocol.py` | Verifies the exact node count ($\le 2^{41}$), parameter validity, field polynomial irreducibility, advantage ($\le 2^{-40}$) and every hypothesis of Theorem 13.4 for the explicit protocol $\Pi_{41}$ in `data/protocol.json`. |
| `python3 circuit.py toy 0` | Prints a toy instance of the protocol, gate by gate. |
| `python3 test_circuit.py` | Builds and runs seven toy instances (including example 6, which uses the exact four-class, 14-stage structure of $\Pi_{41}$), compares their sizes with formula (9.1), and recomputes their keys from the transcript alone. |

`check_protocol.py` is part of the proof of Proposition 14.1 and stops with `FAILED` if any condition does not hold. It takes the Row 1 constants $c$ and $\Lambda$ from [../monotone](../monotone) and the $r = 8$ base code entropy loss $\Upsilon \le 1/50$ from `data/blocks.json` (verified by [../collisions](../collisions)). Expected outputs are in `expected/`.

The exact size formula (9.1) is in `parameters.py`.

## Data

- `data/blocks.json` has the $r = 8$ base code used by $\Pi_{41}$ and small toy codes for $r \in \{2, 3, 5\}$.
- `data/protocol.json` has the complete parameter set of $\Pi_{41}$ ($\Gamma = 98{,}508$, $r = 8$, $\lambda = 25$, $K = 14$ stages, $\theta = 26$, $\kappa = 10$, classes `["00", "01", "10", "11"]`, labels `4, 4, 3, 3`), the claimed scores $a = 41$ and $\rho = 10039/10000$, and the criterion parameters for Row 1.
- `data/toys.json` has seven toy instances verifying the circuit generator and exact size count.
