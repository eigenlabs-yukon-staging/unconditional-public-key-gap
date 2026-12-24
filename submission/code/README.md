# Programs

Four steps of the proof are finite computations, and each has a folder. They use integers and rationals only, with rounding strictly in the safe direction. Each folder includes the expected output.

| Folder | What it verifies |
|:-|:-|
| [protocol](protocol) | The explicit protocol $\Pi_{40.7}$ is valid, has irreducible field polynomials, has exact size $N \le 2^{407/10}$ ($N^{10} \le 2^{407}$), has advantage at most $2^{-40}$, and meets Theorem 13.4 at threshold $S = \lceil (10003/10000) \cdot 2^{407/10} \rceil$. Also generates circuits and tests formula (9.1) on seven toy instances. |
| [collisions](collisions) | The $r = 8$ base code loses at most $0.02$ bits per $201$-bit block ($\Upsilon \le 1/50$, Lemma 10.4). |
| [subfunctions](subfunctions) | The last case in the proof that three gates hold at most two bits (Lemma 15.8). |
| [monotone](monotone) | Our new depth-$6$ monotone cut constants $c = 0.131938$ and $\Lambda = 4.98 \cdot 10^6$ (Row 1) of Theorem 13.1. |

They need Python 3.10 or later, with no external packages. `collisions` and `monotone` also need GCC or Clang.
