# Programs

Four steps of the proof are finite computations, and each has a folder. They use integers and rationals only, with rounding in the safe direction. Each folder includes the expected output.

| Folder | What it verifies |
|:-|:-|
| [protocol](protocol) | The parameters are valid, give the stated sizes and meet the criterion for security. This folder also generates the parties' circuits and counts the cost of the attacks. |
| [collisions](collisions) | The present seven-bit position code has entropy loss at most 3309/50000 per 101-bit block. The historical eight-bit position code has loss at most 0.02 per 201-bit block. |
| [subfunctions](subfunctions) | The last case in the proof that three gates hold at most two bits. |
| [monotone](monotone) | How many edges the random cut takes, and how much it fluctuates. |

They need Python 3.10 or later, with no other packages. `collisions` and `monotone` also need GCC or Clang.

## Replaying the seven-bit position code

From submission/code/collisions run

    gcc -O3 -march=native count.c -o /tmp/count7
    python3 -B check.py /tmp/count7 7

Compare the last three lines of expected-output.txt. The first three are the original code, obtained by omitting the final 7. Both runs use the corresponding data in ../protocol/data/blocks.json. For seven-bit positions the ten trees have two three-leaf chains each, and the erasure calculation in check_ranges.py counts binary integers of weight at most one. All other cases retain weight at most two.
