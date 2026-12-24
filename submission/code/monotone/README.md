# The constants of the random cut

These programs verify $c = 0.131938$ and $\Lambda = 4{,}980{,}000$ for our depth-$6$ monotone cut (Row 1 of Table 2 of `proof.md`).

    ./run.sh        # verifies Λ (check_kernels.py) and c (check_rules.py) for Row 1 (about 1 minute)

The output of the full run is `expected-kernels.txt` followed by `expected-rules.txt`.

| File | Contents |
|:-|:-|
| `constants.json` | The depth R and the constants c and Λ of each row. |
| `kernels.json`, `check_kernels.py` | The numbers of Lemma 17.3, and the check of its four conditions, which give Λ. |
| `rules.json`, `rules.py` | The parameters of the rules of Section 18, and the functions Ψ<sub>t</sub> that they define. |
| `recursion.c`, `check_rules.py` | The distribution of the messages in each round, and from it the bound c. |
| `enclosures.py` | Rational bounds for π, exp and the Gaussian distribution. |
| `convolution.h` | Exact convolution of arrays of integers. |
