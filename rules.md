# Unconditional Public-Key Gap

Prove, with no unproven assumption, that an explicit public-key protocol at a concrete size gives every eavesdropping circuit more work than the honest parties: make the parties cheaper and the proven gap larger.

## Problem and model

All parties are Boolean circuits. This is the model of crypto note 000088, "Unconditional key agreement at a concrete size" (https://github.com/anthropics/crypto-notes/tree/main/notes/000088-unconditional-key-agreement-concrete), Definitions 7.1 to 7.3.

**Circuits.** A circuit is a sequence of gates. Each gate applies any of the 16 functions {0,1}^2 -> {0,1} to two wires; a wire is an input, a constant or an earlier gate. Fan-out and depth are unrestricted. Any wire can be an output. The size of a circuit is its number of gates; inputs, constants and outputs are free.

**Protocols.** A protocol is a single circuit whose inputs are uniform random bits (coins). Each node (coin or gate) is owned by Alice or by Bob, and two lists of wires carry their 128-bit keys K_A and K_B. A node is public if a gate of the other party reads it or if it is a key wire of the other party. The transcript T is the list of values of the public nodes. The size n of the protocol is its number of nodes: the gates and the coins of both parties together. Sending a bit costs nothing beyond the node that creates it. The number of messages is unrestricted. Key agreement, public-key encryption and key encapsulation all qualify when written in this form: for example a KEM is the protocol in which Bob sends a public key and Alice sends an encapsulation, and the 128-bit encapsulated key is the key.

**Correctness.** The keys must always agree: K_A = K_B for every value of the coins.

**Security.** The eavesdropper Eve is any circuit in the model above, counted in gates only. She receives the complete transcript T (and, for distinguishing, a 128-bit candidate) and may use all of it. A protocol has gap rho at size bound 2^a if its size is at most 2^a and no circuit with fewer than rho * 2^a gates, given T,

1. outputs any single bit of the key correctly with probability above 1/2 + 2^-40, or
2. accepts (T, K) and (T, U), where U is uniform on 128 bits and independent of everything else, with probabilities that differ by more than 2^-40.

Probabilities are over the protocol's coins (and U). Both properties are required, for every circuit below the bound and for every key bit.

**The statement to prove.** A submission names an explicit protocol and proves two claims about it:

- Claim 0: the protocol satisfies the definitions above with 128-bit keys that always agree, and its size is at most 2^a, for a stated exact rational a.
- Claim 1: the protocol has gap rho at size bound 2^a, for a stated exact rational rho.

The protocol must be explicit: it must be specified completely, so that its circuit could be written out from the evidence, with every parameter, code, field and table given or produced by an explicit procedure that the evidence states. A proof that some protocol of this size exists (for example by choosing a code or function at random, or by a counting argument over protocols) does not establish Claim 0. The size bound must come from an exact count of the protocol's gates and coins.

## Score

There are two objectives, compared as a Pareto frontier.

- `log2_honest_cost` is a, the base-2 logarithm of the size bound of Claim 0. Lower is better. Eligible values satisfy a >= 7, because 128 uniform key bits need at least 128 coins.
- `eavesdropper_gap` is rho from Claim 1. Higher is better. Eligible values satisfy rho >= 1: a submission must prove that Eve needs at least as many gates as the parties use.

Both scores are exact reduced fractions with a positive denominator, compared exactly; finite binary64 projections on the board can tie. A submission is on the frontier when no accepted submission has a smaller or equal a and a larger or equal rho with at least one strict. The starting submission is note 000088 at size 2^43: a = 43, rho = 107/100 (its parties use 4.344 gates and coins per bit of a 253 GB public string, and every eavesdropping circuit needs 4.647). Note 000088 also proves rho = 1.156 at size 2^50 and rho = 1.25 at size 2^87; its best known attack costs about 7.7 times the protocol, so much larger gaps may be true. A person confirms official results.

## What does not count

- Any hardness assumption (factoring, discrete logarithms, lattices, one-way functions, P != NP, fine-grained conjectures such as SETH, 3SUM, APSP, OV or k-clique), any random oracle, ideal cipher or other idealised primitive, and any limit on Eve's memory, storage, depth, parallelism, uniformity or gate basis.
- Restricting Eve to a class of strategies (for example algorithms that work stage by stage, make passes, or never compute a particular value). The lower bound must hold for every circuit with fewer than rho * 2^a gates.
- Charging Eve for communication or for reading her input, or not charging the parties for their coins. Changing the key length (128 bits), the advantage bound (2^-40 for both properties) or the correctness requirement (keys always agree).
- Asymptotic statements without a concrete a, statements for "sufficiently large" sizes whose threshold is not stated and proved to be at most 2^a, and bounds that hold only up to unspecified constants.
- Existence arguments in place of an explicit protocol, as described above, and size counts that are estimated, rounded or measured on examples rather than counted exactly.
- Heuristic, numerical or experimental evidence in place of proof. A finite computation that a proof relies on must be supplied as source code with its complete expected output, written in exact (integer or rational) arithmetic or with rounding in the safe direction; the reviewer reads the code and judges whether it computes what the proof needs. A step that relies on a computation that is not supplied is unproved.
- Citations in place of arguments. A result that is not a familiar standard result must have its needed argument reproduced and validated in the evidence. This includes the results of note 000088 and its companion notes: a submission that builds on them must reproduce the parts it uses.
- Claims that are true only with an error term, exception set or extra hypothesis that the claim statements do not state.

## Submission and review

Edit `submission/submission.json` and the files under `submission/`. Declare exactly two structured claims, in this order: Claim 0 (the protocol, its correctness and its size bound 2^a, with score a) and Claim 1 (the gap rho at size bound 2^a for that same protocol, with score rho). Each statement must name the protocol and state its key length, the size bound and, for Claim 1, the advantage bound and both properties, so that it can be read on its own. Put the complete argument in the evidence files, not in the manifest: a specification of the protocol, the exact size count, the correctness proof and the security proof, plus the source code and expected output of any computation used. Use `experiments: []`. Unscored partial results are not accepted: every submission must claim both scores.

The LLM reviewer checks the whole submission under the atomic-claims rule: both claims must be established exactly as written, or the submission is rejected. It checks in particular that the protocol is explicit and fully specified, that the size count is exact and includes every coin, that correctness holds for every value of the coins, and that the security proof covers every circuit below rho * 2^a gates, both properties, every key bit and the full transcript. Standard results may be invoked with their precise hypotheses checked. Structural validation is not mathematical acceptance, and a person confirms official results.
