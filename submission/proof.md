# A security certificate at honest budget 2^(817/20)

I prove the two claims for a single parameter set with gap 5001/5000. The first range of the paper starts at 2^43. Here the honest parties have less than one quarter of that budget. In particular this point is outside the domain of the published range theorem. It requires a separate security check. I apply **Theorem 13.4(b)** of the reproduced paper directly, independently of Theorem 7.4 and Proposition 14.1. A denotes the challenge exponent 817/20. The internal bucket dimension a in the paper is a different parameter.

## One explicit circuit

The full parameter list and verification code are given inline below. The same source is supplied as `code/protocol/single.py` for convenience. The classes are 00, 10, 01 and 11 in that order. The first three use labels 00, 01, 10, 11 and the last uses 00, 01, 1. This gives fifteen stages, with 17 blocks per row and 26-wise independent masks. For the first thirteen stages I use five evaluations with m = 446 and v = 319. The shorter seeds and the smaller interleaving reduce the entropy needed for the early stages. The last two stages have separate parameters and the final label has length one. The search adjusted the entropy and concentration parameters numerically. The final verification takes them as fixed rationals, so the search procedure is unnecessary to the proof.
 The fields that differ from the row beginning at exponent 43 are S0, S1, vartheta, inverse_alpha, ten_beta, lambda, theta, W, classes, labels, stages, excluding range labels and scores. The supplied DATA is authoritative.

Use `p, G = single.instance()` and `circuit.build(p, G, emit)` with the files under code/protocol. This specifies a finite list of coin and gate records with ownership and the two lists of key wires. Use mathematical finite sequences irrespective of host memory limits. The size-dependent selector `member(n)` implements the historical ranges and plays no role here. Construction 8.6 uses the same order of classes, stages, labels, linear forms and fields as the executable description.

For every distinct modulus, single.py applies the Rabin test directly via check_algebra.irreducible. The output lists each polynomial by its nonzero exponents, including zero. For a monic modulus P of degree d the code squares X repeatedly modulo P. Its base-four conversion spaces the bits two apart, which squares a binary polynomial, and XOR eliminates the high terms using the lower terms of P. It tests gcd(P, X^(2^i) + X) = 1 at each positive proper divisor i of d, and X^(2^d) = X modulo P. This suffices because X^(2^d) + X is square-free and its irreducible factors over F2 have exactly the degrees dividing d. A reducible divisor P of degree d would therefore have a factor of proper divisor degree i, contradicting the gcd test at i. No search in a range table is needed to validate any modulus. These fields have the polynomial bases of the paper. The supplied blocks.json entry at r = 8 gives the base code. Lemma 10.4 and the reproduced integer certificate in code/collisions give Upsilon <= 1/50 for this code. The validity checks for the remaining parameters use the selected group count itself. They include the prefix codes, dimensions, available field elements, condenser gcd and output lengths. In particular the protocol uses uniform coins and its key length is 128. Lemma 8.7 gives agreement by induction on the stages for every value of the coins, including unsuccessful buckets. Section 9, Lemma 9.1 and `parameters.nodes` count every coin and gate of both parties with integer ceilings at G = 129864. The output below includes both counts. To compare against the exact real budget, raise nonnegative quantities to the twentieth power. The check verifies that the twentieth power of the count is at most 2^817, and that the twentieth power of the count with one extra group is greater. For the security threshold it verifies (5001/5000)^20 times 2^817 <= (S0 q)^20 with rational arithmetic. Both equivalences follow by strict monotonicity on nonnegative reals. Their sum is at most 2^(817/20).

## Full specification and verification program

The following Python source defines the complete instance. BASE lists the shared data of stages 1 through 13 and the two remaining stages in order. ENTROPY gives all fifteen pairs (chi, nu) separately. The stage dictionaries share their fixed polynomial lists, which are never modified. All fractions in strings are exact. For each sampler field the list gives all nonzero exponents of its binary modulus. Each hash field pair gives the degree and the middle exponent of its monic trinomial with constant term one. All other field and circuit conventions are those in the reproduced construction. The functions called here are supplied under code/protocol alongside the source for this program.

```python
"""Instantiate Construction 8.6 and verify Theorem 13.4(b) at one exact size."""
from fractions import Fraction
from math import ceil

from check_ranges import advantage, check_criterion, check_valid, require
from parameters import Parameters, load, nodes, size, transcript_bits

A = Fraction(817, 20)
RHO = Fraction("5001/5000")
GROUPS = 129864
DATA = {
    'S0': '4.36248',
    'S1': '0.0059967',
    'row': 1,
    'vartheta': ['0.00394587', '0.00875404', '0.01461294', '0.02175219', '0.03045159', '0.04105206'],
    'inverse_alpha': [286, 262, 239, 219, 201, 183, 168, 153, 140, 127, 115, 104, 94, 78, 54],
    'ten_beta': [59, 57, 55, 53, 51, 49, 47, 45, 43, 41, 39, 37, 35, 34, 32],
    'r': 8,
    'lambda': 17,
    'g': 0,
    'c0': 0,
    'theta': 26,
    'W': 20,
    'k1': 51,
    'd0': 14,
    'kappa': 10,
    'key_bits': 128,
    'classes': ['00', '10', '01', '11'],
    'labels': [['00', '01', '10', '11'], ['00', '01', '10', '11'], ['00', '01', '10', '11'], ['00', '01', '1']],
}
BASE = [
    {'sampler_field': [22, 1, 0], 'mu': 11, 'f': 5, 'm': [446, 105], 'v': [319, 36], 'eta': 62, 'log3_C': 8}
] * 13 + [
    {'sampler_field': [22, 1, 0], 'mu': 11, 'f': 4, 'm': [340, 45], 'v': [278, 5], 'eta': 67, 'log3_C': 9},
    {'sampler_field': [22, 1, 0], 'mu': 5, 'f': 2, 'm': [155, 62], 'v': [182, 81], 'eta': 66, 'log3_C': 9}
]
ENTROPY = [('61/4', 258), ('123/8', 257), ('31/2', 256), ('63/4', 253), ('61/4', 258), ('123/8', 257), ('31/2', 256), ('63/4', 253), ('61/4', 258), ('123/8', 257), ('31/2', 256), ('63/4', 253), ('61/4', 258), ('123/8', 173), ('31/2', 76)]
DATA["stages"] = [dict(s, chi=x, nu=y) for s, (x,y) in zip(BASE, ENTROPY)]


def instance():
    return Parameters(DATA), GROUPS


def main():
    p, g = instance()
    require(g > 0, "positive number of groups")
    # Direct field certification. A tuple lists all nonzero exponents.
    from check_algebra import irreducible
    fields = set()
    for st in DATA["stages"]:
        fields.add(tuple(st["sampler_field"]))
        for key in ("m", "v"):
            degree, middle = st[key]
            require(0 < middle < degree, "trinomial")
            fields.add((degree, middle, 0))
    for exponents in sorted(fields):
        require(tuple(sorted(set(exponents), reverse=True)) == exponents, "ordered exponents")
        require(exponents[-1] == 0, "nonzero constant term")
        modulus = sum(1 << i for i in exponents)
        require(irreducible(modulus), "Rabin test")
        print("irreducible over F2, exponents", *exponents)
    check_valid(p, g)
    a, b = nodes(p, g)
    n20 = 2 ** 817
    require((a + b) ** 20 <= n20 < size(p, g + 1) ** 20, "exact size comparison")
    q = p.group_bits * g
    S0, S1 = Fraction(DATA["S0"]), Fraction(DATA["S1"])
    S = ceil(S0 * q)
    increment = ceil(S1 * q)
    require(S0 * q > q + p.first_seed_bits, "input length")
    require(RHO ** 20 * n20 <= (S0 * q) ** 20 and S0 * q <= S <= 2 ** 42, "threshold and logarithm")
    require(0 < increment <= Fraction(q, 10), "rounded increment")
    error = advantage(p, g)
    require(error <= Fraction(1, 2 ** 40), "total advantage")
    theta, xi, y, needed = check_criterion(p, DATA, g, 42)
    print("A rho", A, RHO)
    print("r b lambda stages", p.r, p.code.b, p.lam, len(p.stages))
    print("groups, public bits per group", g, p.group_bits)
    print("q, initial seed bits, transcript bits", q, p.first_seed_bits, transcript_bits(p, g))
    print("Alice, Bob, total nodes", a, b, a + b)
    print("size at one more group", size(p, g + 1))
    print("20th powers of the sizes bracket 2^817")
    print("S0, S1", S0, S1)
    print("S, S-plus", S, S + increment)
    print("20th power threshold check passed")
    print("upper bound on total advantage in units of 2^-60", ceil(error * 2 ** 60))
    print("cut row, number of intervals", DATA["row"], len(DATA["vartheta"]))
    print("ceiling of 10^9 Theta_0/q", ceil(theta * 10 ** 9))
    print("floor of 10^9 Xi_K1/q", xi * 10 ** 9 // 1)
    print("floor of 10^9 min y_0/q", y * 10 ** 9 // 1)
    print("ceiling of 10^9 required y_0/q bound", ceil(needed * 10 ** 9))
    print("All checks passed.")


if __name__ == "__main__":
    main()
```

## The security comparison

Put q = 454395174912, S = ceil((4.36248)q) and S-plus = S + ceil((0.0059967)q). Use random-cut row 1 (c = 129957/1000000, Lambda = 24700000). For each j take alpha_j as the reciprocal of the corresponding inverse_alpha entry and beta_j as the ten_beta entry divided by ten. The vartheta entries are ratios to q, with initial zero implicit. These are all rational numbers. The code checks the actual integer increment is positive and at most q/10, S exceeds q plus the initial seed length, and log2 S <= 42.

Apply the arithmetic of Section 14, Step 3, at the single group count G. No monotonicity in the group count is needed. In `check_ranges.check_criterion` all lengths and gate counts are normalized by q. Entropy requirements are bounded above, including the sampled length of the following stage, the exclusion bound, the multiplicity loss and the initial seed. The test compares the upper bound for the last required increment against S1 <= (S-plus - S)/q. The code uses S0 + S1 + 2/q as an upper bound on S-plus divided by q, S1 as a lower bound on the normalized increment, and S0 as a lower bound on S/q. These substitutions are conservative because c, gamma_j and phi_j are positive and the variance penalty is nondecreasing in the variance. Exponential denominators are bounded below by the positive partial sums rounded down, square roots above by integer square roots plus one in the indicated units.

For each of the 6 intervals the recursion starts from y_(K+1) = y_K = 0. Each lower bound on Xi is used to calculate a feasible previous y divided by q by rounding downward. The code checks monotonicity and the second inequality of the criterion involving min(y_(j+1), S) at every stage. The minimum initial y_0/q is compared to S0 + 1/q + 0.26(q + ell_0)/q, which suffices after rounding S. Thus the witnesses meet both inequalities for every interval, including empty stages.

The separate `advantage` computation uses the actual number of groups and bounds epsilon + 2 epsilon_id with the upper tail remainder and the sampling error for the affine bijections. Its upper bound in units of 2^-60 is at most 1048576. Hence part (b) holds with advantage at most 2^-40 for both prediction of each key bit and distinguishing the full key from independent uniform, given the entire transcript. The last threshold comparison is (5001/5000) times 2^(817/20) <= S0 q <= S, with the same budget used for the honest parties. This covers all circuits of the required size, without charging for input access or restricting the way the transcript is used.

Run `python3 -B code/protocol/single.py` from submission/. The complete expected output is also in code/protocol/expected/single.txt.

```
irreducible over F2, exponents 22 1 0
irreducible over F2, exponents 155 62 0
irreducible over F2, exponents 182 81 0
irreducible over F2, exponents 278 5 0
irreducible over F2, exponents 319 36 0
irreducible over F2, exponents 340 45 0
irreducible over F2, exponents 446 105 0
A rho 817/20 5001/5000
r b lambda stages 8 201 17 15
groups, public bits per group 129864 3499008
q, initial seed bits, transcript bits 454395174912 1909 454437902077
Alice, Bob, total nodes 1217915240778 763943290733 1981858531511
size at one more group 1981873746954
20th powers of the sizes bracket 2^817
S0, S1 54531/12500 59967/10000000
S, S-plus 1982289862651 1985014734197
20th power threshold check passed
upper bound on total advantage in units of 2^-60 1046788
cut row, number of intervals 1 6
ceiling of 10^9 Theta_0/q 3538338
floor of 10^9 Xi_K1/q 116873527
floor of 10^9 min y_0/q 4624129859
ceiling of 10^9 required y_0/q bound 4622480002
All checks passed.
```

The following is the supporting paper from Anthropic crypto note 000088. Its original examples, tables and parameter checks refer to its own family. The new application above uses its general lemmas and their reproduced evidence.

### File locations for the computations

The directory containing check_ranges.py is submission/code/protocol. Its parent is submission/code. The program reads constants.json directly from the monotone subdirectory of that parent, namely submission/code/monotone/constants.json. The protocol tables are in submission/code/protocol/data. All lookups use the source file location independently of the current working directory.

### Integer arithmetic in the random-cut certificate

The attached version of `code/monotone/convolution.h` makes the products in Shoup reduction explicitly 64-bit. Let B = 2^32, 0 <= x < B, 0 <= a < p < 2^30, w = floor(Ba/p) and t = floor(xw/B). Then

    0 <= xa/p - t = (x/B)(Ba/p - w) + (xw/B - t) < 2.

Thus 0 <= xa - tp < 2p < B. The two products in the difference fit in 62 bits and the quotient computation uses xw < B^2. The difference fits in an unsigned 32-bit word before the final conditional subtraction. This covers arbitrary limbs in put_plane as well as the smaller butterfly arguments. It also proves equality with the original unsigned low-word calculation for every input. The resulting transform and expected outputs are unchanged.

In square_planes, the remaining low-word operations compute modulo B by design. For the odd prime p, updating r to r(2-rp) squares the error 1-rp, so the loop reaches rp = 1 modulo B. With x < p, the low word m of x^2 r makes the low words of mp and x^2 equal. Hence the difference of their high words equals (x^2-mp)/B exactly. Adding p puts this in [0,2p), and reduction gives x^2/B modulo p. The final scale cancels this factor and the lengths of all unnormalized inverse transforms. The three increasing prime moduli give the mixed-radix digits x0, x1 and x2 of the nonnegative entry by successive subtraction and modular division. The checked product bound makes that representation unique. Returning x1 + p1 x2 rounds the entry divided by p0 down, as required.

The complete paper source follows, in reading order (Parts I to IV and references).

\documentclass[11pt]{article}\usepackage{series}
%% ---- macros.tex ----
\usepackage{microtype}
\usepackage[font=small,labelfont=bf]{caption}
\usepackage{alltt}
\numberwithin{equation}{section}\setlength{\emergencystretch}{3em}\setlist{itemsep=2pt,topsep=4pt}
\makeatletter
\tikzset{arr/.style={-{Stealth[length=2mm]}},box/.style={draw,rounded corners=2pt,align=center,inner sep=5pt,font=\small}}
\newcolumntype{L}[1]{>{\raggedright\arraybackslash}p{#1}}
\colorlet{alice}{blue!65!black}
\colorlet{bob}{orange!85!black}
\newcounter{app}
\newcommand{\classP}{\mathsf{P}}
\newcommand{\NP}{\mathsf{NP}}
\newcommand{\bits}{\{0,1\}}
\newcommand{\ip}[2]{\langle #1,#2\rangle}
\newcommand{\ind}[1]{[\,#1\,]}
\newcommand{\F}{\mathbb{F}}
\newcommand{\msgs}{\mathbf{m}}
\DeclareMathOperator{\size}{size}
\newcommand{\Tree}{\mathbb{T}}
\DeclareMathOperator{\bw}{bw}
\newcommand{\eps}{\varepsilon}
\newcommand{\Samp}{\mathcal{S}}
\newcommand{\Excl}{\mathcal{D}}
\DeclareMathOperator*{\E}{\mathbb{E}}
\newcommand{\step}[2]{\par\smallskip\noindent\emph{Step #1: #2.}}
\newcommand{\R}{\mathbb{R}}
\DeclareMathOperator{\tr}{tr}
\newcommand{\signs}{\{\pm1\}}
\DeclareMathOperator{\Var}{Var}
\theoremstyle{definition}\newtheorem*{definition*}{Definition}
\newcommand{\Z}{\mathbb{Z}}
\DeclareMathOperator{\dist}{dist}
\newcommand{\ep}[1]{\href{https://eprint.iacr.org/#1}{ePrint #1}}
\makeatother
\newcommand{\partheading}[2]{\section*{\LARGE Part #1.\quad #2}\addcontentsline{toc}{part}{Part #1.\texorpdfstring{\quad}{ }#2}}
\definecolor{redhalf}{HTML}{B8350F}
\definecolor{bluehalf}{HTML}{0063A0}


\title{Unconditional Key Agreement at a Concrete Size}
\begin{document}
\maketitle

%% ---- abstract.tex ----
\begin{abstract}\noindent
In the protocol we describe, two parties agree on a $128$-bit key with $2^{43}$ gates and random bits altogether. We prove unconditionally that an eavesdropping Boolean circuit needs $7\%$ more gates than that. The margin widens to $25\%$ at size $2^{87}$. The parties make one pass over a public random string, after which the eavesdropper faces a chain of twenty look-ups in it. To show that she cannot follow the chain to its end, we first cut her circuit into two halves that cannot tell each other their inputs, then prove that the halves are forced to take turns. From this proof we also obtain a function in $\classP$ that takes more than $5N$ gates to compute, even on average, at every input length $N\ge2^{65}$. Similar cuts underlie the asymptotic lower bounds of McGuire, Schlesinger and Williams. Our result is strictly about gates: it disregards the $253$\,GB of transmitted data, and a machine with random-access memory finds the key with little effort.
\end{abstract}


\partheading{I}{The idea}

%% ---- intro.tex ----
\section{Introduction}\label{sec:intro}
Is it possible to prove, without any assumption, that a key exchange is harder to break than to run? Security against every polynomial-time eavesdropper would imply $\classP\ne\NP$. Following Merkle \cite{Merkle78}, we set the much weaker goal of forcing the adversary, Eve, to do more work than Alice and Bob by some factor. This factor is called the \emph{gap}. Merkle obtains a quadratic gap using an ideal hash function. Cachin and Maurer \cite{CM97} avoid the need for one by limiting Eve's memory. Our setting allows neither the hash function nor the memory limit.

Everyone in this paper is a Boolean circuit. Any gate with two inputs is permitted, and depth and fan-out are unrestricted. The \emph{size} of a protocol is the number of gates and random bits (\emph{coins}) used by both parties together. For Eve, who receives the complete transcript of one execution, we count only gates.

\begin{theorem}[see Theorem~\ref{unconditional-key-agreement-concrete:thm:ka}]\label{thm:explicit}
For every $n\ge2^{43}$ there is an explicit protocol of size at most $n$ in which the parties always agree on a $128$-bit key, and no circuit with fewer than $1.07n$ gates distinguishes the key from a uniform string with advantage above $2^{-40}$. The gap $1.07$ rises to $1.156$ from $n=2^{50}$ on, and to $1.25$ from $n=2^{87}$ on.
\end{theorem}

A gap of $1.07$ does not protect anyone. Its interest, as with the feeble one-wayness of Hiltgen \cite{Hil92}, is that it holds against all circuits. Moreover, it does so at a concrete size that would be feasible for present machines. The gap proved in a companion note \cite{note-unconditional-pke} tends to infinity, but it holds only from an extremely large size, which the proof there does not specify.

Because so little is known about circuits, even $7\%$ is difficult to achieve. Our parties use $4.34$ gates and coins per bit of the transcript, and their key is a polynomial-time function of that transcript. This means we must prove that the function requires more than $4.34$ gates per input bit. For explicit Boolean functions, Li and Yang \cite{LY21} proved a bound of $3.1$. Recent papers have proved $4$ \cite{MS26}, $4.56$ \cite{MSW26}, more than $5$ \cite{Cir26} and more than any constant \cite{Wei26,Zho26}. These bounds concern other functions, and those above $4$ hold for large lengths that are not specified. We need a bound for the key, on average and at a given length. As a result, our security proof is also a circuit lower bound of this kind.

\begin{theorem}[see Theorem~\ref{unconditional-key-agreement-concrete:thm:lower}]\label{thm:fiveN}
There is a function $f\colon\bits^*\to\bits$, computable in polynomial time, such that for every $N\ge2^{65}$ every circuit with at most $5N$ gates agrees with $f$ on at most a fraction $1/2+2^{-40}$ of $\bits^N$. For $4.7N$ gates the same holds for every $N\ge2^{44}$.
\end{theorem}

In Sections~\ref{sec:lookups} and~\ref{sec:stages} we describe how the protocol exploits a circuit's lack of random access to its input. The proof, discussed in Sections~\ref{sec:cut} and~\ref{sec:turns}, uses the fact that a small circuit can be cut into two halves that cannot communicate their inputs to each other. The attacks are presented in Section~\ref{sec:attacks}. This first part is informal and self-contained, with all its numbers quoted for $n=2^{43}$. We specify the protocol and count its gates in Part~II, which begins on page~\pageref{sec:model}. The proof occupies Parts~III and~IV, starting on page~\pageref{sec:plan}, and four of its steps are done by computer.



%% ---- lookups.tex ----
\section{What a look-up costs}\label{sec:lookups}
A computer fetches a word from memory in one step. A circuit lacks this ability: its wiring is fixed before the address is known. Any stored bit might be the one requested, so every one must be wired in, at two gates apiece in the multiplexer of Klein and Paterson \cite{KP80}, and Paul \cite{Pau77} showed that no multiplexer is cheaper. We call this a \emph{pass} over the string. The cost depends on the amount stored and almost not at all on the amount fetched. Indeed, if we divide the string into rows, one pass fetches something from every row, at a different position in each. Any positions can be used if they are known by the start of the pass. Holmgren and Rothblum \cite{HR24} show that a circuit of linear size can even fetch many positions without regard to rows.

In our protocol Alice will toss $q$ coins and each party will make one pass over them. All this costs $5q$ using multiplexers, and the most we can prove is that Eve needs $4.65q$. We need a cheaper pass if we are to get below that. Luckily, the parties are not tied to bits of the string itself. They can just as well fetch bits of an encoding, provided the codeword as a whole retains almost all of the information. We can therefore choose a code that is cheap to read.

The basic construction is a tree of AND gates (Figure~\ref{fig:code}). We feed the bits of a position $z$ to its leaves and XOR one stored bit into every wire. The output is bit $z$ of the codeword. Its formula in the smallest case is
\[(z_1+x_1)(z_2+x_2)+x_0\;=\;z_1z_2+x_2z_1+x_1z_2+(x_1x_2+x_0).\]
The values at the four positions determine the coefficients, and through them the stored bits $x_1$, $x_2$ and $x_0$. As the tree grows, each further AND gate is accompanied by two XOR gates and two stored bits, and therefore \emph{three gates hold two bits}. A multiplexer needs four gates to hold as much. Our code is a sum of several such trees, whose leaves read different parities of an $8$-bit position. It holds a \emph{block} of $201$ bits in $320$ gates and cuts the cost of the coins and the two passes from $5q$ to $4.2q$. With this saving we have a little left over for the rest of the protocol.

\begin{figure}[ht]
\centering
\begin{tikzpicture}[x=1.65cm,y=0.72cm,font=\small,g/.style={draw,rounded corners=2pt,minimum width=0.95cm,minimum height=0.5cm,inner sep=2pt},s/.style={g,fill=black!12}]
\foreach \i/\h in {1/3,2/2,3/1,4/0} {\node (z\i) at (0.2,\h) {$z_\i$}; \node[s] (x\i) at (1,\h) {$+\,x_\i$}; \draw[arr] (z\i) -- (x\i);}
\node[g] (a) at (2,2.5) {AND}; \node[g] (b) at (2,0.5) {AND};
\node[s] (x5) at (3,2.5) {$+\,x_5$}; \node[s] (x6) at (3,0.5) {$+\,x_6$};
\node[g] (c) at (4,1.5) {AND}; \node[s] (x0) at (5,1.5) {$+\,x_0$};
\node[anchor=west] (o) at (5.7,1.5) {bit $z$ of the codeword};
\foreach \u/\v in {x1/a,x2/a,x3/b,x4/b,a/x5,b/x6,x5/c,x6/c,c/x0,x0/o} \draw[arr] (\u) -- (\v);
\end{tikzpicture}
\caption{A code that is cheap to read. Ten gates hold the seven stored bits $x_0,\dots,x_6$.}\label{fig:code}
\end{figure}

No code can improve on three gates for two bits, a fact we will use against Eve. Suppose a circuit with $w$ outputs reads an address and some stored bits, and let $D$ be the number of its gates that depend on the address. The circuit computes some function of the address for each setting of the stored bits. Following Nechiporuk \cite{Nec66}, we ask how many bits it takes to specify the function. The answer is certainly at most $D+w$. Each of those gates has one input that depends on the address, so it can have at most one that does not. A list of those bits and any constant outputs specifies the function. A case analysis sharpens the bound to
\begin{equation}\label{eq:twothirds}
\tfrac23D+w
\end{equation}
(Lemma~\ref{unconditional-key-agreement-concrete:lem:subfunctions}). This tells us that even the cleverest preparation of the string leaves a circuit with work to do once the address arrives: it must use another $1.5$ gates for each bit of information it might be asked for.



%% ---- stages.tex ----
\section{One pass for the parties, twenty for Eve}\label{sec:stages}
We build on key agreement in the bounded-storage model \cite{Mau92,CM97}. Alice publishes a random \emph{public string} of $q\approx2^{41}$ bits, or $253$\,GB, in rows of $29$ blocks. Each party chooses a secret position for every row and then makes one pass, storing the $29$ code bits at that position as its \emph{symbol} for the row. The parties then disclose their positions in a sample of the rows. They find the rows where the positions agree and hash those symbols to a short \emph{seed}. (Section~\ref{unconditional-key-agreement-concrete:sec:protocol} finds these rows without comparing positions one by one.)

In the bounded-storage model the parties can stop at the seed, because Eve is forced to forget part of the string before she hears the positions. Our Eve remembers everything. She learns the seed in one pass, for less than half of the parties' cost.

But her pass had to wait until the positions were disclosed, by which time the parties had made theirs. They can use this difference many times over, as pictured in Figure~\ref{fig:passes}. The protocol runs in twenty \emph{stages}. Stage $j$ compares positions in a new sample and yields a seed $\sigma_j$. All the messages of this stage are masked with bits stretched from $\sigma_{j-1}$. The chain leads from a public seed $\sigma_0$ to the key, $\sigma_{20}$. The parties do every stage from their stored symbols, which are $201$ times shorter than the string. Eve cannot read the positions of a stage until she has finished the one before, so she seems to need a new pass for each.

\begin{figure}[ht]
\centering
\begin{tikzpicture}[font=\small,bar/.style={draw,fill=black!12,minimum height=0.55cm},pass/.style={-{Stealth[length=3.2mm,width=3.6mm]},line width=2.6pt}]
\foreach \p/\s/\who in {a/0/Alice and Bob,e/8.3/Eve} {
 \node[font=\small\bfseries] at (\s+3.3,3.6) {\who};
 \node[bar,minimum width=6.6cm] (\p t) at (\s+3.3,2.9) {public string};
 \node (\p0) at (\s+0.3,0) {$\sigma_0$}; \node (\p1) at (\s+1.8,0) {$\sigma_1$}; \node (\p2) at (\s+3.3,0) {$\sigma_2$};
 \node (\p3) at (\s+4.7,0) {$\cdots$}; \node (\p4) at (\s+6.1,0) {$\sigma_{20}$};
 \foreach \u/\v in {0/1,1/2,2/3,3/4} \draw[arr] (\p\u) -- (\p\v);}
\node[bar] (k) at (3.3,1.35) {stored symbols};
\draw[pass] (at) -- node[left=2pt] {pass} (k);
\foreach \v in {1,2,4} {\draw[arr] (k) -- (a\v); \draw[pass] (et.south -| e\v) -- node[left=2pt] {pass} (e\v);}
\end{tikzpicture}
\caption{The parties know their own positions from the start. Eve learns the positions of each stage from the seed before it.}\label{fig:passes}
\end{figure}

Eve's problem can be stated without reference to the parties. Because they are careful not to disclose the same secret twice, every message is uniformly random and independent of the string. Hence the transcript is just random bits. The key is a fixed function of them: $\sigma_0$ unmasks the first messages, the messages name symbols to look up, the symbols hash to $\sigma_1$, and the later stages go the same way. From this viewpoint, the masks do not have to be a cipher. They are there only to make a random seed name a random sample, which they can do with limited independence.

Every stage must sample from the whole string, because assigning a separate twentieth to each would make Eve's twenty passes the equivalent of one. At the same time, the parties are themselves circuits, and almost none of the margin would be left if they searched all their stored symbols twenty times. Each party shortens these searches by secretly dealing its symbols into six piles and using a given pile in only a few stages. As far as Eve knows, any part of the string can still turn up in any stage. Table~\ref{tab:costs} lists the costs of all this.

\begin{table}[ht]
\centering\small
\begin{tabular}{@{}lr@{}}
\toprule
Alice's coins for the public string & $1.000\,q$\\
Alice's pass and Bob's pass & $3.184\,q$\\
dealing and searching the stored symbols & $0.117\,q$\\
everything else & $0.043\,q$\\
\midrule
size of the protocol & $4.344\,q$\\
what we prove that Eve needs & $4.647\,q$\\
\bottomrule
\end{tabular}
\caption{The costs at size $2^{43}$, for a public string of $q$ bits. The ratio of the last two lines is the gap of $1.07$.}\label{tab:costs}
\end{table}



%% ---- cut.tex ----
\section{Cutting Eve in two}\label{sec:cut}
A tempting argument is that Eve spends $1.5q$ gates between learning one seed and learning the next, for a total of $30q$. However, a circuit does not necessarily have a moment when it learns a seed. It may never compute one. Because its input determines all the seeds, there is also no time when a seed is unknown to it. Although the circuit sees everything, we must find real ignorance somewhere inside it.

This ignorance appears when we split the circuit. If we treat the masked messages as fixed, the circuit's inputs are the $q$ bits of the public string and the few bits of $\sigma_0$. We color each input and each gate red or blue. The two halves can be viewed as players, Red and Blue, who talk along the wires between them. If Red holds $q/2$ inputs and fewer than $q/2$ wires lead from Red to Blue, then there is something about the string that Blue will never know. This method is classical for planar circuits \cite{Tho79,LT80}, which always have very small cuts. A general circuit could be an expander, where every balanced cut contains a constant fraction of the wires. We can still work with a constant fraction, provided the constant is small enough. McGuire, Schlesinger and Williams \cite{MSW26} do exactly this in deriving a lower bound of $4.56$ gates per input bit from the cutwidth of cubic graphs.

We can find out how small by drawing a circuit with $q$ inputs and $S$ gates as a graph, with a two-way fork wherever a value is used again. Since the gates read $2S$ wires and there are $S+q$ values, the number of forks is roughly $S-q$. Gates and forks have degree three. An input is a leaf. When we snip it off, the vertex it hung from becomes just a point on an edge. The resulting cubic graph has roughly
\[S+(S-q)-q=2(S-q)\]
vertices, with the inputs scattered along its edges.

Assume we can divide any cubic graph in half by cutting $c$ edges per vertex. Assume also that the cut is random enough that the inputs are shared evenly and as many cut wires point one way as the other. Then $c(S-q)$ wires lead out of each half, leaving it with
\begin{equation}\label{eq:hidden}
h=q/2-c(S-q)
\end{equation}
\emph{hidden bits}, which the other half never learns. This number is positive whenever the circuit has fewer than $1+1/(2c)$ gates for each input. We are aiming for a threshold above the parties' figure of $4.34$.

\begin{center}\small
\begin{tabular}{@{}lll@{}}
\toprule
 & $c$ & gates for each input\\
\midrule
Monien and Preis, for all large cubic graphs \cite{MP06} & $1/6$ & $4$\\
Gaspers, for all large cubic graphs \cite{Gas26} & $0.1399$ & $4.57$\\
our cut at size $2^{43}$ & $0.130$ & $4.85$\\
our cut from size $2^{80}$ on & $0.123$ & $5.07$\\
a limit set by random cubic graphs \cite{LM23} & $0.1032$ & $5.84$\\
\bottomrule
\end{tabular}
\end{center}

The cut of Monien and Preis falls short of this target. The constant of Gaspers's Gaussian sweep beats it in the limit. Gaspers's estimates fall below $c=0.15$ only if the weights extend past distance $100$, so the graphs would have to be far larger than ours. Entries to the CircuitBreaker benchmark \cite{Cir26}, which start from \cite{MSW26}, also use a single balanced random cut produced by a Gaussian rule on the tree, and they report $c<0.1224$ in the limit. We need a cut at a given size. We construct it in Part~IV, using the method of a companion note \cite{note-cubic-bisection-tree-bound}. On the infinite cubic tree, local rules produce good cuts. One puts independent Gaussians on the vertices and smooths them so that neighbors have close values, as in the Gaussian waves of Cs\'oka, Gerencs\'er, Harangi and Vir\'ag \cite{CGHV15}, which Lyons \cite{Lyo17} used to bisect random cubic graphs. The remaining steps are to take signs and then to tidy the boundary by a few rounds of message passing. The companion note shows that the tree is the worst case, in the sense that any such rule can be moved to any cubic graph without increasing the probability that an edge is cut.

Another difficulty arises when we work at a concrete size. If a rule looks farther, it cuts fewer edges, but more of the colors depend on each other, making the halves less even. For our rule, which looks to distance $34$, the standard bound allows a sum of the colors to have $3\cdot2^{34}$ times the variance it would have if they were independent. That would mean fluctuations of $8\%$ of the string or more, whereas the hidden bits are less than $3\%$. Because of this, we use a monotone rule, where raising a value can only turn vertices from blue to red. The variance bound we prove for this rule in Theorem~\ref{unconditional-key-agreement-concrete:thm:monotone} is $2000$ times smaller and is sufficient for our purposes.



%% ---- turns.tex ----
\section{Why the halves must take turns}\label{sec:turns}
A narrow cut is not yet a proof. Red and Blue could send each other just the sampled rows and follow the chain to its end with very little talk. The cut is there to force the look-ups to happen one after another. It has this effect because, for half of a circuit, there is a time when a seed is still unknown.

We list the gates in a valid order of evaluation, as in Figure~\ref{fig:turns}, and divide this list into twenty \emph{intervals}, one for each stage. Every seed depends on the inputs of both halves, but we will use only Red's inputs in odd stages and only Blue's in even stages. We claim the following:
\begin{quote}
At the end of interval $j$, the seed $\sigma_j$ still looks uniform to Blue if $j$ is odd, and to Red if $j$ is even.
\end{quote}

\begin{figure}[ht]
\centering
\begin{tikzpicture}[font=\small]
\fill[redhalf!12] (0,1.9) rectangle (14.6,2.9); \fill[bluehalf!12] (0,0) rectangle (14.6,1);
\node[anchor=west,text=redhalf] at (0.1,2.4) {\textbf{Red}}; \node[anchor=west,text=bluehalf] at (0.1,0.5) {\textbf{Blue}};
\foreach \x in {1.4,5.9,9.5,12.4,14.6} \draw[black!45,densely dotted] (\x,-0.55) -- (\x,2.9);
\foreach \a/\b/\y/\col/\j in {1.4/5.9/2.4/redhalf/1,5.9/9.5/0.5/bluehalf/2,9.5/12.4/2.4/redhalf/3}
 {\fill[\col,rounded corners=2pt] (\a,\y-0.3) rectangle (\b,\y+0.3); \node[text=white] at ({(\a+\b)/2},\y) {look-up \j};}
\draw[arr] (5.9,2.1) -- node[right] {$\sigma_1$} (5.9,0.8);
\draw[arr] (9.5,0.8) -- node[right] {$\sigma_2$} (9.5,2.1);
\draw[arr] (12.4,2.1) -- node[right] {$\sigma_3$} (12.4,0.8);
\node at (13.5,0.5) {$\cdots$};
\foreach \x/\j in {3.65/1,7.7/2,10.95/3} \node at (\x,-0.35) {interval \j};
\node at (13.5,-0.35) {$\cdots$};
\end{tikzpicture}
\caption{Eve's gates in order of evaluation. A half cannot start its look-up until it knows the previous seed, and the look-up takes at least a whole interval. Meanwhile the gates of the other half go to waste.}\label{fig:turns}
\end{figure}

Let $j$ be an odd stage. The claim for the previous stage guarantees that Red starts the interval knowing nothing about $\sigma_{j-1}$. (The induction begins by treating $\sigma_0$ as if it came from Blue.) During the interval the halves may talk back and forth any number of times, and Blue may even tell Red the seed. We eliminate this conversation by being generous to Blue. We give it every earlier red value that it reads by the end of the interval, as well as Red's whole \emph{strategy} for the interval. The strategy is the function that specifies how Red's gates would answer anything Blue might send. This gift, the values and the strategy together, enables Blue to play out the interval alone.

The gift does not depend on $\sigma_{j-1}$, as it is fixed by what Red knew at the start of the interval. We can also check that it is short. A strategy is a function of Blue's messages with Red's knowledge stored in it, and three gates hold only two bits. At that rate, every red gate in the interval contributes two thirds of a bit to the gift. Every wire that has crossed to Blue contributes one bit.

If the gift is shorter than Red's half of the string, we recover the bounded-storage model. Blue holds a digest of Red's inputs that was computed without knowing the seed. The seed then picks a random sample of symbols, and this sample catches its share of the entropy missing from the digest. The hash converts that share into a $\sigma_j$ that is uniform to Blue \cite{NZ96,Vad04}, as claimed for stage $j$. The exchange of roles from one stage to the next is the alternating extraction of Dziembowski and Pietrzak \cite{DP07}, with intervals of gates acting as the messages. Pointer chasing in communication complexity \cite{NW93} is another setting in which two players must take turns. In pointer chasing the model limits the number of rounds; in our construction the supply of gates forces the turns. By the end of the last interval Eve has given her answer. It lengthens the gift by one bit, and the key is still uniform.

\subsection*{How many gates this covers}
Between them the intervals must cover the circuit, yet each must be short enough that its gift is short. We ignore all error terms and work backwards from the output, where each half has $h$ hidden bits. Half of the gates in an interval are of the relevant color, so the gift grows by a third of a bit with every gate. We conclude that an interval can have three gates for every hidden bit, and that the last one can have $3h$.

That is very few gates. Things improve earlier in the circuit, where more bits are hidden because fewer wires have crossed. An edge leads from Red to Blue with probability $c/3$, and each gate still to come accounts for two edges. (This can fail for a gate that reads a new input, but an unread input is likewise hidden.) From this count we find $h+2cy/3$ hidden bits at a point with $y$ gates to come, and the interval ending there can have $3h+2cy$ gates. Going back by one stage takes
\[y\quad\text{to}\quad(1+2c)\,y+3h.\]
This is geometric growth, so enough stages will cover the circuit if any bits at all are hidden at the output. Our cut leaves some hidden in circuits with up to $4.85$ gates per input, and twenty stages take us as far as $4.81$.

At size $2^{43}$, the error terms decrease this figure to $4.65$, or $7\%$ above the parties' $4.34$. The coloring fluctuates, and each stage spoils a few rows for the stages after it. Most importantly, a stage needs entropy to work with. An early stage's sample, which catches about one hidden bit in $2^{24}$, must be virtually certain to catch the $2000$ bits of a seed. For that to hold, as much as $5\%$ of the string has to be hidden from the gift. Hence the need for such a long string.



%% ---- attacks.tex ----
\section{Attacks and limits}\label{sec:attacks}
\paragraph{Twenty passes.} Our best circuit for Eve simply follows the chain. In each stage she removes the masks, makes a pass and hashes. One stage costs her at most Bob's $38.5\%$ share of the protocol. Over twenty stages, that is less than $7.7$ times the protocol (Remark~\ref{unconditional-key-agreement-concrete:rem:upper}). The true gap is therefore between $1.07$ and $7.7$. We expect it to be near the top of this range. Since no pass is much cheaper than ours, little improvement is possible in a circuit that finishes each stage before it starts the next, and we know of no way to overlap the stages.

\paragraph{Random access.} A machine with random-access memory skips the passes. It stores the $253$\,GB and then reads back only about $185$\,MB, the rows whose symbols the parties hash. It finds the key from these in about $2^{34}$ bit operations, too few for the protocol to have any gap against such a machine.

\paragraph{Communication.} Each bit sent is counted once, as the coin or gate that created it, and is free for everyone to read. If the parties also paid one unit to send it, with Eve still listening for free, their cost would rise by $23\%$ and we would not have a proven gap at size $2^{43}$. One would first appear at $2^{87}$ and would always be below $1.006$.

\paragraph{How far the method can go.} Each bit of the string costs the parties a minimum of $4$ in this protocol, since it takes a coin and goes through two passes. Beyond about $5.84$ gates per input, the best bisection of some graphs leaves no hidden bits. Comparing these figures shows that our count of cut wires cannot prove a gap above $1.47$ for this protocol at any size. Once a circuit reaches six gates per input, its halves may be able to tell each other everything, and a proof has to find ignorance elsewhere.

\begin{problem}
Prove a gap of $2$ from size $2^{128}$ on, for this protocol or for any other.
\end{problem}


\clearpage
\partheading{II}{The protocol}

%% ---- model.tex ----
\section{The model and the theorems}\label{sec:model}
All logarithms have base~$2$, bits are added modulo~$2$, and $\ip xy$ is the inner product. The notation $\ind S$ means the indicator of a statement $S$, and $x_+=\max(x,0)$. Integers are identified with their binary expansions, least significant bit first.

\begin{definition}[circuits]\label{def:circuit}
A \emph{Boolean circuit} is a sequence of gates. A gate applies any of the $16$ functions $\bits^2\to\bits$ to two \emph{wires}, each of which is an input, a constant or an earlier gate. Any wire can be an output. The \emph{size} of the circuit is its number of gates.
\end{definition}

\begin{definition}[key agreement]\label{def:protocol}\label{unconditional-key-agreement-concrete:def:protocol-2}\label{unconditional-key-agreement-concrete:def:protocol}
A \emph{protocol} is a single circuit whose inputs are uniform \emph{coins}. Each \emph{node} (coin or gate) is owned by Alice or by Bob, and two lists of wires carry their keys $K_A$ and $K_B$. A node is \emph{public} if a gate of the other party reads it or if it is a key wire of the other party, and the \emph{transcript} $T$ lists the values of the public nodes. The \emph{size} of the protocol is its number of nodes.
\end{definition}

A protocol has \emph{at most $r$ messages} if its nodes can be assigned to turns $0,1,2,\dots$, even for Alice and odd for Bob, in such a way that a gate reads only nodes of its own or earlier turns and only turns below $r$ have public nodes.

\begin{definition}[gap from a given size on]\label{def:gap}\label{unconditional-key-agreement-concrete:def:gap-2}\label{unconditional-key-agreement-concrete:def:gap}
A family $(\Pi_n)$ of protocols (Definition~\ref{def:protocol}) has \emph{gap $\rho$ from $n_0$ on at advantage $\eps$} if the following holds for every $n\ge n_0$. The size of $\Pi_n$ is at most $n$, the two keys always agree, and no Boolean circuit with fewer than $\rho n$ gates, given the transcript,
\begin{enumerate}[label=(\roman*)]
\item guesses a bit of the key with probability above $1/2+\eps$, or
\item accepts the key and an independent uniform string of the same length with probabilities that differ by more than~$\eps$.
\end{enumerate}
\end{definition}

A circuit \emph{satisfies (Unpredictability)} if it fails at~(i) for every bit of the key, and \emph{satisfies (Indistinguishability)} if it fails at~(ii). Let us state Theorems~\ref{thm:explicit} and~\ref{thm:fiveN} with all their details.

\begin{theorem}\label{unconditional-key-agreement-concrete:thm:ka}
There is a polynomial-time algorithm that on input $1^n$, $n\ge2^{43}$, outputs a protocol $\Pi_n$ with $128$-bit keys such that, for each pair $(n_0,\rho)$ in Table~\ref{unconditional-key-agreement-concrete:tab:gaps}, the family $(\Pi_n)$ has gap $\rho$ from $n_0$ on at advantage $2^{-40}$.
\end{theorem}

\begin{table}[htbp]
\centering\small
\setlength{\tabcolsep}{5pt}
\begin{tabular}{@{}lcccccccccc@{}}
\toprule
$n_0$ & $2^{43}$ & $2^{44}$ & $2^{45}$ & $2^{46}$ & $2^{47}$ & $2^{48}$ & $2^{49}$ & $2^{50}$ & $2^{51}$ & $2^{52}$\\
$\rho$ & $1.070$ & $1.086$ & $1.100$ & $1.112$ & $1.127$ & $1.141$ & $1.150$ & $1.156$ & $1.163$ & $1.169$\\
\midrule
$n_0$ & $2^{54}$ & $2^{58}$ & $2^{60}$ & $2^{64}$ & $2^{67}$ & $2^{72}$ & $2^{80}$ & $2^{87}$ & $2^{100}$\\
$\rho$ & $1.178$ & $1.1984$ & $1.2077$ & $1.2172$ & $1.2249$ & $1.2315$ & $1.2424$ & $1.2500$ & $1.2540$\\
\bottomrule
\end{tabular}
\caption{The starting sizes $n_0$ and the gaps $\rho$ of Theorem~\ref{unconditional-key-agreement-concrete:thm:ka}.}\label{unconditional-key-agreement-concrete:tab:gaps}
\end{table}

\begin{theorem}\label{unconditional-key-agreement-concrete:thm:lower}
The function $f\colon\bits^*\to\bits$ of Definition~\ref{unconditional-key-agreement-concrete:def:f} is computable in polynomial time and has the following property for each of the pairs
\[
(N_0,C)=(2^{44},4.7),\quad(2^{48},4.83),\quad(2^{56},4.94),\quad(2^{65},5),\quad(2^{85},5.06).
\]
For every $N\ge N_0$, every circuit with at most $CN$ gates agrees with $f$ on at most a fraction $1/2+2^{-40}$ of $\bits^N$.
\end{theorem}



%% ---- related.tex ----
\subsection*{Related work}
Unconditional gaps against general circuits begin with Hiltgen's feebly one-way permutations \cite{Hil92}, an idea that Hirsch and Nikolenko \cite{HN09} extended to trapdoor functions. Their measure compares the adversary with one honest algorithm at a time and takes no account of coins. Measured in that way their gaps are at most $2$, and our $1.07$ would read $2.8$. Such security is termed \emph{fine-grained} by Degwekar, Vaikuntanathan and Vasudevan \cite{DVV16}, who develop it for adversaries of limited depth. LaVigne, Lincoln and Vassilevska Williams \cite{LLW19} and Couteau, Melissaris and Sajith \cite{CMS26} obtain fine-grained key agreement without an oracle, from average-case assumptions. The barrier of Impagliazzo and Rudich \cite{IR89} is compatible with any gap up to Merkle's, so it does not stand in the way.

Many of the lower bounds to compare with Theorem~\ref{unconditional-key-agreement-concrete:thm:lower} come from gate elimination. It yields worst-case bounds of $3.1N-o(N)$ \cite{LY21} and, as applied by Mishra and Santhanam, $4N-O(\log N)$ \cite{MS26}. On average it gives bounds below $3N$, at a smaller advantage than ours \cite{CK16,GKST18}. If XOR gates are not allowed, the technique gets to $5N-o(N)$ in the worst case \cite{IM02}. McGuire, Schlesinger and Williams \cite{MSW26} reach $4.56N$ by a route close to that of Section~\ref{sec:cut}, through the cutwidth of cubic graphs and sumset extractors. Their bound also holds on average, at an advantage $N^{-\Omega(1)}$, and a computer-assisted cut raises the worst-case constant to $4.61$. Entries to the CircuitBreaker benchmark \cite{Cir26} narrow the cut further and report $5.13N$ in the worst case, for all large $N$. Another entry there states its starting length and reports $4N-13N^{4/5}$ for every $N\ge2^{25}$. Weis \cite{Wei26} derives from a theorem on list distinctness \cite{Ope26} a superlinear bound in the worst case, for all large $N$. Zamir \cite{Zam26} announced the same consequence, and Zhou \cite[Theorem~7.17]{Zho26} gives an account of it. Two companion notes also go further than we do, with results that hold only for extraordinarily long inputs. In one, the cutting argument of Section~\ref{sec:cut} is developed further and reaches $5.23N$ \cite{note-beyond-five-n-gates}. In the other, diagonalization proves a superlinear bound \cite{note-p-needs-superlinear-circuits}. No proof in this paper depends on any companion note.



%% ---- protocol.tex ----
\section{Specification}\label{unconditional-key-agreement-concrete:sec:protocol}
Below we give a precise version of the protocol from Section~\ref{sec:stages}. It begins with Alice sending a public string $t$ and a seed $\sigma_0$. After each party has made its pass, $K$ stages follow. Most of the detail serves one of three purposes.
\begin{itemize}
\item \emph{Searching few stored symbols.} A party deals its symbols into piles called \emph{classes}. The dealing is done by a small network of \emph{switches} with secret settings, which routes one of a few neighboring rows to each place in a class.
\item \emph{Finding matches cheaply.} Since the parties' positions rarely agree and it would be wasteful to compare them row by row, the places of a class are grouped into \emph{buckets}. Within a bucket Alice uses at most four positions (one per stage that will visit it), whereas Bob runs through all positions in a secret order. When Alice names a position, Bob can name a place where he used it. The probability that she also used it there is $1/4$ or $1/2$. They then compare the settings along their two routes to that place and learn whether their symbols came from the same row.
\item \emph{Keeping the transcript uniform.} Some secrets follow from others that have been disclosed: Bob's order is an affine map, and the routes to different classes share switches. The parties track these dependencies. Rather than send anything that is already determined, they send fresh random bits, in which case that bucket does not contribute to the stage.
\end{itemize}
The main parameters are listed in Table~\ref{unconditional-key-agreement-concrete:tab:notation}. Two of them, $g$ and $c_0$, are zero at all sizes below $2^{60}$ and can be ignored on a first reading.

\begin{table}[htbp]
\centering\small
\begin{tabular}{@{}llll@{}}
\toprule
symbol & meaning & at size $2^{43}$ & at size $2^{50}$\\
\midrule
$r$ & bits per position & $8$ & $10$\\
$b$ & bits per block & $201$ & $835$\\
$\lambda$ & blocks per row, and bits per symbol & $29$ & $40$\\
$2^g$ & rows per unit & $1$ & $1$\\
$2^{e_{\max}}$ & units per tile & $8$ & $16$\\
$2^a=2^{c_0+r-g}$ & tiles per group & $256$ & $1024$\\
$\Gamma$ & number of groups in the public string & $169\,629$ & $489\,067$\\
$q$ & number of bits in the public string & about $2^{40.88}$ & about $2^{47.93}$\\
$\mathcal Y$ & classes, a prefix code (word lengths) & $3,3,3,3,2,2$ & $4,4,3,3,3,2,2$\\
$K$ & stages & $20$ & $27$\\
$\theta$ & order of independence of the masks & $28$ & $30$\\
\bottomrule
\end{tabular}
\caption{The main parameters of the protocol, with the values from Section~\ref{unconditional-key-agreement-concrete:sec:params}. The terms are defined in Sections~\ref{unconditional-key-agreement-concrete:sec:block} to~\ref{unconditional-key-agreement-concrete:sec:seeds}.}\label{unconditional-key-agreement-concrete:tab:notation}
\end{table}

\subsection{The base code}\label{unconditional-key-agreement-concrete:sec:block}
We met this code in Section~\ref{sec:lookups}. A \emph{position} is a vector $z\in\F_2^r$.

\begin{definition}[base code]\label{unconditional-key-agreement-concrete:def:block}
A \emph{base code} is given by $n_{\mathrm f}\ge1$ rooted binary trees, the \emph{formulas}, with $n_\wedge$ inner vertices in all. Each formula has between $2$ and $r-2$ leaves, and each leaf is labeled with a linear form on $\F_2^r$. A \emph{block} $x$ consists of $b=2n_\wedge+1$ bits: a bit $x_0$, and a bit $x_w$ for each vertex $w$ that is not a root.

At a position $z$, the value of a leaf $w$ is its linear form at $z$ plus $x_w$. The value of an inner vertex $w$ is the product of the values of its two children, plus $x_w$ if $w$ is not a root. The \emph{code bit} $V(x,z)$ is $x_0$ plus the sum of the values of the roots. The \emph{codeword} of $x$ is the function $V(x,\cdot)$.
\end{definition}

The linear forms are taken from a list that extends the $r$ coordinates by $n_{\mathrm s}$ forms, each the sum of two earlier entries. Given their values, a code bit is computed with $3n_\wedge+n_{\mathrm f}$ gates. Our code for $r=10$, for example, has $n_\wedge=417$ and $n_{\mathrm f}=72$, so that the count is $1323$ gates for a code bit of a block of $835$ bits. Different blocks may have the same codeword; Section~\ref{unconditional-key-agreement-concrete:sec:collisions} bounds the resulting loss of entropy.

A \emph{row} consists of $\lambda$ blocks and has $L=\lambda b$ bits. The bits of $t$ in the row $\varrho$ make up the string $t_\varrho$. The \emph{symbol} $V(t_\varrho,z)\in\F_2^\lambda$ of the row at position $z$ is the vector of the code bits of its blocks at $z$. Thus rows are encoded by the $\lambda$-fold interleaving of the base code.

\subsection{Classes, buckets and switches}\label{unconditional-key-agreement-concrete:sec:layout}

\paragraph{Classes.} Let $\mathcal Y\subset\bits^*$ be a complete prefix code with at least two words; thus $\sum_{y\in\mathcal Y}2^{-|y|}=1$, where $|y|$ is the length of the word $y$. The words of $\mathcal Y$, ordered by non-increasing length, are the \emph{classes}. The largest of their lengths is denoted by $e_{\max}$. The switches will route a fraction $2^{-|y|}$ of the stored symbols to the class $y$. Let $\operatorname{sh}(y,y')\ge1$ be the index of the first letter in which distinct classes $y,y'$ differ.

\paragraph{Stages.} Each class has an ordered list of \emph{labels}. These are words of one or two bits that form a complete prefix code, such as $(00,01,10,11)$ or $(00,1,01)$. The stages, one for each class and each of its labels, are numbered class by class from $1$ to $K$. For stage $j$ we write $e_j$ for the length of its class, $e'_j$ for the length of its label, and $i_j\le3$ for the number of earlier stages of the same class.

\paragraph{Buckets.} Let $0\le g<r$, $c_0\ge0$ and $a=c_0+r-g$. We write a position as $z=(z',z'')$, where $z'$ has $g$ bits. A \emph{unit}, or \emph{segment of level} $0$, consists of $2^g$ rows, indexed by $\F_2^g$. A \emph{segment of level} $h\ge1$ consists of two segments of level $h-1$, called its \emph{halves} $0$ and $1$. A \emph{tile} is a segment of level $e_{\max}$, and a \emph{group} consists of $2^a$ tiles, indexed by $\F_2^a$. The public string consists of $\Gamma$ groups, which by these definitions are divided successively into tiles, units, rows and blocks. Its length is
\begin{equation}\label{unconditional-key-agreement-concrete:eq:q}
q=2^{c_0+r+e_{\max}}\,\Gamma L.
\end{equation}
A \emph{bucket} $\beta$ of a class $y$ is given by a group and a number $k<2^{e_{\max}-|y|}$. It consists of the segments $I_{\beta,x}$ for $x\in\F_2^a$, where $I_{\beta,x}$ is the $k$-th segment of level $|y|$ in tile $x$ of the group. The buckets of each class partition the public string. We regard buckets as different when their classes differ. The buckets of stage $j$ are the $N_j=2^{e_{\max}-e_j}\Gamma$ buckets of its class, numbered group by group starting at $0$.

\paragraph{Switches.} A \emph{switch} is a pair $(y,I)$, where $y$ is a proper prefix of a class and $I$ is a segment of level $|y|+1$. A switch has the same \emph{level} as its segment. Each party $X\in\{A,B\}$ has a secret \emph{setting} $\mathsf{sw}^X(y,I)\in\F_2$ for every switch. The settings assign a unit $\mathsf{unit}^X(y,I)\subseteq I$ to each prefix $y$ of a class and each segment $I$ of level $|y|$. This unit is $I$ if the prefix is the empty word. A prefix $yk$ with last letter $k\in\bits$ is assigned the unit
\begin{equation}\label{unconditional-key-agreement-concrete:eq:unit}
\mathsf{unit}^X(yk,I)=\mathsf{unit}^X\bigl(y,\ \text{half $\mathsf{sw}^X(y,I)+k$ of $I$}\bigr);
\end{equation}
see Figure~\ref{unconditional-key-agreement-concrete:fig:switch}. A switch always passes one of its two units to $y0$ and the other to $y1$, with the result that every unit equals $\mathsf{unit}^X(y,I)$ for exactly one class $y$ and one segment $I$ of level $|y|$. The \emph{switch of the class $y$ on} a segment $I$ of level $h$, where $1\le h\le|y|$, is $(y_1\cdots y_{h-1},I)$. Two different classes $y,y'$ have the same switch on $I$ if and only if $h\le\operatorname{sh}(y,y')$.

\begin{figure}[htbp]
\centering
\begin{tikzpicture}[x=1cm,y=0.6cm,font=\small,>=stealth,sw/.style={draw,minimum width=1.2cm,minimum height=0.95cm}]
\node[sw] (s0) at (2.2,2.5) {$(\epsilon,I')$};
\node[sw] (s1) at (2.2,0.5) {$(\epsilon,I'')$};
\node[sw] (s2) at (5,1.5) {$(0,I)$};
\foreach \k/\h/\s in {0/3/s0,1/2/s0,2/1/s1,3/0/s1} {\node[left] (u\k) at (0.6,\h) {unit $\k$}; \draw[->] (u\k.east) -- (u\k.east -| \s.west);}
\node[right] (o0) at (6.8,3) {$\mathsf{unit}^X(1,I')$};
\node[right] (o1) at (6.8,2) {$\mathsf{unit}^X(00,I)$};
\node[right] (o2) at (6.8,1) {$\mathsf{unit}^X(01,I)$};
\node[right] (o3) at (6.8,0) {$\mathsf{unit}^X(1,I'')$};
\draw[->] (o0.west -| s0.east) -- (o0.west);
\draw[->] (o3.west -| s1.east) -- (o3.west);
\draw[->] (o1.west -| s0.east) -- (o1.west -| s2.west);
\draw[->] (o2.west -| s1.east) -- (o2.west -| s2.west);
\draw[->] (o1.west -| s2.east) -- (o1.west);
\draw[->] (o2.west -| s2.east) -- (o2.west);
\end{tikzpicture}
\caption{The switches of a tile $I$ with halves $I',I''$ for $\mathcal Y=\{00,01,1\}$; here $\epsilon$ is the empty word. Each switch exchanges its two inputs or not, according to its setting.}\label{unconditional-key-agreement-concrete:fig:switch}
\end{figure}

\subsection{Seeds, masks and hashing}\label{unconditional-key-agreement-concrete:sec:seeds}
A seed masks the messages of its stage and chooses the hash function that produces the next seed. Because every bit of a seed must be extracted from scarce entropy, the construction below keeps the seeds short.

The remaining parameters are an even integer $\theta\ge2$, non-negative integers $W,\kappa,k_1$, and for each stage $j$ positive integers $w_j,\mu_j,f_j,m_j,v_j,C_j$ and an integer $\eta_j$. They relate to the masks ($\theta$ and $w_j$), the compaction ($\kappa$ and $\mu_j$), the sampling of Bob's bijections ($W$ and $k_1$) and the hash function (all the others). We omit the index $j$ when the stage is fixed. Elements of finite fields are written as bit strings in fixed bases. The lengths of masks and seeds are defined by
\begin{equation}\label{unconditional-key-agreement-concrete:eq:seed-length}
\ell^{\mathrm{mask}}_j=2(r+c_0+e_j)+e'_j,\quad
\ell^{\mathrm{samp}}_j=\ell^{\mathrm{mask}}_j+(\theta-1)w_j,\quad
\ell_{j-1}=\ell^{\mathrm{samp}}_j+m_j+v_j+\ell^{\mathrm{samp}}_{j+1},
\end{equation}
where $\ell^{\mathrm{samp}}_{K+1}=\ell_K=128$. A \emph{seed for stage $j$} is a string $u=(\pi,\xi,\zeta,o)$ of $\ell_{j-1}$ bits, composed of a \emph{sampler seed} $\pi$ of $\ell^{\mathrm{samp}}_j$ bits, a \emph{hash seed} $(\xi,\zeta)\in\F_{2^m}\times\F_{2^v}$ and an \emph{offset} $o$ of $\ell^{\mathrm{samp}}_{j+1}$ bits.

\paragraph{Masks.} Write $\pi=(\pi_0,\dots,\pi_{\theta-1})$, where $\pi_0$ has $\ell^{\mathrm{mask}}$ bits and the other entries lie in $\F_{2^w}$. The number of a bucket $\beta$ is identified with an element of $\F_{2^w}$. The \emph{mask} of $\beta$ is
\begin{equation}\label{unconditional-key-agreement-concrete:eq:mask}
\pi_0+\Bigl(\text{the first $\ell^{\mathrm{mask}}$ bits of }\sum_{h=1}^{\theta-1}\pi_h\beta^h\Bigr).
\end{equation}
By polynomial interpolation, the masks are uniform and $\theta$-wise independent if $\pi$ is uniform.

\paragraph{Compaction.} In a stage, the fraction of buckets that are successful, as defined in Construction~\ref{unconditional-key-agreement-concrete:con:stage} below, is about $2^{-e-e'}$. Successful buckets contribute a symbol each. Their symbols are first compacted into an array so as to shorten the input of the hash function. Divide the buckets into $N'_j=\lceil N_j/(\mu2^\kappa)\rceil$ \emph{windows} of $\mu2^\kappa$ consecutive buckets; the last window may be shorter. The array has $2^\kappa$ entries of $\lambda$ bits for each window, all initially zero. For $k=0,1,\dots$, the symbol of the $k$-th successful bucket of the stage is added to entry $k\bmod2^\kappa$ of its window. The entries are ordered by the bit reversal of their index and then by window, concatenated, padded with zeros and divided into field elements, the coordinates of the \emph{compacted string}
\[Y=(Y_0,\dots,Y_{d-1})\in\F_{2^m}^d,\qquad d=d_j=\lceil\lambda2^\kappa N'_j/m\rceil.\]

\paragraph{Hashing.} The hash function is a linear variant of the lossless condenser of~\cite{GUV09} (compare~\cite{Che10}), followed by an almost dual universal hash function~\cite{HT16}. Explicitly, for $0\le k<f$ let
\begin{equation}\label{unconditional-key-agreement-concrete:eq:condenser}
\xi_k=\xi^{2^{\eta k}},\qquad x_k=\sum_{h<d}Y_h\,\xi_k^{\,(2^{(m-\eta)k}h)\bmod C}\in\F_{2^m}.
\end{equation}
Denote the first $v$ bits of $(x_0,\dots,x_{f-1})$ by $x'\in\F_{2^v}$ and the next $\ell_j$ bits by $x''$. With $d'=d'_j=\lceil\ell_j/v\rceil$, the hash function is
\begin{equation}\label{unconditional-key-agreement-concrete:eq:hash}
\mathsf{hash}_{\xi,\zeta}(Y)=x''+\bigl(\text{the first $\ell_j$ bits of }(\zeta x',\zeta^2x',\dots,\zeta^{d'}x')\bigr).
\end{equation}
The min-entropy needed for this function is slightly more than $fm-v$ bits (Lemma~\ref{unconditional-key-agreement-concrete:lem:hash}).

\begin{definition}[valid parameters]\label{unconditional-key-agreement-concrete:def:valid}
The parameters are \emph{valid} if the base code is as in Definition~\ref{unconditional-key-agreement-concrete:def:block}, the classes, the labels, $g$ and $c_0$ are as in Section~\ref{unconditional-key-agreement-concrete:sec:layout}, $2^{e_{\max}}\Gamma\le2^W$, and in each stage $j$
\begin{enumerate}[label=(\alph*)]
\item $w_j\ge\max(\ell^{\mathrm{mask}}_j,W-e_j)$;
\item $C_j\ge3$ is a power of $3$ with $d_j\gcd(2C_j/3,m_j)\le2C_j/3$;
\item $v_j+\ell_j\le f_jm_j$ and $0\le\eta_j\le m_j$.
\end{enumerate}
\end{definition}

We take the parameters to be valid from this point on. In particular, the condition $N_j\le2^{w_j}$ required in~\eqref{unconditional-key-agreement-concrete:eq:mask} is satisfied.

\subsection{The steps of the parties}\label{unconditional-key-agreement-concrete:sec:steps}
Bob's secret order in a bucket is an affine bijection. The number of these is in general not a power of two, so he samples one with a small error. As in the method of Randall~\cite{Ran93}, the matrix is built to be invertible, and no singular one has to be rejected.

\begin{construction}[an affine bijection of $\F_2^a$]\label{unconditional-key-agreement-concrete:con:perm}
For $h=2,\dots,a$, let $n_h$ be the first non-zero vector among $\lfloor(W+k_1)/h\rfloor+1$ uniform vectors of $\F_2^h$, or the last unit vector $\mathbf e_h$ if all are zero. Define two involutions of $\F_2^h$.
\begin{itemize}
\item $M'_hx=x+\phi(x)(n_h+\mathbf e_h)$. Here $\phi(x)=x_h$ if coordinate $h$ of $n_h$ is $1$, and otherwise $\phi(x)=x_h+x_k$, where $k$ is the index of the first non-zero coordinate of $n_h$. Thus $M'_h\mathbf e_h=n_h$.
\item $M''_h$ adds to coordinate $h$ a uniform linear form in the first $h-1$ coordinates.
\end{itemize}
Put $M_h=M'_hM''_h\operatorname{diag}(M_{h-1},1)$, where $M_1=(1)$. The bijection is $x\mapsto M_ax+x^\circ$ for a uniform $x^\circ\in\F_2^a$.
\end{construction}

\begin{construction}[the pass]\label{unconditional-key-agreement-concrete:con:pre}
Each party chooses uniform settings for all switches. For each bucket $\beta$ of each class $y$, independently,
\begin{itemize}
\item Alice chooses a uniform position $z_{\mathbf b}$ for each label $\mathbf b$ of $y$, and a uniform affine map $\mathsf{lab}\colon\F_2^a\to\F_2^2$; for a label of one bit we put $z_{\mathbf b0}=z_{\mathbf b1}=z_{\mathbf b}$;
\item Bob chooses a uniform affine map $\mathsf{pre}\colon\F_2^a\to\F_2^g$, and an affine bijection $\mathsf{perm}$ of $\F_2^a$ by Construction~\ref{unconditional-key-agreement-concrete:con:perm}.
\end{itemize}
For all $x\in\F_2^a$ and $k\in\F_2^g$, party $X$ computes and stores the symbol of row $k$ of $\mathsf{unit}^X(y,I_{\beta,x})$ at the position
\begin{equation}\label{unconditional-key-agreement-concrete:eq:positions}
z_{\mathsf{lab}(x)}+(k,0)\quad\text{if $X=A$},\qquad
\bigl(\mathsf{pre}(x),\ \text{the first $r-g$ bits of }\mathsf{perm}(x)\bigr)\quad\text{if $X=B$}.
\end{equation}
\end{construction}

For each party, this amounts to computing exactly one symbol of every row. During the stages both parties record which secrets have been disclosed. They maintain a set of \emph{revealed} switches and, for each bucket $\beta$, two affine subspaces $\mathcal X_\beta,\mathcal P_\beta\subseteq\F_2^a$ called the \emph{hulls}. The set and the hulls are initially empty, and $\mathcal P_\beta=\mathsf{perm}(\mathcal X_\beta)$ at all times.

\begin{construction}[one bucket in one stage]\label{unconditional-key-agreement-concrete:con:stage}
Let the stage have the class $y$ and the label $\mathbf b$, of lengths $e$ and $e'$. In the following steps for the bucket $\beta$ the parties exchange $z,\hat z,x,\hat{\mathbf b},d^A_h,d^B_h$. These \emph{unmasked values} have $\ell^{\mathrm{mask}}-c_0$ bits in all. Each of these bits is sent with its own bit of the mask of $\beta$ added to it. The other $c_0$ bits of the mask are denoted by $p^*$.
\begin{enumerate}
\item \emph{Position.} Alice sends $z=z_{\mathbf b}$. Put $p=(z'',p^*)\in\F_2^a$.
\item \emph{Tile.} Bob chooses a uniform $x^*\in\F_2^a$. If $p\notin\mathcal P_\beta$ and $x^*\notin\mathcal X_\beta$, he sends $x=\mathsf{perm}^{-1}(p)$ and $\hat z=\mathsf{pre}(x)$. Otherwise he sends $x=x^*$ and a fresh uniform $\hat z\in\F_2^g$. The bucket is \emph{regular} in this stage if $p\notin\mathcal P_\beta$ and $x\notin\mathcal X_\beta$; this holds exactly in the first case.
\item \emph{Label.} If the bucket is regular, Alice sends the prefix $\hat{\mathbf b}$ of length $e'$ of $\mathsf{lab}(x)$, and $\mathcal X_\beta$ and $\mathcal P_\beta$ are replaced by the affine hulls of $\mathcal X_\beta\cup\{x\}$ and $\mathcal P_\beta\cup\{p\}$. Otherwise she sends a fresh uniform $\hat{\mathbf b}\in\F_2^{e'}$. The bucket is \emph{active} if it is regular and $\hat{\mathbf b}=\mathbf b$.
\item \emph{Switches.} Put $I_e=I_{\beta,x}$. For $h=e,\dots,1$, consider the switch of $y$ on $I_h$.
\begin{enumerate}
\item If the switch is already revealed, the bucket becomes inactive.
\item If the bucket is active, the switch becomes revealed, and each party $X$ sends the sum $d^X_h$ of its setting and the letter $y_h$. Otherwise $X$ sends a fresh uniform bit $d^X_h$.
\item If $d^A_h\ne d^B_h$, the bucket becomes inactive. Let $I_{h-1}$ be half $d^A_h$ of $I_h$.
\end{enumerate}
\item \emph{Symbol.} The bucket is \emph{successful} if it is still active. In this case party $X$ takes its stored symbol of row $z'+\hat z$ of $\mathsf{unit}^X(y,I_{\beta,x})$.
\end{enumerate}
The \emph{addressed row} of the bucket is row $z'+\hat z$ of the unit $I_0$, and the \emph{addressed position} is $(\hat z,z'')$. The addressed row of a successful bucket is said to be \emph{used} in the stage.
\end{construction}

Being disjoint, the buckets of a stage have no switch in common.

\begin{construction}[the protocol]\label{unconditional-key-agreement-concrete:con:protocol}
Alice sends uniform strings $t\in\F_2^q$ and $\sigma_0\in\F_2^{\ell_0}$, and each party makes its pass. In stage $j=1,\dots,K$ they write $\sigma_{j-1}=(\pi,\xi,\zeta,o)$ and carry out Construction~\ref{unconditional-key-agreement-concrete:con:stage} for all buckets of the stage in parallel, with the masks given by $\pi$. Each party forms the compacted string $Y$ of its symbols and computes
\[\sigma_j=\mathsf{hash}_{\xi,\zeta}(Y)+(o,0)\in\F_2^{\ell_j}.\]
The key is $\sigma_K$.
\end{construction}

It follows that the offset is added to the next sampler seed when $j<K$ and to the entire key when $j=K$. We rely on this fact in Step~1 of the proof of Theorem~\ref{unconditional-key-agreement-concrete:thm:chain}.

\begin{lemma}[correctness]\label{unconditional-key-agreement-concrete:lem:correct}
For all values of the coins the parties compute the same seeds, and in every successful bucket both take the symbol of the addressed row at the addressed position.
\end{lemma}

\begin{proof}
Suppose by induction that the parties agree on the seed, the hulls and the revealed switches at the start of a stage. Then they remove the masks correctly, so they agree on the successful buckets and on the new hulls and revealed switches. In a successful bucket, $\mathsf{unit}^A(y,I_{\beta,x})=\mathsf{unit}^B(y,I_{\beta,x})=I_0$ by~\eqref{unconditional-key-agreement-concrete:eq:unit}. Since $\mathbf b$ is a prefix of $\mathsf{lab}(x)$, Alice's position~\eqref{unconditional-key-agreement-concrete:eq:positions} for row $z'+\hat z$ is $z+(z'+\hat z,0)=(\hat z,z'')$. Since $\mathsf{pre}(x)=\hat z$ and $\mathsf{perm}(x)=(z'',p^*)$, Bob's position is the same.
\end{proof}

\subsection{The key as a function of the transcript}\label{unconditional-key-agreement-concrete:sec:transcript}
Our next task is to show that the transcript is uniform and to describe which function of it Eve must compute. The security proof concerns this function and does not refer to the parties again.

Let $\msgs$ be the list of masked bits sent in the stages, and let $\omega=(\sigma_0,t)$. Every bit of the transcript is a bit of $(\omega,\msgs)$ (Lemma~\ref{unconditional-key-agreement-concrete:lem:size}). For the \emph{ideal distribution} we make each map $\mathsf{perm}$ an exactly uniform affine bijection, leaving the protocol otherwise unchanged. Let
\begin{equation}\label{unconditional-key-agreement-concrete:eq:eps-id}
\varepsilon^{\mathrm{id}}=2^{e_{\max}-W-k_1-1}a\Gamma.
\end{equation}

\begin{lemma}[uniform transcript]\label{unconditional-key-agreement-concrete:lem:uniform}
In the ideal distribution $(\omega,\msgs)$ is uniform, and so is the list of the unmasked values of all stages and buckets. In the protocol, $(\omega,\msgs)$ has statistical distance at most $\varepsilon^{\mathrm{id}}$ from uniform.
\end{lemma}

\begin{proof}
Consider the ideal distribution, and take the unmasked values in the order in which they are sent. By Lemma~\ref{unconditional-key-agreement-concrete:lem:correct}, $\omega$ and the earlier values determine the current seed, hulls and revealed switches. We show by induction that, given $\omega$ and the earlier values, the next value is uniform, and the secrets of Construction~\ref{unconditional-key-agreement-concrete:con:pre} are independent and uniform subject to the equations that have been disclosed. These equations fix some positions $z_{\mathbf b}$, the settings of the revealed switches and, for each bucket $\beta$, the values of $\mathsf{perm}$ and $\mathsf{pre}$ and some bits of the values of $\mathsf{lab}$ on $\mathcal X_\beta$.
\begin{itemize}
\item A position, a setting or a fresh bit is sent at most once, so it is uniform when it is sent.
\item If $p\in\mathcal P_\beta$, then $x=x^*$ is fresh. Let $p\notin\mathcal P_\beta$. Each point of $\mathcal X_\beta$ is sent with probability $2^{-a}$, independently of the secrets. With the remaining probability Bob sends $\mathsf{perm}^{-1}(p)$. This point is uniform outside $\mathcal X_\beta$, because the affine bijections that fix $\mathcal X_\beta$ pointwise act transitively on its complement. So $x$ is uniform, and a value $x\notin\mathcal X_\beta$ adds only the equation $\mathsf{perm}(x)=p$.
\item A uniform affine map with given values on $\mathcal X_\beta$ has a uniform value at a point $x\notin\mathcal X_\beta$. This applies to $\mathsf{pre}(x)$ and $\mathsf{lab}(x)$ in a regular bucket.
\end{itemize}
Hence $\omega$ and the unmasked values are jointly uniform. The masks of a stage depend only on $\omega$ and the values of earlier stages, so adding them is a bijection, and $(\omega,\msgs)$ is uniform.

In Construction~\ref{unconditional-key-agreement-concrete:con:perm}, every invertible $h\times h$ matrix that fixes $\mathbf e_h$ has the form $M''_h\operatorname{diag}(M_{h-1},1)$ for exactly one linear form and one invertible $M_{h-1}$. So every invertible matrix $M_h$ arises from exactly one such pair and one non-zero vector, namely $n_h=M_h\mathbf e_h$. The bijection is therefore uniform, conditioned on finding a non-zero vector for each $h$, and this fails with probability at most $a2^{-W-k_1-1}$. There are $\sum_y2^{e_{\max}-|y|}\Gamma=2^{e_{\max}}\Gamma$ buckets in all.
\end{proof}

In particular, all strings $(\omega,\msgs)$ of the appropriate length occur, each determining the seeds, hulls and revealed switches of every stage (Lemma~\ref{unconditional-key-agreement-concrete:lem:correct}). In the security proof we will hold $\msgs$ fixed and also consider what stage $j$ would compute from a seed $u$ other than $\sigma_{j-1}$.

\begin{definition}[sampled rows, excluded rows and state]\label{unconditional-key-agreement-concrete:def:state}
Fix $\msgs$ and a stage $j$ of class $y$, and let $u=(\pi,\xi,\zeta,o)$ be a seed for this stage.
\begin{enumerate}[label=(\alph*)]
\item Removing the masks given by $\pi$ from the messages of the stage defines, in each bucket, the unmasked values, the point $p$, the addressed row and the addressed position \emph{under $\pi$}. The addressed row is \emph{sampled} if $\hat{\mathbf b}$ is the label of the stage and $d^A_h=d^B_h$ for all $h$. The set of sampled rows is $\Samp_j(u)=\Samp_j(\pi)$.
\item Consider the hulls and revealed switches at the start of stage $j$ in an execution with $(\omega,\msgs)$. A row is \emph{excluded} if it lies in $I_{\beta,x}$ for a bucket $\beta$ of the stage and some $x\in\mathcal X_\beta$, or in a segment on which the switch of $y$ is revealed. The set of excluded rows is $\Excl_j(\omega)$. The \emph{state} of stage $j$ consists of $\Excl_j(\omega)$ and the hulls of the buckets of the stage.
\item A bucket $\beta$ is \emph{successful under $\pi$} if its addressed row lies in $\Samp_j(\pi)\setminus\Excl_j(\omega)$ and $p\notin\mathcal P_\beta$. Let $Y$ be the compacted string of the symbols of the addressed rows of these buckets at the addressed positions. Put
\[F'_j(\omega,u)=\mathsf{hash}_{\xi,\zeta}(Y),\qquad F_j(\omega,u)=F'_j(\omega,u)+(o,0).\]
\end{enumerate}
\end{definition}

\begin{lemma}\label{unconditional-key-agreement-concrete:lem:state}
Fix $\msgs$. The following holds for every stage $j$.
\begin{enumerate}[label=\textup{(\alph*)}]
\item $\sigma_j=F_j(\omega,\sigma_{j-1})$.
\item $\Samp_j(u)$ depends only on the sampler seed of $u$, and $F'_j(\omega,u)$ does not depend on the offset. The value $F_j(\omega,u)$ is determined by $u$, the state of stage $j$ and the bits of $t$ in the rows of $\Samp_j(u)$.
\item The state of stage $j$ is determined by $\sigma_0,\dots,\sigma_{j-2}$. For $j=1$ it is constant, and $\Excl_1(\omega)$ is empty.
\item The set of rows used in stage $j$ is determined by $\sigma_0,\dots,\sigma_{j-1}$. These seeds and the bits of $t$ in these rows determine $\sigma_j$.
\item $\Excl_j(\omega)$ contains all rows that are used before stage $j$.
\end{enumerate}
\end{lemma}

\begin{proof}
In Construction~\ref{unconditional-key-agreement-concrete:con:stage} a bucket is successful if and only if its addressed row is sampled, $p\notin\mathcal P_\beta$, $x\notin\mathcal X_\beta$, and none of the switches of $y$ on $I_1,\dots,I_e$ was revealed before the stage. These are exactly the segments of levels $1$ to $e$ that contain the addressed row, so the last two conditions say that this row is not excluded. With Lemma~\ref{unconditional-key-agreement-concrete:lem:correct} this gives~(a). Part~(b) is immediate from the definitions. The changes to the hulls and revealed switches in stage $k$ depend only on their previous values and on the messages and masks of that stage, and the masks are given by $\sigma_{k-1}$. This gives~(c), and (d) follows from (a), (c) and Definition~\ref{unconditional-key-agreement-concrete:def:state}. When a row is used, the switch on the segment of level $1$ that contains it is revealed. All classes have the same switch on this segment, which gives~(e).
\end{proof}

\begin{lemma}[uniform sampling]\label{unconditional-key-agreement-concrete:lem:sampling}
Fix $\msgs$ and a stage $j$, and let $\pi$ be uniform. For every row $\varrho$ and position $z^\circ$, the probability that $\varrho\in\Samp_j(\pi)$ and that $z^\circ$ is the addressed position of its bucket is
\[p_j=2^{c_0-\ell^{\mathrm{mask}}_j}.\]
Each bucket has a sampled row with probability $p'_j=2^{-e_j-e'_j}$.
\end{lemma}

\begin{proof}
The mask of a bucket is uniform, so the unmasked values of the bucket and $p^*$ are jointly uniform. The first event prescribes $x$, all $d^A_h$ and $z'+\hat z$ through the row, $\hat z$ and $z''$ through the position, and $\hat{\mathbf b}$ and all $d^B_h$ because the row is sampled. It leaves exactly $p^*$ free. The second event prescribes $\hat{\mathbf b}$ and the $e_j$ bits $d^A_h+d^B_h$.
\end{proof}

Finally, we show that not many rows are excluded. Consider a stage $j$ of class $y$. For a stage $k\le j-i_j-1$, necessarily of an earlier class $y'$, write $\operatorname{sh}(j,k)=\operatorname{sh}(y,y')$. Letting the sums range over these $k$, put
\begin{equation}\label{unconditional-key-agreement-concrete:eq:delta}
\begin{gathered}
\delta_j=2^{-a}\Bigl(\lfloor2^{i_j-1}\rfloor+\sum_k2^{-e'_k}4^{\operatorname{sh}(j,k)-e_k}\Bigr),\\
\Delta_j=2^gL\sqrt{18}\,\Bigl(i_j\lceil i_j/2\rceil^24^{e_j}N_j+\sum_k4^{\operatorname{sh}(j,k)}N_k\Bigr)^{1/2}.
\end{gathered}
\end{equation}

\begin{lemma}[excluded rows]\label{unconditional-key-agreement-concrete:lem:excluded}
Fix a stage $j$ and a set $J$ of bits of the public string, and let $(\omega,\msgs)$ be uniform. Except with probability $2^{-50}$, the rows of $\Excl_j(\omega)$ contain at most $\delta_j|J|+\Delta_j$ bits of $J$.
\end{lemma}

\begin{proof}
By Lemma~\ref{unconditional-key-agreement-concrete:lem:uniform} the unmasked values are independent and uniform. We cover $\Excl_j(\omega)$ by sets of two kinds.
\begin{itemize}
\item For a bucket $\beta$ of stage $j$, take the affine hull of the values $x$ of its $i_j$ earlier stages, and the union of the segments $I_{\beta,x}$ over this hull. This set contains all rows that are excluded by $\mathcal X_\beta$ or by a switch that $\beta$ revealed. The hull has at most $\lfloor2^{i_j-1}\rfloor$ points and its distribution is invariant under translations, so a given row of $\beta$ lies in the set with probability at most $2^{-a}\lfloor2^{i_j-1}\rfloor$.
\item For a stage $k$ of an earlier class and one of its buckets, put $l=\operatorname{sh}(j,k)$. Take the segment $I_l$ if $\hat{\mathbf b}$ is the label of stage $k$ and $d^A_h=d^B_h$ for all $h>l$, and otherwise the empty set. If the bucket revealed a switch of $y$ in stage $k$, then this switch has level at most $l$, so the bucket was active on reaching level $l$, and the set contains the segment of the switch. A given row of the bucket lies in the set with probability $2^{-a-e'_k}4^{l-e_k}$.
\end{itemize}
The sum of the numbers of bits of $J$ in these sets has expectation at most $\delta_j|J|$. Changing the unmasked values of one bucket in one stage changes it by at most $\lceil i_j/2\rceil2^{e_j+g}L$ in the first case, as $i_j\le3$, and by at most $2^{l+g}L$ in the second. The squares of these bounds add up to $\Delta_j^2/18$. By McDiarmid's inequality~\cite{McD89} the sum exceeds its expectation by more than $\Delta_j$ with probability at most $\exp(-36)<2^{-50}$.
\end{proof}



%% ---- size.tex ----
\section{The circuits of the parties}\label{unconditional-key-agreement-concrete:app:size}
Terms of lower order are not negligible next to a $7\%$ margin, so we count every node. The counts are exact for the circuits generated by \texttt{code/protocol}, which does not simplify gates that read constants. We do not need the counts again until Section~\ref{unconditional-key-agreement-concrete:sec:params}.

We assume that the fields $\F_{2^{m_j}}$ and $\F_{2^{v_j}}$ are given by trinomials. The circuits have one new parameter, an integer $d_0\ge1$. We denote the number of blocks in a unit by $\lambda'=2^g\lambda$ and abbreviate $\binom a{\le k}=\sum_{i\le k}\binom ai$.

\begin{lemma}[size]\label{unconditional-key-agreement-concrete:lem:size}
For valid parameters, Construction~\ref{unconditional-key-agreement-concrete:con:protocol} is implemented by a protocol of size
\begin{equation}\label{unconditional-key-agreement-concrete:eq:size}
q+\ell_0+2^{e_{\max}}\Gamma\bigl(2^a(2U+U^{\mathrm{route}})+U^A+U^B-U^-\bigr)+\sum_{j=1}^K\bigl(N_jU_j+2(U^{\mathrm{mask}}_j+U^{\mathrm{comp}}_j+U^{\mathrm{hash}}_j)\bigr),
\end{equation}
where the terms are defined in~\eqref{unconditional-key-agreement-concrete:eq:cost-unit} to~\eqref{unconditional-key-agreement-concrete:eq:cost-hash}. Each public node carries the bit of $(\omega,\msgs)$ at some fixed index. The protocol has at most $1+\sum_j(2+2\lceil e_j/2\rceil)$ messages, and it can be generated from the parameters in time polynomial in its size.
\end{lemma}

The proof of the lemma occupies the rest of the section. The terms $q+\ell_0$ are Alice's coins for $t$ and $\sigma_0$. There are $2^{a+e_{\max}}\Gamma$ units and $2^{e_{\max}}\Gamma$ buckets in all.

\paragraph{Basic operations.} Let $x,x'$ be vectors of $k$ bits and let $s$ be a bit. The sum $x+x'$ is computed with $k$ gates. The vector $x+sx'$, the bit $s+\ip x{x'}$ and a test for equality take $2k$ gates each. The circuit that exchanges $x$ and $x'$ if $s=1$ has $4k$ gates, which compute $x+x'$, then $x+s(x+x')$, and then the sum of the two. A decoder computes the indicator vector of an address of $k$ bits as the tensor product of the indicator vectors of its two halves. It does so with $\operatorname{dec}(k)\le2^{k+1}$ gates, where
\[
\operatorname{dec}(0)=0,\qquad\operatorname{dec}(1)=1,\qquad\operatorname{dec}(k)=2^k+\operatorname{dec}(\lceil k/2\rceil)+\operatorname{dec}(\lfloor k/2\rfloor).
\]
Given the indicator vector, a multiplexer selects one of $2^k$ bits with $2^{k+1}-1$ gates.

The values of a multilinear polynomial over $\F_2$ of degree at most $k$ at the points $0,\dots,N-1$ are obtained from its coefficients with $kN$ gates. If $k=0$ or $N=1$, so that all values equal the constant term, we insert gates that add $0$. Otherwise let $2^l<N\le2^{l+1}$, and write the polynomial as $P_0+xP_1$, where $x$ is the bit of weight $2^l$. The circuit evaluates $P_0$ at $2^l$ points and $P_1$, of degree below $k$, at $N-2^l$ points, after which it performs $N-2^l$ additions.

\subsection{The pass}

\paragraph{Symbols.} A party evaluates the linear forms once for each unit. Since Alice's shift by $(k,0)$ in~\eqref{unconditional-key-agreement-concrete:eq:positions} adds constants to them, the only change is in the functions at the gates. Hence each party computes the symbols of a unit with
\begin{equation}\label{unconditional-key-agreement-concrete:eq:cost-unit}
U=n_{\mathrm s}+\lambda'(3n_\wedge+n_{\mathrm f})
\end{equation}
gates.

\paragraph{Routing.} The positions pass through the switches from the buckets to the units. When the symbols pass back, each switch appends its setting to both outputs. The count for a switch of level $h$ is therefore one coin and $4r+4(\lambda'+h-1)$ gates. Since the prefix code $\mathcal Y$ is complete, a tile has $2^{e_{\max}-1}\sum_{|y|\ge h}2^{-|y|}$ switches of level $h$. For the two parties together, this makes
\begin{equation}\label{unconditional-key-agreement-concrete:eq:cost-route}
U^{\mathrm{route}}=\sum_{y\in\mathcal Y}2^{-|y|}|y|\,(4\lambda'+4r+2|y|-1)
\end{equation}
nodes per unit. At this point party $X$ holds, for each bucket $\beta$ of class $y$ and each tile $x$, the $\lambda'$ code bits of $\mathsf{unit}^X(y,I_{\beta,x})$ and the $|y|$ settings on the route to this unit. As long as the bucket is active, these are the settings to be used at step~4 of Construction~\ref{unconditional-key-agreement-concrete:con:stage}.

\paragraph{Alice's positions in a bucket.} We include $2(a+1)$ coins for the map $\mathsf{lab}$, but count the coins for the $z_{\mathbf b}$ with the stages. With $\mathsf{lab}(x)=(l,l')$,
\[
z_{\mathsf{lab}(x)}=z_{00}+l(z_{00}+z_{10})+l'(z_{00}+z_{01})+ll'(z_{00}+z_{10}+z_{01}+z_{11}),
\]
where the right-hand side has degree at most $2$ in $x$. The three sums in brackets are computed with $4r$ gates. It takes $r+4$ gates to compute each of the $\binom a{\le2}$ coefficient vectors of the last term and $4r(a+1)+r$ gates to add the coefficient vectors of the other terms. The evaluation at all $x$ brings the total to
\begin{equation}\label{unconditional-key-agreement-concrete:eq:cost-alice}
U^A=2^{a+1}r+(r+4)\binom a{\le2}+(4r+2)(a+1)+5r.
\end{equation}

\paragraph{Bob's positions in a bucket.} In step $h$ of Construction~\ref{unconditional-key-agreement-concrete:con:perm}, Bob starts from $\mathbf e_h$ and takes the uniform vectors in reverse order. He uses $h$ coins for each vector, plus $3h-1$ gates to add the previous result to it if it is zero. The step continues with one gate for $n_h+\mathbf e_h$, another $2(h-1)$ gates for the coefficients of $\phi$, and $h-1$ coins for $M''_h$. Bob applies $M'_h$ and $M''_h$ to a vector with $6h-4$ gates and therefore obtains $M_h$ from $M_{h-1}$ with $h(6h-4)$ gates. He uses $a+(a+1)g$ coins for $x^\circ$ and $\mathsf{pre}$, and his positions~\eqref{unconditional-key-agreement-concrete:eq:positions} are affine in $x$. The total is
\begin{equation}\label{unconditional-key-agreement-concrete:eq:cost-bob}
U^B=2^ar+a+(a+1)g+\sum_{h=2}^a\Bigl((4h-1)\Bigl\lfloor\frac{W+k_1}h\Bigr\rfloor+6h^2+3h-3\Bigr).
\end{equation}
If both $y0$ and $y1$ are classes, each party adds the polynomials for its positions in two of their buckets with the same segments, and evaluates the sum instead of the second polynomial. The saving is $r$ gates at each switch $(y,I)$. Summing over all such $y$, we get an average saving per bucket of
\begin{equation}\label{unconditional-key-agreement-concrete:eq:cost-saving}
U^-=r\Bigl(2^{a+1}-\binom a{\le2}-a-1\Bigr)\sum\nolimits_y2^{-|y|-1}.
\end{equation}

\subsection{One bucket in one stage}

Let $\beta$ be a bucket of stage $j$, and let $y$ be its class. Alice uses $r$ coins for $z_{\mathbf b}$. With $(2a+3)e'$ nodes, she computes $e'$ bits of $\mathsf{lab}(x)$ and, if the bucket is not regular, adds fresh coins. Bob obtains $\hat z$ by the same procedure with $(2a+3)g$ nodes. He uses $a$ coins for $x^*$, computes $\mathsf{perm}^{-1}(p)$ with $3a^2-2$ gates by adding $x^\circ$ and applying the involutions in reverse order, and chooses between the two points with $3a$ gates. The following steps are performed by each party.

\paragraph{Selection.} The party spends $\operatorname{dec}(a-1)+(2^{a+1}+1)(\lambda'+e)$ gates on selecting the code bits and settings for two tiles by $a-1$ bits of $x$ and choosing between them by the remaining bit. It computes the index $z'+\hat z$ with $g$ gates, and the indicator vector of the index, multiplied by the bit that indicates success, with $\operatorname{dec}(g)+2^g$ gates. Another $2\lambda'-\lambda$ gates select the symbol. The result is zero if the bucket is not successful.

\paragraph{Messages.} Masks are added and removed with $\ell^{\mathrm{mask}}-c_0$ gates. It takes two gates to decide whether the bucket is active after step~3. At each level, the party spends one coin and two gates on $d^X_h$, where the coin is added if the bucket is inactive, and two gates on step~4(c).

\paragraph{Hulls.} The party keeps a list, with repetitions, of the pairs $(\mathsf{perm}(x),x)$ for $x\in\mathcal X_\beta$. The first entry is recorded during the bucket's first stage, when the bucket is always regular. At the start of its third and fourth stages, $4a$ gates compute the difference between the last pair $(p,x)$ and the first entry if the bucket was regular, and zero otherwise. The party appends the translate of the list by this vector, with $2a$ gates for each entry. The test for regularity, applied by Bob to $x^*$ and by Alice to $x$, has $4a+2$ gates for each of the $\lfloor2^{i_j-1}\rfloor$ entries. The counts add up to $U^{\mathrm{hull}}_j=0$, $4a+2$, $14a+4$ or $24a+8$ gates for $i_j=0,1,2,3$.

\paragraph{Revealed switches.} If $\beta$ is regular, then $x\notin\mathcal X_\beta$, so no earlier stage of $y$ has revealed a switch within $I_{\beta,x}$. Let $k$ be a stage of an earlier class and $l=\operatorname{sh}(j,k)$. If stage $k$ revealed the switch of $y$ on $I_h$, then $h\le l$ and the stage also revealed the switch of $y$ on $I_l$. When step~4(a) considers stage $k$, it can therefore limit itself to level $l$ and to the bucket of stage $k$ that contains $\beta$. Within that bucket, $a+e_k-l$ bits specify a segment of level $l$. With one gate plus two for each of these bits, the party makes $\beta$ inactive if that bucket had the same $I_l$ in stage $k$ and revealed its switch.

\medskip\noindent With $k$ as in~\eqref{unconditional-key-agreement-concrete:eq:delta}, the total for both parties is
\begin{equation}\label{unconditional-key-agreement-concrete:eq:cost-bucket}
\begin{split}
U_j={}&r+(2a+3)(e'+g)+3a^2+4a-2+2\bigl(\ell^{\mathrm{mask}}-c_0+5e+2+U^{\mathrm{hull}}_j\bigr)\\
&+2\bigl(\operatorname{dec}(a-1)+(2^{a+1}+1)(\lambda'+e)+g+\operatorname{dec}(g)+2^g+2\lambda'-\lambda\bigr)\\
&+\sum\nolimits_k\bigl(4(a+e_k-\operatorname{sh}(j,k))+2\bigr).
\end{split}
\end{equation}

\subsection{Masks, compaction and hashing}

We count the gates of one party in stage $j$.

\paragraph{Masks.} A bit of the mask~\eqref{unconditional-key-agreement-concrete:eq:mask} is a polynomial of degree at most $\lfloor\log\theta\rfloor$ in the $W-e$ bits of $\beta$, because the degree of $\beta^h$ is at most the number of ones in the binary expansion of $h$. Its coefficients are linear in $\pi$. The party divides the bits of $\pi_1,\dots,\pi_{\theta-1}$, padded with zeros, into sets of $d_0$ and computes all subset sums of each set. A coefficient then takes one gate for each set, so the masks take
\begin{equation}\label{unconditional-key-agreement-concrete:eq:cost-mask}
U^{\mathrm{mask}}_j=\Bigl\lceil\frac{(\theta-1)w}{d_0}\Bigr\rceil\Bigl(2^{d_0}+\ell^{\mathrm{mask}}\binom{W-e}{\le\lfloor\log\theta\rfloor}\Bigr)+\lfloor\log\theta\rfloor\,\ell^{\mathrm{mask}}N_j
\end{equation}
gates.

\paragraph{Compaction.} Each bucket provides a word of $\lambda+1$ bits, its symbol and the bit that indicates success. Pad the list of words with zero words to the length $2^\kappa N''_j$, where $N''_j=\lceil N_j/2^\kappa\rceil$. Split it into two lists, each of which receives one word of every consecutive pair, so that the successful words go alternately to the first and the second list. A pair takes $4(\lambda+1)$ gates for a conditional exchange, and two gates for the condition and for the parity of the number of successful words so far. After $\kappa$ levels of recursion there are $2^\kappa$ lists. If the $k$-th successful bucket has the number $\beta$, its word is in place $\lfloor\beta/2^\kappa\rfloor$ of the list whose index is the bit reversal of $k\bmod2^\kappa$. Adding the symbols in each run of $\mu$ places to an entry of the array gives the compacted string, with
\begin{equation}\label{unconditional-key-agreement-concrete:eq:cost-pack}
U^{\mathrm{comp}}_j=2^\kappa N''_j\bigl(\kappa(2\lambda+3)+\lambda\bigr)
\end{equation}
gates in all.

\paragraph{Field operations.} We use Karatsuba's method~\cite{KO63} as a bilinear algorithm. To multiply two polynomials over $\F_2$ with $m$ coefficients, it evaluates $\operatorname{kar}(m)$ linear forms at each factor (the \emph{forms} of the factor) with $\operatorname{kar}(m)-m$ gates, multiplies corresponding forms, and applies a linear map with $\operatorname{rec}(m)$ gates. Here $\operatorname{kar}(1)=1$, $\operatorname{rec}(1)=0$ and
\begin{align*}
\operatorname{kar}(m)&=2\operatorname{kar}(\lceil m/2\rceil)+\operatorname{kar}(\lfloor m/2\rfloor)-\ind{m\text{ is odd}},\\
\operatorname{rec}(m)&=2\operatorname{rec}(\lceil m/2\rceil)+\operatorname{rec}(\lfloor m/2\rfloor)+3m-4.
\end{align*}
Indeed, the forms are those of the lower half, which has $\lceil m/2\rceil$ coefficients, of the upper half and of their sum. For odd $m$ the lower half and the sum have the same last coefficient, which is one of their forms. The $m-1$ coefficients of the middle term take two gates each, and adding the three terms takes $m-2$ gates. By induction from $m\le3$, $\operatorname{kar}(m)\le m^2$ and $\operatorname{rec}(m)\le2m(m-1)$.

Reduction modulo a trinomial takes $2m-2$ gates, and so does a squaring in $\F_{2^m}$. Given the forms of two elements of $\F_{2^m}$, their product and its forms take
\[
\operatorname{mul}(m)=2\operatorname{kar}(m)+\operatorname{rec}(m)+m-2\le4m^2-m
\]
gates. In a sum of products the linear map is applied only once, so each further term takes $2\operatorname{kar}(m)$ gates.

\paragraph{Hashing.} The party evaluates the forms of all $Y_h$ and $\xi_k$, of $x'$ and of $\zeta$. Put $C'=\lfloor\sqrt C\rfloor+1$. For each $k<f$ it computes $\xi_k^2,\dots,\xi_k^{C'}$ and their forms, the even powers by squaring. It regards the sum in~\eqref{unconditional-key-agreement-concrete:eq:condenser} as a polynomial in $\xi_k^{C'}$ whose coefficients are sums of products $Y_h\xi_k^l$ with $l<C'$, and applies $\lceil C/C'\rceil$ steps of Horner's rule. The element $\xi_{k+1}$ takes $\eta$ squarings. With~\eqref{unconditional-key-agreement-concrete:eq:hash} and the offset, the number of gates is
\begin{equation}\label{unconditional-key-agreement-concrete:eq:cost-hash}
\begin{split}
U^{\mathrm{hash}}_j={}&f\bigl((\lceil C'/2\rceil-1+\lceil C/C'\rceil)\operatorname{mul}(m)+\lfloor C'/2\rfloor(\operatorname{kar}(m)+m-2)\bigr)\\
&+f\bigl(2d\operatorname{kar}(m)+\eta(2m-2)\bigr)+(d+f)(\operatorname{kar}(m)-m)\\
&+2(\operatorname{kar}(v)-v)+d'\operatorname{mul}(v)+\ell_j+\ell^{\mathrm{samp}}_{j+1}.
\end{split}
\end{equation}

\paragraph{The number of messages.} Steps~1 to~3 of a stage take three messages, and Alice sends $d^A_e$ with the third. Each of the next $e$ messages contains the missing bit of one level and the sender's bit for the next level, if there is one. If $e$ is even, the last of them is Alice's and also serves as the first message of the next stage. The strings $t$ and $\sigma_0$ are part of the first message. Their bits and the masked bits are the only nodes of one party that the other reads. This completes the proof of Lemma~\ref{unconditional-key-agreement-concrete:lem:size}.\qed


\clearpage
\partheading{III}{The proof of security}

%% ---- plan.tex ----
\phantomsection\label{sec:plan}%
The proof follows Sections~\ref{sec:cut} and~\ref{sec:turns}. It opens in Section~\ref{unconditional-key-agreement-concrete:sec:extraction} with the bounded-storage step, in which a stage extracts a uniform seed from entropy in the public string. Section~\ref{unconditional-key-agreement-concrete:sec:kernel} draws Eve's circuit as a cubic graph. We show in Section~\ref{unconditional-key-agreement-concrete:sec:security} that the halves of a suitably colored circuit must take turns, and in Section~\ref{unconditional-key-agreement-concrete:sec:circuit-monotone} that every small circuit is equivalent to a suitably colored one. The numbers are filled in last, in Section~\ref{unconditional-key-agreement-concrete:sec:params}. Two tools unrelated to the protocol, the count of subfunctions and the random cut, are stated where they are used and proved in Part~IV.

Four of the steps are done by finite computation in integer or rational arithmetic. They cover the entropy that the code loses (Section~\ref{unconditional-key-agreement-concrete:sec:collisions}), the conditions on the parameters (Section~\ref{unconditional-key-agreement-concrete:sec:finite-ranges}), the last case in the count of subfunctions (Lemma~\ref{unconditional-key-agreement-concrete:fb:sub-short}), and the constants of the cut (Lemma~\ref{unconditional-key-agreement-concrete:lem:coefficients} and Section~\ref{unconditional-key-agreement-concrete:sec:monotone-rule}). The programs are in the folder \texttt{code}.

The folder \texttt{lean} holds a proof in Lean~4 \cite{dMU21}, with Mathlib, of Theorems~\ref{thm:explicit}, \ref{thm:fiveN} and~\ref{unconditional-key-agreement-concrete:thm:explicit}. It gives the constants of these theorems and has no hypotheses. It follows our outline, but uses a simpler hard function and a close variant of the protocol, with $19$ stages at size $2^{43}$. Its parameters and its rules for the cut are its own, so it does not check our tables or programs. The attacks of Section~\ref{sec:attacks} are not formalized.



%% ---- extraction.tex ----
\section{Each stage is an extractor}\label{unconditional-key-agreement-concrete:sec:extraction}
We study what happens when the public string has enough min-entropy and the seed of a stage is uniform and independent of it. In that case the next seed comes out close to uniform, as we show in Proposition~\ref{unconditional-key-agreement-concrete:prop:extract}. We argue by sampling and then extracting \cite{NZ96,Vad04}: the entropy of the string is also in its encoding, the sampled symbols catch their share of it, and the hash function extracts that share. Lu~\cite{Lu04} likewise samples from an encoding that can be read locally. Initially we have only a few percent of $q$ bits, so each of these steps must lose very little. The first four subsections are devoted to setting them up.

\subsection{A tail bound for limited independence}

Recall that the masks are $\theta$-wise independent, where $\theta\ge2$ is even. The Charlier polynomials with parameter $\nu>0$ are defined by $\Psi_{-1}=0$, $\Psi_0=1$ and
\[\Psi_{h+1}(x)=(\nu+h-x)\,\Psi_h(x)-h\nu\,\Psi_{h-1}(x).\]
In terms of these polynomials, set
\begin{equation}\label{unconditional-key-agreement-concrete:eq:tail}
\operatorname{tail}^{\pm}(\nu,x)=\biggl(\,\sum_{h=0}^{\theta/2}\frac{\Psi_h(x)^2}{h!\,\nu^h}\biggr)^{-1}\qquad\text{if $(\mp1)^h\Psi_h(x)>0$ for $1\le h\le\theta/2$},
\end{equation}
and $\operatorname{tail}^{\pm}(\nu,x)=1$ otherwise. The expression~\eqref{unconditional-key-agreement-concrete:eq:tail} is the Christoffel function of the Poisson distribution, and for variables with Poisson moments the bounds below follow from the Chebyshev--Markov--Stieltjes inequalities. Benjamini, Gurel-Gurevich and Peled~\cite{BGP12} brought these tools from the classical moment problem to limited independence.

\begin{lemma}\label{unconditional-key-agreement-concrete:lem:tail}
Let $X$ be a finite sum of $\theta$-wise independent random variables with values in $[0,1]$, and let $\nu>0$. If $\E X\ge\nu$, then $\Pr[X\le x]\le\operatorname{tail}^-(\nu,x)$. If $\E X\le\nu$, then $\Pr[X\ge x]\le\operatorname{tail}^+(\nu,x)$.
\end{lemma}

\begin{proof}
We may assume that $\E X=\nu$, by scaling the terms down in the first case and adding constant terms in the second, and that the sign condition in~\eqref{unconditional-key-agreement-concrete:eq:tail} holds.

\step{1}{Poisson variables} For each term $X_k$ whose expectation $p$ is positive we define a variable $Z_k$. Given the values of all terms, the $Z_k$ are independent, and $Z_k$ takes the value $h\ge1$ with probability $X_k\exp(-p)p^{h-1}/h!$ and is $0$ otherwise. These probabilities add up to at most $1$. Unconditionally, the $Z_k$ are $\theta$-wise independent Poisson variables, and their sum $Z$ has conditional expectation $X$. The first $\theta$ moments of $Z$ are those of a Poisson variable $Z^*$ with mean $\nu$. The recursion is equivalent to $\sum_h\Psi_h(y)s^h/h!=\exp(\nu s)(1-s)^y$, and at $y=Z^*$ the product of two such series, in $s$ and $s'$, has expectation $\exp(\nu ss')$. So $\E\Psi_h(Z)\Psi_{h'}(Z)=\ind{h=h'}\,h!\,\nu^h$ for $h,h'\le n=\theta/2$, and the polynomial
\[Q(y)=\sum_{h=0}^n\frac{\Psi_h(x)\Psi_h(y)}{h!\,\nu^h}\qquad\text{satisfies}\qquad\E Q(Z)^2=Q(x).\]

\step{2}{the roots of $Q$} By the Christoffel--Darboux formula, $(y-x)Q(y)$ is a non-zero multiple of $\Psi_{n+1}(y)-c\Psi_n(y)$, where $c=\Psi_{n+1}(x)/\Psi_n(x)$. This is $\det(M-y\,\mathrm{Id})$ for the symmetric tridiagonal matrix $M$ with diagonal $\nu,\dots,\nu+n-1,\nu+n-c$ and off-diagonal $\sqrt\nu,\dots,\sqrt{n\nu}$. The leading principal minors of $M-x\,\mathrm{Id}$ are $\Psi_1(x),\dots,\Psi_n(x),0$, so this matrix has rank $n$ and is positive semidefinite in the first case and negative semidefinite in the second. Hence the roots $y_1,\dots,y_n$ of $Q$ are real, and are all larger than $x$ in the first case and all smaller in the second.

\step{3}{a convex minorant} The function $\phi(y)=\prod_k\bigl((y_k-y)/(y_k-x)\bigr)_+^2$ is monotone, convex and at most $Q(y)^2/Q(x)^2$, and $\phi(x)=1$. By the inequalities of Markov and Jensen, the probability is at most $\E\phi(X)\le\E\phi(Z)\le1/Q(x)$.
\end{proof}

Fix $\msgs$. A sampler seed $\pi$ for stage $j$ \emph{overflows} if more than $2^\kappa$ buckets of some window have a row in $\Samp_j(\pi)$. With $p'_j$ from Lemma~\ref{unconditional-key-agreement-concrete:lem:sampling}, write
\begin{equation}\label{unconditional-key-agreement-concrete:eq:overflow}
\varepsilon^{\mathrm{ov}}_j=\ind{\mu_j>1}\,N'_j\operatorname{tail}^+\bigl(\lceil\mu_j2^\kappa p'_j\rceil,\,2^\kappa+1\bigr),\qquad
s_j=(N_j/\mu_j+2^\kappa)L,\qquad s_{K+1}=0.
\end{equation}

\begin{lemma}\label{unconditional-key-agreement-concrete:lem:overflow}
For every $\msgs$, a uniform sampler seed for stage $j$ overflows with probability at most $\varepsilon^{\mathrm{ov}}_j$. If $\pi$ does not overflow, then the rows of $\Samp_j(\pi)$ have at most $s_j$ bits, and the symbols of different buckets that are successful under $\pi$ are added to different entries of the array.
\end{lemma}

\begin{proof}
For $\mu_j=1$ a window has at most $2^\kappa$ buckets. Otherwise apply Lemmas~\ref{unconditional-key-agreement-concrete:lem:sampling} and~\ref{unconditional-key-agreement-concrete:lem:tail} to each window. Without overflow there are at most $2^\kappa N'_j\le N_j/\mu_j+2^\kappa$ sampled rows, and the at most $2^\kappa$ successful buckets of a window are consecutive among all successful buckets.
\end{proof}

\subsection{Collisions in the base code}\label{unconditional-key-agreement-concrete:sec:collisions}

The \emph{multiplicity} $\operatorname{mult}(x)\ge1$ of a block $x$ is the number of blocks with the same codeword. The multiplicity of a list of blocks is the product of their multiplicities. The \emph{entropy loss} of the base code is $\Upsilon=\log\E\operatorname{mult}(x)$ for a uniform block $x$. A public string $t$ is \emph{exceptional} if $\log\operatorname{mult}(t)>\Upsilon q/b+60$. By Markov's inequality, at most a fraction $2^{-60}$ of the public strings are exceptional.

We regard codewords as multilinear polynomials in $z$. Consider a set $\mathcal W$ of non-root vertices of one formula whose subtrees are disjoint. Let $d(\mathcal W)$ be the number of leaves of the formula outside these subtrees, let $\Pi_{\mathcal W}$ be the product of their linear forms, and let $\Omega_{\mathcal W}$ be the homogeneous part of $\Pi_{\mathcal W}$ of degree $d(\mathcal W)$. We omit the braces around the elements of $\mathcal W$. When we multiply out in Definition~\ref{unconditional-key-agreement-concrete:def:block}, we obtain
\begin{equation}\label{unconditional-key-agreement-concrete:eq:expansion}
V(x,\cdot)=x_0+\sum_{\text{formulas}}\ \sum_{\mathcal W}\Pi_{\mathcal W}\prod_{w\in \mathcal W}x_w .
\end{equation}
Because the terms with $\mathcal W=\emptyset$ do not depend on $x$, the difference of two codewords has degree at most $r-3$.

\begin{lemma}\label{unconditional-key-agreement-concrete:lem:injective}
If the $2n_\wedge$ polynomials $\Omega_w$ are linearly independent over $\F_2$, then $\Upsilon=0$.
\end{lemma}

\begin{proof}
Suppose that two blocks differ in a bit other than $x_0$, and let $d\ge1$ be the largest $d(w)$ among the vertices $w$ at which they differ. By~\eqref{unconditional-key-agreement-concrete:eq:expansion}, the part of degree $d$ of the difference of their codewords is a non-empty sum of polynomials $\Omega_w$. If they differ only in $x_0$, the difference is $1$.
\end{proof}

By computation, our codes for $r\ge9$ satisfy this hypothesis. In the case $r=8$, we save gates by using more formulas of the largest size than the hypothesis permits. In each of the $20$ formulas of the code, both children of the root have three leaves in their subtrees. It follows that $b=201$. The linear forms are listed in \texttt{code/protocol/data}.

\begin{lemma}\label{unconditional-key-agreement-concrete:lem:collisions}
The base code with $r=8$ has $\Upsilon\le0.02$.
\end{lemma}

\begin{proof}
Call $6-d(w)\in\{1,2,3\}$ the \emph{weight} of a vertex $w$, and write $x^{(k)}$ for the bits of a block at the vertices of weight $k$. For a block $e$ put $\Omega'_w(e^{(1)})=\sum_ve_v\Omega_{w,v}$, where $v$ ranges over the leaves of the formula of $w$ outside the subtree of $w$. By~\eqref{unconditional-key-agreement-concrete:eq:expansion}, for $1\le k\le4$ the part of degree $6-k$ of $V(x+e,\cdot)+V(x,\cdot)$ equals
\begin{equation}\label{unconditional-key-agreement-concrete:eq:collision}
\sum_{w\text{ of weight }k}e_w\Omega_w+\sum_{w\text{ of weight }k-1}x_w\Omega'_w(e^{(1)})+\Theta_k ,
\end{equation}
where $\Theta_1=0$ and $\Theta_k$ depends only on $e^{(1)},\dots,e^{(k-1)}$ and $x^{(1)},\dots,x^{(k-2)}$.

\step{1}{a sum of powers of two} Suppose that $x$ and $x+e$ have the same codeword, so that \eqref{unconditional-key-agreement-concrete:eq:collision} vanishes for each $k$. For $k=1$ this says that $e^{(1)}$ lies in a certain linear space $\mathcal K$. In our code $\mathcal K$ has dimension $64$, and the $\Omega_w$ of weights $2$ and $3$ are linearly independent. So $e^{(1)}$ and $x^{(1)},\dots,x^{(k-1)}$ determine $e^{(k)}$ for $k=2,3$, and $e^{(1)}$ and $x$ determine $e$.

For $y\in\mathcal K$ let $\rho_k(y)$ be the rank of the $\Omega'_w(y)$ of weight $k-1$ modulo the span of the $\Omega_w$ of weight $k$. Fix $e^{(1)}=y$, and choose $x^{(1)},x^{(2)},x^{(3)}$ uniformly, in this order. For $k=2,3,4$, if the earlier equations have a solution, then it extends to a solution of equation $k$ with probability at most $2^{-\rho_k(y)}$ over $x^{(k-1)}$. Hence
\begin{equation}\label{unconditional-key-agreement-concrete:eq:collision-sum}
\E\operatorname{mult}(x)\le1+\sum_{y\in\mathcal K\setminus\{0\}}2^{-\rho_2(y)-\rho_3(y)-\rho_4(y)} .
\end{equation}

\step{2}{the computation} Take any space of linear functionals that vanish on the $\Omega_w$ of weight $k$. At least a fraction $2^{-\rho_k(y)}$ of them also vanish on all $\Omega'_w(y)$ of weight $k-1$, and for a fixed functional this is a linear condition on $y$. So we obtain an upper bound if we omit the factor $2^{-\rho_k(y)}$, restrict the sum to the subspace that this condition defines, and average over the functionals. The program in \texttt{code/collisions} does this for $k=2,3,4$ in turn, with spaces of at most $2^{28}$ functionals, and finds that the right-hand side of~\eqref{unconditional-key-agreement-concrete:eq:collision-sum} is at most $2^{0.02}$.
\end{proof}

\subsection{List decoding from erasures}

Entropy concentrated on a few symbols of a row would, informally speaking, be missed by a sample. To limit this effect, Lemma~\ref{unconditional-key-agreement-concrete:lem:code} exploits the fact that the codewords lie in a coset of the Reed--Muller code of order $r-3$, so that a few erased symbols can be recovered. Let $R(k)$ be the number of integers in $\{0,\dots,k-1\}$ with at most two ones in their binary expansion. We first prove a special case of the formula for the generalized Hamming weights of Reed--Muller codes~\cite{Wei91}.

\begin{lemma}\label{unconditional-key-agreement-concrete:lem:rank}
For $Z\subseteq\F_2^r$, the restrictions to $Z$ of the polynomials of degree at most $2$ form a space of dimension at least $R(|Z|)$.
\end{lemma}

\begin{proof}
The proof is by induction on $k=|Z|$, and the cases $k\le1$ are clear. For $k\ge2$ some affine function is $1$ on exactly $h$ points of $Z$, where $1\le h\le k/2$. Put $l=\lceil\log h\rceil$. The products of this function with affine functions vanish on the other $k-h$ points, and their restrictions to the $h$ points span a space of dimension at least $l+1$. So the dimension is at least $R(k-h)+l+1$.

It remains to show that at most $l+1$ integers in $\{k-h,\dots,k-1\}$ have at most two ones. If all such integers are at least $2^l$, then their residues modulo $2^l$ are different and have at most one $1$, and there are $l+1$ such residues. Otherwise, since $k-h\ge h>2^{l-1}$, the smallest of them is $2^{l-1}+2^i$ for some $i\le l-2$. Then $k\le2(k-h)\le2^l+2^{i+1}$, so at most $l-1-i$ of the integers are below $2^l$ and at most $i+2$ are not.
\end{proof}

For an integer $0\le k_0\le2^r$ and a real $\chi>0$ put
\begin{equation}\label{unconditional-key-agreement-concrete:eq:M}
M(k_0,\chi)=\sum_{k=0}^{2^r-k_0}\binom{2^r-k_0}{k}\,2^{-\chi k}\,2^{\lambda(k_0+k-R(k_0+k))}.
\end{equation}

\begin{lemma}\label{unconditional-key-agreement-concrete:lem:code}
Let $Z_0$ be a set of at most $k_0$ positions, and let $P_z$ be a probability distribution on $\F_2^\lambda$ for each position $z$. Then
\[\sum_{x\in\F_2^L}\frac1{\operatorname{mult}(x)}\prod_{z\notin Z_0}\Bigl(2^{-\chi}+(1-2^{-\chi})\,P_z\bigl(V(x,z)\bigr)\Bigr)\le M(k_0,\chi).\]
\end{lemma}

\begin{proof}
A polynomial of degree below $r$ has an even number of non-zero values, so the differences of codewords are orthogonal to all polynomials of degree at most $2$. By Lemma~\ref{unconditional-key-agreement-concrete:lem:rank}, at most $2^{|Z|-R(|Z|)}$ codewords have given values outside a set $Z$ of positions.

Each factor of the product is at most $1$, so we may assume that $|Z_0|=k_0$. Choose a symbol from $P_z$ for each $z$, and let $Z$ contain $Z_0$ and each other position with probability $2^{-\chi}$, all independently. The sum is the expected number of $\lambda$-tuples of codewords that have the chosen symbols outside $Z$, and the probability that $|Z|=k_0+k$ is at most $\binom{2^r-k_0}k2^{-\chi k}$.
\end{proof}

\subsection{The hash function}

We need closeness to uniform in statistical distance only for the last seed. For the other seeds we can use a condition that requires less entropy~\cite{BDKPPSY11,DPW14}, namely that no event is much more likely than under the uniform distribution. We therefore consider the hockey-stick divergence, which for a random string $y\in\bits^\ell$ and $\iota>0$ is
\[\mathsf D_\iota(y)=\sum_{y'}\bigl(\Pr[y=y']-(1+\iota)2^{-\ell}\bigr)_+\in[0,1].\]
The statistical distance of $y$ from uniform is at most $\iota+\mathsf D_\iota(y)$. We use the values $\iota_j=2^{-4}$ for $j<K$ and $\iota_K=2^{-45}$. Hold the stage $j$ fixed for the rest of this subsection, and define
\begin{equation}\label{unconditional-key-agreement-concrete:eq:hash-error}
T_j=fm-v+\Bigl\lceil\log\frac{d'}{4\iota_j}\Bigr\rceil,\qquad\varepsilon'_j=C(f-1)2^{-\eta},\qquad\varepsilon''_j=C\,2^{(f-1)\eta-fm}.
\end{equation}

We write $x(\xi,Y)=(x_0,\dots,x_{f-1})$ for the map~\eqref{unconditional-key-agreement-concrete:eq:condenser}. For the next lemma we repeat the proof that Guruswami, Umans and Vadhan~\cite{GUV09} gave for Parvaresh--Vardy codes~\cite{PV05}. The map can be computed cheaply because we reduce modulo $X^C-1$.

\begin{lemma}[lossless condenser]\label{unconditional-key-agreement-concrete:lem:condenser}
Let $\mathcal A\subseteq\F_{2^m}^d$. For a uniform $\xi\in\F_{2^m}$, the set $\{x(\xi,Y):Y\in\mathcal A\}$ has expected size at least $\bigl(1-\varepsilon'_j-(|\mathcal A|-1)\varepsilon''_j\bigr)|\mathcal A|$.
\end{lemma}

\begin{proof}
Put $J=2^{m-\eta}$ and $D=2^m-C(f-1)J-C\lfloor(|\mathcal A|-1)/J^{f-1}\rfloor$, so that $2^{-m}D\ge1-\varepsilon'_j-(|\mathcal A|-1)\varepsilon''_j$. We may assume that $\mathcal A\ne\emptyset$ and $D>0$. For $Y\in\mathcal A$ and $k<f$ define the polynomial
\[Y^{(k)}(X)=\sum_{h<d}Y_h^{J^k}X^{(J^kh)\bmod C}.\]
Since $\xi_k^{J^k}=\xi$, we have $Y^{(k)}(\xi)=x_k^{J^k}$. So it suffices to show that there are at least $D|\mathcal A|$ different points $(\xi,Y^{(0)}(\xi),\dots,Y^{(f-1)}(\xi))$.

Suppose that there are fewer. Write each integer $0\le i<|\mathcal A|$ as $\sum_{k<f}i_kJ^k$, where $0\le i_k<J$ for $k<f-1$. By linear algebra there are polynomials $\psi_i(X)$ of degree below $D$, not all zero, such that for every $Y\in\mathcal A$ the polynomial
\begin{equation}\label{unconditional-key-agreement-concrete:eq:guv}
\sum_{i<|\mathcal A|}\psi_i(X)\prod_{k<f}Y^{(k)}(X)^{i_k}
\end{equation}
vanishes on $\F_{2^m}$. Its degree is below $2^m$, so it is the zero polynomial. This remains true when the $\psi_i$ are divided by their greatest common divisor, so we may assume that they have no common root.

Let $\vartheta$ be a primitive $C$-th root of unity in an extension of $\F_{2^m}$. Since $2$ is a primitive root modulo every power of $3$, the degree of $\vartheta$ over $\F_{2^m}$ is $(2C/3)/\gcd(2C/3,m)\ge d$. So the elements $Y^{(0)}(\vartheta)$, $Y\in\mathcal A$, are different. Since $Y^{(k)}(\vartheta)=Y^{(0)}(\vartheta)^{J^k}$, substituting $\vartheta$ in~\eqref{unconditional-key-agreement-concrete:eq:guv} shows that they are roots of $\sum_i\psi_i(\vartheta)Z^i$. This is a non-zero polynomial in $Z$ of degree below $|\mathcal A|$, a contradiction.
\end{proof}

We continue with a variant of the leftover hash lemma. For constant $X$, its hypothesis is that $Y$ has min-entropy at least $X$.

\begin{lemma}\label{unconditional-key-agreement-concrete:lem:hash}
Let $(X,Y)$ be a random element of $\R\times\F_{2^m}^d$ such that $\E\bigl(2^X\ind{Y=y}\bigr)\le1$ for all $y$. Then
\[\E_{\xi,\zeta}\mathsf D_{\iota_j}\bigl(\mathsf{hash}_{\xi,\zeta}(Y)\bigr)\le\E\min(1,2^{T_j-X})+\varepsilon'_j+84\cdot2^{T_j}\varepsilon''_j+2^{-60}.\]
\end{lemma}

\begin{proof}
Let $P$ be the distribution of $Y$, and let $P_\xi$ be its image under $x(\xi,\cdot)$.

\step{1}{the condenser} We claim that for every $s>0$,
\begin{equation}\label{unconditional-key-agreement-concrete:eq:excess}
\E_\xi\|(P_\xi-s)_+\|_1\le\E(1-s2^X)_++\varepsilon'_j+\min(1,\varepsilon''_j/s).
\end{equation}
By hypothesis $P(y)-s\le\E\bigl((1-s2^X)\ind{Y=y}\bigr)$, so replacing $P$ by $\min(P,s)$ removes a mass of at most $\E(1-s2^X)_+$. What remains is a convex combination of measures that have mass $s$ on each element of a set $\mathcal A$ with $|\mathcal A|\le\lceil1/s\rceil$. For such a measure the left-hand side is at most $s|\mathcal A|\min(1,\varepsilon'_j+\varepsilon''_j/s)$, by Lemma~\ref{unconditional-key-agreement-concrete:lem:condenser}. The claim follows because the left-hand side is convex in $P$ and the average of $s|\mathcal A|$ is at most $1$.

\step{2}{the linear map} Fix $\xi$, and put $s^*=2^{-T_j-1}$ and $P'=\min(P_\xi,s^*)$. Let $P''_\zeta$ be the image of $P'$ under the map~\eqref{unconditional-key-agreement-concrete:eq:hash}, and let $U$ be the uniform measure of the same mass. For $\alpha\ne0$, the inner product of $\alpha$ with the right-hand side of~\eqref{unconditional-key-agreement-concrete:eq:hash} is
\[\ip\alpha{x''}+\tr\bigl(\phi_\alpha(\zeta)\,x'\bigr),\]
where $\tr$ is the trace of $\F_{2^v}$ over $\F_2$ and $\phi_\alpha$ is a non-constant polynomial of degree at most $d'$. So each linear form in $(x_0,\dots,x_{f-1})$ arises from at most $d'$ pairs $(\alpha,\zeta)$, and Parseval's identity gives
\[\E_\zeta2^{\ell_j}\|P''_\zeta-U\|_2^2\le d'2^{fm-v}\|P'\|_2^2\le4\iota_j2^{T_j}\|P'\|_2^2.\]
Since $(y-\iota)_+\le y^2/(4\iota)$ for all real $y$, it follows that
\[\E_\zeta\mathsf D_{\iota_j}\bigl(\mathsf{hash}_{\xi,\zeta}(Y)\bigr)\le\|(P_\xi-s^*)_+\|_1+\frac{\|P'\|_2^2}{2s^*}=\frac1{s^*}\int_0^{s^*}\|(P_\xi-s)_+\|_1\,ds .\]

\step{3}{the average} Now apply~\eqref{unconditional-key-agreement-concrete:eq:excess}. The average of $(1-s2^X)_+$ over $s\in[0,s^*]$ is at most $\min(1,2^{T_j-X})$. Splitting the interval at $2^{-60}s^*$ shows that the average of $\min(1,\varepsilon''_j/s)$ is at most $2^{-60}+42\,\varepsilon''_j/s^*$.
\end{proof}

\subsection{Extraction}

For each stage $j$ fix two more real parameters $\chi,\nu>0$, to be used only in the analysis. Let $k_0=\min(2^r,\lfloor2^{i_j-1}\rfloor2^g)$ and
\begin{align}
H_j&=\frac{\nu\chi}{p_j}+\frac qL\log M(k_0,\chi)+\frac{\Upsilon q}b+120,\label{unconditional-key-agreement-concrete:eq:H}\\
\varepsilon_j&=\sum_{k\ge1}2^{-k}\operatorname{tail}^-\Bigl(\nu,\frac{T_j+k}\chi\Bigr)+\varepsilon^{\mathrm{ov}}_j+\varepsilon'_j+84\cdot2^{T_j}\varepsilon''_j+2^{-59}.\label{unconditional-key-agreement-concrete:eq:eps}
\end{align}

\begin{proposition}\label{unconditional-key-agreement-concrete:prop:extract}
Fix $\msgs$ and a stage $j$. Let $\mathcal A$ be a set of at least $2^{H_j}$ strings $\omega$ on which $\sigma_0$, the state of stage $j$ and the bits of $t$ in the rows of $\Excl_j(\omega)$ are constant, and let $\omega$ be uniform on $\mathcal A$. Then the average of $\mathsf D_{\iota_j}(F'_j(\omega,u))$ over all seeds $u$ for stage $j$ is at most $\varepsilon_j+\Pr[t\text{ is exceptional}]$.
\end{proposition}

\begin{proof}
We identify $\mathcal A$ with a set of public strings and order the rows. For a row $\varrho$ in a bucket $\beta$ of the stage, let $Z_\varrho$ be the set of positions $z$ for which $z''$ is a prefix of a point of $\mathcal P_\beta$. The hull is spanned by at most $i_j$ points, so $|Z_\varrho|\le k_0$. Put $M=M(k_0,\chi)$.

For $t\in\mathcal A$ let $P_t(\varrho,z)$ be the probability that a uniform element of $\mathcal A$ has the same symbol as $t$ in row $\varrho$ at position $z$, given that it agrees with $t$ on the earlier rows. We truncate the information content of this symbol at $\chi$: put $G_t(\varrho,z)=0$ for $z\in Z_\varrho$, and otherwise
\[G_t(\varrho,z)=-\log\bigl(2^{-\chi}+(1-2^{-\chi})P_t(\varrho,z)\bigr).\]
Then $0\le G_t\le\min(\chi,-\log P_t)$. In particular $G_t$ vanishes on the excluded rows.

\step{1}{all symbols} For fixed earlier rows, the sum of $\prod_z2^{-G_t(\varrho,z)}/\operatorname{mult}(t_\varrho)$ over the possible values of $t_\varrho$ is at most $M$, by Lemma~\ref{unconditional-key-agreement-concrete:lem:code}. Summing over the $q/L$ rows from the last to the first gives
\[\sum_{t\in\mathcal A}\frac1{\operatorname{mult}(t)}\prod_{\varrho,z}2^{-G_t(\varrho,z)}\le M^{q/L}.\]
By Markov's inequality, all but a fraction $2^{-60}$ of the $t\in\mathcal A$ are exceptional or satisfy
\begin{equation}\label{unconditional-key-agreement-concrete:eq:total-information}
\sum_{\varrho,z}G_t(\varrho,z)\ge H_j-\frac qL\log M-\frac{\Upsilon q}b-120=\frac{\nu\chi}{p_j}.
\end{equation}

\step{2}{the sampled symbols} Let $X(t,\pi)$ be the sum of $G_t(\varrho,z)$ over the rows $\varrho\in\Samp_j(\pi)$, where $z$ is the addressed position. For fixed $t$ and uniform $\pi$, the variable $X/\chi$ is a sum of $\theta$-wise independent terms in $[0,1]$, one for each bucket. If~\eqref{unconditional-key-agreement-concrete:eq:total-information} holds, its expectation is at least $\nu$ by Lemma~\ref{unconditional-key-agreement-concrete:lem:sampling}. Since
\[\min(1,2^{T_j-X})\le\sum_{k\ge1}2^{-k}\ind{X\le T_j+k},\]
Lemma~\ref{unconditional-key-agreement-concrete:lem:tail} then bounds $\E_\pi\min(1,2^{T_j-X})$ by the sum over $k$ in~\eqref{unconditional-key-agreement-concrete:eq:eps}.

\step{3}{the compacted string} Fix a sampler seed $\pi$ that does not overflow. The set of buckets that are successful under $\pi$ is constant on $\mathcal A$. If another bucket has a sampled row $\varrho$, then $\varrho$ is excluded or the addressed position lies in $Z_\varrho$, so the bucket contributes $0$ to $X$. By Lemma~\ref{unconditional-key-agreement-concrete:lem:overflow}, a value $y$ of the compacted string $Y$ prescribes the symbols of all successful buckets. Hence
\[2^X\ind{Y=y}\le\prod_{(\varrho,z)}\frac{\ind{V(t_\varrho,z)\text{ is the prescribed symbol}}}{P_t(\varrho,z)},\]
where the product is over the addressed rows and positions of the successful buckets. These rows are different, and each factor has expectation at most $1$ given the earlier rows. So $(X,Y)$ satisfies the hypothesis of Lemma~\ref{unconditional-key-agreement-concrete:lem:hash}. Apply that lemma and average over $\pi$, using Steps~1 and~2 and Lemma~\ref{unconditional-key-agreement-concrete:lem:overflow}.
\end{proof}



%% ---- kernel.tex ----
\section{From circuits to cubic multigraphs}\label{unconditional-key-agreement-concrete:sec:kernel}
The count $N=2(S-q)$ from Section~\ref{sec:cut} is treated rigorously in this section. Along the way we remove an obstacle that the earlier discussion passed over: many inputs may sit on one edge, in which case a random cut does not divide them evenly. The arguments are all independent of the protocol.

Multigraphs are finite, with loops and parallel edges allowed. Every edge, including a loop, consists of two \emph{half-edges}. A multigraph is \emph{cubic} if each vertex has three half-edges.

\subsection{A normal form}

We consider Boolean functions $A(\omega,p)$, where $\omega$ has $q'\ge2$ bits and the possibly empty string $p$ is hard-wired into the functions at the gates. Later, $\omega$ will contain the public string. Condition~(iii) below is needed only in Section~\ref{unconditional-key-agreement-concrete:sec:circuit-monotone}.

\begin{definition}[circuit graph in normal form]\label{unconditional-key-agreement-concrete:def:wiring}
A \emph{circuit graph of size $S$} is a directed acyclic graph whose \emph{nodes} are $q'$ \emph{inputs}, one for each bit of $\omega$, and $S$ \emph{gates}, numbered from $1$ to $S$, such that
\begin{enumerate}[label=(\roman*)]
\item each gate reads two different nodes, which are inputs or gates with smaller numbers;
\item each gate other than gate $S$, the \emph{output}, is read by some gate; and
\item for each $\tau\le S$, at most $1+\log S$ of the first $\tau$ gates are read by none of the first $\tau$ gates. We call these the \emph{sinks} of the first $\tau$ gates.
\end{enumerate}
A Boolean function $A(\omega,p)$ is \emph{computable on} this graph if for each $p$ one can assign functions $\bits^2\to\bits$ to the gates so that the output computes $A(\cdot,p)$.
\end{definition}

\begin{lemma}[normal form]\label{unconditional-key-agreement-concrete:lem:normal}
If $A(\omega,p)$ is computed by a circuit with fewer than $S$ gates, then $A$ is computable on a circuit graph of size $S$.
\end{lemma}

\begin{proof}
Regard the bits of $p$ as constants. Go through the gates in order. If a gate reads at most one node, remove it and let the gates that read it, or the output, apply its function. Afterwards $A$ is a function of the value of one node, for each $p$. Remove the gates that have no path to this node, and append gates until there are $S$. Each new gate reads the preceding output and an input different from it; the first applies the remaining function, and the others pass the value on. None of these steps depends on the value of $p$.

It remains to number the gates so that (iii) holds; compare~\cite{SU70}. For a node $v$ let $a(v)$ be the number of gates, not yet numbered, that are equal to $v$ or have a path to it. To \emph{process} a gate that is not yet numbered, process the two nodes that it reads, beginning with one for which $a$ is largest, and then give the gate the next number. Processing an input or a numbered gate has no effect. We process the output.

Consider a call that numbers $a\ge1$ gates. We claim that at any time during the call at most $1+\log a$ of the gates that it has numbered are read by none of these gates. At the end of the call there is exactly one such gate. The two recursive calls number $a_1\ge a_2$ gates, where $a_1+a_2<a$. By induction there are at most $1+\log a_1$ such gates during the first call, if $a_1>0$, and at most $2+\log a_2\le1+\log a$ during the second, if $a_2>0$.
\end{proof}

\subsection{The kernel}

Consider a circuit graph of size $S>q'$ in which $q_0$ inputs are not read. We first construct a directed graph $\widehat G$ that has vertices of degree three instead of fan-out. As vertices we take the gates, the inputs that are read, and one new vertex, the \emph{root}, which receives an edge from the output. The \emph{successors} of a node are the gates that read it. A node with one successor is joined to it directly. If a node has $f\ge2$ successors, we add a directed path of $f-1$ \emph{fan-out vertices} that starts at the node. There is an edge from the $i$-th of them to the $i$-th successor in the order of the gates, plus an edge from the last one to the last successor. The \emph{time} of a gate is its number. The $i$-th fan-out vertex is assigned the same time as the $i$-th successor. Times do not decrease along directed edges.

The degree is three for gates and fan-out vertices and is one for all other vertices. There are $S-q'+q_0+1$ fan-out vertices, as can be seen by comparing in-degrees and out-degrees. Add a loop at the root, ignore the directions, and delete vertices of degree one as long as there are any. The resulting graph is the $2$-core. It is a subdivision of a connected cubic multigraph $G$, the \emph{kernel} of $\widehat G$. The difference between the numbers of edges and vertices is preserved by the deletions and by the subdivisions. Therefore $G$ has
\begin{equation}\label{unconditional-key-agreement-concrete:eq:kernel-size}
N=2(S-q'+q_0+1)
\end{equation}
vertices, one of which is the root. Apart from the added loop, every edge of $G$ corresponds to a path in $\widehat G$, which is closed if the edge is a loop. This path and the deleted trees attached to its inner vertices form a \emph{piece}. The pieces partition the edges of $\widehat G$.

There is a directed path from every vertex to the root; hence each deleted tree is a read-once formula whose output enters an inner vertex of the path of a piece. An inner vertex that is a gate (an \emph{inner gate}) has one incoming and one outgoing edge on the path. At an inner fan-out vertex, both edges on the path are outgoing. This means that the path either is directed or consists of two directed paths that start at its only inner fan-out vertex.

\subsection{Pieces with many inputs}

A random coloring of $G$ divides the inputs evenly only if no piece contains many of them. The \emph{redundancy} of a piece whose path has $k$ inner vertices is its number of inputs minus $\min(k,2)$. A circuit graph is \emph{reduced} if all pieces have redundancy $0$ or, equivalently, if every path has at most two inner vertices and every deleted tree is a single input. For a reduced circuit graph, the path of an edge $uv$ has, up to reversal, one of the forms
\[
u\to v,\qquad u\to\bullet\to v,\qquad u\to\bullet\to\bullet\to v,\qquad u\leftarrow\circ\to v,\qquad u\leftarrow\circ\to\bullet\to v,
\]
where each inner gate $\bullet$ and each inner fan-out vertex $\circ$ also receives an edge from an input.

\begin{lemma}\label{unconditional-key-agreement-concrete:lem:reduce}
Let $A(\omega,p)$ be computable on a circuit graph of size $S>q'$, and let $s\ge1$ be an integer. Then at least one of the following holds.
\begin{enumerate}[label=\textup{(\roman*)}]
\item There is a set $J$ of inputs with $s<|J|\le4s$ such that, for each $p$, fixing the inputs in $J$ gives at most $2^{|J|-s}$ different subfunctions of $A(\cdot,p)$.
\item By appending at most $s$ gates one obtains a reduced circuit graph on which $A$ is computable and in which the same inputs are read.
\end{enumerate}
\end{lemma}

\begin{proof}
Consider $k$ consecutive inner vertices of the path of a piece, and fix the inputs of their formulas. These vertices then apply a function of one bit to the value that enters along the path, or they send two constants along it. There are at most $2^{\min(k,2)}$ possibilities. We distinguish three cases.

\emph{Some piece has at least $s+2$ inputs.} The inner vertices of its path and their formulas form a binary tree, which we root at an inner vertex next to an end of the path. Let $J$ be the set of inputs of a minimal subtree with at least $s+2$ inputs. Then $|J|\le2s+2$, and there are at most four subfunctions.

\emph{There is no such piece, and the total redundancy is at least $s$.} Choose pieces of positive redundancy until their total redundancy is at least $s$, and let $J$ be the set of their inputs. The number of inputs of each is at most three times its redundancy, so $|J|\le3(s-1)+s+1$, and (i) holds.

\emph{The total redundancy is less than $s$.} It suffices to show that a positive total redundancy can be decreased by appending a gate that reads the output and another node $v$, and passes on the value of the output. This preserves the conditions of Definition~\ref{unconditional-key-agreement-concrete:def:wiring}. In $\widehat G$ it subdivides the edge into the root and the edge that takes the value of $v$ to its last successor, and joins the two new vertices.
\begin{itemize}
\item If some formula contains a gate, let $v$ be a node that its last gate reads. A path with $k$ inner vertices is replaced by three paths: two that together have $k-1$ inner vertices, and one that has two.
\item Otherwise some path has $k\ge3$ inner vertices. If one of them is a gate that is read by another of them, let $v$ be this gate. If not, they are a fan-out vertex and two gates, which are the only successors of an input $v$. In both cases the path is divided between two inner vertices.
\end{itemize}
The sum of $\min(k,2)$ over all pieces increases, and the number of inputs stays the same.
\end{proof}



%% ---- chain.tex ----
\section{The halves take turns}\label{unconditional-key-agreement-concrete:sec:security}
We carry out the argument of Section~\ref{sec:turns} for a circuit equipped with a coloring. Fix valid parameters and let $q'=q+\ell_0$ be the length of $\omega=(\sigma_0,t)$. In keeping with the ideal distribution, we take $(\omega,\msgs)$ to be uniform. By Lemma~\ref{unconditional-key-agreement-concrete:lem:state}, the seeds $\sigma_j$ are functions of $(\omega,\msgs)$.

\subsection{A condition on the coloring}

A distinguisher reads $\omega$, the messages $\msgs$ and a challenge $\mathbf{k}\in\bits^{128}$ that is either the key or uniform. We use the circuit graphs of Definition~\ref{unconditional-key-agreement-concrete:def:wiring} with $p=(\msgs,\mathbf k)$, meaning that the functions at the gates are determined by $\msgs$ and $\mathbf k$. For the gates of one interval, we apply the following bound in the style of Nechiporuk~\cite{Nec66}.

\begin{lemma}[number of subfunctions]\label{unconditional-key-agreement-concrete:lem:subfunctions}
Let $f(x,a)\in\bits^w$ be computed by a circuit with $D$ gates, whose inputs are divided into \emph{variables} $x$ and \emph{parameters} $a$. Then there are at most $2^{\varphi D+w}$ different subfunctions $f(\cdot,a)$, where $\varphi=2/3$.
\end{lemma}

The proof is in Section~\ref{sec:smallest-subfunctions}.

\begin{definition}[times and colors]\label{unconditional-key-agreement-concrete:def:surplus}
Consider a circuit graph of size $S$, integers $0=\tau_0\le\tau_1\le\dots\le\tau_K=\tau_{K+1}=S$, called \emph{times}, and a coloring of the nodes with $\pm1$. Let $P_j$ be the set of the first $\tau_j$ gates, and call $P_j\setminus P_{j-1}$ the $j$-th \emph{interval}. For $1\le j\le K$ let
\begin{itemize}
\item $V_j$ be the set of nodes of color $(-1)^j$;
\item $L_j=V_j\cap(P_j\setminus P_{j-1})$ be the set of gates of this color in the $j$-th interval;
\item $X_j$ be the set of nodes in $V_j$ that are read by a gate in $P_j\setminus V_j$; and
\item $I_j$ be the set of inputs that lie in $V_j$ or are read by no gate in $P_{j+1}$.
\end{itemize}
With $\delta_j$ from~\eqref{unconditional-key-agreement-concrete:eq:delta}, put
\[
h_j=(1-\delta_j)|I_j|-|X_j|-\varphi|L_j| .
\]
\end{definition}

The quantity $h_j$ can be loosely interpreted as a lower bound on the conditional min-entropy of the inputs $I_j$, given the excluded rows and everything that the nodes in $V_j$ could send to the other color up to time $\tau_j$. In the theorem below, we also refer to $\Delta_j$ from~\eqref{unconditional-key-agreement-concrete:eq:delta}, $s_j$ and $\varepsilon^{\mathrm{ov}}_j$ from~\eqref{unconditional-key-agreement-concrete:eq:overflow}, $H_j$ and $\varepsilon_j$ from~\eqref{unconditional-key-agreement-concrete:eq:H} and~\eqref{unconditional-key-agreement-concrete:eq:eps}, and
\begin{equation}\label{unconditional-key-agreement-concrete:eq:advantage}
\varepsilon=\frac{17}{16}\biggl(2^{-45}+\sum_{j=1}^K\bigl(\varepsilon_j+\varepsilon^{\mathrm{ov}}_j+2^{-49}\bigr)\biggr).
\end{equation}

\begin{theorem}\label{unconditional-key-agreement-concrete:thm:chain}
Suppose that a Boolean function $A(\omega,\msgs,\mathbf{k})$ is computable on a circuit graph for which some choice of the times $\tau_j$ and of the coloring satisfies
\begin{equation}\label{unconditional-key-agreement-concrete:eq:surplus}
h_j\ge H_j+\ell_0+52+\Delta_j+s_{j+1}\qquad(1\le j\le K).
\end{equation}
Then, for uniform and independent $\omega$, $\msgs$ and $U\in\bits^{128}$,
\[
\bigl|\Pr[A(\omega,\msgs,\sigma_K)=1]-\Pr[A(\omega,\msgs,U)=1]\bigr|\le\varepsilon .
\]
\end{theorem}

\subsection{What one half knows about the other}
We consider two values of $\omega$ equivalent for stage $j$ if they look the same to the half outside $V_j$, even when it has the gift from Section~\ref{sec:turns}. The strategy in that gift is the function $M_j$ below. The argument uses two facts about the gift. Lemma~\ref{unconditional-key-agreement-concrete:lem:rectangle} shows that it is determined by what the half $V_j$ knew when the previous stage ended. Lemma~\ref{unconditional-key-agreement-concrete:lem:cells} shows that it is short and that most equivalence classes are large as a result.

In this subsection and the next, we work with a fixed choice of circuit graph, times and coloring satisfying~\eqref{unconditional-key-agreement-concrete:eq:surplus}. For each $(\msgs,\mathbf{k})$, we fix functions at the gates according to Definition~\ref{unconditional-key-agreement-concrete:def:wiring}. Note that the objects defined below depend on $(\msgs,\mathbf{k})$. Let $X_j^+=X_j$, except that the output is added to $X_K^+$ if it lies in $V_K$.

We view the gates in $L_j$ as a circuit whose inputs are the other nodes read by these gates and whose outputs are $X_j^+\cap L_j$. An input of this circuit is a parameter if it lies in $V_j$ and is either a bit of $t$ or a gate in $P_{j-1}$. The variables are the remaining inputs of the circuit, which are bits of $\sigma_0$ or lie outside $V_j$. Let $M_j(\omega)$ be the subfunction, from the variables to the outputs, that results when the parameters have their values under $\omega$.

\begin{definition}\label{unconditional-key-agreement-concrete:def:equivalent}
We write $\omega\sim_j\omega'$ if $\omega$ and $\omega'$ agree on $\sigma_0$ and on the inputs outside $I_j$, give the same values to the nodes in $X_j^+\setminus L_j$, and satisfy $M_j(\omega)=M_j(\omega')$. Put $\mathcal Z_j(\omega)=\{d\in\F_2^{q'}:\omega+d\sim_j\omega\}$.
\end{definition}

Part~(b) of the next lemma is a form of the rectangle property in communication complexity, with the two colors acting as the parties.

\begin{lemma}\label{unconditional-key-agreement-concrete:lem:rectangle}
\begin{enumerate}[label=\textup{(\alph*)}]
\item If $\omega\sim_j\omega'$, then all nodes in $X_j^+$ and all gates in $P_j\setminus V_j$ have the same values under $\omega$ and $\omega'$.
\item If $j\ge2$ and $\omega\sim_{j-1}\omega^*$, then $\mathcal Z_j(\omega)=\mathcal Z_j(\omega^*)$.
\item The set $\mathcal Z_1(\omega)$ does not depend on $\sigma_0$.
\end{enumerate}
\end{lemma}

\begin{proof}
(a) An input outside $V_j$ that is read by a gate in $P_j$ is not in $I_j$, so it has the same value under $\omega$ and $\omega'$. We use induction over the gates. A gate in $P_j\setminus V_j$ reads only such inputs, earlier gates in $P_j\setminus V_j$ and nodes in $X_j$ that are inputs or earlier gates. The value of a gate in $X_j^+\cap L_j$ is a coordinate of $M_j$, and this coordinate depends only on variables that are bits of $\sigma_0$, such inputs, or earlier gates in $P_j\setminus V_j$.

(b) Let $d\in\mathcal Z_j(\omega)$, and let $Y$ consist of the gates in $P_{j-1}$ and the inputs that are read by a gate in $P_j$. The sets $V_{j-1}$ and $V_j$ are complementary. By (a) and the definition of $I_{j-1}$ and $I_j$, the values on $Y$ under $\omega^*$ differ from those under $\omega$ only on $V_{j-1}\setminus X_{j-1}$, and the values on $Y$ under $\omega+d$ differ from those under $\omega$ only on $V_j\setminus X_j$. In particular, a node that is read by a gate in $P_{j-1}$ of the opposite color has the same value under $\omega$, $\omega^*$ and $\omega+d$. By induction over the gates, $\omega^*+d$ gives the same values as $\omega^*$ to $Y\cap V_{j-1}$, and the same values as $\omega+d$ to $Y\cap V_j$.

The values on $Y\cap V_j$ determine $M_j$ and the values on $X_j^+\setminus L_j$. These data therefore agree for $\omega^*+d$ and $\omega+d$, and for $\omega$ and $\omega^*$. They agree for $\omega+d$ and $\omega$ by the choice of $d$. Since $d$ vanishes on $\sigma_0$ and outside $I_j$, it follows that $d\in\mathcal Z_j(\omega^*)$. The other inclusion holds by symmetry.

(c) Since $P_0$ is empty, $X_1^+\setminus L_1$ consists of inputs and $M_1$ depends only on $t$.
\end{proof}

We also give away the excluded rows, which determine the earlier seeds, and the rows to be sampled in the next stage. Those rows contain inputs of both colors, and the next stage requires the inputs in $V_j$ to be fixed.
For $j<K$ and a possible value $u'$ of $\sigma_j$, let
\[
\mathcal C_{j,u'}(\omega)=\{\omega'\sim_j\omega:\ \omega'\text{ agrees with }\omega\text{ on the rows in }\Excl_j(\omega)\cup\Samp_{j+1}(u')\} .
\]
We extend this definition to $j=K$ by setting $\Samp_{K+1}(u')=\emptyset$. By convention, $\varepsilon^{\mathrm{ov}}_{K+1}=0$ and no $u'$ overflows in stage $K+1$.

\begin{lemma}\label{unconditional-key-agreement-concrete:lem:cells}
Let $1\le j\le K$, and fix $\mathbf{k}$ and $u'$.
\begin{enumerate}[label=\textup{(\alph*)}]
\item For each $\msgs$, the sets $\mathcal C_{j,u'}(\omega)$ form a partition of $\bits^{q'}$. On each of them the seeds $\sigma_0,\dots,\sigma_{j-1}$ are constant, and so are the states of stage $j$ and, if $j<K$, of stage $j+1$.
\item For uniform $(\omega,\msgs)$, the probability that $|\mathcal C_{j,u'}(\omega)|<2^{H_j}$ and the sampler seed of $u'$ does not overflow in stage $j+1$ is at most $2^{-50}+2^{-51}$.
\end{enumerate}
\end{lemma}

\begin{proof}
(a) Let $\omega'\in\mathcal C_{j,u'}(\omega)$. By Lemma~\ref{unconditional-key-agreement-concrete:lem:state}, $\Excl_j(\omega)$ contains all rows that are used under $\omega$ before stage $j$. By induction over the stages, $\omega'$ gives the same seeds $\sigma_0,\dots,\sigma_{j-1}$ as $\omega$, and these determine the two states. In particular $\Excl_j(\omega')=\Excl_j(\omega)$, so $\mathcal C_{j,u'}(\omega')=\mathcal C_{j,u'}(\omega)$.

(b) Let $I$ be the set of bits of $t$ in $I_j$, so that $|I|\ge|I_j|-\ell_0$. This set does not depend on $\msgs$. Call a part of the partition \emph{typical} if the rows in $\Excl_j$ contain at most $\delta_j|I|+\Delta_j$ bits of $I$. By Lemma~\ref{unconditional-key-agreement-concrete:lem:excluded}, $\omega$ lies in a typical part except with probability $2^{-50}$.

Fix $\msgs$ such that the sampler seed of $u'$ does not overflow, and fix all inputs outside $I$. A decision tree can query the bits of $I$ in the rows used in stage $1$, then those in the rows used in stage $2$, and so on up to stage $j-1$, and finally the remaining bits of $I$ in the rows of $\Excl_j$. On a typical part it makes at most $\delta_j|I|+\Delta_j$ queries, and at most $2^{\delta_j|I|+\Delta_j}$ leaves have at most this depth. A part is determined by its leaf, by the at most $s_{j+1}$ bits in the rows of $\Samp_{j+1}(u')$, by the values on $X_j^+\setminus L_j$ and by $M_j$. By Lemma~\ref{unconditional-key-agreement-concrete:lem:subfunctions} and~\eqref{unconditional-key-agreement-concrete:eq:surplus}, the binary logarithm of the number of typical parts is at most
\[
\delta_j|I_j|+\Delta_j+s_{j+1}+|X_j|+1+\varphi|L_j|=|I_j|-h_j+\Delta_j+s_{j+1}+1\le|I|-H_j-51 .
\]
So the typical parts with fewer than $2^{H_j}$ elements cover at most a fraction $2^{-51}$ of $\bits^I$.
\end{proof}

\subsection{The induction over the stages}
Each stage works well with an independent uniform seed (Step~1). Its true seed is nearly as good, because it is nearly uniform given everything that decides how well the stage works (Step~2).

We now prove Theorem~\ref{unconditional-key-agreement-concrete:thm:chain}. Fix $\mathbf{k}$, and put $\varkappa=1+\iota_1=17/16$. For $u\in\bits^{\ell_{j-1}}$ and $u'\in\bits^{\ell_j}$ define the density
\[
Q_j(\omega,u,u')=2^{\ell_j}\Pr_{\omega'\in\mathcal C_{j,u'}(\omega)}[F_j(\omega',u)=u'],
\]
where $\omega'$ is uniform in the indicated set. The following functions, with values in $[0,1]$, measure its deviation from $1$:
\[
\psi_{j,u}(\omega)=\Bigl(1-\frac\varkappa{Q_j(\omega,u,F_j(\omega,u))}\Bigr)_+\quad(j<K),\qquad\psi_{K,u}(\omega)=\bigl(1-Q_K(\omega,u,\mathbf k)\bigr)_+ .
\]
We compare a uniform and independent seed $u$ with the true seed:
\[
\bar\psi_j=\E_{\msgs,\omega,u}\psi_{j,u}(\omega),\qquad \psi^*_j=\E_{\msgs,\omega}\psi_{j,\sigma_{j-1}}(\omega).
\]

Let $j<K$, fix $\msgs$, and let $u$ be either a fixed seed or $\sigma_{j-1}(\omega)$. In both cases $u$ is constant on each set $\mathcal C_{j,u'}(\omega)$, by Lemma~\ref{unconditional-key-agreement-concrete:lem:cells}(a). So if, for each $u'$, a function $G(\cdot,u')$ is constant on these sets, then
\begin{equation}\label{unconditional-key-agreement-concrete:eq:density}
\E_\omega G\bigl(\omega,F_j(\omega,u)\bigr)=\sum_{u'}\E_\omega\ind{F_j(\omega,u)=u'}\,G(\omega,u')=\E_{\omega,u'}Q_j(\omega,u,u')\,G(\omega,u'),
\end{equation}
where $u'$ is uniform in the last expectation. In particular,
\begin{equation}\label{unconditional-key-agreement-concrete:eq:density-excess}
\E_\omega\psi_{j,u}(\omega)=\E_{\omega,u'}\bigl(Q_j(\omega,u,u')-\varkappa\bigr)_+ .
\end{equation}

\step{1}{$\bar\psi_j\le\varepsilon_j+\varepsilon^{\mathrm{ov}}_{j+1}+2^{-49}+2^{-45}\ind{j=K}$}
First let $j<K$. The set $\mathcal C=\mathcal C_{j,u'}(\omega)$ depends on $u'$ only through its sampler seed. Fix $\msgs$, $\omega$, this sampler seed and all of $u$ except its offset. The equation $F_j(\omega',u)=u'$ says that $F'_j(\omega',u)$ equals $u'$ with the offset added to its first bits. The offset is as long as the fixed part of $u'$, so this string is uniform over the choice of the offset and of the rest of $u'$. The average of the term in~\eqref{unconditional-key-agreement-concrete:eq:density-excess} over these choices is therefore $\mathsf D_{\iota_j}(F'_j(\omega',u))$, for $\omega'$ uniform in $\mathcal C$. Likewise, the average of $\psi_{K,u}(\omega)$ over the offset is the statistical distance of $F'_K(\omega',u)$ from uniform, which is at most $2^{-45}+\mathsf D_{\iota_K}(F'_K(\omega',u))$.

If $|\mathcal C|\ge2^{H_j}$, then by Lemma~\ref{unconditional-key-agreement-concrete:lem:cells}(a) and Proposition~\ref{unconditional-key-agreement-concrete:prop:extract} the average of the divergence over $u$ is at most $\varepsilon_j$ plus the fraction of exceptional public strings in $\mathcal C$. The sets $\mathcal C$ form a partition, so this fraction is at most $2^{-60}$ on average over $\omega$. By Lemmas~\ref{unconditional-key-agreement-concrete:lem:overflow} and~\ref{unconditional-key-agreement-concrete:lem:cells}(b), the case $|\mathcal C|<2^{H_j}$ has probability at most $\varepsilon^{\mathrm{ov}}_{j+1}+2^{-50}+2^{-51}$.

\step{2}{$\psi^*_1=\bar\psi_1$, and $\psi^*_j\le\varkappa\bar\psi_j+\psi^*_{j-1}$ for $j\ge2$}
Fix $\msgs$. The set $\mathcal C_{j,u'}(\omega)$ consists of the $\omega+d$ for which $d\in\mathcal Z_j(\omega)$ vanishes on the rows in $\Excl_j(\omega)\cup\Samp_{j+1}(u')$, and the state of stage $j$ is constant on it. So by Lemma~\ref{unconditional-key-agreement-concrete:lem:state}, $\psi_{j,u}(\omega)$ is determined by
\[
\mathcal Z_j(\omega),\qquad\text{the state of stage }j,\qquad\text{the contents of the rows in }\Samp_j(u).
\]
For $j=1$ none of these depends on $\sigma_0$, by Lemma~\ref{unconditional-key-agreement-concrete:lem:rectangle}(c), and so $\psi^*_1=\bar\psi_1$. For $j\ge2$ all three are constant on $\mathcal C_{j-1,u}(\omega)$, by Lemmas~\ref{unconditional-key-agreement-concrete:lem:rectangle}(b) and~\ref{unconditional-key-agreement-concrete:lem:cells}(a). So \eqref{unconditional-key-agreement-concrete:eq:density} and~\eqref{unconditional-key-agreement-concrete:eq:density-excess}, for stage $j-1$ and its true seed, give
\[
\E_\omega\psi_{j,\sigma_{j-1}}(\omega)=\E_{\omega,u}Q_{j-1}(\omega,\sigma_{j-2},u)\,\psi_{j,u}(\omega)\le\varkappa\E_{\omega,u}\psi_{j,u}(\omega)+\E_\omega\psi_{j-1,\sigma_{j-2}}(\omega).
\]
Now average over $\msgs$.

\step{3}{the output}
By Steps~1 and~2, $\psi^*_K\le\varepsilon$ for every $\mathbf{k}$. By Lemma~\ref{unconditional-key-agreement-concrete:lem:rectangle}(a), the output $A(\omega,\msgs,\mathbf{k})$ is constant on $\mathcal C_{K,\mathbf{k}}(\omega)$, and on this set $\sigma_K=\mathbf{k}$ has probability at least $2^{-128}(1-\psi_{K,\sigma_{K-1}}(\omega))$. So for $y\in\bits$,
\[
\Pr[A(\omega,\msgs,\mathbf{k})=y,\ \sigma_K=\mathbf{k}]\ge2^{-128}\bigl(\Pr[A(\omega,\msgs,\mathbf{k})=y]-\varepsilon\bigr).
\]
Summing over $\mathbf{k}$ gives $\Pr[A(\omega,\msgs,\sigma_K)=y]\ge\Pr[A(\omega,\msgs,U)=y]-\varepsilon$ for both values of $y$.\qed



%% ---- coloring.tex ----
\section{Coloring a circuit at random}\label{unconditional-key-agreement-concrete:sec:circuit-monotone}
Theorem~\ref{unconditional-key-agreement-concrete:thm:chain} needs one coloring that is simultaneously good for all $K$ intervals. We find it by coloring the kernel at random and controlling the fluctuations. Theorem~\ref{unconditional-key-agreement-concrete:thm:criterion-monotone} states the outcome as a criterion for security, purely in terms of the parameters of the protocol.

\subsection{The random cut}
The cut is described by random signs.
Edges as well as vertices receive signs, with each half-edge taking the sign of its edge. A vertex is \emph{bichromatic} if its three half-edges do not all have the same sign. The \emph{four signs at} a vertex are the sign of the vertex and those of its half-edges.

\begin{theorem}\label{unconditional-key-agreement-concrete:thm:monotone}
Let $c$ and $\Lambda$ be as in a row of Table~\ref{unconditional-key-agreement-concrete:tab:rules}. For every cubic multigraph $G=(V,E)$ there are random signs $(x,m)\in\signs^E\times\signs^V$ with the following properties.
\begin{enumerate}[label=\textup{(\alph*)}]
\item The pairs $(x,m)$ and $(-x,-m)$ have the same distribution.
\item Each vertex $v$ is bichromatic with probability at most $c$. Two given half-edges at $v$ have different signs with probability at most $2c/3$, and the sign of a given half-edge at $v$ differs from $m_v$ with probability at most $c/3$.
\item For $v\in V$ let $F_v$ and $F'_v$ be non-decreasing functions of the four signs at $v$, with values in intervals of lengths $l_v$ and $l'_v$. Then $F=\sum_v(F_v-F'_v)$ satisfies
\[
\E\exp(F-\E F)\le\exp\Bigl(\frac\Lambda8\sum_v(l_v^2+l_v'^2)\Bigr)\qquad\text{and}\qquad\Var F\le\frac\Lambda4\sum_v(l_v^2+l_v'^2).
\]
\end{enumerate}
\end{theorem}

Part~(c) asserts that $F$ is sub-Gaussian, with $\Lambda$ times the variance parameter that we would get from Hoeffding's lemma for independent terms.

\begin{table}[htbp]
\centering\small
\begin{tabular}{@{}cllcrccl@{}}
\toprule
row & \multicolumn{1}{c}{$c$} & \multicolumn{1}{c}{$\Lambda$} && $R$ & $b_1$ & $b_2$ & \multicolumn{1}{c}{$\sigma$}\\
\midrule
1 & $0.129957$ & $2.47\cdot10^{7}$ && $8$ & $1.383026$ & $0.482948$ & $0.035$\\
2 & $0.12781$ & $4.89\cdot10^{8}$ && $9$ & $1.390667$ & $0.486955$ & $0.05$\\
3 & $0.12515$ & $3.32\cdot10^{11}$ && $12$ & $1.396951$ & $0.489934$ & $0.05$\\
4 & $0.12418$ & $5.59\cdot10^{13}$ && $14$ & $1.400464$ & $0.491816$ & $0.05$\\
5 & $0.12296$ & $1.04\cdot10^{18}$ && $16$ & $1.404468$ & $0.494036$ & $0.05$\\
\bottomrule
\end{tabular}
\caption{The constants of Theorem~\ref{unconditional-key-agreement-concrete:thm:monotone}, and the parameters of its proof.}\label{unconditional-key-agreement-concrete:tab:rules}
\end{table}

The proof spans Sections~\ref{unconditional-key-agreement-concrete:sec:field} to~\ref{unconditional-key-agreement-concrete:sec:monotone-rule}.

\subsection{The coloring}
Recall from Definition~\ref{unconditional-key-agreement-concrete:def:surplus} that $P_j$ consists of the first $\tau_j$ gates, and that we are looking for a lower bound on $h_j=(1-\delta_j)|I_j|-|X_j|-\varphi|L_j|$. Fix valid parameters with $\delta^*=\max_j\delta_j\le1/20$, integers $S^+>S>q'$, and a row $(c,\Lambda)$ of Table~\ref{unconditional-key-agreement-concrete:tab:rules}. These always satisfy $K\ge2$ and $c\le0.13$. We apply Lemma~\ref{unconditional-key-agreement-concrete:lem:reduce} to the adversary's circuit graph of size $S$, taking $s=S^+-S$. In the first case of that lemma, where the adversary's function depends on some of its inputs only through a shorter string, we replace the circuit by a much larger one. The new circuit computes this string first and is cut at that point.

\begin{lemma}\label{unconditional-key-agreement-concrete:lem:few-subfunctions}
Let $A(\omega,\msgs,\mathbf k)$ satisfy Lemma~\ref{unconditional-key-agreement-concrete:lem:reduce}\textup{(i)} with $s\le q/10$. If the right-hand side of~\eqref{unconditional-key-agreement-concrete:eq:surplus} is at most $q/2$ for $j<K$ and at most $(1-4\delta_K)s$ for $j=K$, then $A$ satisfies the conclusion of Theorem~\ref{unconditional-key-agreement-concrete:thm:chain}.
\end{lemma}

\begin{proof}
Theorem~\ref{unconditional-key-agreement-concrete:thm:chain} allows any number of gates, and its proof does not use conditions (ii) and (iii) of Definition~\ref{unconditional-key-agreement-concrete:def:wiring}. Compute $A$ by two universal circuits, that is, graphs on which every function of their inputs is computable. The first reads $J$ and outputs the index of the subfunction, which has $|J|-s$ bits. The second reads this index and the other inputs. Let these circuits be the intervals $K-1$ and $K$, and let $V_K$ consist of $J$ and the first circuit. Then all $L_j$ are empty, and $h_K\ge(1-\delta_K)|J|-(|J|-s)\ge(1-4\delta_K)s$. For $j<K$ the set $X_j$ is empty and $I_j$ contains all inputs outside $J$, so $h_j\ge q/2$.
\end{proof}

In the second case we use the random cut.
Roughly, it assigns to each color half of the inputs and half of the gates of each interval. About $2c(S-q')$ wires cross between the colors, half of them in each direction. The number of these wires that cross up to time $\tau_j$ goes down by $4c/3$ for each gate after time $\tau_j$. The largest random deviation from these values increases $h_j$ for the stages of one color and decreases it for the others. For this reason we fix several choices of the times and let the size of this deviation determine which one we select.

Fix reals $0=\vartheta_0<\vartheta_1<\dots<\vartheta_Q$, where $Q\ge1$, and $0<\alpha_j\le c/6$ and $\beta_j\ge0$ for $1\le j\le K$. There will be $Q$ choices of the times, the $k$-th for deviations between $\vartheta_{k-1}$ and $\vartheta_k$. The $\alpha_j$ and $\beta_j$ are included so that the tail bounds can be optimized. For $1\le k\le Q$ put
\begin{gather}
\gamma_j=\frac{4c}3-\frac{15\alpha_j}4,\qquad\varphi_j=\varphi+\frac{9\alpha_j}4,\qquad B_0=\frac{3S^++17q'+3}6,\notag\\
\Theta_0=\frac{\Lambda B_0}{\vartheta_Q}\min\Bigl(\frac14,\ 2\exp\Bigl(-1-\frac{\vartheta_Q^2}{2\Lambda B_0}\Bigr)\Bigr)+\frac{\delta^*}2\sqrt{6\Lambda q'}+Q\sum_{j=1}^K\frac\Lambda{\alpha_j}\exp(-1-\beta_j),\label{unconditional-key-agreement-concrete:eq:theta-monotone}\\
\Theta_{j,k}=\Theta_0+\frac{\Lambda\beta_j}{2\alpha_j}+\vartheta_k\ind{K-j\text{ is odd}}-\vartheta_{k-1}\ind{K-j\text{ is even}}+\log S.\notag
\end{gather}
For given times, let $u_j$ be the number of inputs that no gate in $P_j$ reads.

\begin{proposition}\label{unconditional-key-agreement-concrete:prop:colour-monotone}
Consider a circuit graph of size $S$ that satisfies Lemma~\ref{unconditional-key-agreement-concrete:lem:reduce}\textup{(ii)} with $s=S^+-S$, and $Q$ choices of the times. There are a coloring and an index $k$ such that, for the $k$-th choice and $1\le j\le K$,
\begin{multline*}
2h_j\ge(1-\delta_j)(q'+u_{j+1})-13\alpha_ju_{j+1}-2c(S^+-q'+u_K)\\
+\gamma_j(S^+-\tau_j-u_j+u_K)-\varphi_j(\tau_j-\tau_{j-1})-\Theta_{j,k}.
\end{multline*}
\end{proposition}

\begin{proof}
Form the graphs $\widehat G$ and $G$ of Section~\ref{unconditional-key-agreement-concrete:sec:kernel} from the reduced circuit graph. The bound decreases with $S^+$, so we may assume that there are exactly $S^+$ gates, and then $G$ has $N=2(S^+-q'+u_K+1)$ vertices. The appended gates belong to no interval.

Order the gates and fan-out vertices by time, with each gate after the fan-out vertices of the same time, and put the root last. The path of every edge of $G$ then enters its later endpoint. We \emph{assign} to a vertex $v$ of $G$ the vertex $v$ itself, and the inner vertices and inputs of its loop and of its edges to later vertices. Let $a_v$ be the number of these inputs, and let $o_v$ be the number of edges from $v$ to later vertices minus the number of those to earlier vertices. Every vertex other than the root has an edge to a later vertex, and if there are three, then each path that enters the vertex has an inner fan-out vertex. So at most five gates are assigned to $v$, and one of the following holds:
\begin{equation}\label{unconditional-key-agreement-concrete:eq:vertex-cases}
o_v=-1,\ a_v\le2;\qquad o_v=1,\ a_v\le4;\qquad o_v=3,\ 1\le a_v\le6 .
\end{equation}
A vertex with a loop is in the first case if it is the root, and otherwise in the second.

\step{1}{the colors} Take the random signs of Theorem~\ref{unconditional-key-agreement-concrete:thm:monotone}. Let $x_1,x_2,x_3$ be the signs of the half-edges at $v$, in the order of their other endpoints. If $v$ has at least two edges to later vertices, let $\mathrm{col}(v)$ be the sign of $2x_1+x_2+x_3+m_v$, and otherwise that of $x_1+x_2+x_3$. Give this color to everything that is assigned to $v$, and color the inputs that are not read arbitrarily.

A half-edge at $v$ \emph{disagrees} if its sign is not $\mathrm{col}(v)$. At most two half-edges at $v$ disagree, and at most one if $o_v=-1$. By Theorem~\ref{unconditional-key-agreement-concrete:thm:monotone}(b), the expected number of half-edges that disagree is
\begin{itemize}
\item at most $c$ among all three, since $\mathrm{col}(v)$ agrees with at least as many $x_i$ as $m_v$ does;
\item at most $2c/3$ among the first two, since this number is $\ind{x_1\ne x_2}$; and
\item at most $c/3$ for the first alone if the other two lead to later vertices, since it then disagrees only if $x_1\ne m_v$.
\end{itemize}
We will use $\mathrm{col}$ or $-\mathrm{col}$, so we bound $h_j$ for each $\varsigma\in\signs$ when $V_j$ is the set of nodes of color $\varsigma$. In Steps~2 to~4 the choice of the times and the index $j$ are fixed. The root and the vertices of time greater than $\tau_j$ are \emph{late}, and an edge of $G$ is late if it has a late endpoint.

\step{2}{the late edges} We claim that the number of late edges is
\begin{equation}\label{unconditional-key-agreement-concrete:eq:late-monotone}
n\ge2(S^+-\tau_j-u_j+u_K)-\log S .
\end{equation}
Each of the $2(S^+-\tau_j)$ edges of $\widehat G$ that enter late gates lies in the piece of a late edge. Such a piece contains two of them for each late inner gate, and this gate is the only successor of an input. The piece contains at most one more, unless its path enters late gates at both ends. In that case the input at its inner fan-out vertex is read by no gate in $P_j$, or its inner gate is a sink of $P_j$. There are $u_j-u_K$ inputs in $\widehat G$ that $P_j$ does not read and at most $1+\log S$ sinks, and the loop at the root is a further late edge. This proves~\eqref{unconditional-key-agreement-concrete:eq:late-monotone}.

\step{3}{the crossing wires} From each node in $X_j$ a path through fan-out vertices leads to a gate in $P_j$ of color $-\varsigma$, and these paths have no common edge. Colors change only where a piece enters its later endpoint. So at least $|X_j|$ edges of $G$ are not late and have an earlier endpoint $v$ of color $\varsigma$ and a later endpoint $v'$ of color $-\varsigma$. For every edge $vv'$,
\begin{equation}\label{unconditional-key-agreement-concrete:eq:crossing-edge}
2\ind{\mathrm{col}(v)=\varsigma,\ \mathrm{col}(v')=-\varsigma}\le(\text{the number of its halves that disagree})+\varsigma\,\frac{\mathrm{col}(v)-\mathrm{col}(v')}2 .
\end{equation}
We separate terms that do not depend on the times from a term that has small variance when few edges are late. Let $C$ be the number of all half-edges that disagree, and $C'_v$ the number of those at $v$ that belong to late edges. Define $o'_v$ like $o_v$, counting only late edges. Among the nodes assigned to $v$, let $a'_v$ be the number of inputs that $P_{j+1}$ does not read, and $b'_v$ the number of gates of the $j$-th interval. Put
\begin{gather*}
D=\sum_va_v\mathrm{col}(v),\qquad O=\sum_v\bigl((1-\delta^*/2)a_v-o_v/2\bigr)\mathrm{col}(v),\\
z_v=(1-\delta_j)a'_v+\varphi b'_v,\qquad Y=\sum_v\bigl(C'_v+\varsigma(o'_v/2-z_v)\mathrm{col}(v)\bigr).
\end{gather*}
We have $2|I_j|=q'+u_{j+1}+\varsigma\sum_v(a_v-a'_v)\mathrm{col}(v)$ and $2|L_j|=\tau_j-\tau_{j-1}+\varsigma\sum_vb'_v\mathrm{col}(v)$. So summing~\eqref{unconditional-key-agreement-concrete:eq:crossing-edge} over the edges that are not late gives
\begin{equation}\label{unconditional-key-agreement-concrete:eq:decomposition}
2h_j\ge(1-\delta_j)(q'+u_{j+1})-\varphi(\tau_j-\tau_{j-1})-C+\varsigma O-\delta^*|D|/2+Y .
\end{equation}
The edges that are not late have $3N-2n$ half-edges, which come first at each vertex in the order of Step~1. Since $\E\mathrm{col}(v)=0$, Step~1 gives
\begin{equation}\label{unconditional-key-agreement-concrete:eq:decomposition-mean}
\E(C-Y)\le cN-2cn/3 .
\end{equation}

\step{4}{the deviation of $Y$} By Theorem~\ref{unconditional-key-agreement-concrete:thm:monotone}(a), the distribution of $Y$ does not depend on $\varsigma$, so let $\varsigma=1$. We have $C'_v\le l_v$, where $l_v$ is given by the following table.
\begin{center}\small
\begin{tabular}{@{}lccccccc@{}}
\toprule
 & \multicolumn{4}{c}{$v$ is not late} & \multicolumn{3}{c}{$v$ is late}\\
\cmidrule(lr){2-5}\cmidrule(l){6-8}
$o'_v$ & $0$ & $1$ & $2$ & $3$ & $-1$ & $1$ & $3$\\
$l_v$ & $0$ & $1$ & $2$ & $2$ & $1$ & $2$ & $2$\\
$w_v=l_v^2+(l_v+|o'_v|)^2$ & $0$ & $5$ & $20$ & $29$ & $5$ & $13$ & $29$\\
late edges from $v$ to itself or to earlier vertices & $0$ & $0$ & $0$ & $0$ & $2$ & $1$ & $0$\\
\bottomrule
\end{tabular}
\end{center}
In each column $w_v-10o'_v$ is at most $15/2$ times the last entry. As $\sum_vo'_v=0$, it follows that $\sum_vw_v\le15n/2$. The function $F_v=(l_v-C'_v)\ind{\mathrm{col}(v)=1}$ and the sum $C'_v+F_v$ are non-decreasing in the four signs at $v$ and have values in $[0,l_v]$. So the term of $v$ in $Y$ is a difference of non-decreasing functions with values in intervals of lengths $l_v$ and $l_v+|o'_v-2z_v|$, in some order. We claim that
\[
l_v^2+(l_v+|o'_v-2z_v|)^2\le w_v+52a'_v+9b'_v .
\]
If $l_v\le o'_v$, then the left-hand side is at most $w_v+4z_v^2$, and the claim follows from $a'_v\le6$ and $b'_v\le5$. Otherwise it is at most $w_v+8z_v+4z_v^2$, and $v$ is late with $o_v\le1$ and $a'_v\le4$. The gates on a path that leaves $v$ are late, so $b'_v\le2$, which again gives the claim. By Theorem~\ref{unconditional-key-agreement-concrete:thm:monotone}(c), for $z>0$,
\[
\E\exp\bigl(z(\E Y-Y)\bigr)\le\exp(z^2\Lambda B/2),\qquad\text{where}\quad B=\tfrac{15}8n+13u_{j+1}+\tfrac94(\tau_j-\tau_{j-1}).
\]
Take $z=2\alpha_j/\Lambda$. Since $y_+\le\exp(zy-1)/z$ for all $y$, the variable
\[
Z=\Bigl(\E Y-Y-\alpha_jB-\frac{\Lambda\beta_j}{2\alpha_j}\Bigr)_+\qquad\text{has expectation at most}\quad\frac\Lambda{2\alpha_j}\exp(-1-\beta_j).
\]

\step{5}{choosing the coloring} In each case of~\eqref{unconditional-key-agreement-concrete:eq:vertex-cases} the square of the coefficient of $\mathrm{col}(v)$ in $O$ is at most $1/4+10a_v/3$, and $\sum_va_v=q'-u_K$. So Theorem~\ref{unconditional-key-agreement-concrete:thm:monotone}(c) gives $\E\exp(\pm zO)\le\exp(z^2\Lambda B_0/2)$, $\E O^2\le\Lambda B_0$ and $\E D^2\le6\Lambda q'$. We bound $(|O|-\vartheta_Q)_+$ by $O^2/(4\vartheta_Q)$, or as in Step~4 with $z=\vartheta_Q/(\Lambda B_0)$; its expectation is thus at most the first term of $\Theta_0$. Hence some outcome satisfies
\[
C+(|O|-\vartheta_Q)_++\delta^*|D|/2+\sum Z\le\E C+\Theta_0 ,
\]
where the sum is over all $j$, both signs $\varsigma$ and the $Q$ choices of the times. Let $k\le Q$ be the largest index with $\vartheta_{k-1}\le|O|$. Choose between $\mathrm{col}$ and $-\mathrm{col}$ so that $\varsigma O\ge0$ for $j=K$, and hence whenever $K-j$ is even. Then \eqref{unconditional-key-agreement-concrete:eq:decomposition} and~\eqref{unconditional-key-agreement-concrete:eq:decomposition-mean} give, for every $j$,
\[
2h_j\ge(1-\delta_j)(q'+u_{j+1})-13\alpha_ju_{j+1}-cN+\gamma_jn/2-\varphi_j(\tau_j-\tau_{j-1})-\Theta_{j,k}+\log S ,
\]
and it remains to apply~\eqref{unconditional-key-agreement-concrete:eq:late-monotone}, since $0<\gamma_j<1$ and $4c<\log S$.
\end{proof}

\subsection{Choosing the times}

Define the numbers
\begin{equation}\label{unconditional-key-agreement-concrete:eq:xi-monotone}
\Xi_{j,k}=q-2c(S^+-q)+\gamma_j(S^+-S)-\Theta_{j,k}-\log S-2 .
\end{equation}
Roughly speaking, they are positive for $S$ somewhat less than $(1+1/(2c))q$, and then Proposition~\ref{unconditional-key-agreement-concrete:prop:colour-monotone} allows about $\Xi_{K,k}/\varphi$ gates in the last interval. Each earlier interval can be longer than the next by a factor of about $1+2c$, and at this rate of growth $O(\log(q/\Xi_{K,k}))$ stages suffice. The theorem that follows takes $\varepsilon$ and $\varepsilon^{\mathrm{id}}$ from~\eqref{unconditional-key-agreement-concrete:eq:advantage} and~\eqref{unconditional-key-agreement-concrete:eq:eps-id}. In its statement, $E_j$ is a bound on the entropy that stage $j$ needs, and $y_j$ is roughly the number of gates after time $\tau_j$.

\begin{theorem}[security criterion]\label{unconditional-key-agreement-concrete:thm:criterion-monotone}
Let the parameters, $S$, $S^+$, $c$, $\Lambda$ and the $\vartheta_k$, $\alpha_j$ and $\beta_j$ be as above, so that $\delta_j\le1/20$, $S>q'$ and $0<\alpha_j\le c/6$, and let $E_1,\dots,E_K$ satisfy
\begin{equation}\label{unconditional-key-agreement-concrete:eq:entropy-monotone}
H_j+\ell_0+52+\Delta_j+s_{j+1}+\frac{\delta_jq}2\le E_j\le\frac q2,\qquad\frac{E_K-\delta_Kq/2}{1-4\delta_K}\le S^+-S\le\frac q{10}.
\end{equation}
Suppose that for $1\le k\le Q$ there are reals $0=y_{K+1}=y_K\le y_{K-1}\le\dots\le y_0$, depending on $k$, such that $y_0\ge S+0.26q'$ and
\begin{equation}\label{unconditional-key-agreement-concrete:eq:criterion-monotone}
\varphi_j(y_{j-1}-y_j)\le\Xi_{j,k}+\gamma_jy_j-2E_j,\qquad2E_j\le\Xi_{j,k}+\gamma_j\min(y_{j+1},S)\qquad(1\le j\le K).
\end{equation}
\begin{enumerate}[label=\textup{(\alph*)}]
\item For uniform $(\omega,\msgs)$, a circuit with fewer than $S$ gates that reads $(\omega,\msgs)$ distinguishes $\sigma_K$ from an independent uniform string with advantage at most $\varepsilon$, and computes any given bit of $\sigma_K$ with probability at most $1/2+\varepsilon$.
\item In the protocol, every circuit with fewer than $S$ gates satisfies (Unpredictability) and (Indistinguishability) with advantage $\varepsilon+2\varepsilon^{\mathrm{id}}$.
\end{enumerate}
\end{theorem}

\begin{proof}
We show that every function that is computable on a circuit graph of size $S$ satisfies the conclusion of Theorem~\ref{unconditional-key-agreement-concrete:thm:chain}. By Lemmas~\ref{unconditional-key-agreement-concrete:lem:reduce} and~\ref{unconditional-key-agreement-concrete:lem:few-subfunctions} we may assume that Proposition~\ref{unconditional-key-agreement-concrete:prop:colour-monotone} applies. For each $k$ define $n_j=S-\tau_j$ by downward induction: $n_{K+1}=n_K=0$ and
\[
n_{j-1}=\min\bigl(S,\ \max(n_j,\lceil y_{j-1}-0.26u_j\rceil)\bigr)\qquad(j=K,\dots,1).
\]
This is possible because $u_j$ is determined by $n_j$, and the condition on $y_0$ gives $n_0=S$. Take the coloring and the index $k$ of Proposition~\ref{unconditional-key-agreement-concrete:prop:colour-monotone}. Since $q'\ge q$, $u_K\le u_{j+1}$ and $\delta_j+13\alpha_j+2c-\gamma_j\le1/2$,
\begin{equation}\label{unconditional-key-agreement-concrete:eq:surplus-times}
2h_j+\delta_jq\ge\Xi_{j,k}+\log S+2+\gamma_j(n_j-u_j)+u_{j+1}/2-\varphi_j(n_{j-1}-n_j).
\end{equation}
We have $0<\gamma_j\le0.26\varphi_j\le0.2$, and we distinguish two cases.
\begin{itemize}
\item Suppose that $n_{j-1}>n_j$. Then $n_j<S$, so $n_j\ge y_j-0.26u_{j+1}$, and $n_{j-1}<y_{j-1}-0.26u_j+1$. The right-hand side of~\eqref{unconditional-key-agreement-concrete:eq:surplus-times} is therefore at least $\Xi_{j,k}+\gamma_jy_j-\varphi_j(y_{j-1}-y_j)\ge2E_j$.
\item Suppose that $n_{j-1}=n_j$. There are $2(n_j-n_{j+1})$ edges into the gates of $P_{j+1}\setminus P_j$, and each of these gates that is not a sink of $P_{j+1}$ is the tail of one of them. So $u_j-u_{j+1}\le n_j-n_{j+1}+\log S+1$, and the right-hand side of~\eqref{unconditional-key-agreement-concrete:eq:surplus-times} is at least
\[
\Xi_{j,k}+\gamma_jn_{j+1}+0.3u_{j+1}\ge\Xi_{j,k}+\gamma_j\min(y_{j+1},S)\ge2E_j .
\]
\end{itemize}
Thus~\eqref{unconditional-key-agreement-concrete:eq:surplus} holds, and the first claim of (a) follows from Lemma~\ref{unconditional-key-agreement-concrete:lem:normal}. For the second, let $A(\omega,\msgs)$ be a guess for the $i$-th bit of $\sigma_K$. The function $\ind{A(\omega,\msgs)=\mathbf{k}_i}$ is computable on every circuit graph on which $A$ is, and it equals $1$ with probability $1/2$ for uniform $\mathbf{k}$. Part~(b) follows from (a) and Lemma~\ref{unconditional-key-agreement-concrete:lem:uniform}.
\end{proof}



%% ---- parameters.tex ----
\section{Parameters}\label{unconditional-key-agreement-concrete:sec:params}
The last thing to do is choose parameters that meet the criterion of Theorem~\ref{unconditional-key-agreement-concrete:thm:criterion-monotone}. A \emph{parameter set} fixes all parameters except the number $\Gamma$ of groups. Within a parameter set, $q$ is proportional to the number of groups. Let $\size(\Gamma)$ be the size~\eqref{unconditional-key-agreement-concrete:eq:size} of the protocol and
\[
\operatorname{len}(\Gamma)=q+\ell_0+\sum_{j=1}^KN_j(\ell^{\mathrm{mask}}_j-c_0)
\]
the length of $(\omega,\msgs)$. The main terms of the size are
\begin{equation}\label{unconditional-key-agreement-concrete:eq:size-main}
q+\frac{2q}{b}\Bigl(3n_\wedge+n_{\mathrm f}+2\sum_{y\in\mathcal Y}|y|\,2^{-|y|}+2\sum_{j=1}^K2^{-e_j}\Bigr).
\end{equation}
Here $|y|$ is the length of the word $y$. These terms count the coins of the public string and, for each party and block, the gates that compute a code bit, route it through the switches and select it in the stages of its class. The sum of the other terms is non-negative, and as $n_{\mathrm f}\ge2$ for our base codes, we get $\size(\Gamma)\ge4q$. Even though a larger $r$ reduces~\eqref{unconditional-key-agreement-concrete:eq:size-main}, it is useful only for larger $q$, since raising $r$ increases the entropy~\eqref{unconditional-key-agreement-concrete:eq:H} that a stage needs.

We divide the sizes $n\ge2^{43}$ into \emph{ranges} $[n_-,n_+)$, and assign to each range a gap $\rho$ and a bound $S_0$ on the number of the adversary's gates per bit of the public string. Below $2^{256}$, the ranges are as listed in Table~\ref{unconditional-key-agreement-concrete:tab:params}. The others are $[2^l,2^{l+1})$ for the integers $l\ge256$ and all have $\rho=1.254$ and $S_0=5.064$.

\begin{proposition}\label{unconditional-key-agreement-concrete:prop:ranges}
For each range there are a parameter set, computable in time polynomial in $n_-$, and an integer $\Gamma_-\ge1$ with the following properties.
\begin{enumerate}[label=\textup{(\alph*)}]
\item $\size(\Gamma_-)\le n_-$ and $\operatorname{len}(\Gamma_-)\le n_-/4$.
\item If $\Gamma\ge\Gamma_-$, then $\rho\cdot\size(\Gamma+1)\le S_0q$ and $\operatorname{len}(\Gamma+1)\le1.0001\,q$, where $q$ is the length of a public string with $\Gamma$ groups.
\item If moreover $q\le n_+/4$, then the parameters are valid, and the hypotheses of Theorem~\ref{unconditional-key-agreement-concrete:thm:criterion-monotone} can be satisfied with $S=\lceil S_0q\rceil$ and $\varepsilon+2\varepsilon^{\mathrm{id}}\le2^{-40}$.
\end{enumerate}
\end{proposition}

Sections~\ref{unconditional-key-agreement-concrete:sec:finite-ranges} and~\ref{unconditional-key-agreement-concrete:sec:large-ranges} contain the proof of the proposition, written in the notation of Sections~\ref{unconditional-key-agreement-concrete:app:size} and~\ref{unconditional-key-agreement-concrete:sec:extraction}.

\begin{proof}[Proof of Theorem~\ref{unconditional-key-agreement-concrete:thm:ka}]
Let $\Pi_n$ be the protocol of Lemma~\ref{unconditional-key-agreement-concrete:lem:size} with the parameter set of the range that contains $n$ and the largest $\Gamma$ such that $\size(\Gamma)\le n$. It can be generated in time polynomial in $n$, and its keys agree by Lemma~\ref{unconditional-key-agreement-concrete:lem:correct}. We have $\Gamma\ge\Gamma_-$ and $4q\le n<n_+$, and $\rho n<\rho\cdot\size(\Gamma+1)\le S$. So by Theorem~\ref{unconditional-key-agreement-concrete:thm:criterion-monotone}, all circuits with fewer than $\rho n$ gates satisfy (Unpredictability) and (Indistinguishability), as Definition~\ref{def:gap} requires. Finally, $\rho$ does not decrease from one range to the next.
\end{proof}

\begin{definition}[the hard function]\label{unconditional-key-agreement-concrete:def:f}
For $N\ge2^{44}$ take the parameter set that Section~\ref{unconditional-key-agreement-concrete:sec:finite-ranges} or~\ref{unconditional-key-agreement-concrete:sec:large-ranges} gives for the range that contains $4N$, and the largest $\Gamma$ such that $\operatorname{len}(\Gamma)\le N$. On an input of length $N$, the function $f$ reads the first $\operatorname{len}(\Gamma)$ bits as $(\omega,\msgs)$ and outputs the first bit of $\sigma_K$. On inputs of length less than $2^{44}$ it is $0$.
\end{definition}

\begin{proof}[Proof of Theorem~\ref{unconditional-key-agreement-concrete:thm:lower}]
In Definition~\ref{unconditional-key-agreement-concrete:def:f} we have $\Gamma\ge\Gamma_-$ and $q\le N<n_+/4$. By Definition~\ref{unconditional-key-agreement-concrete:def:state} and Lemma~\ref{unconditional-key-agreement-concrete:lem:state}, $f$ is computable in polynomial time. For each pair $(N_0,C)$, all ranges from $4N_0$ on have $S_0\ge1.0001\,C$. So $CN<C\operatorname{len}(\Gamma+1)\le S$ for $N\ge N_0$. Fix the inputs on which $f$ does not depend so as to maximize the agreement of a given circuit with $f$, and apply conclusion~(a) of Theorem~\ref{unconditional-key-agreement-concrete:thm:criterion-monotone}.
\end{proof}

\begin{remark}[an upper bound]\label{unconditional-key-agreement-concrete:rem:upper}
Given $\sigma_{j-1}$, an adversary can remove the masks of stage $j$, compute the symbols of all rows of each bucket at the addressed position, select the addressed row, and then proceed like the parties. The number of gates for one stage is at most the total number of Bob's nodes in the protocol. Repeated for all stages, this procedure computes the key with at most $Kn\le64n$ gates, with fewer than $7.7n$ at $n=2^{43}$, and with fewer than $10.3n$ at $n=2^{50}$.
\end{remark}

\subsection{The ranges below \texorpdfstring{$2^{256}$}{2\^{}256}}\label{unconditional-key-agreement-concrete:sec:finite-ranges}

The main parameters are shown in Table~\ref{unconditional-key-agreement-concrete:tab:params}. All these parameter sets have $c_0=0$. The files in \texttt{code/protocol/data} list the other parameters, the formulas of the base codes, the polynomials that define the fields, and the numbers $\chi$ and $\nu$ in~\eqref{unconditional-key-agreement-concrete:eq:H}. As assumed in Section~\ref{unconditional-key-agreement-concrete:app:size}, the polynomials of degrees $m_j$ and $v_j$ are trinomials. For Theorem~\ref{unconditional-key-agreement-concrete:thm:criterion-monotone}, we read $\alpha_j$, $\beta_j$, the ratios $\vartheta_k/q$ and a number $S_1\le1/20$ from the data and take $S^+=S+\lceil S_1q\rceil$.

\begin{table}[htbp]
\centering\small
\begin{tabular}{@{}lrrrrrlrrrcrcl@{}}
\toprule
$n_-$ & $r$ & $n_{\mathrm f}$ & $n_\wedge$ & $\lambda$ & $g$ & $\mathcal Y$ & $K$ & $\theta$ & $\kappa$ & row & $Q$ & $S_0$ & $\rho$\\
\midrule
$2^{43}$ & $8$ & $20$ & $100$ & $29$ & $0$ & $3^{4}\,2^{2}$ & $20$ & $28$ & $10$ & $1$ & $8$ & $4.6479$ & $1.070$\\
$2^{44}$ & $8$ & $20$ & $100$ & $37$ & $0$ & $4^{2}\,3^{3}\,2^{2}$ & $22$ & $28$ & $11$ & $1$ & $9$ & $4.7050$ & $1.086$\\
$2^{45}$ & $9$ & $45$ & $222$ & $20$ & $0$ & $3^{2}\,2^{3}$ & $20$ & $28$ & $10$ & $1$ & $9$ & $4.7030$ & $1.100$\\
$2^{46}$ & $9$ & $45$ & $222$ & $26$ & $0$ & $4^{2}\,3^{3}\,2^{2}$ & $24$ & $28$ & $11$ & $1$ & $11$ & $4.7484$ & $1.112$\\
$2^{47}$ & $9$ & $45$ & $222$ & $33$ & $0$ & $4^{2}\,3^{3}\,2^{2}$ & $25$ & $28$ & $11$ & $2$ & $8$ & $4.8073$ & $1.127$\\
$2^{48}$ & $10$ & $72$ & $417$ & $18$ & $0$ & $4^{2}\,3^{3}\,2^{2}$ & $27$ & $26$ & $11$ & $2$ & $9$ & $4.8107$ & $1.141$\\
$2^{49}$ & $10$ & $72$ & $417$ & $28$ & $0$ & $4^{2}\,3^{3}\,2^{2}$ & $27$ & $28$ & $11$ & $2$ & $10$ & $4.8423$ & $1.150$\\
$2^{50}$ & $10$ & $72$ & $417$ & $40$ & $0$ & $4^{2}\,3^{3}\,2^{2}$ & $27$ & $30$ & $12$ & $2$ & $10$ & $4.8633$ & $1.156$\\
$2^{51}$ & $11$ & $108$ & $722$ & $23$ & $0$ & $4^{2}\,3^{3}\,2^{2}$ & $28$ & $28$ & $10$ & $2$ & $13$ & $4.8547$ & $1.163$\\
$2^{52}$ & $11$ & $108$ & $722$ & $32$ & $0$ & $5^{2}\,4^{3}\,3^{2}\,2^{2}$ & $32$ & $28$ & $12$ & $2$ & $14$ & $4.8774$ & $1.169$\\
$2^{54}$ & $12$ & $156$ & $1187$ & $24$ & $0$ & $5^{2}\,4^{3}\,3^{2}\,2^{2}$ & $33$ & $28$ & $12$ & $2$ & $14$ & $4.8844$ & $1.178$\\
$2^{58}$ & $13$ & $204$ & $1751$ & $30$ & $0$ & $5^{4}\,4^{2}\,3^{4}\,2^{1}$ & $44$ & $28$ & $12$ & $3$ & $1$ & $4.9457$ & $1.1984$\\
$2^{60}$ & $14$ & $296$ & $2810$ & $18$ & $1$ & $5^{4}\,4^{2}\,3^{4}\,2^{1}$ & $44$ & $26$ & $12$ & $3$ & $1$ & $4.9656$ & $1.2077$\\
$2^{64}$ & $16$ & $175$ & $2140$ & $21$ & $1$ & $5^{4}\,4^{2}\,3^{2}\,2^{2}$ & $40$ & $26$ & $12$ & $3$ & $1$ & $4.9778$ & $1.2172$\\
$2^{67}$ & $17$ & $209$ & $2762$ & $25$ & $1$ & $6^{2}\,5^{3}\,4^{4}\,3^{3}\,2^{1}$ & $52$ & $28$ & $13$ & $4$ & $1$ & $5.0005$ & $1.2249$\\
$2^{72}$ & $19$ & $233$ & $3327$ & $36$ & $1$ & $6^{2}\,5^{3}\,4^{2}\,3^{4}\,2^{1}$ & $48$ & $32$ & $14$ & $4$ & $1$ & $5.0180$ & $1.2315$\\
$2^{80}$ & $23$ & $429$ & $7818$ & $20$ & $1$ & $6^{2}\,5^{3}\,4^{2}\,3^{4}\,2^{1}$ & $48$ & $28$ & $14$ & $5$ & $1$ & $5.0407$ & $1.2424$\\
$2^{87}$ & $26$ & $631$ & $13371$ & $24$ & $1$ & $6^{2}\,5^{3}\,4^{2}\,3^{4}\,2^{1}$ & $48$ & $26$ & $15$ & $5$ & $1$ & $5.0607$ & $1.2500$\\
$2^{100}$ & $32$ & $1162$ & $31556$ & $36$ & $1$ & $6^{2}\,5^{3}\,4^{2}\,3^{4}\,2^{1}$ & $48$ & $22$ & $0$ & $5$ & $1$ & $5.0629$ & $1.2540$\\
$2^{160}$ & $32$ & $1162$ & $31556$ & $128$ & $0$ & $4^{12}\,3^{2}$ & $56$ & $4$ & $0$ & $5$ & $1$ & $5.0629$ & $1.2540$\\
\bottomrule
\end{tabular}
\caption{The ranges below $2^{256}$; each ends where the next begins. In the column $\mathcal Y$, the entry $e^k$ stands for $k$ words of length $e$. The column ``row'' gives the row of Table~\ref{unconditional-key-agreement-concrete:tab:rules} from which $c$ and $\Lambda$ are taken; the columns $r$ to $\kappa$ are as in Section~\ref{unconditional-key-agreement-concrete:sec:protocol}, and $Q$ as in Section~\ref{unconditional-key-agreement-concrete:sec:circuit-monotone}.}\label{unconditional-key-agreement-concrete:tab:params}
\end{table}

The programs in \texttt{code/protocol} verify that the polynomials are irreducible and that the base codes with $r\ge9$ satisfy the hypothesis of Lemma~\ref{unconditional-key-agreement-concrete:lem:injective}, so that $\Upsilon=0$. They proceed by Gaussian elimination for $r\le17$; for larger $r$, all leaves are labeled with coordinates and the $\Omega_w$ are different monomials. We appeal to Lemma~\ref{unconditional-key-agreement-concrete:lem:collisions} for $r=8$. The following steps reduce the other claims of Proposition~\ref{unconditional-key-agreement-concrete:prop:ranges} to inequalities at two values of $\Gamma$ for each range. The inequalities are verified in rational arithmetic, with square roots, logarithms and exponentials replaced by rational bounds.

\step{1}{the size} Replace each ceiling $\lceil x\rceil$ in~\eqref{unconditional-key-agreement-concrete:eq:size} that depends on $\Gamma$, including those in $N'_j$, $N''_j$ and $d_j$, by $x+1$. This produces positive rationals $A_0$ and $A_1$ with $\size(\Gamma)\le A_1\Gamma+A_0$ for all $\Gamma$. Take $\Gamma_-=\lfloor(n_--A_0)/A_1\rfloor$. The ratios of $A_1(\Gamma+1)+A_0$ and of $\operatorname{len}(\Gamma+1)$ to $q$ decrease with $\Gamma$, so it suffices to use this bound for the size and check (a) and (b) at $\Gamma_-$.

\step{2}{validity and advantage} Validity and the bound $2^{-40}$ are checked at the largest $\Gamma$ with $q\le n_+/4$. They follow for smaller values, because the conditions of Definition~\ref{unconditional-key-agreement-concrete:def:valid} remain true when $\Gamma$ is decreased, and $\varepsilon_j$, $\varepsilon^{\mathrm{ov}}_j$ and $\varepsilon^{\mathrm{id}}$ are non-decreasing in $\Gamma$.

\step{3}{the criterion} The numbers $\delta_j$ do not depend on $\Gamma$, and the ratios of $H_j$, $\ell_0$, $\Delta_j$ and $s_j$ to $q$ are non-increasing in $\Gamma$. Thus the values at $\Gamma_-$ determine numbers $\bar E_j$ such that $E_j=\bar E_jq$ can be used everywhere in the range. Similarly, using the bounds $S+S_1q\le S^+\le(S_0+S_1)q+2$ and $\log S\le\log n_++1$ in~\eqref{unconditional-key-agreement-concrete:eq:theta-monotone} and~\eqref{unconditional-key-agreement-concrete:eq:xi-monotone}, we find numbers $\bar\Xi_{j,k}$ such that $\Xi_{j,k}\ge\bar\Xi_{j,k}q$ everywhere in the range. For each $k$, start from $\bar y_{K+1}=\bar y_K=0$ and obtain $\bar y_{j-1}$ by rounding down $\bar y_j+(\bar\Xi_{j,k}+\gamma_j\bar y_j-2\bar E_j)/\varphi_j$. The programs check that
\begin{gather*}
\alpha_j\le c/6,\qquad\delta_j\le1/20,\qquad\bar E_j\le1/2,\qquad\bar E_K-\delta_K/2\le(1-4\delta_K)S_1,\\
\bar y_{j-1}\ge\bar y_j,\qquad2\bar E_j\le\bar\Xi_{j,k}+\gamma_j\min(\bar y_{j+1},S_0),
\end{gather*}
and that $S_0q>q'$ and $\bar y_0q\ge S_0q+1+0.26q'$ at $\Gamma_-$. Then the hypotheses of Theorem~\ref{unconditional-key-agreement-concrete:thm:criterion-monotone} hold with $y_j=\bar y_jq$ in the whole range.

\begin{remark}[the sizes $2^{43}$ and $2^{50}$]\label{unconditional-key-agreement-concrete:rem:example}
The protocol $\Pi_n$ for $n=2^{43}$ has $\Gamma=169\,629$ groups, $20$ stages, seeds of at most $2187$ bits, at most $107$ messages and a transcript of approximately $0.230n$ bits. Alice has about $2.672q$ nodes, including the $q$ coins of the public string, and Bob has about $1.672q$. Of the total, $4.301q$ is due to the main terms~\eqref{unconditional-key-agreement-concrete:eq:size-main}. The adversary needs $4.647q$ gates, around $2.8$ times the number of gates of either party. In the criterion, $S_1\approx0.004$, $\vartheta_Q\approx0.021q$, $\Theta_0\approx0.001q$ and $\Xi_{K,1}\approx0.049q$. The numbers $\bar E_j$ are between $0.022$ and $0.05$ if $e_j=3$, and between $0.006$ and $0.019$ if $e_j=2$. Though a stage with larger $e_j$ requires more entropy, it comes earlier, where the term $\gamma_jy_j$ in~\eqref{unconditional-key-agreement-concrete:eq:criterion-monotone} is larger.

For $n=2^{50}$, there are $489\,067$ groups, $27$ stages and at most $149$ messages. The number of nodes is approximately $2.604q$ for Alice and $1.603q$ for Bob. The adversary requires $4.863q$ gates, about $3.0$ times as many as either party.
\end{remark}

\subsection{The ranges from \texorpdfstring{$2^{256}$}{2\^{}256} on}\label{unconditional-key-agreement-concrete:sec:large-ranges}

For the range $[2^l,2^{l+1})$ take the last base code of Table~\ref{unconditional-key-agreement-concrete:tab:params}, which has $n_{\mathrm s}=0$, and
\begin{gather*}
r=32,\quad\lambda=128,\quad g=0,\quad c_0=\lfloor l/3\rfloor-32,\quad\mathcal Y=\bits^4,\\
\theta=2,\quad W=l,\quad\kappa=0,\quad d_0=1,\quad k_1=60 .
\end{gather*}
Each class has the labels $00,01,10,11$. Thus $a=\lfloor l/3\rfloor$, $L=8\,078\,464$, $K=64$ and $N_j=\Gamma$. In every stage, omitting the index $j$, let $\mu=1$, $f=7$ and $\eta=l+70$, let $C$ be the least power of $3$ above $2^l$, and let $w=m=v$ be the least number of the form $2\cdot3^h$ that is at least $16l$; so $m<48l$. The field $\F_{2^m}$ is given by $X^m+X^{m/2}+1$. This cyclotomic polynomial is irreducible because $2$ is a primitive root modulo every power of $3$. By~\eqref{unconditional-key-agreement-concrete:eq:seed-length}, $\ell^{\mathrm{mask}}_j=2a+10\le l$ and $\ell_j\le6m$. Let $\Gamma_-$ be the least $\Gamma$ with $q\ge2^l/5$, and let $\Gamma\ge\Gamma_-$.

\step{1}{the size} With $\operatorname{dec}(a-1)\le2^a$, the terms of~\eqref{unconditional-key-agreement-concrete:eq:size} that have a factor $2^a$ contribute, in addition to $q$, at most
\[
2U+4(4\lambda+4r+7)+3r+8(2\lambda+9)=24\,537\,284<3.0374L
\]
nodes for each row of the public string. Since $\operatorname{kar}(m)\le m^2$ and $\operatorname{mul}(m)\le4m^2$, the other terms contribute at most $2^{10}l^3$ nodes for each of the $2^{-a}q/L$ buckets and at most $2^{l/2+26}l^2$ further nodes. This is less than $2^{-60}q$, and so are $\ell_0$, the length of $\msgs$ and the length of one group. Hence $\size(\Gamma+1)\le4.0375q$, and (a) and (b) follow because $1.254\cdot4.0375<5.064$.

\step{2}{validity and advantage} Now let $q\le2^{l-1}$. The parameters are valid, since $d_jm\le\lambda\Gamma+m\le q\le2C/3$. We have $T_j\le6m+43$, and we take $\chi=\lambda+r$ and $\nu=2^{50}l$. For $k\le l$ and $x=(T_j+k)/\chi\le2l$ we have $\operatorname{tail}^-(\nu,x)\le\nu/(\nu-x)^2<2^{-57}$. Moreover $\varepsilon^{\mathrm{ov}}_j=0$, and $\varepsilon^{\mathrm{id}}$, $\varepsilon'_j$ and $84\cdot2^{T_j}\varepsilon''_j$ are below $2^{-60}$. So $\varepsilon_j<2^{-56}$ by~\eqref{unconditional-key-agreement-concrete:eq:eps}, and $\varepsilon+2\varepsilon^{\mathrm{id}}<2^{-41}$.

\step{3}{the criterion} In~\eqref{unconditional-key-agreement-concrete:eq:M} we have $k_0\le4$ and $R(k_0+k)\ge k_0$, so $M(k_0,\chi)\le(1+2^{-r})^{2^r}<4$. Further,
\[
\Upsilon=0,\qquad\nu\chi/p_j\le2^{a+100}l,\qquad\delta_j\le19\cdot2^{-a},\qquad\Delta_j\le2^{7-a}q,\qquad s_j\le2^{-a}q .
\]
As $2/L<3\cdot10^{-7}$, we can take $E_j=10^{-6}q$ and $S^+=S+\lceil2E_K\rceil$. Take row~5 of Table~\ref{unconditional-key-agreement-concrete:tab:rules}, which has $0.122\le c\le0.123$ and $\Lambda<2^{61}$, and put $Q=1$, $\vartheta_1=10^{-6}q$, $\alpha_j=10^{-3}$ and $\beta_j=0$. Then $\gamma_j>0.15$, $\varphi_j<0.7$ and $\Theta_{j,1}+\log S+2\le2\cdot10^{-6}q$. So
\[
\Xi_{j,1}\ge(1-0.246\cdot4.06401-2\cdot10^{-6})\,q>10^{-4}q .
\]
For $0\le j\le K$ put $y_j=10^{-4}(1.19^{K-j}-1)q$. Then $\varphi_j(y_{j-1}-y_j)<0.133(y_j+10^{-4}q)$ and $y_0>6q$, and~\eqref{unconditional-key-agreement-concrete:eq:criterion-monotone} holds. This completes the proof of Proposition~\ref{unconditional-key-agreement-concrete:prop:ranges}.\qed


\clearpage
\partheading{IV}{Two tools}

%% ---- subfunctions.tex ----
\section{Three gates hold at most two bits}\label{sec:smallest-subfunctions}
We come to the proof of Lemma~\ref{unconditional-key-agreement-concrete:lem:subfunctions}: a circuit with $D$ gates and $w$ outputs has at most $2^{2D/3+w}$ subfunctions. The trees of Section~\ref{sec:lookups} not only show that the constant $2/3$ cannot be improved but also suggest why it holds. A gate can take in a parameter by XOR or by AND. Two XORs in a row hold no more than one, and an AND with a parameter can erase everything before it. These limitations mean that a circuit can hold many bits only if it spends a third of its gates on joining wires together.

We argue by induction, using a potential function. We split the parameters into cases, simplify the circuit in each case, and check that the sum of the potentials of the simpler circuits is at most the old potential. The notation is meant for this section only. A \emph{literal} of a wire $u$ is $u$ or $u+1$.

\subsection{Parametrized circuits and a potential function}\label{unconditional-key-agreement-concrete:fb:sec-sub}

\begin{definition}[parametrized circuits]\label{unconditional-key-agreement-concrete:fb:sub-circuit}
A \emph{parametrized circuit} $\mathcal C$ consists of finitely many wires and a list of wires. A wire is a variable, a constant, a parameter wire or a gate. The gates are ordered, the gates read by a gate are earlier in the order, and every gate is of one of the following kinds, where $b,b_1,b_2,b_3\in\F_2$ are fixed.
\begin{itemize}
\item An \emph{X-gate} reads one wire $u$, has a parameter bit $a$ and computes $u+a$.
\item An \emph{A-gate} reads one wire $u$, has a parameter bit $a$ and computes $(u+b_1)(a+b_2)+b_3$. It \emph{passes} if $a\ne b_2$, and is then a literal of $u$; it \emph{blocks} if $a=b_2$, and is then the constant $b_3$.
\item A \emph{B-gate} has two \emph{arguments}, which read wires $u$ and $u'$, possibly equal. It computes $u+u'+b$ (XOR type) or $(u+b_1)(u'+b_2)+b_3$ (AND type).
\end{itemize}
X-gates and A-gates are \emph{unary}. A gate \emph{reads two constants} if it is a B-gate both of whose arguments read constants, possibly the same. The \emph{predecessors} of a gate are the gates that it reads and their predecessors. The \emph{parameters} are the bits of the unary gates and the values of the parameter wires. We write $\mathcal N(\mathcal C)$ for the number of values of the tuple of functions of the variables on the list as the parameters range independently over all values.

An \emph{occurrence} of a wire $u$ is a unary gate that reads $u$, an argument that reads $u$, or an entry of the list equal to $u$. A wire is \emph{simple} if it has exactly one occurrence. The circuit is \emph{reduced} if it has no parameter wire and every gate has an occurrence.
\end{definition}

The letters X, A and B stand for XOR, AND and binary. Define
\[\xi=2^{-2/3},\qquad s=0.955,\qquad t=s^2,\qquad\kappa=\xi/t,\]
so that $4\xi^3=1$, $0.6299<\xi<0.63$, $0.69<\kappa<0.691$ and $1/2<\xi<\kappa<t<s<1$. For integers $e\ge0$, let $v(e)=s$ if $e\le1$ and $v(e)=1$ if $e\ge2$, and let $v_0(0)=\xi$ and $v_0(e)=v(e)$ if $e\ge1$.

\begin{definition}[potential function]\label{unconditional-key-agreement-concrete:fb:sub-potential}
A \emph{top gate} is an X-gate that reads a variable. An A-gate is \emph{absorbing} if it is simple and is read by an X-gate. The \emph{weight} of an occurrence is $2$ for an argument, $1$ for an A-gate that is not absorbing, and $0$ for an absorbing A-gate, an X-gate and an entry of the list. Let $e(u)$ be the total weight of the occurrences of the wire $u$. For a parametrized circuit with $m$ gates, $l$ entries of the list and $c$ occurrences of constants, put
\[\Psi(\mathcal C)=\xi^{-m}\,2^l\,\kappa^c\prod_{y\text{ variable}}s^{e(y)}\prod_{p\text{ top gate}}v(e(p)).\]
\end{definition}

\begin{proposition}[bound by the potential function]\label{unconditional-key-agreement-concrete:fb:sub-bound}
Every reduced parametrized circuit satisfies $\mathcal N(\mathcal C)\le\Psi(\mathcal C)$.
\end{proposition}

We prove this proposition in Section~\ref{unconditional-key-agreement-concrete:fb:sub-sec-proof}.

\begin{proof}[Proof of Lemma~\ref{unconditional-key-agreement-concrete:lem:subfunctions}]
Let the list consist of the $l=w$ outputs, so that a subfunction is a value of the tuple of functions on the list. The parameters of the circuit are parameter wires. We replace each constant by a further parameter, which does not decrease the number of subfunctions. None of the following operations decreases the number of values of the tuple divided by $2$ to the power of the length of the list, and none increases the number of gates. First, wherever a gate reads a parameter wire, let it read a new parameter bit instead, and delete the parameter wires from the circuit and from the list; a deleted entry has at most two possible functions. Then, as long as possible, remove a gate $g$ in one of the following ways, where $f_g$ is the Boolean function of two bits at $g$.
\begin{itemize}
\item If $g$ is not on the list and no gate reads it, remove it.
\item If $f_g$ does not depend on the bits that come from variables or gates, then $g$ is constant in the variables for each value of the parameters. Treat it as a parameter wire, as in the first operation.
\item If $f_g$ depends only on one bit, which comes from a variable or a gate $u$, then $g$ is a literal of $u$. Replace $g$ by $u$ everywhere, changing the functions at the gates that read $g$ accordingly. Negating an entry of the list does not change the number of values.
\end{itemize}
At the end each $f_g$ depends on both bits, so it is of XOR type or of AND type, and at most one of the two bits is a parameter bit, which no other gate reads. A gate $u+a+1$ with a parameter bit $a$ may be replaced by $u+a$. This gives a reduced parametrized circuit with $m\le D$ gates and $l'\le l$ entries. By Proposition~\ref{unconditional-key-agreement-concrete:fb:sub-bound} and $\kappa,s,v\le1$, the original tuple takes at most $2^{l-l'}\xi^{-m}2^{l'}\le2^{2D/3+l}$ values.
\end{proof}

\subsection{Reductions of parametrized circuits}\label{unconditional-key-agreement-concrete:fb:sub-sec-reductions}

\begin{definition*}[reductions]
A \emph{reduction} of $\mathcal C$ is a finite family of parametrized circuits $\mathcal C_1,\dots,\mathcal C_n$, its \emph{cases}, with $\mathcal N(\mathcal C)\le\sum_i\mathcal N(\mathcal C_i)$. The \emph{factor} of a case is $\Psi(\mathcal C_i)/\Psi(\mathcal C)$, and the factor of the reduction is the sum of these numbers.
\end{definition*}

Replacing a case by a reduction of it multiplies the factor of the case by the factor of that reduction. The following operations are reductions.
\begin{itemize}
\item \emph{Distinguishing cases.} Divide the values of the parameters into sets, one for each case. A gate or parameter wire that equals the same constant for all values in a set may be removed and replaced by the constant in its occurrences. If a gate $g$ equals the same literal $u+b$ of an earlier wire, we may remove it and \emph{move} its occurrences to $u$. The summand $b$ changes the fixed bits of the A-gates and B-gates that read $g$, permutes the values of the bits of the X-gates that read $g$, and negates entries of the list, without changing the number of tuples. As a consequence, the replacement preserves the kinds and types of all other gates and the weights of the moved occurrences. Within a case we are free to make several of these replacements and also to apply the operations below, with their conditions required only for the values in the set. When this is done, the parameters that are left range over all values again. Extending their range does not decrease the number of tuples.
\item Removing a gate or a parameter wire that has no occurrence.
\item Deleting an entry of the list that is a variable or a constant. The factor is $1/2$ or $1/(2\kappa)$.
\item Replacing a gate that equals a fixed function of the variables by a \emph{new variable}. This operation does not decrease $\mathcal N$, because the old tuples arise from the new ones by substitution.
\item Replacing a gate by a \emph{new parameter wire} if it is constant in the variables for each value of the parameters, and \emph{separating} a parameter wire with two occurrences into two simple parameter wires. Again $\mathcal N$ does not decrease.
\end{itemize}
A removed gate contributes $\xi$ to the factor; for a top gate $p$ the contribution is $\xi/v(e(p))\le\xi/s$. Deleting, adding or moving occurrences changes $l$, $c$ and the numbers $e(u)$ directly. In the reductions below, a top gate remains a top gate until its removal. For that reason $\Psi$ is affected in only two other ways.
\begin{itemize}
\item (New top gates) A gate that becomes a top gate contributes a factor $v\le1$.
\item (Absorption) An A-gate can become absorbing, or cease to be so, when its occurrences change or the gate that reads it changes its kind. Either transition changes $e(u)$ by one for the wire $u$ that the A-gate reads. If the gate becomes absorbing, the factor is $1/s$ for a variable $u$ and at most $1$ otherwise, as $v$ is non-decreasing. A gate that ceases to be absorbing contributes a factor of at most $1$ unless $u$ is a top gate.
\end{itemize}

\begin{definition*}[pending occurrences]
When a gate is removed, we may delete the occurrences in it one at a time. Until it is deleted, such an occurrence is \emph{pending}. It has no influence on $\mathcal N$ and $m$, it keeps its weight, and in Definitions~\ref{unconditional-key-agreement-concrete:fb:sub-circuit} and~\ref{unconditional-key-agreement-concrete:fb:sub-potential} it counts as an occurrence in a gate of the kind of the removed gate. A circuit with a pending occurrence is not reduced.
\end{definition*}

\begin{lemma}[basic reductions]\label{unconditional-key-agreement-concrete:fb:sub-basic}
Let $\mathcal C$ be a parametrized circuit in which every gate has an occurrence.
\begin{enumerate}[label=\textup{(\alph*)}]
\item \textup{(Deletion)} Let $u$ be a variable or a gate with a pending occurrence, and suppose that no gate among $u$ and its predecessors reads two constants. Delete this occurrence, and then remove gates without an occurrence as long as there are any. The factor is at most $1/t$. It is at most $1$ if $u$ is a top gate.
\item \textup{(Substitution)} Let an argument of a B-gate $H$ read a variable or a gate $u$, and let $H$ equal the same literal of $u$ for all values of the parameters. Remove $H$, delete this occurrence of $u$, leave the other argument pending and move the occurrences of $H$ to $u$. The factor is at most $\kappa$. It is at most $\xi/s$ unless $u$ is a variable and $e(H)=0$.
\item \textup{(Parameter in an argument)} Let one argument of a B-gate $H$ read a simple parameter wire and the other a wire $u$. Remove the parameter wire and regard $H$ as a unary gate that reads $u$. Then $\mathcal N$ is unchanged, and the factor is at most $1/t$. It is $v(e(H))/t$ if $H$ is of XOR type and $u$ is a variable, and at most $1$ if $H$ is of AND type and $u$ is not a variable.
\item \textup{(Parameter wire)} Let no occurrence be pending, and let a parameter wire have $d\ge1$ occurrences. There is a reduction to circuits with one parameter wire fewer and with factor at most $1/t$. The factor is $2\kappa^d<1$ if $d\ge2$. If $d=1$, it is $1$ if the occurrence is an entry of the list, the factor in \textup{(c)} if it is an argument, and at most $\kappa$ if it is a unary gate.
\item \textup{(Reconnection)} Let no occurrence be pending, and let an X-gate or an absorbing A-gate $g$ read a top gate $p$, which reads the variable $y$. Let $g$ read $y$ instead, and remove $p$ if it was simple. Then $\mathcal N$ is unchanged, and the factor is at most $1$, and at most $\xi/s$ if $p$ is removed.
\item \textup{(Removal of a top gate)} Let no occurrence be pending, and let $p$ be a top gate that is on the list or has $e(p)=0$. There is a reduction with factor at most $\xi/s$ that removes $p$.
\item \textup{(Constant gate)} Let no gate read two constants, let a B-gate $H$ read a constant and a variable or a gate $u$, and let the value of $H$ not depend on the value of $u$. Replace $H$ by a constant, and then remove gates without an occurrence as long as there are any. The factor is at most $\kappa$.
\end{enumerate}
In all cases of these reductions every gate has an occurrence, and the numbers of gates, entries, parameter wires and, except in \textup{(b)}, pending occurrences have not increased.
\end{lemma}

\begin{proof}
(a) We use induction on the number of gates. For a variable the factor is at most $s^{-2}=1/t$. Let $u$ be a gate with a further occurrence. If $u$ is a top gate, then $e(u)$ does not increase and the factor is at most $1$. If $u$ is an A-gate, it is not absorbing and may become so, with factor at most $1/s$. Otherwise the factor is $1$. Now let $u$ be a simple gate. Delete the occurrence and remove $u$ at the same time, and leave the occurrences in $u$ pending. If $u$ is a top gate, this has factor at most $\xi/s$, and the pending occurrence of the variable has weight $0$. Otherwise it has factor $\xi$, and we delete the one or two pending occurrences in turn. Each deletion has factor $1/\kappa$ for a constant, $1$ for a parameter wire and at most $1/t$ otherwise, by induction, and at most one of the wires is a constant. As $1<1/t<1/\kappa$, the total factor is at most $\xi/(t\kappa)=1$.

\medskip\noindent(b) Removing $H$ contributes $\xi$. For a variable $u$ the number $e(u)$ changes by $e(H)-2$, so the further factor is at most $s^{e(H)}/t$, which is at most $1/s$ if $e(H)\ge1$. An A-gate $u$ is not absorbing, as an argument reads it, and may become so, with factor at most $1/s$. A top gate $u$ has $v(e(u))=1$ before the operation. For other gates nothing changes.

\medskip\noindent(c) Let $a$ be the value of the parameter wire. A gate $u+a+b$ of XOR type becomes an X-gate with the bit $a+b$, and a gate of AND type becomes an A-gate with the bit $a$. The weight of the occurrence of $u$ decreases from $2$ to $0$ or $1$. For a variable $u$ this contributes at most $1/t$; it contributes exactly $1/t$ if $H$ becomes an X-gate, which is then a top gate. For a top gate $u$ the factor is at most $1$. An A-gate $u$ is not absorbing, and it can become so, with factor at most $1/s$, only if $H$ becomes an X-gate. For other wires nothing changes.

\medskip\noindent(d) If $d\ge2$, distinguish cases according to the value of the wire; each case has factor $\kappa^d$, and $2\kappa^2<0.96$. For an entry of the list do the same and delete the entry; each case has factor $\kappa/(2\kappa)=1/2$. A unary gate that reads the parameter wire is not a top gate and is constant in the variables. Replace it by a new parameter wire and remove the old one, with factor $\xi$, and use induction on the number of gates; the total factor is at most $\xi/t=\kappa$.

\medskip\noindent(e) Let $a_p,a_g$ be the bits of the gates. If $g$ is an X-gate, it equals $y+a_p+a_g$, and replacing $a_g$ by $a_g+a_p$ is a permutation of the values of the parameters. If $g$ is absorbing, it is read only by an X-gate $g'$. For each value of $a_p$, as the bits of $g$ and $g'$ vary, $g'$ ranges over $y$, $y+1$, $0$, $1$, before and after the change. So $\mathcal N$ is unchanged. The occurrence in $g$ has weight $0$, so $e(y)$ and $e(p)$ do not change. If $p$ is simple, then $e(p)=0$ and removing it contributes $\xi/s$.

\medskip\noindent(f) If $p$ is on the list, distinguish cases according to its bit, move its occurrences to the variable and delete an entry. Each of the two cases has factor at most $(\xi/s)/2$. Otherwise only X-gates and absorbing A-gates read $p$; apply (e) to each of them.

\medskip\noindent(g) Removing $H$ contributes $\xi$, its occurrences contribute at most $\kappa$, and the deleted occurrence of a constant contributes $1/\kappa$. The gates among $u$ and its predecessors do not read $H$, so (a) applies to the occurrence of $u$. The factor is at most $\xi\cdot\kappa\cdot(1/\kappa)\cdot(1/t)=\kappa$.
\end{proof}

In what follows, the letters (a) to (g) refer to Lemma~\ref{unconditional-key-agreement-concrete:fb:sub-basic}.

\begin{lemma}[a single parameter wire]\label{unconditional-key-agreement-concrete:fb:sub-single}
Let $\mathcal C$ be a parametrized circuit with exactly one parameter wire $a$, without occurrences of constants and without pending occurrences, in which every gate has an occurrence and no B-gate reads $a$ in both arguments. Suppose that $a$ has at least two occurrences or is read by a unary gate. Then $\mathcal C$ has a reduction with factor at most $2\kappa\xi/s$ whose cases are reduced and have at most as many gates and entries as $\mathcal C$.
\end{lemma}

\begin{proof}
We have $2\kappa\xi/s>0.911$. Let $a$ have $d$ occurrences. If $d=1$, (d) gives $\kappa$, and if $d\ge3$, it gives at most $2\kappa^3<0.66$. Let $d=2$.
\begin{itemize}
\item One occurrence is an entry of the list. Distinguish cases according to the value of $a$ and delete the entry. The sum is $2\kappa^2/(2\kappa)=\kappa$.
\item One occurrence is a unary gate $g$ and the other is an argument. Separate $a$, apply (c) to the argument and then (d) to the wire read by $g$. The factor is at most $\kappa/t<0.76$.
\item Both occurrences are unary gates. Separate $a$ and apply (d) to the two new wires in turn. The factor is at most $\kappa^2$.
\item Both occurrences are arguments, and one of their two gates is of AND type. Distinguish cases according to the value of $a$; each case has factor $\kappa^2$, and no gate reads two constants. In one case the gate of AND type is constant, and (g) gives the further factor $\kappa$. The sum is at most $\kappa^2+\kappa^3<0.81$.
\item Both occurrences are arguments of gates of XOR type. Let $H$ be one of these gates and $u$ the variable or gate read by its other argument. Unless $u$ is a variable and $e(H)=0$, distinguish cases according to the value of $a$, apply (b) to $H$ and delete the pending occurrence of a constant; the sum is at most $2\kappa^2(\xi/s)/\kappa=2\kappa\xi/s$. In the remaining case separate $a$. Apply (c) to $H$, with factor $s/t$, then (f) to the top gate $H$, and then (c) to the other gate. The factor is at most $(s/t)(\xi/s)(1/t)=\xi/t^2<0.76$.\qedhere
\end{itemize}
\end{proof}

\subsection{Normal form and chains of unary gates}\label{unconditional-key-agreement-concrete:fb:sub-sec-proof}

We now prove Proposition~\ref{unconditional-key-agreement-concrete:fb:sub-bound}.

\begin{definition*}[proper reductions, normal form]
Let $\mu(\mathcal C)$ be the number of occurrences of gates in gates plus the number of pairs of a B-gate and an X-gate among its predecessors. A reduction is \emph{proper} if its factor is at most $1$ and each of its cases is reduced and has smaller $m+l$, or the same $m+l$ and smaller $\mu$. A reduced circuit is in \emph{normal form} if it has the following properties.
\begin{itemize}
\item \textup{(No constants)} No constant has an occurrence.
\item \textup{(Different arguments)} The two arguments of a B-gate read different wires.
\item \textup{(Entries)} No entry of the list is a variable or a top gate.
\item \textup{(Top gates)} No X-gate and no absorbing A-gate reads a top gate.
\item \textup{(Simple X-gates)} No B-gate of XOR type reads a simple X-gate.
\end{itemize}
\end{definition*}

By (Entries) and (Top gates), every occurrence of a top gate in a circuit in normal form has positive weight. All reductions below remove a gate or an entry in each case, except where $\mu$ is mentioned.

\begin{lemma}[normal form]\label{unconditional-key-agreement-concrete:fb:sub-normal}
A reduced parametrized circuit that is not in normal form has a proper reduction.
\end{lemma}

\begin{proof}
We apply the first of the following items whose condition holds.
\begin{itemize}
\item A gate reads two constants. Replace it by a constant. It has at least one occurrence, so the factor is at most $\xi\kappa/\kappa^2=t$.
\item An entry of the list is a constant. Delete it, with factor $1/(2\kappa)<1$.
\item A unary gate reads a constant. Replace it by a new parameter wire and apply (d). The factor is at most $(\xi/\kappa)/t=1$.
\item A B-gate reads a constant and a variable or a gate $u$. If it is a literal of $u$, apply (b) and delete the pending occurrence, with factor at most $\kappa/\kappa=1$. Otherwise apply (g).
\item Both arguments of a B-gate read the same wire. If the gate is constant, replace it by a constant and apply (a) twice. Otherwise it is a literal of this wire; apply (b) and then (a). The factor is at most $\xi/t^2<0.76$.
\item An entry of the list is a variable or a top gate. Delete it, with factor $1/2$, or apply (f), with factor at most $\xi/s<0.66$.
\item An X-gate or an absorbing A-gate reads a top gate. Apply (e). The number of occurrences of gates in gates decreases and no gate has a new predecessor, so $\mu$ decreases.
\item A simple X-gate $g=u+a$ is read by a B-gate $H=g+u'+b$. Remove both gates, insert the gates $H'=u+u'+b$ and $g'=H'+a$ at the place of $H$ in the order, and move the occurrences of $H$ to $g'$, which has the same function. So $\mathcal N$ and $m$ are unchanged. The weight of the occurrence of $u$ increases from $0$ to $2$. If $u$ is a variable, this contributes $t$, and $v(e(g))=v(2)=1$. The wire $u$ is not a top gate. If it is an absorbing A-gate, it ceases to be so, and it does not read a top gate. So the factor is at most $1$. The number of occurrences of gates in gates is unchanged. The pairs counted in $\mu$ correspond to the old pairs other than the pair of $H$ and $g$, so $\mu$ decreases.\qedhere
\end{itemize}
\end{proof}

\begin{definition*}[chains of unary gates]
Let $\mathcal C$ be in normal form and $l\ge1$. Consider the two arguments of the first B-gate $G$, or the first entry of the list if there is no B-gate. Start from the wire in such an argument or entry, and pass from a gate to the wire it reads. All gates obtained are unary, and the process ends at a variable. These gates, listed from the variable onwards, form the \emph{chain} of the argument or entry. We denote a chain by the sequence of the kinds of its gates. The chain of an argument is \emph{short} if it is one of
\[\varnothing,\qquad\mathsf X,\qquad\mathsf A,\qquad\mathsf{XA},\qquad\mathsf{AX}\]
and all its gates other than a top gate are simple.
\end{definition*}

\begin{lemma}[chains that are not short]\label{unconditional-key-agreement-concrete:fb:sub-chains}
Let $\mathcal C$ be in normal form and $l\ge1$. If $\mathcal C$ has no B-gate, or the chain of an argument of the first B-gate is not short, then $\mathcal C$ has a proper reduction.
\end{lemma}

\begin{proof}
Consider the chain of the entry, or a chain that is not short. If its first gate is an X-gate, this is a top gate, and the second gate is not an X-gate. A chain without A-gates is therefore $\varnothing$ or $\mathsf X$; it is short in the case of an argument and excluded by (Entries) in the case of the entry. So the chain has a first A-gate $A$. It reads a wire $p$ that is a variable or a top gate, and $p$ is a variable if $A$ is absorbing. If $A$ is simple and is read by a B-gate, or by a simple X-gate that is read by a B-gate, then this B-gate is $G$ and the chain is short. So one of the following items applies.
\begin{itemize}
\item $A$ has at least two occurrences. Then the occurrence of $p$ in $A$ has weight $1$. Distinguish cases according to the bit of $A$: its occurrences are moved to $p$, or they become occurrences of a constant and contribute at most $\kappa^2$. If $p$ is a variable, the factor is at most $(\xi/s)(1+\kappa^2)<0.975$. If $p$ is a top gate with $e(p)\ge2$, then $v(e(p))=1$, the gate $p$ has a further occurrence, and the factor is at most $\xi(1+\kappa^2)<0.94$. If $e(p)=1$, then $p$ is simple and is removed when $A$ blocks, so the factor is at most $(\xi+\xi^2\kappa^2)/s<0.86$.
\item $A$ is simple and is read by an A-gate $A'$. Distinguish cases according to the bit of $A'$. If $A'$ passes, its occurrences are moved to $A$, which may become absorbing; the factor is at most $\xi/s$. If $A'$ blocks, both gates are removed, the occurrences of $A'$ contribute at most $\kappa$, and the deletion of the occurrence of $p$, of weight $1$, contributes at most $1/s$, by (a) if $p$ is a top gate. The sum is at most $(\xi+\xi^2\kappa)/s<0.947$.
\item $A$ is simple and on the list. Distinguish cases according to its bit. If $p$ is a variable, delete the entry in both cases; the sum is $2(\xi/s)/2<0.66$. Let $p$ be a top gate. If $A$ passes, then $p$ is on the list, $e(p)$ has decreased, and (f) gives a factor of at most $\xi\cdot\xi/s$. If $A$ blocks, delete the entry and apply (a), with factor at most $\xi/2$. The sum is at most $\xi^2/s+\xi/2<0.74$.
\item $A$ is absorbing, and the X-gate $X'$ that reads it is simple and on the list. For each of the four values of the two bits the entry is a literal of $p$ or a constant and is deleted. The occurrence of $p$ has weight $0$, so the sum is $4\xi^2/2<0.8$.
\item $A$ is absorbing, and the X-gate $X'$ that reads it has at least two occurrences or is read by a unary gate. Distinguish cases according to the bit of $A$. If $A$ passes, $X'$ becomes a top gate and the factor is at most $\xi$. If $A$ blocks, replace $X'$ by a new parameter wire, remove $A$, and apply Lemma~\ref{unconditional-key-agreement-concrete:fb:sub-single}; its hypotheses hold by (No constants) and (Different arguments) and because $p$ is a variable. The sum is at most $\xi+\xi^2\cdot2\kappa\xi/s<0.992$.\qedhere
\end{itemize}
\end{proof}

\begin{lemma}[short chains]\label{unconditional-key-agreement-concrete:fb:sub-short}
Let $\mathcal C$ be in normal form, and let the chains of both arguments of the first B-gate $G$ be short. Then $\mathcal C$ has a proper reduction.
\end{lemma}

\begin{proof}
The X-gate in $\mathsf X$ and $\mathsf{XA}$ is a top gate. The A-gate of a chain is absorbing exactly in $\mathsf{AX}$, and if this chain occurs, $G$ is of AND type by (Simple X-gates). A simple gate that is not a top gate lies in at most one chain, since the later gates of its chain are simple as well and the arguments read different wires.

\emph{Step 1: chains with a common gate.} Let both chains start with the same top gate $p$. By (Different arguments) they contain $j\in\{1,2\}$ A-gates in total, and $e(p)\ge2$, so $v(e(p))=1$. For each of the $2^j$ values of the bits of these A-gates, $G$ is a constant or a literal of $p$. Remove $G$ and the A-gates, and remove $p$ if no occurrence is left. Each case has factor at most $\xi^{j+1}$, and $2\xi^2<4\xi^3=1$.

\emph{Step 2: the numbers attached to disjoint chains.} From now on the two chains are disjoint; they may start from the same variable. Put $e=e(G)$. For the argument $i=1,2$ we define the following numbers.
\begin{itemize}
\item If the chain starts with a top gate $p_i$, let $r_i$ be the total weight of the occurrences of $p_i$ other than the one in the next gate of the chain or in $G$. These occurrences lie in gates other than $G$ and the gates of the chains, and $r_i=0$ only if $p_i$ is simple.
\item A constant in argument $i$ makes $G$ either constant or a literal of the other argument; we call it \emph{controlling} or \emph{non-controlling}, respectively. The argument is a constant exactly when the A-gate of its chain blocks. Let $\lambda_i$ and $\tau_i$ be the numbers of non-controlling and of controlling elements of $\F_2$ that arise in this way. Then $(\lambda_i,\tau_i)$ is $(0,0)$ for $\varnothing$ and $\mathsf X$, it is $(1,0)$ or $(0,1)$ for $\mathsf A$ and $\mathsf{XA}$, and it is $(1,1)$ for $\mathsf{AX}$, where both constants arise and $G$ is of AND type.
\item The numbers $\alpha_i,\beta_i,\gamma_i,\delta_i$ are given by the following array, with $r=r_i$.
\[\begin{array}{c|ccccc}
&\varnothing&\mathsf X&\mathsf A&\mathsf{XA}&\mathsf{AX}\\\hline
\alpha&1&2\xi s^r&\xi&2\xi^2s^r&2\xi^2\\
\beta&s^e&v_0(r+e)&\xi s^e&\xi v_0(r+e)&\xi v_0(e)\\
\gamma&1&v_0(r)&\xi&\xi v_0(r)&\xi^2\\
\delta&t&1&s&v(r+1)&1
\end{array}\]
\end{itemize}
Here $\delta_i$ is the product of the factors of $\Psi(\mathcal C)$ that come from the occurrence of the variable at the start of the chain and from $v(e(p_i))$; for $\mathsf X$ it is $v(r+2)=1$. The number $\gamma_i/\delta_i$ is the factor for deleting argument $i$ and removing the gates of its chain that are left without an occurrence: each removed gate contributes $\xi$, and $p_i$ is removed if $r_i=0$ and has $e(p_i)=r_i$ otherwise.

\emph{Step 3: the cases.} We divide the values of the parameters into the following cases, in all of which $G$ is removed.
\begin{itemize}
\item (New variable) No argument is a constant. Distinguish cases according to the bits of the X-gates of the chains. All gates of the chains are literals of variables and are removed, and the other occurrences of $p_i$ are moved to a variable, which contributes $s^{r_i}$. The gate $G$ is a fixed function of the variables and is replaced by a new variable, which contributes at most $s^e$. The sum of the factors is at most $\xi s^e\alpha_1\alpha_2/(\delta_1\delta_2)$.
\item (Literal) Argument $2$ is a non-controlling constant, and argument $1$ is not a constant. There are $\lambda_2$ such cases. Remove the A-gate in the chain of argument $1$, if there is one. Then $G$ is a literal of a variable (chains $\varnothing$ and $\mathsf A$), of the top gate $p_1$ (chains $\mathsf X$ and $\mathsf{XA}$), or of the X-gate of $\mathsf{AX}$, which has become a top gate. Move the occurrences of $G$ to this wire. They contribute at most $s^e$ for a variable, and the occurrences of the top gate have total weight $r_1+e$ or $e$, respectively. If this weight is $0$, apply (f), which replaces $v(0)=s$ by at most $s\cdot\xi/s=v_0(0)$. The factor is at most $\xi\beta_1\gamma_2/(\delta_1\delta_2)$. The same holds with the two arguments interchanged.
\item (Constant) An argument is a controlling constant, or both are non-controlling constants. Each of the two conditions determines the value of $G$, so there are $\max(\tau_1,\tau_2)+\lambda_1\lambda_2$ cases. If $G$ has $d$ occurrences, each case has factor $\xi\kappa^d\gamma_1\gamma_2/(\delta_1\delta_2)$.
\end{itemize}
Put
\[\Sigma_1=\xi\bigl(s^e\alpha_1\alpha_2+\lambda_2\beta_1\gamma_2+\lambda_1\beta_2\gamma_1\bigr),\qquad\Sigma_0=\xi\bigl(\max(\tau_1,\tau_2)+\lambda_1\lambda_2\bigr)\gamma_1\gamma_2.\]
The factor of the reduction is at most $(\Sigma_1+\kappa\Sigma_0)/(\delta_1\delta_2)$. We use this bound if $e\ge1$.

\emph{Step 4: further reductions for $e=0$.} Now $G$ occurs only in X-gates, in absorbing A-gates and on the list. Call $G$ \emph{special} if it is simple and is read by a simple X-gate $X''$, which is read by a B-gate $H$ whose other argument reads a variable.
\begin{itemize}
\item Let $G$ not be special. We reduce the cases (Constant) further, so that $\kappa^d$ is replaced by a number that is at most $\xi$. If $d\ge2$, then $\kappa^d\le\kappa^2<\xi$. Let $d=1$. Deleting an entry of the list gives $\kappa/(2\kappa)=1/2<\xi$. Otherwise replace the unary gate $g$ that reads $G$ by a new parameter wire and apply (d); this gives $\kappa\cdot(\xi/\kappa)$ times the factor in (d). That factor is at most $1$ unless $g$ is simple and is read by a B-gate $H$. Then $g$ is not absorbing, so it is an X-gate, and $H$ is of AND type by (Simple X-gates). The other argument of $H$ reads a gate, as $G$ is not special. This gate is not $G$, which is simple, and it keeps its occurrence in $H$, so it is not removed in the cases (Constant). Hence the factor is at most $1$ by (c). The factor of the reduction is at most $(\Sigma_1+\xi\Sigma_0)/(\delta_1\delta_2)$.
\item Let $G$ be special. We reduce the cases (New variable) and (Literal) further. In each of them $X''$ reads a variable or a top gate $p_i$ with $r_i\ge1$, because (f), where it is applied, consists of one application of (e) to $X''$. After one more application of (e), if needed, $X''$ is a top gate with $v(e(X''))=v(2)=1$. Distinguish cases according to its bit, replace $H$ by a new variable and remove $X''$. The deleted occurrences of variables have weights $0$ and $2$, so this has factor at most $2\xi^2/t$. The factor of the reduction is at most $\bigl((2\xi^2/t)\Sigma_1+\kappa\Sigma_0\bigr)/(\delta_1\delta_2)$.
\end{itemize}

\emph{Step 5: the inequalities.} It remains to verify that
\begin{equation}\label{unconditional-key-agreement-concrete:fb:sub-final}
\frac{\Sigma_1+\kappa\Sigma_0}{\delta_1\delta_2}\le1\quad(e\ge1),\qquad\frac{\Sigma_1+\xi\Sigma_0}{\delta_1\delta_2}\le1\quad(e=0),\qquad\frac{(2\xi^2/t)\Sigma_1+\kappa\Sigma_0}{\delta_1\delta_2}\le1\quad(e=0).
\end{equation}
Replacing a value above $2$ of $r_1$, $r_2$ or $e$ by $2$ does not decrease $s^e,\alpha,\beta,\gamma$ and does not change $\delta$. So it suffices to take $r_1,r_2,e\in\{0,1,2\}$. This leaves $1+3+2+6+1=13$ possibilities for the chain and the numbers $r_i,\lambda_i,\tau_i$ of each argument, and four inequalities for each pair of them: the first one for $e=1,2$, and the other two. Table~\ref{unconditional-key-agreement-concrete:fb:tab-final} gives the largest left-hand side for each pair. The value $1$ occurs only for the chains $\mathsf X,\mathsf X$ with $r_1=r_2=e=0$, where it is $4\xi^3$. The program in \texttt{code/subfunctions} verifies these $4\cdot13^2$ inequalities in rational arithmetic, using only $\xi^3=1/4$ and $\xi<0.63$.
\end{proof}

\begin{proof}[Proof of Proposition~\ref{unconditional-key-agreement-concrete:fb:sub-bound}]
We use induction on $m+l$ and, for fixed $m+l$, on $\mu$. If $l=0$, there is no gate, as the last gate can occur only on the list, and $\mathcal N=1=\Psi$. If $l\ge1$, Lemmas~\ref{unconditional-key-agreement-concrete:fb:sub-normal}, \ref{unconditional-key-agreement-concrete:fb:sub-chains} and~\ref{unconditional-key-agreement-concrete:fb:sub-short} give a proper reduction, and $\mathcal N(\mathcal C)\le\sum_i\mathcal N(\mathcal C_i)\le\sum_i\Psi(\mathcal C_i)\le\Psi(\mathcal C)$.
\end{proof}

\begin{table}[htbp]
\centering\footnotesize
\setlength{\tabcolsep}{4pt}
\begin{tabular}{@{}l*{13}{r}@{}}
\toprule
 & $\varnothing$ & $\mathsf X_0$ & $\mathsf X_1$ & $\mathsf X_2$ & $\mathsf A^\lambda$ & $\mathsf A^\tau$ & $\mathsf{XA}^\lambda_0$ & $\mathsf{XA}^\lambda_1$ & $\mathsf{XA}^\lambda_2$ & $\mathsf{XA}^\tau_0$ & $\mathsf{XA}^\tau_1$ & $\mathsf{XA}^\tau_2$ & $\mathsf{AX}$\\
\midrule
$\varnothing$ & 758 & 871 & 832 & 794 & 912 & 750 & 862 & 940 & 936 & 755 & 788 & 779 & 996\\
$\mathsf X_0$ & & 1000 & 955 & 913 & 897 & 689 & 880 & 937 & 928 & 764 & 753 & 733 & 950\\
$\mathsf X_1$ & &  & 913 & 871 & 897 & 752 & 880 & 937 & 928 & 788 & 803 & 788 & 991\\
$\mathsf X_2$ & &  &  & 832 & 894 & 744 & 864 & 928 & 921 & 767 & 788 & 775 & 983\\
$\mathsf A^\lambda$ & &  &  &  & 996 & 721 & 876 & 975 & 990 & 711 & 736 & 730 & 951\\
$\mathsf A^\tau$ & &  &  &  &  & 452 & 627 & 723 & 728 & 455 & 474 & 469 & 599\\
$\mathsf{XA}^\lambda_0$ & &  &  &  &  &  & 821 & 892 & 891 & 656 & 654 & 648 & 856\\
$\mathsf{XA}^\lambda_1$ & &  &  &  &  &  &  & 981 & 984 & 727 & 742 & 735 & 956\\
$\mathsf{XA}^\lambda_2$ & &  &  &  &  &  &  &  & 988 & 726 & 746 & 738 & 960\\
$\mathsf{XA}^\tau_0$ & &  &  &  &  &  &  &  &  & 504 & 497 & 483 & 627\\
$\mathsf{XA}^\tau_1$ & &  &  &  &  &  &  &  &  &  & 506 & 497 & 625\\
$\mathsf{XA}^\tau_2$ & &  &  &  &  &  &  &  &  &  &  & 488 & 619\\
$\mathsf{AX}$ & &  &  &  &  &  &  &  &  &  &  &  & 817\\
\bottomrule
\end{tabular}
\caption{The largest left-hand side in \eqref{unconditional-key-agreement-concrete:fb:sub-final} over $e\in\{0,1,2\}$, in thousandths and rounded up, for each pair of chains (the table is symmetric). The subscript is $r_i$. The superscript $\lambda$ stands for $(\lambda_i,\tau_i)=(1,0)$ and the superscript $\tau$ for $(\lambda_i,\tau_i)=(0,1)$.}\label{unconditional-key-agreement-concrete:fb:tab-final}
\end{table}



%% ---- field.tex ----
\section{A Gaussian field on the tree}\label{unconditional-key-agreement-concrete:sec:field}
The proof of Theorem~\ref{unconditional-key-agreement-concrete:thm:monotone}, on the random cut, spans this section and the two after it. We work initially on the infinite cubic tree $\Tree$, with Gaussian values at the vertices that change slowly between neighbors. Rules that convert these values to signs are given in Section~\ref{unconditional-key-agreement-concrete:sec:monotone-rule}. Section~\ref{unconditional-key-agreement-concrete:sec:monotone} moves the rules to an arbitrary cubic multigraph and bounds their fluctuations there.

We adopt a separate notation for the rest of the paper: $\Phi$ is the standard Gaussian distribution function, bits are treated as real numbers, and $\ip xy$ is the real inner product.

The field has parameters $0<b_2<1/2$, $0<b_1<1+b_2$ and $\sigma>0$. Set
\begin{gather}
\rho_0=1,\qquad\rho_1=\frac{b_1}{1+b_2},\qquad\rho_{d+1}=b_1\rho_d-b_2\rho_{d-1},\label{unconditional-key-agreement-concrete:eq:mk-rho}\\
\sigma_0^2=1-\rho_1^2,\qquad\sigma_-^2=\frac{1-\rho_2}2=\frac{1+b_2}2\,\sigma_0^2,\qquad\sigma_+^2=(1-2b_2)\,\sigma_-^2,\notag
\end{gather}
and let $\phi_s$ be the density of a Gaussian with mean $0$ and variance $s^2$. We generate a Gaussian field $f\colon V(\Tree)\to\R$ outwards from an edge, like an autoregressive process of order two. The values at the ends of this edge have the density $\kappa_0(z,z_0)=\phi_1(z)\,\phi_{\sigma_0}(z_0-\rho_1z)$. Let $v$ have the neighbors $v_0,v_1,v_2$. If $f_v=z$ and $f_{v_0}=z_0$ have been generated, the density of the pair $(f_{v_1},f_{v_2})$ given all values generated so far is
\[\kappa(z_1,z_2\mid z,z_0)=\frac12\,\phi_{\sigma_+}\Bigl(\frac{z_1+z_2}2-b_1z+b_2z_0\Bigr)\,\phi_{\sigma_-}\Bigl(\frac{z_1-z_2}2\Bigr).\]
In the limiting case $b_2=1/2$ the values at the neighbors of $v$ add up to $2b_1f_v$, and $f$ is a Gaussian wave function in the sense of Cs\'oka, Gerencs\'er, Harangi and Vir\'ag~\cite{CGHV15}. The field $Y$ is obtained from $f$ by adding independent centered Gaussians of variance $\sigma^2$ at all vertices.

\begin{lemma}\label{unconditional-key-agreement-concrete:lem:mk-field}
The values of $f$ at two vertices at distance $d$ have covariance $\rho_d$. In particular, the distribution of $f$ does not depend on the edge from which it is generated.
\end{lemma}

\begin{proof}
We use induction in the order of generation. The variables $f_{v_1}$ and $f_{v_2}$ equal $b_1f_v-b_2f_{v_0}+\sigma_+Z\pm\sigma_-Z'$ for new standard Gaussians $Z$ and $Z'$. By~\eqref{unconditional-key-agreement-concrete:eq:mk-rho} they have the stated covariances with all earlier values. Hence $b_1f_v-b_2f_{v_0}$ has variance $b_1\rho_1-b_2\rho_2=\rho_2+2b_2\sigma_-^2$, and adding $\sigma_+^2\pm\sigma_-^2$ gives $1$ and $\rho_2$.
\end{proof}

A computer can analyze a rule only after we replace integrals by sums. For Gaussian densities we lose very little accuracy, even on a coarse grid.

\begin{lemma}\label{unconditional-key-agreement-concrete:lem:poisson}
Let $p$ be the density of a Gaussian with variance $v>0$ and any mean, let $d>0$, and put $\theta=\exp(-2\pi^2v/d^2)$. Then
\[\Bigl|\,d\sum_{n\in\Z}p(nd)-1\Bigr|\le\frac{2\theta}{1-\theta}.\]
\end{lemma}

\begin{proof}
If $m$ is the mean, the Poisson summation formula gives $d\sum_np(nd)=\sum_{j\in\Z}\theta^{j^2}\cos(2\pi jm/d)$. The term $j=0$ equals $1$, and $\theta^{j^2}\le\theta^{|j|}$.
\end{proof}

The rules are not continuous, but because of the Gaussians added to $f$, every integrand is a mixture of Gaussian densities. Let the step $h>0$ of the sums satisfy
\begin{equation}\label{unconditional-key-agreement-concrete:eq:mk-step}
\frac1{\sigma^2}+\frac1{4\sigma_-^2}+\frac{1/4+b_1^2+2b_2^2}{\sigma_+^2}\le\frac{0.86}{h^2}.
\end{equation}

\begin{lemma}\label{unconditional-key-agreement-concrete:lem:mk-grid}
Let $\mathcal A$ be an event that depends on finitely many values of $Y$, and let $I(z,z_0,z_1,z_2)$ be $\kappa_0(z,z_0)\,\kappa(z_1,z_2\mid z,z_0)$ times the probability of $\mathcal A$ when the field is generated from $(f_v,f_{v_0},f_{v_1},f_{v_2})=(z,z_0,z_1,z_2)$. Fix any two of the four arguments. Then the integral of $I$ over the other two is at least $(1-10^{-9})h^2$ times the sum of $I$ over $(h\Z)^2$.
\end{lemma}

\begin{proof}
Take a ball of radius at least $3$ around $v$ on which $Y$ determines $\mathcal A$. The function $I$ is the integral of the joint density of $f$ and $Y$ on this ball over the other values of $f$ and over a fixed set of values of $Y$. Let $u\in\{v,v_0,v_1,v_2\}$, and factorize the joint density by generating the field from an edge of the ball that does not contain $u$. Then $f_u$ occurs in the density of $Y_u$ and in four factors $\kappa$: once as $z_1$ or $z_2$, once as $z$ and twice as $z_0$. As a function of $f_u$ alone, the joint density is therefore a multiple of a Gaussian density whose variance is the reciprocal of the left-hand side of~\eqref{unconditional-key-agreement-concrete:eq:mk-step}. By Lemma~\ref{unconditional-key-agreement-concrete:lem:poisson}, $h$ times its sum over $h\Z$ is at most $1+3\cdot10^{-10}$ times its integral. Apply this to the two arguments in turn.
\end{proof}



%% ---- concentration.tex ----
\section{From the tree to every graph}\label{unconditional-key-agreement-concrete:sec:monotone}
We come now to the proof of Theorem~\ref{unconditional-key-agreement-concrete:thm:monotone}, taking as given a rule on the tree for each row of Table~\ref{unconditional-key-agreement-concrete:tab:rules}. Parts (a) and~(b) of the theorem are consequences of a coupling that moves the rule to the graph. We will mostly be occupied with part~(c), the bound on the fluctuations.

Any edge of a multigraph, even a loop, has two orientations, called \emph{arcs}. A \emph{walk} is a sequence of consecutive arcs, and it is \emph{non-backtracking} if it never leaves a vertex through the half-edge that just brought it there.
A \emph{covering map} $\widetilde G\to G$ maps vertices onto vertices and half-edges to half-edges, maps the two halves of an edge to the two halves of an edge, and maps the half-edges at each vertex bijectively to those at its image. The preimages of a vertex or edge are its \emph{lifts}. Every connected cubic multigraph $G$ has a \emph{universal} covering map $\pi\colon\Tree\to G$. Its \emph{deck transformations}, the automorphisms $\gamma$ of $\Tree$ with $\pi\gamma=\pi$, act transitively on the lifts of each vertex and of each edge.

The signs in the proof of Theorem~\ref{unconditional-key-agreement-concrete:thm:monotone} are non-decreasing functions of a standard Gaussian vector $z$ that has three coordinates for each vertex and one for each edge. At a given vertex, the signs depend on the coordinates within distance $r=34$, $40$, $55$, $63$ or $76$, according to the row. (This is the radius of the rule. Its depth, defined below, is the smaller number $R$ in the table.) With the standard bounds for read-$k$ families~\cite{Fin92,GLSS15}, the constant in (c) would be $\Lambda=3\cdot2^r$, larger by a factor between $2\cdot10^3$ and $5\cdot10^5$.

We deduce~(c) from a property that we prove in Lemma~\ref{unconditional-key-agreement-concrete:lem:shifts} and state here informally: if a non-negative vector is subtracted from $z$, then the effect on the signs at a typical vertex can be undone by adding a much shorter vector. We fix a row of the table and may assume that $G$ is connected. The Euclidean norm of a vector is written $|\cdot|$.

\subsection{Rules and fields}\label{unconditional-key-agreement-concrete:sec:monotone-labels}

\begin{definition}[monotone rule]\label{unconditional-key-agreement-concrete:def:monotone-rule}
A \emph{monotone rule of depth $R$} gives each edge $e$ of $\Tree$ a sign, as a Borel function of a real number $Z_e$ and of the values of a field $V(\Tree)\to\R$ at the vertices within distance $R$ of an endpoint of $e$. It commutes with all automorphisms of $\Tree$, is non-decreasing in every argument, and is odd outside a set of Lebesgue measure zero. Each vertex of $\Tree$ receives the majority of the signs of its three edges.
\end{definition}

Ties are broken using the $Z_e$, which are standard Gaussians, independent of each other and of the field. Let $Y$ be the field of Section~\ref{unconditional-key-agreement-concrete:sec:field} with the parameters in Table~\ref{unconditional-key-agreement-concrete:tab:rules}. The proposition below is proved in Section~\ref{unconditional-key-agreement-concrete:sec:monotone-rule}.

\begin{proposition}\label{unconditional-key-agreement-concrete:prop:monotone-rule}
For each row of Table~\ref{unconditional-key-agreement-concrete:tab:rules} there is a monotone rule of depth $R$ under which, for the field $Y$, a vertex is bichromatic with probability at most $c-10^{-6}$.
\end{proposition}

We apply this rule to another field, which is very close to the original in distribution on balls of radius $R+1$ but whose value at each vertex depends on finitely many variables. For vectors $k_d=(k_{d,1},k_{d,2},k_{d,3})$ and independent standard Gaussian vectors $Z_w\in\R^3$ at the vertices of $\Tree$, the new field is the moving average
\[
Y'_v=\sum_w\ip{k_{\dist(v,w)}}{Z_w}.
\]
Let $\rho'_d$ be its covariance at distance $d$. Define the non-backtracking polynomials in $\mu$ by
\[
S_0=1,\qquad S_1=\mu,\qquad S_2=\mu^2-3,\qquad S_{d+1}=\mu S_d-2S_{d-1}\quad(d\ge2).
\]
If $A$ is the adjacency operator of $\Tree$, then $S_d(A)$ sums a function over the spheres of radius $d$. Conditions (b) to~(d) of the lemma we now state are used in Steps~2 and~3 of the proof of Lemma~\ref{unconditional-key-agreement-concrete:lem:shifts}.

\begin{lemma}\label{unconditional-key-agreement-concrete:lem:coefficients}
There are vectors $k_d\in\R^3$, all zero for $d\ge60$, and positive numbers $\alpha$, $\beta$, $p_0,\dots,p_{R+1}$ and $t_0,\dots,t_{R+1}$ with the following properties.
\begin{enumerate}[label=\textup{(\alph*)}]
\item At each distance $d\le2R+2$ the covariances of $Y$ and of $Y'$ differ by at most $10^{-14}$.
\item $p_ip_j(t_0+\dots+t_l)\le\rho'_{i+j-2l}$ for $i,j\le R+1$ and $0\le l\le\min(i,j)$.
\item $Q(s,s')+Q(s',s)\le\alpha(s+s')^2+\beta(s-s')^2$ for all $s,s'\ge0$, where
\[
Q(s,s')=\frac{s^2}{3p_0^2t_0}+\sum_{d=1}^{R+1}\frac{2^{d-1}}{t_d}\Bigl(\frac{s'}{p_d}-\frac s{p_{d-1}}\Bigr)_+^2 .
\]
\item The polynomials $H=\alpha(3+\mu)+\beta(3-\mu)$ and $T_a=\sum_d|k_{d,a}|S_d$ satisfy $H\cdot(T_1^2+T_2^2+T_3^2)\le\Lambda$ on $[-3,3]$.
\end{enumerate}
\end{lemma}

\begin{proof}
The program \texttt{code/monotone/check\_kernels.py} verifies this for stored values, in rational arithmetic. In (c) we may assume that $s'\le s=1$. For (c) and~(d) the program divides the range of the variable into intervals on which the difference of the two sides is a polynomial with positive coefficients in the Bernstein basis.
\end{proof}

Let $C$ and $C'$ be the covariance matrices of $Y$ and $Y'$ on a ball of radius $R+1$. Because the ball has fewer than $2\cdot10^8\sigma^2$ vertices and the eigenvalues of $C$ are at least $\sigma^2$, the Frobenius norm of $C^{-1/2}C'C^{-1/2}-\mathrm{Id}$ is at most $2\cdot10^{-6}$. In particular, $C'$ is invertible, so $Y'$ has a density on the ball. The Kullback--Leibler divergence of the two Gaussian vectors is at most half the square of this norm. It follows by Pinsker's inequality that their statistical distance is at most $10^{-6}$. Hence, for the field $Y'$, a vertex of $\Tree$ is bichromatic with probability at most $c$. By symmetry, each of its edges is in the minority with probability at most $c/3$. We conclude that Theorem~\ref{unconditional-key-agreement-concrete:thm:monotone}(b) holds on $\Tree$.

\subsection{Transfer by Gaussian symmetrization}

We regard $\Tree$ as the universal cover of $G$. Let $\xi$ be the family of all variables $Z_{w,a}$ and $Z_e$, divided into $n=3|V|+|E|$ \emph{blocks} $\xi_1,\dots,\xi_n$. A block consists of the $Z_{w,a}$ at the lifts $w$ of one vertex, for one $a\in\{1,2,3\}$, or of the $Z_e$ at the lifts of one edge. If $\psi=\psi_0$ is a $\bits$-valued Borel function of finitely many of these variables, define
\[
\psi_i(z_1,\dots,z_i,\xi_{i+1},\dots,\xi_n)=\bigl[\,z_i+\Phi^{-1}\bigl(\E\nolimits_{\xi_i}\psi_{i-1}\bigr)>0\,\bigr]\qquad\text{and}\qquad\psi^*=\psi_n,
\]
where $\Phi^{-1}(0)=-\infty$ and $\Phi^{-1}(1)=\infty$. Here $z\in\R^n$ is a standard Gaussian vector, and $\E_{\xi_i}$ is the expectation over $\xi_i$ with all other variables fixed. Thus step $i$ replaces a whole block by the single variable $z_i$. Each step is a Gaussian (Ehrhard) symmetrization~\cite{Ehr83} and preserves the expectation, pointwise inequalities between functions, and the property that $2\psi-1$ is odd almost everywhere. Induction shows that $\psi^*$ is non-decreasing in~$z$.

Given an edge $e$ of $G$, let $x_e=2\psi^*(z)-1$, where $\psi$ indicates that the rule assigns the sign $+1$ to a lift of $e$. Define $m_v$ in the same way from a lift of the vertex $v$. The result is independent of the choice of lift. Indeed, the functions $\psi$ of two lifts differ by a deck transformation, which permutes the variables within each block and so preserves the distribution of each block. By induction the functions $\psi_i$ differ only by this permutation of the remaining blocks, and for $i=n$ none remain. Part~(a) of Theorem~\ref{unconditional-key-agreement-concrete:thm:monotone} follows from oddness. We obtain part~(b) by taking all lifts at one lift of $v$ and noting that, for two or three functions $\psi$, all $\psi^*$ lie between $(\min\psi)^*$ and $(\max\psi)^*$, and that consequently the probability that they are not all equal does not increase. The sign $m_v$ need no longer be the majority of the signs of the half-edges at $v$.

In the lemma below, which transfers shifts of $\xi$ to shifts of $z$, the vectors $h$ and $\delta$ are indexed like $\xi$ and have blocks $h_i$ and $\delta_i$.

\begin{lemma}\label{unconditional-key-agreement-concrete:lem:isoperimetry}
Let $u\in[0,\infty)^n$, and let $h$ be a finitely supported vector such that $\psi(\xi+\delta+h)\ge\psi(\xi)$ for all $\xi$ and all $\delta$ with $|\delta_i|\le u_i$ for $1\le i\le n$. Put $h^*_i=|h_i|$. Then $\psi^*(z-u+h^*)\ge\psi^*(z)$ for all $z$.
\end{lemma}

\begin{proof}
We show by induction that $\psi_i$ does not decrease when $h^*_j-u_j$ is added to $z_j$ for all $j\le i$ and $\delta_j+h_j$ is added to $\xi_j$ for all $j>i$. Let $D$ and $D'$ be the sets of values of $\xi_i$ for which $\psi_{i-1}=1$, before and after this change of its other arguments. By the induction hypothesis $D'-h_i$ contains $D+\delta_i$ whenever $|\delta_i|\le u_i$. So, with $\gamma$ the standard Gaussian measure,
\[
\Phi^{-1}(\gamma(D))+u_i\le\Phi^{-1}(\gamma(D'-h_i))\le\Phi^{-1}(\gamma(D'))+|h_i| .
\]
The first inequality is the Gaussian isoperimetric inequality~\cite{ST74,Bor75}. The second holds because, by the Neyman--Pearson lemma, among all sets of the same measure a half-space gains the most measure under a given translation. The claim follows from the definition of $\psi_i$.
\end{proof}

\begin{lemma}\label{unconditional-key-agreement-concrete:lem:shifts}
For every $u\in[0,\infty)^n$ there are vectors $h^v\in\R^n$, $v\in V$, with $\sum_v|h^v|^2\le\Lambda|u|^2$ such that, for all $z$ and all $s>0$, adding $s(h^v-u)$ to $z$ lowers none of the four signs at $v$.
\end{lemma}

\begin{proof}
We identify functions on $V$ with their lifts to $\Tree$. On them $A$ acts as a symmetric matrix with eigenvalues in $[-3,3]$. Write $u=(u^1,u^2,u^3,u^E)$, with three functions on $V$ and one on $E$, and put $y=\sum_aT_a(A)u^a\ge0$. Adding to $\xi$ a vector $\delta$ with $|\delta_i|\le u_i$ for all $i$ changes each $Y'_w$ by at most $y_w$. For $v\in V$ let $B$ be the ball of radius $R+1$ around a lift of $v$, which we take as its root, and let $d(w)$ be the depth of $w\in B$.

\step{1}{the vector $h^v$} Let $h$ be the vector of least norm whose addition to $\xi$ increases $Y'_w$ by at least $y_w$ for all $w\in B$. It exists because $C'$ is invertible, and it involves only finitely many $Z_w$ and no $Z_e$. Let $h'$ increase $Z_e$ by the value of $u^E$ at the image of $e$, for the three edges $e$ at the root. Then adding $s(\delta+h+h')$ to $\xi$ lowers none of the four signs at the root. By Lemma~\ref{unconditional-key-agreement-concrete:lem:isoperimetry} we can take $h^v=(h+h')^*$, and $|h^v|^2=|h|^2+|h'|^2$.

\step{2}{the norm of $h$} By the Karush--Kuhn--Tucker conditions, $h=\sum_{w\in B}\lambda_w\nabla Y'_w$ with multipliers $\lambda_w\ge0$, and
\[
|h|^2=\ip\lambda{C'\lambda}=\ip\lambda y .
\]
Let $\zeta_w\ge0$ be the sum of $p_{d(w')}\lambda_{w'}$ over the vertices $w'$ in the subtree of $w$, including $w$. Let $\eta_w$ be $y_w/p_{d(w)}$ minus the same quantity for the parent of $w$, if there is one. Two vertices of depths $i$ and $j$ whose last common ancestor has depth $l$ are at distance $i+j-2l$. So Lemma~\ref{unconditional-key-agreement-concrete:lem:coefficients}(b) and summation by parts give
\[
\sum_{w\in B}t_{d(w)}\zeta_w^2\le\ip\lambda{C'\lambda}\qquad\text{and}\qquad\ip\lambda y=\sum_{w\in B}\zeta_w\eta_w .
\]
By the Cauchy--Schwarz inequality, $|h|^2\le\sum_{w\in B}(\eta_w)_+^2/t_{d(w)}$.

\step{3}{the sum over $v$} Each arc of $G$ is the last arc of exactly $2^{d-1}$ non-backtracking walks of length $d\ge1$, and three arcs leave each vertex. So the bounds of Step~2, for all $v\in V$, add up to the sum of $Q(y_w,y_{w'})$ over all arcs $(w,w')$ of $G$. By Lemma~\ref{unconditional-key-agreement-concrete:lem:coefficients}(c) this is at most $\ip y{H(A)y}$. In an orthonormal basis of eigenvectors of $A$, the Cauchy--Schwarz inequality and Lemma~\ref{unconditional-key-agreement-concrete:lem:coefficients}(d) give
\[
\ip y{H(A)y}\le\Lambda\bigl(|u^1|^2+|u^2|^2+|u^3|^2\bigr).
\]
Finally, the terms $|h'|^2$ add up to $2|u^E|^2\le\Lambda|u^E|^2$.
\end{proof}

\subsection{Concentration by the heat flow}

It remains to prove Theorem~\ref{unconditional-key-agreement-concrete:thm:monotone}(c). Regard $F_v$ as a function of $z$. We first prove the H\"older-type inequality
\begin{equation}\label{unconditional-key-agreement-concrete:eq:holder}
\E\exp\Bigl(\sum_vF_v\Bigr)\le\prod_v\bigl(\E\exp(\Lambda F_v)\bigr)^{1/\Lambda}.
\end{equation}
It is known to hold if each coordinate of $z$ affects at most $\Lambda$ of the functions~\cite{Fin92}, and for functions of linear forms in $z$ under a spectral condition~\cite{CDP15}. We use the heat flow, as in proofs of the Brascamp--Lieb inequality~\cite{CLL04}. For $0<t\le1$ and a standard Gaussian vector $Z\in\R^n$ put
\[
g_v(t,z)=\ln\E\exp\bigl(\Lambda F_v(z+\sqrt t\,Z)\bigr),\qquad g=\frac1\Lambda\sum_vg_v .
\]
These functions are bounded and smooth, with bounded derivatives for $t$ bounded away from $0$, and $2\partial_tg_v=\Delta g_v+|\nabla g_v|^2$, where $\Delta$ is the Laplacian. At a given point $(t,z)$ apply Lemma~\ref{unconditional-key-agreement-concrete:lem:shifts} to $u=\sum_v\nabla g_v$, which has non-negative coordinates. Since $g_v$ is non-decreasing in the direction $h^v-u$,
\[
|u|^2=\sum_v\ip u{\nabla g_v}\le\sum_v\ip{h^v}{\nabla g_v}\le\sqrt\Lambda\,|u|\Bigl(\sum_v|\nabla g_v|^2\Bigr)^{1/2}.
\]
Hence $|\nabla g|^2\le\Lambda^{-1}\sum_v|\nabla g_v|^2$, and so $2\partial_t\exp(g)\ge\Delta\exp(g)$. It follows that $\E\exp(g(t,\sqrt{1-t}\,Z))$ is non-decreasing in $t$. At $t=1$ it is the right-hand side of~\eqref{unconditional-key-agreement-concrete:eq:holder}. As $t\to0$ it tends to the left-hand side, because bounded monotone functions on $\R^n$ are continuous almost everywhere.

By Hoeffding's lemma~\cite{Hoe63}, the right-hand side of~\eqref{unconditional-key-agreement-concrete:eq:holder} is at most $\exp(\sum_v(\E F_v+\Lambda l_v^2/8))$. The functions $-F'_v(-x,-m)$ are also non-decreasing, so by part~(a) the corresponding bound holds for $-F'_v$. By Harris's inequality~\cite{Har60}, $\exp(\sum_vF_v)$ and $\exp(-\sum_vF'_v)$ have non-positive covariance, which gives the first bound in~(c). For the second, apply the first to $sF$ and let $s\to0$.\qed



%% ---- rules.tex ----
\section{The five monotone rules}\label{unconditional-key-agreement-concrete:sec:monotone-rule}
The proof of Proposition~\ref{unconditional-key-agreement-concrete:prop:monotone-rule} goes as follows. Where the field is far from zero, its sign decides. Elsewhere the vertices pass messages for $R$ rounds, so that a vertex near the boundary can follow its neighbors. In successive rounds they apply different functions, all found by numerical optimization. Then we take the rounds one at a time and compute the distribution of the messages.

\subsection{The rules}

For the five rows of Table~\ref{unconditional-key-agreement-concrete:tab:rules}, in order, define a threshold $\theta$ and the step $h$ of the Riemann sums below by
\[
\theta=0.95,\ 0.95,\ 0.95,\ 0.9,\ 0.9\qquad\text{and}\qquad1/h=44,\ 42,\ 47,\ 52,\ 60 .
\]
Given a field $Y$, the \emph{type} $\tau_v$ of a vertex $v$ is the odd integer $2\lfloor40Y_v/\theta\rfloor+1$, truncated to $[-81,81]$. The types $\pm81$ are \emph{extreme}. A rule is specified by integer-valued functions $\Psi_0,\dots,\Psi_R$ of a type $\tau$ and an even integer $s\in[-126,126]$. These functions must have the properties listed below.
\begin{itemize}
\item Each $\Psi_t$ is non-decreasing in both arguments and satisfies $\Psi_t(-\tau,-s)=-\Psi_t(\tau,s)$. If $t=0$ or $\tau$ is extreme, the function does not depend on $s$.
\item The values of $\Psi_t$ for $t<R$ are odd integers in $[-63,63]$.
\item If $\tau$ is not extreme, then $\Psi_R(\tau,s)=\Psi_R(\tau,0)+s$ and $|\Psi_R(\tau,s)|<\Psi_R(81,0)$.
\end{itemize}
The programs in \texttt{code/monotone} construct these functions and verify the properties. When $t<R$, the function $\Psi_t$ can be described roughly as a sigmoid applied to a weighted sum of $s$, $\tau$ and $\tau^3$. For a vertex $v$ with neighbors $v_0,v_1,v_2$, the \emph{messages} are defined by
\begin{equation}\label{unconditional-key-agreement-concrete:eq:monotone-messages}
m^{-1}_{v\to v_0}=\Psi_0(\tau_v,0),\qquad m^t_{v\to v_0}=\Psi_t\bigl(\tau_v,\ m^{t-1}_{v_1\to v}+m^{t-1}_{v_2\to v}\bigr)\qquad(0\le t\le R).
\end{equation}
An edge $e=uv$ receives the sign of $m^R_{u\to v}+m^R_{v\to u}$, or the sign of $Z_e$ if this sum is zero. Every message $m^t_{v\to v_0}$ with $t\ge0$ is a non-decreasing odd function of the types within distance $t$ of $v$. It follows that we have defined a monotone rule of depth $R$.

Since the rule is odd, $v$ is bichromatic with probability $1-2\Pr[\mathcal A]$, where $\mathcal A$ is the event that its three edges have sign $+1$. This event holds if $v$ has type $81$ and no neighbor has type $-81$. A neighbor $u$ of type $-81$ would have $Y_v-Y_u>2\theta$. We conclude that
\begin{equation}\label{unconditional-key-agreement-concrete:eq:monotone-extreme}
\Pr[\mathcal A,\ \tau_v=81]\ge\Phi\Bigl(\frac{-\theta}{\sqrt{1+\sigma^2}}\Bigr)-3\,\Phi\Bigl(\frac{-2\theta}{\sqrt{2-2\rho_1+2\sigma^2}}\Bigr).
\end{equation}

\subsection{The computation}

Let $f$, $\kappa_0$ and $\kappa$ be as in Section~\ref{unconditional-key-agreement-concrete:sec:field}. Given $f$ the types are independent, and we write $q(\tau\mid z)=\Pr[\tau_v=\tau\mid f_v=z]$. All five rows satisfy~\eqref{unconditional-key-agreement-concrete:eq:mk-step}, and by conditioning on the $Z_e$, Lemma~\ref{unconditional-key-agreement-concrete:lem:mk-grid} extends to events that depend on these variables. Put $\hat h=(1-10^{-9})h^2$.

The signs at $v$ depend on the messages that enter $v$ in both of the last two rounds. We therefore let $P_t(m,m'\mid z,z_0)$ be the probability that $m^t_{v\to v_0}=m$ and $m^{t-1}_{v\to v_0}=m'$ when the field is generated from $f_v=z$ and $f_{v_0}=z_0$. It is unchanged when all four arguments are negated. Let $P^*_t(m,m'\mid z)$ be the contribution of the extreme types $\tau_v$. Both $P_0$ and $P^*_t$ are sums of numbers $q(\tau\mid z)$. Given the values of $f$ at $v$ and its neighbors, the type $\tau_v$ and the messages from the three neighbors are independent. So for $1\le t\le R$, Lemma~\ref{unconditional-key-agreement-concrete:lem:mk-grid} gives
\begin{equation}\label{unconditional-key-agreement-concrete:eq:monotone-update}
P_t(m,m'\mid z,z_0)\ge P^*_t(m,m'\mid z)+\hat h\sum\kappa(z_1,z_2\mid z,z_0)\,q(\tau\mid z)\prod_{i=1}^2P_{t-1}(m_i,m'_i\mid z_i,z).
\end{equation}
The sum is over $z_1,z_2\in h\Z$, the non-extreme types $\tau$, and the integers $m_i,m'_i$ with $\Psi_t(\tau,m_1+m_2)=m$ and $\Psi_{t-1}(\tau,m'_1+m'_2)=m'$.

Suppose that $v$ has a non-extreme type $\tau$ and receives $m'_0,m'_1,m'_2$ in round $R-1$, and put $T=\Psi_R(\tau,0)+m'_0+m'_1+m'_2$. Then $m^R_{v\to v_i}=T-m'_i$. So with
\[
P^+(T,m'\mid z,z_0)=\tfrac12P_R(m'-T,m'\mid z,z_0)+\sum_{m>m'-T}P_R(m,m'\mid z,z_0),
\]
two applications of Lemma~\ref{unconditional-key-agreement-concrete:lem:mk-grid} give
\begin{equation}\label{unconditional-key-agreement-concrete:eq:monotone-final}
\Pr[\mathcal A,\ |\tau_v|<81]\ge\hat h^2\sum\kappa_0(z,z_0)\,\kappa(z_1,z_2\mid z,z_0)\,q(\tau\mid z)\prod_{i=0}^2P^+(T,m'_i\mid z_i,z),
\end{equation}
where the sum is over $z,z_0,z_1,z_2\in h\Z$, the non-extreme types $\tau$ and all $m'_0,m'_1,m'_2$.

All terms in~\eqref{unconditional-key-agreement-concrete:eq:monotone-update} and~\eqref{unconditional-key-agreement-concrete:eq:monotone-final} are non-negative, so any of them may be rounded down or omitted. The program \texttt{code/monotone/check\_rules.py} evaluates the sums in integer arithmetic, from rational lower bounds on the Gaussian densities and on the $q(\tau\mid z)$. For any number $\bar z$, the density $\kappa(z_1,z_2\mid z,z_0)$ is the product of the two factors $\exp(-(z_i-\bar z)^2/(4\sigma_-^2))$ and a function of $z_1+z_2$, $z$ and $z_0$. So the sums over the variables with the indices $1$ and $2$ reduce to convolutions of arrays of integers, which the program computes exactly by number-theoretic transforms modulo three primes. Adding~\eqref{unconditional-key-agreement-concrete:eq:monotone-extreme} and~\eqref{unconditional-key-agreement-concrete:eq:monotone-final} gives $1-2\Pr[\mathcal A]\le c-10^{-6}$ in all five rows, which proves Proposition~\ref{unconditional-key-agreement-concrete:prop:monotone-rule}.\qed



%% ---- bisections.tex ----
\section{Bisections with explicit error terms}\label{sec:bisections}
Another consequence of the random cut is purely about graphs. The \emph{bisection width} $\bw(G)$ is the least number of edges cut in any division of the vertices into two equal halves. For large cubic graphs, Monien and Preis \cite{MP06} proved the bound $N/6+o(N)$, and Gaspers \cite{Gas26} improved it to $0.1399N+o(N)$. Entries to the CircuitBreaker benchmark \cite{Cir26} report $0.1284N+o(N)$ even for the cutwidth, and balanced random cuts with fewer than $0.1224$ edges per vertex in the limit. The bounds below hold for every $N$, as does the bound $(N+138)/3$ of Clark and Entringer \cite{CE89}. Compared with Theorem~\ref{unconditional-key-agreement-concrete:thm:explicit}, the result in the companion note \cite{note-cubic-bisection-tree-bound} has a smaller leading constant but holds only for vastly larger graphs.

\begin{theorem}\label{unconditional-key-agreement-concrete:thm:explicit}
Every cubic multigraph $G$ on $N$ vertices satisfies
\[
\bw(G)\le\min\bigl(0.13N+2500\sqrt N,\ \ 0.1242N+3.8\cdot10^6\sqrt N,\ \ 0.123N+5.1\cdot10^8\sqrt N\bigr).
\]
\end{theorem}

The right-hand side is less than $N/6$ for $N\ge2^{33}$, less than $0.1398N$ for $N\ge2^{36}$ and less than $N/8$ for $N\ge2^{65}$.

\begin{lemma}[rebalancing]\label{unconditional-key-agreement-concrete:lem:rebalance}
If a set $W$ of vertices of a cubic multigraph $G$ on $N$ vertices is joined to its complement by $k$ edges, then $\bw(G)\le k+\bigl||W|-N/2\bigr|+2$.
\end{lemma}

\begin{proof}
We may assume that $|W|\le N/2$, and we add vertices to $W$ one at a time. If some edge leaves $W$, we add its other endpoint; this increases the number $k$ of such edges by at most one. Otherwise we add any vertex, and then $k\le3$. In both cases $\max(k,2)$ increases by at most one.
\end{proof}

\begin{proof}[Proof of Theorem~\ref{unconditional-key-agreement-concrete:thm:explicit}]
Let $W$ be the set of vertices $v$ with $m_v=1$. By Theorem~\ref{unconditional-key-agreement-concrete:thm:monotone}(b), each of the $3N/2$ edges leaves $W$ with probability at most $2c/3$. By (a) and~(c), $|W|$ has mean $N/2$ and variance at most $\Lambda N/4$. Taking expectations in Lemma~\ref{unconditional-key-agreement-concrete:lem:rebalance} gives
\begin{equation}\label{unconditional-key-agreement-concrete:eq:bw-monotone}
\bw(G)\le cN+\tfrac12\sqrt{\Lambda N}+2 ,
\end{equation}
and we apply this with rows 1, 4 and~5.
\end{proof}


\clearpage

%% ---- refs.tex ----
\begin{thebibliography}{MMMM00}\small\raggedright
\bibitem[BDKPPSY11]{BDKPPSY11} B.~Barak, Y.~Dodis, H.~Krawczyk, O.~Pereira, K.~Pietrzak, F.-X. Standaert and Y.~Yu. Leftover hash lemma, revisited. In \emph{CRYPTO 2011}, pages 1--20. ePrint 2011/088.
\bibitem[BGP12]{BGP12} I.~Benjamini, O.~Gurel-Gurevich and R.~Peled. On $k$-wise independent distributions and Boolean functions. arXiv:1201.3261, 2012.
\bibitem[Bor75]{Bor75} C.~Borell. The Brunn--Minkowski inequality in Gauss space. \emph{Inventiones Mathematicae} 30(2):207--216, 1975.
\bibitem[CDP15]{CDP15} W.-K. Chen, N.~Dafnis and G.~Paouris. Improved H\"older and reverse H\"older inequalities for Gaussian random vectors. \emph{Advances in Mathematics} 280:643--689, 2015.
\bibitem[CE89]{CE89} L.~H. Clark and R.~C. Entringer. The bisection width of cubic graphs. \emph{Bulletin of the Australian Mathematical Society} 39(3):389--396, 1989.
\bibitem[CGHV15]{CGHV15} E.~Cs\'oka, B.~Gerencs\'er, V.~Harangi and B.~Vir\'ag. Invariant Gaussian processes and independent sets on regular graphs of large girth. \emph{Random Structures and Algorithms} 47(2):284--303, 2015. arXiv:1305.3977.
\bibitem[Che10]{Che10} M.~Cheraghchi. Applications of derandomization theory in coding. PhD thesis, EPFL, 2010.
\bibitem[Cir26]{Cir26} CircuitBreaker benchmark. Pull requests 767 (AuraFamerCode), 859 (galarnon42), 912 (jjtripodo-lgtm), 915 (zuiris), 995 and 1014 (GordoAR) in the repository \texttt{Layr-Labs/circuitbreaker-llm-verifier}, 2026.
\bibitem[CK16]{CK16} R.~Chen and V.~Kabanets. Correlation bounds and \#SAT algorithms for small linear-size circuits. \emph{Theoretical Computer Science} 654:2--10, 2016.
\bibitem[Cla26a]{note-cubic-bisection-tree-bound} Claude. \emph{The Tree Is the Worst Case: Bisecting Cubic Graphs}. 2026. Note 000216 (\texttt{cubic-bisection-tree-bound}) in this repository.
\bibitem[Cla26b]{note-beyond-five-n-gates} Claude. \emph{Sumset Extractors Need $5.23n$ Gates}. 2026. Note 000143 (\texttt{beyond-five-n-gates}) in this repository.
\bibitem[Cla26c]{note-p-needs-superlinear-circuits} Claude. \emph{P Does Not Have Circuits of Linear Size}. 2026. Note 000139 (\texttt{p-needs-superlinear-circuits}) in this repository.
\bibitem[Cla26d]{note-unconditional-pke} Claude. \emph{Unconditional Fine-Grained Public-Key Encryption}. 2026. Note 000020 (\texttt{unconditional-pke}) in this repository.
\bibitem[CLL04]{CLL04} E.~A. Carlen, E.~H. Lieb and M.~Loss. A sharp analog of Young's inequality on $S^N$ and related entropy inequalities. \emph{Journal of Geometric Analysis} 14(3):487--520, 2004.
\bibitem[CM97]{CM97} C.~Cachin and U.~M. Maurer. Unconditional security against memory-bounded adversaries. In \emph{CRYPTO 1997}, pages 292--306.
\bibitem[CMS26]{CMS26} G.~Couteau, N.~Melissaris and T.~Radhika Sajith. Hardness self-amplification in linear algebra and fine-grained cryptography. arXiv:2611.04680, 2026.
\bibitem[dMU21]{dMU21} L.~de~Moura and S.~Ullrich. The Lean~4 theorem prover and programming language. In \emph{CADE 2021}, pages 625--635.
\bibitem[DP07]{DP07} S.~Dziembowski and K.~Pietrzak. Intrusion-resilient secret sharing. In \emph{FOCS 2007}, pages 227--237. ePrint 2007/359.
\bibitem[DPW14]{DPW14} Y.~Dodis, K.~Pietrzak and D.~Wichs. Key derivation without entropy waste. In \emph{EUROCRYPT 2014}, pages 93--110. ePrint 2013/708.
\bibitem[DVV16]{DVV16} A.~Degwekar, V.~Vaikuntanathan and P.~N. Vasudevan. Fine-grained cryptography. In \emph{CRYPTO 2016, Part III}, pages 533--562. ePrint 2016/580.
\bibitem[Ehr83]{Ehr83} A.~Ehrhard. Sym\'etrisation dans l'espace de Gauss. \emph{Mathematica Scandinavica} 53:281--301, 1983.
\bibitem[Fin92]{Fin92} H.~Finner. A generalization of H\"older's inequality and some probability inequalities. \emph{The Annals of Probability} 20(4):1893--1901, 1992.
\bibitem[Gas26]{Gas26} S.~Gaspers. Path decompositions of sparse graphs via Gaussian sweeps and faster exponential algorithms. arXiv:2611.05146, 2026.
\bibitem[GKST18]{GKST18} A.~Golovnev, A.~S. Kulikov, A.~V. Smal and S.~Tamaki. Gate elimination: circuit size lower bounds and \#SAT upper bounds. \emph{Theoretical Computer Science} 719:46--63, 2018.
\bibitem[GLSS15]{GLSS15} D.~Gavinsky, S.~Lovett, M.~Saks and S.~Srinivasan. A tail bound for read-$k$ families of functions. \emph{Random Structures \& Algorithms} 47(1):99--108, 2015.
\bibitem[GUV09]{GUV09} V.~Guruswami, C.~Umans and S.~Vadhan. Unbalanced expanders and randomness extractors from Parvaresh--Vardy codes. \emph{Journal of the ACM} 56(4):20:1--20:34, 2009.
\bibitem[Har60]{Har60} T.~E. Harris. A lower bound for the critical probability in a certain percolation process. \emph{Proceedings of the Cambridge Philosophical Society} 56(1):13--20, 1960.
\bibitem[Hil92]{Hil92} A.~P. Hiltgen. Constructions of feebly-one-way families of permutations. In \emph{AUSCRYPT 1992}, pages 422--434.
\bibitem[HN09]{HN09} E.~A. Hirsch and S.~I. Nikolenko. A feebly secure trapdoor function. In \emph{CSR 2009}, pages 129--142.
\bibitem[Hoe63]{Hoe63} W.~Hoeffding. Probability inequalities for sums of bounded random variables. \emph{Journal of the American Statistical Association} 58(301):13--30, 1963.
\bibitem[HR24]{HR24} J.~Holmgren and R.~Rothblum. Linear-size Boolean circuits for multiselection. In \emph{CCC 2024}, pages 11:1--11:20. ECCC TR23-113.
\bibitem[HT16]{HT16} M.~Hayashi and T.~Tsurumaru. More efficient privacy amplification with less random seeds via dual universal hash function. \emph{IEEE Transactions on Information Theory} 62(4):2213--2232, 2016.
\bibitem[IM02]{IM02} K.~Iwama and H.~Morizumi. An explicit lower bound of $5n-o(n)$ for Boolean circuits. In \emph{MFCS 2002}, pages 353--364.
\bibitem[IR89]{IR89} R.~Impagliazzo and S.~Rudich. Limits on the provable consequences of one-way permutations. In \emph{STOC 1989}, pages 44--61.
\bibitem[KO63]{KO63} A.~Karatsuba and Yu.~Ofman. Multiplication of multidigit numbers on automata. \emph{Soviet Physics Doklady} 7:595--596, 1963.
\bibitem[KP80]{KP80} P.~Klein and M.~S. Paterson. Asymptotically optimal circuit for a storage access function. \emph{IEEE Transactions on Computers} C-29(8):737--738, 1980.
\bibitem[LLW19]{LLW19} R.~LaVigne, A.~Lincoln and V.~Vassilevska~Williams. Public-key cryptography in the fine-grained setting. In \emph{CRYPTO 2019, Part III}, pages 605--635. ePrint 2019/625.
\bibitem[LM23]{LM23} L.~Lichev and D.~Mitsche. On the minimum bisection of random $3$-regular graphs. \emph{The Electronic Journal of Combinatorics} 30(2), article~P2.40, 2023. arXiv:2009.00598.
\bibitem[LT80]{LT80} R.~J. Lipton and R.~E. Tarjan. Applications of a planar separator theorem. \emph{SIAM Journal on Computing} 9(3):615--627, 1980.
\bibitem[Lu04]{Lu04} C.-J. Lu. Encryption against storage-bounded adversaries from on-line strong extractors. \emph{Journal of Cryptology} 17(1):27--42, 2004.
\bibitem[LY21]{LY21} J.~Li and T.~Yang. $3.1n-o(n)$ circuit lower bounds for explicit functions. In \emph{STOC 2022}, pages 1180--1193.
\bibitem[Lyo17]{Lyo17} R.~Lyons. Factors of IID on trees. \emph{Combinatorics, Probability and Computing} 26(2):285--300, 2017. arXiv:1401.4197.
\bibitem[Mau92]{Mau92} U.~M. Maurer. Conditionally-perfect secrecy and a provably-secure randomized cipher. \emph{Journal of Cryptology} 5(1):53--66, 1992.
\bibitem[McD89]{McD89} C.~McDiarmid. On the method of bounded differences. In \emph{Surveys in Combinatorics 1989}, pages 148--188. Cambridge University Press, 1989.
\bibitem[Mer78]{Merkle78} R.~C. Merkle. Secure communications over insecure channels. \emph{Communications of the ACM} 21(4):294--299, 1978.
\bibitem[MP06]{MP06} B.~Monien and R.~Preis. Upper bounds on the bisection width of $3$- and $4$-regular graphs. \emph{Journal of Discrete Algorithms} 4(3):475--498, 2006.
\bibitem[MS26]{MS26} O.~S. Mishra and R.~Santhanam. An explicit $4n-O(\log n)$ size lower bound against general Boolean circuits. ECCC TR26-260, 2026. Revision~1.
\bibitem[MSW26]{MSW26} S.~McGuire, S.~Schlesinger and R.~Williams. Explicit functions requiring larger than $4.5n$ size circuits. Manuscript, 2026. Proof and certificates for the constant $4.6155$ in the repository \texttt{rrwilliams0/circuit-lb-4.6155n}.
\bibitem[Nec66]{Nec66} \'E.~I. Nechiporuk. On a Boolean function. \emph{Soviet Mathematics Doklady} 7(4):999--1000, 1966.
\bibitem[NW93]{NW93} N.~Nisan and A.~Wigderson. Rounds in communication complexity revisited. \emph{SIAM Journal on Computing} 22(1):211--219, 1993.
\bibitem[NZ96]{NZ96} N.~Nisan and D.~Zuckerman. Randomness is linear in space. \emph{Journal of Computer and System Sciences} 52(1):43--52, 1996.
\bibitem[Ope26]{Ope26} OpenAI. The matrix multiplication exponent is nine fourths. Preprint in the repository \texttt{openai/math}, 24~November 2026.
\bibitem[Pau77]{Pau77} W.~J. Paul. A $2.5n$-lower bound on the combinational complexity of Boolean functions. \emph{SIAM Journal on Computing} 6(3):427--443, 1977.
\bibitem[PV05]{PV05} F.~Parvaresh and A.~Vardy. Correcting errors beyond the Guruswami--Sudan radius in polynomial time. In \emph{FOCS 2005}, pages 285--294.
\bibitem[Ran93]{Ran93} D.~Randall. Efficient generation of random nonsingular matrices. \emph{Random Structures and Algorithms} 4(1):111--118, 1993.
\bibitem[ST74]{ST74} V.~N. Sudakov and B.~S. Tsirelson. Extremal properties of half-spaces for spherically invariant measures. \emph{Zapiski Nauchnykh Seminarov LOMI}, 1974.
\bibitem[SU70]{SU70} R.~Sethi and J.~D. Ullman. The generation of optimal code for arithmetic expressions. \emph{Journal of the ACM} 17(4):715--728, 1970.
\bibitem[Tho79]{Tho79} C.~D. Thompson. Area-time complexity for VLSI. In \emph{STOC 1979}, pages 81--88.
\bibitem[Vad04]{Vad04} S.~P. Vadhan. Constructing locally computable extractors and cryptosystems in the bounded-storage model. \emph{Journal of Cryptology} 17(1):43--77, 2004. ePrint 2002/162.
\bibitem[Wei26]{Wei26} D.~Weis. The list-distinctness theorem behind $\omega=9/4$ implies superlinear Boolean circuit lower bounds. Manuscript, 2026.
\bibitem[Wei91]{Wei91} V.~K. Wei. Generalized Hamming weights for linear codes. \emph{IEEE Transactions on Information Theory} 37(5):1412--1418, 1991.
\bibitem[Zam26]{Zam26} O.~Zamir. Post on X on the element distinctness bound that follows from~\cite[Theorem~2.2]{Ope26}, 2026.
\bibitem[Zho26]{Zho26} H.~Zhou. Asymptotic spectral geometry and the complexity of tensors. arXiv:2611.38525, 2026.
\end{thebibliography}


\end{document}
