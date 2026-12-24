# Unconditional Key Agreement at Size $2^{527000}$ with Gap $12957/10000 = 1.2957$

This document gives a complete, self-contained proof of both claims in `submission.json`:

- **Claim 0** (`log2_honest_cost = 527000/1`): There is an explicit public-key agreement protocol $\Pi_{527000}$ in the Boolean circuit model (full 16-gate binary basis, unbounded fan-out and depth, counting every coin and gate of both parties together) with $128$-bit keys satisfying $K_A = K_B$ for every assignment to the coins and exact total size $\size(\Pi_{527000}) \le 2^{527000}$.
- **Claim 1** (`eavesdropper_gap = 12957/10000`): No Boolean circuit over the full binary basis with fewer than $\frac{12957}{10000}\cdot 2^{527000} = 1.2957\cdot 2^{527000}$ gates, given the complete transcript of $\Pi_{527000}$, guesses any single bit of the $128$-bit key with probability above $1/2 + 2^{-40}$, or distinguishes $(\text{transcript}, K)$ from $(\text{transcript}, U)$ (with $U$ uniform on $128$ bits and independent of the coins) with advantage above $2^{-40}$.

Three ingredients combine to raise the unconditional gap from $1.070$ (at $2^{43}$) and $1.254$ (asymptotically in the baseline) to $12957/10000 = 1.2957$:

1. **Single-formula large-block base code** (Section 4.2 and Section 8): taking $n_{\mathrm f}=1$, $n_{\mathrm s}=0$, $r=255{,}000$, $\lambda=255{,}000$ ($b=509{,}995$) gives a $4$-line distinct-monomial proof of injectivity ($\Upsilon=0$) and brings the honest size ratio down to $\size(\Pi_{527000})/q \approx 4.000096$.
2. **Multi-tier local-rule tree cut transferred to arbitrary cubic multigraphs** (Section 10): a $14$-label ($M=7$) graded-field local coloring rule on the infinite cubic tree $\Tree$ with $\tau=1/16$, $\sigma=1/12$, $\delta=1/24$, $700$ message-passing rounds, and tight series truncation radius $R = 262{,}400+701 = 263{,}101$ achieves edge cut probability $\nu \le 0.0796815$ ($c = \frac{3}{2}\nu = 0.11952225$) and vertex bias $|\mu| \le 880\cdot 10^{-7}$, transferred to any cubic multigraph $G$ via the covering-map Transfer Lemma (Lemma~\ref{lem:transfer}), raising the adversary threshold from $\approx 5.06q$ to $\approx 5.18292q$.
3. **Elementary chromatic-number sub-Gaussian concentration** (Section 10.2 and Section 7): any sum of bounded functions of $1$-neighborhoods of $\mathrm{col}'$ is partitioned by greedy graph coloring into at most $M = 3\cdot 2^{2R+2} < 2^{526206} = \Lambda$ mutually independent families; a $6$-line proof via Jensen's inequality and Hoeffding's lemma yields sub-Gaussian concentration for arbitrary (not necessarily monotone) local functions, allowing direct integration with the alternating-turns framework (Proposition~\ref{prop:colour-local} and Theorem~\ref{thm:criterion-local}) with explicit bias centering.

Three finite exact-arithmetic computations accompany the proof in `code/` (see `code/README.md`):

- `code/tree_cut/` certifies the $14$-label local rule on $\Tree$ (`cut <= 0.0796814`, `bias <= 0.0000438`, Section 10; runs sequentially in ~85 s with ~32 MB static arrays / ~46 MB peak RSS via exact bilinear rectangle grouping).
- `code/subfunctions/` certifies the $4\cdot 13^2 = 676$ rational inequalities in Lemma~\ref{unconditional-key-agreement-concrete:fb:sub-short} (Section 9).
- `code/protocol/` certifies exact protocol size, Definition~\ref{unconditional-key-agreement-concrete:def:valid} validity, advantage $\le 2^{-40}$, and every inequality of Theorem~\ref{thm:criterion-local} for $\Pi_{527000}$ (`check_protocol.py`), and checks the exact circuit generator and node counts on six toy instances (`test_circuit.py`).

\documentclass[11pt]{article}\usepackage{series}
\usepackage{microtype}
\usepackage[font=small,labelfont=bf]{caption}
\usepackage{alltt}
\numberwithin{equation}{section}\setlength{\emergencystretch}{3em}\setlist{itemsep=2pt,topsep=4pt}
\makeatletter
\newcommand{\bits}{\{0,1\}}
\newcommand{\ip}[2]{\langle #1,#2\rangle}
\newcommand{\ind}[1]{[\,#1\,]}
\newcommand{\F}{\mathbb{F}}
\newcommand{\msgs}{\mathbf{m}}
\DeclareMathOperator{\size}{size}
\newcommand{\Tree}{\mathbb{T}}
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
\makeatother

\title{Unconditional Key Agreement at Size $2^{527000}$ with Gap $12957/10000$}
\begin{document}
\maketitle

\section{Model and Main Theorem}\label{sec:model}
All logarithms have base~$2$, bits are added modulo~$2$, and $\ip xy$ is the inner product over $\F_2$ (except in Section~\ref{sec:tree-cut}, where real inner products are not needed and bits are treated as real numbers when indicated). The notation $\ind S\in\bits$ is the indicator of a statement $S$, and $x_+=\max(x,0)$. Integers are identified with their binary expansions, least significant bit first.

\begin{definition}[circuits]\label{def:circuit}
A \emph{Boolean circuit} is a sequence of gates. A gate applies any of the $16$ functions $\bits^2\to\bits$ to two \emph{wires}, each of which is an input, a constant or an earlier gate. Any wire can be an output. The \emph{size} of the circuit is its number of gates.
\end{definition}

\begin{definition}[key agreement]\label{def:protocol}
A \emph{protocol} is a single circuit whose inputs are uniform \emph{coins}. Each \emph{node} (coin or gate) is owned by Alice or by Bob, and two lists of wires carry their keys $K_A$ and $K_B$. A node is \emph{public} if a gate of the other party reads it or if it is a key wire of the other party, and the \emph{transcript} $T$ lists the values of the public nodes. The \emph{size} of the protocol is its number of nodes.
\end{definition}

A protocol has \emph{at most $r$ messages} if its nodes can be assigned to turns $0,1,2,\dots$, even for Alice and odd for Bob, in such a way that a gate reads only nodes of its own or earlier turns and only turns below $r$ have public nodes.

\begin{definition}[security at gap $\rho$ and advantage $\eps$]\label{def:gap}
A protocol $\Pi$ (Definition~\ref{def:protocol}) with $128$-bit keys and size at most $n$ has \emph{gap $\rho$ at size bound $n$ and advantage $\eps$} if $K_A=K_B$ for every assignment to the coins, and no Boolean circuit with fewer than $\rho n$ gates, given the transcript $T$,
\begin{enumerate}[label=\textup{(\roman*)}]
\item guesses a bit of the key with probability above $1/2+\eps$ \emph{(Unpredictability)}, or
\item accepts $(T,K_A)$ and $(T,U)$, where $U\in\bits^{128}$ is uniform and independent of the coins of $\Pi$, with probabilities that differ by more than $\eps$ \emph{(Indistinguishability)}.
\end{enumerate}
\end{definition}

\begin{theorem}[Main Theorem]\label{thm:main}
The explicit protocol $\Pi_{527000}$ specified in Section~\ref{sec:params} has $128$-bit keys satisfying $K_A=K_B$ for all coin assignments, exact size at most $2^{527000}$, and gap $\rho=12957/10000=1.2957$ at size bound $2^{527000}$ and advantage $2^{-40}$.
\end{theorem}

\section{Specification}\label{unconditional-key-agreement-concrete:sec:protocol}
We now specify the key-agreement protocol in full detail. It begins with Alice sending a public string $t$ and a seed $\sigma_0$. After each party has made its pass, $K$ stages follow. Most of the detail serves one of three purposes.
\begin{itemize}
\item \emph{Searching few stored symbols.} A party deals its symbols into piles called \emph{classes}. The dealing is done by a small network of \emph{switches} with secret settings, which routes one of a few neighboring rows to each place in a class.
\item \emph{Finding matches cheaply.} Since the parties' positions rarely agree and it would be wasteful to compare them row by row, the places of a class are grouped into \emph{buckets}. Within a bucket Alice uses at most four positions (one per stage that will visit it), whereas Bob runs through all positions in a secret order. When Alice names a position, Bob can name a place where he used it. The probability that she also used it there is $1/4$ or $1/2$. They then compare the settings along their two routes to that place and learn whether their symbols came from the same row.
\item \emph{Keeping the transcript uniform.} Some secrets follow from others that have been disclosed: Bob's order is an affine map, and the routes to different classes share switches. The parties track these dependencies. Rather than send anything that is already determined, they send fresh random bits, in which case that bucket does not contribute to the stage.
\end{itemize}
In $\Pi_{527000}$, both $g$ and $c_0$ are zero; the complete parameter set is given in Section~\ref{sec:params}.

\subsection{The base code}\label{unconditional-key-agreement-concrete:sec:block}
A \emph{position} is a vector $z\in\F_2^r$.

\begin{definition}[base code]\label{unconditional-key-agreement-concrete:def:block}
A \emph{base code} is given by $n_{\mathrm f}\ge1$ rooted binary trees, the \emph{formulas}, with $n_\wedge$ inner vertices in all. Each formula has between $2$ and $r-2$ leaves, and each leaf is labeled with a linear form on $\F_2^r$. A \emph{block} $x$ consists of $b=2n_\wedge+1$ bits: a bit $x_0$, and a bit $x_w$ for each vertex $w$ that is not a root.

At a position $z$, the value of a leaf $w$ is its linear form at $z$ plus $x_w$. The value of an inner vertex $w$ is the product of the values of its two children, plus $x_w$ if $w$ is not a root. The \emph{code bit} $V(x,z)$ is $x_0$ plus the sum of the values of the roots. The \emph{codeword} of $x$ is the function $V(x,\cdot)$.
\end{definition}

The linear forms are taken from a list that extends the $r$ coordinates by $n_{\mathrm s}$ forms, each the sum of two earlier entries. Given their values, a code bit is computed with $3n_\wedge+n_{\mathrm f}$ gates. In our protocol $\Pi_{527000}$ we use a single formula ($n_{\mathrm f}=1$, $n_{\mathrm s}=0$) with $r-2$ distinct coordinate leaves, so $n_\wedge=r-3$, $b=2r-5$, and $3n_\wedge+n_{\mathrm f}=3r-8$; Section~\ref{unconditional-key-agreement-concrete:sec:collisions} proves that this base code is injective ($\Upsilon=0$).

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




\section{The circuits of the parties}\label{unconditional-key-agreement-concrete:app:size}
We count every coin and gate exactly. The counts are exact for the circuits generated by \texttt{code/protocol/circuit.py} and implemented in \texttt{code/protocol/parameters.py}, and we evaluate them directly on $\Pi_{527000}$ in Section~\ref{sec:params}.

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

We regard codewords as multilinear polynomials in $z\in\F_2^r$. Consider a set $\mathcal W$ of non-root vertices of one formula whose subtrees are disjoint. Let $d(\mathcal W)$ be the number of leaves of the formula outside these subtrees, let $\Pi_{\mathcal W}$ be the product of their linear forms, and let $\Omega_{\mathcal W}$ be the homogeneous part of $\Pi_{\mathcal W}$ of degree $d(\mathcal W)$. We omit the braces around the elements of $\mathcal W$. Multiplying out in Definition~\ref{unconditional-key-agreement-concrete:def:block} gives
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

\begin{corollary}[single-formula base code]\label{cor:single-formula}
For every integer $r\ge4$, let the base code consist of a single rooted binary tree ($n_{\mathrm f}=1$, $n_{\mathrm s}=0$) with $r-2$ leaves labeled by the distinct coordinates $z_0,z_1,\dots,z_{r-3}$. Then $n_\wedge=r-3$, $b=2r-5$, and $\Upsilon=0$.
\end{corollary}

\begin{proof}
A rooted binary tree with $r-2$ leaves has $n_\wedge=r-3$ inner vertices and $2n_\wedge=2(r-3)$ non-root vertices. For each non-root vertex $w$, let $S_w\subsetneq\{0,1,\dots,r-3\}$ be the set of indices of the leaves in the subtree rooted at $w$. Every vertex has at least one leaf in its subtree, and every inner vertex has two children with disjoint non-empty leaf sets; hence distinct non-root vertices $w\ne w'$ satisfy $S_w\ne S_{w'}$ (if neither is an ancestor of the other then $S_w\cap S_{w'}=\emptyset$; if $w$ is a strict ancestor of $w'$ then $S_{w'}\subsetneq S_w$). Therefore the complement sets $\{0,\dots,r-3\}\setminus S_w$ are pairwise distinct, so the $2n_\wedge$ polynomials $\Omega_w=\prod_{i\notin S_w}z_i$ are pairwise distinct multilinear monomials in $z_0,\dots,z_{r-3}$. Distinct monomials are linearly independent over $\F_2$, so Lemma~\ref{unconditional-key-agreement-concrete:lem:injective} yields $\Upsilon=0$.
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


\begin{corollary}\label{cor:M-bound}
If $0\le k_0\le 7$ and $\chi=\lambda+r$, then $M(k_0,\chi)<4$.
\end{corollary}

\begin{proof}
Every integer in $\{0,1,\dots,6\}$ has at most two ones in its binary expansion, so $R(m)=m$ for $0\le m\le7$. Because $R$ is non-decreasing, $R(k_0+k)\ge R(k_0)=k_0$ for all $k\ge0$, whence $k_0+k-R(k_0+k)\le k$. Substituting $\chi=\lambda+r$ into~\eqref{unconditional-key-agreement-concrete:eq:M} gives
\[
M(k_0,\lambda+r)\le\sum_{k=0}^{2^r-k_0}\binom{2^r-k_0}{k}\,2^{-rk}=\bigl(1+2^{-r}\bigr)^{2^r-k_0}<e<4.\qedhere
\]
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




\section{From circuits to cubic multigraphs}\label{unconditional-key-agreement-concrete:sec:kernel}
In this section we convert an arbitrary Boolean circuit into a reduced circuit graph and its cubic kernel multigraph of $N=2(S-q'+q_0+1)$ vertices, isolating any pieces that carry many inputs. The arguments are independent of the protocol.

Multigraphs are finite, with loops and parallel edges allowed. Every edge, including a loop, consists of two \emph{half-edges}. A multigraph is \emph{cubic} if each vertex has three half-edges.

\subsection{A normal form}

We consider Boolean functions $A(\omega,p)$, where $\omega$ has $q'\ge2$ bits and the possibly empty string $p$ is hard-wired into the functions at the gates. Later, $\omega$ will contain the public string. Condition~(iii) below is needed only in Section~\ref{sec:circuit-local}.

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




\section{The halves take turns}\label{unconditional-key-agreement-concrete:sec:security}
We now carry out the alternating-turns argument for a circuit equipped with a coloring and stage times. Fix valid parameters and let $q'=q+\ell_0$ be the length of $\omega=(\sigma_0,t)$. In keeping with the ideal distribution, we take $(\omega,\msgs)$ to be uniform. By Lemma~\ref{unconditional-key-agreement-concrete:lem:state}, the seeds $\sigma_j$ are functions of $(\omega,\msgs)$.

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
We consider two values of $\omega$ equivalent for stage $j$ if they look the same to the half outside $V_j$, even given the subfunction $M_j$ computed by the gates in $L_j$. The argument uses two facts about the gift. Lemma~\ref{unconditional-key-agreement-concrete:lem:rectangle} shows that it is determined by what the half $V_j$ knew when the previous stage ended. Lemma~\ref{unconditional-key-agreement-concrete:lem:cells} shows that it is short and that most equivalence classes are large as a result.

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




\section{Coloring a circuit via a local rule}\label{sec:circuit-local}
Theorem~\ref{unconditional-key-agreement-concrete:thm:chain} requires a single coloring of the circuit that is simultaneously good for all $K$ intervals. We obtain it by transferring a local coloring rule from the infinite cubic tree $\Tree$ to the kernel $G$ and controlling fluctuations via an elementary chromatic-number sub-Gaussian bound.

\subsection{The random vertex coloring}

\begin{theorem}\label{thm:local-cut}
Put $\nu=796815\cdot10^{-7}=0.0796815$, $c=\frac{3}{2}\nu=0.11952225$, $\mu_0=880\cdot10^{-7}=0.0000880$, and $\Lambda=2^{526206}$. For every cubic multigraph $G=(V,E)$ there is a random vertex coloring $\mathrm{col}\colon V\to\signs$ with the following properties.
\begin{enumerate}[label=\textup{(\alph*)}]
\item \emph{Uniform marginal with tiny bias.} There is a constant $\mu\in[-\mu_0,\mu_0]$ such that $\E[\mathrm{col}(v)]=\mu$ for every $v\in V$.
\item \emph{Edge cut bound.} Every edge $e=uv\in E$ satisfies $\Pr[\mathrm{col}(u)\ne\mathrm{col}(v)]\le\nu=2c/3$.
\item \emph{Sub-Gaussian concentration for $1$-neighborhood functions.} For each $v\in V$, let $F_v$ be a real-valued function of $\{\mathrm{col}(u):\dist_G(u,v)\le1\}$ taking values in an interval of length $l_v$. Then $F=\sum_{v\in V}F_v$ satisfies
\[
\E\exp(F-\E F)\le\exp\Bigl(\frac\Lambda8\sum_{v\in V}l_v^2\Bigr)\qquad\text{and}\qquad\Var F\le\frac\Lambda4\sum_{v\in V}l_v^2 .
\]
\end{enumerate}
\end{theorem}

Theorem~\ref{thm:local-cut} is proved in Section~\ref{sec:tree-cut}. Unlike a monotone-cut bound, part~(c) applies directly to arbitrary bounded $1$-neighborhood functions without splitting into monotone components.

\subsection{The coloring}
Recall from Definition~\ref{unconditional-key-agreement-concrete:def:surplus} that $P_j$ consists of the first $\tau_j$ gates, and that we seek a lower bound on $h_j=(1-\delta_j)|I_j|-|X_j|-\varphi|L_j|$ with $\varphi=2/3$. Fix valid parameters with $\delta^*=\max_j\delta_j\le1/20$, integers $S^+>S>q'$, and the constants $\nu,c,\mu_0,\Lambda$ of Theorem~\ref{thm:local-cut} (with $K\ge2$). We apply Lemma~\ref{unconditional-key-agreement-concrete:lem:reduce} to the adversary's circuit graph of size $S$, taking $s=S^+-S$. The bottleneck case~(i) is handled exactly as before.

\begin{lemma}\label{unconditional-key-agreement-concrete:lem:few-subfunctions}
Let $A(\omega,\msgs,\mathbf k)$ satisfy Lemma~\ref{unconditional-key-agreement-concrete:lem:reduce}\textup{(i)} with $s\le q/10$. If the right-hand side of~\eqref{unconditional-key-agreement-concrete:eq:surplus} is at most $q/2$ for $j<K$ and at most $(1-4\delta_K)s$ for $j=K$, then $A$ satisfies the conclusion of Theorem~\ref{unconditional-key-agreement-concrete:thm:chain}.
\end{lemma}

\begin{proof}
Theorem~\ref{unconditional-key-agreement-concrete:thm:chain} allows any number of gates, and its proof does not use conditions (ii) and (iii) of Definition~\ref{unconditional-key-agreement-concrete:def:wiring}. Compute $A$ by two universal circuits, that is, graphs on which every function of their inputs is computable. The first reads $J$ and outputs the index of the subfunction, which has $|J|-s$ bits. The second reads this index and the other inputs. Let these circuits be the intervals $K-1$ and $K$, and let $V_K$ consist of $J$ and the first circuit. Then all $L_j$ are empty, and $h_K\ge(1-\delta_K)|J|-(|J|-s)\ge(1-4\delta_K)s$. For $j<K$ the set $X_j$ is empty and $I_j$ contains all inputs outside $J$, so $h_j\ge q/2$.
\end{proof}

In case~(ii) of Lemma~\ref{unconditional-key-agreement-concrete:lem:reduce}, we color the reduced circuit graph using Theorem~\ref{thm:local-cut}. Fix reals $0=\vartheta_0<\vartheta_1<\dots<\vartheta_Q$ ($Q\ge1$), $0<\alpha_j\le 2c/27$, and $\beta_j\ge0$ for $1\le j\le K$. Put
\begin{gather}
\gamma_j=\frac{4c}3-\frac{27\alpha_j}2,\qquad\varphi_j=(1+\mu_0)\varphi+10\alpha_j,\qquad B_0=\frac{3S^++17q'+3}6,\notag\\
\Theta_0=\frac{\Lambda B_0}{\vartheta_Q}\min\Bigl(\frac14,\ 2\exp\Bigl(-1-\frac{\vartheta_Q^2}{2\Lambda B_0}\Bigr)\Bigr)+\frac{\delta^*}2\sqrt{6\Lambda q'}+Q\sum_{j=1}^K\frac\Lambda{\alpha_j}\exp(-1-\beta_j),\label{eq:theta-local}\\
\Theta_{j,k}=\Theta_0+\frac{\Lambda\beta_j}{2\alpha_j}+\vartheta_k\ind{K-j\text{ is odd}}-\vartheta_{k-1}\ind{K-j\text{ is even}}+\log S.\notag
\end{gather}
For given times, let $u_j$ be the number of inputs that no gate in $P_j$ reads.

\begin{proposition}\label{prop:colour-local}
Consider a circuit graph of size $S$ that satisfies Lemma~\ref{unconditional-key-agreement-concrete:lem:reduce}\textup{(ii)} with $s=S^+-S$, and $Q$ choices of the times. There are a coloring and an index $k\in\{1,\dots,Q\}$ such that, for the $k$-th choice and $1\le j\le K$,
\begin{multline*}
2h_j\ge(1-\delta_j)(q'+u_{j+1})-(24\alpha_j+\mu_0)u_{j+1}-2c(S^+-q'+u_K)\\
+\gamma_j(S^+-\tau_j-u_j+u_K)-\varphi_j(\tau_j-\tau_{j-1})-\Theta_{j,k}-\Bigl(1+\frac{\delta^*}2\Bigr)\mu_0q'.
\end{multline*}
\end{proposition}

\begin{proof}
Form the graphs $\widehat G$ and $G=(V,E)$ of Section~\ref{unconditional-key-agreement-concrete:sec:kernel} from the reduced circuit graph. The right-hand side is non-increasing in $S^+$ (since $0<\gamma_j<2c$), so we may assume that there are exactly $S^+$ gates, and then $G$ has $N=2(S^+-q'+u_K+1)$ vertices and $3N/2$ edges. The appended gates belong to no interval.

Order the gates and fan-out vertices by time, with each gate after the fan-out vertices of the same time, and put the root last. The path of every edge of $G$ then enters its later endpoint. We \emph{assign} to a vertex $v$ of $G$ the vertex $v$ itself, and the inner vertices and inputs of its loop and of its edges to later vertices. Let $a_v$ be the number of these inputs, and let $o_v$ be the number of edges from $v$ to later vertices minus the number of those to earlier vertices. Every vertex other than the root has an edge to a later vertex, and if there are three, then each path that enters the vertex has an inner fan-out vertex. So at most five gates are assigned to $v$, and one of the following holds:
\begin{equation}\label{eq:vertex-cases}
o_v=-1,\ a_v\le2;\qquad o_v=1,\ a_v\le4;\qquad o_v=3,\ 1\le a_v\le6 .
\end{equation}
A vertex with a loop is in the first case if it is the root, and otherwise in the second. Notice that $\sum_vo_v=0$ and $\sum_va_v=q'-u_K$.

\step{1}{the colors} Take the random vertex coloring $\mathrm{col}\colon V\to\signs$ of Theorem~\ref{thm:local-cut}. Give the color $\mathrm{col}(v)$ to everything assigned to $v$, and color the inputs that are not read arbitrarily. We will ultimately use either $\mathrm{col}$ or $-\mathrm{col}$, so for each $\varsigma\in\signs$ we bound $h_j$ when $V_j$ is the set of nodes of color $\varsigma$. In Steps~2 to~4, the choice of times, the stage index $j$, and the sign $\varsigma\in\signs$ are fixed. The root and the vertices of time greater than $\tau_j$ are \emph{late}, and an edge of $G$ is late if at least one of its endpoints is late.

\step{2}{the late edges} Exactly as in the counting of edges entering late gates, the number $n$ of late edges satisfies
\begin{equation}\label{eq:late-local}
n\ge2(S^+-\tau_j-u_j+u_K)-\log S .
\end{equation}
Indeed, each of the $2(S^+-\tau_j)$ edges of $\widehat G$ that enter late gates lies in the piece of a late edge. Such a piece contains two of them for each late inner gate (the only successor of its input), and at most one more unless its path enters late gates at both ends, in which case either the input at its inner fan-out vertex is read by no gate in $P_j$ or its inner gate is a sink of $P_j$. There are $u_j-u_K$ inputs in $\widehat G$ unread by $P_j$, at most $1+\log S$ sinks (by Definition~\ref{unconditional-key-agreement-concrete:def:wiring}(iii)), and the loop at the root is a further late edge.

\step{3}{the crossing wires} From each node in $X_j$ a path through fan-out vertices leads to a gate in $P_j$ of color $-\varsigma$, and these paths are edge-disjoint. Colors change only where a piece enters its later endpoint. Hence at least $|X_j|$ edges of $G$ are not late and have an earlier endpoint $v$ of color $\varsigma$ and a later endpoint $v'$ of color $-\varsigma$. For every edge $vv'\in E$ (including a loop $v=v'$), checking the four cases of $(\mathrm{col}(v),\mathrm{col}(v'))\in\signs^2$ gives the exact identity
\begin{equation}\label{eq:crossing-edge-local}
2\ind{\mathrm{col}(v)=\varsigma,\ \mathrm{col}(v')=-\varsigma}=\ind{\mathrm{col}(v)\ne\mathrm{col}(v')}+\varsigma\,\frac{\mathrm{col}(v)-\mathrm{col}(v')}2 .
\end{equation}
Split each edge's cut indicator equally between its two half-edges: for each $v\in V$, let $C_v$ be half the number of bichromatic edges incident to $v$ (counted with multiplicity, so $C_v\in\{0,\frac12,1,\frac32\}$), and let $C'_v$ be half the number of late bichromatic edges incident to $v$. Thus $C=\sum_{v\in V}C_v$ is the total number of bichromatic edges in $G$, and $\sum_{v\in V}C'_v$ is the number of late bichromatic edges in $G$. Define $o'_v$ like $o_v$, counting only late edges, so $\sum_{v\in V}o'_v=0$. Among the nodes assigned to $v$, let $a'_v$ be the number of inputs that $P_{j+1}$ does not read (so $\sum_va'_v=u_{j+1}-u_K$), and let $b'_v$ be the number of gates in the $j$-th interval (so $\sum_vb'_v=\tau_j-\tau_{j-1}$). Put
\begin{gather*}
D=\sum_va_v\mathrm{col}(v),\qquad O=\sum_v\bigl((1-\delta^*/2)a_v-o_v/2\bigr)\mathrm{col}(v),\\
z_v=(1-\delta_j)a'_v+\varphi b'_v,\qquad Y=\sum_vY_v,\qquad Y_v=C'_v+\varsigma\bigl(o'_v/2-z_v\bigr)\mathrm{col}(v).
\end{gather*}
Let $\widetilde D=D-\E D$ and $\widetilde O=O-\E O$ denote the centered variables. By Theorem~\ref{thm:local-cut}(a), $|\E D|=|\mu|\sum_va_v\le\mu_0q'$ and $|\E O|=|\mu|\bigl|(1-\delta^*/2)(q'-u_K)-\frac12\sum_vo_v\bigr|\le\mu_0q'$. Because $2|I_j|=q'+u_{j+1}+\varsigma\sum_v(a_v-a'_v)\mathrm{col}(v)$ and $2|L_j|=\tau_j-\tau_{j-1}+\varsigma\sum_vb'_v\mathrm{col}(v)$, summing~\eqref{eq:crossing-edge-local} over the $3N/2-n$ non-late edges yields
\begin{equation}\label{eq:decomposition-local}
2h_j\ge(1-\delta_j)(q'+u_{j+1})-\varphi(\tau_j-\tau_{j-1})-C+\varsigma\widetilde O-\frac{\delta^*}2|\widetilde D|+Y-\Bigl(1+\frac{\delta^*}2\Bigr)\mu_0q' .
\end{equation}
For the expectation of $C-Y$, there are $3N/2-n$ non-late edges, each cut with probability at most $\nu=2c/3$ by Theorem~\ref{thm:local-cut}(b), and $\sum_vo'_v=0$, so
\begin{equation}\label{eq:decomposition-mean-local}
\E(C-Y)=\E\Bigl(\sum_{e\text{ not late}}\ind{e\text{ bichromatic}}\Bigr)+\varsigma\mu\sum_vz_v\le cN-\frac{2c}3n+\mu_0\bigl(u_{j+1}+\varphi(\tau_j-\tau_{j-1})\bigr).
\end{equation}

\step{4}{the deviation of $Y$} For each $v\in V$, let $d'_v\in\{0,1,2,3\}$ be the number of late half-edges at $v$, so $|o'_v|\le d'_v$ and $\sum_vd'_v=2n$. The variable $Y_v$ is a function of $\{\mathrm{col}(u):\dist_G(u,v)\le1\}$. Since $C'_v\in[0,d'_v/2]$ and $\varsigma(o'_v/2-z_v)\mathrm{col}(v)\in[-|o'_v/2-z_v|,\,|o'_v/2-z_v|]$, the term $Y_v$ takes values in an interval of length at most
\[
L_v=\frac{d'_v}2+|o'_v-2z_v|\le\frac32d'_v+2z_v .
\]
Using $(A+B)^2\le2A^2+2B^2$, $d'_v\le3$, $a'_v\le6$, $b'_v\le5$, and $0\le z_v\le a'_v+\frac23b'_v$, we obtain
\[
L_v^2\le\frac92(d'_v)^2+8z_v^2\le\frac{27}2d'_v+8\Bigl(2(a'_v)^2+\frac89(b'_v)^2\Bigr)\le\frac{27}2d'_v+96a'_v+40b'_v .
\]
Summing over $v\in V$ gives $\frac14\sum_vL_v^2\le B$, where
\[
B=\frac{27}4n+24u_{j+1}+10(\tau_j-\tau_{j-1}).
\]
Applying Theorem~\ref{thm:local-cut}(c) to $-zY$ for any $z>0$ gives $\E\exp(z(\E Y-Y))\le\exp(z^2\Lambda B/2)$. Taking $z=2\alpha_j/\Lambda$ and using $y_+\le\exp(zy-1)/z$ for all $y\in\R$, the non-negative variable
\[
Z=\Bigl(\E Y-Y-\alpha_jB-\frac{\Lambda\beta_j}{2\alpha_j}\Bigr)_+
\]
satisfies $\E Z\le\frac\Lambda{2\alpha_j}\exp(-1-\beta_j)$ (for each $j$, each choice of times, and each $\varsigma\in\signs$).

\step{5}{choosing the coloring} In each case of~\eqref{eq:vertex-cases}, the coefficient $c_v=(1-\delta^*/2)a_v-o_v/2$ of $\mathrm{col}(v)$ in $O$ satisfies $c_v^2\le\frac14+\frac{10}3a_v$ (checked directly for $o_v=-1,a_v\le2$; $o_v=1,a_v\le4$; and $o_v=3,1\le a_v\le6$, with equality at $o_v=3,a_v=6$). Each term $c_v\mathrm{col}(v)$ lies in an interval of length $2|c_v|$, and $\frac14\sum_v(2|c_v|)^2=\sum_vc_v^2\le\frac N4+\frac{10}3(q'-u_K)\le\frac{3S^++17q'+3}6=B_0$. Similarly, $a_v\mathrm{col}(v)$ has interval length $2a_v$, and $\sum_va_v^2\le6\sum_va_v\le6q'$. By Theorem~\ref{thm:local-cut}(c), $\E\exp(\pm z\widetilde O)\le\exp(z^2\Lambda B_0/2)$, $\E\widetilde O^2\le\Lambda B_0$, and $\E\widetilde D^2\le6\Lambda q'$. Bounding $(|\widetilde O|-\vartheta_Q)_+$ either by $\widetilde O^2/(4\vartheta_Q)$ or by applying $y_+\le\exp(zy-1)/z$ with $z=\vartheta_Q/(\Lambda B_0)$ to $\pm\widetilde O-\vartheta_Q$ bounds its expectation by the first term of $\Theta_0$. By Jensen's inequality, $\E|\widetilde D|\le\sqrt{6\Lambda q'}$. Summing over all $j\in\{1,\dots,K\}$, both signs $\varsigma\in\signs$, and all $Q$ choices of times, the expectation of
\[
C+(|\widetilde O|-\vartheta_Q)_++\frac{\delta^*}2|\widetilde D|+\sum_{j,k,\varsigma}Z_{j,k,\varsigma}
\]
is at most $\E C+\Theta_0$. Fix an outcome of $\mathrm{col}$ attaining at most this expectation, and let $k\in\{1,\dots,Q\}$ be the largest index with $\vartheta_{k-1}\le|\widetilde O|$. Choose between $\mathrm{col}$ and $-\mathrm{col}$ so that $\varsigma\widetilde O\ge0$ for $j=K$ (and hence whenever $K-j$ is even), and $\varsigma\widetilde O\le0$ whenever $K-j$ is odd. Combining~\eqref{eq:decomposition-local} and~\eqref{eq:decomposition-mean-local} with $Z_{j,k,\varsigma}$ yields, for every $j\in\{1,\dots,K\}$,
\[
2h_j\ge(1-\delta_j)(q'+u_{j+1})-(24\alpha_j+\mu_0)u_{j+1}-cN+\frac{\gamma_j}2n-\varphi_j(\tau_j-\tau_{j-1})-\Theta_{j,k}+\log S-\Bigl(1+\frac{\delta^*}2\Bigr)\mu_0q'.
\]
Finally, $cN=2c(S^+-q'+u_K)+2c$ and $\frac{\gamma_j}2n\ge\gamma_j(S^+-\tau_j-u_j+u_K)-\frac{\gamma_j}2\log S$ by~\eqref{eq:late-local}. Because $2c<0.25$, $\gamma_j\le\frac{4c}3<0.17$, and $S>q'\ge2$, we have $2c+\frac{\gamma_j}2\log S\le\log S$, completing the proof.
\end{proof}

\subsection{Choosing the times}

Define
\begin{equation}\label{eq:xi-local}
\Xi_{j,k}=q-2c(S^+-q)+\gamma_j(S^+-S)-\Theta_{j,k}-\log S-2-\Bigl(1+\frac{\delta^*}2\Bigr)\mu_0q' .
\end{equation}

\begin{theorem}[security criterion]\label{thm:criterion-local}
Let the parameters, $S$, $S^+$, $c$, $\mu_0$, $\Lambda$, and $\vartheta_k,\alpha_j,\beta_j$ be as above, with $\delta_j\le1/20$, $S>q'$, $0<\alpha_j\le 2c/27$, $\delta_j+24\alpha_j+\mu_0+2c-\gamma_j\le1/2$, and $0<\gamma_j\le0.26\varphi_j\le0.2$. Let $E_1,\dots,E_K$ satisfy
\begin{equation}\label{eq:entropy-local}
H_j+\ell_0+52+\Delta_j+s_{j+1}+\frac{\delta_jq}2\le E_j\le\frac q2,\qquad\frac{E_K-\delta_Kq/2}{1-4\delta_K}\le S^+-S\le\frac q{10}.
\end{equation}
Suppose that for $1\le k\le Q$ there are reals $0=y_{K+1}=y_K\le y_{K-1}\le\dots\le y_0$, depending on $k$, such that $y_0\ge S+0.26q'$ and
\begin{equation}\label{eq:criterion-local}
\varphi_j(y_{j-1}-y_j)\le\Xi_{j,k}+\gamma_jy_j-2E_j,\qquad2E_j\le\Xi_{j,k}+\gamma_j\min(y_{j+1},S)\qquad(1\le j\le K).
\end{equation}
Then in the protocol, every Boolean circuit with fewer than $S$ gates satisfies (Unpredictability) and (Indistinguishability) with advantage $\varepsilon+2\varepsilon^{\mathrm{id}}$, where $\varepsilon$ is given by~\eqref{unconditional-key-agreement-concrete:eq:advantage} and $\varepsilon^{\mathrm{id}}$ by~\eqref{unconditional-key-agreement-concrete:eq:eps-id}.
\end{theorem}

\begin{proof}
We first show that for uniform $(\omega,\msgs)$, every function $A(\omega,\msgs,\mathbf k)$ computable on a circuit graph of size $S$ satisfies the conclusion of Theorem~\ref{unconditional-key-agreement-concrete:thm:chain}. By Lemmas~\ref{unconditional-key-agreement-concrete:lem:reduce} and~\ref{unconditional-key-agreement-concrete:lem:few-subfunctions} we may assume that Proposition~\ref{prop:colour-local} applies. For each $k$ define $n_j=S-\tau_j$ by downward induction: $n_{K+1}=n_K=0$ and
\[
n_{j-1}=\min\bigl(S,\ \max(n_j,\lceil y_{j-1}-0.26u_j\rceil)\bigr)\qquad(j=K,\dots,1).
\]
This is well-defined because $u_j$ depends only on $n_j$, and $y_0\ge S+0.26q'\ge S+0.26u_1$ gives $n_0=S$. Take the coloring and index $k$ from Proposition~\ref{prop:colour-local}. Using $q'\ge q$, $u_K\le u_{j+1}$, and $\delta_j+24\alpha_j+\mu_0+2c-\gamma_j\le1/2$, we obtain
\begin{equation}\label{eq:surplus-times-local}
2h_j+\delta_jq\ge\Xi_{j,k}+\log S+2+\gamma_j(n_j-u_j)+u_{j+1}/2-\varphi_j(n_{j-1}-n_j).
\end{equation}
Because $0<\gamma_j\le0.26\varphi_j\le0.2$, two cases arise:
\begin{itemize}
\item If $n_{j-1}>n_j$, then $n_j<S$ implies $n_j\ge y_j-0.26u_{j+1}$ and $n_{j-1}<y_{j-1}-0.26u_j+1$. The right-hand side of~\eqref{eq:surplus-times-local} is therefore at least $\Xi_{j,k}+\gamma_jy_j-\varphi_j(y_{j-1}-y_j)\ge2E_j$ (using $0.26(\gamma_j+\varphi_j)\le0.26\cdot0.2+0.2<1/2$, $\gamma_j\le0.26\varphi_j$, and $\varphi_j\le10/13<1$, so $\log S+2-\varphi_j>0$).
\item If $n_{j-1}=n_j$, there are $2(n_j-n_{j+1})$ edges entering the gates of $P_{j+1}\setminus P_j$, and each gate of $P_{j+1}\setminus P_j$ that is not a sink of $P_{j+1}$ is the tail of at least one of them. Hence $u_j-u_{j+1}\le n_j-n_{j+1}+\log S+1$, so the right-hand side of~\eqref{eq:surplus-times-local} is at least $\Xi_{j,k}+\gamma_jn_{j+1}+0.3u_{j+1}\ge\Xi_{j,k}+\gamma_j\min(y_{j+1},S)\ge2E_j$.
\end{itemize}
Thus~\eqref{unconditional-key-agreement-concrete:eq:surplus} holds for all $1\le j\le K$, and Theorem~\ref{unconditional-key-agreement-concrete:thm:chain} and Lemma~\ref{unconditional-key-agreement-concrete:lem:normal} give Indistinguishability with advantage $\varepsilon$ under uniform $(\omega,\msgs)$. For Unpredictability, if a circuit $A(\omega,\msgs)$ guesses the $i$-th bit of $\sigma_K$, then $\ind{A(\omega,\msgs)=\mathbf k_i}$ is computable on the same circuit graph and equals $1$ with probability $1/2$ for uniform $\mathbf k$. Transferring from uniform $(\omega,\msgs)$ to the real protocol transcript adds at most $2\varepsilon^{\mathrm{id}}$ by Lemma~\ref{unconditional-key-agreement-concrete:lem:uniform}.
\end{proof}


\section{Explicit parameters and proof of the Main Theorem}\label{sec:params}

We now instantiate Construction~\ref{unconditional-key-agreement-concrete:con:protocol} to obtain the explicit protocol $\Pi_{527000}$ and prove Theorem~\ref{thm:main} (Claims 0 and 1). Put $l=527{,}000$ and $\rho=12957/10000=1.2957$.

\subsection{Specification of $\Pi_{527000}$}
Take the single-formula base code of Corollary~\ref{cor:single-formula} with $r=255{,}000$, fixing the canonical left-caterpillar rooted binary tree whose root's left child is the left-nested caterpillar on the $r-3=254{,}997$ coordinate leaves $z_0,z_1,\dots,z_{r-4}$ (evaluating $(((\cdots(z_0\text{-leaf})\cdots)\text{ AND }z_{r-5}\text{-leaf})\text{ AND }z_{r-4}\text{-leaf})$ with bit additions at each non-root vertex as in Definition~\ref{unconditional-key-agreement-concrete:def:block}) and whose right child is the single coordinate leaf $z_{r-3}$ (in the format of \texttt{code/protocol}, \texttt{sums = []} and \texttt{formulas = [[[0, 1, ..., 254996], [254997]]]}). Thus $n_{\mathrm f}=1$, $n_{\mathrm s}=0$, $n_\wedge=254{,}997$, $b=509{,}995$, and $\Upsilon=0$. Set
\begin{gather*}
\lambda=255{,}000,\qquad g=0,\qquad c_0=0,\qquad a=255{,}000,\qquad L=\lambda b=130{,}048{,}725{,}000,\\
\mathcal Y=\bits^4\quad(16\text{ classes in lexicographical order }0000,0001,\dots,1111;\ e_{\max}=4),\\
\text{labels }(00,01,10,11)\text{ per class}\quad(K=64),\\
\theta=2,\qquad W=l=527{,}000,\qquad\kappa=0,\qquad d_0=1,\qquad k_1=64 .
\end{gather*}
In every stage $j\in\{1,\dots,64\}$, set
\[
\mu_j=1,\qquad f_j=7,\qquad \eta_j=l+70=527{,}070,\qquad C_j=3^{332500},\qquad w_j=m_j=v_j=2\cdot3^{14}=9{,}565{,}938 .
\]
All finite fields $\F_{2^m}$ (for $w_j,m_j,v_j$) are represented modulo the trinomial $X^m+X^{m/2}+1$ in the standard polynomial $\F_2$-basis $1,X,X^2,\dots,X^{m-1}$. This trinomial is irreducible over $\F_2$ because $m=2\cdot3^{14}$ and $2$ is a primitive root modulo every power of $3$ (indeed $X^m+X^{m/2}+1=\Phi_{3^{15}}(X)$ is the $3^{15}$-th cyclotomic polynomial, whose degree $\phi(3^{15})=2\cdot3^{14}$ equals the multiplicative order of $2$ modulo $3^{15}$). By~\eqref{unconditional-key-agreement-concrete:eq:seed-length}, $\ell^{\mathrm{mask}}_j=2(255{,}000+4)+2=510{,}010$, $\ell^{\mathrm{samp}}_j=510{,}010+m=10{,}075{,}948$, $\ell_0=39{,}283{,}772$, $\ell_{63}=29{,}207{,}952$, and $\ell_{64}=128$.

Let $\Gamma$ be the largest positive integer such that the exact size~\eqref{unconditional-key-agreement-concrete:eq:size} of Lemma~\ref{unconditional-key-agreement-concrete:lem:size} satisfies $\size(\Gamma)\le2^{527000}$.

\subsection{Exact verification of Claims 0 and 1}
The script \texttt{code/protocol/check\_protocol.py} computes $\Gamma$ (which has bit length $271{,}958$, giving $q=2^{255004}\Gamma L$ of bit length $526{,}998$) and verifies every required inequality in exact integer and rational arithmetic (\texttt{int} and \texttt{fractions.Fraction}, with zero floating-point arithmetic in any assertion):

\step{1}{Claim 0 (correctness and size)} By Lemma~\ref{unconditional-key-agreement-concrete:lem:correct}, $K_A=K_B$ for all coin assignments. By Lemma~\ref{unconditional-key-agreement-concrete:lem:size} and the shared exact node counter \texttt{code/protocol/parameters.py} (independently tested against explicitly built Boolean circuits in \texttt{code/protocol/test\_circuit.py}, including a single-formula, $\theta=2$, $\kappa=0$, cyclotomic-trinomial $X^{18}+X^9+1$ instance), the exact size of $\Pi_{527000}$ satisfies $\size(\Gamma)\le2^{527000}<\size(\Gamma+1)$, with
\[
\frac{\size(\Gamma)}q\approx4.000096080\qquad(\text{Alice: }2.500049020q,\quad\text{Bob: }1.500047060q).
\]
All conditions of Definition~\ref{unconditional-key-agreement-concrete:def:valid} hold: $2^{e_{\max}}\Gamma\le2^W$, $w_j\ge\max(\ell^{\mathrm{mask}}_j,W-e_j)$, $C_j=3^{332500}>2^l\ge3^{332499}$, $d_j\gcd(2C_j/3,m_j)=d_jm\le2C_j/3$, $v_j+\ell_j\le7m_j$, and $0\le\eta_j\le m_j$.

\step{2}{advantage bound} Put $\chi=\lambda+r=510{,}000$ and $\nu_{\mathrm{samp}}=2^{50}l$ in~\eqref{unconditional-key-agreement-concrete:eq:H}--\eqref{unconditional-key-agreement-concrete:eq:eps}. For $\theta=2$, $\Psi_1(x)=\nu_{\mathrm{samp}}-x$, so $\operatorname{tail}^-(\nu_{\mathrm{samp}},x)=\nu_{\mathrm{samp}}/(\nu_{\mathrm{samp}}+(\nu_{\mathrm{samp}}-x)^2)$ whenever $x<\nu_{\mathrm{samp}}$. Splitting the sum over $k\ge1$ in~\eqref{unconditional-key-agreement-concrete:eq:eps} at $k=l$ bounds it by $\operatorname{tail}^-(\nu_{\mathrm{samp}},(T_j+l)/\chi)+2^{-l}$. Moreover $\varepsilon^{\mathrm{ov}}_j=0$ (as $\mu_j=1$), $\varepsilon'_j=6C_j2^{-l-70}<18\cdot2^{-70}$, and $84\cdot2^{T_j}\varepsilon''_j<2^{-100}$. Evaluating~\eqref{unconditional-key-agreement-concrete:eq:advantage} and~\eqref{unconditional-key-agreement-concrete:eq:eps-id} gives
\[
\varepsilon+2\varepsilon^{\mathrm{id}}<1.65\cdot10^{-13}<2^{-40}\approx9.09\cdot10^{-13}.
\]

\step{3}{security criterion (Claim 1)} Let $S=\lceil(12957/10000)\cdot2^{527000}\rceil$. Exact integer cross-multiplication verifies $S>q'$ and $S\le\frac{518293}{100000}q$ (with $S/q\approx5.182924491$). By Corollary~\ref{cor:single-formula} ($\Upsilon=0$) and Corollary~\ref{cor:M-bound} ($k_0\le4\implies\log M(k_0,\chi)<2$), exact integer checks confirm $\delta_j\le2^{-254990}$ and
\[
\frac{H_j+\ell_0+52+\Delta_j+s_{j+1}+\delta_jq/2}q\le\frac2L+5\cdot10^{-15}\le10^{-10}=\bar E .
\]
Set $E_j=\bar Eq$, $S_1=10^{-9}$, $S^+=S+\lceil S_1q\rceil$, $Q=1$, $\vartheta_1=10^{-10}q$, $\alpha_j=10^{-12}$, and $\beta_j=100$. Because $\Lambda=2^{526206}$ and $q>2^{526997}$, every term of $\Theta_0/q$, $\Lambda\beta_j/(2\alpha_jq)$, and $(2\log S+2)/q$ is strictly below $10^{-15}$ (checked by exact integer shifts without floating-point approximations). Hence $\Xi_{j,1}\ge\bar\Xi q$ with $\bar\Xi>5.58\cdot10^{-6}$, and the downward induction $y_j=\bar y_jq$ produces $\bar y_0\approx31.77>5.4430>S/q+0.26q'/q$ while satisfying both inequalities of~\eqref{eq:criterion-local} at every stage $j=1,\dots,64$. Theorem~\ref{thm:criterion-local} therefore establishes Claim 1 and completes the proof of Theorem~\ref{thm:main}.\qed


\section{Three gates hold at most two bits}\label{sec:smallest-subfunctions}
We come to the proof of Lemma~\ref{unconditional-key-agreement-concrete:lem:subfunctions}: a circuit with $D$ gates and $w$ outputs has at most $2^{2D/3+w}$ subfunctions. Intuitively, a gate can take in a parameter by XOR or by AND. Two XORs in a row hold no more than one, and an AND with a parameter can erase everything before it. These limitations mean that a circuit can hold many bits only if it spends a third of its gates on joining wires together.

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




\section{Local rule on the cubic tree, transfer lemma, and concentration}\label{sec:tree-cut}
This section proves Theorem~\ref{thm:local-cut}. We first prove the covering-map Transfer Lemma (Section~\ref{sec:transfer}) and an elementary chromatic-number sub-Gaussian concentration bound (Section~\ref{sec:chrom-conc}), and then define and certify the local rule on the infinite cubic tree $\Tree$ (Sections~\ref{sec:rule-def}--\ref{sec:rule-comp}).

\subsection{Covering maps, local rules, and the Transfer Lemma}\label{sec:transfer}
Every edge of a finite cubic multigraph $G=(V,E)$, including a loop, consists of two \emph{half-edges} and has two orientations, called \emph{arcs}. A \emph{covering map} $\pi\colon\widetilde G\to G$ maps vertices onto vertices and half-edges to half-edges, maps the two halves of each edge to the two halves of an edge, and maps the half-edges at each vertex bijectively to those at its image. The preimages of a vertex or edge are its \emph{lifts}. Every connected cubic multigraph $G$ has a universal covering map $\pi\colon\Tree\to G$ from the infinite cubic tree $\Tree$. Its \emph{deck transformations}—the automorphisms $\gamma$ of $\Tree$ satisfying $\pi\gamma=\pi$—act transitively on the lifts of each vertex and of each edge. Moreover, $\pi$ is $1$-Lipschitz: $\dist_G(\pi(u),\pi(v))\le\dist_\Tree(u,v)$.

\begin{definition}[local rule]\label{def:local-rule}
Assign independent standard Gaussian variables to the vertices and arcs of $\Tree$. A \emph{local rule of radius $R$} is a Borel measurable map from such assignments to colorings $\mathrm{col}\colon V(\Tree)\to\signs$ that commutes with all automorphisms of $\Tree$, and for which $\mathrm{col}(v)$ depends only on the variables at the vertices within distance $R$ of $v$ and at the arcs that leave these vertices. Its \emph{cut probability} is $\Pr[\mathrm{col}(u)\ne\mathrm{col}(v)]$ for an edge $uv$, and its \emph{bias} is $|\Pr[\mathrm{col}(v)=1]-1/2|$.
\end{definition}

\begin{lemma}[Transfer Lemma]\label{lem:transfer}
Let $\mathrm{col}$ be a local rule of radius $R$ on $\Tree$ with cut probability $\nu$, let $G=(V,E)$ be a cubic multigraph, and let $U_w$, $w\in V$, be independent random variables uniform in $(0,1)$. There is a random coloring $\mathrm{col}'\colon V\to\signs$ with the following properties.
\begin{enumerate}[label=\textup{(\alph*)}]
\item For every $w\in V$, $\mathrm{col}'(w)$ has the same distribution as the color of a vertex under $\mathrm{col}$.
\item For every edge $e=uv\in E$, $\Pr[\mathrm{col}'(u)\ne\mathrm{col}'(v)]\le\nu$.
\item For every $w\in V$, $\mathrm{col}'(w)$ is a function of $\{U_{w'}:\dist_G(w,w')\le R\}$.
\end{enumerate}
\end{lemma}

\begin{proof}
Applying the construction independently to each connected component, we may assume that $G$ is connected. Let $\pi\colon\Tree\to G$ be the universal covering map, and list the vertices of $G$ as $w_1,\dots,w_N$. Take independent standard Gaussian variables $\xi$ on the vertices and arcs of $\Tree$, independent of $(U_w)_{w\in V}$, and let $\xi_i$ be the subfamily consisting of the variables at the lifts of $w_i$ and at the arcs that leave these lifts. Define $\bits$-valued functions $f_i(v)$ of $U_{w_1},\dots,U_{w_i},\xi_{i+1},\dots,\xi_N$, for $v\in V(\Tree)$ and $0\le i\le N$, by
\[
f_0(v)=\ind{\mathrm{col}(v)=1},\qquad p_i(v)=\E_{\xi_i}[f_{i-1}(v)],\qquad f_i(v)=\ind{U_{w_i}<p_i(v)},
\]
where $\E_{\xi_i}$ denotes expectation over $\xi_i$ alone with all other variables held fixed. Holding all variables other than $U_{w_i}$ and $\xi_i$ fixed, we have for all $u,v\in V(\Tree)$,
\[
\E_{U_{w_i}}[f_i(v)]=p_i(v)=\E_{\xi_i}[f_{i-1}(v)],\qquad
\E_{U_{w_i}}\bigl[|f_i(u)-f_i(v)|\bigr]=|p_i(u)-p_i(v)|\le\E_{\xi_i}\bigl[|f_{i-1}(u)-f_{i-1}(v)|\bigr].
\]
Taking full expectations and inducting on $i=1,\dots,N$ yields $\E[f_N(v)]=\E[f_0(v)]$ and $\Pr[f_N(u)\ne f_N(v)]\le\nu$ for every edge $uv$ of $\Tree$.

If $\dist_G(w_i,\pi(v))>R$, then every lift of $w_i$ lies at distance greater than $R$ from $v$ in $\Tree$, so $f_0(v)$ does not depend on $\xi_i$; by induction on $j<i$, $f_{i-1}(v)$ does not depend on $\xi_i$, whence $p_i(v)=f_{i-1}(v)\in\bits$. Since $U_{w_i}\in(0,1)$ strictly, $f_i(v)=\ind{U_{w_i}<f_{i-1}(v)}=f_{i-1}(v)$, so $f_N(v)$ depends only on $\{U_{w_i}:\dist_G(w_i,\pi(v))\le R\}$.

Finally, let $\gamma$ be a deck transformation of $\pi$. It permutes the variables within each family $\xi_i$, preserving the distribution of $\xi_i$. Therefore the equivariance identity
\[
f_i(\gamma v)(U,\gamma\xi)=f_i(v)(U,\xi),
\]
which holds for $i=0$ by Definition~\ref{def:local-rule}, holds for all $i=1,\dots,N$ by induction. Since $f_N$ does not depend on $\xi$, we obtain $f_N(\gamma v)=f_N(v)$. Because deck transformations act transitively on $\pi^{-1}(w)$, setting $\mathrm{col}'(\pi(v))=2f_N(v)-1$ gives a well-defined coloring on $V$ satisfying (a)--(c) (if $e$ is a loop then $\Pr[\mathrm{col}'(u)\ne\mathrm{col}'(v)]=0\le\nu$; every non-loop edge of $G$ lifts to an edge of $\Tree$).
\end{proof}

\subsection{Elementary chromatic-number sub-Gaussian concentration}\label{sec:chrom-conc}

\begin{lemma}[local sub-Gaussian concentration]\label{lem:chrom-conc}
Let $G=(V,E)$ be a cubic multigraph, let $(U_w)_{w\in V}$ be independent random variables, and suppose that for each $v\in V$ the random variable $F_v$ is a function of $\{U_w:\dist_G(w,v)\le R+1\}$ taking values in an interval $[a_v,a_v+l_v]$ of length $l_v\ge0$. Put $M=3\cdot2^{2R+2}$ and $F=\sum_{v\in V}F_v$. Then
\[
\E\exp(F-\E F)\le\exp\Bigl(\frac M8\sum_{v\in V}l_v^2\Bigr)\qquad\text{and}\qquad\Var F\le\frac M4\sum_{v\in V}l_v^2 .
\]
\end{lemma}

\begin{proof}
Define an undirected dependency graph $H$ on $V$ in which distinct vertices $u,v$ are adjacent if and only if $\dist_G(u,v)\le 2R+2$. In a cubic multigraph, the closed ball of radius $d=2R+2$ around any vertex $v$ contains at most $1+3(1+2+\dots+2^{d-1})=3\cdot2^d-2$ vertices, so every vertex of $H$ has degree at most $3\cdot2^d-3<M$. By greedy coloring, $V$ partitions into $M$ independent sets $I_1,\dots,I_M$ of $H$. For each $m$, the balls $\{w:\dist_G(w,v)\le R+1\}$ for $v\in I_m$ are pairwise disjoint, so the variables $\{F_v:v\in I_m\}$ are mutually independent.

Let $S_m=\sum_{v\in I_m}(F_v-\E F_v)$ and $W_m=\sum_{v\in I_m}l_v^2$, and set $W=\sum_{m=1}^MW_m=\sum_{v\in V}l_v^2$. If $W=0$, then $F=\E F$ identically and both bounds hold. Otherwise let $\mathcal M=\{m:W_m>0\}$ and $A=\sum_{m\in\mathcal M}\sqrt{W_m}>0$. By Cauchy--Schwarz, $A^2\le|\mathcal M|\sum_{m\in\mathcal M}W_m\le MW$. Set $p_m=\sqrt{W_m}/A$ for $m\in\mathcal M$, so $\sum_{m\in\mathcal M}p_m=1$, and note that $S_m=0$ for $m\notin\mathcal M$. Hence $F-\E F=\sum_{m\in\mathcal M}p_m(S_m/p_m)$. By convexity of $\exp$ (Jensen's inequality) and Hoeffding's lemma~\cite{Hoe63} applied to the independent summands of each $S_m$,
\[
\E\exp(F-\E F)\le\sum_{m\in\mathcal M}p_m\E\exp\Bigl(\frac{S_m}{p_m}\Bigr)=\sum_{m\in\mathcal M}p_m\prod_{v\in I_m}\E\exp\Bigl(\frac{F_v-\E F_v}{p_m}\Bigr)\le\sum_{m\in\mathcal M}p_m\exp\Bigl(\frac{W_m}{8p_m^2}\Bigr)=\exp\Bigl(\frac{A^2}8\Bigr)\le\exp\Bigl(\frac{MW}8\Bigr).
\]
Replacing $F_v$ by $tF_v$ (interval length $|t|l_v$) gives $\E\exp(t(F-\E F))\le\exp(t^2MW/8)$ for all $t\in\R$. Comparing the $t^2$ coefficients as $t\to0$ (valid since $F$ is bounded) yields $\Var F\le MW/4$.
\end{proof}

\subsection{The local rule on the infinite cubic tree}\label{sec:rule-def}
In this subsection and the next, $\phi_s$ is the density of a centered Gaussian of variance $s^2$, and
\[
\delta=\frac1{24},\qquad\tau=\frac1{16},\qquad\sigma=\frac1{12},\qquad\beta=\sqrt{\frac{1-\tau^2}2}.
\]
The construction has a sign parameter $\eta\in\signs$ and message bound $7$.

\paragraph{The field.} For an arc $e=(u,v)$ of $\Tree$, let $\bar e=(v,u)$, and let $e'$ and $e''$ be the two arcs other than $\bar e$ entering $u$. The \emph{branch} $\Tree_e$ is the component of $u$ after deleting the edge $uv$. Let $Z_v$ and $Z_e$ be independent standard Gaussians on the vertices and arcs of $\Tree$. For each arc $e$, form the series
\begin{equation}\label{eq:rule-series}
X_e=\tau\sum_{k\ge0}\beta^k\sum_{f\in A_k(e)}Z_f,\qquad\text{where}\quad A_0(e)=\{e\},\quad A_{k+1}(e)=A_k(e')\cup A_k(e'').
\end{equation}
Since $|A_k(e)|=2^k$ and $2\beta^2=1-\tau^2$, term $k$ has variance $\tau^2(1-\tau^2)^k$. The series converges in $L^2$ to a standard Gaussian satisfying
\begin{equation}\label{eq:rule-field}
X_e=\tau Z_e+\beta(X_{e'}+X_{e''}).
\end{equation}
At a vertex $v$ entered by arcs $e_1,e_2,e_3$, set $Y_v=X_{e_1}+X_{e_2}+X_{e_3}+\sigma Z_v$. Set the six positive thresholds
\[
(t_1,t_2,t_3,t_4,t_5,t_6)=\Bigl(\frac{3}{4},\,\frac{59}{50},\,\frac{77}{50},\,\frac{187}{100},\,\frac{217}{100},\,\frac{49}{20}\Bigr),
\]
put $t_0=0$, $t_{-k}=-t_k$ for $1\le k\le6$, and shift all $13$ endpoints by $-\eta s_0$ with $s_0=664/100000=0.00664$: let $\theta_j=t_j-\eta s_0$ for $-6\le j\le6$. These $13$ strictly increasing endpoints partition $\R$ into $14$ intervals,
\begin{align*}
I_{-7}&=(-\infty,\theta_{-6}],&\quad I_{-k}&=(\theta_{-k},\theta_{-k+1}]\quad(1\le k\le6),\\
I_k&=(\theta_{k-1},\theta_k]\quad(1\le k\le6),&\quad I_7&=(\theta_6,\infty).
\end{align*}
The \emph{label} $\ell(v)\in\mathcal L=\{-7,\dots,-1,1,\dots,7\}$ is the index of the interval containing $Y_v$.

\paragraph{The messages and colors.} A \emph{message} is an integer in $[-7,7]$. Put $\Psi_{\pm7}(a,b)=\pm7$, and for $l\in\mathcal L\setminus\{\pm7\}$ put
\[
\Psi_l(a,b)=\min\bigl(l_++a_++b_+,\,7\bigr)-\min\bigl((-l)_++(-a)_++(-b)_+,\,7\bigr).
\]
On each arc $e=(u,v)$, set $M^0_e=0$ and recursively
\begin{equation}\label{eq:rule-messages}
M^{k+1}_e=\Psi_{\ell(u)}\bigl(M^k_{e'},M^k_{e''}\bigr).
\end{equation}
For messages $a,b,c$, set $C_{\pm7}(a,b,c)=\pm1$, and for $l\in\mathcal L\setminus\{\pm7\}$ set $C_l(a,b,c)=1$ if at least two of the three integers
\[
a+\Psi_l(b,c),\qquad b+\Psi_l(a,c),\qquad c+\Psi_l(a,b)
\]
exceed $\eta/2$, and $C_l(a,b,c)=-1$ otherwise. Every $\Psi_l$ and $C_l$ is symmetric and non-decreasing in each argument, and satisfies $\Psi_{-l}(-a,-b)=-\Psi_l(a,b)$ and $C_{-l}(-a,-b,-c)=-C_l(a,b,c)$ upon negating $\eta$ (checked exhaustively in \texttt{code/tree\_cut/check.py}). For a vertex $v$ entered by arcs $e_1,e_2,e_3$, put
\[
\mathrm{col}_\eta(v)=C_{\ell(v)}\bigl(M^{701}_{e_1},M^{701}_{e_2},M^{701}_{e_3}\bigr).
\]
By induction on $k$, $M^k_{(u,v)}$ depends only on labels at vertices in $\Tree_{(u,v)}$ at distance at most $k$ from $v$, so $\mathrm{col}_\eta(v)$ depends only on labels within distance $701$ of $v$. Our finite-radius local rule $\mathrm{col}$ is obtained from $\mathrm{col}_1$ by truncating~\eqref{eq:rule-series} to $k<262{,}400$.

\subsection{Integral recursion, grid discretization, and certificate}\label{sec:rule-comp}

The \emph{variables of the branch} $\Tree_e$ are the Gaussians on its vertices and on the arcs leaving its vertices (including $Z_e$), which determine $X_e$. By~\eqref{eq:rule-field}, the labels in $\Tree_e$ depend only on $X_{\bar e}$ and the variables of $\Tree_e$ other than $Z_e$. Writing $\E_y$ for expectation over the variables of $\Tree_e$ when $y$ is substituted for $X_{\bar e}$, define for any non-negative function $h$ of finitely many labels in $\Tree_e$:
\begin{equation}\label{eq:rule-densities}
D_h(x,y)=\E\nolimits_y\bigl[h\cdot\phi_\tau\bigl(x-\beta(X_{e'}+X_{e''})\bigr)\bigr],\qquad
P_h(x,z)=\int\phi_\tau(y-\beta z)\,D_h(x,y)\,dy,
\end{equation}
and let $\lambda_l(s)=\int_{I_l}\phi_\sigma(w-s)\,dw$. Both $D_h$ and $P_h$ are linear in $h$ and reduce to $\phi_1(x)$ when $h\equiv1$.

\begin{lemma}\label{lem:rule-recursion}
Let $e=(u,v)$ be an arc, and let $h,\bar h,h',h''$ be non-negative functions of finitely many labels in $\Tree_e,\Tree_{\bar e},\Tree_{e'},\Tree_{e''}$ respectively. Then
\begin{equation}\label{eq:rule-edge}
\E[h\bar h]=\iint D_h(x,y)\,D_{\bar h}(y,x)\,dx\,dy.
\end{equation}
If $h=\ind{\ell(u)=l}\,h'h''$, then
\begin{equation}\label{eq:rule-vertex}
D_h(x,y)=\iint\phi_\tau\bigl(x-\beta(x'+x'')\bigr)\,\lambda_l(x'+x''+y)\,P_{h'}(x',x''+y)\,P_{h''}(x'',x'+y)\,dx'\,dx''.
\end{equation}
\end{lemma}

\begin{proof}
The branches $\Tree_e$ and $\Tree_{\bar e}$ have disjoint variable sets determining $X_e$ and $X_{\bar e}$, so $X_e$ and $X_{\bar e}$ are independent and the two sets remain independent given $(X_e,X_{\bar e})=(x,y)$, giving~\eqref{eq:rule-edge}. For~\eqref{eq:rule-vertex}, substitute $y$ for $X_{\bar e}$ and condition on $(X_{e'},X_{e''})=(x',x'')$, which has density $\phi_1(x')\phi_1(x'')$. Letting $f',f''$ be the reverses of $e',e''$, we have $Y_u=x'+x''+y+\sigma Z_u$, $X_{f'}=\tau Z_{f'}+\beta(x''+y)$, and $X_{f''}=\tau Z_{f''}+\beta(x'+y)$. The three factors of $h$ therefore depend on disjoint variable sets and are conditionally independent with expectations $\lambda_l(x'+x''+y)$, $P_{h'}(x',x''+y)/\phi_1(x')$, and $P_{h''}(x'',x'+y)/\phi_1(x'')$.
\end{proof}

\begin{lemma}[Poisson summation]\label{lem:poisson}
Let $p$ be the density of a Gaussian with variance $v>0$ and any mean, let $d>0$, and put $\theta=\exp(-2\pi^2v/d^2)$. Then
\[
\Bigl|\,d\sum_{n\in\Z}p(nd)-1\Bigr|\le\frac{2\theta}{1-\theta}.
\]
\end{lemma}

\begin{proof}
If $m$ is the mean, the Poisson summation formula gives $d\sum_np(nd)=\sum_{j\in\Z}\theta^{j^2}\cos(2\pi jm/d)$, and $\theta^{j^2}\le\theta^{|j|}$.
\end{proof}

\begin{lemma}\label{lem:rule-sums}
Let $\kappa=1-6\cdot10^{-8}$. The integral in~\eqref{eq:rule-densities} is at least $\kappa\delta$ times the sum of its integrand over $\delta\Z$, and each of the integrals in~\eqref{eq:rule-edge} and~\eqref{eq:rule-vertex} is at least $(\kappa\delta)^2$ times the sum of its integrand over $(\delta\Z)^2$.
\end{lemma}

\begin{proof}
For $r>0$ let $\mathcal G(r)$ be the set of functions $x\mapsto\int\exp(-r(x-m)^2/2)\,d\mu(m)$ for non-negative measures $\mu$. This class is closed under translations and non-negative combinations, and completing the square shows $\mathcal G(r)\cdot\mathcal G(r')\subseteq\mathcal G(r+r')$. From the definitions, $\lambda_l\in\mathcal G(1/\sigma^2)$, $D_h(\cdot,y),P_h(\cdot,z)\in\mathcal G(1/\tau^2)$, and $P_h(x,\cdot)\in\mathcal G(\beta^2/\tau^2)$. Writing $h$ as a finite sum of products $\ind{\ell(u)=l}h'h''$ and applying~\eqref{eq:rule-vertex} gives $D_h(x,\cdot)\in\mathcal G(1/\sigma^2+2\beta^2/\tau^2)$. Hence each of the three integrands, as a function of any single integration variable, belongs to $\mathcal G(r)$ with
\[
r=\frac{1+2\beta^2}{\tau^2}+\frac1{\sigma^2}=\frac{2-\tau^2}{\tau^2}+\frac1{\sigma^2}=511+144=655.
\]
As verified in \texttt{code/tree\_cut/check.py}, $\theta=\exp(-2\pi^2/(r\delta^2))$ satisfies $\kappa(1+2\theta/(1-\theta))\le1$. Applying Lemma~\ref{lem:poisson} to one variable at a time yields the claim.
\end{proof}

From now on, let $x,x',x'',y,z$ range over $\delta\Z$, $l$ over $\mathcal L=\{-7,\dots,-1,1,\dots,7\}$, and $a,b,m$ over $\{-7,\dots,7\}$. Given $p_k(x,z;m)\ge0$, define
\[
J_k(x,y;l,a,b)=(\kappa\delta)^2\sum_{x',x''}\phi_\tau\bigl(x-\beta(x'+x'')\bigr)\,\lambda_l(x'+x''+y)\,p_k(x',x''+y;a)\,p_k(x'',x'+y;b).
\]

\begin{lemma}[discrete certificate]\label{lem:rule-certificate}
Let $p_k(x,z;m)\ge0$ for $0\le k\le700$. Suppose that $\sum_mp_k(x,z;m)\le\phi_1(x)$ for all $k,x,z$, and that for all $m>-7$, $k<700$, and $x,z$ we have $p_0(x,z;m)=0$ and
\begin{equation}\label{eq:rule-step}
\sum_{a\ge m}p_{k+1}(x,z;a)\le\kappa\delta\sum_y\phi_\tau(y-\beta z)\sum_{l,a,b:\ \Psi_l(a,b)\ge m}J_k(x,y;l,a,b).
\end{equation}
Let $F\colon\signs^2\to\bits$ be non-decreasing in both arguments. Then for every edge $uv$ of $\Tree$,
\begin{multline}\label{eq:rule-final}
\E F\bigl(\mathrm{col}_\eta(u),\mathrm{col}_\eta(v)\bigr)\ge(\kappa\delta)^2\sum_{x,y}\ \sum_{l,a,b}\ \sum_{\bar l,\bar a,\bar b}J_{700}(x,y;l,a,b)\,J_{700}(y,x;\bar l,\bar a,\bar b)\\
\times F\Bigl(C_l\bigl(a,b,\Psi_{\bar l}(\bar a,\bar b)\bigr),\,C_{\bar l}\bigl(\bar a,\bar b,\Psi_l(a,b)\bigr)\Bigr).
\end{multline}
\end{lemma}

\begin{proof}
Define $L^k_e$ by~\eqref{eq:rule-messages} with $L^0_e=-7$. By monotonicity of $\Psi_l$, induction gives $L^k_e\le M^j_e$ for all $j\ge k$. Let $e=(u,v)$. We show by induction on $k$ that for all non-negative $f(m)$ and $g(l,a,b)$ non-decreasing in $m,a,b$,
\begin{align}
\sum_mp_k(x,z;m)\,f(m)&\le P_h(x,z)&&\text{for }h=f(L^k_e),\label{eq:rule-ind-p}\\
\sum_{l,a,b}J_k(x,y;l,a,b)\,g(l,a,b)&\le D_h(x,y)&&\text{for }h=g\bigl(\ell(u),L^k_{e'},L^k_{e''}\bigr).\label{eq:rule-ind-j}
\end{align}
By linearity it suffices for~\eqref{eq:rule-ind-p} to take $f=\ind{\cdot\ge m}$. The cases $m=-7$ and $k=0$ are immediate from the hypotheses; otherwise apply~\eqref{eq:rule-step} and~\eqref{eq:rule-ind-j} at $k-1$ with $g(l,a,b)=\ind{\Psi_l(a,b)\ge m}$, followed by Lemma~\ref{lem:rule-sums}. For~\eqref{eq:rule-ind-j}, expand $h$ over $(l,a,b)$, apply~\eqref{eq:rule-vertex} and Lemma~\ref{lem:rule-sums}, and apply~\eqref{eq:rule-ind-p} first to the sum over $a$ and then to the sum over $b$.

Finally, let $(l,a,b)=(\ell(u),L^{700}_{e'},L^{700}_{e''})$ and $(\bar l,\bar a,\bar b)$ be the corresponding triple for $\bar e$. The messages $M^{701}$ entering $u$ are at least $a,b$, and $L^{701}_{\bar e}=\Psi_{\bar l}(\bar a,\bar b)$, and likewise at $v$. By monotonicity of $C_l$ and $F$, applying~\eqref{eq:rule-edge}, Lemma~\ref{lem:rule-sums}, and~\eqref{eq:rule-ind-j} twice yields~\eqref{eq:rule-final}.
\end{proof}

\begin{proposition}\label{prop:tree-rule}
Truncating~\eqref{eq:rule-series} to $k<262{,}400$ turns $\mathrm{col}_1$ into a local rule $\mathrm{col}$ of radius at most $R=262{,}400+701=263{,}101$ on $\Tree$ with cut probability at most $\nu=0.0796815$ and bias $|\Pr[\mathrm{col}(u)=1]-1/2|\le0.0000440$ (hence $|\E[\mathrm{col}(u)]|\le\mu_0=0.0000880$).
\end{proposition}

\begin{proof}
Because every term on the right-hand sides of~\eqref{eq:rule-step} and~\eqref{eq:rule-final} is non-negative, rounding non-negative numbers down and omitting terms preserves valid lower bounds. The program \texttt{code/tree\_cut/run.sh} computes rational lower bounds for $\phi_1$, $\phi_\tau$, and $\lambda_l$ via power series with explicit remainder bounds, runs exact integer arithmetic sequentially (one process at a time, $\approx32\text{ MB}$ static arrays, $\approx46\text{ MB}$ peak RSS, and $\approx85\text{ s}$ runtime) with downward rounding in \texttt{sums.c} (retaining $|x|,|x'|,|x''|,|y|\le120\,\delta=5$, arguments of $\phi_\tau$ within $8.5\,\delta$, $|x'+x''+y|\le70\,\delta$, and intermediate label terms $\lambda_l\ge2^{30}/2^{63}$, and accelerating the bilinear sum over $(a,b)$ via an exact disjoint rectangle partition $\sum_{(a,b)\in R\times C}p_a*p_b=(\sum_{a\in R}p_a)*(\sum_{b\in C}p_b)$ checked by runtime assertions; for grid points $(x,z)$ with $|x|\le5$ outside $|x+z|\le70\,\delta$, $p_k(x,z;m)$ in Lemma~\ref{lem:rule-certificate} is set to the lower bound for $\phi_1(x)$ at $m=-7$ and $0$ for $m>-7$, and $p_k=0$ for $|x|>5$, which trivially satisfies all hypotheses of Lemma~\ref{lem:rule-certificate}), and evaluates~\eqref{eq:rule-final} for $F(s,s')=\ind{s=1}$ and $F(s,s')=\ind{s=s'=1}$ to certify
\begin{align*}
\Pr[\mathrm{col}_1(u)=1]&\ge 0.4999562,&\qquad\Pr[\mathrm{col}_1(u)=\mathrm{col}_1(v)=1]&\ge 0.4601537,\\
\Pr[\mathrm{col}_{-1}(u)=1]&\ge 0.4999671,&\Pr[\mathrm{col}_{-1}(u)=\mathrm{col}_{-1}(v)=1]&\ge 0.4601649.
\end{align*}
Negating $\eta$ and all Gaussians almost surely negates all labels (since $-\theta_j = -t_j + \eta s_0 = t_{-j} - (-\eta)s_0$), messages, and colors, so $\mathrm{col}_{-1}$ has the same distribution as $-\mathrm{col}_1$. Hence $\Pr[\mathrm{col}_1(u)\ne\mathrm{col}_1(v)]\le1-0.4601537-0.4601649=0.0796814$ and $|\Pr[\mathrm{col}_1(u)=1]-1/2|\le0.0000438$.

Restricting~\eqref{eq:rule-series} to $k<262{,}400$ makes each truncated $X_e$ depend only on arcs leaving vertices at distance at most $262{,}400$ from the head of $e$; since $\mathrm{col}_1(v)$ depends only on labels within distance $701$ of $v$, the truncated rule $\mathrm{col}$ has radius at most $R=262{,}400+701=263{,}101$. For each vertex $w$, the three omitted tails $\Delta X_{e_i}$ are independent centered Gaussians of variance $(1-\tau^2)^{262400}$, so $\Delta Y_w$ is a centered Gaussian of variance $v_{\mathrm{tail}}=3(1-\tau^2)^{262400}<3\exp(-262{,}400/256)=3e^{-1025}<2^{-1476}$. Conditional on the arc variables (which determine $Y_w-\sigma Z_w$ and $\Delta Y_w$ independently of $Z_w$), crossing any one of the $13$ label thresholds requires $\sigma Z_w$ to fall in an interval of length $|\Delta Y_w|$. Since $\phi_\sigma\le\frac1{\sigma\sqrt{2\pi}}=\frac{12}{\sqrt{2\pi}}<5$ and $\E|\Delta Y_w|<\sqrt{v_{\mathrm{tail}}}<2^{-738}$, each label $\ell(w)$ changes with probability at most $13\cdot5\cdot2^{-738}<2^{-731}$. For an edge $uv$, the union of the balls of radius $701$ around $u$ and $v$ contains $2(2^{702}-1)<2^{703}$ vertices, so $\Pr[\mathrm{col}(u)\ne\mathrm{col}_1(u)\text{ or }\mathrm{col}(v)\ne\mathrm{col}_1(v)]<2^{703-731}=2^{-28}<10^{-8}$. Adding $2^{-28}$ to the bounds above gives cut probability at most $0.0796814+2^{-28}<0.0796815=\nu$ and bias at most $0.0000438+2^{-28}<0.0000440$, so $|\E[\mathrm{col}(u)]|\le0.0000880=\mu_0$.
\end{proof}

\begin{proof}[Proof of Theorem~\ref{thm:local-cut}]
Apply Lemma~\ref{lem:transfer} to the local rule $\mathrm{col}$ of Proposition~\ref{prop:tree-rule}. This immediately gives parts (a) and~(b) of Theorem~\ref{thm:local-cut}. By Lemma~\ref{lem:transfer}(c), every function $F_v$ of $\{\mathrm{col}'(u):\dist_G(u,v)\le1\}$ depends only on $\{U_w:\dist_G(w,v)\le R+1\}$. Applying Lemma~\ref{lem:chrom-conc} with $M=3\cdot2^{2R+2}=3\cdot2^{526204}<2^{526206}=\Lambda$ gives part~(c).
\end{proof}

\begin{thebibliography}{MMMM00}\small\raggedright
\bibitem[BDKPPSY11]{BDKPPSY11} B.~Barak, Y.~Dodis, H.~Krawczyk, O.~Pereira, K.~Pietrzak, F.-X. Standaert and Y.~Yu. Leftover hash lemma, revisited. In \emph{CRYPTO 2011}, pages 1--20.
\bibitem[BGP12]{BGP12} I.~Benjamini, O.~Gurel-Gurevich and R.~Peled. On $k$-wise independent distributions and Boolean functions. arXiv:1201.3261, 2012.
\bibitem[Che10]{Che10} M.~Cheraghchi. Applications of derandomization theory in coding. PhD thesis, EPFL, 2010.
\bibitem[DPW14]{DPW14} Y.~Dodis, K.~Pietrzak and D.~Wichs. Key derivation without entropy waste. In \emph{EUROCRYPT 2014}, pages 93--110.
\bibitem[GUV09]{GUV09} V.~Guruswami, C.~Umans and S.~Vadhan. Unbalanced expanders and randomness extractors from Parvaresh--Vardy codes. \emph{Journal of the ACM} 56(4):20:1--20:34, 2009.
\bibitem[Hoe63]{Hoe63} W.~Hoeffding. Probability inequalities for sums of bounded random variables. \emph{Journal of the American Statistical Association} 58(301):13--30, 1963.
\bibitem[HT16]{HT16} M.~Hayashi and T.~Tsurumaru. More efficient privacy amplification with less random seeds via dual universal hash function. \emph{IEEE Transactions on Information Theory} 62(4):2213--2232, 2016.
\bibitem[KO63]{KO63} A.~Karatsuba and Yu.~Ofman. Multiplication of multidigit numbers on automata. \emph{Soviet Physics Doklady} 7:595--596, 1963.
\bibitem[Lu04]{Lu04} C.-J. Lu. Encryption against storage-bounded adversaries from on-line strong extractors. \emph{Journal of Cryptology} 17(1):27--42, 2004.
\bibitem[McD89]{McD89} C.~McDiarmid. On the method of bounded differences. In \emph{Surveys in Combinatorics 1989}, pages 148--188. Cambridge University Press, 1989.
\bibitem[Nec66]{Nec66} \'E.~I. Nechiporuk. On a Boolean function. \emph{Soviet Mathematics Doklady} 7(4):999--1000, 1966.
\bibitem[NZ96]{NZ96} N.~Nisan and D.~Zuckerman. Randomness is linear in space. \emph{Journal of Computer and System Sciences} 52(1):43--52, 1996.
\bibitem[PV05]{PV05} F.~Parvaresh and A.~Vardy. Correcting errors beyond the Guruswami--Sudan radius in polynomial time. In \emph{FOCS 2005}, pages 285--294.
\bibitem[Ran93]{Ran93} D.~Randall. Efficient generation of random nonsingular matrices. \emph{Random Structures and Algorithms} 4(1):111--118, 1993.
\bibitem[SU70]{SU70} R.~Sethi and J.~D. Ullman. The generation of optimal code for arithmetic expressions. \emph{Journal of the ACM} 17(4):715--728, 1970.
\bibitem[Vad04]{Vad04} S.~P. Vadhan. Constructing locally computable extractors and cryptosystems in the bounded-storage model. \emph{Journal of Cryptology} 17(1):43--77, 2004.
\bibitem[Wei91]{Wei91} V.~K. Wei. Generalized Hamming weights for linear codes. \emph{IEEE Transactions on Information Theory} 37(5):1412--1418, 1991.
\end{thebibliography}

\end{document}
