# Proof of the common protocol and security lemmas

This document reproduces the parts needed from Anthropic crypto note 000088, with original section numbers for reference. Textual cross-references in the source use symbolic labels. The model is Section 7, the protocol and node count are Sections 8–9, the extraction analysis is Section 10, the circuit normal form is Section 11 and the security chain is Section 12. We use the elementary subfunction bound with coefficient one below, adequate at our size. The reduced-graph observations at the end are from Section 13. We prove the replacement criterion separately in transfer.md. Unrelated historical examples, their computations, and proofs of stronger results we do not use are omitted.

For this particular instance see paired.md, spectral.md, tree.md and transfer.md. The full numerical checks are code/protocol/paired.py with code/protocol/expected/paired.txt and code/tree/check.py with its C integrator and code/tree/expected.txt. No other computational premise is needed. Logs are base two unless indicated.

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

\section{The model and the theorems}\label{sec:model}
All logarithms have base~$2$, bits are added modulo~$2$, and $\ip xy$ is the inner product. The notation $\ind S$ means the indicator of a statement $S$, and $x_+=\max(x,0)$. Integers are identified with their binary expansions, least significant bit first.

\begin{definition}[circuits]\label{def:circuit}
A \emph{Boolean circuit} is a sequence of gates. A gate applies any of the $16$ functions $\bits^2\to\bits$ to two \emph{wires}, each of which is an input, a constant or an earlier gate. Any wire can be an output. The \emph{size} of the circuit is its number of gates.
\end{definition}

\begin{definition}[key agreement]\label{def:protocol}\label{def:protocol-2}\label{def:protocol}
A \emph{protocol} is a single circuit whose inputs are uniform \emph{coins}. Each \emph{node} (coin or gate) is owned by Alice or by Bob, and two lists of wires carry their keys $K_A$ and $K_B$. A node is \emph{public} if a gate of the other party reads it or if it is a key wire of the other party, and the \emph{transcript} $T$ lists the values of the public nodes. The \emph{size} of the protocol is its number of nodes.
\end{definition}

A protocol has \emph{at most $r$ messages} if its nodes can be assigned to turns $0,1,2,\dots$, even for Alice and odd for Bob, in such a way that a gate reads only nodes of its own or earlier turns and only turns below $r$ have public nodes.

\begin{definition}[gap from a given size on]\label{def:gap}\label{def:gap-2}\label{def:gap}
A family $(\Pi_n)$ of protocols (Definition~\ref{def:protocol}) has \emph{gap $\rho$ from $n_0$ on at advantage $\eps$} if the following holds for every $n\ge n_0$. The size of $\Pi_n$ is at most $n$, the two keys always agree, and no Boolean circuit with fewer than $\rho n$ gates, given the transcript,
\begin{enumerate}[label=(\roman*)]
\item guesses a bit of the key with probability above $1/2+\eps$, or
\item accepts the key and an independent uniform string of the same length with probabilities that differ by more than~$\eps$.
\end{enumerate}
\end{definition}

A circuit \emph{satisfies (Unpredictability)} if it fails at~(i) for every bit of the key, and \emph{satisfies (Indistinguishability)} if it fails at~(ii).

\section{Specification}\label{sec:protocol}
We specify the protocol. It begins with Alice sending a public string $t$ and a seed $\sigma_0$. After each party has made its pass, $K$ stages follow. Most of the detail serves one of three purposes.
\begin{itemize}
\item \emph{Searching few stored symbols.} A party deals its symbols into piles called \emph{classes}. The dealing is done by a small network of \emph{switches} with secret settings, which routes one of a few neighboring rows to each place in a class.
\item \emph{Finding matches cheaply.} Since the parties' positions rarely agree and it would be wasteful to compare them row by row, the places of a class are grouped into \emph{buckets}. Within a bucket Alice uses at most four positions (one per stage that will visit it), whereas Bob runs through all positions in a secret order. When Alice names a position, Bob can name a place where he used it. The probability that she also used it there is $1/4$ or $1/2$. They then compare the settings along their two routes to that place and learn whether their symbols came from the same row.
\item \emph{Keeping the transcript uniform.} Some secrets follow from others that have been disclosed: Bob's order is an affine map, and the routes to different classes share switches. The parties track these dependencies. Rather than send anything that is already determined, they send fresh random bits, in which case that bucket does not contribute to the stage.
\end{itemize}

\subsection{The base code}\label{sec:block}
A \emph{position} is a vector $z\in\F_2^r$.

\begin{definition}[base code]\label{def:block}
A \emph{base code} is given by $n_{\mathrm f}\ge1$ rooted binary trees, the \emph{formulas}, with $n_\wedge$ inner vertices in all. Each formula has between $2$ and $r-2$ leaves, and each leaf is labeled with a linear form on $\F_2^r$. A \emph{block} $x$ consists of $b=2n_\wedge+1$ bits: a bit $x_0$, and a bit $x_w$ for each vertex $w$ that is not a root.

At a position $z$, the value of a leaf $w$ is its linear form at $z$ plus $x_w$. The value of an inner vertex $w$ is the product of the values of its two children, plus $x_w$ if $w$ is not a root. The \emph{code bit} $V(x,z)$ is $x_0$ plus the sum of the values of the roots. The \emph{codeword} of $x$ is the function $V(x,\cdot)$.
\end{definition}

The linear forms are taken from a list that extends the $r$ coordinates by $n_{\mathrm s}$ forms, each the sum of two earlier entries. Given their values, a code bit is computed with $3n_\wedge+n_{\mathrm f}$ gates. Our code for $r=10$, for example, has $n_\wedge=417$ and $n_{\mathrm f}=72$, so that the count is $1323$ gates for a code bit of a block of $835$ bits. Different blocks may have the same codeword; Section~\ref{sec:collisions} bounds the resulting loss of entropy.

A \emph{row} consists of $\lambda$ blocks and has $L=\lambda b$ bits. The bits of $t$ in the row $\varrho$ make up the string $t_\varrho$. The \emph{symbol} $V(t_\varrho,z)\in\F_2^\lambda$ of the row at position $z$ is the vector of the code bits of its blocks at $z$. Thus rows are encoded by the $\lambda$-fold interleaving of the base code.

\subsection{Classes, buckets and switches}\label{sec:layout}

\paragraph{Classes.} Let $\mathcal Y\subset\bits^*$ be a complete prefix code with at least two words; thus $\sum_{y\in\mathcal Y}2^{-|y|}=1$, where $|y|$ is the length of the word $y$. The words of $\mathcal Y$, ordered by non-increasing length, are the \emph{classes}. The largest of their lengths is denoted by $e_{\max}$. The switches will route a fraction $2^{-|y|}$ of the stored symbols to the class $y$. Let $\operatorname{sh}(y,y')\ge1$ be the index of the first letter in which distinct classes $y,y'$ differ.

\paragraph{Stages.} Each class has an ordered list of \emph{labels}. These are words of one or two bits that form a complete prefix code, such as $(00,01,10,11)$ or $(00,1,01)$. The stages, one for each class and each of its labels, are numbered class by class from $1$ to $K$. For stage $j$ we write $e_j$ for the length of its class, $e'_j$ for the length of its label, and $i_j\le3$ for the number of earlier stages of the same class.

\paragraph{Buckets.} Let $0\le g<r$, $c_0\ge0$ and $a=c_0+r-g$. We write a position as $z=(z',z'')$, where $z'$ has $g$ bits. A \emph{unit}, or \emph{segment of level} $0$, consists of $2^g$ rows, indexed by $\F_2^g$. A \emph{segment of level} $h\ge1$ consists of two segments of level $h-1$, called its \emph{halves} $0$ and $1$. A \emph{tile} is a segment of level $e_{\max}$, and a \emph{group} consists of $2^a$ tiles, indexed by $\F_2^a$. The public string consists of $\Gamma$ groups, which by these definitions are divided successively into tiles, units, rows and blocks. Its length is
\begin{equation}\label{eq:q}
q=2^{c_0+r+e_{\max}}\,\Gamma L.
\end{equation}
A \emph{bucket} $\beta$ of a class $y$ is given by a group and a number $k<2^{e_{\max}-|y|}$. It consists of the segments $I_{\beta,x}$ for $x\in\F_2^a$, where $I_{\beta,x}$ is the $k$-th segment of level $|y|$ in tile $x$ of the group. The buckets of each class partition the public string. We regard buckets as different when their classes differ. The buckets of stage $j$ are the $N_j=2^{e_{\max}-e_j}\Gamma$ buckets of its class, numbered group by group starting at $0$.

\paragraph{Switches.} A \emph{switch} is a pair $(y,I)$, where $y$ is a proper prefix of a class and $I$ is a segment of level $|y|+1$. A switch has the same \emph{level} as its segment. Each party $X\in\{A,B\}$ has a secret \emph{setting} $\mathsf{sw}^X(y,I)\in\F_2$ for every switch. The settings assign a unit $\mathsf{unit}^X(y,I)\subseteq I$ to each prefix $y$ of a class and each segment $I$ of level $|y|$. This unit is $I$ if the prefix is the empty word. A prefix $yk$ with last letter $k\in\bits$ is assigned the unit
\begin{equation}\label{eq:unit}
\mathsf{unit}^X(yk,I)=\mathsf{unit}^X\bigl(y,\ \text{half $\mathsf{sw}^X(y,I)+k$ of $I$}\bigr);
\end{equation}
see Figure~\ref{fig:switch}. A switch always passes one of its two units to $y0$ and the other to $y1$, with the result that every unit equals $\mathsf{unit}^X(y,I)$ for exactly one class $y$ and one segment $I$ of level $|y|$. The \emph{switch of the class $y$ on} a segment $I$ of level $h$, where $1\le h\le|y|$, is $(y_1\cdots y_{h-1},I)$. Two different classes $y,y'$ have the same switch on $I$ if and only if $h\le\operatorname{sh}(y,y')$.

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
\caption{The switches of a tile $I$ with halves $I',I''$ for $\mathcal Y=\{00,01,1\}$; here $\epsilon$ is the empty word. Each switch exchanges its two inputs or not, according to its setting.}\label{fig:switch}
\end{figure}

\subsection{Seeds, masks and hashing}\label{sec:seeds}
A seed masks the messages of its stage and chooses the hash function that produces the next seed. Because every bit of a seed must be extracted from scarce entropy, the construction below keeps the seeds short.

The remaining parameters are an even integer $\theta\ge2$, non-negative integers $W,\kappa,k_1$, and for each stage $j$ positive integers $w_j,\mu_j,f_j,m_j,v_j,C_j$ and an integer $\eta_j$. They relate to the masks ($\theta$ and $w_j$), the compaction ($\kappa$ and $\mu_j$), the sampling of Bob's bijections ($W$ and $k_1$) and the hash function (all the others). We omit the index $j$ when the stage is fixed. Elements of finite fields are written as bit strings in fixed bases. The lengths of masks and seeds are defined by
\begin{equation}\label{eq:seed-length}
\ell^{\mathrm{mask}}_j=2(r+c_0+e_j)+e'_j,\quad
\ell^{\mathrm{samp}}_j=\ell^{\mathrm{mask}}_j+(\theta-1)w_j,\quad
\ell_{j-1}=\ell^{\mathrm{samp}}_j+m_j+v_j+\ell^{\mathrm{samp}}_{j+1},
\end{equation}
where $\ell^{\mathrm{samp}}_{K+1}=\ell_K=128$. A \emph{seed for stage $j$} is a string $u=(\pi,\xi,\zeta,o)$ of $\ell_{j-1}$ bits, composed of a \emph{sampler seed} $\pi$ of $\ell^{\mathrm{samp}}_j$ bits, a \emph{hash seed} $(\xi,\zeta)\in\F_{2^m}\times\F_{2^v}$ and an \emph{offset} $o$ of $\ell^{\mathrm{samp}}_{j+1}$ bits.

\paragraph{Masks.} Write $\pi=(\pi_0,\dots,\pi_{\theta-1})$, where $\pi_0$ has $\ell^{\mathrm{mask}}$ bits and the other entries lie in $\F_{2^w}$. The number of a bucket $\beta$ is identified with an element of $\F_{2^w}$. The \emph{mask} of $\beta$ is
\begin{equation}\label{eq:mask}
\pi_0+\Bigl(\text{the first $\ell^{\mathrm{mask}}$ bits of }\sum_{h=1}^{\theta-1}\pi_h\beta^h\Bigr).
\end{equation}
By polynomial interpolation, the masks are uniform and $\theta$-wise independent if $\pi$ is uniform.

\paragraph{Compaction.} In a stage, the fraction of buckets that are successful, as defined in Construction~\ref{con:stage} below, is about $2^{-e-e'}$. Successful buckets contribute a symbol each. Their symbols are first compacted into an array so as to shorten the input of the hash function. Divide the buckets into $N'_j=\lceil N_j/(\mu2^\kappa)\rceil$ \emph{windows} of $\mu2^\kappa$ consecutive buckets; the last window may be shorter. The array has $2^\kappa$ entries of $\lambda$ bits for each window, all initially zero. For $k=0,1,\dots$, the symbol of the $k$-th successful bucket of the stage is added to entry $k\bmod2^\kappa$ of its window. The entries are ordered by the bit reversal of their index and then by window, concatenated, padded with zeros and divided into field elements, the coordinates of the \emph{compacted string}
\[Y=(Y_0,\dots,Y_{d-1})\in\F_{2^m}^d,\qquad d=d_j=\lceil\lambda2^\kappa N'_j/m\rceil.\]

\paragraph{Hashing.} The hash function is a linear variant of the lossless condenser of~\cite{GUV09} (compare~\cite{Che10}), followed by an almost dual universal hash function~\cite{HT16}. Explicitly, for $0\le k<f$ let
\begin{equation}\label{eq:condenser}
\xi_k=\xi^{2^{\eta k}},\qquad x_k=\sum_{h<d}Y_h\,\xi_k^{\,(2^{(m-\eta)k}h)\bmod C}\in\F_{2^m}.
\end{equation}
Denote the first $v$ bits of $(x_0,\dots,x_{f-1})$ by $x'\in\F_{2^v}$ and the next $\ell_j$ bits by $x''$. With $d'=d'_j=\lceil\ell_j/v\rceil$, the hash function is
\begin{equation}\label{eq:hash}
\mathsf{hash}_{\xi,\zeta}(Y)=x''+\bigl(\text{the first $\ell_j$ bits of }(\zeta x',\zeta^2x',\dots,\zeta^{d'}x')\bigr).
\end{equation}
The min-entropy needed for this function is slightly more than $fm-v$ bits (Lemma~\ref{lem:hash}).

\begin{definition}[valid parameters]\label{def:valid}
The parameters are \emph{valid} if the base code is as in Definition~\ref{def:block}, the classes, the labels, $g$ and $c_0$ are as in Section~\ref{sec:layout}, $2^{e_{\max}}\Gamma\le2^W$, and in each stage $j$
\begin{enumerate}[label=(\alph*)]
\item $w_j\ge\max(\ell^{\mathrm{mask}}_j,W-e_j)$;
\item $C_j\ge3$ is a power of $3$ with $d_j\gcd(2C_j/3,m_j)\le2C_j/3$;
\item $v_j+\ell_j\le f_jm_j$ and $0\le\eta_j\le m_j$.
\end{enumerate}
\end{definition}

We take the parameters to be valid from this point on. In particular, the condition $N_j\le2^{w_j}$ required in~\eqref{eq:mask} is satisfied.

\subsection{The steps of the parties}\label{sec:steps}
Bob's secret order in a bucket is an affine bijection. The number of these is in general not a power of two, so he samples one with a small error. As in the method of Randall~\cite{Ran93}, the matrix is built to be invertible, and no singular one has to be rejected.

\begin{construction}[an affine bijection of $\F_2^a$]\label{con:perm}
For $h=2,\dots,a$, let $n_h$ be the first non-zero vector among $\lfloor(W+k_1)/h\rfloor+1$ uniform vectors of $\F_2^h$, or the last unit vector $\mathbf e_h$ if all are zero. Define two involutions of $\F_2^h$.
\begin{itemize}
\item $M'_hx=x+\phi(x)(n_h+\mathbf e_h)$. Here $\phi(x)=x_h$ if coordinate $h$ of $n_h$ is $1$, and otherwise $\phi(x)=x_h+x_k$, where $k$ is the index of the first non-zero coordinate of $n_h$. Thus $M'_h\mathbf e_h=n_h$.
\item $M''_h$ adds to coordinate $h$ a uniform linear form in the first $h-1$ coordinates.
\end{itemize}
Put $M_h=M'_hM''_h\operatorname{diag}(M_{h-1},1)$, where $M_1=(1)$. The bijection is $x\mapsto M_ax+x^\circ$ for a uniform $x^\circ\in\F_2^a$.
\end{construction}

\begin{construction}[the pass]\label{con:pre}
Each party chooses uniform settings for all switches. For each bucket $\beta$ of each class $y$, independently,
\begin{itemize}
\item Alice chooses a uniform position $z_{\mathbf b}$ for each label $\mathbf b$ of $y$, and a uniform affine map $\mathsf{lab}\colon\F_2^a\to\F_2^2$; for a label of one bit we put $z_{\mathbf b0}=z_{\mathbf b1}=z_{\mathbf b}$;
\item Bob chooses a uniform affine map $\mathsf{pre}\colon\F_2^a\to\F_2^g$, and an affine bijection $\mathsf{perm}$ of $\F_2^a$ by Construction~\ref{con:perm}.
\end{itemize}
For all $x\in\F_2^a$ and $k\in\F_2^g$, party $X$ computes and stores the symbol of row $k$ of $\mathsf{unit}^X(y,I_{\beta,x})$ at the position
\begin{equation}\label{eq:positions}
z_{\mathsf{lab}(x)}+(k,0)\quad\text{if $X=A$},\qquad
\bigl(\mathsf{pre}(x),\ \text{the first $r-g$ bits of }\mathsf{perm}(x)\bigr)\quad\text{if $X=B$}.
\end{equation}
\end{construction}

For each party, this amounts to computing exactly one symbol of every row. During the stages both parties record which secrets have been disclosed. They maintain a set of \emph{revealed} switches and, for each bucket $\beta$, two affine subspaces $\mathcal X_\beta,\mathcal P_\beta\subseteq\F_2^a$ called the \emph{hulls}. The set and the hulls are initially empty, and $\mathcal P_\beta=\mathsf{perm}(\mathcal X_\beta)$ at all times.

\begin{construction}[one bucket in one stage]\label{con:stage}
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

\begin{construction}[the protocol]\label{con:protocol}
Alice sends uniform strings $t\in\F_2^q$ and $\sigma_0\in\F_2^{\ell_0}$, and each party makes its pass. In stage $j=1,\dots,K$ they write $\sigma_{j-1}=(\pi,\xi,\zeta,o)$ and carry out Construction~\ref{con:stage} for all buckets of the stage in parallel, with the masks given by $\pi$. Each party forms the compacted string $Y$ of its symbols and computes
\[\sigma_j=\mathsf{hash}_{\xi,\zeta}(Y)+(o,0)\in\F_2^{\ell_j}.\]
The key is $\sigma_K$.
\end{construction}

It follows that the offset is added to the next sampler seed when $j<K$ and to the entire key when $j=K$. We rely on this fact in Step~1 of the proof of Theorem~\ref{thm:chain}.

\begin{lemma}[correctness]\label{lem:correct}
For all values of the coins the parties compute the same seeds, and in every successful bucket both take the symbol of the addressed row at the addressed position.
\end{lemma}

\begin{proof}
Suppose by induction that the parties agree on the seed, the hulls and the revealed switches at the start of a stage. Then they remove the masks correctly, so they agree on the successful buckets and on the new hulls and revealed switches. In a successful bucket, $\mathsf{unit}^A(y,I_{\beta,x})=\mathsf{unit}^B(y,I_{\beta,x})=I_0$ by~\eqref{eq:unit}. Since $\mathbf b$ is a prefix of $\mathsf{lab}(x)$, Alice's position~\eqref{eq:positions} for row $z'+\hat z$ is $z+(z'+\hat z,0)=(\hat z,z'')$. Since $\mathsf{pre}(x)=\hat z$ and $\mathsf{perm}(x)=(z'',p^*)$, Bob's position is the same.
\end{proof}

\subsection{The key as a function of the transcript}\label{sec:transcript}
Our next task is to show that the transcript is uniform and to describe which function of it Eve must compute. The security proof concerns this function and does not refer to the parties again.

Let $\msgs$ be the list of masked bits sent in the stages, and let $\omega=(\sigma_0,t)$. Every bit of the transcript is a bit of $(\omega,\msgs)$ (Lemma~\ref{lem:size}). For the \emph{ideal distribution} we make each map $\mathsf{perm}$ an exactly uniform affine bijection, leaving the protocol otherwise unchanged. Let
\begin{equation}\label{eq:eps-id}
\varepsilon^{\mathrm{id}}=2^{e_{\max}-W-k_1-1}a\Gamma.
\end{equation}

\begin{lemma}[uniform transcript]\label{lem:uniform}
In the ideal distribution $(\omega,\msgs)$ is uniform, and so is the list of the unmasked values of all stages and buckets. In the protocol, $(\omega,\msgs)$ has statistical distance at most $\varepsilon^{\mathrm{id}}$ from uniform.
\end{lemma}

\begin{proof}
Consider the ideal distribution, and take the unmasked values in the order in which they are sent. By Lemma~\ref{lem:correct}, $\omega$ and the earlier values determine the current seed, hulls and revealed switches. We show by induction that, given $\omega$ and the earlier values, the next value is uniform, and the secrets of Construction~\ref{con:pre} are independent and uniform subject to the equations that have been disclosed. These equations fix some positions $z_{\mathbf b}$, the settings of the revealed switches and, for each bucket $\beta$, the values of $\mathsf{perm}$ and $\mathsf{pre}$ and some bits of the values of $\mathsf{lab}$ on $\mathcal X_\beta$.
\begin{itemize}
\item A position, a setting or a fresh bit is sent at most once, so it is uniform when it is sent.
\item If $p\in\mathcal P_\beta$, then $x=x^*$ is fresh. Let $p\notin\mathcal P_\beta$. Each point of $\mathcal X_\beta$ is sent with probability $2^{-a}$, independently of the secrets. With the remaining probability Bob sends $\mathsf{perm}^{-1}(p)$. This point is uniform outside $\mathcal X_\beta$, because the affine bijections that fix $\mathcal X_\beta$ pointwise act transitively on its complement. So $x$ is uniform, and a value $x\notin\mathcal X_\beta$ adds only the equation $\mathsf{perm}(x)=p$.
\item A uniform affine map with given values on $\mathcal X_\beta$ has a uniform value at a point $x\notin\mathcal X_\beta$. This applies to $\mathsf{pre}(x)$ and $\mathsf{lab}(x)$ in a regular bucket.
\end{itemize}
Hence $\omega$ and the unmasked values are jointly uniform. The masks of a stage depend only on $\omega$ and the values of earlier stages, so adding them is a bijection, and $(\omega,\msgs)$ is uniform.

In Construction~\ref{con:perm}, every invertible $h\times h$ matrix that fixes $\mathbf e_h$ has the form $M''_h\operatorname{diag}(M_{h-1},1)$ for exactly one linear form and one invertible $M_{h-1}$. So every invertible matrix $M_h$ arises from exactly one such pair and one non-zero vector, namely $n_h=M_h\mathbf e_h$. The bijection is therefore uniform, conditioned on finding a non-zero vector for each $h$, and this fails with probability at most $a2^{-W-k_1-1}$. There are $\sum_y2^{e_{\max}-|y|}\Gamma=2^{e_{\max}}\Gamma$ buckets in all.
\end{proof}

In particular, all strings $(\omega,\msgs)$ of the appropriate length occur, each determining the seeds, hulls and revealed switches of every stage (Lemma~\ref{lem:correct}). In the security proof we will hold $\msgs$ fixed and also consider what stage $j$ would compute from a seed $u$ other than $\sigma_{j-1}$.

\begin{definition}[sampled rows, excluded rows and state]\label{def:state}
Fix $\msgs$ and a stage $j$ of class $y$, and let $u=(\pi,\xi,\zeta,o)$ be a seed for this stage.
\begin{enumerate}[label=(\alph*)]
\item Removing the masks given by $\pi$ from the messages of the stage defines, in each bucket, the unmasked values, the point $p$, the addressed row and the addressed position \emph{under $\pi$}. The addressed row is \emph{sampled} if $\hat{\mathbf b}$ is the label of the stage and $d^A_h=d^B_h$ for all $h$. The set of sampled rows is $\Samp_j(u)=\Samp_j(\pi)$.
\item Consider the hulls and revealed switches at the start of stage $j$ in an execution with $(\omega,\msgs)$. A row is \emph{excluded} if it lies in $I_{\beta,x}$ for a bucket $\beta$ of the stage and some $x\in\mathcal X_\beta$, or in a segment on which the switch of $y$ is revealed. The set of excluded rows is $\Excl_j(\omega)$. The \emph{state} of stage $j$ consists of $\Excl_j(\omega)$ and the hulls of the buckets of the stage.
\item A bucket $\beta$ is \emph{successful under $\pi$} if its addressed row lies in $\Samp_j(\pi)\setminus\Excl_j(\omega)$ and $p\notin\mathcal P_\beta$. Let $Y$ be the compacted string of the symbols of the addressed rows of these buckets at the addressed positions. Put
\[F'_j(\omega,u)=\mathsf{hash}_{\xi,\zeta}(Y),\qquad F_j(\omega,u)=F'_j(\omega,u)+(o,0).\]
\end{enumerate}
\end{definition}

\begin{lemma}\label{lem:state}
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
In Construction~\ref{con:stage} a bucket is successful if and only if its addressed row is sampled, $p\notin\mathcal P_\beta$, $x\notin\mathcal X_\beta$, and none of the switches of $y$ on $I_1,\dots,I_e$ was revealed before the stage. These are exactly the segments of levels $1$ to $e$ that contain the addressed row, so the last two conditions say that this row is not excluded. With Lemma~\ref{lem:correct} this gives~(a). Part~(b) is immediate from the definitions. The changes to the hulls and revealed switches in stage $k$ depend only on their previous values and on the messages and masks of that stage, and the masks are given by $\sigma_{k-1}$. This gives~(c), and (d) follows from (a), (c) and Definition~\ref{def:state}. When a row is used, the switch on the segment of level $1$ that contains it is revealed. All classes have the same switch on this segment, which gives~(e).
\end{proof}

\begin{lemma}[uniform sampling]\label{lem:sampling}
Fix $\msgs$ and a stage $j$, and let $\pi$ be uniform. For every row $\varrho$ and position $z^\circ$, the probability that $\varrho\in\Samp_j(\pi)$ and that $z^\circ$ is the addressed position of its bucket is
\[p_j=2^{c_0-\ell^{\mathrm{mask}}_j}.\]
Each bucket has a sampled row with probability $p'_j=2^{-e_j-e'_j}$.
\end{lemma}

\begin{proof}
The mask of a bucket is uniform, so the unmasked values of the bucket and $p^*$ are jointly uniform. The first event prescribes $x$, all $d^A_h$ and $z'+\hat z$ through the row, $\hat z$ and $z''$ through the position, and $\hat{\mathbf b}$ and all $d^B_h$ because the row is sampled. It leaves exactly $p^*$ free. The second event prescribes $\hat{\mathbf b}$ and the $e_j$ bits $d^A_h+d^B_h$.
\end{proof}

Finally, we show that not many rows are excluded. Consider a stage $j$ of class $y$. For a stage $k\le j-i_j-1$, necessarily of an earlier class $y'$, write $\operatorname{sh}(j,k)=\operatorname{sh}(y,y')$. Letting the sums range over these $k$, put
\begin{equation}\label{eq:delta}
\begin{gathered}
\delta_j=2^{-a}\Bigl(\lfloor2^{i_j-1}\rfloor+\sum_k2^{-e'_k}4^{\operatorname{sh}(j,k)-e_k}\Bigr),\\
\Delta_j=2^gL\sqrt{18}\,\Bigl(i_j\lceil i_j/2\rceil^24^{e_j}N_j+\sum_k4^{\operatorname{sh}(j,k)}N_k\Bigr)^{1/2}.
\end{gathered}
\end{equation}

\begin{lemma}[excluded rows]\label{lem:excluded}
Fix a stage $j$ and a set $J$ of bits of the public string, and let $(\omega,\msgs)$ be uniform. Except with probability $2^{-50}$, the rows of $\Excl_j(\omega)$ contain at most $\delta_j|J|+\Delta_j$ bits of $J$.
\end{lemma}

\begin{proof}
By Lemma~\ref{lem:uniform} the unmasked values are independent and uniform. We cover $\Excl_j(\omega)$ by sets of two kinds.
\begin{itemize}
\item For a bucket $\beta$ of stage $j$, take the affine hull of the values $x$ of its $i_j$ earlier stages, and the union of the segments $I_{\beta,x}$ over this hull. This set contains all rows that are excluded by $\mathcal X_\beta$ or by a switch that $\beta$ revealed. The hull has at most $\lfloor2^{i_j-1}\rfloor$ points and its distribution is invariant under translations, so a given row of $\beta$ lies in the set with probability at most $2^{-a}\lfloor2^{i_j-1}\rfloor$.
\item For a stage $k$ of an earlier class and one of its buckets, put $l=\operatorname{sh}(j,k)$. Take the segment $I_l$ if $\hat{\mathbf b}$ is the label of stage $k$ and $d^A_h=d^B_h$ for all $h>l$, and otherwise the empty set. If the bucket revealed a switch of $y$ in stage $k$, then this switch has level at most $l$, so the bucket was active on reaching level $l$, and the set contains the segment of the switch. A given row of the bucket lies in the set with probability $2^{-a-e'_k}4^{l-e_k}$.
\end{itemize}
The sum of the numbers of bits of $J$ in these sets has expectation at most $\delta_j|J|$. Changing the unmasked values of one bucket in one stage changes it by at most $\lceil i_j/2\rceil2^{e_j+g}L$ in the first case, as $i_j\le3$, and by at most $2^{l+g}L$ in the second. The squares of these bounds add up to $\Delta_j^2/18$. By McDiarmid's inequality~\cite{McD89} the sum exceeds its expectation by more than $\Delta_j$ with probability at most $\exp(-36)<2^{-50}$.
\end{proof}



%% ---- size.tex ----
\section{The circuits of the parties}\label{app:size}
Terms of lower order are not negligible next to a $7\%$ margin, so we count every node. The counts are exact for the circuits generated by \texttt{code/protocol}, which does not simplify gates that read constants.

We assume that the fields $\F_{2^{m_j}}$ and $\F_{2^{v_j}}$ are given by trinomials. The circuits have one new parameter, an integer $d_0\ge1$. We denote the number of blocks in a unit by $\lambda'=2^g\lambda$ and abbreviate $\binom a{\le k}=\sum_{i\le k}\binom ai$.

\begin{lemma}[size]\label{lem:size}
For valid parameters, Construction~\ref{con:protocol} is implemented by a protocol of size
\begin{equation}\label{eq:size}
q+\ell_0+2^{e_{\max}}\Gamma\bigl(2^a(2U+U^{\mathrm{route}})+U^A+U^B-U^-\bigr)+\sum_{j=1}^K\bigl(N_jU_j+2(U^{\mathrm{mask}}_j+U^{\mathrm{comp}}_j+U^{\mathrm{hash}}_j)\bigr),
\end{equation}
where the terms are defined in~\eqref{eq:cost-unit} to~\eqref{eq:cost-hash}. Each public node carries the bit of $(\omega,\msgs)$ at some fixed index. The protocol has at most $1+\sum_j(2+2\lceil e_j/2\rceil)$ messages, and it can be generated from the parameters in time polynomial in its size.
\end{lemma}

The proof of the lemma occupies the rest of the section. The terms $q+\ell_0$ are Alice's coins for $t$ and $\sigma_0$. There are $2^{a+e_{\max}}\Gamma$ units and $2^{e_{\max}}\Gamma$ buckets in all.

\paragraph{Basic operations.} Let $x,x'$ be vectors of $k$ bits and let $s$ be a bit. The sum $x+x'$ is computed with $k$ gates. The vector $x+sx'$, the bit $s+\ip x{x'}$ and a test for equality take $2k$ gates each. The circuit that exchanges $x$ and $x'$ if $s=1$ has $4k$ gates, which compute $x+x'$, then $x+s(x+x')$, and then the sum of the two. A decoder computes the indicator vector of an address of $k$ bits as the tensor product of the indicator vectors of its two halves. It does so with $\operatorname{dec}(k)\le2^{k+1}$ gates, where
\[
\operatorname{dec}(0)=0,\qquad\operatorname{dec}(1)=1,\qquad\operatorname{dec}(k)=2^k+\operatorname{dec}(\lceil k/2\rceil)+\operatorname{dec}(\lfloor k/2\rfloor).
\]
Given the indicator vector, a multiplexer selects one of $2^k$ bits with $2^{k+1}-1$ gates.

The values of a multilinear polynomial over $\F_2$ of degree at most $k$ at the points $0,\dots,N-1$ are obtained from its coefficients with $kN$ gates. If $k=0$ or $N=1$, so that all values equal the constant term, we insert gates that add $0$. Otherwise let $2^l<N\le2^{l+1}$, and write the polynomial as $P_0+xP_1$, where $x$ is the bit of weight $2^l$. The circuit evaluates $P_0$ at $2^l$ points and $P_1$, of degree below $k$, at $N-2^l$ points, after which it performs $N-2^l$ additions.

\subsection{The pass}

\paragraph{Symbols.} A party evaluates the linear forms once for each unit. Since Alice's shift by $(k,0)$ in~\eqref{eq:positions} adds constants to them, the only change is in the functions at the gates. Hence each party computes the symbols of a unit with
\begin{equation}\label{eq:cost-unit}
U=n_{\mathrm s}+\lambda'(3n_\wedge+n_{\mathrm f})
\end{equation}
gates.

\paragraph{Routing.} The positions pass through the switches from the buckets to the units. When the symbols pass back, each switch appends its setting to both outputs. The count for a switch of level $h$ is therefore one coin and $4r+4(\lambda'+h-1)$ gates. Since the prefix code $\mathcal Y$ is complete, a tile has $2^{e_{\max}-1}\sum_{|y|\ge h}2^{-|y|}$ switches of level $h$. For the two parties together, this makes
\begin{equation}\label{eq:cost-route}
U^{\mathrm{route}}=\sum_{y\in\mathcal Y}2^{-|y|}|y|\,(4\lambda'+4r+2|y|-1)
\end{equation}
nodes per unit. At this point party $X$ holds, for each bucket $\beta$ of class $y$ and each tile $x$, the $\lambda'$ code bits of $\mathsf{unit}^X(y,I_{\beta,x})$ and the $|y|$ settings on the route to this unit. As long as the bucket is active, these are the settings to be used at step~4 of Construction~\ref{con:stage}.

\paragraph{Alice's positions in a bucket.} We include $2(a+1)$ coins for the map $\mathsf{lab}$, but count the coins for the $z_{\mathbf b}$ with the stages. With $\mathsf{lab}(x)=(l,l')$,
\[
z_{\mathsf{lab}(x)}=z_{00}+l(z_{00}+z_{10})+l'(z_{00}+z_{01})+ll'(z_{00}+z_{10}+z_{01}+z_{11}),
\]
where the right-hand side has degree at most $2$ in $x$. The three sums in brackets are computed with $4r$ gates. It takes $r+4$ gates to compute each of the $\binom a{\le2}$ coefficient vectors of the last term and $4r(a+1)+r$ gates to add the coefficient vectors of the other terms. The evaluation at all $x$ brings the total to
\begin{equation}\label{eq:cost-alice}
U^A=2^{a+1}r+(r+4)\binom a{\le2}+(4r+2)(a+1)+5r.
\end{equation}

\paragraph{Bob's positions in a bucket.} In step $h$ of Construction~\ref{con:perm}, Bob starts from $\mathbf e_h$ and takes the uniform vectors in reverse order. He uses $h$ coins for each vector, plus $3h-1$ gates to add the previous result to it if it is zero. The step continues with one gate for $n_h+\mathbf e_h$, another $2(h-1)$ gates for the coefficients of $\phi$, and $h-1$ coins for $M''_h$. Bob applies $M'_h$ and $M''_h$ to a vector with $6h-4$ gates and therefore obtains $M_h$ from $M_{h-1}$ with $h(6h-4)$ gates. He uses $a+(a+1)g$ coins for $x^\circ$ and $\mathsf{pre}$, and his positions~\eqref{eq:positions} are affine in $x$. The total is
\begin{equation}\label{eq:cost-bob}
U^B=2^ar+a+(a+1)g+\sum_{h=2}^a\Bigl((4h-1)\Bigl\lfloor\frac{W+k_1}h\Bigr\rfloor+6h^2+3h-3\Bigr).
\end{equation}
If both $y0$ and $y1$ are classes, each party adds the polynomials for its positions in two of their buckets with the same segments, and evaluates the sum instead of the second polynomial. The saving is $r$ gates at each switch $(y,I)$. Summing over all such $y$, we get an average saving per bucket of
\begin{equation}\label{eq:cost-saving}
U^-=r\Bigl(2^{a+1}-\binom a{\le2}-a-1\Bigr)\sum\nolimits_y2^{-|y|-1}.
\end{equation}

\subsection{One bucket in one stage}

Let $\beta$ be a bucket of stage $j$, and let $y$ be its class. Alice uses $r$ coins for $z_{\mathbf b}$. With $(2a+3)e'$ nodes, she computes $e'$ bits of $\mathsf{lab}(x)$ and, if the bucket is not regular, adds fresh coins. Bob obtains $\hat z$ by the same procedure with $(2a+3)g$ nodes. He uses $a$ coins for $x^*$, computes $\mathsf{perm}^{-1}(p)$ with $3a^2-2$ gates by adding $x^\circ$ and applying the involutions in reverse order, and chooses between the two points with $3a$ gates. The following steps are performed by each party.

\paragraph{Selection.} The party spends $\operatorname{dec}(a-1)+(2^{a+1}+1)(\lambda'+e)$ gates on selecting the code bits and settings for two tiles by $a-1$ bits of $x$ and choosing between them by the remaining bit. It computes the index $z'+\hat z$ with $g$ gates, and the indicator vector of the index, multiplied by the bit that indicates success, with $\operatorname{dec}(g)+2^g$ gates. Another $2\lambda'-\lambda$ gates select the symbol. The result is zero if the bucket is not successful.

\paragraph{Messages.} Masks are added and removed with $\ell^{\mathrm{mask}}-c_0$ gates. It takes two gates to decide whether the bucket is active after step~3. At each level, the party spends one coin and two gates on $d^X_h$, where the coin is added if the bucket is inactive, and two gates on step~4(c).

\paragraph{Hulls.} The party keeps a list, with repetitions, of the pairs $(\mathsf{perm}(x),x)$ for $x\in\mathcal X_\beta$. The first entry is recorded during the bucket's first stage, when the bucket is always regular. At the start of its third and fourth stages, $4a$ gates compute the difference between the last pair $(p,x)$ and the first entry if the bucket was regular, and zero otherwise. The party appends the translate of the list by this vector, with $2a$ gates for each entry. The test for regularity, applied by Bob to $x^*$ and by Alice to $x$, has $4a+2$ gates for each of the $\lfloor2^{i_j-1}\rfloor$ entries. The counts add up to $U^{\mathrm{hull}}_j=0$, $4a+2$, $14a+4$ or $24a+8$ gates for $i_j=0,1,2,3$.

\paragraph{Revealed switches.} If $\beta$ is regular, then $x\notin\mathcal X_\beta$, so no earlier stage of $y$ has revealed a switch within $I_{\beta,x}$. Let $k$ be a stage of an earlier class and $l=\operatorname{sh}(j,k)$. If stage $k$ revealed the switch of $y$ on $I_h$, then $h\le l$ and the stage also revealed the switch of $y$ on $I_l$. When step~4(a) considers stage $k$, it can therefore limit itself to level $l$ and to the bucket of stage $k$ that contains $\beta$. Within that bucket, $a+e_k-l$ bits specify a segment of level $l$. With one gate plus two for each of these bits, the party makes $\beta$ inactive if that bucket had the same $I_l$ in stage $k$ and revealed its switch.

\medskip\noindent With $k$ as in~\eqref{eq:delta}, the total for both parties is
\begin{equation}\label{eq:cost-bucket}
\begin{split}
U_j={}&r+(2a+3)(e'+g)+3a^2+4a-2+2\bigl(\ell^{\mathrm{mask}}-c_0+5e+2+U^{\mathrm{hull}}_j\bigr)\\
&+2\bigl(\operatorname{dec}(a-1)+(2^{a+1}+1)(\lambda'+e)+g+\operatorname{dec}(g)+2^g+2\lambda'-\lambda\bigr)\\
&+\sum\nolimits_k\bigl(4(a+e_k-\operatorname{sh}(j,k))+2\bigr).
\end{split}
\end{equation}

\subsection{Masks, compaction and hashing}

We count the gates of one party in stage $j$.

\paragraph{Masks.} A bit of the mask~\eqref{eq:mask} is a polynomial of degree at most $\lfloor\log\theta\rfloor$ in the $W-e$ bits of $\beta$, because the degree of $\beta^h$ is at most the number of ones in the binary expansion of $h$. Its coefficients are linear in $\pi$. The party divides the bits of $\pi_1,\dots,\pi_{\theta-1}$, padded with zeros, into sets of $d_0$ and computes all subset sums of each set. A coefficient then takes one gate for each set, so the masks take
\begin{equation}\label{eq:cost-mask}
U^{\mathrm{mask}}_j=\Bigl\lceil\frac{(\theta-1)w}{d_0}\Bigr\rceil\Bigl(2^{d_0}+\ell^{\mathrm{mask}}\binom{W-e}{\le\lfloor\log\theta\rfloor}\Bigr)+\lfloor\log\theta\rfloor\,\ell^{\mathrm{mask}}N_j
\end{equation}
gates.

\paragraph{Compaction.} Each bucket provides a word of $\lambda+1$ bits, its symbol and the bit that indicates success. Pad the list of words with zero words to the length $2^\kappa N''_j$, where $N''_j=\lceil N_j/2^\kappa\rceil$. Split it into two lists, each of which receives one word of every consecutive pair, so that the successful words go alternately to the first and the second list. A pair takes $4(\lambda+1)$ gates for a conditional exchange, and two gates for the condition and for the parity of the number of successful words so far. After $\kappa$ levels of recursion there are $2^\kappa$ lists. If the $k$-th successful bucket has the number $\beta$, its word is in place $\lfloor\beta/2^\kappa\rfloor$ of the list whose index is the bit reversal of $k\bmod2^\kappa$. Adding the symbols in each run of $\mu$ places to an entry of the array gives the compacted string, with
\begin{equation}\label{eq:cost-pack}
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

\paragraph{Hashing.} The party evaluates the forms of all $Y_h$ and $\xi_k$, of $x'$ and of $\zeta$. Put $C'=\lfloor\sqrt C\rfloor+1$. For each $k<f$ it computes $\xi_k^2,\dots,\xi_k^{C'}$ and their forms, the even powers by squaring. It regards the sum in~\eqref{eq:condenser} as a polynomial in $\xi_k^{C'}$ whose coefficients are sums of products $Y_h\xi_k^l$ with $l<C'$, and applies $\lceil C/C'\rceil$ steps of Horner's rule. The element $\xi_{k+1}$ takes $\eta$ squarings. With~\eqref{eq:hash} and the offset, the number of gates is
\begin{equation}\label{eq:cost-hash}
\begin{split}
U^{\mathrm{hash}}_j={}&f\bigl((\lceil C'/2\rceil-1+\lceil C/C'\rceil)\operatorname{mul}(m)+\lfloor C'/2\rfloor(\operatorname{kar}(m)+m-2)\bigr)\\
&+f\bigl(2d\operatorname{kar}(m)+\eta(2m-2)\bigr)+(d+f)(\operatorname{kar}(m)-m)\\
&+2(\operatorname{kar}(v)-v)+d'\operatorname{mul}(v)+\ell_j+\ell^{\mathrm{samp}}_{j+1}.
\end{split}
\end{equation}

\paragraph{The number of messages.} Steps~1 to~3 of a stage take three messages, and Alice sends $d^A_e$ with the third. Each of the next $e$ messages contains the missing bit of one level and the sender's bit for the next level, if there is one. If $e$ is even, the last of them is Alice's and also serves as the first message of the next stage. The strings $t$ and $\sigma_0$ are part of the first message. Their bits and the masked bits are the only nodes of one party that the other reads. This completes the proof of Lemma~\ref{lem:size}.\qed


\clearpage
\partheading{III}{The proof of security}



%% ---- extraction.tex ----
\section{Each stage is an extractor}\label{sec:extraction}
We study what happens when the public string has enough min-entropy and the seed of a stage is uniform and independent of it. In that case the next seed comes out close to uniform, as we show in Proposition~\ref{prop:extract}. We argue by sampling and then extracting \cite{NZ96,Vad04}: the entropy of the string is also in its encoding, the sampled symbols catch their share of it, and the hash function extracts that share. Lu~\cite{Lu04} likewise samples from an encoding that can be read locally. Initially we have only a few percent of $q$ bits, so each of these steps must lose very little. The first four subsections are devoted to setting them up.

\subsection{A tail bound for limited independence}

Recall that the masks are $\theta$-wise independent, where $\theta\ge2$ is even. The Charlier polynomials with parameter $\nu>0$ are defined by $\Psi_{-1}=0$, $\Psi_0=1$ and
\[\Psi_{h+1}(x)=(\nu+h-x)\,\Psi_h(x)-h\nu\,\Psi_{h-1}(x).\]
In terms of these polynomials, set
\begin{equation}\label{eq:tail}
\operatorname{tail}^{\pm}(\nu,x)=\biggl(\,\sum_{h=0}^{\theta/2}\frac{\Psi_h(x)^2}{h!\,\nu^h}\biggr)^{-1}\qquad\text{if $(\mp1)^h\Psi_h(x)>0$ for $1\le h\le\theta/2$},
\end{equation}
and $\operatorname{tail}^{\pm}(\nu,x)=1$ otherwise. The expression~\eqref{eq:tail} is the Christoffel function of the Poisson distribution, and for variables with Poisson moments the bounds below follow from the Chebyshev--Markov--Stieltjes inequalities. Benjamini, Gurel-Gurevich and Peled~\cite{BGP12} brought these tools from the classical moment problem to limited independence.

\begin{lemma}\label{lem:tail}
Let $X$ be a finite sum of $\theta$-wise independent random variables with values in $[0,1]$, and let $\nu>0$. If $\E X\ge\nu$, then $\Pr[X\le x]\le\operatorname{tail}^-(\nu,x)$. If $\E X\le\nu$, then $\Pr[X\ge x]\le\operatorname{tail}^+(\nu,x)$.
\end{lemma}

\begin{proof}
We may assume that $\E X=\nu$, by scaling the terms down in the first case and adding constant terms in the second, and that the sign condition in~\eqref{eq:tail} holds.

\step{1}{Poisson variables} For each term $X_k$ whose expectation $p$ is positive we define a variable $Z_k$. Given the values of all terms, the $Z_k$ are independent, and $Z_k$ takes the value $h\ge1$ with probability $X_k\exp(-p)p^{h-1}/h!$ and is $0$ otherwise. These probabilities add up to at most $1$. Unconditionally, the $Z_k$ are $\theta$-wise independent Poisson variables, and their sum $Z$ has conditional expectation $X$. The first $\theta$ moments of $Z$ are those of a Poisson variable $Z^*$ with mean $\nu$. The recursion is equivalent to $\sum_h\Psi_h(y)s^h/h!=\exp(\nu s)(1-s)^y$, and at $y=Z^*$ the product of two such series, in $s$ and $s'$, has expectation $\exp(\nu ss')$. So $\E\Psi_h(Z)\Psi_{h'}(Z)=\ind{h=h'}\,h!\,\nu^h$ for $h,h'\le n=\theta/2$, and the polynomial
\[Q(y)=\sum_{h=0}^n\frac{\Psi_h(x)\Psi_h(y)}{h!\,\nu^h}\qquad\text{satisfies}\qquad\E Q(Z)^2=Q(x).\]

\step{2}{the roots of $Q$} By the Christoffel--Darboux formula, $(y-x)Q(y)$ is a non-zero multiple of $\Psi_{n+1}(y)-c\Psi_n(y)$, where $c=\Psi_{n+1}(x)/\Psi_n(x)$. This is $\det(M-y\,\mathrm{Id})$ for the symmetric tridiagonal matrix $M$ with diagonal $\nu,\dots,\nu+n-1,\nu+n-c$ and off-diagonal $\sqrt\nu,\dots,\sqrt{n\nu}$. The leading principal minors of $M-x\,\mathrm{Id}$ are $\Psi_1(x),\dots,\Psi_n(x),0$, so this matrix has rank $n$ and is positive semidefinite in the first case and negative semidefinite in the second. Hence the roots $y_1,\dots,y_n$ of $Q$ are real, and are all larger than $x$ in the first case and all smaller in the second.

\step{3}{a convex minorant} The function $\phi(y)=\prod_k\bigl((y_k-y)/(y_k-x)\bigr)_+^2$ is monotone, convex and at most $Q(y)^2/Q(x)^2$, and $\phi(x)=1$. By the inequalities of Markov and Jensen, the probability is at most $\E\phi(X)\le\E\phi(Z)\le1/Q(x)$.
\end{proof}

Fix $\msgs$. A sampler seed $\pi$ for stage $j$ \emph{overflows} if more than $2^\kappa$ buckets of some window have a row in $\Samp_j(\pi)$. With $p'_j$ from Lemma~\ref{lem:sampling}, write
\begin{equation}\label{eq:overflow}
\varepsilon^{\mathrm{ov}}_j=\ind{\mu_j>1}\,N'_j\operatorname{tail}^+\bigl(\lceil\mu_j2^\kappa p'_j\rceil,\,2^\kappa+1\bigr),\qquad
s_j=(N_j/\mu_j+2^\kappa)L,\qquad s_{K+1}=0.
\end{equation}

\begin{lemma}\label{lem:overflow}
For every $\msgs$, a uniform sampler seed for stage $j$ overflows with probability at most $\varepsilon^{\mathrm{ov}}_j$. If $\pi$ does not overflow, then the rows of $\Samp_j(\pi)$ have at most $s_j$ bits, and the symbols of different buckets that are successful under $\pi$ are added to different entries of the array.
\end{lemma}

\begin{proof}
For $\mu_j=1$ a window has at most $2^\kappa$ buckets. Otherwise apply Lemmas~\ref{lem:sampling} and~\ref{lem:tail} to each window. Without overflow there are at most $2^\kappa N'_j\le N_j/\mu_j+2^\kappa$ sampled rows, and the at most $2^\kappa$ successful buckets of a window are consecutive among all successful buckets.
\end{proof}

\subsection{Collisions in the base code}\label{sec:collisions}

The \emph{multiplicity} $\operatorname{mult}(x)\ge1$ of a block $x$ is the number of blocks with the same codeword. The multiplicity of a list of blocks is the product of their multiplicities. The \emph{entropy loss} of the base code is $\Upsilon=\log\E\operatorname{mult}(x)$ for a uniform block $x$. A public string $t$ is \emph{exceptional} if $\log\operatorname{mult}(t)>\Upsilon q/b+60$. By Markov's inequality, at most a fraction $2^{-60}$ of the public strings are exceptional.

We regard codewords as multilinear polynomials in $z$. Consider a set $\mathcal W$ of non-root vertices of one formula whose subtrees are disjoint. Let $d(\mathcal W)$ be the number of leaves of the formula outside these subtrees, let $\Pi_{\mathcal W}$ be the product of their linear forms, and let $\Omega_{\mathcal W}$ be the homogeneous part of $\Pi_{\mathcal W}$ of degree $d(\mathcal W)$. We omit the braces around the elements of $\mathcal W$. When we multiply out in Definition~\ref{def:block}, we obtain
\begin{equation}\label{eq:expansion}
V(x,\cdot)=x_0+\sum_{\text{formulas}}\ \sum_{\mathcal W}\Pi_{\mathcal W}\prod_{w\in \mathcal W}x_w .
\end{equation}
Because the terms with $\mathcal W=\emptyset$ do not depend on $x$, the difference of two codewords has degree at most $r-3$.

\begin{lemma}\label{lem:injective}
If the $2n_\wedge$ polynomials $\Omega_w$ are linearly independent over $\F_2$, then $\Upsilon=0$.
\end{lemma}

\begin{proof}
Suppose that two blocks differ in a bit other than $x_0$, and let $d\ge1$ be the largest $d(w)$ among the vertices $w$ at which they differ. By~\eqref{eq:expansion}, the part of degree $d$ of the difference of their codewords is a non-empty sum of polynomials $\Omega_w$. If they differ only in $x_0$, the difference is $1$.
\end{proof}

\subsection{List decoding from erasures}

Entropy concentrated on a few symbols of a row would, informally speaking, be missed by a sample. To limit this effect, Lemma~\ref{lem:code} exploits the fact that the codewords lie in a coset of the Reed--Muller code of order $r-3$, so that a few erased symbols can be recovered. Let $R(k)$ be the number of integers in $\{0,\dots,k-1\}$ with at most two ones in their binary expansion. We first prove a special case of the formula for the generalized Hamming weights of Reed--Muller codes~\cite{Wei91}.

\begin{lemma}\label{lem:rank}
For $Z\subseteq\F_2^r$, the restrictions to $Z$ of the polynomials of degree at most $2$ form a space of dimension at least $R(|Z|)$.
\end{lemma}

\begin{proof}
The proof is by induction on $k=|Z|$, and the cases $k\le1$ are clear. For $k\ge2$ some affine function is $1$ on exactly $h$ points of $Z$, where $1\le h\le k/2$. Put $l=\lceil\log h\rceil$. The products of this function with affine functions vanish on the other $k-h$ points, and their restrictions to the $h$ points span a space of dimension at least $l+1$. So the dimension is at least $R(k-h)+l+1$.

It remains to show that at most $l+1$ integers in $\{k-h,\dots,k-1\}$ have at most two ones. If all such integers are at least $2^l$, then their residues modulo $2^l$ are different and have at most one $1$, and there are $l+1$ such residues. Otherwise, since $k-h\ge h>2^{l-1}$, the smallest of them is $2^{l-1}+2^i$ for some $i\le l-2$. Then $k\le2(k-h)\le2^l+2^{i+1}$, so at most $l-1-i$ of the integers are below $2^l$ and at most $i+2$ are not.
\end{proof}

For an integer $0\le k_0\le2^r$ and a real $\chi>0$ put
\begin{equation}\label{eq:M}
M(k_0,\chi)=\sum_{k=0}^{2^r-k_0}\binom{2^r-k_0}{k}\,2^{-\chi k}\,2^{\lambda(k_0+k-R(k_0+k))}.
\end{equation}

\begin{lemma}\label{lem:code}
Let $Z_0$ be a set of at most $k_0$ positions, and let $P_z$ be a probability distribution on $\F_2^\lambda$ for each position $z$. Then
\[\sum_{x\in\F_2^L}\frac1{\operatorname{mult}(x)}\prod_{z\notin Z_0}\Bigl(2^{-\chi}+(1-2^{-\chi})\,P_z\bigl(V(x,z)\bigr)\Bigr)\le M(k_0,\chi).\]
\end{lemma}

\begin{proof}
A polynomial of degree below $r$ has an even number of non-zero values, so the differences of codewords are orthogonal to all polynomials of degree at most $2$. By Lemma~\ref{lem:rank}, at most $2^{|Z|-R(|Z|)}$ codewords have given values outside a set $Z$ of positions.

Each factor of the product is at most $1$, so we may assume that $|Z_0|=k_0$. Choose a symbol from $P_z$ for each $z$, and let $Z$ contain $Z_0$ and each other position with probability $2^{-\chi}$, all independently. The sum is the expected number of $\lambda$-tuples of codewords that have the chosen symbols outside $Z$, and the probability that $|Z|=k_0+k$ is at most $\binom{2^r-k_0}k2^{-\chi k}$.
\end{proof}

\subsection{The hash function}

We need closeness to uniform in statistical distance only for the last seed. For the other seeds we can use a condition that requires less entropy~\cite{BDKPPSY11,DPW14}, namely that no event is much more likely than under the uniform distribution. We therefore consider the hockey-stick divergence, which for a random string $y\in\bits^\ell$ and $\iota>0$ is
\[\mathsf D_\iota(y)=\sum_{y'}\bigl(\Pr[y=y']-(1+\iota)2^{-\ell}\bigr)_+\in[0,1].\]
The statistical distance of $y$ from uniform is at most $\iota+\mathsf D_\iota(y)$. We use the values $\iota_j=2^{-4}$ for $j<K$ and $\iota_K=2^{-45}$. Hold the stage $j$ fixed for the rest of this subsection, and define
\begin{equation}\label{eq:hash-error}
T_j=fm-v+\Bigl\lceil\log\frac{d'}{4\iota_j}\Bigr\rceil,\qquad\varepsilon'_j=C(f-1)2^{-\eta},\qquad\varepsilon''_j=C\,2^{(f-1)\eta-fm}.
\end{equation}

We write $x(\xi,Y)=(x_0,\dots,x_{f-1})$ for the map~\eqref{eq:condenser}. For the next lemma we repeat the proof that Guruswami, Umans and Vadhan~\cite{GUV09} gave for Parvaresh--Vardy codes~\cite{PV05}. The map can be computed cheaply because we reduce modulo $X^C-1$.

\begin{lemma}[lossless condenser]\label{lem:condenser}
Let $\mathcal A\subseteq\F_{2^m}^d$. For a uniform $\xi\in\F_{2^m}$, the set $\{x(\xi,Y):Y\in\mathcal A\}$ has expected size at least $\bigl(1-\varepsilon'_j-(|\mathcal A|-1)\varepsilon''_j\bigr)|\mathcal A|$.
\end{lemma}

\begin{proof}
Put $J=2^{m-\eta}$ and $D=2^m-C(f-1)J-C\lfloor(|\mathcal A|-1)/J^{f-1}\rfloor$, so that $2^{-m}D\ge1-\varepsilon'_j-(|\mathcal A|-1)\varepsilon''_j$. We may assume that $\mathcal A\ne\emptyset$ and $D>0$. For $Y\in\mathcal A$ and $k<f$ define the polynomial
\[Y^{(k)}(X)=\sum_{h<d}Y_h^{J^k}X^{(J^kh)\bmod C}.\]
Since $\xi_k^{J^k}=\xi$, we have $Y^{(k)}(\xi)=x_k^{J^k}$. So it suffices to show that there are at least $D|\mathcal A|$ different points $(\xi,Y^{(0)}(\xi),\dots,Y^{(f-1)}(\xi))$.

Suppose that there are fewer. Write each integer $0\le i<|\mathcal A|$ as $\sum_{k<f}i_kJ^k$, where $0\le i_k<J$ for $k<f-1$. By linear algebra there are polynomials $\psi_i(X)$ of degree below $D$, not all zero, such that for every $Y\in\mathcal A$ the polynomial
\begin{equation}\label{eq:guv}
\sum_{i<|\mathcal A|}\psi_i(X)\prod_{k<f}Y^{(k)}(X)^{i_k}
\end{equation}
vanishes on $\F_{2^m}$. Its degree is below $2^m$, so it is the zero polynomial. This remains true when the $\psi_i$ are divided by their greatest common divisor, so we may assume that they have no common root.

Let $\vartheta$ be a primitive $C$-th root of unity in an extension of $\F_{2^m}$. Since $2$ is a primitive root modulo every power of $3$, the degree of $\vartheta$ over $\F_{2^m}$ is $(2C/3)/\gcd(2C/3,m)\ge d$. So the elements $Y^{(0)}(\vartheta)$, $Y\in\mathcal A$, are different. Since $Y^{(k)}(\vartheta)=Y^{(0)}(\vartheta)^{J^k}$, substituting $\vartheta$ in~\eqref{eq:guv} shows that they are roots of $\sum_i\psi_i(\vartheta)Z^i$. This is a non-zero polynomial in $Z$ of degree below $|\mathcal A|$, a contradiction.
\end{proof}

We continue with a variant of the leftover hash lemma. For constant $X$, its hypothesis is that $Y$ has min-entropy at least $X$.

\begin{lemma}\label{lem:hash}
Let $(X,Y)$ be a random element of $\R\times\F_{2^m}^d$ such that $\E\bigl(2^X\ind{Y=y}\bigr)\le1$ for all $y$. Then
\[\E_{\xi,\zeta}\mathsf D_{\iota_j}\bigl(\mathsf{hash}_{\xi,\zeta}(Y)\bigr)\le\E\min(1,2^{T_j-X})+\varepsilon'_j+84\cdot2^{T_j}\varepsilon''_j+2^{-60}.\]
\end{lemma}

\begin{proof}
Let $P$ be the distribution of $Y$, and let $P_\xi$ be its image under $x(\xi,\cdot)$.

\step{1}{the condenser} We claim that for every $s>0$,
\begin{equation}\label{eq:excess}
\E_\xi\|(P_\xi-s)_+\|_1\le\E(1-s2^X)_++\varepsilon'_j+\min(1,\varepsilon''_j/s).
\end{equation}
By hypothesis $P(y)-s\le\E\bigl((1-s2^X)\ind{Y=y}\bigr)$, so replacing $P$ by $\min(P,s)$ removes a mass of at most $\E(1-s2^X)_+$. What remains is a convex combination of measures that have mass $s$ on each element of a set $\mathcal A$ with $|\mathcal A|\le\lceil1/s\rceil$. For such a measure the left-hand side is at most $s|\mathcal A|\min(1,\varepsilon'_j+\varepsilon''_j/s)$, by Lemma~\ref{lem:condenser}. The claim follows because the left-hand side is convex in $P$ and the average of $s|\mathcal A|$ is at most $1$.

\step{2}{the linear map} Fix $\xi$, and put $s^*=2^{-T_j-1}$ and $P'=\min(P_\xi,s^*)$. Let $P''_\zeta$ be the image of $P'$ under the map~\eqref{eq:hash}, and let $U$ be the uniform measure of the same mass. For $\alpha\ne0$, the inner product of $\alpha$ with the right-hand side of~\eqref{eq:hash} is
\[\ip\alpha{x''}+\tr\bigl(\phi_\alpha(\zeta)\,x'\bigr),\]
where $\tr$ is the trace of $\F_{2^v}$ over $\F_2$ and $\phi_\alpha$ is a non-constant polynomial of degree at most $d'$. So each linear form in $(x_0,\dots,x_{f-1})$ arises from at most $d'$ pairs $(\alpha,\zeta)$, and Parseval's identity gives
\[\E_\zeta2^{\ell_j}\|P''_\zeta-U\|_2^2\le d'2^{fm-v}\|P'\|_2^2\le4\iota_j2^{T_j}\|P'\|_2^2.\]
Since $(y-\iota)_+\le y^2/(4\iota)$ for all real $y$, it follows that
\[\E_\zeta\mathsf D_{\iota_j}\bigl(\mathsf{hash}_{\xi,\zeta}(Y)\bigr)\le\|(P_\xi-s^*)_+\|_1+\frac{\|P'\|_2^2}{2s^*}=\frac1{s^*}\int_0^{s^*}\|(P_\xi-s)_+\|_1\,ds .\]

\step{3}{the average} Now apply~\eqref{eq:excess}. The average of $(1-s2^X)_+$ over $s\in[0,s^*]$ is at most $\min(1,2^{T_j-X})$. Splitting the interval at $2^{-60}s^*$ shows that the average of $\min(1,\varepsilon''_j/s)$ is at most $2^{-60}+42\,\varepsilon''_j/s^*$.
\end{proof}

\subsection{Extraction}

For each stage $j$ fix two more real parameters $\chi,\nu>0$, to be used only in the analysis. Let $k_0=\min(2^r,\lfloor2^{i_j-1}\rfloor2^g)$ and
\begin{align}
H_j&=\frac{\nu\chi}{p_j}+\frac qL\log M(k_0,\chi)+\frac{\Upsilon q}b+120,\label{eq:H}\\
\varepsilon_j&=\sum_{k\ge1}2^{-k}\operatorname{tail}^-\Bigl(\nu,\frac{T_j+k}\chi\Bigr)+\varepsilon^{\mathrm{ov}}_j+\varepsilon'_j+84\cdot2^{T_j}\varepsilon''_j+2^{-59}.\label{eq:eps}
\end{align}

\begin{proposition}\label{prop:extract}
Fix $\msgs$ and a stage $j$. Let $\mathcal A$ be a set of at least $2^{H_j}$ strings $\omega$ on which $\sigma_0$, the state of stage $j$ and the bits of $t$ in the rows of $\Excl_j(\omega)$ are constant, and let $\omega$ be uniform on $\mathcal A$. Then the average of $\mathsf D_{\iota_j}(F'_j(\omega,u))$ over all seeds $u$ for stage $j$ is at most $\varepsilon_j+\Pr[t\text{ is exceptional}]$.
\end{proposition}

\begin{proof}
We identify $\mathcal A$ with a set of public strings and order the rows. For a row $\varrho$ in a bucket $\beta$ of the stage, let $Z_\varrho$ be the set of positions $z$ for which $z''$ is a prefix of a point of $\mathcal P_\beta$. The hull is spanned by at most $i_j$ points, so $|Z_\varrho|\le k_0$. Put $M=M(k_0,\chi)$.

For $t\in\mathcal A$ let $P_t(\varrho,z)$ be the probability that a uniform element of $\mathcal A$ has the same symbol as $t$ in row $\varrho$ at position $z$, given that it agrees with $t$ on the earlier rows. We truncate the information content of this symbol at $\chi$: put $G_t(\varrho,z)=0$ for $z\in Z_\varrho$, and otherwise
\[G_t(\varrho,z)=-\log\bigl(2^{-\chi}+(1-2^{-\chi})P_t(\varrho,z)\bigr).\]
Then $0\le G_t\le\min(\chi,-\log P_t)$. In particular $G_t$ vanishes on the excluded rows.

\step{1}{all symbols} For fixed earlier rows, the sum of $\prod_z2^{-G_t(\varrho,z)}/\operatorname{mult}(t_\varrho)$ over the possible values of $t_\varrho$ is at most $M$, by Lemma~\ref{lem:code}. Summing over the $q/L$ rows from the last to the first gives
\[\sum_{t\in\mathcal A}\frac1{\operatorname{mult}(t)}\prod_{\varrho,z}2^{-G_t(\varrho,z)}\le M^{q/L}.\]
By Markov's inequality, all but a fraction $2^{-60}$ of the $t\in\mathcal A$ are exceptional or satisfy
\begin{equation}\label{eq:total-information}
\sum_{\varrho,z}G_t(\varrho,z)\ge H_j-\frac qL\log M-\frac{\Upsilon q}b-120=\frac{\nu\chi}{p_j}.
\end{equation}

\step{2}{the sampled symbols} Let $X(t,\pi)$ be the sum of $G_t(\varrho,z)$ over the rows $\varrho\in\Samp_j(\pi)$, where $z$ is the addressed position. For fixed $t$ and uniform $\pi$, the variable $X/\chi$ is a sum of $\theta$-wise independent terms in $[0,1]$, one for each bucket. If~\eqref{eq:total-information} holds, its expectation is at least $\nu$ by Lemma~\ref{lem:sampling}. Since
\[\min(1,2^{T_j-X})\le\sum_{k\ge1}2^{-k}\ind{X\le T_j+k},\]
Lemma~\ref{lem:tail} then bounds $\E_\pi\min(1,2^{T_j-X})$ by the sum over $k$ in~\eqref{eq:eps}.

\step{3}{the compacted string} Fix a sampler seed $\pi$ that does not overflow. The set of buckets that are successful under $\pi$ is constant on $\mathcal A$. If another bucket has a sampled row $\varrho$, then $\varrho$ is excluded or the addressed position lies in $Z_\varrho$, so the bucket contributes $0$ to $X$. By Lemma~\ref{lem:overflow}, a value $y$ of the compacted string $Y$ prescribes the symbols of all successful buckets. Hence
\[2^X\ind{Y=y}\le\prod_{(\varrho,z)}\frac{\ind{V(t_\varrho,z)\text{ is the prescribed symbol}}}{P_t(\varrho,z)},\]
where the product is over the addressed rows and positions of the successful buckets. These rows are different, and each factor has expectation at most $1$ given the earlier rows. So $(X,Y)$ satisfies the hypothesis of Lemma~\ref{lem:hash}. Apply that lemma and average over $\pi$, using Steps~1 and~2 and Lemma~\ref{lem:overflow}.
\end{proof}



%% ---- kernel.tex ----
\section{From circuits to cubic multigraphs}\label{sec:kernel}
We establish the kernel size and the reduction needed when many inputs lie on a single edge.

Multigraphs are finite, with loops and parallel edges allowed. Every edge, including a loop, consists of two \emph{half-edges}. A multigraph is \emph{cubic} if each vertex has three half-edges.

\subsection{A normal form}

We consider Boolean functions $A(\omega,p)$, where $\omega$ has $q'\ge2$ bits and the possibly empty string $p$ is hard-wired into the functions at the gates. Later, $\omega$ will contain the public string.

\begin{definition}[circuit graph in normal form]\label{def:wiring}
A \emph{circuit graph of size $S$} is a directed acyclic graph whose \emph{nodes} are $q'$ \emph{inputs}, one for each bit of $\omega$, and $S$ \emph{gates}, numbered from $1$ to $S$, such that
\begin{enumerate}[label=(\roman*)]
\item each gate reads two different nodes, which are inputs or gates with smaller numbers;
\item each gate other than gate $S$, the \emph{output}, is read by some gate; and
\item for each $\tau\le S$, at most $1+\log S$ of the first $\tau$ gates are read by none of the first $\tau$ gates. We call these the \emph{sinks} of the first $\tau$ gates.
\end{enumerate}
A Boolean function $A(\omega,p)$ is \emph{computable on} this graph if for each $p$ one can assign functions $\bits^2\to\bits$ to the gates so that the output computes $A(\cdot,p)$.
\end{definition}

\begin{lemma}[normal form]\label{lem:normal}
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
\begin{equation}\label{eq:kernel-size}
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

\begin{lemma}\label{lem:reduce}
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

\emph{The total redundancy is less than $s$.} It suffices to show that a positive total redundancy can be decreased by appending a gate that reads the output and another node $v$, and passes on the value of the output. This preserves the conditions of Definition~\ref{def:wiring}. In $\widehat G$ it subdivides the edge into the root and the edge that takes the value of $v$ to its last successor, and joins the two new vertices.
\begin{itemize}
\item If some formula contains a gate, let $v$ be a node that its last gate reads. A path with $k$ inner vertices is replaced by three paths: two that together have $k-1$ inner vertices, and one that has two.
\item Otherwise some path has $k\ge3$ inner vertices. If one of them is a gate that is read by another of them, let $v$ be this gate. If not, they are a fan-out vertex and two gates, which are the only successors of an input $v$. In both cases the path is divided between two inner vertices.
\end{itemize}
The sum of $\min(k,2)$ over all pieces increases, and the number of inputs stays the same.
\end{proof}



%% ---- chain.tex ----
\section{The halves take turns}\label{sec:security}
We consider a circuit equipped with a coloring. Fix valid parameters and let $q'=q+\ell_0$ be the length of $\omega=(\sigma_0,t)$. In keeping with the ideal distribution, we take $(\omega,\msgs)$ to be uniform. By Lemma~\ref{lem:state}, the seeds $\sigma_j$ are functions of $(\omega,\msgs)$.

\subsection{A condition on the coloring}

A distinguisher reads $\omega$, the messages $\msgs$ and a challenge $\mathbf{k}\in\bits^{128}$ that is either the key or uniform. We use the circuit graphs of Definition~\ref{def:wiring} with $p=(\msgs,\mathbf k)$, meaning that the functions at the gates are determined by $\msgs$ and $\mathbf k$. For the gates of one interval, we apply the following bound in the style of Nechiporuk~\cite{Nec66}.

\begin{lemma}[number of subfunctions]\label{lem:subfunctions}
Let $f(x,a)\in\bits^w$ be computed by a circuit with $D$ gates, whose inputs are divided into \emph{variables} $x$ and \emph{parameters} $a$. Then there are at most $2^{\varphi D+w}$ different subfunctions $f(\cdot,a)$, where $\varphi=1$.
\end{lemma}

**Proof of this elementary version.** Retain just the d ≤ D gates ancestral to the outputs. Let r be the number of distinct gate nodes chosen directly as outputs. At least d−r of the 2d input slots of retained gates read another retained gate, since every retained gate not chosen directly as output is used. At most d+r slots remain available for parameter bits. At most w−r additional parameter bits are direct outputs. Thus the parameters affect this vector through at most d+w bits, which proves the stated count. This argument applies with the gate truth tables fixed as in the cell-counting argument below.

\begin{definition}[times and colors]\label{def:surplus}
Consider a circuit graph of size $S$, integers $0=\tau_0\le\tau_1\le\dots\le\tau_K=\tau_{K+1}=S$, called \emph{times}, and a coloring of the nodes with $\pm1$. Let $P_j$ be the set of the first $\tau_j$ gates, and call $P_j\setminus P_{j-1}$ the $j$-th \emph{interval}. For $1\le j\le K$ let
\begin{itemize}
\item $V_j$ be the set of nodes of color $(-1)^j$;
\item $L_j=V_j\cap(P_j\setminus P_{j-1})$ be the set of gates of this color in the $j$-th interval;
\item $X_j$ be the set of nodes in $V_j$ that are read by a gate in $P_j\setminus V_j$; and
\item $I_j$ be the set of inputs that lie in $V_j$ or are read by no gate in $P_{j+1}$.
\end{itemize}
With $\delta_j$ from~\eqref{eq:delta}, put
\[
h_j=(1-\delta_j)|I_j|-|X_j|-\varphi|L_j| .
\]
\end{definition}

The quantity $h_j$ can be loosely interpreted as a lower bound on the conditional min-entropy of the inputs $I_j$, given the excluded rows and everything that the nodes in $V_j$ could send to the other color up to time $\tau_j$. In the theorem below, we also refer to $\Delta_j$ from~\eqref{eq:delta}, $s_j$ and $\varepsilon^{\mathrm{ov}}_j$ from~\eqref{eq:overflow}, $H_j$ and $\varepsilon_j$ from~\eqref{eq:H} and~\eqref{eq:eps}, and
\begin{equation}\label{eq:advantage}
\varepsilon=\frac{17}{16}\biggl(2^{-45}+\sum_{j=1}^K\bigl(\varepsilon_j+\varepsilon^{\mathrm{ov}}_j+2^{-49}\bigr)\biggr).
\end{equation}

\begin{theorem}\label{thm:chain}
Suppose that a Boolean function $A(\omega,\msgs,\mathbf{k})$ is computable on a circuit graph for which some choice of the times $\tau_j$ and of the coloring satisfies
\begin{equation}\label{eq:surplus}
h_j\ge H_j+\ell_0+52+\Delta_j+s_{j+1}\qquad(1\le j\le K).
\end{equation}
Then, for uniform and independent $\omega$, $\msgs$ and $U\in\bits^{128}$,
\[
\bigl|\Pr[A(\omega,\msgs,\sigma_K)=1]-\Pr[A(\omega,\msgs,U)=1]\bigr|\le\varepsilon .
\]
\end{theorem}

\subsection{What one half knows about the other}
We consider two values of $\omega$ equivalent for stage $j$ if they look the same to the half outside $V_j$, even when it has the following gift. The strategy in that gift is the function $M_j$ below. The argument uses two facts about the gift. Lemma~\ref{lem:rectangle} shows that it is determined by what the half $V_j$ knew when the previous stage ended. Lemma~\ref{lem:cells} shows that it is short and that most equivalence classes are large as a result.

In this subsection and the next, we work with a fixed choice of circuit graph, times and coloring satisfying~\eqref{eq:surplus}. For each $(\msgs,\mathbf{k})$, we fix functions at the gates according to Definition~\ref{def:wiring}. Note that the objects defined below depend on $(\msgs,\mathbf{k})$. Let $X_j^+=X_j$, except that the output is added to $X_K^+$ if it lies in $V_K$.

We view the gates in $L_j$ as a circuit whose inputs are the other nodes read by these gates and whose outputs are $X_j^+\cap L_j$. An input of this circuit is a parameter if it lies in $V_j$ and is either a bit of $t$ or a gate in $P_{j-1}$. The variables are the remaining inputs of the circuit, which are bits of $\sigma_0$ or lie outside $V_j$. Let $M_j(\omega)$ be the subfunction, from the variables to the outputs, that results when the parameters have their values under $\omega$.

\begin{definition}\label{def:equivalent}
We write $\omega\sim_j\omega'$ if $\omega$ and $\omega'$ agree on $\sigma_0$ and on the inputs outside $I_j$, give the same values to the nodes in $X_j^+\setminus L_j$, and satisfy $M_j(\omega)=M_j(\omega')$. Put $\mathcal Z_j(\omega)=\{d\in\F_2^{q'}:\omega+d\sim_j\omega\}$.
\end{definition}

Part~(b) of the next lemma is a form of the rectangle property in communication complexity, with the two colors acting as the parties.

\begin{lemma}\label{lem:rectangle}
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

\begin{lemma}\label{lem:cells}
Let $1\le j\le K$, and fix $\mathbf{k}$ and $u'$.
\begin{enumerate}[label=\textup{(\alph*)}]
\item For each $\msgs$, the sets $\mathcal C_{j,u'}(\omega)$ form a partition of $\bits^{q'}$. On each of them the seeds $\sigma_0,\dots,\sigma_{j-1}$ are constant, and so are the states of stage $j$ and, if $j<K$, of stage $j+1$.
\item For uniform $(\omega,\msgs)$, the probability that $|\mathcal C_{j,u'}(\omega)|<2^{H_j}$ and the sampler seed of $u'$ does not overflow in stage $j+1$ is at most $2^{-50}+2^{-51}$.
\end{enumerate}
\end{lemma}

\begin{proof}
(a) Let $\omega'\in\mathcal C_{j,u'}(\omega)$. By Lemma~\ref{lem:state}, $\Excl_j(\omega)$ contains all rows that are used under $\omega$ before stage $j$. By induction over the stages, $\omega'$ gives the same seeds $\sigma_0,\dots,\sigma_{j-1}$ as $\omega$, and these determine the two states. In particular $\Excl_j(\omega')=\Excl_j(\omega)$, so $\mathcal C_{j,u'}(\omega')=\mathcal C_{j,u'}(\omega)$.

(b) Let $I$ be the set of bits of $t$ in $I_j$, so that $|I|\ge|I_j|-\ell_0$. This set does not depend on $\msgs$. Call a part of the partition \emph{typical} if the rows in $\Excl_j$ contain at most $\delta_j|I|+\Delta_j$ bits of $I$. By Lemma~\ref{lem:excluded}, $\omega$ lies in a typical part except with probability $2^{-50}$.

Fix $\msgs$ such that the sampler seed of $u'$ does not overflow, and fix all inputs outside $I$. A decision tree can query the bits of $I$ in the rows used in stage $1$, then those in the rows used in stage $2$, and so on up to stage $j-1$, and finally the remaining bits of $I$ in the rows of $\Excl_j$. On a typical part it makes at most $\delta_j|I|+\Delta_j$ queries, and at most $2^{\delta_j|I|+\Delta_j}$ leaves have at most this depth. A part is determined by its leaf, by the at most $s_{j+1}$ bits in the rows of $\Samp_{j+1}(u')$, by the values on $X_j^+\setminus L_j$ and by $M_j$. By Lemma~\ref{lem:subfunctions} and~\eqref{eq:surplus}, the binary logarithm of the number of typical parts is at most
\[
\delta_j|I_j|+\Delta_j+s_{j+1}+|X_j|+1+\varphi|L_j|=|I_j|-h_j+\Delta_j+s_{j+1}+1\le|I|-H_j-51 .
\]
So the typical parts with fewer than $2^{H_j}$ elements cover at most a fraction $2^{-51}$ of $\bits^I$.
\end{proof}

\subsection{The induction over the stages}
Each stage works well with an independent uniform seed (Step~1). Its true seed is nearly as good, because it is nearly uniform given everything that decides how well the stage works (Step~2).

We now prove Theorem~\ref{thm:chain}. Fix $\mathbf{k}$, and put $\varkappa=1+\iota_1=17/16$. For $u\in\bits^{\ell_{j-1}}$ and $u'\in\bits^{\ell_j}$ define the density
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

Let $j<K$, fix $\msgs$, and let $u$ be either a fixed seed or $\sigma_{j-1}(\omega)$. In both cases $u$ is constant on each set $\mathcal C_{j,u'}(\omega)$, by Lemma~\ref{lem:cells}(a). So if, for each $u'$, a function $G(\cdot,u')$ is constant on these sets, then
\begin{equation}\label{eq:density}
\E_\omega G\bigl(\omega,F_j(\omega,u)\bigr)=\sum_{u'}\E_\omega\ind{F_j(\omega,u)=u'}\,G(\omega,u')=\E_{\omega,u'}Q_j(\omega,u,u')\,G(\omega,u'),
\end{equation}
where $u'$ is uniform in the last expectation. In particular,
\begin{equation}\label{eq:density-excess}
\E_\omega\psi_{j,u}(\omega)=\E_{\omega,u'}\bigl(Q_j(\omega,u,u')-\varkappa\bigr)_+ .
\end{equation}

\step{1}{$\bar\psi_j\le\varepsilon_j+\varepsilon^{\mathrm{ov}}_{j+1}+2^{-49}+2^{-45}\ind{j=K}$}
First let $j<K$. The set $\mathcal C=\mathcal C_{j,u'}(\omega)$ depends on $u'$ only through its sampler seed. Fix $\msgs$, $\omega$, this sampler seed and all of $u$ except its offset. The equation $F_j(\omega',u)=u'$ says that $F'_j(\omega',u)$ equals $u'$ with the offset added to its first bits. The offset is as long as the fixed part of $u'$, so this string is uniform over the choice of the offset and of the rest of $u'$. The average of the term in~\eqref{eq:density-excess} over these choices is therefore $\mathsf D_{\iota_j}(F'_j(\omega',u))$, for $\omega'$ uniform in $\mathcal C$. Likewise, the average of $\psi_{K,u}(\omega)$ over the offset is the statistical distance of $F'_K(\omega',u)$ from uniform, which is at most $2^{-45}+\mathsf D_{\iota_K}(F'_K(\omega',u))$.

If $|\mathcal C|\ge2^{H_j}$, then by Lemma~\ref{lem:cells}(a) and Proposition~\ref{prop:extract} the average of the divergence over $u$ is at most $\varepsilon_j$ plus the fraction of exceptional public strings in $\mathcal C$. The sets $\mathcal C$ form a partition, so this fraction is at most $2^{-60}$ on average over $\omega$. By Lemmas~\ref{lem:overflow} and~\ref{lem:cells}(b), the case $|\mathcal C|<2^{H_j}$ has probability at most $\varepsilon^{\mathrm{ov}}_{j+1}+2^{-50}+2^{-51}$.

\step{2}{$\psi^*_1=\bar\psi_1$, and $\psi^*_j\le\varkappa\bar\psi_j+\psi^*_{j-1}$ for $j\ge2$}
Fix $\msgs$. The set $\mathcal C_{j,u'}(\omega)$ consists of the $\omega+d$ for which $d\in\mathcal Z_j(\omega)$ vanishes on the rows in $\Excl_j(\omega)\cup\Samp_{j+1}(u')$, and the state of stage $j$ is constant on it. So by Lemma~\ref{lem:state}, $\psi_{j,u}(\omega)$ is determined by
\[
\mathcal Z_j(\omega),\qquad\text{the state of stage }j,\qquad\text{the contents of the rows in }\Samp_j(u).
\]
For $j=1$ none of these depends on $\sigma_0$, by Lemma~\ref{lem:rectangle}(c), and so $\psi^*_1=\bar\psi_1$. For $j\ge2$ all three are constant on $\mathcal C_{j-1,u}(\omega)$, by Lemmas~\ref{lem:rectangle}(b) and~\ref{lem:cells}(a). So \eqref{eq:density} and~\eqref{eq:density-excess}, for stage $j-1$ and its true seed, give
\[
\E_\omega\psi_{j,\sigma_{j-1}}(\omega)=\E_{\omega,u}Q_{j-1}(\omega,\sigma_{j-2},u)\,\psi_{j,u}(\omega)\le\varkappa\E_{\omega,u}\psi_{j,u}(\omega)+\E_\omega\psi_{j-1,\sigma_{j-2}}(\omega).
\]
Now average over $\msgs$.

\step{3}{the output}
By Steps~1 and~2, $\psi^*_K\le\varepsilon$ for every $\mathbf{k}$. By Lemma~\ref{lem:rectangle}(a), the output $A(\omega,\msgs,\mathbf{k})$ is constant on $\mathcal C_{K,\mathbf{k}}(\omega)$, and on this set $\sigma_K=\mathbf{k}$ has probability at least $2^{-128}(1-\psi_{K,\sigma_{K-1}}(\omega))$. So for $y\in\bits$,
\[
\Pr[A(\omega,\msgs,\mathbf{k})=y,\ \sigma_K=\mathbf{k}]\ge2^{-128}\bigl(\Pr[A(\omega,\msgs,\mathbf{k})=y]-\varepsilon\bigr).
\]
Summing over $\mathbf{k}$ gives $\Pr[A(\omega,\msgs,\sigma_K)=y]\ge\Pr[A(\omega,\msgs,U)=y]-\varepsilon$ for both values of $y$.\qed



## Section 13. Facts about the reduced case used in transfer.md

Let S be the circuit size in Section 11. We apply its reduction lemma with s=S⁺−S. The first case uses the following lemma.

\begin{lemma}\label{lem:few-subfunctions}
Let $A(\omega,\msgs,\mathbf k)$ satisfy Lemma~\ref{lem:reduce}\textup{(i)} with $s\le q/10$. If the right-hand side of~\eqref{eq:surplus} is at most $q/2$ for $j<K$ and at most $(1-4\delta_K)s$ for $j=K$, then $A$ satisfies the conclusion of Theorem~\ref{thm:chain}.
\end{lemma}

\begin{proof}
Theorem~\ref{thm:chain} allows any number of gates, and its proof does not use conditions (ii) and (iii) of Definition~\ref{def:wiring}. Compute $A$ by two universal circuits, that is, graphs on which every function of their inputs is computable. The first reads $J$ and outputs the index of the subfunction, which has $|J|-s$ bits. The second reads this index and the other inputs. Let these circuits be the intervals $K-1$ and $K$, and let $V_K$ consist of $J$ and the first circuit. Then all $L_j$ are empty, and $h_K\ge(1-\delta_K)|J|-(|J|-s)\ge(1-4\delta_K)s$. For $j<K$ the set $X_j$ is empty and $I_j$ contains all inputs outside $J$, so $h_j\ge q/2$.
\end{proof}

In the other case apply the reduction with s=S⁺−S. For 0≤j≤K+1, write u_j for the number of the q′ inputs unread by the first τ_j gates of the original circuit. In particular u_(K+1)=u_K. The reduction appends at most s gates and preserves the set of inputs read. Use the extended graph to choose the colors, then restrict the colors back to the original inputs and S gates for the chain theorem. Every communication into an original prefix is still witnessed by a path of the extended graph. Use the actual extended size in the next formulas. Write S* for the actual number of gates after reduction. In the next two observations only, replace S⁺ by S* throughout. No extra padding or new input read is needed.

Form the graphs $\widehat G$ and $G$ of Section~\ref{sec:kernel} from the reduced circuit graph. There are $S^+$ gates here and $G$ has $N=2(S^+-q'+u_K+1)$ vertices. The appended gates belong to no interval.

Order the gates and fan-out vertices by time, with each gate after the fan-out vertices of the same time, and put the root last. The path of every edge of $G$ then enters its later endpoint. We \emph{assign} to a vertex $v$ of $G$ the vertex $v$ itself, and the inner vertices and inputs of its loop and of its edges to later vertices. Let $a_v$ be the number of these inputs, and let $o_v$ be the number of edges from $v$ to later vertices minus the number of those to earlier vertices. Every vertex other than the root has an edge to a later vertex, and if there are three, then each path that enters the vertex has an inner fan-out vertex. So at most five gates are assigned to $v$, and one of the following holds:
\begin{equation}\label{eq:vertex-cases}
o_v=-1,\ a_v\le2;\qquad o_v=1,\ a_v\le4;\qquad o_v=3,\ 1\le a_v\le6 .
\end{equation}
A vertex with a loop is in the first case if it is the root, and otherwise in the second.

For fixed times, declare the root and vertices with time greater than τ_j late. An edge with a late endpoint is late.

\step{2}{the late edges} We claim that the number of late edges is
\begin{equation}\label{eq:late-monotone}
n\ge2(S^+-\tau_j-u_j+u_K)-\log S .
\end{equation}
Each of the $2(S^+-\tau_j)$ edges of $\widehat G$ that enter late gates lies in the piece of a late edge. Such a piece contains two of them for each late inner gate, and this gate is the only successor of an input. The piece contains at most one more, unless its path enters late gates at both ends. In that case the input at its inner fan-out vertex is read by no gate in $P_j$, or its inner gate is a sink of $P_j$. There are $u_j-u_K$ inputs in $\widehat G$ that $P_j$ does not read and at most $1+\log S$ sinks, and the loop at the root is a further late edge. This proves~\eqref{eq:late-monotone}.

With n bounded below this way, the combination −cN+(2c/3)n used in transfer.md has a resulting lower bound with coefficient −2c+4c/3<0 on the actual extended size. It is therefore safe to substitute S⁺ there. This is the only use of padding in the estimate.
