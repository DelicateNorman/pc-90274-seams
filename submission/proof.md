# Reflected columns for counting jammed states on the square lattice

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)  
Physics Commons PC-90274 — Partial result

Let $Z_L$ count maximal independent sets on the nearest-neighbor square torus of even side $L$, with $N=L^2$. Such a set is a jammed state: every site is occupied or has an occupied neighbor. As in [1], let $Y$ be the number occupied under the uniform law on these sets, and $X$ the number under sequential adsorption (inspect sites in uniform random order and accept if no occupied neighbor). Logs are natural.

**Theorem.** With $R=14941/1000$,
$$
 s=\limsup_{L\to\infty,\ L\ {\rm even}}\frac{\log Z_L}{N}
 \ \le\ \frac{\log R}{12}<0.32511\log 2 . \tag{1}
$$
The same upper bound holds for the log count per site on open rectangles as both sides diverge. For some $c>0$ and every sufficiently large even $L$,
$$
 \Pr(X\le j)\le e^{-cN}\Pr(Y\le j)
 \qquad(0\le j\le 0.3025 N,\ j\text{ integral}). \tag{2}
$$

Our earlier [2] gave the cap $\log(317/20)/12$ and the lower-tail comparison through $0.297$. Qian [3] sharpened the **individual** probability exponent, giving $0.2973$ with that cap. We improve the **count**, using [3] for (2). With just the individual bound of [2] our new count gives $0.302$. The upper-tail part of [1] was already proved in [2]. For the lower tail the interval $(0.3025,0.3311)$ in density remains unresolved here; see [2] above that interval. The comparisons on paths and cycles in [4] concern other graphs.

## 1. A signed column factorization

We use a transfer matrix and a Frobenius bound as in [2,5,6], but change **what is shared at the cut**. Instead of identifying two adjacent columns on two strips, put a symmetric local form at the cut column. The form is indefinite. Factoring it with signs will leave two modified columns in a periodic strip. On those columns an entire run of requests can be treated at once.

Fix even height $L\ge4$ with vertical periodicity. Use binary column vectors $x$ with no adjacent ones, identified with sets of row indices. Let $M(x)$ consist of indices not covered vertically, meaning no one in $x$ at that index or either neighbor. States are
$$
 (x,a),\qquad a\subseteq M(x),\quad a\text{ independent on the vertical cycle}.
$$
Here $a$ records one neighboring column on the positions asking for horizontal help. Define real symmetric zero-one matrices
$$
 \begin{aligned}
 B_{(x,a),(y,b)}&=\mathbf1\{x=y,\ a\cup b=M(x)\},\\
 C_{(x,a),(y,b)}&=\mathbf1\{x\cap y=\varnothing,\ a=y\cap M(x),\ b=x\cap M(y)\}.
 \end{aligned}
$$
Thus $Z_L=\operatorname{tr}((BC)^L)$. Indeed each $C$ joins two compatible columns and fixes both facing records uniquely. Each $B$ keeps the column and tests domination from the two sides. Conversely all the records are forced by a valid configuration on the labeled torus.

### Runs and their replacement

For fixed $x$, its $B$ block is a tensor product over connected runs of $M(x)$: independence within the records also separates by these runs. Empty $M(x)$ gives scalar one. We choose a factorization
$$
 B=U J U^T,\qquad J\text{ diagonal with entries }\pm1,\qquad P=U U^T .
$$
Use direct sums over $x$ and tensor products of the following run factorizations. Rectangular $U$ is allowed.

* On a singleton, in order $0,1$, the local matrices are
$$
 B_1=\begin{pmatrix}0&1\\1&1\end{pmatrix},\qquad
 P_1=\begin{pmatrix}1/2&1/4\\1/4&17/8\end{pmatrix}.
$$
Indeed $P_1$ is positive definite and $B_1 P_1^{-1} B_1=P_1$. Diagonalize the symmetric involution $P_1^{-1/2}B_1P_1^{-1/2}=OJO^T$ and use $U_1=P_1^{1/2}O$.

* On a run of length at least two, $B$ has just two nonzero entries, interchanging the two alternating strings. For each adjacent pair of indices the two records must between them cover both, and each can cover at most one. So they split the pair, forcing alternation and opposite strings. This includes a full cycle since $L$ is even. Take the replacement diagonal, supported only on the alternating strings, with entry
$$
 (4/7)^{\#0-\#1}
$$
on each. Their weights are reciprocal. Thus on that two-dimensional support we again have $BP^{-1}B=P$ for the local matrices. Use the same construction and extend by zero rows.

### Reflection

With $S=U^T C U$ the nonzero eigenvalues of $BC$ are those of $JS$ with multiplicities, by the rectangular product identity. The number of original states is at most $4^L$. For each fixed $k\ge2$,
$$
 \begin{aligned}
 Z_L&\le 4^L \rho(BC)^L
       \le 4^L D_{L,k}^{L/(2k)},\\
 D_{L,k}&=\|(JS)^k\|_F^2
 =\operatorname{tr}\big[P C (BC)^{k-1}P C (BC)^{k-1}\big].
 \end{aligned}\tag{3}
$$
Indeed the spectral radius of the power is at most its Frobenius norm. Drop the first orthogonal $J$ from the norm. What remains is the symmetric word $S J S\cdots J S$ with $k$ copies of $S$. In the trace of its square, two joins now have $UU^T$ while the internal ones have $UJU^T$. This is (3); there is no divisibility requirement on $L$.

The trace $D_{L,k}$ is a nonnegative weighted count on a torus of width $2k$ and height $L$. All columns are independent, neighboring columns are disjoint, and every site in an ordinary column must be dominated or occupied. In columns 0 and $k$, called seams, use the $P$ rule instead of testing horizontal help at vertically uncovered indices. The records are still forced by the $C$ steps.

In fact these bounds converge in width. Write $h_k=\limsup_{L\to\infty,\ L\ {\rm even}}(\log D_{L,k})/(2kL)$. Then
$$
 s\le h_k\le s+O(1/k).
$$
The first inequality follows from (3). Each nonzero weight is at most $(17/8)^{2L}$. Tile a much larger even square torus of side a multiple of $2k,L$ by these rectangles, choosing a contributing configuration independently on each. Clear the outermost rows and columns in each tile, then extend the independent union greedily. Outside the frame, its immediate neighbors and the two seam columns, all original bits persist: empty sites there were already dominated by retained ones. Hence the number of preimages per tile, given the final pattern, is at most $2^{O(k+L)}$. Taking the large-square limit gives $(\log D_{L,k})/(2kL)\le s+O(1/k+1/L)$, as claimed.

## 2. Exact row computation for $k=6$

We give the full rules for **submission/verify.py**. Read the modified torus of (3) by rows, with $n=2k=12$ columns. Use cyclic row masks. For every independent row $x$, let $E(x)$ be the empty sites without an occupied horizontal neighbor in ordinary columns, together with **all** empty seam sites. With preceding row $z$, a state at $x$ contains
$$
 x,\qquad u=E(x)\setminus z,
$$
and two flags described below. For a next row $y$ require independence, $y\cap x=\varnothing$ and $r\subseteq y$ with $r=u\setminus\{0,k\}$. Update to $(y,E(y)\setminus x)$, discarding if the new ordinary request set is not independent. This tests precisely what remains of ordinary domination. In the code one extends $r$ to $y$ by taking any independent subset outside $x$ and the closed horizontal neighborhood of $r$. The independent-subset recursion excludes a selected bit or takes it and excludes its neighbors.

### Seam flags

For each seam, the current position is vertically uncovered exactly when its bit is in $u\setminus y$. Record symbol $j=-1$ otherwise; on an uncovered position let $j=0,1,2$ count occupied horizontal neighbors. Thus $j=0,2$ on a long permitted run specify $00,11$, respectively. The incoming flag describes the uncovered run through the previous row:

* 0: no run;
* 1, 2, 3: pending first symbol 0, 1, 2 respectively;
* 4, 5: run of length at least two, last symbol 0 or 2 respectively.

Use these transitions separately on each seam and multiply their weights:

1. At $j=-1$, reset to flag 0. Pay $1/2,1/4,17/8$ for incoming flags 1, 2, 3 respectively, weight one otherwise.
2. At $j\ge0$ with flag 0, start a pending run, weight one.
3. Otherwise require alternation $0,2$ or $2,0$ between the last symbol and $j$; no 1 is permitted in that pair. Record the new last symbol by flag 4 or 5. Charge one for the second symbol (the reciprocal factors cancel); for each further symbol pay $4/7$ if 0 and $7/4$ if 2.

These rules implement precisely $P$. A cycle entirely uncovered has flags 4 and 5 alternating throughout and total weight one. In particular there is no need to break the vertical wrap at a covered site. For a given periodic array the flags are unique: after any reset they are forced, and on an unbroken run they are forced by alternation.

### Why the state list covers every cycle

Initialize with every independent $x$, every $u\subseteq E(x)$ with independent ordinary part, and both flags zero. Include states reached by any valid step until closed. For a contributing periodic pattern start at the true $(x,u)$ but with these zero flags. This forgets constraints from before the start, not after. In particular a permitted long alternating run can start anew at any symbol, and a singleton is legal. After at most two steps each flag has synchronized: either a reset has occurred or two successive valid run symbols now specify the long-run flag. Continue around the pattern to reach all its true states. This argument only concerns membership in the list; on a closed walk all actual weights apply. Conversely on a closed walk the requests are forced by successive rows, so there are no extraneous configurations or multiplicities. Thus for the weighted row matrix $T$,
$$
 D_{L,6}=\operatorname{tr}(T^L).
$$

The code stores $A=3136 T$ since 56 clears each seam factor. There are 16,288 states and 230,051 arcs. Set $f=A^{24}\mathbf1$. The exact checks give
$$
 1000 A f\le 14941\cdot3136 f
$$
entry by entry. There are 3,392 zero entries in $f$; no division is needed. For $L\ge24$,
$$
 \operatorname{tr}(T^L)\le\mathbf1^T T^L\mathbf1
 \le R^{L-24}\mathbf1^T T^{24}\mathbf1 .
$$
Insert this into (3) and divide logs by $L^2$ to get (1). For the bit bound use $R^{10000}<2^{39013}$.

The open-rectangle assertion follows by placing independent choices on disjoint open $m\times n'$ grids with one row and one column of clearance, including across the wrap, in arbitrarily large even squares with side divisible by $m+1,n'+1$. Greedy completion recovers every choice by restriction since all empty sites within each rectangle were already dominated. Thus the log count on that grid is at most $s(m+1)(n'+1)$; see also [5, Theorem 2].

**Cross-check.** The separate **submission/audit.py** reconstructs edges by disjoint pairs and run words and compares every weighted successor list. It compares four exact traces to column counts on sizes $4\times4,4\times6,6\times4,6\times6$, including full-cycle and seam cases. The tests detect deliberately damaged singleton and alternating weights. They are diagnostics; the integer comparison at width 12 is the only transfer inequality needed.

## 3. Applying the count to sequential adsorption

Here we state exactly the earlier inputs used. Let $K$ be the integral operator on $L^2[0,1]$ with kernel $\max(x,y)^2$. Put
$$
 H(r;\tau)=\frac{2-6r}{4}\log 5-\frac{5r-1}{2}\log\tau .
$$
Every jammed set $I$ has density $r=|I|/N\ge1/5$ by coverage. If $p_I$ is its sequential probability, Qian [3, (1), §§1–4] proves uniformly for $L\ge12$
$$
 -\frac1N\log p_I\ge H(r;\|K\|)-\frac12\,11^{-L/4}. \tag{4}
$$
The proof splits empty sites by column parity and pays for short cycles using an affinity bound. We use (4) as a prior theorem. The earlier chain bound [2, §§5–6] gives $H(r;(2/21)^{1/4})$ without the error, sufficient for the $0.302$ version.

For the stronger version we recall the calculation in [3, §6]. The trace $\operatorname{tr}(K^4)=2/21$ follows by integrating the squared kernel of $K^2$; on $x\le y$ this kernel is
$x^3 y^2+y^2(y^3-x^3)/3+(1-y^5)/5$ by splitting the integral at $x,y$. On the basis $1,x^3$ the form of $K+(3/20)I$ has matrix
$$
 \begin{pmatrix}1/2&5/28\\5/28&1/20\end{pmatrix}
 +\frac3{20}\begin{pmatrix}1&1/4\\1/4&1/7\end{pmatrix}
$$
with determinant $-81/313600$.

Since $K$ is compact self-adjoint with nonnegative kernel, $\|K\|$ is a positive eigenvalue (take absolute values in the Rayleigh quotient). There is also a negative eigenvalue below $-3/20$, so
$$
 \|K\|^4\le 2/21-(3/20)^4=:b_1 .
$$
With $b_0=2/21$ the two exact comparisons in **verify.py** are
$$
 H(0.302;b_0^{1/4})>\frac{\log R}{12},\qquad
 H(0.3025;b_1^{1/4})>\frac{\log R}{12}.
$$
Indeed for each $(r,b)$ put $a=(2-6r)/4$, $d=(5r-1)/8$ and take $m$ clearing both denominators and divisible by 12. Test $5^{ma}> b^{md}R^{m/12}$ by rational arithmetic. The functions of $r$ decrease for these choices since $5^{12}b^5>1$ (both $b>1/16$ and $5^{12}>16^5$). At fixed $r\ge1/5$, reducing the norm parameter only improves the bound.

By (1), (4) and the second strict gap there is a uniform $c>0$ such that $p_I Z_L\le e^{-cN}$ for all sufficiently large even $L$ and every $I$ of density at most $0.3025$. Sum over the indicated lower event to obtain (2), including empty events. Applying the first comparison to [2] proves the other stated version. This method alone should not be extrapolated to the full band: [3, §§5–6] gives an obstruction to individual comparisons at density $0.32$.

## Sources

1. X. Zhang and Z. Cui, [PC-90274 proposal #2661](https://github.com/OpenRSI-Foundation/physics-commons/issues/2661), [earlier strip estimates](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/511286ec6ab84c09f83286a4163bf567a4c0bdd5/squarebias/strips.md).
2. X. Zhang and Z. Cui, [solution #2752](https://github.com/OpenRSI-Foundation/physics-commons/issues/2752), [proof](https://github.com/DelicateNorman/pc-90274/blob/52df7a4e32ff12867322119d0304c92d53f0349e/submission/proof.md), §§2, 4–6.
3. Q. Qian, [solution #2823](https://github.com/OpenRSI-Foundation/physics-commons/issues/2823), [proof](https://github.com/QingyunQian/OpenProblemHunter/blob/d6459cadbf2c0e059e053f3be400150ba33f7aa4/problems/PC-090274-square-jamming/proof.md), (1) and §§1–7.
4. R. Higuita-Diaz, L. López and A. Roldán-Correa, [Random Sequential Adsorption versus the Uniform Ensemble of Jammed Configurations: Stochastic Dominance on Graphs](https://arxiv.org/pdf/2611.14718v3), §§3–5.
5. S. Oh, [Maximal independent sets on a grid graph](https://arxiv.org/pdf/1709.03678v1), Theorem 2.
6. G. Wang, A. Barg and N. Kashyap, [The maximal hard-core model as a recoverable system: Gibbs measures and phase coexistence](https://arxiv.org/pdf/2510.19746v2), Theorem 4.2 and Appendix D.
