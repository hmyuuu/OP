# An area and topology obstruction for finite-rank Wilson surface sums

**PC-3720 (PC-003720) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

For the canonical unitary edge–plaquette expansion at fixed rank $N\ge2$, we compute the leading exponential rate of the total variation after summing all diagrams of each area and Euler characteristic. With unnormalized action $2t\sum_p\operatorname{Re}\operatorname{Tr}U_p$, $P$ geometric squares and partition-function normalization, the rate per $tP$ is $2(N^4-N)$ as $t\to\infty$, uniformly in box size. A bounded test of **one** integer statistic already attains this rate. The result persists on restricting to connected diagrams when $P=O(t^3)$, in particular along the three-dimensional inverse-mesh trajectory. In contrast, the signed area marginal alone has variation at most one. We give a large-deviation law for area under absolute weights and prove superexponential suppression of a macroscopic departure from the limiting area–topology relation.

This rules out a direct finite-measure limit retaining the stated statistics, even with a subextensive multiplicative counterterm. It leaves open reorganizations that mix topologies or change the surface variables, and the construction requested on the [problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003720/).

## 1. Conventions, result and scope

Take a rectangular box of elementary cubes of the hypercubic lattice in $d=3$ or $4$, at least one cube across in every direction, with free boundary. Write $P,E$ for the numbers of unoriented plaquettes and edges. Every edge meets a plaquette, $E\le4P$, and all local degrees are bounded in terms of $d$. Give each edge an orientation and an independent Haar $U(N)$ matrix, with reversal giving the inverse. Fix a simple edge circuit $\gamma$ of length $L$ that is the oriented boundary of a set of coherently oriented distinct plaquettes (as an integral chain). Any rectangular coordinate loop in the box qualifies. The argument permits nonplanar fillings. Write
$$
 S=\sum_p(\operatorname{Tr}U_p+\overline{\operatorname{Tr}U_p}),\qquad
 W=N^{-1}\operatorname{Tr}U_\gamma,\qquad Z(t)=\int e^{tS}\,dU .
$$
Here $U_p$ is the ordered product around $p$. Thus $|W|\le1$, $L\le E$, and using the ordinary trace instead multiplies the answer by $N$.

Use the following precise diagram convention. It is the labelled Haar contraction underlying [Random surfaces and lattice Yang–Mills](https://arxiv.org/pdf/2307.06790), Definition 2.20, Lemma 3.4, Proposition 3.8 and Theorem 3.10. We recall it because the choice of inverse at orders greater than $N$ matters.

* For each $p$ take $k_p^+,k_p^-$ labelled copies of the two oriented words. Append the loop word once. Put $K=\sum_p(k_p^++k_p^-)$ and $k!=\prod_p k_p^+!k_p^-!$. Retain only balanced lists, with the same number $m_e$ of positive and negative occurrences at each edge $e$. Scalar Haar invariance kills all other lists. Then
  $$
    2m_e=\mathbf1_{e\in\gamma}+\sum_{p\ni e}(k_p^++k_p^-),\qquad
    \sum_e m_e=2K+L/2 .
  $$
* At each endpoint of $e$ choose a bijection from the positive occurrences to the negative ones. Denote these by $\sigma_e,\tau_e$ using fixed occurrence orders, and put $\pi_e=\sigma_e^{-1}\tau_e$. The cycles of $\pi_e$ give the edge-faces, alternating between the two bijections. Write $c$ for cycle count, $B=\sum_e c(\pi_e)$. Join consecutive strand ends at word corners and join paired ends at each endpoint. The number of circles in this degree-two graph is $V$, the number of free matrix indices.
* Equivalently, glue the word polygons along their sides to the alternating edge polygons in the indicated cyclic orders. The vertex links are these circles. The capped orientable map has $4K+L$ edges and $K+1+B$ faces. Puncture the loop face using a small open disk in its interior, retaining a collar if necessary. The resulting Euler characteristic and the statistic of interest are
  $$
     \chi=V+B-3K-L,\qquad D=3K+L+\chi=V+B\ge0.                 \tag{1}
  $$
  Components correspond exactly to components of the graph on the $K+1$ words with an adjacency for each paired pair of occurrences at either endpoint. Indeed the word sides touching one edge-face are linked cyclically by these pairs, and the circles giving the vertex links introduce no further connections. Puncturing preserves connectedness.

The real signed measure $\mu_t$ assigns each such diagram the mass
$$
 \frac{t^K}{N Z(t) k!}\,N^V\prod_e {\rm Wg}_{N,m_e}(\pi_e).      \tag{2}
$$
We use the ordinary unitary Weingarten function, with zero on missing Schur blocks, specified below. The trace expansion and unitary integration formula give $\mu_t(1)=\int W e^{tS}dU/Z(t)$. Label permutations are harmless because of $k!$. Section 3 proves absolute summability even before any grouping. Write $\mu_t^{\rm c}$ for the restriction to connected maps **with the same normalization**. We make no identification of this restriction with a normalized Wilson observable.

For a signed discrete measure $\nu$ use $\|\nu\|=\sum_x|\nu(x)|$. In a pushforward, masses in each fibre are added **before** taking their absolute value.

**Theorem 1.** Fix $N\ge2$. Put $z=1/N$, $\eta=(-1)^{N(N-1)/2}$ and $T=tP$. For $\nu=\mu_t$, uniformly over these boxes and loops as $t\to\infty$,
$$
 \eta^E\nu(z^D)>0,\qquad
 \log|\nu(z^D)|=2(N^4-N)T+O(P\log(2+t)).                    \tag{3}
$$
Each of $\|D_*\nu\|$, $\|(K,\chi)_*\nu\|$ and $\|\nu\|$ has the same logarithmic estimate. All assertions hold also for $\nu=\mu_t^{\rm c}$ if $P\le C_0t^3$, with any fixed $C_0$. In this range,
$$
                   \mu_t^{\rm c}(z^D)/\mu_t(z^D)\longrightarrow1.       \tag{4}
$$
The ratio refers to signed integrals. It requires no estimate of a probability of connectivity under a signed law.

The test is constant on every fibre of $(K,\chi)$ and even on every fibre of $D$. In particular a cancellation procedure preserving those two geometric statistics cannot decrease variation below (3). For the connected restriction there is just one boundary, so $\chi=1-2g$ and this applies directly to grouping by area and genus. Constants in estimates below may depend on $N,d$ and, where used, $C_0$.

## 2. A cycle transform at fixed rank

For $m=0$ use empty products and the trivial permutation. For partitions $\lambda\vdash m$ of length at most $N$, write $f_\lambda$ for the symmetric-group dimension, $\chi_\lambda$ for its character, $d_\lambda(x)=\prod_{(i,j)\in\lambda}(x+j-i)/h_{ij}$ with $h_{ij}$ the hook length. The canonical formula is
$$
  G_m(\pi)=(m!)^2 {\rm Wg}_{N,m}(\pi)
       =\sum_{\ell(\lambda)\le N}\frac{f_\lambda^2}{d_\lambda(N)}\chi_\lambda(\pi).
                                                                    \tag{5}
$$
This follows from the hook-length formula and the character expression (2.5) in [the lattice paper](https://arxiv.org/pdf/2307.06790), or the Schur-block inverse in [Integration with respect to the Haar measure on unitary, orthogonal and symplectic group](https://arxiv.org/pdf/math-ph/0402073). In particular one cannot continue a full-rank inverse through a pole without specifying the blocks.

With uniform expectation on $S_m$ define
$$
 H_m=\mathbb E[G_m(\pi)z^{c(\pi)}]
     =\sum_{\ell(\lambda)\le N} f_\lambda^2\frac{d_\lambda(z)}{d_\lambda(N)},
 \qquad Q_m=\sum_{\ell(\lambda)\le N} f_\lambda^2 .                \tag{6}
$$
Indeed $\mathbb E\chi_\lambda(\pi)x^{c(\pi)}=d_\lambda(x)$ by Schur–Weyl duality at all integers $x\ge m$ and then polynomial identity. All symmetric-group characters here are real. Also
$$
 \mathbb E|G_m|\le Q_m\le N^{2m},\qquad
              |\chi_\lambda(\pi)|\le N^{c(\pi)} .                 \tag{7}
$$
For the first bound use character orthonormality, $d_\lambda(N)\ge1$ and $\sum f_\lambda d_\lambda(N)=N^m$. For the second, the trace of $U^{\otimes m}\pi$ is $\prod_{b\text{ cycle}}\operatorname{Tr}(U^{|b|})$. Its coefficient on the unitary character of shape $\lambda$ is $\chi_\lambda(\pi)$. Integrate against the conjugate character, whose Haar $L^1$ norm is at most one.

**Lemma 2.** With $b=N^2-1$ there are positive constants such that for all sufficiently large $m$,
$$
  Q_m\asymp N^{2m}(1+m)^{-b/2},\qquad
  \eta H_m\asymp Q_m(1+m)^{-b}.                                \tag{8}
$$
In particular $H_m$ has a definite eventual sign. The notation $\asymp$ here bounds the left side above and below by positive constant multiples of the right.

**Proof.** The first estimate is a special bounded-height dimension estimate (compare [Asymptotic values for degrees associated with strips of Young diagrams](https://doi.org/10.1016/0001-8708(81)90012-8)). Here is a short proof for this exponent. By unitary character orthogonality $Q_m=\int|\operatorname{Tr}U|^{2m}\,dU$. Work on $U(N)$ modulo its scalar circle, of dimension $b$. The normalized trace modulus is one only at the identity coset. In local coordinates $U=\exp(iX)$ with $X$ traceless Hermitian,
$|\operatorname{Tr}U/N|^2=1-\operatorname{Tr}(X^2)/N+O(\|X\|^3)$.
The smooth Haar density is bounded above and below in a small chart. Gaussian bounds there, and a strict gap on its compact complement, give the stated order.

Pad $\lambda$ with zeros. The shapes with $\lambda_N<m/(2N)$ contribute at most $N^{2m}e^{-cm}$ to $Q_m$ for large $m$. In fact $f_\lambda\le m!/\prod_i\lambda_i!$ by recording the rows of a standard tableau, and the sum of these multinomials on that set is bounded by $N^m$ times a binomial lower tail with success probability $1/N$. The same estimate applies to their contribution in absolute value in (6) by (7).

On the remaining shapes
$$
 \frac{d_\lambda(z)}{d_\lambda(N)}
 =\prod_{i=1}^N\frac{(z-i+1)_{\lambda_i}}{(N-i+1)_{\lambda_i}},
 \qquad (x)_j=x(x+1)\cdots(x+j-1).
$$
In row $i$ exactly $i-1$ numerator factors are negative for large $m$. Gamma ratios, or Stirling's formula, give magnitude comparable to $(1+\lambda_i)^{z-N}$ in that row. All $N$ rows are of order $m$ and $N(z-N)=-b$. This proves (8). $\square$

We record a restriction estimate needed for connectedness. For nonnegative block counts $a=(a_1,\ldots,a_h)$ summing to $m$, set
$$
   J_m(a)=\mathbb E_{\prod_i S_{a_i}}[G_m(\pi)z^{c(\pi)}],
   \quad M(a)=\frac{m!}{\prod_i a_i!},\qquad s(a)=m-\max_i a_i .
$$
Zero blocks are ignored. By (7), $|J_m(a)|\le Q_m$. For large $m$,
$$
 |J_m(a)/H_m|\le C(1+m)^b,\qquad
 \sup_{s(a)\le r}|J_m(a)/H_m|\le C_r                         \tag{9}
$$
for each fixed $r$. To prove the second bound restrict a symmetric-group representation to the largest block $S_{m-s}$, $s\le r$. The branching rule removes $s$ boxes one at a time. There are at most $N^s$ removal paths. The other blocks act unitarily on the multiplicity spaces and commute with this largest block. Averaging over the largest block with its cycle weight replaces its character by $d_\rho(z)$ for each resulting shape $\rho$. The remaining weighted trace is bounded by the multiplicity. On shapes $\lambda_N\ge m/(2N)$ all rows of $\rho$ are still of order $m$, so
$$
    |d_\rho(z)|\le C_r(1+m)^{-b}d_\rho(N)
                    \le C'_r(1+m)^{-b}d_\lambda(N).
$$
The last inequality follows term by term in the Weyl dimension product over $i<j$ since each numerator $\lambda_i-\lambda_j+j-i\ge1$ changes by at most $2r$. On the exceptional shapes use (7) as before. Summation in (5) and (8) proves (9).

## 3. Absolute upper bound and partition function

Use unnormalized measures $\widetilde\mu_t=NZ(t)\mu_t$ and likewise for the connected restriction. At fixed balanced $k$, sums over endpoint pairs with the Weingarten factors equal uniform expectations over independent $\sigma_e,\pi_e$ with factors $G_{m_e}(\pi_e)$ by (5). Conditional on the relative permutations $\pi_e$, either endpoint bijection at an edge is marginally uniform. Bijections on different edges are independent.

At a lattice vertex $x$ start with the corner matching and expose the incident endpoint bijections, one pair at a time. The current graph consists of paths and completed circles. With $j$ candidates remaining for a chosen end, at most one closes its path. Thus for $q\ge1$ the conditional moment of $q^{V_x}$, with $V_x$ the count of completed circles at $x$, is at most
$$
     \prod_{e\ni x}\prod_{j=1}^{m_e}(1+(q-1)/j).
$$
This follows by iterating conditional expectations, also when a closing end is ineligible. Distinct sites on the same parity sublattice use disjoint edge variables. Cauchy–Schwarz between the two parities with $q=N^2$ bounds the conditional expectation of $N^V$ by $\prod_e C(1+m_e)^C$. With (7) and $\sum m_e=2K+L/2$, the absolute sum for this list, including its Taylor factor, is at most
$$
   C^E N^L\frac{(tN^4)^K}{k!}\prod_e(1+m_e)^C .                 \tag{10}
$$
Each edge factor is bounded by a constant times the product of $(1+k_p^\pm)^C$ over its incident oriented plaquettes. Increase the exponent to an integer, use four incidences per square, then drop balance and sum independently. The elementary series $\sum_{j\ge0}(1+j)^A u^j/j!$ is $e^u$ times a polynomial for integer $A\ge0$. This proves absolute summability for each finite box and
$$
       \log\|\widetilde\mu_t\|\le 2N^4 T+O(P\log(2+t)).          \tag{11}
$$
In particular the contribution to absolute mass from $K>AT$ is bounded by $e^{-AT}\|\widetilde\mu_{et}\|$ (here $e=\exp(1)$). Choose a fixed $A>2(e-1)N^4+1$ to make this exponentially smaller than $\exp(2N^4T-O(P\log(2+t)))$.

Also
$$
                \log Z(t)=2NT+O(P\log(2+t)).                  \tag{12}
$$
The upper bound is pointwise. For $t\ge1$ restrict each matrix to a ball of radius $t^{-1/2}$ about identity in Hilbert–Schmidt norm. Each ball costs at most $O(\log(2+t))$ in negative log Haar volume by smooth coordinates. Each plaquette product is within $4t^{-1/2}$ of identity by telescoping. Use $2N-2\operatorname{Re}\operatorname{Tr}U=\|I-U\|_{\rm HS}^2$.

## 4. A bounded test and its sign in arbitrary volume

In (2), $z^D$ cancels $N^V$ and contributes $z^{c(\pi_e)}$ at each edge. Thus
$$
      \widetilde\mu_t(z^D)=\sum_{k\ \mathrm{balanced}}
               \frac{t^K}{k!}\prod_e H_{m_e}.                    \tag{13}
$$
The small $m$ factors need care. For instance $H_0=1$, $H_1=1/N^2$ and $H_2=0$ by (6). For $N=2$ one can locate the sign change exactly. All two-row contributions in (6) are negative. For $m\ge2$ the magnitude of the $(m-1,1)$ term divided by the positive $(m)$ term is
$$
       \frac{(m-1)^2}{2}\frac{m+1}{m-1/2}.
$$
It equals one at $m=2$ and exceeds one for $m\ge3$. Thus one may use $M=3$ below at this rank.

Choose a fixed integer $M\ge1$ such that $\eta H_m>0$ for $m\ge M$. At each square pair every low vector $(k^+,k^-)$ with $k^++k^-<2M$ with its translate by $(2M,2M)$. All remaining vectors are singleton classes. These pairs are disjoint and changes preserve balance. In each product class the anchor chooses the higher member of each pair. Every anchor edge has $m_e\ge M$, so the anchor contribution is nonzero of sign $\eta^E$.

Divide the sum in a class by its anchor contribution. The possible changes to the lower members are indexed by subsets $R$ of the paired squares. Their relative weights $w(R)$ satisfy
$$
 w(\varnothing)=1,\quad |w(R)|\le (C t^{-4M})^{|R|},
 \quad w(R)=\prod_{C'\text{ component of } R} w(C') .           \tag{14}
$$
Adjacency means sharing an edge. Indeed the factorial ratios per changed square are bounded, and each changed edge loses at most a fixed number of pairs of occurrences. The ratio of its new $H$ to its anchor $H$ is bounded by (8) for large indices and by a finite maximum otherwise. Only edges touching $R$ change.

Here are details of the elementary small-activity argument used with (14). On a graph of maximum degree $\Delta$, let $F(U)=\sum_{R\subseteq U} w(R)$, $|w(R)|\le\epsilon^{|R|}$ and assume component factorization. For all sufficiently small $\epsilon$ depending only on $\Delta$, one has
$$
       1/2\le F(U)/F(U\setminus\{x\})\le3/2\quad (x\in U).
$$
Induct from $F(\varnothing)=1$. Split according to the component $C'$ containing $x$, if present. Its term is $w(C') F(U\setminus \mathcal N[C'])$ where $\mathcal N[C']$ is the closed neighborhood. After division by $F(U\setminus\{x\})$, induction bounds the absolute ratio of the two smaller sums by $2^{(\Delta+1)|C'|}$. The number of connected sets of size $j$ through $x$ is at most $\max(2,\Delta)^{2j}$ by a doubled spanning-tree walk. The resulting geometric series over $j\ge1$ is at most $1/2$ for small $\epsilon$. In particular every product class has sign $\eta^E$ and magnitude at least $2^{-P}$ times its anchor magnitude for large $t$.

For a specific anchor choose $n=\lfloor tN^4\rfloor$ copies of each orientation on every square, plus one copy on each filling square oriented to cancel $\gamma$. Balance holds. For large $t$ all entries are singleton choices. Every $m_e$ is of order $t$ and (8) yields
$$
  \log\left(\frac{t^K}{k!}\prod_e |H_{m_e}|\right)
     =\log\frac{(tN^4)^K}{k!}+L\log N+O(P\log(2+t))
     =2N^4 T+O(P\log(2+t))                                    \tag{15}
$$
by Stirling's formula. Equations (11)–(15) prove (3) for all maps and
$$
 |\nu(z^D)|\le\|D_*\nu\|\le\|(K,\chi)_*\nu\|\le\|\nu\|           \tag{16}
$$
proves the variation claims in this case.

## 5. Connected surfaces on growing boxes

Here $P\le C_0t^3$. We prove (4). The argument is included because estimating the full sum alone could leave its divergence attributable to disconnected vacuum components. We retain the canonical weight of the entire diagram throughout. Weingarten weights on components using the same lattice edge need not multiply.

### 5.1 Exact connected projection

Fix a balanced list with $K\le AT$, where $A$ is as in Section 3. Color its $F=K+1$ labelled words surjectively by $h$ colors. Call the coloring admissible if positive and negative counts at every edge match in each color. Write $a_e$ for that common vector. The signed sum with the test, restricted to connected diagrams at this list, divided by $t^K/k!$, is exactly
$$
     \mathcal C(k)=
     \sum_{h=1}^{F}\frac{(-1)^{h-1}}h
       \sum_{\text{onto admissible colorings}}
          \prod_e M(a_e)^{-2}J_{m_e}(a_e).                     \tag{17}
$$
For a particular diagram with $q$ components, colorings constant on each component count $h!{q\brace h}$, using Stirling numbers of the second kind. Their weighted sum is $\mathbf1_{q=1}$, by comparing coefficients in $\log(1+(e^x-1))=x$. For a given coloring either endpoint bijection preserves colors with probability $1/M(a_e)$ under the original independent uniform pair. Conditioned on both preserving colors the relative permutation is uniform on the block subgroup. This proves (17), including the exponent two. The $h=1$ term is precisely $\prod H_{m_e}$.

### 5.2 Estimates for the color sums

In this section $t$ is large, $h\le C_1t^4$, and edge orders are at most $C_1t^4$, as follows from the cutoff and $P\le C_0t^3$ (enlarge $C_1$ when needed). Choose a fixed $\alpha>0$ with $8\alpha<(\log 2)/2$. Designate a largest color at each edge, breaking ties in increasing order. For a fixed designated color sum over compatible vectors $a$ of total $m$. When $m\ge t/8$, set $R(a)=|J_m(a)/H_m|$. We will use
$$
 \begin{aligned}
 \sum_{a} M(a)^{-6} R(a)^4 e^{8\alpha s(a)}
       &\le 1+C h t^{-6},\\
 \sum_{a:\ s(a)\ge t/16} M(a)^{-6} R(a)^4 e^{8\alpha s(a)}
       &\le e^{-ct}.
 \end{aligned}                                                \tag{18}
$$
For a different estimate, uniform in all $m$, omitting $R(a)^4$ gives an upper bound $\exp(C h^{1/6})$ on the first sum.

We prove these bounds. The $s=0$ term is at most one. For $s>0$ write $j$ for the number of occupied colors besides the designated color, $1\le j\le s$. The number of choices for fixed $s,j$ is at most $\binom{h-1}j\binom{s-1}{j-1}$. We use
$$
 M(a)\ge 2^s,\qquad M(a)\ge j! .                             \tag{19}
$$
For the first bound merge each other block of size $u$ into the largest, gaining a factor at least $\binom{2u}u\ge 2^u$. The second follows by ordering distinct blocks. For a further bound choose the $s$ positions outside the largest block. Their multinomial is at least $s!/(s-j+1)!$ by concentrating all but $j-1$ letters in one block. Consequently
$$
  M(a)\ge (m/s)^s(s/e)^{j-1}.                                  \tag{20}
$$
Here $\binom ms\ge(m/s)^s$. For $j>1$ the geometric mean of the largest $j-1$ factors of $s!$ is at least $(s!)^{1/s}\ge s/e$. For $j=1$ the falling product is empty.

For the estimate without $R$, use $M^{-6}\le 2^{-s}(j!)^{-5}$ and sum first over $s$ using $\sum_{s\ge j}\binom{s-1}{j-1}x^s=(x/(1-x))^j$ at $x=e^{8\alpha}/2$. The bound is $\sum_{j\ge0}(Ch)^j/(j!)^6\le\exp(6(Ch)^{1/6})$ by expanding the sixth power of the exponential series.

For (18), on any fixed range $1\le s\le s_0$ use (9), $M\ge\binom ms\ge(m/s)^s$ and at most $C_{s_0}h^s$ choices. This costs $O(h m^{-6})$ since $h\le C m^4$. For larger $s$ the number of choices is at most $(C m^5)^j$. Apply (9), $M^{-1/2}\le2^{-s/2}$ and (20) to $M^{-11/2}$. The total for fixed $s,j$ is bounded by
$$
     C m^{4b+11/2} e^{-c_1s}
          (C m^{-1/2})^j (s/m)^{(11/2)(s-j)},\qquad
          c_1=(\log2)/2-8\alpha>0 .
$$
Indeed the lost factor $(s/e)^{11/2}$ costs at most $m^{11/2}$. For $s\le\sqrt m$ the last two factors are at most $(C m^{-1/2})^s$. Choose $s_0$ so large that their sum with the polynomial prefactor for $s>s_0$ is $O(m^{-7})$. For $s>\sqrt m$ the exponential absorbs all powers. For $s\ge t/16$ one uses just $e^{-c_1 s}$ and the polynomial upper bound on $m$. This proves (18).

### 5.3 From edges to the whole box

We give the details of the passage to global colorings. Mark the squares with total count $k_p^++k_p^-<t/4$ and call their set $S_0$. Let $I$ be all edges incident to them, $i=|I|\le4|S_0|$. At each marked square add $n_0=\lfloor t/2\rfloor$ copies of **each** orientation to form the comparison list $k'$. Write $m'_e$ for its edge orders. This preserves balance, is injective for a specified $S_0$, and every square of $k'$ has total at least $t/4$. On unmarked edges ($e\notin I$), $m'_e=m_e\ge t/8$. On all edges normalize (17) by $|H_{m'_e}|$, using
$$
  R_e(a)=|J_{m_e}(a)|/|H_{m'_e}|.
$$
For $e\in I$ this is at most $C t^{C}$ by (7)–(8), $m'_e\ge m_e$ and the cutoff. Thus the last estimate of Section 5.2 applies there with an extra polynomial factor.

For a coloring let $B_0$ consist of edges outside $I$ with $s(a_e)\ge t/16$, and put $j_0=|B_0|$. On the other edges, called good, the designated colors of two edges of a common square must agree. Indeed that square has at least $t/4$ copies. At either edge fewer than $2t/16$ occurrences lie outside the designated color, counting both orientations. A copy in both designated colors must exist.

The graph with lattice edges as nodes, adjacent when on a common square, is connected and has bounded maximum degree $\Delta_1$. For connectivity, each square connects all its edges, the faces of an elementary cube connect through shared edges, and adjacent cubes in the box share faces (also in dimension four using the two-dimensional faces of each cell). Deleting $i+j_0$ nodes leaves at most $1+\Delta_1(i+j_0)$ components. Including a free choice on each deleted node, the number of possible designated-color assignments is at most $h^{1+D_1(i+j_0)}$, $D_1=\Delta_1+1$. Surjectivity implies
$$
 h\le1+D_1(i+j_0)+2\sum_e s(a_e),
$$
since each other used color must occur outside the designated color somewhere. We may therefore multiply our absolute upper bound by
$\exp(\alpha(1+D_1(i+j_0)-h)+2\alpha\sum_e s(a_e))$ and then drop surjectivity.

For fixed designated colors and edge classes use the local nonnegative factors
$$
     f_e=\mathbf1_{\rm local}\,M(a_e)^{-2} R_e(a_e)e^{2\alpha s(a_e)} ,
$$
zero on locally unbalanced assignments or failure of the prescribed local restrictions. Each word color is a variable occurring in at least four distinct factors, because the loop is simple of length at least four and the other words are squares. For counting measure,
$$
       \sum_{\rm colors}\prod_e f_e\le
             \prod_e\left(\sum_{\rm local\ colors} f_e^4\right)^{1/4}.    \tag{21}
$$
Indeed eliminate variables one at a time by Hölder with exponent the number of containing factors, then bound that counting norm by the fourth norm. Repeated fourth norms combine into the displayed norm. Each vector of counts permits $M(a)^2$ local colorings, one multinomial for each orientation. This explains the power $-6$ in (18).

The good-edge fourth norms are at most $1+C h t^{-6}$, those on $B_0$ at most $e^{-ct}$ after adjusting $c$, and those on $I$ at most $C t^C\exp(C h^{1/6})$. The prefactor from the choices of designated colors and the exponential bound on surjectivity, including $1/h$ in (17), is at most
$$
       e^{-\alpha(h-1)} (h e^\alpha)^{D_1(i+j_0)} .
$$
Since $h\le C_1t^4$, powers of $h$ per exceptional edge are absorbed in $e^{-c't}$ for $B_0$ or $\exp(o(t))$ for $I$, uniformly. Summing over $B_0$ by the binomial theorem gives the bound for the absolute contribution at each $h$, relative to $\prod_e |H_{m'_e}|$,
$$
 e^{-\alpha(h-1)}\exp(o(t)i)
          (1+C h t^{-6}+e^{-c't})^{E}.                        \tag{22}
$$

If $I$ is empty, the $h=1$ term is exact. For $h\ge2$ there is an extra small factor. When $B_0$ is nonempty, mark one such edge and sum over its $E$ possible choices, gaining a factor at most $E e^{-c't}$ in (22). When all edges are good, the designated color is common to all of them. Some word has another color. Specify its underlying square or the loop, in at most $P+1$ ways, without specifying a copy. At **four distinct edges** of that word require $s>0$. On each of those edges the $s=0$ term is absent in (18), so its fourth norm is at most $(C h t^{-6})^{1/4}$. This gains a combined factor $C(P+1) h t^{-6}$ in (22). Since $E=O(t^3)$, the last power in (22) is at most $\exp(O(h t^{-3})+o(1))$. Summing over $h\ge2$ leaves relative error $O(t^{-3})$, uniformly on lists with $I$ empty. We have proved
$$
 \begin{array}{ll}
 \mathcal C(k)=\left(\prod_e H_{m_e}\right)(1+O(t^{-3})), & S_0=\varnothing,\\
 |\mathcal C(k)|\le C\exp(o(t)|S_0|)\prod_e|H_{m'_e}|, & S_0\ne\varnothing .
 \end{array}                                                     \tag{23}
$$
The second line follows by summing (22) directly and using $i\le4|S_0|$. It holds for the unrestricted product too by retaining $h=1$.

### 5.4 Summation and conclusion

Let $U$ be the sum of $(t^K/k!)\prod_e|H_{m_e}|$ over all balanced lists with no marked square, without the cutoff. Every corresponding signed product has sign $\eta^E$ for large $t$, and $U\ge\exp(2N^4 T-O(P\log(2+t)))$ by (15). The part above the cutoff is negligible by (11) and the tail bound there, for both measures.

Each added factorial factor at a marked square is at most $3t/4$, so the ratio of the original Taylor factor to that of $k'$ is at most $(3/4)^{2n_0|S_0|}$. The image list has no marked squares. By (23) and injectivity for fixed $S_0$, the contribution in absolute value of the list sums with any marks below the cutoff is bounded by
$$
       C U\sum_{S_0\ne\varnothing} e^{-ct|S_0|}
          = C U((1+e^{-ct})^P-1)=o(U).
$$
This compares signed sums after the endpoint contractions, without dividing by any small-order zero. Hence both unnormalized integrals of $z^D$ are $\eta^E U(1+o(1))$. This proves (4) and completes Theorem 1 by (16).

## 6. Area, topology and the continuum obstruction

**Corollary 3 (area alone).** For the full signed measure $\|K_*\mu_t\|\le1$. Moreover its variation away from $K/T=2N$ is exponentially small in $T$ at every fixed positive distance as $t\to\infty$.

**Proof.** Multiply the positive-coordinate links in direction $i$ at integer vertex $x$ by the central sign $(-1)^{\sum_{j<i} x_j}$. This preserves Haar measure and flips every elementary plaquette. Thus $S\mapsto-S$ and $W\mapsto\epsilon W$ for one fixed sign $\epsilon$. At fixed total count $k$ the signed mass is $t^k\int WS^k dU/(k!Z(t))$, zero unless $(-1)^k=\epsilon$. Sum absolute values using $|W|\le1$ and the even or odd Taylor series of $e^{t|S|}$. Both series are bounded by $\cosh(tS)$, whose integral equals $Z(t)$. With $e^{u k}$ inserted the bound is $Z(te^u)/Z(t)$. By (12) its logarithm divided by $T$ tends to $2N(e^u-1)$. Exponential Markov bounds with small positive and negative $u$ prove the last claim. $\square$

**Corollary 4 (variation geometry).** Take the absolute value of either measure in Theorem 1, or of its $(K,\chi)$ pushforward, and normalize to probability. Under the resulting law $K/T$ satisfies a large-deviation principle at speed $T$ with rate
$$
       I(x)=x\log(x/(2N^4))-x+2N^4\quad(x\ge0),
$$
where $0\log0=0$, with $I=+\infty$ on $x<0$. Also for every $\delta>0$,
$$
     \limsup_{t\to\infty}T^{-1}\log\Pr(D>\delta T)=-\infty .
$$
In particular $(K/T,\chi/T)$ concentrates at $(2N^4,-6N^4)$.

**Proof.** The unnormalized total variations before dividing by $NZ(t)$ have log $2N^4 T+O(P\log(2+t))$. Tilting by $e^{uK}$ replaces $t$ by $te^u$ exactly, including after the stated grouping. The volume condition for connected maps remains valid with a changed fixed constant. Thus the limiting scaled log moment generating function is $\Lambda(u)=2N^4(e^u-1)$. For clarity, exponential Markov bounds at each $u$ on intervals give local upper bounds with exponent $-ux+\Lambda(u)$ at $x$, and positive $u$ controls the far tail. Optimize, then use finite covers of compact sets. For $x>0$ tilt at $u=\log(x/(2N^4))$ and apply the two small-parameter Markov bounds under the tilt, using $\Lambda'(u)=x$. The tilted probability of $|K/T-x|<\epsilon$ tends to one. Undoing the tilt gives the lower exponent $\Lambda(u)-ux-|u|\epsilon$. Approach zero through positive $x$ for open neighborhoods of zero. These bounds give the stated principle.

For any fixed $v>0$ the upper bound (11) still holds with insertion $e^{vD}$ and a changed error constant. In the vertex estimate replace $N$ in $N^V$ by $Ne^v$. On each edge, (5) and Cauchy–Schwarz give
$$
   \mathbb E|G_m|e^{v c}\le Q_m(\mathbb E e^{2v c})^{1/2}
       \le N^{2m} C_v(1+m)^{C_v},
$$
since $\mathbb E y^c=(y)_m/m!$ by inserting successive letters into permutation cycles. This upper bound also dominates restrictions and grouped variation. Divide by the lower estimate of Theorem 1 and apply Markov at arbitrary $v$. Equation (1) and $L/T\le4/t$ finish the proof. $\square$

**Application to a fixed physical loop.** Use the unit box with mesh $a=1/n$ along multiples of four, and the boundary of the coordinate square $[1/4,3/4]^2$ at remaining coordinates $1/2$. Then $P=\binom d2 n^2(n+1)^{d-2}$, $L=2n$. For $d=3$ take $t=\kappa/a$ at any fixed $0<\kappa<\infty$. For $d=4$ the full result applies for any $t(a)\to\infty$, including logarithmic growth. These are lattice statements, independent of a continuum identification of the coupling. For any nonzero scalar loop renormalization $r_a$ with $|\log |r_a||=o(T)$, including $\exp(cL)$ with fixed real $c$, Theorem 1 gives
$$
   \log\|(a^2K,\chi)_*(r_a\mu_t)\|
           =[2(N^4-N)+o(1)]T.                                \tag{24}
$$
The same holds for the connected restriction in the three-dimensional example. The area is total square area counted with multiplicity, regardless of orientation. Rescaling the first coordinate at each mesh is injective, which proves (24) directly.

For example, put the pairs in $[0,\infty)\times\mathbb Z$ with its usual locally compact topology. Convergence on all continuous functions vanishing at infinity to any finite signed or complex measure would imply uniform boundedness of the norms by the uniform boundedness principle and the measure representation of the dual of $C_0$. This contradicts (24). The argument also applies to weak convergence on an injective compactification, and to any claimed finite-measure weak surface limit that would imply convergence of these joint pushforwards on all such tests. The test in (3) depends on the mesh when written in physical area coordinates, which is why the norm argument is needed here. For the separate $D$ pushforward, convergence already fails on the single fixed test $D\mapsto N^{-D}$.

There is a complementary escape statement. For every fixed $R<\infty$ the **raw** variation with $a^2 K\le R$ tends to zero, even with the stated counterterm. Indeed for fixed $u<0$ the log of this restricted mass is at most
$$
    -u R/a^2+(2N^4 e^u-2N)T+o(T)
$$
by (11)–(12). Choose $e^u<N^{-3}$ and use $a^{-2}=o(T)$. Thus any vague limit tested only on compact ranges of multiplicity area is zero there. A continuum construction using finite physical area must address both this escape and cancellations.

## 7. Interpretation and prior work

The fixed-rank cycle transform, its stability under restrictions, the uniform signed test and the connected estimate are the contributions claimed here. The starting lattice formula is published. In particular, the absolute convergence statement in [Theorem 3.10 of the lattice paper](https://arxiv.org/pdf/2307.06790) takes absolute values **after** the fixed-plaquette-count sum. That paper's questions 6–8 in its open-problems discussion concern connectedness, cancellations and small rank. Equation (11) controls the fully expanded variation, and (3) shows how much survives a particular geometric grouping.

[Surface sums in the large-rank limit](https://arxiv.org/abs/2411.11676) and [explicit two-dimensional cancellations](https://arxiv.org/abs/2508.13827) concern other regimes. [Universal dualities](https://arxiv.org/abs/2604.16252) give other finite-rank state spaces. [The planar continuum formula](https://arxiv.org/abs/2305.02306) uses a different surface construction. None of those results is being used to infer a continuum limit here.

The obstruction is specific to (2) and statistics retained in (24). It does not exclude mixing Euler characteristics, forgetting multiplicities, changing the contraction rule on redundant Schur blocks, or constructing a surface law after smoothing. It does not rule out distributional limits on smaller test spaces, and proves neither existence nor nonexistence of a continuum Yang–Mills measure. No convergence of renormalized Wilson expectations is assumed or established.
