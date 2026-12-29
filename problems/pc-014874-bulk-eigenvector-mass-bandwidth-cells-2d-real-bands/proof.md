# Relative mass and spectral compressions for wide two-dimensional real bands

**Partial Result for [PC-14874](https://openrsi.foundation/openrsi-physics/commons/p/PC-014874/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result

Write $N=L^2,\ M=W^2,\ K=N/M$. The matrix $H$ is real symmetric on the square torus. Its independent upper triangular entries have mean zero and variances $S_{ij}=s_{ij}$, with

$$
 c M^{-1}\mathbf{1}_{d_1(i,j)\le W}\le s_{ij}\le
 C M^{-1}\mathbf{1}_{d_1(i,j)\le W},\qquad S\mathbf{1}=\mathbf{1}.
$$

Here $d_1$ is periodic Manhattan distance. Standardized nonzero entries are uniformly subgaussian. Assume $W=o(L)$ and, for some fixed $\epsilon>0$,

$$
 W\ge L^{4/5+\epsilon}.
$$

Constants in the bandwidth cutoff can be absorbed by reducing $\epsilon$. No spatial regularity of the variances or matching of higher moments is required.

Use the scales

$$
 r=N^{1/5},\qquad n=r^2,\qquad \eta=n/N=r^{-3},\qquad
 t=(Kr)^{-1/2}.
$$

Thus $1\le K\le r N^{-\epsilon}$, $M=r^5/K$. We write $U\prec V$ for stochastic domination. For every $a,D>0$, the probability of $|U|>N^a V$ is at most $N^{-D}$ for sufficiently large $N$. Bounds are uniform in the specified deterministic parameters. A polynomial number of choices may be made simultaneously. All Schatten norms and traces are **unnormalized**. We write $\|\cdot\|_2$ for Hilbert–Schmidt norm of a matrix, $\|\cdot\|_1$ for trace norm and $\|\cdot\|$ for operator norm. For diagonal matrices the first two norms are the corresponding sequence norms.

**Theorem.** Fix a compact interval $I\subset(-2,2)$. Let $P_E=\mathbf{1}_{[E-\eta,E+\eta]}(H)$. For deterministic real diagonal $A$ with

$$
 \operatorname{Tr} A=0,\qquad \|A\|\le 1,\qquad \|A\|_1\le M,
 \tag{1}
$$

one has

$$
 \sup_{E,F\in I}\|P_E A P_F\|_2\prec t.                     \tag{2}
$$

In particular for any fixed positive $c_0,C_0$, simultaneously for all lattice squares $B$ with side between $c_0 W$ and $C_0 W$ and all unit eigenvectors with eigenvalue in $I$,

$$
 \left|\frac{\sum_{x\in B}|u(x)|^2}{|B|/N}-1\right|
 \prec \sqrt{K/r}=\frac{L^{4/5}}{W}.                        \tag{3}
$$

The same estimate holds for all unit vectors in any one of the spaces $\operatorname{ran}P_E$, $E\in I$. Consequently the card's convergence holds for every deterministic bulk rank in this bandwidth range. As a further consequence we obtain a bulk entrywise local law below $\eta$ and complete eigenvector delocalization in §8.

Indeed apply (2) to a constant multiple of $\mathbf{1}_B-(|B|/N)I_N$, then use the operator norm bound by Hilbert–Schmidt norm. There are only polynomially many squares. The passage from bulk ranks to bulk energies is given in §3. Degeneracies require no eigenbasis convention.

**Idea.** The two-resolvent equation acts on a centered spatial test through $I_N-m_1m_2 S$. In dimension two its inverse costs only a logarithm on tests (1). We estimate a positive trace at a height containing order $n$ levels. An initial bound $\Lambda$ on the Hilbert–Schmidt compression improves the cost of averaging over a variance row from $K$ to $\min(K,1+K\Lambda)$. This feeds back through a one-resolvent average. For the real transpose contraction the same improvement is needed on both factors. We keep the third moment explicitly and use only a fourth-moment scale for the Taylor remainder.

## 2. Two deterministic inverses

Put $m=m(z)$ for the semicircle transform solving $m^2+zm+1=0$ with imaginary part of the same sign as $\Im z$. Within a fixed compact bulk interval, $0<|\Im z|\le 10$, one has $|m|\le1$, $|m|\gtrsim1$. The bounds below use constants depending on the interval.

First,

$$
 \|(I_N-m^2 S)^{-1}\|_{\ell^\infty\to\ell^\infty}
 +\|(I_N-m^2 S)^{-1}\|_{\ell^1\to\ell^1}\lesssim1.          \tag{4}
$$

Indeed $S^2\ge bS$ entrywise for a fixed $0<b<1$, by the overlap of two radius-$W$ diamonds whose centers are within $W$. Their intersection contains a ball of radius $\lfloor W/4\rfloor$ about a lattice midpoint for large $W$. Set $q=m^2$, $U=(qS+q^2S^2)/2$. Both induced norms of $U$ are bounded by

$$
 (|q+bq^2|+(1-b)|q|^2)/2<1
$$

uniformly by compactness, since $q=1$ is excluded even at the bulk boundary values. Use $I_N-U=(I_N-qS)(I_N+qS/2)$. Also the spectrum of $S$ is contained in $[-1+b,1]$ by $\|S^2-bS\|\le1-b$.

Second, for every $A$ as in (1), viewed as a vector $a$ of diagonal entries, and $|q|\le1$,

$$
 \|(I_N-qS)^{-1}_{\perp}a\|_\infty\lesssim 1+\log L.         \tag{5}
$$

The inverse acts on mean-zero vectors. Here is a proof allowing fully nonconstant $S$. Let $D_0=I_N-S$ and let $D_0^+$ be its inverse on constants' orthogonal complement and zero on constants. For each $v=S e_i$ or $v=a$ we claim

$$
 v^*D_0^+v\lesssim (\|v\|_2^2+M^{-1}\log L\,\|v\|_1^2).
 \tag{6}
$$

The Dirichlet form of $D_0$ dominates a constant times that of the uniform step on the square $[-h,h]^2$, $h=\lfloor W/3\rfloor$. This follows by summing squared differences, and gives the reverse order for inverses on the mean-zero space by the variational formula. For frequency $p$ represented in $[-L/2,L/2]^2$ the latter form has symbol at least $c'\min(1,W^2|p|^2/L^2)$. To see this, the one-dimensional normalized sum $d_h(\theta)$ of $e^{ij\theta}$, $-h\le j\le h$, has $1-|d_h|\gtrsim\min(1,h^2\theta^2)$ on $[-\pi,\pi]$. For $|\theta|\le4/h$ use $1-|d_h|^2$ as an average of $1-\cos((j-k)\theta)$ on pairs with $h/8\le |j-k|\le h/4$. Above $4/h$ use the sine quotient and $|\sin(\theta/2)|\ge|\theta|/\pi$. Take the coordinate of larger frequency in the product symbol. Parseval and $|\widehat v(p)|\le\|v\|_1/\sqrt N$ in orthonormal normalization give (6) by summing $|p|^{-2}$.

For $-1+b\le\lambda<1$ one has $|1-q\lambda|^{-1}\lesssim(1-\lambda)^{-1}$. In the identity

$$
 [(I_N-qS)^{-1}_{\perp}a]_i
 =a_i+q(S e_i)^*(I_N-qS)^{-1}_{\perp}a
$$

the last pairing uses the mean-zero projection on the left implicitly. Spectral Cauchy–Schwarz and (6) bound it by the product of $O(\sqrt{(1+\log L)/M})$ and $O(\sqrt{M(1+\log L)})$. This proves (5).

## 3. Elementary local input

For bulk $E$, $\eta\le y\le10$, $G=(H-E-iy)^{-1}$,

$$
 \max_{ij}|G_{ij}-m(E+iy)\delta_{ij}|\prec (My)^{-1/2}.
 \tag{7}
$$

Here and below reflection gives the lower half-plane estimates. We give details as the scale is important. Use the Schur complement with row $i$ deleted, minor resolvent $G^{(i)}$ and off-diagonal row $h_i$. By the [Hanson–Wright inequality, Theorem 1.1](https://arxiv.org/abs/1306.2872) applied conditionally to real and imaginary parts,

$$
 h_i^*G^{(i)}h_i-\sum_{j\ne i}s_{ij}G^{(i)}_{jj}
 \prec \left(\sum_{j,k\ne i}s_{ij}s_{ik}|G^{(i)}_{jk}|^2\right)^{1/2}.
$$

This means a bound by the random right side times $N^a$ outside events of arbitrary polynomial smallness. The operator norm term is bounded by the same Hilbert–Schmidt norm. When minor diagonals are bounded, Ward's identity $\sum_k|G_{jk}|^2=|\Im G_{jj}|/y$, also valid in minors, makes the bound $O((My)^{-1/2})$ up to $N^a$. Replacing minor diagonals by full ones costs $O(1/(My))$ by $G_{jj}-G^{(i)}_{jj}=G_{ji}G_{ij}/G_{ii}$ and Ward, plus the omitted diagonal term $O(1/M)$ when full diagonals are bounded. The off-diagonal formula $G_{ij}=-G_{ii}(h_i^*G^{(i)})_j$ for $j\ne i$ gives the same scale by the conditional linear subgaussian bound.

For clarity, start at $y=10$ where all resolvent norms are at most $1/10$. The equation

$$
 -1/G_{ii}=z+(Sg)_i+O_\prec((My)^{-1/2}),\qquad g_i=G_{ii},
$$

uses $H_{ii}\prec M^{-1/2}$. Subtract $-1/m=z+m$, multiply by $mG_{ii}$ and use contraction at 10. At subsequent steps on a descending mesh of spacing at most $N^{-5}$ (take order $N^5$ steps), the Lipschitz bound $y^{-2}$ keeps all entries close to $m\delta_{ij}$ before the new estimate. In particular $G_{ii}$ stays away from zero and the minor identity bounds minor diagonals. Writing $\delta=g-m\mathbf{1}$, the equation and (4) give
$\|\delta\|_\infty\lesssim\|\delta\|_\infty^2+O_\prec((My)^{-1/2})$.
Absorb the quadratic term. The same fixed small power loss in the conditional bounds works at every step since $M\eta=r^2/K\ge r$. Apply a union bound to these inequalities on the mesh, including an energy mesh, then interpolate. This proves (7).

At fixed height, normalized traces therefore converge to the semicircle transform. For example, knowing this on a countable dense subset of the upper bulk strip identifies every subsequential vague limit of the empirical laws by analytic continuation and Stieltjes inversion. More explicitly, take a further subsequence with almost sure convergence on that countable set, use compactness of subprobabilities for vague convergence and that resolvent kernels vanish at infinity. The identified limit has mass one, giving weak convergence in probability. Thus for ranks in $[\alpha N,(1-\alpha)N]$, a fixed compact bulk interval containing the corresponding semicircle quantiles in its interior suffices with probability tending to one.

## 4. Compression estimates used in one improvement step

Write $G_a=(H-z_a)^{-1}$, $R_a=\eta G_a$, where $z_a=E_a\pm i\eta$. Let $Q_a=R_a^*R_a=\eta\Im G(E_a+i\eta)$, independent of sign. For a test (1) put

$$
 C_{12}=R_1 A R_2,\qquad
 Y=\|C_{12}\|_2,\qquad P=Y^2=\operatorname{Tr} Q_1 A Q_2 A.
 \tag{8}
$$

In particular $P$ is a fixed linear combination of the four traces $\operatorname{Tr}R_1 A R_2 A$, since $Q_a=(R_a^+-R_a^-)/(2i)$. These are signed resolvents at the same two energies. All estimates below for $Y$ are independent of the signs. By (7) and Ward,

$$
 \|R_a\|\le1,\quad \|R_a\|_2\prec r,\quad
 \max_i\|R_a e_i\|_2\prec\sqrt\eta .
$$

Assume on a larger compact bulk interval $I_+$ that $Y\prec\Lambda$ for **each deterministic** test (1) and energy pair, uniformly in the probability bounds, with

$$
 t\le\Lambda\le r,\qquad J=\min(K,1+K\Lambda).
$$

This holds initially for $\Lambda=r$. Work on $I_-$ strictly inside $I_+$. Constants may depend on the fixed gap. Tests satisfying (1) up to logarithmic factors are allowed by rescaling. Complex diagonal tests can be split into real and imaginary parts when used in a norm estimate.

Around each energy in $I_-$ take a neighborhood of radius half the interval gap, contained in $I_+$. Partition it into disjoint bins on a regular mesh of step $\eta$, shortening the last bin if necessary. Let $U,V$ denote spectral projections of any two such bins. With overwhelming probability, up to $N^a$ losses,

$$
 \operatorname{rank}U\prec n,\qquad \|Ue_i\|_2\prec\sqrt\eta,\qquad
 \|U A V\|_2\prec\Lambda .                                   \tag{9}
$$

Indeed the modulus of $R$ centered at a bin midpoint is bounded below by a constant on that bin. Use (7), (8) and left and right multiplication by bounded spectral factors. The sum of the maxima of $|R_a|$ on the bins for $E_a$ is $O(\log N)$. The complementary spectral part, denoted far, has norm $O(\eta)$.

For any deterministic diagonal $D$ satisfying

$$
 \|D\|_1\lesssim 1,\qquad \|D\|\lesssim 1/M                  \tag{10}
$$

(also allowing logarithmic factors), (9) applied after centering $M|D|$, or $MD$, gives

$$
 \|U|D|U\|\prec J/N,\qquad \|U D V\|_2\prec(r+K\Lambda)/N. \tag{11}
$$

The constant part has norm $O(1/N)$ and rank at most $\operatorname{rank}U$ after compression. Use also the trivial $O(K/N)$ operator bound. These estimates apply in particular to any variance row taken as a diagonal. A polynomial number of deterministic tests used in any one step is legitimate. No supremum over adaptively selected tests is needed.

Here and below $\max|T_{ij}|$ denotes the entry maximum. We record consequences with their tail estimates. Write $C=C_{12}$, $V_3=R_1 A R_2 A R_3$, allowing repeated energies and either sign. Then

$$
 \begin{aligned}
 \|C\|_1&\prec r\Lambda,&\quad \max|C_{ij}|&\prec\eta\Lambda,\\
 \|V_3\|_2&\prec\Lambda^2,& \max|(V_3)_{ij}|&\prec\eta\Lambda^2 .
 \end{aligned}                                                \tag{12}
$$

For the near terms insert the bins at every resolvent and sum their logarithmic weights. A test between two bins costs at most $\Lambda$ in Hilbert–Schmidt or operator norm, and each coordinate endpoint costs $\sqrt\eta$. Trace norm costs a further factor $r$ by rank. With a far factor the trace norm of $C$ is at most $O_\prec(\eta\sqrt N\sqrt{\eta M})=O_\prec(rt)$, using $\|A R_a\|_2^2\prec\eta M$ from (1) and Ward. Its entries then cost $O_\prec(\eta\sqrt\eta)$. Any far factor in $V_3$ gives Hilbert–Schmidt bound $O_\prec(\eta r)\le O_\prec(\Lambda^2)$ by keeping another factor in Hilbert–Schmidt norm. A far middle gives entry bound $O_\prec(\eta^2)$. One far endpoint with the other factors near costs $O_\prec(\eta\Lambda\sqrt\eta)$ by (9), and two far endpoints cost $O(\eta^2)$. Here $\sqrt\eta\le1/r\le t$.

For $D,B_0$ satisfying (10) we will use

$$
 \begin{aligned}
 \max_i\sum_j |D_{jj}|\, |(G_a)_{ij}|^2&\prec J/n,\\
 \sum_{ij}s_{ij}|C_{ji}|^2&\prec (J/N)\Lambda^2,\\
 \sum_{ij}|(B_0)_{ii}|s_{ij}|(G_a D G_a)_{ji}|^2&\prec J^3/n^3.
 \end{aligned}                                                \tag{13}
$$

For the first, on each bin apply (11) to the row of $R_a$ and use (9), then divide the norm by $\eta$ and sum in weighted Euclidean norm. The far part of $G_a$ has bounded norm, contributing $O(K/N)$ to the square. For the second, with both factors near, each column on a left bin is measured against a variance row using (11). Sum via the triangle inequality in weighted norm and (9). The far terms have unweighted Hilbert–Schmidt norm $O_\prec(\eta r)$, and $K(\eta r)^2\le\Lambda^2$.

For the third, if $\Lambda\ge1$, simply use $s_{ij}\lesssim K/N$ and
$\|(G_a D G_a)e_i\|_2\prec (K/N)\eta^{-3/2}$ by Ward. This gives $K^3/n^3$. Otherwise $r+K\Lambda\le 2r$. For a matrix $T=U T V$, applying (11) first to its columns with weights $s_{ij}$ and then to its rows with weights $|(B_0)_{ii}|$ gives

$$
 \sum_{ij}|(B_0)_{ii}|s_{ij}|T_{ji}|^2\prec (J/N)^2\|T\|_2^2 .
$$

This inequality is pathwise on the event controlling the weight compressions. Apply it bin by bin to $R_a D R_a$ and use the second estimate of (11). After dividing by $\eta^4$ the cost is $O_\prec(J^2 r^2/(N^4\eta^4))=O_\prec(J^2/n^3)$. A far part of $R_a D R_a$ has Hilbert–Schmidt norm $O_\prec(\eta r K/N)$. Its weighted norm is at most $O_\prec(\eta r K^2/N^2)$ before dividing by $\eta^2$, which suffices since $\eta K^2\le1$. This proves (13).

## 5. Derivatives and moment bookkeeping

Let $\partial_{ij}$ vary the one real upper triangular variable, using the direction

$$
 \Delta_{ij}=(e_i e_j^*+e_j e_i^*)/(1+\delta_{ij}).
$$

Thus $\partial G=-G\Delta G$, $\partial R=-G\Delta R=-R\Delta G$. For fixed derivative orders through three we have

$$
 \begin{aligned}
 \max_{i,j,k,l}|\partial_{ij}^{d} C_{kl}|&\prec\eta\Lambda
       &&(0\le d\le3),\\
 \max_{ij}|\partial_{ij}^{d} P|&\prec\Lambda^2
       &&(1\le d\le3),\\
 \left(\sum_{ij}|\partial_{ij}P|^2\right)^{1/2}&\prec\Lambda^2/\eta .
 \end{aligned}                                                \tag{14}
$$

In the first line each derivative cuts a resolvent, leaving one entry of $C$ and entries of $G_1,G_2$. In the trace representation of $P$ in (8), the first cut produces an entry of a triple as in (12) divided by $\eta$, with the repeated endpoint resolvent. This also gives the last line. Further cuts give either the triple times single $G$ entries divided by $\eta$, or two double chains times such entries divided by $\eta^2$. This proves (14) using (7), (12). For $X=\operatorname{Tr}D(G_a-m_a I_N)$, $m_a=m(z_a)$, we similarly have

$$
 \max_{ij}|\partial_{ij}^d X|\prec J/n\quad(1\le d\le3).    \tag{15}
$$

Use the first line of (13) and Cauchy–Schwarz for $G_a D G_a$, then bounded single entries.

We spell out how Taylor remainders and high probability estimates are used. If $h=H_{ij}$, $s=s_{ij}$, expand in this variable conditionally on all others. For a function $f$ of it,

$$
 \mathbb E h f(h)=s\,\mathbb E f'(h)
        +\tfrac12\mathbb E h^3\,\mathbb E f''(h)+\mathcal R .
 \tag{16}
$$

For conditional expectations the third moment is deterministic. The absolute remainder is at most a constant times the expectation of

$$
 (|h|^4+s|h|^2+s^{3/2}|h|)\sup_{v\in[0,h]}|f'''(v)|
$$

with segment orientation immaterial. This follows by Taylor expansion of $f,f',f''$ at zero through orders $2,1,0$, respectively. If retaining just the variance term, the analogous bound is $(|h|^3+s|h|)\sup |f''|$ in expectation. Always omit zero-variance entries.

For use in these bounds, the entrywise estimates needed from (7), (14) and (15) hold throughout the segment for that variable. Indeed $|h|\prec M^{-1/2}$ uniformly on the support. The resolvent update for $H+w\Delta$, $|w|\le |h|$, is

$$
 G(w)=G-G\,w\Delta(I_N+G w\Delta)^{-1}G .
$$

The middle matrix after the minus sign between the two $G$'s is supported on the two coordinates with entries $O(|w|)$, by the two-by-two inverse and (7). Thus updated single entries are bounded, double entries are linear combinations of old double entries with bounded coefficients at the endpoints, and the middle update of a triple additionally produces products of two doubles divided by $\eta$ times $O(|w|)$. The same endpoint argument applies to $G D G$. Consequently the entry bounds used in (14)–(15) persist. In particular

$$
 |P(v)-P(h)|\prec M^{-1/2}\Lambda^2,\qquad
 |X(v)-X(h)|\prec M^{-1/2} J/n                               \tag{17}
$$

uniformly on the segments. We need the summed first derivative in (14) only at $H$.

In moment estimates each finite collection of dominated factors can be replaced, in absolute value, by its deterministic scales times $N^a$ for arbitrary $a>0$, **leaving undifferentiated moment powers inside the expectation**. Indeed restrict to the simultaneous good event with small enough individual losses, and use the deterministic polynomial bounds from $\|G\|\le\eta^{-1}$, moment bounds for $h$, and Cauchy–Schwarz on the complement. For each fixed moment order the resulting additive error is $O(N^{-D})$ for arbitrary $D$, even after polynomial sums. In particular the remainder weights in (16) cost $s^2$, or $s^{3/2}$ in the shorter expansion, up to $N^a$. Segment powers are bounded using (17). This argument takes the unconditional expectation of the Taylor bound, without conditioning any good-event indicator into the expansion.

We use the following elementary implication for $Z\ge0$ polynomially bounded. If for all large fixed integers $p$, any $a,D>0$, and a fixed $d_0$,

$$
 \mathbb E Z^p\le C_{p,a,D}N^a\sum_{d=1}^{d_0}
   U^d\,\mathbb E(Z+U)^{p-d}+O(N^{-D}),                     \tag{18}
$$

where $U$ is deterministic between reciprocal polynomial and polynomial scales, then $Z\prec U$. Divide by $U^p$, use Hölder and $\|Z/U+1\|_p\le\|Z/U\|_p+1$. If $\|Z/U\|_p\ge1$ this gives $\|Z/U\|_p\le C'_{p,a}N^a$. Use Markov with small $a$ and large fixed $p$. An unbounded sequence of even orders suffices.

## 6. Averaged one-resolvent estimate

Under the hypothesis of §4 we prove, uniformly for deterministic $D$ satisfying (10),

$$
 X=\operatorname{Tr}D(G-m I_N)\prec J/n.                     \tag{19}
$$

All spectral parameters in §§6–7 are at height $\eta$ in modulus, with energies in $I_-$. For column vectors $d=\operatorname{diag}D$ set $b=(I_N-m^2 S)^{-1}d$, $B_0=\operatorname{diag}(b)$, so (4) gives (10) for $B_0$. Pairings in the resolvent equations are bilinear. Write $\delta_i=G_{ii}-m$. Suppose initially $\max_i|(S\delta)_i|\prec H_0$, with $H_0=\sqrt{K/n}$ by (7).

Take an even integer $p\ge4$ and $Z=\overline X |X|^{p-2}$. Multiply the trace identity from $G=m I_N-m HG-m^2G$ by $Z$, take expectations, and use the shorter expansion of (16) in $\sum b_i H_{ij}G_{ji}Z$. Since

$$
 -\partial_{ij}G_{ji}=G_{jj}G_{ii}+\mathbf{1}_{i\ne j}G_{ji}^2,
$$

the $m^2\operatorname{Tr}B_0G$ term cancels, and moving $m^2 b^T S\delta$ to the left gives $d^T\delta=X$. Explicitly,

$$
 \begin{aligned}
 \mathbb E|X|^p
 ={}&m\,\mathbb E\left[Z\left(\sum_i b_i\delta_i(S\delta)_i
               +\sum_{i\ne j}b_i s_{ij}G_{ji}^2\right)\right]\\
 &-m\sum_{ij} b_i s_{ij}\mathbb E[G_{ji}\partial_{ij}Z]
   +\text{Taylor error}.
 \end{aligned}                                                \tag{20}
$$

The coefficient of $Z$ is dominated by $H_0\sqrt{K/n}+J/n$ by (7) and (13). For the differentiated power use $|\partial_{ij}X|\le 2|(G D G)_{ji}|$ (the product is symmetric). Cauchy–Schwarz in weights $|b_i|s_{ij}$ with the first and third lines of (13) gives a coefficient dominated by $(J/n)^2$ multiplying $|X|^{p-2}$. For the error, distribute two derivatives on $G_{ji}Z$. Each of the $q$ distinct differentiated copies of $X$ or $\bar X$, $0\le q\le2$, costs $J/n$ by (15). The other derivatives hit bounded single entries. The weights sum to
$\sum |b_i|s_{ij}^{3/2}\lesssim M^{-1/2}$ up to logarithms, and $M^{-1/2}\le1/n$. By (17) the remaining powers cost at most $(|X|+J/n)^{p-1-q}$ up to the losses explained after (17). Thus (18) gives

$$
 X\prec J/n+H_0\sqrt{K/n}.
$$

Apply this also to every variance row for the next $H_0$. Three applications starting with $\sqrt{K/n}$ suffice since $(K/n)^2\le1/n$. This proves (19).

## 7. The two-resolvent equation and closure

Fix $A$ as in (1). For each sign choice let $m_a=m(z_a)$, $b=(I_N-m_1m_2 S)^{-1}_{\perp}a$, $B=\operatorname{diag}(b)$. By (5), $\|B\|\lesssim 1+\log L$. Write $C=R_1 A R_2$, $c_i=C_{ii}$, $F_B=\operatorname{Tr} C B$, $\delta_{a,i}=(G_a)_{ii}-m_a$, and $Z=P^{p-1}$ for $p\ge5$. We have

$$
 F_B=m_1\eta\operatorname{Tr} A R_2 B
      -m_1\sum_{ij} b_i H_{ij} C_{ji}-m_1^2 F_B .
$$

In the variance term of (16) we use the exact real identity

$$
 -\partial_{ij} C_{ji}=(G_1)_{jj} C_{ii}
       + C_{jj}(G_2)_{ii}
       +\mathbf{1}_{i\ne j} C_{ji}\big((G_1)_{ji}+(G_2)_{ji}\big).
 \tag{21}
$$

The first term cancels $m_1^2 F_B$ after its constant part is taken. Moving the $m_1m_2 b^T S c$ term to the left gives $F_A=\operatorname{Tr} C A$. Thus

$$
 \begin{aligned}
 \mathbb E F_A Z
  ={}& m_1\,\mathbb E\left[Z\left(\eta\operatorname{Tr} A R_2 B
          +\sum_i b_i c_i(S\delta_1)_i
          +\sum_j c_j(S B\delta_2)_j
          +\mathcal T\right)\right]\\
   &-m_1\sum_{ij} b_i s_{ij}\mathbb E[C_{ji}\partial_{ij} Z]
      +\mathcal C_3+\mathcal E_4,\\
 \mathcal T={}&\sum_{i\ne j} b_i s_{ij} C_{ji}
                           ((G_1)_{ji}+(G_2)_{ji}),\\
 \mathcal C_3={}&-\frac{m_1}{2}\sum_{ij} b_i\,\mathbb E H_{ij}^3\,
                      \mathbb E[\partial_{ij}^2(C_{ji}Z)] .
 \end{aligned}                                                \tag{22}
$$

Here $\mathcal E_4$ is the remainder of (16) with its prefactors. Independence is used one upper triangular variable at a time even though the sums are ordered. Taking the signed linear combination from (8) of the left sides gives exactly $\mathbb E P^p$.

For the estimates define

$$
 g=t/\Lambda+K/r,\qquad 1/r\le g\le2 .
$$

We bound the terms by coefficients of the form

$$
 g\Lambda^{2+2q}\,\mathbb E(P+g\Lambda^2)^{p-1-q},
 \qquad 0\le q\le3,                                          \tag{23}
$$

up to constants depending on $p$, arbitrary $N^a$ losses and negligible errors in the sense of §5. Here $q$ counts distinct copies of $P$ hit by derivatives.

**Undifferentiated terms.** The source is dominated by $\eta^2 M=t^2$, by (7) and (1). In the next two sums use (19) with a variance row or a variance row multiplied by $b_i$ in the summation coordinate. Both satisfy (10) up to logarithms. Since $\sum_i |c_i|\le\|C\|_1$, their cost is $O_\prec(J\Lambda/r)$. For the real transpose term the first two estimates in (13) give

$$
 |\mathcal T|\prec \sqrt{(J/N)\Lambda^2}\sqrt{NJ/n}
                    = J\Lambda/r .
$$

These quantities are at most a constant times $g\Lambda^2$, since $J\le1+K\Lambda$ and $1/r\le t$.

**Derivative of the power in the variance term.** By $s_{ij}\lesssim K/N$, Cauchy–Schwarz, (8) and (14), its coefficient of $P^{p-2}$ is dominated by

$$
 (K/N)\Lambda\,\Lambda^2/\eta=(K/n)\Lambda^3
 \le (K/r)\Lambda^4 .
$$

**Third moments.** We give the details because a bound that merely replaces every entry of $C$ by $O_\prec(\eta\Lambda)$ here would lose bandwidth. First, by Cauchy–Schwarz,

$$
 \sum_{ij}s_{ij}|C_{ji}|\prec\sqrt K\,\Lambda,\qquad
 \sum_{ij}s_{ij}|\partial_{ij}P|\prec\sqrt K\,\Lambda^2/\eta,
 \tag{24}
$$

using $\sum_{ij}s_{ij}^2\lesssim K$. We also have

$$
 \sum_{ij}s_{ij}|\partial_{ij}^2 C_{ji}|\prec\sqrt K\,\Lambda .
 \tag{25}
$$

Indeed the second derivative divided by two is the $ji$ entry of

$$
 G_1\Delta G_1\Delta C+G_1\Delta C\Delta G_2+C\Delta G_2\Delta G_2.
$$

For $i\ne j$ a monomial contains either $C_{ij}$ or $C_{ji}$, or a diagonal $C_{ii}$ or $C_{jj}$ times at least one off-diagonal single entry between $i,j$. This follows by tracking the two switches from $\Delta=\Delta_{ij}$. In the first case use (24) and symmetry of $S$, in the second use (13) to bound the weighted absolute row sum of the off-diagonal single by $O_\prec(\sqrt{J/n})$, then $\sum_i |c_i|\prec r\Lambda$. For $i=j$ use bounded singles and $s_{ii}\lesssim1/M$, so the cost is $O_\prec(r\Lambda/M)$. This proves (25).

In $\mathcal C_3$ two derivatives on $C$ now cost (25). One on $C$ costs $\eta\Lambda$ by (14), paired with the second sum of (24). With both on $Z$, use the first sum of (24) and the entry bounds for the $q=1,2$ differentiated powers in (14). Since $|\mathbb E H_{ij}^3|\lesssim s_{ij}/\sqrt M$, the resulting coefficient is dominated by

$$
 \sqrt{K/M}\,\Lambda^{1+2q}\le (K/r)\Lambda^{2+2q}
$$

using $\Lambda\ge 1/r$ and $M=r^5/K$.

**Taylor remainder.** Three derivatives on $C_{ji}Z$ at a point of the segment cost at most $O_\prec(\eta\Lambda^{1+2q})$ times the remaining power for $0\le q\le3$ by (14) and its segment version. From (17), $M^{-1/2}\le g$ suffices for the shift in (23). The weights sum to $O(N/M)$ up to logarithms, so the coefficient is dominated by

$$
 (n/M)\Lambda^{1+2q}\le (K/r)\Lambda^{2+2q}.
$$

This completes (23).

For $U=\Lambda^2 g^{1/4}$, each coefficient in (23) is $O(U^{1+q})$ and $g\Lambda^2\lesssim U$. Applying (18) to the signed sum of (22) proves the improvement

$$
 Y\prec \Lambda\, (t/\Lambda+K/r)^{1/8}.                      \tag{26}
$$

To make the finite iteration precise, for a desired loss $N^\sigma$, choose $0<\rho<\sigma$ and $b_*=\min(\rho,\epsilon)/8$. Whenever $\Lambda\ge t N^\rho$, (26) permits replacement by $\max(t,\Lambda N^{-b_*})$ in stochastic domination. If already below $tN^\rho$, keep the old bound. Starting at $r$, at most $2+\lceil(2/5)/b_*\rceil$ steps suffice since $r/t\le r^2$. Take that many nested fixed intervals between the prescribed $I$ and a slightly larger compact bulk interval. The one-step proof was uniform for deterministic tests (1), so each induction supplies all the deterministic auxiliary tests required in the next one. As $\sigma$ is arbitrary, this gives $Y\prec t$ for deterministic energies. On a deterministic mesh of spacing $\eta$, every interval in (2) lies within distance $2\eta$ of a mesh center in a slightly larger compact interval. On it the corresponding $|R|$ is at least $1/\sqrt5$. A union bound and bounded spectral multiplication yield (2) uniformly, completing the proof.

## 8. Consequence below the window scale

**Corollary.** In the same bandwidth range, for fixed $0<\tau<2/5$, uniformly on $E\in I$, $N^{-1+\tau}\le y\le\eta$,

$$
 \max_{i,j}|G_{ij}(E+iy)-m(E+iy)\delta_{ij}|\prec (Ny)^{-1/2}.
 \tag{27}
$$

Thus $\sup_u\|u\|_\infty^2\prec N^{-1}$ over unit eigenvectors in $I$.

Write $D_i=\operatorname{diag}(s_{ij})_{j=1}^N$. On a slightly enlarged compact bulk interval (2) applied to $M(D_i-I_N/N)$, rescaled by a constant, yields for every bin projection $U$ of length at most $\eta$

$$
 \|U D_i U\|\le N^{-1}+O_\prec(t/M)\prec N^{-1},
$$

since $Kt=\sqrt{K/r}\le1$. It holds simultaneously for all rows. Descend in $y$ as in §3, starting at $\eta$ where the a priori smallness follows from (7). At a mesh point where all full diagonals are bounded above and away from zero in modulus, we claim

$$
 \max_{i,j}\|D_i^{1/2} G e_j\|_2\prec (Ny)^{-1/2},\qquad
 \max_i\|D_i^{1/2} G D_i^{1/2}\|_2\prec(Ny)^{-1/2}.           \tag{28}
$$

Here and in this descent, the stated bounds hold on the intersection of the high probability events with the indicated a priori conditions. In the fixed neighborhood of $E$ use the bins from §4, taking the two bins adjacent to $E$ and the bins at distances at least $k\eta$, $k\ge1$, on either side. Each multiplication by $D_i^{1/2}U$ costs $O_\prec(N^{-1/2})$ in operator norm. On the adjacent bins, Ward gives $\|G e_j\|_2\lesssim y^{-1/2}$ and $\|G\|_2\lesssim\sqrt{N/y}$. On a bin at distance $k\eta$ use $\|U G e_j\|_2\prec\sqrt\eta/(k\eta)$ and $\|U G\|_2\prec r/(k\eta)$ by (9). Summing costs a logarithm. Outside the neighborhood $G$ has bounded norm. Each far contribution is $O(M^{-1/2})$, using $\|D_i^{1/2}\|_2=1$ on one side of the double product. This proves (28) since $Ny\le n\le M$.

For the minor with row $i$ deleted, restrict all factors to surviving indices when appropriate. By the rank-one minor identity, the weighted double product in (28) changes after restriction by a correction of Hilbert–Schmidt norm $O_\prec((Ny)^{-1})$. Indeed its numerator is an outer product of the two weighted $i$-th columns, using real symmetry. The single weighted column changes by at most $O_\prec((Ny)^{-1/2})$, since $|G_{ij}/G_{ii}|\lesssim1$ under the entrywise smallness maintained in the descent. The weighted diagonal replacement in the Schur equation costs $O_\prec((Ny)^{-1}+M^{-1})$ by (28).

The same conditional inequalities used in §3, now with these minor bounds, give Schur errors and off-diagonal estimates of order $O_\prec((Ny)^{-1/2})$. The concentration events with random minor norms on the right are imposed unconditionally on the full mesh before using (28). Thus the spectral projections of the full matrix need no independence from the row. Absorption by (4) and the mesh argument of §3 apply since $Ny\ge N^\tau$. This proves (27), including an improvement at the starting height. Finally, spectral positivity gives $|u(j)|^2\le y\,\Im G_{jj}(\lambda_u+iy)$. Taking arbitrarily small fixed $\tau>0$ proves the assertion.

## 9. Scope and comparison

The proof uses a positive spectral window much wider than one level. At our height the eigenvector estimate survives because the **whole** compressed test is small in unnormalized Hilbert–Schmidt norm. The competing terms $M\eta^2$ and $K/r$ in §7 explain the limitation of this argument. When $K/r$ fails to vanish polynomially, (26) no longer gives the stated contraction. No inference about failure of equidistribution follows.

The [one-dimensional zigzag theorem](https://arxiv.org/pdf/2506.06441) treats general entry laws in both symmetry classes on a one-dimensional torus, see §2. Its one-dimensional geometry is different from the support here. The two-dimensional QUE theorems in [arXiv:2503.07606, Theorem 2.4](https://arxiv.org/pdf/2503.07606) and [arXiv:2507.11945, Theorem 1.7](https://arxiv.org/pdf/2507.11945) concern complex Gaussian models. The [exponential localization-length lower bounds, v5](https://arxiv.org/abs/2609.24426v5) also assume complex Gaussian entries. The [real Gaussian block result, Theorem 1.3](https://hexagonmath.org/pdf/2612.02012v2) concerns delocalization with a block structure. The contribution here is a direct proof for independent real subgaussian entries throughout the two-dimensional Manhattan band, including spatially varying variances and skew laws, with relative cell error and the two-window estimate (2). None of these band results is used as a lemma.

