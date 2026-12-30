# Polynomial conditioning and the leading quasihole free energy in the fermionic Moore–Read disk

**PC-5229 (PC-005229) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement

Use the physical plane integral for the Gaussian disk state of the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005229/), with no hard wall. Put $R=2\sqrt N\,\ell_B$, and in the proof write $z,w$ for the electron and hole coordinates **divided by $R$**. Let

$$
 d=2^{M-1},\qquad L_N=\sqrt N(\log N)^{3/2}.
$$

Fix $M\ge2$ and $b>0$. Take even $N$ sufficiently large and

$$
 |w_a|\le 1,\qquad |w_a-w_c|\ge N^{-b}\quad(a\ne c).                 \tag{1}
$$

In particular $b=1$ suffices for the bulk regime of the question. Constants below may depend on $M,b$. Write $N^{O(1)}$ for a polynomial bound uniform in this set, the branch and the unit channel vector.

**Theorem.** In the unitary fusion basis the physical Gram matrix is positive definite and obeys

$$
 \boxed{\quad \kappa(G_N(Rw))\le N^{C},\qquad
 \left\|\frac1N\log\!\left(G_N(Rw)/C_N^*\right)\right\|_{\rm op}
 \le C\,\frac{(\log N)^{3/2}}{\sqrt N} .\quad}                       \tag{2}
$$

Here $\kappa=\lambda_{\max}/\lambda_{\min}$, and the logarithm is the Hermitian matrix logarithm. In the conventions below one can take

$$
 C_N^*= Z^{\rm phys}_{N,0}\ R^{\,2MN+M(M-1)/2}e^{-MN},                \tag{3}
$$

where $Z^{\rm phys}_{N,0}$ is the squared norm of the no-hole state with the same electron measure and unit Majorana two-point coefficient. Common changes in the normalization of the blocks multiply (3) by the corresponding squared modulus. Neither estimate requires a plasma phase assumption. Section 9 gives a consequence for spatially averaged Berry curvature.

The first estimate controls the worst destructive interference among blocks. For that estimate alone one can take $C=1000(b+5)M^4$ for all sufficiently large $N$. The second controls position dependence, including the coefficient of the term of order $N$ that cancels the quasihole Gaussian. It allows residual norm ratios $\exp(O(L_N))$ between positions. Even the polynomial bound at one position does **not** give $\kappa\to1$. Convergence of the normalized Gram matrix itself remains open here.

### Proof outline

Removing the electron Jastrow factor leaves a sequence of alternating functions with a prescribed two-electron residue. Subtracting a Pfaffian kernel with this residue leaves only finitely many exterior generators. To invert a channel combination we first fix a few electron coordinates so its scalar coefficient is large enough. A comparison of minors by duplicating half the deleted coordinates pays only a polynomial cost per deletion. This proves the condition bound. For the absolute scale, after extracting the electric factors, the kernel differs from the no-hole Cauchy kernel by a matrix of rank $O(\sqrt{N\log N})$ up to a small entrywise error on a set carrying a fixed fraction of the norm. The minor comparison then costs $\exp(O(L_N))$ in either direction. An electrostatic energy estimate handles the electric factors.

## 2. Normalization and the finite Ising input

Set

$$
 \Delta(z)=\prod_{i<j}(z_i-z_j),\quad P(t)=\prod_a(t-w_a),\quad
 g(t)^2=P(t),\quad d\nu(t)=(2N/\pi)\,d^2t .
$$

Use the vector of chiral blocks

$$
 S_n(z)=\Delta(w)^{1/8}\prod_{i=1}^n g(z_i)\,
   \left\langle \prod_{a=1}^{2M}\sigma(w_a)
                  \psi(z_1)\cdots\psi(z_n)\right\rangle ,
 \qquad v=S_0 .                                                      \tag{4}
$$

Branches in (4) are correlated. The electron variables of $S_n$ are single-valued. The holes fuse to $1$ for even $n$ and to $\psi$ for odd $n$, in spaces $H_+,H_-$ of dimension $d$ each. Use a tree fusing the holes first, then adjoining the Majoranas in order. The odd space is used only for identities. For a unit row $c$ on $H_+$, write $S_n^c=cS_n$ when $n$ is even. Put

$$
 W(z)=|\Delta(z)|^2 e^{-N\sum_i|z_i|^2},\qquad
 Q_c=\int W(z)^2 |S_N^c(z)|^2\,d\nu^N,\qquad
 Z=\int W(z)^2|\operatorname{Pf} C(z)|^2\,d\nu^N ,
 \quad C_{ij}=\frac1{z_i-z_j}\quad(i\ne j),                           \tag{5}
$$

with skew diagonals zero. The scaled physical Rayleigh quotient includes a further factor $e^{-(N/2)\sum_a |w_a|^2}$ multiplying $Q_c$. In a row convention the test column is $c^{\mathsf T}$.

We specify the external CFT facts used here. These are genus-zero Ising block identities, independent of the physical inner product. See [chiral Ising correlators, Secs. II–IV, especially (7), (8), (43) and the odd-fermion construction](https://arxiv.org/pdf/1008.2863), [the paired-hole bosonization, App. F, (F5)–(F8)](https://arxiv.org/pdf/1008.5194), and [the fusion-tree formulation and Ising data, App. A](https://arxiv.org/pdf/0707.1889). We use the usual unitary changes of fusion tree and braids of the **chiral theory**. No Berry or plasma claims of these references enter.

**Pair residues.** The $\psi\psi$ OPE has leading term $1/(t-u)$ in the vacuum channel, $\psi\sigma$ has only the $\sigma$ channel with exponent $-1/2$, and a Majorana at infinity decays as $O(t^{-1})$. The $\psi$ subcategory has trivial associator and exchange sign $-1$. Consequently $S_n$ is alternating, meromorphic with at most simple pair poles, grows as $O(t^{M-1})$ in each variable at infinity, and

$$
 \operatorname{Res}_{t=u}S_n(t,u,Y)=P(u)S_{n-2}(Y).                  \tag{6}
$$

Indeed the square roots remove the spin monodromy in the electron variables, and the fermion pair fuses without changing the hole tree.

**Vacuum vector.** The spin-only formula, absorbing the charge prefactor of (4), is

$$
 v_p^2=d^{-1}\sum_{q\in\{0,1\}^{M-1}}(-1)^{p\cdot q}
      \sqrt{\Delta(w_{\ell_q})\Delta(w_{\ell'_q})} .                 \tag{7}
$$

The two groups take one member each from each consecutive reference pair, up to joint interchange, with the binary ordering of (43) in the first reference. This identity can be used in one choice of basis and consistent continuation. The Walsh transform is invertible with fixed norm bounds. Each radicand is a product of $M(M-1)$ differences. Thus

$$
 N^{-O(1)}\le \|v\|\le N^{O(1)} .                                    \tag{8}
$$

In particular we do not assume a lower bound on any specific component.

**Single-spin evaluation.** Fuse the **first** fermion into hole $j$. After multiplication by $g$ this gives

$$
 S_{n+1}(w_j,Y)=\alpha_j\,T_j S_n(Y),\qquad
                     \alpha_j^2=-P'(w_j)/2 ,                        \tag{9}
$$

where $T_j$ interchanges the two parity spaces. Here the choice of square root merely fixes a phase of $T_j$. To see why the same two maps suffice for all $n$, recouple the subtree consisting of the holes and first fermion, moving that fermion to the chosen spin on a fixed path among the holes. This tree change and braid act only inside that subtree. Its output label is determined by the parity of the remaining $n$ fermions. All vertices above it are unchanged and have multiplicity one. In the new tree $\psi\sigma\to\sigma$ contributes its fixed nonzero OPE coefficient times $(t-w_j)^{-1/2}$. Multiplying by $g(t)$ leaves a factor of modulus $|P'(w_j)|^{1/2}$ times the OPE coefficient. Thus on each parity the maps in (9) are scalar multiples of unitaries of bounded norm, uniformly in $n,w$. Equivalently one can absorb the usual coefficient of modulus $1/\sqrt2$ and a phase into (9). This argument uses only the elementary sewing and unitarity of the specified CFT. Continuation of the hole basis transports the maps as well. The normalization of the square in (9) will also follow from the ordered double evaluation.

More explicitly, in the successive fusion tree of the spins, the first $2M-1$ spins have total label $\sigma$. For $j=2M$, reassociate just $(\sigma\,\sigma)\,\psi$ with the total label fixed. On either parity there is only one allowed intermediate label on each side, so this move is a phase and preserves all earlier labels. For general $j$, first braid the selected spin to the last position and undo that braid after fusion, in the appropriate output space. The electron square roots contribute only a branch sign beyond the displayed local factor. These moves may be made with the other fermions outside the spin cluster. The resulting identities continue to generic spectator coordinates by single-valuedness in those variables.

### A quantitative spanning property

On the span of all the values of the $S_n$ in $H_+\oplus H_-$, the $T_j$ satisfy

$$
 T_j^2=1,\qquad T_jT_l=-T_lT_j\quad(j\ne l).                         \tag{10}
$$

In fact this span is invariant by (9). At distinct holes exchange the two first electrons. At the same hole first set $t=w_j$, then let $u\to w_j$ in $S_{n+2}(t,u,Y)$. Subtract
$(P(t)+P(u))S_n(Y)/(2(t-u))$ before evaluating. The remainder is regular and alternating there for generic $Y$, so vanishes on the diagonal. The ordered value is $-P'(w_j)S_n(Y)/2$, proving (10).

Here are details that also give uniformity in the test row. On this nonzero invariant span the $M$ commuting involutions $iT_{2a-1}T_{2a}$ have simultaneous eigenspaces. Each $T_{2a-1}$ flips just sign $a$ and is invertible. All $2^M$ sign patterns occur, so the span is the whole space and every joint eigenspace is one-dimensional. The products $T_I$, with $I$ an increasing subset of the $2M$ indices, span all matrices. Indeed polynomials in the commuting involutions give the one-dimensional projectors and sign flips connect all pairs. Alternatively their trace pairing is diagonal against $T_I^{-1}$, since every nonidentity word with distinct indices is negated by conjugation with some generator. For a nonempty even word choose an index in the word, and for an odd word one outside it.

For each unit row $c$ there is an even $I$, $k=|I|\le 2M$, such that

$$
 |S_k^c(w_I)|\ge N^{-O(1)} .                                        \tag{11}
$$

Indeed expand the parity-preserving rank-one map $c^*v^*/\|v\|$, extended by zero on $H_-$, in the word basis. Its coefficients are $2^{-M}$ times the trace against the inverse words, uniformly bounded by (9)–(10), and odd coefficients vanish. Acting on $v$ and testing by $c$ gives $\|v\|$. Apply (8), (9) and $|P'(w_j)|\ge N^{-b(2M-1)}$. This proves (11) even at a zero of one or more spin blocks.

## 3. A finite exterior expansion

In an exterior algebra on the ordered indices of a finite list $Y=(y_i)$, identify a skew matrix $D$ with $\sum_{i<j}D_{ij}e_i\wedge e_j$. Then $[e_J]\exp D=\operatorname{Pf}D_J$, with $J$ in increasing order. We use the usual signed shuffle multiplication. Define

$$
 K(t,u)=\frac{A(t)B(u)+B(t)A(u)}{2(t-u)},\qquad
 AB=P,\quad A,B\ \text{monic of degree } M .
$$

Split the roots in any two equal groups. There is an identity on every list

$$
 \mathcal S^c(Y):=\sum_{J\ {\rm even}}S^c_{|J|}(Y_J)e_J
     =\exp K(Y)\ U^c(Y),\qquad
 U^c=\sum_{I\subset\{0,\ldots,M-1\},\ |I|\ {\rm even}}
 a_I^c\bigwedge_{h\in I} p_h,\quad p_h=\sum_i y_i^h e_i .           \tag{12}
$$

The empty coefficient is $cv$ and all $a_I^c$ are $N^{O(1)}$.

**Proof.** Multiply the series by $\exp(-K)$. In each coefficient every residue cancels by (6) against the contraction of the same pair in $\exp(-K)$, with opposite sign. There are only simple poles along each pair divisor. The resulting alternating function is polynomial of degree at most $M-1$ in each variable by growth at infinity. Equivalently, one may first clear all poles by a Vandermonde and use divisibility by its relatively prime linear factors. The alternating monomials give exactly the determinants in (12), and vanish above degree $M$ in the exterior algebra. Coefficients on sublists depend only on that sublist.

For the bounds, at fixed $n\le M$, $S_n$ on any fixed bounded set of electron nodes separated from one another and the holes by inverse powers of $N$ is polynomially bounded. Induct from (8) with both parities. In the first variable subtract its simple partial fractions at the other electrons, whose residues are given by (6) and permutations. The remaining polynomial has degree at most $M-1$. Interpolate at $M$ of the holes, using (9) for the original values. The denominators cost only powers of $N$. For the polynomial coefficients of $\exp(-K)\mathcal S^c$ one can now interpolate on disjoint sets of $M$ fixed nodes per variable outside the unit disk. This proves the claim. It also shows directly that $\Delta(z)^2 S_n(z)$ is polynomial of individual degree at most $2(n-1)+M-1$ for $n\ge1$.

A useful version fixes an even list $X=(x_1,\ldots,x_k)$ with $k\le2M$. On the remaining indices one has

$$
 \sum_{J\ {\rm even}} S_{k+|J|}^c(X,Y_J)e_J
      =\exp K(Y)\ U_X^c(Y).                                         \tag{13}
$$

The even element $U_X^c$ belongs to the exterior algebra generated by the $M$ vectors $p_h$ and the $k$ vectors $\sum_i K(x_a,y_i)e_i$. Its constant term is $S_k^c(X)$. To prove this, order $X$ first in (12), split $K$ into the two internal parts and the cross part, and extract the coefficient of all the $X$ indices. The exponential of the cross part truncates at degree $k$ in $X$. For bounded nodes at mutual distances at least $N^{-4}$, the coefficients in (13) after removing $\exp K(Y)$ are bounded by $N^{O(1)}$ per exterior monomial, since the number of generators is fixed and their entries have this bound.

Whenever the scalar $S_k^c(X)$ is at least $N^{-O(1)}$ in modulus, $(U_X^c)^{-1}$ exists by the finite geometric series in its positive-degree part. The same coefficient and support bounds hold for $U_X^{c'}(U_X^c)^{-1}$ for any unit row $c'$. The products have degree at most $M+k$, irrespective of the length of $Y$. These statements are about the coefficients in the standard index basis, so no inverse of a matrix of sampled generators is needed.

## 4. Two estimates for the physical integral

### 4.1 Restricting the electron coordinates

For any normalized nonzero state in (5), the probability density of any $j$ labeled electrons with respect to $d\nu^j$ is bounded by 1. Indeed in the Gaussian polynomial space with squared weight $e^{-2N|t|^2}$, the orthonormal monomials are $(2N)^{h/2}t^h/\sqrt{h!}$. Weighted point evaluation has norm one by the exponential series. Tensor evaluation and integration prove the assertion.

All coordinates have modulus $\le3$ with probability $1-o(1)$, uniformly. The individual degree is $\le 2N+M$, and the tail of a normalized monomial beyond 3 is bounded by $2^{h+1}e^{-9N}$ by the gamma exponential moment at $1/2$ for $2N|t|^2$. Angular orthogonality and the union bound suffice. On this bounded region, with probability $1-o(1)$ all electron pairs and electron-hole pairs are at least $N^{-4}$ apart. For instance the two-labeled-electron bad volume is $O(N^2N^{-8})$, before summing over pairs. Call the resulting set $D$.

We will also use that the expected number in any region $E$ is at most $\nu(E)$. The one-body density matrix with trace $N$ is bounded by the identity by antisymmetry. Indeed the occupation of each normalized orbital is a projection on the antisymmetric space, as seen in a Slater basis containing that orbital. Apply this to the normalized evaluation vector. This stronger one-body bound is needed for a strip of shrinking area.

### 4.2 Deleting indices at polynomial cost

The following estimate is central. Let $F_m$ denote either $S_m^c$ (with even $m$) or the no-hole Pfaffian of $C$. In the latter case use $P=g=1$. Let $J\subset[N]$ have even cardinality $r$, and write $Y=z_{J^c},\ T=z_J$. Set $Q(F)=\int W^2|F_N|^2 d\nu^N$. Then

$$
 \int_{\max |z_i|\le3} W(z)^2\, |F_{N-r}(Y)|^2
                   \prod_{i\in J}|g(z_i)|^2\,d\nu^N
       \ \le\ (C_0 N)^{2r} Q(F).                                    \tag{14}
$$

The constant can be chosen absolute. In particular removing an unbounded number of indices requires no uniform lower bound on the Pfaffian. The case $r=0$ is immediate.

For $r>0$, take a uniformly random half-subset $A$ of the $r$ labels. Form an $N$-electron evaluation with $Y$ unchanged and a coincident pair at each $t_i,\ i\in A$. Differentiate the holomorphic polynomial $\Delta^2 F_N$ once in the first member of every such pair before evaluating. Multiply the modulus by the Gaussian at those coordinates. By (6), the resulting amplitude is

$$
 B_A=W(Y)|F_{N-r}(Y)|
 \prod_{i\in A}\left(e^{-2N|t_i|^2}|P(t_i)|\prod_{y\in Y}|t_i-y|^4\right)
 \prod_{i<j\in A}|t_i-t_j|^8 .                                      \tag{15}
$$

Here $W(Y)$ retains the original field $N$. The derivative removes the one remaining zero of the paired Vandermonde times the simple pole. Other factors are just evaluated.

Point evaluation at fixed $T_A$ gives

$$
 \int B_A^2\,d\nu^{N-r}(Y)\le (2N)^{r/2} Q(F).                       \tag{16}
$$

For one differentiated variable use the weighted functional
$e^{-N|t|^2}(\partial-2N\bar t)$ at $t$. Its norm is $\sqrt{2N}$, by differentiating the monomial kernel $e^{2Nz\bar u}$ or translating to zero. Every correction term in the mixed derivative has an undifferentiated coincident pair and vanishes. The tensor norm therefore gives (16).

In the geometric mean of (15) the inclusion probabilities are $1/2$ and $(r-2)/(4(r-1))$ for one and two labels respectively. Thus the amplitude whose square is integrated on the left of (14) equals

$$
 \left(\prod_A B_A^{1/\binom r{r/2}}\right)
 \prod_{i<j\le r}|t_i-t_j|^{2/(r-1)}
 \ \le\ 6^r\left(\mathbb E_A B_A^2\right)^{1/2}
$$

on the bounded region, with equality of the factorization understood by continuity at zeros. Integrate first in $Y$, then over the $r$ bounded variables with $\nu(\{|t|\le3\})=18N$. This proves (14). The balanced choice of the duplicated labels is what keeps the loss linear in $r$ in the exponent.

## 5. Polynomial conditioning

Fix any two unit rows $c,c'$. Choose $k,I$ from (11) for $c$. For the first $k$ labeled coordinates $X$, the polynomial
$p(X)=\Delta(X)S_k^c(X)$ has bounded degree depending only on $M$ and satisfies $|p(w_I)|\ge N^{-O(1)}$. There is a fixed $B$ such that on $D$, except for a set carrying $o(1)$ of the probability of the normalized **target** state $c'$,

$$
                         |S_k^c(X)|\ge N^{-B}.                       \tag{17}
$$

If the target is zero there is nothing to bound. For $k=0$ this follows immediately. For $k>0$, choose $D_0\ge1$ bounding the total degree. In the bounded real $2k$-dimensional box the volume where
$|p|<\epsilon|p(w_I)|$ is $O_M(\epsilon^{1/D_0})$. To check this, on each ray from $w_I$ use a common bounded radial interval covering the box. If the bad radial length is $s>0$, choose $D_0+1$ bad points separated by $s/(3(D_0+1))$ by successively discarding neighborhoods. Lagrange interpolation at radius zero bounds 1 by $C_M\epsilon s^{-D_0}$. Integrate in polar coordinates. Taking $\epsilon=N^{-(k+2)D_0}$ absorbs the $O_M(N^k)$ density bound from Section 4.1. Use also the boundedness of $\Delta(X)$. This proves (17).

Apply (13) on the retained set, multiplying the $c$-series by $U_X^{c'}(U_X^c)^{-1}$. Extract its top coefficient. There are at most $N^{O(1)}$ terms, each bounded by $N^{O(1)}$ times

$$
                  |S_{N-r}^c(z_{J^c})|,\qquad
 J\subset\{k+1,\ldots,N\},\quad r=|J|\le M+k,\quad r\ {\rm even}.
$$

On $D$, inserting the missing $\prod_{i\in J}|g(z_i)|$ costs only a power of $N$, since $r$ is bounded. The triangle inequality in $L^2$ and (14) give

$$
                         Q_{c'}\le N^{O(1)} Q_c .                    \tag{18}
$$

The retained target mass is at least half for large $N$. There is at least one nonzero state, by taking repeated residues in (6) down to $v\ne0$. Thus (18) implies full rank and the first part of (2). No statement about the equilibrium density of the fluid was needed for (18).

### A coarse explicit exponent in (18)

Put $B_0=b+5$. Here and below fixed prefactors are absorbed for sufficiently large $N$. From (7), $\|v\|$ is bounded above by a constant and below by a constant times $N^{-bM(M-1)/4}$. In (11) at most $2M$ factors $\alpha_j$ and then at most $2M^2$ differences for $\Delta(w_I)$ give $|p(w_I)|\ge N^{-6B_0 M^2}$. One may take $D_0=6M^2$ since the individual degree of $p$ is at most $k+M-2$. Thus $B=30B_0 M^3$ works in (17).

For (12) use the fixed interpolation nodes outside the disk with modulus at least 2. At each induction step of the partial fraction argument only the hole interpolation denominators cost powers of $N$, at most $N^{b(M-1)}$ times a fixed factor per step. There are at most $M$ steps. Thus $|a_I^c|\le N^{2B_0 M^2}$. In (13) at most $k$ additional kernel entries occur per term, each $O_M(N^4)$, and a fixed output coefficient uses only boundedly many terms. Every coefficient of $U_X^c$ or $U_X^{c'}$ is bounded by $N^{10B_0 M^2}$. The inverse series through power $3M$ suffices. Each transfer coefficient involves at most $3M+1$ such coefficient factors and $3M+1$ reciprocal scalars, with a bounded number of shuffles for fixed output indices. It is bounded by $N^{200 B_0 M^4}$, since
$(3M+1)(10M^2+30M^3)<200M^4$ for $M\ge2$.
The missing $g$'s, the sum over index sets and the square root of (14) cost at most $N^{12M^2+6M+2}$ together. Squaring and allowing for the retained mass gives the stated exponent $1000 B_0 M^4$.

## 6. Comparing neutral kernels across square-root cuts

Use the notation

$$
 \widehat S_n^c(Y)=S_n^c(Y)/\prod_i g(y_i),\quad
 \widehat K(t,u)=K(t,u)/(g(t)g(u)),\quad E=\widehat K-C .             \tag{19}
$$

Choose horizontal leftward cuts from the holes for the individual square roots. The signs of $g$ can now be chosen freely because (12) is an identity for the single-valued $S_n$ before row scaling. On $D$ all entries of $E$ are $N^{O(1)}$. Let $h=\sqrt{\log N/N}$. In addition to $D$, require that at most $C_1Nh$ electrons be within $20h$ of the union of the cuts, in the radius-three disk. Call this restricted set $D_1$. Its probability is at least $3/4$ for all sufficiently large $N$ for every nonzero state in (5), including the no-hole state. Indeed the strip has area $O_M(h)$, so Section 4.1 and Markov's inequality suffice with large fixed $C_1$.

**Approximation lemma.** For every configuration in $D_1$ there are skew matrices $H,D_e$ such that

$$
 E=H+D_e,\quad {\rm rank}\,H\le C_2\sqrt{N\log N},\quad
 \max|H_{ij}|\le N^{O(1)},\quad \max|(D_e)_{ij}|\le N^{-10}.          \tag{20}
$$

To prove this, cover the radius-three disk by a fixed square of side 8. Subdivide dyadically. Stop at a square of side $s$ and center $a$ if the center is more than $6s$ from the cuts. Otherwise subdivide until $s\in[h,2h)$, declaring any still unresolved square bad. A bad square lies in the prescribed strip. At each scale there are $O_M(1+1/s)$ unresolved squares, by the area of the $O(s)$-neighborhood of the finitely many straight segments in an enlarged box. Summing the children counts gives $O_M(1/h)$ squares in total. Use a fixed tie convention on boundaries.

For a good square, for each fixed column node $u=z_j$, the function

$$
 t\longmapsto
 \frac{(A(t)B(u)+B(t)A(u))/(2g(t)g(u))-1}{t-u}
$$

is analytic on $|t-a|<5s$. If $u$ is in this disk then the branch is the same, the numerator vanishes there and its first derivative also vanishes because $g'/g=P'/(2P)$. The extension is zero on the diagonal, as required. On one of the circles of radii $2s,4s$ the denominator has modulus at least $s$ everywhere, by choosing the farther radius from $|u-a|$. On either circle $|g(t)|\ge s^M$, and $|g(u)|\ge N^{-4M}$ on $D$. All numerators before division by the square roots are bounded by constants depending only on $M$. Thus a Taylor truncation at degree $C_3\log N$ has error at most $N^{-10}$ throughout the square by the geometric tail estimate, uniformly in the column. The row block has approximating rank $O_M(\log N)$ using the powers of $t-a$. Keep rows in bad squares exactly, of rank at most $C_1Nh$ in total. Finally take half the difference with the transpose. This doubles the rank bound at most, without increasing the maximum error. Since $(\log N)/h+Nh=2\sqrt{N\log N}$, (20) follows.

For even exterior elements let $U_g^c$ be $U^c$ in (12) with each vector entry divided by its corresponding $g(z_i)$. Then

$$
 \widehat{\mathcal S}^c=\exp(C)\,\mathcal B_c,\qquad
                  \mathcal B_c=\exp(E)\,U_g^c .                     \tag{21}
$$

Choose $c_0$ with $c_0v=\|v\|$. Both $\mathcal B_c$ and $\mathcal B_{c_0}^{-1}$ obey (22) for every fixed $A_0\ge1$.

$$
 \sum_{J\subset[N]}(A_0 N)^{|J|}
   \sup_{D_1}|[e_J]\mathcal B|\le \exp(O(L_N)).                     \tag{22}
$$

To check the order of supremum and sum, apply the coefficient triangle inequality to each shuffle and use the resulting submultiplicative weighted sum of coefficient suprema. By (8), (12) and separation, $U_g^c$ and the finite inverse of $U_g^{c_0}$ have polynomial cost. For $\exp(\pm H)$ the coefficients vanish above the rank in (20), since they are sub-Pfaffians. At degree $r$ each is bounded by $r!N^{O(r)}$, and there are at most $N^r$ subsets. This costs $\exp(O(\sqrt{N\log N}\log N))$. For $\exp(\pm D_e)$ the weighted sum is at most
$\exp(\binom N2(A_0 N)^2 N^{-10})$.
All bounds are uniform. One may use the explicit square choices above or simply apply the same numerical coefficient majorants to each decomposition. This proves (22).

## 7. The electric factor

Write $U_\mu(t)=\int\log|t-x|\,d\mu(x)$ for the potential of the uniform probability on the unit disk. Angular averaging gives

$$
 U_\mu(t)=
 \begin{cases} (|t|^2-1)/2,& |t|\le1,\\ \log|t|,& |t|\ge1.\end{cases}
$$

In particular $U_\mu(t)\le(|t|^2-1)/2$ everywhere. We claim that on a further restriction $D_2\subset D_1$

$$
 \left|\log\prod_i|g(z_i)|^2-\Lambda(w)\right|
       \le C_4\sqrt N\log N,\qquad
 \Lambda(w)=N\sum_a U_\mu(w_a)=\tfrac N2\sum_a|w_a|^2-MN,             \tag{23}
$$

and the discarded integrals on $D_1\setminus D_2$, for either integrand of (5), are at most $Z e^{-N\log N}$, uniformly in $c$.

Here are details of the absolute comparison, to avoid assuming any concentration theorem for the Pfaffian process. First

$$
                          Z\ge e^{-3N^2/2-O(N\log N)} .              \tag{24}
$$

In $\Delta^2\operatorname{Pf}C$ the lexicographically leading exponents are
$(2N-3,2N-4,2N-7,2N-8,\ldots,1,0)$, with coefficient of modulus one. In a matching term the exponent of $z_1$ is maximized by choosing its power in every incident factor, leaving all possibilities for its partner. The largest next exponent forces partner 2, and one continues on the rest. Monomial orthogonality gives the product of $m!/(2N)^m$ over these exponents as a lower bound. Replacing $m$ by the mesh $2j,\ 0\le j<N$, changes the log by $O(N\log N)$ since the sorted exponents differ by at most one. Stirling's bound and the Riemann sum of $2x(\log x-1)$, of bounded variation and integral $-3/2$ on $[0,1]$, give (24).

On $D$, replace each electron by the uniform probability on a circle of radius $\eta=N^{-6}$ centered there. Write $\rho$ for the sum of the $N$ circle measures, $\tau=\rho-N\mu$, and

$$
 \mathcal D(\tau,\xi)=-\iint\log|x-y|\,d\tau(x)d\xi(y),\quad
 \mathcal D(\tau)=\mathcal D(\tau,\tau).
$$

On the neutral measures used here this is a positive form. In fact it equals
$(2\pi)^{-1}\int \nabla U_\tau\cdot\nabla U_\xi\,d^2t$
by integration by parts. The circle potential is $\log\max(\eta,|t-z_i|)$, hence has locally square-integrable gradient. Neutrality gives decay at infinity. The identity follows also by integrating in the complementary regions and retaining the derivative jumps on the circles.

The distinct circle interactions are the original point interactions, and each self-interaction is $\log\eta$. Consequently

$$
 \begin{aligned}
 \log W^2
 &=2\iint\log|x-y|\,d\rho(x)d\rho(y)
       -2N\log\eta-2N\int |x|^2d\rho(x)+2N^2\eta^2\\
 &\le -3N^2/2-2\mathcal D(\tau)+O(N\log N).
 \end{aligned} \tag{25}
$$

Indeed $\int U_\mu\,d\mu=-1/4$, $\int |x|^2d\mu=1/2$, and $4U_\mu-2|x|^2\le-2$ with equality on the support of $\mu$. Thus the linear variation against $\tau$ is nonpositive.

Define $D_2$ by additionally requiring $\mathcal D(\tau)\le C_5 N\log N$. On $D$ the Pfaffian and every $S_N^c$ are bounded by $N^{O(N)}$, by (12), separation and the matching expansion. The bounded integration region has volume $(18N)^N$ in the product measure. Thus (24)–(25) prove the asserted discarded integral bound for a large fixed $C_5$.

For a hole $w_a$, take $\xi$ equal to its radius-$\eta$ circle measure minus the uniform probability on the radius-6 circle centered at zero. Its energy is $\log(6/\eta)$ by angular averaging. The outer potential is constant on the support of $\tau$. Separation and the Lipschitz bound for $U_\mu$ imply

$$
 \left|\sum_i\log|z_i-w_a|-N U_\mu(w_a)\right|
 \le \sqrt{\mathcal D(\tau)\log(6/\eta)}+O(N\eta).
$$

This is Cauchy–Schwarz for the energy form. Summing over the fixed number of holes proves (23).

## 8. Assembly

In particular the no-hole integral over $D_2$ is at least $Z/2$ for large $N$. Set $F_g=\prod_i|g(z_i)|$. Extract the top coefficient in (21), multiply by $W$, and use (23), (14) for the no-hole minors, and the triangle inequality. With norms here taken on $D_2$,

$$
 \|W S_N^c\|_2
 \le e^{\Lambda/2+O(\sqrt N\log N)}
       \sum_J \sup_{D_1}|[e_J]\mathcal B_c|
          \,\|W\operatorname{Pf} C_{J^c}\|_2
 \le e^{\Lambda/2+O(L_N)} Z^{1/2}.                                   \tag{26}
$$

The last sum uses (22) for a fixed $A_0\ge C_0$. Adding the discarded integral and using the $3/4$ mass bound for $D_1$ gives $Q_c\le e^{\Lambda+O(L_N)}Z$, since $-MN\le\Lambda\le0$.

In reverse, $\exp C=\widehat{\mathcal S}^{c_0}\mathcal B_{c_0}^{-1}$. After extracting the top coefficient multiply by $W F_g$. The factors required by (14) appear in each minor since

$$
 F_g|\widehat S_{N-|J|}^{c_0}(z_{J^c})|
       = |S_{N-|J|}^{c_0}(z_{J^c})|\prod_{i\in J}|g(z_i)|.
$$

Hence

$$
 e^{\Lambda/2-O(\sqrt N\log N)}(Z/2)^{1/2}
 \le \|W F_g\operatorname{Pf} C\|_2
 \le e^{O(L_N)}Q_{c_0}^{1/2}.                                       \tag{27}
$$

By (18) the lower bound transfers to every unit row at an additional logarithmic cost. This proves

$$
                   \sup_c|\log(Q_c/Z)-\Lambda|\le C L_N .            \tag{28}
$$

For the physical conversion, the homogeneity of the full holomorphic electron polynomial including the hole factors under simultaneous positive scaling is

$$
 N(N-1)+MN+\binom{2M}2/8-N/2-2M/16
      = N(N-1)-N/2+MN+M(M-1)/4 .
$$

The no-hole degree is $N(N-1)-N/2$. The electron Jacobians and common measure constants cancel in the ratio. The squared hole Gaussian cancels the first term of $\Lambda$ in (23), giving (3). Applying the spectral theorem proves (2). Taking the positive $N$-th root gives

$$
 \left\|(G_N/C_N^*)^{1/N}-I\right\|_{\rm op}
 \le \exp\!\left(C(\log N)^{3/2}/\sqrt N\right)-1 .
$$


## 9. An averaged curvature consequence

Move one **physical** quasihole $u$ on a simply connected disk for which (1) holds with the other holes fixed. Work in a single analytic branch. Let $H(u)$ be the Gram matrix with the hole Gaussians removed, and $f_c$ the log squared norm in this metric of a constant unit combination. Let $f_* = d^{-1}\log\det H$. Write

$$
                 \mathcal K_j=\tfrac14\Delta_u f_j
                 =\partial_u\partial_{\bar u} f_j,\qquad j=c,* .
$$

These are scalar curvature densities in the indicated convention. For a holomorphic vector $s$, $\partial\bar\partial\log\|s\|^2$ in scalar derivative notation is $\|(1-\Pi_s)s'\|^2/\|s\|^2$. The determinant uses the top exterior product of the frame, so $\mathcal K_*$ is the corresponding trace density divided by $d$. This fixes signs and factors without choosing a Berry one-form convention.

Take $\phi$ smooth, nonnegative, compactly supported in the unit disk with integral one, and $\phi_{a,s}(u)=s^{-2}\phi((u-a)/s)$ supported inside this chart. The two estimates hold on different length scales.

$$
 \begin{aligned}
 \left|\int\phi_{a,s}\mathcal K_j\,d^2u-\frac1{8\ell_B^2}\right|
       &\le C_\phi\,L_N/s^2 ,\\
 \left|\int\phi_{a,s}(\mathcal K_c-\mathcal K_*)\,d^2u\right|
       &\le C_\phi\,(\log N)/s^2 .
 \end{aligned}                                                        \tag{29}
$$

Indeed by (2) each $f_j$ equals a constant plus $|u|^2/(8\ell_B^2)$ with uniform error $O(L_N)$, while $|f_c-f_*|\le\log\kappa=O(\log N)$. Integrate by parts twice and use $\|\Delta\phi_{a,s}\|_1=s^{-2}\|\Delta\phi\|_1$. Thus on disks available within (1), the common leading density is recovered for $s/\ell_B\gg N^{1/4}(\log N)^{3/4}$, and the averaged difference tends to zero in magnetic units already for $s/\ell_B\gg\sqrt{\log N}$. This last assertion concerns constant combinations in the analytic frame. It does not identify the full non-Abelian connection, microscopic curvature or any braid holonomy.

## 10. Scope, related results and verification

The paired Pfaffian construction and the finite count of zero modes are classical. See the [spinor construction](https://arxiv.org/abs/cond-mat/9605145) and [fermionic zero modes](https://arxiv.org/abs/cond-mat/9609079). The [plasma approach, especially Secs. VII–IX and App. F](https://arxiv.org/abs/1008.5194) motivates the much sharper conjecture. The quantitative steps proposed here are the comparison (14) using coincident derivatives, the conditioned inversion yielding (18), and the two-sided use of (20) with the electric estimate to get (28). In particular we never replace the signed sum of Pfaffian terms by a positive gas for a lower bound.

The only specialized external inputs to the proof are the chiral block data specified in Section 2. The remaining tools are elementary polynomial interpolation, exterior algebra, Gaussian Hilbert space estimates, complex analysis, Stirling's estimate and the logarithmic potential calculation given above. The companion program checks finite algebraic identities and examples underlying the argument. It is neither formal verification of the proof nor numerical evidence for a limit. The constants in the asymptotic bounds have not been optimized. Removing the residual logarithmic channel bound and the sublinear free-energy error down to $o(1)$ in **log norm** with a common position-independent normalization is still required for PC-5229.
