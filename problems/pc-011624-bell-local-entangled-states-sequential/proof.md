# No uniform copy bound for sequential Bell tests on two qutrits

**PC-11624 (PC-011624) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement and scope

Use the basis indexed by $\mathbb Z/3$. Put

$$
P_+=\frac13\sum_{i,j}|ii\rangle\langle jj|,\qquad
S_\pm=\frac13\sum_i |i,i\pm1\rangle\langle i,i\pm1|,
\qquad H_e=\frac{2P_++(3+e)S_++(2-e)S_-}{7}.
$$

This is the [Horodecki family, Eqs. (4)–(5)](https://arxiv.org/pdf/quant-ph/9806058) with $\alpha=3+e$.

**Theorem 1.** Let $K\ge1$ be any integer.

1. Define
   $$
   p_K=\frac{552}{1892K+69+\sqrt{(1892K+69)^2-4\cdot623K\cdot276}},
   \qquad e_K=\frac{\sqrt{1+8p_K+12p_K^2}-1}{2}.
   $$
   For $0<e\le e_K$, in particular throughout **$0<e\le 7/(25K)$**, $H_e$ is PPT entangled. For every $1\le k\le K$, $H_e^{\otimes k}$ has a time-ordered local model for **arbitrary joint local instruments, at every finite depth on both sides**. This includes conditioning on any positive-probability pair of setting-independent filter successes. The model can have either side trusted, with a product ensemble of local hidden quantum states.
2. Write $a=1061/(25000K)$ and $C_K=(1-a)H_{7/(25K)}+aI_9/9$. Every trace-one Hermitian matrix in
   $$
   \|\rho-C_K\|_1\le\frac1{150K}
   $$
   is a full-rank PPT entangled state with the same locality conclusion. The norm is the sum of singular values, without a factor of $1/2$. This also works for products of up to $K$ different members of the ball.
3. On **any** number of copies, one party may measure all copies jointly if the other uses blocks of at most $K$ copies with only classical information passing between blocks. Arbitrary interleaving and local feedback are allowed for a fixed partition. Section 8 gives a more general condition allowing large blocks on both sides.

For example, $e=309/2182$ works for two copies. For fixed $e>0$ the simple rational bound rules out any unrestricted sequential Bell violation on up to $\lfloor 7/(25e)\rfloor$ copies when this is positive. A first violating copy number, if finite, must be larger.

**What remains open.** The theorem has quantifiers $\forall K\,\exists\rho_K$. The question requires $\exists\rho\,\forall K$ with unrestricted operations. The limiting state $H_0$ is separable. No claim of an activation threshold or a full solution is made. We give an exact threshold for a particular convex decomposition in Section 5.

The main idea is to simulate a small increase of off-diagonal entries of a separable state. An intermediate operator need only give a causal simulation on positive effects. It need not be a density matrix. A signed tensor expansion can then be regrouped with positive weights so each term contains at most one such operator. This avoids assuming that a one-copy hidden-variable model survives arbitrary joint measurements.

## 2. The required form of simulation

For a trace-one Hermitian operator $X$, define the unnormalized conditional operator on Bob by
$$
\mathcal B_X(E)=\operatorname{Tr}_A[(E\otimes I)X].
$$
For a prefix of Alice's transcript let $E$ be the adjoint of her composed outcome map applied to the identity on her current system, including any private memory. Initially $E=I$. Each choice of next instrument gives positive children $E_i$ summing to $E$. This follows from trace preservation after summing outcomes. It holds for multiple Kraus operators, disturbance and arbitrary feedback. Bob has the corresponding effects $F$. For fixed settings along a path, the joint prefix probability is $\operatorname{Tr}[F\mathcal B_X(E)]$.

We will give a fixed prior $\pi_\lambda$, Bob states $\omega_\lambda$, and likelihoods $L_\lambda$ attached to Alice's histories with
$$
 \mathcal B_X(E)=\sum_\lambda \pi_\lambda L_\lambda(E)\omega_\lambda,\qquad
 L_\lambda(I)=1,\quad L_\lambda(E_i)\ge0,\quad
 \sum_i L_\lambda(E_i)=L_\lambda(E). \tag{1}
$$
The notation suppresses the history. The parent is fixed **before** the next setting. Alice uses ratios of child to parent likelihood, with arbitrary responses on null histories. Bob uses the Born rule on $\omega_\lambda$. This gives the time-ordered model of [Gallego et al., Definition 2](https://arxiv.org/pdf/1308.0477). In particular it reproduces full transcripts. Conditioning on a pre-input transcript reweights the prior by the product of the local prefix likelihoods and preserves the local causal responses. Coarse pre-input events are mixtures of the corresponding branches. Even a finite pre-input exchange of classical messages can be treated branch by branch by fixing the entire message transcript. We use no communication during the Bell test.

A separable state has (1) by sampling a product decomposition. Another useful fact is that **one** operator with (1) can be tensored with any separable state, even for joint instruments. Condition on a product term $\alpha\otimes\omega$ of the latter. Replace each joint Alice effect by
$$
 E'=\operatorname{Tr}_{A'}[(I\otimes\alpha^{1/2})E(I\otimes\alpha^{1/2})].
$$
This positive unital linear map preserves every split. Use (1) on $E'$ and $\omega_\lambda\otimes\omega$ on Bob. The partial trace identity proves (1) for the product. Positive mixtures preserve (1). These arguments require no positivity of $X$ beyond the simulation itself.

## 3. A certified five-label simulation on a circle

We use the doubled-angle pentagon idea described in [Physics Commons #3287](https://github.com/OpenRSI-Foundation/physics-commons/issues/3287) and [its review #3507](https://github.com/OpenRSI-Foundation/physics-commons/issues/3507). The following piecewise affine certificate and its verification are supplied here in full. No numerical optimization result is assumed.

Let $\beta=223/200$, $g=\beta-1=23/200$, $\theta_j=2\pi j/5$, $n_j=(\cos\theta_j,\sin\theta_j)$, $z_j=(\cos 2\theta_j,\sin 2\theta_j)$ for $0\le j<5$. Let $R_\theta$ be counterclockwise rotation. Define

$$
 h(x,y)=\max_{i,\,\epsilon=\pm1}(a_i+b_i x+\epsilon f_i y),\qquad
 h_j(u)=h(R_{-\theta_j}u),\qquad
 K(u)=\{w\in\mathbb R^2:z_j\cdot w\le h_j(u)\ \forall j\}.
$$

The five rows $(a_i,b_i,f_i)$ in order are
$$
 \frac1{10000}\begin{pmatrix}
 379&1869&2527\\333&1957&2985\\-125&2341&4987\\
 -441&2584&5966\\-913&2976&7227
 \end{pmatrix}.
$$
For $|u|\le1$ the two needed inequalities are
$$
 h_j(u)\le1+\beta n_j\cdot u-10^{-4},\qquad
 h_{j+2}(u)+h_{j-2}(u)-2d_0 h_j(u)\ge10^{-4},
 \quad d_0=\cos(2\pi/5). \tag{2}
$$

**Finite certificate for the whole disk.** Rotate to $j=0$. An affine form $(A,B,C)$ has minimum $A-\sqrt{B^2+C^2}$. For the first gap use $(1-a_i,\beta-b_i,-f_i)$. For the second it suffices by reflection to dominate each positive-sign row. Let $M(i,t)$ denote $t/10^5$ of row $i$ plus the complementary weight of row $i+1$, using row 5 again at the end. The two mixtures $P,Q$ for each target row are

| $i$ | $P$ | $Q$ |
|---|---|---|
| 1 | $M(2,10813)$ | $M(2,95473)$ |
| 2 | $M(3,100000)$ | $M(2,100000)$ |
| 3 | $M(4,100000)$ | $M(1,71512)$ |
| 4 | $M(4,57045)$ | $M(1,87603)$ |
| 5 | $M(5,100000)$ | $M(1,100000)$ |

Put $c=(1+\sqrt5)/4$, $s=\sqrt{1-c^2}$, $d_0=c-1/2$. For $P=(a,b,f)$ and $Q=(A,B,F)$ use the negative sign of $P$ at $R_{-4\pi/5}u$ and positive sign of $Q$ at $R_{4\pi/5}u$. Their sum minus $2d_0$ times the target has coefficients
$$
 \left(a+A,\ -c(b+B)+s(f+F),\ s(b-B)+c(f-F)\right)-2d_0(a_i,b_i,f_i).
$$
Each mixture lower-bounds the corresponding maximum. In millionths, downward-rounded lower bounds on the two minima by row are $(212,153),(152,121),(232,124),(215,130),(228,124)$. The function `pentagon` in `verify_all.py` encloses each square root by rounding the interval endpoints outwards on a grid of spacing $10^{-15}$ using integer square roots. This proves (2) without sampling.

**Splitting.** In cyclic order the normals are indexed $0,3,1,4,2$. Intersect successive bounding lines. Along line $j$ the directed distance between consecutive intersections is
$$
 \frac{h_{j+2}+h_{j-2}-2d_0 h_j}{\sin(2\pi/5)}>0
$$
in the direction $R_{\pi/2}z_j$, by solving the two neighboring line equations. These intersections form a closed polygon. Projecting the four edges after edge $j$ onto $z_j$ gives signs $-,-,+,+$, returning to $h_j$. Thus every vertex satisfies every half-plane constraint. In every direction between adjacent normals the support is attained at their intersection, by writing that direction as a nonnegative linear combination of the normals. This proves that $K(u)$ is the polygon just constructed, with the same normal directions for all $u$.

For $u=\sum_i p_i u_i$ with probability weights, convexity of each $h_j$ gives $h_j(u)\le\sum_i p_i h_j(u_i)$. The same holds for the support in every direction by the preceding nonnegative combinations. Separation of compact convex sets therefore gives
$$
 K(u)\subseteq\sum_i p_i K(u_i). \tag{3}
$$
Consequently **every** current $w\in K(u)$ admits a split $w=\sum_i p_iw_i$, $w_i\in K(u_i)$. For an explicit rule, take the polygon whose supports at the five normals are the averaged supports. Its vertices are the corresponding averages of the child vertices by linearity of line intersection. Express $w$ as a convex combination of these vertices in a fan triangulation, and use the same coefficients in every child.

**Likelihood.** For a positive two-by-two matrix $M$ with trace $t>0$ put
$$
 u=\frac2t(\operatorname{Re}M_{01},-\operatorname{Im}M_{01}),\qquad
 L_j=t(1+\beta n_j\cdot u-z_j\cdot w).
$$
Positivity gives $|u|\le1$. Start with any diagonal $M$ of trace one and $w=0\in K(0)$. A split of $M$ induces the average of the child $u_i$ with weights $t_i/t$. Use (3) for the $w_i$. The likelihoods are nonnegative by (2), start at one and add exactly. Give zero matrices zero likelihood.

For $\zeta=\exp(2\pi i/5)$, the functions $1,\zeta^{\pm j},\zeta^{\pm2j}$ are orthogonal for uniform $j$. In particular
$$
 \mathbb E_j L_j=t,\qquad
 \mathbb E_j L_j\zeta^j=\beta M_{10},\qquad
 \mathbb E_j L_j\zeta^{-j}=\beta M_{01}. \tag{4}
$$
The second harmonic corrects the likelihood while leaving the desired first moments unchanged.

For finite-outcome Bell inequalities the finite splitting argument suffices. For standard Borel instrument records one may also take the trace measure of the matrix-valued child effect measure divided by the parent trace. The normalized matrix density is positive of trace one almost everywhere, by finite-dimensional Radon–Nikodym differentiation. Equations (3)–(4) hold with averages given by integrals. Use the first feasible triangle in a fixed triangulation of the averaged polygon. Its barycentric coefficients and the child vertices are measurable, and the same rule gives likelihood densities. For history-dependent kernels one can take jointly measurable densities by ratios on successive finite generating partitions and their almost-everywhere martingale limits, setting arbitrary values on exceptional null sets. Iteration for finite depth gives the same conclusions.


## 4. Increasing the coherence of a twirled product

Let $\mathcal T$ average conjugation by $U\otimes\overline U$, where $U$ is diagonal with independent uniform fourth roots of unity. In $|ij\rangle\langle kl|$ the powers are those of $\theta_i-\theta_j-\theta_k+\theta_l$ in angle notation. Each exponent is at most two in absolute value. Only the diagonal entries and $|ii\rangle\langle kk|$ survive. We call the latter entries with $i\ne k$ coherences.

Start from $T=\mathcal T(|x\rangle\langle x|\otimes|y\rangle\langle y|)$ with unit vectors, and choose a cut of the coordinates into two classes $0,1$. Write $x=x^{(0)}+x^{(1)}$ and $y=y^{(0)}+y^{(1)}$ for the corresponding orthogonal parts. Set $A=[Ux^{(0)},Ux^{(1)}]$, $b_i=\overline U y^{(i)}$ for $i=0,1$. Use the preceding likelihood on
$$
 M=A^\dagger E A.
$$
At the root this is diagonal of trace one, even when a column vanishes. Give Bob the unit vector $b_0+\zeta^{-j}b_1$ for uniform $j$. Before averaging $U$, (4) gives the conditional operator
$$
 t(b_0b_0^\dagger+b_1b_1^\dagger)
   +\beta M_{10}b_0 b_1^\dagger+\beta M_{01}b_1 b_0^\dagger.
$$
The twirl retains every diagonal unchanged. For $|ii\rangle\langle kk|$ the coefficient in $T$ is $x_i y_i\overline{x_k y_k}$ in coordinate notation. It is multiplied by $\beta$ when $i,k$ are in opposite classes and by one otherwise. This proves (1) for the modified operator $R$. The same construction in the opposite direction exchanges the two parties.

There are two ordinary separable endpoints with **the same Bob labels and states**. For $T$ give Alice the pure state with vector $Ux^{(0)}+\zeta^j Ux^{(1)}$. For $S$ multiply its coordinates further by a uniform random permutation of the $d$ distinct $d$th roots of unity. On distinct indices the average relative phase is $-1/(d-1)$, since the sum over all ordered unequal pairs is $-d$. Thus $S$ has the same diagonal and coherences multiplied by $-1/(d-1)$. Alice may average this extra randomness into her local density matrix. The construction works with a smaller active support, using only its coordinates.

Average the cut uniformly among classes of size $\lfloor d/2\rfloor$ and their complements. Each pair is separated with probability
$$
 \pi_d=\frac{2\lfloor d/2\rfloor\lceil d/2\rceil}{d(d-1)}.
$$
Therefore for **any** separable twirl-invariant $T$ in dimension $d\times d$, $d\ge2$, setting $D$ equal to its computational diagonal and $O=T-D$, we have
$$
 S=D-\frac{1}{d-1}O,\qquad T=D+O,\qquad R=D+(1+g \pi_d)O. \tag{5}
$$
Indeed, take a finite pure-product decomposition and apply the twirl, which fixes $T$. Include the term, cut, phases and pentagon label in the prior. In particular $g \pi_3=23/300$ and $g \pi_2=23/200$. The prior on Bob's side can be kept independent of the choice among $T,S,R$. We use this fact even when $R$ has a negative eigenvalue. **No experiment uses $R$ as a state.**

## 5. Exact budget for a positive tensor expansion

Here is a general lemma about (1). At each site $i$ let $T_i,S_i$ be separable states and let
$$
 R_i=\frac{T_i-s_i S_i}{1-s_i},\qquad
 X_i=\frac{T_i-r_i S_i}{1-r_i},\qquad
 0<s_i<1,\quad 0\le r_i<1.
$$
Suppose $R_i$ has (1). If
$$
 \sum_i r_i/s_i\le1, \tag{6}
$$
then $\bigotimes_i X_i$ is a convex combination of tensor products (called words below) of $T_i,S_i,R_i$ using at most one $R_i$. Consequently it has (1) for arbitrary joint measurements. If the separable decompositions of $T_i,S_i$ and the model for $R_i$ share the same Bob ensemble at each site, the tensor simulation uses its product. In particular the word choice can be private randomness of Alice.

**Proof.** Temporarily remove the positive denominator $\prod_i(1-r_i)$. Label the word using $S$ exactly on $J$ and $T$ elsewhere by $W_J$. Its coefficient is $(-1)^{|J|}r_J$, where $r_J=\prod_{i\in J}r_i$. For each even $J$ and $i\notin J$ allocate
$$
 c_{J,i}=\frac{r_J r_i}{(|J|+1)s_i}
$$
of the coefficient of $W_J$ to the pair
$$
 c_{J,i}(W_J-s_iW_{J\cup\{i\}}).
$$
This is a nonnegative multiple of a word using $R_i$ in position $i$. An odd set receives exactly its negative coefficient since each deletion supplies an equal share. At every even set the unused coefficient $r_J-\sum_{i\notin J}c_{J,i}$ is nonnegative by (6). Restoring the denominator gives total weight one by trace. Section 2 applies to every word.

When $T_i\ne S_i$ for each $i$, (6) is **necessary within this word construction**. The $W_J$ form a basis of the product of the two-dimensional spans. Set a linear functional to 1 on $W_\varnothing$, $1/s_i$ on $W_{\{i\}}$, and zero on larger sets. It is nonnegative on all permitted words by expanding their possible $R$ factor. Its value on the desired product is $(1-\sum_i r_i/s_i)/\prod_i(1-r_i)$. Outside (6) this argument excludes only these words, and gives no Bell inequality.

For clarity, suppose the diagonal is fixed, the coherence at $T$ is $F$, at $S$ it is $F-h$ and at $R$ it is $F+G$, with $h,G>0$. For target $F+\delta$ we have $r=\delta/(h+\delta)$, $s=G/(h+G)$. On $K$ equal copies the condition becomes
$$
 0\le\delta\le\frac{hG}{Kh+(K-1)G}. \tag{7}
$$
The same algebra works for a scalar multiplier on a whole off-diagonal matrix. In (5) one can take $F=1$, $h=d/(d-1)$, $G=g \pi_d$. This gives a dimension-independent sufficient relative increase of at least $g/[(2+g)K]$ since $h\ge1$ and $G\ge g/2$. The resulting operator must separately be checked to be a state.

## 6. A first interval and the PPT entanglement proof

Use the unnormalized matrix $V(A,B,C,D)$ with entries
$$
 \langle ii|V|ii\rangle=A,\quad
 \langle i,i+1|V|i,i+1\rangle=B,\quad
 \langle i,i-1|V|i,i-1\rangle=C,\quad
 \langle ii|V|jj\rangle=D\quad(i\ne j)
$$
and every other entry zero. Normalize by $3(A+B+C)$. Then
$$
 H_e=V(2,3+e,2-e,2)/21.
$$
Fix $0<e<1$ and $b=2-e$. For a separable anchor take the matrix with the same diagonal but $D=b$. Indeed, $V(1,1,1,1)$ is the twirl of the product of two unnormalized all-ones vectors. Multiply this operator by $b$ and add the nonnegative residual diagonal. Using Section 4 on the all-ones term and leaving the residual unchanged gives the three values
$$
 D_S=-b/2,\qquad D_T=b,\qquad D_R=(1+23/300)b.
$$
The target has $D=b+e$. Hence $s=23/473$ and $r=e/(e+3b/2)$. Condition $Kr\le s$ is exactly
$$
 (946K+23)e\le138.
$$
This already proves locality with arbitrary instrument depth on a smaller interval, with two-copy endpoint $138/1915$. Section 9 uses the last separable point on this line to prove the full interval of Theorem 1. Sections 7 and 8 use that strengthened bound.

**PPT and entanglement.** On the span of $|ii\rangle$ the unnormalized matrix is twice the all-ones matrix. The other six eigenvalues are positive. The partial transpose has three diagonal entries 2 and three two-by-two blocks with diagonals $3+e,2-e$ and off-diagonal 2. Their determinant is $(1-e)(2+e)>0$ in the stated interval. A witness is
$$
 W=V(1,0,1,-1).
$$
For a product vector $x\otimes y$, write $r_i=|x_i|^2$. Its expectation is
$$
 \sum_i(2r_i+r_{i+1})|y_i|^2-\left|\sum_i x_i y_i\right|^2.
$$
For positive $r_i$, weighted Cauchy–Schwarz suffices if $\sum_i r_i/N_i\le1$ with $N_i=2r_i+r_{i+1}$. Rotate the indices so $r=(u+m,v+m,m)$ with $m$ the minimum. Direct expansion gives
$$
 \prod_i N_i-\sum_i r_i N_{i-1}N_{i+1}
 =uv^2+m(u^2-uv+v^2)\ge0.
$$
Continuity covers zero entries. Thus $W$ is nonnegative on every separable state, while $\operatorname{Tr}(WH_e)=-e/7$. At $e=0$ the separable anchor itself is $H_0$.

PPT is preserved by tensoring and by product Kraus maps, since partial transpose complex-conjugates the Kraus matrices on the transposed side. Sums and conditioning on positive-probability branches preserve it too. A two-qubit maximally entangled projector has partial transpose equal up to local unitaries to half a swap, so fidelity with a PPT state is at most $1/2$. This excludes distillation, as in [Horodecki, Horodecki and Horodecki](https://arxiv.org/pdf/quant-ph/9801069).


## 7. A full-dimensional ball

We give the short separable-ball argument needed here, related to [Gurvits and Barnum](https://arxiv.org/pdf/quant-ph/0204159). Denote the Hilbert–Schmidt norm by $\|\cdot\|_2$. A Hermitian $Z$ nonnegative on all product vectors satisfies $\|Z\|_2\le\operatorname{Tr}Z$. To see this, compress on Alice by a random unit vector $v$ with second projector moment
$$
 \mathbb E[(vv^\dagger)^{\otimes2}]=(I+\mathrm{Swap})/12.
$$
In dimension three take a uniform basis vector with probability $1/4$, otherwise a vector of independent uniform fourth-root phases divided by $\sqrt3$. Averaging phases gives the two possible pairings with the all-equal case counted once. The basis contribution supplies its missing second count. The compression $Z_v$ is positive, so $\operatorname{Tr}(Z_v^2)\le(\operatorname{Tr}Z_v)^2$. Using the two pairings gives
$$
 \|Z\|_2^2+\|\operatorname{Tr}_A Z\|_2^2
 \le(\operatorname{Tr}Z)^2+\|\operatorname{Tr}_B Z\|_2^2.
$$
Add the swapped inequality and use $\operatorname{Tr}Z\ge0$. It follows by Cauchy–Schwarz and separation from the closed cone of separable positives that $I_9+Y$ belongs to that cone for Hermitian $\|Y\|_2\le1$. The cone is closed because the convex hull of unit product projectors is compact and has trace one.

For $X=\rho-C_K$ with trace zero, $\|X\|_2\le\|X\|_1/\sqrt{2}$ by splitting positive and negative eigenvalues, which have equal total magnitude. Thus
$$
 \rho=(1-a)H_{7/(25K)}+a\sigma,\qquad
 \sigma=I_9/9+X/a,\qquad
 \|9X/a\|_2\le\frac{9\cdot25000}{150\cdot1061\sqrt2}<1.
$$
Consequently $\sigma$ is separable. Both it and its partial transpose are strictly positive by the strict norm bound and invariance of the Hilbert–Schmidt norm under partial transpose. For a product of up to $K$ ball members, expand the mixtures. Each term has up to $K$ copies of this same Horodecki state and separable factors. Apply Sections 2 and 9. A common product prior across group sizes can be used by drawing the local mixture flag and corresponding label independently per copy.

The eigenvalues of $W$ lie in $[-1,2]$, as is immediate from the $3\times3$ block $2I-J$ with $J$ all ones, and $\operatorname{Tr}W=6$. Subtract $I/2$ when pairing with $X$. We get
$$
 \operatorname{Tr}(W\rho)
 \le-\frac{1-a}{25K}+\frac{2a}{3}+\frac{3}{300K}
 \le-\frac{17}{1875000K}.
$$
This proves strict entanglement throughout the ball. In particular the use of a low-rank example in Section 6 imposes no rank or marginal constraint on the obstruction to a uniform copy bound.

## 8. Any number of copies with restricted quantum processing

Here blocks refer only to the two laboratories' own processing of the given copies. Within a block all quantum operations are allowed. Across blocks of the same party only classical information may pass, with no initial quantum resource coupling those blocks. Local classical randomness is harmless. For a fixed partition each complete local path has a product of block effects, even if the choice of the next block or setting depends on earlier local outcomes. Idling a block leaves its effect unchanged.

If Alice has blocks of size at most $K$, apply (1) independently to them. Their conditional Bob operators tensor on each path. Bob can therefore use his actual joint quantum procedure on the hidden product of states. He needs no knowledge of Alice's settings or results. This proves part 3 of Theorem 1, and the sides can be exchanged. In particular, a **single fixed** $H_{e_K}$ works here for arbitrarily many copies.

A stronger version applies to fixed partitions on both sides. Draw a bipartite multigraph with one vertex per block and an edge per shared copy between its two blocks. Suppose every nonempty subgraph has a vertex of degree at most $K$, counting multiplicity. Repeatedly remove such a vertex, orienting its remaining edges outwards. The order is acyclic and each vertex has at most $K$ outgoing edges. This ordering argument is inspired by [Physics Commons #3291](https://github.com/OpenRSI-Foundation/physics-commons/issues/3291).

Independently sample the single-copy label on each edge for a model trusted at the head. At a vertex, insert the incoming hidden states as ancillas in the block procedure, reducing its prefix effects to the outgoing systems as in Section 2. Apply the model for its at most $K$ outgoing copies with the given outgoing labels. No outgoing edges means ordinary Born responses. The product prior established above permits exactly these independent edge labels, with word choices made privately at the tail. All responses are causal because an incoming hidden state is specified initially. To verify the joint probability fix the transcript and contract in removal order. At the first vertex (1) replaces its incident copies by a sum of scalar likelihoods times product hidden states at the later vertices. Repeating the identity at the next vertex with those states inserted gives exactly the stated product of likelihoods averaged over labels. Feedback only selects the effects on that fixed path. Hence a violation within this class requires a subgraph of minimum degree at least $K+1$. Two unrestricted blocks with $K+1$ parallel copies already escape the condition.

## 9. Sharper criterion on a two-qutrit family

The improvement uses pair-supported product vectors alongside the all-ones term. We include the separability calculation to locate precisely where the locality result applies. The symmetries are related to [Seelbach Benkner et al.](https://arxiv.org/pdf/2202.11033), and the witnessing maps and product vectors come from the generalized Choi family in [Ha and Kye, Eqs. (6)–(7) and following discussion](https://arxiv.org/pdf/1108.0130). The separability ingredients are background to the sequential bound.

Consider normalized $V(A,B,C,D)$ with real nonnegative parameters, using the normalization of Section 6. The PPT range is exactly $D\le\min(A,\sqrt{BC})$ by the $3\times3$ block and the partial-transpose blocks. Within it the separable interval is $0\le D\le F$ with
$$
 F=\max_{0\le q\le \min(A,B,C)}
 \left[q+\min\left(\frac{A-q}{2},\sqrt{(B-q)(C-q)}\right)\right]. \tag{8}
$$

For the lower bound fix $q$ and denote the inner minimum by $p$. The term $qV(1,1,1,1)$ is separable. If $p>0$ choose $t>0$ with $pt\le B-q$ and $p/t\le C-q$, possible by the square-root bound. Add
$$
 pV(2,t,1/t,1).
$$
Indeed, take the product with factors $(\sqrt t,1,0)$ and $(1,\sqrt t,0)$, twirl, sum over three simultaneous cyclic shifts, and divide by $t$. Its four parameters then agree with the displayed term before multiplication by $p$. Add the remaining nonnegative diagonal. Mixing with the fully diagonal operator realizes every smaller nonnegative $D$.

To see optimality, the cases $A\le\min(B,C)$ and $A\ge2\sqrt{BC}$ already saturate the PPT range by $q=A$ and $q=0$ respectively. In the remaining case, $q+(A-q)/2$ increases while $q+\sqrt{(B-q)(C-q)}$ is nonincreasing by the arithmetic-geometric mean inequality on differentiating in the interior. The unique crossing $0<q<\min(B,C)$ maximizes the minimum. At this point
$$
 A=q+2p,\quad B=q+pt,\quad C=q+p/t,\quad F=q+p,\quad t=(B-q)/p.
$$
Write $a_t=(1-t)^2$, $L=t^2-t+1$. The witness $W_t=V(a_t,1,t^2,-L)$ is block positive. In fact for a product vector as in Section 6 the expectation is
$$
 \sum_i M_i|y_i|^2-L\left|\sum_i x_i y_i\right|^2,\qquad
 M_i=(a_t+L)r_i+r_{i-1}+t^2 r_{i+1}.
$$
For $r=(u+m,v+m,m)$ as before, expansion gives
$$
 \prod_i M_i-L\sum_i r_i M_{i-1}M_{i+1}
 =a_t\left[(u-tv)^2(v+t^2u)+mL^2(u^2-uv+v^2)\right]\ge0.
$$
Weighted Cauchy–Schwarz and continuity finish the proof. Pairing $W_t$ with the **unnormalized** target gives $3(a_t A+B+t^2C-2LD)=6L(F-D)$, proving (8).

**Sequential bound.** For the crossing case define
$$
 h=3q/2+2p,\qquad G=23q/300+23p/200.
$$
Then every PPT state with
$$
 F<D\le F+\frac{hG}{Kh+(K-1)G} \tag{9}
$$
is entangled and has (1) on up to $K$ copies, in either direction. The twirled all-ones term uses $d=3$ in (5). The three shifted pair terms each use $d=2$ on their support. Thus the lower endpoint has $D=-q/2-p$ and the upper simulation endpoint has $D=F+G$. Equation (7) proves (9). If $t\ne1$, then $BC-F^2=pq(t-1)^2/t>0$ and $A>F$, so there is a genuine PPT entangled interval for every $K$.

### Evaluation on the Horodecki line

For $0<e<1$ take $A=2,B=3+e,C=2-e,D=2$. We are in the crossing case. Substituting $q=2-2p$ into $(B-q)(C-q)=p^2$ yields
$$
 e+e^2=2p+3p^2,\quad p=\frac{\sqrt{1+3e+3e^2}-1}{3},\quad
 F=2-p,\quad h=3-p,\quad G=\frac{23(4-p)}{600}.
$$
Thus $\delta=p$, $r=p/3$, $s=23(4-p)/(1892-623p)$. The exact word criterion is
$$
 f_K(p)=(1892K+69)p-623Kp^2-276\le0. \tag{10}
$$
This polynomial increases on $[0,1]$ and changes sign between 0 and $1/4$. Its smaller root is exactly $p_K$ in Section 1, by rationalizing the quadratic formula. The relation between $p$ and $e$ is increasing, and $2/4+3/16<2$ gives $e_K<1$. This proves the algebraic interval.

For $K=1$, $p_1=92/623$ and $2p_1+3p_1^2>7/25+(7/25)^2$. For $K\ge2$ put $c_*=69/473$. Then $f_K(c_*/K)=(69-623c_*)c_*/K<0$. Moreover
$$
 (2c_*-7/25)K+3c_*^2-(7/25)^2>0
$$
by positive slope and the value at 2. This gives $7/(25K)<e_K$ in both cases. At $e=309/2182$ one gets $p=159/2182$ and $f_2(p)<0$. The exact verifier uses both this example and the independent, simpler construction of Section 6.

## 10. Why a fixed bound on the number of exceptional factors cannot finish the proof

There is an obstruction more general than the dual in Section 5. Fix a two-qutrit entangled state $\rho$ and a block-positive witness $Z$ with $\operatorname{Tr}(Z\rho)=-\eta<0$. Suppose $\rho^{\otimes k}$ is expressed as a positive mixture of trace-one product words with all but at most $m$ sites separable and each exceptional single-site operator block positive of trace one. Every operator with (1) is block positive by testing rank-one local effects. The norm argument in Section 7 bounds the Hilbert–Schmidt norm of each such two-qutrit operator by one. The expectation of the sum of the $k$ one-site witnesses is at least $-m\|Z\|_2$ on the mixture and is $-k\eta$ on the target. Hence $m\ge k\eta/\|Z\|_2$. This also holds if the ordinary sites together are one globally separable state independent of the exceptional factors, by taking marginals. For $H_e$ with $Z=W$ this gives $m\ge ke/(7\sqrt{12})$. The inverse-linear scale in the single-exception approach is intrinsic. This obstruction concerns decompositions, and does not show Bell nonlocality.

## 11. Verification and source notes

Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -IB verify_all.py`. The verifier uses integer, rational, outward interval and sparse polynomial operations. It proves the finite inequalities behind (2), checks the frequency identities, a common-parent example, twirls, cuts, the tensor formula and its dual on finite instances, and checks the determinant and witness identities symbolically. It reconstructs the endpoints from the phase ensembles, checks both rational two-copy examples entry by entry and tests a joint maximally entangled projection in each lab. It checks the separable-ball moment and constants and requires deliberate mutations to fail. The mathematical arguments above establish arbitrary depth, dimension where stated, and arbitrary $K$. The script checks arithmetic and finite instances. The analytic proof has not been machine-formalized.

The original question is the closing paragraph of [Hirsch et al. (2013)](https://arxiv.org/pdf/1307.4404). [Cavalcanti et al., Result 2](https://arxiv.org/pdf/1207.5485) treat teleportation-useful states. [Hirsch et al. (2016), discussion](https://arxiv.org/pdf/1606.02215) distinguish filtering from fully causal sequences. [Tendick et al.](https://arxiv.org/pdf/1904.07899) give a three-party example of hidden nonlocality. The two December 2026 preprints [Barizien et al., Section VI](https://arxiv.org/pdf/2612.24527) and [Zhang, Wang and Chen, closing discussion](https://arxiv.org/pdf/2612.26335) leave undistillable states as the issue. None of these reductions is used to infer locality here.

Related public submissions include [#2324](https://github.com/OpenRSI-Foundation/physics-commons/issues/2324) on prefix effects, [#3287](https://github.com/OpenRSI-Foundation/physics-commons/issues/3287) on a pentagon construction for a single qubit pair, [#3291](https://github.com/OpenRSI-Foundation/physics-commons/issues/3291) on sparse networks, and [#3293](https://github.com/OpenRSI-Foundation/physics-commons/issues/3293) on filtered PPT examples in local dimension four with bounded post-input depth on one designated side. The result here combines local dimension three, unrestricted depth on both sides, and inverse-linear quantitative bounds. Comparisons refer to the claims in the linked public issues. Searches of [Physics Commons](https://github.com/OpenRSI-Foundation/physics-commons) on 2026-12-29 found no matching solution to PC-11624 under either card identifier. This is a dated search finding and does not certify priority.

