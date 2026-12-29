# Flux redistribution between the weak-field Kitaev model and three exchange models for α-RuCl₃

**PC-15976 (PC-015976) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Question and result

Could a chiral phase survive from weak field in the ferromagnetic Kitaev model to an intermediate in-plane field with zigzag-producing exchanges? We give a necessary condition on such a mechanism. We compare **spectral subspaces of the spin Hamiltonians**, allowing the entire matter space in every plaquette-flux sector. The weak endpoint includes the physical Zeeman term. No assumption of perturbative convergence, spin order, or a spectral gap enters the comparison.

Write $N$ for the number of spins and $F=N/2$ for the number of hexagons. The main results on the tori specified below are as follows.

* **Cost of flux in the reference model.** At zero field every negative hexagon costs at least $|K|/640$ above the best unconstrained matter vacuum, additively for arbitrary configurations. There is an explicit, vanishing finite-size allowance to compare with the physical vacuum. This bound concerns sectors. The matter spectrum can be gapless.
* **Response to the a-axis field.** In the pure spin model the ground-state mean fraction of negative plaquettes is bounded above and below by positive constants times $(h_0/|K_0|)^2$ uniformly at small fields. The field therefore creates flux fluctuations even at this endpoint. We prove the scaling by a matching of two-spin rotations and a sector energy inequality in §5.3.
* **The two endpoints.** At weak field $0<h_0/|K_0|\le 2\cdot10^{-6}$ the low-energy space has exponentially little weight above $F/6000$ negative hexagons. For three exchange sets, their entire convex hull, $0\le h\le 2$ meV along $a$, and a class of interlayer exchanges, the low-energy space has exponentially little weight within $F/4000$ flips of **any** prescribed pattern, in **any** independent on-site spin frames. These deliberately conservative intervals are sufficient conditions.
* **Implication for continuation.** Even allowing arbitrary on-site rotations, the two low-energy projectors have exponentially small overlap in operator norm. A normalized map between them built from a sublinear total number of spin insertions per term fails in the same sense, with a quantitative linear threshold. A continuous unitary continuation must accumulate a nonzero amount of flux mixing even after removing its on-site rotations.

The last statement permits extensive dressing of the plaquette operators along a gapped path. None of these statements is a topological obstruction. In particular a flux-changing generator summed over the lattice for a fixed time can have contributions of extensive order in its exponential. Section 8 specifies the remaining physics question.

### Hamiltonians and scope

Use $S_i^\alpha=\sigma_i^\alpha/2$, $a=(1,1,-2)/\sqrt6$ in the cubic spin coordinates and count each unordered bond once. The fitted endpoint $H$ has intralayer part

$$
\sum_{\langle ij\rangle_\gamma} S_i^t T_\gamma S_j
+J_3\sum_{\langle ij\rangle_3} S_i^t S_j
-h\sum_i a^t S_i,\qquad
T_z=\begin{pmatrix}J&\Gamma&\Gamma'\\ \Gamma&J&\Gamma'\\
\Gamma'&\Gamma'&J+K\end{pmatrix}.
$$

Use cyclic permutations for $x,y$. The third neighbors are opposite vertices of hexagons. The field variable $h$ is the Zeeman **energy** multiplying spin, including the in-plane magnetic moment factor. The input vertices are decimal rationals in meV.

| label | $K$ | $\Gamma$ | $\Gamma'$ | $J$ | $J_3$ | source and location |
|---|---:|---:|---:|---:|---:|---|
| Star | −7.567 | 4.276 | 2.362 | −4.75 | 3.4 | [parameter study](https://arxiv.org/html/2502.08698v1), Eq. (12) |
| Fit25 | −25 | 7.5 | −0.5 | −2.5 | 0 | [joint thermodynamic fit](https://arxiv.org/abs/2106.04557), parameter determination and [publication](https://www.nature.com/articles/s41467-021-24257-8) |
| Fit5 | −5 | 2.5 | 0 | −0.5 | 0.5 | [in-plane field calculation](https://arxiv.org/pdf/1707.08144), p. 2 following Eq. (1) |

Allow a common convex combination of the rows. One may add arbitrary real bilinear interlayer terms $S_i^t U_{ij} S_j$ counted once, subject to

$$
D_\perp=\max_i\sum_{j\text{ in other layers}}\|U_{ij}\|_{\rm op}\le 2\ {\rm meV}.
$$

This includes finite stacks with arbitrary shifts. The bound is a mathematical allowance, without a claim about the actual interlayer tensors. The fitted-end estimates work for any chosen common field direction. The explicit lower bound in §5.3 uses the a-axis components. The crystallographic direction of interest here is $a$. At the weak endpoint $H_w$ set all exchanges except $K_0=-\kappa<0$ to zero, including the interlayer terms, and set the field to $h_0$.

Use one or more identical rectangular periodic honeycombs. In one layer the vertices $A_{j,k}, B_{j,k}$ have coordinates $(3j,k),(3j+2,k)$ in units with the second coordinate scaled by $\sqrt3$. Take $j=k\bmod 2$, with periods $2L,2M$ for $j,k$ respectively. Each $B_{j,k}$ connects to $A_{j,k}$ by $z$ and to $A_{j+1,k\pm1}$ by $x,y$ in that order. There are $4LM$ spins per layer. Take $L\ge10,\ M\ge20$ for the flux-cost and fitted results. For all quantitative weak-field comparisons take $L,M\ge1000$ to simplify the parity allowance. Bounds are uniform as the sizes and layer count grow.

At each vertex of a face $p$ use the Pauli matrix for the unique incident edge missing from that face. Their product is $W_p$. These involutions commute, since neighboring faces encounter different axes at two sites. A local Pauli of color $\gamma$ flips precisely the two faces sharing the incident $\gamma$ edge. All of this survives conjugation by any product $R$ of single-site unitaries. For $\eta_p=\pm1$ define

$$
B_{\eta,R}=\sum_p \frac{1-\eta_p R W_p R^\dagger}{2},
\qquad b=\langle B_{\eta,R}\rangle/F.
$$

Use $B$ for all-plus with $R=I$. A sign pattern need not be jointly attainable. In bounds involving $H$, we can equivalently rotate $H$ back and keep the measuring axes fixed.

## 2. An extensive sector penalty in the pure model

### 2.1 Spin normalization and physical projection

Here are details of the [exact Majorana representation](https://arxiv.org/abs/cond-mat/0506438), including the issue of parity. Use four Majoranas $b_i^x,b_i^y,b_i^z,c_i$ per site, with squares one, $\sigma_i^\gamma=i b_i^\gamma c_i$ and physical constraint $D_i=b_i^x b_i^y b_i^z c_i=1$. Orient every edge from $A$ to $B$ and assign $u_{ij}=i b_i^\gamma b_j^\gamma$. These commuting link operators have eigenvalues $\pm1$. Then $\sigma_i^\gamma\sigma_j^\gamma=-i u_{ij}c_i c_j$ and the face eigenvalue is the product of its six $A$-to-$B$ signs. For instance multiplying the six spin bond products cyclically gives the missing-axis product, and the three reverse orientations cancel the sign from $(-i)^6$.

In one layer let $U$ be the biadjacency matrix with entries $u_{ij}$ on the edges, zero otherwise. Set

$$
T=\begin{pmatrix}0&U\\-U^t&0\end{pmatrix},
\quad S(T)=\operatorname{Tr}\sqrt{U^tU},
\quad E_*(\kappa)=-\frac{\kappa}{4}\max_T S(T).
$$

Sum $E_*$ over layers when needed. Orthogonal singular-vector changes give independent summands $i\kappa s_\ell c'_{A,\ell}c'_{B,\ell}/4$ for the singular values $s_\ell$. Thus the relaxed minimum is $-\kappa S(T)/4$. The physical space can only raise it. Projecting by $\prod_i(1+D_i)/2$ sums the orbit under vertex sign changes. For fixed links the only stabilizers in a connected layer are the identity and $\prod_i D_i$, since a subset with no edges to its complement is empty or full. The latter operator is a fixed sign times matter parity, by grouping the $b$'s by bonds. One parity therefore survives with positive norm, since the other orbit terms have orthogonal link labels. Changing the occupation of the least singular mode suffices if needed, costing at most $\kappa s_{\min}/2$. The argument acts separately on each layer.

### 2.2 Quantitative reflection

We prove, with $m(T)$ the number of negative faces,

$$
\boxed{\quad \frac14\left(\max_{T'} S(T')-S(T)\right)\ge \frac{m(T)}{640}.\quad} \tag{1}
$$

The maximum is over all link signs, including both winding signs. We establish a strict gain per defective face crossing a reflection cut and then optimize a penalized functional. The argument develops the [flux-phase reflection method](https://arxiv.org/abs/cond-mat/9410025) with an explicit determinant estimate.

Reflect across the midpoint line $x=3j+1$ of a row of $z$ bonds. Periodicity gives a second cut at $x=3(j+L)+1$. The halves match by reflection, all crossing bonds are disjoint, and the two halves each consist of $2L$ rows of $M$ sites. A face straddling a seam has two consecutive crossing edges joined on either side by two-edge paths. Every face straddles some such seam. These facts also follow by tracing

$$
A_{j,k}, B_{j,k}, A_{j+1,k+1}, B_{j,k+2}, A_{j,k+2}, B_{j-1,k+1}.
$$

By vertex sign changes set all crossing **skew** entries from left to right to $+1$. This changes neither $S$ nor the face products. Label the right half in reflected order. Write $T_l,T_r$ for the two skew restrictions, and $E$ for the inclusion of the boundary rows of a half (at both seams). The off-diagonal blocks are $EE^t,-EE^t$. For $t>0$ put

$$
G_i=E^t(tI+T_i)^{-1}E,\quad X=G_l,\quad Y=G_r^t,\quad
D(T,t)=\det(tI+T).
$$

The Schur complement gives $D=D_lD_r\det(I+Y^t X)$, with $D_i=\det(tI+T_i)$. All skew-shift determinants are positive. Double the left half by using $-T_l$ on the right and keeping the seams. Call the result $T_{ll}$. Define $T_{rr}$ symmetrically. With the reflection exchanging sublattices, these are valid signings. Every straddling face now has product $+1$, since the two interior path products are identical and the crossing signs in a single seam agree in the $A$-to-$B$ convention. Uncut faces are copied. Thus if $q$ defective faces straddle either seam,

$$
[m(T_{ll})+m(T_{rr})]/2=m(T)-q.
$$

For $\mathcal D(t)=\frac12\log D(T_{ll},t)+\frac12\log D(T_{rr},t)-\log D(T,t)$ the half determinants cancel. With $Q_X=\binom{I}{X}(I+X^tX)^{-1/2}$ and likewise for $Y$,

$$
\begin{aligned}
\mathcal D(t)&=-\log|\det(Q_Y^t Q_X)|\\
&\ge \tfrac12\|(I+YY^t)^{-1/2}(X-Y)(I+X^tX)^{-1/2}\|_F^2\\
&\ge \frac{\|X-Y\|_F^2}{2(1+t^{-2})^2}. \tag{2}
\end{aligned}
$$

Here the subscript $F$ on a matrix norm means Frobenius norm. Indeed an orthonormal complement to $Q_Y$ is $\binom{-Y^t}{I}(I+YY^t)^{-1/2}$. Apply $-\log(1-z)\ge z$ to the squared singular values of the projection of $Q_X$ on that complement. For the last step, each compressed inverse has norm at most $1/t$ by skew symmetry.

### 2.3 Reading a defective face from a boundary inverse

This step prevents the reflection gain from tending to zero as the strip grows. Start at either boundary of either half, eliminate inward rows by Schur complements and denote by $G^{(i)}$ the boundary inverse of the remaining strip starting at row $i$, with the initial row numbered zero. In particular $G^{(0)}$ is the corresponding diagonal seam block of $G_l$ or $G_r$. Row skew blocks vanish internally and the consecutive couplings are $C_i,-C_i^t$. Hence

$$
G^{(i)}=(tI+C_iG^{(i+1)}C_i^t)^{-1}.
$$

The final row has inverse $I/t$, so these matrices are symmetric positive and at most $I/t$. The first and third couplings have two signed entries per row and column, of norm at most two. The second is a signed permutation. Thus $G^{(2)}\ge tI/(t^2+4)$, and

$$
(I+\alpha A)^{-1}\ \preceq\ tG^{(0)}\ \preceq\ (I+\beta A)^{-1},
\quad
A=C_0 C_0^t,\quad
\alpha=\frac1{t^2+t^2/(t^2+4)},\quad \beta=\frac1{t^2+1}.
$$

The matrix $A$ has diagonal two and a signed cycle of nearest off-diagonals, each sign the product on the corresponding two-edge path. Equivalently its quadratic form is the sum of $(v_i+s_{ij}v_j)^2$ over cycle edges with these signs. For a central adjacent pair $i,j$ with sign $s$, let $v_\pm=(e_i\pm s e_j)/\sqrt2$. The sign-weighted off-diagonal of $tG^{(0)}$ is half the difference of its $v_+$ and $v_-$ forms.

Keep an 18-site path centered on this edge, with nine sites per side. Its signs can be gauged to plus. For the **lower** bound on the inverse form of $v_-$ at $\alpha$, restrict the inverse variational principle $\max_w(2v^tw-w^tHw)=v^tH^{-1}v$ to vectors supported on the path. This keeps both end diagonals at two in $A$. For the **upper** bound on the $v_+$ inverse form at $\beta$, drop both outgoing edge squares, decreasing $A$ and leaving end diagonals one. Denote these bounds by $l(t)$ and $u(t)$. Folding the path at its center in the odd and even subspaces respectively gives the following exact recipe.

| form | $a$ | last diagonal | central diagonal |
|---|---|---|---|
| $l(t)$ | $\alpha$ | $1+2a$ | $1+a$ |
| $u(t)$ | $\beta$ | $1+a$ | $1+3a$ |

Start with $r$ equal to the last diagonal. Repeat $r\gets 1+2a-a^2/r$ seven times and return $1/(\text{central diagonal}-a^2/r)$. Both functions are increasing in $t$ by inverse order since their path forms are positive semidefinite before adding the identity and their multipliers decrease.

On a defective straddling face the two signs are opposite. The two corresponding symmetric entries of $X-Y$ each have magnitude at least $[l(t)-u(t)]_+/t$ by the preceding bounds. Distinct faces use distinct pairs, including at opposite seams. Equation (2) gives

$$
\mathcal D(t)\ge q\,\frac{t^2}{(1+t^2)^2}[l(t)-u(t)]_+^2.
$$

Since $D(T,t)=\prod_\ell(t^2+s_\ell^2)$, integrating the log difference and dividing by $\pi$ gives the corresponding difference of $S$. This follows by integrating the scalar log ratio, or differentiating its integral with respect to a positive singular value and taking the limit at zero.

For reproducibility, on each interval $[x,y]=[i/100,(i+1)/100]$, $50\le i<600$, take the minimum of $w(t)=t^2/(1+t^2)^2$ at its two endpoints (its only interior extremum can be a maximum), times $[l(x)-u(y)]_+^2$. Multiply by $10^{12}$ and round down on each interval. The integer sum is **1,968,846,928,893**. Discard the rest of the nonnegative integral. With $\pi<22/7$ this gives

$$
\frac{(S(T_{ll})+S(T_{rr}))/2-S(T)}{4}
\ \ge\ q\frac{7\cdot1968846928893}{88\cdot100\cdot10^{12}}>q/640
$$

when $q>0$. Finally maximize $S(T)/4 + m(T)/640$ over the finite set of signings. If it has a defect, choose a seam through that defect. The average doubled functional strictly increases, a contradiction. This proves (1) simultaneously for all defect patterns.

### 2.4 Two uses of the zero-flux maximum

First, in the spin Hilbert space (1) gives the operator inequality

$$
H_K\ \ge\ E_*(\kappa)I+\kappa B/640. \tag{3}
$$

Zero face product frustration means that link signs can be gauged to constant positive signs on the universal cover, with the two possible sign twists on each torus period. Indeed the path product defining the gauge is path-independent on contractible loops, by decomposing into faces. The singular values are $|1+2e^{ip}\cos q|$ on characters $e^{i(pj+qk)}$ with twist-shifted mesh steps $\pi/L,\pi/M$ and redundancy $(p,q)\sim(p+\pi,q+\pi)$. Choosing a point near $(0,2\pi/3)$ gives $s_{\min}\le \pi/(2L)+\pi/M$. By §2.1, the physical energy allowance per layer above $E_*$ is at most $\kappa(\pi/(4L)+\pi/(2M))$. A physical state so obtained has $B=0$ and zero one-spin expectation since each Pauli flips flux. It is also a trial state at nonzero field.

Second, we need an upper bound for the contribution of arbitrary **inhomogeneous** surviving Kitaev bonds. For coefficients in $[-s,s]$ the spin operator norm of $\sum_e a_e S_i^\gamma S_j^\gamma$ is bounded by the maximum at cube vertices by convexity. At each vertex the extra signs are absorbed in the Majorana signs for the relaxed norm. Consequently the norm per site is at most $s\max_T S(T)/(4N)$, with numerator summed over layers. We now show

$$
\max_T S(T)/(4N) < 0.197. \tag{4}
$$

At a zero-flux maximum the mean of the $k$-th powers of the squared singular values, $0\le k\le19$, is exactly $\sum_{j=0}^k\binom{k}{j}^2\binom{2j}{j}$. Indeed expand the $k$ forward and $k$ backward steps with displacement choices $(0,0),(1,1),(1,-1)$. The displacement differences have components bounded by $k,2k$, too small to wind. Equal forward and backward nonzero-step counts $j$ and equal net second displacement give the formula. No winding signs enter.

Interpolate $\sqrt x$ in value and derivative at $x=(a/1000)^2$ with

$$
a\in\{2991,2917,2772,2558,2281,1948,1567,1148,700,235\}.
$$

The degree-at-most-19 Hermite polynomial majorizes $\sqrt x$ for positive $x$ by the sign of the twentieth derivative in the interpolation remainder (the node product is squared), and at zero by continuity. Its moment average divided by eight is below $0.196929857$, by rational arithmetic in the verifier. The factor eight includes the two sites per singular value. This proves (4).

## 3. A bound on flux-changing energy in arbitrary local frames

Work in the measuring frames, so the Hamiltonian has independently rotated tensors. Put $p_f=\langle (1-\eta_f W_f)/2\rangle$ for face $f$. Any Hermitian $V$ anticommuting with $W_f$ has only off-diagonal blocks in that splitting. Thus

$$
|\langle V\rangle|\le 2\|V\|\sqrt{p_f(1-p_f)}\le 2\|V\|\sqrt{p_f}. \tag{5}
$$

This follows for pure states by Cauchy–Schwarz and for mixed states by purification. A piece assigned to $f$ below always anticommutes with $W_f$. We keep the operator norms of groups of Pauli terms to control the cost of rotating the axes.

**Nearest neighbors.** Write $A_e$ for the rotated exchange matrix and $D_i,D_j$ for the rank-one coordinate projectors onto the incident color at its ends (unrelated to the Majorana constraint). Let $P_i=I-D_i$ and likewise for $j$. Separate the $D_i A_e D_j$ term. Write $a_e$ for its scalar coefficient, $x^2$ for the mean of $a_e^2$ over all $3N/2$ bonds, $f_0=\|T_z\|_F$, and let $s$ bound $\|T_z\|_{\rm op}$. The separated part per spin has norm at most

$$
\min\left\{d,\frac{\sqrt3}{8}x\right\},\qquad d=0.197s. \tag{6}
$$

The first bound is (4). For the second, the three Pauli bond products meeting at a site anticommute pairwise and square to one. Sum their weighted star norms, counting each bond twice, and apply Cauchy–Schwarz over sites.

Split the remainder into the matrices

$$
P_i A_e(D_j+P_j/2),\qquad (D_i+P_i/2) A_e P_j.
$$

Assign the first to the unique face through $i$ that misses $j$, and the other to its counterpart at $j$. Only the first endpoint of each assignment lies on its assigned face and the spin there is transverse to the missing edge. Denote the matrix nuclear norm for that assignment by $m_{ei}$. The associated spin operator has norm at most $m_{ei}/4$, by singular-value decomposition. We have

$$
m_{ei}^2\le \tfrac32\big(\|P_i A_e D_j\|_F^2+\tfrac12\|P_i A_e P_j\|_F^2\big).
$$

Indeed factor through $(D_j+P_j/2)^{1/2}$ and use the nuclear norm dual with a contraction of rank at most two, projecting its range with $P_i$. Its weighted Frobenius norm squared is at most the sum $1+1/2$ of the two largest eigenvalues of $D_j+P_j/2$. This proves the inequality by the matrix Cauchy–Schwarz inequality. Adding the two estimates on a bond gives at most $\tfrac32(f_0^2-a_e^2)$. Each face gets six assignments. Summing (5) via Cauchy–Schwarz yields the per-spin remainder bound

$$
\frac1{2N}\sqrt{\frac{9N}{4}(f_0^2-x^2)\cdot 6Fb}
=\frac{3\sqrt3}{4}\sqrt{(f_0^2-x^2)b}. \tag{7}
$$

**Third neighbors.** Opposite vertices share just one face. Give half of their term to each endpoint. At that endpoint there are two other faces that miss the partner. A spin component flips either one or both of these, by the face incidence rule. Assign it to the one it flips, or split it equally if it flips both. At each of the two faces the row weights on the rotated $J_3$ matrix are a permutation of $(1,1/2,0)$ before the endpoint half. Its nuclear norm after that half is $3|J_3|/4$, since the rotation between the frames is orthogonal. Each face gets twelve assignments, two per vertex. Including the spin factor $1/4$ and (5) gives at most $9|J_3|\sqrt b/4$ per spin.

**Field.** Split each component equally between the two faces it flips. Each face at a site receives the transverse two-component field vector times $1/4$ in Pauli units. Its unsplit transverse vector has squared norm summing to $2h^2$ over the three faces at that site. The same calculation as in (7), with $2Nh^2$ in place of the sum of squared nuclear norms, gives $h\sqrt{3b/2}$ per spin.

**Interlayer.** Assign half to each endpoint and split each row there equally between the two faces it flips. Each assigned matrix has norm as a spin operator at most $2\|U_{ij}\|_{\rm op}/16$, from the two transverse components, the two halves and the spin normalization. Summing at six sites per face gives $3D_\perp\sqrt b/4$ per spin, using $2F=N$.

Combining, every state satisfies

$$
\frac{|\langle H\rangle|}{N}\le
\min\{d,\sqrt3 x/8\}
+\frac{3\sqrt3}{4}\sqrt{(f_0^2-x^2)b}
+\left(\tfrac94|J_3|+\sqrt{3/2}\,h+\tfrac34D_\perp\right)\sqrt b .
\tag{8}
$$

No spatial uniformity or independence of the measured fluxes was required. The signs $\eta$ drop out of all constants.

## 4. A common entangled zigzag trial state

On $z$ dimers choose $n=(5,5,-1)/\sqrt{51}$. Set $\xi_{A_{j,k}}=(-1)^j$, $\xi_{B_{j,k}}=-(-1)^j$. These signs agree along $x,y$ and oppose along $z$ and third neighbors. On a dimer with $A$ sign positive take

$$
\cos\theta\,|+_n,-_n\rangle+\sin\theta\,|-_n,+_n\rangle,\qquad
t=\sin 2\theta=1/2,\quad 0<\theta<\pi/4.
$$

Use the same spinor basis at both ends. Interchange the ends when the $A$ sign is negative. Take a product over dimers. The Pauli means are $\xi_i\sqrt{1-t^2}\,n$. The within-dimer Pauli correlation tensor is $tI-(1+t)nn^t$, obtained by evaluation in the $n$ basis. Across dimers the means factorize. The uniform field contributes zero. In a stack, average independently over the two global sign choices per layer. This mixed trial state has zero interlayer contribution, so at least one choice is as good as the average.

Writing $z=n^tT_z n,\ y=n^tT_y n,\ x_n=n^tT_x n$, the trial energy per site is $-u$, where

$$
u=\frac{z-t(3J+K-z)-(1-t^2)(x_n+y-3J_3)}8. \tag{9}
$$

In particular $z=J+(K+50\Gamma-20\Gamma')/51$ and $x_n=y=J+(25K-10\Gamma+40\Gamma')/51$. The trial state is only a variational comparator. Using it does not establish zigzag order in the true state.

For $b\le \rho=1/2000$, replace $b$ in (8) by $\rho$. For each vertex the maximum over $x$ is at $x_c=8d/\sqrt3$. In fact $0<x_c<f_0$ and

$$
(3/64)(f_0^2-x_c^2)\ge(27/16)\rho x_c^2,
$$

so the increasing branch has nonnegative left derivative there by concavity, and the other branch decreases. With $h,D_\perp\le 2$ the following entries round $u$ and the margin down, the upper bound $C$ of (8) up. Values are in meV, with energies per spin.

| vertex | $s$ | $u$ lower | $d$ | $C$ upper | $u-C$ lower |
|---|---:|---:|---:|---:|---:|
| Star | 13.195 | 3.409694 | 2.599415 | 3.165605 | 0.244090 |
| Fit25 | 27.516 | 6.001838 | 5.420652 | 5.973181 | 0.028657 |
| Fit5 | 5.5 | 1.539522 | 1.083500 | 1.320908 | 0.218614 |

The spectral bounds on $T_z$ use the isolated eigenvalue $J-\Gamma$ and the pair $J+(K+\Gamma\pm\sqrt{(K-\Gamma)^2+8(\Gamma')^2})/2$. For convex combinations, apply the bound to each Hamiltonian separately **on the same state**, keeping the field and interlayer tensors the same, then use linearity of (9). Thus

$$
\boxed{\quad b\le1/2000\quad\Longrightarrow\quad
|\langle H\rangle|/N\le u-0.025,\qquad \min\operatorname{spec} H/N\le -u.\quad} \tag{10}
$$

The verifier also checks (10) with $1/1250$ for Star alone or $1/625$ for Fit5 alone. These imply mean bounds for energy-density approximations, independent of fidelity. For example in the window up to $0.01$ meV/spin above the true ground energy, choose $\eta$ to match the signs of the rotated expectation values. Then $F^{-1}\sum_p|\langle R W_p R^\dagger\rangle|<0.999$ for every $R$. The numerical deficit is small. Its extensivity and the tail estimate below are the useful features.

## 5. Spectral subspace estimates

Let $Q_s$ project onto all energies of $H$ up to its minimum plus $0.01N$ meV. Let $Q_w$ project onto all energies of $H_w$ up to its minimum plus $10^{-8}\kappa N$. We use inclusive projections. Bounds do not depend on ranks or degeneracies. These extensive windows include the ground spaces. They are not claims of a many-body excitation gap.

### 5.1 Fitted endpoint

Write $P_r=\mathbf1_{\{B_{\eta,R}\le r\}}$ for any center and frames. A term on one or two spins changes the count by at most four, even between layers. Thus $H$ has bandwidth four in this count. Set $m=\lfloor F/2000\rfloor$. On $\operatorname{ran}P_m$, the compression of $H/N$ has spectrum in $[-c,c]$ for $c=u-0.025$ by (10). On $\operatorname{ran}Q_s$, $H/N\le -u+0.01$.

For $0\le r\le m$ let $k=\lfloor(m-r)/4\rfloor$. For the Chebyshev polynomial $T_k$ with $T_k(\cos v)=\cos(kv)$ the bandwidth gives

$$
P_r T_k(H/(Nc))=P_r T_k\big((P_m H P_m)|_{\operatorname{ran}P_m}/(Nc)\big)P_m .
$$

Indeed every product starting from the left projection stays in $P_m$ for all $k$ steps. The right side has norm at most one. The polynomial on the low space has magnitude at least $\cosh(k/16)$, since $(u-0.01)/(u-0.025)>\cosh(1/16)$ by $u\le6.1$ and the series bound $\cosh v\le 1/(1-v^2/2)$ for $0\le v<1$. Inverting just there gives

$$
\|P_r Q_s\|\le \operatorname{sech}(k/16)\le 2e^{-k/16}. \tag{11}
$$

For $r_s=\lfloor F/4000\rfloor$, $k\ge\lfloor F/16000\rfloor$. For $r=0$ one can take $k=\lfloor F/8000\rfloor$. In particular even an adaptively chosen list of $D$ patterns **in one fixed frame** has total probability at most $4D\exp[-\lfloor F/8000\rfloor/8]$ in any normalized state in $Q_s$, by orthogonality. This excludes subexponential lists without constraining the matter state inside each sector. A separate application of (10) gives an energy penalty for a Hamming ball, which does not follow from small overlap alone.

### 5.2 Actual weak field

Use the unrotated all-plus count $B$. Set $\epsilon=h_0/\kappa\le 2\cdot10^{-6}$. Equations (3) and (5) with the field splitting imply

$$
\frac{\langle H_w\rangle-E_*}{N\kappa}\ge g(b)=b/1280-\epsilon\sqrt{3b/2}.
\tag{12}
$$

The trial of §2.4 gives $(H_w-E_*)/(N\kappa)\le a_0=1/80000000$ on the weak low space. Indeed $10^{-8}$ plus the parity cost per spin in these units is below $a_0$ for $L,M\ge1000$. As $g((0.006)^2)>a_0$ with positive derivative there, $\sqrt b<0.006$ throughout this space.

For an operator-norm tail take $R_j=\mathbf1_{\{B\ge j\}}$ and $\beta=j/F\ge1/8000$. Write $A=(H_w-E_*)/(N\kappa)$. On the range of $R_j$ its compression is at least $g(\beta)$ by monotonicity. Only the field crosses the boundary of $R_j$ and has bandwidth two. The cross block is contained in the slab $j-2\le B\le j+1$. By the absolute field bound in §3 on all states in the slab, its norm in $A$ is at most

$$
v(\beta)=\epsilon\sqrt{(3/2)(\beta+2/F)} .
$$

For $F\ge 2\cdot10^6$, $g(\beta)-a_0>2v(\beta)$. It suffices to check $\beta=1/8000$, since after division by $\sqrt\beta$ the left side increases and the right side decreases. At this endpoint the difference $g-a_0$ exceeds $5.77701\cdot10^{-8}$ and $v<2.74955\cdot10^{-8}$.

For clarity the compression estimate is valid on the entire low subspace. Regard $X=R_jQ_w$ as a map between the two ranges. With $A_j$ the upper-count compression and $A_w$ the low-energy restriction, it solves

$$
A_j X-X A_w=-R_j A(I-R_j)Q_w.
$$

The right side has norm at most $v(\beta)\|R_{j-2}Q_w\|$ by bandwidth. The solution for right side $Y$ is $\int_0^\infty e^{-tA_j}Y e^{tA_w}\,dt$, as differentiation verifies. Therefore

$$
\|R_j Q_w\|\le \tfrac12\|R_{j-2}Q_w\|.
$$

Set $r_w=\lfloor F/6000\rfloor$. Iteration from $r_w+1$ for $\lfloor F/48000\rfloor$ steps gives

$$
\|\mathbf1_{\{B>r_w\}}Q_w\|\le 2^{-\lfloor F/48000\rfloor}. \tag{13}
$$

Only thresholds at least $F/8000$ are used. The reference is the spin model with the actual one-body field throughout this argument.

### 5.3 Two-sided quadratic law for the a-axis field

There is a complementary result for the ground space itself. For $L,M\ge1000$ and $0<\epsilon=h_0/\kappa\le1$, every ground state of the pure model in the $a$ field obeys

$$
\frac{\epsilon^2}{29400}\le \frac{\langle B\rangle}{F}
\le 43740000\,\epsilon^2,\qquad
\limsup_{L,M\to\infty}\frac{\langle B\rangle}{F}\le 2457600\,\epsilon^2 .
\tag{13a}
$$

The upper constants are loose and only useful at small fields. The point is to bound the **power** from both sides uniformly, without assuming analyticity or a gapped Majorana spectrum.

Let $E_0$ be the physical zero-field minimum. The number of defects in each layer is even, since multiplying all face products uses every edge twice. The parity allowance in §2.4 per layer divided by $\kappa$ is at most $3\pi/4000$. For a layer with any defects, absorb that allowance into at least two costs from (3). For a layer with zero defects use its physical minimum. This proves

$$
H_K\ge E_0 I+(\kappa/2700) B
$$

since $1/640-3\pi/8000>1/2700$. In particular all zero-field ground states are flux free. Their field expectation is zero. Comparing the field ground energy to $E_0$ and using §3 gives $b/5400\le\epsilon\sqrt{3b/2}$, proving the finite upper bound. Equation (12) gives the limiting improvement because $(E_0-E_*)/(N\kappa)$ vanishes.

For the other inequality choose a zero-field ground vector and write $c_\delta$ for its mean Pauli bond correlation on color $\delta$. We have

$$
\sum_\delta c_\delta=-8E_0/(N\kappa)\ge4/3,\qquad
\sum_\delta c_\delta^2\le1.
$$

For the first inequality the zero-flux mean singular value is at least $3/\sqrt5$ by interpolation between moments one and four using the second and fourth moments $3,15$ from §2.4. The parity allowance reduces this lower bound by at most $8(3\pi/4000)/(4\cdot1000^2)$. The second inequality follows by averaging the three anticommuting bond correlations at each site and using convexity of the squared norm.

For each color $\gamma$ choose a different $\alpha$ with largest $|a_\alpha|$. The three available weights are $2/\sqrt6,2/\sqrt6,1/\sqrt6$ for $\gamma=x,y,z$. Their reciprocals sum to $2\sqrt6$. Thus at least one choice has $|a_\alpha|c_\gamma\ge 2/(3\sqrt6)$. Fix it and denote the remaining color by $\beta$. For each $A$ site $i$ let $j$ be its $\gamma$ neighbor. Rotate the ground vector by the product on this matching of

$$
\exp(\pm i\theta P_i/2),\qquad P_i=\sigma_i^\beta\sigma_j^\gamma,\qquad
\theta=\epsilon/5 .
$$

The sign, common to all dimers, is chosen to gain field energy. To evaluate the rotation, a Pauli word anticommuting with a given $P_i$ acquires a cosine term and a sine term proportional to $P_i$ times the word. The two-face flip of $P_i$ equals that of $\sigma_i^\alpha$, by cancellation along the $\gamma$ edge. For distinct $A$ sites these pairs are distinct since two adjacent hexagons share only one edge. A Kitaev bond term is flux preserving and meets at most two dimers. All terms containing one or two distinct sine factors in its rotation therefore have zero expectation. The number of anticommuting dimers for colors $\gamma,\beta,\alpha$ is respectively $1,1,2$. On the matching itself only the $A$ component anticommutes. Off the matching the $B$ component always anticommutes and the $A$ component anticommutes for color $\alpha$.

For a one-spin field term, only $\sigma_i^\alpha$ on the $A$ end can give a nonzero sine contribution. At the $B$ end the $\alpha$ bond does not run back to $i$. Multiplication by $P_i$ at the $A$ end gives the $\gamma$ bond product up to a phase. Hence the trial Zeeman energy per site is $-h_0|a_\alpha|c_\gamma\sin\theta/4$. The exchange cost per site is

$$
\frac{\kappa}{8}\big[(1-\cos\theta)(c_\gamma+c_\beta)
+(1-\cos^2\theta)c_\alpha\big]\le \frac{\kappa\sqrt6}{16}\theta^2,
$$

using the norm bound on $c$ and the coefficient vector $(1,1,1+\cos\theta)$ after taking out $1-\cos\theta$. Since $\sin\theta\ge0.99\theta$, the energy improvement per spin is at least

$$
\kappa\epsilon^2\left(\frac{0.99}{30\sqrt6}-\frac{\sqrt6}{400}\right)>
\kappa\epsilon^2/140 .
$$

The actual ground state's exchange energy is at least $E_0$. Its Zeeman gain per site must therefore be at least $\kappa\epsilon^2/140$, and by §3 it is at most $\kappa\epsilon\sqrt{3b/2}$. This proves (13a). In particular, the weak field itself produces extensive bare flux fluctuations at fixed nonzero field. Equation (14) below distinguishes the endpoints quantitatively even with this effect included.

## 6. What a continuation must do

Let $R$ be **any** product of site rotations. For an arbitrary operator $V$ sending counts $B\le r_w$ into $B\le r_s$, split the identity before $V$ at $r_w$, then use (11) in the rotated frames and (13). This gives

$$
\boxed{\quad
\|Q_s R V Q_w\|
\le \|V\|\left(2e^{-\lfloor F/16000\rfloor/16}
+2^{-\lfloor F/48000\rfloor}\right).\quad} \tag{14}
$$

In particular this holds for $V=I$ and for **any sum** of words with at most $\lfloor F/48000\rfloor$ factors acting on at most two spins each, interspersed with arbitrary $B$-preserving operators. Indeed $r_w+4\lfloor F/48000\rfloor\le r_s$. The norm on the right is the norm of the whole map. This conclusion concerns bounded maps, with no claim about subsequently normalizing an exponentially small vector. For a trial vector supported exactly within the ball one can instead use (10) and (11) directly after normalization. In particular resolvents of the zero-field pure model off its spectrum preserve $B$, while generic resolvents of the field-perturbed model need not.

There is also a necessary condition on a continuous dressing. Suppose $\psi(s)$, $0\le s\le1$, is a piecewise continuously differentiable pure-state transport from the weak to the fitted low space with generator $G(s)$ in the convention $i\dot\psi=G\psi$. Strip off any piecewise continuously differentiable product of site unitaries $R(s)$ with $R(0)=I$. The resulting state $\phi=R^\dagger\psi$ has generator $G'=R^\dagger G R-iR^\dagger\dot R$. Then

$$
\int_0^1\left(\frac1F\sum_p
\left\|\frac{[G'(s),W_p]}{2}\right\|^2\right)^{1/2}ds>0.016 . \tag{15}
$$

Indeed set $D_p=(1-W_p)/2$. The root mean square of the lengths $\|D_p\phi\|$ is $\sqrt b$. The derivative of each length in absolute value is at most $\|[G',D_p]\|$, since transport by the Hermitian generator preserves lengths and the inhomogeneity in the equation for $D_p\phi$ is that commutator applied to $\phi$. The integrated estimate follows also at zeros by the triangle inequality in the interaction picture. Apply the root mean square triangle inequality and use $\sqrt b<0.006$ initially and $\sqrt b>\sqrt{1/2000}$ finally. In particular the product rotation can remove the on-site part of a chosen generator. This is a necessary bound in a fixed local observable algebra and has no universal topological interpretation.

## 7. Reproducibility and comparison with earlier results

The exact arithmetic in [verify_all.py](verify_all.py) checks the numerical parts of the inequalities. It evaluates the lower sum, two independent counts of moments, the Hermite coefficients and interpolation conditions, bond spectra bounds, trial contractions, the maximization condition, endpoint allowances, and filter rates. The integer floor checks use a period of 48000, under which the three required floor differences repeat. Geometry and small-matrix checks are additional consistency tests. The general determinant, spin, locality and spectral arguments above require mathematical review. The script is not a formal proof assistant. A rejected stronger numerical assertion means this certificate fails for it, without implying that the stronger physical assertion is false.

The [underlying flux theorem](https://arxiv.org/abs/cond-mat/9410025) supplies historical context for the reflection step. Zero-flux optimality alone gives no uniform extensive price for violations. Related work on [stability of a square-lattice flux phase](https://link.springer.com/article/10.1007/s10955-026-03617-y) also studies an extensive defect cost. Here the specific argument is the two-seam determinant gain on the honeycomb lattice, made quantitative through the signed-cycle boundary inverse. The spin reduction used above is standard. An example of earlier [low-energy projection onto matter and flux-pair excitations](https://www.nature.com/articles/s41467-022-28014-3) treats a different field direction. Equation (14) addresses whole wavefunctions and spectral subspaces. It does not invalidate an effective theory for excitation dispersions about an already dressed vacuum.

The proposed contribution is the quantitative honeycomb inequality (1), the two-sided weak-field law (13a), and their use together with the all-frames, all-patterns comparison (10)–(15) for the specified exchange sets and the actual weak-field spin Hamiltonian. The target and prior results were checked against the [public problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015976/) and literature linked here. Novelty is a proposal for expert review, without a claim of exhaustive priority.

## 8. Exact open boundary

The [review](https://arxiv.org/abs/2501.05608) and the [problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-015976/) motivate the weak-field chiral endpoint. We need no assumption that this endpoint has a bulk gap. The comparison covers a small explicit positive-field interval there, and an energy interval of fields at the fitted end that can include candidate intermediate fields. Its validity even at zero fitted field illustrates why it cannot identify an intermediate phase. The [Fit25 study](https://www.nature.com/articles/s41467-021-24257-8) reported a single in-plane transition in its analysis. The [renormalized mean-field study](https://arxiv.org/abs/2503.10226) found a competing two-cone state with a reversed in-plane Chern-sign pattern. A sign or density of microscopic plaquette measurements does not determine the Chern sign.

The result excludes a survival picture based on staying near a single microscopic flux pattern, including a locally rotated one, or using only a sparse list of such patterns in one frame. It leaves open a **collective entangling dressing** that changes an extensive number of measured plaquette values while retaining topological order. A finite density of bare flux outcomes does not imply condensation of physical anyons. Even ground states of gapped Hamiltonians in the same phase can be exponentially orthogonal.

In particular, the three inputs are literature benchmarks. We have neither refitted the measurements nor proved that a single microscopic model reproduces them along with zero-field zigzag order and a higher-field polarized phase. We have not established an intervening chiral state, an invariant of the required sign, a gapped path from it to the weak-field model, or a no-go theorem for such a path. Establishing or excluding that path and explaining its stability in the material remain open. This is a **Partial Result**.
