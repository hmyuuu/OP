# PC-5030 — What is counted at fixed transverse power?

## Answer and scope

There is no general rule from the specified Bloch state, even enriched by its entire frozen real-space Hamiltonian and local response. I give a conditional bulk–edge theorem, sharp counterexamples and a real-space test. Three different integers enter the answer.

* A degree of the **self-consistent** edge problem equals the signed linear edge flow of the **zero-amplitude** bulk, provided no solution can escape into the bulk during continuation in power. A test uses full-line stationary states at all smaller powers. A nonzero degree forces a connected set across a gap interval and, under regularity, a branch. This works at arbitrary coupling.
* Ordinary signed flow counts slopes without the local degree weights. I give its correction to the degree and conditions for equality with the Bloch prediction. In a canonical Hamiltonian construction this correction can be any even integer, with the same plane-wave data even in neighborhoods of **all** homogeneous states, the same hard cut and no low-power bulk solutions in the test window.
* For the staggered Kerr QWZ model I derive a sharp obstruction, a scalar test and an exact criterion for robust passage through midgap on a half-strip. At fixed finite transverse power this last criterion involves the bare mass only. There is an open region of nonzero nonlinear Chern number with a uniform **empty** interval on every strip. There are also examples of a robust crossing for zero nonlinear Chern number and of three regular crossings where a unit count would be predicted.

Throughout, the edge direction is periodic with continuous phase $k$ (or variable twist), and the transverse rows are $j\ge1$. The comparison is between bulk squared norm $w$ **per cell** and edge squared norm $`P=\sum_j\|v_j\|^2`$ **per longitudinal period of one cell**, with $P=w$ in the examples. These are specified, distinct normalizations. Fixed first-row density and fixed mean density across an increasing width are different problems. The relevant gaps will be specified separately. A Bloch gap need not be a gap of all stationary states. A bridge of a gap interval means a connected family of localized stationary solutions reaching both ends, with a smooth arc when regular. Flow through a level counts simple increasing crossings minus decreasing ones on the left edge modulo global phase. It does not assert attachment to particular extended states at the same momentum, temporal stability or a transport coefficient. Finite strips and the role of the other edge are treated below.

Allowed small perturbations preserve the phase symmetry, reality of the stationary frequency in the sense $\mathrm{Im}\langle v,F(v)\rangle=0$, and translation along the edge. They may mix the orbitals and break the special block equations used in the calculations. We use smooth local laws, of bounded range, small in coefficients and first derivatives on the relevant bounded sets, with a periodic bulk outside a fixed boundary layer. Equivalently for the local continuation arguments one can use small $C^1$ perturbations of the fiber maps, including $k$ derivatives, with the indicated localization properties. The inner product is conjugate linear in the first slot. The source model conserves norm by Hermiticity. The separate Hamiltonian construction below also comes from a real energy by complex differentiation.

Class A means no further discrete symmetry is imposed on perturbations. Accidental symmetries of a solvable representative are allowed. In particular, all strict gap and regular crossing conclusions hold after sufficiently small generic class-A changes.

Here are representative verified cases. All rows use unit Kerr coefficient and $P=w$. The indicated Chern number is for the lower band in the orientation below.

| Bare mass $u$ | Power $P$ | $C_{\rm NL}$ | Result |
|---:|---:|---:|---|
| $-5$ | $7/2$ | $-1$ | Every unmodified open width excludes $`\lvert E\rvert<3/8`$. |
| $1/2$ | $5/4$ | $+1$ | A left branch crosses the whole Bloch gap downward. |
| $5/4$ | $1$ | $0$ | A left branch still crosses the whole Bloch gap downward. |
| $1/50$ | $6/5$ | $+1$ | Exactly three left crossings at zero, all downward. |
| $-17/10$ | $171/50$ | $+1$ | An upward bridge coexists with a transverse bulk soliton at zero. |

Left crossings here refer to the half-line. For the three whole-gap bridges Section 2 also proves persistence on sufficiently wide finite strips with a specified detuning at the far wall. These examples distinguish the prediction of existence from predictions about chirality and multiplicity.

## 1. A bulk test and a boundary count

Write $x$ for transverse momentum, oriented so a forward shift $v_{j+1}$ has symbol $e^{ix}$. For a projector $p$ use

```math
 C(p)=\frac1{2\pi i}\int_{\mathbb T^2}
        \mathrm{tr}p[\partial_xp,\partial_kp]\,dx\,dk.
```

With our left boundary and this convention the linear prediction is $-C$. Reversing the edge or a momentum changes the corresponding signs. A specified isolated nonlinear Bloch line gives $C_{\rm NL}$ by this formula. Compare a line with a single lower band, or use the sum for a specified bundle below the gap. No sum over arbitrary nonlinear solutions is presumed to be a projector.

### Theorem 1

Let the finite-range half-line equation at unit norm be

```math
 R(u,k,E,r)=(L^+(k)-E)u+N_r^+(k,u)=0,\qquad
 \|u\|=1,\qquad 0\le r\le\sqrt P.                       \tag{1}
```

Here the physical state is $ru$ and the equation has been divided by $r$, with its smooth limit at zero. Assume the following.

1. $L^+$ is the compression of a translation-invariant Hermitian finite-range bulk $L$ with finitely many orbitals, plus a Hermitian finite-layer change. Its full-line symbol $L(x,k)$ has a gap containing the compact interval $J=[a,b]$.
2. $N_0=0$, $`N_r(0)=D_uN_r(0)=0`$, with the same conditions at the edge. Row functions are smooth, depend on a fixed finite stencil, and agree with one bulk law away from the edge. All data are smooth in parameters, equivariant under $u\mapsto e^{i\theta}u$ and satisfy the reality condition above. On a bounded ball these local hypotheses give bounded derivatives as maps on $\ell^2$, by finite overlap and $`\|u\|_\infty\le\|u\|_2`$.
3. **Bulk exclusion.** For $k$ arbitrary, $E\in J$, no nonzero full-line $\ell^2$ solution of the physical equation has squared norm $\le P$. In (1) this means no full-line solution of norm in $(0,1]$ at any $r$ in the homotopy. This test includes profiles localized in the transverse direction with the given longitudinal phase.

Then the normalized edge solutions modulo phase are compact over these parameters and decay exponentially. There is an oriented count $D$ at each $(r,E)$, unchanged throughout, given by

```math
                  D=-C(\mathbf1_{(-\infty,E)}(L)).               \tag{2}
```

If $D\ne0$, a connected compact set of solutions at $r=\sqrt P$ joins the two ends of $J$. If the equations with $E$ varying are regular, an arc does so. These existence conclusions persist for all sufficiently small allowed perturbations (the arc statement requires regularity). For a single level, take $J$ a point, or use a smaller surrounding interval by openness.

Here is the ordinary-flow version. At a level where all roots are regular as eigenpairs for fixed $k$ and have $E'(k)\ne0$, let $\epsilon_i=\pm1$ be the fixed- $k$ sign defined in the proof. Then

```math
 \begin{split}
 D &=\sum_i\epsilon_i\mathrm{sgn} E_i'(k),\\
 {\rm SF}_{\rm ord}&=-C_{\rm vac}
           +2\sum_{\epsilon_i=-1}\mathrm{sgn} E_i'(k),\qquad
 C_{\rm vac}=C(\mathbf1_{(-\infty,E)}(L)).                     \tag{3}
 \end{split}
```

Thus within these hypotheses the Bloch prediction $-C_{\rm NL}$ is correct exactly when the correction in (3) equals $`C_{\rm vac}-C_{\rm NL}`$. In particular it suffices to continue the bulk bundle to the vacuum lower bundle without losing isolation and have positive fixed- $k$ signs. A nonsingular continuation of each eigenpair at fixed $k$ from a simple linear one gives positive sign. Equation (3) explicitly separates a bulk test from a test on self-consistent profiles. It also gives a bulk parity law without any positivity assumption.

### Proof of compactness and openness

For any sequence of roots, pass to convergent parameters. If some row amplitude stays bounded below along rows escaping to infinity, translate these rows to the origin and extract a diagonal pointwise limit. The finite stencil passes to the full-line equation. Partial sums of squared moduli bound the limit norm by one. The central row makes it nonzero, contrary to hypothesis 3 or the vacuum gap at $r=0$. Consequently the sup norm in the far tail tends to zero uniformly.

Write $`g>0`$ for a uniform lower bound on the least singular value of $L(x,k)-E$. Fourier transformation gives the same bound on the full line. Cut a solution at row $n$ far out, extend the tail by zero and apply this bound. If $`T_n=\|u_{j\ge n}\|_2`$ and $h\ge1$ bounds the stencil radii, the rows within $h$ of the cut cost at most $`B\|u_{n-2h\le j<n+2h}\|_2`$, enlarging $B$ if needed. Farther out the nonlinear term costs at most $(g/2)T_n$ by small tail amplitude and finite overlap. Thus

```math
 (g/2) T_{n+2h}\le B(T_{n-2h}^2-T_{n+2h}^2)^{1/2}.
```

Iteration gives uniform exponential decay and strong compactness. Bulk exclusion itself is open. A sequence of forbidden full-line states for converging laws cannot have sup norm tending to zero, since then the nonlinear norm is $`o(\|u\|_2)`$ uniformly, contradicting the gap. Translation and the preceding diagonal argument give a forbidden limit. This argument applies also to shrinking enlargements of $J$ and to varying powers. In particular it justifies compactness uniformly under converging perturbations.

### A finite-dimensional definition of the sign and degree

The following reduction avoids taking a determinant of an infinite real derivative. Fix $M$ large, let $\Pi$ project onto the first $M$ rows (complex dimension $m$), $Q=1-\Pi$, $A=L^+-E$ and $B=A-i\Pi$. The inverse of $B$ exists with a bound independent of large $M$. Indeed, zero extension and the full-line gap give

```math
 g\|v\|\le \|Bv\|+c\|\Pi v\|,\qquad
 \|\Pi v\|^2\le\|v\|\|Bv\|.
```

All boundary discrepancies use only the first $M$ rows. The same inequalities for $`B^*`$ give closed and dense range as well as injectivity.

Solve $QR=0$ near the compact root set with complex parameter $\xi=\Pi Bu$ by

```math
                   u=B^{-1}(\xi-QN_r^+(k,u)).                   \tag{4}
```

To do this globally as an auxiliary construction, smoothly cut off each row of $QN$ when the norm of its input stencil exceeds $2\delta$, keeping it unchanged below $\delta$. The derivative bound on the cut-off rows tends to zero with $\delta$ by the hypothesis at zero, including the term from differentiating the cutoff. Finite overlap gives a contraction in (4). Choose $\delta$ first and then $M$ so large that all true roots lie strictly in the unchanged region. Work only on that open region. The solution depends smoothly on $\xi$ and parameters by the convergent inverse of the differentiated contraction. At roots $\xi\ne0$ by uniqueness for $\xi=0$, and $p=\Pi u\ne0$ by the uniform tail bound.

Divide $\xi\ne0$ by global phase only. At fixed $(r,E)$ the real variables are radial size, $k$, and the complex directions $\xi^\perp$ (in that orientation order). The residual section is

```math
 \left(\tfrac12(\|u\|^2-1),\,f=\Pi R\right),\qquad
 f\in\{z:\mathrm{Im}\langle p,z\rangle=0\}
       =\mathbb R p\oplus p^\perp.                              \tag{5}
```

Orient its targets by norm, positive $p$, and complex orientation. The reality condition and $QR=0$ give the constraint exactly. Changes of unit phase and complex frames preserve orientations. Both dimensions are $2m$. Restrict to a relatively compact open neighborhood of the zeros in these charts with no zeros on the boundary. This is possible simultaneously over the parameter rectangle by compactness. Take the sum of real determinant signs at transverse zeros, using a small transverse section perturbation for degenerate ones. This defines $D$.

For clarity, the finite-dimensional degree facts used here follow by adding independent small constant vectors times smooth bumps in finitely many local frames spanning the fibers near the compact zero set. The enlarged zero set is a manifold by surjectivity in these added parameters. A regular value of its projection onto the parameters gives transverse zeros. Such values are dense by the smooth critical-value lemma recalled below. For a homotopy the same argument, including its end slices, gives a compact oriented one-manifold whose signed end count vanishes, by pairing the ends of each interval. Perturbations can be kept off already transverse ends by a collar, or chosen so small there that the simple zeros continue. This proves independence, additivity on separated neighborhoods, existence for nonzero degree and homotopy invariance. It works also for neighborhoods varying in the homotopy with no boundary zeros.

Here is one proof of the smooth critical-value lemma for maps from dimension $n$ to $d\ge1$. Localize to countably many relatively compact coordinate boxes and induct on $n$, starting with points. At critical points where some first derivative is nonzero, straighten one output as the first coordinate, slice at that coordinate and apply induction to the other $d-1$ outputs, then Fubini (for $d=1$ this case is empty). Use compact pieces of the critical set for measurability. Where derivatives of orders $1,\ldots,j$ vanish but some derivative of order $j+1$ does not, the set lies locally on a smooth hypersurface obtained by setting an order- $j$ derivative to zero. Apply induction on this hypersurface, since the first derivative vanishes there at the points in question. Finally on the set with all derivatives through order $l$ vanishing, cubes of side $s$ meeting it have image diameter $O(s^{l+1})$ by Taylor's formula on a slightly larger box. Their total image volume tends to zero for $`(l+1)d>n`$. This proves the lemma.

At a regular fixed- $k$ eigenpair use **minus** $E$ in place of $k$ in the domain order in (5) and call the determinant sign $\epsilon$. Differentiating the section along a graph of zeros shows that the $k$ column equals $E'(k)$ times the $-E$ column modulo the other columns. This proves the weight rule. Local invertibility of (5) is equivalent to invertibility of the corresponding full phase-fixed constrained system, since the complementary equation was solved by an invertible derivative. One can also see independence of enlarging $M$ directly. In the larger chart use the old $\xi$ and the intervening rows of $R$ as complex coordinates before taking the phase quotient. Their change of coordinates has positive real determinant. Indeed one can multiply the tail nonlinearity in these coordinate equations and in the remaining exterior equations by a factor from one to zero, with invertibility throughout by the same small-derivative bound in (4) for both cut positions. At zero factor the change is complex linear. For this argument only derivatives in $u$ at the root are used. In the target the added rows are free complex coordinates, with their imaginary pairing against the added part of $u$ absorbed by the component along $ip$ of the old rows. This splitting preserves orientation by continuously shrinking the added part of $p_{\rm large}$ to zero. The added coordinates and equations thus cancel with positive sign.

At $r=0$ consider a simple linear eigenvector $u$. The reduced linear map $f=\Pi A B^{-1}\xi$ has complex kernel the ray's span before quotient and range $p^\perp$ by Hermiticity and dimension. Its restriction to horizontal directions is complex invertible. The radial derivative of the norm is positive. Pairing the $-E$ column with $p$ gives $`\|u\|^2=1`$ since the differentiated solution term pairs with $Au=0$. The fixed- $k$ sign is therefore positive. The $k$ column similarly gives $\langle u,(\partial_k L^+)u\rangle$. This proves the linear signed-crossing interpretation. The same construction gives invariance under gapped linear bulk homotopies and arbitrary finite-layer Hermitian changes, by the compactness argument with zero nonlinearity.

### Why a nonzero count spans the interval

If no component of the compact solution set meets both ends of $J$, it splits into disjoint compact pieces separating the end slices. To see this, in a compact metric space the classes connected by chains of jumps $`<1/n`$ are open and closed and finite in number. For a fixed point the intersection of its nested classes is its component. Indeed a disconnection of the intersection into disjoint compact pieces would trap the late classes in separated neighborhoods, contradicting chains of vanishing step. Each point of the lower slice thus has a clopen neighborhood missing the upper slice. Take a finite union covering the lower slice. The degree in a neighborhood isolating this part would equal $D$ at the bottom and zero at the top, a contradiction. For regular equations the solution set is locally a curve. If end levels are not transverse, one may take a spanning subarc of the curve between first and last hits, or use transverse levels slightly outside $J$ when regularity extends there. Compactness and the same degree argument give persistence. This is a connected-set statement even at singularities, without assuming a single-valued dispersion there.

### Linear calibration without assuming a nonlinear index theorem

For completeness here is a direct reduction of the linear count to two bands. Shift the level to zero. A smooth gapped Hermitian symbol can be flattened by moving eigenvalues to their signs, keeping the negative projector $p$. The projector is smooth by local contour integration. The following elementary bundle argument suffices.

Cut the torus to $0\le x\le2\pi$ and take smooth orthonormal frames for $p$ and $1-p$, periodic in $k$. To construct them on the initial circle, transport by the skew generator $[\partial_k p,p]$ and undo the final unitary holonomy by a constant logarithm times $k/(2\pi)$ in frame coordinates. Transport along $x$ by $[\partial_xp,p]$ next. Differentiating $p^2=p$ verifies transport of the subspaces. For a frame $V$ of $p$ let $V(2\pi,k)=V(0,k)G(k)$. Direct expansion of $`p=VV^*`$ gives

```math
 \mathrm{tr}p[\partial_xp,\partial_kp]
   =\partial_x\mathrm{tr}(V^*\partial_k V)
      -\partial_k\mathrm{tr}(V^*\partial_x V).
```

Integration gives $C(p)=\mathrm{wind}\det G$. The complementary integer is its negative by the trace of a commutator.

Loops of unitary matrices of a given size with equal determinant winding are homotopic. For size one lift the argument on an interval. For size $q\ge2$ the first column loop misses a point of the sphere $S^{2q-1}$ distinct from the target constant column (a smooth curve has zero volume there). Contract in the stereographic chart. Lift this homotopy $v(t,k)$ to frames by the skew generator
$`\dot v v^*-v\dot v^*-(v^*\dot v)vv^*`$, which sends $v$ to $\dot v$. Then reduce the remaining block by induction. Thus equal ranks and equal $C$ for two projectors imply a continuous periodic unitary $U$ carrying one to the other. In fact, for initial and target transitions $`G_1,G_2`$, insert between target and initial frames a cylinder gauge going from identity to $`G_2^{-1}G_1`$, separately on both subspaces. This makes the endpoint maps agree.

After adjoining empty positive bands, the rotation

```math
 \begin{pmatrix}\cos t\,I&-\sin t\,U^*\\ \sin t\,U&\cos t\,I\end{pmatrix},
 \qquad 0\le t\le\pi/2,
```

takes $p\oplus0$ by conjugation to $`0\oplus UpU^*`$. Adding decoupled flat bands of either sign does not affect the linear count. In (4)–(5) they give invertible complex directions, and have zero component on the root set. All continuous gapped homotopies used here can be replaced by smooth finite-range ones with the same original finite-range endpoints. Uniformly approximate the entire path by trigonometric polynomials in momenta and polynomials in path time, symmetrize and correct the endpoint errors by linear interpolation. Approximation follows, for instance, by convolution with the positive Fejér kernels in both circles and Bernstein approximation in time. The uniform error can be made smaller than the minimum gap. Boundary changes can be interpolated separately. Hence it suffices to calibrate one reference of each integer, with extra flat bands to match ranks.

Use the Pauli matrices in the order $`\sigma_x,\sigma_y,\sigma_z`$ and put

```math
 H_U(x,k)=(U+\cos x+\cos k)\sigma_x+\sin x\,\sigma_y+\sin k\,\sigma_z.
                                                               \tag{6}
```

The lower band has

```math
 C(U)=
 \begin{cases}
 -1&-2<U<0,\\
 +1&0<U<2,\\
 0&|U|>2 .
 \end{cases}                                                   \tag{7}
```

Indeed for the unit coefficient vector $n$ the lower projector is $(1-n\cdot\sigma)/2$. Multiplication gives minus the integral of $`n\cdot(n_x\times n_k)/(4\pi)`$, where subscripts denote derivatives. The latter integral counts signed preimages of the positive first axis. One elementary verification uses the primitive $-(1+\cos\theta)d\phi$ for the sphere area form away from the north pole, with polar axis the first coordinate. Remove small disks around its preimages and apply Stokes' formula. The signs there are $\mathrm{sgn}(\cos x\cos k)$ at the four sine zeros for which the mass is positive. This gives (7). The half-gap is $\min(|U+2|,|U|,|U-2|)$, since squared energy is bilinear in the two cosines including affine terms.

At $U=-1$ replace $k$ in (6) by $d k$, $d$ a nonzero integer. The Chern number is $-d$. Put $s=\sin(dk)$, $m=-1+\cos(dk)$, $`(Da)_j=m a_j+a_{j+1}`$. The cut operator is

```math
                 \begin{pmatrix}s&D^*\\D&-s\end{pmatrix}.
```

Its square is block diagonal with blocks $`s^2+D^*D`$ and $`s^2+DD^*`$. A zero therefore needs $s=0$. The forward recurrence has one free decaying solution if $`|m|<1`$ and none if $`|m|>1`$. The adjoint has none in either case by its left endpoint and the backward equation. Thus the only crossings occur at $dk=0\bmod 2\pi$, with simple edge level $E=s$ and slope $d$. The count is $d$. The zero integer uses flat bands. This proves (2) and completes Theorem 1.

### How to use the test in real space

The integer on the right of (2) needs no nonlinear Bloch eigenvector. With $p$ now the full-plane vacuum spectral projection below $E$, $X,Y$ the two position operators, and $\mathrm{tr}_0$ the internal trace of the diagonal block at the origin, one has

```math
 C_{\rm vac}=2\pi i\,\mathrm{tr}_0
                  \left(p[[X,p],[Y,p]]\right).
```

Indeed Fourier transformation turns the two commutators into $`i\partial_x p,i\partial_k p`$ and the diagonal block into the normalized torus integral. Smoothness gives summable Fourier coefficients also after differentiating. The other bulk input is a full-line check in the transverse coordinate. For laws $F(v)=H(v)v$, a uniform positive lower bound on the least singular value of the full-line $H(v)-E$ over profiles of power $\le P$ is sufficient, though exclusion requires only the absence of a self-consistent solution. Thus the two bulk tests can be used without enumerating edge branches. For ordinary flow one must in general supply more data.

There is also an exact local test, including when the global exclusion is unavailable. Fix the cut and a level in the vacuum gap. Search the finite variables of (4)–(5) for zeros in the unchanged region, taking $M$ large enough for the profile under test. A nonsingular derivative in the variables of (5) **and** a nonsingular derivative with $-E$ replacing $k$ are necessary and sufficient for a regular transverse graph crossing. Its slope sign is the product of the two signs. This follows from the column identity and complementary inverse above. Every localized regular crossing is covered for some $M$ by tail smallness. The test uses the bulk tail equation and actual boundary matching, including the derivative of the nonlinear response. It does not reduce to the spectrum of a matrix evaluated at the prescribed periodic state. An isolated compact arc of such crossings over a closed energy interval persists by a finite cover of implicit-function charts with uniqueness on overlaps. One can also certify passage through degeneracies by a nonzero local degree on an isolating neighborhood spanning the interval. This is sufficient, without a necessity assertion for degenerate branches.

### When localized bulk solutions coexist

The bulk exclusion is sufficient. A useful weaker test is available if some localized bulk states are known. At a possible loss of compactness in (1), the unshifted limit is either zero or a half-line solution, and there are one or more nonzero full-line profiles at the **same** $k,E,r$. Their squared norms, including the unshifted profile, must sum to one. In particular, one can test a restricted family with a prescribed positive lower bound on its near-edge mass, including the possibility of a residual edge profile of smaller power.

Here is a proof. All nonzero full-line profiles in unit variables have norm bounded below by a common positive constant by the gap and small-amplitude estimate. Extract separated centers and pointwise limits whenever an amplitude stays bounded below away from the centers already extracted. Squared norms of the limits sum to at most one by using disjoint finite windows. Thus after finitely many extractions the sup norm outside expanding windows tends to zero in the iterated limit (first along the sequence, then the window radius). The remaining mass there tends to zero as well. Apply the full-line gap to the solution cut to the complement of the windows, absorbing small nonlinear terms just as in the tail estimate. The cut errors are bounded by a constant times the norm in finitely many fixed-thickness collars, which tends to zero as the radii grow by square summability of each limit. This proves the sum rule. Excluding all such splittings along a continuation, including complete escape, suffices for compactness. In a region separated by a zero-free boundary, the degree continues from the initial roots **in that region**. For persistence under perturbations require this separation and compactness also for converging perturbations, as holds if the limiting splittings are excluded. A regular compact arc can alternatively be continued locally by (4)–(5) or the implicit function theorem, without any global exclusion. Neither approach assigns an edge count to an arbitrary localized bulk solution just from its frozen matrix.

## 2. Staggered Kerr QWZ — a sharp zero-level test

Use (6) with $U=u+\kappa w$ for plane waves. The cyclic spin rotation $`\sigma_z\mapsto\sigma_x,\ \sigma_x\mapsto\sigma_y,\ \sigma_y\mapsto\sigma_z`$ and reflection of the longitudinal momentum put Eq. 4 of the first source in this convention. In the actual strip write $`v_j=(a_j,b_j)`$,

```math
 \rho_j=|a_j|^2+|b_j|^2,\quad s=\sin k,\quad m=u+\cos k,\quad
 d_j=m+\kappa\rho_j,\qquad (Da)_j=d_j a_j+a_{j+1}.
```

The equations are

```math
              (E-s)a=D^*b,\qquad (E+s)b=Da,                    \tag{8}
```

with $b_0=0$ and $a_{L+1}=0$ on a finite strip of $L$ full cells. These are exactly the rank-one hopping equations, with no ansatz about polarization. At fixed $w$ the Bloch energies are the two signed lengths in (6), with Chern number (7). In (8) the matrix is frozen **only at a putative solution**. Its square, as in the calibration, gives $|E|\ge |s|$, and at zero

```math
        k=0\ \text{or}\ \pi,\quad
        a_{j+1}=-d_j a_j,\qquad b_{j-1}=-d_j b_j.               \tag{9}
```

This necessity controls all polarizations, including possible localized bulk competitors. Rescale intensities by $|\kappa|$ when $\kappa\ne0$ and write $p=|\kappa|P$.

### Theorem 2A — uniform obstruction and its sharp onset

Let $u=-1-M$ with $`M>1`$ and $`\kappa>0`$. At **any** $k$, on a finite open strip, a half-line or the full line, for every profile of power at most $P$ with $`p<M`$,

```math
                 |E|\ \ge\ (M-1)(1-p/M)                         \tag{10}
```

for every spectral value of its frozen operator. In particular this holds for every stationary solution. It survives additive Hermitian changes smaller in operator norm than the right hand side, reducing the bound by that norm. It also survives residual changes bounded by $`\eta\|v\|`$ with the analogous loss.

Indeed $`|d_j|\ge M-\kappa\rho_j`$ and for any consecutive $l$ rows

```math
 \prod |d_j|\ge M^l\prod(1-\kappa\rho_j/M)\ge M^l(1-p/M).
```

The last inequality follows by multiplying the nonnegative factors successively. Solve the upper bidiagonal equation by the series for $(I+\mathrm{diag}(d)^{-1}S)^{-1}\mathrm{diag}(d)^{-1}$, $`Sa_j=a_{j+1}`$. The term with $l$ inverse diagonal factors has norm at most $M^{-l}/(1-p/M)$. The series converges in operator norm on all three geometries and telescopes on both sides. Summation and the squared block identity give (10). At $p=M$, $k=0$, $a_1=\sqrt{M/\kappa}$, all other entries zero, is an exact zero on the left cut. Thus the **threshold** is sharp. I do not claim optimality of the bound below it.

For $P=w$ and $`M-1<p<M`$, the bulk has $`-2<U<-1`$, hence $C_{\rm NL}=-1$, while there is no crossing and no approximate zero even as width diverges. For instance $M=4,\ p=7/2$ gives Bloch half-gap $1/2$ and strip exclusion radius $3/8$. This discrepancy occurs at arbitrarily large nonlinear shifts. The one-row endpoint is already present in the source's compact-mode construction. The exclusion of *all* earlier roots is the extra conclusion here.

### Theorem 2B — robust passage for all noncritical bare masses

Assume $`u\notin\{-2,0,2\}`$, $`P>0`$. On a half-line, define robust passage to mean that **some fixed interval about zero** is spanned by a connected set of localized solutions at fixed $P$ for every sufficiently small allowed perturbation, including zero perturbation. When regular, these are smooth branches. For $\kappa\ne0$ the criterion is precisely

```math
                              0<|u|<2.                           \tag{11}
```

It holds also in the linear case. In particular the criterion for the *existence* prediction of $C_{\rm NL}(w)$ to be right is equality of the two indicators $`0<|u|<2`$ and $`0<|u+\kappa w|<2`$, away from both sets of critical masses. This statement concerns a midgap interval, which can be smaller than the Bloch gap. It is an existence statement for a robust connected passage, not a claim that every zero of the unmodified half-line problem is on that passage or that all such zeros are unique. Below we give whole-gap examples.

**Exterior channels.** At a sine zero with $`|m|>1`$ all zero modes can be removed by an arbitrarily small permitted change. Add a constant imaginary part $i\eta$ to $d_j$ and conjugate it in the adjoint, with real $\eta\ne0$. This is an onsite Hermitian orbital mixing. It leaves the square argument in force. At a sine zero, all diagonal entries are nonzero and the limiting modulus exceeds one, so the tail inverse series converges and finitely many remaining triangular rows are invertible. The same conclusion holds uniformly over profiles of bounded power for fixed $\eta$. In a small $k$ neighborhood choose $`\gamma>0`$ with $|m|\ge1+2\gamma$. At most $p/\gamma$ rows have $`|\kappa|\rho_j>\gamma`$. Products of $l$ consecutive moduli are bounded below by

```math
       (1+\gamma)^l\min(1,|\eta|/(1+\gamma))^{\lceil p/\gamma\rceil}.
```

Away from the two neighborhoods use $|s|$. For $`|u|>2`$ this opens a uniform gap on every width and the half-line. A small enough change preserves the specified gapped Bloch class. Even an exactly tuned compact zero in this region therefore supplies no robust passage in this perturbation class.

**Interior channel.** For $`0<|u|<2`$ exactly one sine zero $`k_*`$ has $`|m|<1`$. It is $0$ for $`u<0`$, $\pi$ for $`u>0`$. Here $b=0$ in (9), since products in the far tail tend to zero on iterating the backward equation. The same argument on the full line forces $b=0$, and iteration forward from $-\infty$ forces $a=0$. There is no full-line zero of any finite power in this channel.

Set $c=\mathrm{sgn}(\kappa)m$, $t=|\kappa||a_1|^2$, and define

```math
 F_c(t)=t(c+t)^2,\qquad
 N_c(t)=\sum_{j=0}^\infty F_c^{\,j}(t).
```

The exact list of half-line zeros modulo phase at $`k_*`$ is

```math
                   0<t<1-c,\qquad N_c(t)=p.                     \tag{12}
```

Indeed on this interval the iterates shrink geometrically with ratio at most $`\max(c^2,(c+t)^2)<1`$ and (9) reconstructs all phases. At or above the upper endpoint they cannot decay. The sum is continuous from zero and diverges at $1-c$ by taking arbitrarily long finite partial sums at the nonzero fixed point. It is real analytic locally in $(c,t)$, since a finite iterate enters a small complex disk about zero where $`|c+z|<q<1`$ locally uniformly. Thus the series there converges normally. There are finitely many roots at fixed $p$, and their signed one-dimensional degrees sum to one. For $c\ge0$ the derivative is at least one since all iterates are nondecreasing. More generally, on $t\ge -c$ for negative $c$ the first step is nondecreasing but later ones need not be. We use the actual derivative test below.

At each nearby $k$, every solution of (12) gives an exact eigenpair with $E=\sin k$ and $b=0$, now using $m=u+\cos k$ in the recurrence. At a simple root it is a regular eigenpair for fixed $k$. Here are details establishing regularity and the claim even at multiple roots.

At a given real representative the operator $D$ at the solution is onto with one-dimensional complex kernel spanned by $a$. For a prescribed right side, specify $a_1$ freely in the linear recurrence and solve forward. Products decay geometrically after finitely many rows, giving a bounded right inverse on $\ell^2$ by summing the geometric convolution. Thus $`D^*`$ is an isomorphism onto $a^\perp$. Fix phase by taking $`a_1>0`$ real. Use as residuals the second equation of (8), the projection of the first onto the complex orthogonal complement of the **reference** $a$, and the real component along that reference. The missing imaginary component follows from reality near the root. For fixed $t,k$, solve these equations for $(a_{j\ge2},b,E)$. The derivative of the first residual equation in (8) is $`a\,\delta E-D^*\delta b`$ up to overall sign, an isomorphism to the indicated real and complex components. The remaining derivative in $a$ with fixed $a_1$ is a forward recurrence with coefficients $m+3\kappa |a_j|^2$ on real parts and $m+\kappa |a_j|^2$ on imaginary parts, both tending to $m$. It too is invertible by geometric convolution. Thus the only remaining condition is power, with derivative proportional to $N_c'(t)$ at fixed $k$. This argument holds along the whole interior branch while $`|m|<1`$. At a simple root the implicit function theorem gives persistence and slope sign $`\cos k_*`$ at the crossing.

At a multiple root where $N_c(t)-p$ changes sign, use the same reduction with $t,k$ free. The frequency has nonzero $k$ derivative at the root since the unperturbed reduced frequency is $\sin k$ independently of $t$. Solve for $k$ in terms of $t,E$ locally, also for small perturbations. The remaining scalar power residual has opposite signs at the two ends of a small $t$ interval, uniformly for $|E|$ small and all small perturbations. The one-dimensional degree and the compact connected-set argument of Theorem 1 prove passage. Some sign-changing root always exists. Exponential localization of nearby roots follows from the vacuum gap and the tail estimate. This proves (11).

At regular values of (12) the interior contribution to ordinary flow is **the number of roots times** $`\cos k_*`$. All those local crossings persist. The exterior channel can have accidental roots, but no robust contribution is forced there by this model, as the imaginary perturbation shows. If it has none and the full-line exclusion holds at zero, compactness rules out extra crossings under small perturbations. In the interior regime $`0<|u|<2`$, the exterior-root exclusion used in a uniqueness statement requires the sign condition $`\kappa u>0`$. Write $`\sigma=\mathrm{sgn}u`$. The interior sine zero has $`\cos k_*=-\sigma`$. Call the other sine zero $`k_{\rm ext}`$. It has

```math
 m_{\rm ext}=u+\sigma=\sigma(1+|u|),\qquad
 \mathrm{sgn}m_{\rm ext}=\sigma=\mathrm{sgn}\kappa,qquad
 |m_{\rm ext}|=1+|u|>1.                                  \tag{12b}
```

Thus $`d_j=m_{\rm ext}+\kappa\rho_j`$ has the sign of $`\kappa`$ and modulus greater than one for every $`\rho_j\ge0`$. The recurrences (9), together with the left boundary, then force both $`a`$ and $`b`$ to vanish, so there are no exterior roots. If in addition $`c>0`$ at $`k_*`$, $`N_c`$ is strictly increasing and has exactly one interior root. Under **both** conditions $`c>0`$ and $`\kappa u>0`$, that root is the unique half-line zero at the two sine zeros and gives $`-C(u)`$. When $`c>0`$ but $`\kappa u<0`$, the exterior mass has the opposite sign from $`\kappa`$ and can be cancelled by a nonnegative intensity. No uniqueness conclusion is valid in that sign case; any resulting exterior root is an accidental singular zero. In general the sign and multiplicity should be checked separately from existence.

The reviewer’s counterexample is an exact instance of this last case. Take $`u=-1/2`$, $`\kappa=3/2`$, $`P=w=1`$, $`k=\pi`$, and $`E=0`$. Then $`s=0`$, $`m=-3/2`$, and for

```math
 a_1=1,\quad a_j=0\ (j\ge2),\qquad b_j=0\ (j\ge1),\qquad \rho_1=1,\quad \rho_j=0\ (j\ge2),
```

one has $`d_1=m+\kappa\rho_1=0`$ and $`d_j=-3/2`$ for $`j\ge2`$. Hence $`Da=0=D^*b`$, both equations (8) hold at $`E=s=0`$, and the total power is $`P=1`$. This is an exterior zero at $`k=\pi`$. At the interior zero $`k_*=0`$ its parameter is $`c=1/2>0`$, but $`\kappa u=-3/4<0`$, exactly the sign case excluded from the uniqueness conclusion.

Two refinements explain how to use (3) here.

* Any exterior half-line zero of the unmodified model, including the displayed accidental profile, is singular. Otherwise its fixed-level derivative would be invertible and the imaginary perturbation could not remove it near its momentum. Even the fixed- $k$ eigenpair derivative cannot be invertible. If it were, a smooth local dispersion through zero would satisfy $|E(k)|\ge|\sin k|$, forcing $`|E'(k_{\rm ext})|\ge1`$ and hence fixed-level regularity.
* At a simple interior zero, $\epsilon=\mathrm{sgn}N_c'(t)$. To see the orientation, work at fixed $`k_*`$ and move along the solutions parametrized by $t$, using $p=N_c(t)$ for the power parameter. In the square derivative at each solution **replace** the power residual by the initial intensity residual, keeping the same value of $t$ as target. This derivative is invertible everywhere by the fixed- $t$ calculation. Returning to the power row multiplies its determinant by a positive factor times $N_c'(t)$, by taking the ratio of the two rows on the tangent solving all the other differentiated equations. The same row comparison applies after (4), and rescaling the state to unit norm at each fixed power contributes only positive factors. On any compact $t$ interval one can take a common large cut, so the sign of the replacement determinant is constant. Near zero, $`N_c'(0)=1/(1-c^2)>0`$, and the normalized profile tends to the simple linear eigenvector with positive fixed- $k$ sign. This fixes the sign for the whole interval, including comparisons across power folds.


### A quantitative bulk gap for the interior case

A useful bound verifies the bulk test of Theorem 1 on an interval, even for large $p$. Suppose $`0<|u|<2`$ and $`\kappa u>0`$. Write $\Delta=\min(|u|,2-|u|)$, $q=1-\Delta/2$. Then **every full-line frozen operator** for power at most $P$ has distance from zero at least

```math
                  \frac{\Delta}{2}\,\exp(-p/q).                 \tag{12a}
```

In fact if $|\sin k|\ge\Delta/2$ the square suffices. Otherwise $|\cos k|$ is within $\Delta/2$ of one. The hypothesis $`\kappa u>0`$ is the same sign condition as in (12b), so near the exterior sine zero the signed diagonal reinforces the mass and $|d_j|\ge1+\Delta/2$. Near the interior sine zero $|m|\le q$. For any $l$ consecutive rows,

```math
              \prod |d_j|\le q^l\prod(1+|\kappa|\rho_j/q)
                                     \le q^l e^{p/q}.
```

On the **full** line the shift $S$ is unitary. Factor $D=S(I+S^{-1}\mathrm{diag}d)$ and use the convergent inverse series bounded by $e^{p/q}/(1-q)$. This proves the claim, including the adjoint bound. In particular the oriented count throughout the open interval furnished by this bound is $-C(u)$ at every finite $P$. The width of the guaranteed interval may shrink with power. Crossing amplitudes and multiplicities still require (12).

### Changing the normalization

There is also an exact result for the source's **first-row** convention, retaining square summability but setting $\rho_1=w$ instead of fixing total power. For noncritical bare and shifted masses the criterion for a robust crossing is

```math
 \exists\, k_*\in\{0,\pi\}:\quad
          |u+\cos k_*|<1,\qquad |u+\kappa w+\cos k_*|<1.         \tag{13}
```

Thus both masses must be in the **same** nontrivial interval of (7). In the interior channel the first inequality forces $b=0$ and the second is exactly the basin inequality in (12) with $t=|\kappa|w$. The reduction with $`a_1>0`$ now has final constraint $\rho_1=w$ with nonzero derivative in $t$ since $b_1=0$. This proves persistence. If (13) fails, add the same $i\eta$ perturbation. It removes all exterior zeros. In an interior channel choose it so small that the limiting diagonal modulus is still less than one, forcing $b=0$. The failed basin inequality gives a first ratio of modulus greater than one, and all subsequent ratios have at least that modulus since the intensity grows beyond the upper basin endpoint. Hence no zero remains. The proof also works with fixed peak row density, since any decaying interior orbit has its strict maximum at the first row (possibly reaching zero in finite time) and the peak constraint locally coincides with the first-row constraint. With the imaginary change the ratio is $\sqrt{(c+t)^2+\eta^2}$, still below one from zero intensity up to a single positive threshold, so a decaying orbit again peaks at the first row. A profile approaching a nonzero pedestal is outside these statements.

**Fixed mean across the strip.** There is a separate obstruction if one sets $P_L=Lw$ with $`w>0`$ and demands a nonvanishing fraction of the power in a bounded number of boundary rows as $L\to\infty$. Let $`A=\max_j\|v_j\|`$, $|E|\le E_0$ and $\kappa\ne0$. At a maximizing row the onsite nonlinear term has norm $|\kappa|A^3$ because the spin matrix is unitary. The linear onsite matrix has norm at most $|u|+1$ by separating $u\sigma_x$ and the unit vector $(\cos k,0,\sin k)$ in Pauli coordinates. Each of the two transverse hopping terms has norm at most $A$. Even allowing a perturbation bounded at that row by $\delta(A+A^3)$, $`0\le\delta<|\kappa|`$, it follows that

```math
          A^2\le\frac{E_0+|u|+3+\delta}{|\kappa|-\delta}.
```

Thus any $d$ rows carry at most $d A^2/(Lw)$ of the total power. This vanishes even for $d=o(L)$. In particular there is no uniformly power-localized bounded-frequency edge family in this convention, irrespective of $C_{\rm NL}(w)$. A boundary excess over an extended background is a different observable.

### Three crossings at a single momentum

Set $u=1/50,\ \kappa=1,\ P=w=6/5$. The shifted mass is $61/50$ and $`C_{\rm NL}=C_{\rm vac}=1`$. At $0$ all diagonals are $\ge51/50$, excluding zeros even on the full line. At $\pi$ the interior parameter is $c=-49/50$. There are exactly three roots of (12), one in each interval

```math
 (0.20,0.24),\quad(0.80,0.82),\quad(1.04,1.08),
```

with derivative signs $+,-,+$. The accompanying integer interval certificate verifies the following finite inequalities. Here is the method so that the numerical part is reproducible without solving a strip eigenproblem.

Write $h=49/50$. For $0\le t\le6/5$, $y=t(t-h)^2$ lies in $[0,h/3]$ (check endpoints and $h/3,h$). On this latter interval $F$ is increasing with derivative $(h-y)(h-3y)$ nonnegative, decreasing and bounded by $h^2$. Enclose $N(y),N'(y)$ by iterating endpoints, starting the derivative at one, summing both series and bounding each unsummed remainder by its next term divided by $1-h^2$. Use $N(t)=t+N(y)$ and $N'(t)=1+(t-h)(3t-h)N'(y)$. Outward integer rounding, or exact rationals, suffices. The verifier covers the three intervals with strict derivative signs, checks the end signs, and excludes the complement in $[0,6/5]$ by subdivision. Larger $t$ is impossible since $N(t)\ge t$. This proves the assertion. All three frequencies have slope $-1$, so the ordinary count is $-3$, against degree $-1$. No whole-line zero exists at either sine zero, even at smaller powers. Theorem 1 and regularity show that exactly these three crossings survive small perturbations, allowing the momenta to separate.

For an explicit finite certificate, the successive box endpoints, in units of $1/800$, are

```math
 0,160,192,304,416,528,584,612,626,633,640,656,667,678,700,744,832,864,960.
```

On boxes $2,11,17$ (one-based), the respective bounds are $`N'>3/2,\ N'<-3/2,\ N'>3/2`$. On the intervening four groups of boxes the signs of $N-p$ are respectively $-,+,-,+$ with absolute margins greater than $1/200$. These inequalities use 180 summed terms of the tail starting at $y$, rounding lower bounds down and upper bounds up to multiples of $10^{-28}$ at each iteration.

### Actual strips and two whole Bloch gap examples

A symmetric finite strip of full cells needs care. Its $D$ is triangular, so a zero requires some vanishing diagonal, even if the two half-lines separately have robust crossings. The arbitrarily small imaginary change above removes every exact zero at any fixed width. The net count for both edges of a finite system is not the left-edge count. For the interior simple half-line solutions, truncation and rescaling to the prescribed power give exponentially accurate quasimodes. At a degeneracy with the opposite edge this fact alone does not give exact eigenpairs.

Here is an exact finite-width continuation with a specified termination. Add $+1$ on the last $b$ orbital only. Use $\kappa=1$, $w=P$, and the following two choices.

| $u$ | $P$ | $U$ | $C_{\rm NL}$ | left crossing slope at infinite width |
|---:|---:|---:|---:|---:|
| $1/2$ | $5/4$ | $7/4$ | $1$ | $-1$ |
| $5/4$ | $1$ | $9/4$ | $0$ | $-1$ |

Both Bloch half-gaps are $1/4$. On the interval about $\pi$ with $|\sin k|\le3/10$ and $`\cos k<0`$, $|m|\le1/2$. For $`c=-h<0`$ with $h\le1/2$, on $[0,h]$ one has $|F'|\le h^2$ and $`F([0,h])\subset[0,h]`$. Hence $`|N'-1|\le h^2/(1-h^2)<1`$. For $`t>h`$ iterate $N'(t)=1+F'(t)N'(F(t))$ down to this region, using nonnegative $F'$ until entry. For $c\ge0$ positivity was immediate. Thus the smooth unique polarized branch $E=\sin k$ covers the whole indicated interval of energies with room beyond both Bloch gap edges. There are no other half-line zeros at $k=0$, because here $`\kappa u>0`$ and $`m>1`$ make every $`d_j`$ have modulus greater than one. The full-line exclusion at zero holds as before. This gives both agreement and failure at shifts at least the hopping scale.

We prove that on all sufficiently long strips an exact left-localized branch close in $C^1$ to each of these graphs exists, with uniform persistence under small allowed perturbations. The right limiting linear operator at the target energy $E=s$ has no kernel. In rows numbered from the right its off-diagonal $D_R$ is $mI$ plus the unilateral right shift. It is bounded below by $1-|m|$ and has range orthogonal to the one-dimensional adjoint kernel spanned by $z_j=(-m)^{j-1}$. The equations require $b$ proportional to $z$ and $`D_R a=(2s-\Pi_1)b`$ where $\Pi_1$ projects onto the endpoint. For $b\ne0$ this requires $2s=1-m^2$, impossible since $`2s\le3/5<3/4`$. Then $b=0$ forces $a=0$. In the translation-invariant middle, the block square bounds the distance from $s$ to the spectrum below by $`\sqrt{s^2+(1-|m|)^2}-|s|>0`$ uniformly.

Here are details of the uniform inverse argument. Use the phase and residual coordinates from the proof of (12), with truncated reference vector, plus the power equation and unknown $E$. Truncations of the reference graphs have exponentially small residuals including their $k$ derivatives by uniform geometric decay, also obtained by differentiating the tail recurrence. If the square real derivatives at these approximations had no uniform lower bound, take unit near-kernel variations $(\delta v,\delta E)$ on lengths tending to infinity with convergent $k$. Restore the dropped imaginary component of the residual derivative. It is $o(1)$ by differentiation of the reality identity and smallness of the reference residual (the reference has only $a$ component). Diagonal extraction at the left gives an $\ell^2$ kernel variation including the limiting $\delta E$, with the power and phase conditions passing to the limit by localization of the reference. Half-line regularity forces all of it to vanish. Extraction at the right now gives a kernel vector of the right operator just excluded. Thus all fixed endpoint windows tend to zero. Zero extend the variations. Boundary errors tend to zero and the nonlinear derivative correction to the vacuum tends to zero on the variations by decay of the reference and vanishing on fixed left windows. The middle full-line gap forces their whole norms to zero, a contradiction.

In finite dimension the lower bound gives a uniform inverse bound. Local derivative continuity is uniform by finite overlap, bounded coefficients and the reference's nonvanishing first entry on the compact interval. Applying the inverse at the approximation to the equation gives a contraction on a small fixed ball with Lipschitz constant below $1/2$ for long strips and small perturbations. Uniqueness patches the solutions, and differentiation of the equation gives $C^1$ closeness. Localization can be taken exponential uniformly in width. Indeed the right limiting operator minus the target level is bounded below, since otherwise a unit near-kernel sequence would have zero right limit and contradict the middle gap by zero extension. This bound persists for nearby levels. Apply it to tails ending at the right wall, absorbing small nonlinear terms and small coefficient changes exactly as in the tail estimate of Theorem 1. The branch therefore crosses the entire fixed Bloch gap, and also the nearby shifted gap under small smooth bulk perturbations preserving the isolated Bloch bands. At fixed bulk norm these bands continue by the ordinary simple matrix eigenpair derivative on the norm and phase slice, since the unperturbed nonlinear shift is constant there. The termination separates the two edge resonances in the required window. No claim about a width-independent exact crossing on a symmetric strip is needed.

### Coexistence in the unmodified Kerr QWZ model, with opposite chirality

Take

```math
             u=-17/10,\qquad \kappa=1,\qquad P=w=171/50 .
```

Then $U=43/25$, $C_{\rm NL}=+1$, $C_{\rm vac}=-1$. The Bloch and vacuum half-gaps are $7/25$ and $3/10$. We exhibit at this *same power* a full-line zero at $k=\pi$ localized in the transverse direction and a persistent left branch across the entire Bloch gap near $k=0$ with slope $+1$ at zero.

At $\pi$ put $M=27/10$ so $m=-M$. Let $G$ be the inverse of $f(y)=y(M-y)^2$ on the increasing part $0\le y\le M/3$, restricted to inputs $[0,M]$. It exists since $`4M^3/27>M`$. On the full line make the central row $j=0$ have $`|a_0|^2=v,\ |b_0|^2=M-v`$ with $0\le v\le M$. Then $d_0=0$. For $l\ge1$ put

```math
 |a_{-l}|^2=G^{\,l}(v),\quad b_{-l}=0,\qquad
 |b_l|^2=G^{\,l}(M-v),\quad a_l=0.
```

Take nonnegative real amplitudes. The two equations in (9) hold exactly, since the nonzero tails use $`-d_j=M-\rho_j>0`$. Let $`A(v)=\sum_{l\ge1}G^{\,l}(v)`$. The series is uniformly convergent by $G(y)\le y/(2M/3)^2$. The total power is $M+A(v)+A(M-v)$.

For $v=M$, $`G(M)>0.63`$ and $`G^2(M)>0.09`$, from $`f(0.63)<M`$ and $`f(0.09)<0.63`$. Thus the added power exceeds $0.72$. For $v=M/2$, $`G(M/2)<0.22`$ since $`f(0.22)>M/2`$. All subsequent ratios are at most $1/(M-0.22)^2$, so the added power is less than $`0.44/(1-1/2.48^2)<0.72`$. Continuity produces exactly the required $P=M+0.72$. In fact an open interval of powers is attained. This construction uses both polarizations and is not a translated one-row edge state.

Near $k=0$ take $|\sin k|\le29/100$ with $`\cos k>0`$. Then $c=-h$ with $`0<h\le3/4`$. On $[0,h]$, the derivative $F'$ lies between $-h^2/3$ and $h^2$, hence $|N'|\le1/(1-h^2)$ there. Where $F'\ge0$ on $[0,h/3]$ the iterates stay in that interval, so $N'\ge1$. Elsewhere on $[0,h]$,

```math
                    N'\ge 1-\frac{h^2}{3(1-h^2)}>0 .
```

Above $h$ the derivative recursion again preserves positivity until entry. Thus there is a unique simple polarized solution from (12) throughout the indicated $k$ interval. Its graph spans $[-0.29,0.29]$, strictly beyond both Bloch gap edges. Regularity gives persistence under general small allowed perturbations, with positive chirality. The finite-strip proof above works verbatim with a $+2$ last- $b$ shift, since $`2|s|\le0.58<2(1-(3/4)^2)`$. The full-line solution at $\pi$ obstructs the global exclusion test, without affecting this local continuation.

For the unperturbed law we make no total count claim at the exterior channel. There is a controlled way to separate it. Add the arbitrarily small uniform $i\eta$ mixing in Theorem 2B. It eliminates every exterior zero, including the displayed accidental zero, and every full-line zero at either sine zero, at any power, since in the interior channel the two tails still contract in the directions used in the full-line exclusion. The regular crossing persists. There can be no additional interior zeros for sufficiently small $|\eta|$. Otherwise take a sequence tending to zero mixing at $k=0$. Absence of a full-line solution there for the limiting law gives compactness by the translation and tail proof, contradicting local uniqueness. The perturbed count is therefore exactly $+1$, opposite to $-C_{\rm NL}$, and locally constant under further sufficiently small perturbations by Theorem 1 and regularity. This separates robustness of a specific branch from counting all branches in the presence of coexisting bulk profiles.


## 3. A canonical Hamiltonian no-go pair with the same homogeneous data

For each integer $n\ne0$ we will construct a pair with ordinary flows $0$ and $2n$ across the same Bloch gap. Both have $C_{\rm NL}=-1$ for the specified lower line. Both have $C_{\rm vac}=0$, and neither admits a full-line profile of power at most one in the larger window tested below. All comparisons in the pair use precisely the same zero-extension cut and $P=w=1$. This also shows why deleting the correction term in (3) would be false even for Hamiltonian dynamics.

Use five orbitals per cell. Two form a QWZ block $q$ with bare symbol $H_{-2-K}$ in (6), where $K\ge2$ can be arbitrarily large. The other three, denoted $A,B,C$ with amplitudes $\alpha,\beta,\zeta$, have a Hermitian quadratic energy. The $A,B$ onsite block after longitudinal Fourier transformation and the $C$ onsite energy are

```math
 \begin{pmatrix} H & z\\ z&1\end{pmatrix},\qquad 1,\qquad
 \theta=nk,\quad z=(1-\cos\theta)/2,\quad
 H=8-3z^2+2\sin\theta .
```

Couple $A_j$ to $C_{j-1}$ with real hopping $T=100$ and its adjoint. All longitudinal functions are trigonometric polynomials, so this is finite range in two dimensions. With total cell intensity $\rho_j$ and $`t_j=|\alpha_j|^2`$, add the real energy densities

```math
 \left(K+\frac1{128}\right) b(\rho_j)b(\rho_{j+1})\,
                   q_j^*\sigma_x q_j
       \ -\ 4\lambda\,t_j^2\chi(t_j-t_{j+1}),\qquad
                    \lambda=0\ \text{or}\ 1.                    \tag{14}
```

The row indices refer to the transverse direction at the same longitudinal site, and the energy is summed over all sites. Use a smooth step $b$ equal to zero through $3/5$ and one from $4/5$ onward. Use a smooth step $\chi$ zero through $1/8$ and one from $1/4$ onward with $0\le\chi'\le16$. Such a function is obtained by convolving the piecewise linear ramp on $[5/32,7/32]$ with a smooth nonnegative unit-mass bump of radius $1/32$. Differentiate the energy with respect to the conjugate amplitudes to obtain the equation. On open strips use zero outside, retaining the densities at the sites inside. Global phase invariance gives norm conservation, and real energy is conserved by the canonical dynamics. The cut uses no additional boundary orbital.

**Bloch data.** On every constant-intensity plane wave the $\lambda$ term vanishes with all derivatives, since $`t_j=t_{j+1}`$. Indeed the two laws agree on open uniform neighborhoods there. At $w=1$ the first term has both steps flat at one, giving exactly $H_{-2+1/128}$ on $q$. Its lower band is isolated with Chern number $-1$ and central half-gap $1/128$. To see isolation from the remaining orbitals, at energy $E\in[-5,1/100]$ eliminate $B,C$ in the bulk. The $A$ coefficient becomes

```math
          H-E-\frac{z^2+T^2}{1-E}<0
```

since $H\le10$. This also gives a bulk vacuum gap on $J=[-1/100,1/100]$. The three-orbital sector has no Chern contribution below zero. Continuously set $z$ in the coupling to zero and $H$ to $8$, keeping the same strict bound at zero. The symbol then depends only on $x$. The QWZ vacuum has $C(-2-K)=0$. For example $K=128$ gives a Bloch shift exceeding even the hopping $T=100$. The systems have identical Bloch families, identical frozen operators in the same natural representation and identical linearizations about these plane waves. In particular any localizer computed from that same frozen operator and positions is identical.

**Complete list in the power window.** For total transverse power $\le1$ the first term of (14) and its derivatives are identically zero in a neighborhood, since two adjacent cells cannot both have intensity $`>3/5`$. Thus the $q$ block has no solutions in $J$ except zero on any of the geometries. Its diagonal mass has modulus at least three, and the shift has norm at most one, so the squared block bound gives $|E|\ge2$. The other nonlinear term adds a real diagonal coefficient to each $A_j$, given for $\lambda=1$ by

```math
 V_j=-8t_j\chi(t_j-t_{j+1})-4t_j^2\chi'(t_j-t_{j+1})
                         +4t_{j-1}^2\chi'(t_{j-1}-t_j).
```

Its modulus is at most $136$. Wherever $C_{j-1}$ exists the Schur coefficient $H+V_j-E-(z^2+T^2)/(1-E)$ is strictly negative throughout $J$. Thus $\alpha_j=0$ there. On the full line this excludes every nonzero solution of power $\le1$. On the cut only $`A_1,B_1`$ can remain, and an unused $C$ at the far right is zero. The reasoning works for every finite length including one.

For $\lambda=0$ the unpaired dimer at the left is also invertible in $J$, since $H\ge3$ and $`H-E-z^2/(1-E)>0`$. For $\lambda=1$ and total power one, elimination of $B_1$ and normalization force

```math
 \beta_1=-\frac{z}{1-E}\alpha_1,\qquad
 t_1=\frac{(1-E)^2}{(1-E)^2+z^2}>\frac14.
```

Consequently $\chi=1$ at the active row. The exact remaining equation, writing $X=1-E$, is

```math
 Q(E,\theta)=H-E-z^2/X-\frac{8X^2}{X^2+z^2}=0.                  \tag{15}
```

No other normalized solutions in the window were discarded.

**Count and robustness.** At zero

```math
 Q(0,\theta)=2\sin\theta+\frac{4z^2(1-z^2)}{1+z^2}.
```

The second term is between zero and $4z(1-z)=\sin^2\theta$, since $z(1+z)\le 1+z^2$. Thus only $0,\pi$ modulo $2\pi$ are roots, with $Q_\theta=2,-2$ respectively. Also

```math
 Q_E=-1-z^2/X^2+\frac{16X z^2}{(X^2+z^2)^2}
```

is respectively $-1,2$ there. Both slopes $dE/d\theta$ are positive, specifically $2,1$. Each crossing repeats $|n|$ times, giving signed flow $2n$. The fixed- $k$ signs are opposite by elimination, or by (3) and the repetitions.

In fact these are bridges of the entire gap. Throughout $J$, $`|Q_E|<7`$ using $16Xz^2/(X^2+z^2)^2\le4/X$. Roots therefore require $`|\sin\theta|<1/8`$, and the signs of $Q$ at the ends of the two such arcs are opposite on each arc. There $`|\cos\theta|>49/50`$, so $`z<1/100`$ or $`z>99/100`$. The correction to $2\cos\theta$ in $Q_\theta$ is

```math
 z\sin\theta\,[-3-1/X+8X^2/(X^2+z^2)^2].
```

Its modulus is at most $`(3+1/0.99+8/0.99^2)/8<2(49/50)`$. Thus each arc has just one root for each $E$. The displayed formula for $Q_E$ gives strictly negative sign for $`z<1/100`$ and strictly positive for $`z>99/100`$, using $0.99\le X\le1.01$. This proves monotone passage across $J$, which contains the closed Bloch gap in its interior.

All Schur eliminations are nonsingular at these solutions. Inactive rows have zero nonlinear derivative from the second term in the field equation there, since the active step is flat and the other steps vanish locally. The first-row norm equation solves for the positive real $\alpha_1$ after phase fixing, and both scalar derivatives in (15) are nonzero. This proves regularity. Compactness from Theorem 1 prevents additional half-line solutions from appearing in the window under sufficiently small perturbations. For strips this persistence is uniform in length. Indeed, for approximate solutions with small residual in the window, elimination of the paired orbitals has a uniform inverse bound from $1-E\ge0.99$, bounded $T$, and the strict Schur margin, even with the coefficients evaluated at the approximate profile. The same is true for the $q$ block. Thus all but the left dimer have norm tending to zero as the residual tends to zero. The implicit inverses near the two dimer branches are bounded independently of length by the same block estimates. The contraction argument used for finite strips above gives the assertion. Small perturbations may couple all five orbitals.

For each pair the change in (14) is invisible on every homogeneous state. Even the whole interior law can be held fixed if terminations may vary. Keep $\lambda=1$ in the bulk and omit just its first-row energy summand at the wall to obtain the zero-flow answer by the same elimination. Conversely the unmodified cut gives $2n$. This last comparison does not rely on access only to homogeneous bulk probes. These are obstructions to a universal bulk-only predictor of **ordinary** flow or existence over such terminations. They do not contradict (2), whose oriented degree vanishes for both.

### A coexistence check

One can put the persistent bridges just proved in a system with genuine compact bulk solutions at their crossing energy. For example adjoin an independent scalar orbital $f$ with onsite energy density $6|f|^2-6|f|^4$. Its stationary frequency on an occupied site is $6-12|f|^2$. Two sites at squared amplitude $1/2$ each give an exact full-power zero in the infinite two-dimensional bulk, and two occupied rows give full-line fiber examples. The specified Bloch line with $f=0$ remains locally isolated because the derivative in $f$ there is $6-E$. A pure $f$ wave at $w=1$ has frequency $-6$. Mixed plane waves are not assumed absent. Along the old dimer branches the new derivative block is also $6-E$. The old branches therefore persist even under sufficiently small couplings, by their uniformly invertible constrained derivatives. The global exclusion test now fails and no assertion about the **total** count or a gap of all other stationary solutions follows. This illustrates the local version of the criterion.

## 4. Relation to the proposal, sources and verification

The target is [Physics Commons PC-5030](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5030), in the [Physics Commons catalogue](https://doi.org/10.5281/zenodo.25305117). I use the supplied statement, which does not prescribe a unique continuation of bulk density to a strip norm or a unique perturbation class. The comparison is to that statement and its cited research, without assuming further requirements from a separate proposal issue.

* K. Sone et al., [Nonlinearity-induced topological phase transition characterized by the nonlinear Chern number](https://doi.org/10.1038/s41567-024-02451-x), also [arXiv:2307.16827](https://arxiv.org/abs/2307.16827). The exact Bloch substitution, weak regime, continuum analysis and anomalous lattice modes are prior work. In particular the preprint supplement, Eqs. S81–S89, already constructs compact endpoint modes. The published paper also describes a semi-infinite lattice correspondence using edge amplitude, beyond the preprint's continuum discussion. I impose decay to zero and specify which power stays fixed. The new conclusions relative to these observations include (10) for every profile and width, the fixed-power count and multiplicity, perturbative removability versus persistence, and the explicit coexisting bulk and edge profiles. They do not refute results using a nonzero asymptotic density or a different normalization.
* K. Sone et al., [Transition from the topological to the chaotic in the nonlinear Su–Schrieffer–Heeger model](https://doi.org/10.1038/s41467-024-55237-3), Methods, Eqs. 22–28. The rotated equations and the spatial map approach are prior work. Here the square of the operator at a solution enforces the possible zero momenta, and the power sum and real constrained derivatives test solutions without assuming the dispersion of all modes. There is no need to infer a stationary crossing from chaos or dynamics.
* S. Wong, T. A. Loring and A. Cerjan, [Probing topology in nonlinear topological materials using numerical K-theory](https://doi.org/10.1103/PhysRevB.108.195142), also [arXiv:2307.08374](https://arxiv.org/abs/2307.08374), especially Eqs. 9–13. Localizer stability under control of the total change of a state-dependent operator is a different statement from continuation of its normalized self-consistent eigenpairs. Section 3 preserves all homogeneous-state operator data in the pair while changing that latter problem. It leaves localizer stability for a given operator intact.

The constructive answer is conditional for general models. A bulk-only classification of ordinary flow from the specified stationary Bloch data is ruled out in the stated generality. The degree theorem treats local, asymptotically periodic fibers with a gapped vacuum and the specified compactness test. It gives no global count in an unrestricted continuum of bulk solitons. The exact Kerr classification is for robust midgap passage at noncritical bare mass, with explicit whole-gap cases. It does not classify all singular continuations away from zero, all terminations, disorder destroying the edge momentum, or the flow of boundary excess on extended backgrounds at fixed mean density.

### Reproducing the finite checks

Run the accompanying standard-library verifier in the deliverable directory with

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -S -B verify_all.py
~~~

The script uses integer interval endpoints on a $10^{-28}$ grid in the tail recurrence and exact fractions elsewhere. It certifies the covering inequalities in the three-root example, the coexistence brackets, signs, gap margins, and the dimer bounds, including three negative controls. The separate text log is captured standard output. The functional analysis and continuation arguments require mathematical review. They are outside the scope of the finite verifier.

