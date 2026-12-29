# Detecting phase multiplicity by local rotations in a Wilson volume limit

**PC-13597 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

Fix one of the mixed four-dimensional Wilson limits. We recover its **entire matrix of phase covariances** by two-sided inequalities on separated correlations in bounded regions. The positive index of a single Hermitian form on words in an arbitrarily small ball counts the excess phases, with infinity allowed. The form uses the ordinary reflection Gram matrix and six tilted copies at one fixed angle. In particular a failure of clustering has a strict finite witness inside every such window. This uses a coercive inequality for three Euclidean rotation derivatives, even when the positive energies accumulate at zero. A second version uses three fixed stress fluxes. For each strict word a sequence of local norm ratios either stays at most one or grows at least quadratically in filter order.

We also give explicit filters. For strictly ordered words the two bounds converge with width $O(n^{-2})$ using $O(n)$ shifts in a fixed interval and a shrinking tilt. For the stress trace, two sets of axial samples in $[1,2]$ suffice and the width is $o(n^{-6})$ for each fixed hierarchy, with an explicit uniform $O(n^{-6})$ bound. The resulting worst-case error of order $(\log(1/\delta))^{-6}$ under absolute noise $\delta$ is optimal in a larger class of positive conserved tensor two-point functions, even given every component throughout the annulus.

Whether the local form has a positive direction for the Wilson hierarchy remains open. In particular we prove neither that the excess index vanishes nor that it is positive. Sections 2–4 and 8 contain the local criterion. Sections 5–7 give the quantitative tests and their limitations.

## 1. Data and conventions

Take the UV limit at fixed physical volume and then the specified volume refinement. Write $S$ for the full table, $S_x$ for its phases, $X$ for their compact metric space, and $\nu$ for the full-support probability. Use the same labels, normalization and refinement throughout. A word is a finite list of insertions at distinct sites, and finite complex linear combinations are allowed. The empty word is $1$. In a positive word every time coordinate is strictly positive. Strict order will mean that the times are also pairwise different, sorted increasingly after permutation. Write $\tau_t$ for a time translation and $\Theta$ for the antilinear OS reflection, including the field adjoint and reversal. The trace of the stress tensor will be denoted by $Z$.

For any list $A_1,\ldots,A_m$ of positive words put

$$
 \begin{aligned}
 a_j &= S(A_j),\qquad b_j(x)=S_x(A_j)-a_j,\\
 V_{jk}&=\int_X \overline{b_j(x)} b_k(x)\,d\nu(x),\\
 G_{jk}(A)&= S((\Theta A_j)A_k)-\overline{a_j}a_k .
 \end{aligned}                                                    \tag{1}
$$

Each product in the last line is between opposite open half-spaces. There is no prescription of values on diagonals. All matrix inequalities use the Hermitian order, and inner products are linear on the right. The scalar version uses the same letters.

### Inputs from the construction

We use the following content of the Wilson construction. For precision, the links here refer to the [November existence interface](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/Existence.lean#L20-L46). The argument needs only the stated properties of **one** hierarchy. We name time coordinate 0, relabeling the last coordinate of the formal conventions.

* The separated kernels are smooth, symmetric under simultaneous permutations and continuous in the character at each configuration. Their barycenter is $S$. The measure has full support and the readings of whole words separate the characters. See [Reconstructed](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/CorrelationHierarchy.lean#L117-L143) and [ObservablePhases.Law](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/Phases.lean#L40-L49).
* In each phase the ordered Euclidean functions are the imaginary-time values of the Wightman functions with joint tempered boundary, spectrum in the forward cone, local commutativity and a unique vacuum. There is a common adjoint. The [field axioms](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/Wightman.lean#L226-L277) apply to every phase, and [AdjointOn](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/LatticeFields.lean) supplies reflected tokens. The joint boundary readings on a fixed Schwartz test are continuous in the phase. See [VacuumReconstruction](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/VacuumReconstruction.lean#L89-L149). We explain the use of these data below.
* Orthogonal transformations act simultaneously on positions and finite-grade labels, with the same action in every phase. The local rotation Ward identity specifies the infinitesimal label action by stress flux. The symmetric stress tensor continues to a Hermitian conserved Lorentz tensor. See [StressWardLaws](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/StressTensor.lean#L57-L91) and [ContinuedStress](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/VacuumReconstruction.lean#L35-L65).

Equivalent inputs for the October construction can be located in [Selection.Certificate and the compression algebra](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L43-L148), [Rotation.Laws](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Stress.lean#L22-L48) and [EveryPhase.all_characters](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Extension.lean#L51-L87). In particular the continuous characters there are determined by their values on the generating compressed words. The phase chamber maps are onto and [intertwine the spectral projections](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/BOUNDARY/Core.lean#L198-L213). No identification between the two releases' limits is used.

### Relation to earlier results

The [assessment, §§5–7](https://alexisdpc.github.io/yang-mills/references/assessment-1-2026-11-10.pdf) explains the limits and why clustering forces phase agreement. [One phase or many?, §§3–4](https://zenodo.org/records/24614275) relates this to the heat-invariant subspace and singles out the trace pair as a marker of dimension-four one-point dependence. The [mixed-to-vacuum transfer paper, §8 and appendices](https://github.com/rgbeast/ym-e10/blob/main/selection.tex) gives the strict-word representation and inverse-square estimate used below. We include the relevant arguments. Those facts and the phase variance identity are background. Our approach obtains a **lower** certificate for the invariant contribution from local data, then recovers the index and gives quantitative recovery bounds. We never assume an infrared cutoff on the non-vacuum spectrum.

## 2. The phase Hilbert spaces

In one phase suppress $x$. Denote the positive-word vector by $[A]$, the vacuum by $\Omega$, and its orthogonal projection by $P_0$. For $t\ge0$ and spatial displacement $y$ use

$$
 T(t,y)=\exp(-t H+i y\cdot P),\qquad
 H\ge |P|,\qquad {\mathbf{1}}_{H=0}=P_0.
$$

These are statements about commuting spectral variables. Then

$$
 \langle[A],T(t,y)[B]\rangle=S_x((\Theta A)\tau_{(t,y)} B),
 \quad P_0[A]=S_x(A)\Omega.                                  \tag{2}
$$

Indeed, for strict words one can obtain (2) directly by Fourier transformation. Here are details to specify exactly which domain is used.

For fixed labels, the map from product Schwartz tests to the corresponding polynomial vectors extends to joint Schwartz tests. Its squared norm is the joint boundary distribution on the reversed adjoint test tensored with the test itself. Continuity and density of sums of products give the extension. With the sign convention $e^{i(p^0 t+\mathbf p\cdot y)}$, each suffix momentum $q_j=\sum_{k\ge j}p_k$ on the ket must be forward, by inserting the translation spectrum in the gaps. Equivalently, translating a suffix and testing its translation variable off the forward cone gives zero by the spectral theorem, first on product tests between polynomial vectors and then by density. A vacuum expectation also has total momentum zero.

For sites $(s_j,y_j)$ with $0<s_1<\cdots<s_l$ use the Fourier multiplier

$$
 \prod_{j=1}^l \chi(q_j)
 \exp\!\left(-\sum_{j=1}^l(s_j-s_{j-1})q_j^0+
                  i\sum_{j=1}^l y_j\cdot\mathbf p_j\right),\qquad s_0=0,                 \tag{3}
$$

where $\chi$ is smooth, equals one in a neighborhood of the forward cone and vanishes for $q^0<|\mathbf q|/2-2$, with bounded derivatives. Such a cutoff follows by smoothing a step in $q^0-\sqrt{1+|\mathbf q|^2}/2$. This is Schwartz, also after fixed site derivatives, uniformly on compact strict configurations. In a pairing the bra cutoffs use negatives of prefixes, hence are also one near the spectral support. The exponentials give precisely the imaginary-time gaps of the combined list. To see uniqueness of this continuation, Fourier transform the holomorphic time slices in their real arguments. The Cauchy–Riemann equations on any ordered height ray give multiplication by the exponential of minus the height-momentum pairing, first against compact momentum tests by the scalar integrating factor. The boundary fixes the initial distribution. Slice growth allows the distributional calculation, and forward support gives the exponentially damped inverse transform in differences at positive gaps. Total momentum zero removes the common translation variable. This proves the claimed pairing and inserting a translation gives (2). A time tie within a separated word follows by norm continuity, using the two diagonal and two crossed Gram entries for the approximating words. No singular cross pair occurs. The same spectral argument gives translation invariance, and the adjoint identity gives $S_x(\Theta A)=\overline{S_x(A)}$ after a time translation if needed.

We will use the following local symmetry. Let $R_i(u)$ act in the time and $i$-th spatial plane by

$$
 (t,y_i)\longmapsto(t\cos u-y_i\sin u,\ t\sin u+y_i\cos u)
$$

and act on **all labels** as prescribed by covariance. On a range where the rotated words stay positive, set $D_i[A]=\partial_u[R_i(u)A]|_0$. The action on each finite grade along this subgroup is smooth by the group law and its derivative at zero. A smooth Gram kernel gives Hilbert-space smoothness here. For example, differences of difference quotients have squared norm given by differences of averages of the mixed second derivative, and one iterates the argument. In this notation

$$
 \langle D_i[A],[B]\rangle=\langle[A],D_i[B]\rangle.            \tag{4}
$$

Only derivatives on displayed word curves are required.

For clarity, the sign in (4) follows because the time mirror $j$ takes the rotation generator $L$ to $jLj=-L$. On labels the same reflected-generator rule holds inside correlations. In the October conventions it follows directly from the signed and real rotation laws. One can also verify it from the November Ward identity. Conjugate its rotation flux at a single slot and reflect every site. The stress insertion acquires the two mirror signs (from the Wick factors and Hermiticity), the cutoff becomes $\chi\circ j$, and the vector $L(y-x_0)$ becomes $jLj(y'-jx_0)$. Thus the adjoint of the generator at that slot can be replaced, against arbitrary separated spectators, by the generator of $jLj$ on the adjoint label. This argument works in any presenting grade of that label. Differentiating simultaneous rotation invariance on the two halves now gives (4). It also applies with either half already rotated.

Finally, for arbitrary separated groups the large-translation limit in the mixed state is the integral of the product of phase readings. For time translations this follows from (2), strong heat convergence and Cauchy–Schwarz, with the two phase norms bounded by compactness. For a general sequence of displacement directions, rotate to the time axis, moving each fixed group into its required half-space by a bounded translation and subtracting the corresponding distance from the gap. Pass to a subsequence on which the rotations converge. In each phase the limiting word vectors exist by Gram continuity, so the heat argument still works. For domination along the sequence one may work directly with the **mixed** norms of the differences between rotated and limiting words. These tend to zero by smoothness and finite-dimensional label continuity, and bound the integrated pairing errors by Cauchy–Schwarz. This proves the same limit in every direction. In particular $V$ is the matrix of limiting connected reflected pairings. Full support and phase separation give clustering exactly when $V$ vanishes for all words.

## 3. A lower bound from six tilts

**Lemma 1 (rotation inequality).** For every finite positive word sum with vector $v$ in a phase,

$$
 \sum_{i=1}^3\|D_i v\|^2\ \ge\ \|(1-P_0)v\|^2.                \tag{5}
$$


**Proof.** Write $F(t,y)=\langle v,T(t,y)v\rangle$. Apply (4) to the second word translated by $(t,y)$, with $t>0$. Rotating the translation as well as the word gives

$$
 \langle D_i v,T v\rangle-\langle v,T D_i v\rangle
      =(-y_i\partial_t+t\partial_{y_i})F .
$$

Differentiate in $y_i$ at zero. The right side becomes
$\langle v,(H-tP_i^2)e^{-tH}v\rangle$. On the left it gives
$-2\operatorname{Im}\langle D_i v,P_i e^{-tH}v\rangle$. Derivatives of the translation operators here are bounded for $t>0$ by the cone. Integrate first over a compact subinterval and then over $0<t<\infty$. Put $U_i=P_i/H$ on positive energies and zero on the vacuum. The two multipliers integrated separately on the right are bounded by one, and the integral multiplier on the left is bounded in modulus by one. Thus by spectral dominated convergence

$$
 -2\sum_i\operatorname{Im}\langle D_i v,U_i v\rangle
 =3\|(1-P_0)v\|^2-\sum_i\|U_i v\|^2
 \ \ge\ 2\|(1-P_0)v\|^2 .
$$

Cauchy–Schwarz and $\sum U_i^2\le1-P_0$ prove (5), including the case of zero complement. The argument does not require a domain for an unbounded inverse Hamiltonian. $\square$

Fix $0<\theta<\pi/2$ and require the words to stay positive under each of the three tilts through all $|u|\le\theta$. Let $s=\sin\theta$ and set

$$
 \begin{aligned}
 D_\theta(A)&=\frac{\sum_{i=1}^3
       \big[G(R_i(\theta) A)+G(R_i(-\theta) A)-2G(A)\big]}{4s^2},\\
 L_\theta(A)&=G(A)-D_\theta(A).
 \end{aligned}                                                   \tag{6}
$$

The centering cancels in $D_\theta$ by covariance. A convenient fixed choice is $(\cos\theta,s)=(4/5,3/5)$, giving the coefficient $25/36$.

**Theorem 2 (finite certificate).** In the fixed Wilson limit,

$$
                  L_\theta(A)\ \preceq\ V\ \preceq\ G(A).       \tag{7}
$$

In particular $k$ positive eigenvalues on the left force at least $k+1$ phases.

**Proof.** Test on a linear combination, within one phase, and put $w(u)=[R_i(u)A]$. By (4), the kernel $\langle w(u),w(v)\rangle$ has equal partial derivatives, so on the square it depends only on $u+v$. Consequently $f(u)=\|w(u)\|^2$ satisfies

$$
 f''(u)=4\|w'(u)\|^2,\qquad f^{(4)}(u)=16\|w''(u)\|^2 .
$$

Convexity of $f''$ and the symmetric triangular integration weight imply

$$
 \|w(\theta)-w(-\theta)\|^2
 = f(\theta)+f(-\theta)-2 f(0)
 \ge 4\theta^2\|w'(0)\|^2 .
$$

Summing and using (5) and $s\le\theta$ controls the non-vacuum squared norm from above by the tilted differences. Integrate in the phases. The integral of that squared norm is $G-V$ by orthogonal projection in (2). This proves both inequalities. A positive subspace for the lower form injects into the mean-zero functions of $X$ by $A\mapsto b_A$, which proves the last assertion. $\square$

## 4. Exact recovery in a local window

Two features are important. First the **same** tilt is sufficient for all accuracies. Second one needs only a short interval of forward shifts of a given list. Define an admissible filter

$$
 pA=\sum_{j=1}^d c_j\tau_{t_j}A,\qquad
 0<t_j<h,\qquad \sum c_j=1.                                    \tag{8}
$$

Here $h>0$ is arbitrary. Each phase reading is unchanged.

**Theorem 3 (local recovery and index).** For each finite list as in Theorem 2 there are common filters (8) with

$$
 L_\theta(pA)\longrightarrow V,\qquad G(pA)\longrightarrow V . \tag{9}
$$

In particular for one word

$$
  V(A)=\sup_p L_\theta(pA)=\inf_p G(pA).                         \tag{10}
$$

For every ball $B$ centered at a positive point of the time axis and small enough for the tilt condition, the supremum of the positive indices of $L_\theta$ on lists in $B$ equals $|X|-1$ when $X$ is finite and is infinite otherwise. The same holds for lists whose sites are restricted to any dense subset of $B$. Thus all observations, including tilted copies and reflections, can be confined to a ball about the origin of arbitrarily small prescribed radius.

**Proof of recovery.** Take the finite tuple of vectors for all words and all seven orientations $R$, including the identity. Use squared norm equal to the sum of the phase-integrated squared norms. This construction can be made by completing the span of the vector sections in question, using (1)–(2) to define all pairings. No identification of individual phase Hilbert spaces is needed. Simultaneously shifting by $t$ before orientation gives a tuple $W(t)$, with entries

$$
      e^{-c_RtH+i t p_R\cdot P}[R A_l],
             \qquad (c_R,p_R)=R e_0 .
$$

Here $c_R>0$. This is real analytic on $t>0$. In fact the spectral multipliers extend boundedly where $c_R\operatorname{Re}t>|p_R|\,|\operatorname{Im}t|$, with norm-convergent local Taylor series on the intersection. For real $t\to\infty$, $W(t)$ converges in norm to the tuple of vacuum projections, identical across orientations for each word. This follows by dominated convergence using the unshifted diagonal Gram entries.

In the direct sum with one scalar coordinate, the closed span of $(W(t),1)$ for $0<t<h$ contains the limit at infinity. Indeed any continuous linear functional annihilating the span vanishes along the entire positive real axis by analytic uniqueness. Normalize the coefficients in approximations to the limit by their sum, which tends to one. This gives (8) simultaneously for every entry. The centered Gram matrices for all orientations approach $V$, proving (9) and (10).

**Proof of the index.** Choose a smaller concentric ball so that shifts (8) stay in $B$. We claim that any $k$ distinct phase evaluations on words in the smaller ball are linearly independent. A relation there extends to all separated configurations. To see this, start with positions in a small open coordinate box in the ball. Holding the three spatial coordinates of every site fixed, continue its ordered times jointly through the connected strict-order region by the tube identity. This works for each order, then for ties by continuity at separated configurations. For each other coordinate interchange it with time by a common orthogonal transformation of positions and labels. The label maps are onto and the relation is valid for all labels. Repeating the same argument successively frees every coordinate, including previously freed coordinates as spectators. This proves the extension.

A relation on all configurations annihilates products of the phase readings too. Translate the last group to infinity, use clustering in each of the finitely many phases, and iterate. These products and constants span all functions on the $k$ points, since for each pair a separating word exists and one can multiply affine functions interpolating one versus each of the others. The relation is zero. We can thus choose a finite list with readings of rank $k$ on these points. Subtracting the means loses at most one rank. Continuity and full support transfer rank at least $k-1$ to the Gram matrix $V$. Equation (9) transfers that many strictly positive eigenvalues to a finite local test, and Theorem 2 gives the converse. Finite strict positivity persists under small changes of the sites, proving the dense-set assertion. $\square$

A useful consequence is that clustering is equivalent to the **single fixed-angle** family $L_\theta\preceq0$ on that ball. In fact it suffices to test filtered versions of individual words by (10) and the continuation argument. A strict violation uses finitely many separated readings. Replace each reading by a compact smooth approximate identity on its separated configuration. A strict violation persists for a sufficiently narrow fixed choice. Each such test is an allowed Wilson limit since the projected tokens cover the labels. It persists first for all sufficiently large volumes along the refinement after UV removal, then at each such volume for sufficiently fine mesh. This last assertion gives no uniform mesh threshold and no converse from a violation at one regulator.

## 5. A prescribed sequence of tests with a rate

For $n\ge2$ use the polynomials

$$
 F_n(x)=\frac{1-T_n(2x-1)}{2n^2(1-x)},\qquad
 Q_n(x)=F_n(x)^7=\sum_{j=0}^{7(n-1)} q_j x^j,                  \tag{11}
$$

where $T_n(\cos u)=\cos(nu)$. These are shifted Fejér polynomials and their powers. In particular $F_n(1)=Q_n(1)=1$ and

$$
 0\le F_n(x)\le \min(1,[n^2(1-x)]^{-1})\quad(0\le x<1),
 \qquad \sum |q_j|\le 7^{7n}.                                \tag{12}
$$

Indeed $F_n((1+\cos u)/2)=|\sum_{j=0}^{n-1} e^{iju}/n|^2$. Its cosine expansion has nonnegative weights summing to one. The coefficient norm of $T_j(2x-1)$ is at most $7^j$ by the three-term recursion (the next norm is at most six times the last plus the preceding one). This proves (12). For related use of transfer polynomials to resolve smeared spectral densities see [Reconstruction of smeared spectral functions](https://doi.org/10.1093/ptep/ptaa044).

**Theorem 4.** For any fixed finite list of strict positive words and $a>0$, take

$$
 A^{(n)}=\sum_j q_j\tau_{aj/(14n)} A,\qquad
 \theta_n=2\arctan(1/(100n)).
$$

For all sufficiently large $n$, (7) on this list brackets the original $V$ with width $O_{A,a}(n^{-2})$ in operator norm. The zero shift is harmless, or one may translate the starting list a little. The times used range over less than $a/2$. Positions of the tilted points use rational sines and cosines. The number of pairings per matrix entry is $O(n^2)$.

**Low-energy input.** For a compact family of strict words with fixed labels and uniformly positive gaps, the phase vectors $v$ and their first derivatives along smooth bounded rotation arcs with these gaps satisfy, uniformly in the phase,

$$
  \langle v,{\mathbf{1}}_{0<H\le b}v\rangle\le C b^2.               \tag{13}
$$

We recall the locality argument of [the transfer paper, Appendix on the inverse-square estimate](https://github.com/rgbeast/ym-e10/blob/main/selection.tex), including the derivative case. The tests (3) and their differentiated versions range over bounded Schwartz sets with finitely many basis labels. Evaluation on the compact character space gives equicontinuity of the boundary distributions by uniform boundedness on Schwartz space. Write $v=B\Omega,\ w=B^*\Omega$ for such a joint test and its reversed adjoint, as vector notation only. Let $U$ denote real translations. Then

$$
 g(y)=\left.\frac1i\partial_t\big(
 \langle v,U(t,y)v\rangle-\langle w,U(-t,-y)w\rangle\big)\right|_{t=0}
$$

is uniformly integrable in space. In fact the undifferentiated difference is a commutator expectation by translation covariance. For $|y|=R\ge8$, smoothly cut each test argument before translation to radius $R/8$, leaving radius $R/16$ unchanged. The cut terms commute for $|t|<1$ by the spacelike cross separations. Product approximation with slot cutoffs extends this to joint tests. Discarded tails are $O(R^{-M})$ for every $M$ in any fixed Schwartz seminorms, even with one derivative. The polynomial cost of translating the tests in the finitely many needed seminorms is absorbed by increasing $M$. Bounded spatial regions are controlled directly.

Consequently the spatial projection of $E\,d\mu_v(E,p)$, for the joint spectral measure of $v$, has bounded density. Indeed its sum with the spatially reflected counterpart for $w$ is the positive measure with Fourier transform $g$, and Fourier inversion applies. On $0<E\le b$, one has $|p|\le b$ and $E^{-1}\le |p|^{-1}$ off the spatial origin, which has zero weighted measure. Integrating $|p|^{-1}$ over this ball proves (13).

**Complex filter estimate.** For $y>0,\ |u|\le1$ real, put $z(\alpha)=y(\cos\alpha-iu\sin\alpha)$ and $m=\min(y,1)$. For $|\alpha|\le\theta_n$,

$$
 \left|\partial_\alpha^j Q_n(e^{-z(\alpha)})\right|
 \le C(1+n^2m)^{-7+j/2},\qquad j=0,1 .                      \tag{14}
$$

To check it, enlarge the arc to complex disks of radius $1/[100(1+n\sqrt m)]$ about its points. There $|\alpha|\le 1/[20(1+n\sqrt m)]$, $|z-y|\le3y|\alpha|$ and $\operatorname{Re}z\ge y/2$. Along the segment from $y$ to $z$, the analytic angle $\phi=\arccos(2e^{-z}-1)$, real at $y$, has derivative $1/\sqrt{e^z-1}$ with the corresponding branch. Thus

$$
 |\operatorname{Im}\phi|\le 3y|\alpha|/\sqrt{e^{y/2}-1}
       \le C\sqrt m\,|\alpha|\le C/n.
$$

The cosine expansion bounds $F_n$ by a constant, while its quotient formula bounds it by $C/(n^2m)$ since $|1-e^{-z}|\ge1-e^{-y/2}$. Raising to the seventh power and using Cauchy's estimate on the indicated disks proves (14).

**Proof of Theorem 4.** In plane $i$ write $v(\alpha)=[R_i(\alpha)A]$. The filtered rotated vector is

$$
 Q_n\!\left(e^{-a(H\cos\alpha-iP_i\sin\alpha)/(14n)}\right)v(\alpha).
$$

Its vacuum part is constant. On the complement use (14) with $y=aE/(14n)$, $u=p_i/E$. Both terms in the differentiated product have squared multiplier bounded by
$C_a(1+\min(nE,n^2))^{-13}$. The differentiated vector therefore has squared norm $O_{A,a}(n^{-2})$ by (13) applied to $v$ and $v'$. Explicitly the first interval $E\le1/n$ costs $O(n^{-2})$, dyadic intervals starting at $2^k/n$ below $n$ cost at most $C 2^{(2-13)k}/n^2$, and $E\ge n$ uses the total norm. Spectral differentiation is justified by (14) or the bounded damped multipliers for each fixed $n$. Integrate the derivative from $-\theta_n$ to $\theta_n$ and use the squared-difference identity in Theorem 2. The ratio $\theta_n/\sin\theta_n$ is bounded, so $D_{\theta_n}(A^{(n)})=O_{A,a}(n^{-2})$, first on diagonal entries and then by positivity on the finite matrix. $\square$

For example, with absolute entrywise error at most $\delta$ in the **unfiltered centered Gram entries**, the upper bound changes by at most $7^{14n}\delta$ per entry, and the lower by at most $(1+3/\sin^2\theta_n)7^{14n}\delta$. This explains why small geometric windows need not give well-conditioned tests. At exact data the observed width in (7) requires no estimate of the constant in (13).

## 6. The trace has a stronger bound

Measure distance in any one fixed unit. Let $K(r)$ and $J(r)$ be the mixed connected axial two-point functions, respectively of the stress trace $Z$ and the time-time component $T_{00}$, at separation $r>0$. Subtract products of **mixed** means. Adding a fixed multiple of the unit to a field does not affect these quantities. Put $v_Z=\operatorname{Var}_\nu S_x(Z)$. We use a real stress, so its one-point readings are real. The time-time component and trace are even under the time mirror. In the convention with Minkowski metric $+---$ the continued time-time component is unchanged and the spatial diagonal components change sign, so the Lorentz trace reads the Euclidean trace.

### Spectral estimate

With a choice of overall shell normalization absorbed into the positive measure $\rho$,

$$
 \begin{aligned}
 D_s(r)&=\int_{\sqrt{s}}^\infty e^{-rE}\sqrt{E^2-s}\,dE,\\
 K(r)&=v_Z+\int_{s>0} D_s(r)\,d\rho(s),\\
 J(r)&\ge\int_{s>0}\frac{d\rho(s)}{9s^2}
       \int_{\sqrt s}^\infty e^{-rE}(E^2-s)^{5/2}\,dE .
 \end{aligned}                                                    \tag{15}
$$

Here $s$ denotes squared invariant mass. We give the justification, including the null cone. For context see the [stress tensor spectral decomposition](https://arxiv.org/abs/2012.08538).

Remove each phase vacuum line. The two-point spectral matrix of $T_{\mu\nu}$ and its trace is a positive matrix of measures by Wightman positivity and the spectral theorem (equivalently, Fourier positivity of a tempered two-point distribution). One can use the averaged boundary two-point function and remove the constant one-point products averaged over phases. Positivity then follows by integration on tests, covariance and conservation are linear, and there is no atom left at the origin. For the latter, test a Schwartz-smeared field with heat evolution and use dominated convergence on the phase norms, or decrease smooth momentum cutoffs equal to one at the origin to its indicator. The removed term in the mixed connected trace is exactly $v_Z$. Wick evaluation away from zero uses the exponential $e^{-rE}$ by the ordered tube. These spectral measures have at most polynomial growth.

The scalar trace measure away from the momentum origin is Lorentz invariant. Disintegrating into positive mass shells and the punctured null cone gives the invariant measure $d^3p/(4\pi E)$ on each shell, hence $D_s$ on the time axis. This uses uniqueness up to scale of invariant measure on each transitive orbit. More explicitly, disintegrate after multiplying by a positive integrable weight, and divide it back out on the fibers. Invariance of the resulting conditional measures holds simultaneously for a countable dense subgroup by uniqueness of disintegration and extends on compactly supported continuous tests. The orbit label is $s$, including $s=0$.

By matrix positivity the tensor–trace cross measure has a density $B_{\mu\nu}(p)$ relative to the scalar measure. It is covariant, conserved and has metric contraction one. These statements hold on almost every shell, where the covariant density can be taken equivariant everywhere. Indeed for each group element covariance holds almost everywhere. Use a countable dense subgroup and local $L^1$ continuity of translations to get this for every element on the same good shells. Pull the density back to the Lorentz group along $g\mapsto g p_*$ for a reference momentum and undo the tensor action of $g$. The resulting function is left-translation invariant almost everywhere, hence constant almost everywhere by Haar integration and Fubini. Right translation by each stabilizer element forces this constant to be stabilizer invariant.

At rest, spatial rotations and conservation force

$$
 B_{\mu\nu}(p)=\tfrac13(\eta_{\mu\nu}-p_\mu p_\nu/s).
$$

On a nonzero null orbit conservation confines a symmetric contravariant tensor to the symmetric square of $p^\perp$. In a basis $p,e_1,e_2$ there, transverse rotations leave only $pp$ and $e_1e_1+e_2e_2$. Null rotations sending $e_j$ to $e_j+b_j p$ exclude the second term. The first has zero trace, contradicting contraction one. Thus there is no null-shell trace weight. On $s>0$ the time-time diagonal measure dominates $|B_{00}|^2$ times the trace measure by the two-by-two positive minor, including any additional singular part on the diagonal. Since $|B_{00}|^2=|\mathbf p|^4/(9s^2)$, this proves (15). The phase-mean contribution to $J$ is nonnegative.

Write $d\lambda=s^{-2}d\rho$. For $0<s\le1$ use $2\le E\le3$ in the bound on $J(1)$. Since $3^{5/2}>9$ and $e^3<27$,

$$
 \lambda((0,1])\le 27J(1),\qquad
 g(E):=\int_{0<s\le E^2}\sqrt{E^2-s}\,d\rho(s)
 \le E^5\lambda((0,E^2])\quad(0<E\le1).                       \tag{16}
$$

In particular $g(E)=o(E^5)$, even without a mass gap. Integration gives the unconditional Wilson estimate

$$
 0\le K(r)-v_Z\le 3240 J(1)r^{-6}+e^{1-r}K(1)\quad(r\ge1),
 \qquad K(r)-v_Z=o(r^{-6}).                                  \tag{17}
$$

For the little-oh use dominated convergence after rescaling the low-energy integral by $r$. In the tail use $e^{-rE}\le e^{1-r}e^{-E}$ for $E\ge1$.

### An interval for the variance from axial data alone

**Theorem 5.** Use $q_j$ of (11), $r_j=3/2+j/(14n)$, $c=2/3$, and

$$
 U_n=\sum q_j K(r_j),\qquad W_n=\sum q_j K(c r_j),\qquad
 B_n=\tfrac{9U_n-4W_n}{5}.
$$

Both grids lie in $[1,2]$. Then

$$
 \boxed{\quad\max(0,B_n)\le v_Z\le U_n,\quad
 U_n-B_n\le\frac45
 \left[\frac{7}{6}\,27J(1)(42/n)^6+K(1)(42/n)^7\right].\quad}       \tag{18}
$$

In a fixed Wilson limit the untruncated width is $o(n^{-6})$.

**Proof.** The two sums on the nonconstant part integrate the nonnegative functions
$e^{-3dE/2}Q_n(e^{-dE/(14n)})$ against $g(E)dE$, with $d=1,c$. Moreover $c^2 D_s(cr)-D_s(r)$ is the Laplace transform of

$$
       \sqrt{(E^2-c^2s)_+}-\sqrt{(E^2-s)_+}\ \ge0 .
$$

Thus $c^2(W_n-v_Z)\ge U_n-v_Z\ge0$, even though the individual $q_j$ have signs. This proves the interval and $U_n-B_n\le4(W_n-v_Z)/5$.

For either $d$, (12) and $1-e^{-x}\ge\min(x,1)/2$ give the bound $\min(1,42/(nE))^7$ for the filter at $0<E\le1$, and $(42/n)^7$ for $E\ge1$. The high-energy part uses $3d/2\ge1$. For the low part use (16) and

$$
 \int_0^\infty E^5\min(1,b/E)^7\,dE=(1/6+1)b^6 .
$$

Rescaling $E$ by $1/n$ and using the vanishing low-mass tail of $\lambda$ gives the little-oh. $\square$

If every $K$ entry is given to absolute accuracy $\delta$, enlarge the upper endpoint by $7^{7n}\delta$ and decrease the raw lower endpoint by $(13/5)7^{7n}\delta$ before clipping at zero. In particular a strictly positive corrected lower endpoint excludes clustering. A zero trace variance would settle this one channel only.

## 7. Sharpness on positive spectral classes

The following limitations concern **two-point data**. They are not Wilson examples. They explain why the power of the logarithm in Theorem 5 cannot be improved by using the remaining tensor components and just positivity, covariance and conservation.

Consider the class of connected Hermitian symmetric conserved Lorentz tensor two-point functions with forward positive tempered spectral matrix, with an allowed constant covariance $\sigma\,\eta_{\mu\nu}\eta_{\rho\lambda}$, $\sigma\ge0$, at the origin of momentum space. Impose $J(1),K(1)\le1$. Observe all Wick-rotated components throughout $1\le |x|\le2$, with worst absolute error at most $\delta$ per component. The parameter is $v_Z=16\sigma$. Define risk as the supremum of absolute estimation error over the class and all such errors, minimized over estimators.

**Theorem 6.** As $\delta\downarrow0$ the risk is

$$
                       \asymp (\log(1/\delta))^{-6}.
$$

For the analogous scalar positive invariant spectral class with connected axial value bounded above by one at unit distance and target the constant term, the exponent is two.

**Upper bounds.** The tensor case is (18), since forming the trace costs at most $16\delta$ per reading. Take $n=\lfloor\log(1/\delta)/(14\log 7)\rfloor$ for small enough noise. The noise term is $O(\sqrt{\delta})$. For a scalar the representation also permits $s=0$ on the punctured cone. The mass measure of $[0,1]$ is bounded by $27$ using $2\le E\le3$ in $D_s(1)$. In (16) one now has $g(E)\le27 E$ below one. The identical filter and two-grid proof with $E$ in place of $E^5$ gives the scalar upper bound.

### A signed shell identity

For $b=0,4$ there exists a real finite signed measure $\lambda_b$ on $(0,\infty)$ with

$$
 \int D_s(r)\,d\lambda_b(s)= r^b(1-e^{-1/r})^9\quad(r>0).       \tag{19}
$$

Here finiteness means finite total variation on the entire mass axis.

To prove this, set $a_k=(-1)^k\binom9k$ and

$$
 f_b(E)=\sum_{k=0}^9 a_k\sum_{j=b+1}^\infty
       \frac{(-k)^j E^{j-b-1}}{j!(j-b-1)!},\qquad
 h_b(u)=f_b(\sqrt u).
$$

Termwise Laplace integration is absolutely convergent at every $r>0$, by the exponential series after integration. Since $\sum a_k k^j=0$ for $0\le j<9$, the Laplace transform is the right side of (19). At zero $h_b(u)=O(u^{(8-b)/2})$ with termwise differentiated expansions, hence $h_b(0)=h_b'(0)=0$ and $h_b''$ is locally integrable.

For $k>0$ the inner series is

$$
 (-1)^{b+1}(k/E)^{(b+1)/2}J_{b+1}(2\sqrt{kE}).
$$

This follows by the [Bessel series](https://dlmf.nist.gov/10.2#E2). The Bessel function and its first two derivatives with respect to its argument are bounded by one by the [integer-order integral](https://dlmf.nist.gov/10.9#E2). Thus at infinity $h_b'\to0$ and

$$
 |h_b''(u)|\le C u^{-(b+1)/4-3/2}.
$$

Indeed the Bessel argument is $2\sqrt{k}u^{1/4}$ and two derivatives cost at least $u^{-3/2}$. In particular $\int h_b''=0$ and $\int\sqrt u\,|h_b''(u)|\,du<\infty$.

Define

$$
 d\lambda_b(s)=\frac2\pi\left(\int_0^s\frac{h_b''(u)}{\sqrt{s-u}}\,du\right)ds .
$$

Subtract $s^{-1/2}\int_0^\infty h_b''(u)\,du=0$ in parentheses. For fixed $u$, the $L^1(ds)$ norm of
${\mathbf{1}}_{s>u}(s-u)^{-1/2}-s^{-1/2}$ is $4\sqrt u$, by separate integration below and above $u$. This proves finite variation. Local Fubini and the beta integral

$$
 \int_u^v (v-s)^{1/2}(s-u)^{-1/2}\,ds=\pi(v-u)/2
$$

give $\int_{s<v}\sqrt{v-s}\,d\lambda_b(s)=h_b(v)$. Setting $v=E^2$ and taking the Laplace transform proves (19), with global Fubini justified by $D_s(r)\le r^{-2}$.

Push $\lambda_b$ forward by $s\mapsto s/N^2$, obtaining $\lambda_{b,N}$. From the shell scaling,

$$
 L_{b,N}(r)=\int D_s(r)d\lambda_{b,N}(s)
   =N^{-2-b}r^b(1-e^{-N/r})^9 .                               \tag{20}
$$

In the scalar case split this measure into its positive and negative parts and add the independent constant covariance $N^{-2}$ to the negative side. The difference on the observed annulus is $O(N^{-2}e^{-N/2})$ while the constants differ by $N^{-2}$. A single positive normalization independent of $N$ enforces the size bound.

### Making the tensor difference a pure constant

Let $\Pi_{ab}=\delta_{ab}\Delta-\partial_a\partial_b$ and define

$$
 A_{ab,cd}=\Pi_{ab}\Pi_{cd},\qquad
 B_{ab,cd}=(\Pi_{ac}\Pi_{bd}+\Pi_{ad}\Pi_{bc})/2 .
$$

Both $A D_s$ and $B D_s$ are Wick rotations, away from zero, of positive conserved tensor spectral matrices. Indeed the on-shell tensor $p_\mu p_\nu-s\eta_{\mu\nu}$ is positive semidefinite by the rest frame and conserved by contraction. Its outer square and its symmetrized tensor product are positive on symmetric tests. Wick substitution in this polynomial gives $\Pi$ up to an overall sign per pair and the time-index factors, so the two products give the operators displayed. Equivalently on $e^{-Et+i p\cdot y}$, $\Delta=s$, and $\Pi_{00}=-|\mathbf p|^2,\ \Pi_{0i}=iEp_i,\ \Pi_{ij}=s\delta_{ij}+p_i p_j$, the continued components for a consistent spatial Fourier sign. The Fourier matrices are tempered for any finite mass measure because their growth is bounded by a constant times $E^4$ on a shell. Derivatives through order four under the integral on a compact annulus are justified by the same bound in a rotated time frame, or by differentiating the radial integral.

Write $I=\delta_{ab}\delta_{cd}$, $C=\delta_{ac}\delta_{bd}+\delta_{ad}\delta_{bc}$. Direct differentiation in four dimensions gives

$$
 A|x|^4=104 I+8 C,\qquad B|x|^4=8 I+56 C,\qquad
 (7A-B)|x|^4=720 I.                                           \tag{21}
$$

For instance $\Delta |x|^4=24|x|^2$, and the fourth derivative gives $8(I+C)$. In particular neither tensor structure alone has the required constant metric form.

Use the positive measures $7\lambda_{4,N}^+$ for $A$ and $\lambda_{4,N}^-$ for $B$ in the first model. Interchange plus and minus in the second and add $720N^{-6}I$ to its Euclidean covariance. This is a scalar random multiple of the metric in Lorentz signature. Their difference is

$$
          (7A-B)L_{4,N}(|x|)-720N^{-6}I .
$$

On the whole annulus (20)–(21) bound every component by $C_0 N^{-2}e^{-N/2}$, since at most four derivatives fall on exponentials. The trace constants differ by $11520N^{-6}$. Total variation is bounded independently of $N$, so the values at one are bounded by integrating a constant times $E^5e^{-E}$ and adding the bounded constant covariance. Rescale both models by the same fixed positive factor to meet the normalization.

In each case take $N=\lceil4\log(1/\delta)\rceil$ for small enough $\delta$. The midpoint data lie within the allowed error of both models. Any estimator incurs at least half the target difference on one of them, proving both lower bounds. $\square$

These comparison examples are also compatible with locality of two-point commutators, since each shell commutator and its derivatives vanish at spacelike separation. No claim is made that these tensors implement translations on a field algebra or satisfy the Wilson hierarchy's higher Ward and short-distance laws. The paired models vary with $N$, consistent with the fixed-hierarchy little-oh in (17)–(18).

## 8. A local stress-flux alternative with a fixed cutoff

There is a second way to use (5) that avoids transforming unknown field labels. Take **any** nonempty open ball $B_0$ with closure in a larger bounded open ball $B_1$ whose closure lies at positive times. Fix one real $\chi\in C_c^\infty(B_1)$ equal to one on a neighborhood of $\overline B_0$. For each $i=1,2,3$ let $L_i$ be the skew matrix of the rotation in §2. Define the following three smeared insertions, the same for every word in $B_0$,

$$
 Y_i=-\sum_{a,b=0}^3\int
          (\partial_a\chi)(y)(L_i y)_b T_{ab}(y)\,d^4 y,\qquad
 M_{jk}(A)=\sum_{i=1}^3 S\big(\Theta(Y_i A_j)\,Y_i A_k\big).       \tag{22}
$$

Only the joint readings in (22) are used. The supports of the two differentiated cutoffs are separated by reflection, and each avoids every insertion on its own side. In particular no product of two stress tensors on the same shell occurs.

**Theorem 7.** For words in $B_0$,

$$
                   G(A)-M(A)\preceq V\preceq G(A).              \tag{23}
$$

For lists satisfying the tilt condition, $M(A)\preceq D_\theta(A)$. The following statements are equivalent on the chosen refinement.

1. The full state clusters.
2. $G(A)\preceq M(A)$ for all lists in $B_0$.
3. There is **some finite** $C\ge0$ with $G(A)\preceq C M(A)$ for all such lists.

Moreover for every fixed $C\ge1$, $G-C M$ has the same supremal positive index as in Theorem 3. If clustering fails there are centered linear combinations of words in $B_0$ of unit OS norm for which all three flux norms tend to zero.

**Proof.** First use a separate cutoff $\chi_j$ around each site $x_j$ of a word $A$, inside $B_0$, missing the other sites. In the $j$-th integral split
$L_i y=L_i(y-x_j)+L_i x_j$. The first term gives the infinitesimal action on the $j$-th label by the rotation Ward identity. The second gives the positional derivative $(L_i x_j)\cdot\nabla_j$ by the translation identity, with the same minus sign on the flux. This holds with arbitrary negative-time spectators. The sum of these cutoffs can be replaced by $\chi$. In fact $\chi-\sum_j\chi_j$ vanishes near every site, so adding it to the first single-site cutoff preserves its Ward window and changes neither action. For the empty word, the one-stress expectation is constant and proportional to $\delta_{ab}$ by covariance, giving zero after integration. To check the empty-word vector against nonempty spectators, add $\chi$ to a window around any spectator and use the same difference argument.

This proves $[Y_i A]=D_i[A]$ in the OS span completion in each phase, since the integral is a norm limit of separated Riemann sums, and testing against all reflected words identifies it. It has zero phase mean by rotation invariance. In particular $M$ is independent of the allowed cutoff. One can integrate these identities over phases without assuming uniform bounds on point derivatives. Indeed the same Riemann sums converge in the mixed norm by smoothness on compact separated sets. By the barycenter identity they are Cauchy in integrated squared norm. A subsequence with summable successive norm differences converges in almost every phase to the individual norm limit, so the mixed norm squared equals the integral of the phase norm squares. Lemma 1 and the triangular-weight inequality of Theorem 2 prove the bounds.

If the state clusters, $V=0$ gives assertion 2. Assertion 2 implies 3. To prove the converse and the index statement, repeat the proof of (9) using, for each word with $v=[A]$, the tuple

$$
 e^{-tH}v,\qquad e^{-tH}D_i v+i t P_i e^{-tH}v\quad(1\le i\le3).
                                                                    \tag{24}
$$

The last entries are the derivatives of the rotated translated word, with the translation rotated too. Each entry is analytic at real $t>0$, since $P_i/H$ is bounded off zero with zero extension and $tH e^{-tH}$ is locally bounded on the complex right half-plane. Their integrated norms at the starting word are controlled by (1) and (22). The last three entries tend to zero in integrated norm by spectral dominated convergence, using $P_0 D_i v=0$ and $tE e^{-tE}\le1$. For small $t$ all shifted words stay in $B_0$. Only for these shifts is the fixed cutoff used. The closed-span argument gives a single sequence of filters with $G(pA)\to V$ and $M(pA)\to0$ in this ball. Assertion 3 therefore forces zero phase variance there. The independence proof of §4 works on any open box inside $B_0$. It gives clustering and the claimed index for $C\ge1$, using $G-CM\preceq V$ for the upper bound. In case of failure take a word of positive phase variance, filter, subtract its mixed mean and divide by its centered norm. The empty word has zero flux vector, proving the last assertion. $\square$

**Corollary 8 (word-by-word dichotomy).** Fix just one strict word $A$ in $B_0$. Choose $a>0$ so that all its translates through $a/2$ stay there. For the prescribed $A^{(n)}$ in Theorem 4 form the scalar ratio

$$
    R_n(A)=\frac{G(A^{(n)})}{M(A^{(n)})},
    \qquad 0/0:=0,\quad u/0:=+\infty\quad (u>0).
$$

If $V(A)=0$, then $R_n(A)\le1$ for every $n$. If $V(A)>0$, then $R_n(A)\ge c_A n^2$ eventually, for some $c_A>0$. Indeed (23) and invariance of the phase readings give the first bound and $G(A^{(n)})\ge V(A)$. Theorem 4 bounds $M(A^{(n)})$ from above by $O_{A,a}(n^{-2})$, proving the second. Thus

$$
 \boxed{\quad S\text{ clusters}\quad\Longleftrightarrow\quad
 \forall A,\quad\liminf_{n\to\infty} n^{-2} R_n(A)=0 .\quad}        \tag{25}
$$

Here one may use just strict words with sites in a countable dense subset of the ball and labels from chosen bases of the finite grades. Indeed if all their variances vanish then every phase agrees on them by continuity in the character and full support. Multilinearity, continuity in the sites and the continuation proof in §4 give agreement everywhere. There is no uniformity in $A$ in (25). Even the subsequence realizing the lower limit may depend on the word. The order $n$ controls only the signed translations of a fixed word, so its arity never grows.

**A sufficient bound directly on Wilson tests.** Fix the two balls and the one cutoff. It suffices to bound the squared centered reflection norm by a finite constant times the sum in (22) on all finite sums of compact smooth word tests in $B_0$ away from collisions. In particular it suffices that for each such fixed sum the iterated upper limit of the real part of the difference $G-CM$ evaluated on the prescribed lattice representatives be nonpositive, with one $C$ independent of the sum. The UV limit is innermost. Expand all products first, using the projected tokens of the stress and the reflected labels. Every resulting joint test is compact and separated, and products of means converge separately. Hence this bound passes to $S$, and ordinary mollification then gives assertion 3. A vanishing additive error for each fixed test is allowed. Alternatively one may take the two regulator limits and then mollification limits separately for the numerator and denominator in (25), before taking their ratio. This avoids a uniform constant and does not divide by a potentially vanishing finite-regulator quantity.

## 9. What remains open

These results provide a two-sided local determination of phase covariance and a single-cutoff stress inequality to target. The missing step is a finite uniform constant in Theorem 7 for the Wilson hierarchy, or one strictly positive lower certificate for that hierarchy. The explicit trace bounds also permit zero variance and positive variance. Neither the spectral comparison examples nor the verifier's finite test data decide which occurs. All conclusions concern the original fixed refinement.
