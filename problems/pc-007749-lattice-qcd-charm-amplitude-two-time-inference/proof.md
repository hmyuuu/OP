# Two Euclidean time separations for a resonant final state and a charm cut

**Physics Commons PC-007749 · Partial Result · 30 December 2026**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result in brief

The on-shell intermediate state after the weak vertex and the outgoing $K\pi$ state require two distinct limiting operations. This paper studies how much of their joint complex response can be certified from a finite array of Euclidean correlators. It gives a sharp result for a specified information class. It does **not** evaluate QCD matrix elements.

1. With a stable kaon as one external leg, reduce the pion after both vertices. The ordering containing the charm cut becomes a matrix element of two causal functions of transfer matrices with the electromagnetic current between them. The angular projection can be done before inversion. A higher-order outgoing average gives a conditional $O(\eta^h/\epsilon)$ error for this step.
2. At fixed regulators and with bounded insertions, a **single finite semidefinite feasibility problem** gives the exact joint range of rational transfer responses for the stated data model. No positivity of the transition density is needed. A nonzero-data example exhibits a disk that crosses the interference sign boundary, with both extremizers realized.
3. For any downward closed sampling pattern, we characterize the exact worst-case radius for one ordering. With two unresolved interior poles the radius tends to $3\sqrt{3}/8$ in units of the product norm bound, even given all separate endpoint moments. The attaining construction can be coherent over an entire dilepton bin.
4. For the rational pole kernels we reduce the sampling dependence, up to explicit factors, to one finite scalar optimization with geometric input vectors. At equal conformal radii $r$, all separations $m+n\le N$ give error of order $[1+(N+1)(1-r)]r^{N+1}$. There is a polynomial factor beyond the one-variable exponential. The result yields necessary and sufficient **bounds** on array depths for four illustrative physical-scale bins.
5. Even with every time pair available, the exact consistency criterion under a specified deterministic error model is that the narrower dimensionless energy width times the log inverse noise diverge. A second example bounds the all-times error required to conceal an interference sign.

Sections 1–2 specify the connection to field theory and its hypotheses. Sections 3–9 are results in a transfer-operator class. A lower bound in this larger class identifies information missing from a particular use of Euclidean data. It is not a lower bound against every QCD method.

## 1. What is to be reconstructed?

Use QCD without dynamical weak decay or photons for state evolution. Suppress the overall electroweak normalization, spinor contraction and photon propagator consistently. In one fixed scheme $R$ at scale $\mu$ take, for example, $P_L=(1-\gamma_5)/2$ and

$$
 Q_1=(\bar s_i\gamma_\alpha P_L c_j)(\bar c_j\gamma^\alpha P_L b_i),\qquad
 Q_2=(\bar s_i\gamma_\alpha P_L c_i)(\bar c_j\gamma^\alpha P_L b_j),\qquad
 W_c=\sum_{d=1,2} C_d^R Q_d^R .
$$

Use the flavor orientation containing a decaying $b$. The current $J^\mu=\sum_f e_f\bar f\gamma^\mu f$ has charges in positron units. A choice of only the charm-connected contraction would be a further approximation. Color indices are $i,j$. A continuum implementation must also specify evanescent operators and mixing. Define the sign by

$$
 H^\mu_R=i\int d^4x\,e^{iqx}
 \langle K\pi,\mathrm{out}|T J^\mu(x) W_c(0)|B\rangle_R .
$$

Here $R$ on the product includes a prescription at coincidence. Work with $g=(+---)$, $P=p_K+p_\pi$, $s=P^2$, $u=q^2$, $q=p_B-P$, $E_f=P^0$. One can contract a transverse component at a time. For spinless decay products form
$\int d\Omega_\ast\,Y_{1m}^*(\Omega_\ast) H^\mu_R$
with kaon direction in the pair rest frame and a fixed axis convention. This projects the full two-hadron amplitude. It introduces neither a stable $K^*$ nor a real production phase. Use the same polarization, boost convention and angular basis for the local terms.

### Two orderings

Let $H_f$ be the Hamiltonian in the sector with momentum $\mathbf P$ and final flavor. Let $H_+$ be in the sector after $W_c$ with momentum $\mathbf p_B$, and $H_-$ after $J$ with momentum $\mathbf P$ and bottom flavor. Use the momentum components of the insertions selected by these sectors. With the spectral abbreviation $R_\gamma(H,E)=(H-E-i\gamma)^{-1}$, the state to test against the out bra is

$$
 |X_\epsilon\rangle =
 J R_\epsilon(H_+,E_B) W_c|B\rangle
 + W_c R_\epsilon(H_-,E_f) J|B\rangle
 + |\mathrm{ct}_R\rangle .                                      \tag{1}
$$

Indeed, for positive time $t$ the phase is $\exp[-i(E_n-E_f-q^0)t]$. For negative time write $t=-t'$ with $t'>0$. The phase is $\exp[-i(E_n-E_B+q^0)t']$. Multiplying each by $i e^{-\epsilon |t|}$ and integrating gives (1). In particular both signs are causal. In this convention $\operatorname{Im}(x-i0)^{-1}=+\pi\delta(x)$ as a distribution. A complex transition weight mixes its real and imaginary contributions.

In the $B$ rest frame $E_B=M$ is **constant in $u$**, while
$E_f=(M^2+s-u)/(2M)$. Binning in $u$ does not by itself smooth the denominator $H_+-M$. Dependence on $u$ can be very sharp in the matrix elements. For example, in the spectator kinematics of a pair plus a state of mass $m_\psi$,

$$
 E_f+\sqrt{m_\psi^2+|\mathbf q|^2}-M
 =\frac{m_\psi^2-u}{\sqrt{m_\psi^2+|\mathbf q|^2}+q^0}.
$$

This explains the alignment with the charmonium bands. No spectator factorization is used below. The $+$ sector includes interacting hidden and open charm and other allowed hadrons. There is no insertion of a Breit–Wigner pole by hand. The $-$ sector is normally gapped at these kinematics. The algebra does not require dropping it.

### Matching and the interference target

Let $S$ be the sum of the local short-distance terms including all channel-dependent factors in the convention used for $H_R$. For scalar components the bin interference is
$\int_{\mathcal B} d\Phi\, 2\operatorname{Re}(S^* H_R)$.
For a helicity vector include the known leptonic matrix between these factors. Phase-space and angular weights belong inside the integral. A product of two separately averaged amplitudes generally fails to give this integral. A change
$H_R\mapsto H_R+\sum_j d_j L_j$, $S\mapsto S-\sum_j d_j L_j$
leaves the sum invariant but generally changes the interference assigned to the two pieces. $L_j$ denote local matrix elements. They must be evaluated with exactly the same external-state prescription. We give no matching coefficients here. In particular a contact subtraction, a Ward identity for a conserved current and the removal of the regulators must be checked in a physical calculation.

## 2. Outgoing reduction and a choice of ordered limits

We use the external scattering-theory input of a stable-particle outgoing reduction, as in the [endcap LSZ construction, Appendix A](https://arxiv.org/abs/1903.11735) and [wave-packet scattering theory](https://arxiv.org/abs/2407.02069). The following specifies exactly the needed form of that input. Use wave packets with separated kaon and pion velocities, isolated normalized single-particle poles, a positive transfer matrix at the regulator in use, and the infinite-volume scattering limit. The plane-wave notation below means distributional matrix elements after testing or fibers where the indicated limits exist.

Leave the kaon as an external bra. Use a pion annihilating interpolator $\phi_\pi(\mathbf p_\pi)$, including the one-pion residue, external normalization and, where necessary, single-particle mass filtering in the reduction. Normalize so its asymptotic action gives the desired pion bra with unit coefficient. Put $\langle U|=\langle K|\phi_\pi(\mathbf p_\pi)$ with those factors understood. The needed limit on a fixed source $X$ is

$$
 A_X(T)=e^{iE_\pi T}\langle K|\phi_\pi(T,\mathbf p_\pi)|X\rangle
 =\langle U|e^{-i(H_f-E_f)T}|X\rangle
 \ \longrightarrow\ \langle K\pi,\mathrm{out}|X\rangle.            \tag{2}
$$

For packets the equality is under the external momentum integrals. A filtered sink may require extra Euclidean reconstruction. We assume its moments are supplied, or that a sink with the weak limit (2) is used. Neither (2) nor a norm bound on its plane-wave kernel is claimed at finite volume. At fixed $s,\mathbf P$ the energy and the operator $H_f$ are independent of $\Omega_\ast$. The same is true of the source in (1) for fixed current component. Thus all angular weights can enter the single bra $U$. Cubic-lattice angular sampling still requires subduction or controlled angular and continuum limits. No elastic-channel truncation is needed for the identity.

Anchor the **later** of the two insertions at time zero for the outgoing reduction. Equation (1) is the source defined with the physical external energies, prior to smearing the out bra. This defines a particular off-shell prescription. At finite outgoing smearing it need not coincide with continuing $q^0$ in a covariant form factor. For fixed $\epsilon>0$, take the Abel average of (2) with weight $\eta e^{-\eta T}$. Its multiplier is

$$
 D_\gamma(H,E)=-i\gamma R_\gamma(H,E)
              =\frac{\gamma}{\gamma+i(H-E)} .                       \tag{3}
$$

The factor $-i\eta$ on the outgoing leg is essential. For the local amplitude use $\langle U|D_\eta(H_f,E_f)|L\rangle$. For the first term of (1) the regulated result is

$$
 \frac{i}{\epsilon}\langle U|D_\eta(H_f,E_f)\,J\,
              D_\epsilon(H_+,E_B)|V\rangle,\qquad |V\rangle=W_c|B\rangle .
                                                                    \tag{4}
$$

The other term follows from (1) using the same left multiplier. These formulae take as input the two Euclidean time separations **between** consecutive operators. With $T_j=e^{-aH_j}$ the ordered data for (4) are
$\langle U|T_f^m J T_+^n|V\rangle$ after stripping external propagation. The signed or complex double spectral weights need not constitute a finite positive measure on a rectangle. Applying two independent positive spectral inversions to this array lacks justification.

**Limits.** First reconstruct at fixed positive regulators and UV prescription, with volume taken to infinity before on-shell limits. Use (2) at fixed $\epsilon$ and then take the boundary value $\epsilon\downarrow0$ where it exists, with any required distributional testing. In a UV removal one needs renormalized correlators and convergent smeared observables before applying continuum scattering theory. No interchange with $a\to0$ is inferred from our fixed-cutoff norm estimates. At fixed discrete volume $D_\eta$ tends to a projection onto an exact level, often zero. This is not the outgoing reduction. At finite smearing the conservation-law contact terms can also differ from their physical limits.

**Optional higher-order average.** For integer $h\ge1$, use the probability density
$h\eta e^{-\eta T}(1-e^{-\eta T})^{h-1}$ instead. By the binomial formula or integration with $v=e^{-\eta T}$, the multiplier is

$$
 \sum_{j=1}^h(-1)^{j-1}{h\choose j}D_{j\eta}
     =\prod_{j=1}^h D_{j\eta}.                                     \tag{5}
$$

This suppresses contamination from small $T$ while still giving the outgoing limit. More precisely, if for the tested family
$|A_{X_\epsilon}(T)-A_{X_\epsilon}(\infty)|\le C\epsilon^{-1}(1+T/\tau)^{-p}$
with $p>h$, the error is at most

$$
 \frac{h C}{\epsilon}(\eta\tau)^h
 \int_0^\infty y^{h-1}(1+y)^{-p}dy .
$$

Use $1-e^{-\eta T}\le\eta T$ in the average. Such a hypothesis follows, for instance, from the corresponding norm decay of the tested bra and a uniform $O(1/\epsilon)$ source norm. It is stronger than a bare weak LSZ limit. Thus $\eta^h/\epsilon\to0$ suffices for this particular defect under that hypothesis, with energies in fixed units. This does not control the intermediate boundary value. All constants and numerical results below use $h=1$.

## 3. Finite-data range without a positive transition density

Work at a cutoff with known finite bounds on the norms of the endpoint vectors and insertions. Absorb these bounds in overall units. For one ordering denote the two positive contractions by $X,Y$, the normalized insertion by $J$, and the unit endpoint vectors by $u_0,v_0$. Distinguish $u_0$ from the invariant $u$. Thus

$$
 C_{mn}=u_0^\dagger X^m JY^n v_0,\qquad
 A=u_0^\dagger f(X)Jg(Y)v_0,\qquad \|J\|\le1.                      \tag{6}
$$

Upper bounds instead of equality on vector norms are also allowed. Zero transfer eigenvalues are permitted as compactified infinite energy. At finite cutoff and volume the necessary bounds can be loose, for instance for spatial sums. A bound must actually be supplied to use the result. No volume-independent norm estimate for a pointlike QCD operator is presumed. If zero-gap data are missing one may omit them in the range problem. The depth laws below explicitly include the axes. Shifting both endpoints to impose minimum gaps also changes the target unless the corresponding smearing is accounted for.

### Theorem 1. Exact semidefinite description for rational filters

Take any finite list of Euclidean words and target words built from positive contractions, forward bounded maps between sectors, rational functions of the transfers with poles off $[0,1]$, and linear combinations. Data and targets are inner products of the resulting vectors within sectors. The maps have independent norm bounds, with repeated uses of the same map tied together. The model imposes no further operator relations. Then the joint range of all these entries is exactly the projection of a finite system of linear matrix inequalities. Real and imaginary parts are retained together. A realizing dimension in each sector is at most the number of vector labels in that sector.

**Proof.** Introduce a vector label at each intermediate step, and one Hermitian positive semidefinite Gram matrix per sector. All inner products of fixed linear combinations are linear in Gram entries. A vector equality can be imposed by setting the squared norm of its difference to zero. For a resolvent introduce $b=(X-z)^{-1}a_0$ by prescribing $Xb=a_0+zb$. Partial fractions and successive solves handle all rational functions.

For each transfer, collect every requested action $XP=Q$ into columns, with $P,Q$ now lists of vectors. Impose

$$
 P^\dagger Q=Q^\dagger P,\qquad Q^\dagger Q\preceq P^\dagger Q.     \tag{7}
$$

These are necessary by $X^2\preceq X$. Conversely factor the Grams in finite dimension. Write $B=P^\dagger Q$. Then $B\succeq Q^\dagger Q$, so $\ker B\subseteq\ker Q$. The single operator $X=QB^+Q^\dagger$, with $+$ the Moore–Penrose inverse, satisfies $XP=Q$ and $0\preceq X\preceq I$ since $\|Q(B^+)^{1/2}\|\le1$. For a contraction with specified actions $JP'=Q'$ use

$$
 (Q')^\dagger Q'\preceq (P')^\dagger P'.                          \tag{8}
$$

Define the map by linear extension on the span of $P'$ and by zero on its orthogonal complement. This is well-defined and contractive by (8). Each constructed operator acts correctly on **all** its labels. Induction through the words proves sufficiency, since each required inverse is unique. Necessity follows by taking the actual Gram matrices. This proves the claim. $\square$

For instance include both (1) orderings, local columns and the common outgoing transfer in a single program. The norm-only model for maps between distinct sectors is a relaxation of local dynamics. Additional adjoint, locality or symmetry identities cannot simply be inferred from (8). Equality of measured entries may be replaced by a joint convex semidefinite-representable confidence set, with statistical coverage inherited only from the supplied set. Optimizing a real direction gives sharp support bounds for the specified data model. For known $S$ the interference is linear in the complex response. For uncertain $S$ one must optimize the bilinear expression on the joint range. One rigorous option is to partition a bounded complex $S$ region into boxes of radius $\rho$, optimize with each center $S_c$ and the corresponding box constraints, and add $2\rho\sup |H|$ on each side. Refinement converges by the same error estimate. The bilinear observable itself is not asserted to be a linear SDP objective.

### The rational pole and the actual energy kernel

For $T=e^{-aH}$, put $t=e^{-aE}$, $\delta=a\gamma>0$ and define

$$
 F_\gamma(T,E)=\frac{i\delta t}{T-t+i\delta t}.
$$

Both $D$ and $F$ have norm at most one and satisfy $\operatorname{Re} f=|f|^2$ pointwise. At any spectral energy $E'$ set $y=a(E'-E)$. Comparing denominators $-y+i\delta$ and $e^{-y}-1+i\delta$ gives

$$
 |D-F|\le\delta\left|\frac{1}{1-e^{-y}}-\frac1y\right|\le\delta . \tag{9}
$$

For $y>0$ the bracket lies between 0 and 1 by $e^y\ge1+y$ and $e^{-y}\ge1-y$. Its value at $-y$ is one minus its value at $y$. The difference itself vanishes at zero. Extend by continuity to $T=0$. Hence for the two normalized factors the total error is at most $\Delta=a(\eta+\epsilon)$ by telescoping. For (4) restore the factor $i/\epsilon$ and the norm bounds. A fixed $\Delta$ need not suffice for an unnormalized physical amplitude.

One may instead enclose the full continuous function $D(T)$ to arbitrary accuracy at fixed widths. For example let $\omega(h)$ bound its variation on intervals of length $h$. The degree-$n$ Bernstein polynomial has uniform error at most $\omega(h)+1/(2nh^2)$ by the binomial variance bound and $|D|\le1$. For small $h$, use the larger of two bounds. If the smaller argument is below $\sqrt h$, both are in $[0,2\sqrt h]$ and twice the supremum there of $|D|$ tends to zero. Otherwise use $h/(a\gamma\sqrt h)$ from the derivative. Take $h=n^{-1/4}$. Each such polynomial admits Theorem 1. This gives converging outer bounds without identifying the energy kernel with its rational surrogate.

## 4. A complete nonzero-data example

Here all input data are synthetic and dimensionless. This example exercises the phase and the feasibility boundary of Theorem 1. Define

$$
 T(t,d)=\begin{pmatrix}t&d&0\\d&t&d\\0&d&t\end{pmatrix},\quad
 X=T(1/2,1/8),\quad Y=T(1/8,1/32),\quad u_0=v_0=e_0 .
$$

The data are the two lists $e_0^\dagger T^j e_0$, $0\le j\le6$, and all $C_{mn}$ with $0\le m,n\le2$ except $(2,2)$ generated by

$$
 J(x)=\begin{pmatrix}1/2&0&1/4\\0&1/3&1/3\\1/4&i/3&x\end{pmatrix}.
$$

Any $x$ gives the same input list. The marginal data force exactly these cyclic transfers up to isometry. Indeed they give zero norm for
$[(T-t)^3-2d^2(T-t)]e_0$ and the first three Krylov columns have independent triangular pivots $1,d,d^2$. The Gram of those columns and the cubic relation fix the transfer restricted to their span. Inverting the triangular basis change in the mixed data fixes precisely the displayed entries other than $x$. Any larger realization compresses to a contraction there, and any such contraction is itself realizable.

Schur reduction of $\left(\begin{smallmatrix}I&J\\J^\dagger&I\end{smallmatrix}\right)$ on the first two coordinate pairs leaves the two diagonal entries $19/24$ and the upper off-diagonal $x+(1+i)/24$. Hence the allowed $x$ form a full disk. For $f,g$ use the respective $F$ with $\delta t=1/16,1/128$. In either sector, putting $b=\delta t$,

$$
 F(T)e_0=\frac{1}{b^2+2d^2}(b^2+d^2,\ i b d,\ -d^2)^t.
$$

The left row is the **transpose** of this column since the matrix is complex symmetric. A conjugation here would reverse one prescription. Take a local component $S=e_0^\dagger f(X)e_0=5/9$ and fix an illustrative remaining contribution $S/5$ in units of $\epsilon H$. Then

$$
 \epsilon H=iA+S/5\in
 \overline{\mathbb D}\left(\frac{139}{891}+\frac{i}{54},\frac{152}{891}\right),
 \qquad
 2\operatorname{Re}(S^*\epsilon H)\in
 \left[-\frac{130}{8019},\frac{970}{2673}\right].                  \tag{10}
$$

Every point is feasible. In particular $x=-(1+i)/24\pm i\,19/24$ attain the two interference endpoints. The missing measurement $C_{22}$ would fix $x$ with slope $d_X^2 d_Y^2$. This illustrates why preserving cross-time information matters even with the marginal spectra fully resolved.

## 5. Sharp minimax characterization for arbitrary sampling depths

Fix a nonempty finite downward closed set $\mathcal D\subset\mathbb N_0^2$ in which a measured pair implies all pairs of smaller or equal indices. Let $\mathcal R_{\mathcal D}(f,g)$ be the infimum over all estimators from the exact entries in $\mathcal D$ of the supremum absolute complex error in (6). The class consists of arbitrary Hilbert spaces, positive contractions and norm-bounded vectors and maps as in (6), with no shared dynamics imposed across the two sectors. Take continuous scalar functions on $[0,1]$. The following is a statement about optimal recovery for this class.

**Theorem 2.** The minimax radius equals the largest $|A|$ with $C|_{\mathcal D}=0$ (a supremum suffices). The same radius holds if the estimator is also supplied *all* marginal moments $u_0^\dagger X^m u_0,v_0^\dagger Y^n v_0$. A complex linear rule in the mixed data attains the worst-case bound. There is a scalar prefix optimization for evaluating the zero-data radius.

**Proof of the zero-data assertion.** The set of pairs $(C|_{\mathcal D},A)$ is balanced over the complex field by rotating and scaling $J$. It is convex by taking direct sums of the two realizations with square roots of convex weights on both endpoints. To see compactness, start with any sequence in the set. Extract a subsequence with weakly converging endpoint probability measures on $[0,1]$ and converging mixed moments of every order by a diagonal argument. The moments are bounded by one. The limiting mixed form on polynomials satisfies
$|\sum\bar p_m C_{mn}q_n|\le\|p\|_{L^2(\mu)}\|q\|_{L^2(\nu)}$
and thus represents a contraction by density. Uniform approximation gives the desired filtered limit. Unit endpoints suffice, padding with unused components for smaller norms.

Use this balanced body as the unit ball on its complex span. On the subspace $C=0$ the functional returning $A$ has norm equal to the stated radius. Extend with the same norm by the complex Hahn–Banach theorem. Subtract the extension from $A$. The resulting functional factors through $C$ and is a linear estimator with the claimed bound. The two indistinguishable choices $J,-J$ on any zero-data realization give the converse, with identical marginals. This also proves the marginal-information assertion in worst case. It says nothing against the value of measured marginals for **particular** nonzero data.

**Known reference amplitude.** If $S$ is a known complex coefficient independent of the unknown realization, the sharp error for $2\operatorname{Re}(S^* i A)$ is exactly $2|S|\,\mathcal R_{\mathcal D}$. The upper bound follows by using the linear estimator. For the lower bound rotate $J$ so the zero-data response aligns with the tested direction and use both signs. The same scaling applies to the normalized contribution to interference from (4) after reinstating the known real norm factors. Observations tying the reference amplitude to the unknown operators can further restrict the class.

**Scalar formula.** For fixed marginal probability measures, use the nested spans of
$u_0,Xu_0,\ldots$ and $v_0,Yv_0,\ldots$. Let $m_\ast,n_\ast$ be the largest respective measured indices. Orthogonalize each new degree through the maximum, then include one last layer for the entire orthogonal remainder. Use zero for any missing degree. Write $a_i,b_j$ for the norms of the layers of $f(X)^\dagger u_0,g(Y)v_0$ respectively. Thus for $1\le i\le m_\ast+1$,

$$
 \Big(\sum_{\ell\ge i} a_\ell^2\Big)^{1/2}
 = \inf_{\deg p<i}\|\bar f-p\|_{L^2(\mu)} .                       \tag{11}
$$

For $i=0$ the polynomial space is zero. Use $g,\nu$ on the right. In row $i$ put $d_i=1+\max\{j:(i,j)\in\mathcal D\}$, taking $d_i=0$ for an empty row, including the last layer. The exact conditional zero-data radius is

$$
 \Psi_{\mathcal D}(a,b)=\max_{t_i\ge0}\sum_i a_i t_i,\qquad
 \sum_{\ell\le i} t_\ell^2\le\sum_{j\ge d_i} b_j^2
 \quad\text{for each }i.                                         \tag{12}
$$

The full radius is its supremum over the two measures. This step uses a nested-subspace contraction interpolation principle related to [classical nest interpolation](https://doi.org/10.1016/0022-1236(75)90041-5). Here is a direct construction.

Downward closure makes the zero data equivalent to vanishing blocks for $j<d_i$ in the orthogonal bases. Compress to the one direction of the filtered vector in each layer, choosing phase so the coordinate is nonnegative. Unused layers can be suppressed. The output in rows up to $i$ can depend only on the tail of the right input from $d_i$ onward. Contractivity yields the constraints in (12). Conversely build rows $R_i$ with $R_i b=t_i$. Set $M_i=I-\sum_{\ell<i} R_\ell^\dagger R_\ell\succeq0$. Let $b^{(i)}$ be the input truncated to $j\ge d_i$. All previous rows are supported there, so $M_i$ preserves that tail and

$$
 B_i=(b^{(i)})^\dagger M_i b^{(i)}
     =\|b^{(i)}\|^2-\sum_{\ell<i}t_\ell^2\ge t_i^2 .
$$

If $B_i>0$ choose $R_i=t_i(b^{(i)})^\dagger M_i/B_i$. Then $R_i^\dagger R_i\preceq M_i$ by Cauchy–Schwarz. Otherwise choose the zero row. For $a_i=0$ one may take $t_i=0$ without loss. Extending the resulting contraction by zero proves (12). $\square$

A useful consequence is monotonicity in **each vector's tail norms**, even if its individual entries do not increase. For $b$ this is immediate from (12), and for $a$ apply the same result to the transposed pattern and the adjoint contraction. The formula for arbitrary nonnegative vectors also follows from the row construction, independently of spectral realizability.

## 6. A sharp unresolved two-pole law and bin-wise witnesses

**Theorem 3.** For either pair of filters $D$ or $F$, the rule $\widehat A=3 C_{00}/8$ has error at most $3\sqrt{3}/8$. For fixed interior transfer centers $0<t_f,t_+<1$ and a sequence of sampled sets with
$(1+m_\ast)a\eta\to0$ and $(1+n_\ast)a\epsilon\to0$, the worst-case radius tends to this constant. This includes fixed arrays and allows growing arrays. In particular, there is no factorization into two one-variable worst-case errors.

**Upper bound.** Write $p=\|f^\dagger u_0\|^2$, $q=\|g v_0\|^2$ and
$u_0^\dagger f u_0=p+i x$, $v_0^\dagger g v_0=q+i y$ by $\operatorname{Re} f=|f|^2$, and likewise for $g$. Take unit endpoints. Maximizing the absolute error of $c C_{00}$ over contractions gives the trace norm of
$(g v_0)(f^\dagger u_0)^\dagger-c v_0u_0^\dagger$.
For real $c\ge0$ its square is

$$
 pq+c^2-2c(pq-xy)
 +2c\sqrt{(p-p^2-x^2)(q-q^2-y^2)} .
$$

Indeed the squared Frobenius norm gives the first three terms and twice the product of the two singular values gives the last term by the $2\times2$ Gram determinants. Cauchy–Schwarz controls $xy$ plus the root by $\sqrt{p(1-p)q(1-q)}$. With $v=\sqrt{pq}$ use $(1-p)(1-q)\le(1-v)^2$. Thus for $c=3/8$ the square is bounded by

$$
 c^2+(1-2c)v^2+2cv(1-v)=27/64-(v-3/4)^2/2.                      \tag{13}
$$

**Constructive lower bound.** We give the same recipe in each sector. Use
$T=t(1+\alpha x)$ with $0<\alpha<1$ chosen so $t(1+\alpha)\le1$, and $-1\le x\le1$. The rational filter is $i b/(x+i b)$ for $b=a\gamma/\alpha$. Take integer $k\ge1$ with $2k+1$ at least the required degree, and $0<d<1/k$. On squared nodes

$$
 \mathcal Y=\{d^2,1/k^2, 2^2/k^2,\ldots,1\}
$$

(where the regular grid is $j^2/k^2$, $1\le j\le k$) set
$\lambda_0=1$ and $\lambda_y=-\prod_{z\in\mathcal Y\setminus\{y\}}\frac{z}{z-y}$.
Split each nonzero weight equally between $x=\pm\sqrt y$, obtaining real signed weights $\ell_x$. Lagrange interpolation at zero and reflection give

$$
 \sum_x\ell_x x^j=0,\qquad 0\le j\le 2k+1.                         \tag{14}
$$

Write $V=\sum_{x\ne0}|\ell_x|$. For $kd\to0$, $V\to1$. To see this, the absolute weight at $d^2$ equals
$\prod_{j=1}^k(1-(kd)^2/j^2)^{-1}\le[1-2(kd)^2]^{-1}$ for small $kd$. The absolute interpolation factor at regular node $j^2/k^2$ from just the other regular nodes is $2(k!)^2/[(k-j)!(k+j)!]\le2$. Multiplication by $(kd)^2/[j^2-(kd)^2]$ makes their sum $O((kd)^2)$. Here $\sum j^{-2}\le2$ follows by integral comparison.

Choose mass $p=3/4$ at zero and the other masses $\mu_x=(1-p)|\ell_x|/V$. In a diagonal realization take the unit endpoint $e_x=\sqrt{\mu_x}$ and the unit vector

$$
 h_x=\frac{\ell_x}{\sqrt{\mu_x}\sqrt{1/p+V^2/(1-p)}} .
$$

By (14), $h$ is perpendicular to every measured Krylov vector on this side, including $e$. Denote the two pairs by $(e_f,h_f)$ and $(e_+,h_+)$. Set

$$
 J_0=e_f h_+^\dagger+h_f e_+^\dagger .                              \tag{15}
$$

This partial isometry has norm one and gives zero on the **entire rectangle** of measured degrees. In either sector define
$P=e^\dagger F e$ and $Q=e^\dagger F h=h^\dagger F e$.
They are real because of reflection. Replace $F(x)$ in these sums by $b^2/(x^2+b^2)$. For $kb\to0$ choose, for instance, $d=\sqrt{b/k}$. Then $kd\to0$, $b/d\to0$ and every off-center even part tends uniformly to zero. Consequently $P\to p$, $Q\to\sqrt{p(1-p)}$. With minimal admissible $k$ on each side the response tends to

$$
 P_fQ_++Q_fP_+\ \longrightarrow\ 2p\sqrt{p(1-p)}=3\sqrt3/8.
$$

Take either sign of $J_0$ and apply Theorem 2. Inequality (9) transfers the limit to $D$ as well. $\square$

### A coherent bin example with 676 indistinguishable entries per kinematic point

With the $B$ at rest use the masses and bins of Section 8. Set $a=0.4\ \mathrm{GeV}^{-1}$, $\alpha=1/2$ on both sides, $k=12$ on both, and

| sector | $\gamma$ in GeV | $d$ |
|---|---:|---:|
| outgoing | 0.002 | $1/120$ |
| intermediate | 0.005 | $1/80$ |

All 27 nodes per side have $0<T<1$, including the largest $t_f$ across the four bins. Use the same intermediate sector and the same current matrix in (15) at every point. Only the scale $t_f=e^{-a E_f(u)}$ of the final transfer varies. Both the rational filters and the energy filters depend on $x$ and $\gamma$ alone since $E'-E=-a^{-1}\log(1+\alpha x)$. Each of the mixed data for $0\le m,n\le25$ vanishes identically as a function of $u$, and all marginal data agree. The verifier gives

$$
 0.5908070780<P_fQ_++Q_fP_+<0.5908070781 .
$$

Take $J=\pm(-i)J_0$, a fixed transverse component, and a local source supported on the central final coordinate with coefficient $1/\sqrt3$. This gives $S=1/2$ for either filter. Set the other ordering and contact terms to known zero for this example. By (4) and (9), the two values of $2\operatorname{Re}(S^*\epsilon H)$ for the **energy kernel** have opposite signs, each of magnitude greater than **0.5880070780**. This holds for any unit-mass nonnegative weighting within any of the bins. This is a finite-regulator counterexample to recovering the interference sign from those inputs alone. It allows coherent kinematics throughout the bin, not independent signs chosen after binning. The example is in the norm-only class after angular projection. Its artificial spectrum is neither a charmonium model nor a proposed QCD spectrum.

## 7. Geometry of the Euclidean sampling array

The constant in Section 6 concerns two very small widths. We next give uniform bounds extending into the regime where the array resolves the poles. Transform $T\in[0,1]$ to $x=2T-1\in[-1,1]$. For each rational factor write

$$
 F(x)=\frac{i\beta}{x-z},\qquad
 z=c-i\beta,\qquad c=2t-1,\quad\beta=2a\gamma t.
$$

Let $(w+w^{-1})/2=z$, $w=r e^{i\theta}$, $r<1$. The inside root has $\sin\theta>0$. Define

$$
 c_0=\frac{\sin\theta}{|1-w^2|},\qquad C_0=2(1+r)c_0\le5/2 .
$$

Indeed $|1-w^2|^2=(1-r^2)^2+4r^2\sin^2\theta\ge(1+r^2)^2\sin^2\theta$, and $2(1+r)/(1+r^2)\le5/2$. Also $c_0\to1/2$ as the pole approaches a fixed interior point.

For a layer list $0,\ldots,k$ let $G_k(r)$ have entries $\sqrt{1-r^2}r^j$ for $0\le j<k$, and $r^k$ last. Its tail norms are $r^i$ for $0\le i\le k$. In $\Psi$ use $k=m_\ast+1$ on the left and $k=n_\ast+1$ on the right. Write subscripts $f,+$ on the constants and use $r,s_+$ for the radii.

**Theorem 4.** With these conventions and $\Psi_G=\Psi_{\mathcal D}(G_{m_\ast+1}(r),G_{n_\ast+1}(s_+))$,

$$
 c_{0f}c_{0+}\Psi_G\ \le\ \mathcal R_{\mathcal D}(F_f,F_+)
 \ \le\ C_{0f}C_{0+}\Psi_G .                                     \tag{16}
$$

The constants are independent of the shape of the sampled set. For a **single** pole the ingredients needed here are simultaneous lower bounds for all polynomial degrees in one and the same marginal measure. Using a different worst measure for each degree would not prove (16).

**Proof.** The Laurent expansion on $x=\cos\phi$ is

$$
 F(\cos\phi)=K\left[1+\sum_{j\ge1} w^j(e^{ij\phi}+e^{-ij\phi})\right],
 \qquad K=\frac{-2i\beta w}{1-w^2},\quad |K|=(1-r^2)c_0 .           \tag{17}
$$

It follows by summing two geometric series. Degree $i-1$ truncation has uniform residual at most $C_0 r^i$ by summing absolute coefficients. For $i=0$ use the full sum. This upper-bounds the tail (11) for every probability measure.

For the converse take the pushforward by $x=\cos\phi$ of

$$
 d\sigma=\frac{1-r^2}{|1-\bar w e^{i\phi}|^2}\frac{d\phi}{2\pi}.
$$

This has unit mass by the geometric series. For each integer $\ell\ge0$ define the complex measure

$$
 d\lambda_\ell=e^{i\ell\phi}\frac{1-r^2}{(1-\bar w e^{i\phi})^2}
                 \frac{d\phi}{2\pi}
$$

Its absolute measure is $\sigma$. Its Fourier expansion starts at frequency $\ell$, so it annihilates polynomials in $\cos\phi$ of degree less than $\ell$. Integrating (17) gives

$$
 \int F(\cos\phi)\,d\lambda_\ell
 =K w^\ell(1-r^2)\sum_{j\ge0}(j+1)r^{2j}
 =K w^\ell/(1-r^2).
$$

The modulus is $c_0 r^\ell$. Cauchy–Schwarz thus gives the desired simultaneous $L^2$ lower bounds. Conjugate both the function and the testing measure on the bra side. Apply tail monotonicity from Theorem 2 twice, using these measures for the lower estimate and the truncation bound for the upper one. This proves (16). $\square$

### All pairs with $m+n\le N$

Write $k=N+1$. Three convenient estimates follow.

* **One-sector lower bound.** Fix the opposite transfer at its on-shell center so its filter is 1. In the active sector choose a contraction into or out of the normalized residual in (11), orthogonal to degrees below $k$. This gives zero sampled entries and
$\mathcal R\ge\max(c_{0f}r^k,c_{0+}s_+^k)$.
* **Constructive upper bound.** Use (17) on both sides, retaining terms with total degree at most $N$. They are exactly computable by linear combinations of the measured moments, with no commutation through $J$. Since each Chebyshev polynomial has operator norm at most 1, the omitted absolute sum is bounded by $C_{0f} C_{0+} B_k$, where
$$
 B_k=r^k+(1-r)\sum_{i=0}^{k-1} r^i s_+^{\,k-i}
 =\frac{(1-s_+)r^{k+1}-(1-r)s_+^{k+1}}{r-s_+}                    \tag{18}
$$
for distinct radii. This is the tail probability of the sum of two independent geometric counts with tail ratios $r,s_+$. It increases with either radius. At equality it is $[1+k(1-r)]r^k$. A statistical bound would have to include error amplified by the conversion to polynomial coefficients. Equation (18) is a noiseless result.
* **Matched radii.** For $s_+=r$, the reversal matrix on layers $0,\ldots,k$ is contractive and vanishes on measured degrees. Its value for the geometric vectors is
$[2\sqrt{1-r^2}+(k-1)(1-r^2)]r^k$.
One can also use just a last-layer input and map it to the full left vector, giving $r^k$. Hence (16) implies
$$
 \frac{c_{0f}c_{0+}}3[1+k(1-r)]r^k
 \ \le\ \mathcal R
 \le C_{0f} C_{0+}[1+k(1-r)]r^k .                                \tag{19}
$$
For the first inequality use $1+k(1-r)\le2+(k-1)(1-r^2)$. Thus the factor growing linearly with depth at fixed matched radii cannot be dropped. For normalized absolute target $\xi\downarrow0$ at fixed $r$, this entails $k|\log r|=\log(1/\xi)+\log\log(1/\xi)+O_r(1)$ at the smallest sufficient depth. At unequal fixed radii the slower geometric rate alone gives both bounds up to constants, by (18).

As a check of (12) take $r=s_+=3/5$, $k=8$, $a=b=G_k(r)$. The reversed list $t$ saturates every prefix. With $v_i=a_i/t_i$ and $v_{k+1}=0$, the multipliers $(v_i-v_{i+1})/2$ are nonnegative. They satisfy stationarity for maximizing the linear objective with the squared prefix constraints. Adding the weighted constraint slacks to the objective gives a concave quadratic majorant whose maximum occurs at $t$. The exact optimum of the **comparison** problem is $997272/9765625$. This is not an assertion that (16) is an equality.

## 8. A physical-scale array-depth calculation

These are design inputs, with all rounded numbers treated exactly. Take $M=5.280$ GeV, $\sqrt s=0.892$ GeV, $a=0.4$ GeV$^{-1}$, $\eta=0.030$ GeV, $\epsilon=0.100$ GeV. Take four illustrative bins on either side of the [first](https://pdglive.lbl.gov/Particle.action?node=M070) and [second](https://pdglive.lbl.gov/DataBlock.action?node=M071M) narrow vector charmonia. They are not a prescription for experimental vetoes. The widths are energy regulators, not measured widths of either charmonium.

Define $N_{\min}$ as the smallest triangular depth allowing worst-case absolute error at most $1/10$ in (6) with the **energy filters $D$**, uniformly pointwise throughout a bin. Estimators may use the kinematic point. The norm-only class here uses the full interval $[0,1]$ and exact data including both axes. It asks for a uniform guarantee at a point from that point's array. There is no budget for discretization, finite volume, statistics, or taking a boundary value. In particular $1/10$ is a fraction of a norm bound, not a relative error on a physical decay amplitude.

For the lower certificate use the lower $u$ endpoint of the bin. For the upper certificate the same endpoint is worst in (18). In fact

$$
 d=\frac{|z-1|+|z+1|}{2}
   =\sqrt{(1-t)^2+(a\gamma t)^2}+t\sqrt{1+(a\gamma)^2},\quad
 r=d-\sqrt{d^2-1},\quad \sin\theta=\frac{\beta}{\sqrt{d^2-1}} .
$$

The formulas follow from the ellipse with foci $\pm1$. The first radical is the distance of $(1,0)$ from $t(1,a\gamma)$, hence has derivative strictly greater than $-\sqrt{1+(a\gamma)^2}$ for $\gamma>0$. Thus $d$ increases with $t$, and the outgoing $r$ decreases as $u$ increases. The other radius is fixed. By (9), the two minimax radii for $F$ and $D$ differ by at most $\Delta=13/250$. With all entries evaluated at that endpoint, define

$$
 L_N=\max(c_{0f} r^{N+1}, c_{0+}s_+^{N+1})-\Delta,\qquad
 U_N=\tfrac{25}4 B_{N+1}+\Delta .
$$

If $L_{l-1}>1/10$ and $U_h<1/10$ then $l\le N_{\min}\le h$. The table rounds lower tests down and upper tests up.

| $q^2$ bin in GeV$^2$ | $l$ | $h$ | lower test at $l-1$ | upper test at $h$ |
|---|---:|---:|---:|---:|
| $[8,9]$ | 109 | 556 | 0.10027114 | 0.09974545 |
| $[10,11]$ | 101 | 531 | 0.10114298 | 0.09951868 |
| $[12,13]$ | 94 | 506 | 0.10021702 | 0.09979321 |
| $[14,15]$ | 86 | 483 | 0.10116817 | 0.09946251 |

The significance is the large cost of a guarantee based **only** on the norm, transfer positivity and exact time data, even before accounting for noise. These lower bounds do not apply to narrower spectral classes with independently known thresholds, scattering or smoothness information. The upper bounds show sufficiency within the model. They are not recommended source-sink separations. Supplying a genuine spectral ceiling $T_{\max}<1$ allows rescaling $T/T_{\max}$ in the calculation, provided the target pole is handled with the corresponding rescaled center.

## 9. Sharp consistency threshold with errors on every Euclidean separation

Here there is **no depth cutoff**. At one kinematic point supply every $C_{mn}$ for $m,n\ge0$ with an unknown additive array $Z$ satisfying
$\sum_{m,n\ge0}|Z_{mn}|^2\le\sigma^2$ in the unscaled moment basis of (6). The error array, rather than the signal, is required to be square summable. Separate marginal moments may be supplied exactly. This is a deterministic experiment in normalized units. It does not describe a measured lattice covariance. Let $\mathcal E_\sigma$ be the corresponding minimax complex error for the energy filters. Put $L=\log(1/\sigma)$.

**Theorem 5.** Fix $a$ and both interior transfer centers. Along any sequence $\sigma,\eta,\epsilon\downarrow0$,

$$
 \mathcal E_\sigma\longrightarrow0
 \quad\Longleftrightarrow\quad
 a\min(\eta,\epsilon)L\longrightarrow\infty .                     \tag{20}
$$

If instead $a\max(\eta,\epsilon)L\to0$, then
$\mathcal E_\sigma\to3\sqrt3/8$. The assertions also hold for an entrywise error budget $\sup|Z_{mn}|\le\sigma$. The conditions involve the **narrower** filter for consistency, and **both** filters for the stated plateau.

**Upper argument.** In the unscaled monomials of $T$, the coefficient $\ell^1$ norm of the shifted Chebyshev polynomial $\mathsf T_j(2T-1)$ is $\mathsf T_j(3)\le b_\ast^j$ with $b_\ast=3+\sqrt8$. Indeed all roots are in $(0,1)$ so the signs alternate, and evaluating at $-1$ gives the norm in modulus. The recurrence or closed form at 3 gives the inequality. Use the triangular estimator from (18) with $N=\lfloor L/(2\log b_\ast)\rfloor$. Its noise error is at most $(25/4)\sigma b_\ast^N\le(25/4)\sqrt\sigma$, since the full product series in the two Chebyshev bases has absolute coefficient sum bounded by $25/4$. For each fixed $t\in(0,1)$,

$$
 -\log r \ \sim\ a\gamma\sqrt{t/(1-t)}
$$

by expanding $d$ in Section 8 and using $d=\cosh(-\log r)$. In fact $d=1+(a\gamma)^2t/[2(1-t)]+O((a\gamma)^4)$. Thus (20)'s right side forces $N(1-\max(r,s_+))\to\infty$. Bound (18) by its equal-radius value at the larger radius. This tail and $\Delta$ both tend to zero. For the plateau upper bound simply apply (13) to the noisy origin, adding $3\sigma/8$.

**Necessity.** Suppose the right side of (20) fails. Pass to a subsequence and one fixed sector of width $\gamma$ with $a\gamma L$ bounded. Restrict its transfer to $T=t(1+\alpha x)$ with fixed $0<\alpha<1$ and $\rho=t(1+\alpha)<1$. Fix the opposite transfer to its on-shell center $\rho'<1$. In the restricted sector the pole parameter is $z=-i b$ with $b=a\gamma/\alpha$, inside radius $r=\sqrt{1+b^2}-b$ and $c_0=1/(1+r^2)\ge1/2$. Take the measure in the proof of (16) and the one-sector residual construction for degree below $k$. The contraction annihilates all those powers of the restricted transfer, independently of the other index. All remaining entries are bounded by $\rho^m(\rho')^n$ with $m$ the active index. Hence

$$
 \|C\|_{\ell^2}\le D_\rho\rho^k,\qquad
 D_\rho=[(1-\rho^2)(1-(\rho')^2)]^{-1/2}.
$$

Choose $k=\lceil(L+\log D_\rho)/|\log\rho|\rceil$. Both signs of this contraction can be reported as an all-zero array with admissible noise and identical marginals. The absolute response for the energy kernels is at least
$\tfrac12\exp[-k\,\operatorname{arsinh}(b)]-\Delta$.
It stays bounded away from zero since $k=O(L)$, $\operatorname{arsinh}(b)\le b$ and $\Delta\to0$. This proves necessity.

**Plateau lower bound.** Restrict both spectra as above with ceilings $\rho_f,\rho_+<1$. Use (15) with integers $k_f,k_+$ and the separate nodes from Section 6. Its two terms vanish respectively through degree $2k_++1$ in the second index and $2k_f+1$ in the first. Summing the geometric envelopes gives

$$
 \|C\|_{\ell^2}\le
 \frac{\rho_f^{2k_f+2}+\rho_+^{2k_++2}}
 {\sqrt{(1-\rho_f^2)(1-\rho_+^2)}} .
$$

Choose each $k_j=O(L)$ large enough to make its term at most $\sigma/2$ after division. Now $k_j a\gamma_j\to0$ in both sectors. The Section 6 response still tends to $3\sqrt3/8$, while either sign can again be hidden by the error. Each lower example also works for entrywise noise, and the upper argument used only an entrywise bound. $\square$

**Finite all-times example.** Reuse the bin construction of Section 6, but retain only the $e_f h_+^\dagger$ term in (15), with the same phases $\pm(-i)$. At every point of those bins all entries vanish for $n\le25$, whatever $m$ is. Use

$$
 \rho_f=\tfrac32\exp[-a(M^2+s-15)/(2M)],\qquad
 \rho_+=\tfrac32\exp(-aM)
$$

with squared energies in GeV$^2$. The full error norm needed to cancel either signal at a point is bounded by
$\rho_+^{26}/\sqrt{(1-\rho_f^2)(1-\rho_+^2)}<1.218\times10^{-19}$.
Yet $P_f Q_+-\Delta>0.2751073516$, so the opposite signs of normalized interference survive even this all-times experiment. The bound is uniform over the bins and also holds in the joint mean-square norm for any probability weighting over $u$. The small number depends on the **absolute normalization** of the Euclidean powers. Preconditioning the data without transforming the error set would change the inference problem.

## 10. Relation to prior work and what is left open

* [arXiv:2508.03655v2](https://arxiv.org/abs/2508.03655), especially the generalized spectral representation and Eqs. (132)–(135), supplies the neighboring single-hadron setting. Its numerical kernel uses three subtractions. Our equations isolate the infrared ordering with the contact and other terms kept separately. A physical use of a subtracted kernel must include the compensating terms. [arXiv:2603.17900](https://arxiv.org/abs/2603.17900) treats the scattering input for the resonant channel. [arXiv:2208.13755](https://arxiv.org/abs/2208.13755) demonstrates a different, local $K\pi$ transition on the lattice.
* Endcap reduction, spectral smearing and scattering with packets predate this work. See the papers linked in Section 2. [arXiv:2603.15487](https://arxiv.org/abs/2603.15487), especially Sections 3 and 4.2, develops smeared comparisons involving interference and discusses the energy-conservation issue. We make no identification of a finite-energy regulator with a physical $q^2$ bin.
* [arXiv:2407.21777](https://arxiv.org/abs/2407.21777) uses Krylov spaces for lattice transition matrix elements. [arXiv:2508.01377](https://arxiv.org/abs/2508.01377) and [arXiv:2605.20509](https://arxiv.org/abs/2605.20509) give bounds for matrix-valued moments and positive spectral observables. The [nearby PC-8795 contribution](https://github.com/OpenRSI-Foundation/physics-commons/issues/4342) analyzes a single-kaon inverse problem including single-variable minimax tests. Our novelty claim is confined to the joint recovery problem (6), in particular (12)–(20), the coherent interference witnesses and their application to the two-ordering reduction. No novelty is claimed for LSZ, elementary operator extension, nest interpolation or one-variable polynomial approximation individually. Literature and issue searches cannot certify priority.
* To obtain the card's prediction one still needs QCD ensembles and correlators, renormalization of the product and local matching in a fully specified scheme, angular and external-state control, statistical and systematic uncertainties, and the infinite-volume, continuum and unsmearing analyses. The norm-only class does not enforce local QCD, its spectrum, all Ward identities or the dynamics of the strong scattering phases. The sharp counterexamples concern an attempted implication from selected Euclidean information. They are not counterexamples to uniqueness from complete QCD data.

## 11. Reproducibility boundary

The attached program checks the finite certificates, with no numerical optimizer or external files. It uses exact rational complex arithmetic for (10), a full six-dimensional Gram elimination, signed moment cancellation through degree 25, the normalized witness sums, the primal and dual prefix certificate, and polynomial identities for (5). The depth calculation uses directed rational intervals, integer square roots and the reciprocal of the positive exponential Taylor series through degree 80 with the remainder bounded by its first omitted term times $1/(1-x/82)$ for $0\le x\le3$. All bounds printed for (18) check the adjacent integer depths as well. The program also checks the all-times geometric leakage certificate and the shifted Chebyshev coefficient recurrence through degree 40. Twelve mutations must each fail for the indicated reason. The program is not a formal proof assistant for the general theorems or a test of scattering theory in continuum QCD.
