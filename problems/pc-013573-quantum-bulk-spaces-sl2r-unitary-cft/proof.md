# PC-13573 | Reconstruction and a local spectral law for the bulk product

**Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statements and conventions

Write [M] for [the posing preprint, v1](https://arxiv.org/pdf/2611.06907v1). We use its equation numbers. Take $b>0$ or $|b|=1,\ \Re b>0$. Set $Q=b+b^{-1}$, $A=Q/2$, $h=A^2+\nu^2$. The vacuum label in one sector is $\mathbf1=iA$. We write $K_i=H_{\nu_i^L}\otimes H_{\nu_i^R}$, $K=\bigoplus_i K_i$, with a separate summand for every multiplicity index. The joint vacuum vector is $\Omega$. Inner products are linear in the second entry. Our Fourier transform uses $e^{-2\pi i p x}$.

The question in [M, §9.10, Conj. 9.30](https://arxiv.org/pdf/2611.06907v1#page=117) has two logically different parts. Does the specified product determine and realize an operator algebra with the actions? Does the set of realizable data agree with the solutions of Virasoro crossing? Here are results on the first part and an obstruction relevant to the second. Our arguments use the standard Hilbert space, Fourier, complex analysis and von Neumann algebra theorems named below. The nonstandard product and representation inputs are stated explicitly.

* **Theorem 1.** The map retaining the weight pairs and three-point coefficients is injective on bulk spaces with the stipulated product dictionary. This includes multiplicities and sectors trivial on just one side. More precisely, each identification of the data by allowed orthogonal maps lifts to a unique equivariant state-preserving isomorphism inducing that identification. No crossing-to-associativity implication is used.
* **Theorem 2.** For quantum associative data, there is a necessary and sufficient test for realization. Once the elementary slice identities of §3 hold, it consists of uniform bounds on finite scalar matrices made from the three-point forms and the known representation slices. There is no separate boundedness hypothesis on the unsliced product. The construction below proves faithfulness, the specified modular structure, and that both proposed coactions land in the correct von Neumann tensor products.
* **Theorem 3 (main spectral result).** For either range of $b$, the quantum product forces the matrix-valued local limit (1) below. This result already follows from a reflected family of quantum four-point equations. It does not require Theorem 2's bounds. In particular it supplies a test that any proposed match of sphere data in this regime must pass.
* **Theorem 4.** Under explicit single-block assumptions, real-point evaluation by common chiral tensors suffices for the entire forward map. In particular a Baire and normal-family argument gives absolute convergence uniformly on compact subsets of the product of universal covers. See §8 also for related work on other Physics Commons cards.

Here is the precise local limit. Fix any finite list of **distinct ordered pairs** $P=(j,k)$ of primary indices with all four chiral labels principal, including the endpoint 0. The outputs can have arbitrary allowed labels. In particular, no gap between the complementary labels $i\sigma,\ 0<\sigma<A$ and the trivial representation is needed on either side. The statement concerns the explicit quantum equations, conditional on the product dictionary when interpreted for bulk spaces.

For a principal-principal output put $m=(\nu_i^L,\nu_i^R)$. Use the input orders

$$
 (a_L,d_L)=(\nu_j^L,\nu_k^L),\qquad (a_R,d_R)=(\nu_k^R,\nu_j^R).
$$

For real $m_c\ge0$ in chirality $c$ define

$$
 p_{ad}(m_c)=\frac{s_b(a-d-m_c)}{s_b(a-d+m_c)},\qquad
 \gamma_{ad}(m_c)=p_{ad}(m_c)e^{-i\pi(m_c^2/2+(a+d)m_c)} .
$$

These are phases. Let

$$
 v_{iP}=C_{ijk}\prod_{c=L,R}
   N_b(m_c,a_c,d_c)\, e^{-\pi Q m_c}\gamma_{a_c d_c}(m_c).
$$

Here $N_b$ is the symmetric factor multiplying the raw kernel (7.8). In the notation of [M, §7.5, (7.41)–(7.42)](https://arxiv.org/html/2611.06907v1#S7.SS5), with $u=\sum_j\nu_j$ and the source's Barnes double gamma, it is

$$
 N_b(\nu_1,\nu_2,\nu_3)=
 \frac{\big[\Gamma_b(Q)^3\prod_{j=1}^3\Gamma_b(Q+2i\nu_j)\Gamma_b(Q-2i\nu_j)/\Gamma_b(2Q)\big]^{1/2}}
 {\Gamma_b(A-iu)\prod_{j=1}^3\Gamma_b(A-iu+2i\nu_j)} .
$$

Equivalently, remove both $N_b$'s and replace $C_{ijk}$ by the coefficient of the two raw kernels in the product. This prescription fixes the normalization without requiring a double-gamma convention.

For any bounded rectangle $B\subset\mathbb R^2$ with positive side lengths, as $\min(t_L,t_R)\to+\infty$,

$$
 \boxed{\displaystyle
  \sum_{i:\ m\in t+B}\overline{v_{iP}}v_{iP'}
       \longrightarrow |B|\,\delta_{PP'}.}                       \tag{1}
$$

Only principal-principal outputs enter this sum. There is no restriction on the ratio of the two translations. The assertion also holds against continuous compactly supported test functions, with area replaced by their integral.

Consequently every sufficiently far translated such window contains a coefficient matrix of full column rank. For $j\ne k$, take the two columns $(j,k),(k,j)$. Their normalizing phases coincide, since $p_{ad}(m)/p_{da}(m)=1$ by reflection. All other normalization factors agree by symmetry. Thus (9.64) gives limiting diagonal mass $|B|/2$ in **each** parity of $s_i+s_j+s_k$. This excludes even a succession of fixed-size holes in one parity. For $j=k$ only the even parity is allowed. These windows have fixed widths in the two momenta. Their widths in $h$ grow linearly with the corresponding momenta.

For context, [universal heavy-operator dynamics, §4.1](https://arxiv.org/pdf/1912.00222) gives an averaged heavy-channel prediction via Virasoro fusion, and [asymptotic bounds in 2D CFT, §2](https://arxiv.org/pdf/2011.02482) treats Tauberian estimates for identical external scalars. Our claim is the specific matrix limit from quantum associativity, including the independent window translations and its proof below. We make no priority claim for the physical prediction of a universal averaged density.

## 2. The product and uniqueness

Use the dense space $\mathcal D=\bigoplus_i^{\rm alg} E_i$, with the completed test space in each summand as in [M, (7.12)–(7.15), (9.19)]. For nontrivial labels the chiral test functions are entire, rapidly decreasing on every bounded horizontal strip. For a trivial label use $\mathbb C$. We use the following explicit parts of the proposed dictionary.

1. In the real embeddings (9.13), $J=\oplus_i(J_{\nu_i^L}\otimes J_{\nu_i^R})$, $D=\oplus_i(\nabla_{\nu_i^L}\otimes\nabla_{\nu_i^R}^{-1})$, $S=JD^{1/2}$, $S^*=JD^{-1/2}=DS$. Here $J$ is a conjugation, $JDJ=D^{-1}$, and $S,S^*$ preserve $\mathcal D$. For a realization these are the modular conjugation, modular operator, Tomita operator and its antilinear adjoint, respectively. See (6.19), (6.22), (9.13), (9.16), (9.21)–(9.22). In Fourier variables $D$ multiplies by $e^{2\pi Q(p_L-p_R)}$, omitting trivial variables. The chiral measure is $|s_b(p+\nu)|^2dp$ by (6.2), with positive locally smooth density. In particular $\mathcal D$ is a core for both $S$ and $S^*$. Indeed truncate the direct sum and the momenta in the graph norms, then approximate on boxes by smooth compactly supported functions, using finite sums of products of such functions. The graph weights on each box are bounded above and below. Inverse Fourier transformation of these test functions gives strip-rapid entire functions by integration by parts.
2. Denote the three-point form, **including** the constants, by $\tau(x,y,z)$. In each triple it is $C_{ijk} T_L\boxtimes\widetilde T_R$ of (9.28), (9.31), with the right order reversed. Its product components $M_i(x,y)\in E_i$ are determined by

$$
 \langle h,M_i(x,y)\rangle=\tau(Sh,x,y),\qquad h\in E_i .          \tag{2}
$$

For a realization this follows simply from $L(h)^*=L(Sh)$, $L(h)\Omega=h$, where $L(h)$ is the bounded lift, and the definition of a three-point correlation. Thus $M(x,y)=(M_i(x,y))_i=L(x)y$. Formula (9.33) uses $T^{\nu_i^L}_{\nu_j^L,\nu_k^L}$ on the left and $T^{\nu_i^R}_{\nu_k^R,\nu_j^R}$ on reversed inputs on the right. In particular the scalar on the right is not complex conjugated.
3. The canonical implementing unitaries in (9.4)–(9.8) have the prescribed block representations. Existence and irreducibility of the representations actually used, their inequivalence for distinct labels and the reality conventions are ambient assumptions where needed. We use the factorization specified in the question. We do not prove [M, Claims 5.11, 6.4 or Conj. 7.21] or assume completeness of the unitary dual.

**Proof of Theorem 1.** The weight map is injective on the specified label set. Conjugate one GNS space by the indicated block orthogonal identification. It fixes $\Omega$, intertwines both implementations and preserves $S$. Equation (2) identifies every matrix element of every lift on the dense space $\mathcal D$. Boundedness identifies the operators.

Here is why a larger algebra cannot be hidden beyond these lifts. In either realization let $B\subset N$ be the von Neumann algebra generated by the lifts. Given $a\in N$, the core property gives $b_n=L(x_n)\in B$ with $b_n\Omega\to a\Omega$ and $b_n^*\Omega\to a^*\Omega$. For $u\in B'$, $z\in N'$,

$$
 \langle z\Omega,a u\Omega\rangle
 =\lim_n\langle z b_n^*\Omega,u\Omega\rangle
 =\lim_n\langle z\Omega,u b_n\Omega\rangle
 =\langle z\Omega,u a\Omega\rangle .
$$

The subspace $N'\Omega$ is dense since its closed span has a projection in $N$ fixing the separating vector $\Omega$. Hence $[a,u]\Omega=0$. Apply this to $ab$ for each $b\in B$. Then $[a,u]b\Omega=0$, and $B\Omega$ is dense. Thus $a\in B''=B$. No uniform bound on the approximating sequence was needed.

The identified algebra, vector state and (9.4) give the asserted isomorphism. Any isomorphism inducing the chosen identification must send each lift to the specified lift by separation, proving uniqueness. Conversely a state-preserving equivariant isomorphism implements a unitary on GNS spaces intertwining the representations and the Tomita operators, hence their polar conjugations. Schur's lemma gives a unitary matrix on each multiplicity space, real because of the conjugations, and the vacuum is fixed. This also identifies the automorphism group with the orthogonal stabilizer of the data. $\square$

## 3. A criterion for existence

The precise hypotheses here matter. We work with the ambient representation and test spaces of §2, the elementary data conditions (9.63), (9.66), selection, discreteness and unique vacuum. Use the spectral definition of braided commutativity (9.60)–(9.65) as in the card. Take the continuous component maps (2). Assume covariance under simultaneous real modular translations $D^{it}M_i(x,y)=M_i(D^{it}x,D^{it}y)$, with the output block on the left. We also use the following identities on tests.

$$
 \begin{aligned}
 M(x,\Omega)&=M(\Omega,x)=x,\qquad \tau(\Omega,x,y)=\langle Sx,y\rangle,\\
 \tau(a,b,c)&=\tau(b,c,Da),\qquad
 \overline{\tau(a,b,c)}=\tau(Sc,Sb,Sa).
 \end{aligned}                                                       \tag{3}
$$

These are algebraic inputs, as are the component formula (9.33) and translation covariance of its kernels when used in §4. In [M] the relevant chiral identities are (7.46), (7.48), (7.53), (7.55)–(7.56). Reversal on the right changes $\nabla$ into $\nabla^{-1}$ in the rotation and $S_\nu$ into $S_\nu^*$ in reality. For the latter, applying the rotation three times gives invariance under simultaneous $\nabla$, and $S_\nu^*=\nabla S_\nu$. We require the displayed identities themselves, without relying on an unproved continuation of a kernel.

We spell out quantum associativity in the form used here. From (2)–(3), componentwise,

$$
 S M_i(x,y)=M_i(Sy,Sx).
$$

Indeed for $h\in E_i$, since $SS^*=D^{-1}$ on tests, we have

$$
 \begin{aligned}
 \langle S M_i(x,y),h\rangle
   &=\langle S^*h,M_i(x,y)\rangle
     =\tau(D^{-1}h,x,y)=\tau(x,y,h)\\
   &=\overline{\tau(Sh,Sy,Sx)}
     =\langle M_i(Sy,Sx),h\rangle .
 \end{aligned}
$$

For any four tests $a,b,c,d$, the two contractions in (9.39), including coefficients, are

$$
 \sum_i\langle M_i(Sb,Sa),M_i(c,d)\rangle,\qquad
 \sum_i\langle M_i(Sc,Sb),M_i(d,Da)\rangle .                      \tag{4}
$$

To check the orders, the first contraction is $\tau(a,b,M_i(c,d))$ summed over $i$. Rotate the last entry to the front, or use
$\tau(a,b,h)=\langle S M_i(a,b),h\rangle$ from reality. The second is $\tau(a,M_i(b,c),d)=\tau(M_i(b,c),d,Da)$. In the reversed chiral sector the first contraction initially fuses the other pair. The identity $D_\nu(u,v)=\langle S_\nu u,v\rangle$ and (7.48), (7.55) give equivalently $T(f,g,h)=D_\nu(T(f,g),h)$, with the matched labels implicit, so the same edge contraction results. This proves (4) on simple tensors, and on individual components by test continuity. Taking $a=Sy,b=Sx,c=x',d=y'$, the diagonal $x'=x,y'=y$ gives square summability by convergence of the first sum. In particular the hypothesis needed in what follows is exactly

$$
 M(x,y)\in K,\qquad
 \langle M(x,y),M(x',y')\rangle
   =\langle M(Sx',x), M(y',S^*y)\rangle .                        \tag{5}
$$

This follows from (9.39) with the stated identities. Conversely (5) gives (4) on tests by substitution. In a realization (5) also follows by moving the first adjoint in the vacuum four-point function to the end using the modular rotation. The square sums and inner products in (5) are Hilbert space expressions throughout.

### Slice inputs and finite inequalities

Let $H$ denote the quantum group Hilbert space, $M_G$ its von Neumann algebra. On $H\otimes K$ perform the following test separately for $W=U_L^*$ and $W=(U_R)_{21}$, using the block unitaries of (9.7)–(9.8) before constructing any action. Choose an orthonormal basis $e_r$ in $H$ whose matrix slices $W_{pq}=(\omega_{e_p,e_q}\otimes{\rm id})W$ preserve the tests. This is the test-preservation input of [M, (7.19)–(7.20)], only on the representations in use. The slice conditions are

$$
 \begin{aligned}
 S W_{rp}h &= W_{pr}Sh,\\
 \lim_{n\to\infty}\sum_{r,s\le n}
  \tau(W_{pr}a,W_{rs}x,W_{sq}y)&=\delta_{pq}\tau(a,x,y).
 \end{aligned}                                                       \tag{6}
$$

The second is the ordered three-point instance of (7.31) on the left, (7.30) in reversed order on the right. These are explicit tests on the input, or can be taken as assumptions. In particular we do not infer them merely from formal invariance of a distribution.

**Theorem 2, precise version.** Under (2)–(5), the simultaneous modular covariance just specified and test preservation, realization with the specified dictionary is equivalent to (6) and the following bounds for the two $W$'s. For each fixed $x\in\mathcal D$ there is a finite $B_W(x)$, independent of the cutoffs, such that

$$
 \left|\sum_{r,s=1}^n \tau(Sh_r,W_{rs}x,y_s)\right|^2
 \le B_W(x)^2\,\sum_r\|h_r\|^2\sum_s\|y_s\|^2
 \quad(n\ge1,\ h_r,y_s\in\mathcal D).                             \tag{7}
$$

Equivalently choose any finite orthonormal test families on the output and input sides, form the rectangular scalar matrix with the indicated entries indexed by basis vector and group index, and test $B_W(x)^2 I-F^*F\ge0$. Gram–Schmidt on finite spans gives equivalence. There is no sum over a completed basis of intermediate representations in a matrix entry. In fact the optimal bound for either $W$ equals the norm of the reconstructed lift.

**Necessity.** In a realization, denote the action in group-first order by $\beta$, flipping the right action. Then $\beta(L(x))=W(1\otimes L(x))W^*$. Its $rs$ entry belongs to $N$ and sends $\Omega$ to $W_{rs}x$, since $W$ fixes $H\otimes\Omega$. It therefore equals $L(W_{rs}x)$. Taking adjoints gives the first part of (6). Inserting two finite basis projections between the three bounded operators $\beta(L(a)),\beta(L(x)),\beta(L(y))$ and taking vacuum entries gives the second part by strong convergence and state preservation. Compressing $\beta(L(x))$ gives (7).

**Sufficiency.** The bounded form (7) defines $X_W(x)$ on $H\otimes K$ with entries given weakly by (2) for $W_{rs}x$. Compress it on both sides by the first $n$ group coordinates, and evaluate between $W(e_p\otimes h)$ and $W(e_q\otimes y)$. Using the first identity of (6), the limit by the second is

$$
 \langle e_p\otimes h,W^*X_W(x)W(e_q\otimes y)\rangle
       =\delta_{pq}\tau(Sh,x,y).
$$

In particular the right side at $p=q$ defines a bounded operator $L(x)$ on $K$, $L(x)y=M(x,y)$ on tests, and

$$
 X_W(x)=W(1\otimes L(x))W^*,\qquad X_W(x)_{rs}=L(W_{rs}x).        \tag{8}
$$

This is also the equality of optimal bounds. Each $L(x)\Omega=x$, $L(\Omega)=1$, and reality gives $L(x)^*=L(Sx)$ by (2). If continuity in the test topology is desired, the graph on each Fréchet summand is closed by the continuous matrix entries (2), hence the lift is continuous there.

Let $N=\{L(x):x\in\mathcal D\}''$. We prove separation and identify its modular operators without presupposing affiliation of any formal product. For $y\in\mathcal D$, put $R_y z=M(z,y)$ initially on $\mathcal D$. By (3),

$$
 \langle h,R_y z\rangle=\tau(Sh,z,y)
   =\tau(D^{-1}y,Sh,z)=\langle M(h,S^*y),z\rangle .
$$

Thus $R_y$ has densely defined adjoint. It is actually bounded. To see this, simultaneous real modular translations preserve the trilinears, by the difference kernels (7.8), (7.42) and the translation-invariant pairing (7.34), with the opposite translation on the right. Equivalently we use

$$
 D^{it}M_i(x,y)= M_i(D^{it}x,D^{it}y)
$$

where the left side uses the output block. This also holds by continuation wherever the kernels are defined by continuation of the identities. It implies the same identity at powers $\pm1/2$ by testing against dense compact Fourier tests and analytic continuation, since the translated inputs are entire in the test topology by (7.15) and the individual component maps are continuous. Consequently
$J M_i(x,y)=M_i(Jy,Jx)$ by $J=SD^{-1/2}$, so $R_y=J L(Jy)J$ on tests and extends boundedly.

For $h,z\in\mathcal D$, apply (5) to the inputs $h,S^*y,x,z$. Since $(S^*)^2=1$, this gives

$$
 \langle R_{S^*y}h,L(x)z\rangle
 =\langle M(Sx,h), M(z,y)\rangle
 =\langle h,L(x)R_y z\rangle .
$$

Hence $R_y\in N'$. As $R_y\Omega=y$, the vacuum is separating as well as cyclic. The vector state is faithful and normal. The closed Tomita operator contains $S$ by the core in §2. Its antilinear adjoint contains $S^*$, because $R_y$ commutes with $N$ and $R_y^*\Omega=S^*y$ on the same core (test against $a\Omega,\ a\in N$). Thus equality holds, and polar decomposition gives precisely $J,D$.

By (8), the conjugations of the generators have all entries in $N$, and belong to $M_G\bar\otimes B(K)$. They commute with $1\otimes N'$ and with $M_G'\otimes1$, hence belong to $M_G\bar\otimes N$ by the von Neumann tensor commutant theorem. Normality gives the same inclusion on $N$. Undo the right flip. The resulting maps (9.4) are normal injective unital star homomorphisms. Coassociativity follows by substituting $(\Delta\otimes{\rm id})U_L=U_{L,13}U_{L,23}$ and $({\rm id}\otimes\Delta)U_R=U_{R,12}U_{R,13}$ into their conjugations. They commute by (9.5) on the block representations. They preserve the state since $W$ fixes $H\otimes\Omega$. Applying each conjugation to $e\otimes\Omega$ gives $W(e\otimes a\Omega)$ on input $a$, proving these are the canonical GNS implementations.

A common fixed element sends the vacuum to a joint invariant vector, hence to a scalar vacuum by the prescribed irreducible blocks. Separation gives joint ergodicity. The discrete decomposition, the polar operators and $L(x)\Omega=x$ give spectral compactness, symmetry and regularity. Equations (2)–(3) realize the correlations. The two series (9.60)–(9.61) agree componentwise by integrality and exchange and converge in norm by (5). This is braided commutativity in the stated spectral convention. Uniqueness follows from Theorem 1. $\square$

The reduction replaces a search for an algebra and coactions by scalar tests. It leaves open whether quantum associativity forces the uniform estimates.

## 4. Why translated products measure the vacuum

For Theorem 3 it suffices to assume (5), the product formula (9.33) on the indicated principal inputs, and covariance of these component maps under simultaneous translations in each chirality. In particular the theorem applies to bulk realizations with that dictionary. One can alternatively start directly with (9.39) and the identities in §3 giving (5). No representation slice assumptions, fusion transforms or Plancherel theorem for the quantum group enter the proof.

Write $T_t$ for the direct sum of translations taking the left argument $u$ to $u-t_L$ and the right argument $v$ to $v+t_R$, acting trivially on trivial sectors. These are unitary by the Fourier norms. They commute with $S^*$ by (6.19), since the Fourier conjugation reverses momentum. The kernels only see differences, including for an intermediate vacuum, so

$$
 M(T_t y',S^*T_t y)=T_t M(y',S^*y).
$$

Here $y,y'$ can be in different principal-principal sectors. In this covariance statement, complementary outputs, even those from cross products of the chosen pairs, only need the simultaneous real shift. For two real inputs and an output $i\sigma,\ 0<\sigma<A$, the contours in §6 below establish it directly.

As both translations go to $+\infty$, $T_t$ converges weakly to the vacuum projection. On each nonvacuum block this is the Riemann–Lebesgue lemma applied to a Fourier-space $L^1$ product, including the density. It holds if just one variable is present. Finite block approximation and unitarity give the direct sum assertion. Therefore by (5)

$$
 \begin{aligned}
 \langle M(x,T_t y), M(x',T_t y')\rangle
 &=\langle M(Sx',x), T_t M(y',S^*y)\rangle\\
 &\longrightarrow \langle x,x'\rangle\langle y,y'\rangle .         \tag{9}
 \end{aligned}
$$

Indeed the two vacuum coordinates are $\langle x',x\rangle,\langle y,y'\rangle$. The first line is uniformly bounded for **all** $t$ with the packets fixed. This identity is the source of both positivity bounds and normalization. In particular we do not interchange a limit with the unbounded spectral sum by fiat.

## 5. Scalar kernel estimates

The remaining argument proves (1). We give details because an almost-everywhere identity in a continuous intermediate momentum would not justify evaluation at the discrete spectrum.

### 5.1 The double sine

Use $s=s_b$ of [M, (5.29)–(5.35)] in either parameter range. In $|\Im z|<A$,

$$
 s(z)=e^{-i\pi(Q^2-2)/24-i\pi z^2/2}
 \exp\int_{\mathbb R+i0}\frac{e^{-2ixz}}{4\sinh(bx)\sinh(x/b)}\,\frac{dx}{x}.
$$

The contour goes above zero. We record the estimates with a derivation. Reflection $s(z)s(-z)=1$ follows by reflecting the contour and taking the residue at zero (the integral exponents add to $i\pi z^2+i\pi(Q^2-2)/12$). The two hyperbolic sines on the real axis are real or conjugate to one another, and complex conjugation with reflection of the contour gives $\overline{s(z)}s(\bar z)=1$. Moving the contour to a small fixed positive height shows that as $\Re z\to-\infty$ the integral is exponentially small on closed substrips. Reflection gives the other end. Thus, with unimodular constants $c_+=c_-^{-1}$,

$$
 s(z)=c_\pm e^{\pm i\pi z^2/2}(1+O(e^{-\kappa|\Re z|}))
                  \quad(\Re z\to\pm\infty).                       \tag{10}
$$

For clarity, a continuation just beyond the strip is sufficient. The shift rule is

$$
 \frac{s(z+ib/2)}{s(z-ib/2)}=\frac1{2\cosh(\pi b z)}
$$

and likewise for $b^{-1}$. First suppose $b>0$. For the ratio of the integral exponentials, the log derivative is
$-i\int_{\mathbb R+i0} e^{-2ixz}/\sinh(x/b)\,dx$. For real $z<0$, closing upwards gives $2\pi b\sum_{n\ge1}(-1)^n e^{2\pi bnz}$ (use horizontal edges at half-integral pole heights, then send the height to infinity). Integrating from $-\infty$ gives $-\log(1+e^{2\pi bz})$. The elementary prefactor contributes $e^{\pi b z}$ to the ratio. For real $z$ the multiplicative shift identity with the cosh moved to the left extends to $\Re b>0$ by holomorphy. Indeed both shifted integrals converge locally uniformly there, since their arguments lie strictly inside $|\Im z|<\Re(b+b^{-1})/2$. The indentation can be chosen locally uniformly. The identity then extends in $z$ on the overlap of the strips. This proves the rule also on the specified unit arc.

The zeros of the cosh in the upper-edge continuation occur at $i b/2+i(n+1/2)/b$, with consecutive imaginary parts separated by $\Re(1/b)>0$. It follows by one shift near the upper boundary and reflection near the lower that on $|\Im z|\le A+\delta$, for sufficiently small $\delta>0$, the sole pole is simple at $iA$ and the sole zero simple at $-iA$. Formula (10) remains uniform there at large real parts by the same shift rule, since $2\cosh(\pi b z)$ is asymptotic to $e^{\pm\pi b z}$ at the respective ends. In particular away from the pole and zero

$$
 |s(X+iY)|\asymp e^{-\pi Y|X|}.                                    \tag{11}
$$

Combining the two shifts gives $s(z+iA)/s(z-iA)=[4\sinh(\pi bz)\sinh(\pi z/b)]^{-1}$. Reflection now gives $|2\pi\,{\rm Res}_{iA}s|=1$, and the reciprocal has the same absolute residue at $-iA$.

### 5.2 Location of a translated product

Fix real $a,d\ge0$, put $c=(a+d)/2$, and let $f,g$ be Gaussians $C\exp(-\lambda u^2+\zeta u)$, $\lambda>0$, $\zeta,C\in\mathbb C$, or finite sums of them. For real output $m\ge0$ denote by $K_m^t(z)$ the following integral with $u\in\mathbb R-i\epsilon,\ v\in\mathbb R+i\epsilon$, $0<\epsilon<A/2$:

$$
 \int f(u)g(v-t)
 \frac{s(u-v-m-c+iA)}{s(u-v+c)}
 \frac{s(z-u+m/2-a/2+d)}{s(z-u-m/2+a/2-iA)}
 \frac{s(z-v+m/2-d/2+iA)}{s(z-v-m/2-a+d/2)}\,du\,dv .             \tag{12}
$$

Here $z$ is real. The raw intertwiner (7.8) is $p_{ad}(m)K_m^t$. This is precisely the contour of (7.43). Gaussian decay and (11) allow movement among the indicated heights by Cauchy's theorem. On the right, the first input is translated by $-t_R$ and the second is fixed. Adding $t_R$ to both input coordinates and the output gives (12) with $t=t_R$. This change of output coordinate is common to all pairs.

**Localization lemma.** For some positive $C_0,\lambda_0$ depending on the fixed packets and labels,

$$
 e^{\pi Qm}|K_m^t(z)|
 \le C_0 \exp[-\lambda_0(|m-t|+|z-m/2|)]\qquad(m,t\ge0).            \tag{13}
$$

**Proof.** Use small $\epsilon>0$ with $8\epsilon<\min(A,\delta)$. Set

$$
 D_0=m-t,\quad E=z-m/2,\quad F=z-t+m/2=E+D_0,\quad
 H=|E|+|F|-|D_0|\ge0.
$$

On lines with $\Im u=\alpha,\ \Im v=\beta$, including the vertical edges below, (11) bounds the scaled integrand by

$$
 C e^{-\lambda((\Re u)^2+(\Re v-t)^2)}e^{-\pi L},\quad
 L=A(|E|+|F|-D_0)+\alpha U-\beta V,                               \tag{14}
$$

where

$$
 U=m-|E+m|+|E|=2\min(m,(-E)_+),\qquad
 V=m-|F-m|+|F|=2\min(m,F_+).
$$

This applies wherever the arguments stay a fixed distance from singularities of the ratios. To see the cost, replace $\Re u,\Re v$ by $0,t$ and drop the fixed shifts in real arguments. The error is bounded by a constant times $1+|\Re u|+|\Re v-t|$ in the exponent and is absorbed into the Gaussian. The three costs before subtracting $Qm$ are

$$
 (A+\alpha-\beta)(m+t)+(\beta-\alpha)t,\quad
 -\alpha|E+m|+(A+\alpha)|E|,\quad
 (A-\beta)|F|+\beta|F-m|.
$$

This proves (14).

On the starting lines $(-\epsilon,\epsilon)$, $U+V\le 2(|E|+|F|)$. For $D_0\le0$, $L\ge(A-2\epsilon)(|E|+|F|)+A|D_0|$. For bounded positive $D_0$ this also gives the desired decay up to a fixed constant. Suppose now $D_0>0$ large. Everywhere on the original contours

$$
 L\ge (A-2\epsilon)H-2\epsilon D_0 .
$$

The integral outside $|\Re u|,|\Re v-t|\le D_0/8$ consequently has Gaussian suppression in $D_0$, as well as exponential decay in $H$.

On this central rectangle, if $E\le-D_0/2$, move only the $u$ segment to $\alpha=4\epsilon$. Otherwise $F>D_0/2$, and move only the $v$ segment to $\beta=-4\epsilon$. Include the two vertical joining edges in either case. The first numerator's real argument is at most $-t-m+D_0/4-c$. The potentially singular second denominator in the first move has real argument $\le-3D_0/8+a/2$, and the third numerator in the second move has real argument $\ge3D_0/8-d/2$. The unmoved factor stays on its safe line, all other arguments stay in the interior strip. This justifies the moves at large $D_0$. On the vertical edges (14) gives $L\ge(A-8\epsilon)H-8\epsilon D_0$, paid for by the Gaussian at the endpoint. On the new horizontal segment in the first case $U\ge D_0$, $V\le2(D_0+H)$ since $m\ge D_0$. In the second case $V\ge D_0$, $U\le2(D_0+H)$. Both give

$$
 L\ge(A-2\epsilon)H+2\epsilon D_0 .
$$

Since $|E|\le D_0+H$, integration proves (13). $\square$

### 5.3 Profile and pole normalization

Write $r=m-t,\ w=z-m/2$ and remove a common oscillatory factor by defining

$$
 P_{ad,m,t}(w)=e^{\pi Qm+i\pi(m^2/2+(a+d)m)} K_m^t(m/2+w).
$$

The dependence on $f,g$ is implicit. As $m,t\to\infty$, uniformly on compact $r$-sets in $L^2(dw)$,

$$
 P_{ad,m,t}(w)\;-\;c_0\, (U_{ad}f)(w)(V_{ad}g)(w+r)\ \longrightarrow 0, \tag{15}
$$

where

$$
 \begin{aligned}
 c_0&=e^{i\pi(A^2+2icA)/2},\\
 U_{ad} f(w)&=\int_{\mathbb R-i\epsilon} f(u)
 \frac{\exp\{\tfrac{i\pi}{2}[(w-u-a/2+d)^2-(4c-2iA)(w-u)]\}}
      {s(w-u+a/2-iA)}\,du,\\
 V_{ad} g(W)&=\int_{\mathbb R+i\epsilon} g(y)
 \exp\{\tfrac{i\pi}{2}[(W-y-a+d/2)^2+(4c-2iA)(W-y)]\}
 s(W-y-d/2+iA)\,dy .
 \end{aligned}                                                       \tag{16}
$$

In fact set $v=t+y,\ e=w-u,\ l=w+r-y,\ R=l-e$. The four large arguments of $s$ contribute, in units of $i\pi/2$, the polynomial

$$
 -(-2m+R-c+iA)^2+(-m+R+c)^2
 +(m+e-a/2+d)^2+(-m+l-a+d/2)^2 .
$$

Its $m$-terms are $-m^2+[-2(a+d)+4iA]m$, and the remainder is
$A^2+2icA+(4c-2iA)(l-e)+(e-a/2+d)^2+(l-a+d/2)^2$.
The constants in (10) cancel. This proves the pointwise assertion using (14) on the original lines for bounded $r,w$, by first restricting the Gaussians to a large box with uniformly small tail. Equation (13) then gives (15) and continuity of the profile in $r$. In particular the limiting product has the same exponential envelope in $|w|+|r|$.

The following way of testing (15) avoids any assumption of invertibility of a fusion transform. For ordinary Gaussians $F_0,G_0$ put

$$
 f_n(u)= e^{2\pi i n(u-a/2)} F_0(u-a/2),\qquad
 g_n(y)= e^{-2\pi i n(y+d/2)}G_0(y+d/2).
$$

There is a phase $b_{ad}$, independent of $n,F_0,G_0$, such that

$$
 c_0(U_{ad}f_n)(w)(V_{ad}g_n)(w+r)
  = b_{ad}e^{-2\pi i n r}F_0(w)G_0(w+r)
       + O(e^{-2\pi\epsilon n} e^{-c_1(|w|+|w+r|)}) .             \tag{17}
$$

Indeed move the first contour to $+i\epsilon$, the second to $-i\epsilon$. Their single crossed poles occur at $u=w+a/2,\ y=W-d/2$. Gaussian decay justifies removal of the vertical edges. On the new lines the kernels in (16), as functions of the real differences $X=\Re(w-u)$ or $X=\Re(W-y)$, have exponential decay in both directions. Up to a constant their bounds by (11) are respectively

$$
 e^{-\pi[(A+\epsilon)|X|+(A-\epsilon)X]},\qquad
 e^{-\pi[(A+\epsilon)|X|-(A-\epsilon)X]} .
$$

Thus each shifted integral is $O(e^{-2\pi\epsilon n})$ times an exponentially decreasing function of its real output. For the residues the absolute factors, including $2\pi$, are $e^{\pi A a/2}$ and $e^{\pi A d/2}$ by §5.1. Their product times $|c_0|=e^{-\pi Ac}$ is one. This proves (17). In particular no unknown isometry constant enters the limit.

## 6. Control of the other labels

For each input pair use a modified coefficient $v_{iP}$ also outside the principal-principal region for purposes of estimates only. For each nontrivial complementary output $\nu=i\sigma$, put the factor $N_b(\nu,a,d)p_{ad}(\nu)$ in the coefficient and leave the kernel integral (12) with $m=\nu$ as profile, without translating its output by $m/2$. Keep the common real shift in the right sector described after (12). For a trivial output put factor 1 in the coefficient and use the ordered pairing $D_{a,d}$ of (7.33) as profile. When $a\ne d$ this output is forbidden. In a principal sector use the earlier coefficient and the scaled profile of §5.3. The squared norm of each product component is now $|v_{iP}|^2$ times the two squared profile norms.

**Compact label control.** Fix any $0<\eta<A$. On $0\le\sigma\le A-\eta$ one may choose a common $(A-\eta)/2<\epsilon<A/2$ in (12). Indeed the imaginary parts of the three numerator and denominator pairs are

$$
 (A-2\epsilon-\sigma,-2\epsilon),\quad
 (\epsilon+\sigma/2,\epsilon-\sigma/2-A),\quad
 (A+\sigma/2-\epsilon,-\epsilon-\sigma/2).
$$

They lie strictly in the strip. Starting at $\sigma=0$, the same contours therefore implement the continuation. The differences of heights are $A-\sigma,A+\sigma,A+\sigma$. By (11) the kernel modulus is bounded by

$$
 C\exp[-\pi\eta(|\Re(u-v)|+|z-\Re u|+|z-\Re v|)] .
$$

The output norm is bounded by a constant times the ordinary $L^2$ norm uniformly, since $|s(p+i\sigma)|$ is uniformly bounded. Integrating against the packets gives a profile norm $O(e^{-c_2 t})$ for $t\ge0$ and continuity in $\sigma$ at fixed $t$, by dominated convergence and Plancherel for ordinary Fourier transform. For the trivial label the translated pairing tends to zero by the Riemann–Lebesgue lemma, and stays bounded. Covariance under simultaneous translations on the two inputs follows directly in all cases.

**Local positivity.** At each compact nontrivial label there are packet choices giving strictly positive profile norm at $t=0$. On the integration lines of (12) the kernel is continuous and nowhere zero for fixed real $z$. Gaussians centered at points on the two complex contours approximate point evaluation there after normalization, so some integral is nonzero. Continuity in $z$ and positivity of the Fourier density give the assertion. Norm continuity in a compact principal interval follows by the same integral bounds with bounded real shifts. The trivial allowed pairing is nonzero on Gaussian choices, since it is $\langle S_a f,g\rangle$ with dense Gaussian span in the second entry and injective $S_a$. For large principal labels (17) with any nonzero real Gaussians and fixed sufficiently large $n$ yields a uniform strictly positive lower bound for the profile norm for $|r|\le1$, by continuity, positivity of the limiting Gaussian overlap on this compact interval, and (15).

**Endpoint lemma.** The same two conclusions needed for (18), a uniform upper bound decreasing to zero as $t\to\infty$ and a positive lower bound at $t=0$ for some packets, hold all the way to $\sigma\uparrow A$ after a scalar rescaling depending only on the labels. We give the details, since the crude bound using $\eta$ loses uniformity here.

Put $q=A-\sigma>0$, $U=u+iA/2,\ V=v-iA/2$, and start with $\epsilon=A/2-q/4$. In these variables the numerator and denominator arguments of (12) are

$$
 \begin{array}{ll}
 U-V-c-iA+iq, & U-V+c-iA,\\
 z-U-a/2+d+iA-iq/2, & z-U+a/2-iA+iq/2,\\
 z-V-d/2+iA-iq/2, & z-V-a+d/2-iA+iq/2 .
 \end{array}                                                       \tag{21}
$$

Fix $0<h<\min(A,\delta)/8$ and $0<q<h/4$. Move $U$ from height $q/4$ to $h$, then $V$ from $-q/4$ to $-h$, including on the first residue. By (21) and §5.1 the only crossed poles, in order, are

$$
 U_*=z+a/2+iq/2,\qquad V_*=z-d/2-iq/2.
$$

The other poles in rows two and three have opposite heights, and $\Im(U-V)>0$ throughout, avoiding the first denominator pole. The first numerator is near the zero edge of the strip. Vertical ends disappear by Gaussian decay. This gives four terms, using the fixed lines and the one or two residues with their contour signs.

Each term is meromorphic in $q$ in a small disk about zero with pole order at most three, **uniformly for all packets in the sense of a common order**. To verify this, on the fixed lines singularities stay a positive distance away. With $U_*$ substituted, the remaining second numerator can have a simple pole from $d-a-iq=0$. With $V_*$ substituted, the third denominator can give one from $d-a+iq=0$. With both substituted the first denominator can give one from $a+d+iq=0$. Choose the disk small enough to avoid any nonzero such roots. The simple factors at zero are removed by $q^3$. Residue multipliers are constant since each crossed argument has slope of modulus one.

More explicitly, on a small fixed circle about zero these terms are bounded by $C e^{-c_4(t+|z|)}$ for $t\ge0$. Indeed (11) applied to (21) gives costs in units of $\pi$ of $\Re q$ on $|\Re(U-V)|$ and $2A-\Re q$ on each of $|z-\Re U|,|z-\Re V|$, up to bounded additive errors. For a residue the corresponding latter distance is bounded and its row is handled by the scalar bounds just described. The triangle inequality absorbs any growth from the first distance into the last two. The Gaussian factors then supply decay in $|\Re U|+|\Re V-t|$, including at substituted points. The sum of the four distances $|\Re U|,|\Re V-t|,|z-\Re U|,|z-\Re V|$ dominates $(|z|+t)/2$. Retain half the decay for integration. These estimates also give locally uniform integrable majorants after pole removal, so the asserted meromorphic continuation and the coefficient bounds follow from Cauchy's formula.

Let $k\ge-3$ be the smallest Laurent index giving a nonzero output function for some pair of Gaussian packets at $t=0$. Such an index exists by the point-evaluation argument at any sufficiently small positive $q$ and analyticity. Translations of a Gaussian are still in the allowed class. Hence no smaller index occurs at any $t$, and

$$
 q^{-k}K_{i(A-q)}^t(z)=L^t(z)+O(q e^{-c_4(t+|z|)}),\qquad
 |L^t(z)|\le C e^{-c_4(t+|z|)} .                                  \tag{22}
$$

The constants may depend on the fixed packets, while $k$ depends only on the labels and $b$. We shrink the disk if necessary.

The norm in the output Hilbert space uses the multiplier $|s(p+i(A-q))|$, comparable for $|p|\le p_0$ to $(p^2+q^2)^{-1/2}$ by the simple pole and uniformly bounded outside that interval. Fourier transforms in (22) obey the same bounds in $t$ for the supremum and first derivative, as well as in $L^2$, by integrating the exponential bound and using ordinary Plancherel. There are two cases.

* If $\widehat L^0(0)\ne0$ for some choice, use $q^{1/2-k}K_{i(A-q)}^t$ as the profile. The squared norm is $O(e^{-2c_4t})$ since $\int q/(p^2+q^2)\,dp=\pi$. For that choice at $t=0$, integrating over $|p|\le q$ gives a uniform positive lower bound.
* Otherwise $\widehat L^t(0)=0$ for every translated choice. Use $q^{-k}K_{i(A-q)}^t$. On $|p|\le p_0$ its transform is bounded by $C(|p|+q)e^{-c_4t}$, giving the same norm estimate. Choose packets with $L^0\ne0$. Its Fourier transform is nonzero on some interval away from zero where the multiplier has a uniform positive lower bound, giving the lower estimate.

In either case divide the complementary coefficient factor by the scalar used to rescale the profile. This changes no product and has no effect on the coefficients in (1). Together with compact label control away from the endpoint, this proves the endpoint lemma.

**Uniform mass bound.** Partition each sector into a bounded part (trivial, all complementary, and a sufficiently large bounded initial principal interval) and successive unit intervals of the remaining principal ray. Include $\sigma=0$ in the compactness argument. For the bounded part use the endpoint lemma close to $A$, and compactness on the remainder. Thus a finite collection of packets with $t=0$ suffices to give a common positive lower bound on the maximum of their norms. In each large interval take $t$ at its center and the same large-label packets. The selection rule removes forbidden trivial labels. Since we may choose the two sectors independently, the uniform bound in (9) for each of the finitely many packet choices gives

$$
  \sup_{\text{pairs of cells}}\ \sum_{i\ \text{in the cell pair}} |v_{iP}|^2 <\infty.     \tag{18}
$$

For finite packet families use the sum of squared norms to dominate the maximum. This argument also handles a compact chiral label set paired with arbitrarily large labels on the other side.

For fixed packets and $\min(t_L,t_R)\to\infty$, all components with at least one bounded-part coordinate have total squared norm tending to zero. In fact the corresponding profile norms tend uniformly to zero there, and the squared upper bounds on the other coordinate sum uniformly over its cells by (13). Use (18). The same deletion is valid in mixed inner products by Cauchy–Schwarz. For the remaining region, (13) and (18) also give uniformly vanishing tails as $\max_c|m_c-t_c|$ tends to infinity.

## 7. Identification of the translated measures

On the principal-principal region consider the measures

$$
 \mu_t^{PP'}=\sum_i \overline{v_{iP}}v_{iP'}\,\delta_{m-t}.
$$

By (18) and Cauchy–Schwarz their total variations on unit squares are uniformly bounded, independently of the center and $t$. Along any sequence with both coordinates tending to infinity they have a common vaguely converging subsequence for the finite list of pairs. For example use a countable dense family of compactly supported continuous tests on increasing boxes, diagonal extraction, and the Riesz representation theorem. Write $\mu^{PP'}$ for the limits, which retain uniform local variation bounds by testing on slightly enlarged boxes.

For $P$ choose arbitrary left and right Gaussian inputs in the orders of §1 and do the same for $P'$. Write

$$
 Z_{P,c}(w,r)=c_0(U_{a_c d_c}f_c)(w)(V_{a_c d_c}g_c)(w+r).
$$

Using (15) in (9), we obtain

$$
 \int \prod_{c=L,R}
       \langle Z_{P,c}(\cdot,r_c),Z_{P',c}(\cdot,r_c)\rangle_{L^2}
       \,d\mu^{PP'}(r)
   =\langle x,x'\rangle\langle y,y'\rangle .                      \tag{19}
$$

For clarity, the physical output changes of variables $z=m_c/2+w$ and the common right translation are identical for the two pairs. All scalar phases removed from the kernels have already been put into $v$. Thus the only $i$-dependence of the profile inner products is through $m$. On compact $r$-sets convergence is uniform and the limiting tests continuous. Outside them the exponential tails of §6 apply, so (19) follows by cutoff. This argument works for every fixed packet choice along the very same subsequence.

In both columns use (17), choosing the same $F_{0,c},G_{0,c}$ for the two pairs but shifting their inputs as prescribed for their own labels. The two phases $e^{-2\pi i n r_c}$ cancel in the inner product. The right side of (19) vanishes for distinct ordered pairs by orthogonality in at least one summand. For equal pairs it is the product of the four squared Gaussian norms, since real shifts and modulations are unitary for principal inputs. Send $n\to\infty$ **after** (19). The error in (17) integrated in $w$ against the leading term or another error is bounded by a constant times $e^{-2\pi\epsilon n}e^{-c_3|r|}$ for some $c_3>0$, hence disappears by the local variation bound. The remaining constant phase is one on the diagonal, and off-diagonal it multiplies a zero right side. Consequently

$$
 \int \prod_c H_c(r_c)\,d\mu^{PP'}(r)=\delta_{PP'}\prod_c\int H_c,\qquad
 H_c(r)=\int |F_{0,c}(w)|^2|G_{0,c}(w+r)|^2\,dw .                 \tag{20}
$$

These normalized overlaps include Gaussian approximate identities of arbitrary centers and arbitrarily small positive widths in both variables. Thus $\mu^{PP'}=\delta_{PP'}\,d^2r$. Explicitly integrate the centered identities against a compactly supported continuous function of the centers, then let the widths go to zero. The convolutions converge uniformly on compact sets, with uniformly summable Gaussian tails outside a larger box, justifying Fubini and the limit even for the complex measures.

Every subsequential limit being the same proves vague convergence. For rectangles approximate their indicators by continuous upper and lower cutoffs, using the zero area of their boundaries on the diagonal. Off the diagonal control boundary strips by Cauchy–Schwarz against the diagonal measures. This proves (1). Positive definiteness of the limiting Gram matrix gives the rank assertion. For the parity assertion the two $\gamma$ factors agree exactly after interchanging $a,d$, and exchange multiplies the coefficient by $(-1)^{s_i+s_j+s_k}$. Adding and subtracting the diagonal and off-diagonal limits gives the two stated masses. $\square$

### A consequence without weights

Fix one allowed ordered pair. Sum the diagonal weights over multiplicities at each distinct joint momentum. The largest such atom in $t+B$ tends to zero. Indeed cover $B$ by finitely many fixed squares of side $\ell$. The limsup of the largest atom is bounded by $\ell^2$ by (1), and $\ell$ is arbitrary. Consequently the number of **distinct** joint momenta coupled to the pair in that window tends to infinity. For unequal inputs the same holds separately in each exchange parity by the positive half-mass limits. In particular if $N_P(R)$ counts distinct coupled principal-principal momenta in $[R,2R]^2$, then

$$
 N_P(R)/R^2\ \longrightarrow\ +\infty .
$$

Tile by disjoint half-open unit squares, using the uniform meaning of the limit for both translations large. This excludes spectra supported on a bounded number of distinct points per unit square even with arbitrarily large finite multiplicities. It also excludes a spin-bounded spectrum as soon as one principal-principal input is present, by taking that input twice and translating along $(R,2R)$.

## 8. A conditional forward implication with normal convergence

Here we address the passage to **Virasoro** data. We separate a single-block input from the infinite-sum assertion. The latter will follow without a uniform choice of the common tensors.

**Public context.** A [related reconstruction submission for PC-13574](https://github.com/OpenRSI-Foundation/physics-commons/issues/11175) claims Conjecture 9.28 in its setting and was [listed as AI-checked](https://github.com/OpenRSI-Foundation/physics-commons/issues/11175#issuecomment-8164396887). Its [main proof, §§1–2](https://github.com/bochencs/pc13574-quantum-bulk-bispace-reconstruction-slb2r/blob/14a788e53f964b8838311f9315bb70c1ae8b731e/modules/PROOF-13574.md) uses reflected products and [compact-label packet estimates, §4](https://github.com/bochencs/pc13574-quantum-bulk-bispace-reconstruction-slb2r/blob/14a788e53f964b8838311f9315bb70c1ae8b731e/modules/COMPACT-13574.md), including the principal-input weight in (1). We claim no priority for reconstruction, that weight, or packet detection. The new target of §§4–7 is identification of the translated measures including the off-diagonal limits. That proof does not use the separate reconstruction claim.

A [submission for PC-13571](https://github.com/OpenRSI-Foundation/physics-commons/issues/8912), also [listed as AI-checked](https://github.com/OpenRSI-Foundation/physics-commons/issues/8912#issuecomment-8100706721), reports a common tensor under a single-block transform hypothesis and a failure of the reverse ordinary derivative-series conjecture. We do not take either review status as a proof. We give a precise implication with the following single-block hypotheses, so its application is separable from an audit of those submissions.

**Theorem 4.** Assume the product dictionary and absolutely convergent quantum equations (9.39) on completed tests. Use the chiral contractions (7.46), (7.48), (7.53), (7.55) and nonvanishing of admissible trilinears, as in the dictionary (a forbidden triple carries zero coefficient). Assume the following.

1. For each ordered chiral quadruple with no external vacuum, and each **real** $0<x<1$, a single test tensor realizes the two lists of blocks in (8.94), including every admissible vacuum. Only pointwise existence is required. Compare [the common-tensor statement and its input](https://github.com/bochencs/pc13571-virasoro-quantum-group-common-tensor-swappable-disproof/blob/6ebe349179b18ccc2179aec21cde48e4d480f77a/COMMON-13571.md).
2. For fixed nonvacuum external weights $h_1,\dots,h_4$, assume the usual single-block elliptic representation on the cover, $x=\lambda(\tau),\ q=e^{i\pi\tau}$,

$$
 G_{1234;h}(x)=(16q)^{h-A^2}
 x^{A^2-h_3-h_4}(1-x)^{A^2-h_2-h_3}
 \theta_3(q)^{12A^2-4\sum h_j} H_{1234;h}(q).
$$

Use continuation from the real interval. The prefactor apart from $(16q)^{h-A^2}$ is holomorphic and nonzero there and on the cover. Assume $H_h(0)=1$, holomorphy on the $q$-disk, continuous dependence in compact-open topology for $h>0$, at worst a finite-order meromorphic pole there in the parameter $h$ at 0, and local uniform boundedness in the disk for $h\to+\infty$. Use the normalized vacuum block separately where admissible. Use the ordinary double-transposition symmetry of $H$, including its admissible vacuum limit.

For the formula and recursion conventions see [the sphere recurrence, (44)–(51)](https://arxiv.org/pdf/1606.05324#page=11), reversing the order of external weights to the frame of [M]. The symmetry just used can equivalently be read from that coefficient recursion at generic parameters and continued. Exchanging the two external pairs exchanges the two fusion-polynomial factors. Reversing both pairs changes the signs of both difference variables, each giving the same sign $(-1)^{mn}$ by the symmetric node set at level $mn$. Their product is unchanged. These permutations generate the double transpositions. The analytic estimates motivating hypothesis 2 are stated in the [elliptic note, (A1)–(A3)](https://github.com/bochencs/pc13571-virasoro-quantum-group-common-tensor-swappable-disproof/blob/6ebe349179b18ccc2179aec21cde48e4d480f77a/ELLIPTIC-13571.md) and [central-charge extension, opening claims](https://github.com/bochencs/pc13571-virasoro-quantum-group-common-tensor-swappable-disproof/blob/6ebe349179b18ccc2179aec21cde48e4d480f77a/CENTRAL-13571.md). We explicitly retain the above hypotheses. No estimate on an OPE sum is included in them.

Then the Virasoro equations (9.73) hold with **absolute normal convergence** on products of the two universal covers. In particular, under these single-block inputs the assignment in Theorem 1 is an injection into the sphere data of Definition 9.29.

**Proof, including the right ordering.** In one chirality use $G^s_{1234}=G_{1234}(x)$ and $G^t_{1234}=G_{1432}(1-x)$, suppressing the intermediate index. For the reversed right order the two factors obey

$$
 G^s_{4321}=x^{h_3+h_4-h_1-h_2}G^s_{1234},\qquad
 G^t_{4321}=x^{h_3+h_4-h_1-h_2}G^t_{1234}.
$$

Indeed in the first equation only the power of $x$ changes. In the second compare the orders $4123$ and $1432$ at $1-x$. Their leading powers there agree, and the remaining $x$ powers differ by exactly the displayed exponent. Thus use the common tensor for the reversed labels, reverse the arguments back as in (9.35), and divide by that **same** scalar in both channels.

If an external label is trivial, each channel has at most one permitted intermediate **chiral weight**, since the other field at the trivial vertex determines it. The two chiral contractions reduce to the very same trilinear on the three remaining slots in order, multiplied by the scalar in the trivial slot. This follows by deleting the trivial leg using (7.46), (7.53) and $T(f,g,h)=D(T(f,g),h)$. It also holds after reversal. Further trivial entries reduce to the bilinear or the scalar, or both channels are forbidden. For example with two trivial entries the two nontrivial weights must agree in either channel. Choose a test on the remaining nonzero form with value one. Multiply it by the common scalar block in the original order. For a trivial entry in position $1,2,3,4$, respectively, the block is

$$
 x^{h_2-h_3-h_4}(1-x)^{h_4-h_2-h_3},\quad
 x^{h_1-h_3-h_4},\quad
 1,\quad (1-x)^{h_1-h_2-h_3}.
$$

These are obtained by deleting the identity in the normalized three-point function at $(\infty,1,x,0)$. Substitution of the forced intermediate weight gives the unit leading coefficient in either channel. For forbidden channels every term is already zero by selection. This handles chiral currents without invoking a nonvacuum common-tensor statement on a vacuum slot.

For two independent real cross ratios use the tensor product of the resulting tests, regrouped in external order. Permuting the factors of a completed projective tensor product is continuous with continuous inverse by its defining seminorms. Equation (9.39) at this one test gives both equality and absolute convergence on the whole open real square. This step requires no continuity of a choice $x\mapsto F_x$.

**Proof of normal convergence.** Work in one channel. The following argument applies to either channel using its own nome. For fixed external labels with no chiral vacuum slot, set $d(h)=1$ except near $h=0^+$, where $d(h)=h^{-k}$ if the actual pole order of the holomorphic-function-valued $H_h$ at zero is $k\ge1$. Use $d(0)=1$ for an admissible discrete vacuum. A bounded transition region between choices does not matter. The functions $H_h/d(h)$ form a locally bounded family whose compact-open closure contains **no zero function**. At infinity the value at $q=0$ is one, as it is away from a rescaling. At a pole the normalized family tends to its nonzero leading Laurent coefficient. At a removable point its limiting constant coefficient is one. The vacuum adds just one normalized function. Thus by Montel's theorem on every closed nondegenerate interval $J\subset(0,1)$,

$$
 \inf_h\int_J |H_h(r)|/d(h)\,dr>0 .                              \tag{23}
$$

Otherwise take a convergent subsequence with integral tending to zero. The limit vanishes on the interval, contradicting the identity theorem. No pointwise lower bound at large weight is needed.

Fix a compact subset of the two covers. Choose in each sector an interval of positive real nomes strictly above the maximum modulus for that compact set and strictly below one. Positive real nomes in $(0,1)$ correspond to the real cross-ratio interval by the elliptic uniformization (8.88). On the product of the closed intervals the partial sums of absolute values are continuous and pointwise bounded. The closed sets on which all partial sums are at most $n$, $n$ a positive integer, cover this rectangle. Baire's theorem gives a smaller closed rectangle $J_L\times J_R$ with nonempty interior on which all are uniformly bounded.

Write $r_c=\min J_c$. On a chiral interval, (23) and the lower bound on the nonvanishing prefactor give

$$
 \int_{J_c}|G_h|\,dr\ \ge C\,d(h)(16r_c)^h
$$

for a fixed $C>0$, since $h\ge0$ and $(16r)^{-A^2}$ stays bounded below. On the chosen complex compact set the corresponding supremum is at most $C' d(h)(16r_c)^h$ by local boundedness. If there is a trivial external slot, only one block is needed and its compact supremum is likewise bounded by a constant times its positive real integral, directly from the displayed scalar list.

Integrate the bounded finite sums on the smaller rectangle. Each absolute term factors. The two inequalities give a uniform bound on the sum of the compact suprema of the absolute terms, including their coefficients. Let the finite cutoff increase. This proves absolute normal convergence, hence holomorphy on the product of the covers. Apply the one-variable identity theorem successively in the two variables to extend equality. Spectral discreteness transfers since $h_L+h_R$ differs from $|\nu_L|^2+|\nu_R|^2$ by a bounded amount. The other data conditions are those of the dictionary. $\square$

This direction uses no reverse derivative expansion. Failure of a particular class of reverse functionals would not by itself disprove the correspondence.

## 9. Scope and verification

Theorem 1 settles uniqueness for the product dictionary. Theorem 2 gives an existence criterion, with all required input identities explicit. Theorem 3 gives a necessary asymptotic condition on the proposed image and on solutions of the indicated quantum four-point equations. It permits unrestricted ratios of the two large momenta and arbitrary finite multiplicities. The external pairs in (1) must have all chiral labels principal. The endpoint argument permits nontrivial complementary **outputs** accumulating at the chiral vacuum. For non-real $b$ the analytic kernel calculation does not establish existence of the underlying quantum group. It makes no assertion that a nontrivial compact bulk realization exists.

Theorem 4 addresses the forward summation problem conditionally. This paper does not deduce (7) from associativity or prove the single-block inputs. It does not give a reverse transfer from Virasoro crossing to quantum associativity, or prove (1) for all abstract Virasoro crossing solutions. No mismatch with an actual crossing solution is asserted. The full bijection remains open.

The accompanying exact verifier checks finite algebra and contour certificates used in the argument. These include the signed quadratic phase, the absolute-value inequalities on all their linear regions, contour margins, residue normalization exponents, and finite matrix tests. The analytic proof of convergence, including the order of limits in (19)–(20), is above. No numerical quadrature or finite sample is used to infer an infinite identity.

