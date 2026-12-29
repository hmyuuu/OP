**PC-13570 · Partial Result**

# One vector per copy in quantum boundary reconstruction

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement and scope

Write [M] for the [posing paper, v1](https://arxiv.org/abs/2611.06907v1).
The target here is the quantum reconstruction step [M, Conj. 8.29] of
[Conj. 8.30](https://arxiv.org/pdf/2611.06907#page=101).
There are three results.

* **Obstruction before reconstruction (§8).** For the difference kernel (7.51) every pair of nonvacuum copies satisfying the product and associativity hypotheses of §2 must couple to unbounded principal-series labels. In fact translating the second input by modular time sends the squared norm of their product outside every finite set of intermediate labels, with an exact limiting mass. Equation (28) further forces divergence of an explicit weighted sum of squared three-point coefficients. This uses the quantum equations and the three-point kernel only. It requires neither bounded fields nor a Clebsch–Gordan theorem.

* **Sharp regularity estimate.** For the concrete unitaries (6.7), a normal slice of the adjoint can send one fixed, compact momentum vector to any analytic test vector. For an output packet translated by \(n\) the cost is at most a constant times \(\max(1,e^{\pi Q n})\). In any symmetric regular realization the norm of its lift has exactly this order, even at negative infinity. We prove the upper bound directly from (6.7), without assuming the distribution kernel (6.9) or the slice assertions 7.6–7.7. The estimate also gives a larger explicit space of bounded lifts.
* **Exact reduction.** With the test-space and representation inputs specified below, quantum associativity data are realizable if and only if two tests hold on **one fixed vector per nonvacuum copy**. The first is a growth test on scalar moments of finite Hermitian matrices. The second is a weak identity on individual triples, independent of the magnitudes of their nonzero structure constants. For principal-series data the second test drops out given the Hilbert Clebsch–Gordan and real corepresentation identities specified in §7. Section 9 extends this to mixed spectra with the three-point kernel (7.51), using a weighted continuation argument. There remains one scalar growth test per copy. In particular the faithful state, symmetry, action, and uniqueness require no further reconstruction hypotheses.

The source already proposes generating the algebra from bounded fields, states qualitative slice reachability and anticipates uniqueness. The spectral obstruction, the quantitative bound, the reduction to one sequence of finite matrix calculations per copy with the indicated representation inputs, and the proofs of sufficiency below are the advances claimed here. No priority claim about the general tools of operator algebra is intended.

**Limits.** We do not show that all solutions pass the growth test. We do not prove the quantum-group identities that [M] labels as claims, nor uniqueness of all invariant trilinear forms (Conj. 7.21). We work with specified three-point tensors. We do not assume or prove either implication between quantum associativity and Virasoro crossing, or all-genus realization. In particular we make no compactness assumption on a prospective bulk. Nothing below asserts a full solution.

## 2. Precise input and tests

Use inner products linear in the second variable. Let \(b>0\) or \(|b|=1\) with \(Q=b+b^{-1}>0\), and \(a=Q/2\). In the quantum reconstruction theorem take as input a von Neumann locally compact quantum group \((M,\delta)\) in the realization of [M, §§5–6], with the indicated unitaries \(P_i\) irreducible corepresentations. This is a hypothesis wherever that structure has not been proved. We only need the listed representations, with different labels inequivalent. No classification of the unitary dual is used. The statement about slices alone needs only the concrete operator formula.

Use the discrete list (8.78) with no accumulation, finite multiplicities, and one trivial copy. Write
\[
 K=\bigoplus_i H_i,\qquad D=\bigoplus_i^{\rm alg} E_i,\qquad
 U=\bigoplus_i P_i,\qquad \Omega=1\in H_0=\mathbb C .
\]
Identify each summand with its image and let \(\pi_i\) denote component projection. On a nontrivial summand use the unitary momentum coordinate
\(f(p)=s_b(p+\nu_i)\widehat f_{\rm old}(p)\) of (6.4), with Fourier kernel \(e^{-2\pi ipx}\). Thus \(H_i=L^2(\mathbb R,dp)\). In this coordinate
\[
 \Delta_i=e^{2\pi Qp},\qquad J_i f(p)=\overline{f(-p)},\qquad
 E_i=\{f\in C^\infty:\sup_p e^{m|p|}|f^{(k)}(p)|<\infty
                 \text{ for all integers }m,k\ge0\}.
\]
The test space has these seminorms. Multiplication by \(s_b(p+\nu_i)^{\pm1}\) preserves it by the strip estimates in §3. This is (7.15), equivalently entire functions rapidly decreasing on each horizontal strip in the old position coordinate, by shifting Fourier contours and integrating by parts in both directions. Use the identity and complex conjugation on the vacuum for \(\Delta_0,J_0\). Write \(\Delta,J\) for direct sums and set
\[
 S=J\Delta^{1/2},\qquad S^*=J\Delta^{-1/2}=\Delta S .
\]
Both antilinear involutions have \(D\) as a graph core by finite-component truncation and compactly supported smooth approximation in the weighted \(L^2\) graph norms. We use \(\langle Sx,y\rangle=\langle S^*y,x\rangle\).

### Products, including the exact analytic assumptions

Use continuous bilinear component maps
\(m_i(x,y)=\sum_{j,k}c_{ijk}T^i_{jk}(x_j,y_k)\in E_i\)
on finite inputs, in the conventions (7.42), (7.46), (7.48), (8.79), (8.81).
Let
\[
 C(h,x,y)=\sum_i\langle S h_i,m_i(x,y)\rangle .
\]
The following are the input identities. They can equally be taken as abstract hypotheses on the component maps.

1. \(m_i(\Omega,x)=m_i(x,\Omega)=x_i\). We require
\[
 C(h,x,y)=C(\Delta^{-1}y,h,x),\qquad
 \overline{C(h,x,y)}=C(Sy,Sx,Sh).
 \tag{1}
\]
We use simultaneous covariance \(m_i(\Delta^{it}x,\Delta^{it}y)=\Delta_i^{it}m_i(x,y)\) for real \(t\). For the difference kernels this is simultaneous translation in position by \(Qt\), unchanged under continuation in labels. It extends to complex \(t\) since the orbits are entire in the displayed seminorms. These are single-triple inputs, in particular the test-space and KMS/reality properties of [M, Claim 7.17 and Lemma 7.23]. We do not infer these properties from a formal integral at a pole.
2. On \(D^4\) require the two absolutely convergent sums
\[
 \sum_i C(h,x,m_i(y,z))=\sum_i C(h,m_i(x,y),z).
 \tag{2}
\]
For clarity, the coefficient assumptions are \(c_{ijk}=c_{jki}=c_{kij}\), \(\overline{c_{ijk}}=c_{kji}\), \(c_{0ij}=\delta_{ij}\). The correspondence uses \(c=1+6Q^2\), \(h_i=a^2+\nu_i^2\), \(\nu_0=ia\), and \(\nu_i\in[0,\infty)\cup i(0,a)\) otherwise. Indices label individual copies, including repeated weights.

A component in an argument is embedded in \(D\). This is (8.77) on elementary tensors, by (7.58)–(7.59) and cyclicity of the coefficients. We do not need convergence on a completed tensor product.

In particular \(m(x,y)=(m_i(x,y))_i\) belongs to \(K\). Indeed the summand on the left of (2) for \((Sy,Sx,x,y)\) is
\(\overline{C(Sm_i(x,y),x,y)}=\|m_i(x,y)\|^2\).
Define \(L_x y=R_y x=m(x,y)\) on \(D\). The result need not be in \(D\).
Equations (1) give on \(D\)
\[
 \langle h,L_x g\rangle=\langle L_{Sx} h,g\rangle,\qquad
 \langle h,R_g x\rangle
 =C(\Delta^{-1}g,Sh,x)=\langle L_h S^*g,x\rangle
 =\langle R_{S^*g}h,x\rangle .
 \tag{3}
\]
For the first equality conjugate \(C(Sg,Sx,h)\). Thus each operator is closable. In particular the middle input of \(\langle h,L_x g\rangle\) extends continuously to \(K\) for fixed \(g,h\in D\), without any boundedness hypothesis on the fields.

### The two tests

In each nontrivial copy fix a unit vector \(w=w_j\) with momentum profile
\(c_0 e^{-\pi Qp/2}\chi(p)\), where \(\chi\) is a nonzero real even smooth bump supported in \((-1,1)\) and \(c_0>0\) normalizes. Then \(Sw=w\).

Choose an orthonormal basis \((d_l)_{l\ge1}\subset D\) whose finite span is dense in each test component in its test topology (use vectors pure in their components). Such a basis follows by Gram–Schmidt on countable dense sets. For separability one can embed each test space by its weighted derivatives in a countable product of \(C_0(\mathbb R)\). The finite-dimensional convention is to stop at the dimension.

**Test G.** With \(A_N=(C(Sd_r,w,d_s))_{1\le r,s\le N}\), a Hermitian matrix by (3), require
\[
 \mathcal R_j=
 \liminf_{k\to\infty}
 \left(\liminf_{N\to\infty}
     \sum_{l=1}^N 2^{-l}(A_N^{2k})_{ll}\right)^{1/(2k)}<\infty .
 \tag{4}
\]
Only one sequence per copy is needed. Even the diagonal choice \(N=k\) in place of the nested limits is equivalent and gives the same extended value, as shown below.

**Test W.** Put \(B_\omega=(\omega\otimes{\rm id})U^*\) and
\(\beta(X)=U^*(1\otimes X)U\) on \(B(K)\). After G, let \(A\) be the bounded extension of the infinite seed matrix. Require
\[
 \langle h,(\omega\otimes{\rm id})\beta(A)g\rangle
       =\langle R_{S^*g}h,B_\omega w\rangle .
 \tag{5}
\]
It suffices to use the basis vectors for \(h,g\) and a norm-dense linear subspace of normal functionals on \(M\). This is a test of given matrices and unitaries, with no unknown algebra. The left side may use the limit of the zero-extended \(A_N\) in place of \(A\). For \(h\) in copy \(i\) and \(g\) in copy \(k\), both sides involve only \(c_{ijk}\) times their single-triple expressions, by (3) and the block diagonal form of \(U\). One can cancel this factor when nonzero. Test W does not demand passage from a formal doubly truncated invariance sum to an operator identity.

**Theorem.** Under the stated inputs, (4) and (5) for all the chosen seeds are necessary and sufficient for a quantum boundary space with the given decomposition, real and modular structures and three-point tensors. Such a realization is unique up to equivariant state-preserving isomorphism. The optimal seed norm equals \(\mathcal R_j\). In the settings of §§7 and 9, G alone suffices.

Indeed let \(P_N'\) denote projection onto the first \(N\) basis vectors. For any unit \(u=\sum_{l=1}^m u_l d_l\), \(N\ge m\), and \(k\ge1\),
\[
 |\langle u,L_w u\rangle|^{2k}
 \le \langle u,A_N^{2k}u\rangle
 \le \left(\sum_{l=1}^m 2^l|u_l|^2\right)
                 \sum_{l=1}^N 2^{-l}(A_N^{2k})_{ll}.
 \tag{6}
\]
The first inequality is scalar convexity in the spectral resolution, the second is weighted Cauchy–Schwarz on \(A_N^k u\). Taking roots gives the bound \(\mathcal R_j\) on every such quadratic form, also along the diagonal or any sequence \(k,N\to\infty\). Hence all compressions have norm at most that bound. The bounded form extends by density and agrees on \(D\) by continuity of each component and (3). Conversely a bounded \(L_w\) bounds each root by its norm. This proves all the moment assertions including the infinite case. For finite norm \(A_N=P_N' A P_N'\) converges strongly and is uniformly bounded, justifying the slice limit. Equations (3) and component continuity extend (5) to the stated full test spaces. We have not applied a power of an unbounded operator to a test vector.


## 3. Fourier estimates used in the slice construction

Here are details to keep track of the exponential rate, especially its sign. Use [M, (5.29), (5.33)] with the contour above zero,
\[
 \phi(z)=\exp\int_{\mathbb R+i0}
 \frac{e^{-2ixz}}{4x\sinh(bx)\sinh(x/b)}\,dx,\qquad
 s_b(z)=c_b e^{-i\pi z^2/2}\phi(z),\qquad |c_b|=1.
\]
The integral for the logarithm is holomorphic for \(|\Im z|<a\). Conjugation and \(x\mapsto-\bar x\) give \(\overline{\phi(\bar z)}=1/\phi(z)\). For \(s_b\) we take \(c_b=\exp[-i\pi(Q^2-2)/24]\), so \(s_b(z)s_b(-z)=1\) by the residue at zero. In particular \(\Theta(p)=s_b(p+\nu)s_b(p-\nu)\) has modulus one for the labels in question.

Let \(F=\widehat{\phi}\), initially a tempered distribution. For sufficiently large \(v>0\) we need
\[
 F(v)=e^{-i\pi v^2}(c_++r_+(v)),\qquad
 F(-v)=e^{-2\pi a v}(c_-+r_-(v)),
 \tag{7}
\]
where both constants are nonzero and the errors decrease rapidly with all derivatives.

To prove these facts, move the log contour to \(x\in\mathbb R+i\epsilon\) for \(\Re z<0\), and to \(\mathbb R-i\epsilon\) for \(\Re z>0\), with \(\epsilon>0\) small enough to pass only zero in the latter move. The residue of the log integrand at zero is \(-z^2/2-(b^2+b^{-2})/24\), multiplied by \(-2\pi i\) in the latter expression for the original integral. Thus in closed substrips the logarithm is exponentially close to zero at the left and to \(i\pi z^2+i\kappa\) at the right, with \(\kappa=\pi(b^2+b^{-2})/12\). The bounds hold after any fixed number of derivatives, by absolute integration on the shifted line. This proves also that \(s_b(z)^{\pm1}\) and derivatives grow at most exponentially on such lines, and that logarithmic derivatives of \(s_b\) of orders two and higher are bounded there.

We record why the contour for the Fourier transform can pass the first pole. Differentiate the log integral in \(z\). On the right tail \(x=u\pm i\epsilon,\ u\ge1\), the differentiated integrand is
\[
 -2i e^{-(Q+2iz)x}(1+O(e^{-\gamma u})),\qquad
 0<\gamma<2\min(\Re b,\Re b^{-1}).
\]
Integrate the leading term explicitly, obtaining
\(-2i e^{-(Q+2iz)(1\pm i\epsilon)}/(Q+2iz)\).
The remainder and the other end converge locally uniformly up to any fixed height \(H\) with \(a<H<a+\gamma/2\) above the real axis. Thus the logarithmic derivative has only a simple pole of residue \(-1\) at \(ia\) there. Integrating and exponentiating gives a single-valued meromorphic continuation with a simple pole and nonzero residue. For large \(|\Re z|\) the same shifted-line estimates for the logarithmic derivative, including the explicit tail, are uniform for \(0\le\Im z\le H\), after subtraction of \(2\pi i z\) on the right. Integrating vertically from the real axis gives the same two asymptotics for \(\phi\) as above, with exponentially small relative errors and derivative estimates. Reflection gives the corresponding information at \(-ia\).

On the real axis subtract a smooth left cutoff times \(1\) and the complementary right cutoff times \(e^{i\kappa+i\pi x^2}\) from \(\phi\). The remainder is Schwartz. Away from zero the transform of the left cutoff decreases rapidly at infinity, by differentiating the cutoff first. At large positive frequency the right-cutoff chirp has the full chirp transform \(e^{i\kappa+i\pi/4-i\pi v^2}\) up to rapid errors. Indeed on the omitted left support the phase derivative \(2\pi(x-v)\) is separated from zero. Repeated integration by parts with its reciprocal gives arbitrary power decay even with factors \(x^m\) for frequency derivatives. This can be done with an extra cutoff at \(-R\) and then \(R\to\infty\), since sufficiently many integrations give integrable tails and vanishing cutoff errors. The full chirp formula follows by inserting \(e^{-\epsilon x^2}\) in the Gaussian integral and taking its distributional limit. This proves the first half of (7).

For negative frequency shift the \(\phi\) contour to \(\mathbb R+iH\). Locally as distributions in real \(s\),
\[
 F(s)=2\pi i\,{\rm Res}_{ia}(\phi)e^{2\pi a s}
        + e^{2\pi Hs}\widehat{\phi(\,\cdot+iH)}(s).
\]
Testing against a smooth compact frequency function makes the vertical ends vanish because its Fourier transform decreases rapidly on the whole strip. The shifted function has Schwartz derivative by the preceding asymptotics. Its transform is therefore smooth off zero and rapidly decreasing there at infinity. This proves (7).

## 4. Rank-one slices with a one-sided bound

In this section work in a single nontrivial copy. Denote the three operators of [M, (5.63)] on \(L^2(\mathbb R^3_{s,t,u})\) by
\[
 A_0=t/2-p_s,\quad B_0=(s+u-t)/2+p_s+p_t,\quad
 C_0=(s+u)/2-t+p_s+p_t+p_u,
\]
with \(p_y=(2\pi i)^{-1}\partial_y\). In the momentum coordinate of §2 the unitary (6.7) reads
\[
 P=\overline\phi(A_0-X+p/2)\Theta(p)
          \phi(B_0+X+p/2)\overline{\Theta(p)} e^{2\pi i C_0 p},
 \tag{8}
\]
where \(X\) is position, so \(e^{2\pi i\alpha X}\) translates a momentum wavefunction to \(f(p-\alpha)\). Tensor identities are suppressed.

**Normal coefficients.** Put
\(W(z)=e^{2\pi i\alpha A_0}e^{2\pi i\beta B_0}e^{2\pi i r C_0}\)
for \(z=(\alpha,\beta,r)\).
Every smooth compactly supported \(\psi(z)\) occurs as \(\omega(W(z))\) for a normal functional. More precisely, for support in a translate of a fixed box,
\[
 \|\omega\|\le C_{\rm box}\|e^{i\ell(z)}\psi(z)\|_{C^4}
 \tag{9}
\]
for any chosen real affine \(\ell\), with \(\omega\) constructed for that choice. Here and below \(C^4\) is the maximum of sup norms through order four.

Indeed, writing the action on \(y\in\mathbb R^3\) gives
\(W(z)f(y)=e^{2\pi i(L(z)\cdot y+q(z))} f(y+Dz)\),
where \(L\) is linear, \(q\) quadratic, and the columns of the invertible \(D\) are \((-1,0,0),(1,1,0),(1,1,1)\). This follows by integrating each linear multiplication term along the indicated translation. In this paragraph \(D\) denotes only this matrix. Choose a smooth compact bump \(\rho\) of integral one. Use the trace functional \({\rm Tr}(T\,\cdot)\) restricted to \(M\), with kernel
\[
 T(v,y)=\rho(y)\psi(z)e^{-2\pi i(L(z)\cdot y+q(z))},
       \qquad z=D^{-1}(v-y).
\]
Substitution of \(v=y+Dz\) in the trace gives \(\psi(z)\).
After translating the \(v\) box back, all large linear phases, including \(-\ell\), are products of unitary multipliers in \(v\) and \(y\). The remaining kernel is supported inside a fixed six-dimensional box and has \(C^4\) norm controlled by the right side of (9). Its Fourier series there has absolutely summable coefficients by Cauchy–Schwarz, Parseval and \(\sum_{k\in\mathbb Z^6}(1+|k|^2)^{-4}<\infty\). Each Fourier mode on the product box has rank one with a fixed trace norm. This proves the trace assertion, justifies the diagonal integral by absolute convergence, and proves (9).

**Slice formula.** For \(\omega(W)=\psi\) as constructed, the sliced operator \((\omega\otimes{\rm id})P\), with output momentum \(s\) and input \(r\), has kernel off the Fourier singularities given by
\[
 \int_{\mathbb R} \psi(t-s,t-r,r)\,
 \overline{F(s-t)} F(t-r)
 e^{i\pi(t^2-s^2)/2+i\pi(t^2-r^2)/2}
 \Theta(t)\overline{\Theta(r)}\,dt .
 \tag{10}
\]
Here the two quadratic phase signs reflect the \(-X,+X\) order. To check, \(e^{2\pi i\beta(X+p/2)}\) takes momentum \(r\) to \(t=r+\beta\) with phase \(e^{i\pi\beta(r+t)/2}\). The other exponential takes \(t\) to \(s=t-\alpha\) with phase \(e^{i\pi\alpha(t+s)/2}\). The Jacobian is one. Formula (10) holds as an ordinary integral whenever \(\psi\) is supported off \(\alpha\beta=0\). For general compact smooth \(\psi\) take the tensor product of the Fourier distributions in the independent variables \(\alpha,\beta\) before integrating. To justify this, replace both functions of linear operators in (8) by the same functions times Gaussian cutoffs in their scalar arguments. They converge strongly by bounded functional calculus, and their Fourier transforms are Schwartz and converge in tempered distributions. With smooth compact input and output packets the remaining factors in \((\alpha,\beta,r)\) are smooth and compactly supported after taking the normal coefficient. The tensor-product convergence follows also by Fourier inversion on these two variables and dominated convergence against Schwartz functions. The same computation works for compact smooth vector functionals on \(L^2(\mathbb R^3)\), whose \(W\)-coefficients are smooth compactly supported by invertibility of \(D\). In particular for these functionals both \(P\) and \(P^*\) slices send compact smooth packets to compact smooth packets. For fixed output, substitute \(r=s+\alpha-\beta\) before pairing, or fix \(r\) for the adjoint. Differentiation then acts only on compact smooth test functions.

**Construction.** Fix a smooth unit seed \(w\) supported in \([-1,1]\), and let \(g\) be smooth supported in \([n-1,n+1]\), \(n\in\mathbb Z\). We construct a slice of \(P\) equal to \(|w\rangle\langle g|\). Choose a smooth bump \(\eta\) supported in \((-1,1)\) of integral one. Set \(T_n=\max(n,0)+R\), where \(R\) is sufficiently large for both tails in (7). On the support of the numerator define
\[
 \psi(t-s,t-r,r)=
 \frac{w(s)\overline{g(r)}\,\eta(t-T_n)}
 {\overline{F(s-t)} F(t-r)
 e^{i\pi(t^2-s^2)/2+i\pi(t^2-r^2)/2}
 \Theta(t)\overline{\Theta(r)}} .
 \tag{11}
\]
Extend by zero, using the same quotient on a small neighborhood of the support. This is legitimate since \(t-s,t-r\ge R-2\), and the two tails have no zeros there. Equation (10) proves the rank-one assertion.

In the fixed translated boxes (7) bounds the reciprocal of the first factor, with four derivatives, by \(C e^{2\pi a\max(n,0)}\). For the second, remove its quadratic phase, leaving a uniformly bounded reciprocal with four bounded derivatives. Each quadratic phase on the box is affine plus a bounded polynomial in the centered coordinates. The logarithms of the unit phases \(\Theta(t),\Theta(r)\) have uniformly bounded derivatives of orders two through four by §3. Removing their affine Taylor terms gives the same uniform bound for exponentials and inverses. The coordinate change in (11) is fixed and linear. Hence (9), with the combined affine phase removed, gives a functional of norm at most
\[
 C_{b,\nu,w}\max(1,e^{\pi Q n})\|g\|_{C^4}.
 \tag{12}
\]
Taking the adjoint functional \(\bar\omega(x)=\overline{\omega(x^*)}\) gives the slice of \(P^*\) equal to \(|g\rangle\langle w|\).

For a smooth partition of unity \(\sum_n\zeta(p-n)=1\) supported per translate in \([n-1,n+1]\), put
\[
 B(g)=\sum_{n\in\mathbb Z}\max(1,e^{\pi Q n})
           \|\zeta(\cdot-n)g\|_{C^4}.
 \tag{13}
\]
Summing functionals in predual norm shows that **every** \(g\in E_i\) is \(B_\omega w\) for some \(\|\omega\|\le C_{b,\nu,w}B(g)\), in fact with the stated rank-one slice on this copy. The construction extends to \(C^4\) profiles of finite (13) by compact smooth approximation on each box and summation, since the construction is linear in the target after taking adjoints. It suffices to use slightly enlarged boxes. No isolation of this copy from other labels by a slice is asserted or needed.

**Sharpness for actual lifts.** If \(X_w\Omega=w\) in an invariant-state realization, its action slice \(X_g=(\omega\otimes{\rm id})\alpha(X_w)\) satisfies \(X_g\Omega=g\) by (8.5) of [M]. A separating vacuum makes this independent of the functional. In a symmetric realization compatible with \(J\), \(X_g^*\Omega=Sg\). In particular
\[
 \max(\|g\|_2,\|e^{\pi Qp}g\|_2)
 \ \le\ \|X_g\|\ \le\ C_{b,\nu,w}\|X_w\| B(g).
 \tag{14}
\]
For \(g(p)=g_0(p-n)\) with any fixed nonzero smooth compact profile, both ends are comparable to \(\max(1,e^{\pi Qn})\), with constants independent of \(n\). This proves sharpness of the exponential rate. No optimality of the derivative count is claimed. For example, smooth profiles decaying as \(e^{-\lambda |p|}\) outside a compact interval with fixed \(\lambda>\pi Q\) satisfy (13) but lie outside \(E_i\).


## 5. From the tests to a von Neumann algebra

By G each seed operator \(A=L_w\) is bounded and self-adjoint. By §4 every \(x\in E_j\) has \(x=B_\omega w\). Then (5) and (3) imply
\[
 L_x=(\omega\otimes{\rm id})\beta(A),\qquad
 \|L_x\|\le C_{b,\nu_j,w}B(x)\mathcal R_j .
 \tag{15}
\]
The equality first holds in matrix elements on \(D\), hence gives a bounded extension. The vacuum acts by scalars. By finite addition all \(L_x\) for \(x\in D\) are bounded, with \(L_x^*=L_{Sx}\).

All \(R_x\) are bounded as well. Componentwise, (1) yields
\[
 S_i m_i(x,y)=m_i(Sy,Sx).
\]
Indeed testing against \(h\in E_i\) gives
\(\overline{C(SS^*h,x,y)}=C(Sy,Sx,S^*h)=C(Sh,Sy,Sx)\).
Since \(J=S\Delta^{-1/2}\), component covariance at imaginary time gives
\(J_i m_i(x,y)=m_i(Jy,Jx)\).
This argument uses only single-component operations. Hence \(R_y=J L_{Jy}J\) on \(D\), extending boundedly, with \(R_y^*=R_{S^*y}\) by (3).

Now put \((h,x,y,z)=(Su,x,g,y)\) in (2). By (3) the two sums are
\[
 \langle L_{Sx}u,R_y g\rangle
          =\langle R_{S^*y}u,L_x g\rangle .
 \tag{16}
\]
Thus \([L_x,R_y]=0\) as bounded operators by density. In particular no associativity of an undefined triple product on \(D\) has been used.

Let \(N=\{L_x:x\in D\}''\) and \(\theta(T)=\langle\Omega,T\Omega\rangle\).
The generating family is unital, linear and adjoint closed. Since \(L_x\Omega=R_x\Omega=x\) and \(R_x\in N'\), the vacuum is cyclic and separating and the vector state is faithful and normal.

We give the needed maximality argument explicitly. Suppose \(T\) is bounded and
\[
 T d=R_d T\Omega,\qquad T^*d=R_d T^*\Omega\qquad(d\in D).
 \tag{17}
\]
Then \(v=T\Omega\) satisfies
\[
 \langle T^*\Omega,d\rangle=\langle\Omega,Td\rangle
          =\langle S^*d,v\rangle .
\]
Since \(D\) is a core for \(S^*\), \(v\in{\rm Dom}(S)\) and \(Sv=T^*\Omega\). Take \(x_n\in D\) converging to \(v\) in the graph norm of \(S\). For all \(d\in D\),
\[
 L_{x_n}d=R_d x_n\to Td,\qquad
 L_{x_n}^*d=R_d Sx_n\to T^*d.
\]
For \(Y\in N'\) and \(h,d\in D\), pass to the limit in
\(\langle L_{x_n}^*h,Yd\rangle=\langle h,Y L_{x_n}d\rangle\).
This proves \(TY=YT\), so \(T\in N\). There is no need for a uniform bound on \(\|L_{x_n}\|\). Conversely all \(T\in N\) satisfy (17), since the right multipliers commute with \(N\).

In particular the closure of \(T\Omega\mapsto T^*\Omega\) on \(N\Omega\) is precisely \(S\). The preceding calculation gives containment in \(S\), and the map contains \(S|_D\). By polar decomposition the modular operator and conjugation are \(\Delta,J\), with no multiplicity flow. This establishes symmetry including the case of repeated labels.

## 6. Action, necessity, and uniqueness

For a seed let \(T=(\omega\otimes{\rm id})\beta(A)\), now for **any** normal functional. Since \(U\) fixes the vacuum in the second leg, \(T\Omega=B_\omega w\). By (5) and boundedness of the right multipliers, \(Td=R_dT\Omega\). Since \(A=A^*\), the adjoint is the slice with \(\bar\omega\), so the second identity in (17) holds too. Hence every slice belongs to \(N\). Thus
\(\beta(A)\in M\bar\otimes N\), using the spatial von Neumann tensor product commutation theorem (it already commutes with \(M'\otimes1\), and the slice condition gives commutation with \(1\otimes N'\)).

On all of \(B(K)\) one has
\[
 ({\rm id}\otimes\beta)\beta(X)=(\delta\otimes{\rm id})\beta(X)
   =U_{23}^*U_{13}^*(1\otimes1\otimes X)U_{13}U_{23}
\]
by the corepresentation order of (8.4). Slicing the first leg and using (15) shows \(\beta(L_x)\in M\bar\otimes N\) for every generator. Normality and multiplicativity give a unital injective normal coaction \(\alpha=\beta|_N\). The vacuum gives \(({\rm id}\otimes\theta)\alpha(X)=\theta(X)1\) and
\[
 ((\omega\otimes{\rm id})\alpha(X))\Omega=B_\omega X\Omega.
\]
This identifies the GNS implementation with \(U\) on a dense set. An invariant \(X\) must have \(X\Omega\in\mathbb C\Omega\) by the one trivial copy, and so is scalar. Spectral compactness is an input property of this decomposition. Regularity follows from (15). Finally
\(\theta(L_h L_x L_y)=\langle Sh,L_x y\rangle=C(h,x,y)\).
This proves sufficiency.

Conversely, in a realization with those three-point tensors, identify the GNS space with \(K\) using the given real modular embeddings. Regularity and separation give a unique lift of each \(x\in D\). Its adjoint lifts \(Sx\), and the three-point functions fix its matrix on \(D\) to be \(L_x\). This proves G. For a slice \(T\) of the action on a seed its vacuum vector is \(B_\omega w\). For \(d\in D\) the operator \(R_d\) is right multiplication on GNS vectors of **the whole realizing algebra**. Here is a direct justification that avoids assuming generation. Let this larger algebra be \(\widetilde N\). For \(X\in\widetilde N\), choose \(x_n\in D\) approximating \(X\Omega\) in the graph of \(S\), so \(L_{x_n}^*\Omega\to X^*\Omega\). For any \(Y\in\widetilde N'\) we have
\(L_{x_n}^*Y\Omega=Y Sx_n\to YX^*\Omega=X^*Y\Omega\).
Therefore
\[
 \langle Y\Omega,R_d X\Omega\rangle
 =\lim_n\langle L_{x_n}^* Y\Omega,d\rangle
 =\langle Y\Omega,X d\rangle .
\]
The subspace \(\widetilde N'\Omega\) is dense because \(\Omega\) separates \(\widetilde N\) (the projection onto its closure belongs to \(\widetilde N\) and fixes \(\Omega\)). Thus \(X d=R_d X\Omega\) and the same holds for \(X^*\). This proves (5) for the slices and (17) for all \(X\), so \(\widetilde N=N\) by §5. In this converse, boundedness of all \(L_x\) comes from regularity before applying the right-multiplier and maximality arguments of §5. The state and action are fixed by \(\Omega,U\). Relabeling and real orthogonal changes within multiplicities fixing \(\Omega\) simply conjugate the entire construction, which proves uniqueness in the stated sense.


## 7. Eliminating W for principal-series spectra

Here is a pointwise passage from a direct-integral intertwiner to the test in §2. The extra **representation hypotheses** in this section are precisely as follows.

* Every nonvacuum label is real and nonnegative. For any two such inputs use the Hilbert-space unitary \(\mathcal C\) of [M, Claim 7.3, (7.6)–(7.10)], including its kernel on analytic simple tensors and its intertwining identity. We require only equality as direct-integral vectors, so the kernel formula need hold only almost everywhere for each test input. The measure is of full support on \([0,\infty)\), as in (7.4). The normalized product maps at **every** label are the scalar multiples (7.41)–(7.43) of the given kernel.
* Use the real, scaling and antipode identities (6.20), (6.23), (8.13) on corepresentation coefficients. Explicitly for the unitary antipode \(\mathsf R\) and scaling \(\tau\), we use
\[
 J B_{\bar\omega}J=(\omega\mathsf R\otimes{\rm id})P,\quad
 (\tau_t\otimes{\rm id})P=(1\otimes\Delta^{-it})P(1\otimes\Delta^{it}),
 \quad (\mathsf R\tau_{-i/2}\otimes{\rm id})P=P^*
 \tag{18}
\]
on each copy. The first follows by slicing (6.20) using \(\mathsf R(x)=\widehat J x^*\widehat J\). The last identity is used only after taking second-leg coefficients of vectors of compact momentum support, for which the middle formula is entire in \(t\) in the weak sense.

These inputs concern the fixed group, independent of the solution of (2). In particular we do not assume pointwise equivariance of unbounded evaluation on the Clebsch–Gordan direct integral.

### 7.1. A bounded partial kernel and continuity in the output label

Work temporarily in the old position coordinates of (7.8), which have Lebesgue norm for real labels. For fixed real input labels, write \(C_\lambda(f,g)\) for the unnormalized kernel there, with output label \(\lambda\). We prove
\[
 g\longmapsto C_\lambda(f,g)\quad\text{extends boundedly on }L^2,
 \qquad \lambda\longmapsto C_\lambda(f,\cdot)
          \quad\text{is strongly continuous}
 \tag{19}
\]
for a fixed analytic \(f\), with locally uniform bounds. Only this partial map is asserted bounded.

Write \(x,y,z\) for first input, second input and output positions. Up to a label-dependent continuous phase, the three factors of (7.8) have the form
\[
 \frac{s_b(x-y-d_1+ia)}{s_b(x-y-d_2)},\quad
 \frac{s_b(z-x-d_3)}{s_b(z-x-d_4-ia)},\quad
 \frac{s_b(z-y-d_5+ia)}{s_b(z-y-d_6)} ,
 \tag{20}
\]
with real affine shifts \(d_l\) of the labels. The proof works for all these shifts. Use \(x=u-i\epsilon\), initially \(y=v+i\epsilon\), \(0<\epsilon<a/2\), as in (7.43). Move the second contour to \(y=v+i0\). Only the last numerator encounters a pole, with prescription \(-i0\). Indeed for positive heights up to \(\epsilon\) all arguments are in the open strip, so deformation is justified by the rapid strip decay of the test inputs and the asymptotics of §3. The boundary value is taken in distributions, paired first with smooth test functions in \(z\). The inputs \(g(v+i\eta)\) converge in Schwartz space to \(g(v)\) as \(\eta\downarrow0\), and the first two factors with \(f(u-i\epsilon)\) are smooth with integrable bounds, uniformly for small \(\eta\).

In detail, since \(|s_b(t+ih)|\) is comparable at infinity to \(e^{-\pi h|t|}\) for fixed \(h\) in these substrips, the first two factors on the limiting lines have product bounded by
\(C e^{-c(|u-v|+|z-u|)}\), with the same estimate after one \(v\)-derivative, decreasing \(c>0\) if needed. The bounds hold uniformly on compact label intervals. After integrating in \(u\) against \(f\) we obtain an amplitude \(H_\lambda(z,v)\) with
\[
 |H_\lambda(z,v)|+|\partial_v H_\lambda(z,v)|
       \le C_m (1+|z|+|v|)^{-m}\quad(m\ge0).
\]
It and its derivative vary continuously with \(\lambda\), locally uniformly, by dominated convergence. The third factor is a one-variable distribution in \(t=z-v\),
\[
 b_\lambda\,\frac{\rho(t-d_5)}{t-d_5-i0}+D_\lambda(t),
\]
where \(\rho\) here is a fixed smooth even compact cutoff equal to one near zero. The residue \(b_\lambda\) is continuous, and \(D_\lambda\) is bounded uniformly on compact label intervals and continuous jointly. This follows by local Laurent subtraction at the simple pole and the strip-edge estimates in §3 away from it. The distributional assertion also follows directly from \(1/(s-i0)={\rm pv}(1/s)+i\pi\delta_0\), by subtracting the test function value at zero and integrating the Poisson kernel.

The regular term gives a Hilbert–Schmidt kernel varying continuously in that norm. In the pole term replace \(H_\lambda(z,v)\) by \(H_\lambda(z,z-d_5)\). The error has a bounded divided difference on the support of the cutoff, rapidly decreasing in \(z\), so is again Hilbert–Schmidt and continuous by dominated convergence. What remains is multiplication by a bounded continuous amplitude times a translated fixed convolution with \(\rho(s)/(s-i0)\). Its Fourier multiplier is bounded because \(\int_0^\infty\rho(s)\sin(2\pi \xi s)\,ds/s\) is uniformly bounded, by splitting at \(1/|\xi|\) and integrating the tail by parts for \(|\xi|\ge1\). The delta term is bounded too. Translations are strongly continuous and the multiplying amplitudes converge pointwise with uniform bounds. This proves (19), including at zero.

### 7.2. Slicing before evaluation

Take nontrivial input copies \(j,k\). In the Hilbert direct integral set \(\mathcal C_w g=\mathcal C(w\otimes g)\), a bounded operator. With \(P_{\rm out}=\int^\oplus P_\lambda\,d\mu(\lambda)\), the order (7.1) gives
\[
 P_{\rm out}^*(1\otimes\mathcal C)(P_k)_{13}
        =(1\otimes\mathcal C)(P_j)_{12}^*.
\]
This follows by multiplying (7.10) by \(P_{\rm out}^*\) on the left and \((P_j)_{12}^*\) on the right. Insert \(w\) in leg 2 and slice leg 1 to obtain
\[
 (\omega\otimes{\rm id})
       [P_{\rm out}^*(1\otimes\mathcal C_w)P_k]g
           =\mathcal C((B_\omega w)\otimes g).
 \tag{21}
\]
Here \(P_k\) acts on the group and the remaining input. Choose \(\omega\) from the span of compact smooth vector functionals as in §4. Their restrictions are norm dense in \(M_*\) by trace-class approximation. Then \(B_\omega w\) is analytic in the stipulated test-space sense, by the compact momentum observation following (10).

For analytic \(g\), the right side of (21) has the continuous representative \(C_\lambda(B_\omega w,g)\) by (19). On any compact interval the left side has the representative
\[
 (\omega\otimes{\rm id})
   [P_\lambda^*(1\otimes C_\lambda(w,\cdot))P_k]g .
\]
Indeed on that interval the bounded operator \(\mathcal C_w\) agrees with the field of partial maps by density and the locally uniform bound in (19), since the measure is locally finite. Tensoring with the group Hilbert space gives the same assertion by finite-tensor approximation. The displayed representative is continuous by (19) and strong continuity of \(P_\lambda^*\) in the common position realization. The latter follows from (8) and (6.4) by dominated convergence for the unitary multiplication factors. Equality almost everywhere of these continuous representatives implies equality **everywhere** by full support. Multiplication at the chosen label by the normalization and \(c_{ijk}\) now gives (5) on every nonvacuum output and input block. This step requires no interchange with a sum over the boundary spectrum.

For the vacuum input, (5) holds since \(A\Omega=w\) and \(U\) fixes the vacuum. For vacuum output, use \(S B_\omega w=B_{\bar\omega}Sw\). To see this, (18) on compact momentum coefficients gives
\(\Delta^{1/2}B_\omega w=(\omega\mathsf R\otimes{\rm id})P\,\Delta^{1/2} w\)
by testing with compact momentum vectors, a core for \(\Delta^{1/2}\). Apply \(J\) and the first identity in (18). As \(Sw=w\), the adjoint of the vacuum-input identity for \(\bar\omega\) now gives the vacuum-output one, since \(\langle\Omega,L_x g\rangle=\langle Sx,g\rangle\). This proves W, completing the reduction.

## 8. A restriction on the intermediate spectrum

We give a second, independent consequence **before** any boundedness or action construction. For this section use the three-point formula [M, Prop. 7.19, (7.50)–(7.52)] on nonvacuum triples, in addition to §2's product and associativity hypotheses. No representation intertwining theorem is needed. One may equivalently use (7.51) as the definition of the input tensors, with the contours below.

**Escape theorem.** For every two nonvacuum copies \(j,k\), every \(x\in E_j,\ y\in E_k\), and any finite set \(F_0\) of copies,
\[
 \lim_{|t|\to\infty}
 \sum_{i\notin F_0}\|m_i(x,\Delta^{it} y)\|^2
       =\|x\|^2\|y\|^2 .
 \tag{22}
\]
In particular, for *each pair* of nonvacuum copies the coefficients \(c_{ijk}\) must be nonzero at unbounded principal-series labels \(i\). This rules out finite fusion for even a single such pair, including a pair of complementary labels. In particular the entire spectrum cannot be finite unless the vacuum is the only copy. The statement is about the quantum equations and about spaces realizing these tensors. Transfer to arbitrary solutions of Virasoro crossing is not assumed.

### 8.1. Fourier regularity of the three-point kernel

We include the contour details since a single difference factor can grow for complementary labels. Drop the overall scalar in (7.51) and call the remaining difference kernel \(K_\nu\). Put \((\alpha,\beta,\gamma)=\Im(\nu_1,\nu_2,\nu_3)\). Initially \(0\le\alpha,\beta,\gamma<a\). Choose lines \(\Im x_l=L_l\), \(L_{lm}=L_l-L_m\). The requirements that each numerator argument be below \(ia\) in height, and each denominator argument above \(-ia\), are exactly
\[
\begin{array}{c|cc}
 &\text{lower (strict)}&\text{upper (strict)}\\ \hline
 L_{12}&-a-(\alpha+\beta)/2&(\alpha+\beta)/2-\gamma\\
 L_{23}&-a-(\beta+\gamma)/2&(\beta+\gamma)/2-\alpha\\
 L_{13}&-2a-(\alpha+\gamma)/2+\beta&-a+(\alpha+\gamma)/2 .
\end{array}
\tag{23}
\]
For any \(0<\delta<\min(a-\beta,a+\beta,2a-\alpha-\gamma)\) one can take
\[
 L_{13}=-a-(\alpha+\gamma)/2-\delta .
 \tag{24}
\]
Indeed the first two intervals have positive widths, and (24) lies strictly between the sum of their lower and the sum of their upper endpoints, and inside the third interval. Split it accordingly and take \(L_3=0\). The inequalities remain strict in an open neighborhood of the parameters. At real labels the original contours (7.52) also satisfy (23), up to a common translation. The feasible set of heights is convex.

Here we need the horizontal asymptotic upper bound \(C e^{-\pi h|u|}\) for \(s_b(u+ih)\) at large \(|u|\) even beyond the first strip, and the reciprocal estimate with the opposite exponent. For completeness, repeat the tail subtraction in §3 to any finite height. On the right tail expand
\[
 [(1-e^{-2bx})(1-e^{-2x/b})]^{-1}
    =\sum_{m,n\ge0} e^{-2(mb+n/b)x}.
\]
Start sufficiently far to the right on the shifted lines. Retaining \(m+n\le N\) leaves an error bounded by \(C_N e^{-2(N+1)\min(\Re b,\Re b^{-1})\Re x}\) there. Choose \(N\) large enough for the desired height. Each integrated term has the same form as in §3 with \(Q\) replaced by \(Q+2mb+2n/b\). Thus for large \(|\Re z|\) the same shifted estimates hold, and every pole of the continued log derivative above the real axis has residue a negative integer, counting coincidences. There are no zeros there. Below, use reflection. This proves the bounds and the absence of singularities in the indicated numerator and reciprocal-denominator half-planes. All estimates are locally uniform in the parameters and heights subject to strict inequalities.

Consequently the product on the chosen lines is bounded by a constant times
\[
 \exp\big[-\pi\sum_{l<m} d_{lm}|\Re(x_l-x_m)|\big],
 \quad
 (d_{12},d_{13},d_{23})=
 (a-\alpha-\beta+\gamma,\ a-\alpha-\gamma+\beta,\ a-\beta-\gamma+\alpha).
\]
Every pair sum is strictly positive, being twice \(a\) minus twice one imaginary label. Ordering the three real coordinates expresses the exponent sum as the two successive gaps times two such positive sums. This gives exponential integrability with every polynomial weight in the two independent differences. It also justifies deformation between allowed horizontal contours by Cauchy's theorem, subdividing a straight segment into small rectangles if necessary. These contours provide continuation from real labels by local overlap along the straight path of imaginary parts. In particular there is no extra distribution supported on a momentum subvariety from a crossed pole.

In the momentum coordinates of §2 the scalar-free trilinear form therefore has on compact smooth packets a smooth density on \(p_1+p_2+p_3=0\). Explicitly it is the two-variable Fourier integral
\[
 D_\nu(p_1,p_2,p_3)=
 \frac{e^{-2\pi\sum_l p_l L_l}}
 {\prod_l s_b(p_l+\nu_l)}
 \int_{\mathbb R^2} K_\nu(u+iL_1,v+iL_2,iL_3)
       e^{2\pi i(p_1u+p_2v)}\,du\,dv .
 \tag{25}
\]
Indeed integrate out the common real translation by ordinary Fourier inversion on Schwartz inputs. Differentiation in the two free momenta costs only moments of the exponentially integrable function and derivatives of the explicit smooth prefactor. This proof also gives local holomorphy in the three complex labels by fixing contours in each neighborhood. Restoration of the scalar in (7.41) only multiplies the density at the chosen triple.

For compact smooth \(x,y\), the output at momentum \(s\) has, apart from the scalar, the expression
\[
 e^{2\pi a s}\int D_\nu(-s,s-r,r)x(s-r)y(r)\,dr .
 \tag{26}
\]
This follows by testing against \(h\) with the first input \(Sh\). Thus the output is supported on the sum of the input supports. Translating \(y\) by the modular group inserts \(e^{2\pi iQtr}\) into (26). Repeated integration by parts shows rapid decay in \(|t|\) in \(L^2(ds)\) for **each fixed output**, with constants allowed to depend on its label. For the vacuum output the same conclusion follows from its two-point pairing.

### 8.2. Total norm and loss of all finite projections

For \(y_t=\Delta^{it}y\), apply (2) to \((Sy_t,Sx,x,y_t)\) and rotate the last input in its right channel by (1). This gives exactly
\[
 \|m(x,y_t)\|^2
     =\langle m(y_t,S^*y_t),m(Sx,x)\rangle
     =\langle \Delta^{it}m(y,S^*y),m(Sx,x)\rangle .
 \tag{27}
\]
For the first equality the rotated summand is
\(C(\Delta^{-1}y_t,Sy_t,m_i(Sx,x))\), so (3) gives the indicated inner product. The unitary group commutes with \(S^*\). On the vacuum the two components in the inner product are \(\|y\|^2,\|x\|^2\), since \(\langle Sy,S^*y\rangle=\|y\|^2\). On each other copy the matrix coefficient tends to zero by the Riemann–Lebesgue lemma applied to the \(L^1\) product of the two momentum wavefunctions. Finite-sum approximation using unitarity gives the same for their Hilbert direct sum. This proves the total-norm assertion and (22) for compact smooth packets by §8.1.

To extend the vanishing of each finite projection, approximate \(x,y\) by compact smooth packets in the test topology (multiply by expanding cutoffs). For pure inputs in two fixed copies the map \((x,y)\mapsto m(x,y)\) into \(K\) is jointly continuous. For each input separately the graph is closed by component continuity and the sum exists everywhere by (2), so the Fréchet closed graph theorem gives separate continuity. For clarity, taking a countable neighborhood base \(V_n\) at zero for the second variable, the closed sets of first variables with \(\|m(x,v)\|\le1\) for all \(v\in V_n\) cover the first space. Baire and differences give a product neighborhood with bound two, which proves joint continuity by bilinearity. By (27),
\[
 \sup_t\|m(u,\Delta^{it}v)\|^2
 \le\|m(v,S^*v)\|\,\|m(Su,u)\|.
\]
Hence bilinear approximation is uniform in \(t\). This proves (22) in full. All labels up to any fixed weight form a finite set by spectral compactness, which proves the assertion about unbounded labels.


### 8.3. A quantitative obstruction on the coefficients

For the two fixed nonvacuum inputs write \(\beta=\Im\nu_j,\ \gamma=\Im\nu_k\) and
\(d=2a-\beta-\gamma>0\). Let \(N_i=\mathcal N_b(\nu_i,\nu_j,\nu_k)\) denote exactly the constant multiplying the difference kernel in [M, (7.41), (7.51)]. In particular for \(\boldsymbol\nu=(\nu_i,\nu_j,\nu_k)\), \(\Sigma=\sum_l\boldsymbol\nu_l\), it is
\[
 \sqrt{\frac{\Gamma_b(Q)^3}{\Gamma_b(2Q)}}
 \frac{\sqrt{\prod_{l=1}^3
 \Gamma_b(Q+2i\boldsymbol\nu_l)\Gamma_b(Q-2i\boldsymbol\nu_l)}}
 {\Gamma_b(a-i\Sigma)\prod_{l=1}^3
       \Gamma_b(a-i\Sigma+2i\boldsymbol\nu_l)}.
\]
Only its absolute value matters here. Then necessarily
\[
 \boxed{\displaystyle
 \sum_{\nu_i=\lambda_i\ge0\ {\rm real}}
  |c_{ijk}N_i|^2(1+\lambda_i)^2 e^{-2\pi d\lambda_i}=\infty .}
 \tag{28}
\]
This is a necessary divergence test, with no claim that the power or exponent is optimal. We prove it using a square integral over **all** modular times, which saves powers compared with a pointwise absolute bound.

Fix nonzero compact smooth momentum profiles \(x,y\) in these inputs. With output label \(\lambda\ge0\) real, remove \(c_{ijk}N_i\) from the formula, that is, use the bare kernel whether or not the coefficient vanishes. The squared norm of the bare product integrated in \(t\) is, by (26) and Plancherel in \(Qt\),
\[
 Q^{-1}\int e^{4\pi a s}
    |D_\nu(-s,s-r,r)x(s-r)y(r)|^2\,ds\,dr .
 \tag{29}
\]
Here \(s,r\) stay in fixed compact sets and the factor \(1/s_b(-s+\lambda)\) is unimodular. For the contours used below, all heights are bounded. Thus by (25), the determinant-one change in absolute value \((s,r)\mapsto(-s,s-r)\), and Plancherel in both differences, (29) is bounded by a constant times the squared \(L^2\) norm of the difference kernel on these contours. Constants in this subsection may depend on both input labels, the packets and \(b\), but not on \(\lambda\).

Let \(u=\Re x_{12}\) and \(v=\Re x_{13}\), so \(\Re x_{23}=v-u\). Use
\[
 L_{12}=-a+\beta/2+\epsilon,\quad L_{13}=-a-\gamma/2-\epsilon,
 \quad L_{23}=-(\beta+\gamma)/2-2\epsilon,\qquad
 \epsilon=\epsilon_0/(1+\lambda).
\]
A sufficiently small fixed \(\epsilon_0>0\) works in (23), for example \(\min(a-\beta,a-\gamma)/8\). The numerator heights and negative denominator heights in pair order \(12,13,23\) are
\[
 (\gamma+\epsilon,\ a-\beta-\epsilon),\quad
 (a-\gamma-\epsilon,\ \beta+\epsilon),\quad
 (a-\beta-\gamma-2\epsilon,\ 2\epsilon).
\]
By (5.34) of [M] each reciprocal can also be expressed by reflection. Ignoring for the moment the local simple-pole factors, the absolute bound is \(C e^{-\pi H_\epsilon}\), where
\[
\begin{split}
 H_0={}&\gamma|u-\lambda/2|+(a-\beta)|u+\lambda/2|
 +(a-\gamma)|v-\lambda/2|+\beta|v+\lambda/2|\\
 &+(a-\beta-\gamma)|v-u+\lambda|,\\
 |H_\epsilon-H_0|&\le 4\epsilon\lambda .
\end{split}
\tag{30}
\]
Fixed real input shifts change the exponent by a bounded amount and were omitted in both \(H\)'s. The perturbation estimate uses the reverse triangle inequality for the two arguments of each ratio.

We claim \(H_0\ge d\lambda\). If \(e=a-\beta-\gamma\ge0\), group the terms into \(\gamma\) times the pair of absolute values in \(u\), \(\beta\) times the pair in \(v\), and
\(e(|u+\lambda/2|+|v-\lambda/2|+|v-u+\lambda|)\).
Each pair is at least \(\lambda\) and the parenthesis at least \(2\lambda\). If \(e<0\), use
\(|v-u+\lambda|\le |u-\lambda/2|+|v+\lambda/2|\) in the negative term. This leaves the two pairs with coefficients \(a-\beta,a-\gamma\). In both cases the bound follows. Also
\(H_0\ge c(|u|+|v|)-C_1\lambda\) for some \(c>0\), by the positive pair sums at \(\lambda=0\) and the triangle inequality. Thus outside a box \(\max(|u|,|v|)\le C_2(1+\lambda)\) with \(C_2\) sufficiently large, \(H_0\ge d\lambda+c(|u|+|v|)/2\).

We detail the possible pole losses. By the simple pole and uniform tail estimates of §§3 and 8.1, the squared absolute bound is \(C e^{-2\pi H_0}\) times at most the product of the three factors
\[
 1+\frac{{\bf1}_{|q|\le1}}{\epsilon^2+q^2},\qquad
 q=u+\lambda/2+c_1,\quad v-\lambda/2+c_2,\quad v-u+\lambda+c_3 ,
 \tag{31}
\]
where \(c_l\) are fixed real shifts. Indeed only the reciprocal in pair 12 and the numerators in pairs 13 and 23 can approach height \(a\) after reflection. Other factors stay uniformly below that height. For bounded \(\lambda\) the estimate integrates with a uniform finite constant. For large \(\lambda\) the three indicated strips have empty common intersection, since the difference of the second and first arguments differs from the third by \(-2\lambda+O(1)\). Any two have independent normals with absolute determinant one. On the box, expansion of (31) therefore costs at most
\[
 C\big((1+\lambda)^2+(1+\lambda)/\epsilon+1/\epsilon^2\big)
      \le C'(1+\lambda)^2
\]
after integration, using \(\int_{\mathbb R}(\epsilon^2+q^2)^{-1}dq=\pi/\epsilon\). Off the box even the crude polynomial bound \(C(1+\lambda)^6\) is absorbed by the additional exponential tail. This proves the bound \(C(1+\lambda)^2 e^{-2\pi d\lambda}\) for (29).

Finally remove the vacuum and the finitely many complementary copies in (22). The remaining total norm squared has a strictly positive limit, so its integral over all \(t\) diverges. Nonnegativity allows exchanging the sum and integral. The upper bound on (29), multiplied by \(|c_{ijk}N_i|^2\) and summed, forces (28). This argument uses no asymptotic formula for the Barnes functions.

## 9. Removing W for mixed spectra by analytic continuation

This section extends §7 using the same Hilbert intertwiner input **only for real nonvacuum labels** and the three-point formula of §8. We use (18) for the actual labels as before. We require the identification of (7.51) with the product tensor (7.48) at principal labels and its stated continuation for the prescribed tensors. These are single-triple representation inputs. This extension does not require any Clebsch–Gordan decomposition with complementary inputs.

The point is that continuing just matrix elements on compact packets does not by itself continue a conjugation by a unitary. We establish a weighted estimate to justify this operation.

### 9.1. Two bounds

Fix a compact smooth middle packet \(w\) in the common momentum coordinates, supported in \([-1,1]\). Define \(A_\nu\) by the kernel in (26) with \(x=w\), dropping *both* the structure constant and the scalar normalization. Consider the connected open tube of parameters obtained by allowing all real parts and taking sufficiently small open neighborhoods of the imaginary triples in \([0,a)^3\) where (23)–(24) hold with strict inequalities and \(|\Im\nu_l|<a\). More explicitly take the union of small open balls about these triples on each of which one fixed height choice works and the bounds below hold. The union is connected because the base cube is connected and each ball meets it.

The kernel vanishes unless \(|s-r|\le1\). At any given base triple use (24) and (25). Up to bounded factors on this band, the exponent in its absolute bound is
\[
 \pi[2as+2sL_{13}+(\alpha+\gamma)|s|].
\]
For \(s\ge0\) this is \(-2\pi\delta s\), and for \(s<0\) it is \(2\pi(\alpha+\gamma+\delta)|s|\). In particular, on a small complex neighborhood with the same fixed heights there is \(0<\sigma<2\pi a\) such that
\[
 |A_\nu(s,r)|\le C\,{\bf1}_{|s-r|\le1}
       e^{\sigma(s_-+r_-)},\qquad s_-=\max(0,-s).
 \tag{32}
\]
Here choose \(\pi(\alpha+\gamma+\delta)<\sigma<2\pi a\) at the base triple. Constants can be taken uniform locally in all real parts. These inequalities also apply to any fixed larger band with a changed constant. Therefore \(A_\nu\) defines a bounded sesquilinear form on \(H_\sigma=L^2(e^{2\sigma p_-}dp)\), acting on the underlying unweighted pairing. Indeed after removing the weights the kernel is bounded on a band, so the elementary row and column integral bounds give boundedness by Cauchy–Schwarz. The forms are holomorphic there by dominated integration on compact packets, local bounds and density. In these statements (25) is independent of the choice of common heights by contour deformation. For general test inputs (26) as a form follows by compact cutoff approximation and continuity.

Next interpret (8) for \(|\Im\nu|<a\) with \(\overline\Theta\) replaced by \(1/\Theta\), and denote it by \(P(\nu)\). It is even and holomorphic as a bounded operator, also with the weight \(H_\sigma\) on the momentum leg for every \(0<\sigma<2\pi a\). For \(\Theta^{\pm1}\) this follows from cancellation of the opposite real exponential rates of the two factors at either end of the momentum line, locally uniformly in \(\nu\), and scalar Cauchy estimates. The last group factor of (8) is unitary on the weighted space by decomposing in momentum. For each of the two \(\phi\) factors consider its blocks between unit intervals \([l,l+1)\) of input momentum and \([m,m+1)\) of output momentum. Each has norm at most one without weights. If \(l-m\ge3\), the kernel in this block is a unitary group multiplier times a phase times \(F(s-r)\) or \(\overline{F(s-r)}\) for \(s\) output and \(r\) input, by the shift computation of (10). The single-factor distribution formula follows by the same Gaussian regularization, first on compact smooth vectors. If necessary increase 3 to a fixed threshold for (7). Thus the block norm is at most \(C e^{-2\pi a(l-m)}\) for large \(l-m\), by integrating the kernel bound on unit intervals.

For precision, the infinitely many blocks with no decay in the forward direction can be treated using unitarity on the positive half-line. Between negative intervals the weighted bounds acquire a factor at most \(e^\sigma e^{\sigma(l-m)}\) for all \(l,m<0\). This is summable as a function of \(l-m\) in both directions after the tail bound. For \(m<0\le l\) the cost is at most \(e^{-\sigma m}\), giving the same summable majorant using \(l-m\ge-m\) and \(\sigma<2\pi a\). Summing a scalar convolution of interval norms on \(\ell^2(\mathbb Z)\) is bounded by the \(\ell^1\) norm of the majorant, by the triangle inequality for translates. For all output intervals \(m\ge0\) together just use unweighted unitarity and the fact that the input weight dominates one. This proves the weighted assertion, including arbitrary multiplicity on the group leg.

### 9.2. Continuation of the sliced identity

Let \(h,g\) be compact smooth momentum packets in the first and third copies, and take group vectors \(\xi,\eta\) smooth compact in the concrete group coordinates. With \(\omega(x)=\langle\xi,x\eta\rangle\), consider the scalar
\[
 \left\langle P(\overline{\nu_1})(\xi\otimes h),
        (1\otimes A_\nu)P(\nu_3)(\eta\otimes g)\right\rangle .
 \tag{33}
\]
This means the weighted form pairing of §9.1, extended to the group tensor factor by the identity. It is holomorphic on the tube, locally using one common \(\sigma\) in (32). The conjugated label in the first slot accounts for antilinearity. Definitions agree for overlapping weights by density of compact packets in the more strongly weighted space.

For the other side take the form (26) between \(h,g\) with middle vector
\((\omega\otimes{\rm id})P(\overline{\nu_2})^* w\).
It too is holomorphic. On the compact set of \(s,r\) from \(h,g\) the integral against this middle vector is a bounded linear functional of its unweighted \(L^2\) profile, locally uniformly and holomorphically by (25). For real triples equality to (33) follows from §7.2 and (7.51), cancelling the nonzero scalar (7.41) for principal labels. Indeed (19) gives a bounded operator there, so its weighted pairings agree with that operator by compact approximation. Real **positive** triples suffice. The identity theorem, first in each variable on a polydisk and then by connectedness, gives equality on the tube.

For the actual real or purely imaginary labels \(P(\bar\nu)=P(\nu)\) by evenness. Restore the scalar and \(c_{ijk}\). By G the resulting block is bounded on the unweighted space, so (33) indeed computes its slice, since the restrictions agree on a dense subspace of the weighted space. The middle vector is a compact smooth packet by (10). Equations (3) and (26) give exactly (5). Compact smooth packets are dense in the test topology, and the group functionals used are norm dense in span. Vacuum blocks were handled in §7.2. This proves the mixed-spectrum reduction to G alone under the indicated inputs.

## 10. Source locations and verification scope

The primary source throughout is [M, arXiv:2611.06907v1](https://arxiv.org/abs/2611.06907v1). Useful locations in its PDF are the [quantum dilogarithm](https://arxiv.org/pdf/2611.06907#page=54), [group coordinates](https://arxiv.org/pdf/2611.06907#page=58), [representation formulas](https://arxiv.org/pdf/2611.06907#page=64), [tensor product and kernel](https://arxiv.org/pdf/2611.06907#page=72), [test vectors and slice claims](https://arxiv.org/pdf/2611.06907#page=75), [three-point maps](https://arxiv.org/pdf/2611.06907#page=80), [action and implementation](https://arxiv.org/pdf/2611.06907#page=86), and [reconstruction conjecture](https://arxiv.org/pdf/2611.06907#page=99). Equation numbers containing a decimal point refer to that version. The proofs use standard Hilbert-space spectral calculus, Fourier analysis, and the bicommutant and spatial tensor product commutation theorems.

The companion verifier checks exact finite identities underlying the argument, including a nontracial example, the order of group legs, the moment inequality, the coordinate and phase computations for (10)–(12), and the contour and exponent identities of §§8–9. The infinite-dimensional estimates and quantifiers are proved here. Running the verifier does not establish any of the unproved representation inputs, determine the growth of the infinite data of a CFT, or certify a full correspondence.
