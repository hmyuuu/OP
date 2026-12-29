# The genus-two \(A_1\) chiral algebra from finite relations

**Partial Result for PC-13563 (PC-013563)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result and physical inputs

The problem asks for equality of the nilradical of the Schur \(C_2\)-algebra with the kernel of its projection to the Higgs ring. We treat the **unpunctured surface of genus two, type \(A_1\)**. The ambient vertex algebra in the free-field construction has an invertible Higgs coordinate. A calculation solely in that ambient algebra loses information even about the nilpotence order of the stress tensor.

Here and below [O] denotes [The Chiral Algebra of Genus Two Class S Theory](https://arxiv.org/pdf/2009.11629) and [F] denotes [A geometric free field realisation for the genus-two class S theory of type \(a_1\)](https://arxiv.org/pdf/2104.11668). Equation numbers prefixed by these letters refer to those papers.

**Theorem.** Let \(V\) be the explicitly defined vertex superalgebra of §2. Then the following statements hold.

1. \(V\) is simple. Any connected nonnegatively graded conformal vertex superalgebra with discrete half-integral weights, finite weight spaces and the finite data in §2 is isomorphic to \(V\) by the named fields. This includes algebras in which these fields are not assumed to generate. The conformal vector must be the full one.
2. The supercommutative presentation in §5 gives the entire \(R=V/C_2(V)\). The kernel of the map to the unreduced ambient free-field chart is a two-dimensional square-zero ideal, with one class each in weights four and six. For \(t=[T]\) and \(N=\operatorname{Nil}(R)\),
   \[
        t^3\ne0,\quad t^4=0,\qquad N^4\ne0,\quad N^5=0.
   \]
3. As a Poisson algebra,
   \[
   R/N=\mathbb C[x,y,z]/(xy-z^4),\qquad
   \{z,x\}=2x,\quad \{z,y\}=-2y,\quad \{x,y\}=-8z^3 .
   \tag{1}
   \]
   This is the classical Higgs ring of the dumbbell quiver. Under the Higgs assignments in [O, §3.2 and Table 2], the canonical projection has kernel \(N=I_+\).

**Scope.** For the SCFT application take as inputs the Schur construction with its connected positive-energy grading, the finite OPEs [O, (4.21)–(4.36)] including indicated regular pairs, the two nulls [O, (B.4), (B.10)], and the Higgs assignments. The OPEs and nulls are reported results of calculations in the gauged theory. We check them independently in the free-field algebra. We do not redo the gauged BRST cohomology calculation of [O, (4.11)] or prove the physical gauging prescription. The theorem is unconditional about the explicit algebra and gives an implication from **finite** data about the physical theory. In particular there is no assumption of completeness of a list of BRST classes in unbounded weight, of equality of characters, or of an injective map on \(C_2\)-algebras.

[O, §4.2 and §4.5] conjectures completeness after low-weight checks. [F, §II] provides the free fields. The order-six modular equation mentioned in [O, §6 and Appendix B] motivates a search for a weight-twelve null. The minimal vanishing power in \(R\) here occurs already at weight eight. We draw no inference about the minimal modular equation from that exponent. The reconstruction target is [Conjecture 2 of the original paper](https://arxiv.org/pdf/1707.07679). The exponent uses the convention of [The Nilpotency Index for 4d N=2 SCFTs](https://arxiv.org/pdf/2503.05975). Our contributions concern the finite characterization, the all-weight presentation and the exact nilpotent structure. The Higgs surface, free fields and low-weight physical relations are prior inputs.

## 2. Algebra, gradings and the finite data

Use \(a_{(m)}b=[u^{-m-1}]Y(a,u)b\), \(ab=a_{(-1)}b\), right association and prime for translation. A string of creation oscillators acting on a momentum vacuum below denotes a **state**. In particular, nested products of arbitrary composite fields need not coincide with concatenation of their oscillators.

Use even currents \(d=\partial\delta,\ Z=-\partial\phi\) and odd currents \(\eta_1,\ldots,\eta_4\). Their only singularities are double poles with matrix
\[
   (2)\oplus(-2)\oplus\Omega,\qquad
   \Omega_{13}=\Omega_{24}=1
\]
with the skew partners understood and all other entries of \(\Omega\) zero. Take the isotropic momentum vacua \(E_j=e^{j(\delta+\phi)/2}\), \(j\in\mathbb Z\), with trivial cocycle, so \(d_0,Z_0\) both act by \(j\). Here subscripts on currents are oscillator indices. Write \(a[r]=a_{-r}\) for \(r\ge1\) and omit \([1]\) on creation operators. Put
\[
 \tau=-\eta_1\eta_3-\eta_2\eta_4,\qquad
 \mathcal A=\{12,14,23,34,0\},\qquad
 \alpha_{ij}(\eta)=\eta_i\eta_j,\quad
 \alpha_0(\eta)=\eta_1\eta_3-\eta_2\eta_4 .
\]
Use the following 17 states, with \(E_0\) implicit on neutral states.
\[
\begin{aligned}
 &Z,\qquad T=\tau+(d^2-Z^2)/4-d[2],\qquad X=E_2,\\
 &P_i=\eta_i E_1,\qquad
 Q_i=\big((d^2-d[2])\eta_i-2\eta_i\tau-2d\eta_i[2]+2\eta_i[3]\big)E_{-1},\\
 &Y=(Q_1)_{(1)}Q_3,\qquad
 W_a=d\alpha_a(\eta)-\partial\alpha_a(\eta)\qquad(a\in\mathcal A).
\end{aligned}
\tag{2}
\]
The derivative in the last line replaces one \(\eta_i\) at a time by \(\eta_i[2]\). This is the normalization of [F, (10)–(24)] with the five-dimensional basis chosen here and \(Y\) defined by [F, (20)]. Let \(V\) be the subalgebra they generate. The charge is \(j\), the conformal weight is \(j+\sum r\) on oscillator states. The fields \(P_i,Q_i\) are odd, all others even. \(Z\) has weight one, \(W_a\) weight three and the others weight two. The conformal structure follows from the double poles and \(T\) above, or from its verified singular products on the generators. The ambient grading is unbounded below.

**Finite data for comparison.** Use [O, (4.21)–(4.36)] including zero singular parts for the pairs covered there. More explicitly, specify all unordered generator pairs except \(W_a,W_b\), in the following dictionary to [O]. Indices \(I=1,2\) are the two doublet indices.
\[
\begin{gathered}
 J=Z,\quad B^+=X,\quad B^-=Y,\quad
 D^{+I}=\sqrt2 P_I,\quad D^{-I}=\sqrt2 Q_I,\quad
 \bar D^+_I=\sqrt2 P_{I+2},\quad\bar D^-_I=\sqrt2 Q_{I+2},\\
 X_{\rm O}=-2 W_{12},\qquad \bar X_{\rm O}=2 W_{34},\qquad
 \sum_A\sigma^A C^A=
 \begin{pmatrix}-2 W_0&-4 W_{14}\\-4 W_{23}&2 W_0\end{pmatrix}.
\end{gathered}
\tag{3}
\]
Here \(\epsilon_{12}=1=-\epsilon^{12}\). The matrix contraction uses
\(\sum_A(\sigma^A)^i{}_j(\sigma^A)^k{}_l=2\delta^i_l\delta^k_j-\delta^i_j\delta^k_l\).
The function **singular_table** is an explicit, rational specification of all 138 pairs, ordered from simple to higher pole. Thus it also disambiguates conventions. For example \(Z_{(1)}Z=-2\mathbf1\), \(T_{(3)}T=-13\mathbf1\).

Require in addition the following two homogeneous identities, [O, (B.4) and (B.10)]. Write \(\Sigma P Q=\sum_{i=1}^2 P_i Q_{i+2}\), with the same index rule for reversed letters and primes.
\[
\begin{aligned}
0={}&XY-Z^4+4\Sigma P Q-4TT+6T''+8Z^2T-12(ZT)'\\
   &+4(Z^3)'-9Z'Z'-14ZZ''+5Z''',\\
0={}&Z^3T+3ZZ'Z'-2ZTT-Z(ZT)' + Z\Sigma P Q
 +\Sigma Q'P-\Sigma P'Q\\
 &+ZT''-Z'T'-\tfrac56 ZZ'''-4Z'Z''
 +\tfrac14(XY'-X'Y)+\tfrac13 T'''+\tfrac14 Z'''' .
\end{aligned}
\tag{4}
\]
Powers and products in these identities are nested from the right. The checks **nulls** and **singular_table** evaluate states, before taking any quotient, by the rule in §8.

## 3. The lowest-weight obstruction

Let a vertex algebra generated by fields with these data act on an untwisted lower-bounded graded module with a nonzero finite-dimensional bottom space of conformal weight \(h\). We only need diagonal \(L_0\). For homogeneous \(a\), put \(o(a)=a_{(\mathrm{wt}(a)-1)}\). Choose on the bottom space a \(Z_0\)-eigenvector \(v\) whose eigenvalue \(\ell\) has maximal real part. Positive-charge zero modes kill \(v\) because they preserve the bottom space and raise that eigenvalue. Semisimplicity of \(Z_0\) is unnecessary.

Here are details of the zero-mode calculation. Put \(\varepsilon=(-1)^{|a||b|}\). For weight-two \(a\), on this space,
\[
\begin{aligned}
 o(ab)&=\varepsilon o(b)o(a)-o(a_{(0)}b),\\
 o(a'b)&=o(a_{(0)}b)-2\varepsilon o(b)o(a),\\
 [o(a),o(b)]_{\rm super}&=o(a_{(0)}b)+o(a_{(1)}b).
\end{aligned}
\tag{5}
\]
Indeed the normal-product mode formula leaves only
\(\varepsilon\sum_{j=0}^1 b_{(\mathrm{wt}(b)-j)}a_{(j)}\)
on the bottom space. Commuting the first term gives the first identity. For \(a'\) use \((a')_{(j)}=-j a_{(j-1)}\), and the final identity is the mode commutator. For weight-one \(Z\) the corresponding formula is \(o((\partial^k Z)b)=(-1)^k k!\,o(b)o(Z)\). Also \(o(a')=-\mathrm{wt}(a)o(a)\) and \(o(Tb)=(h+\mathrm{wt}(b))o(b)\).

Let \(A,P,Q,Q_1^*\) denote the eigenvalues on \(v\) of the zero modes of \(X_{(0)}Y,\ \Sigma P_{(0)}Q,\ \Sigma Q_{(0)}P,\ \Sigma Q_{(1)}P\), respectively. The traces cancel the matrix in (3). Using [O, (4.26), (4.30)] gives
\[
\begin{aligned}
 A&=-40\ell-8\ell^3-32\ell^2+16h+16(h+1)\ell,\\
 P&=-2\ell^2+4h+2(h+1)\ell-6\ell,\\
 Q&=-2\ell^2+4h-2(h+1)\ell+6\ell,\qquad
 Q_1^*=2\ell^2-4h-6\ell .
\end{aligned}
\]
For instance the state in the first entry is
\(-20Z''-8Z^3+16(Z^2)'-8T'+16TZ\).
In (4), \(XY,\,\Sigma P Q,\,\Sigma P'Q,\,\Sigma Q'P,\,XY'-X'Y\) contribute respectively
\(-A,-P,P,3Q+2Q_1^*,2A\) by (5). Thus (4) implies
\[
\begin{aligned}
 R_4&=-4h^2+(8\ell^2+12\ell-4)h-\ell^4-4\ell^3+3\ell^2+10\ell=0,\\
 R_5&=\ell(\ell^2h+\ell^2-2h^2+\ell h-4h+\ell-2)=0.
\end{aligned}
\]
Set \(u=\ell^3+3\ell^2-4\ell-4,\ v_0=6\ell+4\). Direct elimination gives
\[
 \ell R_4-2R_5=\ell(\ell+1)(v_0 h-u),\qquad
 v_0^2 R_4(\ell,u/v_0)=8\ell^3(\ell+1)^2(\ell+2).
\]
At \(-2/3\), \(u\ne0\). At \(0,-1\), \(R_4\) is respectively \(-4h(h+1),-4(h+1)^2\). At \(-2\) the linear equation gives \(h=-1\). Hence
\[
 (\ell,h)\in\{(0,0),(0,-1),(-1,-1),(-2,-1)\}.
 \tag{6}
\]
We need only the exclusion of positive bottom weight. We make no existence claim for modules at the listed pairs.

## 4. Why the finite data determine the whole algebra

We use the following elementary spanning argument. Suppose every singular product of a finite list of positive integral weight fields is a sum of nested products of derivatives of fields on the list, including scalar multiples of the vacuum. The sum of the *undifferentiated* weights in each resulting word is strictly smaller than that of the pair. Then the generated algebra is spanned by sorted strings of negative modes on the vacuum, without repeated identical odd modes. To see this, filter arbitrary strings of generator modes by the sum of the generator weights. Commuting two modes past one another produces, in addition to the signed swap, modes of singular products. Expanding those modes by the normal-product and derivative formulas decreases this filtration. The expansions on any fixed suffix truncate by the field axiom. Induct on the filtration, moving nonnegative modes right until they kill the vacuum and sorting negative modes. A repeated odd mode is half its supercommutator. This proves the assertion, including connectedness when the vacuum is nonzero.

For (2), **closure** checks the hypothesis for all pairs. For any algebra realizing §2, and importantly for diagonal pairs of realizations, there is also a purely formal way to fill in the missing \(W,W\) singular products. Each \(W\) is a linear combination of \(P_{i(0)}Q_j\). For example \(W_{12}=-P_{1(0)}Q_2/2\) and \(W_0=-(P_{1(0)}Q_3-P_{2(0)}Q_4)/2\). Use
\[
 (P_{i(0)}Q_j)_{(m)}W
 =P_{i(0)}(Q_{j(m)}W)+Q_{j(m)}(P_{i(0)}W),\qquad m\ge0.
\]
The inner expressions, by skew symmetry and [O, (4.33)–(4.36)], involve only derivatives and products of \(Z,T,P,Q\). In each monomial there is just one odd factor, with the other factors \(Z,T\). Apply the derivation \(P_{i(0)}\) or commute \(Q_{j(m)}\) through the products. Only known pairs are used. More explicitly the factors accompanying the odd field are at most a single \(Z\) or \(T\), possibly differentiated. Their singular products with \(Q\) are derivatives of \(Q\), so even the commutator terms require no \(W,W\) pair. This gives common expressions of weight \(5-m\). The spanning argument applies.

Let \(B\) be any algebra in the theorem and \(U\) its subalgebra generated by the named fields. The graded quotient **as a module** \(B/U\), if nonzero, has positive bottom weight because the vacuum is shared. Its grading is by the same \(T\). Equation (6) excludes it. Likewise any nonzero proper ideal of \(U\) would have positive bottom weight, since it is stable under \(L_0\) and cannot contain the vacuum. So \(B=U\) is simple. The same applies to \(V\), whose grading and finite weight spaces follow from the spanning argument.

Finally, inside \(B\times V\) take the subalgebra generated by the corresponding pairs and the diagonal vacuum. The common formulas just proved imply that its weight-zero space is precisely the diagonal vacuum line. This point prevents an extra weight-zero summand from invalidating the argument. Both projections are onto, and their kernels are zero by (6) applied to each nonzero candidate kernel. This proves the claimed uniqueness and gives the identification without an assumed universal presentation.

## 5. The entire commutative superalgebra

Write \(x,y,z,t,p_i,q_i,w_a\) for the classes in \(R\) corresponding to the capital letters in (2). Multiplication is induced by \((-1)\)-product, and the bracket by zero product. Use the same \(\alpha_a\) as in §2 on any quadruple of anticommuting variables. Define
\[
 b=-p_1q_3-p_2q_4,\quad D=b-z^2t+2t^2,\qquad U=z^2-2t .
\]
Here \(D\) is a weight-four class, distinct from the field names in (3). Extend \(w_{ij}\) antisymmetrically with \(w_{13}=w_0/2,\ w_{24}=-w_0/2\), zero diagonal. Define rational constants in the exterior algebra on \(\theta_1,\ldots,\theta_4\) by
\[
 \tau_\theta=-\theta_1\theta_3-\theta_2\theta_4,\quad
 \alpha_a(\theta)\theta_i=\sum_j c_{ai}^j\tau_\theta\theta_j,\qquad
 \alpha_a(\theta)\alpha_b(\theta)=k_{ab}\tau_\theta^2.
\]
The four \(\tau_\theta\theta_i\) form a basis of degree three. Each matrix \(c_a\) has trace zero. Indeed only \(a=0\) has diagonal entries, \(1,-1,1,-1\). Up to symmetry the nonzero constants \(k\) are \(k_{12,34}=k_{14,23}=-1/2,\ k_{00}=-1\).

**Presentation.** Start with the free supercommutative algebra on the 17 symbols. Impose the following relations, in both choices
\((f,g,u)=(p,q,x),(q,p,y)\) where applicable.
\[
\begin{aligned}
 xy&=z^4-4z^2t-4t^2+4D,& zD&=0,& 3tD&=4t^3,\\
 p_i q_j&=z w_{ij}-\tfrac12\Omega_{ij} b,&
 ut&=-f_1f_3-f_2f_4,&
 u g_i&=U f_i,\\
 t^2 f_i&=0,& u w_a&=z\alpha_a(f),&t\alpha_a(f)&=0,\\
 w_a f_i&=zt\sum_j c_{ai}^j f_j,&
 tw_a&=0,& w_a w_b&=k_{ab}z^2t^2 .
\end{aligned}
\tag{7}
\]
These are 27, 56 and 34 tests in weights four, five and six, respectively, counting the indicated index ranges and using unordered pairs for \(w_a w_b\). We do not require independence of these tests. Their validity in \(R\) is proved by the finite calculation **check_relations** described in §8. In particular we use \(t^2 p_i=t^2 q_i=0\) as independently checked identities. They are not inferred by setting odd symbols to zero.

Let \(S\) be the quotient by (7), so \(S\to R\) is onto. We prove it is an isomorphism. First, in \(S\),
\[
 zt^3=0,\qquad t^4=0.
 \tag{8}
\]
Indeed multiply \(3tD=4t^3\) by \(z\), then use \(t^2b=0\) to obtain
\(\tfrac43t^4=t^2D=-z^2t^3+2t^4=2t^4\).

The space \(K=\langle D,t^3\rangle_{\mathbb C}\) is an ideal. For clarity, \(xb=Uxt\) by \(xq_i=Up_i\), and antisymmetry of \(p_iq_j\) gives
\[
 b p_i=\sum_{j=1,2}p_j p_i q_{j+2}
     =-\sum_{j=1,2}p_jp_{j+2}q_i=xtq_i=Ut p_i.
\]
Interchanging \(p,q\) fixes \(b\), so \(D\) kills \(x,y,p_i,q_i\). Also \(b w_a=0\). To see this, write \(b=-\tfrac12\sum_i e_i p_iq_{\hat i}\) with \(\hat i\) the symplectic partner and \(e_i=\Omega_{i\hat i}\). Substitute \(w_a p_i\) from (7) and use \(t p_jq_{\hat i}=-e_i\delta_{ij}tb/2\). The result is proportional to \(\operatorname{tr}c_a=0\). Thus \(Dw_a=0\). The only nonzero generator action possible on \(D\) is \(tD=4t^3/3\). All generators kill \(t^3\), using (8), \(tw_a=0,\ t^2f_i=0\) and \(ut=-f_1f_3-f_2f_4\). In particular \(K^2=0\).

Modulo \(K\), the following list spans over \(\mathbb C[z]\). Each row with signs is taken once for each of \((u,f)=(x,p),(y,q)\) with the corresponding sign.
\[
\begin{array}{c|l}
\text{charge}&\text{representatives}\\ \hline
0&1,\ t,\ t^2,\ w_a\\
\pm 2m,\ m\ge1&u^m,\ u^mt,\ u^mt^2,\ u^{m-1}\alpha_a(f)\\
\pm(2m+1),\ m\ge0&u^m f_i,\ u^m t f_i
\end{array}
\tag{9}
\]
Here is a reduction procedure. Replace mixed \(p,q\) pairs by (7) with \(b=Ut\), then products of two \(w\)'s, then \(w\)'s touching any odd factor. Eliminate \(xy\) by the first relation. A leftover \(w_a\) times a power of \(u\) reduces by \(uw_a=z\alpha_a(f)\). If the remaining odd letters oppose the charge of \(u\), convert one using \(ug_i=Uf_i\) and reduce mixed pairs again. This conversion consumes a power of \(u\) and any mixed pair consumes two odd letters. Once odd letters all have one sign, a pair lies in the span of \(\alpha_a(f),ut\). Any triple is a linear combination of \(ut f_i\) by the exterior identity defining \(\tau_\theta\), and a quadruple is proportional to \(u^2t^2\). Higher exterior degrees vanish. The remaining reductions are exactly \(t^3=0\) modulo \(K\), \(tw_a=t\alpha_a(f)=t^2f_i=0\).

## 6. Lower bounds and the two classes at the origin

Let
\[
 L=\mathbb C[s^{\pm1},z]\otimes\Lambda(\theta_1,\ldots,\theta_4),
 \qquad \{z,s\}=s
\]
with central \(\theta_i\) and the other basic brackets zero. Project ambient states by sending \(E_j\) to \(s^j\), both first bosonic oscillators to \(z\), the four first odd oscillators to \(\theta_i\), and all higher oscillators to zero. This map factors through \(C_2\) and is Poisson. Indeed, in the current and exponential field formula of §8, all positive powers of the creation exponential project to zero because the first coefficient contains \(d-Z\) and the higher logarithmic coefficients are higher oscillators. Surviving current creators have power zero. Thus a strictly positive power of the field variable cannot survive, and the constant term is ordinary multiplication. For the simple pole the only possible contributions are a first boson hitting a momentum and the reverse momentum shift on a first boson. These give exactly the bracket displayed above. In particular an odd-odd double pole creates no surviving simple pole.

In fact this identifies the ambient \(C_2\)-algebra with \(L\). The first oscillators and the exponentials generate that quotient, the exponentials multiply as a group, and \(\partial E_1=(d-Z)E_1/2\) sets the two bosonic symbols equal there. The projection just constructed is a left inverse to the resulting surjection from \(L\).

The induced map \(\pi:R\to L\), with \(\tau=\tau_\theta\) in the following display, is
\[
\begin{aligned}
 x&\mapsto s^2,&y&\mapsto s^{-2}(z^4-4z^2\tau-4\tau^2),&
 z&\mapsto z,&t&\mapsto\tau,\\
 p_i&\mapsto s\theta_i,&q_i&\mapsto s^{-1}(z^2-2\tau)\theta_i,&
 w_a&\mapsto z\alpha_a(\theta).
\end{aligned}
\tag{10}
\]
This kills \(D,t^3\). The images of (9) are independent over \(\mathbb C[z]\). Distinct charges have distinct \(s\)-powers. In each charge order by least exterior degree and inspect that homogeneous component. The even degrees use \(1\), the independent forms \(\tau,\alpha_a\), and \(\tau^2\), with only the \(\alpha_a\) subset needed for the primitive part. The odd degrees use the two bases \(\theta_i\) and \(\tau\theta_i\). Multipliers on leading components are nonzero powers of \(z\) or \(1\), including for the negative charges where \(y,q_i\) start with factors \(z^4,z^2\). This proves independence without inverting \(z\).

It remains essential to show that \(D,t^3\) survive **internally**. The computation **lower_bound** uses all \(a_{(-2)}b\) with the correct gradings, independently of the list (7). It gives the following integer column counts and exact ranks.

| weight | columns | rank | augmented by | augmented rank |
|---|---:|---:|---|---:|
| 4 | 12 | 8 | \(D\) | 9 |
| 6 | 146 | 49 | \(t^3\) | 50 |

The sectors and algorithm are detailed in §8. These classes have different weights. Hence \(S\to R\) is injective as well as surjective, and \(\ker\pi=K\) with precisely the action computed above. The kernel is supported at the cone point since \(x,y,z\) annihilate it. Equivalently it is the kernel of localization at \(x\), as \(\pi(x)\) is invertible. The chart inverts \(x\) and has a square root \(s\), so no assertion of surjectivity onto all of \(L\) is needed.

For example, the weight series (ordinary dimensions, variable \(v\)) is
\[
 H_R(v)=v^4+v^6+
 \frac{1}{1-v}\left(1+v^2+5v^3+v^4+
 \frac{2v^2(5+10v^2+v^4)}{1-v^2}\right).
\]
This follows from (9), with the first two summands accounting for the kernel.

Now put \(N_0=(t,p_i,q_i,w_a)\). Its image in \(L\) lies in the positive exterior ideal, so \(N_0^5\subset K\). Every term of \(N_0^5\) has weight at least ten, whereas \(K\) ends in weight six. Thus \(N_0^5=0\). The product \(p_1p_2p_3p_4\) has nonzero image, so this bound is sharp. Setting \(N_0=0\) in (7) gives precisely \(xy=z^4\). The quotient is a domain, also seen from \(x=s^2,\ y=s^{-2}z^4\). Consequently \(N=N_0\), including the odd classes in the supercommutative convention. The map from (10) followed by killing the \(\theta_i\) is Poisson and has kernel exactly \(N\). This verifies Poisson descent even for odd pairs, and gives (1). Equations (8) and the augmented weight-six rank give the exact index four of \(t\).

## 7. Independent calculation of the Higgs ring

We include a classical invariant calculation to check the target scheme. Work over \(\mathbb C\) with the complex moment-map quotient of the dumbbell description [O, Fig. 1 and (3.2)–(3.5)]. The middle group is \(SL_2\). Each end contributes a doublet of adjoint vectors for its own \(SL_2\), and a singlet under that end which is a doublet under the middle group. Combine the two singlets into oppositely charged doublets \(u,v\) as in [O, (3.4)].

At one end the two adjoint vectors \(A_1,A_2\) obey \([A_1,A_2]=0\), the three minors of a \(3\times2\) rank-at-most-one matrix. The quotient by these equations is the subring generated by \(r_i a_j\) in a polynomial ring in a three-vector \(r\) and a two-vector \(a\). Indeed the minors allow exchanges of column indices between factors, leaving one monomial per pair of row and column multiplicities. This also proves reducedness there. The adjoint group acts by \(SO_3\) on \(r\). Invariants of a single vector are polynomials in \(r\cdot r\), since a nonisotropic vector can be rotated to the first axis, including a sign change on that axis. Keeping equal degrees in \(r,a\) gives the even subring on a doublet, represented by a symmetric matrix \(A=aa^{\mathsf T}\) with \(\det A=0\). The notation absorbs the quadratic factor of \(r\) into this new doublet. Likewise obtain \(B\) from the other end.

The remaining middle moment equation, in symmetric doublet indices, is
\[
 A+B+uv^{\mathsf T}+vu^{\mathsf T}=0 .
\]
Nonzero coefficients of the two rank-one matrices have been absorbed into their normalizations. This order of computing invariants and imposing equations is scheme-theoretic. For the end groups the remaining equations are invariant, and averaging projects their ideal onto the ideal they generate among invariants. The same fact applies below to a sign group and to \(SL_2\), by averaging over a compact form on each finite polynomial degree.

Eliminate \(B\), use the even subring in \(a\), and write \([a,u]=a_1u_2-a_2u_1\). The determinant left over is
\[
 \det(aa^{\mathsf T}+uv^{\mathsf T}+vu^{\mathsf T})
       =2[a,u][a,v]-[u,v]^2 .
\]
For three doublets the \(SL_2\) invariants are freely generated by \(r=[a,u],\ s_0=[a,v],\ l=[u,v]\). One direct check is to work on \(l\ne0\), where the last two doublets can be sent to \((1,0),(0,l)\), and the remaining two coordinates are recovered from \(r,s_0,l^{\pm1}\). The analogous frame on \(r\ne0\) removes any possible denominator in \(l\) by intersecting the two polynomial localizations. The first frame also proves algebraic independence. Imposing \(2rs_0=l^2\) and retaining invariants under simultaneous negation of \(r,s_0\) now gives
\[
 z=-l,\quad x=2r^2,\quad y=2s_0^2,\qquad xy=z^4 .
\]
There are no other relations. For instance the sign invariants before imposing the determinant are generated by \(r^2,rs_0,s_0^2,l\) with just the quadratic determinant relation, by direct monomial pairing. This computation required no assumption of reducedness of the final moment quotient.

Normalize the singlet bracket by \(\{u_i,v_j\}=\epsilon_{ij}\), with no brackets against the end variables. Then \(-l\) acts by \(+1,-1\) on \(u,v\), giving the first two brackets in (1). Bracketing \(xy=z^4\) with \(x\) and cancelling \(x\) in the domain gives the last one. This agrees with [F, (1)–(2)] and [O, (3.6)–(3.8)] up to the choice of charged bases. Reciprocal rescaling of \(x,y\) is immaterial. With [O, Table 2] the Schur-to-Higgs map takes \(Z,X,Y\) to these generators and kills the other generators. Since the kernel computed in §6 is exactly their ideal, the equality here is the canonical one.

## 8. Reproduction of the finite proofs

The accompanying **verify_all.py** is part of the proof. It uses only signed integer arithmetic and exact rational numbers. The following details specify the calculation so it can be implemented independently.

### 8.1 Mode evaluation

Encode the oscillator \(a[r]\) as \(6r+i\) with \(i=0,1,2,3,4,5\) for \(d,Z,\eta_1,\eta_2,\eta_3,\eta_4\). Use ordered tuples in each momentum sector, with exterior signs on the last four species. In **mode**, a left tuple on \(E_q\) acts on a right tuple on \(E_h\). Here \(h\) denotes momentum only. The field is the fully normally ordered product of divided current derivatives with the exponential. This follows by adjoining one creation oscillator at a time using the negative-mode product formula. The following steps extract the coefficient of \(u^{-1-m}\).

* For each left \(a[r]\), the creation terms are
  \(\sum_{j\ge0}\binom{r+j-1}{r-1}a[r+j]u^j\).
  A zero-mode contribution for \(d,Z\) is \((-1)^{r-1}h u^{-r}\). A contraction with \(b[n]\) on the right contributes
  \[
       (-1)^{r-1}\binom{n+r-1}{r-1}n\,G_{ab} u^{-n-r},
  \]
  removing \(b[n]\), where \(G\) is the double-pole matrix of §2. Apply annihilators starting on the right of the left tuple. Each crossing of two odd factors gives a minus sign, including when moving a retained creator past earlier annihilators. These rules follow by differentiating the mode expansion \(r-1\) times and dividing by \((r-1)!\).
* The exponential shifts each remaining right \(d[n],Z[n]\) by \(-q u^{-n}\), adds momenta, and multiplies by
  \[
   \exp\left(\frac q2\sum_{n\ge1}(d[n]-Z[n])u^n/n\right).
  \]
  The coefficient of degree \(k>0\) is computed by differentiating this series and dividing the resulting convolution by \(k\). The right shifts and creation series are the usual split into positive and negative modes of an isotropic exponential, with no scalar momentum power. There is no contraction inside the normally ordered left tuple.
* Combine remaining creators with the shifted target using the exterior rule. All expansions stop at the required coefficient. More globally if the left and right weights sum to \(n\) and total charge is \(q'\), the output has oscillator degree \(n-1-m-q'\). Thus the complete singular range is \(0\le m<n-q'\). This includes possible negative conformal weights of the ambient space.

**closure** tests every such coefficient for every ordered pair against sorted strong words of the required grade, 1,292 coefficient tests. Maximum required nonnegative weight is five. A nonzero negative-weight answer would fail. This test establishes strong spanning by §4 without assuming it in advance. **singular_table** also compares the individual formulas in (3), using skew symmetry for the opposite ordering. **nulls** tests (4) directly. The symbol and Poisson calculations of §6 are checked separately in **chart_checks**, including all 289 ordered brackets.

### 8.2 Linear algebra in the quotient

The auxiliary Cartan degrees are the differences in numbers of oscillators \((\#1-\#3,\#2-\#4)\) of the four fermion species. They are additive, since contracted species have opposite degrees. All generators are homogeneous. A sorted strong word \(((g_1,k_1),\ldots,(g_r,k_r))\) means
\[
 (g_1)_{(-1-k_1)}\cdots(g_r)_{(-1-k_r)}\mathbf1,\qquad k_i\ge0 .
\]
It has weight \(\sum(\mathrm{wt}(g_i)+k_i)\). **words** recursively enumerates precisely these strings for the stated generator order, then increasing \(k\) within each generator, forbidding repeats of the same odd pair. **vector** evaluates them from the right.

For each polynomial difference in (7), **lift** evaluates its sorted representatives with \(k_i=0\). **derivs** spans the vectors of the same four degrees having some \(k_i>0\). Such a word lies in \(C_2\), since all modes of index at most \(-2\) give elements of \(C_2\) and this space is stable under \((-1)\)-products. These elementary properties follow from translation and the mode commutator. Only sufficiency of the span is used in this step. Reduction of the difference to zero is therefore a certificate of the relation.

For the two nonvanishing tests, **direct_c2** instead uses all sorted words of weights \(k,n-1-k\) for \(1\le k\le n-1\) and forms their \((-2)\)-products, retaining total charge and both Cartan degrees zero. The second word may be empty, and a vacuum first factor would give zero. By §4 these columns exhaust that entire component of \(C_2\). Thus a rank increase proves nonvanishing. Both procedures use **Rows**, a sparse rational elimination with maximum dictionary key as pivot. After clearing denominators, to eliminate a coefficient \(a\) against pivot \(b\), replace the working column \(v\) by \((b v-a u)/\gcd(a,b)\) with pivot column \(u\), dividing out common content when convenient. The leading key strictly decreases. No floating-point ranks or probabilistic tests are used.

**powers_of_relations** additionally multiplies the equations by all free supermonomials through weight eight and checks the Hilbert coefficients, \(D\)-action and fourth power. This finite cross-check is separate from the proof of completeness in §§5–6. **lowest_weights** checks the elimination identities by exact interpolation on nine integers per variable, exceeding each degree after clearing the denominator. **quiver** checks the determinant on three integers per variable, sufficient by degree two in each. **negative_controls** requires eight specified false alternatives to fail. These checks neither use external files nor estimate an infinite series from a truncation.

### 8.3 Independent zero-mode check in the explicit algebra

**top_in_fock_space** tests both polynomials directly in a sum of Fock spaces through weight five. For integral weight \(r=\mathrm{wt}(a)\) write
\[
 F_k(a,b)=\sum_{i=0}^r\binom ri a_{(i-k-1)}b .
\]
On the bottom space the sum of the zero modes of these terms is zero for \(k\ge1\), and is \(o(a)o(b)\) for \(k=0\). To check this, apply the mode iterate formula to \((a_{(m)}b)_{(r+\mathrm{wt}(b)-m-2)}\) with \(m=i-k-1\). In the terms with a mode of \(b\) acting first, the bottom condition leaves only \(i=r,k=0\) and summation index zero. In the reverse terms the index \(j\) of the mode of \(a\) is between zero and \(r-1\). The alternating sum over \(i\) kills the polynomial \(\binom{i-k-1}{j}\) of degree less than \(r\).

Use \(F_0\) repeatedly with \(Z,T\) to represent powers of \(\ell,h\) acting on the chosen eigenvector. In the neutral sector both polynomial representatives reduce to zero against a rank-37 space of \(F_k\)'s with \(k\ge1\) or with \(k=0\) and \(b\) of positive charge. The vacuum does not reduce to zero. This gives a second check of §3 in (2), without using the two null formulas in that calculation.

## 9. Boundary of the result

The proof handles the singular point and the all-weight generation issue of this higher-genus model. For a derivation from the gauge complex alone, the outstanding input is a verification in that complex of the specified finite physical identities and assignments. The positive-bottom obstruction depends on the two particular polynomials of §3. There is no assertion that every Schur algebra admits a comparable system or that all Higgs rings are reduced. No proof or disproof for arbitrary four-dimensional \(\mathcal N=2\) SCFTs follows.

