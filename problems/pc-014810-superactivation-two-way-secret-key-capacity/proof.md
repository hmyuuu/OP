# PC-14810 • A finite witness for positive key and a tensor obstruction before filtering

**Partial Result.** The existence question for two zero-capacity factors remains open here. The proposed pair in [1] has a certified positive joint rate. Only one of its individual two-way key capacities is proved zero below.

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Results and scope

1. For a channel to have positive two-way key capacity it is necessary and sufficient that **one product filter on a finite Choi power violate a quadratic inequality**. The test can use quantum Fisher information, or a stronger square-root test derived below. This gives an exact reformulation of superactivation in terms of a single strictly negative polynomial witness for a product and universal polynomial inequalities for the factors. Even rational, full-rank Choi states with arbitrarily high prescribed finite symmetric extendibility suffice for this reformulation.
2. For a family invariant under independent bilateral unitary rotations, an exact one-copy criterion determines whether adjoining the state preserves the unfiltered square-root inequality for **every** passing partner. It applies to the PPT activators of [1], including arbitrary heterogeneous products and arbitrary observables acting jointly within each laboratory. It also applies with any independently filtered zero-key resource in the other register.
3. These results bound the probability of obtaining a nearly perfect secret bit by one local test per side, conditioned on both succeeding. The general ceiling is **1/5**, sharp even under stability of the inequality on every power. For arbitrary products of the two Choi states in the example of [1] the asymptotic ceiling is **strictly below 49/250**. This restriction concerns a single jointly accepted rectangle of local outcomes. It does not bound the success of a general public discussion protocol.
4. For the same example a different, adaptive protocol yields **more than \(16/10^{12}\) secret bits per parallel use**. We certify a Fisher violation after 13 successful recurrence levels and the rate by 16 levels and hashing. This strengthens the explicit rate in [1, (S39)]. The activator's two-way key capacity remains unknown. In particular, the obstruction in item 2 cannot simply be applied after an arbitrary joint filter.

The Choi reduction and the original example are prior work [1]. The key step in item 1 is the converse from a strict infinitesimal advantage to a positive key rate. The separate questions of positive key and metrological sensitivity are related in [5–7]. We give the arguments here, including the coding steps. All logarithms for rates are binary. Trace distance means half the trace norm.

## 1. Two tests

Write \(K(R)\) for the rate under the card's rules from iid copies of a bipartite state \(R\) with a purification at Eve. Any other extension can be obtained by a channel on a purification, by Schmidt decomposition. Use \(X,Y\) for Hermitian local operators, omitting identity factors, and \(H=X+Y\). In an eigenbasis of \(R\), with eigenvalues \(\lambda_i\), put
\[
 c_R(X,Y)=\operatorname{Tr} RXY,\quad
 D_R(H)=\sum_{ij}\frac{\lambda_i\lambda_j |H_{ij}|^2}
 {(\sqrt{\lambda_i}+\sqrt{\lambda_j})^2},\qquad
 S_R(H)=\sum_{ij}\frac{\lambda_i\lambda_j |H_{ij}|^2}{\lambda_i+\lambda_j}.
\]
Zero denominators contribute zero. Say \(R\) **passes** if
\[
                         D_R(X+Y)\ \ge\ c_R(X,Y) \qquad\text{for all } X,Y. \tag{1}
\]
The weaker test uses \(S\) in place of \(D\). To check either it suffices to use centered operators. Indeed, adding back the means \(x,y\) adds \((x-y)^2/4\) to the gap for \(D\), and \((x^2+y^2)/2\) for \(S\).

Use the symmetric logarithmic derivative convention
\[
 F_Q(R,H)=2\sum_{ij}\frac{(\lambda_i-\lambda_j)^2}{\lambda_i+\lambda_j}|H_{ij}|^2.
\]
Expansion gives \(S_R(H)=\operatorname{Tr}(RH^2)/2-F_Q(R,H)/8\). Thus a violation of the weaker test with centered observables is precisely
\[
 F_Q(R,X+Y)>4(\operatorname{Var}_R X+\operatorname{Var}_R Y). \tag{2}
\]
An equivalent existential test, allowing arbitrary means, is negativity of
\[
  \operatorname{Tr}R\,\big[X^2+Y^2+Z^2+i[H,Z]\big] \tag{3}
\]
for some Hermitian **global** \(Z\). Indeed minimizing the last two terms gives \(-F_Q/4\). In the eigenbasis the quadratic term is \(\sum_{ij}(\lambda_i+\lambda_j)|Z_{ij}|^2/2\) and the linear coefficient is \(i[R,H]\) under the trace pairing. Completing squares proves the formula, including the joint kernel. The global variable is only a witness, with no global measurement required.

**Theorem 1.** The following are equivalent.

* \(K(R)>0\).
* Some positive-probability filter \(A\otimes B\) on a finite \(R^{\otimes n}\) yields a normalized state failing (1).
* Such a filter yields a state satisfying (2), equivalently admitting (3) with negative sign.

Replacing \(R\) by the normalized Choi state \(J_{\mathcal N}\), the same conditions characterize \(P_{\leftrightarrow}(\mathcal N)>0\).

### 1.1. From a reliable secret bit to a witness

For any Hermitian \(H\) set \(L=\sqrt R H\sqrt R\), with inverses on support. The arithmetic-geometric mean and trace duality give
\[
 D_R(H)\le S_R(H)\le
 \tfrac12\operatorname{Tr}R^{-1/2}L R^{-1/2}L
 \le \tfrac12\|H\|_\infty\|L\|_1. \tag{4}
\]
For \(D\) alone the coefficient \(1/2\) can be replaced by \(1/4\). In a canonical purification, Eve's subnormalized conditional state for an effect \(E\) on the honest systems is \((\sqrt R E\sqrt R)^T\).

Consider a private bit with joint error at most \(\epsilon\) after local binary measurements. Take \(X,Y\) to be the differences of the two local effects in the same sign convention. Then \(c_R\ge1-2\epsilon\) and \(\|L\|_1\le4\epsilon\). For the latter bound weight the ccq blocks by the sum of the signs, whose ideal weighted sum vanishes. Since \(\|H\|_\infty\le2\), sufficiently small error gives a strict violation even for \(S\).

An LOCC protocol giving many good bits gives one by discarding all but the first. Fixing all public messages leaves a product of local trace-nonincreasing maps, with the final local readouts kept separate. Each map can have a single rectangular Kraus operator if local environments are retained, by stacking its Kraus operators with orthogonal local labels. This includes hidden local outcomes and coherent storage of local randomness. The final bit readouts can be deferred on these enlarged spaces. Before readout, conditional on that transcript, Eve purifies the retained systems. Because the transcript is classical at Eve, the error to the ideal bit times the actual Eve marginal is an average of conditional errors. Using the actual marginal costs at most a factor two by contractivity if the definition allowed an optimized ideal marginal. Hence one positive-probability branch has sufficiently small error. Product filters may always be rescaled locally to contractions without affecting their normalized outputs.

For channels, prepare \(J_{\mathcal N}\) by sending half of the normalized maximally entangled vector. In reverse, projecting the channel input and the reference half of \(J_{\mathcal N}\) onto this same vector implements the Stinespring isometry divided by the input dimension, by expanding the two maximally entangled vectors. Success probability is input independent, also on entangled memories. Conditioning on all successes thus simulates any fixed finite adaptive block, including Eve's systems. This proves the necessity just as for states. No asymptotic rate is inferred from exponentially rare simulation. For the usual closure of protocols the argument uses a sufficiently good finite approximation at one block size. A terminating unbounded discussion can be truncated with arbitrarily small additional failure probability. For continuous classical outcomes one can equivalently condition on the transcript density with respect to its probability measure, using finite-dimensional instrument densities (take the trace of the Choi measure as dominating measure at each step). A good conditional product map then exists almost everywhere on a set of positive measure and can be rescaled as above.

### 1.2. A strict violation of (1) supplies key

Center \(X,Y\) and put \(c=c_R(X,Y)>D_R(H)\). Measure the two binary POVMs \((I\pm tX)/2,(I\pm tY)/2\) for sufficiently small positive \(t\). The two equal-sign outcomes each have probability \((1+t^2c)/4\), the two unequal ones \((1-t^2c)/4\). Ignoring a common transpose, the equal-sign conditional Eve states are
\[
 E_\pm=\frac{\sqrt R(I\pm tX)(I\pm tY)\sqrt R}{1+t^2c}.
\]
Use their affinity \(a=\operatorname{Tr}\sqrt{E_+}\sqrt{E_-}\). On the fixed support of \(R\), the derivative \(U\) of \(\sqrt{E_+}\) solves
\(\sqrt R U+U\sqrt R=\sqrt R H\sqrt R\), so \(\operatorname{Tr}U^2=D_R(H)\). This follows by differentiating the square, whose derivative is invertible on that support. The difference of the two roots has squared Hilbert-Schmidt norm \(2-2a\). Consequently
\[
 a=1-2t^2D_R(H)+o(t^2)
     > r=\frac{1-t^2c}{1+t^2c}.
 \tag{5}
\]
Fix such a \(t\). This is the only limiting step in choosing the weak measurements.

On an even block of \(m\) iid draws, accept locally only one of the two complementary strings \(+^{m/2}-^{m/2}\) and \(-^{m/2}+^{m/2}\). Announce the two acceptance flags. On joint acceptance, use the string label as the bit. Its error is \(e=r^m/(1+r^m)\). The accepted bit is fair and, given no error, Eve has the two equiprobable product states made of \(E_+,E_-\) in opposite orders.

Here is a direct lower bound on Eve's guessing error for these products. For density matrices \(P,Q\) with eigenpairs \(p_i,u_i\) and \(q_j,v_j\), any binary decision effect \(T\) has equal-prior error at least
\[
 \tfrac14\sum_{ij}\min(p_i,q_j)|\langle u_i,v_j\rangle|^2.
\]
Indeed split the overlap using \(T+(I-T)\), use \(|s+t|^2\le2(|s|^2+|t|^2)\), sum each square against the corresponding eigenvalue and use \(T^2\le T\) and likewise for the complement. For one position put \(p_{ij}=p_i|\langle u_i,v_j\rangle|^2,\ q_{ij}=q_j|\langle u_i,v_j\rangle|^2\) for \(P=E_+,Q=E_-\). The tilted distribution \(\sqrt{p_{ij}q_{ij}}/a\) has finite log-likelihood variance on its support. On the block the log ratio of the two product laws is a sum with half the signs reversed, of mean zero and variance \(O(m)\) under the product tilt. With probability tending to one its absolute value is at most \(m^{2/3}\) by Chebyshev. The minimum of two positive weights equals their geometric mean times \(2^{-|\log_2(p/q)|/2}\). Thus even granting Eve the error flag, her error probability \(h\) on accepted bits satisfies
\[
 h\ \ge\ (1-e)(1-o(1))a^m\,2^{-m^{2/3}/2}/4 .
\]
By (5), for some fixed even \(m\), \(-\log_2(1-h)>h_2(e)\), where \(h_2\) is binary entropy. Indeed \(h_2(e)=O(mr^m)\). This is a sufficient condition, without any conjecture about necessity of a repetition protocol.

### 1.3. Coding details

For completeness let \(P_0,P_1\) be Eve's subnormalized blocks of one accepted bit, including prior probabilities. The positive matrix \(V=(P_0+P_1+|P_0-P_1|)/2\) dominates both and has trace \(1-h\) for optimal guessing, by measuring the positive part of \(P_0-P_1\). On \(N\) accepted bits every string block \(P_x\) is dominated by \(V^{\otimes N}=W\). Alice sends a bin index of \(\ell=\lceil N(h_2(e)+\delta)\rceil\) bits. Random independent binning allows Bob to recover the string with vanishing error by choosing the unique string in the bin in a Hamming ball of radius \(N(e+\delta')\) about his string. Choose \(\delta'\) so \(h_2(e+\delta')<h_2(e)+\delta\) and \(e+\delta'<1/2\). The usual binomial volume bound follows by summing Bernoulli probabilities, and the atypical distance probability tends to zero. Fix a good binning.

For a public independent random hash to \(L\) values with independent uniform labels, the expected trace distance to uniform given Eve, bin and seed is at most
\[
 \tfrac12\sqrt{L\,2^\ell\operatorname{Tr}W}.
\]
Indeed for each bin and hash value take the centered sum \(B=\sum_{x\ \mathrm{in\ bin}}(1_{f(x)=j}-1/L)P_x\). Schatten Hölder gives \(\|B\|_1\le\sqrt{\operatorname{Tr}W}\|W^{-1/4}BW^{-1/4}\|_2\). In the expected sum of the squared latter norms all cross terms vanish, and summing the label variances gives at most one per string. Each diagonal contribution is at most \(\operatorname{Tr}P_x\) since \(W^{-1/2}P_xW^{-1/2}\le I\). Cauchy-Schwarz over bins and labels proves the bound. A positive rate now follows by choosing \(\delta\) small and \(L\) a power of two growing at a sufficiently small positive exponential rate. Decoding error adds at most its probability to joint error.

Repeat any fixed filter and the fixed acceptance protocol independently. Each success probability is positive, so the law of large numbers supplies a fixed positive fraction of successes with vanishing shortage probability. Conditional on the success pattern, selected successes have product states and discarded systems provide no additional information. On shortage output dummy bits. This proves sufficiency, including against all purifying environments and public messages, and completes Theorem 1.


## 2. An algebraic version of the open question

Let \(\mathcal Z\) consist of normalized Choi matrices for which
\[
 \operatorname{Tr}\!\left[(A\otimes B)J^{\otimes n}(A\otimes B)^\dagger
       (X^2+Y^2+Z^2+i[X+Y,Z])\right]\ge0 \tag{6}
\]
for every positive integer \(n\), rectangular local matrices \(A,B\) with arbitrary finite output dimensions and Hermitian \(X,Y,Z\) as above. Complex matrices are represented by real and imaginary parts. For fixed dimensions these are real polynomial inequalities. It is equivalent to test only Gaussian rational entries by continuity. Theorem 1 gives the equivalence
\[
 \text{PC-14810 is affirmative}
 \iff \exists J_1,J_2\in\mathcal Z:\ (6)\text{ is strictly negative on }
                J_1\otimes J_2\text{ at }n=1.
\]
Indeed one may group the same number of channel uses in each factor as a single channel. Tensor powers of an individual zero remain zero. Conversely a strict negative value is sufficient. The universal part of (6) is essential.

**Normal form.** For any fixed finite \(k\) and \(\delta>0\), the existential pair may additionally be required to have rational real and imaginary parts, full rank, a simultaneous permutation-symmetric extension to \(k\) copies of each local system (all cross marginals equal), and diamond distance below \(\delta\) from replacement channels. This does not give a finite upper bound on dimension.

Given a grouped Choi state \(J\) on dimensions \(d,b\), enlarge Alice to \(m d\) dimensions, the first \(d\) active, and add an orthogonal erasure symbol to Bob. Take \(m\ge\max(2,k)\). In an extension choose independently one uniform slot on each side among \(m\) slots, and put \(J\) in the two selected slots. Fill the other Alice slots with the maximally mixed state on the inactive subspace and the other Bob slots with erasures. Discard all but \(k\) slots per side. Each cross marginal has Alice marginal \(I/(md)\) and active-surviving block \(J/m^2\). Every other block is product. This marginal can be prepared by LOCC from one old copy, including blocks with only one selected slot. Security against purification of the prepared state implies security for the actual extension. Thus it remains zero-key. Bob can further independently erase with survival probability \(0<q<\min(1,\delta/2)\), retaining the extension and the active-surviving witness. The new channel is a mixture with weight \(1-q\) on erasure replacement, hence within \(2q\) in diamond norm by trace-norm contractivity on states with reference.

The active-surviving projections can be included in the product witness. Mix each marginal with a sufficiently small positive fraction of completely mixed noise. Strict negativity survives by continuity. Moreover a whole relative neighborhood in the Choi affine space remains zero-key and extendible. Indeed the completely mixed state is interior to the separable states. Taking on each side the maximally mixed state plus or minus small multiples of a basis of traceless Hermitians gives local states whose products affinely span and average to completely mixed with strictly positive weights. Any small perturbation can thus be absorbed in the separable component. Separable mixtures have extensions by taking local tensor powers term by term. A mixture of one zero-key state with separable noise can be prepared by public selection from that one state. Finally approximate within this neighborhood by rational points, dense by rational linear elimination on the marginal constraint. This proves the normal form.

## 3. When a whole tensor factor can be removed from the test

For dimensions \(d_j\ge2\) let \(F_j\) be swap on the \(j\)-th pair and \(P_{\pm}^{(j)}=(I\pm F_j)/2\). Consider
\[
 T=\sum_{\alpha}\lambda_\alpha P_\alpha,\quad
 P_\alpha=\bigotimes_j P_{\alpha_j}^{(j)},\qquad
 \lambda_\alpha\ge0,\quad \operatorname{Tr}T=1 .
\]
Here \(\alpha_j\) is a sign. In the following sums the sector ranks are included in the weights. On each single laboratory factor use a Hermitian orthonormal basis for the normalized trace, starting with \(I\). A tensor basis element \(U\) has a mode \(l\) indicating which factors are traceless. Write \(U_A=U\otimes I\), \(U_B=I\otimes U\). Define
\[
\begin{split}
 w_{\alpha\beta}(l)&=\operatorname{Tr}P_\alpha U_A P_\beta U_A
 =\prod_j\frac{d_j^2+d_j(\alpha_j+\beta_j)
                  +1_{l_j=0}\alpha_j\beta_j d_j^2}{4},\\
 s_{\alpha\beta}&=\prod_j\alpha_j\beta_j,\qquad
 g(x,y)=\frac{4xy}{(\sqrt x+\sqrt y)^2},\quad g(0,0)=0,\\
 c_l&=\sum_{\alpha,\beta}s_{\alpha\beta}\lambda_\alpha w_{\alpha\beta}(l),\\
 u_l&=\sum_{s_{\alpha\beta}=1}g(\lambda_\alpha,\lambda_\beta)w_{\alpha\beta}(l),\qquad
 v_l=\sum_{s_{\alpha\beta}=-1}g(\lambda_\alpha,\lambda_\beta)w_{\alpha\beta}(l).
\end{split}
\]
Expanding each pair of projectors uses \(\operatorname{Tr}F(A\otimes B)=\operatorname{Tr}AB\). This gives the weights and gives zero between different basis elements. They are nonnegative squared Hilbert-Schmidt norms. The full swap conjugates \(U_A\) to \(U_B\), so in the \(\alpha,\beta\) block these differ by \(s_{\alpha\beta}\). In particular \(c_l=\operatorname{Tr}T U_AU_B\).

**Theorem 2.** The following are equivalent for this family.

* \(T\) passes (1).
* Every mode satisfies \(u_l\ge c_l,\ v_l\ge-c_l\).
* For every state \(R\) passing (1), \(R\otimes T\) passes (1) for all joint local observables.

The first two conditions agree because the form for \((xU_A,yU_B)\) is
\([u_l(x+y)^2+v_l(x-y)^2]/4-c_lxy\), and distinct basis elements are orthogonal for the form. The third implies the first by a trivial partner.

For the main implication use
\[
 \frac{g(ax,by)+g(ay,bx)}2\ \ge\ g(a,b)g(x,y) . \tag{7}
\]
For positive arguments write \(g(x,y)=\sqrt{xy}\operatorname{sech}^2(\ln(x/y)/4)\). By the addition formula the ratio of the two sides is \((1+t^2)/(1-t^2)^2\), where \(t\) is the product of the two hyperbolic tangents. This is at least one. Boundary cases follow by continuity.

Expand joint local observables as \(\sum_U X_U\otimes U_A,\sum_U Y_U\otimes U_B\), with \(X_U,Y_U\) on the corresponding sides of \(R\). The contribution to the right of (1) is \(c_l c_R(X_U,Y_U)\) for each \(U\). The contribution on the left is
\[
 \frac14\sum_{ij,\alpha,\beta}
 w_{\alpha\beta}(l)g(r_i\lambda_\alpha,r_j\lambda_\beta)
 |(X_U+s_{\alpha\beta}Y_U)_{ij}|^2
\]
in an eigenbasis of \(R\) with eigenvalues \(r_i\). Weights and signs are symmetric under exchanging the two sectors. Pair them in (7) to lower bound this by
\[
 u_l D_R(X_U+Y_U)+v_l D_R(X_U-Y_U).
\]
By applying (1) to \(Y_U\) and \(-Y_U\), and using nonnegativity, this dominates \(c_l c_R(X_U,Y_U)\) for either sign of the correlation. Summation proves the result.

In particular an invariant resource may be discarded from any **unfiltered** search for a violation, provided it passes the one-copy test. This conclusion holds after arbitrary independent filtering of a zero-key partner by Theorem 1. It does not apply to a modified invariant resource that loses the hypotheses. For example, in a minimal-copy filtered witness, leaving even one such copy untouched by the filter, up to local isometries, is impossible. Otherwise Theorem 2 gives a smaller witness. Compression of observables back through local isometries suffices because zero eigenspaces have zero weight in \(D\).

For later use suppose \(u_l\ge\kappa c_l,\ v_l\ge-\kappa c_l\) for every **nonidentity** mode, with \(\kappa\ge1\). For any product of such states the same bounds hold with the smallest \(\kappa\). Indeed \(c_l\) multiplies, and (7) gives lower bounds \(uu'+vv'\) and \(uv'+vu'\) on the new \(u,v\), respectively. Select the signs of the correlations. The identity mode has \((c,u,v)=(1,1,0)\). Consequently
\[
 D_R(X+Y)\ \ge\ \kappa c_R(X,Y)-(\kappa-1)(x+y)^2/4, \tag{8}
\]
where \(x,y\) are the means in the product \(R\). This follows by centering, adding the identity mode back and using \(xy\le(x+y)^2/4\).

## 4. Quantitative application to the activator

Use the original state of [1, (S32)] with shield dimension \(d\ge3\), qubit key and normalized Bell projector \(\Phi_2\),
\[
 \eta_d=\frac{(I+F_d)\otimes I_4+
 [2I-(2+4/d)F_d]\otimes\Phi_2}{Z_d},\quad
 Z_d=2(d+1)(3d-2).
\]
A local unitary on Bob's qubit changes \(\Phi_2\) into \(P_-^{(2)}\). In order \(++,+-,-+,--\) the rotated sector eigenvalues times \(Z_d\) are \(2,2-4/d,0,4+4/d\). Summing with ranks \(d(d\pm1)/2\) and \(3,1\) gives trace one. The local marginals are maximally mixed. Partial transpose before rotation gives
\[
 Z_d\eta_d^\Gamma=(I-\Phi_d)\otimes(I+F_2)+(d+1)\Phi_d\otimes(I-F_2)\ge0
\]
by \(F_d^\Gamma=d\Phi_d\). Here and throughout, sides are grouped by laboratory.

Set \(r_d=3d-2\). Substitution in Theorem 2 gives the table. The last column uses the sign of the correlation.

| traceless factors | \(c_l\) | active coefficient or lower bound |
|---|---|---|
| qubit | \(-(d-2)/r_d\) | \(v_l=4(d-2)/[r_d(1+\sqrt{1-2/d})^2]\) |
| shield | \((d-2)/[(d+1)r_d]\) | \(u_l\ge 3d(d+2)/(2Z_d)\) |
| both | \((d+2)/[(d+1)r_d]\) | \(u_l\ge [d(d+2)+d^2]/Z_d\) |

For the correlations one can sum over \(\beta\) first. On a traceless factor \(\sum_b ab\,w_{ab}=a d_j/2\), and on the identity factor the sum is the rank of \(P_a\). The qubit coefficient uses just \(++\leftrightarrow+-\), with weight \(d(d+1)/2\) per orientation. The shield bound retains \(++\to++\). The last bound also keeps both \(++\leftrightarrow--\) terms and uses \(g\ge\min\). Both positive-sign bounds are at least \(2c_l\), by \(3d(d+2)\ge 8(d-2)\) and \(2d^2+2d\ge4(d+2)\). Thus the best centered multiplier in (8) is
\[
                 \kappa_d=\frac{4}{(1+\sqrt{1-2/d})^2}>1 .
\]
It is below two for \(d\ge3\), and opposite qubit observables attain it. It remains optimal on every positive power by using one copy only.

The same argument works alongside \(W_d(t)=(I-tF_d)/[d(d-t)]\) for \(0\le t\le1/2,\ d\ge3\). The nonidentity mode has \(c=-t/(d-t)\) and \(v=d(1-t^2)/[(d-t)(1+\sqrt{1-t^2})]\). Hence \(v\ge2|c|\). For \(t>0\) the ratio is at least \(3d/4\). This covers
\[
             \rho_*=(23I-3F_8)/1448=W_8(3/23).
\]
No zero-key claim for the whole Werner interval is used.

## 5. A sharp restriction on local heralding

Suppose each side has a single local measurement with outcomes \(+,-,\perp\), and only the two success flags are compared publicly. Any local processing before these outputs is absorbed into the effects. Let \(p\) be joint success, \(s\le1-p\) the probability of exactly one success and \(\epsilon\) the joint bit error in trace distance on joint success, measured against an ideal bit times Eve's conditional marginal. Take \(X,Y\) to be the differences of the signed effects, with abort assigned zero. Then \(c_R\ge p(1-2\epsilon)\). Decompose \(L=\sqrt R H\sqrt R=L_f+L_g\) by the single-success and joint-success blocks. Eve's transpose convention gives
\[
 \|L_f\|_1\le s,\qquad \|L_g\|_1\le4p\epsilon,\qquad
 -R\le L_f\le R,\quad -2R\le L_g\le2R .
\]
Thus \(|x+y|\le s+4p\epsilon\). The square root of the quadratic form in \(L\) defining \(D\) satisfies the triangle inequality. As in (4), its square on \(L_i\) is at most \(\|R^{-1/2}L_iR^{-1/2}\|_\infty\|L_i\|_1/4\). From (8),
\[
 4\kappa p(1-2\epsilon)
 \le (\sqrt{s}+\sqrt{8p\epsilon})^2+(\kappa-1)(s+4p\epsilon)^2. \tag{9}
\]
For any sequence passing (1) use \(\kappa=1\) to obtain \(\limsup p\le1/5\) as \(\epsilon\to0\). For any products of \(\eta_8,\rho_*\), take \(\kappa=16/(7+4\sqrt3)\). Every limit point satisfies
\(4\kappa p\le1-p+(\kappa-1)(1-p)^2\).
The left side increases and the right decreases in \(p\). At \(49/250\) the inequality fails even for the smaller \(\kappa=1607/1400\), and the gap increases with \(\kappa\) there. This proves the stated strict bound.

**Sharpness for (1).** Use a local qubit and an orthogonal erasure flag on each side. Take the orthogonal mixture
\[
 T_p=p\Phi_2+\tfrac{1-p}{2}(\pi_2\otimes|\perp\rangle\langle\perp|
             +|\perp\rangle\langle\perp|\otimes\pi_2),\qquad \pi_2=I_2/2 .
\]
It gives an exact secret bit with probability \(p\). Moreover adjoining \(T_p\) to **any** passing \(R\) preserves (1) if \(p\le1/5\). To see this, discard flag-off-diagonal terms of the observables. They contribute nothing to \(c\) and only nonnegative additional squares to \(D\), by block diagonality. Expand the active blocks in the identity and the three Pauli matrices, using transposed Paulis on Bob. The scalar modes (operators on the partner) satisfy (1) separately on each flag pair by hypothesis on \(R\). For any traceless mode with partner coefficients \(X,Y\), the Bell sector contributes \(p c_R(X,Y)\) to the correlation and zero to \(D\), since the local traceless matrices compress to zero on the Bell line. The two single-active sectors contribute \((1-p)(D_R(X)+D_R(Y))/2\) to \(D\) and zero to the correlation. There are no cross terms by trace orthogonality. Now
\(c_R(X,Y)\le D_R(X+Y)\le 2(D_R(X)+D_R(Y))\).
This proves sufficiency and therefore all-power stability. With a trivial partner and matching traceless Pauli observables the required inequality is \(p\le(1-p)/4\), proving necessity. This example has positive key for \(p>0\), showing exactly why unfiltered power tests alone cannot settle the card.


## 6. The individual zero and the joint rate

Let \(\mathcal W,\mathcal A\) have Choi states \(\rho_*,\eta_8\), respectively. We include the zero proof for \(\mathcal W\) to separate the certified part of the pair from the unresolved part. This section uses the certificate of Faisal [3] in the conventions of [1, S12] and the key obstruction of [4]. The proof below allows a constant loss that suffices for zero key.

### 6.1. A certificate implies zero key

Suppose \(C=L\otimes M\) with \(L,M\) completely positive, \(C\pm S\) and \(S\circ T\) completely positive, where \(T\) transposes the entire input, and \(R=C(P)=S(P)\) with \(P\ge0\). Scaling to trace one is harmless. These conditions hold on every power with the tensor powers of the maps. Indeed expand \(C^{\otimes n}\pm S^{\otimes n}\) as positive sums of tensor products of \(C+S,C-S\) by parity. The conditions also survive postcomposition with product filters.

For any such normalized output and binary local effects let \(D_{ij}=X_i\otimes Y_j,\ p_{ij}=\operatorname{Tr}RD_{ij}\). We prove
\[
 \|\sqrt{D_{00}}R\sqrt{D_{11}}\|_1\le\sqrt{2p_{01}p_{10}} . \tag{10}
\]
For an arbitrary contraction \(U\) set \(B=\sqrt{D_{00}}U\sqrt{D_{11}}\), \(W=S^\dagger(B)\), \(G_{ij}=C^\dagger(D_{ij})\). The block matrix with diagonal \(D_{00},D_{11}\) and upper right \(\pm B\) is positive by factoring out the diagonal roots. Apply \((C+S)^\dagger/2\) to the plus version and \((C-S)^\dagger/2\) to the minus version and add. This proves positivity with diagonal \(G_{00},G_{11}\) and upper right \(W\). Also apply \(T\circ S^\dagger\) to the plus version, transpose the whole matrix and exchange the two block indices. The diagonal becomes \(S^\dagger(D_{11}),S^\dagger(D_{00})\) with upper right \(W\). Thus the reversed diagonal \(2G_{11},2G_{00}\) also works by positivity of \(2C-S\).

Regularize the factors of \(G_{ij}=L^\dagger(X_i)\otimes M^\dagger(Y_j)\) by adding \(\epsilon I\) to each, increasing the diagonals. By a product congruence \(V^\dagger G_{ij}V\), whiten both 0 factors and diagonalize the 1 factors, so \(G'_{00}=I,\ G'_{11}=D\) is positive diagonal and \(G'_{01}G'_{10}=D\). Write \(W'=V^\dagger W V\). Block positivity gives
\(\|W'D^{-1/2}\|_\infty\le1,\ \|D^{-1/2}W'\|_\infty\le2\).
For completeness the interpolant \(2^{-z}D^{-z/2} W' D^{-(1-z)/2}\) has norm at most one on both vertical boundaries of the strip \(0\le\Re z\le1\) since imaginary powers are unitary. The interior bound follows from the maximum principle on scalar matrix elements, multiplying by \(e^{\delta(z^2-1)}\) to damp the horizontal edges of growing rectangles and then letting \(\delta\downarrow0\). Thus \(\|D^{-1/4}W'D^{-1/4}\|_\infty\le\sqrt2\). Pair with \(P'=V^{-1}P V^{-\dagger}\) to get
\[
 |\operatorname{Tr}RB|=|\operatorname{Tr}P'W'|
 \le\sqrt2\operatorname{Tr}P'\sqrt D
 \le\sqrt{2\operatorname{Tr}(P'G'_{01})\operatorname{Tr}(P'G'_{10})}.
\]
The last step is scalar Cauchy-Schwarz on the diagonal. Undo congruence, let the regularization vanish and optimize \(U\). This proves (10).

The left side equals the root fidelity of Eve's two unnormalized equal-outcome blocks. Indeed polar decomposition of \(\sqrt{D_{ii}}\sqrt R\) gives the trace norm of the product of the two Eve roots, up to transpose. If the error of a bit tends to zero these blocks tend in trace norm to the same operator of trace \(1/2\), so their root fidelity tends to \(1/2\). One elementary justification is that for positive \(A,B\), measurement in an eigenbasis of \(A^{-1/2}(A^{1/2}BA^{1/2})^{1/2}A^{-1/2}\) gives classical overlap \(\sum_i\sqrt{a_i b_i}=\|\sqrt A\sqrt B\|_1\), since this operator sandwiches \(A\) to \(B\). Use a limit for singular \(A\). The overlap is at least \(\sum_i\min(a_i,b_i)\ge(\operatorname{Tr}(A+B)-\|A-B\|_1)/2\). But \(p_{01}+p_{10}\to0\), contradicting (10) on the branch of Section 1.1. Thus \(K(R)=0\).

### 6.2. Exact data

Let \(u=\sum_{i=0}^7|ii\rangle\), \(P=|u\rangle\langle u|\),
\(L(X)=5\operatorname{Tr}(X)I-3X^T\),
\(M(X)=18\operatorname{Tr}(X)I+37X\).
Their unnormalized Choi matrices are \(5I-3F\) and \(18I+37P\), both positive. One has \(C(P)=37(23I-3F)\). Order the two input indices first and then the two output indices. Denote by \(J,Q\) the **unnormalized** Choi matrices of \(C,S\). With row \((i,j,k,l)\), column \((a,b,e,f)\), set
\[
 J_{rc}=(5\delta_{ia}\delta_{ke}-3\delta_{ie}\delta_{ka})
         (18\delta_{jb}\delta_{lf}+37\delta_{jl}\delta_{bf}),
 \quad 40Q_{rc}=\sum_{\pi\in S_4}m_\pi
 \prod_{h=1}^4\delta_{(i,b,k,l)_h,(a,j,e,f)_{\pi(h)}} .
\]
In lexicographic order the coefficients [1, (S76)] are
\[
\begin{split}
 &(88,77,16,24,24,16,380,40,-288,128,-525,760,\\
 &\quad-288,-525,884,-876,612,-756,128,760,-876,2060,-756,-172).
\end{split}
\]
The exact certificate checks are
\[
 40(J+Q),\ 40(J-Q),\ 40Q^{\Gamma_{\rm in}}\succeq0,\quad
 \text{ranks }4096,4032,4096,\qquad (J-Q)(u\otimes I)=0 .
\]
Here \(\Gamma_{\rm in}\) transposes both input registers. Positivity of a Choi matrix is equivalent to complete positivity by decomposing it into vector outer products and reshaping the vectors into Kraus matrices. The kernel condition gives matching on \(P\) by contraction. The verifier generates all nonzero deltas by assigning the four free indices, and checks the kernel and the output identity. It checks every entry across unequal weights vanishes, using weight \(e_j-e_i-e_k-e_l\) for \(J\pm Q\) and \(e_i-e_j-e_k-e_l\) for the input transpose. On each block a positive pivot is eliminated by its Schur complement scaled by a positive integer. A zero pivot requires a zero residual row and a negative pivot fails. This proves the displayed inequalities by exact arithmetic. Hence \(P_{\leftrightarrow}(\mathcal W)=0\).

### 6.3. A higher joint rate

Use each channel once to obtain the two Choi states and apply the two local Bell measurements between Werner system and activator shield. The normalized identity Bell bras give the unnormalized two-qubit state
\[
 \frac{1}{64}\operatorname{Tr}_{\rm shields}[(\rho_*^T\otimes I)\eta_8]
 =\frac{40I_4+81\Phi_2}{1019392}.
\]
The first expression follows by expanding the bras and the second by the two swap terms in \(\eta_8\). The full Bell basis can be made with the 64 real signed permutations \(U_{xz}|k\rangle=(-1)^{z\cdot k}|k\oplus x\rangle\) on three-bit strings, acting on the Werner halves of the bras. Their trace orthogonality follows from the binary character sum. For equal labels the simultaneous action on \(\rho_*\) leaves it invariant. Keep **all equal labels**. This has probability \(241/15928\) and Bell weights \((121,40,40,40)/241\). The labels are public.

Use Bell labels \((x,z)\) for bit and phase flip errors from \(\Phi_2\). Permute the three nonidentity labels so that their weights satisfy \(b\le c\le d\) on \(01,10,11\), writing \(a\) for the weight on \(00\). These permutations are local. Bilateral conjugate gates \(U\otimes\bar U\) preserve \(\Phi_2\), and Hadamard and the phase gate permute the three Pauli axes by two generating transpositions.

Pair survivors, apply local CNOTs from first to second, measure the target in the computational basis and retain the first if the targets agree. In Bell labels
\((x,z),(u,v)\mapsto (x,z\oplus v),(x\oplus u,v)\),
as follows by expanding \(\sum_j(-1)^{zj}|j,j\oplus x\rangle/\sqrt2\).
The unnormalized new weights and success probability are
\[
       (a^2+b^2,2ab,c^2+d^2,2cd),\qquad
       t=(a+b)^2+(c+d)^2
\]
for normalized input weights. Divide by \(t\), sort the last three again and repeat. For \(Z_A+Z_B\) with the two Pauli \(Z\)'s, only \(00,01\) couple, with matrix element 2. Thus (2) holds exactly when \(2(a-b)^2>a+b\). This fails at level 12 and holds at level 13. Each success pattern can be refined to local readouts. Alternatively the conditional marginals are identical for the two agreeing readouts by the Bell-label calculation.

For the rate, regroup survivors at each level in a large batch. For a fixed 16 levels the asymptotic retained fraction, per parallel use, is
\[
       y=\frac{241}{15928}\prod_{j=1}^{16}\frac{t_j}{2}
          >\frac{29}{10^{12}},\qquad
       H(a_{16},b_{16},c_{16},d_{16})<\frac{443}{1000}. \tag{11}
\]
One may take any slightly smaller fixed yield, with vanishing probability of shortage by the law of large numbers at each level. Regrouping depends only on public successes. Conditional on the pattern the retained honest marginal is a product and Eve can be granted its purification. The verifier works with four integer weights, updates their total exactly, and rounds the accumulated yield downward at grid \(10^{-28}\). For each final weight fraction \(f\) take \(l=\lfloor10^{10}f\rfloor\). In order, \(k=27,1803,1611,1123\) satisfy \(l^{256}2^k>(10^{10})^{256}\), proving \(-\log_2 f<k/256\). Sum against \((l+1)/10^{10}\) for the entropy bound.

Here are details of the hashing argument [8]. On \(N\) Bell pairs Pauli errors modulo phase are binary vectors of length \(2N\), with commutation form \([ (x,z),(u,v) ]=x\cdot v+z\cdot u\) modulo two. For the iid Bell weights of entropy \(H\), the law of large numbers for the negative log probability gives a set of at most \(2^{N(H+\delta)}\) error strings carrying probability tending to one. Choose uniformly a totally isotropic subspace of dimension \(h=\lceil N(H+2\delta)\rceil<N\). Its commuting Hermitian Pauli generators on Bob and their transposes on Alice are measured locally. The product of corresponding signs gives the commutation syndrome, since the matched operators stabilize the ideal maximally entangled vector. Each joint eigenspace has dimension \(2^{N-h}\) by expanding its projection and using trace zero of all nonidentity products. Distinct strings collide if their nonzero difference is in the symplectic orthogonal complement. The collision probability is \((2^{2N-h}-1)/(2^{2N}-1)\le2^{-h}\), by symmetry. Indeed any nonzero vector extends to a symplectic basis by pairing with a vector of form value one and recursing in the orthogonal complement. A union bound against the typical set gives vanishing average decoding error and hence a good fixed code.

Bob corrects the estimated Pauli. With correct decoding the projected ideal state is maximally entangled between conjugate eigenspaces, so public outcomes specify local basis changes yielding \(N-h\) Bell pairs. On the Bell-diagonal marginal the overlap with the target therefore tends to one. This implies secrecy even with transcript and purification. Project a purification onto the target Bell vector and renormalize. The resulting product with the other systems has trace distance equal to the square root of the failure probability from the original pure state. Contractivity and the triangle inequality then give vanishing joint bit error on measurement. Letting \(\delta\) tend to zero proves the lower bound \(y(1-H)>16/10^{12}\) in (11).

This establishes a quantitative joint protocol for the published candidate without assuming the activator is keyless. Its heralding, regrouping and syndrome communication are allowed by the card. In particular the many separately announced outcomes are outside the single pair of local flags in (9).

## 7. Remaining question and sources

The missing step for this example is (6) on **all filtered** powers of \(\eta_8\), or a violating filter that would disqualify it. Neither its PPT property nor its unfiltered inequality proves (6). The published private-capacity construction [2] concerns unassisted communication. Its half-erasure factor alone can distribute perfect Bell pairs on the publicly identifiable successful transmissions. Thus it cannot give the required two individual zeros.

* [1] S. Das, S. Bäuml and K. Horodecki, [The composition of any two PPT channels is key breaking](https://arxiv.org/pdf/2612.02372), especially S6, S12 and open problem S3. The Choi sign reduction, pair, Bell projection and original activation are prior results.
* [2] C. Zhu and X. Wang, [Private communication via zero-private-capacity quantum channels](https://arxiv.org/pdf/2609.10520), Theorem 1.
* [3] I. Faisal, [Bound Entanglement with Negative Partial Transpose Exists](https://arxiv.org/abs/2611.34921v1), original Werner certificate.
* [4] V. Blakaj, K. Horodecki, S. Poszwa, T. Theurer and M. Winczewski, [NPT states with zero distillable secret key and the relative entropy of secrecy](https://arxiv.org/pdf/2611.37775), v2, Sections 4–5, including the sharper crossed bound and attribution to Gao.
* [5] M. Stasiuk, N. Lütkenhaus and E. Y.-Z. Tan, [Quantum Chernoff divergence in advantage distillation for quantum key distribution and device-independent quantum key distribution](https://arxiv.org/abs/2212.06975), prior repetition and discrimination method.
* [6] M. Gessner, L. Pezzè and A. Smerzi, [Resolution-enhanced entanglement detection](https://arxiv.org/abs/1612.06320), Fisher-information and variance witnesses.
* [7] Y. Wang, P. Wu, G. Smith and S. Zhou, [Private Correlations Certify Sensing Capability](https://arxiv.org/pdf/2608.10377), a related assisted sensing setting.
* [8] C. H. Bennett, D. P. DiVincenzo, J. A. Smolin and W. K. Wootters, [Mixed State Entanglement and Quantum Error Correction](https://arxiv.org/abs/quant-ph/9604024), and D. Deutsch et al., [Quantum privacy amplification and the security of quantum cryptography over noisy channels](https://arxiv.org/abs/quant-ph/9604039), for Bell purification and coding background.
* [9] V. Singh and M. M. Wilde, [Two-way assisted quantum and secret-key capacities from bipartite state distillation](https://arxiv.org/abs/2612.25102), for the stronger general channel-to-state rate formula. Only the elementary sign reduction is needed here.

