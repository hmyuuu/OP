# A two-way key converse for the compact activator and a limit on the certificate method

**PC-014811 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

Write $\eta=\eta_8$ for the state in [the card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14811).
All logarithms are binary. Define
\[
 u=\frac{\sqrt{137}-7}{22},\qquad
 C=\frac{3\log(1+u)+12\log(1-u)+7\log(1+3u)}{22}.
\]
The following bounds hold across the physical cut, allowing coherent processing of all registers and arbitrary two-way public communication.

* **Rate.** $0\le K_D(\eta)\le C$, where
  $0.076304522426<C<0.076304522427$ bits per copy. Above $C$ the joint trace-distance error tends to one exponentially for completed fixed-length protocols. With abort, the success probability times the squared complement of the conditional error decays exponentially.
* **First bit.** To output even one bit with joint trace-distance error at most $1/100$ without abort requires **at least 49 copies**. With perfect agreement it requires **at least 56**. These are necessary copy counts. The argument does not establish achievability at either count.
* **Sharpness of the comparison.** For the relative entropy of entanglement, $E_R(\eta)=C$ and $E_R(\eta^{\otimes 2})=2C$. There is an exact criterion at every block length. Strict improvement over $nC$ at any length would give a Schmidt-rank-at-most-two negative partial-transpose witness on at most $n$ copies of the Werner state proportional to $I-F_8/2$. The converse threshold $C$ is sharp for a test relaxation that allows comparison against mixtures of arbitrary products of one- and two-copy separable states.
* **Limit on a zero-key proof.** For every $n$ and every comparison state $\sigma_n$ in the tensor-stable certified family of [Blakaj et al.](https://arxiv.org/abs/2611.37775v2), including states correlated across copies,
  \[
  D(\eta^{\otimes n}\Vert\sigma_n)\ \ge\ nL,\qquad
  0.000023316710692<L<0.000023316710693.
  \]
  In fact their trace-norm distance tends to two exponentially, uniformly over this family. Section 7 gives the exact $L$ and a larger comparison set for which the entropy bound is attained. In particular regularizing the distance to this certified family cannot give a zero upper bound.

**The sign of $K_D(\eta)$ remains open here.** The lower bound $L$ concerns a comparison method only. No assumption that all zero-key states are compatible under tensor products is used.

## 2. The four sectors

In the order $(A_1B_1)(A_2B_2)$ put $F=F_8$, $P_\pm=(I\pm F)/2$, $\Phi=\Phi_2$, and $\bar\Phi=I-\Phi$. Use the four orthogonal projectors in the order
\[
 (E_a,E_b,E_c,E_d)=(P_+\otimes\Phi,\ P_+\otimes\bar\Phi,\
 P_-\otimes\Phi,\ P_-\otimes\bar\Phi).
\]
For a law $r$ write $\omega(r)=\sum_i r_i E_i/\operatorname{Tr} E_i$. The defining formula gives
\[
 396\eta=(I+F)\otimes I+(2I-\tfrac52 F)\otimes\Phi
 =\tfrac32 E_a+2 E_b+\tfrac92 E_c .
\]
The ranks are $(36,108,28,84)$, so $\eta=\omega(p)$ with $p=(3,12,7,0)/22$. Partial transposition on both Bob registers gives
\[
 396\eta^\Gamma=(I-\Phi_8)\otimes(I+F_2)+9\Phi_8\otimes(I-F_2)\succeq0.
\]
Here $\Phi_j$ projects onto the normalized maximally entangled vector of local dimension $j$. Partial transposition exchanges $F_j$ and $j\Phi_j$.

Two separable comparison laws will suffice.
\[
 A=(1/2,1/2,0,0),\qquad B=(0,3/4,1/4,0).
\]
To obtain $\omega(A)$ start with $|0,0\rangle$ on each side. For $\omega(B)$ start with the following local vectors, tensored across Alice and Bob,
\[
 (|0,0\rangle+|1,1\rangle)/\sqrt2,\qquad
 (|1,0\rangle-|0,1\rangle)/\sqrt2 .
\]
For the second product the key Bell projection leaves an antisymmetric shield vector of squared norm $1/4$, and the total antisymmetric probability is $1/4$ since the two shield marginals coincide with purity $1/2$. In each case average independent shared Haar rotations $U\otimes U$ on the shield pair and $V\otimes\bar V$ on the key pair. This preserves each sector probability and leaves a scalar on each sector. Indeed the commutant of all $U\otimes U$ is spanned by identity and swap. Commuting with diagonal phases and permutations restricts the action to a common scalar on equal indices and common blocks $\left(\begin{smallmatrix}a&b\\ b&a\end{smallmatrix}\right)$ on unordered unequal pairs. Rotating two basis vectors forces the scalar to be $a+b$. Partial transposition gives the corresponding commutant for $V\otimes\bar V$. The average uses only mixtures of local unitaries.

## 3. From classical key to a positive test

Here and below the trace distance is half the trace norm. On success, let $\theta$ be the normalized classical keys and Eve, with Eve including the complete transcript. Let $\delta$ be the minimum distance from $\theta$ to
$\kappa_M\otimes\tau$, where $\kappa_M$ is the perfectly matched uniform law on $M$ symbols and $\tau$ is any Eve state. A requirement using the actual Eve marginal only strengthens this guarantee. Write $s$ for success probability.

For any such protocol on an input $\rho$ there exist effects $0\le T\le H\le I$ on the input such that
\[
 \operatorname{Tr}H\rho=s,\qquad
 \operatorname{Tr}T\rho\ge s(1-\delta)^2,\qquad
 \operatorname{Tr}T\sigma\le \operatorname{Tr}H\sigma/M
 \quad(\sigma\ \text{separable}).                                      \tag{1}
\]
For a bit with conditional disagreement probability $e$, the middle bound can be replaced by
\[
 \operatorname{Tr}T\rho\ \ge\ s(1-\delta-e/2)\ \ge\ s(1-3\delta/2).        \tag{2}
\]

Here are details, including the improvement for a bit. Keep local environments of the protocol as private shields, copy public messages to Eve and retain a local copy of each message, and postpone reading the output keys. Every local instrument can be dilated this way by keeping its Kraus index coherently within each message. For fixed public messages the local linear maps compose into a product. Thus after tracing Eve the successful operation $\Lambda$ is a trace-nonincreasing sum of product Kraus maps. Copying each public history into orthogonal private registers also ensures that on reading the keys Eve has precisely her classical transcript and quantum system. Conditioned on success the global pure vector has the form $\sum_{ij}|ij\rangle|\psi_{ij}\rangle$, with the latter vectors on shield and Eve. For a normalized Eve state $\tau$ choose a purification $|v\rangle$ on the same spaces, enlarging the shield locally as needed. Write $R_i$ for the subnormalized Eve block at $ii$ and $f(X,Y)=\|\sqrt X\sqrt Y\|_1$.

Choose shield unitaries $U_i$ aligning $\psi_{ii}$ with $v$ so that $\langle v|U_i|\psi_{ii}\rangle=f(R_i,\tau)$. This follows by writing purifications as matrices and maximizing the trace pairing with a unitary by polar decomposition. The test
\[
 \Pi=\frac1M\sum_{ij}|ii\rangle\langle jj|\otimes U_i^\dagger U_j
\]
is a projector. Its conditional expectation is
$\|\sum_i U_i\psi_{ii}\|^2/M\ge f(\theta,\kappa_M\otimes\tau)^2$.
For any positive $X,Y$,
$2f(X,Y)\ge\operatorname{Tr}(X+Y)-\|X-Y\|_1$.
For instance, with $X$ invertible diagonalize the positive
$G=X^{-1/2}(\sqrt X Y\sqrt X)^{1/2}X^{-1/2}$.
Then $GXG=Y$ and in this basis $\sum_j\sqrt{X_{jj}Y_{jj}}=\operatorname{Tr}XG=f(X,Y)$.
Apply $2\sqrt{ab}\ge a+b-|a-b|$ and contract the trace norm under diagonal pinching. Continuity removes invertibility. This proves the desired lower bound for the best $\tau$.

For $M=2$ align the two correct vectors directly with each other. The expectation becomes
$(1-e)/2+f(R_0,R_1)\ge 1-e-\|R_0-R_1\|_1/2$.
By the triangle inequality $2\delta\ge e+\|R_0-R_1\|_1$ and by measuring disagreement $\delta\ge e$. This gives (2).

For a normalized product vector with local key components $x_i,y_j$, the test probability is at most $(\sum_i\|x_i\|\|y_i\|)^2/M\le 1/M$. Use convexity on separable outputs and take $T=\Lambda^\dagger(\Pi)$, $H=\Lambda^\dagger(I)$. This proves (1). If $s=0$ the unnormalized inequalities are trivial. The bounds pass to limits of finite protocols by continuity or compactness of the two input effects. A protocol terminating almost surely can also be truncated with a vanishing abort tail. This argument follows the coherent realization of the privacy test used in [Blakaj et al., Appendix B](https://arxiv.org/pdf/2611.37775v2).

## 4. A multiplicative test from a Werner state

This step controls **correlated** comparison states. For $1<k\le3$ define
\[
 R_k=P_++kP_-,\quad t=(k-1)/(k+1),\quad R_k=(I-tF)/(1-t),
 \quad W_k(z)=I+z R_k\otimes(2\Phi-I),\quad 0\le z\le 1/k .
\]
The sector values of $W_k(z)$ are $(1+z,1-z,1+kz,1-kz)$. Say that a positive operator is one-copy undistillable if its Bob transpose has nonnegative quadratic form on all vectors of Schmidt rank at most two. Normalization is immaterial. This property survives separable CP operations because in each product Kraus term the transposed test vector pulls back by local linear maps.

**Moment lemma.** Let $\sigma$ be an $n$-copy comparison state. Suppose $\sigma\otimes R_k^{\otimes m}$ is one-copy undistillable for every $1\le m\le n$. Then
\[
 \operatorname{Tr}\sigma\,\bigotimes_{i=1}^n W_k(z_i)\le1
 \qquad(0\le z_i\le1/k).                                                  \tag{3}
\]
For separable $\sigma$ it suffices to check the Werner powers alone.

To see this, expand each factor as
\[
 (I-z_i R_k)\otimes I + z_i R_k\otimes 2\Phi .
\]
The first shield operator is separable. It equals $(1-kz_i)I+(k-1)z_iP_+$, and normalized $P_+$ is the average of identical pure tensor squares. For a nonempty subset $S$ of second terms, contract the shields with $R_k$ on $S$ and $I-z_iR_k$ off $S$, tracing out keys off $S$. The positive operator $Y$ left on $S$ is one-copy undistillable. Indeed each contraction on $S$ is implemented up to scale by supplying an auxiliary $R_k^T=R_k$ and projecting each party's two local shield registers onto the local maximally entangled vector. In coordinates the two projections give $\operatorname{Tr}(R_k X)/8^2$ on a shield operator $X$, also valid with spectator systems. Off $S$ use the separable decomposition. This explains the hypothesis even for entanglement across copy indices.

For $D_0=2^{|S|}$,
$\operatorname{Tr}Y D_0\Phi_{D_0}\le\operatorname{Tr}Y$ because $(I-D_0\Phi_{D_0})^\Gamma=I-F_{D_0}$ is twice the projector spanned by the orthonormal antisymmetric pairs of Schmidt rank two. Hence replacing all $2\Phi$ in that term by identities only increases its trace against $\sigma$. The empty term is unchanged. After all replacements the expansion sums to identity. This proves (3).


## 5. Exact comparison costs and the rate bound

### 5.1 An entropy calculation

For $9/7<k\le3$ set
\[
 g_k(z)=\tfrac1{22}\big[3\log(1+z)+12\log(1-z)+7\log(1+kz)\big].
\]
At the two values used below, $k=3$ and $k_0=453/347$, the maximum on $[0,1/k]$ occurs at the unique interior root $u_k$ of
\[
 7k-9-(15+9k)z-22kz^2=0.                                                \tag{4}
\]
Indeed this polynomial has the derivative's sign and changes from positive to negative before $1/k$. Write $L_k=g_k(u_k)$, $w=(1+u_k,1-u_k,1+ku_k,1-ku_k)$ and $q_i=p_i/w_i$. The derivative equation is $\sum_i p_i(w_i-1)/w_i=0$, so $q$ is a probability law. Moreover $\sum q_i w_i=1$, or $q_a-q_b+k(q_c-q_d)=0$.

If the moment bound (3) holds just at $z_i=u_k$ then
\[
 D(\eta^{\otimes n}\Vert\sigma)\ \ge\ n L_k.                              \tag{5}
\]
Indeed measure the sector string and call the law on $\sigma$ by $r$. Quantum relative entropy $\operatorname{Tr}\rho(\log\rho-\log\sigma)$ is at least the resulting classical divergence here. To see this directly, diagonalize $\sigma$ inside the scalar Jensen bound $\langle v|\log\sigma|v\rangle\le\log\langle v|\sigma|v\rangle$ for each sector basis vector, then average within each sector where the first state is uniform. A missing support gives infinite divergence. With $w_s=\prod_i w_{s_i}$, the nonnegative vector $(r_s w_s)_s$ has sum at most one. Comparing $p^{\otimes n}$ with its normalization gives
\[
 D(p^{\otimes n}\Vert r)\ \ge\ \mathbb E_{p^{\otimes n}}\log w_s=nL_k .
\]
Conversely $\omega(q)^{\otimes n}$ achieves equality for the relaxation defined by (3) alone. Its expectation of every product in (3) is exactly one by the linear identity for $q$. Thus the entropy minimum in this relaxation is exact at **every** $n$.

### 5.2 Separable comparison, including two copies

At $k=3$ we have $u_3=u$, $L_3=C$, and the optimizer above satisfies
\[
 q=x A+(1-x)B,\qquad x=\frac{3}{11(1+u)}.
\]
Indeed $q_d=0$, $q_a=x/2$, and $q_b=q_a+3q_c$. This gives a separable state $\sigma_*=\omega(q)$. We show (3) against all separable states for $n=1,2$.

Here $R_3=2I-F$. Up to scaling its partial transpose is $I-|\Omega\rangle\langle\Omega|/2$ for $|\Omega\rangle=\sum_{j=0}^7 |jj\rangle$. Under vectorization the Schmidt rank becomes the matrix rank. The one-copy assertion follows from $|\operatorname{Tr}Z|^2\le 2\|Z\|_2^2$ at rank at most two, where $\|\cdot\|_2$ is the Hilbert–Schmidt norm. For two copies the same expansion asks for
\[
 \|\operatorname{Tr}_1 Z\|_2^2+\|\operatorname{Tr}_2 Z\|_2^2
 \ \le\ 2\|Z\|_2^2+\tfrac12|\operatorname{Tr}Z|^2                         \tag{6}
\]
at rank at most two. Each contraction with $\langle\Omega|$ traces the corresponding matrix index.

For completeness here is a rank-two proof of (6) using the balanced decomposition of [Fraser, Huber, Pozsgay and Vona, Theorem A](https://arxiv.org/pdf/2607.24309). Write $Z=XY^\dagger$ by splitting singular values equally, padding to two columns. Then $X^\dagger X=Y^\dagger Y=G$. Apply a common right unitary to make the diagonal entries of $Y^\dagger X$ both $\tau=\operatorname{Tr} Z/2$. Indeed the traceless real and imaginary Hermitian parts are two real vectors in the three-dimensional Pauli representation. An eigenbasis of the Pauli operator in a direction perpendicular to both makes both diagonals zero. Continue to denote the common Gram matrix by $G=(g_{ij})$ and write $x_i,y_i$ for columns and $d_i=g_{ii}$.

Let $\mathcal P(Z)=(\operatorname{Tr}_1 Z,\operatorname{Tr}_2 Z)$ with the direct-sum Hilbert–Schmidt inner product. For any $v,w$,
\[
 \|\mathcal P(vw^\dagger)\|^2\le\|v\|^2\|w\|^2+|\langle v,w\rangle|^2 .
\]
The difference is the expectation of $(I-F_1)(I-F_2)$ on $v\otimes w$, where $F_j$ swaps just the $j$th factor between the two vectors. Also
\[
 \langle\mathcal P(x_i y_i^\dagger),\mathcal P(x_j y_j^\dagger)\rangle
 =\langle\mathcal P(y_j y_i^\dagger),\mathcal P(x_j x_i^\dagger)\rangle .
\]
For example summing $\bar x_{i,ab}y_{i,cb} x_{j,ad}\bar y_{j,cd}$ over the four indices is the term tracing the second factor on the left and the first on the right. Exchanging factors gives the other term. Cauchy–Schwarz and the rank-one bound give cross-term modulus at most $d_1d_2+|g_{12}|^2$. Each diagonal term is at most $d_i^2+|\tau|^2$. Thus the sum is bounded by
$(d_1+d_2)^2+2|g_{12}|^2+2|\tau|^2\le2\operatorname{Tr}G^2+2|\tau|^2$.
Since $\operatorname{Tr}G^2=\|Z\|_2^2$, this proves (6).

Consequently for $n=1,2$ the infimum $E_R$ over separable $\sigma$ in (5) is $nC$ with optimizer $\sigma_*^{\otimes n}$.

### 5.3 Exact additivity criterion and implication at larger sizes

Put $W=W_3(u)$ and let $\widehat W$ agree with $W$ except that its fourth sector value is **zero**. Then for each $n$,
\[
 E_R(\eta^{\otimes n})=nC
 \quad\Longleftrightarrow\quad
 \max_{\|v\|=\|w'\|=1}
 \langle v\otimes w'|\widehat W^{\otimes n}|v\otimes w'\rangle\le1,            \tag{7}
\]
where $v,w'$ can each entangle all local copies. The reverse implication follows from the entropy argument on the occupied support. For the forward implication, twirl a violating product state independently on each copy as in Section 2. This preserves separability across the labs and gives a sector law $r$ with the same violating expectation. Mix its state into $\sigma_*^{\otimes n}$ with weight $h$. On the three-letter support all entries of the original comparison law are positive, and the right derivative of the divergence at $h=0$ is
\[
 \left(1-\sum_{s\in\{a,b,c\}^n}r_s w_s\right)/\ln 2 <0 .
\]
This contradicts optimality. Zeroing the fourth sector is essential for this derivative.

As $0\le\widehat W\le W$, any strict subadditivity gives a violation of (3) on a product state. In the expansion of Section 4 some nonempty $S$ must have $\operatorname{Tr}Y D_0\Phi_{D_0}>\operatorname{Tr}Y$. At least one antisymmetric pair has negative expectation on $Y^\Gamma$. Pulling this vector back along one product Kraus term with negative contribution, absorbing the product state into the local maps, gives the asserted rank-at-most-two witness on $(R_3^\Gamma)^{\otimes |S|}$. In particular undistillability of this Werner state at all copy numbers would imply additivity here. We make no such assumption in the key bound.

### 5.4 Completed protocols and the exponential converse

Apply (1) with $\rho=\eta^{\otimes n}$ and $\sigma=\sigma_*^{\otimes n}$. Let $t_s\in[0,1]$ be the trace of $T$ averaged over sector $s$. Then
\[
 s_{\rm pass}(1-\delta)^2 \le \mathbb E_{p^{\otimes n}}t_s,\qquad
 \mathbb E_{q^{\otimes n}}t_s \le 1/M.
\]
For any $\alpha>1$, Hölder's inequality and $0\le t_s\le1$ give
\[
 s_{\rm pass}(1-\delta)^2
 \le 2^{-\frac{\alpha-1}{\alpha}(\log M-nC_\alpha)},\quad
 C_\alpha=\frac{\log\!\left[\sum_{i=a,b,c}p_i w_i^{\alpha-1}\right]}{\alpha-1}.   \tag{8}
\]
Here the weights are for $k=3$. As $\alpha\downarrow1$ this converges in the rate parameter to $C_1=C$. Thus a fixed rate above $C$ gives an exponential bound by choosing a fixed $\alpha$ sufficiently close to one. In the ordinary distillation definition the protocol succeeds with probability tending to one, or its vanishing abort probability can be filled in by dummy outputs. Equation (8) gives the claimed unrestricted key bound.

There is a precise sense in which this threshold is sharp. Relax the protocol to **any** effect $0\le T\le I$ with $\operatorname{Tr}T\sigma\le1/M$ for all mixtures of products over arbitrary disjoint groups of size one or two, separable across the parties within each group. Above $C$, (8) still bounds the test power. Below $C$, use the spectral projector where $W^{\otimes n}\ge M I$, meaning the sum of eigenspaces with eigenvalue at least $M$. It is bounded by $W^{\otimes n}/M$ so (3) for one and two copies suffices for every allowed comparison. Its power on $\eta^{\otimes n}$ tends to one by the law of large numbers for $\log w_i$. Hence these comparison constraints alone cannot prove a smaller threshold. This test need not be an LOCC procedure.


## 6. Finite blocks, including rare successful branches

### 6.1 A single completed bit

For $M=2$, write the three occupied sector averages of the successful test as $t_a,t_b,t_c$. Each of $A,B$ has test expectation at most $1/2$. On the full alphabet,
\[
 p=\tfrac3{11}A+\tfrac6{11}B+\tfrac2{11}(0,0,1,0).
\]
Thus the one-copy test power is at most $13/22$. This is exact for the relaxation by all separable comparisons. Half of $W_3(1/3)$ has sector values $(2/3,1/3,1,0)$, obeys every such constraint by (3), and attains $13/22$.

For larger $n$, consider a uniformly randomized placement of $\ell$ copies of $\omega(A)$ and $n-\ell$ copies of $\omega(B)$. This is separable even when the placement is forgotten. Write $i$ for the number of $a$ symbols and $j$ for the number of $c$ symbols. Both null and input laws are uniform within a type. Their type masses are
\[
 Q_\ell(i,j)=\binom{\ell}{i}\binom{n-\ell}{j}\frac{2^\ell3^{n-\ell-j}}{4^n},
 \quad
 P(i,j)=\binom ni\binom{n-i}j\frac{3^i 7^j12^{n-i-j}}{22^n}.
\]
Take $Q_\ell=0$ outside its feasible indices. For any nonnegative weights $\lambda_\ell$, applying (1) to each placement mixture bounds the power from above by
\[
 U_n=\tfrac12\sum_\ell\lambda_\ell+
 \sum_{i+j\le n}\left[P(i,j)-\sum_\ell\lambda_\ell Q_\ell(i,j)\right]_+ .    \tag{9}
\]
Indeed the residual is paired with numbers between zero and one. No assumption about sector symmetry of the **protocol** is needed.

The following integers are $10^7\lambda_\ell$, given as pairs $(\ell,\text{integer})$. Unlisted entries vanish. A numerical linear program suggested the weights. The proof uses only the integer sums in (9).

| $n$ | Pairs | Strict upper bound on $U_n$ |
|---|---|---|
|48|$(0,464),(6,3520),(7,185439),(11,455522),(12,74123),(15,159987),(16,64342),(20,12698),(21,345)$|$984779/10^6$|
|55|$(0,222),(6,9967),(7,27791),(10,27638),(11,215033),(15,233741),(19,32648),(20,15907),(24,71),(25,840)$|$989843/10^6$|

For a completed bit with $\delta\le1/100$, (2) requires power at least $0.985$, or $0.99$ when $e=0$. The respective rows exclude these possibilities. Any smaller block could be padded by ignoring the surplus copies. Extracting more bits would also yield a bit by truncation, which cannot increase trace distance.

### 6.2 A separate conditional bound

Set $\sigma_h=\omega((3A+14B)/17)$. The three likelihood ratios are $17/11,17/22,17/11$, and the supports agree. Thus
\[
 (17/22)^n\sigma_h^{\otimes n}\le\eta^{\otimes n}\le(17/11)^n\sigma_h^{\otimes n}.
\]
On a nonzero success branch compare the two positive effects $T$ and $H-T$ in (1) separately. On $\sigma_h^{\otimes n}$ the latter has expectation at least $M-1$ times the former. It follows that
\[
 (1-\delta)^2\le \frac{\operatorname{Tr}T\eta^{\otimes n}}{s_{\rm pass}}
 \le\frac{2^n}{2^n+M-1}.                                                \tag{10}
\]
For a bit one may use $1-\delta-e/2$ on the left with the choice of test in (2). This applies even to arbitrarily small positive success probabilities. In particular no finite successful branch yields an exact bit.

The one-copy ratio spread two is optimal among separable states of the same support. Indeed, a two-sided comparison $m\sigma\le\eta\le M'\sigma$ with $m>0$ forces the fourth mass of $\sigma$ to vanish. By (3) at $k=3$ its masses satisfy $r_b\ge r_a+3r_c$. Thus $p_b/m\ge(p_a+3p_c)/M'$, giving $M'/m\ge2$.

## 7. A positive regularized gap from the certified family

The distinction between an upper bound for key and a lower bound on the value of one upper-bound method is important here. We prove the latter by a moment inequality, without assuming independent comparison states.

### 7.1 Why the certificate gives the needed compatibility

Use the certificate of [Das, Bäuml and Horodecki, equation (2)](https://arxiv.org/pdf/2612.02372) and [Blakaj et al., Sections 4–5](https://arxiv.org/pdf/2611.37775v2). It consists of local CP maps $L_0,M_0$, their product $\mathcal C$, a Hermiticity-preserving map $\mathcal S$, and a vector $\chi$ such that
\[
 \mathcal C\pm\mathcal S\text{ are CP},\qquad
 \mathcal S\circ {\mathsf T}\text{ is CP},\qquad
 \mathcal C(\chi\chi^\dagger)=\mathcal S(\chi\chi^\dagger)=R .
\]
Here $\mathsf T$ is full input transposition. Normalize nonzero $R$ and take the closure to obtain $\mathcal Z_{\rm cert}$. Tensoring certificates works because the sum and difference of the product maps are half sums of tensor products with matching and opposite signs, respectively. Postcomposing both maps by a product CP map preserves the conditions. Convex mixtures can equivalently be implemented with matched direct-sum input labels on both sides, discarding label coherences and using $\mathcal S=0$ on unmatched blocks. A product state uses one-dimensional inputs and $\mathcal S=\mathcal C$.

For clarity we give a direct argument for the property used here. Take two mutually indexed output product vectors $v_i=a_i\otimes b_i$, $i=0,1$, abbreviate $X_i=a_i a_i^\dagger$, $Y_i=b_i b_i^\dagger$, set $H_{ij}=L_0^\dagger(X_i)\otimes M_0^\dagger(Y_j)$ and $Z=\mathcal S^\dagger(v_0v_1^\dagger)$. The dagger on a map denotes its Hilbert–Schmidt adjoint. We have
\[
 \begin{pmatrix}H_{00}&Z\\Z^\dagger&H_{11}\end{pmatrix}\succeq0,\qquad
 \begin{pmatrix}H_{11}&Z\\Z^\dagger&H_{00}\end{pmatrix}\succeq0 .
\]
For the first, apply the adjoints of $\mathcal C\pm\mathcal S$ to the positive block matrices formed from the two stacked columns $(v_0,\pm v_1)$ and average. For the second, apply $\mathsf T\circ\mathcal S^\dagger$ to the plus block, transpose the entire result and exchange its two block indices. This gives the displayed off-diagonal and diagonal entries $\mathcal S^\dagger(v_i v_i^\dagger)$ in reversed order. Increase the latter to the $H_{ii}$ using positivity of $\mathcal C-\mathcal S$.

Choose the phase of $v_0$ to make $\langle\chi|Z|\chi\rangle$ real nonnegative. Swap the block indices of the second inequality and average with the first. The Hermitian off-diagonal $\operatorname{Re} Z$ is then at most $H_{00}\# H_{11}$ in matrix order, where
$A\#B=A^{1/2}(A^{-1/2}BA^{-1/2})^{1/2}A^{1/2}$.
Indeed conjugating the positive block by two copies of $A^{-1/2}$ gives a Hermitian off-diagonal $D$ with $D^2\le A^{-1/2}BA^{-1/2}$, hence $D\le|D|\le(A^{-1/2}BA^{-1/2})^{1/2}$. Monotonicity of the square root follows, for example, by integrating $X(X+tI)^{-1}$ against $dt/(\pi\sqrt t)$. The geometric mean is symmetric by the identity $G A^{-1}G=B$ for the unique positive solution $G$, and respects tensor products by its formula. Therefore $H_{00}\#H_{11}=H_{01}\#H_{10}$. The block with diagonals $H_{01},H_{10}$ and this off-diagonal is positive by the same identity. For singular factors first add $\epsilon I$ to each local positive factor in $H_{ij}$, which only increases the original diagonals, and take $\epsilon\downarrow0$ in the resulting scalar bound.

Testing on $\chi$ gives
\[
 |\langle v_1|R|v_0\rangle|^2
 \le \operatorname{Tr}R(X_0\otimes Y_1)\operatorname{Tr}R(X_1\otimes Y_0).
\]
This is exactly the two-by-two determinant bound for $R^\Gamma$ on the product vectors $a_0\otimes\bar b_1,a_1\otimes\bar b_0$. Their sums cover Schmidt rank at most two. Thus the certified operators and all their mixed tensor products are one-copy undistillable, also in the closure. This is the part of the certificate theory required for (3). The full private-test result for this family is [Blakaj et al., Theorem 5.2](https://arxiv.org/pdf/2611.37775v2).

### 7.2 Independently checked auxiliary state

We use the public rational data from [Gao, Zenodo 24663540](https://doi.org/10.5281/zenodo.24663540), file `certificates/cert-8.json`. Take
\[
 b=121/200,\quad e=26129/12600,\quad
 L_0(X)=\operatorname{Tr}(X)I-bX^T,\quad
 M_0(X)=\operatorname{Tr}(X)I+eX,\quad \chi=\Omega .
\]
Their Choi operators $I-bF$ and $I+e|\Omega\rangle\langle\Omega|$ are positive. The output is $(8+e-b)I-be F$ with $be/(8+e-b)=53/400$, proportional to $R_{k_0}$ for $k_0=453/347$.

Use the Choi convention $J_\Lambda=\sum_{ij}|i\rangle\langle j|\otimes\Lambda(|i\rangle\langle j|)$, in the order input A, input B, output A, output B. Positivity is equivalent to complete positivity by reshaping positive rank-one summands into Kraus matrices. Put $J=504000000\,J_{\mathcal C}$. For $\pi$ in lexicographic order on $S_4$ let $U_\pi$ send the basis tuple $c$ to $(c_{\pi(1)},\ldots,c_{\pi(4)})$. Take $K=504000000\,J_{\mathcal S}=\sum_\pi m_\pi U_\pi^{\Gamma_2}$, transposing just input B, with integers in this order
~~~text
30744 -1827 -1512 0 0 584
54547920 7192584 -40563432 17089443 -74628288 108149328
-40563432 -74628288 134943480 -115620624 80325128 -115354512
17089443 108149328 -115620624 295319304 -115354512 -21094920
~~~
The verifier builds $J$ from the two local maps and $K$ separately. With $V=|\Omega\rangle\otimes I_{64}$ it checks $V^\dagger JV=V^\dagger KV$ against the claimed scaled output. The three integer matrices $K^{\Gamma_{12}},J+K,J-K$ are positive semidefinite of ranks $4096,4096,4032$. The check splits each nonzero-entry graph into connected components, then at a positive pivot $p$ replaces the trailing block $B$ by $p B-vv^T$ with $v$ the column below the pivot, dividing out a common positive integer. A negative pivot or a zero pivot with a nonzero row rejects. These operations are exact Schur elimination, so every component is covered without a spectral tolerance.

### 7.3 The gap and a uniform distinguishing test

Every certified $\sigma_n$ satisfies the hypothesis of (3) at $k_0$ by Sections 7.1–7.2. Thus (5) gives the claimed $nL$ with $L=L_{k_0}$. This is strictly positive already from $7k_0>9$. The interval from the verifier uses
$0.0051429007<u_{k_0}<0.0051429008$. The bound applies more generally whenever $\sigma_n$ remains one-copy undistillable upon appending $m$ of these auxiliary states for all $m\le n$. For example, if a comparison violates the entropy bound, some such appended system admits a rank-two negative witness.

For $0<r<L$, take the projector onto eigenvalues at least $2^{nr}$ of $W_{k_0}(u_{k_0})^{\otimes n}$. Its probability on every such comparison is at most $2^{-nr}$ by (3). Its rejection probability on $\eta^{\otimes n}$ is at most
\[
 \left(2^{hr}\sum_{i=a,b,c}p_i w_i^{-h}\right)^n
\]
by Markov's inequality for any $h>0$. The base is one at zero and its derivative there is $(r-L)\ln 2<0$. Choose fixed small $h>0$ so the base is $\beta<1$. The trace norm of the difference is therefore at least $2(1-2^{-nr}-\beta^n)$. This test is a mathematical comparison of states, with no requirement of LOCC implementation.

The source paper's Proposition S6 separates the single activator from the certified family. Here the separation survives comparison with arbitrary correlated members at each block length and has a positive relative-entropy cost **per input copy**. The equality example for the moment relaxation in Section 5.1 is not asserted to be certified.


## 8. Reproduction, sources and scope

Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B verify_all.py` from the directory containing this file. The script has no third-party dependencies. It builds the state, its Bob transpose, the sector projectors, the comparison seeds and the moment expansion, checks the matrix identity behind (6), evaluates (9) on every type, and checks the full auxiliary Choi certificate. It brackets (4) by rational bisection. For $y=(x-1)/(x+1)$ the natural logarithm enclosure uses
\[
 \left|\ln x-2\sum_{j=0}^{m-1}\frac{y^{2j+1}}{2j+1}\right|
 \le\frac{2|y|^{2m+1}}{(2m+1)(1-y^2)},\qquad m=26,
\]
by the geometric series. Bounds for $\ln 2$ convert to bits. Six deliberately false inputs must be rejected. The script verifies finite arithmetic. The arguments for arbitrary protocols and arbitrary $n$ are the proofs above.

The [live problem data](https://openrsi.foundation/openrsi-physics/data/commons/p/740.json) agree with the supplied card. The question is Open Problem S3 in [Das, Bäuml and Horodecki, *The composition of any two PPT channels is key breaking*](https://arxiv.org/abs/2612.02372), with the state and earlier obstructions in Supplement S6. The [original Vollbrecht–Wolf paper](https://arxiv.org/abs/quant-ph/0201103) provides the activation background. This work uses the exact compact state from the card.

The rational auxiliary data and earlier analysis of measured protocols are from [Gao's archive](https://zenodo.org/records/24663540). The certificate framework and comparison with private tests are discussed in [Blakaj, Horodecki, Poszwa, Theurer and Winczewski](https://arxiv.org/abs/2611.37775v2). Equation (6) is a specialization of [Fraser, Huber, Pozsgay and Vona](https://arxiv.org/abs/2607.24309). These results and data are credited prior work. Sections 3, 5.2 and 7 include the arguments needed here.

On 2026-12-29 the public Physics Commons issue and pull-request searches for [PC-14811](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-14811%22) and [PC-014811](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-014811%22) returned no matches. A further padded search and bare-number checks likewise found none. A topic search found [submission 2446 on PC-90181](https://github.com/OpenRSI-Foundation/physics-commons/issues/2446), covering restricted readout and filter questions. It does not claim a sign for the unrestricted rate. The search establishes no matching public submission found as of that check, with no claim about unpublished results.

The conclusions here constrain unrestricted key rates, finite-block errors and one family of converse methods. They do not establish either a positive asymptotic LOCC key yield or the vanishing of that yield.

