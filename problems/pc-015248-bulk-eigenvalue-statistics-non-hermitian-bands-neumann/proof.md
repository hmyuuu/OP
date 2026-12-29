# Ginibre statistics for the Neumann Gaussian band at logarithmic aspect ratio

**Partial Result for [PC-15248](https://openrsi.foundation/openrsi-physics/commons/p/PC-015248/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result

Write $n=N$, $L=\log n$ (natural logarithm), and $d^2w$ for planar Lebesgue measure. Use the path, including degree one at both endpoints. Put

$$
P=(I-W^2\Delta)^{-1},\qquad
H_{ij}\ \text{independent circular complex Gaussian of variance }P_{ij}.
$$

The variance is the expected squared modulus. Let $\rho_n$ be the continuous density of the mean counting measure.

**Theorem 1.** Suppose $b=n/W\to\infty$ and

$$
\frac12\log n+\frac34\log\log n-b\longrightarrow+\infty . \tag{1}
$$

Then uniformly on every compact subdisk of $|z|<1$,

$$
\frac{\pi\rho_n(z)}n\longrightarrow 1.
$$

For every bounded Borel window, the restriction of
$\sum_j\delta_{\sqrt{\rho_n(z)}(\lambda_j-z)}$ converges in total variation to the restriction of the determinantal process with kernel

$$
K(u,v)=\exp\{\pi u\bar v-\tfrac\pi2(|u|^2+|v|^2)\}
$$

relative to $d^2u$. This also gives point-process convergence in the vague topology. The convergence holds along any sequence of centers in the subdisk.

For example, this includes $W=2n/\log n$, and indeed $b=\tfrac12 L+c\log L$ for each fixed $c<3/4$. This is a subrange of the wide regime. The proof leaves the rest of the requested wide range and the entire narrow range unresolved.

### A variance criterion

We prove the same conclusions under the following sufficient conditions on a sequence of real symmetric stochastic matrices $P$ with nonnegative entries.

1. $P$ is positive semidefinite, $\max P_{ij}=O(L/n)$, and $n\min P_{ij}\gg L^{1/4}/\sqrt n$, where $\gg$ denotes a ratio tending to infinity.
2. On the orthogonal complement of the constants the spectral gap $1-\lambda_{\max}(P|_{\mathbf1^\perp})$ has reciprocal $n^{o(1)}$. There is a real eigenbasis $f_a$ orthonormal for $n^{-1}\sum_i$, with $f_0=1$ and $\max_a\|f_a\|_\infty=n^{o(1)}$.

Throughout, upper bounds denoted $n^{o(1)}$ are subpolynomial, with no lower bound intended. Constants may depend on the fixed compact subdisk.

For the path put $\theta=2\operatorname{arsinh}(1/(2W))$. For $i\le j$,

$$
P_{ij}=\frac{\cosh((i-1/2)\theta)\cosh((n+1/2-j)\theta)}
 {W^2\sinh\theta\,\sinh(n\theta)}. \tag{2}
$$

Indeed each factor solves the homogeneous difference equation away from the source and extends by reflection at the corresponding endpoint. The discrete Wronskian (left factor at $j+1$ times right at $j$, minus left at $j$ times right at $j+1$) is $\sinh\theta\,\sinh(n\theta)$, giving unit source. The constant mode has eigenvalue one. The other modes are $\sqrt2\cos(\pi a(i-1/2)/n)$ for $1\le a<n$, with eigenvalues $(1+4W^2\sin^2(\pi a/(2n)))^{-1}$. Thus the inverse gap is $O(1+b^2)$. As $n\theta=b+O(b^3/n^2)$ under (1), the minimum at opposite ends is $(2+o(1))e^{-b}/W$, and the maximum is $O(1/W)$ by (2). Hence $n\min P_{ij}\sim 2b e^{-b}\gg L^{1/4}/\sqrt n$, since for $b\le L/4$ we have $e^{-b}\ge n^{-1/4}$, and for $b>L/4$ the ratio is asymptotic to $2(b/L)\exp(\tfrac12 L+\tfrac34\log L-b)$. This proves the reduction.

### Method and relation to earlier work

The [off-critical](https://arxiv.org/abs/2510.04255) and [critical](https://arxiv.org/abs/2604.15355) characteristic-polynomial results for this profile concern a different observable. The [periodic block result](https://arxiv.org/abs/2612.04018) uses a different variance matrix. We use the partial Schur and determinant-duality strategy of [*Bulk Universality for Complex Non-Hermitian Matrices with Independent and Identically Distributed Entries*, Sections 4–7](https://arxiv.org/pdf/2310.11429), giving the details needed at our scales below. Theorem 2.1 of that paper treats the Gaussian perturbation using power margins and multiple resolvent assumptions. We derive the perturbation result needed here under a smaller set of trace assumptions, and prove those estimates for the nonconstant variance profile.

We extract a common variance $t/n$. At $\eta\asymp t$ the proof uses only traces at a **single** regularization parameter at a time. Averaging the Gaussian equations before inversion controls the nonconstant modes even with a deteriorating gap. In the determinant integral, division by the shifted single determinants cancels all pure powers of the shifts. A matrix concavity bound localizes the whole positive polar factor, including its off-diagonal entries. An exponential tilt controls the exact sphere conditioning in moments. The deterministic argument needs only $nt^2\to\infty$. For the random input we need $nt^2/\sqrt L\to\infty$ and separate the one-point estimate from typical convergence. This separation avoids paying for a uniform large-deviation bound on the two-resolvent trace.

## 2. Resolvent bounds for the residual matrix

Choose

$$
t=\min\{L/\sqrt n,\ n\min P_{ij}/2\},\quad
v=1-t,\quad S=P-t\mathbf1\mathbf1^*/n.
$$

Thus $nt^2/\sqrt L\to\infty$. Write $H=A+Y$, with independent circular Gaussian matrices of entry variances $S_{ij}$ and $t/n$, respectively, all entries independent. Set $a=A-zI$ and

$$
G=\left(\begin{pmatrix}0&a\\a^*&0\end{pmatrix}-i\eta I\right)^{-1}
=\begin{pmatrix}i\eta J&aR\\Ra^*&i\eta R\end{pmatrix},
\quad R=(a^*a+\eta^2)^{-1},\quad J=(aa^*+\eta^2)^{-1}.
$$

Use $\langle B\rangle=n^{-1}\operatorname{Tr} B$ even for doubled spaces or compressions, and ordinary unnormalized traces elsewhere. Put $E=e_{12}\otimes I$, $F=E$ or $E^*$, and

$$
g=\eta\langle R\rangle,\qquad \alpha=\eta^2\langle JR\rangle
=-\langle GEGE^*\rangle,\qquad h=\langle R^2\rangle .
$$

**Lemma 2.** Fix a sequence of bulk centers as in Theorem 1, and put $\eta_*=t\sqrt{1-|z|^2}$. There is an event $\mathcal R_n$ of probability $1-O_D(n^{-D})$ for every fixed $D$ on which there is a unique positive solution $\eta$ of $t\langle R\rangle=1$, and at this solution

$$
\eta/\eta_*=1+o(1),\qquad h\asymp t^{-3},\qquad
\sqrt t\,|\langle GFG\rangle|=o(1). \tag{3}
$$

At the deterministic $\eta_*$, $\alpha(\eta_*)\to1$ in $L^2$. On $\mathcal R_n$,
$\alpha(\eta)=(1+o(1))\alpha(\eta_*)$ by relative comparison. All deterministic bounds here are uniform over the subdisk. In particular there are events $\mathcal G_n\subset\mathcal R_n$ of probability tending to one on which (3) holds and $\alpha(\eta)=1+o(1)$ with deterministic errors tending to zero.

### 2.1. Averaged equations and fluctuations

Regard doubled matrices as arrays of site blocks of size two, and let $dB$ be the array of diagonal site blocks. For arrays write
$\|p\|_1=n^{-1}\sum_i\|p_i\|$, using operator norms on blocks, and define

$$
(\mathcal S p)_i=\operatorname{diag}((S p_{22})_i,(S p_{11})_i).
$$

On full matrices $\mathcal S[B]$ is block diagonal with array $\mathcal S dB$. Its array norm from $1$ to $\infty$ is $O(L)$. Set
$D_\eta=\left(\begin{smallmatrix}-i\eta&-z\\-\bar z&-i\eta\end{smallmatrix}\right)$.
For $p=\mathbb E dG$, $q=\mathbb E d(GFG)$ Gaussian integration by parts gives

$$
\begin{aligned}
(D_\eta-\mathcal S p)p &= I+r_{11},\\
(D_\eta-\mathcal S p)q &= Fp+(\mathcal S q)p+r_{12}+r_{21},\\
r_{ij} &=\mathbb E[(\mathcal S(dB_i-\mathbb E dB_i))(dB_j-\mathbb E dB_j)],
\quad B_1=G,\quad B_2=GFG .
\end{aligned} \tag{4}
$$

Here and below constant two by two matrices are lifted as needed. Indeed multiplication by the centered Hermitization on the left contracts against each differentiated resolvent in order, using $\partial G=-G(\partial G^{-1})G$. Circularity leaves only opposite orientations, with the variance-sum acting on the prefix up to that resolvent. This yields $-\mathcal S[G]G$ for the first product and $-\mathcal S[G]GFG-\mathcal S[GFG]G$ for the second, inside expectation.

We record the estimates in detail. Let $T$ be any deterministic doubled matrix of norm at most one. The Euclidean gradients with respect to standard real Gaussian coordinates satisfy

$$
|\nabla\langle TG\rangle|\le C\frac{\sqrt L}{n\eta^{3/2}}\sqrt g,\qquad
|\nabla\langle TGFG\rangle|\le C\frac{\sqrt L}{n\eta^2}\sqrt\alpha. \tag{5}
$$

For complex variables bound real and imaginary parts separately. The linear map from coordinates to the Hermitization has Euclidean to Frobenius norm $O(\sqrt{L/n})$. Use cyclicity, $\|G\|\le1/\eta$, $\|G\|_{\rm HS}^2=2ng/\eta$, and

$$
\|GFG\|_{\rm HS}^2=n\alpha/\eta^2 .
$$

The last identity follows from $G^*G=GG^*=\operatorname{diag}(J,R)$. Each differentiated trace in the second bound contains an intact $GFG$ after cycling. Also $g=\operatorname{Im}\langle G\rangle/2$.

In particular the standard deviations for these tests are bounded by the right sides of (5) with $g,\alpha$ replaced by their expectations, by Gaussian Poincaré. Denote these bounds by $s_1,s_2$. We have

$$
\|r_{ij}\|_1\le n^{o(1)}s_i s_j. \tag{6}
$$

To see this, test any entry of the array against arbitrary site weights of modulus at most one. Expand $S_{ab}=n^{-1}\sum_\ell \lambda_\ell f_\ell(a)f_\ell(b)$. Each term becomes a covariance of two normalized traces with tests of norms at most $\|f_\ell\|_\infty$, one also containing the weights. Sum by Cauchy–Schwarz and $\sum |\lambda_\ell|=\operatorname{Tr} S=O(L)$ by positivity. Duality with the weights gives (6). This argument bounds the norm of the expected covariance array, without taking absolute values of individual random summands before averaging.

### 2.2. Stability

Use the constant solution

$$
M=\begin{pmatrix}im&-zu\\-\bar z u&im\end{pmatrix},\quad
u=(y^2+|z|^2)^{-1},\quad m=yu,\quad y=\eta+vm.
$$

Thus $M=(D_\eta-\mathcal S M)^{-1}$. The positive solution is unique since $y(1-v/(y^2+|z|^2))$ increases strictly from zero to infinity for $y\ge\sqrt{v-|z|^2}$, for large $n$. As $\eta\downarrow0$, $v\to1$, $m\to\sqrt{1-|z|^2}$ uniformly. Here $M$ is bounded for all $\eta>0$ and $v(m^2+|z|^2u^2)=vu<1$.

The operator $\mathcal B X=X-M(\mathcal S X)M$ has inverse of $1$-norm $n^{o(1)}$ on the space
$\sum_i (X_{i,11}-X_{i,22})=0$. Indeed the diagonal sum and difference obey scalar equations with operators $I-c_\pm S$, respectively, where

$$
c_+=|z|^2u^2-m^2,\qquad c_-=|z|^2u^2+m^2=u.
$$

The constant difference is excluded. The constant sum has denominator $1-vc_+$ bounded away from zero by compactness in the bulk (at $\eta=0$ this is $2(1-|z|^2/v)$, and at infinity it tends to one). On all other modes the denominators are bounded below by $n^{-o(1)}$, since $t$ is smaller than half the gap eventually, $|c_\pm|\le1/v$ and $S$ is positive semidefinite. For the $1$-norm, write the inverse as identity plus the mode expansion with coefficients $c_\pm\lambda_\ell/(1-c_\pm\lambda_\ell)$ on the allowed modes. Use the same eigenbasis and eigenvalue sum as in (6). The remaining entries follow directly by substitution. Both $p-M$ and $q$ belong to this space. For the first this follows from equality of the traces of $J,R$, and for the second by differentiating that equality for the doubled diagonal blocks of $G$ with respect to $z$ or $\bar z$ (the Wirtinger derivatives of $G$ are $GEG$ and $GE^*G$).

Write $e=p-M$. Equation (4) implies

$$
\mathcal B e=M r_{11}+M(\mathcal S e)e .
$$

While $\|e\|_1\le n^{-1/8}$, $\mathbb E g=O(1)$, so for $\eta\ge c t$,

$$
\|e\|_1\le n^{o(1)}(n^{-2}\eta^{-3}+\|e\|_1^2).
$$

Continuity from infinity, where $\|e\|_1\to0$, rules out a first crossing of $n^{-1/8}$ since $n^{-2}t^{-3}\le n^{-1/2}$. Absorbing the quadratic term gives $\|e\|_1\le n^{-2+o(1)}\eta^{-3}$.

For $q_0=\mathcal B^{-1}(MFM)$, the constant solution, one similarly obtains

$$
\|q-q_0\|_1\le n^{o(1)}
\left[\|e\|_1(1+\|q\|_1)+n^{-2}\eta^{-7/2}\sqrt{\mathbb E\alpha}\right].
$$

Indeed the three perturbations besides covariances in (4) are $Fe$, $(\mathcal S q)e$ and $(\mathcal S e)q$, up to left multiplication by $M$. For $F=E$ the common diagonal of $q_0$ is $-im\bar z u/(1-vc_+)$, and

$$
-(q_0)_{12}=m^2\left(1+\frac{2v|z|^2 u^2}{1-vc_+}\right)\longrightarrow1
\quad(\eta\asymp t).
$$

The other orientation interchanges $z,\bar z$ and the two indices. Thus $q_0=O(1)$, $\mathbb E\alpha\le C\|q\|_1$, and $n^{-2}\eta^{-7/2}\le O(n^{-1/4})$. Absorption gives $\|q-q_0\|_1\le n^{-1/4+o(1)}$.

### 2.3. High probability and the saddle

For $ct\le\eta\le 2Ct$ with any fixed $0<c<C$, (5) makes $\sqrt g,\sqrt\alpha$ globally Lipschitz with constants $O(\sqrt L/(nt^{3/2}))$, $O(\sqrt L/(nt^2))$, respectively. Their means differ from the square roots of the means of their squares by at most the same orders, by Poincaré. By Gaussian concentration, $g=m+o(1)$ with exceptional probability smaller than every inverse polynomial (use $L$ times the Lipschitz constant). At the single parameter $\eta_*$ the second Lipschitz constant tends to zero, so $\sqrt{\alpha(\eta_*)}\to 1$ in $L^4$, proving the stated $L^2$ convergence.

For $\langle GFG\rangle$ use the Gaussian moment bound
$\|f-\mathbb E f\|_p\le C\sqrt p\,\||\nabla f|\|_p$ for $p\ge2$. It follows by Jensen's inequality for independent copies and integrating along the quarter-circle rotation from a Gaussian vector to an independent copy, whose tangent is independent standard Gaussian at each angle. Take $p=L^2$. Gaussian concentration gives $\|\sqrt\alpha\|_p=O(1+\sqrt{pL}/(nt^2))=O(1+L)$ here. Hence (5) gives a centered $L^p$ bound $O((1+L)^2)$, while the expectation is bounded by Section 2.2. The threshold $(1+L)^3$ gives exceptional probability smaller than every inverse polynomial. A grid of mesh $n^{-10}$ suffices for uniformity in $\eta$, by $\partial_\eta G=iG^2$ and the resolvent norm (the deterministic $m$ has bounded derivative on this interval).

Define $\mathcal R_n$ by the preceding uniform $g$ and $|\langle GFG\rangle|$ bounds, choosing $c,C$ so $tg/\eta$ brackets one. This function decreases strictly. Its root satisfies $\eta=tg=(1+o(1))\eta_*$. At the root, $h\le\langle R\rangle/\eta^2$. The lower bound follows from
$3\eta^2 h\ge\langle R(\eta)\rangle-\langle R(2\eta)\rangle\asymp t^{-1}$.
The $J,R$ at $\eta$ are each between $1\pm o(1)$ times their counterparts at $\eta_*$ in positive matrix order, by scalar comparison on singular values. This implies the claim on $\alpha$ by trace positivity. Intersect with $|\alpha(\eta_*)-1|\le\epsilon_n$ for sufficiently slowly decreasing deterministic $\epsilon_n\downarrow0$ to obtain $\mathcal G_n$ by the uniform $L^2$ bound. This proves Lemma 2.

## 3. A deterministic Gaussian convolution argument

**Proposition 3.** Let $A$ be deterministic, $t\to0$, $nt^2\to\infty$, and $Y$ have iid circular Gaussian entries of variance $t/n$. Suppose at a positive solution of $t\langle R\rangle=1$ we have $\eta\asymp t$, $h\asymp t^{-3}$, $\alpha=1+o(1)$ and $\sqrt t\,|\langle GFG\rangle|=o(1)$ for both orientations. Then for every fixed $k$, locally uniformly in $u_1,\ldots,u_k\in\mathbb C$, the **ordered factorial density** of $A+Y$ satisfies

$$
n^{-k}\rho^{(k)}_{A+Y\mid A}(z+u_1/\sqrt n,\ldots,z+u_k/\sqrt n)
=\pi^{-k}\det\big[e^{u_i\bar u_j-(|u_i|^2+|u_j|^2)/2}\big]_{i,j=1}^k+o(1). \tag{7}
$$

The estimates will be uniform given the stated bounds, so this applies on $\mathcal G_n$. Later we give a separate one-point bound on $\mathcal R_n$.

Take $x=\eta^2$, $d_j=u_j/\sqrt n$, $U_0=\operatorname{diag}(u_j)$, $D=\operatorname{diag}(d_j)$ and $\ell=k(k-1)/2$. Put $\Delta(u)=\prod_{i<j}(u_j-u_i)$ in formulas involving points. For a compression $B$ of $a$ to a subspace of codimension at most $k$, write

$$
Q_B(d)=\det\big(x+(B-d)^*(B-d)\big).
$$

Subscripts $B,d$ on $G,J,R,\alpha,h$ mean replace $a$ by $B-d$, still dividing traces by $n$. The saddle $x$ is always the original one.

### 3.1. Uniform perturbation estimates

For $|d|\le C_k/\sqrt n$ we will use

$$
\begin{aligned}
\alpha_{B,d}&=\alpha+o(1), & h_{B,d}&=h(1+o(1)),\\
\sqrt t\,|\langle G_{B,d} F G_{B,d}\rangle|&=o(1),&
\langle R_{B,d}\rangle-1/t&=o(\sqrt{h/n}).
\end{aligned} \tag{8}
$$

Here and in the following $C_k$ may depend also on the compact set of the $u_j$. First set $d=0$. Padding the compressed resolvent by zero changes the full resolvent by rank $O(k)$ and norm $O(1/t)$, by block inversion or the resolvent identity after decoupling the deleted space. Thus a normalized word of $p$ resolvents with bounded insertions changes by $O_k(1/(nt^p))$. For $R$ and $R^2$ the corresponding errors are $O(1/(nt^2))$ and $O(1/(nt^4))$. These suffice at zero.

Next $R_{B,d}$ lies between $(1\pm O(|d|/t))R_{B,0}$ in quadratic-form order, by the triangle inequality on the stacked map $v\mapsto(Bv,\eta v)$ and inversion. The same holds for $J$. This gives both estimates on the first line by trace positivity. Along the shift, derivatives in a unit real direction of $G$ are $G(bE+\bar b E^*)G$, $|b|=1$. In this paragraph $G$ may be the shifted compression. We have
$\|G\|_{\rm HS}=O(\sqrt{n/t})$ and $\|GFG\|_{\rm HS}=O(\sqrt n/t)$. By Hilbert–Schmidt Cauchy–Schwarz the derivative of $\langle GFG\rangle$ is $O(t^{-3/2})$. This proves the third estimate since $|d|/t=o(1)$. Finally $\langle R\rangle=\langle G\rangle/(2i\eta)$ for each square compression, so the change from the shift is $o(|d|t^{-3/2})$. This proves (8).

Two other consequences will be useful. For any two such compressions $B,B'$,

$$
\frac{Q_B(d)}{Q_{B'}(d)}=(1+o(1))\frac{Q_B(0)}{Q_{B'}(0)} . \tag{9}
$$

Indeed the directional log derivatives are unnormalized traces of the corresponding doubled resolvents times the same lifted shift matrix, up to sign. Their difference is $O_k(1/t)$ by the rank estimate at every shift. Also
$\langle G_{B,d} E G_{B,d}\rangle=2i\eta\langle R_{B,d}^2(B-d)^*\rangle$ by block multiplication and cyclicity.

### 3.2. The flag integral

At step $j$, let $B=B_{j-1}$, starting with $B_0=a$, and $m=n-j+1$. Draw a unit vector $w_j$ in this space with law proportional to

$$
\exp\big(-n\|(B-d_j)w_j\|^2/t\big)\,d\sigma(w_j)
$$

where $\sigma$ is uniform probability on the complex unit sphere. Let $B_j$ be the compression to its orthogonal complement. Write $p_{B,d}$ for the density of $\|w\|^2$ for a centered circular Gaussian vector of covariance $C_{B,d}=(t/n)R_{B,d}$. The sphere law is its conditional law at squared norm one.

With $\mathbb E_{\rm flag}$ denoting these successive draws, the exact density at the arguments of (7) is

$$
\pi^{-k}|\Delta(d)|^2\,
\mathbb E_{\rm flag}\left[
\left(\prod_{j=1}^k
\frac{e^{nx/t}p_{B_{j-1},d_j}(1)}{Q_{B_{j-1}}(d_j)}\right)
\mathcal F(B_k,D)\right], \tag{10}
$$

where $\mathcal F(B,D)=\mathbb E\prod_{j=1}^k|\det(B+Y_m-d_j)|^2$, $Y_m$ an independent noise matrix of the size of $B$ and variance $t/n$.

For clarity, one marked eigenline in dimension $m$ contributes the Jacobian $|\det(C-d)|^2$ for remaining block $C$. In orthonormal coordinates with the first axis the eigenline, variation in the complex tangent $h_0$ changes the lower first column by $(d-C)h_0$, while the first eigenvalue, top row and remaining block supply the other free coordinates with identity differential there. In the chart of lines $(1,h_0)$, normalized invariant measure has density $(m-1)!/\pi^{m-1}$ at zero (take ratios of independent complex Gaussians). The change of variables counts every marked line once, outside repeated eigenvalues of measure zero. The lower column and first diagonal Gaussian density contributes $(n/(\pi t))^m$ times the sphere weight, the upper row integrates to one, and the residual block has the compressed mean. Repetition splits the Jacobians into the Vandermonde squared and $\mathcal F$. Finally radial integration of the vector Gaussian gives the sphere normalizer
$(m-1)!(t/n)^m e^{nx/t}p_{B,d}(1)/Q_B(d)$. This yields (10), including the factor $\pi^{-1}$ per step.

### 3.3. The sphere factors

Uniformly over all the compressions and shifts above,

$$
p_{B,d}(1)=(1+o(1))\sqrt{\frac{n}{2\pi t^2 h}} . \tag{11}
$$

Indeed the squared norm is a sum of independent mean-one exponentials weighted by the covariance eigenvalues. Its mean differs from one by $o(s)$ by (8), where its standard deviation is $s=(1+o(1))t\sqrt{h/n}$. The largest weight is $O(1/(nt))=o(s)$. For the centered standardized sum with weights $b_i$ and $\sum b_i^2=1$, the characteristic function tends to $e^{-r^2/2}$ by Taylor expansion. Its modulus is at most
$(1+r^2 b_{\max}^2)^{-1/(2b_{\max}^2)}$ by concavity of $\log(1+r^2 y)$ between $0$ and $b_{\max}^2$. For $b_{\max}\le 1/2$ this is bounded by $(1+r^2/4)^{-2}$. Fourier inversion proves (11).

Let $B'$ be the compression after drawing $w_j=w$ with shift $d=d_j$. The complementary minor identity gives

$$
\frac{Q_{B'}(d)}{Q_B(d)}
=\eta^2(w^*J_{B,d}w)(w^*R_{B,d}w)
  +|w^*(B-d)R_{B,d}w|^2 . \tag{12}
$$

This is the negative determinant of the two by two compression of $G_{B,d}$ to the two copies of $w$, so it is bounded by $\eta^{-2}$. We show it equals

$$
(1+o(1))\,t^2\alpha h \tag{13}
$$

where the relative error tends to zero in every fixed $L^p$, $1\le p<\infty$, uniformly in the previous flag.

Drop the subscripts in the next calculation and put $C=(t/n)R$ and $b_0=B-d$. Under the unconditioned vector law the means of the quadratic forms for $\eta J,\eta R,b_0 R$ are respectively

$$
(t/\eta)\alpha_{B,d},\qquad t\eta h_{B,d},\qquad
t\langle b_0R^2\rangle=o(t^{-1/2})
$$

by (8). They have sizes $O(1),O(1/t),o(t^{-1/2})$. For the three tests $M_0=\eta J,\ t\eta R,\ \sqrt t\, b_0 R$, the matrices $C^{1/2}M_0 C^{1/2}$ have norm $O(1/(nt^2))$ and squared Hilbert–Schmidt norm $O(1/(nt^2))$. For the first two use positivity and bounded trace. For the third use $\|b_0R\|\le1/(2\eta)$, $\|C\|=O(1/(nt))$ and $\operatorname{Tr} C=O(1)$. These bounds hold also for Hermitian real and imaginary parts. We show that their centered quadratic forms are small even conditionally.

For any Hermitian test $M_0$ as above let $B_*=C^{1/2}M_0 C^{1/2}$, $Z_0=w^*M_0w-\operatorname{Tr}B_*$, and $\lambda$ real with $|\lambda|\le c nt^2$ for a sufficiently small constant $c$. Exponential tilting by $\exp(\lambda Z_0)$ changes the covariance to

$$
C_\lambda=C^{1/2}(I-\lambda B_*)^{-1}C^{1/2}.
$$

The normalizing moment is at most $\exp(C_1\lambda^2/(nt^2))$, by diagonalization and $-\log(1-u)-u\le 2u^2$ for $|u|\le1/2$. The conditional moment at squared norm one equals the unconditioned moment times the ratio of the tilted to the original squared-norm densities at one, by radial integration. This ratio is bounded uniformly. Indeed $(2/3)C\le C_\lambda\le 2C$, so the tilted squared norm has standard deviation comparable to $s$ and its largest weight is $o(s)$. The Fourier majorant for (11) bounds its density **everywhere** by $O(1/s)$, regardless of its mean, while (11) gives a lower bound at one for the original density. Optimizing $\lambda$ up to the cutoff in both signs gives

$$
\mathbb P(|Z_0|>a_1\mid\|w\|^2=1)
\le C_2\exp\{-c_2 nt^2\min(a_1^2,a_1)\},\qquad a_1>0.
$$

Integrating this tail bound shows that every fixed positive absolute moment of $Z_0$ tends to zero under the sphere law. In (12) multiply the ratio by $t$, so its two terms are the product of the first two scaled quadratic forms and the squared modulus of the third. The product of the corresponding first two means equals $(1+o(1))t^3\alpha h\asymp1$, and the third scaled mean tends to zero. Hölder's inequality gives (13).

By (9), each ratio (12) obeys the same asymptotic at any of the shifts $d_i$. Telescoping gives

$$
\mathbb E_{\rm flag}
\prod_{i=1}^k\frac{Q_{B_k}(d_i)}{Q_{B_{i-1}}(d_i)}
=(1+o(1))(t^2\alpha h)^{k(k+1)/2}. \tag{14}
$$

Indeed step $j$ occurs for $1\le i\le j$, and Hölder's inequality for this fixed number of factors applies since the conditional relative errors tend to zero in all fixed moments, hence so do the unconditional errors under the flag law.

## 4. The dual integral

For $m=\dim B=n-k$ define

$$
\mathcal D(X,D)=(-1)^{km}\det
\begin{pmatrix}
-iX\otimes I_m & I_k\otimes B-D\otimes I_m\\
I_k\otimes B^*-D^*\otimes I_m &-iX^*\otimes I_m
\end{pmatrix}.
$$

Then, with ordinary complex Lebesgue measure,

$$
\mathcal F(B,D)=\left(\frac{n}{\pi t}\right)^{k^2}
\int_{\mathbb C^{k\times k}}e^{-n\operatorname{Tr}XX^*/t}\mathcal D(X,D)\,dX . \tag{15}
$$

For a short proof, interchange the two groups of columns to remove the sign. Represent each determinant by the coefficient of $\prod_i\bar\psi_i\psi_i$ in $\exp(\sum\bar\psi_i M_{ij}\psi_j)$ with anticommuting symbols, an identity obtained by expanding over permutations. Use families $\psi,\chi$ for the two diagonal blocks, indexed by replica and site. Averaging the original noise in the determinant and its adjoint adds to the exponent

$$
(t/n)\sum_{r,s,i,j}\bar\psi_{ri}\psi_{rj}\bar\chi_{sj}\chi_{si}.
$$

Averaging $X$ on the right of (15) instead adds
$-(t/n)\sum_{r,s,i,j}\bar\psi_{ri}\chi_{si}\bar\chi_{sj}\psi_{rj}$, the same expression by anticommutation. Both calculations use $\mathbb E e^{\xi p+\bar\xi q}=e^{(t/n)pq}$ for commuting even nilpotents and a circular Gaussian $\xi$. Thus the coefficients agree.

We claim, uniformly in the residual compression,

$$
\frac{e^{knx/t}\mathcal F(B,D)}{\prod_i Q_B(d_i)}
=\frac{(n/t)^{k^2}}{\Gamma_k(k)}
 (nh)^{-k^2/2}(2\pi)^{k/2}\pi^\ell
\left[\int_{U(k)} e^{\alpha\operatorname{Tr}(U_0 V U_0^* V^*-U_0 U_0^*)}\,dV+o(1)\right],
\tag{16}
$$

where $\Gamma_k(k)=\pi^\ell\prod_{j=0}^{k-1}j!$ and Haar measure is probability.

Use the polar decomposition $X=S_0^{1/2}V$, $S_0=XX^*>0$ off a null set, with
$dX=(\pi^{k^2}/\Gamma_k(k))\,dS_0\,dV$, where Hermitian Lebesgue measure uses the diagonal and both real coordinates above it. Indeed polar coordinates give a smooth density on the positive cone, which is constant by transitivity of congruence (both Jacobians for left multiplication by $T$ and congruence by $T$ are $|\det T|^{2k}$, as seen on diagonal $T$). Right invariance gives Haar. Integrating $e^{-\operatorname{Tr} S_0}$ fixes the constant, since the positive-cone integral is $\Gamma_k(k)$ by successively removing a last row and column via the Schur complement. More explicitly the integral with $\det(S_0)^p$ in dimension $k$ equals $\pi^{k-1}\Gamma(p+1)$ times the dimension $k-1$ integral with power $p+1$.

### 4.1. Integrable localization

Write $T=S_0-xI$ and $Z=\sqrt{nh}\,T$. We bound the absolute integrand after removing $\prod Q_B(d_i)$ and including $e^{-n\operatorname{Tr} T/t}$. Let
$C_0=I\otimes B-D\otimes I$. Applying the positive block determinant inequality to the doubled matrix times its adjoint yields

$$
|\mathcal D|^2\le
\det(C_0C_0^*+S_0\otimes I)
\det(C_0^*C_0+V^* S_0 V\otimes I).
$$

Each factor at $T=0$ is $\prod Q_B(d_i)$. In the log of either determinant, the linear term differs from $(n/t)\operatorname{Tr} T$ by $o(\|Z\|_{\rm HS})$ by (8). For the first factor let $M=C_0C_0^*+xI$. Along $M+sT\otimes I$, $0\le s\le1$, the negative second derivative is

$$
\operatorname{Tr}\big[(M+sT\otimes I)^{-1}(T\otimes I)
(M+sT\otimes I)^{-1}(T\otimes I)\big].
$$

For $s\|T\|\le x/2$ this is at least $cnh\|T\|_{\rm HS}^2$. Indeed the inverse dominates a constant times $I_k\otimes J_{B,0}$ by shifted comparability in (8). The quadratic expression $\operatorname{Tr} P_0 H_0 P_0 H_0$ increases in positive $P_0$ for Hermitian $H_0$ by differentiation. The second determinant uses $R$ and $V^*TV$ in the same way. Integrating the curvature on $0\le s\le\min(1/2,x/(2\|T\|))$ and using concavity thereafter bounds the log of the absolute normalized integrand by

$$
o(1)\|Z\|_{\rm HS}
-c\min\{\|Z\|_{\rm HS}^2,\ x\sqrt{nh}\,\|Z\|_{\rm HS}\}.
$$

Since $x\sqrt{nh}\asymp\sqrt{nt}\to\infty$, this gives a uniform integrable majorant in $Z$, with exponential decay at infinity. It also covers singular determinants by continuity.

### 4.2. Expansion on bounded sets of $Z$

Multiply the doubled matrix on the left by $\operatorname{diag}(I,V)$ and on the right by $\operatorname{diag}(V^*,I)$ on the replica indices. The two diagonal blocks become $-i S_0^{1/2}$ tensored with the site identity. The upper and lower shifts are now $D$ and $V D^* V^*$. At zero shifts the signed determinant is
$\prod_a\det(B^*B+s_a)$ with $s_a$ the eigenvalues of $S_0$. Its log relative to $Q_B(0)^k$, after subtraction of $(n/t)\operatorname{Tr} T$, equals

$$
-\tfrac12\operatorname{Tr} Z^2+o(1).
$$

Indeed (8) controls the linear and quadratic terms. The remainder is bounded by $O(\|T\|/x)$ times the absolute quadratic size, and $\|T\|/x=O((nt)^{-1/2})$ on bounded sets.

We detail why shifts do not change this radial calculation at leading order. Expand the log determinant around $S_0=xI,D=0$ using
$\log\det(I-P_0)=-\sum_{p\ge1}\operatorname{Tr}P_0^p/p$. Each word has alternating copies of $G_{B,0}$ and insertions, with replica matrices on a separate tensor factor. The three insertions are

$$
iK\otimes I_{2m},\quad D\otimes E,\quad V D^* V^*\otimes E^*,
\qquad K=S_0^{1/2}-\eta I .
$$

Their norm bounds are $a_0=O(\sqrt{t/n})$ for the first and $d_0=O(n^{-1/2})$ for the others. The series converges since $(a_0+d_0)/t=o(1)$. We estimate all mixed radial and shift terms, absorbing constants exponential in the word length into the geometric sums.

* One radial and one shift give $O(n a_0 d_0)o(t^{-1/2})=o(1)$ by (8).
* One radial and at least two shifts give $O(n a_0 d_0^2 t^{-3/2})=O((\sqrt n\,t)^{-1})$ in total. Use the Hilbert–Schmidt bounds for $GFG$ and another $G$, and the operator norm for remaining factors.
* Two or more radial insertions and at least one shift give $O(n a_0^2 d_0/t^2)=O((\sqrt n\,t)^{-1})$ using two single $G$ Hilbert–Schmidt bounds and operator norms.

Thus in the shift contribution we may set $S_0=xI$. Subtract the shift log at $V=I$, exactly $\sum_j\log(Q_B(d_j)/Q_B(0))$ using the branch from zero shifts. Every pure word of only $E$ or only $E^*$ cancels by invariance of the replica trace under conjugation. The mixed quadratic contribution is

$$
\alpha_{B,0}\operatorname{Tr}(U_0 V U_0^* V^*-U_0 U_0^*),
$$

by the trace identity defining $\alpha$ and the two cyclic orders. Each mixed cubic site trace divided by $n$ is $O(1/t)$. In fact a Wirtinger derivative of
$-\langle G_{B,d}E G_{B,d}E^*\rangle$ gives minus twice one of the two mixed words up to cyclicity. Real directional derivatives at zero are $O(1/t)$ by the relative form comparison for $\alpha$ in (8). Thus cubic terms cost $O(nd_0^3/t)=o(1)$. For length $p\ge4$ take two disjoint $GFG$ pairs and use Hilbert–Schmidt Cauchy–Schwarz, giving $O(n t^{2-p})$ per site trace. The sum costs $O(nd_0^4/t^2)=o(1)$.

This proves the desired uniform expansion on bounded sets. By Section 4.1 we can integrate it, using the Jacobian $(nh)^{-k^2/2}$ and
$\int e^{-\operatorname{Tr}Z^2/2}dZ=(2\pi)^{k/2}\pi^\ell$. This proves (16).

## 5. Assembly, unfolding and convergence

Substitute (11), (14) and (16) in (10). The uniform additive error in the angular integral is multiplied by positive determinant ratios whose expectation is controlled in (14). To display the normalizations, apart from $\pi^{-k}|\Delta(u)|^2$ and the angular integral with its additive error the prefactor in $n^{-k}\rho^{(k)}$ is asymptotic to

$$
n^{-k-\ell}
\left(\frac{n}{2\pi t^2h}\right)^{k/2}
(t^2\alpha h)^{k(k+1)/2}
\frac{(n/t)^{k^2}}{\Gamma_k(k)}
(nh)^{-k^2/2}(2\pi)^{k/2}\pi^\ell
=\frac{\alpha^{k(k+1)/2}}{\prod_{j=0}^{k-1}j!}.
$$

For distinct $u_i$, the [Harish-Chandra–Itzykson–Zuber identity, equation (2)](https://arxiv.org/pdf/1712.03995) gives

$$
\int e^{\alpha\operatorname{Tr} U_0 V U_0^* V^*}\,dV
=\frac{\prod_{j=0}^{k-1}j!}{\alpha^\ell|\Delta(u)|^2}
\det[e^{\alpha u_i\bar u_j}] .
$$

It extends to complex diagonal entries by analytic continuation in the two lists separately after clearing Vandermondes. Continuity of the integral handles coincident points. Taking $\alpha\to1$ proves (7). In particular no control of a reciprocal microscopic gap is needed.

### Controlling exceptional residual matrices

To pass to the actual unfolding density we need more than convergence in probability. At the root on $\mathcal R_n$ we claim the deterministic bound

$$
n^{-1}\rho^{(1)}_{A+Y\mid A}(z)\le C\alpha(\eta). \tag{17}
$$

Only the unshifted case $k=1$, $d_1=0$ is needed. Formula (11) for the original matrix uses only the saddle and $h\asymp t^{-3}$. Formula (16) here uses only these bounds and $\eta\asymp t$, since the rank estimates at zero shift suffice for the radial expansion, the angular exponent is zero, and the curvature proof uses no shifts. Explicitly, the change in $\langle R\rangle$ after compression is $O(1/(nt^2))=o(\sqrt{h/n})$, and the relative change in $h$ is $O(1/(nt))$. Thus (10), (11) and (16) bound the left side of (17) by
$C/(t^2 h)$ times the sphere expectation of the ratio in (12), hence by $Ct$ times that expectation.

Now $\eta^2 R\le I$ and $a R^2 a^*\le J$ by singular values, so the ratio is at most $2w^*Jw$ by Cauchy–Schwarz. The sphere expectation of $w^*Jw$ is at most $C_3\operatorname{Tr}((t/n)RJ)$. To see this, diagonalize $(t/n)R$ and use phase invariance to discard off-diagonal entries of $J$. Weighting a mean-one exponential by its value changes it to a sum of two independent such exponentials, by convolution. Thus for each diagonal term the weighted squared-norm density is the original density convolved with one further scaled exponential, times the corresponding covariance eigenvalue. By the Fourier bound and (11) the original supremum density divided by the density at one is bounded. This proves the expectation bound. Since $t^2\langle RJ\rangle\asymp\alpha$, (17) follows.

On $\mathcal R_n\setminus\mathcal G_n$ the expectation of the right side of (17) with the event indicator tends to zero by Lemma 2 and Cauchy–Schwarz. On $\mathcal R_n^c$ use a cruder estimate. In $Y$, the scalar $\gamma=n^{-1}\operatorname{Tr}Y$ is independent of $Y-\gamma I$ by Gaussian orthogonality and has variance $t/n^2$. Conditional on $A$, convolution therefore gives a continuous density bounded by $n^3/(\pi t)$. The probability of $\mathcal R_n^c$ beats this bound. Equation (7) at $k=1$ proves the claimed density limit and thus the deterministic conversion factor $\sqrt{n/\rho_n(z)}\to\sqrt{\pi}$.

### Convergence on windows

For the full process use the change of coordinates in (7) with this **unconditional** factor. On $\mathcal G_n$ the conditional factorial densities on each fixed bounded window $B_*$ converge uniformly for each fixed order to the determinants of $K$. Here we spell out the passage to total variation. The limiting determinants are between zero and one by positive semidefiniteness and unit diagonal. For $r$ ordered points in the window the Janossy density (requiring no other point there) is bracketed by the odd and even partial sums of

$$
\sum_{j\ge0}\frac{(-1)^j}{j!}
\int_{B_*^j} \rho_{\rm scaled}^{(r+j)}(\mathbf u,\mathbf y)\,d^{2j}\mathbf y ,
$$

with order zero equal to one. This follows by applying the binomial inclusion-exclusion inequalities to the remaining count after marking $r$ points, tested against nonnegative functions. Each fixed sum converges in $L^1$, and for adjacent truncations ending at $j$ the limiting $L^1$ width is at most $|B_*|^{r+j}/j!$. Hence for each $r$ the densities converge in $L^1$, including the void probability when $r=0$. Divide by $r!$ to pass to unordered configurations. The count tails are uniformly small by the first moment. This proves conditional total variation convergence uniformly on the good event, and averaging costs at most $\mathbb P(\mathcal G_n^c)=o(1)$ in addition to the uniform error. Laplace functionals of compactly supported nonnegative continuous functions now give vague convergence.

### Scope

The proof establishes an actual local eigenvalue process and the pointwise unfolding density for the exact path law. Its essential restriction is the common Gaussian variance. By (2) the largest possible $t$ in this independent additive decomposition is asymptotic to $2b e^{-b}$ for logarithmic $b$. Below the bandwidth range allowed by (1) one cannot in general retain $nt^2/\sqrt{\log n}\to\infty$. This limitation gives no evidence for a different limiting process there. In particular the argument gives no Poisson theorem.
