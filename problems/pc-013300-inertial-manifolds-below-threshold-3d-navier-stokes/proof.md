# Quantitative spatial averaging below the combined threshold on the cubic three-torus

**PC-013300 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Main results

Use normalized Haar measure on the torus of period $2\pi$, real mean-zero solenoidal fields, the Leray projection $\mathbb P$, $A=-\Delta$, and the norms
$\|v\|_s^2=\sum_{k\ne0}|k|^{2s}|v_k|^2$ of $H^s$. Write $H=H^0$. Put

$$
 b=1+\gamma,\quad R=(1+aA)^{-\delta},\quad
 B(u,v)=\mathbb P(u\cdot\nabla)Rv,\qquad
 u_t+A^bu+B(u,u)=f. \tag{1}
$$

Here $a>0,\ f\in H$ is constant in time. A different cubic period $\ell$ reduces to this one. For $\kappa=2\pi/\ell$, use $y=\kappa x,\ s=\kappa^{2b}t,\ v=\kappa^{1-2b}u$, replacing $a,f$ by $a\kappa^2,\kappa^{1-4b} f$ in the new coordinates.

Throughout the pure power result assume

$$
 \gamma,\delta>0,\qquad \epsilon=\tfrac12-\gamma-\delta>0,\qquad
 d=2\gamma+\delta-\tfrac12=\gamma-\epsilon\ge0.
$$

The letter $\epsilon$ measures the deficit in the question. All logarithms without subscript are natural.

**Theorem 1.** Choose any $K\ge\max(1,\sqrt{1+a},a^{-1/2})$ and $F\ge\max(1,\|f\|_{-2\gamma})$. Define

$$
\begin{aligned}
 G&=2^{25} K^4 F^2,\\
 M&=2^6 KF\min\{2^{2G},\ G^{(2+\delta)/(2d)}\},\\
 T&=\lceil(2^{24} K M)^2\rceil,\qquad L=\lceil\log_2(2T)\rceil.
\end{aligned} \tag{2}
$$

Omit the second entry of the minimum when $d=0$. One may increase $M$ or the integer $T$ at the respective step. A sufficient condition for an affirmative answer to the card is

$$
                    2^{17} T L^3\,\epsilon \le 1. \tag{3}
$$

More precisely there is an integer $N$ with
$(100T)^8\le N\le 2^{2^{17} T L^3}$. A dissipative preparation on $H$, identical to (1) on a compact positively invariant absorbing set of (1), has an invariant Lipschitz graph over the modes $|k|^2\le N$. Every prepared trajectory is tracked by one on the graph with error at time $t\ge0$ at most twice the initial error times $\exp(-(N+1/2)^bt)$. The conjugacy on the absorbing set is the identity.

**Scope.** The following consequences emphasize the quantifiers.

* Given any finite $H$-forcing bound, (3) gives a uniform positive interval of deficits, even allowing $\gamma$ to vary. Use $F$ equal to the bound enlarged to at least one and the first entry in (2). This includes a segment $\gamma=\epsilon,\ \delta=1/2-2\epsilon$ on the uniqueness boundary. At a fixed $\gamma\in(0,1/2)$ one also restricts $\epsilon\le\gamma,\ \epsilon<1/2-\gamma$.
* For $d\ge d_0>0$ one can take $M=2^6 KF G^{5/(4d_0)}$. Thus for fixed $a,d_0$ the sufficient width is at least $c(a,d_0) F^{-2-5/d_0}(1+\log F)^{-3}$. Only the negative Sobolev norm in (2) has to be bounded. For example, fixed admissible exponents satisfying (3) permit unbounded $H$-norms by concentrating forces at high frequencies.
* Another consequence, proved in section 8 below, covers arbitrary $H$ forcing for a **different** filter with logarithmic loss at the combined threshold. Section 9 gives a necessary arithmetic condition for a class of cone proofs in the pure power problem.

The bound is very conservative. We do not obtain the quantifier “every force for every fixed positive deficit” in the question. Proposition 2 shows that even this narrow strip includes dynamics with a linearly unstable equilibrium.

### Relation to previous work

The [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013300/) refers to [Inertial manifolds via spatial averaging revisited](https://arxiv.org/pdf/2006.15663), especially Definitions 3.1 and 5.3, Proposition 6.1 and section 7.3. That paper treats the combined equality and distinguishes it from the uniqueness threshold. Its fixed-width, fixed-shift separation statement alone gives no bound on the cost of the cut as both parameters vary. [The two-dimensional hyperviscous work](https://arxiv.org/abs/2401.14642) uses sparse annuli. The public [PC-13299 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/4223) and its [pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/a52c9abd59b16390989ce7336259232767f804dd/pc-13299-filtered-graph/proof.md) are important antecedents for pairing input and output divisors, trajectory contraction and a shear test in two dimensions. These are credited as methods, without assuming that submission as a theorem.

For comparison, [arXiv:1910.05939](https://arxiv.org/pdf/1910.05939) considers the unfiltered three-dimensional exponent $5/4$. The fixed shift radius in its Proposition 5.10 does not give the simultaneous product estimate used below. We do not rely on its conclusions. There is a basic difficulty in using the combined-threshold argument below threshold. For $U=e_2\cos x_1,\ v=e_3 e^{inx_2}$, one has $B(v,U)=0$, while $A^{-\gamma}B(U,v)$ has norm

$$
 2^{-1/2} n(1+an^2)^{-\delta}(n^2+1)^{-\gamma}
 \asymp n^{2\epsilon}.
$$

Real and imaginary parts give the same growth ratio. Thus even the linearization after applying $A^{-\gamma}$ is unbounded on $H$ at this smooth state whenever the preparation preserves these derivatives.

Our central estimate in three dimensions is a weighted row bound $O(T^{-1})$ for **squared** coefficients at a cut costing $O(T\log^3(2T))$ bits. We exclude a product of *three* integers, including the squared shift, by a congruence for the Gram determinant. A planar sublevel estimate removes a possible extra logarithm in summing the rows. Projection in a bounded metric depending on the cut permits using exactly two Sobolev derivatives on the absorbing set. We supply the arithmetic and dynamical arguments below. The proof works at one finite cut where $N^\epsilon$ is still small. For a fixed forcing bound the result gives a positive width without taking the limit of $N^\epsilon$ at fixed $\epsilon>0$.

## 2. Bounds for the original equation

Set

$$
 r=1-2\delta,\quad z=b-r=\gamma+2\delta,\quad
 h=b-\delta,\qquad h_0=3/2-z=h-d.
$$

Then $0<r<1,\ 1/4\le z\le1,\ 1/2\le h_0\le5/4,\ h_0\le h\le b$. Indeed $2\gamma+\delta\ge1/2$ implies $2z\ge1/2$, and $\gamma+\delta<1/2$ gives the upper bound. The filter lies between $K^{-1}|k|^{-2\delta}$ and $K|k|^{-2\delta}$ in each mode. For $k=p+q$ and $u_p\perp p$,

$$
 |u_p\cdot q| R_q
 \le K|u_p|\min(|k|,|q|)|q|^{-2\delta}
 \le K|u_p||k|^r. \tag{4}
$$

All zero coefficients of mean-zero inputs are set to zero.

We record the estimate

$$
 \|x*y\|_{\ell^2}\le 2^8\|x\|_z\|y\|_{3/2-z} \tag{5}
$$

for scalar sequences vanishing at zero, using the same weighted sequence norms. On $2^j\le |k|<2^{j+1}$ the $\ell^1$ norm is at most $12\cdot 2^{3j/2}$ times the $\ell^2$ norm, by cube counting. For input shells $i\le j$, Young's inequality gives the factor $12\cdot 2^{-(3/2-z)(j-i)}$ times the two weighted shell norms. Sum at fixed $j-i$ by Cauchy–Schwarz. In the reversed ordering the exponent is $z$. The total constant is at most $24/(1-2^{-1/4})<2^8$.

For $s=0,2$ these inequalities give

$$
 \|B(u,u)\|_{s-b}\le 2^{11} K\|u\|_{h_0}\|u\|_s. \tag{6}
$$

For $s=0$ test the convolution against $|k|^{-z}$ times a unit sequence off zero and apply (5) to this test factor and either input, reflecting indices as needed. This also gives the bilinear bound with **either** input carrying $h_0$ and the other in $H$. For $s=2$ split $|k|^{2-z}\le4(|p|^{2-z}+|q|^{2-z})$ and use (5) with the differentiated input carrying $z$.

Use spherical Fourier Galerkin approximations, projecting initial data and forcing as well. The test $Ru$ cancels the transport term. With $E=(u,Ru),\ E_b=(A^bu,Ru)$ we have

$$
 E'+E_b\le K\|f\|_{-b-\delta}^2\le KF^2,\qquad E_b\ge E.
$$

Thus after a time uniform on bounded initial sets,

$$
 \|u(t)\|_{-\delta}^2\le 2K^2F^2,\qquad
 \int_t^{t+1}\|u\|_h^2\le3K^2F^2. \tag{7}
$$

On bounded time intervals starting at zero there are analogous finite bounds depending on the initial bound. Put $w=A^{-b}f$ with the same projection, so $\|w\|_2\le F$, and let $v=u-w$. The $H^s$ tests of its equation, using (6) and Young's inequality, yield

$$
 Y_s'+\|v\|_{s+b}^2\le g Y_s,\qquad
 Y_s=\|v\|_s^2+F^2,\qquad g=2^{23}K^2\|u\|_{h_0}^2. \tag{8}
$$

In particular $Y_0$ is bounded on finite intervals and $u\in L^2_{\rm loc}H^b$ uniformly. On any late interval of length $\tau\le1$, interpolation between $-\delta$ and $h$ with low weight $d/b$, followed by Hölder in time, gives $\int g\le G\tau^{d/b}$.

Here is the smoothing step without a bound on initial $Y_2$. Let $p=b/(2+\delta)\in[2/5,3/4]$, $Z=Y_2/(3KF)^2$. On the late interval $\|v\|_{-\delta}\le3KF$, so interpolation gives

$$
 Z'+(Z-1)_+^{1+p}\le g Z.
$$

Multiplying by $e^{-I}$, where $I$ integrates $g$ from the left endpoint, gives $W=e^{-I}Z$ satisfying $W'\le-(W-1)_+^{1+p}$. At the right endpoint,

$$
 Z\le e^{G\tau^{d/b}}\big[1+(p\tau)^{-1/p}\big]
 \le 16 e^{G\tau^{d/b}}\tau^{-1/p}.
$$

Taking $\tau=1$ or, for $d>0$, $\tau=G^{-b/d}$, and adding $w$ proves $\|u\|_2\le M$ eventually. Indeed the two bounds are $F+12KF e^{G/2}$ and $F+12KF e^{1/2} G^{(2+\delta)/(2d)}$. The same comparison on an initial interval with an enlarged $3KF$ and the initial finite integral bound gives smoothing at every positive time.

For clarity, passage to the flow uses the $s=0$ estimate of (6) to bound $u_t$ in $L^2_{\rm loc}H^{-b}$. The $H^b$ space-time bound controls the high-mode tails in $L^2_{\rm loc}H$, and the time derivative bound gives compactness of each finite set of modes. Strong $L^2_{\rm loc}H$ convergence suffices in (4) for every fixed output mode by Cauchy–Schwarz. This gives a solution in $C([0,\infty),H)$ by the Hilbert triple energy identity for $H^b,H,H^{-b}$, with the prescribed initial trace. The pointwise bounds pass by finite-mode convergence. The bilinear $s=0$ bound applied to differences gives a Gronwall coefficient $C K^2(\|u_1\|_{h_0}^2+\|u_2\|_{h_0}^2)$ in the $H$ energy inequality. It is integrable, giving uniqueness and continuous dependence.

Let $D_M=\{u:\|u\|_2\le M\}$. For the original flow $S_0$ choose $t_*$ so $S_0(t)D_M\subset D_M$ for $t\ge t_*$. The $H$-closure of $\bigcup_{t\ge t_*}S_0(t)D_M$ is compact, positively invariant and absorbing, contained in $D_M$. Indeed $D_M$ is compact in $H$ and absorbs every bounded set, and invariance follows by continuity.

## 3. A cut with simultaneous product separation

For **every** integer $T\ge2$, put $L=\lceil\log_2(2T)\rceil$. We prove that there is an integer

$$
 (100T)^8\le N\le 2^{2^{17} T L^3}
$$

such that, with $d_k=|2(|k|^2-N)-1|$,

$$
             |k-l|^2 d_k d_l>T \qquad(k\ne l\in\mathbb Z^3). \tag{9}
$$

Here and below $d_k$ is a positive odd integer. We give the size proof explicitly to avoid an unspecified least-prime constant.

### 3.1. An elementary supply of primes

Given $m\ge1$, at most $J$ forbidden primes, and $X=J+2$, there is an odd prime $p\le8m X^{522}$ outside the list with Legendre symbol $(-m/p)=-1$. We show that some $8mn-1,\ 1\le n\le X^{522}$, avoids the list. For such an integer the Jacobi symbol $(-m/(8mn-1))$ is $-1$ by quadratic reciprocity. Indeed $-1$ contributes $-1$, $2$ contributes $+1$, and for each odd prime dividing $m$ the sign from reciprocity cancels the symbol of $-1$ modulo that prime. A prime factor of the required type follows.

Discard forbidden primes dividing $8m$, and sort the rest $p_1<\cdots<p_s$. Each excludes one residue of $n$. For $j\ge2$, $p_j\ge j\log j/8$. To see this, the primes in $(2^{i-1},2^i]$ divide $\binom{2^i}{2^{i-1}}$, so $\sum_{p\le x}\log p\le4x\log2$ by summing to the next power of two. Splitting at $\sqrt x$ gives $\pi(x)\le8x/\log x$ for $x\ge2$, as required.

Keep the first exclusion exactly, if present. Group the other indices by

$$
 X^{2^{-i-1}}< j\le X^{2^{-i}},\qquad i=0,1,\ldots
$$

using only nonempty groups. In each group $\sum 1/p_j\le16$. In fact for first index $j_0$ the last is at most $j_0^2$, and the integral bound for $\sum 1/(j\log j)$ is $1/(2\log2)+\log2<2$.

In group $i$ let $U_i,V_i$ be inclusion-exclusion for avoiding the residues truncated through even order $r_i=256+2i$ and odd order $r_i-1$, respectively. The actual indicator $I_i$ satisfies $V_i\le I_i\le U_i$, by the alternating binomial identity. Thus a lower bound on the product of indicators is

$$
             \prod_i U_i-\sum_i(U_i-V_i)\prod_{j\ne i}U_j. \tag{10}
$$

This follows by telescoping with $0\le I_i\le U_i$. Multiply by the exact first indicator.

In the independent uniform residue model the mean of $U_i$ is at least $\prod(1-1/p_j)\ge e^{-32}>2^{-64}$ within the group, by $\log(1-x)\ge-2x$ for $0\le x\le1/2$. The mean of $U_i-V_i$ is at most $16^{r_i}/r_i!\le(16e/r_i)^{r_i}\le4^{-r_i}$. Hence the sum of their relative errors is less than $1/2$. By independence (10) with the first indicator has mean at least $\tfrac12\prod_{j\le s}(1-1/p_j)\ge1/(2X)$, using $p_j\ge j+1$.

A group of size $n_i$ contributes at most $(n_i+1)^{r_i}$ monomials in each product, by encoding sorted subsets padded with zeros. Since $n_i+1\le X^{2^{-i}}$ and $\sum_{i\ge0}r_i 2^{-i}=516$, even counting multiplicities, the whole lower bound uses at most $2(1+s)X^{516}\le X^{518}$ signed monomials. On $1\le n\le X^{522}$ each monomial has count differing by at most one from interval length times independent mean, by the Chinese remainder theorem. The lower bound for the count is positive since $X^{522}/(2X)>X^{518}$. This proves the supply assertion.

### 3.2. The determinant congruences

List triples $(m,i,j)$ with $m\ge1,\ i,j\in\mathbb Z,\ m|2i-1||2j-1|\le T$. Their number $J$ is at most

$$
 4T(1+\log T)^2\le16T L^2
$$

by summing over positive divisors' sizes (each positive odd value has two preimages). For each triple choose a fresh prime from section 3.1 with $X=J+2$. Impose the single residue on $N$ modulo $p^2$

$$
            4m(N+i)-(j-i-m)^2\equiv p\pmod{p^2}. \tag{11}
$$

The coefficient $4m$ is invertible. If $l=k+h$, $|h|^2=m,\ |k|^2=N+i,\ |l|^2=N+j$, the left side is $4(m|k|^2-(k\cdot h)^2)$. Over $\mathbb F_p$ the plane $h^\perp$ has determinant square class $1/m$, by appending $h$ to a basis. It is anisotropic since $-m$ is a nonsquare (diagonalize the binary form). Reduction of (11) modulo $p$ would force $k-(k\cdot h)h/m=0\bmod p$. Then all components of $k\times h$ vanish modulo $p$, so the determinant is divisible by $p^2$, contradicting (11). This proves (9).

Take the first simultaneous solution at least $(100T)^8$. It is less than that number plus the product of the $p^2$. Since $X\le 2^{6L}$ (use $T\le2^{L-1}$ and $L\le2^{L-1}$), each $p\le 2^{3200L}$. Thus the product has binary logarithm at most $102400 T L^3$, and the asserted bound on $N$ follows.

## 4. The weighted row bound

For $N$ as above set

$$
 c_k=\min(d_k,N).
$$

We claim that

$$
 \sup_k \sum_{l\ne k}
 \frac{1}{|l-k|^4 c_k c_l}\ \le\ \frac{2^{30}}{T}. \tag{12}
$$

All lattice sums in this section may include the origin, which only enlarges the bounds.

The terms with $|h|=|l-k|>T$ cost at most $250/T$, by dyadic cube counting, at most $125 R_0^3$ points for $R_0\le|h|<2R_0,\ R_0\ge1$. Terms with either $d_k>T$ or $d_l>T$ cost at most another $250/T$. In what remains, fix $k$, put $A_0=d_k\le T$, and observe that all remaining $h$ lie in a single plane through zero. Indeed $|k\cdot h|\le(T+T^2)/2\le T^2$. Three independent such $h$'s would give $|k|\le3T^4$ by the cross-product formula for the inverse matrix and the integer determinant bound. This contradicts $|k|^2\ge N-T$. If the span has dimension less than two, take any containing plane.

Write $v$ for the projection of $k$ on this plane, $V=|v|$, and define on the plane

$$
 P(x)=2(|k|^2-N)-1+4v\cdot x+2|x|^2 .
$$

Then $d_l=|P(h)|$. For $R_0=1,2,4,\ldots$, restrict to $R_0\le |h|<2R_0$ and set

$$
 H_0=\max(A_0,R_0^2,V R_0),\qquad D_0=\frac{T}{4A_0 R_0^2}.
$$

We have $D_0<d_l\le17H_0$ by (9) and the triangle inequality. We need the count, for any $Y>0$,

$$
 \#\{h\text{ in the planar annulus}: |P(h)|\le Y\}
 \ \le\ 2^{16} R_0^2
 \left(\min(1,Y/H_0)+1/R_0\right), \tag{13}
$$

where $h$ ranges over integer points in that plane.

Place disjoint planar disks of radius $1/3$ at the points. They lie in $|x|\le3R_0$, where $|\nabla P|\le16H_0/R_0$, so they are contained in the sublevel set for $Y'=Y+6H_0/R_0$. The full disk already bounds the count by $81 R_0^2$. For the finer bound consider the following cases.

* If $A_0\ge64\max(R_0^2,VR_0)$, then $|P|\ge H_0/2$ there.
* Otherwise, if $V\le6R_0$, then $H_0\le384R_0^2$. Completing the square, the full planar sublevel set has area at most $\pi Y'$, since the allowable interval for $|x+v|^2$ has length at most $Y'$.
* In the remaining case the derivative along $v/V$ is at least $2V$ on the disk. Slicing gives area at most $6R_0Y'/V$, and $H_0\le64VR_0$.

Dividing by $\pi/9$ proves (13) with room to spare. This argument works even for a plane with no rank-two lattice.

Group $d_l$ into $[2^jD_0,2^{j+1}D_0)$, $j\ge0$. By (13) and $\min(1,x)\le\sqrt x$, the sum of $1/d_l$ on the annulus is at most

$$
 \frac{2^{19}R_0^2}{D_0}\left(\sqrt{D_0/H_0}+1/R_0\right).
$$

Indeed the geometric coefficients are $\sqrt2/(1-2^{-1/2})<8$ and $2$. Divide by $A_0 R_0^4$ for the row contribution. Only annuli with $D_0/H_0\le17$ contribute. At each doubling this ratio decreases at least fourfold. Thus the row over these annuli costs at most $2^{21}(2\sqrt{17}+2)/T$. With the discarded tails this proves (12).

For a scalar sequence $x_0=0,\ \|x\|_2<\infty$ (the subscript is the Sobolev exponent), the matrix

$$
                \frac{|x_{k-l}|}{\sqrt{c_k c_l}}
$$

has $\ell^2$ operator norm at most $2^{15}\|x\|_2/\sqrt T$. Cauchy–Schwarz and (12) bound both row and column sums by that quantity, so the claim follows by the Schur test. The planar count is useful because direct summation after applying (9) would leave a divergent sum of inverse squared distances.

## 5. A preparation adapted to the cut

Let $\lambda_k=|k|^2,\ \theta=(N+1/2)^b,\ D_k=|\lambda_k^b-\theta|$, writing $D,c$ also for diagonal operators. Two elementary scalar bounds are

$$
 D_k\ge \tfrac12 N^\gamma d_k,\qquad
 \frac{|k|^r}{\sqrt{D_k}}\le
       \frac{2 N^{\gamma/2+\epsilon}}{\sqrt{c_k}}. \tag{14}
$$

The first uses $|x^b-y^b|\ge |x-y|\max(x,y)^{b-1}$ for $b\ge1$. For the second, when $\lambda_k\le2N$, use the first inequality and $r/2=\gamma+\epsilon$. When $\lambda_k>2N$, $D_k\ge\lambda_k^b/4$ and $(r-b)/2=\gamma/2+\epsilon-1/2<0$. The cap in $c$ is important here.

Project $u\in H$ onto $D_M$ in the Hilbert norm $\|\sqrt c\,\cdot\|_0$, denoting the projection by $W$. This closed convex projection is defined everywhere because $1\le c_k\le N$ and the ball is closed in $H$. In particular

$$
 \|\sqrt c(Wu-Wv)\|_0\le\|\sqrt c(u-v)\|_0,\qquad
 \|Wu\|_2\le M.
$$

Thus it is Lipschitz in $H$ even though its ordinary Lipschitz bound may grow with $N$. It fixes the whole absorbing set. Use the prepared equation

$$
             u_t+A^bu=\mathcal F(u):= f-B(Wu,Wu). \tag{15}
$$

By (4), convolution and $\sum |(Wu)_k|\le\sqrt{250}\,M$, the right side is bounded and globally Lipschitz from $H$ to $H^{-r}$. For the difference use the convolution of $y=|(Wu-Wv)_k|$ with $x=|(Wu)_k|+|(Wv)_k|$, multiplied at output $k$ by $K|k|^r$. This works for both orders of the inputs. Since $r<b$, (15) has a dissipative continuous semiflow on $H$. In detail, the semigroup norm from $H^{-r}$ to $H$ is bounded by $C t^{-r/(2b)}e^{-t/2}$, giving local contraction and global continuation by boundedness of $\mathcal F$, as well as an absorbing ball. Local $L^2$ in time with values in $H^b$ follows by the $H$ energy test against this bounded $H^{-b}$ forcing, first on finite mode projections of the linear inhomogeneous equation.

Using (14) at the output, inserting $\sqrt c$ at the input, and applying the matrix bound of section 4 with $\|x\|_2\le2M$ gives

$$
\begin{aligned}
 \|D^{-1/2}(\mathcal F(u)-\mathcal F(v))\|_0
 &\le 2 K N^{\gamma/2+\epsilon}
            \frac{2^{16} M}{\sqrt T}\|\sqrt c(Wu-Wv)\|_0\\
 &\le q\|D^{1/2}(u-v)\|_0,\qquad
 q=2^{18} K M N^\epsilon/\sqrt T .
\end{aligned} \tag{16}
$$

Here $u-v\in H^b$ suffices. By (3) and section 3 we have $N^\epsilon\le2$, so $q\le1/32$. In fact the rest only needs $q\le1/2$. All norms involving $D^{\pm1/2}$ are equivalent for this fixed cut to $H^{\pm b}$ norms, respectively. Projection in the capped metric avoids requiring a derivative of the projection or commutation with Fourier projectors.

## 6. The graph and tracking

We include the trajectory argument to specify exactly which evolution and norm have tracking. Let $P_-$ project onto $\lambda_k\le N$ and $P_+=1-P_-$. For an interval $I$ let the trajectory and source norms be

$$
 \|u\|_{\mathcal X(I)}=\|D^{1/2} e^{\theta t} u\|_{L^2(I;H)},\qquad
 \|g\|_{\mathcal Y(I)}=\|D^{-1/2} e^{\theta t} g\|_{L^2(I;H)}.
$$

After weighting by $e^{\theta t}$ the linear equation becomes $y'+(A^b-\theta)y=e^{\theta t}g$. On the whole line its inverse $\mathcal K$ in the original variables integrates each high mode from $-\infty$ to $t$ and each low mode with minus sign from $t$ to $+\infty$, with kernel $e^{-D_k|t-s|}$ in weighted variables. For $g\in\mathcal Y$,

$$
 \|\mathcal K g\|_{\mathcal X}\le\|g\|_{\mathcal Y},\qquad
 \sup_t e^{\theta t}\|(\mathcal K g)(t)\|_0\le
                       \|g\|_{\mathcal Y}/\sqrt2. \tag{17}
$$

These follow mode by mode by the one-sided kernel's $L^1$ and $L^2$ norms $1/D_k$ and $1/\sqrt{2D_k}$. Traces are continuous by finite-mode approximation. No homogeneous solution other than zero has finite whole-line norm.

On the past half-line apply (17) with sources extended by zero to positive times. The low trace is then zero. Add $e^{-A^bt}p$ for any prescribed low trace $p$. This term has past $\mathcal X$ norm $\|p\|_0/\sqrt2$. Substituting $\mathcal F(u)$ in the source now gives a contraction by (16), since $\mathcal F(0)$ has finite past source norm. The resulting past $u_p$ is unique among finite-norm past solutions with that low trace, by the homogeneous mode formulas. The formulas imply the mild equation on every compact interval, and conversely apply to any such finite-norm mild solution. The graph function $\Phi(p)=P_+u_p(0)$ has Lipschitz constant at most $q/[2(1-q)]$ by (16)–(17). Translation of a past and finite forward extension preserve the finite past norm, by local energy regularity. Thus the graph is invariant with equality at every positive time. Its low-mode dynamics have a globally Lipschitz vector field by (15) and finite rank.

For a prepared trajectory $u(t),\ t\ge0$, seek $z$ on both half-lines with jump $z(0+)-z(0-)=-u(0)$ and source

$$
 g_z(t)=
 \begin{cases}
 \mathcal F(z(t)),&t<0,\\
 \mathcal F(u(t)+z(t))-\mathcal F(u(t)),&t>0 .
 \end{cases}
$$

Use $z=\mathcal K g_z+J$, where $J(t)=e^{-A^bt}P_-u(0)$ for $t<0$ and $-e^{-A^bt}P_+u(0)$ for $t>0$. This has the desired jump and $\|J\|_{\mathcal X}=\|u(0)\|_0/\sqrt2$. The source at zero is admissible and (16) gives contraction again. Pasting $z$ on the past to $u+z$ on the future yields a continuous graph trajectory $\bar u$.

For the sharp dependence on initial error, on the positive half-line represent $z$ by (17) using only the future source extended by zero, plus $e^{-A^bt}P_+ z(0+)$. The low solution is fixed by future integrability. Consequently

$$
 \|z\|_{\mathcal X(0,\infty)}\le
 \frac{\|z(0+)\|_0}{\sqrt2(1-q)},\qquad
 \sup_{t\ge0}e^{\theta t}\|\bar u(t)-u(t)\|_0
 \le \left(1+\frac{q}{2(1-q)}\right)\|z(0+)\|_0 .
$$

This proves the claimed bound. Every bounded complete prepared trajectory has finite past norm by the uniform local energy estimate and hence lies on the graph. By uniqueness, (15) agrees with the original flow on the invariant absorbing set of section 2. This completes Theorem 1.

## 7. A nontrivial example in the strip

**Proposition 2.** Take $a=1$, $U=64 e_2\cos(2x_1)$ and $f=4^b U$, where $e_j$ are the coordinate vectors. For every pair of exponents of Theorem 1 satisfying (3) with $K=2,F=256$, the graph contains $U$ and a bounded complete trajectory through a different point. In fact $U$ has an exponentially growing linear mode throughout the card range. Here $\|f\|_{-2\gamma}=4\cdot64/\sqrt2$.

**Proof.** The shear is stationary. We give the instability argument to show why the size condition on the deficit is compatible with unstable dynamics. Use two-dimensional perturbations in the three-dimensional space. In the complexified linearization of (1) at $U$, take modes $k_n=(2n,1,0)$, with coefficient $(-1,2n,0)\psi_n$. Put $\lambda_n=1+4n^2$, $\rho(x)=(1+x)^{-\delta}$, $t_0=32$. Only neighbors interact. From $n$ to $m=n+\sigma,\ \sigma=\pm1$, the evolution matrix entry is $-i t_0 C_{mn}$, with

$$
 C_{mn}=\frac{(1+4mn)\rho(\lambda_n)-4\sigma m\,\rho(4)}
                  {\lambda_m}.
$$

Indeed $U\cdot\nabla$ differentiates the second coordinate, and the first component of the perturbation differentiates $RU$ in the other transport term. Projecting onto $(-1,2m,0)$ gives the displayed formula. The diagonal is $-\lambda_n^b$. The coefficients are unchanged under simultaneous index negation, so use even amplitudes and truncate symmetrically at index $J\ge2$.

We have $C_{10}<0<C_{01}$, and all coefficients linking positive neighbors are positive. For the outward link $n\to n+1,\ n\ge1$, use

$$
 \rho(\lambda_n)/\rho(4)\ge 2/\sqrt{1+4n^2},\qquad
 \left(n+\frac{1}{4(n+1)}\right)^2> n^2+\frac14 .
$$

The first follows from $5/(2+4n^2)\ge4/(1+4n^2)$ and $\delta\le1/2$, and the second from $n/(2(n+1))\ge1/4$. Together they give $(1+4n(n+1))\rho(\lambda_n)>4(n+1)\rho(4)$. The inward link is positive directly. Define

$$
 A_*=-C_{10}C_{01}=\frac{(4\rho(4)-\rho(1))\rho(5)}5,
 \qquad B_*=C_{12}C_{21}.
$$

Then $2A_*>3/25$ by $4/\sqrt5>7/4,\ 1/\sqrt6>2/5$, and $B_*\le(9/17)(17/5)=9/5$.

For real $s\ge0$, eliminate the positive tail by setting

$$
 E_J=s+\lambda_J^b,\qquad
 E_n=s+\lambda_n^b+t_0^2 C_{n,n+1}C_{n+1,n}/E_{n+1},
       \quad n=J-1,\ldots,1 .
$$

All denominators are positive. Substitution in row zero gives the eigenvalue equation $(s+1)E_1=2t_0^2 A_*$, the factor two coming from the two sides. For $s=1/100$,

$$
 (1+s)E_1\le (1+s)(s+12+t_0^2(9/5)/17)<t_0^2(3/25).
$$

We used $5^b<12$ and $17^b\ge17$. Thus there is a real root greater than $1/100$, uniformly bounded above since $E_1\ge s+1$.

Normalize each eigenvector in $H$. Testing the truncated eigenvalue equation by the eigenvector, (4) bounds the transport terms in $H^{-r}$ by a fixed constant, since $U$ is finitely supported. It follows that $\|v_J\|_b^2\le C\|v_J\|_b$. Compactness in $H$ and passage in each row give a nonzero eigenvector with positive eigenvalue $s$. It is smooth since the two shifts have bounded coefficients in normalized polarizations and the diagonal grows like $|n|^{2b}$, so the equation bootstraps any Sobolev order. Taking a nonzero real part after multiplication by a phase gives the real mode.

Here are details connecting this mode to the nonlinear graph. Near $U$, the original time-one map translated to the origin is $L_1 v+O(\|v\|_2^2)$ on $H^2$, where $L_1$ is the linearized time-one map. Indeed (4) and the convolution algebra estimate for $H^2$ give $\|B(x,y)\|_{2-r}\le C\|x\|_2\|y\|_2$ (split the square weight and use $\ell^1$ on the undifferentiated input). In the mild equation the kernel is $C(t-s)^{-r/(2b)}$. On short intervals its integral times the linear coefficient bound is less than $1/2$. Taking the supremum norm and absorbing the linear terms first gives $O(\|v\|_2)$ for sufficiently small perturbations by continuity, then $O(\|v\|_2^2)$ for the remainder. Finitely many iterations cover one unit. The linearized map gains any $0<\eta<2b-r$ at time one by the same convolution integral with exponent $(r+\eta)/(2b)$, so is compact. The same argument for the nonlinear perturbation gives precompact time-one images of a small closed $H^2$ ball.

Since $L_1$ has eigenvalue $e^s>1$, split by a circle of radius greater than one and below $e^s$ avoiding the spectrum, into an outer nonzero finite-dimensional space and the inner complement. By the spectral radius formula we can choose equivalent norms so the outer minimum expansion $\mu>1$ exceeds the inner operator bound $\nu_0$. Indeed use the inverse on the outer space, and for any operator $C$ with spectral radius below $a_0$ use $\sup_{n\ge0}a_0^{-n}\|C^n x\|$. These splittings respect the real space. In the maximum of the two norms, the cone of inner norm at most outer norm is preserved while inside a sufficiently small ball, since the remainder has relative size less than $\min(\mu-1,(\mu-\nu_0)/2)$. The outer norm grows by a fixed factor greater than one there.

Start with nonzero outer data tending to zero and stop at the first integer exit from this ball. Exit times tend to infinity by continuity. At exit and at every fixed number of steps before exit, precompactness just established gives a diagonal subsequence converging in $H^2$. The limiting backward sequence lies on a single orbit by continuity, with its exit point different from $U$. Filling the intervals and continuing forward gives a bounded complete $H$ trajectory by the short-time bounds and dissipativity. Every such original trajectory belongs to the absorbing set at every time, by applying absorption to its bounded range arbitrarily far back. Thus it is also a complete prepared trajectory, proving the assertion. $\square$

## 8. A logarithmic extension at fixed forcing of any size

**Theorem 3.** Fix $0<\gamma<1/2$ and $\delta_* = 1/2-\gamma$. Replace $R$ in (1) by

$$
 R_*=(1+aA)^{-\delta_*}\,\mathcal L(A),\qquad
 \mathcal L(x)=(\log(e+x))^\alpha
              (\log\log(e^e+x))^{-\beta}.
$$

For $0<\alpha<1/2,\ \beta\in\mathbb R$, or $\alpha=1/2,\ \beta>3/2$, every $f\in H$ admits a preparation as in Theorem 1, with arbitrarily large cuts. The preparation may depend on the cut.

**Proof.** First obtain a fixed absorbing $H^2$ bound independent of any cut. Choose $0<\eta<\min(\delta_*/2,\gamma/4)$. On the spectrum, $R_*$ is bounded below by $c |k|^{-2\delta_*}$ and above by $C |k|^{-2(\delta_*-\eta)}$, since $\mathcal L$ tends to infinity and grows slower than every positive power. The energy test works unchanged with $R_*$, giving (7) up to constants with $\delta_*$ in place of $\delta$. For (4)–(6) use $\delta_*-\eta$ in the upper bound. The resulting $h_0$ is $b-\delta_*-\gamma+2\eta<b-\delta_*$. Thus the moving integral needed for (8) is bounded, and the unit interval proof of smoothing, compactness and uniqueness in section 2 applies with the energy exponent $-\delta_*$ and this smaller $h_0$. Call the resulting radius $M_*$.

For the cut estimate, retain the logarithm. The functions $x^\gamma\mathcal L(x)$ and $x^{-\delta_*}\mathcal L(x)$ are eventually increasing and decreasing respectively since $x\mathcal L'(x)/\mathcal L(x)\to0$. They are positive, so the corresponding monotonicity inequalities hold up to fixed factors for all $x\ge1$. Splitting $|q|\le|k|$ and $|q|>|k|$ in (4) gives the multiplier $C\lambda_k^\gamma\mathcal L(\lambda_k)$. As in (14),

$$
 \frac{\lambda_k^\gamma\mathcal L(\lambda_k)}{\sqrt{D_k}}
 \le \frac{C N^{\gamma/2}\mathcal L(N)}{\sqrt{c_k}} .
$$

For $\lambda_k>2N$ use eventual decrease of $x^{(\gamma-1)/2}\mathcal L(x)$, and otherwise $\mathcal L(2N)\le C\mathcal L(N)$. With the same projection onto $D_{M_*}$ the contraction factor is at most $C M_* \mathcal L(N)/\sqrt T$. Along the cuts of section 3 this is

$$
 O\left(T^{\alpha-1/2}(\log T)^{3\alpha-\beta}\right)=o(1)
$$

by eventual increase of $\mathcal L$ and the upper bound for $N$. The ordinary Lipschitz estimate uses the power upper envelope from the first paragraph. Sections 5–6 now give the claim. This distinct multiplier result does not include any fixed positive power deficit. $\square$

## 9. A limitation of spherical cones in three dimensions

Return to the unmodified powers in (1). Consider a constant real quadratic form $Q$ on trigonometric polynomials, invariant under spatial translations and strictly negative on the nonzero low space $|k|^2\le N$, strictly positive on the nonzero high space. The boundary condition of interest for the linearized evolution $v'=L_Uv$ is

$$
                 Q(v)=0\quad\Longrightarrow\quad
                 Q'(v)L_Uv\le0 . \tag{18}
$$

This includes a necessary test for the usual uniform strong cone inequality. It also tests a preparation whenever its derivative on these polynomials at $U$ agrees with the original derivative.

**Theorem 4.** Put $U=S e_2\cos x_1,\ f=U,\ S>0$, a stationary shear. For an integer $N\ge16$, let

$$
 g_N=N-\max\{y^2+z^2\le N:y,z\in\mathbb Z\}.
$$

If (18) holds then

$$
                1+g_N\ge
                \frac{S^2 N^{2\epsilon}}{18^2(1+2a)}. \tag{19}
$$

In particular for $\epsilon>1/8$ it fails for all sufficiently large $N$ for each fixed $S>0$. For $\epsilon=1/8$ and $S>36\sqrt{1+2a}$ it fails for every $N\ge16$.

**Proof.** Use maximizing $y\ge z\ge0$. Taking first $\lfloor\sqrt N\rfloor$, then the integer square root of the remainder, shows

$$
 g_N\le2\sqrt{2} N^{1/4}\le 3 N^{1/4}.
$$

In particular $y\ge\sqrt N/2$ for $N\ge16$. Set $n=\lfloor\sqrt{g_N}\rfloor,\ k=(n,y,z),\ l=(n+1,y,z)$, with squared lengths $\lambda_k\le N<\lambda_l\le2N$ and difference $2n+1$. Use a common real unit polarization $w$ parallel to $(0,-z,y)$. The term $B(v,U)$ vanishes on both modes and the Leray projection preserves $w$ on all shifts by $e_1$. Translation invariance makes different frequency pairs orthogonal for $Q$, and makes the restriction to each such polarization a multiple of the squared complex amplitude (including its conjugate). Thus on these pairs $Q=-p|v_k|^2+q|v_l|^2$ for some $p,q>0$.

Choose $v_k=w/\sqrt p,\ v_l=-i w/\sqrt q$ and their conjugates. The linearized off-diagonal entries from $k$ to $l$ and back are $-i S y R_k/2,\ -i S y R_l/2$ on the chosen polarization. All other generated modes are orthogonal to the initial ones for the form. On this null vector,

$$
 \tfrac12 Q'(v)L_Uv
 =-(\lambda_l^b-\lambda_k^b)
   +\frac{Sy}{2}\left(\sqrt{p/q}\,R_l+\sqrt{q/p}\,R_k\right).
$$

Thus (18) requires

$$
 9 N^\gamma\sqrt{1+g_N}
 \ \ge\ b(2N)^\gamma(2n+1)
 \ \ge\ \lambda_l^b-\lambda_k^b
 \ \ge\ Sy\sqrt{R_l R_k}
 \ \ge\ \frac{S N^{1/2-\delta}}{2\sqrt{1+2a}} .
$$

Squaring gives (19), and the asserted consequences follow by $1+g_N\le4N^{1/4}$. $\square$

The same necessary test applies if a fixed, possibly non-translation-invariant form of the stated low and high signs satisfies $Q'(v)L_{U_\phi}v+\omega Q(v)\le0$ for every $v$ and every phase $U_\phi=S e_2\cos(x_1+\phi)$ with a **common** scalar $\omega$. Indeed translate both the test and the base state and average the translated forms over the torus. The resulting form has the required signs, is translation invariant and satisfies (18) at $U$.

This obstruction concerns a proof method. A different splitting, a form varying with the state, or a preparation that changes the tested derivatives need not pass (18). In particular Theorem 4 does not exclude a Lipschitz manifold. Even below $1/8$, (19) would demand large one-sided gaps in sums of two squares along any unbounded sequence of successful spherical cuts for this test.

## 10. Verification scope

The argument is analytic. The companion `verify_all.py` uses integer and rational arithmetic to check finite certificates for the congruences, the planar counting bounds on example rows, the constants, a nontrivial point of the parameter strip, the unstable chain and the cone test. Its negative controls deliberately corrupt certificates or violate hypotheses and must be rejected. It supplies reproducible checks of the construction. The universal steps, including the sieve, the infinite row estimate, compactness and the trajectory argument, are proved in the text.
