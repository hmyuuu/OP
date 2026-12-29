# A seven-site obstruction to the pseudofree Euclidean lattice measure

**PC-10651 (PC-010651) · Proposed Full Solution · Negative answer for the stated lattice action**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. The question and the conclusion

The [live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010651/) specifies an additive term in a four-dimensional Euclidean lattice action. The conclusion here concerns the finite-dimensional law specified by that action. The convention is fixed explicitly in [arXiv:1101.1706v3, (44), (46)–(47)](https://arxiv.org/pdf/1101.1706v3) and [arXiv:1405.0332v2, (3)–(5), (14), (18)](https://arxiv.org/pdf/1405.0332v2). One integrates against product Lebesgue measure with weight $\exp(-I/\hbar)$, normalizing at zero source. Both the sign in the action and the integration measure matter.

**Theorem 1.** Fix $b,\hbar>0$. On every finite periodic lattice with at least three sites in each spatial direction and $0<2ba^3<1$, the zero-source partition integral is infinite. This holds for any finite real bare mass squared and any finite quartic coupling $g_0\ge0$, including the pseudofree case $g_0=0$. The divergence occurs in a bounded region when just the seven fields in one neighborhood approach zero. It is a bulk obstruction independent of distant boundary conditions.

Consequently **the answer is no**. Every proposed sequence with $a\downarrow0$ and growing physical boxes eventually lacks normalized lattice correlation functions. There is no hierarchy from this law to test for reconstruction or a nonzero higher connected function.

Sections 2–4 prove the result and specify its scope. Section 5 proves an independent result about a possible repair. It is unnecessary for Theorem 1.

## 2. The sign of the entire slice sum

Write $P$ for the ordinary lattice action. In the usual convention this is
$$
P=\frac{a^2}{2}\sum_{\langle i,j\rangle}(\phi_i-\phi_j)^2+
 a^4\sum_i\left(\frac{m_0^2}{2}\phi_i^2+g_0\phi_i^4\right)
$$
with each forward bond counted once. Local boundedness above on compact sets is all we need from $P$. On a time slice put $x_i=\phi_i$ and define
$$
\alpha=\frac{1-2ba^3}{2},\quad
N_t=\{t,t\pm e_1,t\pm e_2,t\pm e_3\},\quad
R_t=\sum_{i\in N_t}x_i^2=7Q_t,\quad
T=\prod_t (R_t/7)^{-\alpha/2}.
$$
On the open set where every $R_t>0$, put
$$
B_i=\sum_{t:\,i\in N_t}R_t^{-1},\qquad
D_i=\sum_{t:\,i\in N_t}R_t^{-2},\qquad U=T^{-1}\Delta_x T .
$$
The two derivatives of $\log T$ in direction $i$ are $-\alpha x_i B_i$ and $-\alpha B_i+2\alpha x_i^2D_i$. The square of the first derivative must also be included. Thus
$$
\begin{aligned}
a^6 F_i&=-\alpha B_i+2\alpha x_i^2D_i+\alpha^2 x_i^2 B_i^2,\\
U=\sum_i a^6 F_i
 &=-5\alpha\sum_t R_t^{-1}+\alpha^2\sum_i x_i^2 B_i^2 .
\end{aligned} \tag{1}
$$
Indeed $\sum_i B_i=7\sum_t R_t^{-1}$ and $\sum_i x_i^2D_i=\sum_t R_t^{-1}$. In particular the two powers of 7 from differentiating the averages cancel against those from $Q_t^{-2}$.

There are seven summands in each $B_i$. Write $t\sim i$ for $i\in N_t$. The identity $7\sum z_t^2-(\sum z_t)^2=\sum_{t<u}(z_t-z_u)^2$ gives
$$
U=-\alpha(5-7\alpha)\sum_t\frac{1}{R_t}
-\alpha^2\sum_i x_i^2
 \sum_{\substack{t<u\\t,u\sim i}}(R_t^{-1}-R_u^{-1})^2 . \tag{2}
$$
Here $<$ denotes any ordering. In the card's range $0<\alpha<1/2$ one has $5-7\alpha>3/2$. This bound is pointwise for the **sum**, without a sign assumption on each $F_i$. The first term alone gives a sharp uniform upper bound, with equality when all magnitudes are equal. For example, at $x_i=c\ne0$ the value per site is $-\alpha(5-7\alpha)/(7c^2)$, tending to $-3/(28c^2)$ at fixed $c$ as $a\downarrow0$.

## 3. A positive-volume divergence and its local form

The full zero-source mass is
$$
\mathcal Z=\int \exp\left(-P/\hbar-\frac{\hbar}{2a^2}
                   \sum_{\text{time slices}}U\right)\prod_i d\phi_i . \tag{3}
$$
Omit the null sets $R_t=0$ throughout. Choose a single neighborhood $A=N_o$ at one time, write $r=\|x_A\|_2$, and restrict all other fields to $[1,2]$. Take $0<r<1$. Every other neighborhood has a member outside $A$. Indeed distinct centers have distinct neighborhoods, since for adjacent centers one can step in a perpendicular direction from one center to find a site absent from the other's neighborhood. Thus all other denominators are bounded away from zero. On the compact closure $P\le M$ for a finite $M$, and (2) bounds the integrand below by
$$
e^{-M/\hbar}\exp(C/r^2),\qquad
 C=\frac{\hbar}{2a^2}\alpha(5-7\alpha)>0 .
$$
Integration over $A$ alone contributes at least a positive constant times
$$
\int_0^1 r^6 e^{C/r^2}\,dr
 \ \ge\ \frac{C^4}{4!}\int_0^1 r^{-2}\,dr=\infty . \tag{4}
$$
The remaining box has volume one. This proves divergence on the regular domain, with no inference from the value on a ray or a null set.

**Local version and sharp exponent range.** There is a second proof which needs no periodic summation. Take $A$ sufficiently far inside the spatial box for all terms involving $A$ to use the stated bulk stencil. In this finite collection keep all exterior variables nonzero and fixed. Factor $T=(R_o/7)^{-\alpha/2}H$ locally, retaining in $H$ only other factors relevant to the derivatives in question. Their denominators stay positive near $r=0$. For $i\in A$, $\partial_i\log H=O(|x_i|)$ because the dependence is through squares. Hence the cross term between $\nabla\log H$ and $-\alpha x_A/r^2$ is bounded, as are the second-derivative ratios of $H$. The only singular contribution to the sum is
$$
r^\alpha\Delta_{\mathbb R^7} r^{-\alpha}
 =\frac{\alpha(\alpha-5)}{r^2}. \tag{5}
$$
Derivatives outside $A$ do not hit the singular factor. All bounds are uniform in direction and for exterior fields in compact sets separated from zero. This proves (4) with a possibly different positive constant for every $0<\alpha<5$. It also excludes any infinite-volume Gibbs law with the prescribed local Lebesgue densities. Such a law would give zero probability to each coordinate being exactly zero by absolute continuity of the conditional law, so almost surely the seven-site conditional normalizer would be infinite. A distant boundary cannot repair it.

Conversely $B_i^2\ge D_i$ implies $U\ge\alpha(\alpha-5)\sum_t R_t^{-1}$ on the torus. Thus for a confining positive quartic the partition function there is finite and positive for $\alpha\le0$ or $\alpha\ge5$. At $\alpha=0$ one just has $T=1$. This gives the exact integrability range for a freely varied exponent and checks that the obstruction uses the exponent and stencil together.

## 4. What this rules out

* Bare parameters can vary arbitrarily with the cutoffs as long as they are finite at each step. A finite vacuum shift, a finite linear source, or an invertible field-strength rescaling leaves the divergence intact. Even a field variance numerator diverges, by keeping its site outside the collapsing neighborhood. A ratio of infinite integrals supplies no expectation.
* Assigning any values on $R_t=0$ leaves (4) unchanged. No locally finite positive measure can even agree off the singular set with a fixed positive multiple of (3). More generally, suppose finite positive regularizations converge as measures against continuous compactly supported tests on the regular open set to the unnormalized weight there. Their total masses must tend to infinity, by testing on compact subregions of (4) with arbitrarily large mass. After normalization every weak probability limit at fixed lattice is supported on the singular set, by the same tests. An extra limiting prescription would have to select such a law.
* A sharp-time factor $T^2$ by itself is locally integrable in the physical range. For example $Q_t\ge x_t^2/7$ gives $T^2\le 7^{\alpha n}\prod_t|x_t|^{-2\alpha}$ on a slice of $n$ sites, with $2\alpha<1$. That power-law estimate does not bound the exponential in (4).
* There is also a genuine operator distinction. For smooth $f$ compactly supported off the singular set, integration by parts gives
$$
\int (|\nabla f|^2+U|f|^2)\,dx
   =\int T^2|\nabla(f/T)|^2\,dx\ge0 .
$$
The derivative and potential here act together. The identity follows by expanding the right side and integrating the cross term. It is compatible with (4). In particular one cannot justify (3) by identifying it with a finite trace of the combined Hamiltonian. See [arXiv:1405.0332v2, (8), (15) and the discussion following (15)](https://arxiv.org/pdf/1405.0332v2).

  In fact split each slice potential equally between its two adjacent time bonds. The resulting symmetric one-step kernel is proportional to
$$
\exp\big[-c\|x-y\|^2-W(x)/2-W(y)/2\big],
\qquad W(x)=P_{\rm slice}(x)/\hbar+\hbar U(x)/(2a^2),
$$
where $c>0$ and $P_{\rm slice}$ omits temporal bonds. Apply this kernel to the indicator of $[1,2]^n$ in the $y$ variables. For $x$ in the one-slice region of (4), the output is bounded below by a positive constant times $\exp(C/(2r^2))$. Its square has infinite integral. Thus this kernel cannot represent a bounded transfer operator on $L^2(dx)$. Using an exact semigroup kernel in place of the given time bonds and pointwise action is a separate definition. The continuum properties of such a construction are left open.
* The [survey, end of §3.3](https://arxiv.org/pdf/1203.3991v2) discusses a broader pseudofree program. The result here concerns the explicit action selected by the card. An on-site repulsive inverse square, such as [arXiv:2402.10903, (2.5)](https://arxiv.org/pdf/2402.10903), has a different sign mechanism. With a one-site neighborhood the analogue of (5) has coefficient $\alpha(\alpha+1)$. No conventional four-dimensional triviality theorem or simulation is used.

This completes the answer for the action as written.

## 5. Supplement — adding a common offset before differentiating

A natural objection to (4) is that one might normalize after replacing every $Q_t$ in $T$ by $Q_t+\delta$, then let $\delta$ vanish. We give a volume-uniform answer for this specific modification under explicit conditions. In particular the order of the volume and offset limits in this result is unrestricted.

### 5.1 Statement

Use periodic boxes with each side at least three sites. Put
$$
u_i=a\phi_i/\sqrt{\hbar},\qquad
\epsilon=a^2\delta/\hbar,\quad M=a^2m_0^2,\quad G=\hbar g_0 .
$$
In these units the gradient action divided by $\hbar$ is $\tfrac12\sum_{\langle i,j\rangle}(u_i-u_j)^2$, the on-site polynomial is $M u_i^2/2+G u_i^4$, and the additional term is $\tfrac12\sum T^{-1}\Delta_u T$ with averages of $u^2$ shifted by $\epsilon$. The field-independent factor in $T$ cancels.

**Theorem 2.** Let $\epsilon\downarrow0$, $1/4\le\alpha\le1/2$, $G\ge0$. Assume that for fixed $K,c_0>0$ and $p\ge0$,
$$
M_-^2\le K G,\qquad |M|+\sqrt G\ge c_0\epsilon^p,
\qquad M_-=\max(-M,0). \tag{6}
$$
These assumptions include fixed $g_0>0$ and fixed $m_0^2$ as $a\downarrow0$, and also $G=0$ with fixed $m_0^2>0$ and bounded $\delta$. They allow arbitrarily large positive mass and quartic. Define
$$
s^2=(\epsilon^{-2}+|M|+\sqrt G)^{-1},\quad
x_i=u_i/s,\quad \lambda=s^2/\epsilon^2,\quad
\mu=Ms^2,\quad \nu=Gs^4,\quad \rho=s^2/\epsilon .
$$
Let $\sigma^2$ denote the variance of the even one-variable probability density proportional to
$$
\exp\left[-\frac{\lambda\alpha(9/7+\alpha)+\mu}{2}z^2-\nu z^4\right]. \tag{7}
$$
For any real coefficient arrays with $\sum_i v_i^2=1$ and $\max_i|v_i|\to0$, the moments of $\sum_i v_i x_i/\sigma$ tend to those of a standard normal. All error estimates below are independent of the side lengths. For bounded $M,G$ the conclusion also holds without the condition on $\max_i|v_i|$. In particular at a fixed lattice and fixed confining parameters in this range, removal of the offset sends the original fields to zero in all positive absolute moments, since $\phi_i=(\sqrt{\hbar}/a)s x_i$, $s\le\epsilon$ and $\sigma$ stays bounded. If also $\alpha\to1/2$ in a bounded-$M,G$ limit, (7) gives $\sigma^2\to28/25$.

In particular, in growing physical boxes exhausting space, with $a\downarrow0$, the fields tested against smooth compactly supported real functions by
$$
W_a(f)=a^2\sum_i f(ai)x_i/\sigma
$$
have joint Gaussian white-noise moments with limiting covariance $\int_{\mathbb R^4} f g$. Any common multiplicative field normalization giving a finite two-point limit on these tests can only give a multiple of this covariance and zero higher cumulants. Indeed the variance on any one nonzero test fixes the limiting square of the multiplier. The theorem makes no assertion outside (6) or about other modifications.

### 5.2 A nonnegative decomposition and uniform tails

Write $q_t=\frac17\sum_{j\in N_t}x_j^2$, $h(y)=y/(1+\rho y)$, $b_i=\frac17\sum_{t\sim i}(1+\rho q_t)^{-1}$ and $d_i=\frac17\sum_{t\sim i}(1+\rho q_t)^{-2}$. Subtract the counterterm value at the origin. By the same derivatives as in (1), its increment in the dimensionless action is
$$
\lambda\left[
 \frac{\alpha}{2}\sum_t h(q_t)
 +\frac{\alpha}{7}\sum_i x_i^2 d_i
 +\frac{\alpha^2}{2}\sum_i x_i^2 b_i^2\right]. \tag{8}
$$
Indeed, with $w_t=(\epsilon+s^2q_t)^{-1}$ the trace before subtraction, including the factor $1/2$, is
$$
-\frac{\alpha}{2}\sum_t w_t
+\frac{\alpha}{49}\sum_i u_i^2\sum_{t\sim i}w_t^2
+\frac{\alpha^2}{98}\sum_i u_i^2\left(\sum_{t\sim i}w_t\right)^2 .
$$
Now use $\epsilon^{-1}-w_t=\lambda h(q_t)$ and $\epsilon w_t=(1+\rho q_t)^{-1}$.

Set $P_1(z)=\mu z^2/2+\nu z^4$. Decompose the entire action after subtraction as
$$
\begin{aligned}
E(x)&=\sum_i [V(x_i)+J_i(x)+L_i(x)]
       +\frac{s^2}{2}\sum_{\langle i,j\rangle}(x_i-x_j)^2,\\
V(z)&=P_1(z)+\lambda\frac{\alpha}{2}h(z^2),\\
J_i&=\lambda\frac{\alpha}{2}\left[h(q_i)-\tfrac17\sum_{j\in N_i}h(x_j^2)\right],\\
L_i&=\lambda x_i^2\left[\tfrac{\alpha}{7}d_i+\tfrac{\alpha^2}{2}b_i^2\right].
\end{aligned} \tag{9}
$$
Here $J_i\ge0$ by concavity, $L_i\ge0$, and both involve sites within graph distance two of $i$. On fields bounded in absolute value by $H\ge1$ on that support, one has
$$
0\le J_i\le C\epsilon H^4,\qquad
|L_i-\lambda(\alpha/7+\alpha^2/2)x_i^2|\le C\epsilon H^4 . \tag{10}
$$
Indeed $0\le y-h(y)\le \rho y^2$, $1-(1+\rho y)^{-2}\le2\rho y$, and $\rho\le\epsilon$. Always $L_i\le C x_i^2$. Constants $C$ may change from line to line.

For every fixed integer $k\ge0$, the integrals of $(1+|z|^k)e^{-V(z)}$ are uniformly bounded and their tails beyond $H$ tend uniformly to zero as $H$ grows for sufficiently small $\epsilon$. To see this, completing a square using (6) gives
$$
P_1(z)\ge |\mu| z^2/2+\nu z^4/2-K/2
 \ge (1-\lambda)z^2/2-K/2-1/8 ,
$$
since $\lambda+|\mu|+\sqrt\nu=1$. If $\lambda\le1/2$ this suffices. Otherwise on $\rho z^2\le1$ the term in $h$ supplies a fixed positive quadratic coefficient. On $\rho z^2>1$ it supplies at least $1/(32\epsilon)$ and $1-\lambda=\lambda\epsilon^2(|M|+\sqrt G)\ge c_0\epsilon^{p+2}/2$. Integration there is bounded by a constant times
$\exp[-1/(32\epsilon)]\epsilon^{-(p+2)(k+1)/2}$.
Uniform boundedness also for $k+1$ gives the uniform tail claim for $k$. This proves finiteness of each partition function. The polynomial in the exponent with sign reversed in (7) has a uniform quadratic lower bound up to a constant, by the same square estimate and $\alpha\ge1/4$. Its density before normalization is bounded below on $[-2,2]$. Thus $\sigma$ is bounded above and away from zero, and all fixed moments of (7) are bounded.

### 5.3 A moment bound independent of the number of sites

We need control of products on sets of unbounded size, since signs can correlate along paths. For each $k$ there is a constant $C_k$ such that for every set $A$ of sites,
$$
\mathbb E\prod_{i\in A}(1+|x_i|^k)\le C_k^{|A|}. \tag{11}
$$
Here and below $\epsilon$ need only be sufficiently small for the fixed moment order.

Use the graph distance of the four-dimensional lattice and denote the closed $j$-neighborhood of $B$ by $B^{+j}$. Fix $H\ge1$ large, then take $\epsilon H^4\le1$. Starting at $A$, repeatedly adjoin all sites with $|x_i|>H$ within distance six of the growing set until it stops at $B$. For any specified outcome $B$, the sites in $B\setminus A$ are large and those in $B^{+6}\setminus B$ are bounded by $H$.

Put $D=B^{+2}$ and condition on its exterior. If the required exterior bounds fail the event contributes zero. In the conditional density omit terms independent of $D$, retaining all $V$ in $D$, all $J_i,L_i$ with nominal support meeting $D$, and bonds meeting $D$. For retained centers outside $D$ subtract the constant $\lambda(\alpha/7+\alpha^2/2)x_i^2$ from $L_i$. The support of each such $L_i$ misses $B$ and lies in $B^{+6}$. Hence on the event the corrected terms have absolute value bounded by a universal constant by (10). The same is true if all values in $D$ are replaced by any values in $[-1,1]$. There are at most $C|B|$ retained terms by bounded degree.

On that replacement cube every retained term is bounded above by a constant independent of $H$. For $J_i$ this uses (10), for $L_i$ centered in $D$ it uses $L_i\le C x_i^2$, and for boundary bonds it uses $s^2\le\epsilon^2$. The conditional denominator is therefore at least $\exp(-C|B|)$. In the numerator restricted to the event, discard the nonnegative terms and bound the corrected exterior terms as above. After this point the integration region can be enlarged, keeping only the largeness of $B\setminus A$. The contribution with the insertion in (11), divided by the denominator, is at most
$$
C_1(k)^{|B|}\,\tau(H)^{|B|-|A|},
\qquad \tau(H)=\sup_{\epsilon\ \mathrm{small}}\int_{|z|>H} e^{-V(z)}\,dz .
$$
This uses the one-site integral bounds on $A$ and $D\setminus B$ and $|D|\le C|B|$. The constant $C_1(k)$ is independent of $H$.

For nonempty $A$ the number of possible $B$ of size $n$ is at most $C_2^n$. Each admits a forest rooted at the ordered sites of $A$ whose edges have length at most six. Record a depth-first traversal with a bounded alphabet of neighbor choices, a return symbol and a root separator. At most $2(n-|A|)+|A|$ symbols recover its vertices, uniformly even on a torus. Choose $H$ so $C_1(k)C_2\tau(H)<1/2$, then sum the geometric series over $n\ge|A|$. This proves (11), with the empty case immediate.

### 5.4 Local moments and the signs

For any fixed number of distinct sites their joint polynomial moments differ by $o(1)$ from independent copies of (7), uniformly in their positions. In fact restrict the sites and their distance-four surroundings to a fixed bound $H$. Conditional on such bounded exterior neighbors and on the interior restriction, (9)–(10) give the product density (7) truncated to the cube up to a normalized ratio between $\exp(\pm C\epsilon H^4)$, with $C$ depending on the number of sites. Only interactions meeting the sites matter, and the limiting quadratics at exterior centers cancel. The omitted event has arbitrarily small contribution uniformly as $H$ grows, by (11) at higher orders and a union bound, and likewise for the product law. Taking $\epsilon\to0$ first at fixed $H$ proves the claim. This argument also gives local convergence for any fixed lattice.

Local convergence alone would not control a sum with many coefficients. Conditional on the magnitudes $r_i=|x_i|$, the signs $\eta_i$ have the zero-field Ising law with bond couplings $s^2r_i r_j$. For a set $O$ of odd-multiplicity sites, expand each bond factor as
$\cosh(s^2r_i r_j)(1+w_{ij}\eta_i\eta_j)$ with $w_{ij}=\tanh(s^2r_i r_j)\le s^2r_i r_j$. Summing the signs gives the ratio of the sum of edge products with odd vertices exactly $O$ to the sum with no odd vertices. For nonempty even $O$ this ratio is bounded above by
$$
\sum_{\text{pairings of }O}
\ \sum_{\text{edge-disjoint simple paths joining the pairs}}
\prod_{ij\ \text{on the paths}}s^2r_i r_j . \tag{12}
$$
Indeed in each component containing odd vertices choose a simple path between two such vertices, delete its edges and repeat until only an even subgraph remains. For fixed extracted paths, summing the residual weights costs at most the denominator. Dropping edge-disjointness is allowed after estimating the magnitude factors.

For instance, for $i\ne j$ at graph distance $d$, multiplying the one-path bound by $r_i r_j$ leaves exponent two at every path vertex. A simple path of length $l$ has $l+1$ such vertices. By (11) and at most $8^l$ walks from $i$,
$$
0\le\mathbb E[x_i x_j]\le
C_2^{\rm mom}\frac{(8 C_2^{\rm mom}s^2)^d}{1-8 C_2^{\rm mom}s^2},
$$
where $C_2^{\rm mom}$ is the constant for $k=2$ in (11), and $\epsilon$ is sufficiently small. The same estimate applies to the sum over **all** $j$ at distance at least $d\ge1$, since the walk count already includes all endpoints.

Expand the $k$th moment of $\sum v_i x_i$ for even $k$. Terms whose multiplicities are all even differ in total from their independent counterparts by $o(1)$. The local errors are uniform, and summing absolute coefficient products for such terms costs at most the number of pairings of the $k$ slots, since each equal-site pair sums to $\sum v_i^2=1$.

For the other terms use (12). With total path length $l$ the insertion and the path factors have exponents at most $k+8$ on at most $k+l$ sites, since the paths share no edges and the degree is eight. By (11) the integrated bound for each path family is at most $C_{k+8}^{k+l}s^{2l}$. Now pair slots at equal sites as far as possible and pair the leftover slots by the paths. Overcount by summing over all slot pairings with each pair marked as equal-site or path, with at least one path. For length $j\ge1$ the sum of absolute endpoint coefficients over all walks is at most $8^j$, by $2|v_i v_h|\le v_i^2+v_h^2$ and the walk count from either endpoint. Thus each path pair costs at most
$\sum_{j\ge1}(8 C_{k+8}s^2)^j=O_k(s^2)$,
and every equal-site pair costs one, apart from the common factor $C_{k+8}^k$. The total error tends to zero. Odd total moments vanish by global symmetry.

It remains to take moments of the independent sum. After division by $\sigma$, only equal-site pairs survive when $\max_i |v_i|\to0$. Each block of even size $j\ge4$ costs at most $\sum_i|v_i|^j\le\max_i|v_i|^{j-2}$ times a bounded moment. For each pairing, excluding coincidences between pairs changes its unit weight by at most $\binom{k/2}{2}\sum_i v_i^4$. This gives the Gaussian moments. If $M,G$ stay bounded, $\nu,\mu\to0$ and $\lambda\to1$, so (7) after standardization has Gaussian moments up to $o(1)$ by the uniform tails, even for varying $\alpha$. The equal-site pairing bound then suffices for arbitrary unit vectors. Finally the normalized coefficients of any nonzero test satisfy the small-maximum condition by Riemann summation. Applying the result to linear combinations and polarizing proves the joint claim. This proves Theorem 2.

## 6. Verification boundary

The proof uses elementary finite-dimensional integration, differentiation, inequalities, the displayed finite graph expansion, and Riemann sums. The papers identify the model and motivate distinctions in scope. No external claim about existence, transfer matrices, or Gaussianity is an input. The accompanying exact program checks algebra and finite combinatorial witnesses. The uniform estimates, divergence and passage to limits are proved above and are not inferred from finite tests.
