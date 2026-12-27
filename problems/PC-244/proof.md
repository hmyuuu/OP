# PC-244 · Product tests, symmetric extensions and the limits of a single quantum witness

**Partial result.** The ordinary promise-class comparison remains open here. The question on the [live Physics Commons page](https://openrsi.foundation/openrsi-physics/commons/p/PC-000244/) allows a new uniform verifier for the same problem. A lower bound for any fixed way of decoding one witness therefore has limited scope.

For a promise problem a uniform polynomial-time QMA verifier receives a polynomial-size quantum witness. In QMA(2) it can instead measure two such witnesses jointly, with a product promise across them. Completeness requires an allowed witness accepted with probability at least $2/3$ on each YES instance. Soundness bounds acceptance of every allowed witness by $1/3$ on each NO instance. QMA is contained in QMA(2) by ignoring one register.

All spaces below are finite dimensional and complex. An effect is an operator between zero and the identity in positive semidefinite order. Write $h(M)$ for its maximum expectation on unit product vectors across the indicated cut, or across all indicated registers. This equals the maximum on separable states by convexity.

## Results at a glance

* **Sharp reduction.** For any $k\ge2$ original witnesses, Theorem 1 gives the exact dimension-unrestricted worst-case soundness of the Harrow–Montanaro two-witness protocol, for every branch probability and every original soundness. For positive soundness a rank-one bipartite verifier attains the bound. At original completeness $2/3$ and soundness $1/3$, the fair coin gives worst-case soundness $5/6$, exactly the guaranteed completeness. The best coin gives a guaranteed gap between $0.06731833$ and $0.06731834$. Selecting the branch with seven fair random bits, plus one bit for the message choice, gives a gap above $0.06731$.
* **A restricted verifier equivalent to the full problem.** Two repetitions of a local filter on each message followed by two block SWAP tests per repetition suffice for all of QMA(2). The accepting effect is a positive sum of $|xx\rangle\langle xx|$. Section 4 gives the circuit, including the amplification needed for bounded-error inputs.
* **An exact obstruction.** For such effects the symmetric-extension relaxation can have value one even at product soundness at most $8/27$. For an explicit family with local dimension $d^{12}$, perfect acceptance occurs exactly up to $4(u+v)\le d$ for $u,v$ extended messages on the two sides. This holds even with Bose symmetry. Section 5 gives the entire perfect-acceptance space and an upper bound beyond the threshold.
* **A restricted no-disentanglers theorem.** Suppose an arbitrary fixed channel into two $L$-dimensional registers approximates the product optimum from below within $\delta$ and from above within $\varepsilon$, just for effects that are positive sums of $|xx\rangle\langle xx|$. For fixed $\varepsilon,\delta\ge0$ with $`\varepsilon+\delta<1`$, and any fixed positive integer $r$ with $`(2/3)^r<1-\varepsilon-\delta`$, the input needs

```math
  \Omega_{r,\varepsilon,\delta}\big(L^{1/(4r)}\big)
```

  **qubits**. Even a weaker pair of promises on a specific test family forces this lower bound. For that pair of promises the exponent is optimal up to a logarithmic factor. Sections 6–8 prove both bounds.

The proof separates two uses of the product test. Mixing it with verification leads to an exact optimization. Applying it after two successful local filters gives the restricted verifier and the lower bounds.

## 1. Product-test identities and separable effects

Let $F_i$ exchange corresponding registers of two $k$-part messages and put

```math
\Pi_k=\prod_{i=1}^k \frac{I+F_i}{2},\qquad
T(x,y)=\langle x\otimes y|\Pi_k|x\otimes y\rangle,\quad T(x)=T(x,x).
```

We allow unnormalized vectors. The reduced matrices of $|x\rangle\langle x|$ are denoted by $\rho^x_S$. Expanding the product and contracting the exchanged indices gives

```math
 T(x,y)=2^{-k}\sum_{S\subseteq[k]}\mathrm{Tr}(\rho^x_S\rho^y_S)
 \le \tfrac12(T(x)+T(y)).
 \tag{1}
```

The inequality subtracts a sum of squared Hilbert–Schmidt distances divided by $2^{k+1}$. For $k=2$ this also gives

```math
 T(x)=\tfrac12(\|x\|^4+\mathrm{Tr}[(\rho^x_1)^2]).
 \tag{2}
```

**Orthogonal product expansion.** A unit vector $x$ has an expansion $`x=\sum_i\sqrt{p_i}e_i`$ into orthonormal product vectors with $`\sum_i p_i=1`$ and

```math
 T(x)\le (1+C(p))/2,\qquad C(p)=\sum_i p_i^2. \tag{3}
```

To see this, Schmidt decompose off the first register, $`x=\sum_j\sqrt{w_j}a_j\otimes b_j`$. After the first symmetric projection, the diagonal first-register pairs contribute $`\sum_j w_j^2 T(b_j)`$ to final acceptance. For each $`i<j`$ the symmetrized first-register pair is orthogonal to the other pairs. Its remaining vector is $`\sqrt{w_iw_j}(b_i b_j+b_j b_i)/\sqrt2`$, of squared norm $`w_iw_j`$. Further projections can only decrease this. Thus

```math
 T(x)\le \sum_j w_j^2 T(b_j)+\sum_{i<j} w_iw_j.
```

Apply this recursively, starting with the one-register value one. The leaves in branch $j$ have weights $`w_j p_{i|j}`$ and product vectors $`a_j\otimes e_{i|j}`$. They are orthogonal even when the subsequent bases depend on $j$. This proves (3). For a bipartite Schmidt expansion equality follows from (2).

**Separable effects.** We use the cone

```math
 \mathcal C(H)=\left\{\sum_j c_j |z_j z_j\rangle\langle z_j z_j|:
      z_j\in H,\ c_j\ge0\right\}.
```

Each summand uses the same vector on both sides. The sum is finite and $zz$ means $z\otimes z$. Each symmetric projector on a single register pair belongs to this cone. For example, take independent coordinates of $z$ equal to zero with probability $1/2$, and otherwise $\sqrt2$ times a uniform fourth root of unity. The second and fourth absolute moments are $1,2$, and the first two ordinary moments vanish. Entrywise multiplication gives $\mathbb E|zz\rangle\langle zz|=I+F$. Tensoring and grouping copies proves $\Pi_k\in\mathcal C$. Congruence by $K\otimes K$ and tensoring with a second member preserve this form. For $E\in\mathcal C$, Cauchy–Schwarz on the summands shows that $h(E)$ is attained with identical messages.

We will also use $h(E\otimes G)=h(E)h(G)$ for a separable positive $E$ and any positive $G$, grouping all first and all second sides together. In fact expand $`E=\sum_j A_j\otimes B_j`$ with positive factors. On a product across the grouped cut, conditioning by $`A_j,B_j`$ and tracing out their registers leaves a positive product operator on the remaining registers. Its expectation of $G$ is at most its trace times $h(G)$. Those traces sum to at most $h(E)$. The reverse inequality uses tensor products of optimizers.

## 2. Exact soundness for a mixture of the two branches

In the Harrow–Montanaro protocol each of two unentangled provers sends all $k\ge2$ registers. With probability $w$ apply $\Pi_k$, otherwise apply the original effect $M$ to a uniformly random message. Suppose $h(M)\le s$ on fully product $k$-register witnesses. Let $S_w(s)$ be the worst acceptance over all such effects, dimensions and valid pairs of messages. Completeness at original threshold $c$ is at least $w+(1-w)c$, with equality possible by taking $M=cI$.

**Theorem 1.** For $`0<s\le1`$, put $m=\lfloor 1/s\rfloor$, $b=1-ms$ and

```math
 q=(\underbrace{s,\ldots,s}_{m},b)
```

with a zero final entry dropped. Let $\Delta$ be the probability simplex of this length and $`F(p,q)=(\sum_i\sqrt{p_iq_i})^2`$. Then

```math
 \boxed{S_w(s)=\max_{p\in\Delta}
 \left[\frac{w}{2}(1+C(p))+(1-w)F(p,q)\right].} \tag{4}
```

For $s=0$ the answer is $w$, since positivity and zero diagonal on a product basis force $M=0$. For $`0<w<1`$ the maximum in (4) needs at most two real parameters. On the $m$ equal entries of $q$, all but possibly one of the $p_i$ can be taken equal, with the exceptional entry larger. The residual coordinate, if present, is smallest.

**Proof.** By separate linearity pure messages suffice. By (1) their acceptance is at most the mean of the two identical-message acceptances. Fix a single unit message $x$ and its expansion (3). If $`a=\langle x|M|x\rangle>0`$, set $v=Mx/\sqrt a$. Then

```math
 \|v\|\le1,\qquad |\langle e_i|v\rangle|^2\le\langle e_i|M|e_i\rangle\le s,
 \qquad \sqrt a=|\langle x|v\rangle|.
```

Here $M^2\le M$ and Cauchy–Schwarz for $M^{1/2}$ give the first two facts. The squared coordinates of $v$ on the leaves sum to at most one. Enlarge these numbers to a probability vector $q'$ with cap $s$, padding $p$ with zeros if needed. Thus $a\le F(p,q')$. If $a=0$ any such vector works.

For each fixed padded length maximize the resulting joint expression over $p,q'$ on their compact domains. It suffices to consider $`0<w<1`$ since the endpoint cases are immediate. The two supports must agree. Moving any $p$-mass outside the support of $q'$ into a supported entry increases the objective. Conversely a positive $q'_j$ with $p_j=0$ permits a transfer of small mass $t$ from a positive $p_i$ to $p_j$, gaining order $\sqrt t$ in the overlap at cost $O(t)$ elsewhere. The overlap at a maximum is positive.

If two positive coordinates of $q'$ are both below the cap, varying them with fixed sum gives $`p_i/q'_i=p_j/q'_j`$ by stationarity. Transfer mass between these $q'$ coordinates and move $p$ in the same ratio. The overlap is unchanged and strict convexity increases $C$ in at least one direction. Hence there is at most one residual coordinate, giving exactly $q$ up to permutation and zeros.

Sorting $p$ in the order of $q$ can only increase the overlap by pairwise rearrangement. Write $`B=\sum_i\sqrt{p_iq_i}`$. On the full-cap coordinates the stationary equation is

```math
 w p_i+(1-w)B\sqrt{s/p_i}=\mu.
```

The left side as a function of $p_i$ first decreases then increases, so there are at most two roots. If the larger root occurs twice, vary these two entries by $+t,-t$. The first variation of $B$ vanishes. The second derivative of the objective along this line is twice the derivative of the displayed left side with $B$ frozen, which is positive at the larger root. This contradicts maximality.

Finally take $`x=\sum_i\sqrt{p_i}|ii\rangle`$, $`v=\sum_i\sqrt{q_i}|ii\rangle`$, $M=|v\rangle\langle v|$. Pad both vectors with the same fixed product factors for $`k>2`$. The maximal squared Schmidt coefficient of $v$ is $s$, so $h(M)=s$. Equations (2) and (4) hold with equality for two copies of $x$. This proves sharpness for finite effects, already when two local registers can fit $\lceil1/s\rceil$ levels. No claim of exact synthesis of arbitrary real amplitudes from a fixed gate set is needed. $\square$

## 3. Exact bias and the fair-coin curve

### 3.1 Reciprocal soundness

Let $s=1/(n+1)$ with integer $n\ge1$. For $`0<w<1`$ put $R=w/(1-w)$. By Theorem 1 the only candidates needed have $p=(t^2,1,\ldots,1)/D_t$, $t\ge1$, $D_t=t^2+n$. Write

```math
 F_t=\frac{(t+n)^2}{(n+1)D_t},\qquad
 L_t=\frac{n(2t^2+n-1)}{2D_t^2},\qquad
 R_*(t)=\frac{(t+n)D_t}{(n+1)t(t+1)}.
```

The acceptance is $`A_w(t)=w(1-L_t)+(1-w)F_t`$. The critical odds and probability are

```math
 R_c=\frac{2n}{n+1},\qquad w_c=\frac{2n}{3n+1}.
```

For $R\le R_c$ the uniform vector $t=1$ is optimal. For $`R>R_c`$ the unique optimal $t$ is the root $`t>n`$ of $`R_*(t)=R`$.

Indeed,

```math
 A_w(1)-A_w(t)=(1-w)(1-F_t)
       \left(1-\frac{R\,(t+1)^2}{2D_t}\right),
```

and the minimum of $2D_t/(t+1)^2$ occurs at $t=n$. For $`R>R_c`$ the uniform point loses and a maximizing point is finite by positivity of the coordinates. Differentiation gives

```math
 F'_t=\frac{-2n(t+n)(t-1)}{(n+1)D_t^2},\qquad
 L'_t=\frac{-2nt(t^2-1)}{D_t^3}.
```

At an interior stationary point $`t>1`$ the odds equal $`F'_t/L'_t=R_*(t)`$. Substitution in the comparison with $t=1$ shows that strict improvement requires $`(t-1)(t-n)>0`$. On $`t>n`$,

```math
 R_*(t)-R_c=\frac{(t-n)(t^2-n)}{(n+1)t(t+1)}
```

is strictly increasing to infinity, by factoring out $(t-n)/t$ and $(t^2-n)/(t+1)$.

**Optimal guaranteed gap.** At completeness $`s<c\le1`$ the gap is the minimum over $t$ (including the limiting point at infinity) of

```math
 G_w(t)=wL_t+(1-w)(c-F_t).
```

For $w\le w_c$ it increases strictly with $w$ using $t=1$. If $`c\ge F_n+L_n`$, the optimum is $w_c$, since $t=n$ is also active at $w_c$ and its line has nonpositive slope. Otherwise take the unique $`t_*>n`$ with $`F_{t_*}+L_{t_*}=c`$, which exists by the derivative formulas and the limit $s$. The optimal odds are $`R_*(t_*)`$ and the gap is $`L_{t_*}`$. Indeed this one line is constant in $w$ and attains the lower envelope there. This optimizes the stated mixture of tests only.

For $(c,s)=(2/3,1/3)$ one has $n=2$. At $w=1/2$ both the soundness and worst guaranteed completeness are $5/6$. At $w=4/7$ they are $17/21$ and $6/7$. The optimal $`t_*`$ is the root above two of

```math
 t^4-4t^3-4t^2-8t-3=0.
```

Exact rational isolation gives $`0.68095146<w_*<0.68095147`$ and $`0.06731833<L_{t_*}<0.06731834`$. The simple choice $t=5$ gives $w=21/31$, gap $169/2511$. The dyadic choice $w=87/128$ gives gap greater than $6731/100000$. The latter comparison uses the unique root above two of $41(t+2)(t^2+2)-261t(t+1)=0$. The accompanying verifier checks the intervals by integer or rational arithmetic.

### 3.2 All soundness parameters at the fair coin

For $`0<s\le1`$, using $m,b$ from Theorem 1, one has

```math
 S_{1/2}(s)=\max_{0\le z\le b}
 \left[\frac{1+(1-z)^2/m+z^2}{4}
 +\frac{(\sqrt{(1-z)(1-b)}+\sqrt{zb})^2}{2}\right]
 \le \frac{3+s}{4}. \tag{5}
```

In particular the linear bound is attained at every reciprocal $s$. For $`b>0`$ the maximizer is the unique stationary point in $(0,b)$. This improves $1-(1-s)^2/4$ for every $`0<s<1`$.

**Proof of the reduction to one variable.** For $b=0$ this follows from Section 3.1 or the trivial case $s=1$. For $`b>0`$ let $z$ be the mass opposite $b$, $W=1-z$, so $z\le1/(m+1)$. We maximize $C+2F$. We show the $m$ other masses can be flattened to $W/m$. Write

```math
 J=mW-\left(\sum_{i\le m}\sqrt{p_i}\right)^2.
```

For $m\ge3$ the loss in $C$ is at most $WJ/(m-1)$. To verify it, apply the uniform optimality in Section 3.1 with $n=m-1$, $R=2(m-1)/m$ to the first $m$ entries divided by $W$. It gives $C(p_{1:m}/W)-1/m\le J/((m-1)W)$. The gain in $2F$ is at least $2sJ$, which dominates as $`s>1/(m+1)`$ and $m\ge3$.

For $m=2$ write the two masses $x,y$, set $u=\sqrt{xy}$, and suppose they differ at a maximum. Let $B=\sqrt s(\sqrt x+\sqrt y)+\sqrt{bz}$. The stationary equations are $`p_i+B\sqrt{q_i/p_i}=\lambda`$. Subtracting the equations for $x,y$ yields

```math
 u=\frac{B\sqrt s}{\sqrt x+\sqrt y},\qquad
 \lambda=W+u.
```

Set $`H=\lambda-z=1+u-2z=B\sqrt{b/z}>0`$. Substituting the definition of $B$ into the first equation gives $sH=u(H-b)$, so $`H>b`$. Also $zH^2=bB^2=bu^2(W+2u)/s$. Consequently

```math
 1-2u=\frac{b(H-2u)}{H},\qquad zH=\frac{bu(W+2u)}{H-b}.
```

The first identity uses $2s=1-b$. Subtract to get

```math
 H(H-b)(W-2u)=b\big[(H-2u)(H-b)-u(W+2u)\big]
 =-b\big[u(u+z)+2zH\big]<0.
```

Indeed $(H-2u)b=H(1-2u)$, so $(H-2u)(H-b)=H(u-2z)$. This contradicts $W=x+y\ge2u$. For $m=1$ there is nothing to flatten.

Both $C$ and $F$ for the flat block are nonincreasing from $z=b$ to $1/(m+1)$. On $(0,b)$ the second derivative of $C+2F$ is

```math
 2(m+1)/m-\sqrt{b(1-b)}\,[z(1-z)]^{-3/2}<0
```

since $`b<1/(m+1)\le1/2`$. The first derivative starts at positive infinity and is negative at $b$, which proves uniqueness.

**Proof of the linear bound.** We need $C-s\le2(1-F)$. For $m\ge2$,

```math
 m(C-s)=b-2z+(m+1)z^2,\qquad
 1-F=(\sqrt{b(1-z)}-\sqrt{z(1-b)})^2\ge(\sqrt b-\sqrt z)^2.
```

The last inequality follows by rationalizing both differences for $z\le b$. With $X=\sqrt{(m+1)b}$ and $Y=\sqrt{(m+1)z}$ it suffices that $X^2-2Y^2+Y^4\le4(X-Y)^2$ on $[0,1]^2$. The difference is minimized in $X$ at $\min(4Y/3,1)$. In the first case it is $Y^2(2/3-Y^2)\ge0$, and in the second it is $(1-Y)^2(4-(1+Y)^2)\ge0$.

For $m=1$ put $X=1-2z$, $Y=1-2b$. The desired inequality becomes

```math
 (2X-1)Y+2\sqrt{(1-X^2)(1-Y^2)}\le2-X^2.
```

For $X\le1/2$ drop the nonpositive term and use $2\sqrt{1-X^2}\le2-X^2$. For $X\ge1/2$ Cauchy–Schwarz bounds the left side by $\sqrt{5-4X}$. The difference of squared bounds is $(1-X)^2(X^2+2X-1)\ge0$. This proves (5). $\square$

## 4. A restricted verifier that retains all of QMA(2)

Let $K$ be a contraction on a $k$-block message and set

```math
 E_K=(K^\dagger\otimes K^\dagger)\Pi_k(K\otimes K).
```

Operationally each prover's message undergoes the same filter. A failed filter rejects. The only joint step is the product test. Section 1 gives $E_K\in\mathcal C$ and

```math
 h(E_K)=\max_{\|x\|=1}T(Kx).
```

This is the filtered test used in the 2-to-4 norm reduction cited in Section 9 when $K$ is the positive square root of a bipartite effect.

**Exact bound.** If $h(KK^\dagger)\le s$ across the $k$ blocks, then

```math
 h(E_K)\le \tfrac12\left(1+\lfloor1/s\rfloor s^2+(1-\lfloor1/s\rfloor s)^2\right)
 \le(1+s)/2 \qquad (0<s\le1). \tag{6}
```

Indeed the unnormalized expansion (3) of $Kx$ has squared leaf coordinates at most $s$, since $`|\langle e_i|Kx\rangle|^2\le\|K^\dagger e_i\|^2`$. Their sum is at most one. The sum of squares is maximized by filling entries to $s$ with one possible residual, by transferring mass from smaller to larger entries. Homogeneity of (3) gives (6). Equality in the first bound uses $K=|v\rangle\langle v|$ with the capped spectrum from Theorem 1 and $x=v$. For $s=0$ one has $K=0$.

**Circuit consequence.** The class of promise problems with standard thresholds $2/3,1/3$ and accepting effect $E_K^{\otimes 2}$, grouped by prover, already equals QMA(2). Here $k=2$, and $K$ may be restricted to the accepting effect of a uniform efficient auxiliary verifier on two blocks. In particular the only joint operations required are four block SWAP tests. The factors in an abstract cone decomposition need never be computed.

To prove this, first use the dyadic mixture of Section 3.1 with $k=2$ on the given QMA(2) verifier. Its accepting effect is separable across the provers, being a mixture of $\Pi_2$, $M\otimes I$ and $I\otimes M$. Let $\alpha=w+(1-w)2/3$ and take $\beta=\alpha-0.06731$. We have completeness at least $\alpha$ and soundness at most $\beta$.

Run $N$ parallel trials and require a fraction at least $(\alpha+\beta)/2$ of accepts. For honest independent trials the lower tail tends to zero, for example by variance at most $1/(4N)$ for the fraction. On NO instances, even allowing arbitrary entanglement within a prover's message, the probability of accepting on every trial in any specified subset of size $j$ is at most $\beta^j$ by Section 1. If $Z$ counts successes, expansion in the individual indicators gives $\mathbb E e^{tZ}\le(1+\beta(e^t-1))^N$ for $`t>0`$. The logarithm of the Markov bound per trial is $\log(1+\beta(e^t-1))-t(\alpha+\beta)/2$, zero at zero with negative derivative there. Thus a fixed sufficiently large $N$ yields an efficient auxiliary verifier with completeness at least $31/32$ and soundness at most $1/8$.

Let its effect be $M'$. Implement $K=M'$ by running its coherent circuit $U$ from zero ancillas, projecting onto accept, undoing $U$, and projecting the ancillas back to zero. The successful map on vectors is exactly $\langle0|U^\dagger\Pi_{\mathrm{acc}}U|0\rangle$. All failures reject and the probabilities are unconditional. Since $(M')^2\le M'$, (6) gives NO value at most $9/16$ for $E_K$. On YES let $p$ be a product vector with $\langle p|M'|p\rangle\ge31/32$. The range of $\Pi_2$ contains $p\otimes p$, so $T(Kp)\ge|\langle p|K|p\rangle|^4$. For two repetitions the YES value is at least $`(31/32)^8>2/3`$ and the NO value at most $`(9/16)^2<1/3`$, by multiplicativity. The reverse containment is immediate. The construction uses the usual uniform circuit model with reversible classical logic, Hadamards and inverse gates available. The strict margins allow compilation of the auxiliary circuit before forming its exact forward and inverse pair.

## 5. A sharp threshold for perfect symmetric extensions

Let $D\ge d^2$, $d\ge4$, and $A=B=\mathbb C^D$. Embed two $d$-level factors in each of $A,B$ by an isometry from $(\mathbb C^d)^{\otimes2}$. In $H=A\otimes B$ let $P_d$ be the projector onto $\bigwedge^4\mathbb C^d$, extended by zero outside the embedding. Write $E(P)=E_P$ with $k=2$ acting across two messages $H,H$. We will also allow arbitrary local rotations of $P_d$ on $A,B$.

**Product value.** The standard four-factor estimate is $h(P_d)\le1/3$ across $A|B$. For completeness, the antisymmetrizer is the signed average over all 24 permutations. We may project both local factors onto their antisymmetric pair spaces and normalize, since omitting the norm factors only increases the upper bound. On such unit vectors $a,b$, right multiplication by a swap within either pair contributes its own sign, leaving six cosets with representatives identity, four single cross swaps and $(8a)(24)$. Consequently

```math
 \langle ab|P_d|ab\rangle=
 (1-4\mathrm{Tr}(\rho_a\rho_b)+|\langle a|b\rangle|^2)/6\le1/3,
```

where $`\rho_a,\rho_b`$ are their one-factor marginals in the common $d$-level space. Equation (6) now gives $h(E(P_d))\le2/3$. We use only this upper bound on the product value.

For $r\ge1$ set $B_r(P)=E(P)^{\otimes r}$ with the tensor factors regrouped as two messages of dimension $D^{2r}$ each. Then $B_r(P)\in\mathcal C$ and $`h(B_r(P_d))\le(2/3)^r`$.

**Theorem 2.** For integers $u,v\ge1$, let $l=u+v$ and extend to $u$ first and $v$ second messages. Maximize the expectation of $`B_r(P_d)`$ on a uniform cross pair, equivalently of the average of its $uv$ placements. The value is one exactly when

```math
                         4l\le d. \tag{7}
```

This holds with arbitrary joint states, with separate permutation invariance, with support on the two symmetric subspaces, and even with support on the fully symmetric $l$-message space. The entire eigenvalue-one space of the average, in embedded coordinates ordered by repetition, is

```math
              \left(\bigwedge^{4l}\mathbb C^d\right)^{\otimes r}.
              \tag{8}
```

**Proof.** First take $r=1$. A unit vector attaining one must attain one for every pair since each summand is an effect. For a pair $i,j$, attaining one for $`(P_iP_j)\Pi_2(P_iP_j)`$ requires that $`P_i,P_j`$ both fix it and then that both block swaps fix it. This follows from equality of norms under the successive orthogonal projections. All messages are therefore in the embedding. The vector changes sign under any transposition within each four-factor message. It is invariant under interchanging the two-factor $A$ blocks of $i,j$. Conjugating a within-message transposition of an $A$ factor with a $B$ factor by this block interchange gives a transposition across messages acting with sign minus. The graph of minus transpositions is connected, since the cross pairs form a connected complete bipartite graph and all internal transpositions are present. Transpositions along a connected graph generate every transposition by conjugation along paths. Thus the vector is totally antisymmetric on the $4l$ factors.

Conversely, every such antisymmetric vector satisfies the constraints. Exchanging two blocks of two factors is even, as is exchanging whole messages. The simultaneous solution space is already fully Bose symmetric at message level. It is nonzero precisely for $4l\le d$, as is seen by alternating distinct basis labels. For multiple repetitions the eigenvalue-one condition on a tensor product of effects requires eigenvalue one for each factor separately, by their spectra in $[0,1]$. Intersecting over all pairs gives (8). Mixed states attaining one must be supported on this space. A local rotation of the embedding just conjugates the construction on every message. $\square$

For $D=d^2$ and $r=3$ this gives local dimension $L=d^{12}$, product soundness at most $8/27$ and value one through balanced level $\lfloor d/8\rfloor$. The unrotated family uses only fixed-size permutation groups on blocks of $O(\log d)$ qubits when $d$ is a power of two. The signed projector can be implemented by preparing a uniform superposition of 24 indices, applying the signed controlled permutations and projecting back onto that superposition. Approximation to small fixed error preserves a constant gap. The exact threshold refers to the mathematical effects. This result concerns the relaxation without any partial-transpose constraint on the extending state.

### 5.1 A quantitative bound past perfect acceptance

**Corollary.** In Theorem 2 the value for arbitrary joint inputs is at most

```math
 \min\left\{1,\ \frac23+\frac{d-4}{12\max(u,v)}\right\}.
```

For a fully permutation-invariant input on the $l$ messages, replace $\max(u,v)$ by $l-1$. In this case the second expression drops below one immediately after the threshold (7). For example it is at most $5/6$ once $l-1\ge(d-4)/2$.

It suffices to prove the bound for $r=1$ since the simultaneous accept effect is bounded by the effect on its first repetition alone. Work in unrotated coordinates. We may restrict every message to $\bigwedge^4\mathbb C^d$. Indeed, on each message measure membership, retaining a passing state and replacing any failed message by a fixed state in the subspace. Every incident effect is supported on membership of both messages, so this channel cannot decrease any pair's expectation. The same channel on every site preserves permutation invariance of a density matrix.

**The two-message inequality.** For two messages in these spaces let $J$ be minus the average of the 16 swaps of one physical factor in the first message with one in the second. The sum preserves the pair of alternating spaces. We claim on this subspace that

```math
                  E(P_d)\ \le\ \tfrac23 I+\tfrac13 J. \tag{8a}
```

Here is a direct counting proof using the Johnson scheme on four-element subsets of eight positions. For a permutation $\pi$ let $R(\pi)$ be its action multiplied by its sign. For the subgroup preserving the first and second sets of four positions, the average of $R$ is the projection $`Q=P_d\otimes P_d`$ on these eight physical factors. The operators $Q R(\pi) Q$ restricted to its range depend only on the number $j$ of first-set positions sent to the other set. Indeed, independent permutations within each set before and after the map can put it into a fixed exchange of $j$ pairs. Denote the resulting operators by $D_j$. In particular $D_0=I$, $D_1=J$, and $D_4=S$ is whole-message interchange. Also $`S D_j=D_j S=D_{4-j}`$.

Averaging over one cross transposition gives

```math
 16JD_j=j^2D_{j-1}+2j(4-j)D_j+(4-j)^2D_{j+1}
 \qquad(j=1,2).
```

In detail, the average commutes with $Q$ by conjugation symmetry. Thus it can multiply a representative permutation before compression. Of the 16 choices, $j^2$ return a displaced position on each side, $(4-j)^2$ displace one more on each side, and the others preserve $j$.

Both block interchanges in $\Pi_2$ exchange two pairs and are even. Thus $`E(P_d)=(I+S+2D_2)/4`$. On $S=-I$ it vanishes and $J\ge-I$. On $S=I$ the recurrence gives $16J^2=I+6J+9D_2$ and $`2JD_2=J+D_2`$. Eliminating $D_2$ yields

```math
 (J-I)(8J-I)(4J+I)=0.
```

At possible eigenvalues $1,1/8,-1/4$ of $J$ the corresponding values of $E(P_d)$ are respectively $1,5/12,7/12$, all bounded by (8a).

**Sum of cross swaps.** Take one distinguished message and $m$ others. Let $G$ be the sum of all $16m$ unsigned swaps between the four distinguished factors and the $4m$ remaining factors. We prove $G\ge-4(d-4)I$ when the distinguished message is alternating, even with no constraint on the other $4m$ factors. Let $X_{ij}$ and $Y_{ij}$ sum the matrix unit $|i\rangle\langle j|$ over the distinguished and remaining positions respectively. Then $`G=\sum_{i,j}X_{ij}Y_{ji}`$. It commutes with each $`X_{ij}+Y_{ij}`$, as every swap commutes with the total action. These total actions and $G$ preserve the distinguished alternating space.

In the lowest eigenspace of $G$ choose a unit vector $\psi$ of maximal eigenvalue for $`\sum_i(d-i)(X_{ii}+Y_{ii})`$. For $`i<j`$, $`(X_{ij}+Y_{ij})\psi=0`$ because nonzero output would raise this eigenvalue by $j-i$. Expand $`\psi=\sum_I |I\rangle\otimes v_I`$ in normalized ordered alternating basis vectors indexed by four-element sets. Choose $I$ of largest index sum with $v_I\ne0$. The diagonal contribution to $(G\psi)_I$ is $`\sum_{j\in I} Y_{jj}v_I`$. Each off-diagonal contribution must come from $`I'=I-\{j\}+\{i\}`$ with $j\in I$, $i\notin I$, $`i<j`$, since higher sums are absent. If $X_{ij}|I\rangle=\sigma |I'\rangle$, then $\sigma=\pm1$ by the alternating basis formula. The raising equation at $I'$ says $`Y_{ij}v_{I'}=-\sigma v_I`$. Thus the term from $`X_{ji}Y_{ij}`$ contributes exactly $-v_I$. There are at most $4(d-4)$ such terms, and the diagonal operators are positive. Taking the inner product with $v_I$ proves the lower bound on $G$.

For a uniform pair incident on that distinguished message, the mean of $J$ is $-G/(16m)$. In (8a) use all opposite messages as the $m$ neighbors, and average over the smaller side. Under full permutation invariance all pair expectations agree so we may instead use all $l-1$ other messages. This proves the corollary. $\square$

## 6. A lower bound using only identical-vector accepting effects

For a channel $\Lambda$ from $m$ qubits to two $L$-dimensional registers, write

```math
 V_\Lambda(E)=\max_\rho \mathrm{Tr}(E\Lambda(\rho))
             =\lambda_{\max}(\Lambda^*(E)).
```

Here $`\Lambda^*`$ is the trace adjoint. A single channel is used for all tested effects and can have unlimited circuit complexity. Define the restricted requirement

```math
 h(E)-\delta\le V_\Lambda(E)\le h(E)+\varepsilon
 \quad(0\le E\le I,\ E\in\mathcal C(\mathbb C^L)). \tag{9}
```

A trace-distance disentangler is a channel whose outputs are each within $\varepsilon$ of some separable state and whose image comes within $\delta$ of each separable state. It satisfies (9) because half trace norm bounds each effect's probability difference. Even statewise approximation evaluated only on these effects suffices. The tests have a separable accepting effect and may have a nonseparable rejecting effect. They need not form a separating family on the entire operator space.

**Theorem 3.** Fix $r\ge1$ and constants $`1\ge a>b>0`$. Use $L=D^{2r}$ and the following two requirements only.
* For each rank-one product projector $P$ on $A|B$, require $`V_\Lambda(B_r(P))\ge a`$.
* For every local rotation of each $P_d$ with $4\le d\le\lfloor\sqrt D\rfloor$, require $`V_\Lambda(B_r(P))\le b`$.

Then $m=\Omega_{a,b,r}(\sqrt D)$. These conditions ask only for high values on the first family and low values on the second. The theorem applies even to a fixed linear map on effects that outputs positive semidefinite $2^m$-square matrices on the tested instances, with $V$ defined by the largest eigenvalue.

For rank-one product $P=|p\rangle\langle p|$, $E(P)=P\otimes P$ and $h(B_r(P))=1$. Section 5 bounds the second family. Thus (9) implies the two requirements with $a=1-\delta$, $b=(2/3)^r+\varepsilon$ whenever $`(2/3)^r<1-\delta-\varepsilon`$. For arbitrary $L$ take $D=\lfloor L^{1/(2r)}\rfloor$ and embed each local output by the same isometry, extending effects by zero. This preserves their cone membership and product optimum. The proof below applies directly to these embedded tests and yields the stated $\Omega(L^{1/(4r)})$ result. In particular for $`\varepsilon+\delta<1/3`$ one can take $r=1$.

### 6.1 Reduction to a scalar polynomial

We include the negative-dimension argument to make explicit how the degree changes under the filter. Let $C$ be a positive integer so large that

```math
 2(16rC+1)(b/a)^C\le 1/4.
```

Put $j=C(m+1)$, $T=16rj$ and $N=\lfloor(\lfloor\sqrt D\rfloor+1)/5\rfloor$. Only large $D$ matters. If $`T>N/2`$ we already have $`m+1>N/(32rC)`$. Otherwise average the polynomial

```math
 H(P)=\mathrm{Tr}\big[(\Lambda^*(B_r(P)))^j\big]
```

over $P\mapsto(U\otimes V)P(U\otimes V)^\dagger$ with independent uniform unitaries. Denote this average by $\bar H$. The formula for $E(P)$ uses four copies of the Hermitian variable $P$, so the polynomial is homogeneous of degree $t=4rj\le D$ in its entries. For a complex polynomial extension use $P$ on both sides of the test, and complexify any real-linear map on Hermitian matrices. Positivity on the instances gives

```math
 \bar H(P_{\mathrm{yes}})\ge a^j,\qquad
 0\le\bar H(P_d)\le 2^m b^j.
 \tag{10}
```

We show there is a univariate polynomial $g$ of degree at most $4t=T$ with $g(d)=\bar H(P_d)$ and $g(-1)=\bar H(P_{\mathrm{yes}})$. Here one may use the real part of the coefficients for real arguments.

Write a homogeneous degree- $t$ polynomial as $\mathrm{Tr}(Q P^{\otimes t})$ by expanding monomials. Unitary averaging replaces $Q$ by one commuting with $U^{\otimes t}$ on the $A$ factors and $V^{\otimes t}$ on the $B$ factors. For clarity, such an operator is a linear combination of independent permutations of the two sets of factors. To see this, its commutation extends to all invertible matrices on either side. Differentiate at the identity along skew-Hermitian generators, take complex linear combinations to get all generators and exponentiate, using polar decomposition. Apply the operator to $`e_1\otimes\cdots\otimes e_t`$ on each side. Commutation with diagonal phases forces the output into the span of the two independently permuted lists. Subtract the corresponding linear combination of permutations. The difference vanishes on this vector and, by invertible basis changes, on every pair of lists that are each linearly independent. These lists are dense for $t\le D$, and simple tensors span, proving the assertion.

For each such permutation pair, the trace on $P_d^{\otimes t}$ reduces to the embedded factors, because the permutations respect the embeddings. Expand the $t$ signed antisymmetrizers. Each term has weight $`(4!)^{-t}\prod_i\mathrm{sgn}(\pi_i)`$ for $`\pi_i\in S_4`$, times $d^{c(\tau)}$, where $\tau$ is their combined permutation followed or preceded by the two permutations of pairs, and $c$ counts cycles including fixed points. This trace formula counts basis assignments constant on cycles. Permuting blocks of two is even. Thus

```math
 \prod_i\mathrm{sgn}(\pi_i)=\mathrm{sgn}(\tau)=(-1)^{4t-c(\tau)}=(-1)^{c(\tau)}.
```

Replacing $d$ by $-1$ cancels every sign. The sum is one for each permutation pair, which is also its trace on any repeated rank-one product projector. This proves the asserted polynomial identity.

Now $f(x)=g(5x-1)/g(-1)$ satisfies

```math
 f(0)=1,\quad |f(i)|\le 2^m(b/a)^j\quad(1\le i\le N),\quad \deg f\le T.
```

By the elementary estimate proved in Section 7,

```math
 1\le 2^m(b/a)^j(T+1)\exp(T(T+1)/N)
 \le 4^{-(m+1)}\exp(T(T+1)/N).
```

The second inequality uses $T+1\le(16rC+1)^{m+1}$. Hence $(m+1)\log 4\le2(16rC)^2(m+1)^2/N$, proving Theorem 3. This uses an invariant polynomial in a projector, without assuming that the channel is efficient or invariant.

## 7. An elementary extrapolation estimate

If $f$ has degree at most $T\le N/2$ and $N\ge2$, then

```math
 |f(0)|\le (T+1)\exp(T(T+1)/N)\max_{1\le i\le N}|f(i)|. \tag{11}
```

Use the grid $x=0,\ldots,N-1$ for $f(x+1)$ and evaluate at $-1$. For $0\le k\le T$ define

```math
 U_k(x)=x^{\underline{k}}(x-N)^{\underline{k}},\qquad
 p_k(x)=\Delta^k U_k(x),\qquad \Delta u(x)=u(x+1)-u(x)
```

with falling factorials. The leading coefficient of $p_k$ is $(2k)!/k!$. Expanding the differences and shifting indices gives

```math
 \sum_{x=0}^{N-1}p_k(x)q(x)=(-1)^k\sum_{y=k}^{N-1} U_k(y)\nabla^k q(y),\qquad
 \nabla q(y)=q(y)-q(y-1).
```

The omitted boundary terms vanish because $U_k$ is zero at $0,\ldots,k-1$ and $N,\ldots,N+k-1$. Thus the $p_k$ are orthogonal for grid counting measure. With $q=p_k$ the backward difference is $(2k)!$, giving

```math
 \|p_k\|^2=(2k)!(k!)^2\binom{N+k}{2k+1},\qquad
 p_k(-1)=(-1)^k k!\frac{(N+k)!}{N!}.
```

The binomial sum counts subsets of $2k+1$ from $N+k$ elements according to their middle element, with summands $\binom yk\binom{N+k-1-y}k$. At $-1$ only the first term in the forward difference survives. Hence

```math
 \frac{p_k(-1)^2}{\|p_k\|^2}=\frac{2k+1}{N}\prod_{i=1}^k\frac{N+i}{N-i}.
```

For $i/N\le1/2$, $\log((N+i)/(N-i))\le4i/N$ by integration. Expand $f(x+1)$ in the orthonormalized basis, use Cauchy–Schwarz at $-1$, bound its grid norm by $\sqrt N\max_i|f(i)|$, and sum $2k+1$ to obtain (11).

## 8. Upper bound for the two promises in Theorem 3

For this family, a channel with $O_r(\sqrt D\log D)$ input qubits attains YES value one and NO value at most $(4/9)^r$. In particular it suffices for the constants derived from (9). It need not satisfy (9) for other effects or approximate all separable states.

Here is a self-contained version of the rectangular argmax estimate used for the construction. Let $0\le P\le I$ act on $A\otimes B$ with both dimensions $D$. Compress $P$ on one selected pair of registers, with identities elsewhere, to

```math
 \mathcal S=\mathrm{Sym}^k A\otimes\mathrm{Sym}^k B.
```

Its largest eigenvalue $\lambda$ satisfies

```math
 \lambda\le h(P)+\sqrt{D-1}/k. \tag{12}
```

Choose a unit top eigenvector $\psi$ of the compression and maximize $c=|\langle\psi|x^{\otimes k}y^{\otimes k}\rangle|$ for unit $x,y$. It is positive since powers span symmetric tensors, as follows by equating polynomial coefficients. Fix phase so the overlap equals $c$. Contract all but the selected pair against the other $x,y$ factors, leaving $\eta$.

For unit $p\perp x,q\perp y$, expand the overlap using $x+zp,y+wq$ normalized separately. The linear coefficients vanish by maximality in every complex direction, giving $`\eta=c\,xy+\zeta`$ with $\zeta\in x^\perp\otimes y^\perp$. To bound its mixed coefficient put $z=t e^{i\theta}$, $w=t e^{i(\phi-\theta)}$ and average the real part of the overlap over $\theta$. It is at most $c$. Its expansion is

```math
 c+t^2\left(k^2\mathrm{Re}(e^{i\phi}\langle\zeta|pq\rangle)-kc\right)+O(t^3).
```

The pure quadratic terms average out. Maximizing over $\phi$ bounds every product overlap of $\zeta$ in modulus by $c/k$, so all its Schmidt coefficients are at most $c/k$ and $`\|\zeta\|\le c\sqrt{D-1}/k`$. Testing the eigenvector equation against the maximizing powers gives $\lambda c=\langle\eta|P|xy\rangle$. This proves (12).

Take $k=\lceil3\sqrt D\rceil$. For each of the $2r$ output copies of $H$ use a separate input space $\mathcal S$, include it isometrically in the full tensor power, and retain just one $AB$ pair. If the dimension is not a power of two, embed the input subspace in qubits, measure membership and replace out-of-subspace inputs by a fixed valid input. This costs at most $\lceil4rk\log_2 D\rceil$ qubits in total. A rank-one product YES projector is realized perfectly by the corresponding powers. On NO, $B_r(P)\le P^{\otimes 2r}$ after regrouping. The adjoint applied to this upper bound is a tensor product of positive compressions, each of norm at most $1/3+1/3$ by (12). This bounds even entangled channel inputs by $(4/9)^r$. For every fixed $r$ this matches the power of $D$ in the lower bound, up to the logarithm, for the YES and NO thresholds used to derive the corollary.

## 9. Scope and comparison with earlier results

* [Physics Commons PC-244](https://openrsi.foundation/openrsi-physics/commons/p/PC-000244/) asks for equality or strict containment in the ordinary model. Its suggested restricted-verifier direction motivates Section 4. [Kobayashi, Matsumoto and Yamakami](https://arxiv.org/abs/quant-ph/0110006) introduced the multiple-certificate comparison. [IQOQI Problem 44](https://oqp.iqoqi.oeaw.ac.at/complexity-of-the-separability-problem/) also discusses weak membership for explicit density matrices. The results here concern support values and circuit verifiers, and leave general weak membership unresolved.
* [Harrow and Montanaro](https://arxiv.org/abs/1001.0017), Protocol 2 and Lemmas 5–6, give the fair mixture, separable acceptance and soundness bound $1-(1-s)^2/100$. [Soleimanifar and Wright](https://arxiv.org/abs/2201.01824) developed the Schmidt induction. [Beckey, Jeronimo and Wu](https://arxiv.org/abs/2607.21477), Theorem 1.1 and Proposition 7.1, give the exact product-test curve at fixed closest-product overlap and $1-(1-s)^2/4$ for the fair mixture. Equations (1)–(3) use their techniques. Theorem 1 uses the same orthogonal leaf probabilities to bound both branches. The matching verifier, the bias optimization and (5) concern the joint protocol. At $s=1/3$ the cited proposition gives $8/9$ versus the exact $5/6$ here.
* [Barak, Brandão, Harrow, Kelner, Steurer and Zhou](https://arxiv.org/abs/1205.4484), equations (9.24)–(9.27) and Lemmas 9.5–9.6, already use the filtered product test, its identical-vector decomposition and the bipartite $(1+s)/2$ bound in their 2-to-4 norm reduction. Section 4 gives the capped sharp version for arbitrary block count and spells out a bounded-error uniform circuit consequence. No novelty is claimed for the filter itself, the many-to-two collapse or separable parallel repetition.
* The subset recurrence in Section 5.1 is elementary Johnson scheme counting. See [Czechlewski et al.](https://arxiv.org/abs/1109.3904) for the Johnson scheme in quantum information and [Johnson and Viola](https://arxiv.org/abs/1305.1342) for swap sums in Werner-state extension questions. Here each message is a four-factor alternating space. Equation (8a) and the distinguished-message calculation bound a filtered test on such messages.
* [Bostanci et al.](https://arxiv.org/abs/2609.02865), Sections 4–6, give the four-factor antisymmetrizer, the negative-dimension polynomial method, a quantum oracle separation and the exponential input-qubit obstruction for trace-distance disentanglers. Section 6 adapts their method to the smaller class of tests in (9). Its dimension exponent accounts for both the two-block message and $r$ repetitions. The trace-distance theorem alone does not imply a lower bound for a weaker testing requirement. [Grewal, Mutreja and Tomer](https://arxiv.org/abs/2610.06760) give a classical oracle separation using a different construction. Neither oracle is used to claim an ordinary class separation here.
* The rectangular bound (12) is a special case of [Jeronimo, Wu and Xu](https://arxiv.org/abs/2608.02590), Proposition 3.10 and Appendix A. Their general trace-distance channel uses $O_\varepsilon(\sqrt L\log L)$ input qubits for fixed positive error. The smaller upper bound here serves only the two promises of Theorem 3. [Gay et al.](https://arxiv.org/abs/2609.11854) apply bosonic argmax techniques to pure-state consistency and separate measurements on copies. Theorem 2 concerns a different joint measurement. The estimate in Section 5.1 controls near-perfect acceptance and leaves open the exact relaxation value above the threshold.
* [Jeronimo, Wu and Xu](https://arxiv.org/abs/2612.22902), Corollary 1.5, give the QMA collapse when **both** effects satisfy the relevant LOCC, separability or PPT restriction. See also [Bakshi and Rozos](https://arxiv.org/abs/2612.27178) for LOCC. In Sections 4–6 only acceptance has the decomposition imposed here. For example, even $(I+F)/2$ has a complement whose partial transpose has a negative eigenvalue in dimension greater than one, since $F$ partially transposes to an unnormalized maximally entangled projector.

The lower bounds allow arbitrary local rotations and impose a common decoder. They do not rule out changing the verifier with the problem instance. The exact optimization ranges over finite effects of unrestricted dimension. Neither argument supplies a complexity-class lower bound against ordinary QMA.

## 10. Reproducibility

Run `python3 verify_all.py` with Python 3.8 or newer and the standard library. It uses explicit failures, rejects optimized execution and has no external inputs. It checks polynomial identities, rational root enclosures and circuit constants, evaluates product-test examples by explicit swaps, checks antisymmetric and block permutation identities, tests the cross-swap bound by rational elimination on 1,836 occupation blocks, and verifies the finite-difference formulas on small full grids. Its negative controls must be rejected. These computations check the indicated identities and examples. The proofs above carry the quantifiers over all dimensions and all channels. This is a partial mathematical result and has no Lean verification of PC-244.
