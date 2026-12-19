# What propagates at the geometric edge of a Haar circuit?

**Partial solution to [PC-11799](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11799).** The operator norm has a strictly subluminal upper cone at every fixed local dimension. At the geometric edge the two norms have **strictly different typical exponential rates**. This separation persists on an open interval of fixed rays, where both norms vanish. At the other end of the problem, the whole diffusive Hilbert–Schmidt front is typical, giving an order-one operator-norm lower bound up to and throughout that front. The speed between these regimes remains undetermined.

## 1. Statements and conventions

Consider a chain of $q$-dimensional sites, fixed $q\ge2$, and the circuit $U(t)$ through $t$ alternating even and odd nearest-neighbor matchings, with every gate an independent Haar $U(q^2)$ matrix. Use sites per layer, natural logs, normalized trace $\tau$, and

```math
 N_\infty(x,t)=\|K(x,t)\|_{\rm op},\qquad N_2(x,t)=\tau(K^\dagger K)^{1/2}.
```

More generally let $N_a=\tau(|K|^a)^{1/a}$ for $`2\le a<\infty`$. Here $`K=[U(t)^\dagger W U(t),V_x]`$, where $W$ at site zero and $V_x$ at $x$ are fixed traceless Hermitian observables of operator norm one. Write $w=\tau(W^2)$ and $z=\tau(V_x^2)$, both at least $1/q$. The probe may also be chosen deterministically for each site. Put

```math
 d=q^2-1,\quad p=\frac{q^2}{q^2+1},\quad b=2p-1=v_B,\quad
 \sigma^2=4p(1-p),\quad R=|x|.
```

Each finite calculation is on a chain containing all relevant causal cones with room to spare. Tensoring an identity changes neither norm. This implements the infinite-chain limit first. Number the layers in the order they act on the observable. Reversing time and taking adjoints preserves the independent Haar laws, with either initial matching allowed. For $t\ge1$ the reachable interval is $[1-t,t]$ or $[-t,t-1]$. Both norms are zero outside it. All almost-sure assertions below use summable error bounds, so no coupling across depths is required. Positive constants denoted by $C,c$ can change from line to line, with dependence on $q$ understood.

**A. Operator upper cone (Section 2).** There are $`\lambda>0`$ and $`b<v_*<1`$ depending only on $q$ such that

```math
 \mathbb E N_\infty(x,t)\le C_q e^{-\lambda(R-v_* t)}.
 \tag{1}
```

For $q=2$ one may take $`v_*<19979/20000=0.99895`$. In particular, simultaneously at $`R/t\ge v_*+\epsilon`$, the norm is eventually exponentially small almost surely. This follows by Markov's inequality and a union bound.

**B. Exact edge exponents and separation (Sections 3–5).** There are deterministic constants

```math
 -\infty<\ell_2<\ell_\infty<0,\qquad \ell_2<\tfrac12\log p,
```

with finite-block formulas in (8). Almost surely, for $2\le a\le\infty$, along **every reachable** sequence with $R/t\to1$,

```math
 t^{-1}\log N_a(x,t)\to\ell_a .
 \tag{2}
```

More quantitatively, almost surely for all sufficiently small fixed $`\delta>0`$,

```math
 \limsup_t\ \sup_{\substack{x\ {\rm reachable}\\R\ge (1-\delta)t}}
 \left|t^{-1}\log N_a(x,t)-\ell_a\right|
 \le C_q\sqrt{\delta\log(e/\delta)} .
 \tag{3}
```

In fact for $`2\le a<a'\le\infty`$ the edge exponents obey

```math
 \ell_{a'}-\ell_a\ge c_q(1/a-1/a')>0 .
```

Thus for some $`\delta_q,c_q>0`$, eventually throughout the reachable strip $R\ge(1-\delta_q)t$,
$`N_\infty/N_2\ge e^{c_q t}`$ and $`N_\infty\le e^{-c_q t}`$. This rules out a subexponential comparison even on some fixed rays of speed strictly below one.

**C. Typical inner front (Sections 6–7).** With $\Phi$ the standard normal distribution function, almost surely

```math
 \sup_x\left| N_2(x,t)^2-2wz\,\Phi\left(\frac{bt-R}{\sigma\sqrt t}\right)\right|\longrightarrow0 .
 \tag{4}
```

Since $`N_2\le N_\infty\le2`$, both norms are order one uniformly for $R\le bt+L\sqrt t$ for each fixed $L$. In particular any sharp order-one speed lies in $`[b,v_*]`$. For example the outermost radius exceeding a fixed threshold in $(0,\sqrt{2}/q)$ has almost-sure liminf speed at least $b$ and limsup speed at most $`v_*`$.

**D. Decay just outside the inner front (Section 8).** For $h=R-bt\ge0$, given any $`\epsilon>0`$, almost surely eventually uniformly on $0\le h\le\delta_\epsilon t$,

```math
 \left|\log N_2(x,t)+\frac{h^2}{4\sigma^2t}\right|
 \le \epsilon\,\frac{h^2}{t}+C_{\epsilon,q}\log t.
 \tag{5}
```

For individual sequences the sharper consequence is

```math
 \frac{t}{h^2}\log N_2(x,t)\ \xrightarrow{\ \mathrm{prob.}\ }\ -\frac1{4\sigma^2}
 \qquad\text{whenever}\quad h/\sqrt t\to\infty,\quad h/t\to0 .
```

The convergence holds almost surely if also $h/\sqrt{t\log t}\to\infty$. The lower sides of these estimates apply to $\log N_\infty$ as well. Everywhere reachable both norms are eventually at least $e^{-C_qt}$ almost surely.

**Corollary on moments.** Every fixed finite normalized Schatten norm of order at least 2 has order-one speed exactly $b$. For each fixed $`\epsilon>0`$ the norms even go to zero uniformly at $R/t\ge b+\epsilon$ when the order $a(t)\ge2$ grows as $o(t)$. Indeed Section 8 gives exponential decay of $N_2$ there, and the singular values satisfy

```math
 N_2\le N_a\le 2^{1-2/a}N_2^{2/a},\qquad
 q^{-(2t+1)/a}N_\infty\le N_a\le N_\infty .
```

The dimension estimate uses only the support of the commutator. Consequently at $a(t)\ge c t$ for any fixed $`c>0`$, convergence to zero in probability is equivalent to that for the operator norm. This specifies the moment scale at which the remaining question has to be resolved if one uses normalized Schatten norms.

### Comparison with the proposal and sources

[Nahum, Vijay and Haah, Phys. Rev. X 8, 021014 (2018)](https://doi.org/10.1103/PhysRevX.8.021014), in particular [Sections II, IV C and VI of the preprint](https://arxiv.org/abs/1705.08975), give the annealed walk and OTOC, a fluctuating hydrodynamic argument, bounds away from the front including a modified-ring estimate, and explicitly identify the missing operator upper bound. [von Keyserlingk, Rakovszky, Pollmann and Sondhi](https://arxiv.org/abs/1705.08910) also obtain the averaged diffusion and study typicality numerically. The walk for the **mean** is used and rederived below. The argument for (4) handles the actual open infinite chain, including the front. [Fefferman, Ghosh and Zhan](https://arxiv.org/abs/2407.19561) prove Haar anti-concentration and an inverse-exponential lower bound for qubit channel influence. We use a fixed-dimensional small-ball argument in the same spirit, for a prescribed commutator. The upper cone, separated typical rates, and lower bounds near $b$ address different information than single-qubit output distinguishability. These comparisons are to the cited results, without a claim of exhaustive priority.

The proposed small-chain fit is unnecessary for these bounds. **What remains open here** is whether $N_\infty$ goes to zero in probability on every fixed ray above $b$, or there is order-one propagation on some such ray. Neither a sharp speed nor a full rate function in the intervening region is proved. An exponential ratio where both quantities decay does not decide this dichotomy.

## 2. A half-chain estimate with a strict velocity improvement

Reflect to $x\ge0$. Let $D_i(A)$ be the operator-norm distance to the algebra strictly left of site $i$. Then $`N_\infty\le2D_x(A_t)`$ for the evolved observable $A_t$. Gates off the cut preserve $D_i$. For a gate on $(i-1,i)$ remove local unitaries on its two sides, which preserve both input distances $`D_i,D_{i-1}`$ and the output distance. Suppose the remaining unitary $G$ has eigenphases on an arc of width $u\le\pi/2$. For $c\ge0$,

```math
 \|G^\dagger XG-cX\|_\infty\le
 \sqrt{1+c^2-2c\cos u}\ \|X\|_\infty .
```

Indeed a contraction is an average of two unitaries by singular value decomposition. For unitary $X$, after centering the phases, $G$ and $X^\dagger G^\dagger X$ each move every unit vector by spherical angle at most $u/2$ in the real inner product. Their product thus has real part at least $\cos u$. This proof includes arbitrary spectator spaces. Subtract a best approximant strictly left of $i-1$, which commutes with $G$, and use the triangle inequality modulo the algebra left of $i$. Thus

```math
 D_i(A')\le aD_{i-1}(A)+cD_i(A),\qquad a=\sqrt{1+c^2-2c\cos u}.
 \tag{6}
```

For every gate the choice $a=1,c=0$ works, also when no short arc is available.

For $`0<r<1`$ choose $c=\cos u-r\sin u/\sqrt{1-r^2}$ if $`\cos u>r`$, and zero otherwise. Then $a+rc$ equals

```math
 g_r(u)=
 \begin{cases}\sqrt{1-r^2}\sin u+r\cos u,&u<\arccos r,\\
 1,&\text{otherwise}.\end{cases}
```

Use $u=\pi/2$ for the trivial estimate. Write $F(r)=\mathbb E g_r$ and choose a constant upper bound $F\ge F(r)$ with $`r<F<1`$. This is possible at all $q$, since a neighborhood of the identity has positive Haar measure. Set

```math
 \lambda=-\tfrac12\log(rF),\qquad \mu=\tfrac12\log(F/r),\qquad v_*=\mu/\lambda .
```

Let $H_s(i)$ denote the expected distance immediately after crossing cut $i$ at layer $s$. Its two predecessors in (6) are $H_{s-1}(i-1)$ and $H_{s-2}(i)$ since the cut was idle one layer. Use initial distances at fictitious times $0,-1$. Independence and
$\mathbb E(a e^{\lambda-\mu}+c e^{-2\mu})\le1$
give $H_s(i)\le e^\mu e^{\mu s-\lambda i}$ by induction, since the initial distance is at most $\mathbf 1_{i\le0}$. This also bounds the idle cuts. This proves (1), increasing $F$ toward one if needed to ensure $`v_*>b`$.

For an explicit choice in all dimensions, use $r=1/4$. The probability of $`\|G-I\|_\infty\le1/4`$ is at least $9^{-2q^4}$. A maximal $1/4$-separated set of unitaries gives a cover, and disjoint open balls of radius $1/8$ around these centers lie in the radius- $9/8$ ball of the real $2q^4$-dimensional matrix space. Compare volumes, then use Haar invariance for the covering balls. On this event $`\|G^\dagger XG-X\|_\infty\le\|X\|_\infty/2`$, so the same recurrence works with $a=1/2,c=1$ there, and $a=1,c=0$ elsewhere. One may take $F=1-9^{-2q^4}/4$.

### 2.1. A certified qubit constant

Here is the measure calculation, consistent with [Watts, O'Connor and Vala, equations (5), (6), (26)](https://doi.org/10.3390/e15061963). Up to local gates and overall phase one can use
$`\exp[-i(a X\otimes X+b' Y\otimes Y+c' Z\otimes Z)/2]`$
with the Pauli matrices. Write $`a_1,a_2,a_3`$ for the sorted absolute parameters after reduction modulo $\pi$ into $[-\pi/2,\pi/2]$. Their density on $`\pi/2\ge a_1\ge a_2\ge a_3\ge0`$ is

```math
 \frac{96}{\pi}P,\qquad P=\prod_{i<j}\sin(a_i+a_j)\sin(a_i-a_j).
```

For completeness, the antiunitary $(Y\otimes Y)$ times complex conjugation squares to one. The Bell eigenvectors of the three Pauli products can be phased to be fixed by it. Local $SU(2)$ pairs commute with it by $Y\bar U Y=U$, and in this basis fill $SO(4)$ by connectedness and the six independent infinitesimal generators. Any unitary is $`O_1\mathrm{diag}(e^{i\theta_j})O_2`$ with real special orthogonals. Indeed the commuting real and imaginary parts of $U^T U$ are real symmetric and can be simultaneously diagonalized. Taking diagonal square roots leaves a real orthogonal factor, with signs adjustable. The invariant volume in these coordinates has factor $`\prod_{j<k}|\sin(\theta_j-\theta_k)|`$. For each pair the two real infinitesimal skew rotations give, after translating the tangent space to the identity, the two planar directions $`1,e^{i(\theta_j-\theta_k)}`$ up to signs. Diagonal directions give unit Jacobian. Off the repeated-square-eigenvalue set the number of representations is constant by permutations and signs. The four phases are a common phase plus the four signed half-sums of the three parameters (sign triples of product $-1$, up to a global sign). This full-rank linear parametrization on period $4\pi$ tori covers the phase torus with constant multiplicity. The six differences give the stated sine product in absolute value. A shift by $\pi$ inserts a local Pauli product up to phase. Sorting and folding preserve the absolute density. For normalization, $16P$ is the determinant with rows $`(1,\cos 2a_i,\cos 4a_i)`$. On the ordered simplex its integral equals

```math
 \frac\pi2\int_{0<c'<b'<\pi/2}
 (\cos 2b'\cos 4c'-\cos 4b'\cos 2c')\,db'\,dc'=\frac\pi6.
```

The first equality follows by expanding the determinant and sorting the three variables in the product of a one-variable integral and an ordered two-variable integral. The other one-variable integrals of cosines vanish. The phase width is at most $`u=a_1+a_2`$ by the six differences.

Take $r=1/20$. On $`u\le L=38/25<\arccos r`$, the gain $1-g_r$ is at least $1-(799/800)\sin u-r\cos u$. Substitute $`x'=a_1-a_2,\ y'=2(a_2-a_3),\ z'=2a_3`$. The Jacobian is $1/4$, and $u=x'+y'+z'$. The verifier proves

```math
 1-\mathbb E g_r\ \ge\frac{24}{\pi}
 \int_{x',y',z'\ge0,\ u\le L}P\big[1-(799/800)\sin u-r\cos u\big]\,dx'\,dy'\,dz'
 >0.0015785527.
 \tag{7}
```

It expands into exponentials, using degree 68 Taylor polynomials. Each phase is bounded by $7L$, the sum of absolute coefficients by $1+799/800+r$. For a frequency $k$ the integral of $(k\cdot x')^n/n!$ (vector notation) equals $L^{n+3}h_n(k)/(n+3)!$, by the monomial integral, where $h_n$ is the complete homogeneous polynomial. Taylor's integral remainder contributes at most $(7L)^{69}/69!$ per exponential before multiplying by volume. The rational bounds on $\pi$ use the alternating series and $\pi/4=4\arctan(1/5)-\arctan(1/239)$, verified by the tangent addition law. With $F=998426/10^6$, the final integer comparison is $`F^{39979}<r^{21}`$.

## 3. Fixed-dimensional tools and the edge transfer

### 3.1. Small balls and logarithms

We record the elementary uniformity needed below. For a fixed unitary group and bounded degree in entries and conjugates, a scalar polynomial restriction $f$ satisfies

```math
 \Pr(|f(G)|\le s\|f\|_{\sup})\le C s^\alpha\quad(0<s<1)
```

for Haar $G$ and nonzero $f$. Indeed cover the group by finitely many translated Cayley charts $(I+iH)(I-iH)^{-1}$ on bounded open cubes of Hermitian coordinates. Haar density is bounded there by smoothness, and clearing denominators gives polynomials of bounded degree with denominators bounded above and away from zero. On the finite-dimensional restriction space the supremum on each cube is an equivalent norm by real analyticity and connectedness. On a cube the sublevel estimate follows by induction on dimension. In one variable, a set of relative length $m$ supplies $D+1$ points spaced by at least a constant times $m/(D+1)$ by successive deletion, for degree bound $D\ge1$. Interpolation bounds the supremum by $C_D m^{-D}$ times the bound on the set. In higher dimensions take a slice at a maximizing last coordinate, and apply induction to exclude the base points where that slice is below $\sqrt s$ times the maximum. On every remaining fiber apply the one-variable estimate with $\sqrt s$. For complex values one may also use a rotated real part at a maximizer.

This works unchanged for a norm of a vector-valued polynomial, by a norm-one linear functional attaining the norm at a maximizer. Constants are independent of the target space. Consequently the log loss from the supremum has a uniformly bounded positive exponential moment at some exponent $`\alpha_0>0`$. If $m$ independent Haar variables each enter with bounded individual degree, replacing prescribed values by fresh Haar values successively gives a loss at most $C m+u$ in the log norm except with probability $\le e^{-c u}$, by conditioning at each draw and multiplying exponential moments. The prescribed point can depend on data conditioned on before the draws.

We also use concentration of $`Y=\log\|f(G_1,\ldots,G_m)\|`$ about its mean, for a nonzero such polynomial. It is integrable by the preceding argument. Expose the variables successively. Each Doob difference is a conditional average of the change when one coordinate is resampled, using the same future in both terms. Conditional on all the other coordinates that change is the difference of two log losses from the same supremum. Null exceptional fibers may be discarded by the small-ball bound and Fubini. Jensen's inequality thus bounds the conditional exponential moment of the absolute difference uniformly. Since the Doob differences are centered, Taylor expansion then gives

```math
 \mathbb E e^{s(Y-\mathbb EY)}\le e^{C m s^2},\qquad |s|\le c .
```

In particular deviations $u$ have two-sided probability at most $2e^{-c'\min(u^2/m,u)}$. Only fixed one- and two-site group sizes and degrees are used.

### 3.2. The transfer and its typical rate

Let $`T_0=I,T_1,\ldots,T_d`$ be a Hermitian orthonormal basis in normalized trace. Use $\mathcal T$ for the complex traceless subspace. Conjugation on it is irreducible. Indeed a complex invariant subspace is closed under commutators by differentiation. Commuting with diagonal matrices, or averaging over diagonal phases, isolates any nonzero off-diagonal matrix unit. A nonscalar diagonal matrix yields one by a commutator. Permutations and commutators then give the entire space. This holds at every size. Hence a conjugation matrix $O$ on this basis (excluding $I$) has
$`\mathbb E O_{ij}O_{kl}=\delta_{ik}\delta_{jl}/d`$
by averaging rank-one operators, since a commuting operator is scalar. This argument also applies on two sites with $d$ replaced by $q^4-1$.

For a gate acting from a left input onto a fresh right site, retain the right-traceless part

```math
 M_G(v)=(1-E_{\rm right})G^\dagger(v\otimes I)G
     =\sum_{j=1}^d C_{j}(v)\otimes T_j .
```

Here $E_{\rm right}$ traces out the right site with normalized trace and restores the identity. Iterating on the last factor for $m$ independent gates leaves $m$ emitted sites and one active site. Write
$`M_{[m]}(T_i)=\sum_j C^{[m]}_{ji}\otimes T_j`$
and $`L_a(m)=\max_{i,j}\|C^{[m]}_{ji}\|_a`$, with normalized Schatten norms for $2\le a\le\infty$. Take $L_a(0)=1$. This is exactly the fastest path. Once the right site is identity a contribution cannot catch the extreme site. Gates behind the moving site can all be postponed to the end, because after emission they are disjoint from every subsequent transfer gate. They preserve all the norms. The final active coefficients can equivalently be extracted from the unprojected staircase conjugation, since discarded terms have identity at its tip. In particular $L_a(m)\le\sqrt q$ by normalized trace duality on the last factor and the operator norm of the input, and the all-SWAP choice gives one. We will also use the dimension-independent estimate
$`\|(\mathrm{id}\otimes\tau)(X(I\otimes D))\|_a\le\|D\|_\infty\|X\|_a`$.
It follows by multiplication and contractivity of normalized partial trace, which with the identity restored is an average of unitary conjugations.

Write $`a_m=\mathbb E\log L_a(m)`$, suppressing the norm index. The formulas for the rates are

```math
 \ell_a=\lim_m a_m/m=\inf_{m\ge1}\frac{a_m+\log d}{m},
 \qquad
 \frac{a_m-C_q}{m}\le\ell_a\le\frac{a_m+\log d}{m}.
 \tag{8}
```

In fact concatenation gives $`L_a(m+n)\le d L_a(m)L_a'(n)`$ by the tensor product norm. Conversely insert an independent one-site Haar conjugation $O$ at the joint, absorbable into the next Haar gate. With external indices $i,j$ maximizing the two blocks at suitable internal indices, the resulting entry is
$`\sum_{k,l}O_{lk} C^{[m]}_{ki}\otimes C'^{[n]}_{jl}`$.
Its supremum over $O$ is at least $`L_a(m)L_a'(n)/\sqrt d`$ by scalarizing at a maximizing tensor coefficient and applying the orthogonality above. Section 3.1 bounds the mean log loss by a constant. Thus $`a_{m+n}\ge a_m+a_n-C_q`$. For clarity, $a_m+\log d$ is subadditive, so its ratio to $m$ tends to its infimum by dividing into equal blocks plus a remainder. Iterating the lower inequality on multiples of $m$ gives the other bound in (8). Finiteness follows also from the all-SWAP evaluation. Section 3.1 gives exponential concentration at every fixed linear deviation from $m\ell_a$.

For $W$ acting on the left member of the first pair and $V$ at the extreme right after $m$ steps, $`N_a\le C_q L_a(m)`$. The reverse comparison up to a log loss with exponential tail holds in a coupling. Insert independent local Haar rotations of the input and final probe, which preserve the law by Haar invariance. There is a choice with norm at least $`c_q L_a(m)`$. To see this, first apply a norm-one functional at a maximizing entry and use orthogonality on the input vector of length $\sqrt w$ to produce a coefficient of norm at least $`\sqrt{w/d}\, L_a(m)`$. Scalarize the emitted sites with a norming functional for this coefficient. This gives a traceless active matrix $D$ of normalized 2-norm at least that large. By orthogonality and basis completeness,
$`\mathbb E_U\|[D,U^\dagger V U]\|_2^2=2z(1+1/d)\|D\|_2^2`$.
Here $`\sum_{i=0}^d T_i X T_i=q^2\tau(X)I`$, by matrix units. The active 2-norm after the functional contraction is at most a constant depending on $q$ times the original $a$-norm. Indeed extract each of the $q^2$ active coefficients by the preceding partial trace estimate and apply the norm-one functional. Apply Section 3.1 to the two rotations. For the other initial matching the extreme right site is $m-1$. Setting the first gate touching $W$ to identity gives the aligned length $m-1$ lower estimate with one more log loss. The upper bound for this case is included in Section 5.

Equation (1) already implies $`\ell_\infty<0`$. To see $`\ell_2<\frac12\log p`$, follow the total squared 2-norm retained under the projected transfers from each basis input. At each step the conditional mean retention fraction is $p$ by two-site irreducibility and dimension counting. The fraction is uniformly small in a fixed neighborhood of the identity for every possible normalized input with spectators, by the norm of $M_G$. Strict concavity therefore bounds the conditional expected square root of the fraction by some $`\rho<\sqrt p`$ uniformly (use the tangent at $p$). Summing the resulting expected norms over the $d$ inputs gives $\mathbb E L_2(m)\le d\rho^m$, as claimed.

## 4. Why the two typical exponents differ strictly

We prove a stronger comparison for every $`2\le a<a'\le\infty`$. The idea is to find blocks for which nearly all of a transfer entry lies in a proper row subspace. The estimate must survive conditioning on other blocks, even in operator norm.

For a block of $l$ gates, write $`D_{ji}=C^{[l]}_{ji}`$ for its emitted matrices. We construct a particular block with these two properties.

1. The $d^2$ matrices $D_{ji}$ are linearly independent.
2. There is a projection $P_{\rm bad}$ on its emitted space of normalized rank at least $1/3$ such that $`P_{\rm bad}D_{ji}=0`$ for all $i,j$.

### 4.1. Buffers

Expand each emitted site in the $T_i$ basis. Its label selects a linear matrix on the active space $\mathcal T$. For $G=\exp(i\pi S/4)$ with $S$ the swap, these matrices are nonzero scalar multiples of the identity for label zero and of $[T_i,\cdot]$ for the traceless labels. This follows by expanding $(I-iS)(v\otimes I)(I+iS)/2$ and using $`S=q^{-1}\sum_i T_i\otimes T_i`$. From any nonzero $v$, the span of products of exactly $d$ such matrices applied to $v$ fills $\mathcal T$. The span grows until invariant because the identity is available, and the commutator argument in Section 3.2 excludes a proper invariant subspace. The same holds for adjoints.

Call $d$ successive copies of this gate a buffer. Denote its matrices on the active space, indexed by emitted label strings, by $B_s$. In particular for any nonzero linear map $F$ out of $\mathcal T$ the map $`v\mapsto(F B_s v)_s`$ is injective. For any nonzero $Z\in\mathcal T$, the map from covectors $`\varphi\mapsto(\varphi B_s Z)_s`$ is injective as well.

### 4.2. A middle piece that suppresses rows

Let $P_0=|0\rangle\langle0|$, $J=2P_0-I$, $Z=J-\tau(J)I$. For any projection $P$ and $Q=I-P$ the gate $P\otimes J+Q\otimes I$ gives exactly

```math
 v\longmapsto (PvQ+QvP)\otimes Z
```

after active projection. Start with $P=P_0$. The emitted map is nonzero, and the continuing matrix is fixed up to scale.

* For $q\ge3$ follow by the same type of gate with $P$ projecting onto $(|0\rangle+|1\rangle)/\sqrt2$. Applied to $Z$ the emitted matrix has diagonal $1,-1,0,\ldots,0$ and no off-diagonal entries. The emitted row has only two possible values.
* For $q=2$, between two filters with $P=P_0$ insert a gate rotating $|01\rangle,|10\rangle$ through $\pi/4$ and fixing the other basis vectors. Conjugating $Z\otimes I$ gives diagonal $(1,0,0,-1)$ and the two equal off-diagonal entries of absolute value one between $01$ and $10$. The final filter keeps only off-diagonal terms in the second qubit. This also kills the term discarded by the preceding active projection. Thus on these two emissions only rows $01,10$ occur, with a nonzero continuing factor $Z$.

The resulting middle piece factors as $v\mapsto F(v)\otimes Z$ with nonzero emitted map $F$, and has the asserted missing rows (fraction $1-2/q$ for $q\ge3$ and $1/2$ for qubits). Surround it by one buffer on each side. The missing rows still give property 2 by tensoring identities on all other emissions. For property 1, each emitted matrix $D_{ji}$ is the tensor product of the emission from the left buffer and middle piece on input $T_i$ and the right-buffer emission starting at $Z$ and ending at output index $j$. These two families are individually linearly independent by the two injectivity statements for the buffers. Their tensor products are therefore independent.

### 4.3. Uniformity under other row restrictions

Fix a small number $`\gamma>0`$. On some open neighborhood of this block, for all $2\le a\le\infty$ and arbitrary spectator matrices $X_{ji}$,

```math
 \left\|\sum_{j,i} P_{\rm bad} D_{ji}\otimes X_{ji}\right\|_a
 \le\gamma\left\|\sum_{j,i}D_{ji}\otimes X_{ji}\right\|_a .
 \tag{9}
```

Indeed the finite Gram matrix in normalized trace stays invertible with bounded inverse. Its dual matrices, giving coefficient extraction by normalized trace pairing, stay bounded in operator norm. Hence each $`\|X_{ji}\|_a`$ is bounded by a fixed multiple of the norm on the right before multiplying by $\gamma$. The left side is at most $`d^2\max\|P_{\rm bad}D_{ji}\|_\infty\max\|X_{ji}\|_a`$. Shrink the neighborhood using continuity and property 2.

Divide the staircase into disjoint blocks of this fixed size. The number $g$ in this neighborhood is at least $c_q m$ except with exponentially small probability by independence and positive Haar measure, once $\gamma$ has been fixed. Take any full emitted entry $C^{[m]}_{ji}=C$. With respect to any one of the $g$ blocks it has the form in (9), up to ordering of tensor factors, by transfer concatenation. Even after left multiplication by projections on **other** blocks it has this form, with changed spectator matrices. Thus projecting onto specified bad rows at $k$ of these blocks and onto complementary rows at the others costs at most $`\gamma^k\|C\|_a`$ in $a$-norm, by applying (9) successively and then contracting.

Let $P_{\rm few}$ keep row patterns with at most $g/6$ bad blocks. Its normalized rank is at most $e^{-c g}$ for an absolute $`c>0`$ by the lower binomial tail, since under uniform row counting the bad indicators are independent with probability at least $1/3$. The triangle inequality gives

```math
 \|(I-P_{\rm few})C\|_a\le 2^g\gamma^{g/6}\|C\|_a.
```

Choose $\gamma=2^{-12}$ so this is at most $`2^{-g}\|C\|_a`$. By Hölder on the singular values and the rank bound,

```math
 (1-2^{-g})\|C\|_a
 \le\|P_{\rm few} C\|_a
 \le e^{-c g(1/a-1/a')}\|C\|_{a'}.
```

Apply this to an entry realizing $L_a(m)$. Passing to the deterministic limits in probability from (8) proves the strict comparison with a constant independent of the norm indices.

## 5. From the edge to a strip of rays

Use the centers of the gates containing the right endpoint. An operator supported up to the current pair, with zero partial trace over that pair, splits after the gate into the term with traceless right member and the term with identity right member. The latter is traceless on the left member. Call these choices $+$ and $-$, respectively. Under the next matching they move the center by $+1$ or $-1$. Iterate **linearly** even when paths reunite. At the start the center is $\pm1/2$. At the end the rightmost occupied site is within $1/2$ of the next center. Thus a path contributing at $x\ge0$ has at most $(t-x+1)/2$ minus steps.

Either split alone costs at most 2 in norm, by contractivity of partial trace with identity restored. In a run of pluses pay this bound for the first step. Each subsequent gate of that run sees a fresh right site. The resulting length- $m$ transfer, including arbitrary spectators on the left, costs at most $`C_q L_a(m)`$. Expand the active input in the fixed basis, bound each coefficient by partial trace duality and use tensor product norms. As before, gates wholly behind the run can be postponed to its end. Both input and output coefficient estimates cost constants depending only on $q$. There are at most $j+1$ runs with $j$ minuses, and their retained lengths total at least $t-2j-1$. For each **fixed** path the retained gate sets are disjoint and independent. By (8) and the exponential moment bound in Section 3.1, its log norm is bounded above by

```math
 \ell_a t+C_q(j+1)+Y,\qquad
 \Pr(Y>u)\le \exp[-c_q\min(u^2/t,u)]
```

where $Y$ is the sum of centered log transfers. The final commutator costs at most another factor two. For fixed small $`\delta>0`$ and large $t$, at most $`\exp[C t\delta\log(e/\delta)]`$ sign strings are eligible anywhere in $x\ge(1-\delta)t$. A union bound with $u=C'_q t\sqrt{\delta\log(e/\delta)}$, followed by the triangle inequality, gives the upper side of (3) with summable exceptions.

For the lower side, evolve until $x$ is the extreme site, at time $m=x$ or $x+1$ according to the matching. For reachable $x$ in the strip, $m\le t$. Set the gate touching $x$ in each remaining layer to identity. The other gates then commute with the probe and preserve both commutator norms. Section 3.1 applied to those $t-m$ gates loses at most $C_q(t-m)+u$ in log norm except with probability $e^{-c_q u}$. The extreme-site lower estimate from Section 3.2 has exponentially small failure at any fixed linear tolerance. Take $u=\delta t$ and that same tolerance, and sum over $x$. Reflect for the other direction. Using countably many dyadic $\delta$ and monotonicity proves (3) and (2). These assertions hold simultaneously in $a$ by taking a countable dense set of $1/a$ and using equicontinuity. Indeed changing $1/a$ by $\xi$ changes the log norm by at most $|\xi|\log D$ on matrices of dimension $D$, by the scalar norm inequalities. Here $\log D\le (2t+1)\log q$ for the commutator on its support, or $m\log q$ for an emitted entry. The estimates used for (3) have constants uniform in $a$.

The same prescription works coarsely at any reachable site. Program one path of at most $t$ gates to route $W$ by swaps or identities, including a final local rotation so its commutator with $V_x$ has 2-norm bounded below in terms of $q$. Existence follows from the rotation average in Section 3.2. All other gates are immaterial at this evaluation. Section 3.1 and a union bound give the global inverse-exponential lower bound.

## 6. The endpoint of a single realized operator

### 6.1. Averaged strings and adaptive splitting

Expand $A_s$ in tensor products of the Hermitian basis of Section 3.2. Regard squared coefficients divided by $w$ as probabilities. The all-identity string has probability zero. Averaging a fresh two-site gate fixes the identity pair and redistributes the weight of every other pair uniformly on the $q^4-1$ nonidentity labels, by orthogonality of the conjugation representation. Thus the averaged law is classical. Conditional on both endpoints after any positive number of layers, all strictly interior labels are independent uniform (including zero), and endpoint labels are independently uniform nonzero, counting a coincident endpoint once. To verify by induction, condition first on the old endpoints. The outermost touched pairs are certainly active, and their new labels have the indicated law conditional on their extreme occupied members. Pairs strictly between them were uniform and stay uniform, independently. One touched pair is immediate. Mixing over old endpoints does not change this conditional description. The same calculation works for any nonzero traceless one-site input.

For a **fixed circuit**, group the strings by the center of the next gate containing their right endpoint. The center mass moves by a random split at each step. Indeed the component of the operator in one such group has identity to the right of the pair and is traceless on the pair. Its two output components from Section 5 are orthogonal. Outputs arriving from neighboring pairs at the same new center still have different actual endpoint sites, so their masses add exactly. Future splitting may involve interference inside that group. No assumption of independent string histories is needed.

Given the past layers, the fraction $P$ sent right at any occupied center depends only on its new gate. Unitaries further left cancel in computing the fraction. Thus these fractions are conditionally independent at distinct centers, and

```math
 \mathbb E(P\mid{\rm past})=p,\qquad
 \mathbb E(P(1-P)\mid{\rm past})\ge\kappa_q>0 .
 \tag{10}
```

Indeed $P$ is the trace of a density matrix on the traceless two-site operator space against a conjugation-rotated projection of rank $q^2(q^2-1)$. The density matrix is obtained by contracting out the other sites and normalizing. The mean is the rank fraction. The second assertion follows by compactness, since equality to zero would force a continuous function on the connected unitary group to take values in $`\{0,1\}`$ everywhere and have mean strictly between them. At empty centers set $P=p$.

Given all fractions, use auxiliary independent coins with these probabilities to define a walker. Its marginal conditional on the circuit is exactly the endpoint center mass. After averaging gates its increments are iid signs of mean $b$, variance $\sigma^2$. Reflection handles the left endpoint.

### 6.2. A collision estimate

Start two conditionally independent walkers in the same random fractions, at the same center or from a common distribution. Conditional on their positions and previous layers, their difference $D$ is a martingale with jumps $0,\pm2$ and lies on $2\mathbb Z$. The drift of $|D|$ is zero away from zero, and at zero it is at least $4\kappa_q$ by (10). Since $`\mathbb E |D_n-D_0|\le2\sqrt n`$, the expected number of meetings before $n$ is at most $C_q\sqrt n$, uniformly in all initial data including the past. In particular, writing $m_s(y)$ for the realized center mass before the next step,

```math
 \mathbb E\left[\sum_{s=0}^{n-1}\sum_y m_s(y)^2\right]\le C_q\sqrt n .
 \tag{11}
```

After conditioning at any intermediate step, the same bound holds for the remaining sum. It applies equally to a fictitious packet started at any one center and using the actual future fractions. The circuit evolves autonomously, and (10) holds whatever the packet.

Write $S_n$ for the sum inside (11). Its $k$-th moment is at most $k!(C_q\sqrt n)^k$, since sorting its time indices costs at most $k!$ and conditioning bounds each remaining ordered sum by induction, including ties. Thus $`\Pr(S_n>n^{3/4})\le 2e^{-c_q n^{1/4}}`$ for large $n$. Another useful consequence for a length- $k$ packet started from a given center is

```math
 \mathrm{Var}_{\rm gates}\big(\mathbb E_{\rm coins} \Delta\big)
 \le C_q\sqrt k,\qquad
 k\sigma^2-C_q\sqrt k\le
 \mathbb E_{\rm gates}\mathrm{Var}_{\rm coins}(\Delta)
 \le k\sigma^2 ,
 \tag{12}
```

where $\Delta$ is the displacement and all gate averages condition on the initial history. Indeed the packet mean minus the deterministic drift is a martingale with differences $`2\sum_y m_s(y)(P_s(y)-p)`$. Conditional variances are at most $`4\sum_y m_s(y)^2`$. Use (11) and the law of total variance.

### 6.3. Quenched central limit theorem

For a fixed bounded Lipschitz $f$, test the center after $n$ steps against $f((y-y_0-bn)/(\sigma\sqrt n))$ where $y_0$ is the initial center. Smooth this test backwards by the ordinary biased walk over the remaining steps, denoting the resulting deterministic functions by $f_s$. All have Lipschitz constant $O_f(n^{-1/2})$. Then $`\sum_y m_s(y) f_s(y)`$ is a martingale in the layers with increments

```math
 \sum_y m_s(y)(P_s(y)-p)\big(f_{s+1}(y+1)-f_{s+1}(y-1)\big).
```

By conditional independence, the conditional exponential moment at parameter $\theta$ is at most $`\exp(C_f\theta^2 \sum_y m_s(y)^2/n)`$ by the bounded-variable exponential inequality. Here and below one may bound the second derivative of the log moment generating function by one quarter of the squared range (it is the variance under exponential tilting, bounded by the mean squared distance to the range midpoint) and integrate twice. Multiplying the compensated exponentials and restricting to $S_n\le n^{3/4}$ gives probability at most $2e^{-c_{f,\epsilon} n^{1/4}}$ of a fixed deviation $`\epsilon>0`$ on this event by taking $|\theta|$ of order $n^{1/4}$. The discarded event is summable too.

The initial smoothed value converges by the ordinary iid central limit theorem. Bracketing indicators by Lipschitz ramps on a finite grid of Gaussian quantiles, then refining the grid, gives almost-sure uniform convergence of the realized center CDF in standardized coordinates to $\Phi$. The actual endpoint differs by $1/2$, which does not change this limit. For each fixed accuracy the error probabilities are summable also when using $n=t-o(t)$ in a depth- $t$ circuit. This gives a single-circuit endpoint statement. A local commutator requires a further step because a long string can have holes.

## 7. From an endpoint to a fixed probe

### 7.1. Averaging a few sites and controlling many disjoint averages

Let $A,B$ be Hermitian of bounded operator norm, and insert independent one-site Haar rotations $U$ on a set of sites, writing $B_U=UBU^\dagger$. Consider

```math
 f(U)=\tau(A B_U A B_U),\qquad
 g(U)=\tau(A^2 U(B^2-zI)U^\dagger),\qquad z=\tau(B^2).
```

For a group $J$ of $k$ sites, write $E_J$ for averaging only those rotations. Expand $`A=\sum_i T_i^{(J)}\otimes A_i`$ and $`B=\sum_j T_j^{(J)}\otimes B_j`$ in product labels on $J$, absorbing rotations elsewhere into $B_j$. With $S_i$ the nonzero sites of label $i$,

```math
 E_J f=\sum_{i,j}(-1/d)^{|S_i\cap S_j|}\,\tau_{\rm ext}(A_i B_j A_i B_j).
 \tag{13}
```

Indeed twirling the two copies of each label of $B$ forces equality of their input labels and averages the output labels uniformly among the traceless directions whenever active. The local sandwich $`(1/d)\sum_{l=1}^d T_l X T_l`$ fixes the identity and multiplies traceless matrices by $-1/d$. The remaining trace forces equality of the two $A$ labels.

By Cauchy–Schwarz the absolute trace is bounded by $`\tau_{\rm ext}(A_i^2 B_j^2)\ge0`$. The row sums of these bounds are at most $`\|B\|_\infty^2\|A_i\|_2^2`$, since $\sum B_j^2$ is the normalized partial trace of $B^2$, and likewise for column sums. Let $e_J(A)$ be the total squared coefficient weight on labels with fewer than $5k/8$ active sites in $J$. All other pairs of good labels overlap in at least $k/4$ sites. Thus uniformly over outside rotations

```math
 |E_J f|\le C(e_J(A)+e_J(B)+d^{-k/4}),\qquad
 |E_J g|\le C\sqrt{e_J(B^2-zI)}.
 \tag{14}
```

For the latter, averaging retains just the identity label on $J$.

Here is why these statements about conditional averages give high probability for the original functions. In the product metric on rotations with squared length $`\sum_i\tau(H_i^2)`$ for traceless Hermitian tangent generators, both functions have **uniformly bounded total gradient**. The generator in the full chain is $`\sum_i H_i`$, whose normalized 2-norm is the product length by orthogonality. Differentiating inserts its commutator, and Cauchy–Schwarz with the bounded operator norms gives the claim. Scalar generators have zero derivative.

Suppose $F$ is either real function and for $M$ disjoint groups $J$ we have $|E_J F|\le\eta$ uniformly. With an absolute constant $C_0$, for integers $l\ge1$,

```math
 E_J |F|^{2l}\le C_0\mathrm{Var}_J(F|F|^{l-1})+(C_0\eta)^{2l}.
 \tag{15}
```

To verify it, rescale so $H=F|F|^{l-1}$ has conditional second moment one, excluding the zero case. If its variance is below $1/100$, change sign if needed so its mean is at least $\sqrt{0.99}$. Then $H\ge1/2$ except on a set of probability below $1/20$ by Chebyshev. On this event $F\ge1/2$, while the exceptional contribution has absolute value at most $\sqrt{1/20}$ by $`\|F\|_2\le1`$. Thus the rescaled $|E_J F|$ exceeds $1/5$. Large variance gives (15) directly.

The conditional Poincaré bound $`\mathrm{Var}_J H\le C E_J\|\nabla_J H\|^2`$ is independent of group size. On one unitary group take independent Haar $U,R$, connect $U$ to $RU$ by a logarithm of $R$ of normalized length at most $\pi$, integrate the derivative and use Cauchy–Schwarz and Haar invariance along the path. The two endpoints are independent. Tensorization follows by iterating total variance and Jensen's inequality. Apply this to (15), integrate, and sum over disjoint groups. The total gradient bound yields

```math
 \mathbb E_U |F|^{2l}\le (C_0\eta)^{2l}
       +\frac{C l^2}{M}\mathbb E_U |F|^{2l-2}.
 \tag{16}
```

In particular for fixed $l$ and $\eta\le M^{-1/2}$ the bound is $O_l(M^{-l})$.

### 7.2. A short final segment

Take $x\ge0$, $s=\lfloor t^{1/3}\rfloor$, $n=t-s$. Evolve $W$ for $n$ layers to $A_0$, and the probe backwards through the remaining $s$ layers to $B$. Its support lies in $[x-s,x+s]$. We can insert the rotations above at the join since they are absorbed into an adjacent independent Haar layer. It suffices to obtain summable failure probabilities for the resulting law.

Split $A_0$ according to right endpoint. The piece ending before $x-s$ commutes with $B_U$. The piece ending in $[x-s,x+s]$ has 2-norm $o(1)$ uniformly in $x$ by Section 6.3, since $s=o(\sqrt t)$. Its commutator thus changes the 2-norm by $o(1)$. Use for $A$ the piece ending after $x+s$. It is $A_0$ minus its normalized conditional expectation on sites through $x+s$, so $`\|A\|_\infty\le2`$. Again by Section 6.3,

```math
 \|A\|_2^2=w\,\Phi((bt-x)/(\sigma\sqrt t))+o(1)
```

uniformly. These endpoint statements depend only on the early circuit. They can be used with or without the inserted rotations since local rotations preserve all endpoint weights.

Choose disjoint groups of $k=\lfloor\sqrt s\rfloor$ sites each in $[x-bs/2,x+bs/2]$, giving $M\asymp_q\sqrt s$ groups. For each group,

```math
 \mathbb E(e_J(A)+e_J(B)+e_J(B^2-zI))\le C_q e^{-c_q k}.
```

Indeed, for $B$ and $B^2-zI$ start with $V_x$ and $V_x^2-zI$ (omit a zero input). Both averaged endpoints strictly enclose this interval except with probability exponentially small in $s$ by the biased walk. For $A$ the right endpoint restriction already ensures this on the right, and the left endpoint fails to be below $x-bs/2$ with probability exponentially small in $n$, uniformly for $x\ge0$. Between endpoints the averaged labels are iid and active with probability $1-q^{-2}\ge3/4$. The binomial lower tail proves the displayed estimate. All of these weights are invariant under rotations outside $J$.

By Markov and a union bound the hypotheses of (16) hold with $\eta\le M^{-1/2}$ for both functions, except with probability $`O_q(M e^{-c'_q k})`$. Taking for instance $l=24$ makes the probability of any fixed deviation summable even after summing over all $O(t)$ reachable sites, as $M\asymp_q t^{1/6}$. Finally

```math
 \|[A,B_U]\|_2^2=2z\|A\|_2^2+2g(U)-2f(U).
```

Apply the bounds at a countable sequence of accuracies and reflect on the left. This proves (4), including sites outside the exact cone where the Gaussian tail tends uniformly to zero.

## 8. Moderate deviations and the start of the tail

We prove the following probability estimate. In this section $a$ is a tail parameter. Write $\beta=1/(2\sigma^2)$ and $X_h=h^2/t$. Given $`\epsilon>0`$ there are $`C,c,\delta>0`$ such that, for $1\le a\le\delta t$ and $0\le h\le\delta t$,

```math
 \Pr\left(\left|\log N_2+\tfrac12\beta X_h\right|>
       \epsilon X_h+C a\right)\le C e^{-c a}.
 \tag{17}
```

Taking $a$ a sufficiently large multiple of $\log t$ and summing proves (5). Taking $a\to\infty$ with $a=o(X_h)$ gives the individual convergence in probability.

The upper half of (17) follows from the averaged endpoint. For $x\ge0$, discard strings with endpoint below $x$, which commute, and use the 2-norm commutator bound. This gives $\mathbb E N_2^2\le4w$ times the biased walk probability of displacement at least $x-O(1)$. For $h=x-bt\ge0$, the exponential Markov bound with parameter $h/(\sigma^2 t)$ and Taylor expansion of the centered log generating function gives

```math
 \log\mathbb E N_2^2\le -h^2/(2\sigma^2 t)+O_q(1+h^3/t^2).
```

Apply Markov with factor $e^a$ and shrink $\delta$ as needed. More generally, the centered exponential estimate with a small fixed positive parameter gives uniform exponential decay of $N_2$ almost surely for $R/t\ge b+\epsilon$, by Markov and a union bound. At fixed $`b<v=R/t\le1`$ one obtains the upper rate $`-\tfrac12 D((1+v)/2\|p)`$ for $t^{-1}\log N_2$ by optimizing the same exponential bound, with $D$ the binary relative entropy.

For the lower half we change the coin probabilities, leaving the gate law untouched. We give details because replacing actual fractions by their means in a rare event could change the exponential rate, as at the geometric edge.

### 8.1. Steering a packet in blocks

Fix a large integer $k$ independent of $t$. From any current center and history, let $\nu$ be the displacement law after the next $k$ steps, for the realized block of gates and the original coins. Let $m_\nu$ be its mean and $`H=\mathbb E_{\rm gates}\mathrm{Var}_\nu(\Delta)`$ conditional on the history. Thus $H/k\in[\sigma^2-C_q/\sqrt k,\sigma^2]$ by (12). For a small desired extra speed $u$ determined **before** drawing the block, draw its gates normally and then multiply the coin law for that block by

```math
 L=1+(ku/H)(\Delta-m_\nu).
```

This is a probability change even conditional on the gates. For any small $`\rho>0`$, by taking $k$ sufficiently large and then $`u_*>0`$ sufficiently small, for $`|u|\le u_*`$ we have $|L-1|\le1/2$, $`b+u_*<1`$, and, under the changed joint law conditional on the history,

```math
 \mathbb E_*\Delta=k(b+u),\quad
 |\log L|\le C_{q,k}|u|,\quad
 \mathbb E_*\log L\le
 \left(\frac1{2\sigma^2}+\rho\right) k u^2 .
 \tag{18}
```

The first identity follows from the conditional variance. For the last, average $L\log L$ under the original law, using $\mathbb E(L-1)=0$, $\mathbb E(L-1)^2=k^2u^2/H$, and the Taylor coefficient $1/2$ with a remainder bounded by $C\sup|L-1|$ times that second moment. The changed coin rules can depend on the whole current block, since coins are only auxiliary. Given the full circuit the product of the factors is the path likelihood ratio. In particular the marginal gate law stays unchanged.

### 8.2. Weight ahead of the probe

Reserve $m$ final layers, choosing $m$ to be the least integer at least $\eta X_h+A a$ such that $n=t-m$ is divisible by $k$. Here $\eta\in(0,1)$ will be small and $A\ge4$ large. For fixed choices take $\delta$ sufficiently small so that $m/t$ is small. We use an intermediate error tolerance $`\alpha>0`$ and show that, except with probability $C e^{-c a}$, the normalized squared weight at depth $n$ with actual right endpoint at least $x+m$ is at least

```math
 \tfrac12\exp[-(\beta+\alpha)X_h-C_\alpha a].
 \tag{19}
```

Crucially $C_\alpha$ can be chosen independently of $A$ by shrinking $\delta$ after choosing $A$.

Choose $\rho$ small in terms of $\alpha$, then fix $k$ by (18). Use the same extra speed in every block, with

```math
 u=H_0/n,\qquad H_0=h+(1+b)m+B\sqrt{ta}+2,
```

where $B$ depends only on $k$. Shrinking $\delta$ gives $`0\le u\le u_*`$. Under the changed law the sum of block displacements has drift $bn+H_0$ and centered increments of absolute value at most $2k$. Its probability of falling short of that drift by $B\sqrt{ta}$ is at most $\exp(-B^2 a/(8k))$, by the conditional exponential bound of Section 6.3. On success the final center is at least $x+m+1$, accounting for the initial half-site shift. Also by (18), except with probability at most $e^{-4a}$,

```math
 \sum_i\log L_i\le(\beta+2\rho) H_0^2/n+C_{q,k,\rho}a .
```

Indeed the centered log increments have conditional exponential moments at parameter $\theta$ bounded by $\exp(C_{q,k}\theta^2 u^2)$. Multiply these bounds over $n/k$ blocks and take a fixed sufficiently small $`\theta>0`$ so the quadratic term is absorbed by $\rho n u^2$. Take $B$ large enough for the first failure bound to be at most $e^{-4a}$ too.

For the constants, $m\le\eta\delta h+(A+k)a$. Requiring $(A+k)\sqrt\delta\le1$ gives $H_0\le(1+2\delta)h+(B+4)\sqrt{ta}$, and $m/t\le\delta^2+\sqrt\delta$. Using $(s+t')^2\le(1+\rho)s^2+(1+1/\rho)t'^2$, first choose $\rho$ small and finally $\delta$ small so the displayed likelihood bound is at most $`(\beta+\alpha)X_h+C_\alpha a`$. By Markov on conditional failure probability, outside a set of early circuits of probability at most $4e^{-4a}$ the changed coins give both successes probability at least $1/2$. Undo the change of measure, which costs at most the stated likelihood factor on these paths. By the realized endpoint interpretation this proves (19).

### 8.3. Holes and the last layers

Use the interval $I=[x-\lfloor m/2\rfloor,x+\lfloor m/2\rfloor]$. Among strings counted in (19) call one a hole if every label in $I$ is zero. The **averaged** normalized weight of holes is at most

```math
 C_q\exp[-(\beta-\alpha)X_h-c_0m]
 \tag{20}
```

with $`c_0>0`$ depending only on $q$ for small enough $\delta$. Indeed the left endpoint fails to be strictly below $I$ with probability $\le C e^{-c_q t}$ since $x\ge bt$ and $m/t$ is small. Otherwise Section 6.1 gives conditional probability $q^{-2|I|}$ of the hole given the endpoints. The averaged probability of a right endpoint at least $x+m$ is at most $`C_q\exp[-(\beta-\alpha)X_h]`$ by the same centered exponential estimate as at the start of this section (use parameter $h/(\sigma^2 t)$ for $n\le t$ steps and required excess at least $`h-O(1)`$). Shrinking $\delta$ absorbs the left-end error into (20).

Choose $`\alpha<c_0\eta/4`$ and $A$ large enough that $`c_0 A>C_\alpha+1`$. By (20) and Markov, except with probability $C e^{-c a}$, the hole weight is less than half the lower bound in (19). Hence for some $y'\in I$ the early operator has squared coefficient weight at least
$`c_q \exp[-(\beta+\alpha)X_h-C_\alpha a]/m`$
on strings active at $y'$, restoring $w$. This site can be selected from the early circuit alone.

Choose a path from $y'$ to $x$ through the remaining $m$ fresh layers, possible since $|x-y'|\le m-1$. Program its gates to swaps or identities and a local rotation. The probe pulled back through these layers becomes a rotation of $V$ at $y'$, independently of all other gates. Expand the early operator in an orthonormal basis on the complement of $y'$ and sum the squared commutators of its local coefficients. The rotation average from Section 3.2 counts all their traceless weight with factor $2z(1+1/d)$. Thus some rotation gives at least a constant times the indicated weight as squared commutator. Applying Section 3.1 to the path gates yields, with additional failure probability at most $e^{-c_q a}$,

```math
 \log N_2\ge-\tfrac12(\beta+\alpha)X_h-C_\alpha' a-C_q' m ,
```

where $C_q'$ is independent of the steering parameters and absorbs the logarithmic site-count loss. Choose $\eta$ first with $`C_q'\eta<\epsilon/2`$, then $`\alpha<\min(\epsilon,c_0\eta/4)`$, then $\rho,k,B,A$ as specified, and finally $\delta$. Since $m\le\eta X_h+(A+k)a$, this proves the lower side of (17). Reflection finishes the proof.

## 9. Verification scope

Run `python3 -S -B verify_all.py` with Python 3.8 or newer and optimization disabled. It uses only the standard library. The qubit integral and the final velocity inequality use rational bounds and integer comparisons. The other checks independently enumerate finite averaged support chains, check the traceless sandwich identity on spanning sets, exhaust the one-qubit label tuples in (13) using the 24 proper signed axis permutations, and verify the middle row restrictions for $2\le q\le10$ and the two buffer ranks for $2\le q\le6$. For the left buffer, one coordinate of the first filter reads $v_{01}$, so it suffices to span the trace-dual orbit of $E_{10}$ under commutators. On the right one spans the orbit of $Z$ itself. Two deliberately false controls must fail. These finite checks support the indicated computations. The infinite-time probability estimates, transfer limits, and uniformity in the spectator dimension are proved above analytically.
