# A three-quarter-power upper bound for the hard-sphere transition

## Result and scope

Consider the three-dimensional gas with symmetric $N$-body Hamiltonian $`-\sum_{i=1}^N\Delta_i`$ on the part of the cube product with all pair distances greater than $`a>0`$, with Dirichlet conditions on the whole boundary. Use $\hbar=2m=k_B=1$. As in [PC-90207](https://github.com/OpenRSI-Foundation/physics-commons/issues/2179), at each fixed $T=\beta^{-1}$ allow all grand-canonical fugacity sequences on cubes of side $L$ for which the mean density tends to $\rho$. The critical temperature is the supremum of the temperatures at which some such sequence has

```math
 \limsup_{R\to\infty}\limsup_{L\to\infty}
 \sup_{x,y\in\Lambda_L,\ |x-y|\ge R}\gamma_{L,\beta,z_L}(x,y)>0
```

for the one-particle density matrix. Take zero for the empty supremum.

Write $Z=\zeta(3/2)$ and $\xi=a\rho^{1/3}$. I obtain

```math
 \boxed{\displaystyle
 T_c(\rho,a)\ \le\ 4\pi(\rho/Z)^{2/3}\,(1+C\xi^{3/4})}
 \qquad(0<\xi<c).
 \tag{1}
```

Here and below $`C,c>0`$ denote absolute constants, which can change from line to line. Above the bound there is exponential off-diagonal decay, uniform in all sufficiently large volumes along each of the sequences in the question. In particular the limsup on the square-root scale is at most **zero**. This is a one-sided partial result. It gives neither a lower bound nor boundedness of the quotient on the linear scale, and does not determine $c_\star$.

[Nam, Nguyen, Stuhl and Suhov (NNSS), Theorem 1.1, (1.6), §§2–3](https://arxiv.org/html/2611.21916v1) give the positive upper constant $2^{7/2}\sqrt\pi/(3Z^{2/3})$ on the square-root scale. Their comparison with the ideal kernel uses a test fugacity below one. Here the test log fugacity is **positive**, within $O(h^{3/2})$ of $4Zh$, where $h=a/\sqrt{4\pi\beta}$. The two contributions $2Zh$ to the path loss come from the path itself and the bath. A key point is to charge the cost of inserting a bath loop in the presence of other obstacles to actual losses of path mass over a time window. This works even after the path has been partly exposed. An estimate with an endpoint test function then controls the sum of long-loop densities. As a second result, (22) gives a two-sided density estimate with an effective log fugacity $\log z-4Zh$, including the leading density deficit for $4Zh-\log z\gg h^{3/2}$ and $z\ge1$.

Equations (26)–(28) give the associated bulk kernel asymptotic and a volume-uniform exponential estimate. In particular, for fixed small $h$, along any subsequence with correlations bounded away from zero at diverging separations one must eventually have $`\log z_L>4Zh-D_0 h^{3/2}`$ by §6.

The [OpenAI preprint, Theorem 1.1](https://github.com/openai/math/blob/main/preprints/Bose-Einstein-condensation-at-positive-temperature-in-the-dilute-hard-sphere-gas-October-5-2026/positive-temperature-hard-spheres.pdf) concerns existence at some positive temperature in a periodic canonical gas. [Price's later preprint](https://hexagonmath.org/2612.00856v1) also concerns a periodic canonical gas and a leading ideal-gas law. Neither is used here. The [external catalogue entry 022](https://github.com/jgmcm/problems/blob/main/catalogue/problems/022_critical_temperature_shift_bose_gas.txt) asks about a canonical condensate and more general interactions. No ensemble or boundary-condition equivalence is assumed.

## 1. Units and path representation

Scale lengths by $\lambda=\sqrt{4\pi\beta}$ and times by $\beta$. The heat kernel, generator and exclusion distance in the new units are

```math
 G_t(x)=t^{-3/2}\exp(-\pi |x|^2/t),\qquad \Delta/(4\pi),\qquad h=a/\lambda .
```

Write $P_t$ for convolution with $G_t$, $W^t_{xy}$ for the unnormalized Brownian bridge of mass $G_t(y-x)$, and $D$ for the rescaled cube. Densities and one-particle kernels below are multiplied by $\lambda^3$. A leg is one unit of Brownian time. A free path is Brownian motion without any conditioning or killing, and a normalized bridge has law $`W^t_{xy}/G_t(y-x)`$. A hit between two legs means distance at most $h$ somewhere at equal phases $s\in[0,1]$. A path survives if it stays in $D$, avoids hits between distinct legs and avoids all prescribed obstacles. Every obstacle is repeated with period one. The wall counts as an obstacle.

We use $X_t$ for a path position and $`X^{[i]}(s)=X_{i+s}`$, $0\le s\le1$, for leg $i$. In the exact identities, the endpoints of a leg are tested at their respective phases 0 and 1. In upper estimates for open paths we can relax added obstacle tests to $`0<s<1`$ on each leg. In particular a completed prefix used as an obstacle on the continuation is tested only at interior phases. We never test its last endpoint as a phase-zero obstacle at the continuation's starting point. For the bath, which is cyclic, removing endpoint-only contacts with the prefix or wall changes only a null set. Strict violations persist into the interior, and equality at an integer time has zero measure by the Gaussian densities. Equivalently one may keep full tests for the wall and the bath's own constraints throughout. The relaxed version gives an upper bound even with fixed endpoints. All lower bounds use the original closed-interval conditions.

For clarity the path identities used below follow by Dirichlet Feynman–Kac on the allowed configuration set, extending by zero. In the symmetric trace sum over permutations with weight $1/N!$, concatenate the bridges in each cycle. The bath is a gas of unlabelled loops with bare measure

```math
 d\nu=\sum_{m\ge1}\frac{z^m}{m}\,dy\,dW^m_{yy},
 \tag{2}
```

restricted to survival of each loop and mutual avoidance, with factor $1/b!$ for $b$ loops, normalized by the resulting partition function. The factor $1/m$ removes cyclic choices of a first leg. Opening the cycle through a marked particle cancels this factor and gives the one-particle kernel

```math
 \gamma(x,y)=\sum_{k\ge1} z^k\int dW^k_{xy}(X)\,
                 \mathbb E_{\rm bath}{\bf1}_{X\ {\rm survives}} .
 \tag{3}
```

Its integrated diagonal divided by $|D|$ is the density $d_D(z)$. Equivalently the density counts all bath legs per volume. These are the cycle identities of [NNSS, (2.8)–(2.15)](https://arxiv.org/html/2611.21916v1#S2.SS1). Here they hold for **all** finite $`z>0`$ directly, since the hard core bounds the total number of simultaneous particles by a finite packing number. The same argument applies with extra fixed forbidden sets at each phase. One can obtain the pointwise kernels by the killed bridge formula, with zero on excluded endpoints.

We use the following two elementary consequences.

* After a surviving prefix of an open path is exposed, the conditional bath has precisely the same Gibbs rule with the prefix added to the obstacles. The future, before further survival tests, is free Brownian motion from the endpoint.
* To average a sum over one distinguished bath loop, integrate (2) against the original bath law and require the inserted loop to survive, including avoidance of that bath. For ordered distinct loops insert twice and require mutual avoidance too. This follows by cancelling the corresponding factorials. If a leg of a loop is marked, summing over its $m$ choices and cyclically rerooting removes $1/m$. These identities hold for arbitrary nonnegative tests, including tests of the remaining bath.

For the upper estimates we shall apply this conditioning rule to the process tested at interior phases throughout, with the usual bath. Every trimmed mark lies strictly inside a leg. For a free extension the relaxed process therefore admits exactly the first-failure counting used below. Under conditioning it suffices to consider fixed additional obstacles made of finitely many legs, together with the wall, with forbidden distances tested at the same interior phases on each leg.

Throughout §§2–7 take $h$ sufficiently small, and put

```math
 B=\lfloor h^{-1}\rfloor,\quad r=4Zh,\quad 1\le z\le e^r .
```

In particular $z^m\le C$ for $m\le 2B$. All Brownian estimates are in full space unless a survival test is imposed.

## 2. A single hit

We need two measures on a marked hit of span $m\ge1$.

1. On a free path, the legs starting at $j$ and $j+m$ hit. Denote the probability by $b_m$.
2. A free leg hits leg zero of an independent translated $m$-loop, integrated with $`dy\,dW^m_{yy}`$. Denote the mass by $c_m$.

Uniformly in $m$,

```math
 b_m,\ c_m= 2h m^{-3/2}(1+O(h)).
 \tag{4}
```

In either case the hit can be restricted to $[\eta,1-\eta]$, $`h\le\eta<2h`$, with the same estimates.

Here are details including the factor 2. Observe a phase interval of length $`S<1`$, resetting the start by stationarity of increments or cyclic translation of the integrated loop. Use two independent free increments $U,V$ and integrate the initial relative offset $q$ with Lebesgue measure. The hit is $`|q+V_t-U_t|\le h`$ for some $0\le t\le S$. The connector density is $`G_{m-S}(q-U_S)`$ in case 1 and $`G_{m-S}(V_S)`$ in case 2, by Brownian concatenation. At the first hit time $\tau$ let $`e=q+V_\tau-U_\tau`$. Integrate the unused increments and the independent center $(U+V)/2$ (a Brownian motion at half speed). The two factors become

```math
 G_{m-\tau/2}((q+e)/2),\qquad G_{m-\tau/2}((e-q)/2).
```

The mass starting inside is $O(h^3m^{-3/2})$. For $`|q|>h`$ the probability of a hit by time $t$ is

```math
 \frac{h}{|q|}\mathrm{erfc}\!\left((|q|-h)\sqrt{\pi/(2t)}\right).
```

Indeed multiplication by the radius reduces the radial heat equation for the relative generator $\Delta/(2\pi)$ to the half-line heat equation with boundary value $h$ and zero initial data. Differentiating and changing variables to $w=(|q|-h)q/|q|$ gives the time and offset measure

```math
 2h(1+h/|w|)G_{2t}(w)\,dw\,dt .
```

Replacing the connector argument by $\pm w/2$ costs at most $Ch m^{-3/2}$ pointwise by the gradient bound. The $h/|w|$ term costs $O(h t^{-1/2}m^{-3/2})$ after the Gaussian average, before multiplying by $2h$. The remaining convolution equals $G_m(0)$. This proves $2h S m^{-3/2}+O(h^2m^{-3/2})$, and $S\uparrow1$ is allowed since a first hit exactly at the right endpoint requires distance exactly $h$, a null event.

We will also use the volume $V_u$ of the radius $h$ sausage of the difference of two independent free increments (the union of balls centered on their difference over time $u$). For $h^2\le u\le1$ and every positive integer $p$,

```math
 \mathbb E V_u^p\le p!(\mathbb E V_u)^p,\qquad \mathbb E V_u\le Chu .
 \tag{5}
```

Integrate the same first-hit law, adding the initial ball, to get $O(h u+h^2\sqrt u+h^3)$. For the moment bound integrate over $p$ ball centers, order first hits and use the strong Markov property successively, allowing the full time $u$ afresh after each hit. The marginal law of increments on a slot of length $u\le1/2$ of a normalized $m$-bridge loop has density relative to free increments at most $(m/(m-u))^{3/2}$. Hence the same moment orders hold if one of the two increments is from such a loop.

## 3. Two-hit estimates

Take a free path of at most $b$ legs, $b\ge1$ an integer. The following bounds can include the weight

```math
 H_b=(1+\sup_{0\le t\le b}|X_t-X_0|/\sqrt b)^p
```

for any fixed $p$, with constants depending on $p$. For a translated loop use the measure $`dy\,dW^m_{yy}`$ without fugacity. A single hit in (4), with this weight, has mass at most $Ch m^{-3/2}$. We record the bounds for two hits explicitly. Use leg indices starting at zero.

* For distinct free self pairs $(u,u+m),(v,v+n)$, put

```math
 d=\min(m,n,|u-v|+|u+m-v-n|).
```

The bound is $`Ch^2[\max(m,n)d]^{-3/2}`$.
* A self pair of span $m$ and a mark against a translated $n$-loop, or marks against two separately translated loops of lengths $m,n$, cost at most $Ch^2(mn)^{-3/2}$.
* Two distinct marks $(i,l),(j,l')$ between path legs and a **single** translated $m$-loop cost at most

```math
 Ch^2 m^{-3/2} (|i-j|+\mathrm{dist}(l-l',m\mathbb Z))^{-3/2}.
```

Here $`l,l'\in\{0,\dots,m-1\}`$.

In the first and third statements at least one hit is restricted to $[\eta,1-\eta]$, with $\eta$ a dyadic number in $`[h,2h)`$. All other hits can use the full interval.

### Proof of the estimates

Restrict the two phase variables to small intervals with left ends $s,t$ and lengths $`u_1,u_2`$. Reveal the increments on the marked slots, using the union if some overlap. Each required relative position at the left end now belongs to a set of volume given by a sausage as in (5). On a loop we may use normalized bridge increments and one free translation, keeping the factor $m^{-3/2}$. The union of revealed slots on each loop has length at most $1/2$ when each interval has length at most $1/8$. The law of increments on that union is bounded by a constant times free by integrating over the complement. In particular the expected product of sausage volumes is at most $`C h^2 u_1 u_2`$ by Cauchy–Schwarz, whenever $u_j\ge h^2$. This argument is valid with shared increments.

For a single translated mark, or when a translation variable is eliminated below, the offset is integrated with Jacobian one. For instance with two hits on one loop, if their offsets are $`q_1,q_2`$, then integrating the translation and their difference amounts to integrating $`dq_1\,dq_2`$ against the density of $`q_2-q_1`$. This explains why both sausage volumes occur even for one loop.

Here is the Gaussian density bound that multiplies this product. We give variances in time units, suppressing the common factor $1/(2\pi)$.

1. For two self pairs the offsets before revealing slots are increments on intervals $I,J$ of lengths $m,n$ starting at $u+s,v+t$. Their covariance determinant is $mn-|I\cap J|^2$. It is comparable to

```math
 \max(m,n)\min\{m,n, |u+s-v-t|+|u+m+s-v-n-t|\}.
 \tag{6}
```

Indeed for intersecting intervals the last sum equals the symmetric difference length, and for disjoint intervals the determinant is $mn$. Equivalently, writing the three lengths of the common and two separate parts as $`a_0,a_1,a_2`$, the determinant is $`a_0(a_1+a_2)+a_1a_2`$. Revealing slots deletes at most $`2(u_1+u_2)`$ length. For example if $m\ge n$ and the common length is $a_0$, then
$`mn-a_0^2=m(n-a_0)+a_0(m-a_0)`$. If $`a_0<n/2`$ it is at least $mn/2$. Otherwise it is at least $`m[(n-a_0)+(m-a_0)]/2`$ when $a_0\ge m/2$, and at least $mn/2$ when $`a_0<m/2`$. Deletion changes the determinant by at most $2\max(m,n)$ times the deleted length. It therefore stays comparable for a sufficiently small fraction of the minimum in (6).
2. For separately translated loops integrate each translation over its sausage. For a self pair the remaining variance is at least $`m-2(u_1+u_2)`$.
3. For the same loop integrate one translation and use the density of the difference of offsets. Its variance before revealing is

```math
 |i+s-j-t|+v_0(m-v_0)/m,
 \qquad v_0=(l+s-l'-t)\bmod m\in[0,m).
```

After revealing, the path term loses at most $`u_1+u_2`$. The loop term is the product of the two remaining arc lengths divided by their sum, by conditioning on return. This is at least half their minimum. Again it suffices that the slot lengths be small compared with $|i+s-j-t|+\mathrm{dist}(l+s-l'-t,m\mathbb Z)$.

These determinants or variances enter to power $-3/2$. For the optional weight $H_b$, one can take the same density supremum with the conditional moment included. More explicitly, conditional on the slots, regress the remaining centered Gaussian path on the one or two offset constraints after translations are eliminated. In coordinates whitened to identity covariance the regression coefficients at every time are bounded by $C\sqrt b$ by Cauchy–Schwarz. The residual supremum has $p$-th moment at most $C_p b^{p/2}$, since the unregressed centered path is Brownian motion on the unused time and the subtracted projection has this bound. Thus the density times the conditional moment costs at most the same density bound times a constant times $1+(\sum R_j/\sqrt b)^p$, where $R_j$ are the oscillations on the revealed path slots. Indeed a polynomial in the whitened variables times their Gaussian density is bounded. These oscillations have bounded moments in these units, and Hölder with (5) gives the same sausage product bound. This proof with one slot gives the asserted weighted single-hit bound as well.

For clarity about small denominators, away from the two corners $(s,t)=(0,1),(1,0)$ a sufficiently fine constant mesh suffices. More precisely if the integer distance $d$ in (6), or the integer distance sum in case 3, is at least 4, its phase-dependent replacement is at least half as large. For smaller positive integer distances the replacement is bounded below by a constant times $1-|s-t|$. This follows by the triangle inequality for the two integer endpoint differences, or the path and cyclic differences, at least one of which is nonzero at equal phases. Near each corner partition by dyadic square annuli where the larger distance to the two incident sides is between $w/2$ and $w$. Subdivide each annulus into a fixed sufficiently large number of squares of side $w/1024$. The possible loss is $Cw^{-3/2}$, paid on area $O(w^2)$. Since one hit is trimmed, one need only go down to $w\ge\eta$. The slots used have length at least $h^2$ for small $h$, and $\sum_w w^{1/2}$ is bounded. Enlarging to whole mesh squares when a trim cuts a square is harmless. This proves all the bounds.

### Sums used below

With a marked self pair of span $m$ fixed, the sum against every distinct self pair in a window of length $O(m)$ is at most $Ch^2m^{-3/2}m$. In fact $d^{-3/2}$ is bounded by the sum of the inverse $3/2$ powers of $m,n$ and the positive endpoint distance sum. The first two sums are $O(\sqrt m)$ and $O(m)$, and the last is $O(\sqrt m)$ by counting pairs of endpoints in shells. With the later leg fixed in both pairs, summing instead over both spans up to $B$ costs $Ch^2$, since for $`n<m`$ one sums $m^{-3/2}\min(n,m-n)^{-3/2}$.

With one translated-loop mark fixed, the sum against other marks on that loop in an $O(m)$ window costs at most $Ch^2m^{-3/2}m$ by the same shell count. For two marks on that loop with the path leg fixed, summing over other loop legs costs $Ch^2m^{-3/2}$. Sums for different loops and mixed marks use $\sum m^{-3/2}=Z$. In all counts involving actual bath loops the factorial identities of §1 apply before dropping constraints. For two marks on the same loop, reroot at the first mark and sum over the relative leg index, with only one factor $z^m$.

Two further elementary bounds will be useful. On a normalized closed $k$-bridge, a self pair at circular distance $d_0\le k/2$ costs at most $Ch d_0^{-3/2}$. Indeed split the phase into halves, reroot and use the free estimate on an arc of length $d_0+1/2$, bounding the return density by $C k^{-3/2}$ before normalization. The unused length is at least $k/4$ for $k\ge2$. In particular self failure on a normalized $m$-loop has probability at most $Chm$. For two independent normalized loops with one translation integrated, any specified pair costs $Ch$ by (5) on two half slots.

## 4. Accounting for obstacles seen by an inserted loop

Fix a sufficiently large absolute integer $K$, and let $L=Km$ in this section only. Start a free path at $x$ at time zero. For any fixed period-one obstacles $A$, including the wall, write $q_A$ for its probability of encountering them by time $L+1$. Consider the following marks, with either the full or trimmed phase interval.

* The self pair $(L-m,L)$.
* The hit of leg $L$ against leg zero of a translated $m$-loop with measure $`dy\,dW^m_{yy}`$.

The mass of a mark **and** a visit by the path to $A$ by time $L$ is at most

```math
 Ch m^{-3/2} q_A^{3/4}.
 \tag{7}
```

For the second mark this bound also holds for a visit by the inserted loop to $A$. It holds with $H_{L+1}$ included. In place of a visit to $A$ by the inserted loop, its own internal failure costs at most $Ch m^{-3/2}(hm)^{3/4}$. This last estimate follows at once by integrating the translation over a sausage on each of two half slots and using (5), Hölder and the closed-bridge bound at the end of §3.

We prove (7), giving some details to handle arbitrary, possibly very irregular, obstacles. For the self pair a visit before $(K-1)m$ uses increments independent of the mark. For a translated-loop mark the integrated mark depends only on the last leg increments of the path, so the same independence applies all the way to $L$. The weighted versions follow by splitting the path supremum at that time, using Hölder for the early free part and the weighted single-hit estimate on the rest.

Here is a Gaussian comparison used for the remaining visits. Write $g=G_s(y-x)$, $`g'=G_t(y-x-b_0)`$ with $s,t$ within $O(m)$ of $Km$ and their difference bounded by $4m$. For a fixed increment segment $U$ of duration $v$, let $E(y,U)$ indicate a visit of $y+U$ to $A$ at phases starting at $s$. Then

```math
 \int g' E(y,U)\,dy
 \le C\exp(C|b_0|^2/(Km))\, F(U)^{3/4},
 \qquad F(U)=\int g E(y,U)\,dy .
 \tag{8}
```

Indeed apply Hölder with exponents 4 and $4/3$ under $g$ and complete the square in $g'^4/g^3$, using $4s-3t\ge Km/2$. A factor $(1+|y-x-b_0|/\sqrt{Km})^p$ in the left integral is allowed, by the same Gaussian bound. For a free segment, $\mathbb E F\le q_A$ whenever $s\ge0,\ s+v\le L+1$. The same holds with a constant if the increment law is dominated by a constant times the free law.

For the self pair partition $[L-m,L]$ into eight observation segments of length $m/8$. Split the marked phase into slots of length $1/8$, enlarging a trimmed slot if needed. Let the corresponding two slot starts be $`a_0,a_0+m`$. In $`[a_0+1/8,a_0+m]`$ choose an interval of length $m/4$ disjoint from the observation segment. Such an interval exists since deleting the observation segment leaves at most two pieces of total length at least $3m/4$. Reveal increments after $L-m$ except on this gap. For the relative offset $`q=X_{a_0+m}-X_{a_0}`$ and the position $y$ at the observation start $s$, the conditional density is

```math
 G_{m/4}(q-q_0)\,G_{(K-1)m}(y-x-b_0).
```

Here $q_0$ is the sum of revealed increments in the offset, and $b_0$ is the displacement from $L-m$ to $s$ with the gap increment set equal to $q-q_0$ if included. The Jacobian is one. Bound the first density by $C m^{-3/2}$. On the required sausage, $|q|$ is bounded by $h$ plus the oscillations of the marked slots. Consequently $|b_0|\le C(h+R)$ with $R$ the sum of the suprema of the revealed increment pieces measured from their starts. Integrate in $y$ by (8), and then in $q$ over the sausage. For the weight, the unrevealed initial path and gap given their displacements are linear interpolations plus centered bridges. Their normalized suprema have bounded moments after subtracting the interpolations, so only the polynomial allowed in (8) and a polynomial in $1+R/\sqrt m$ are needed. The resulting multiplier of $F(U)^{3/4}$, apart from $m^{-3/2}$, has fourth norm at most $Ch$. Indeed the sausage has eighth norm $O(h)$ by (5), and the polynomial times $\exp(C(h+R)^2/(Km))$ has bounded eighth norm by the Brownian Gaussian supremum tail, choosing $K$ sufficiently large. Hölder now proves (7).

For visits by the inserted loop, use marked slots of length $1/8$ with initial phase $\alpha$. Reroot the integrated loop at that phase in its marked leg, retaining the original phase for all obstacle tests. Its two successive halves have normalized marginal increment laws bounded by $2^{3/2}$ times free. Observe either half, using the comparison time $s=(K-2)m+\alpha$ for the first and $s=(K-2)m+\alpha+m/2$ for the second. Both observations end before $L+1$ and have the correct phases. Given the normalized loop increments and the free path increments from $L+\alpha$ onward, change the loop translation and path position at $L+\alpha$ to the observed half's initial position $y$ and the marked relative offset $q$. The density is

```math
 m^{-3/2} G_{L+\alpha}(y-x-b_0),
```

where $b_0$ is the offset up to sign plus the displacement from the loop root to the observed half's start. On the sausage this shift again has Gaussian tails on scale $\sqrt m$ in the sense of the preceding bound by $C(h+R)$, using the normalized loop supremum and the final path increments for $R$. The initial path conditional on its endpoint is a bridge. Apply (8) and precisely the same fourth-norm estimate. This proves (7). All constants here are uniform in the choice of obstacles. Only finitely many moment orders are needed below.

## 5. A comparison over one block

Start a free path from any point and use a Gibbs bath with any additional fixed periodic obstacles as in §1, testing those obstacles on the path too. Use the relaxed interior-phase convention of §1 for this upper bound. All probabilities of obstacle visits in §4 can then use that convention as well. Define subprobability measures $A_i$ on the endpoint after $i$ legs with survival imposed so far, without path fugacity, and let $`A_0=\delta_x`$. Put

```math
 D_i=A_i P_1-A_{i+1}\ge0.
```

This is the endpoint measure on first failure at leg $i$, indices starting at zero. For $1\le b\le B$, any measurable $0\le f(y)\le(1+|y-x|/\sqrt b)^p$, we claim

```math
 A_b(f)\le e^{-rb} P_b f(x) + C_p h\sqrt b .
 \tag{9}
```

We only need $p=0,6$. The estimates can be taken on the whole space by killing at the wall. Write $`f_i=P_{b-i-1} f`$ for $`0\le i<b`$.

### Counting marks at leg $i$

For $1\le m\le i/K$ condition at the end of the first $j=i-Km$ surviving legs. Use the two marks of §4 on the next $Km+1$ free legs, with trimmed phases. For the bath mark count all actual loops of length $m$ and all their legs, using the insertion identity at time $j$. Before further constraints the two masses are $b_m^{\rm trim}$ and $z^m c_m^{\rm trim}$. We may thin the bath count by $z^{-m}\le1$ so that both have leading mass $2h m^{-3/2}$. Equivalently attach weight $z^{-m}$ to each such marked hit. The first-failure indicator dominates the sum of these weights on histories surviving to $i$, less the number of unordered pairs of distinct marks occurring on the same leg there. This is just the two-term union inequality, valid also for weights in $[0,1]$ if the pair penalty is unweighted.

We compare with the free marked contributions from $j$, evaluated at $f_i$ at time $i+1$. The following is the full list of deductions.

1. A failure of the continuing path before leg $i$ due to obstacles already at $j$ (including the old bath), or failure of an inserted loop against them, costs (7). For present purposes freeze the old bath after conditioning at $j$ and take $A$ to include it and the surviving prefix. Failure of the inserted loop against itself costs the last bound of §4.
2. A self hit among the continuing legs before $i$, or a hit of the inserted loop on those legs, together with the mark costs $Ch^2 m^{-3/2}m$, summed over those earlier hits. This is §3 on a window of $Km+1$ legs. These cases exhaust all requirements for the inserted loop and for survival to $i$. In particular there is no requirement of avoiding the new leg $i$ for the inserted loop.
3. The pair penalty for marks at $i$ costs $Ch^2$ per $i$. For this upper bound drop path survival and use the original bath insertion formulas, then drop insertion restrictions. Use the fixed-later-leg sums of §3, including the same-loop case. The factors $z^m$ for these loops are bounded.

For the weighted assertions in this list, the endpoint test after free continuation is bounded by $C_p$ times $H_b$ up to time $i+1$. In a suffix estimate one may use the product of $`W_j=(1+\sup_{t\le j}|X_t-x|/\sqrt b)^p`$ and the corresponding suffix weight on scale $\sqrt{Km+1}$, times a constant. The free prefix has bounded moments of $W_j$, even when multiplied by the survival indicator.

To make explicit the measure used in these deductions, let $S_j$ denote survival of the first $j$ legs and let $d\Pi$ be the initial bath law. For a single bath mark the operation is

```math
 \int d\Pi(\mathcal B)\,{\bf1}_{S_i(X,\mathcal B)}
       \sum_{Y\in\mathcal B} M(X,Y)
 =
 \int d\Pi(\mathcal B)\int d\nu(Y)\, M(X,Y)
 {\bf1}_{Y\ \mathrm{admissible\ with}\ \mathcal B}
 {\bf1}_{S_i(X,\mathcal B\cup\{Y\})}.
```

Here $M$ includes the sum over the marked loop's legs, the length restriction and thinning. On the right first retain only $S_j(X,\mathcal B)$, then deduct items 1 and 2. The law with this retained indicator is exactly the original joint law restricted to prefix survival. In this identity $X$ is fixed before averaging its free increments. The analogous self-mark expression needs no insertion.

The important summation for item 1 is

```math
 \sum_{i=Km}^{b-1}
 \mathbb E[{\bf1}_{S_j}\, q_A]\le Km+1 .
 \tag{10}
```

A free extension hitting $A$ by $i+1$ implies failure somewhere between $j$ and $i$, possibly earlier than that hit due to a new self pair. The sum thus counts each first failure at most $Km+1$ times. The same joint law of the original path and bath is used throughout. Applying Hölder over both $i$ and histories gives a bound $C b^{1/4}m^{3/4}$ with $`W_j q_A^{3/4}`$ in place of $q_A$. Consequently item 1 summed over $i,m$ costs at most

```math
 Ch \sum_{m\le b}m^{-3/2}
       [b^{1/4}m^{3/4}+b(hm)^{3/4}]
 \le Ch\sqrt b .
 \tag{11}
```

Items 2 and 3 cost $C h^2 b^{3/2}\le Ch\sqrt b$. This averaging over first failures avoids any uniform assumption on a local particle density.

### Returning to the free endpoint test

A free mark on a suffix of length $a_1=Km+1$ is symmetric under spatial inversion relative to the suffix start, with mass $M$ given above after thinning. Replace its endpoint integral against $f_i$ by $`M P_{a_1} f_i`$ at the suffix start. The absolute error after averaging the prefix is

```math
 Ch m^{-3/2}\min(1,m/(b-i))
 \tag{12}
```

with a constant depending on $K,p$. To see this, use the weighted single-hit bound for the trivial estimate, and when $t=b-i-1\ge1$ use

```math
 |\nabla^2 P_t f(y)|\le C_p t^{-1}(1+|y-x|/\sqrt b)^p .
```

This follows by differentiating the Gaussian. The linear Taylor terms cancel by inversion, and both second moments, including the polynomial weight, are at most $C h m^{-3/2} a_1$ in suffix coordinates. This proves (12), including $i=b-1$ by the trivial estimate. Its sum is $O(h\sqrt b)$ since $\sum_m m^{-3/2}\min(1,m/u)\le C/\sqrt u$.

Now $`A_jP_{i+1-j}\ge A_iP_1`$ as measures. Thus the two free marked terms can be bounded below using $`A_iP_1 f_i`$. The missing spans $`m>i/K`$ and the errors in (4) cost at most $C(h/\sqrt{i+1}+h^2)$ per leg after testing. Altogether there are nonnegative errors $e_i$ with

```math
 D_i(f_i)\ge r A_iP_1 f_i-e_i,\qquad
 \sum_{i<b}e_i\le Ch\sqrt b.
```

Iterate $`A_{i+1} f_i\le(1-r) A_i P_1 f_i+e_i`$, using $(1-r)^b\le e^{-rb}$, to prove (9).

## 6. Smoothing, long loops and the choice of fugacity

The following step keeps the return-density factor for arbitrarily long paths. A row-mass estimate alone would lose too much here. For a block of $B$ legs the positive part of the signed endpoint measure $`A_B-e^{-rB}P_B(x,\cdot)`$ has mass weighted by $(1+|y-x|/\sqrt B)^6$ at most $C\sqrt h$, by (9) with the test supported on a positive set of the signed measure. For a nonnegative test $f$ which is a convolution of $G_B$ with a positive measure,

```math
 f(y)\le C B^{-3/2}\int_{|v-y|\le\sqrt B} f(v)\,dv .
```

Indeed for a single Gaussian at least half the ball has the linear term in the exponent difference nonnegative and the quadratic loss at most $\pi$. Integrating first against the positive excess therefore gives

```math
 z^B A_B(f)\le (Q*f)(x),\qquad
 Q=z^B e^{-rB}G_B+C\sqrt h\, J_B,\quad
 J_B(v)=c_0 B^{-3/2}(1+|v|/\sqrt B)^{-6},
 \tag{13}
```

where $J_B$ integrates to one. This holds uniformly after conditioning on any surviving prefix. The test class is preserved by convolution with $Q$.

Choose once and for all a sufficiently large absolute $D_0$ and let

```math
 z_*=\exp(r-D_0 h^{3/2}).
 \tag{14}
```

For $`1\le z\le z_*`$ and sufficiently small $h$, $z^Be^{-rB}\le e^{-D_0\sqrt h/2}$, so $`\|Q\|_1\le 1-c\sqrt h`$. The same bound holds for the fugacity-weighted block survival by (9) with $f=1$. For $n\ge B$ the fugacity-weighted surviving path kernel with $n$ legs is bounded by

```math
 C n^{-3/2}e^{-c n h^{3/2}}
 \tag{15}
```

uniformly in the start, endpoint, cube and old obstacles. To prove this, write $n=lB+s$, $`B\le s<2B`$, discard restrictions in the last $s$ legs and use their kernel $z^sG_s$ as final test. Iterating (13) backwards by conditioning gives the bound $`z^s Q^{*l}*G_s`$. Normalize $Q$ to a probability. Its Gaussian fraction is at least $1/2$ for small $h$ since $z^B e^{-rB}\ge e^{-4Z}$. With $j$ Gaussian choices the supremum is at most $((j+1)B)^{-3/2}$, and the probability of $`j<l/4`$ is exponentially small in $l$ by the binomial bound (or Markov applied to $2^{-j}$). This proves (15). The final free kernel makes this argument pointwise, even if the preceding measure estimates were integrated ones.

For all $`0<z\le z_*`$ equation (3) has exponential spatial decay with constants independent of the cube and $z$, for fixed small $h$. The thinning factor used in (9) exceeds one for $`z<1`$. For $z\le e^{-h}$ use the free bound $z^n G_n$, and for $`e^{-h}<z<1`$ use unthinned bath marks in §5. In this case the missing factor $1-z^m\le hm$ has summed cost $Ch^2 b^{3/2}$, and all bounds through (15) hold. In the Gaussian fraction argument use $z^B e^{-rB}\ge e^{-1-4Z}$ on this extended interval. To see spatial decay explicitly, for $n\ge B$ interpolate the minimum of (15) and $e^{rn}G_n(x-y)$ by their geometric mean with a sufficiently small positive weight on the latter, so the time exponent is still at most $-c'nh^{3/2}$. Use $u n+v|x-y|^2/n\ge2\sqrt{uv}|x-y|$ and sum $n^{-3/2}$. The finitely many smaller $n$ are Gaussian bounded. The free estimate for $z\le e^{-h}$ gives the same conclusion.

We also need the following consequence at $`z_*`$. For any nonnegative test of a single leg, the expected sum over all legs of bath loops of lengths $`n>B`$ is bounded by the test integrated against

```math
 C\sqrt h\,dy\,d\mathbb P_y^1 ,
 \tag{16}
```

where $\mathbb P_y^1$ is free one-leg Brownian motion. Indeed insert one loop, reroot on the tested leg, and drop constraints involving this leg. Given its endpoints the remaining $n-1$ legs must survive against the original bath and themselves. Use (15) for that open path, sum $`\sum_{n>B}(n-1)^{-3/2}\le C/\sqrt B`$ and include the bounded extra $`z_*`$. In particular this argument does not require any domination of the full gas by a free loop gas at positive log fugacity.

## 7. A lower comparison for paths carrying the short-loop cost

For a prescribed single leg $U$ let

```math
 V(U)=\sum_{m\le B}z_*^m\int dy\,dW^m_{yy}(Y)\,
       {\bf1}_{U\ {\rm hits\ leg\ zero\ of\ }Y}.
```

This uses full space and ignores every restriction on $Y$. It is translation invariant in $U$. Given all long bath loops, the conditional probability that no short loop hits a prescribed path $X$ is at least $`\exp(-\sum_i V(X^{[i]}))`$, where $X^{[i]}$ denotes leg $i$. To see this, split the short loops into those hitting $X$ and the rest in the conditional partition function. Dropping every restriction on the former and their mutual interactions with the rest bounds the partition function above by the avoiding partition function times the exponential of their bare mass. The union bound over leg pairs and rerooting gives that mass at most $`\sum_i V(X^{[i]})`$. This argument uses only a finite length cutoff.

On a free block of $b\le B$ legs impose

```math
 F_b={\bf1}_{\rm no\ internal\ self\ hit}\,
           \exp(-\textstyle\sum_{i<b}V(X^{[i]})).
```

For any $0\le f\le1$ the endpoint measure satisfies

```math
 z_*^b\,\mathbb E_x[F_b f(X_b)]\ge P_b f(x)-Ch\sqrt b .
 \tag{17}
```

We give the proof because retaining the full exponential to leading accuracy is necessary even on blocks of order $1/h$.

Use $A_i$ now for the endpoint measure weighted by $F_i$, $`D_i=A_iP_1-A_{i+1}`$, and $`f_i=P_{b-i-1} f`$ as before. The soft loss at step $i$ is at most $`V(X^{[i]})`$, averaged with prefix weight $F_i$. Its mass per free leg is

```math
 \sum_{m\le B}z_*^m c_m\le 2Zh+Ch^{3/2},
```

by (4), $`z_*^m-1\le Chm`$ and $\sum_{m\le B}m^{-1/2}\le C\sqrt B$. Replacing the endpoint by a free endpoint times this mass costs $Ch/(b-i)$ by the symmetric Taylor argument (12) with suffix length one. The weighted second moment used there is $O(h)$ by §3, summed over $m$.

For a self hit of span $m\le i$ drop all weights after the first $i-m$ legs. Its free mass is $b_m$, and (12) again controls the error, now with suffix length $m+1$. To replace $`A_{i-m}P_{m+1} f_i`$ by $`A_iP_1 f_i`$ costs at most $C h m$ before multiplication by $b_m$. Indeed the total loss per leg is bounded by $Ch$ by the same union bound using free marks and dropping weights. Thus the summed replacement cost is $Ch^2 b^{3/2}$. Since $`\sum_{m\le i} b_m\le 2Zh+Ch^2`$, this gives

```math
 D_i(f_i)\le r A_i P_1 f_i+e_i,\qquad
 \sum_{i<b}e_i\le C(h\sqrt b+h^{3/2}b+h^2 b^{3/2})\le C h\sqrt b .
```

Iteration gives a lower bound $(1-r)^b P_b f(x)-Ch\sqrt b$ before fugacity. Since $`z_*^b\le C`$ and $`z_*^b(1-r)^b\ge1-C b h^{3/2}`$, (17) follows.

A useful consequence is that we can further thin this weighted path measure, by a factor in $[0,1]$ depending only on the displacement, so its displacement density $g_b$ satisfies

```math
 0\le g_b\le G_b,\qquad \|G_b-g_b\|_1\le Ch\sqrt b .
 \tag{18}
```

Indeed take the minimum of the two densities, using (17) on the set where the weighted density is smaller. The path measure before thinning has density at most $`z_*^b\le C`$ relative to free motion. This latter bound is retained for testing events inside a thinned block. All these measures are translation invariant in the starting point.

## 8. Closing paths and recovering the density

At $`z_*`$, the contribution of winding $k$ to the volume-averaged diagonal of (3) has thermodynamic lower limit at least

```math
 k^{-3/2}
 \begin{cases}
  1-Ch\sqrt k,& k\le B,\\
  1-C k h^{3/2},& k>B.
 \end{cases}
 \tag{19}
```

We prove this winding by winding.

For $k\ge2$ partition the legs into $N=\max(2,\lceil k/B\rceil)$ consecutive blocks of lengths $b_i$ differing by at most one. In particular $b_i\le B$, $k-b_i\ge k/3$, and $b_i$ is comparable to $k/N$. For a fixed closed path the short-loop comparison in §7 applies conditionally on the long loops. Keep the indicator of no long-loop hit, the wall constraint and all self constraints, and use the exponential lower bound there. Thus we may use the thinned weighted blocks (including their fugacities) independently before closing, then subtract losses for wall exit, cross-block self hits and long-loop hits. The law against which long-loop hits are counted is the **original marginal** on the long loops, since the lower bound on short-loop avoidance is uniform in them.

The mass at closure before these subtractions is $`(g_{b_1}*\cdots*g_{b_N})(0)`$. The difference from $G_k(0)$ is at most

```math
 \sum_i \|G_{b_i}-g_{b_i}\|_1\,(k-b_i)^{-3/2}
 \le C k^{-3/2} h\sqrt{kN}
 \tag{20}
```

by telescoping and (18). This convolution at zero is justified by integrating the intermediate endpoints under the unnormalized bridge. Because there are at least two blocks, null sets of individual displacements have zero weight at closure.

For a specified hit involving two different blocks, keep only these two blocks as paths. Each is dominated by $C$ times the free path measure and every other displacement density by its free one. Hence its mass is at most $C G_k(0)$ times its probability on a normalized free $k$-bridge. This also works with two blocks in total, by the pointwise path weights bounded by $C$. At circular separation $d_0\le k/2$ there are at most $\min(k,N d_0)$ pairs crossing a cut (count forward arcs). Thus by §3 the relative cross-block loss is at most

```math
 Ch\sum_{1\le d_0\le k/2}\min(k,N d_0)d_0^{-3/2}
 \le Ch\sqrt{kN}.
```

Likewise for a long-loop hit keep only the block of the tested leg. By (16), (5) on half slots, and the free closed-bridge comparison of §3, this costs at most $Ch\sqrt h$ per leg relative to $G_k(0)$, after integrating the free translated bath leg. For the wall loss, at each fixed $k,h$ even the unthinned weight is at most $`z_*^k`$ times free measure. The volume average of the exit probability of the free translated bridge tends to zero as the cube grows, by boundedness of each continuous path and dominated convergence. No uniformity in $k$ for this limit is required.

Since $h\sqrt{kN}\le Ch\sqrt k$ for $k\le B$ and $\le Ch^{3/2}k$ otherwise, this proves (19) for $k\ge2$. For $k=1$ there is no self constraint. Use $e^{-V}\ge1-V$ and the two half-slot estimate for independent translated bridges in §3, giving mean short cost at most $`Ch\sum_{m\le B}z_*^m m^{-3/2}\le Ch`$ on the normalized unit bridge. Long loops and walls are as above, and $`z_*\ge1`$.

Sum (19) up to $M=\lceil h^{-3/2}\rceil$, discarding the remaining nonnegative terms. First take the thermodynamic lower limit for this finite sum. We get

```math
 \begin{split}
 \liminf_{D\uparrow\mathbb R^3} d_D(z_*)
 &\ge Z-C\left[M^{-1/2}
       +h\sum_{k\le B} k^{-1}
       +h^{3/2}\sum_{k\le M}k^{-1/2}\right]\\
 &\ge Z-C h^{3/4}.
 \end{split}
 \tag{21}
```

Here $h\log(2/h)=O(h^{3/4})$. In particular the thermodynamic limit was not coupled to the dilute limit.

## 9. A two-sided density estimate in the normal region

The preceding bounds also locate the density at a prescribed positive chemical potential. For

```math
 1\le z\le z_*,\qquad \delta=r-\log z\in[D_0 h^{3/2},r],
 \qquad g_{3/2}(u)=\sum_{k\ge1}u^k/k^{3/2},
```

we have the uniform estimate

```math
 \limsup_{D\uparrow\mathbb R^3}
 |d_D(z)-g_{3/2}(e^{-\delta})|
 \le C\big[h\log(2/h)+h^{3/2}/\sqrt\delta\big].
 \tag{22}
```

Thus for $\delta/h^{3/2}\to\infty$ in this range the density deficit from $Z$ is asymptotic to $2\sqrt{\pi\delta}$ in both thermodynamic envelopes. In fact $Z-g_{3/2}(e^{-\delta})=2\sqrt{\pi\delta}+O(\delta)$ by integral comparison of the decreasing function $(1-e^{-\delta x})x^{-3/2}$, with the integral evaluated by parts. At $\delta$ of order $h^{3/2}$ the last error in (22) is of the same order as this deficit.

For the lower estimate at $z$ use the very same thinned blocks of §8. The actual short-loop cost only decreases, and (16) holds uniformly at $z$. Include the extra factor $`(z/z_*)^k\ge e^{-\delta k}`$ on all terms before subtraction. By nonnegativity we obtain (19) with the additional factor $e^{-\delta k}$, even where its lower bound is negative. This argument compares explicit bounds and uses no monotonicity of individual winding contributions.

For the other direction denote by $K_j(x,du)$ the surviving open-path measure under the interior-phase upper-bound convention with the factor $z^j$ included, $`K_0(x,du)=\delta_x(du)`$. We use

```math
 \|K_j(x,\cdot)\|_1\le C e^{-c\delta j},\qquad
 K_j(x,u)\le C e^{-c\delta j}j^{-3/2}\quad(j\ge1).
 \tag{23}
```

Indeed in §6 one has $`\|Q\|_1\le e^{-\delta B}+C\sqrt h\le e^{-\delta B/2}`$, enlarging $D_0$ if needed since $D_0\sqrt h/2\le\delta B\le4Z$. The same holds for the row mass over a block. Use the convolution proof of (15) and the free bound on shorter remainders.

Partition $k$ legs successively by taking, when $a\ge2$ legs remain, $b=\min(B,\lfloor a/2\rfloor)$, leaving $s=a-b\ge b$. Stop with a single last leg. Telescope the exact kernel against $e^{-\delta k}G_k$, with the exact prefix of length $j=k-a$ and free tilted suffix after each replacement. For a block with $s\ge b$, the contribution to the upper error is at most

```math
 C h\sqrt b\,e^{-\delta s}
 \int K_j(x,du)\,s^{-3/2}(1+|y-u|/\sqrt s)^{-6}.
 \tag{24}
```

In fact, conditional on a surviving prefix ending at $u$, the block difference tested against $G_s(y-\cdot)$ is bounded by (9) multiplied by $z^b\le C$. Use

```math
 G_s(y-v)\le C s^{-3/2}(1+|y-u|/\sqrt s)^{-6}
                     (1+|v-u|/\sqrt b)^6
```

by the triangle inequality. The Gaussian main term has precisely coefficient $z^b e^{-rb}=e^{-\delta b}$. Summing these differences telescopes because the exact prefix integrates the conditional kernel of the next block, with no Markov assumption on its endpoint alone. For the last single leg the positive difference is at most $`(z-e^{-\delta})G_1\le ChG_1`$ before integration against $K_{k-1}$.

Since $j+s\ge k/2$, either $s\ge k/4$ or $j\ge k/4$. In the first case use the mass bound in (23), in the second its density bound and the bounded integral of the test in (24). This gives $`C h\sqrt b\, k^{-3/2} e^{-c'\delta k}`$ per block, and the analogous estimate with $b=1$ on the last leg (directly for $k=1$). The sum of $\sqrt b$ over the partition is at most $C\sqrt k$ if $k\le B$ and $Ck/\sqrt B$ otherwise, by the geometric decrease after the full blocks. We conclude

```math
 K_k(x,y)\le e^{-\delta k}G_k(y-x)
    +C k^{-3/2}e^{-c'\delta k}
          \begin{cases}h\sqrt k,&k\le B,\\ h^{3/2}k,&k>B.\end{cases}
 \tag{25}
```

For the diagonal average sum the upper bounds, and use finite partial sums followed by monotone convergence of the clipped lower bounds for the thermodynamic lower limit. The two errors sum to the right side of (22) since $\sum_{k\ge1}k^{-1/2}e^{-c'\delta k}\le C/\sqrt\delta$. This proves the claimed estimate independently of existence of a limiting pressure derivative.

### Consequences for the kernel

The density estimate has a pointwise bulk counterpart. Let $x,y$ stay fixed in thermal units in the expanding cubes, or let both recede from the wall with fixed difference $v=y-x$. For the actual kernel (3),

```math
 \limsup_{D\uparrow\mathbb R^3}\left|
 \gamma(x,y)-\sum_{k\ge1}e^{-\delta k}G_k(v)\right|
 \le C[h\log(2/h)+h^{3/2}/\sqrt\delta].
 \tag{26}
```

The constant does not depend on the fixed difference. The upper estimate is already (25). For the lower estimate, close the blocks of §8 at displacement $v$ in place of zero. The bound (20) is unchanged by the supremum estimate there. The free **unnormalized** bridge mass of any specified self hit, for legs separated by $d$ in the forward order, is at most
$Ch k^{-3/2}\min(d,k-d)^{-3/2}$, uniformly in $v$. To see this, mark two corresponding half slots. Given their free increments $U,V$ and offset $q$ between their starting positions, the two remaining displacement densities are

```math
 G_{d-1/2}(q-U_{1/2}),\qquad
 G_{k-d-1/2}(v-q-V_{1/2}).
```

The latter includes both outside portions by convolution. Take suprema and integrate $q$ over the sausage as before. For a single marked half slot the remaining density is at most $C k^{-3/2}$, so (16) gives the same bound on long-loop hits as in §8 in absolute kernel units. The single-slot argument also handles the short cost for $k=1$. For each fixed $k$ and $v$, the wall error vanishes by the free bridge estimate. This proves a lower bound with leading term $e^{-\delta k}G_k(v)$ and absolute error at most $C e^{-\delta k} k^{-3/2}$ times $h\sqrt{k}$ or $h^{3/2}k$ as in (25). Use the positive part before summing, as in (22). For the lower comparison here and in (22), the factor $`(z/z_*)^k`$ multiplies the entire lower expression, including its error, before taking its positive part.

In particular, on the scale $v=u/\sqrt\delta$ for each fixed $u\ne0$, and with $\delta/h^{3/2}\to\infty$ in the stated range, both bulk envelopes of $\gamma(x,y)/\sqrt\delta$ tend to

```math
 \int_0^\infty s^{-3/2} e^{-s-\pi|u|^2/s}\,ds
       =\frac{e^{-2\sqrt\pi |u|}}{|u|}.
 \tag{27}
```

Indeed take the volume limit first, use (26) and then take the Riemann sum of mesh $\delta$. The integrand extends continuously to zero and has an exponential tail. For the integral, set $a_0=\sqrt\pi|u|$ and $t=\sqrt s-a_0/\sqrt s$. In the Gaussian integral over $t$, the two terms of $dt=(s^{-1/2}+a_0 s^{-3/2})ds/2$ give equal contributions by $s\mapsto a_0^2/s$.

There is also a volume-uniform exponential bound on this length scale, including at the lower end $\delta=D_0 h^{3/2}$. Namely, with $D_0$ sufficiently large,

```math
 \gamma(x,y)\le C e^{-c\sqrt\delta\,|x-y|}.
 \tag{28}
```

Here are details so this spatial assertion does not rely on an additive bulk estimate. Tilt each block transition by $e^{\theta\cdot(y-x)}$, for $|\theta|=\epsilon\sqrt\delta$ with a small fixed $\epsilon$. These factors telescope along a path. The positive excess measure $E$ of §6 before multiplication by $z^B$ satisfies both the weighted estimate there and $`E\le G_B(y-x)\,dy`$. Writing $w=|y-x|/\sqrt B$, we have

```math
 \int (1+w)^6 e^{\theta\cdot(y-x)}\,dE
 \le C\sqrt h+C|\theta|^2 B .
```

Indeed $e^t\le 2+C t^2 e^{|t|}$, and the second term is integrated against the free Gaussian, since $|\theta|\sqrt B\le1$ for small $\epsilon$. The proof of (13) therefore bounds tilted transitions on the same test class by convolution with a translated Gaussian of mass $e^{-\delta B+|\theta|^2 B/(4\pi)}$ and a $J_B$ term of mass $C(\sqrt h+\epsilon^2\delta B)$. Translation simply shifts the Gaussian center by $B\theta/(2\pi)$ in displacement coordinates. The total mass is at most $e^{-c\delta B}$, first choosing $\epsilon$ small and then $D_0$ large, since $\delta B\le4Z$ and $\sqrt h\le2\delta B/D_0$. The Gaussian fraction is at least $1/2$ by the same choices. The tilted final free remainder is also a translated Gaussian with bounded mass, so the binomial convolution proof of (15) gives $C k^{-3/2}e^{-c'\delta k}$ for the tilted kernel, using free domination for $`k<B`$. Sum and choose $\theta$ along $y-x$ to obtain (28). This argument applies to the full spatial supremum, whereas (26) and (27) concern bulk points only.

## 10. From density to temperature

Set $d=\lambda^3\rho$. If the right side of (21) is strictly greater than $d$, any sequence of fugacities attaining this limiting density must be eventually below $`z_*`$, because $`z\,\partial_z d_D(z)=\mathrm{Var}(N)/|D|\ge0`$ by differentiating the finite partition sum. Thus §6 precludes the off-diagonal order in the question. The constants in the spatial decay may depend on $h$, as the separation limit is taken at fixed physical parameters.

For $t=T/T_c^{(0)}$ we have

```math
 d=Zt^{-3/2},\qquad h=\xi t^{1/2}/Z^{1/3}.
```

On $1\le t\le2$, $Z-d\ge c(t-1)$. This gives the strict comparison for $`t>1+C_1\xi^{3/4}`$ there, choosing $C_1$ large enough. For $t\ge2$ with $h\le h_0$ the same holds upon choosing a sufficiently small fixed $`h_0>0`$.

For completeness, when $h\ge h_0$ take $`z=2d=2(\xi/h)^3<1/2`$ for sufficiently small $\xi$. Just keep winding one in (3). By insertion and dropping restrictions, the expected number of its hits on bath legs on a free normalized unit bridge is bounded by

```math
 C(1+h^3)\sum_{m\ge1} z^m m^{-3/2}
 \le C(1+h^3)z .
```

Indeed on half slots the relative sausage fits in a ball of radius $h$ plus a random oscillation with bounded third moment, also for $h$ large. The wall correction vanishes in volume average. Therefore $`\liminf d_D(z)\ge 2d[1-C(1+h^3)z]>d`$ uniformly in this range since $(1+h^3)z\le 2\xi^3(1+h_0^{-3})$. Smaller fugacities give exponential decay directly from the ideal kernel bound. This treats **all** higher temperatures without temperature monotonicity.

Restoring units multiplies the kernel by $\lambda^{-3}$ and rescales distance by $\lambda$. The resulting exponential bound makes the iterated limsups of the spatial supremum zero. Taking the supremum as in the question, including its empty-set convention, proves (1).

## 11. What is checked

The accompanying Python program checks polynomial identities for the single-hit normalization and Gaussian comparisons, finite analogues of loop insertion and first-failure counting, finite endpoint and cut counts, and the arithmetic of the error exponents. It also runs deliberately incorrect variants that the checks must reject. It is not a formal verification of the probabilistic argument. In particular the Gaussian conditioning, the Gibbs insertion identities and the comparison inequalities require mathematical review. The estimates have unspecified absolute constants. They provide no numerical enclosure of a linear coefficient.
