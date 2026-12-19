# PC-11108 · A sharp four-party witness and a test with two orientations

## Result and scope

For **the specified 23-term witness**, the tensor-product quantum maximum $`S_*`$ satisfies

```math
 7.34814709889656282198 < S_* < 7.34814709889656282200 .
```

Section 6 gives an exact algebraic characterization by a unique polynomial system root in a rational box. The lower certificate uses six nonzero amplitudes and rational measurement matrices. For this example the white-noise visibility threshold is $0.952621103767935938\ldots$. With independent losses, an optimal fixed binary assignment for missed detections gives a pure-state efficiency threshold of $0.973846358308023657\ldots$ for these measurements.

The protocol below uses two orthogonal lines of stations. For **each fixed unknown inertial frame**, at least one line has the required time order. It covers **every finite speed** in the ideal point-event, continuous-clock model. No reconstruction of the frame or speed is needed. With finite time bins the relevant null bound on at least one of the specified delayed-arm scores is $7+1/60$, with a sharp general formula for the timing penalty. We allow dependence on a party's own time, even discontinuous dependence. The main version treats local delay choices as operational inputs. A variant uses only no-signaling in the measurement settings plus an explicit condition on when the delay becomes knowable.

**This is a theoretical partial solution.** No photons were measured. No empirical independence, no-signaling or violation is asserted. A finite-duration instrument needs extra physical assumptions or a bounded range of speeds. Observations in coarse bins cannot establish no-signaling conditional on arbitrarily fine clock values.

### Comparison

* [Bancal et al., Nature Physics 8, 867–870](https://doi.org/10.1038/nphys2460) and [their detailed Appendices B–E](https://arxiv.org/abs/1110.3795) give the inequality, the conditional Clauser–Horne argument, a value 7.2014, a reported maximum 7.3481, and the delayed-marginal idea. Appendix E gives an eight-rotation construction and simpler alternatives with added assumptions. Our number agrees with their rounded maximum. We supply a global optimality certificate, a different geometry, an explicit control of time-sampling mismatch, and a finite-data rule. No claim of a larger violation than the underlying optimized value is intended.
* [Li, Hu, Deng and Scarani](https://arxiv.org/abs/2608.05271) obtain $4+2\sqrt2$ against 6 for a **different** four-qubit cluster witness. Its white-noise threshold $6/(4+2\sqrt2)\simeq0.87868$ is appreciably lower. The optimum here concerns only the expression in PC-11108. [Del Santo and Gisin](https://arxiv.org/abs/2610.37854), Eqs. (13)–(14) and accompanying discussion, distinguish the predicted violation from its experimental demonstration. The comparison here is to the supplied statement and these sources. No separate proposal text was available in the supplied materials.

## 1. Two useful inequalities

Use the order $A,B,C,D$, settings $x,y,z,w$, outcome bits $a,b,c,d$ with sign $(-1)^{\rm bit}$. In the formulas below a product in a score is averaged at the indicated settings. Write $`S=H+J_B+J_C`$, with

```math
\begin{aligned}
 H&=-3A_0-3D_0+A_0D_0,\\
 J_B&=(B_0+B_1)(-1-A_1+A_0D_0-A_1D_0)
       +(B_0-B_1)(1+A_0)D_1,\\
 J_C&=C_0(-1+A_0+2A_1-D_0+A_0D_0+2A_1D_0)
       -2C_1(1+A_0)D_1 .
\end{aligned}
```

These are exactly the terms in the question. No term uses both late parties. No-signaling (NS) means that summing out any party leaves a distribution independent of its input. This implies all smaller marginal equalities by iteration. Conditional locality (CL) means that for fixed $a,x,d,w$ of positive probability the conditional law of $b,c$ is a mixture of product response laws in $y,z$, with weights independent of $y,z$.

For compact exact certificates, identify a setting word or an outcome word with the hexadecimal digit of its binary expansion. Let $P_{ij}$ have setting digit $i$ and outcome digit $j$. The event with retained parties $T$ expands as

```math
 P_{ij}^{T}=2^{-|T|}\sum_{U\subseteq T}(-1)^{\sum_{h\in U}j_h}
        \left\langle\prod_{h\in U} X^{(h)}_{i_h}\right\rangle .
```

Here $`i_h,j_h`$ are the corresponding bits. This follows by multiplying the sign indicators and using NS.

**CL and NS give $S\le7$.** Let $E$ be $a=d=0$ at $x=w=0$. In the law conditional on $E$ let $`p_y,q_z`$ be the probabilities of bit zero at B and C, and $r_{yz}$ the joint zero probability. Set

```math
 I=\sum_{ji\in L}P_{ij}
 +P(E)(1-p_0-q_0+r_{00}+r_{01}+r_{10}-r_{11}),
\quad L=\{80,12,33,43,84,36,07,77,28,\mathrm{c}8,2\mathrm{c},\mathrm{cc}\}.
```

The two-digit list here is **outcome first**. Interpret the last term as zero if $P(E)=0$. At deterministic conditional responses, substitute the four zero indicators in the parentheses. For $`(q_0,q_1)=(0,0),(0,1),(1,0),(1,1)`$ the result is respectively $`1-p_0,1-p_1,p_1,p_0`$. Convexity gives $I\ge0$. The expansion above gives $8I=7-S$, the certificate from Bancal et al. The all-minus output attains 7.

**NS alone gives $S\le9$.** Here is an additional positivity certificate. Each token $ijm$ is **setting first**, then outcome, then integer weight. Expand to obtain $9-S=2\sum mP_{ij}$.

```
001 011 031 051 061 084 091 0b1 0c1 0d1 0f1
112 131 161 212 261 2a1 302 334 344 372
431 461 482 502 521 571 632 641 681 702 772
824 861 882 8c5 a01 ae1 c01 c23 cc2 e21 ec1
```

For sharpness, the following is a table $Q$. In row-major order by setting digit, each string lists four times the probabilities of the 16 outcomes in digit order.

```
0010100100000010  0010010100000010  0010110000001000  0010020000001000
0010100100000010  0001011000000010  1000011000001000  0100011000001000
0000100000100011  0000010000100011  0000100000101100  0000010000101100
0000100000100011  0000010000010020  0000100010000110  0000010001001010
```

Locally replace B's setting by 1 if $f=0$, retaining the actual setting if $f=1$. At C replace by 0 if $g=0$, retaining it if $g=1$. Direct summation gives NS for every table $Q_{fg}$ and

```math
 S(Q_{fg})=5+2f+2g .
```

If either flag is zero, CL follows even conditional on AD. Sample the single-setting party's bit first as a shared variable, then use the conditional distribution of the other party for its own input. NS ensures the first marginal is well-defined. All expansions and table checks are finite integer or rational tests in the verifier.

## 2. What can be inferred by alternating delays?

Fix the geometry and consider one trial law. The assumptions for the main test are as follows.

1. The four settings are fresh independent fair bits. The two local timing controls are independent of each other and of the settings. Choices are independent of the hidden state in the sense of free interventions. Timing controls may be chosen earlier than basis settings. The latter are first available at their measurement events, modeled as points. There is a fixed preferred inertial frame and a fixed $`1<\kappa=v/c<\infty`$.
2. The early measurements precede both late ones in preferred time in the configuration used for the bound. For late events outside one another's $v$-cones, CL holds. This is the usual screening assumption in the problem. Given the early record, all shared causes of the two late outputs can be included in the mixing variable, independent of their fresh settings. No assumption of quantum behavior on connected runs is needed.
3. The operational law is NS in the inputs $(x,(y,t),(z,u),w)$, where $t,u$ are the local time controls. In particular the ABD marginal is a function of its own inputs including $t$, independent of $z,u$. Likewise ACD depends on $u$, independently of $y,t$. We need these properties almost everywhere under the actual input laws, including at atoms. Section 3 gives collection events making the grouped tests meaningful. For the conditional-on-time claim these controls are genuine free inputs. Postselecting on detector timestamps that depend on outcomes would not justify it. Section 2.3 gives a different sufficient assumption if time itself is not included in NS.

### 2.1 A sharp bound for unequal time samples

For the ABD arm use B times distributed as $\mu$, with C delayed. For the ACD arm use C times distributed as $\nu$, with B delayed. These local distributions are restrictions or reweightings absolutely continuous with respect to the corresponding actual clock laws. Both delay arms must have support in the experiment. By NS, scoring these triples gives

```math
 T=H+\int J_B(t)\,d\mu(t)+\int J_C(u)\,d\nu(u).
```

In particular the AD term is shared. Let $R$ be the measurable set of blind pairs of times. Assume early precedence throughout the scored windows. By Section 1,

```math
 H+J_B(t)+J_C(u)\le
 \begin{cases}7 &(t,u)\in R,\\9&\text{otherwise}\end{cases}
 \qquad (\mu\times\nu)\text{-almost everywhere}.
```

The 9 uses the actual joint law for the two times. Separate triples that merely agree on AD do not suffice for this step.

Define

```math
 D_R=\sup_{F,G}\{\mu(F)+\nu(G)-1:
        (\mu\times\nu)((F\times G)\cap R)=0\}.
```

The supremum is over measurable sets at B and C. It lies in $[0,1]$ by taking one whole set and one empty set for the lower bound. Then the **sharp delayed-arm bound** in this NS and CL class is

```math
                         T\le7+2D_R.                     \tag{1}
```

To prove it, write $`(H+J_B+J_C-5)/2=p(t)+q(u)`$. Move an additive constant between the functions to make the essential supremum of $p$ equal to 1. Then $q\le1$ almost everywhere, since the sum is at most 2 on a product law. Replace negative values by zero. This can only increase the mean sum and preserves the upper bound 1 on $R$, since neither function exceeds 1. For $`0<h<1`$, the sets $`F=\{p>h\}, G=\{q>1-h\}`$ satisfy the defining condition. Integrate their masses in $h$, using $`\int_0^1 {\bf1}_{p>h}\,dh=p`$ for $p\in[0,1]$. This gives (1).

Conversely take $`f={\bf1}_F(t),g={\bf1}_G(u)`$ in $Q_{fg}$, setting flags to zero outside the scored supports. If needed restrict first to the sets where the respective sampling densities are positive, so null intersections there are null also under actual clock laws. These local input maps preserve the full NS property, including for time choices. Almost every blind pair has a zero flag, so CL holds. The score is $5+2\mu(F)+2\nu(G)$. Taking the supremum proves sharpness. This claim concerns the stated operational constraints. Additional causal restrictions elsewhere can reduce the maximum.

There is also a direct realization when A can send hidden information at speed $v$ to D and D to both late sites. Generate AD successively according to $Q$, then make their record and a common draw of the reference outputs at $(y,z)=(1,0)$ available to both. Each site using its reference setting returns that draw. A site using a different setting samples its conditional output given the remote reference bit and AD. This works whenever at least one effective setting is a reference, by NS. On a connected pair the later site can instead condition on the actual earlier setting and output received, which also handles two nonreference settings. The earlier marginal is correct by NS. The model needs no advance knowledge of the remote flag. Thus in suitable connected early geometries the construction is more than an abstract table.

### 2.2 Uniform windows and an unknown boost

Use $ct_{\rm lab}$ as time coordinate, and write $\boldsymbol\beta$ for the boost to the preferred frame in units of $c$, $\gamma=(1-|\boldsymbol\beta|^2)^{-1/2}$. A common time origin is implicit. Let the B-to-C displacement have length $L$, let $`s=\boldsymbol\beta\cdot(\mathbf r_C-\mathbf r_B)`$, and set $\delta=u-t-s$. The transformed time difference is $\gamma\delta$. By invariance of the spacetime interval the squared preferred spatial separation is $L^2-(\delta+s)^2+\gamma^2\delta^2$. Blindness is exactly

```math
  [1+(\kappa^2-1)\gamma^2]\delta^2+2s\delta+s^2-L^2<0 .
```

Thus the admissible lab differences $u-t$ form an open interval $I=(l,h)$ containing $s$ for every finite speed.

Take uniform windows $[a,a+W]$ and $[a+q,a+q+W]$. Then

```math
             D_R=\min\{1,\mathrm{dist}(q,I)/W\}
             \ \le\ \min\{1,|q-s|/W\}.                  \tag{2}
```

Indeed, for any admissible $F,G$, almost every shift $r\in I$ has zero overlap length of $F+r$ with $G$, by integration in the coordinates $t,r=u-t$. The union of the two shifted sampling windows has length $W+\min(W,|q-r|)$. This bounds $\mu(F)+\nu(G)$ by that length divided by $W$. Take the infimum over this full-measure set of shifts. For the reverse inequality if $q\ge h$, use the full B window and the portion of the C window at or above $a+W+h$. If $q\le l$, use the full B window and the C portion at or below $a+l$. For $q\in I$ the lower bound is zero. This proves (2) without evaluating conditional probabilities on a measure-zero simultaneity line.

In particular matched uniform windows at the right relative shift incur zero penalty. Mismatched time distributions can give $`T>7`$ even under the null. In the limit of arbitrarily large finite speed $I$ shrinks to $s$, making the speed-independent penalty in (2) sharp for a given window pair. The bound need not be jointly sharp for a scan over many pairs. For example at zero boost in a unit time range, taking B uniform on $[0,1/2]$ and C uniform on $[1/2,1]$ in the two arms gives $W=q=1/2$. At large finite speeds the sharp value approaches 9. Agreement on AD and fixed-time NS alone would miss this artifact. A split by which station was earlier needs a justification of the resulting local time distributions.

### 2.3 Variant with NS only in the four settings

Suppose instead that at fixed times the four settings obey NS, and assume the following causal delay condition. Replacing a trigger by a later one makes no change detectable by hidden influences before the original trigger, and the choice to wait is fresh at that event. In particular for almost every blind pair, delaying C to the remote reference time leaves ABD unchanged, by exclusion from the past $v$-cones of A, B, D. The same holds for delaying B and preserving ACD. This is the type of intervention used in [Bancal et al., Appendix D](https://arxiv.org/abs/1110.3795). It requires identical prior histories, including any signals from switches. Merely preprogramming the two delays independently of the source does not ensure it. Assume also a common AD distribution, as follows if no timing decision can reach the early sites. These conditions permit a proof without timing NS.

The bound 7 on the blind region still follows by substitution. Off that region two independent NS triples agreeing on AD have sharp cap $37/3$. To check, each token below denotes triple B (ABD) or C (ACD), then its three-bit setting and outcome as single digits, then a weight $m$. The indicator expansion gives $37/3-S=(8/3)\sum mP^{\rm triple}_{ij}$.

```
B012 B212 C042 B041 B111 B332 C422 B052 B661 C333
B072 C444 B301 C303 B402 B461 B602 B122 C021 B241
```

For equality the two arrays below list three times each row in order, with ABD first. They are NS and agree on AD, as direct marginalization verifies.

```
10010010 10010010 10010010 01100010 00101001 00101001 00101001 00100110
10010010 10010010 01100010 01100010 10000011 10000011 00100110 00100110
```

Rescaling the layer integral proof with denominator $37/3-7=16/3$ and subtracting $7-16/3$ in place of 5 gives $T\le 7+(16/3)D_R$. Only the separate-triple cap has been proved sharp in this variant. One needs either an appropriate timing assumption or an alternative argument for transferring the marginals.

## 3. A two-orientation photonic design

Use two copies or runs of this collinear layout along orthogonal lab unit vectors. Use the same fixed lab inertial frame throughout. Position and $ct_{\rm lab}$ use the same unit of length, for example one metre.

| Site | Position along line | Earliest choice | Output event |
|---|---:|---:|---:|
| A | 0 | 0 | 0 |
| D | 1000 | 960 | 960 |
| B | 2000 | 1830 | $1830+t$ |
| C | 2050 | 1830 | $1830+u$ |

Take each of $t,u$ independently from a half-uniform law on $[0,42]$ plus a half-mass at 42. This means probability $1/2$ for each branch. In the main version choose each delay locally at 1830, with independent basis bits only at the output events. The alternative fresh-wait version would require implementing a trigger process with this law, no accessible earlier schedule, and the Section 2.3 intervention property. Each party always reports a binary result.

**Order.** On at least one line the component $p$ of the boost satisfies $|p|\le1/\sqrt2$ by the sum of squared components. Preferred times divided by $\gamma$ equal lab times minus $p$ times position. Thus the A to D gap is at least $`960-1000/\sqrt2>0`$ and the D to either late choice gap is at least $`870-1050/\sqrt2>0`$. The B-to-C shift on this line is $s=50p$. Only temporal precedence is needed from the early sites. For speeds close to light we do not claim that the early events are necessarily $v$-connected. Missing early links can only restrict the allowed CL strategy. This distinction is also made in [Bancal et al., Appendix E, note 7](https://arxiv.org/abs/1110.3795). The stronger linked order is used in the source to infer quantum agreement along a chain. Here the delayed-arm scores are to be measured.

**Collectibility.** All pairs of station intervals are spacelike, including the full switch intervals, as can be checked at the extreme endpoints. More strongly, for each excluded site there is a point receiving the other three records before light from even the earliest choice at the excluded site. To see this let $n$ be the component along the line of a unit direction, $x_i$ the position, and $`a_i,b_i`$ the earliest and latest event times. The gaps

```math
       a_i-n x_i-\max_{j\ne i}(b_j-nx_j)
```

for excluded sites A,D,B,C and respectively $n=1,0.935,0.855,-1$ are $40,23,3/4,8$. At distance $R=10^7$ from the origin in the chosen direction the actual light distance from $x_i$ is $R-nx_i$ plus a correction between 0 and $`2050^2/[2(R-2050)]<1/4`$, by rationalizing the square root. Choose a collection time strictly between the latest other arrival and the excluded earliest arrival. This is an existence argument in flat spacetime with ideal light-speed relays. It explains why grouped NS, even for the timing controls, is operationally significant. Collectors need not be built to compute the Bell statistic after the experiment.

**Scan and alternate delays.** On each line predeclare the 709 values $q=k/10$, $-354\le k\le354$. For each use

```math
 W=6,\qquad I_B=[\max(0,-q),\max(0,-q)+6],\qquad
 I_C=[\max(0,q),\max(0,q)+6].
```

Take ABD from the B-uniform branch in $I_B$ with C at the delayed atom. Take ACD from the C-uniform branch in $I_C$ with B at the delayed atom. Both arms have probability $1/28$ each. All other trials are retained, with zero contribution to that score and available for the marginal tests. The uniform-arm endpoints are at most 41.4. The atom is later in preferred time than the retained late event for the nearest shift on the valid line. Indeed the two possible gaps divided by $\gamma$ are $42-t-s$ and $42-u+s$, each at least $`42-6-35.4-0.05>0`$ on its respective arm. It need not be reachable by a $v$-signal from that event.

Since $`50/\sqrt2<35.4`$, some grid point has $|s-q|\le 1/20$. For this one line and point, (1)–(2) give

```math
          T\le7+2/120=421/60.
```

The variant in Section 2.3 gives $7+2/45$ instead. Testing **all** points on both lines protects against the unknown frame. Selecting the largest observed score would fail. Sampling on one line cannot ensure this preferred time order against all boosts for a fixed spacelike A,D pair, since a boost along the pair can reverse its order. Thus two orientations suffice and one fixed configuration is insufficient for this particular order guarantee. This minimality statement is limited to fixed roles and a required strict A-before-D order.

**Resolution.** Only the uniform bin index at spacing 0.1 and the atom flag are needed for the scan. The underlying continuous distribution, pointlike basis choices and pointlike outcome settlement are idealizations. The bin spacing does not bound the hidden timing precision. If actuations occur on a fixed finite grid, a generic boost avoids all exact time coincidences among distinct stations across all finitely many configurations. Each coincidence is a plane in the open boost ball. For such a boost the maximum of the finitely many preferred distance to absolute time-gap ratios is finite. A sufficiently large finite $v$ connects all events in their preferred order. For a target with NS including delays, the parties can then sample it successively by conditional probabilities using prior settings, times and outputs, since each prefix marginal is independent of all future inputs. Thus a finite menu of point measurements with unrestricted unknown frame and speed does not itself give this all-speed conclusion.

For nonzero duration a rigorous alternative is to define $R$ by separation of **both** setting-to-remote-output paths throughout the allowed tolerances. Formula (1) still applies if the other assumptions hold. For instance if each late choice can precede its nominal point by at most $\epsilon$ and its output follow it by at most $\epsilon$, at fixed positions in lab length units, a sufficient blind interval is $(l+2\epsilon,h-2\epsilon)$. Both extreme time differences then lie inside $I$. Use this shrunken interval in (2), also reverifying early order and collection with the expanded intervals. If empty, only the cap 9 follows by this method. These are real limitations on an experiment.

**A bounded-speed example with finite duration.** Suppose the positions are fixed, $|\boldsymbol\beta|\le0.9$, and the setting-to-record events are within $\epsilon$ of their nominal times, with $`0<\epsilon\le0.1`$ in the table's length units. Treat $t,u$ as the freely chosen nominal controls with the stated law. Assume the same NS property in those controls and CL whenever all allowed realizations exclude the two paths. Timing uncertainty must not encode prior information about the fresh settings. If $\kappa\epsilon\le7.5$, both edges at $\delta=\pm2\epsilon$ are strictly blind, since

```math
 (\delta+s)^2+(\kappa^2-1)\gamma^2\delta^2
 \ \le\ (35.4+0.2)^2+4(7.5)^2(100/19)<2500=L^2.
```

Thus the reduced interval still contains $s$, and the same grid bound holds. The early gaps in preferred time divided by $\gamma$ shrink by at most 0.2, and the smallest collector margin remains greater than $`3/4-1/4-0.2>0`$. This gives, for example, coverage up to $75c$ at $\epsilon=0.1$ or $7500c$ at $\epsilon=0.001$, subject to the boost bound. These are conditional guarantees, with no claim that a particular instrument meets the timing budget.

## 4. Optical target, visibility and missed detections

Encode 0,1 as horizontal and vertical polarization. In the computational basis with A most significant, take the following integer amplitudes and divide by the square root of the sum of their squares. Unlisted entries vanish.

| Word | Amplitude |
|---|---:|
| 0001 | −653086124160 |
| 0010 | 1000000000000 |
| 0100 | −1193480946365 |
| 0111 | 1380020142520 |
| 1010 | −1596343530478 |
| 1100 | −541276498526 |

Write $`R(p)=[(N^2-p^2)Z+2NpX]/(N^2+p^2)`$, $N=10^{12}$, with $X,Z$ the Pauli matrices. Use

```math
\begin{array}{c|cc}
 &0&1\\\hline
 A&Z&R(567392551222)\\
 B&R(405687367707)&R(-405687367707)\\
 C&Z&X\\
 D&Z&X
\end{array}
```

Each observable squares to the identity. A linear polarization analyzer with positive axis at $\theta$ implements $\cos(2\theta)Z+\sin(2\theta)X$ by subtracting the orthogonal projector from the positive one. Thus use $\theta=\arctan(p/N)$ for $R(p)$. Basis changes can be implemented with local electro-optic rotations before a polarizing splitter and two detectors.

A source design target is an event-ready four-qubit register mapped coherently to four outgoing polarizations. An abstract preparation circuit starts in zeros. Given a prefix $u$, let $m_u$ be the sum of squared listed amplitudes below it. Rotate the next zero to $`(\sqrt{m_{u0}}|0\rangle+\sqrt{m_{u1}}|1\rangle)/\sqrt{m_u}`$ controlled by that prefix, skipping zero-mass prefixes. Apply a minus phase on each negative word. Multiplying the conditional amplitudes proves preparation. Use local polarization-preserving buffers or switchable delay paths to implement the table in Section 3. For example a source at coordinate 1000 firing at time $-3000$ leaves positive slack at all sites even after the direct light path. A pre-choice herald must reach every site before its choice. The herald defines a trial independently of settings, timing, and final clicks. This specifies an ideal resource and timing budget, without claiming a demonstrated efficient optical source, storage system or herald.

For $\rho_V=V|\psi\rangle\langle\psi|+(1-V)\mathbb 1/16$, compute all probabilities as

```math
 \mathrm{Tr}\!\left[\rho_V\bigotimes_i
     \frac{\mathbb 1+(-1)^{o_i}M_{i,s_i}}2\right].
```

Summing any output replaces its factor by the identity. The uniform noise contributes zero to each nonempty correlator. At $V=1$ the verifier evaluates all 256 probabilities as rationals, checks positivity, all row sums and all completions of every marginal, and obtains
$S_0=7.3481470988965628219890\ldots$ (truncated). Ideal delays act as identity on polarization, so every score has this same mean. With perfect detection the visibility must strictly exceed $7/S_0=0.952621103767935938\ldots$ for the witness, or $(421/60)/S_0=0.954889249253097691\ldots$ for the main grid bound before statistical margins.

### Independent erasures

Suppose each result is independently erased with probability $1-\eta$, independently of all other variables. Assign −1 for erasure except at $D_1$, where the assignment is +1. Retain all trials. With a fixed rule for multiple clicks as well, any extra imperfections must be included in the measured correlations. Only the stated erasure law is used for the predictions here.

For a fixed fallback $f_{Xi}$, replace each variable by $`\eta X_i+(1-\eta)f_{Xi}`$ in the multilinear score. This gives the exact mean by conditioning on erasures. For the displayed assignment the answer is

```math
 7+\big[-12(1-V)+aV\big]\eta^2+
       \big[5(1-V)+bV\big]\eta^3 ,
 \quad a\simeq-12.96346368926,\quad b\simeq13.31161078816 .
```

Here $a,b$ are defined exactly by the pure-state polynomial substitution and printed as fractions. Consequently for the pure target the threshold for $`S>7`$ is $-a/b=0.973846358308023657\ldots$. For $`T>421/60`$ the unique crossing above $-a/b$ lies in $(0.9751629882,0.9751629883)$, by substitution and monotonicity there. At $V=\eta=0.99$ the expectation is $7.13954730555\ldots$.

For completeness the assignment is optimal among fixed per-setting binary erasure outputs for this state and these axes, simultaneously for $0\le V,\eta\le1$. The verifier enumerates all $2^8$ assignments. At both $V=0,1$ it subtracts each candidate polynomial from the displayed one. For difference coefficients $d_j$ in increasing powers of $\eta$, every
$`\sum_{j=0}^i d_j\binom{i}{j}/\binom{3}{j}`$, $0\le i\le3$, is nonnegative. These are its coefficients in the nonnegative basis $\binom{3}{i}\eta^i(1-\eta)^{3-i}$, by the binomial theorem. Affinity in $V$ finishes the proof. Mixtures of fixed rules cannot do better. This does not optimize over other states or measurements for loss tolerance.

## 5. A predeclared test and marginal checks

Here is one conservative fixed-size example. Each orientation has $n=10^7$ heralded trials. Require fresh choices and the null assumptions **conditional on the recorded past** of each trial. This permits memory subject to those conditional constraints. In particular NS merely after averaging over different histories is a weaker assumption for which this significance argument is not asserted. Use isolated trials with no leakage of later free choices into earlier outcomes. The frame, geometry and coverage must be fixed over the corresponding data.

For each grid point, use the following per-trial score $Y$.

* On the ABD arm take the terms of $J_B+H/2$. On the ACD arm use $J_C+H/2$.
* For a term with $k$ parties multiply its coefficient by $2^k$, the observed product of their signs and the indicator that their settings match the term. Sum and multiply by 28.
* Set $Y=0$ elsewhere. Divide the sum by **all** $n$ trials to get $\widehat T$.

The factors invert the setting and arm probabilities, so the conditional expectation is the corresponding delayed score for that trial. No denominators depend on successful detections. Enumeration over settings and outputs gives the following bounds before multiplying by 28. The last column averages the maximum squared score at each of the 16 settings.

| Arm | Minimum | Maximum | Mean of maxima of squares |
|---|---:|---:|---:|
| ABD | −17 | 14 | $437/2$ |
| ACD | −33 | 27 | $317$ |

Thus $|Y-\mathbb E_{\rm past}Y|\le1848$ suffices and conditional variance is at most $28(437/2+317)=14994$.

For centered increments bounded in absolute value by $K$ with conditional second moment at most $U$, either one-sided tail of the average at distance $`t>0`$ is bounded by

```math
             B_n(t,U,K)=\exp[-nt^2/(2(U+Kt/3))].
```

Indeed for $`0<\lambda K<3`$, expand the exponential and use $j!\ge 2\cdot3^{j-2}$ for $j\ge2$. Conditional expectation is bounded by $`\exp(\lambda^2 U/[2(1-\lambda K/3)])`$. Iterate, apply Markov's inequality, and set $\lambda=t/(U+Kt/3)$. Negate the increments for the opposite tail.

**Decision.** Require every one of the 1418 scores to exceed $421/60+0.13$ and the marginal audit below to pass. Under the main composite null there exists one fixed layout and grid point, determined by the model, whose conditional mean never exceeds $421/60$. Simultaneous rejection implies rejection at that point. Therefore the false-positive probability is at most $`B_n(0.13,14994,1848)<0.003678`$, with no scan factor. This is an intersection test. For the variant in Section 2.3 substitute $7+2/45$ in the decision threshold, using its corresponding null. The power numbers below are for the main version.

**Marginal audit.** Coarsen each timing input to uniform versus atom. Thus the input alphabet sizes in ABCD order are $2,4,4,2$, with 64 equally likely joint inputs. For each omitted site, each other-party input tuple, and each of its eight possible triple outcomes, compare each omitted input to the first omitted input. For two full inputs $j,j_0$ the trial variable is

```math
 64({\bf1}_{\mathrm{input}=j}-{\bf1}_{\mathrm{input}=j_0})
      {\bf1}_{\mathrm{other\ outputs}=\mathrm{specified\ triple}}.
```

It estimates the corresponding signed probability difference. There are $8\sum_k (64/k)(k-1)=1280$ contrasts per layout, summing over the four alphabet sizes with repetition. In particular these include ABC versus D and BCD versus A, which checking only the two scored triples would miss. The centered absolute bound is 65 and the variance bound 128. Require all absolute averages at most 0.02. Under conditional NS the probability of any false audit flag is at most $5120 B_n(0.02,128,65)<0.000884$. More generally the same simultaneous error radius covers differences from the average conditional contrasts. Passing establishes consistency at the tested resolution. Retain the full timing-binned counts, setting/branch counts, no-click rates, herald logs and trial order for additional checks. Inspect timing dependence and agreement of the AD marginals in the two arms. The formal audit here has only the stated coarse resolution.

On the ideal time-independent target the gap from the decision threshold exceeds 0.20 at every point. The chance of missing any score is at most $1418 B_n(0.20,14994,1848)<0.002547$. Including the audit, success probability exceeds 0.995. These are design calculations. The verifier upper-bounds $e^{-x}$ using $1/\sum_{j=0}^{59}x^j/j!$, so rounding of exponential functions is unnecessary.

## 6. Global quantum optimum for this witness

We give a computer-assisted proof using integer polynomials and small subdivisions. All numerical decimals defining boxes or parameters below are exact rationals. The proof concerns tensor-product quantum systems with binary local measurements.

### 6.1 Reduction to four real parameters

Finite-dimensional binary measurements are described by Hermitian contractions $M$. Replace each locally on a common doubled space by the reflection with diagonal blocks $M,-M$ and both off-diagonal blocks $\sqrt{1-M^2}$, embedding the state in the first summand. This preserves every term. For a pair of reflections $U,V$, diagonalize $UV$. Since $U(UV)U=(UV)^\dagger$, the map $U$ exchanges its eigenspaces at conjugate eigenvalues, hence pairing basis vectors with their images gives invariant blocks of size two. At eigenvalues $1,-1$ diagonalize $U$ there since $V=\pm U$. Thus a Bell operator is a direct sum over choices of local blocks. Scalar sign pairs embed into qubit pairs with a common eigenvector. The same bound holds for infinite-dimensional local Hilbert spaces. Finite sums of elementary tensors approximate every pure vector, the local observables compress to contractions on their finite local spans, and mixed-state expectations are averages of pure ones.

In two-dimensional noncommuting blocks each reflection is a unit Pauli vector. Rotate the two axes into the $Z,X$ plane, using their sum and difference at B (orthogonal, with arbitrary perpendicular completions in degenerate cases). We may take

```math
 \begin{aligned}
 A_0=C_0=D_0&=Z\quad\text{on the respective sites},\\
 A_1&=t Z+\sqrt{1-t^2}X,\\
 B_{0,1}&=bZ\ \pm\sqrt{1-b^2}X,\\
 C_1&=cZ+\sqrt{1-c^2}X,\qquad D_1=dZ+\sqrt{1-d^2}X ,
 \end{aligned}
```

with $0\le b\le1$ and $t,c,d\in[-1,1]$. The symbol $c$ here is an angle cosine. Write $\mathcal S$ for the Bell operator. We test positivity of $\lambda\mathbb 1-(\mathcal S-7\mathbb 1)/4$, putting $`r=2+\lambda>2`$. The corresponding bound is $4r-1$.

### 6.2 A four by four determinant

Let $`P=(1+A_0)/2,\ Q_D=(1+D_0)/2,\ B=bZ_B,\ C=Z_C,\ U=\sqrt{1-b^2}X_B-C_1`$. Identity factors are implicit. Direct expansion gives

```math
 \frac{\mathcal S-7}{4}=
 P[-2-B+UD_1]+Q_D[-2+P-B(A_1-A_0)+C(P-1+A_1)] .
```

The $P=Q_D=0$ sector contributes the positive block $\lambda\mathbb 1$ to the test matrix. On $P=0,Q_D=1$ the diagonal block is

```math
 M=r+B+C+t(C-B)>0 ,
```

since $`r>2`$, $|B|\le1$, $|C|=1$ on their joint eigenvectors and $1\pm t\ge0$. Eliminate this sector by a Schur complement. On $P=1$ the matrix becomes

```math
     K-Q_D F,\qquad K=r+B-UD_1,\qquad
 F=NM^{-1},\quad
 N=(-1+B+t(C-B))M+(1-t^2)(C-B)^2 .
```

Here $F$ is diagonal on BC. In each $D_1=\pm1$ sector the eigenvalues of $K$ are $r\pm1\pm1$, because $B\mp\sqrt{1-b^2}X_B$ squares to 1. Thus $K$ is positive. The compression of $K^{-1}$ to $Q_D=1$ is

```math
 \frac{1+d}2(r+B-U)^{-1}+\frac{1-d}2(r+B+U)^{-1}
   =\frac{G}{L},\qquad L=r(r^2-4),
```

```math
 G=r^2-2-rB+d(2B-r)C_1+\sqrt{1-b^2}X_B(dr-2C_1).
```

The identity follows by multiplying the inverses in the two eigenspaces of $C_1$. Factoring $K$, then taking the determinant on the range of $Q_D$ (the complementary off-diagonal block is triangular after factoring), gives the polynomial

```math
 \mathcal P(b^2,t,c,d,r)=\det(LM-NG).
```

In fact the determinant of the original 16-dimensional test matrix is $\lambda^4 r^2\mathcal P/L^2$, since $\det K=(rL)^2$. In particular vanishing and sign are preserved.

In forming the determinant use BC order $00,01,10,11$ with index $0,1,2,3$. Each B flip supplies $\sqrt{1-b^2}$ and each C flip supplies $\sqrt{1-c^2}$. The total counts of either flip are even in each permutation. Multiply the stripped entries by the appropriate integer powers of $1-b^2,1-c^2$ after forming each product. The result is even in $b$ (conjugate by $X_B$). The maximal degree in $r$ is 16. In $(c,d)$ the only total degrees are 0, 2, 4, checked by expansion. At $c=d=0$ only simultaneous flips remain. Define

```math
 q(b,t,r)=\det (LM-NG)_{\{1,2\},\{1,2\}}\big|_{c=d=0}.
```

Then $\mathcal P(b^2,t,0,0,r)=q(b,t,r)q(-b,t,r)$ by the two blocks. The degree in $r$ of $q$ is at most 8.

### 6.3 Exact sign certificates

Set

```math
 r(z)=\frac{2087036774724140705495+5z}{10^{21}},\qquad 0\le z\le1,
 \qquad \mathcal B=[0.71,0.72]\times[0.51,0.52]
```

in the variables $(b,t)$. For each direction $(c,d)=(1,h)$ or $(h,1)$, $-1\le h\le1$, substitute a common radial multiplier $\rho\in[-1,1]$ on both coordinates. These two descriptions cover the square. Write $`\mathcal P=P_0+\rho^2 P_2+\rho^4 P_4`$. As a quadratic in $\rho^2$ its Bernstein coefficients are $`P_0,\ P_0+P_2/2,\ P_0+P_2+P_4`$.

The following are the strict positivity tests. The number of final boxes and the maximum bisection depth are included to specify the computation. All variable intervals are closed. In tests containing $z$ use the entire unit interval.

| Polynomial | Box, in subdivision order | Leaves | Depth |
|---|---|---:|---:|
| $q(b,t,r(1))$ | $[-1,1]^2$ | 134 | 66 |
| $`2P_0+P_2`$, either direction | $`(b^2,t,h,z)\in [0,1]\times[-1,1]^2\times[0,1]`$ | 6 each | 3 |
| $`P_0+P_2+P_4`$, either direction | same | 1 each | 0 |
| $q(b,t,r(z))$ | $[-1,.71]\times[-1,1]\times[0,1]$ | 318 | 20 |
| same | $[.72,1]\times[-1,1]\times[0,1]$ | 1010 | 23 |
| same | $[.71,.72]\times[-1,.51]\times[0,1]$ | 2 | 1 |
| same | $[.71,.72]\times[.52,1]\times[0,1]$ | 1 | 0 |
| $`q_z,\ q_{bb},\ q_{bb}q_{tt}-q_{bt}^2`$ separately | $\mathcal B\times[0,1]$ | 1 each | 0 |

Here $q_z$ differentiates the composition with $r(z)$. The following algorithm reproduces the table, including the integer normalization used by the verifier.

1. At $z=0,\ldots,16$ form the polynomial determinant as above, clearing the denominator $10^{21}$ to the fourth power per matrix entry. Extract the two by two block determinant at the same scale per entry. The full result has degrees $(6,4,2,4,16)$ in $(b^2,t,c,d,z)$ and the small result $(6,2,8)$ in $(b,t,z)$. For a polynomial of degree at most $m$ in $z$, recover its coefficients using $m!\sum_{j=0}^m \Delta^j f(0)\binom{z}{j}$, with forward differences, using $m=16,8$ respectively. This gives $m!$ times the polynomial by interpolation at $m+1$ points. The extra scales are positive. The determinant factorization is checked before interpolation on every slice.
2. For each tested variable with degree $m$, transform from powers to the Bernstein basis on $[a/s,b'/s]$ using the matrix with entries

```math
 i!(m-i)!\,s^{m-i}\sum_{k=0}^i
 \binom{j}{k}\binom{m-j}{i-k} a^{i-k}(b')^k .
```

Here $i$ indexes powers and $j$ indexes Bernstein coefficients. The matrix is scaled by $m!s^m$. To see the formula, put the variable equal to $(a(1-u)+b'u)/s$, expand its $i$-th power and multiply by $((1-u)+u)^{m-i}$. Divide each monomial coefficient by $\binom mj$ and apply the scale. Use $s=1$ for integer endpoints and 100 for the hundredth boxes. Apply the transforms one axis at a time.
3. Stop on a box only if every coefficient is positive. Otherwise bisect, cycling axes starting at the first. On each line of coefficients repeatedly replace adjacent entries by their averages. The left endpoints in forward order and right endpoints in reverse order give the two child coefficient lines. This follows by substituting $u/2$ and $(1+u)/2$ in the Bernstein expansion and using the binomial theorem. The implementation multiplies both lines by $2^m$ to use only integers. The nonnegative tensor basis sums to 1, so positive leaves prove strict positivity everywhere. A depth overrun raises an error.

This gives a finite reproducible sign proof with no numerical eigensolver or appeal to an optimization heuristic.

### 6.4 Why the certificate determines the maximum

At $r(1)$, $P_0$ is strictly positive by the first row and the factorization. Both other radial Bernstein coefficients are positive. Thus the test matrix is nonsingular everywhere at $r(1)$. At $b=t=c=d=1$ the axes commute locally and every eigenvalue of $\mathcal S$ is at most 7 by the deterministic bound. The parameter box is connected and the test matrix varies continuously, so it is positive definite throughout at this upper endpoint. By compactness the maximum is strictly smaller than $4r(1)-1$. The rational state in Section 4 gives a value strictly larger than $4r(0)-1$.

At the maximum $`4r(z_*)-1`$, every test matrix is positive semidefinite and at least one is singular. Thus $P_0\ge0$ everywhere at $`z_*`$. Strict positivity of the other two radial coefficients forces $c=d=0$ at singularity. The exterior tests give $`q(-b,t,r(z_*))>0`$ for $b\ge0$. Consequently $`q(b,t,r(z_*))\ge0`$, with a zero in the interior of $\mathcal B$ and none outside that interior. Both first derivatives in $b,t$ must vanish at the zero.

The final tests imply positive definite Hessian in $(b,t)$ throughout $\mathcal B$ and strictly positive derivative in $z$. At each $z$ there is at most one interior critical point and it is the strict minimum on the box. The minimum on the box increases strictly with $z$, by pointwise strict increase evaluated at a minimizer for the larger $z$. This uniquely specifies the answer by

```math
 \boxed{S_*=4r(z_*)-1,\qquad
     q=q_b=q_t=0,\quad (b,t,z_*)\in\mathcal B^\circ\times(0,1).}
```

There is exactly one such triple. In particular the reduction to perpendicular axes at C and D follows from the global proof. It was not assumed in seeking the upper bound.

## Reproduction and remaining work

Run `python3 -B -S verify_all.py`. Only the Python standard library is needed. The program rejects optimized execution, checks the coefficient identities, probability tables, noise and loss analysis, integer sign certificates, geometric margins, score ranges and tail estimates. It also compares the reduced determinant with the direct Bell matrix at four rational parameter choices. A corrupted NS table and a subthreshold efficiency are expected to fail their respective tests. The accompanying `verification_output.txt` is captured stdout. The analytic causal, Lorentz and sampling arguments above state what these arithmetic tests certify.

The outstanding experimental work is to realize a heralded source, independent settings, calibrated spacetime intervals and efficient all-trial readout, then report actual scores and marginal tests. Agreement of a calculated Born table with NS is a prediction. It cannot substitute for those observations.
