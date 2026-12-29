# A duration bound for the global blockaded Rydberg CCZ gate

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Theorem.** In the model of OP-0086, allowing every measurable complex drive of modulus at most one,

$$
\boxed{10.813394220002 < S_{\min} < 10.813394220006.}
$$

In particular, the answer to “Is $S_{\min}<10.8$?” is **no**. Sections 1–3 answer that question on their own. They use four local residues and the rational interval calculation in `threshold.py`. Sections 4–5 give the tighter lower and upper bounds. Section 6 describes verification.

The idea is to vary the coupling while holding the entire drive fixed. Exact return in three sectors gives three points where the ground amplitude touches the unit circle. A linear polynomial chosen from the target phases cancels the unknown tangential velocities at all three contacts. This makes a residue inequality depend only on one real number, the cosine of a phase.

## 1. An entire function forced by any successful drive

Let $T>0$ be a proposed upper limit on the dimensionless duration and set $w=(T/2)^2$. Suppose a drive of duration $S\le T$ succeeds. With complex coupling $\lambda$, solve

$$
\frac{d\psi}{dt}=-\frac{i\lambda}{2}
\begin{pmatrix}0&u(t)\\\overline{u(t)}&0\end{pmatrix}\psi,
\qquad \psi(0)=(1,0)^{\mathsf T}.
$$

Write $G(\lambda)$ for the first component at $S$. The iterated integral of order $n$ has norm at most $(|\lambda| S/2)^n/n!$. The matrix switches components, so only even powers occur in $G$. Thus $f(s)=G(\sqrt{s/w})$ is entire in $s$ and independent of the square-root choice.

The matrix multiplying $-i\lambda/2$ is Hermitian of norm at most one. Differentiating $\|\psi\|^2$ almost everywhere gives an upper bound $|\operatorname{Im}\lambda|\|\psi\|^2$ on its derivative. Real coupling preserves norm. Consequently

$$
|f(s)|\le e^{|\operatorname{Im}\sqrt s|},\qquad
|f(s)|\le1\quad(s\ge0),\qquad f(0)=1.
\tag{1}
$$

This is where the duration enters. It uses $S/(2\sqrt w)\le1$ and allows amplitude modulation and discontinuous phases.

Put $q=-z=v+i d$ with $v,d$ real and $v^2+d^2=1$. The required values $z,-z^2,z^3$ are precisely

$$
f(x_k)=-q^k,\qquad x_k=kw,\qquad k=1,2,3.
$$

Since $|f|^2$ restricted to the real axis has a maximum at each $x_k>0$, $f'(x_k)/f(x_k)$ is purely imaginary. Define

$$
r(s)=s/w-2,\qquad P(s)=q^{-2}\big(v-i d\,r(s)\big).
$$

Then $P(x_k)f(x_k)$ is real, with values $-1,-v,-1$ respectively. Thus $\operatorname{Re}(P(x_k)f'(x_k))=0$. Multiplying out gives all the data we will need for $F=P f$,

$$
\begin{aligned}
\operatorname{Re}F(0)&=3v-2v^3,\\
\operatorname{Re}F(x_k)&=-e_k,\qquad(e_1,e_2,e_3)=(1,v,1),\\
\operatorname{Re}F'(x_k)&=(2-k)(1-v^2)/w,\\
|P(s)|^2&=r(s)^2+(1-r(s)^2)v^2\qquad(s\text{ real}).
\end{aligned}
\tag{2}
$$

No division by $v$ or $d$ is needed, so these formulas cover every target phase.

## 2. A residue inequality

Write

$$
D(s)=s\prod_{k=1}^3(s-x_k)^2,\qquad
H(s)=\frac{\sin\sqrt{s+c}}{\sqrt{s+c}},\qquad
C(s)=\cos\sqrt{s+c},\qquad a_j=j^2\pi^2-c.
$$

Here $c>0$. Both $H,C$ are entire by their power series. The only zeros of $H$ are the simple zeros $a_j$ for $j\ge1$. First take

$$
h(s)=H(s)\bigg/\prod_{j=1}^4(s-a_j).
\tag{3}
$$

The divisions in (3) remove zeros. Section 4 will also move finitely many remaining zeros by multiplying by factors $(s-b_j)/(s-a_j)$. For the choices of $c,T$ and moves below, all zeros of $h$ are simple and above $x_3$.

For any real polynomial $M$ of degree at most one in $s$ (its coefficients may depend on $v$), use the meromorphic function

$$
\mathcal R(s)=\frac{F(s)+C(s)M(s)}{D(s)h(s)}.
\tag{4}
$$

**Contour estimate.** Integrate counterclockwise on $|s+c|=R^2$ for $R=(n+1/2)\pi$ tending to infinity. With $\xi=\sqrt{s+c}$, one has $|\sin\xi|\ge K e^{|\operatorname{Im}\xi|}$ there for an absolute $K>0$ and all sufficiently large $n$. Indeed for $|\operatorname{Im}\xi|\ge1$ use $|\sin\xi|^2=\sin^2(\operatorname{Re}\xi)+\sinh^2(\operatorname{Im}\xi)$. Otherwise $|\operatorname{Re}\xi|=R+O(1/R)$. A square root of $s$ is $\xi(1-c/\xi^2)^{1/2}=\xi+O(1/R)$ uniformly, using the branch near one. By (1) the numerator is $O(R^2 e^{|\operatorname{Im}\xi|})$. The denominator has modulus bounded below by a positive constant times $R^{14}R^{-9}e^{|\operatorname{Im}\xi|}$, since finite zero moves tend to a factor of one. Thus $\mathcal R=O(R^{-3})$ and its integral is $O(R^{-1})$. The sums of enclosed residues tend to zero, including at $S=T$.

**Local residues.** For a numerator $Y$, denote the sum of the real parts of the residues of $Y/(Dh)$ at $0,x_1,x_2,x_3$ by $\mathcal L_h(Y)$. Direct differentiation at the double poles gives

$$
\begin{aligned}
W_0&=\frac{1}{h(0)(6w^3)^2},\\
W_k&=\frac{1}{h(x_k)x_k\prod_{\ell\ne k}(x_k-x_\ell)^2},\\
L_k&=-\frac{h'(x_k)}{h(x_k)}-\frac1{x_k}
       -\sum_{\ell\ne k}\frac2{x_k-x_\ell},\\
\mathcal L_h(Y)&=W_0\operatorname{Re}Y(0)+
\sum_{k=1}^3 W_k\operatorname{Re}\big[Y'(x_k)+L_kY(x_k)\big].
\end{aligned}
\tag{5}
$$

The indices $\ell$ run over the other two targets. The only other possible poles in (4) are the zeros of $h$.

## 3. Four points suffice for the 10.8 decision

Take $T=10.8$, $w=29.16$, $c=40$ and (3). For $j\ge5$ we have $r(a_j)>5$, since $25\pi^2-40>7w$. Put $\beta=3/5$ and take

$$
M(s)=\frac{(1+\beta^2-v^2)r(s)+v^2/5}{2\beta}.
$$

At each $a_j$ with $j\ge5$, write $r=r(a_j)$. By $(|P|-\beta r)^2\ge0$,

$$
|P(a_j)|\le \frac{(1+\beta^2-v^2)r+v^2/r}{2\beta}\le M(a_j).
$$

At those points $C(a_j)=(-1)^j$ and $H'(a_j)=(-1)^j/(2j^2\pi^2)$. All factors removed in (3) are positive there and $D(a_j)>0$. Hence the real part of each outer residue of (4) is a positive multiple of

$$
(-1)^j\operatorname{Re}F(a_j)+M(a_j)\ \ge\ 0
$$

by (1). The vanishing contour integral therefore requires

$$
p(v):=\mathcal L_h(F+CM)\le0.
\tag{6}
$$

This argument eliminates the whole infinite tail by sign. In particular it needs no high-frequency approximation of a pulse.

**Evaluation of the cubic.** Substitute (2) into (5). For direct reproduction use $C'=-H/2$ and

$$
\frac{h'(s)}{h(s)}=\frac{C(s)/H(s)-1}{2(s+40)}
                 -\sum_{j=1}^4\frac1{s-a_j}.
$$

For $p(v)=p_0+p_1v+p_2v^2+p_3v^3$ the following strict bounds are certified by `threshold.py`.

| $i$ | lower bound for $10^8p_i$ | upper bound for $10^8p_i$ |
|---|---:|---:|
| 0 | 505800 | 505801 |
| 1 | −1347803 | −1347802 |
| 2 | 997298 | 997299 |
| 3 | −125031 | −125030 |

The calculation only uses rational intervals. It encloses $\pi$ by Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ and consecutive alternating sums with 16 and 17 terms. The identity follows by the tangent addition formula in the first quadrant. At $s=0,w,2w,3w$ it uses 32 and 33 terms of $\sum_{n\ge0}(-(s+40))^n/(2n+j)!$ for $j=0,1$ to bound $C,H$. The omitted terms alternate with decreasing magnitude since $0<s+40<130$.

Set $t=4/5$. The same rational calculation gives

$$
p(t)>18\cdot10^{-6},\qquad |p'(t)|<80\cdot10^{-6},
\qquad p_2+(2t+v)p_3>0.006\quad(-1\le v\le1).
$$

Since $p(v)=p(t)+p'(t)(v-t)+(p_2+(2t+v)p_3)(v-t)^2$, completing the square gives

$$
p(v)>18\cdot10^{-6}-\frac{(80\cdot10^{-6})^2}{4\cdot0.006}
>17\cdot10^{-6}.
$$

This contradicts (6) for every phase. **No pulse of duration at most 10.8 can succeed.** The rest of the proof narrows the interval for the optimum.

## 4. Sharper exclusion using displaced zeros

Set $T=10.813394220002$, $w=(T/2)^2$, $c=30.385$, and $m=84$. Read the 80 integers in `nodes.txt` in order, divide by $10^7$, and denote them by $\delta_5,\ldots,\delta_m$. Use

$$
b_j=\begin{cases}
j^2\pi^2-\delta_j&5\le j\le m,\\
a_j&j>m,
\end{cases}
\qquad
h(s)=\frac{H(s)}{\prod_{j=1}^4(s-a_j)}
      \prod_{j=5}^m\frac{s-b_j}{s-a_j}.
\tag{7}
$$

The verifier checks $0<x_1<x_2<x_3<b_5<\cdots<b_m<a_{m+1}$. These $b_j$ for $j\ge5$ are exactly the simple zeros of (7). Moving zeros allows us to focus the inequality on couplings where the absolute ground amplitude of a short candidate pulse is close to one. Only the specified numbers and inequalities matter for validity.

Use $M=0$ in (4). By (1) and the residue theorem, a necessary condition is

$$
\mathcal L_h(F)\ \le\ \sum_{j\ge5}B_j|P(b_j)|,\qquad
B_j=\frac1{|D(b_j)h'(b_j)|}.
\tag{8}
$$

The right hand side converges by the tail formulas below. To bound each term write $r_j=r(b_j)>1$, $d_j=r_j^2$. For any $t_j>0$,

$$
|P(b_j)|\le\frac{d_j+t_j^2+(1-d_j)v^2}{2t_j}.
\tag{9}
$$

Use the rational constants $V=0.794942$, $\beta=0.6066855$, $N=512$ and set

$$
t_j=\begin{cases}
\sqrt{d_j+(1-d_j)V^2}&5\le j\le N,\\
\beta r_j&j>N.
\end{cases}
$$

Let $A_0+A_2v^2$ be the sum of the right sides of (9) weighted by $B_j$. The cubic of interest is now $p(v)=\mathcal L_h(F)-A_0-A_2v^2$. For $5\le j\le m$, $h'(b_j)$ is (7) with the vanishing numerator factor omitted, evaluated at $b_j$. For $m<j\le N$ replace $H$ by $H'(a_j)=(-1)^j/(2j^2\pi^2)$. The logarithmic derivative at a target has the extra terms $1/(s-b_j)-1/(s-a_j)$ from each move. These formulas evaluate the local and first $N-4$ outer contributions.

### Tail computation

For $j>N$ put $u_j=(j\pi)^{-2}$ and $\alpha=c+2w$. Direct substitution in (7) gives $B_j=2u_j^2 R(u_j)$, where

$$
R(u)=
\frac{\prod_{i=1}^4(1-i^2\pi^2 u)}
     {(1-cu)\prod_{k=1}^3(1-(c+kw)u)^2}
\prod_{i=5}^{m}\frac{1-i^2\pi^2u}{1-(i^2\pi^2+c-\delta_i)u}.
$$

Indeed $b_j=1/u_j-c$ and all factors displayed here are positive at $u_j$. Since $r_j=(1-\alpha u_j)/(w u_j)$, define

$$
U=\sum_{j>N}u_j R(u_j)(1-\alpha u_j),\qquad
Z=\sum_{j>N}u_j^3 R(u_j)/(1-\alpha u_j).
$$

The contributions to $(A_0,A_2)$ are exactly

$$
\left(\frac{(1+\beta^2)U}{\beta w},\quad
      \frac{w^2Z-U}{\beta w}\right).
\tag{10}
$$

Here is a finite enclosure of these two sums. On $0\le u\le u_{N+1}$ represent a function by coefficients $f_0,\ldots,f_{l-1}$ and an interval enclosing $f_l(u)$ in
$\sum_{i=0}^{l-1} f_i u^i+f_l(u)u^l$, with $l=9$. Start with the constant one. To multiply by $(1-au)/(1-bu)$, let $t_0=f_0$ and $t_i=f_i+bt_{i-1}$ through $i=l-1$. The output is

$$
g_0=f_0,\qquad g_i=f_i+(b-a)t_{i-1}\ (1\le i<l),\qquad
g_l(u)=f_l(u)+(b-a)\frac{t_{l-1}+u f_l(u)}{1-bu}.
$$

This follows by multiplying back by $1-bu$. Interval evaluation of the last expression covers the full remainder. The verifier checks all denominators are positive. Apply this rule to the factors of $R(u)(1-\alpha u)$ and $R(u)/(1-\alpha u)$, then sum the coefficients with weights $\sum_{j>N}u_j^k$ for $k=1,\ldots,l+3$ as indicated by the two formulas for $U,Z$. All weights are positive, including the one for the remainder.

For completeness, the coefficient of $x^{2k}$ in $x\cot x$ for $k\ge1$ is $-2\sum_{j\ge1}(j\pi)^{-2k}$. Integrate $\cot x/x^{2k}$ around $|x|=(n+1/2)\pi$. The same sine estimate as in Section 2 bounds $\cot x$, so the integral tends to zero. The residues at the nonzero poles give the two equal sums and the residue at zero is the coefficient in question. `power_sums` divides the series of $\cos x$ by that of $\sin x/x$ over the rationals, then subtracts the first $N$ terms of each full sum.

### Separation

The verifier uses (2), (5), (7)–(10) and the following lower bound from completing the square about $V$,

$$
\min_{[-1,1]}p\ \ge\
p(V)-\frac{|p'(V)|^2}{4\gamma},\qquad
\gamma=\min_{[-1,1]}\big(p_2+(2V+v)p_3\big)>0.
$$

Outward rounding gives a lower bound **greater than $10^{-15}$**. This contradicts (8) and excludes every $S\le10.813394220002$. The coefficient intervals and the lower bound are recorded in `verification_output.txt`.

## 5. Upper bound by an exact nearby pulse

The lower bound did not assume any pulse shape. For the upper bound it suffices to find a single admissible family with an exact solution.

### Pulse and propagator

Take $n=3072$ equal time segments. The integers in `ramps.txt` divided by $10^{13}$ give $n+1$ consecutive phase vertices in radians. Linearly interpolate within each segment. Split the segments into eight consecutive blocks of 384 segments each. Add a constant $\theta_j$ throughout block $j$, fixing $\theta_8=0$. Thus a block boundary can have a phase jump. The control is $u=\exp(i\phi)$, and the eight variables are $x=(\theta_1,\ldots,\theta_7,S)$. The exact decimal center $x_0$ is `OFFSETS` followed by `S0` in `verify_all.py`.

Represent an evolution by its first column $(g,r)$, with second column $(-\bar r,\bar g)$. For a segment of base phase $\phi_0$ to $\phi_1$ in sector $k$ put

$$
a=\frac{\sqrt k\,S}{2n},\quad z_0=\frac{\phi_1-\phi_0}{2},\quad
b=\sqrt{a^2+z_0^2},\quad \sigma=\sin(b)/b.
$$

Its unshifted column is

$$
g=e^{iz_0}(\cos b-i z_0\sigma),\qquad
r=-i e^{-i(\phi_0+\phi_1)/2}a\sigma.
\tag{11}
$$

Indeed, substituting $\psi=\operatorname{diag}(e^{i\phi/2},e^{-i\phi/2})\chi$ gives a constant rotating-frame Hamiltonian whose integral has diagonal $(z_0,-z_0)$ and off-diagonal $a$. Exponentiating and undoing the frame gives (11). Each entire block shifted by $\theta_j$ keeps its $g$ and multiplies $r$ by $e^{-i\theta_j}$, by diagonal conjugation. Ordered multiplication therefore gives the exact endpoint without discretization error in the evolution.

The verifier differentiates the segment products by the product rule, using

$$
\partial_S\cos b=-\sigma a\partial_Sa,\qquad
\partial_S\sigma=(\cos b-\sigma)a(\partial_Sa)/b^2.
$$

A block's own phase derivative has column $(0,-i r)$ after the shift. Define

$$
U_2=-g_2\bar g_1^2,\qquad U_3=g_3\bar g_1^3,\qquad
E(x)=(\operatorname{Re}r_{1:3},\operatorname{Im}r_{1:3},
              \operatorname{Im}U_2,\operatorname{Im}U_3).
$$

Here $r_{1:3}$ lists all three sector outputs. A zero of $E$ with both $\operatorname{Re}U_k>0$ is exactly the gate, since unitarity forces $|g_k|=1$ there and hence $U_2=U_3=1$.

### A uniform derivative bound

Use Euclidean vector norms and induced operator norms. Rescale time to $[0,1]$ so block boundaries are fixed. The anti-Hermitian generator in sector $k$ is $-i S\sqrt k/2$ times the matrix in Section 1. In any unit parameter direction the duration derivative has magnitude at most one and the phase derivative on the current block has magnitude at most one. For $0<S<11$ the generator's first derivative norm is at most $12$, and its mixed second derivative norm in two unit directions is at most $13$, using $\sqrt k/2<1$ and the two mixed duration-phase terms.

Variation of constants inserts one derivative between unitary propagators. A second differentiation inserts either one second derivative or two ordered first derivatives in both orders. Their integration regions have combined area one for the two orders. This bounds the first and second derivatives of each endpoint column by $12$ and $13+12^2=157$. The formulas also follow by differentiating the convergent iterated integrals block by block.

A product of at most four amplitude factors of modulus at most one has first derivative bounded by $48$ and second derivative by $4\cdot157+12\cdot12^2=2356$. Conjugation preserves these bounds. Thus $\|E''\|\le\sqrt8\cdot2356<10000=:H_*$.

### Independent derivative check

As an additional check, `rotating_blocks` keeps the state in the rotating frame from the beginning to the end of each block, applying the frame changes only at the two ends. The verifier requires overlap with the intervals for all eight center equations. It then uses this second implementation to evaluate forward differences in all eight coordinate directions at $h=10^{-14}$. For each column $j$ it checks

$$
\left\|\frac{E(x_0+h e_j)-E(x_0)}{h}-J_{:j}\right\|
\le H_*h/2,
$$

where $J=E'(x_0)$ comes from the product rule. This tolerance follows by integrating the second derivative bound. A deliberately perturbed duration derivative fails this check.

### Fixed point

The verifier constructs a rational matrix $A$ by inverting rounded entries of $J$ and rounding the result again. Its accuracy is checked by interval multiplication. With $\rho=10^{-24}$, the map

$$
y\longmapsto y-E(x_0+Ay)
$$

has Lipschitz constant at most $L=\|I-JA\|+H_*\|A\|^2\rho$ on the closed Euclidean ball of radius $\rho$, provided $0<S<11$ there. The verifier uses Frobenius upper bounds for matrix norms and checks

$$
\begin{aligned}
\|E(x_0)\|&<2\cdot10^{-31}, & \|A\|&<54,\\
\|I-JA\|&<2\cdot10^{-23}, & L&<3\cdot10^{-17},\\
\|E(x_0)\|+L\rho&<\rho, & \|A\|\rho&<5.4\cdot10^{-23}.
\end{aligned}
$$

The duration stays in $(0,11)$ and below $10.813394220006$ throughout. Both real parts exceed $0.99$ at the center and change by at most $48\|A\|\rho$. The map is a contraction into the ball. Its fixed point gives an exact pulse of the stated duration bound. The rounded center alone is not claimed to be exact.

### Attainment

For clarity, the infimum is a minimum in this setting. Take successful durations tending to the infimum and rescale each drive to $[0,1]$. The primitives of the drives are uniformly 1-Lipschitz and vanish at zero. The corresponding three trajectories are also uniformly bounded and equicontinuous. Pass to a subsequence on which all converge uniformly and the target phases converge. The limiting primitive has an almost-everywhere derivative of modulus at most one. Integration against the drives converges to integration against that derivative for step functions by convergence of primitives, then for continuous functions by uniform approximation. The same holds for conjugates. In the integral equations one can first replace the trajectories by their uniform limits with vanishing error, then pass to the limit against each continuous component on each integration interval. This yields an admissible solution at the infimum with the limiting target. Together with Sections 4 and 5 this proves both strict inequalities.

## 6. Reproduction and scope of the checks

Run `python3 -B verify_all.py`. The threshold module can also run independently as `python3 -B threshold.py`. Both use only the Python standard library. All finite inputs are exact integers or decimal rationals. The threshold calculation uses rational endpoints throughout. The other computations use integer endpoints in units of $10^{-80}$, rounding products and quotients outward by floor and ceiling and bounding square roots by integer square roots. The checker uses Machin's formula with 64 and 65 terms. For trigonometric functions it halves the argument to magnitude at most $1/16$, evaluates the degree 24 Taylor polynomials with error at most $|x|^{25}/25!$ for each, and doubles back using interval operations. All decisions use the full intervals. Printed interval endpoints are rounded outward.

A successful shorter pulse can always be padded with zero drive, so both upper test times are feasible. The checks include false exclusions at these times, damage to the node and pulse data, a zero approximate inverse, an incorrect gate sign, and an attempt to put the upper witness below the problem threshold. A failed certificate alone implies nothing about feasibility. These controls test the directions of the inequalities and the handling of signs and input data.

The supplied OP-0086 proposal fixes the model and target. Its pulse was a starting point for numerical exploration. The proof uses no imported CZ lower bound, numerical optimality assumption, or external pulse verifier. The analytic deductions above and the companion finite certificates are the basis for the result.
