# Escape and confinement at an elliptic equilibrium with positive twist

**Physics Commons PC-15848 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statements

Use canonical coordinates with quadratic Hamiltonian $\omega\cdot I$, $I_j=(q_j^2+p_j^2)/2$, and Euclidean radius. The twist is the Hessian in the actions of the degree-four normal form. Assume $d\ge3$, both frequency signs, positive definite twist, and

$$
 |k\cdot\omega|\ge\gamma |k|_1^{-\tau}\qquad(0\ne k\in\mathbb Z^d).
$$

Here $\tau$ is the card's $t$. Put

$$
 E_a(r,C)=\exp\!\exp(C r^{-a}),\qquad
 \kappa=\frac{2}{\tau+1},\qquad
 b(s,\tau)=\min\{\kappa,(1+\kappa)/s\}.
$$

Use $s=1$ for analytic functions. For $s>1$, $G^s$ means derivative bounds $M L^j j!^s$ for some $M,L$ on a neighborhood. Write $\mathcal E_a$ for the existence of one constant $C$ and points of radii $\rho_i\downarrow0$ reaching radius strictly greater than $2\rho_i$ by time $E_a(\rho_i,C)$. Upper bounds below use positive time.

**Theorem 1 (confinement).** Every such Hamiltonian confines all initial points of radius at most $r$ to radius strictly below $2r$ for $|t|\le E_{b(s,\tau)}(r,c)$, with $c>0$ and all sufficiently small $r$. In fact for $1\le s<1+1/\kappa$ the time can be increased to

$$
 \exp\!\exp\big(c r^{-\kappa}\log(1/r)\big).
$$

In particular **the proposed analytic matching exponent $1/(\tau+1)$ is impossible**, as is every fixed exponent up to and including $2/(\tau+1)$.

The radius convention follows equation (1.1) of the [comparison paper](https://webusers.imj-prg.fr/~bassam.fayad/BFN_Advances.pdf). It matters for literal doubling. If the measuring coordinates are allowed an arbitrary linear symplectic squeeze before diagonalizing the quadratic part, even an integrable oscillator can double in bounded time. For example, measure $(Lq_1,p_1/L)$ in one plane of $\omega\cdot I+|I|^2/2$. A quarter turn from the momentum axis multiplies the measured radius by $L^2$, which can exceed two. All results here measure radius in the oscillator coordinates of the stated actions.

**Theorem 2 (escape).** For every prescribed mixed-sign Diophantine $\omega$ and every $s>1$ there is a $G^s$ example with

$$
 \mathcal E_{a_d},\qquad
 a_d=\max\{1/(s-1),(1+2/d)/s\}.
$$

There is also an example for every such $\omega$ reaching a **fixed positive radius** with exponent $\max\{1/(s-1),2/s\}$. Both constructions preserve the entire Taylor series of a positive-twist integrable model.

For each $d\ge3$ and each $\tau\ge d-1$ one can choose a frequency of exact Diophantine type $\tau$ and obtain
$\mathcal E_{\max\{1/(s-1),(1+\kappa)/s\}}$.
Thus for $s\ge1+(\tau+1)/2$ the exponent in Theorem 1 is **sharp**, including the endpoint, for the class with the given Diophantine condition. For example, $d=3,\ \tau=2,\ s=5/2$ gives exponent $2/3$ in both directions, and $s=5$ gives $1/3$. The latter matches the number mentioned on the card in a Gevrey class.

**Theorem 3 (genericity with a specified topology).** Fix $\omega$ and a closed ball about zero. Take real Beurling Gevrey functions of order $s$ on the ball, smooth up to its boundary, with the Fréchet seminorms

$$
 \|F\|_{s,L}=\sup_{j\ge0}\frac{\|D^j F\|_\infty}{L^j j!^s},\qquad L=1,1/2,1/3,\ldots .
$$

Fix the two-jet to $\omega\cdot I$ and restrict to positive twist. If $s\ge1+(\tau+1)/2$, a residual set satisfies $\mathcal E_a$ simultaneously for every $a>2/s$. For $\tau=d-1$ this improves to every $a>(1+2/d)/s$. The improved conclusion also holds at Lebesgue-almost every mixed-sign frequency for $s>1+d/2$, taking residual sets separately in the fixed-frequency spaces. In both improved cases the infimum of the escape exponents is generically $(1+2/d)/s$. The assertions persist on fixing any compatible finite Taylor jet of order at least two.

**Theorem 4 (dependence on the space at the endpoint).** Let $\tau=d-1$ and $s\ge1+d/2$. Put $a_0=(1+2/d)/s$.

* In the Beurling space of Theorem 3, $\mathcal E_{a_0}$ is impossible.
* Fix $L>0$ and take the closure, in the **single** norm $\|\cdot\|_{s,L}$, of functions analytic on a neighborhood of the closed ball. Impose the same two-jet and twist conditions. In this Banach space with the relative open twist restriction, $\mathcal E_{a_0}$ is residual. This assertion too holds with any compatible finite jet fixed.

In both statements the frequency is fixed. These are Baire assertions on fixed domains. They do not give prevalence or a genericity claim on an unspecified space of germs.

### Context and strategy

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015848/) asks about radius doubling. [Super-exponential stability for generic real-analytic elliptic equilibrium points](https://webusers.imj-prg.fr/~bassam.fayad/BFN_Advances.pdf), Theorem A and §1.7, Question 2, provides the comparison exponent. We first remove finitely many terms, then average **vector fields** on rotation-invariant complex tubes. The small parameter in the averaging step is the square of the radius. A second, periodic averaging uses convexity and works even on the coordinate planes.

The upper bound builds on the idea of synchronized diffusion in [KAM tori are no more than sticky](https://webusers.imj-prg.fr/~bassam.fayad/FaSa_FinalD.pdf), especially §§5–6. Here an explicit perturbation proportional to the resonance divisor makes a whole curved resonance carry a prescribed return time. A second Hamiltonian moves exactly one unit in the return phase, even for a nonlinear integrable part. This freedom allows a density argument. [On the density of Lyapunov unstable elliptic equilibria](https://arxiv.org/abs/2609.03722), Theorems A–B, concerns analytic instability in dimension $d\ge5$. We do not infer any time estimate from that result.

## 2. Two elementary estimates

Use Euclidean norms, equivalent fixed-dimensional tensor norms, and the convention $X_F G=\{G,F\}$. Constants may depend on fixed data and on a fixed multiple of the radius under consideration. All complex continuations of squared norms in action formulas use the bilinear polynomial, without conjugation.

**Gevrey estimates.** We record details of the estimates used below.

* Products obey the derivative bounds by Leibniz. In particular a finite product can be estimated at $L$ using the factors at sufficiently small fixed multiples of $L$. For composition with an analytic map with derivatives bounded by $B A^j j!$ for $j\ge1$, the normalized order-$n$ chain rule uses ordered compositions $j_1+\cdots+j_l=n$, $j_i\ge1$, with the outer derivative divided by $l!$ and the inner ones by $j_i!$. Consequently an outer bound $M D^l l!^\sigma$, $\sigma\ge1$, gives $M[C A(1+BD)]^n n!^\sigma$ for $n\ge1$. This follows by bounding $l!^{\sigma-1}$ by $n!^{\sigma-1}$ and counting the compositions. Fixed factors in tensor norms are absorbed in $C$.
* For $p>0$ and $X\ge0$, $\sup_n X^n/n!^p\le\exp(pX^{1/p})$, by the exponential series. In particular derivatives bounded by $M A^j j!^\sigma$ cost at most $M\exp(C_L A^{1/(s-\sigma)})$ in $\|\cdot\|_{s,L}$ when $\sigma<s$.
* A cutoff equal to one on a set and supported within distance $h$ of it can be taken with derivatives at most $C(C/h)^j j!^\sigma$ for any fixed $\sigma>1$. For the endpoint estimates we also need a different cutoff with derivatives at most

$$
 \exp(C h^{-1/(s-1)}) C^{j+1} j!^s. \tag{1}
$$

To see this, convolve the indicator of an $h/2$ neighborhood with successively smaller normalized boxes, using side lengths $c(M+i)^{-s}$, $i\ge1$. Choose an integer $M\asymp h^{-1/(s-1)}$ large enough that the total displacement is below $h/4$. Each derivative can be placed on a separate box, with total variation at most twice the reciprocal side length. The resulting product is at most $(2/c)^j (j!)^s {M+j\choose j}^s$. The binomial bound $2^{M+j}$ proves (1), absorbing fixed dimension factors into the exponential in $j$. The infinite convolution exists since displacements are summable, and using one further box gives bounded weak derivatives one order higher, hence continuous representatives at every order. Taking instead side lengths $ch i^{-\sigma}$ gives the first cutoff. These arguments work for sets of arbitrary shape.
* There is a useful variant of (1). For any prescribed $L_1>0$ one can have norm at $L_1$ at most $\exp(C_{L_1}h^{-1/(s-1)})$ and membership in the Beurling class. In the construction choose $c$ large enough that the factor $(2/c)^j 2^{sj}$, with any fixed tensor norm factors included, is at most $L_1^j$. For $i>M$ replace the side lengths by $c(2M)^{\sigma_0-s}(M+i)^{-\sigma_0}$ with $1<\sigma_0<s$. The lengths only increase, so the derivative bound persists. Their total is still $O(cM^{1-s})$, so increase the constant in $M$ to fit the support. For fixed $h$ the tail of this product now gives a derivative bound of order $\sigma_0$ with constants depending on $h$, hence Beurling membership of order $s$.
* A compactly supported $G^\sigma$ function on a fixed real cube, periodized away from the boundary, with derivatives $M A^j j!^\sigma$, has Fourier coefficients bounded by $CM\exp[-c(|l|/A)^{1/\sigma}]$ for $A\ge1$. Integrate by parts in a largest component with $j=\lfloor c'(|l|/A)^{1/\sigma}\rfloor$ and use $j!\le j^j$. Polynomial losses in summing the tail follow by comparison with a radial integral. All Fourier cutoffs below are symmetric.

**Averaging the linear oscillator.** Let $J=I(y)$ in rescaled coordinates, $\ell=\omega\cdot J$. On complex tubes around a real ball use domains $|\Re y|<B+u,\ |\Im y|<u$ with $u\le1$ and $B$ fixed. They are invariant under independent real rotations of the oscillator pairs. Let $[P]$ denote their torus average. The equation

$$
 \{\ell,\chi\}=-P+[P]
$$

has a real solution for real $P$, with scalar and vector-field bounds on shrinking $u$ by $\delta$,

$$
 \|\chi\|\le C\delta^{-\tau}\|P\|,\qquad
 \|X_\chi\|\le C\delta^{-\tau}\|X_P\|. \tag{2}
$$

Indeed divide each nonzero rotation Fourier coefficient by the corresponding signed imaginary divisor. For vector fields use the pullback $R_{-\theta}X_P(R_\theta y)$, since rotation is symplectic. Both functions of $\theta$ extend with bounded norm to $|\Im\theta_j|<c\delta$. Parseval on the shifted real tori, summed over the $2^d$ choices of signs, bounds the squared coefficients with weight $\exp(c'\delta|k|_1)$. For $0<|k|_1\le M$, the numbers $k\cdot\omega$ are separated from each other and zero by $\gamma(2M)^{-\tau}$. Summing inverse squares in order on each half-line costs at most $C M^{2\tau}$. Dyadic summation with weight $\exp(-c'\delta |k|_1)$ and Cauchy–Schwarz prove (2), with no dimension loss. Absolute convergence on smaller tubes justifies the equation and differentiation.

## 3. First normal form

We show that on any fixed real ball of rescaled coordinates, after a change converging uniformly to the identity, the rescaled Hamiltonian has the form

$$
 h_r(J)+f_r(y),\qquad
 \|f_r\|_\infty\le \epsilon=\exp(-c r^{-b}),\quad b=b(s,\tau). \tag{3}
$$

The integrable part is analytic near the relevant action box, with

$$
 h_r(J)=\omega\cdot J+\tfrac12 r^2 J^T A J+O_{C^3}(r^4),\qquad A>0.
 \tag{4}
$$

The real remainder has bounds $C r^{-P}(C r^{-P})^j j!^\sigma$ for some fixed $P$, $\sigma=\max(s,2)$. In the analytic case (3) holds on a fixed complex tube, $h_r(0)=0$, $\nabla h_r(0)=\omega$, and the changes and inverses are analytic on smaller fixed tubes. Constants in (3) can always be decreased in the exponent.

First normalize through degree 13 by a fixed analytic symplectic change tangent to the identity. For clarity, at each degree $j=3,\ldots,13$ take the time-one flow of the homogeneous solution of the equation in (2) for the degree-$j$ term. In complex oscillator variables the monomials have rotation weights given by the differences of their exponent vectors. Weight zero consists exactly of action monomials. Brackets with degrees above two raise the order beyond $j$. This proves the asserted finite normalization also for smooth jets. Subtract the constant, scale $x=r y$ and divide the Hamiltonian by $r^2$, which preserves time. The normalized polynomial becomes $\ell+Z$, with $Z=O(r^2)$ and leading term as in (4).

Set $w=w_0 r^{\kappa-b}$ with small fixed $w_0>0$. In the analytic case work directly with the scaled remainder, of size $O(r^{12})$ in value and vector field. Otherwise cut off the unscaled real remainder on a fixed neighborhood in $G^s$ and Fourier truncate it at

$$
 L_0=\lfloor c_0(rw)^{-s/(s-1)}\rfloor .
$$

On a physical strip of width $C r w$, the Fourier growth is dominated by half the decay exponent for $c_0$ sufficiently small. Thus all fixed-order derivatives are uniformly bounded there. At zero the derivatives through order 13 are exponentially small, by the discarded tail and the vanishing jet. Taylor's formula along segments gives, after scaling, the same $O(r^{12})$ bounds on the tube of width $w$. The real error in value is at most

$$
 C r^{-2}\exp[-c(rw)^{-1/(s-1)}]\le \exp(-c' r^{-b})
$$

since $1+\kappa-b\ge b(s-1)$. Only the analytic approximation is averaged at this stage.

Here are iteration details. Use the maximum of the scalar and vector-field suprema. Write the current Hamiltonian as $\ell+Z_i+P_i$ with $Z_i$ invariant and norm $O(r^2)$, $P_i$ of norm $\eta_i$. Average by (2) and the time-one map of $\chi$. Include $[P_i]$ in $Z_{i+1}$. If the total domain loss at the step is $\delta$, the new remainder has norm at most

$$
 C\delta^{-1-\tau}\eta_i(\|Z_i\|+\eta_i). \tag{5}
$$

In fact the remainder is the integral along the flow at time $v\in[0,1]$ of
$\{Z_i+P_i,\chi\}+(1-v)\{-P_i+[P_i],\chi\}$.
Use (2) with a fraction of the loss, then one Cartesian Cauchy derivative in the commutator of vector fields, or the scalar bracket estimate. The flow stays inside the remaining margin if $C\eta_i\delta^{-\tau}\ll\delta$ and has derivative and inverse derivative bounded by two by the variational equation. Symplectic pullback therefore gives (5).

Take $m=\lfloor c_* w r^{-\kappa}\rfloor$ steps, $\delta=w/(2m)$. For $c_*$ small, $C r^2\delta^{-1-\tau}$ is small, so induction gives $\eta_i\le C r^{12}2^{-i}$ and the total change of $Z$ is $O(r^{12})$. The total displacement is $O(r^{12}\delta^{-\tau})=o(w)$. The maps and their inverses exist on smaller tubes by the same displacement estimates (apply the inverse steps in reverse order). The resulting real remainder consists of the last analytic remainder and the discarded real error composed with the change. This proves (3) as $m\asymp r^{-b}$. Cauchy bounds on the changes on width comparable to $w$, the original Gevrey bounds, and the composition estimate of §2 give the asserted polynomial dependence of the derivative constants. In the analytic case all the steps preserve the low jet, since the initial remainder vanishes through degree 13 and rotations and the divisions preserve order.

For precision at the axes, any invariant analytic summand of size $M_0$ on a tube of width comparable to $w$ is a function of $J$ bounded by $M_0$ on a complex $c w^2$ neighborhood of each fixed real nonnegative action box in range. Start with a sufficiently large real ball. Restrict to $p=0$, $q_j=\sqrt{2J_j}$. The roots have imaginary parts $O(\sqrt c\, w)$ in this neighborhood, and evenness in each coordinate removes all branch choices and singularities at zero. Equality on real points follows by real rotations and extends by analyticity wherever needed on a smaller tube, for instance of width $c' w^2$. Consequently the $O(r^{12})$ correction contributes at most $O(r^{12}w^{-6})=o(r^4)$ through three action derivatives, also on a smaller complex action neighborhood. This proves (4).

### 3.1. A logarithmic gain below the crossover

Suppose $1\le s<1+1/\kappa$. We give an alternative first normalization in this range. Fix $0<\beta<1/28$ with $1-\beta>\kappa(s-1)$. For $s>1$ use the Fourier approximation above with physical strip width a large fixed multiple of $r^{1-\beta}$, replacing $rw$ by $r^{1-\beta}$ in the cutoff formula. Its discarded error in scaled real values is bounded by

$$
 C r^{-2}\exp[-c r^{-(1-\beta)/(s-1)}] .
$$

This is smaller than $\exp[-c' r^{-\kappa}\log(1/r)]$. For analytic data just use the original remainder. In either case the analytic scaled perturbation has sup norm $\le r^{11}$ on $|y|\le C_0 r^{-\beta}$ for any fixed $C_0$ and sufficiently small $r$. This follows as before by Taylor expansion through degree 13, since $r^{-2}(r^{1-\beta})^{14}=r^{12-14\beta}$.

After the same finite normalization write the analytic part as $h_0(J)+P_0$. We now divide by the frequencies of the **current integrable part**. Fix a large $B$ and then $C_0$ large enough that all the square-root representatives for $|J|\le B+1$ have norm $< C_0/2$. Work on

$$
 \mathcal D_u=\{ |J|< B+u,\quad |y|< C_0 r^{-\beta u}\},\qquad 0\le u\le1.
$$

Here $J$ abbreviates $J(y)$ and may be complex. The action bound keeps the frequencies close to $\omega$ even when imaginary rotations make the coordinates large. The domains are connected by radial contraction. An invariant average is an analytic function on $|J|< B+u$ with the same sup bound, by the square-root argument and the identity theorem on $\mathcal D_u$.

Take $K=\lfloor c_1 r^{-\kappa}\rfloor$, $m=\lfloor c_2 K\rfloor$. Each step decreases $u$ by $1/m$. Suppose $\|\nabla h_i-\omega\|\le C r^2$ on its action ball with a fixed $C$ twice a bound for $h_0$ in this inequality. Then

$$
 |k\cdot\nabla h_i|\ge (\gamma/2)|k|_1^{-\tau}\quad (0<|k|_1\le K)
$$

by choosing $c_1$ small. Write $P_i=[P_i]+P_i^{\rm low}+P_i^{\rm high}$, separating the nonzero weights at $K$, and put $\eta_i=\|P_i\|$. The finite division solving $\{h_i,\chi\}=-P_i^{\rm low}$ gives $\|\chi\|\le C K^{\tau+d}\eta_i$ by counting weights. This division is valid because the divisor is invariant and the Hamiltonian flow of $h_i$ rotates each pair at its action-dependent frequency.

On decreasing $u$ by $1/(4m)$, imaginary rotations with $|\Im\theta_j|\le h_*=\beta\log(1/r)/(8m)$ in radians are allowed. Indeed their operator norm is at most $\exp(h_*)$ and they preserve $J$. Shifting the Fourier contours gives

$$
 \|P_i^{\rm high}\|\le C\eta_i h_*^{-d}\exp(-h_* K/2)\le r^3\eta_i
$$

for instance with $c_2=\beta/128$ and then small $r$, because $h_*^{-d}=O(K^d)$ and $h_* K/2\ge\beta\log(1/r)/(16c_2)$. In particular $\|P_i^{\rm low}\|\le 3\eta_i$ there.

A further fixed fraction of the step allows ordinary complex discs of radius $c r^\beta/m$, since $\|DJ\|\le C r^{-\beta}$ and the coordinate radius has at least this much slack. Apply the time-one map of $\chi$ and absorb $[P_i]$ into $h_{i+1}$. The same scalar integral formula as for (5), with $\{h_i,\chi\}=-P_i^{\rm low}$ and the high modes left over, yields

$$
 \eta_{i+1}\le r^3\eta_i+C m^2 r^{-2\beta} K^{\tau+d}\eta_i^2\le r^2\eta_i.
$$

Indeed $\kappa(\tau+d+2)+2\beta<6$, and $\eta_i\le r^{11}$. The same small quantity $C m^2 r^{-2\beta} K^{\tau+d}\eta_i$ bounds displacement divided by the available margin. Summed displacements are $o(1)$, also for the inverse steps on smaller fixed balls. The frequency correction per step is $O(m\eta_i)$ by Cauchy on the action ball, so the induction on the divisor bound closes.

Thus (3) holds with $\epsilon=\exp[-c r^{-\kappa}\log(1/r)]$. The correction to the integrable polynomial is $O(r^{11})$ on a fixed complex action ball of any prescribed size, and (4) follows on a smaller one. The real derivative bounds needed in (3) follow as before. For analytic data the correction and the transformed perturbation still vanish through Cartesian degree 13, as the analytic divisors are nonzero at zero. All analytic estimates here are on fixed complex balls after scaling.

## 4. Convex confinement on the second time scale

We supply this step because a real exponentially small smoothing error cannot just be neglected for a doubly exponential time. Write $h=h_r$, $f=f_r$. Start at $y_0$ of norm at most $5/4$ and set $J_0=J(y_0)$. Introduce

$$
 Q=\lfloor\epsilon^{-1/[20(d+1)]}\rfloor,\qquad
 W=Q^{-1/4},\qquad m=\lfloor Q^{1/(16\sigma)}\rfloor,\qquad
 e=Q^{-10(d+1)}.
$$

By partitioning the unit cube into $Q^d$ cubes and comparing $Q^d+1$ successive multiples of $\nabla h(J_0)$ modulo one, choose an integer $1\le T\le Q^d$ and $\nu$ with

$$
 T\nu\in\mathbb Z^d,\quad
 |\nu-\nabla h(J_0)|\le\sqrt d/(TQ),\qquad
 R=1/(T\sqrt Q).
$$

The flow of $l=\nu\cdot J$ has period $2\pi T$. We use the domains, for $1\le u\le2$,

$$
 D_u=\{|\Re y|<3+uW,\quad |\Im y|<uW,\quad |J(y)-J_0|<uR\}.
$$

Here $R\le W$, and all the action neighborhoods needed are allowed by §3. On these domains $\|\nabla_J(h-l)\|\le C R$ by (4).

Cut off $f$ on the real ball using a fixed order-$\sigma$ cutoff equal to one on $|y|\le4$, and truncate its periodic Fourier series at $\lfloor Q^{1/8}\rfloor$, obtaining $P$. Each Fourier coefficient is $O(\epsilon)$, and the complex growth factor on $D_2$ is bounded, so

$$
 \|P\|_{D_2}\le C\epsilon Q^{d/4}\le e.
$$

By the last estimate in §2 the real $C^1$ error on $|y|\le4$ is $\le\exp(-10m)$ for small enough $r$. Indeed the tail exponent is at least $c(r^{P_2} Q^{1/8})^{1/\sigma}$, with a fixed $P_2>0$ coming from the reciprocal derivative scale in (3). It dominates $m$ and logarithms of all polynomial prefactors since $Q$ grows at least exponentially in $r^{-b}$.

Normalize $h+P$ by $m$ periodic averagings. We give the bounds using only scalar suprema. At step $i$ let $Z_i$ commute with $l$, $\|Z_i\|\le 2e$, and $\|P_i\|\le e2^{-i}=\eta_i$, starting with $Z_0=0$, $P_0=P$. The periodic average $\bar P_i$ along the flow of $l$ has norm $\le\eta_i$. Solve $\{l,\chi_i\}=-P_i+\bar P_i$ with $\|\chi_i\|\le C T\eta_i$ by taking the integral of $P_i$ along the flow weighted by time and divided by the period. Integration by parts gives the equation. Real rotations preserve $D_u$.

Per step decrease $u$ by $1/m$. A fixed fraction of this loss allows Cartesian Cauchy discs of radius $c R/m$ by boundedness of $D J$. It also allows complex rotations of one oscillator by angles of size $c W/m$, since they preserve **all** $J_j$. Hence

$$
 \|X_{\chi_i}\|\le C T\eta_i m/R,\qquad
 \|\{J_j,\chi_i\}\|\le C T\eta_i m/W .
$$

The time-one map fits in the margin since $C T e m^2/R^2=o(1)$. Add $\bar P_i$ to $Z_i$. The integral formula of §3, now with $h-l$ included in the commuting part, bounds the new error by

$$
 C\eta_i \left( R T m/W + e T m^2/R^2\right)\le\eta_i/2 .
$$

For the first term use $\{h-l,\chi_i\}=(\nabla_J h-\nu)\cdot\{J,\chi_i\}$. The second term uses two Cartesian Cauchy bounds. The powers tend to zero because $RT=Q^{-1/2}$, $T\le Q^d$ and $R\ge Q^{-d-1/2}$. This proves the induction and gives a real symplectic $\Psi$ on $D_1$ such that

$$
 (h+P)\circ\Psi=h+Z_m+P_m,\qquad
 \|\Psi-\mathrm{id}\|\le C T e m/R=o(R^2).
$$

On the real region $|y|\le 5/2$, $|J-J_0|\le 3R/4$, $D\Psi$ is within $o(1)$ of the identity by Cauchy on discs of radius $cR$. Its image covers the smaller region $|y|\le2$, $|J-J_0|\le R/2$ by solving the inverse equation by contraction on such discs.

In the new variables the real error $(f-P)\circ\Psi$ has $C^1$ norm $\le 2\exp(-10m)$ on this interior. The derivative of $l$ due to $P_m$ is bounded by $C e2^{-m}/R$ by Cauchy. Therefore, in the original variables of (3), up to the first exit from $|J-J_0|<R/2$ and for $|t|\le\exp(m/4)$,

$$
 |l(y(t))-l(y_0)|\le C T e m/R+C\exp(m/4)(e2^{-m}/R+\exp(-10m))
 =o(r^2 R^2).
$$

The bound $|y|\le2$ holds automatically while the action estimate holds, by $|y|^2=2\sum J_j$. By conservation of $h+f$, (4) and Taylor's inequality, with $\Delta J=J-J_0$,

$$
 c r^2|\Delta J|^2\le 2\epsilon+|\nu\cdot\Delta J|+
 \frac{\sqrt d}{TQ}|\Delta J|.
$$

At $|\Delta J|=R/2$ the last term is $O(Q^{-1/2}R^2)=o(r^2R^2)$, a contradiction. This also ensures continuation in the interior for the stated time. Undoing the changes, initial radius $\le r$ gives $|y_0|\le1+o(1)$, and final radius is at most $(1+o(1))r$. Since $\log(m/4)\ge c'\log(1/\epsilon)$, both choices of $\epsilon$ give the asserted times in Theorem 1.

## 5. An exact return map on a curved resonance

Write $m=d-1$ from here on. Choose $\omega_d>0$ by permutation and put $\alpha=\omega'/\omega_d$. Some entry of $\alpha$ is negative. Angles are in turns,
$q_j=\sqrt{2I_j}\cos(2\pi\theta_j)$, $p_j=-\sqrt{2I_j}\sin(2\pi\theta_j)$.
Thus the symplectic form is $2\pi\sum d\theta_j\wedge dI_j$. Denote the first $m$ actions by $J$, their angles by $\theta$, and the last angle by $t$. Work first with reduced equations $\dot\theta=\partial_J G$, $\dot J=-\partial_\theta G$ in time $t$.

Let $g(J)$ be analytic with Hessian $B=g''$ uniformly positive definite. Take independent integer vectors $k,b_0\in\mathbb Z^m$, with $b_0$ fixed and $k/|k|$ separated from its line, and $p\in\mathbb Z$. Set

$$
 U=k\cdot\theta+pt,\quad V=b_0\cdot\theta\pmod1,\quad
 D=k\cdot\nabla g+p,\quad L=k^TBk,\quad
 c=\frac{b_0^TBk}{L},\quad v=b_0-c k .
$$

Thus $k^TBv=0$ and $b_0^TBv=v^TBv$ is bounded below. All formulas are on a neighborhood of the compact action segment to be used. For $0<\lambda<1/100$ and an integer $N\gg\lambda^{-1}$ set

$$
 F(u)=\sqrt{\lambda^2+N^{-2}}+\lambda\cos(2\pi u),\qquad
 W=\frac{D}{L}F(U),\qquad G_0=g+W . \tag{6}
$$

On $D=0$ the actions are constant and

$$
 \dot\theta=\nabla g+\frac{Bk}{L}F(U),\qquad
 \dot U=F(U),\qquad
 \dot V=b_0\cdot\nabla g+c F(U).
$$

The time to turn once in $U$ is exactly $N$. Indeed the integral of $1/(a+\lambda\cos(2\pi u))$ over a circle is $(a^2-\lambda^2)^{-1/2}$ by the tangent half-angle substitution. Starting at $U=0$, all integer samples $1,\ldots,N-1$ have circular distance at least $\lambda$ from zero. The first and last unit intervals are traversed within $3\lambda$ of zero, where $F\ge\lambda$, and the lift increases strictly. Over the $N$ units the increment of $V$ is

$$
 S(J)=N b_0\cdot\nabla g+c,\qquad
 M(J)=\partial_v S=N v^TBv+\partial_v c. \tag{7}
$$

In particular $M\asymp N$ when the third derivatives are uniformly bounded and $N$ is large.

At time zero use local lifts $u=k\cdot\theta\bmod 1$, $z=b_0\cdot\theta\bmod 1$ about zero and the kick Hamiltonian

$$
 P(\theta,J)=-\frac{z-c(J)u}{M(J)}
 \,\chi(2u/\lambda)\,\chi(4z), \tag{8}
$$

where $\chi$ is a fixed order-$\sigma_0$ Gevrey bump, $1<\sigma_0<s$, equal to one near zero and supported inside $(-1,1)$. Extend by zero. At $u=z=0$ its flow fixes the angles and satisfies

$$
 \dot J=v/M,\qquad \dot D=0,\qquad \dot S=1 .
$$

These equalities hold throughout the kick, including the variation of $c$ and $M$ with $J$. In particular the phase correction $c$ in (7) is essential for a curved resonance.

Let $\Phi_t$ be the reduced flow of $G_0$ from time zero to $t$ on $[0,1]$. Choose an order-$\sigma_0$ nonnegative bump $a(t)$ of integral one supported inside $(0,1)$. Add to $G_0$ the one-periodic extension of

$$
 P_*(t,\theta,J)=a(t)\,P\circ\Phi_t^{-1}(\theta,J). \tag{9}
$$

This is well defined locally on slightly smaller action domains. Substitution of $\Phi_t(w(t))$ in the equations and symplecticity give $\dot w=a(t)X_P(w)$. Thus the unit map is exactly the time-one kick followed by $\Phi_1$. This calculation uses only flows of length at most one in (9).

Start with $u=z=0$, $D=0$, $S\in\mathbb Z$. After the first kick, $S$ is again integral. The next $N-1$ kicks vanish at their sampled points, by the isolation in $U$, and after $N$ units both phases are again zero modulo one. Inductively the successive actions at multiples of $N$ move along the integral curve of $v$ by unit increments of $S$. Along the suspended motion the action is either unchanged or an intermediate point of that kick curve, since $\Phi_t$ leaves actions on $D=0$ constant. Both $W$ and $P_*$ vanish in value there along the selected orbit.

### Autonomous lift

Suppose the integrable Hamiltonian is $h(J,I_d)$ with $\partial_{I_d}h>0$ and zero-energy graph $I_d=-g(J)$. Factor it as

$$
 h=A_0(J,I_d)(I_d+g(J)),\qquad A_0>0,
$$

using the integral of the last derivative along the segment from the graph. On a neighborhood of the orbit replace $h$ by

$$
 A_0(J,I_d)\,[I_d+g(J)+W+P_*]. \tag{10}
$$

On its zero level the multiplier only changes speed. In physical time the last angle has velocity $A_0/(2\pi)$ and the other equations with that angle as time are exactly the reduced equations. Conversely setting $I_d=-g-W-P_*$ along the reduced solution gives the last action equation by differentiation. It equals $-g$ on our orbit. If $A_0$ is bounded above and below by positive constants, $O(N)$ kicks take $O(N^2)$ physical time. We will localize the modification with cutoffs identically one on an open neighborhood of the orbit.

## 6. Cost of one localized modification

Here $r$ is a small length parameter and $K=|k|\le C r^{-\xi}$, with $|p|\le C K$ and $0<\xi\le1$. On the action domains in use, all oscillator radii are at least $c r$ and bounded above. In the shrinking-shell application they are also at most $C r$. We allow an analytic coordinate change from the original Cartesian variables to these oscillator variables, real and with uniformly bounded first derivative on complex neighborhoods of radius $c r$. The functions $g,A_0$ have uniformly bounded values and derivatives through order three on complex action neighborhoods of radius $c r^2$ (fixed neighborhoods suffice as well), with $B$ uniformly positive on real points. In shrinking shells the action neighborhoods are taken large enough to contain the images of Cartesian neighborhoods of radius $c' r$. In the fixed-distance example all action functions are polynomials on fixed bounded sets. We always work with a buffer, reducing the neighborhood constants as needed.

Fix $a_*>0$ and put

$$
 \lambda=\exp(-A_* r^{-a_*}),\qquad
 N=\left\lceil\exp\!\exp(B_* r^{-a_*})\right\rceil . \tag{11}
$$

The constants $A_*,B_*$ are chosen in that order. We give estimates in the **original Cartesian variables**.

**Resonant perturbation.** On complex discs of radius $c r$ the local angle lifts have variation at most $C|\Delta x|/r$, by the logarithmic formula for the argument in each oscillator pair. The denominator $L$ has modulus at least $c K^2$ on smaller neighborhoods, by positive definiteness and the third derivative bound. Thus on radius $0<h\le c r$, $A_0 W$ has sup norm at most $C\lambda\exp(C K h/r)$. Cauchy with $h=c r\min(1,j/K)$ for $j\ge1$ gives

$$
 \|D^j(A_0 W)\|\le C\lambda (C/r)^j(j!+K^j).
$$

For $j\le K$ use $j!\le j^j$, and for $j>K$ absorb $\exp(CK)$ into $C^j$. The norm at each fixed $L_1>0$ is bounded by

$$
 C\lambda\exp\!\left[C_{L_1}\big(r^{-1/(s-1)}+(K/r)^{1/s}\big)\right]. \tag{12}
$$

**Suspended kick.** The kick admits the rougher bound

$$
 \|D^j(A_0 P_*)\|\le \frac{C r^{-P_0}}{N}
       (C r^{-P_0}/\lambda)^j j!^{\sigma_0} \tag{13}
$$

for a fixed $P_0$. Here it matters that the analytic flow used in (9) has a complex domain of at least polynomial width, independent of $N$. We detail why. In $(t,\theta,J)$, on complex neighborhoods of width $c r^2/(1+K)$ about the relevant real domains, $F$ and $W$ are $O(\lambda)$, and all their derivatives up to order two are bounded by $\lambda$ times fixed powers of $r^{-1}$ by Cauchy. Real trajectories of $G_0$ for one unit forward or backward change actions by $o(r^j)$ for every fixed $j$, so they stay within the action buffer. The extended vector field $(1,\partial_J G_0,-\partial_\theta G_0)$ and its first derivative are bounded uniformly there on smaller neighborhoods. The integral equation and the estimate $|\Delta z(t)|\le e^{C|t|}|\Delta z(0)|$ give holomorphic dependence on initial points of radius a fixed fraction of that width up to unit real time. A complex time disc of comparable radius follows by local Picard iteration using the bounded vector field. This proves the same assertion for the inverse, flowing backwards from time $t$ for duration $t$. Local real lifts of angles over this unit interval have bounded displacement.

In (7), $M/N$ stays away from zero on smaller complex neighborhoods. Indeed $v$ is bounded, $\partial_v c=O(1/K)$ and the real lower bound on $v^TBv$ persists by continuity with a uniform derivative bound. After composing with Cartesian coordinates and taking the lifted phases one still has complex neighborhoods of radius $c r^{P_1}$ for some fixed $P_1$, by the angle estimate and the polynomial bounds on $K$. Local lifts are needed only near the supports of the bumps. The analytic factors in $N P_*$ there have at most polynomial bounds, and the only extra scale in the bump arguments is $1/\lambda$. The chain rule estimate of §2, with Cauchy on these neighborhoods, proves (13). Flat extension across the boundaries of the bumps preserves it. In particular no derivative of a flow of duration $N$ is used.

Applying §2, the additional exponential cost in (13) is at most

$$
 \exp[C_{L_1}(C r^{-P_0}/\lambda)^{1/(s-\sigma_0)}].
$$

It is absorbed by $N^{-1/2}$ if $B_*>A_* /(s-\sigma_0)$, for every fixed $L_1$ and all sufficiently small $r$.

**Localization.** In a shrinking shell choose a Cartesian cutoff with transition room $c r$, equal to one around all points used in (10), supported in the larger shell where the expressions are defined. Such room follows from compact containment after scaling, and the uniformly bounded coordinate changes and inverses. In the fixed-distance construction below one may use the same transition room by restricting only selected oscillator radii. Use (1) for the Roumieu estimate. Products and (12)–(13) show that, whenever

$$
 a_*\ge\max\{1/(s-1),(1+\xi)/s\}, \tag{14}
$$

the localized change has norm $\le \exp(-c r^{-a_*})$ at some fixed $L_1$, by choosing $A_*$ sufficiently large and then $B_*$. The cutoff in (1) need only have one fixed derivative constant, so take $L_1$ sufficiently large for the product. When (14) is strict, one may use a scaled cutoff of order $\sigma_0>1$ close enough to one that $1/(s-\sigma_0)<a_*$. Its norm costs $\exp(C_{L_1}r^{-1/(s-\sigma_0)})$. The modification then tends to zero in **every** Beurling seminorm with the same choices of $A_*,B_*$.

We also need to subtract an analytic remainder bounded by $C\exp[-c r^{-\kappa}\log(1/r)]$ on Cartesian complex neighborhoods of radius $c' r$. For any prescribed finite set of seminorms, take the Beurling cutoff variant of (1) with $L_1$ sufficiently small for their product estimates. Its cost and the Cauchy derivative cost of the remainder together are at most $\exp(C_{L_1} r^{-1/(s-1)})$ times the original small bound. Hence the localized subtraction tends to zero even for $1/(s-1)=\kappa$. The very same cutoff works for (12)–(13) whenever (14) is strict. For each fixed $r$ all these products belong to the Beurling space, since the cutoff does and the other factors have order at most $\sigma_0<s$ on its support.

## 7. Placing the resonance and the orbit

Suppose $g(0)=0$, $\nabla g(0)=\alpha$ and $g''(0)=B_0>0$, with the uniform bounds of §6. A family varying with $r$ is allowed. Let

$$
 \mathcal C=\{x\in\mathbb R^m:x_j>0\ \text{for all }j,\ \alpha\cdot x<0\}.
$$

It is open and nonempty. Choose an integer $b_0\in\mathcal C$ and a unit direction $e_0$ with $e_0^T B_0 b_0=0$. Suppose $k/K$ is sufficiently close to $e_0$ and

$$
 |k\cdot\alpha+p|\le \eta K r^2 \tag{15}
$$

for sufficiently small $\eta$. We may take any fixed sufficiently large action box of size $O(r^2)$ about zero in this argument.

There is a point $J_*$ of $D=0$ arbitrarily close to $r^2 b_0$ in units of $r^2$, by taking the direction error, $\eta$, and then $r$ small enough. Indeed at $r^2 b_0$ the divisor divided by $K$ is bounded by
$r^2(\eta+|(k/K)^TB_0 b_0|+O(r^2))$ and its derivative along $k/K$ is bounded below by a positive constant. On this box $v=b_0+O(|k/K-e_0|+r^2)$. Follow the curve $dJ/ds'=v(J)$ from $J_*$ for $0\le s'\le9r^2$. It stays on $D=0$, and $J/r^2$ is uniformly as close as desired to $(1+s'/r^2)b_0$, by integration. All $d$ actions $(J,-g(J))$ are therefore bounded above and below by positive multiples of $r^2$. At $s'=8r^2$ the sum of the actions is arbitrarily close to nine times its starting value in relative terms, since $g(J)=\alpha\cdot J+O(r^4)$.

Along the curve $dS/ds'=M\asymp N$. Move the initial point ahead by $O(1/N)$ to the next integer value of $S$, and take a final integer value within $O(1/N)$ in curve parameter of $8r^2$. Set the initial angles to zero. By §5, $O(N r^2)$ kicks connect these points in physical time $O(N^2)$. The ratio of final to initial radius can be taken above $5/2$. This leaves room for a change of Cartesian coordinates of size $o(r)$. The initial radius $\rho\asymp r$ and (11) imply the required bound $E_{a_*}(\rho,C)$.

### Frequencies and directions

We record three ways to arrange (15).

* With freedom to choose $B_0$, take any unbounded sequence with $|k\cdot\alpha+p|\le C K^{-\mu}$, $\mu\ge1$. Pass to a limiting direction $e_0$. Choose $b_0$ in the cone, integral and independent of $e_0$, possible since $m\ge2$. Choose $B_0$ as the Gram matrix of an inner product making $b_0,e_0$ orthogonal, by extending them to a basis. Take $r^2=D_* K^{-(\mu+1)}$ with fixed large $D_*$, so $\xi=2/(\mu+1)$. For every nonresonant $\omega$ we may use $\mu=m$ by comparing the fractional parts of $k\cdot\alpha$ for $k\in\{0,\ldots,n\}^m$ in $n^m$ intervals. The differences give unbounded $K$ by nonresonance.
* With $B_0$ fixed, choose $b_0$ in the cone and $e_0$ perpendicular to $B_0 b_0$. Take a fixed nonzero integer vector $k_0$ directed as close to $e_0$ as necessary. Continued fractions for $k_0\cdot\alpha$ give $k=q k_0$ with $|k\cdot\alpha+p|\le 1/q$. Thus $\mu=1$ and $\xi=1$ suffice. Primitivity of $k$ is irrelevant to the circle variable $U$.
* For $\tau=m$ we may take $\mu=m$ even with $B_0$ fixed. The determinant-one lattice

$$
 \{(k/Q,\ Q^m(k\cdot\alpha+p)): (k,p)\in\mathbb Z^{m+1}\}
$$

has shortest vector bounded away from zero uniformly for $Q\ge1$. Indeed a vector shorter than one has $|k|<Q$, $|p|\le C Q$, so the last coordinate is bounded away from zero by the Diophantine condition. Such lattices have uniformly bounded covering radius. To see this directly, for a large fixed $H$ some translate of the ball of radius $H$ contains at least its volume in lattice points by averaging over a fundamental domain. In any affine hyperplane the separation bound allows only $O(H^m)$ points in that ball, by packing. Thus differences include $m+1$ independent lattice vectors of lengths $\le2H$. Rounding coefficients in that basis gives the covering bound even for their sublattice. Approximate $(D e_0,0)$ with $D$ a sufficiently large fixed constant. This gives the required direction and $K\asymp Q$, $|k\cdot\alpha+p|=O(Q^{-m})$.

For almost every $\alpha$ the same directional conclusion with $\mu=m$ follows by a short metric argument. In each of a countable basis of sufficiently narrow open cones take one rectangular box interior to the cone and to $1<|x|<2$. Each dyadic dilation by $H=2^j$ contains $\gg H^m$ primitive lattice points. Indeed counting multiples of each common divisor $n\le2H$ by box volume and inclusion-exclusion gives main term $H^m\operatorname{vol}(\text{box})/\zeta(m)$ and error $O(H^{m-1}\log(2H)+H)$ by summing $O((H/n)^{m-1}+1)$ and bounding the tail of $\sum n^{-m}$. No two of the selected vectors in one cone are proportional. Under Haar measure on $\mathbb T^m$ the events $\|k\cdot\alpha\|_{\mathbb R/\mathbb Z}<K^{-m}$ are pairwise independent, since each pair gives a surjective torus homomorphism onto $\mathbb T^2$. Their probabilities sum to infinity. On every finite tail block the variance of the count is at most its mean, so the probability of no hit tends to zero as the block grows. Intersect over starting indices and cones. Also almost every $\alpha$ satisfies the Diophantine condition for every $\tau>m$ by summability of $K^{-\tau}$ over nonzero vectors (take a countable sequence of exponents decreasing to $m$). Normalization by $\omega_d$ preserves these almost-everywhere statements by change of variables.

## 8. Proof of Theorem 2

Use the first choice in §7, with $\mu=m$, and the integrable polynomial

$$
 g(J)=\alpha\cdot J+\tfrac12 J^TB_0J,\quad
 Z=I_d+g(J),\qquad h=\omega_d(Z+Z^2/2). \tag{16}
$$

The frequency is $\omega$, the factor $A_0=\omega_d(1+Z/2)$ is positive near zero, and the twist has quadratic form

$$
 \omega_d\big(x^TB_0x+(\alpha\cdot x+y)^2\big)
$$

on $(x,y)\in\mathbb R^m\times\mathbb R$. It is positive definite. Pass to a subsequence with disjoint buffered shells $c_1 r\le |(q,p_{\rm can})|\le C_1 r$ as in §7, shrinking at least geometrically. Here $p_{\rm can}$ denotes Cartesian momentum. Within each apply (10), multiplying only the change by the cutoff of §6. By (14) the changes are summable in one fixed $G^s$ norm at the exponent $a_d$. In particular they converge in all $C^j$, and since every term vanishes near zero their sum is flat there. This gives one Hamiltonian with the unchanged Taylor series of (16). The orbits remain in the plateaus of their own cutoffs up to the specified final points, so all the escapes hold simultaneously.

### Fixed-distance version

Permute the first $m$ indices so $\alpha_2<0$, take $B_0$ the identity, $k=q e_1$, $b_0=e_2$, $p=-p_1$, where $p_1/q$ runs through upper convergents to $\alpha_1$. Here $e_j$ are coordinate vectors. Put

$$
 r^2=p_1/q-\alpha_1\in(0,1/q^2),\qquad J_1=r^2 .
$$

Now $D=0$, $c=0$, $v=e_2$, $S=N(\alpha_2+J_2)$, $M=N$. Choose the initial $J_2$ in $[D_* r^2,D_* r^2+1/N]$ with $S$ integral, and take all other $J_j$ for $3\le j\le m$ equal to $r^2$. With $D_*$ sufficiently large and $J_2$ increasing to a small fixed $h_*>0$, the lift $I_d=-g(J)$ is bounded above and below by positive multiples of $J_2$. Indeed the terms independent of $J_2$ are $O(r^2)$ and the coefficient of $J_2$ in $-g$ is $-\alpha_2-J_2/2>0$. Stop at the first kick reaching $h_*$. The initial radius is comparable to $r$, the final radius is at least $\sqrt{2h_*}$, and the time is $O(N^2)$.

Use disjoint supports $r^2/2<J_1<2r^2$ on a subsequence, with lower cutoffs on the remaining radii and a fixed upper spatial cutoff beyond the orbit. The transition room in Cartesian coordinates is still $\ge c r$. Since $q\le1/r$ and the model functions are fixed polynomials, §6 applies with $\xi=1$. Summability and flatness hold as before even at accumulation points of these supports off the origin. This proves the fixed-distance assertion.

### Exact type

For $\tau=m$ the first construction applies to every frequency satisfying that bound. For nonemptiness, take the entries $1,\zeta,\ldots,\zeta^{d-1}$ with one sign reversed away from the constant, where $\zeta=2^{1/d}$. Irreducibility follows by Eisenstein at two. The norm of a nonzero integer combination is a nonzero integer, and the other $d-1$ conjugates have modulus at most $2|k|_1$, proving the bound. The pigeonhole argument excludes any better exponent.

For $\tau>m$, choose $\alpha_1$ by a simple continued fraction with next partial quotient $\lceil q_n^{\tau-1}\rceil$ after denominator $q_n$, so $q_{n+1}\asymp q_n^\tau$. The convergent formula gives

$$
 (q_n+q_{n+1})^{-1}<|q_n\alpha_1-p_n|<q_{n+1}^{-1}.
$$

For $q_n\le q<q_{n+1}$, $|q\alpha_1-p|\ge|q_n\alpha_1-p_n|$ for any integer $p$. Indeed expand $(q,p)$ in the unimodular basis of the $n$th and $(n+1)$st convergents. If the second coefficient is nonzero the coefficients must have opposite signs, so the two errors reinforce. These facts give the exact one-dimensional exponent $\tau$, attained along the upper convergents. Choose the remaining coordinates with $\alpha_2<0$. For almost every such choice, for all $k$ with a nonzero component after the first the modular errors are bounded below by a positive constant times $K^{-\tau}$. This follows by the same summable-event argument, integrating just in the remaining torus variables and excluding the countably many exact resonances. The other $k$ are covered by the continued fraction argument. This proves the required bound for $(\alpha,1)$, also allowing $k=0$ and a nonzero last integer. In the fixed-distance construction $q\asymp r^{-2/(\tau+1)}$ along these upper convergents. Thus (14) holds with $\xi=\kappa$. The two exponents agree precisely in the claimed range since

$$
 (1+\kappa)/s\ge1/(s-1)\quad\Longleftrightarrow\quad \kappa(s-1)\ge1.
$$

## 9. Proof of Theorem 3

The Beurling space in §1 is complete by uniform convergence of derivatives of each order for Cauchy sequences followed by passage to the limit in each bound. The two-jet constraint is closed and twist positivity is relatively open, since the twist depends continuously on the four-jet at fixed nonresonant frequency. This gives a Baire space.

Analytic Hamiltonians with the prescribed two-jet are dense. To verify this on the closed ball, first replace $H(x)$ by $H((1-\delta)x)$. The derivatives converge uniformly for each fixed order, and the tails in each seminorm at $L$ are uniformly controlled by the bound at $L/2$ times $2^{-j}$. On the slightly larger domain of the dilate multiply by a cutoff of order strictly between one and $s$ equal to one on the ball, and periodize in a larger cube. This function is Beurling of order $s$ by §2. Its Fourier coefficients decay as $C_A\exp(-A|k|^{1/s})$ for every $A>0$ by taking the derivative constant arbitrarily small in the integration-by-parts proof. Each Fourier mode costs at most $\exp(C_L |k|^{1/s})$ in the specified seminorm. Thus finite real Fourier sums approximate the dilate. Correct the two-jet by a polynomial of degree at most two whose coefficients tend to zero. Positivity persists for close approximants. The same argument for any prescribed finite jet uses the polynomial correction through that order. The affine jet constraint is closed.

Fix one analytic approximant. At scale $r$, §3.1 in the analytic case gives physical symplectic coordinates on a ball of radius $C r$ with $C$ as large as needed, in which the Hamiltonian is

$$
 h(I)+R,\qquad h(I)=r^2 h_r(I/r^2),\qquad
 |R|\le C\exp[-c r^{-\kappa}\log(1/r)].
$$

The estimate holds on complex neighborhoods of width $c' r$ of the smaller real region. The physical change and inverse have bounded derivative there and displacement $o(r)$ by the construction in §3.1. The physical $h$ has zero constant, linear part $\omega$, and Hessian $A$ at zero. It has uniformly bounded derivatives through order four on the required complex action boxes of size $O(r^2)$. Indeed the finite polynomial in physical variables is fixed, and the correction $O(r^{11})$ in scaled variables on fixed complex action boxes costs at most $O(r^{13-2j})$ at physical derivative order $j$. These conclusions hold on any prescribed fixed multiples of the scaled boxes by starting on a larger ball.

Consequently the zero-energy graph and factorization in §5 hold with uniform analytic domains of size $c r^2$ about the required actions. Explicitly one solves $I_d=-\alpha\cdot J+O((|J|+|I_d|)^2)$ by contraction on a larger box, with derivative in $I_d$ of the nonlinear part $O(r^2)$. Differentiation of the implicit equation up to order four and the integral formula for $A_0$ give the bounds of §6. In particular $g(0)=0$, $\nabla g(0)=\alpha$ and

$$
 x^T B_0 x=\omega_d^{-1}(x,-\alpha\cdot x)^T A (x,-\alpha\cdot x)>0\quad (x\ne0).
$$

Choose the fixed-$B_0$ directions in §7. Use $\xi=1$ in general, and $\xi=2/d$ under either improved arithmetic hypothesis. Since $s\ge1+1/\kappa$ and $\xi\ge\kappa$, we have

$$
 1/(s-1)\le \kappa,\qquad 1/(s-1)\le (1+\xi)/s .
$$

Fix any $a>(1+\xi)/s$ and choose $(1+\xi)/s<a_*<a$. Fix a basic neighborhood, so only finitely many seminorms must be controlled. Choose any $1<\sigma_0<s$ for the kick. In original coordinates, add the localized pullback of

$$
 -R + A_0(W+P_*)
$$

using the last cutoff choice of §6. This tends to zero in all the prescribed seminorms along the sequence from §7. In these estimates compose analytic quantities with the analytic inverse coordinate map before taking Cauchy bounds. The angular variations and the inverse-flow bound of §6 apply directly, and the cutoff itself may be chosen in the original real Cartesian coordinates. On the plateau the resulting Hamiltonian in normalized coordinates is exactly (10). It has the escape of §7, while all jets at zero of the approximant remain fixed. This is a density construction at one scale at a time.

For each integer $n\ge1$ consider the set having some initial point of radius $0<\rho<1/n$ and a time $0<t<E_a(\rho,1)$ with orbit segment interior to the fixed ball and terminal radius $>2\rho$. This is open by finite-time continuous dependence, using the same point and time and the strict inequalities. It is dense by the preceding construction because $E_{a_*}(\rho,C)<E_a(\rho,1)$ for sufficiently small $\rho$. Intersect over $n$ and a countable sequence of $a$ decreasing to $(1+\xi)/s$. Monotonicity for $\rho<1$ proves the simultaneous assertion.

At almost every frequency with $s>1+d/2$, take $\tau>d-1$ sufficiently close to $d-1$ to satisfy $s>1+(\tau+1)/2$. For the lower bound let $\tau$ decrease to $d-1$ in Theorem 1. It excludes every $a<(1+2/d)/s$. When $\tau=d-1$ the same exclusion follows directly. This completes Theorem 3.

## 10. Proof of Theorem 4

### Arbitrary constants in the Beurling lower bound

Here $\kappa=2/d$. We show that the coefficient $c$ in the lower time $E_{a_0}(r,c)$ may be arbitrarily large, with the small-radius threshold depending on it. In §4 it suffices to obtain $\epsilon=\exp(-A r^{-a_0})$ for arbitrary $A$, because $\log(m/4)\ge c_d'\log(1/\epsilon)$ for small $r$, where $c_d'>0$ depends only on $d,s$.

The cutoff remainder after finite normalization is Beurling of order $s$. For the analytic inner map in the first estimate of §2, keep the ratio $(l!/n!)^{s-1}$ after division by $n!^s$. Terms with $l<n/2$ are smaller than any geometric sequence after including the exponential constants. For $l\ge n/2$ choose the outer derivative constant $D$ arbitrarily small to obtain any desired geometric rate. Products and a fixed cutoff of order less than $s$ preserve this property. Thus the unscaled Fourier coefficients are bounded by $C_H\exp(-H |l|^{1/s})$ for every $H>0$.

If $s>1+d/2$, use §3 with $w=w_0 r^{\kappa-a_0}$, where $w_0$ is an arbitrarily large **fixed** constant. The width is eventually less than one. Truncate the physical Fourier series at $\lfloor(rw)^{-s/(s-1)}\rfloor$. By increasing $H$, the complex growth is absorbed and the discarded error has any desired coefficient in its decay exponent since $(rw)^{-1/(s-1)}=w_0^{-1/(s-1)}r^{-a_0}$. The $O(r^{12})$ initial remainder bound may have a large constant, but is $o(r^2)$. Thus $c_*$ in the iteration of §3 can be fixed independently of $w_0,H$ using just the finite polynomial and (2). With $m\sim c_* w_0 r^{-a_0}$, choosing $w_0$ first and then $H$ yields the assertion.

At $s=1+d/2$ we have $a_0=\kappa$. In §3.1 replace $r^{-\beta u}$ by $\exp(Yu)$ with $Y$ a large fixed number. Truncate at $\lfloor r^{-s/(s-1)}\rfloor$ and choose $H$ sufficiently large for a physical complex ball of radius $C_0 e^Y r$ and for any prescribed tail coefficient at $r^{-\kappa}$. The initial bound $\eta_0\le r^{11}$ holds for sufficiently small $r$. Take

$$
 K=\lfloor c_1 r^{-\kappa}\rfloor,\qquad
 m=\left\lfloor\frac{Y K}{128\log(1/r)}\right\rfloor .
$$

The action box and $c_1$ are independent of $Y$. The contour height is $Y/(8m)$, giving tail factor $\le C K^d r^8\le r^3$ for small $r$. Cartesian discs now have radius $c e^{-Y}/m$. The bracket cost becomes $C e^{2Y}m^2 K^{\tau+d}$, still $\le r^{-6}$ eventually for each $Y$. The same induction gives $\eta_m\le r^{2m}\eta_0$, with $2m\log(1/r)\sim Y c_1 r^{-\kappa}/64$. Choosing $Y$ large suffices. This proves the first assertion, since a confinement coefficient larger than the claimed escape coefficient precludes that escape.

### A single fixed norm

Completeness of the space with one finite norm follows by the same derivative-limit argument as in §9. Take the norm closure of the analytic functions as in Theorem 4. It contains the Beurling functions by the approximation proof of §9. Analytic approximants satisfying any prescribed finite jet constraint are dense in the corresponding affine slice, by polynomial correction.

We use the density proof of §9 with one modification. Use the cutoff variant of (1) for this fixed norm, and take $a_*=a_0$ in (11). The equality case of (14) is allowed because there is just one norm to control. The added term for each fixed scale belongs to the Beurling class by §6, so the perturbed function belongs to the specified closure. To obtain a residual assertion at the **same exponent**, the time coefficient must remain bounded over the approximants in a neighborhood. We give the uniformity details.

Fix a twist matrix $A$ and choose $b_0,e_0$ and the cone of directions for §7 using its reduced $B_0$. Keep the same choices for all twists in a sufficiently small neighborhood, narrowing the cone if needed. The placement estimate there only requires $|(k/K)^T B_0 b_0|$ small. The lattice argument uses just this cone and the fixed frequency. Thus $D_*$ in $r^2=D_*K^{-d}$ can be fixed. The compact action bounds, the strict radius gain, the Cartesian transition room $c r$, and the comparability constants in $\rho\asymp r$ may all be fixed throughout the neighborhood. Indeed in scaled actions the graph converges to its linear part and the Hessian to $B_0$, and the scaled Cartesian changes converge in $C^1$ to the identity. Only the onset of these bounds need depend on the individual analytic approximant.

For (12) one needs a uniform bound on $A_0$, $\nabla g$, $B$ and the inverse of $L/K^2$ on the buffered complex domains, and on the first derivative of the Cartesian coordinate change. These follow on prescribed scaled boxes from §9 and the convergence just described, shrinking $r$ separately for each approximant. The constants for the cutoff depend just on its transition room and the norm. Thus a common $A_*$ in (11) makes the product in (12) tend to zero after localization, since both powers in its cost are at most $a_0$. In (13) even an approximant-dependent polynomial factor is absorbed with the same $B_*>A_* /(s-\sigma_0)$ and fixed $\sigma_0$. The analytic remainder is absorbed by the logarithmic gain for each approximant separately. This proves uniformity of $A_*,B_*$ without a uniform lower bound on the allowable radii.

It follows that some finite $C$ works in this open neighborhood of twists for all the density constructions, with strict time bound $E_{a_0}(\rho,C)$ by (11) and the uniform radius comparison. For each $n$, the open set of §9 with this time bound is dense relative to the neighborhood. Intersect over $n$. Finally use a countable subcover of the twist range by such neighborhoods, possible in finite dimension. A relatively meagre set in an open subset is meagre in the ambient space, by adjoining the nowhere dense boundary to closures. Thus failure of $\mathcal E_{a_0}$ is meagre in the entire space under consideration. The countable cover permits $C$ to depend on the Hamiltonian.

## 11. A finite orbit certificate

For a concrete test of §8 take $d=3$, $X=\sqrt[3]{2}$, $\omega=(X,-X^2,1)$, $B_0=\mathrm{Id}$, $p_1/q=63/50$ and model (16). Set

$$
 N=2^{128},\qquad T=2^{100},\qquad
 \lambda=(T-T^{-1})/(2N),\qquad
 a=(T+T^{-1})/(2N).
$$

Then $a^2-\lambda^2=N^{-2}$, so $a$ is the offset of the clock in (6). These rational choices test a single application of §§5 and 8, independently of the asymptotic choice (11). Let

$$
 j=-540057125901961694081759686441399827479 .
$$

After $n$ kicks the actions are exactly

$$
 x=63/50-X,\quad y=(j+n)/N+X^2,\quad
 I_3=-Xx+X^2y-(x^2+y^2)/2.
$$

The phase is $j+n$ and the elapsed time at the return is $2\pi N n$. The verifier reduces expressions modulo $X^3-2$ and encloses the positive root by dyadic bisection with interval width $2^{-240}$. It checks $4x<y(0)<4x+1/N$, positivity along the entire segment by monotonicity, and, writing $\rho_n^2=2(x+y+I_3)$,

$$
 1593<10^6\rho_0^2<1594,\qquad
 41955<10^6\rho_{2^{121}}^2<41956.
$$

One may take a cutoff equal to one on a neighborhood of the compact positive action segment and all its angles. In this particular model the suspended inverse is available throughout the segment. The first action under $G_0$ satisfies $\dot x=-(x-(63/50-X))F'(U)$ and the second is constant, so a small enough neighborhood stays in the positive chart for unit times in both directions.

A second algebraic test uses $g=(x+f(y))^2/2-(7/13)x+\beta y+y^2/2$ with $f(y)=-1/100-y/4+y^2/2$, $k=13 e_1$, $p=7$, $b_0=e_2$. On the sheet $x=-f(y)$ the Hessian has first principal minor and determinant both one, and $S=N(\beta+y)+f'(y)/13$. The symbolic check in the kick number therefore exercises a nonconstant phase correction. This latter test concerns the local mechanism, without a frequency claim.

## 12. Scope of the result

The analytic lower bound excludes every fixed exponent through $2/(\tau+1)$ in the question’s time bound. The construction uses cutoffs and therefore leaves analytic existence at larger exponents open. The gap between the Gevrey upper and lower exponents below the matching range also remains. The genericity theorem gives radius doubling along a sequence. Its proof does not give fixed-distance escape generically. The fixed-distance examples in §8 address a separate, stronger existence assertion.

The exact checks accompanying this paper test the algebra and scale comparisons and include a finite orbit certificate. The estimates for infinite families, local existence of analytic flows, and Baire arguments are proved in the text and require mathematical review.
