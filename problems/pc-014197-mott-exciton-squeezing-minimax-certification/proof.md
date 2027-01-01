# PC-14197 · When can a quadrature scan certify resonant squeezing?

**Partial Result**  
Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. The experimental decision

[PC-14197](https://openrsi.foundation/openrsi-physics/commons/p/PC-014197/)
asks for an experiment. This paper solves a statistical subproblem. Once
linear spectroscopy has fixed a resonant band R and a nearby detuned band T,
can one certify stronger sub-vacuum squeezing in R, allowing unknown phases,
bright coherent backgrounds, loss and non-Gaussian fluctuations?

The physical reference is [Lange, Hansen and Madsen, arXiv:2503.15932v1](https://arxiv.org/pdf/2503.15932v1).
Their Eq. (8), p. 3, gives the decibel quantity
$$
 -10\log_{10}\big(4\min_\theta {\rm Var}\,X(\theta)\big),
 \qquad X(\theta)=(ae^{-i\theta}+a^\dagger e^{i\theta})/2.
$$
Figure 1(c) is the linear response. Figure 2(b), p. 4, gives a squeezing
peak near the exciton (about $15\omega_L$ in their calculation), with a
$10^{-10}$ dB axis multiplier. The discussion following Eq. (10) emphasizes
the eight-electron scale. The paper decouples photonic modes for the
calculation (discussion of Eq. (4)). We do not infer a finite-band mode's
variance from that plot, assume its modes independent, or extrapolate the
signal to a bulk crystal.

Choose one normalized optical mode per band, with disjoint support, and
fix the collection plane at which the claim is made. Write
$Q_\theta=2X(\theta)$, $[a,a^\dagger]=1$. Vacuum has variance 1.
In each mode define
$$
 v=\min_{\theta\in[0,\pi)}{\rm Var}\,Q_\theta,\quad
 d=1-v,\quad d^+=\max(d,0),\quad g=d_R-d_T^+ .
$$
Thus $g>0$ is exactly the simultaneous strict comparison to vacuum and to
the detuned minimum. It is invariant to a fixed displacement or rotation
of either mode. An effect size here is a difference in vacuum-normalized
variance, not a difference in dB.

### Assumptions

* Each trial supplies a fresh copy of the same two-mode state. The modes
  may be correlated. No Gaussian assumption is made. Each band has a
  fixed phase reference between trials and arbitrary fixed mean.
* Between the claim plane and the receiver is independent vacuum loss with
  **power** transmissivities $\tau_R,\tau_T$ fixed in $[\ell,u]$,
  $0<\ell\le u\le1$. They may differ. Only the interval is known.
  No calibrated nonvacuum probe through this path or access to its
  environment is supplied. The receiver may measure the two outputs
  jointly across all trials. Our achieving protocol uses ideal homodyne,
  allowing an unknown positive constant gain and constant offset per
  band, and matched vacuum shots. No excess detector noise is assumed.
* A prior upper bound $d_R\le D$ is supplied, with
  $0<\delta\le D\le1/16$. There is no such restriction on T. For the
  finite-rate result take $1<p\le2$, $M\ge4$ and require in each mode
  $$
       {\rm Tr}\,\rho_c(N+1)^p\le M,\qquad N=a^\dagger a,             \tag{1}
  $$
  where $\rho_c$ is the marginal displaced to zero mean. The constants
  are known bounds, not estimates derived from the same data.
* Distinguish $H_0:g\le0$ from $H_1:g\ge\delta$. Either error must be
  at most $\alpha$, $0<\alpha\le1/4$, uniformly over the respective
  class. There is no power requirement inside the gap. Count pairs of
  collected modes, one pair per trial.

## 2. Theorem

Set
$$
 k=\ell/u,\qquad \Delta=\delta-(1-k^2)D,\qquad h=u\Delta .
$$

1. If $\Delta\le0$, the two hypotheses can produce **identical output
   states**, even with (1) and support on at most two photons per input
   mode. No sample size suffices.
2. For $\Delta>0$, the minimum trial count optimized over receivers obeys
   $$
   n_*=\Theta_p\left(\log(1/\alpha)
     \max\left\{h^{-2},\,
          (M/\Delta^p)^{1/(p-1)}\right\}\right).                  \tag{2}
   $$
   Only the implied constants may depend on $p$. Three homodyne angles
   in each band suffice, including a separately measured vacuum
   reference with at most a constant factor in additional shots.
   The lower bounds hold even with exact vacuum normalization and
   arbitrary collective measurements.
3. With just a mean photon number bound, uniform testing can fail for
   **every** finite sample size, even for known unit efficiency and
   mean photon number below $1/16$ in each mode.

Here are explicit bounds for part 2. Write $\epsilon=(4\Delta^p/M)^{1/(p-1)}$.
Then
$$
 n_*\ \ge\ \max\left\{
 \frac{\log[1/(4\alpha(1-\alpha))]}{-2\log(1-h^2/10)},\quad
 \frac{\log[(1-\alpha)/\alpha]}{-\log(1-\epsilon)}\right\}.           \tag{3}
$$
Natural logs are used outside dB. For an upper bound take the least odd
positive $K$ such that $8\,2^{-K/2}\le\alpha$, and set
$$
 m=\left\lceil\max\left\{
 \left(\frac{16\cdot640^p M}{\Delta^p}\right)^{1/(p-1)},\quad
 \frac{16384(2+20u M^{1/p})}{h^2}
 \right\}\right\rceil .                                           \tag{4}
$$
Use $6Km$ signal trials and
$2Km$ vacuum trials, reading both arms per trial. The constants in (3)
and (4) need not coincide. Sharpness refers to the exact identifiability
boundary and matching parameter dependence in (2).

## 3. Loss and an exact ambiguity

Let $L_s$ denote vacuum attenuation. Mixing the input with a fresh
vacuum mode on a beam splitter sends $a$ to
$\sqrt{s}\,a+\sqrt{1-s}\,b$. Hence every quadrature has the output law
$\sqrt{s}\,Q_\theta+\sqrt{1-s}\,G$, with independent standard normal
$G$. In particular $L_sL_t=L_{st}$ (the normalized combination of the
two vacuum modes is vacuum), and the output deficit is $z=\tau d$.
The observable population statistic
$$
 S=k z_R^+ - z_T^+
$$
is at most zero under $H_0$. Under $H_1$,
$$
 S\ge k\ell d_R-u(d_R-\delta)
   =u[\delta-(1-k^2)d_R]\ge h.                                    \tag{5}
$$
This uses the positive part on **both** arms, so no lower bound on
negative deficits is needed.

An explicit seed state $\sigma$ has zero mean and matrix on
$(|0\rangle,|2\rangle)$
$$
 \frac{1}{1+D^2}
 \begin{pmatrix}1&-fD\\-fD&D^2\end{pmatrix},
 \qquad f=\frac{1+D^2+4D}{2\sqrt2}.
                                                                    \tag{6}
$$
Here $0<f\le1/2$ by $D\le1/16$, so it is positive. For a centered state
the variance is $1+2\langle N\rangle+
2{\rm Re}(e^{-2i\theta}\langle a^2\rangle)$. Thus (6) has deficits
$D$ along $Q_0$ and $-(4D^2+2\sqrt2 fD)/(1+D^2)$ along $Q_{\pi/2}$,
with zero cross covariance. Its number moment through order two is
at most $1+8D^2$. Attenuation cannot increase this moment here.
Indeed the beam splitter sends $|j,0\rangle$ to a superposition with
binomial photon counts of parameters $(j,s)$ in the kept mode, by
expanding the transformed creation operator to power $j$.

Use product inputs in the following two worlds.

| World | R input | T input | $(\tau_R,\tau_T)$ | $g$ |
|---|---|---|---|---|
| Tie | $L_k\sigma$ | $L_k\sigma$ | $(u,\ell)$ | 0 |
| Contrast | $\sigma$ | $L_{k^2}\sigma$ | $(\ell,u)$ | $(1-k^2)D$ |

Both outputs are $L_\ell\sigma\otimes L_{uk^2}\sigma$. Vacuum controls
are identical as well. This proves part 1, including equality. For
$\Delta>0$ keep the tie world fixed. We will change only T in the
contrast world to force the remaining gap $\Delta$.

## 4. A quantum lower bound for the residual contrast

Write $s=k^2$. In $L_s\sigma$ reduce the magnitude of the real negative
$02$ coherence by $\Delta/(2\sqrt2)$, keeping every population fixed.
The original deficit $sD$ decreases to $sD-\Delta=D-\delta\ge0$.
This change is possible since $2\sqrt2|\rho_{02}|=sD+2\langle N\rangle$.
Only a positive two-by-two block loses coherence, so positivity and (1)
hold. The modified contrast world is in $H_1$. Its R output still agrees
exactly with the tie world.

After loss the T states on levels $0,1,2$ have identical diagonals
$(a,b,c)$ and only the real off-diagonal pair $02,20$, of values $y_0$
or $y_1$. With $r=us$,
$$
 a=\frac{1+(1-r)^2D^2}{1+D^2},\quad
 b=\frac{2r(1-r)D^2}{1+D^2},\quad
 c=\frac{r^2D^2}{1+D^2},\quad y_0=-\frac{rfD}{1+D^2},
 \qquad y_1-y_0=\frac{h}{2\sqrt2}.                                \tag{7}
$$
The $02$ entry scales by the power transmissivity because only the
zero-lost-photon branch retains this coherence. We have
$a\ge256/257$ and $|y_i|\le\sqrt{ac}/2$.

For each state take a purification with environment vectors attached to
the three levels
$$
 \sqrt a\,e_0,\quad\sqrt b\,e_1,\quad
 (y_i/\sqrt a)e_0+\sqrt{c-y_i^2/a}\,e_2
$$
in an orthonormal basis. On $|x|\le\sqrt c/2$, the derivative of
$\sqrt{c-x^2}$ has modulus at most $1/\sqrt3$. Thus the squared distance
of the purifications is at most $4(y_1-y_0)^2/(3a)$. Their real overlap
is at least $1-h^2/(12a)\ge1-h^2/10$.

Use identical purifications for R and take $n$ tensor copies. For any
binary test with rejection effect $E$, insert $E+(I-E)$ in the overlap
and apply Cauchy–Schwarz to each term, extending the test by identity on
the environment. If rejection probabilities are $q_0\le\alpha$ and
$q_1\ge1-\alpha$, the overlap is at most
$\sqrt{q_0q_1}+\sqrt{(1-q_0)(1-q_1)}\le2\sqrt{\alpha(1-\alpha)}$.
The latter expression is maximized at the nearest allowed probabilities,
as seen by writing $q_i=\sin^2 t_i$, $0\le t_i\le\pi/2$.
This proves the first term of (3). In both worlds R is already
sub-vacuum. The lower bound therefore concerns the **detuned comparison**
even if the presence of squeezing in R is granted.

## 5. Rare pulses and why the moment assumption matters

Restart from the original contrast world. Replace its T input
$\rho=L_s\sigma$ with a mixture that leaves it unchanged with
probability $1-\epsilon$ and otherwise displaces $Q_0$ by either
$+A$ or $-A$ equiprobably, $A^2=\Delta/\epsilon$. Displacing by a real
amplitude $\pm A/2$ translates $a$ by $\pm A/2$, as follows by
commuting $a$ through $\exp[\pm A(a^\dagger-a)/2]$. The mean remains
zero. Only the $Q_0$ variance increases, by $\Delta$. It stays at most
one while the other variance is at least one. Thus $g=\delta$ exactly.

For a purification $\Psi$ of $\rho$, the norm of $(N+1)\Psi$ is at most
$\sqrt{1+8D^2}$ and $\|Q_0\Psi\|\le1$. On a displaced branch the
corresponding first norm is bounded by
$$
 \sqrt{1+8D^2}+A/2+A^2/4\le 3/2+A^2/2,
$$
using $A/2\le1/4+A^2/4$. By concavity at power $p/2$ applied to
$(N+1)^2$, the branch moment in (1) is at most
$(3/2+A^2/2)^p\le3+A^{2p}$, by convexity with weights $3/4,1/4$
on $2,2A^2$. The unchanged branch moment is below 3. Consequently
the mixture obeys (1) since
$3+\epsilon A^{2p}=3+M/4\le M$ for the choice in (3).
Here $0<\epsilon\le\Delta\le1/16$.

With probability $(1-\epsilon)^n$ no displacement occurs in any trial.
Conditional on this event the full state at the receiver equals the
tie output. Hence the miss probability is at least
$(1-\epsilon)^n(1-\alpha)$, proving the second term of (3).
If only the mean energy is bounded, take $\epsilon$ arbitrarily small.
The T mean number is at most $2D^2+\Delta/4<1/16$ and all other means
are smaller than $1/16$ too. This proves part 3, including the case
$\ell=u=1$. The conclusion concerns uniform guarantees over states,
not pointwise convergence for a fixed source.

## 6. A matching homodyne test

### Moment transfer

In a centered input let $X$ denote the centered outcome of any $Q_\theta$.
We first prove
$$
 {\mathbb E}|X|^{2p}\le5^p M,\qquad {\mathbb E}X^2\le5M^{1/p}.       \tag{8}
$$
On finite number vectors the expansion of $Q_\theta^2$ consists of
phase multiples of $a^2,a^{\dagger2}$ and $2N+1$. Their norms on a
vector $\psi$ are bounded respectively by $1,\sqrt2,2$ times
$\|(N+1)\psi\|$, by their number-basis coefficients. Since
$1+\sqrt2+2<5$, truncating in number and using closedness of
$Q_\theta^2$ gives the positive form inequality
$Q_\theta^4\le25(N+1)^2$ on the form domain of the right-hand side.

For clarity, for $0<q<1$ positive form order implies the same order at
power $q$. In fact $(t+B)^{-1}$ reverses order for $t>0$, since its
quadratic form on $x$ is the supremum over form-domain vectors $y$ of
$2{\rm Re}\langle x,y\rangle-t\|y\|^2-\|B^{1/2}y\|^2$ by completing
the square. Integrate $I-t(t+B)^{-1}$ with weight $t^{q-1}$ on
$(0,\infty)$ to obtain a positive constant times $B^q$ by spectral
calculus and the substitution $t=\lambda w$ for eigenvalue parameter
$\lambda>0$. The scalar integral converges, and nonnegative integrands
allow extended forms. Apply this at $q=p/2$ (identity at $p=2$) and
take expectations. The second assertion in (8) follows by Jensen.

### One measured variance

In each band measure $0,\pi/2,\pi/4$ on separate groups of trials.
Pair successive readings at each angle and use half their squared difference.
In units of the true detector vacuum variance this gives
$$
 W=(\sqrt\tau\,U+\sqrt{1-\tau}\,G)^2,\qquad
 U=(X_1-X_2)/\sqrt2
$$
for independent copies and an independent standard normal. The mean
is the desired output variance. By convexity and (8),
$\mathbb E|U|^{2p}\le10^p M$ and
$\mathbb E U^2\le5M^{1/p}$. Decompose
$$
 W-\mathbb EW=\tau(U^2-\mathbb EU^2)+Z,\qquad
 Z=2\sqrt{\tau(1-\tau)}UG+(1-\tau)(G^2-1).
$$
The centered $Z$ has variance at most $2+20uM^{1/p}$ by the second,
third and fourth Gaussian moments $1,0,3$ (integration by parts).
The split avoids charging the detector vacuum fluctuations the
heavy-tail cost of the source.

Take a block of $m$ pairs. For iid $Y_i=U_i^2$ and an independent copy
$Y'_i$, Jensen bounds
$\mathbb E|\sum(Y_i-\mathbb EY_i)|^p$ by
$\mathbb E|\sum(Y_i-Y'_i)|^p$. Each difference is symmetric, so insert
independent random signs. Conditional on the differences, the signed
sum's $p$-moment is bounded by its second moment to power $p/2$,
at most $\sum|Y_i-Y'_i|^p$ by subadditivity. Averaging gives at most
$m\,20^p M$. Thus the probability that the first term's block average
exceeds $h/32$ in modulus is at most
$$
 \frac{640^p M}{m^{p-1}\Delta^p}\le1/16
$$
by Markov and $\tau\le u$. For the $Z$ average Chebyshev gives at most
$1024(2+20uM^{1/p})/(mh^2)\le1/16$ at the same tolerance.
A block therefore has error at most $h/16$ except with probability
at most $1/8$.

Use the median of $K$ independent block averages. Its failure probability
is at most $2^K(1/8)^{K/2}=2^{-K/2}$ by a union bound over bad
majorities. For vacuum use the same pairing and blocks, one phase per
band. Here $W=G^2$ so the tolerance $h/32$ alone works by the same
Chebyshev bound. The six signal and two vacuum estimates all satisfy
their respective bounds except with probability at most $\alpha$.
Correlations between bands do not affect this union bound.

### Phase minimization and decision in raw detector units

For each band, use the three raw signal variance estimates $A,B,C$ in
the angle order above to form
$$
 \widehat V=\begin{pmatrix}
 A&C-(A+B)/2\\ C-(A+B)/2&B
 \end{pmatrix}.
$$
This is the covariance reconstruction because
$Q_\theta=Q_0\cos\theta+Q_{\pi/2}\sin\theta$ and the cross entry is the
symmetrized covariance. The minimum is the least eigenvalue by the
Rayleigh principle. In true vacuum units the maximum absolute row sum
of the error is at most $3h/16$, so every unit quadratic form and hence
the minimum has error at most $3h/16$. The same follows directly from
$2|xy|\le x^2+y^2$.

Let $F$ be the raw median vacuum estimate for the band. Use
$$
 \widehat z^+=\max\{0,1-\lambda_{\min}(\widehat V)/F\}.
$$
If either $F\le0$, do not reject. Additive offsets cancel on pairing and
the fixed squared gain divides out. On the good event write $F$ in
true units as $1+e$, $|e|\le h/32$, and write the estimated minimum in
those units as $1-z+b$, $|b|\le3h/16$. For $z\ge0$ use $0\le1-z\le1$
and contraction of positive part. For $z<0$ use
$(z+e-b)^+\le |e|+|b|$. Both give
$$
 |\widehat z^+-z^+|\le (h/32+3h/16)/(1-h/32)\le7h/31 .
$$
Reject $H_0$ exactly when $k\widehat z_R^+-\widehat z_T^+>h/2$
with positive references. The score error is at most $14h/31<h/2$,
so (5) proves both error guarantees.

Finally, $2uM^{1/p}\le1+u^2M^{2/p}$ and
$M^{2/p}/\Delta^2\le(M/\Delta^p)^{1/(p-1)}$ for $1<p\le2$.
This reduces (4) to the order in (2). Conversely,
$-\log(1-x)\le x/(1-x)$ for $0<x<1$ and both numerators in (3) are
comparable to $\log(1/\alpha)$ on the specified range (their ratios
extend continuously to 1 at zero and stay positive). This gives the
matching lower order.

## 7. Scale check and limitations

Use **$4\times10^{-10}$ dB as an illustrative scale** from the axis of
Fig. 2(b), not a digitized peak or measured effect. For that depth
against a vacuum-level detuned reference, set
$\delta_0=1-10^{-4\cdot10^{-11}}$. Then
$9.2103\cdot10^{-11}<\delta_0<9.2104\cdot10^{-11}$.
The hypothesis class still allows nonvacuum detuned modes and ties.

* Even with $\ell=u=1$ and $D=\delta=\delta_0$, the first term in (3)
  at $\alpha=0.05$ exceeds **$9.78\cdot10^{20}$ pairs**. At known
  10% efficiency it exceeds $9.78\cdot10^{22}$. These are worst-case
  requirements for a uniform test, not shot forecasts for a specified
  Hubbard state. The lower pair has T at the vacuum variance in the
  alternative and tied with R in the null.
* For a different prior $D=10^{-6}$ and the same gap, $k=0.99995$
  falls on the indistinguishable side while $k=0.99996$ falls on the
  identifiable side. The ratio describes independent interval
  uncertainty. A shared unknown loss has different implications.
* With known efficiency and $p=3/2$ the rare-pulse term scales as
  $M^2/\delta^3$. With $p=2$ the rate becomes proportional to
  $\max\{u^{-2},M\}/\delta^2$ at fixed confidence and known loss.

The verifier brackets logarithms using
$\log x=2\sum_{j\ge0} t^{2j+1}/(2j+1)$ for $t=(x-1)/(x+1)$,
obtained by integrating a geometric series. For $0<t<1$ the tail from
$j=J$ is at most $2t^{2J+1}/[(2J+1)(1-t^2)]$. It uses
$x-x^2/2\le1-e^{-x}\le x$ for $x\ge0$ and the log bound above.
It independently checks low-photon channels, scalar inequalities and
finite examples. The general operator and probability arguments are
proved here by hand.

### Open gaps

No sample was driven, no linear spectrum or homodyne record obtained,
and no bulk emission or finite-band covariance inferred. Applying the
test requires a material, actual spectroscopy, repeatable mode and
phase selection, vacuum controls and independent justification of the
loss, tail and deficit bounds. Phase drift, excess noise, spectral
leakage, selection using the same trials and temporal dependence are
outside the model. The hard states obey quantum mechanics but are not
asserted to be outputs of the particular driven material. A tighter
microscopic source model or additional calibration could lower the cost.
The experimental question on PC-14197 remains open.
