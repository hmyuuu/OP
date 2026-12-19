# Restrictions on genuinely periodic Einstein–Vlasov stars

**PC-90297 · Partial result.** I do not settle existence in the full classical class of [proposal 2870](https://github.com/OpenRSI-Foundation/physics-commons/issues/2870). I exclude several classes of distributions and derive bounds on the compactness and size of any pulsation. In particular, a pulsating star would have to break radial momentum reflection symmetry even in its local rest frame somewhere.

Consider classical, spherically symmetric solutions in four dimensions with zero cosmological constant and $G=c=1$. The particles are neutral with unit rest mass and nonnegative distribution $f$. Use the metric

```math
 ds^2=-e^{2\mu(t,r)}dt^2+e^{2\lambda(t,r)}dr^2+r^2d\Omega_{\mathbb S^2}^2,\qquad
 e^{-2\lambda}=1-2m(t,r)/r.
```

Assume a regular centre with $m(t,0)=0$, $\mu,\lambda\to0$ at spatial infinity, $`1-2m/r\ge\delta>0`$, and exact periodicity of $f,\mu,\lambda$ with period $`T>0`$ for all real $t$. Allow static solutions for comparison. Write $`M=m(t,\infty)>0`$ for the ADM mass, $R$ for any uniform spatial support radius, $P$ for any uniform momentum bound in the orthonormal frame, $F=\sup f$, and

```math
 \Omega=\frac{P^2}{1+P^2},\qquad d=\frac1{1+2\Omega},\qquad B=1-d^2.
```

All are finite, $`M,P,F>0`$ and $`0<B<8/9`$. The main conclusions are as follows.

1. **Moving support is necessary in two different phase spaces.** If $m_t\not\equiv0$, in each of the orthonormal and canonical radial momenta there is a time interval with the following property. On **every** open subinterval, the distribution snapshots span an infinite-dimensional space of functions on phase space. In each representation some open phase region is empty for an open interval of phases and populated at other phases. This excludes weakly time-analytic distributions. It also obstructs convergent expansions **in amplitude** with finite time harmonics at each order, even without a uniform harmonic growth bound. Section 2 gives the precise quantifiers.
2. **Two exclusions allowing moving support.** Section 2.4 excludes carrying one fixed profile by a common radial relabelling and polynomial changes of the radial momentum, including the scaling and shift familiar from Newtonian Kurth solutions. Section 2.5 excludes local radial reflection symmetry throughout a pulsating star in a frame that may vary in space and time. It permits different radial and tangential pressures. Either hypothesis suffices for rigidity.
3. **A mass-by-mass bound.** Let $R_a(t)$ be the smallest radius containing Hawking mass $a$, $`0<a\le M`$. For the outer edge,

```math
 \frac{2M}{R}\ \le\ \frac1T\int_0^T\frac{2M}{R_M(t)}\,dt\ <\ B .
```

There is a weighted version at every $a$, an explicit period restriction on instantaneous excursions above $B$, and an exact identity with nonnegative remainders.
4. **Quantitative gap and sharp exponent.** If $x=2M/R\ge B/2$, then for an explicit $`c(P)>0`$,

```math
 B-x\ \ge\ c(P)\min\{1,(F R^2)^{-2/5}\}
 +\frac{1+\Omega}{2 L M T}
 \int_0^T\!\!\int_0^R
 \frac{1-z}{z^5}\frac{m_t^2}{m_r}\,dr\,dt ,
 \quad z=\sqrt{1-2m/r},\quad L=\frac{1+\Omega}{d(1+d)^2}.
 \tag{1}
```

The quotient is zero in vacuum. The second term is strictly positive for every genuine pulsation. For each fixed $`P>0`$ I construct classical **static** massive Einstein–Vlasov shells with $FR^2\to\infty$ and $B-x$ of order $(FR^2)^{-2/5}$. Thus the limiting constant and the exponent are sharp in the class **allowing** static solutions. Sharpness for genuine pulsations remains open.

## 1. Equations and source comparison

I use the equations in [Rein, §2.3, (2.22)–(2.25) and (2.33)–(2.37)](https://arxiv.org/abs/2305.02098). The proof needs classical characteristic flow and the indicated first derivatives of the matter moments, with the angular Einstein equation in classical or divergence form. For example $C^1$ phase density and $C^2$ metric suffice. Work at $`r>0`$, with all centre limits taken by regularity. Put

```math
 E=\sqrt{1+w^2+\ell/r^2},\quad q=z^2=e^{-2\lambda},\quad
 A=e^{\mu+\lambda},\quad C=e^{\mu-\lambda}=Aq .
```

Here $w$ is the radial component of $v$, $\ell=r^2(|v|^2-w^2)$ and $`dv=\pi r^{-2}dw\,d\ell`$ after angular integration. Define

```math
 (h,J,k,k_T)=4\pi r^2\int
 \left(E,w,\frac{w^2}{E},\frac{\ell}{2r^2 E}\right)f\,dv.
```

Thus $k_T$ uses one tangential pressure. The equations used below are

```math
 \begin{split}
 m_r=h,\quad &m_t=-CJ,\quad
 \lambda_t=-AJ/r,\quad \mu_r=(m/r+k)/(rq),\quad
 A_r/A=(h+k)/(rq),\\
 q[\mu_{rr}+(\mu_r-\lambda_r)(\mu_r+1/r)]
 &-e^{-2\mu}[\lambda_{tt}+\lambda_t(\lambda_t-\mu_t)]=2k_T/r^2,\\
 \dot r=Cw/E,\qquad
 \dot w&=-\lambda_t w+C\left(\frac{\ell}{r^3 E}-\mu_r E\right),
 \qquad \dot\ell=0,\qquad \dot f=0 .
 \end{split} \tag{2}
```

In particular $M$ is constant, $A=1$ in the outer vacuum region and $`0<A\le1`$. By Cauchy–Schwarz and the velocity cap,

```math
 J^2\le hk,\qquad k+2k_T\le\Omega h,\qquad |J|\le\sqrt\Omega\,h.
 \tag{3}
```

[Andréasson and Rein](https://doi.org/10.1088/0264-9381/23/11/001) report numerical evidence of oscillation. [Rein, §§4.3 and 8](https://arxiv.org/abs/2305.02098) discusses the gap between the spectral problem and nonlinear dynamics. [Hadžić, Rein and Straub, §§1, 3 and 6](https://doi.org/10.1007/s00205-021-01734-4) distinguish Eulerian and moving descriptions of Newtonian linear pulsations and discuss the nonlinear Newtonian Kurth example. The support argument here concerns the exact relativistic transport equation. It makes no claim against their linear modes.

For compactness, [Andréasson's static theorem](https://arxiv.org/abs/gr-qc/0702137) gives the same $B$ as a **pointwise** bound for static matter obeying the pressure inequality. The integrated virial identity at a fixed exterior radius before taking any deficit is already [Calogero, Calvo, Sánchez and Soler, (47)](https://arxiv.org/abs/0912.3240). Below I keep the local flux through moving mass levels, extract a positive geometric and kinetic remainder, and quantify the effect of the phase density cap. The comparison shells in §5 address the finite- $P$ rate. I do not claim priority for the underlying virial relation, the static constant or the thin-shell idea.

## 2. Restrictions on the distribution

Support means the closure of the positive set, relative to $`r>0,\ \ell>0`$ and unrestricted radial momentum. This loses no open matter region by continuity. A fixed support on a time interval means equality as sets at every time there. A fixed enclosing box alone gives no such equality.

**Flow observation.** On an open interval of fixed support $S$, every frozen characteristic field has local flow preserving $S$ in both directions. Indeed the true time-dependent flow from $s$ to $s+\eta$ maps support onto support locally, by transport and the local inverse flow. Iterate this *same* map $n$ times with $\eta=u/n$. On compact neighbourhoods away from $r=0$ its one-step expansion is $I+\eta X_s+o(|\eta|)$ uniformly, where $X_s$ is the field at $s$. The error after $n$ steps tends to zero by the Lipschitz estimate for Euler steps (the sum of the local errors is multiplied by at most $e^{K|u|}$ for a local Lipschitz constant $K$). Use small $|u|$ and closedness of $S$. This works also for negative $u$. Multiplying by a positive smooth function only changes the flow parameter. Differences of two preserving fields also preserve $S$, by the same argument with the composition of a forward and a backward step.

### 2.1 Orthonormal radial momentum

Freeze (2) at two times $`s_1,s_2`$ of the interval and divide each field by $C$. Their difference is vertical in $w$, with coefficient

```math
 -\Delta(\lambda_t/C)\,w-\Delta\mu_r\, E,
```

where $\Delta$ subtracts the two frozen values. At a radius occupied at some time of this interval choose $`\ell>0`$ so the $w$ fibre contains an interval. Its two distinct extrema belong to the compact fibre and must both be zeros of the coefficient, by preservation in both directions. Since $w/E$ is strictly increasing in $w$, both differences vanish. At a radius unoccupied throughout, $h=J=k=0$ and (2) yields the same conclusion. Hence on this interval both $\mu_r$ and $\lambda_t/C$ are time independent. Normalization gives time independence of $\mu$, and

```math
 \partial_t e^\lambda=e^\mu(\lambda_t/C)
```

is constant in time there. On a full period this forces $\lambda_t=0$.

### 2.2 Canonical radial momentum

Write $p=e^\lambda w$ and $\tilde f(t,r,p,\ell)=f(t,r,e^{-\lambda}p,\ell)$. This change depends on time, so the previous proof alone would not suffice. Direct differentiation in (2) gives Hamilton's equations in $(r,p)$ with Hamiltonian

```math
 H=e^\mu\sqrt{1+\ell/r^2+q p^2}.
```

Suppose the support in these variables is fixed on an open time interval. Fix any two times there, labelled 0 and 1, and set

```math
 H_i^2=U_i(1+\ell/r^2)+W_i p^2,\quad
 U_i=e^{2\mu_i},\quad W_i=U_i q_i,\quad
 D=W_1/W_0,\quad N=U_1-DU_0 .
```

The frozen flows for $H_i^2$ preserve the same set, since they rescale the Hamiltonian fields by $`2H_i>0`$.

Suppose $D'\ne0$ on a maximal open radial interval $I$. Its right endpoint is finite since $D=1$ in the common exterior. At each $r_0\in I$ some time has matter there. Otherwise $m$ is constant there in time, $h=k=0$ there, and $`W_i'/W_i=2\mu_i'+q_i'/q_i`$ is the same at the two times, contrary to $D'\ne0$.

Choose a sign of $p$ and an open interval of $\ell$ with positive density at $r_0$ at a momentum of that sign, bounded away from zero. For nearby $r$ and these $\ell$ (shrinking the intervals as needed), let $`p_*(r,\ell)`$ be the signed endpoint farthest from zero of that sign in the common fibre. Then

```math
 H_i^2(r,p_*(r,\ell),\ell)=K_i(\ell)
```

is independent of $r$ locally for each $i$. To see this, the radial speed for the frozen squared Hamiltonian is $2W_i p$. On the chosen branch away from zero we can flow between nearby radii in either direction. The map in $p^2$ is affine with strictly positive slope $`W_i(r_{\rm start})/W_i(r_{\rm end})`$ by conservation of $H_i^2$. It sends the farthest endpoint to the farthest endpoint, since a farther point would flow back to a farther point. The compact momentum bound and the uniform lower bound on the endpoint magnitude ensure these local transfers are defined. This proof requires no boundary smoothness.

Consequently

```math
 K_1(\ell)=D K_0(\ell)+N+(N/r^2)\ell.
```

Differentiating in $r$ determines $K_0(\ell)=a+b\ell$ locally with $a=-N'/D'$ and $b=-(N/r^2)'/D'$. The coefficients are constant on the neighbourhood since $K_0$ is independent of $r$ on an open $\ell$ interval. Their formulas are independent of which interval or sign was chosen. They are thus locally constant on $I$, hence constant there. So too are $\alpha=Da+N$ and $\beta=Db+N/r^2$. In particular

```math
 (a-br^2)D=\alpha-\beta r^2.
```

The case $a=b=0$ is impossible by positivity of $K_0$. If the two affine polynomials in $r^2$ are proportional, continuity makes $D$ constant. Otherwise $a-br^2$ has no zero in $I$, and

```math
 D'=\frac{2r(b\alpha-a\beta)}{(a-br^2)^2}
```

cannot tend to zero at the finite positive right endpoint. This contradicts continuity of $D'$ and maximality. Thus $D'=0$ everywhere, $D=1$ by the exterior, and $`W_1=W_0`$. At any occupied radius repeat the endpoint argument. The local constancy in $r$ of $`K_1(\ell)-K_0(\ell)=N(1+\ell/r^2)`$ for an open interval of $\ell$ gives $N'=0$ and $(N/r^2)'=0$ there, hence $N=0$. At permanently empty radii $`q_1=q_0`$ by (2), which also gives $N=0$. Both metric functions are therefore fixed on the time interval.

### 2.3 Consequences for oscillations and perturbation series

In either representation, if the times having a neighbourhood of fixed support were dense, the metric would be static. In the canonical case this follows from continuity of the metric derivatives. In the orthonormal case both $`\partial_t\mu_r`$ and $`\partial_t(\lambda_t/C)`$ vanish on that dense set, hence everywhere by (2) and the $C^1$ moments. Use normalization and periodicity as in §2.1. Thus for a genuine pulsation there is an open time interval containing **no** open subinterval of fixed support, in each representation separately.

On any open subinterval with finite-dimensional span of the distribution snapshots, choose a smaller open interval with the least possible span dimension. Every open subinterval of the latter has the same span. If an open phase ball misses the support at one time, any smaller ball compactly contained in it misses the support for nearby times by local transport (use compact closure away from $r=0,\ell=0$). Vanishing on the smaller ball is linear in the snapshot, hence holds throughout the minimal interval. This yields fixed support there, proving the infinite-dimensional assertion.

In particular, different supports supply a product of an open time arc and an open phase ball where the distribution vanishes, with positive density somewhere in that ball at another time. Pairing with a nonnegative smooth bump positive on the ball and zero outside gives a nonzero time trace vanishing on an arc. Thus even analyticity in time after testing against all smooth compactly supported phase functions is impossible. This does not assume analyticity in space or momentum.

**Amplitude obstruction.** Rescale time to phase $\theta=t/T$ modulo 1. Suppose on a nondegenerate connected amplitude interval containing zero a family in either one of the two fixed representations has a power series about amplitude zero converging throughout the interval in distributions of $(\theta,r,w,\ell)$ or $(\theta,r,p,\ell)$. Suppose each coefficient after testing in phase space is real analytic in $\theta$, for instance a finite trigonometric polynomial of any degree depending on the order. Then at most countably many amplitudes can give genuine pulsations. If $m$ in scaled time is pointwise continuous in amplitude, **none** can.

Indeed take countably many product bumps as above from a rational basis of balls and time arcs, strictly positive in each product interior. For each bump the pairing is a scalar analytic function in the interior of the amplitude interval. Any included endpoints may be added to the countable exceptional set. If identically zero, the nonnegative solutions vanish on this product for all amplitudes. Testing the series with the spatial bump and arbitrary time tests inside the arc shows every coefficient of the spatial pairing vanishes on the arc, hence everywhere in phase time by analyticity. Convergence now gives zero spatial pairing at all phases for every amplitude. Such a bump cannot witness a support change. Each remaining bump has only isolated interior amplitude zeros, a countable set. Every genuine pulsation has a witnessing bump, proving the claim. Under continuity, inequality of two mass values persists on an open amplitude interval, impossible. The argument also applies to a one-sided family with a convergent power series at zero.

This excludes a direct convergent Eulerian harmonic expansion of the indicated kind. The argument does not address general moving variables or nonanalytic dependence on amplitude.

### 2.4 A moving-profile obstruction, including Kurth-type scalings

There is a separate obstruction even if the phase support is allowed to move. Compare the scaling in [Hadžić, Rein and Straub, §6.1](https://arxiv.org/abs/2102.11672) and the Newtonian transformation problem studied by [Kunze](https://doi.org/10.3934/krm.2021028).

**Proposition.** Let $r=S(t,s)$ be any $C^1$ radial relabelling, an increasing diffeomorphism of $(0,\infty)$ for each time, independent of momentum. Suppose

```math
 w=\mathcal P(t,s,\ell,u),\qquad
 f(t,S(t,s),\mathcal P(t,s,\ell,u),\ell)=F_0(s,u,\ell)
```

with $F_0$ independent of time. Here $\mathcal P$ is polynomial in $u$ of bounded degree with $C^1$ coefficients depending arbitrarily on $(t,s,\ell)$ and is an increasing diffeomorphism of the line with $`\mathcal P_u>0`$. Then $f$ and the metric are static. The same holds if $\mathcal P$ specifies canonical $p$ instead of $w$, since conversion multiplies by a positive coefficient. This proof needs no periodicity. It includes affine changes such as $r=b(t)s$, $w=u/b(t)+\dot b(t)s$ for smooth positive $b$, with **any** classical reference profile. It does not cover general phase-space diffeomorphisms mixing the radial position with momentum.

**Proof.** Put $\nu=w/\sqrt{1+\ell/r^2}$ and

```math
 G_\ell(t,r)=\frac{\ell}{r(r^2+\ell)}-\mu_r(t,r).
```

Equation (2) gives

```math
 \dot r=C\nu/\sqrt{1+\nu^2},\qquad
 \dot\nu=-\lambda_t\nu+C G_\ell\sqrt{1+\nu^2}.
```

Write $\nu=N(t,s,\ell,u)$, another increasing polynomial, and $Q=1+N^2$. In variables $(s,u)$ at fixed $\ell$, the characteristic field is $X+Z/\sqrt Q$ where, evaluating physical coefficients at $(t,S(t,s))$,

```math
 \begin{aligned}
 D&=-S_t/S_s,\qquad V=CN/S_s,\\
 X&=\left(D,\frac{-\lambda_t N-N_t-N_s D}{N_u}\right),\\
 Z&=\left(V,\frac{C G_\ell Q-N_s V}{N_u}\right).
 \end{aligned}
```

For every pair $(s,\ell)$ for which $F_0(s,\cdot,\ell)$ is nonzero there is an open $u$ interval on which $`(F_0)_u\ne0`$, by $C^1$ regularity and compact momentum support. Call such pairs occupied. At any two times 1 and 2 the two fields are both orthogonal to the same nonzero gradient of $F_0$ on this interval. Their determinant is zero there.

We give the algebraic detail needed to use this identity. For a nonconstant polynomial $N$, $1+N^2$ is not a square in the real rational functions of $u$. A rational square root would be polynomial by cancellation of coprime factors, and its difference and sum with $N$ would have product one. If $`Q_1Q_2`$ is also not a square, then

```math
 1,\quad 1/\sqrt{Q_1},\quad 1/\sqrt{Q_2},\quad 1/\sqrt{Q_1Q_2}
```

are linearly independent over rational functions, even as identities on an open interval. Otherwise grouping terms would express $`\sqrt{Q_2}=a+b\sqrt{Q_1}`$ with rational $a,b$ (or give a relation for $\sqrt{Q_1}$ alone). Squaring forces $ab=0$, contradicting one of the three nonsquare properties. Since $X,Z$ have rational entries in $u$, the determinant identity therefore implies

```math
 \det(X_1,Z_2)=0 \quad\text{identically in }u
 \quad\text{if }Q_1Q_2\text{ is not a square}. \tag{A}
```

We also need a finiteness fact. In a collection of increasing polynomials of bounded degree such that every pair has $`Q_1Q_2`$ square, there is at most one polynomial of each degree. For equal degrees the positive square root $`P_0=\sqrt{Q_1Q_2}`$ is a polynomial, and $`P_0-N_1 N_2`$ is bounded at positive infinity by rationalizing it to

```math
 \frac{1+N_1^2+N_2^2}{P_0+N_1N_2}.
```

Thus it is constant $c$, with $c\ge1$ by evaluating at the root of $N_1$. Squaring gives

```math
 N_1^2-2cN_1N_2+N_2^2=c^2-1 .
```

If $`c>1`$ the left side factors into two independent linear combinations of $`N_1,N_2`$ with constant nonzero product, forcing both polynomials constant. Thus $c=1$ and $`N_1=N_2`$. In particular a continuous path with all such pairwise products square is constant.

Suppose some occupied label $s$ has $S_t\ne0$ at a time. Choose an occupied $`\ell>0`$ with $G_\ell\ne0$ then, possible because the occupied pairs form an open set and $G_\ell$ is strictly increasing in $\ell$ at fixed $t,r$. Take a product neighbourhood in $(t,s,\ell)$ on which both nonvanishing conditions and occupation persist. Compare any two times in it. If $`Q_1Q_2`$ is not a square, evaluate (A) at the real root of $N_2$. There $V_2=0$ and

```math
 \det(X_1,Z_2)=D_1 C_2 G_{\ell,2}/(N_2)_u\ne0 ,
```

a contradiction. Thus $N$ is independent of time throughout this neighbourhood by the finiteness fact.

We can now use $(s,\nu)$ as reference coordinates there, with a time-independent profile. At any two times the corresponding fields

```math
 \left(D+\frac{C\nu}{S_s\sqrt{1+\nu^2}},
       -\lambda_t\nu+C G_\ell\sqrt{1+\nu^2}\right)
```

have zero determinant on an open $\nu$ interval, hence everywhere in $\nu$ by real analyticity of the fields. At $\nu=0$ this implies

```math
 D_1 C_2 G_\ell(t_2,S_2)=D_2 C_1 G_\ell(t_1,S_1)
```

for an open interval of $\ell$, with $`S_i=S(t_i,s)`$. The coefficients $`D_i C_j`$ are nonzero and independent of $\ell$. The rational functions in $\ell$ have genuine simple poles at $-S_2^2$ and $-S_1^2$ respectively. Equality on an interval forces the poles to coincide, so $`S_1=S_2`$, contradicting $S_t\ne0$. Every occupied label therefore has fixed radius.

Finally at an occupied pair either $N$ is constant in time, giving a fixed distribution in $w$ at that $(r,\ell)$, or for each time 1 some time 2 has $`Q_1Q_2`$ nonsquare. Indeed if every product with $Q_1$ were square, every pairwise product would be square by multiplication and division by $Q_1^2$, so the path would be constant. In the second case $D_1=0$ and $V_2$ is not identically zero, so (A) implies $`N_t+\lambda_t N=0`$ at time 1. Hence $e^\lambda N$ is time independent at this fixed radius, giving a fixed distribution in $p$.

At each occupied radius the reference $s$ is unique at every time, and unoccupied radii remain empty. For any two times the difference of $h$ at a fixed $r$ has the weak sign of the difference of $q$. Indeed each $\ell$ slice fixed in $w$ contributes equal amounts. For one fixed in $p$ the contribution per $d\ell$ is

```math
 4\pi^2\int \sqrt q\,\sqrt{1+\ell/r^2+qp^2}\ \tilde f(r,p,\ell)\,dp ,
```

nondecreasing in $q$. Thus $`\partial_r(m_1-m_2)^2=2(m_1-m_2)(h_1-h_2)\le0`$ since $q=1-2m/r$. The difference starts at zero at the centre and must vanish. Now $\lambda$ is fixed, so both types of slices are fixed in $w$. Continuity covers $\ell=0$ and the centre. The remaining constraint and normalization fix $\mu$. This proves the proposition.

### 2.5 No pulsation with reflection symmetry in a local rest frame

**Proposition.** Suppose at each matter event there is a radial Lorentz frame in which the distribution is even in the radial momentum, with the same frame for all angular momenta at that event. Then $m_t=0$. No specified dependence on energy, spatial profile or momentum magnitude in that frame is required. In particular this excludes genuine pulsations with isotropic distributions in their moving local rest frames. Vanishing first moment in the rest frame alone would be much weaker than the reflection hypothesis.

For context, [Ehlers, Geren and Sachs](https://doi.org/10.1063/1.1664720) study local momentum **isotropy** for Einstein–Liouville matter. Here the symmetry hypothesis is only radial reflection. The proof uses spherical symmetry, the strictly positive rest mass, and an argument at the boundary of a confined star.

**Proof.** Use a radial orthonormal frame and its boost

```math
 D=e^{-\mu}\partial_t,\quad B_0=z\partial_r,\qquad
 U=cD+s B_0,\quad V=sD+c B_0,\qquad
 c=\cosh\beta,\quad s=\sinh\beta.
```

Write $u=Ur=zs,\ v=Vr=zc$ in this section. Thus $v^2-u^2=q$ and $`v>0`$. A bar on $h,J,k,k_T$ denotes the same moment in the boosted frame, using $\bar E=cE-sw$, $\bar w=cw-sE$. Since $dw/E=d\bar w/\bar E$, the moment formulas give

```math
 \bar h=c^2h-2csJ+s^2k,\quad
 \bar k=s^2h-2csJ+c^2k,\quad
 \bar J=(c^2+s^2)J-cs(h+k),\quad \bar k_T=k_T.
```

Reflection gives $\bar J=0$. In matter this determines $\beta$ uniquely by $\tanh(2\beta)=2J/(h+k)$. The absolute value of the right side is less than one by (3) and $`k<h`$. Thus $\beta$ is $C^1$ on the open matter set. Moreover $|\beta|\le\mathrm{arsinh} P$ since at fixed $\ell$ the rapidity $y=\mathrm{arsinh}(w/\sqrt{1+\ell/r^2})$ is reflected about $\beta$ and both reflected momenta obey the same cap.

Introduce

```math
 a_0=z\mu_r,\quad b_0=e^{-\mu}\lambda_t,\qquad
 a=U\beta+c a_0+s b_0,\quad b=V\beta+s a_0+c b_0 .
```

Equation (2) gives the following frame identities.

```math
 \begin{aligned}
 [U,V]&=aU-bV,\\
 Uu&=av-m/r^2-\bar k/r, & Vv&=bu+m/r^2-\bar h/r,\\
 Vu&=bv, & Uv&=au,\\
 Ub-Va-a^2+b^2&=2m/r^3-(\bar h-\bar k+2k_T)/r^2 .
 \end{aligned} \tag{B}
```

Here are details for the geometric terms. The bracket follows from $`[D,B_0]=a_0D-b_0B_0`$. Define the one-form $\omega$ by $`\omega(D)=a_0,\ \omega(B_0)=b_0`$. The symmetric bilinear form obtained by subtracting the frame derivatives from second derivatives of $r$ has entries

```math
 \begin{pmatrix} D(Dr)-a_0 B_0 r & D(B_0r)-a_0 Dr\\
 B_0(Dr)-b_0 B_0r & B_0(B_0r)-b_0 Dr \end{pmatrix}
 =
 \begin{pmatrix}
 -m/r^2-k/r & J/r\\ J/r & m/r^2-h/r
 \end{pmatrix}.
```

Indeed $Dr=0$, $B_0 r=z$. Applying the boost to both slots, the product rule adds $U\beta,V\beta$ to the respective connection coefficients, giving the middle two lines of (B) by $\bar J=0$. Finally $(\omega+d\beta)(U)=a$, $(\omega+d\beta)(V)=b$, so the last left side is $`d(\omega+d\beta)(U,V)=d\omega(D,B_0)=Db_0-B_0a_0-a_0^2+b_0^2`$. Insert the angular equation in (2), using $`q(\mu_r-\lambda_r)/r=2m/r^3+(k-h)/r^2`$ and $\bar h-\bar k=h-k$.

For clarity about regularity, first derivatives of continuous $a,b$ in this argument can be interpreted weakly until they are shown continuous on the region of interest. Such derivatives act on compactly supported $C^1$ tests by integration by parts. Multiplication by $C^1$ functions and the product rule are valid there. The bracket on a $C^1$ scalar and $d^2\beta=0$ follow by commuting mixed derivatives weakly, or by local smooth approximation in $C^1$.

**The transport constraint.** Put $\xi=y-\beta$, $Z=\bar w^2=(1+\ell/r^2)\sinh^2\xi$, and $`\gamma_\ell=\ell/[r(r^2+\ell)]`$. Multiplying the characteristic field by $e^{-\mu}\cosh y$ and using the rapidity equation from §2.4 gives, in $(t,r,\xi,\ell)$,

```math
 \cosh\xi\,U+\sinh\xi\, V+
 \big[(\gamma_\ell v-a)\cosh\xi+(\gamma_\ell u-b)\sinh\xi\big]\partial_\xi .
```

By evenness the distribution can be written as $\psi(t,r,Z,\ell)$ for $`Z>0`$. Taking even and odd parts of transport separately and using $`\tanh\xi\,\partial_\xi Z=2Z`$ and $`\coth\xi\,\partial_\xi Z=2(Z+1+\ell/r^2)`$ yields

```math
 U\psi-2bZ\psi_Z=0,\quad
 V\psi+2(D_\ell-a Z)\psi_Z=0,\quad
 D_\ell=\ell v/r^3-a(1+\ell/r^2).
 \tag{C}
```

Here $U,V$ act at fixed $Z$ and the terms from differentiating $1+\ell/r^2$ have been included.

At each matter event there is an open rectangle of positive $Z,\ell$ with $\psi_Z\ne0$, by compact momentum support, nonzero density and $C^1$ regularity away from $Z=0$. For fixed $\ell$ in that rectangle use two distinct local $C^1$ level graphs $Z_i(t,r)$ by the implicit function theorem. They satisfy

```math
 UZ_i=-2b Z_i,\qquad VZ_i=2D_\ell-2a Z_i .
```

Apply the bracket in (B) to each graph. This gives

```math
 (Vb-Ua)Z_i+UD_\ell+3bD_\ell=0.
```

Subtract and divide by the nonzero $C^1$ difference of the graphs. Then use the constant and linear coefficients in $\ell$ of the remaining equation (two distinct $\ell$ suffice on a common neighbourhood). With $Uv=au$ this gives

```math
 Vb=Ua=-3ab,\qquad b=u/r-au/v .
 \tag{D}
```

**The edge contradiction.** Work in the open region of matter where $u\ne0$. Set $g=a/v$. By (B) and (D),

```math
 Ug=-3bg-g^2u,\qquad Vg=v(g/r-2g^2).
```

For the second equation differentiate $b=u(1/r-g)$ along $V$ and insert $Vu=bv$, $Vb=-3ab$. Both derivatives of $g$ are now continuous. Since the frame is invertible, its coordinate derivatives are continuous and $g$ is $C^1$ there (locally mollify and integrate the continuous derivatives along coordinate segments). Thus $a,b$ are $C^1$ there too. Substituting $a=gv$, $b=u(1/r-g)$ in the curvature in (B), one gets

```math
 \begin{aligned}
 Ub-Va-a^2+b^2
 &=(Uu)(1/r-g)+u(-u/r^2-Ug)-v Vg-g Vv-g^2v^2+b^2\\
 &=-m/r^3-\bar k/r^2+g(\bar h+\bar k)/r .
 \end{aligned}
```

Comparison with (B) proves the local algebraic identity

```math
 \frac{3m}{r}=\bar h-2\bar k+2k_T+rg(\bar h+\bar k).
 \tag{E}
```

Start at any point of this region and follow $V$ outwards, using $r$ as parameter. Then

```math
 \frac{d}{dr}(rg/u^2)=0,\qquad
 \frac{d}{dr}\log|u|=1/r-g .
```

These follow from $Vr=v$, $Vu=bv$ and the equation for $Vg$. Thus $rg$ stays bounded, since $u=z\sinh\beta$ is uniformly bounded. The second equation keeps $|u|$ bounded away from zero along the curve up to its finite outer endpoint, as its initial radius is positive and all matter lies within $R$. The time coordinate also has a finite limit since $dt/dr=e^{\lambda-\mu}\tanh\beta$ is bounded by regularity, periodicity and the metric bounds. If the limiting event were in matter, the frame would extend there with $u\ne0$ and the curve could continue. Hence the limiting event is vacuum. All the barred moments tend to zero by the bounded boost and continuity of the original moments.

On the other hand $Vm=v h-u J=v\bar h+u\bar J=v\bar h$ by (2) and $\bar J=0$, so $dm/dr=\bar h$ along the curve. It starts with $`m>0`$ because the initial density is positive. This contradicts (E) at the outer endpoint. Thus $u=0$ in all matter, implying $\beta=0$, $J=0$ and $m_t=0$ everywhere. In fact (C) then has $b=0$ and forces time independence of the distribution in matter. The conclusion $m_t=0$ already excludes the requested pulsation.

**Local version.** It even suffices that near each event with $J\ne0$ the two branches $\bar w=\pm\sqrt Z$ agree on *some* open rectangle of $`Z,\ell>0`$ with nonzero $Z$ derivative in the frame defined by $\bar J=0$. Agreement is required throughout a spacetime neighbourhood, and the rectangle can vary between neighbourhoods. Indeed (C) and the two graph calculations use only that rectangle. The curve argument stays in $J\ne0$ until the endpoint. The frame is still bounded, since $|2J/(h+k)|\le2\sqrt\Omega/(1+\Omega)$ by (3) and monotonicity of $2\sqrt x/(1+x)$ on $[0,1]$. This bound gives $|\beta|\le\mathrm{arsinh} P$ independently of the reflection assumption.

## 3. A positive remainder at moving mass levels

### 3.1 Two radial identities

Set $I=rJ/q$. Since $A(m+rk)=r^2 C\mu_r$, differentiating and using the angular equation gives

```math
 \partial_r[A(m+rk)]=
 A(2k_T+h+k)+\partial_t(r^2 e^{\lambda-\mu}\lambda_t)
 =A(h+k+2k_T)-\partial_t I .
 \tag{4}
```

Indeed the extra radial term after inserting the angular equation is $`rC(\mu_r+\lambda_r)=A(h+k)`$.

Consider $G(r,m)=rz(1-z)$ with $z=\sqrt{1-2m/r}$. Its partial derivatives are $G_m=2-1/z$ and $`G_r|_m=(1-z)^2/(2z)`$. Thus

```math
 \partial_r(AG)=A\left[h+\frac{(1-z)^2}{2z}+\frac{1-z}{z}k\right].
 \tag{5}
```

Define the functions

```math
 \begin{split}
 H_\Omega(x)&=(1+\Omega)\frac{2\sqrt{1-x}}{1+\sqrt{1-x}}-1,\\
 \mathcal D&=A\left[\Omega h-k-2k_T+
 (1+\Omega)\left(\frac{(1-z)^2}{2z}+\frac{1-z}{z}k\right)\right].
 \end{split}
```

Then $(1+\Omega)G-m=m H_\Omega(2m/r)$ and $\mathcal D\ge0$. Subtraction gives the local balance

```math
 \partial_r\big[A(m H_\Omega(2m/r)-rk)\big]-\partial_t I=\mathcal D .
 \tag{6}
```

This step keeps the momentum flux, which matters at an interior radius.

### 3.2 Integrating through possible vacuum gaps

Let $`R_a(t)=\min\{r:m(t,r)\ge a\}`$ for $`0<a\le M`$. It is periodic, $m(t,R_a)=a$, and

```math
 |\dot R_a|\le \sqrt\Omega\, C(t,R_a)\quad\text{a.e.}
 \tag{7}
```

In fact $`|m_t|\le\sqrt\Omega\, C m_r`$. Along the outward comparison curve of speed $\sqrt\Omega C$, mass cannot decrease. Starting from the first attaining radius this bounds the later first attaining radius from above. The same reasoning works backwards in time. First using $C\le1$ gives Lipschitz continuity with constant $\sqrt\Omega$, then using continuity of $C$ at each differentiability point gives (7). In particular the assertion also holds at $a=M$ and does not invert a zero density.

For any function $b(t,r)$ write $`b_a=b(t,R_a(t))`$ and $`x_a=2a/R_a`$. At differentiability times with $`h_a>0`$, $`\dot R_a=C_a J_a/h_a`$. When $h_a=0$, also $`J_a=k_a=I_a=0`$. Integrate (6) over $`0<r<R_a(t)`$ and a period. The centre terms vanish. By the Leibniz rule the integral of $-\partial_t I$ contributes $`+\dot R_a I_a`$ at the moving boundary after time integration. Thus

```math
 \boxed{\quad
 a\int_0^T A_a H_\Omega(x_a)\,dt
 =
 \int_0^T\!\int_0^{R_a(t)}\mathcal D\,dr\,dt+
 \int_0^T A_a R_a \left(k_a-\frac{J_a^2}{h_a}\right)dt .
 \quad} \tag{8}
```

Here and below zero-density quotients are defined as zero. The last term is nonnegative by (3). The first is strictly positive, since $m$ is continuous and positive just inside $R_a$ and the geometric square is positive there.

For $`0\le x<1`$, writing $z=\sqrt{1-x}$,

```math
 H_\Omega'(x)=-\frac{1+\Omega}{z(1+z)^2},\qquad
 H_\Omega''(x)=-\frac{(1+\Omega)(1+3z)}{2z^3(1+z)^3}.
```

It is strictly decreasing and concave with sole zero $B$. By the tangent-line inequality at the weighted mean,

```math
 \frac{\int_0^T A_a x_a\,dt}{\int_0^T A_a\,dt}< B .
 \tag{9}
```

At $a=M$, $A_M=1$ by exterior normalization and continuity. This gives the outer inequality in the introduction. More generally $A_a$ accounts for the surrounding material. Equation (9) does not assert $`2m/r<B`$ at each instant.

### 3.3 Pointwise restriction using the period

Here is an explicit bound for such instants. For $`s>2a`$ put

```math
 y_a(s)=s+2a\log(s/(2a)-1),\qquad
 \mathcal H_a(y)=H_\Omega(2a/y_a^{-1}(y)).
```

Then every event with $`m(t,r)=a>0`$ must satisfy

```math
 \boxed{\displaystyle
 \int_0^{\sqrt\Omega\,T/2} \mathcal H_a(y_a(r)+u)\,du>0 .}
 \tag{10}
```

To prove this, use $`\tau=\int_0^t A_a(s)\,ds`$ of period length $`S=\int_0^T A_a\,dt\le T`$. Since $y_a'=1/(1-2a/s)$, (7) makes $`y_a(R_a)`$ Lipschitz with speed at most $\sqrt\Omega$ in $\tau$. From any starting phase its value can increase by at most $\sqrt\Omega$ times the shorter circular distance from that phase. The function $\mathcal H_a$ is increasing. Its average along this trajectory is positive by (8), and is at most the average of $`\mathcal H_a(y_a(R_a(t))+u)`$ on $0\le u\le\sqrt\Omega S/2$. Enlarging this interval to the one in (10) only increases the average. Finally $r\ge R_a(t)$.

The integral as a function of $y_a(r)$ is strictly increasing, with negative and positive limiting signs at the two infinities because $\mathcal H_a$ tends to $-1$ and $\Omega$. Its unique zero gives an instantaneous upper bound on $2a/r$ strictly below one depending only on $T/a$ and $P$. As $T/a\to0$ this bound tends to $B$ by continuity and scaling $`y_a(s)=a y_1(s/a)`$. For finite $T/a$ the bound is weaker than the static $B$.

### 3.4 Size of motion

At the fixed exterior radius $R$, (6) gives

```math
 MT H_\Omega(x)=\int_0^T\!\!\int_0^R\mathcal D\,dr\,dt,\qquad x=2M/R .
 \tag{11}
```

Using $m_t=-A z^2 J$ and $A\le1$, one has

```math
 A\frac{1-z}{z} k\ \ge\ \frac{1-z}{A z^5}\frac{m_t^2}{h}
 \ \ge\ \frac{1-z}{z^5}\frac{m_t^2}{h}.
 \tag{12}
```

The integral on the right is strictly positive when $m_t\not\equiv0$ since $m_t\ne0$ requires $`h>0`$ and $`m>0`$. As a consequence, for **all** $x$ in the allowed range there is an amplitude versus period constraint. Define

```math
 Y_a(s)=\int_{2a/B}^{s}
 \left(\frac{1-\sqrt{1-2a/u}}{(1-2a/u)^{5/2}}\right)^{1/2}du .
```

Then

```math
 4(1+\Omega)\int_0^M
 \left(\max_t Y_a(R_a(t))-\min_t Y_a(R_a(t))\right)^2 da
 \ \le\ MT^2 H_\Omega(x).
 \tag{13}
```

Indeed for each $t$, $`h\,dr`$ pushes forward under $m$ to Lebesgue measure on $(0,M)$, with inverse $R_a$ almost everywhere. This follows first on intervals by the fundamental theorem of calculus, then for measurable integrands by approximation. The radii with $h=0$ carry zero $`h\,dr`$ measure, and the values of nontrivial plateaux form a countable set at each time. Thus for almost every $(t,a)$ the inverse is regular and $`\dot R_a=-m_t/h`$ there. The inverse is jointly measurable by monotonicity and the definition, and its time derivative where defined is a limit of difference quotients. Integrating (12) and changing variables gives the integral of $`|\partial_t Y_a(R_a(t))|^2`$ over time and mass as a lower bound on the integrated left side. For each $a$, the periodic Lipschitz function has total variation at least twice its range. Cauchy–Schwarz and (11) give (13).

## 4. Finite phase density forces a further gap

Use $x\ge B/2$ throughout this section. Since $`x<B`$, the derivative in §3.2 gives $H_\Omega(x)\le L(B-x)$. Reserve half of the term $A(1+\Omega)(1-z)k/z$ in $\mathcal D$ for (12). Write $\mathcal D_0$ for the rest. Set

```math
 \eta=\frac{1-B}{2},\qquad b=\frac B8,\qquad
 A_0=\left(1-\frac B{1-\eta}\right)^{(1+\Omega)/2},\qquad
 c_v=\min\left\{\frac1{(1+P^2)^2},\frac{(1+\Omega)b}{2(1+P^2)}\right\}.
```

On $(1-\eta)R\le r\le R$, integrate $A_r/A$ from (2) using $k\le\Omega h$ and $s-2m(s)\ge r-2m(s)$ for $s\ge r$. This yields

```math
 -\log A(t,r)\le (1+\Omega)\int_0^M\frac{da}{r-2a}
 =-\frac{1+\Omega}{2}\log(1-2M/r),\qquad A\ge A_0 .
```

Where also $m\ge M/2$, one has $1-z\ge m/r\ge b$. The geometric part of $\mathcal D_0$ is at least $A_0(1+\Omega)b^2/2$ there. Its matter part is at least

```math
 A_0 c_v\,4\pi r^2\int E f\,(P^2-|v_\perp|^2)\,dv ,
 \qquad |v_\perp|^2=|v|^2-w^2 .
 \tag{14}
```

In fact $`\Omega-|v|^2/E^2=(P^2-|v|^2)/[(1+P^2)E^2]`$ and the retained half of the pressure term contributes at least $(1+\Omega)b w^2/(2E^2)$ per unit $E f$ before the $A$ factor.

With $C_P=16\pi^2\sqrt{1+P^2}/3$, take

```math
 u=\min\left\{\eta,\left(\frac{B}{16C_P F R^2}\right)^{2/5}\right\}.
```

The part of the velocity ball with $P^2-|v_\perp|^2\le u$ has volume at most $4\pi u^{3/2}/3$. Indeed at fixed $w$ its tangential area is at most $\pi(u-w^2)_+$, even for $`u>P^2`$. In the collar $R-uR\le r\le R$ this velocity set therefore carries at most

```math
 C_P F R^3 u^{5/2}\le BR/16\le M/4
```

of the mass. Now fix any time.

* If $m(t,R-uR)\ge M/2$, the geometric term throughout that collar gives $`\int_0^R\mathcal D_0\,dr\ge A_0(1+\Omega)b^2 u M`$ since $R\ge2M$.
* Otherwise, the part beyond $R_{M/2}$ lies in the collar and carries $M/2$. At least $M/4$ of it has $`P^2-|v_\perp|^2>u`$, so (14) gives $`\int_0^R\mathcal D_0\,dr\ge A_0 c_v u M/4`$.

Substitution in (11), including the reserved half, proves (1) with

```math
 c(P)=\frac{A_0}{L}\min\{(1+\Omega)b^2,c_v/4\}
 \min\{\eta,(B/(16 C_P))^{2/5}\}>0 .
```

The exponent comes from one radial width, one tangential squared-momentum width, and one radial momentum width of square-root size.


## 5. Matching the exponent with regular static shells

[Andréasson](https://arxiv.org/abs/gr-qc/0605151) constructs static shells approaching the ultrarelativistic $8/9$ limit. For singular single-angular-momentum shells, [Gleiser and Ramirez, §VI, (38)](https://arxiv.org/abs/0908.2401) give a relation that for unit radius and flat interior reads $P^2=(1-z)/(3z-1)$, equivalent to $z=d$. Here we keep $P$ fixed, use a $C^1$ phase density with continuous angular momentum spread, and track its supremum. The construction below proves the needed existence and rate directly.

### 5.1 A scaled static initial value problem

Set $L_0=P^2$, $n=11/2$, and choose $`\epsilon>0`$ small. Write $y=\log E_c-\mu$ for a constant $`E_c>0`$ determined at normalization. Start at $r=1$ with $m=0$, $y=\frac12\log(1+L_0)$. Use the ansatz in a neighbourhood of the first shell

```math
 f_\epsilon=\epsilon^{-(n+1)}(\ell-L_0)_+^2
                 (1-e^{-2y}E^2)_+^2 .
 \tag{15}
```

Here $s_+=\max(s,0)$. This solves static transport since $e^\mu E$ and $\ell$ are conserved, as follows directly from (2). Set

```math
 D_r=1+L_0/r^2,\quad
 \gamma=y-\tfrac12\log D_r,\qquad
 s=e^{2y}-D_r=D_r(e^{2\gamma}-1).
```

Matter is present exactly where $`\gamma>0`$ while using (15). Inside $r=1$ use constant $y$ and $m=0$, giving vacuum. Outside $1$ solve

```math
 m'=h,\qquad
 \gamma'=\frac1r\left(\frac{L_0}{r^2+L_0}
                -\frac{m/r+k}{1-2m/r}\right).
 \tag{16}
```

These are precisely the first two radial constraints.

For $`s>0`$ substitute $`w=\sqrt{s}\,\xi`$, $`\ell-L_0=r^2s\,v_1`$. Put

```math
 \mathcal U=\{(\xi,v_1):v_1\ge0,\ \xi^2+v_1\le1\},\quad
 W=v_1^2(1-\xi^2-v_1)^2,\quad
 E_s=\sqrt{D_r+s(\xi^2+v_1)} .
```

The moments become

```math
 (h,k)=4\pi^2 r^6 e^{-4y}\epsilon^{-(n+1)} s^n
 \int_{\mathcal U} W\,(E_s,s\xi^2/E_s)\,d\xi\,dv_1 .
 \tag{17}
```

They vanish for $s\le0$. The ratio $\int W\xi^2/\int W$ is $1/13$. Indeed integrating in $v_1$ gives $(1-\xi^2)^5/30$, and integrating the derivative of $\xi(1-\xi^2)^6$ on $[-1,1]$ gives the ratio.

Now put $r=1+\epsilon u$, $\gamma=\epsilon g$. On bounded $(u,g)$ sets,

```math
 \epsilon h=c\,g_+^n+O(\epsilon),\qquad
 k=\frac{c}{n+1}g_+^{n+1}+O(\epsilon),\qquad
 c=4\pi^2 D_1^{-2}(2D_1)^n\sqrt{D_1}\int_{\mathcal U}W>0 .
 \tag{18}
```

In fact $`s_+/\epsilon=g_+\, 2D_r\int_0^1 e^{2\epsilon g t}\,dt`$. After extracting the powers of $g_+$, the remaining factors are smooth with uniformly bounded derivatives on such sets for small $\epsilon$. In particular the square root $E_s$ stays positive even for the small negative $s$ in this local extension. Thus both right sides have uniform local Lipschitz bounds in $g$, including zero, and the $O(\epsilon)$ estimates are uniform. The factor $2/13=1/(n+1)$ in the pressure comes from the moment ratio.

### 5.2 Solving the limiting problem and returning to vacuum

Use a dot here for $d/du$. The limiting system of (16) starts at $m=g=0$ and reads

```math
 \dot m=c g_+^n,\qquad
 \dot g=\Omega-\frac{m+K}{1-2m},\qquad
 K=\frac{c}{n+1}g_+^{n+1}.
 \tag{19}
```

It enters $`g>0`$ since $\dot g(0)=\Omega$. While $`g>0`$, $dK/dm=\dot g$, so substitution and uniqueness for a scalar linear equation give

```math
 K=(1+\Omega)z(1-z)-m
   =\tfrac12(1-z)((1+2\Omega)z-1),
 \qquad z=\sqrt{1-2m}.
 \tag{20}
```

This is positive for $`0<m<m_*=B/2`$ and vanishes simply at both endpoints. It reaches the second zero in finite $`u_*>0`$. Indeed the inverse speed $1/\dot m$ is a positive constant times $K^{-n/(n+1)}$, integrable at both ends, and the solution stays bounded with $1-2m\ge d^2$. At that exit $`\dot g=\Omega-m_*/d^2=-\Omega(1+2\Omega)<0`$. Continue (19) a short distance with $`g<0`$.

On a compact tube about this limiting trajectory up to just beyond the exit, $1-2m/r$ stays uniformly positive for small $\epsilon$. The scaled vector fields in (16) differ from (19) by $O(\epsilon)$ and have uniformly bounded Lipschitz constants by (18). Starting at identical data, the solution difference is $O(\epsilon)$ on this fixed interval by the integral inequality $`e(u)\le C\epsilon u+K_0\int_0^u e(v)\,dv`$, hence $e(u)\le C\epsilon u e^{K_0u}$. This also prevents early departure from the tube, proving existence there by local ODE continuation. The derivative error is $O(\epsilon)$ as well. The positive initial slope, strict positivity on compact interior subintervals and negative exit slope give a first return to zero at $`u_\epsilon=u_*+O(\epsilon)`$, followed by an open vacuum collar. In particular,

```math
 R_\epsilon=1+\epsilon u_\epsilon,\qquad
 M_\epsilon=m(u_\epsilon)=B/2+O(\epsilon).
```

### 5.3 Checking the full system and the scale of the gap

Continue with $f=0$ and $m=M_\epsilon$ outside the first shell and integrate $y'=-\mu_r$ by the vacuum equation. This is legitimate even if (15) would become positive again farther out. Switch from (15) to zero **inside the open vacuum collar**, where they agree identically. Transport is local, and the positive-part squares give $C^1$ matching at both matter boundaries. The central vacuum removes any coordinate singularity for $f$. The integral for $y$ has a finite limit $y_\infty$ at infinity. Setting $\mu=y_\infty-y$, $`E_c=e^{y_\infty}`$ gives the desired normalization. There is a regular centre and $q$ is bounded away from zero by the tube estimate and the vacuum formulas. The current vanishes by parity.

For completeness the remaining angular field equation follows without a supplementary matter assumption. Multiply the static transport equation divided by $C$ by $w$ and integrate in $`dw\,d\ell`$ with factor $4\pi^2$. Differentiating $1/E$ in the radial derivative term and integrating the force term by parts in $w$ cancels the terms with $\ell w^2/(r^3 E^3)$ and gives

```math
 k'=-(h+k)\mu_r+2k_T/r .
```

Therefore $(A(m+rk))'=A(h+k+2k_T)$ by (2). The computation giving (4) is reversible for $`r>0`$, so the angular equation holds, also by regularity at the centre. This verifies all static equations.

The lapse constraint gives $y'\le0$ and matter requires $`E< e^y\le\sqrt{1+P^2}`$. The momentum supremum is exactly $P$ by approaching $r=1$ from the right with $\ell\downarrow L_0$ and $w=0$ inside the positive set. On the shell $s=O(\epsilon)$, so both positive factors before squaring in (15) are $O(\epsilon)$. Thus $F_\epsilon=O(\epsilon^{-5/2})$. At a fixed $`u\in(0,u_*)`$ of the rescaled shell, $s$ is bounded below by a positive multiple of $\epsilon$. Taking $\xi=0,\ v_1=1/2$ gives the reverse estimate. Hence

```math
 F_\epsilon R_\epsilon^2\asymp_P\epsilon^{-5/2},\qquad
 0<B-\frac{2M_\epsilon}{R_\epsilon}=O_P(\epsilon).
```

Here $\asymp_P$ denotes upper and lower bounds by positive constant multiples with $P$ fixed. Applying (1) supplies the matching lower bound of order $\epsilon$. This proves the sharp exponent. These shells have $m_t=0$ and cannot serve as examples for the original existence question.

## 6. Verification and limits

The accompanying Python verifier uses exact rational polynomial calculations for the flow transformations, boosted moments, reflection constraint, curvature reduction, radial identities, moving-boundary term, compactness derivatives, phase-volume calculation, scaling exponents and limiting shell equation. It rejects four deliberately incorrect formulas. It does not verify the analytic arguments about characteristic flows, convergence, positivity or ODE continuation by machine. Those steps are given above.

A possible star could have a moving phase-space boundary, nonanalytic Eulerian time traces, moderate compactness and a period consistent with (10) and (13). Nothing here rules out that combination or constructs it. In particular this leaves open both the nonlinear existence question and the sharp compactness threshold restricted to genuine pulsations.

