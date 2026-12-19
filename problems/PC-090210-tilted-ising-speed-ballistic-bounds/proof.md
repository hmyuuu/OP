# Energy transport in the fixed tilted-field Ising chain

**Partial result for [PC-90210](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90210).** I obtain an ordinary Euler-scale limit, a strict propagation speed bound and a bound on the ballistic coefficient. I also give two-sided finite matrix tests for the Gaussian limit with an error estimate uniform on diverging time intervals. The essential small-frequency asymptotic in those tests remains open.

Write $a=7/5$, $b=1809/2000$. The interaction is $ZZ$, the on-site field is $aX+bZ$, and $h_x$ assigns half of each adjacent interaction to site $x$. I use the infinite-temperature trace and order of limits in the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/2183). Set

```math
C(x,t)=\omega_\infty(\tau_t(h_x)h_0),\qquad
S(q,t)=\sum_x e^{-iqx} C(x,t),\qquad
\chi=1+a^2+b^2=\frac{15112481}{4000000}.
```

## Results and comparison

1. There is a symmetric probability measure $\nu$ supported on $`[-v_*,v_*]`$, with $`v_*=1.79265851`$, such that

```math
   \lim_{t\to\infty} S(u/t,t)/\chi=\int e^{iuv}\,d\nu(v).
   \tag{1}
```

   This holds locally uniformly for complex $u$, so all the corresponding scaled spatial moments converge. The proof identifies the bounded velocity operator even if there are infinitely many extensive conserved quantities. It uses no time averaging or completeness assumption on local charges.
2. For every $`v>v_*`$ there are $`K,c>0`$ with

```math
   |C(x,t)|\le K e^{-c(|x|-v|t|)} .
   \tag{2}
```

   The immediate left-endpoint estimate gives speed 2. An exact matrix certificate using up to three prefix letters improves it. The optimum **of the specified finite relaxation** lies between $1.79265847$ and $1.79265851$. Its lower endpoint is no lower bound on physical propagation.
3. The normalized ballistic coefficient satisfies

```math
   0\le \mathcal B:=\lim_{t\to\infty}\frac{\sum_x x^2 C(x,t)}{\chi t^2}
     =\int v^2\,d\nu(v) < 0.276.
   \tag{3}
```

   The direct current-norm bound is $`2a^2/\chi>1.0375`$. The proposed Gaussian limit would imply $\mathcal B=0$. More precisely, positive finite Gaussian diffusivity requires the current to lie in the closure of the zero-momentum commutator range **and outside the range itself**.
4. Keeping words on intervals of at most $m$ sites gives exponentially small error in the energy autocorrelation for $|t|\le m/v$ for every $`v>v_*`$. Section 6 gives a monotone variational bracket and a countable necessary and sufficient criterion involving only rational linear algebra. Section 7 expresses the same question as an explicit curve of optimal current approximation errors. A single point would give the value of $D$ if the shape is established.

[Rakovszky, von Keyserlingk and Pollmann, Eq. (4) and Fig. 3](https://arxiv.org/pdf/2004.05177) use the same density and fields. Their estimate near $1.40$ uses dissipation and extrapolation of a second-moment diagnostic. None of the constants above estimates that diffusivity. [Ampelogiannis and Doyon, §§1–1.1](https://doi.org/10.1007/s10955-026-03658-3) analyze spin transport in open chains and explain why the positive bound from their mechanism does not transfer to generic Hamiltonian energy transport. [Doyon, Eqs. (17)–(23)](https://doi.org/10.1007/s00220-022-04310-3) formulates general Euler projections with Banach limits. Here the trace and a bounded perturbation on one common Hilbert space give the ordinary limit for the energy density. [Chiba's local-charge theorem](https://doi.org/10.1103/PhysRevB.109.035123) rules out extra finite-range charges in the stated support regime. It does not identify the completed kernel below. These comparisons concern the cited results only.

## 1. Infinite volume and the word representation

For a local $O$ on an interval, first evolve by the restriction of the Hamiltonian to that interval. Duhamel's formula for the difference from a larger-volume evolution inserts the commutator with the two crossing bonds, followed by the larger evolution. The sum of the norms of these two commutator maps is at most 4. Enlarge the interval by one at each end and repeat on the remaining larger evolution. After $m$ insertions the remainder in operator norm is at most $`\|O\|(4|t|)^m/m!`$, by the time simplex and isometry of each intervening evolution. The preceding terms are independent of the volume once all these intervals embed without wraparound. This proves norm convergence from periodic chains, uniformly on compact time intervals. Extension by isometry, approximation by local operators and passage of the finite-volume group law give a strongly continuous group of automorphisms. It preserves the product trace. Integrating the finite-volume Heisenberg equation on fixed local inputs gives the local generator $A=i[H,\cdot]$.

Terms whose intervals miss a traceless test observable have zero pairing with it. Thus the factorial estimate gives absolute spatial summability even with any fixed exponential weight at finite time. This also applies to local time derivatives. Translation, reflection and traciality give reality and evenness in $x$ and $t$ of $C$. Direct multiplication gives $C(0,0)=a^2+b^2+1/2$, $C(\pm1,0)=1/4$, and zero elsewhere.

In the trace inner product, conjugate-linear in its first entry, finite Pauli strings form an orthonormal basis. Discard the scalar and write a string as $(j,w)$, with left endpoint $j$ and word $w$ beginning and ending with a nonidentity letter. Internal identities count in its length. Fourier transformation sends $(j,w)$ to $e^{iqj}|w\rangle$ in the common fiber $`\mathcal H=\ell^2(\{w\})`$, with measure $dq/(2\pi)$ on the circle.

The entire rule for $A$ on words follows from Pauli multiplication. The $aX$ term replaces $Y$ by $-2aZ$ and $Z$ by $2aY$. The $bZ$ term replaces $X$ by $-2bY$ and $Y$ by $2bX$. A bond acts only if exactly one of its letters is $X$ or $Y$. Make the latter replacement there with $b=1$, and interchange $I,Z$ at the other site. Include exterior bonds and trim exterior identities. A shift $d$ of the left endpoint multiplies the term by $e^{iqd}$.

Define $T(Xw)=-ZYw$, $T(Yw)=ZXw$, $T(Zw)=0$, allowing empty tails. The initial and final spaces of this partial isometry are orthogonal. All left moves and their reverses give

```math
 A(q)=A_{\rm fix}+2(e^{-iq}T-e^{iq}T^*),\qquad
 \|A(q)-A(p)\|=2|e^{iq}-e^{ip}|\quad(p,q\ \text{real}).
 \tag{4}
```

Indeed an endpoint can disappear only with an active adjacent letter. The right endpoint moves give a similar bounded right extension and its negative adjoint. The remaining operator is an orthogonal sum of finite skew-Hermitian matrices, one per length. Thus each $A(q)$ for real $q$ is skew-adjoint on the domain of this direct sum, with finite words as a core. Here a core of words means their finite linear span. The same decomposition before Fourier transformation, now including translations, has the finite strings as a core by truncation in length and position. The unitary trace-space group constructed above has generator extending this essentially skew-adjoint operator, hence agrees with its closure. Equivalently one can exponentiate the block sum and use the norm convergent interaction expansion for the bounded moves. This proves the fiber description.

The local continuity law and its transform are

```math
 J_j=a(Y_j Z_{j+1}-Z_jY_{j+1}),\quad Ah_j=J_{j-1}-J_j,
 \qquad A(q)h(q)=(e^{-iq}-1)J ,
 \tag{5}
```

where $J=a(YZ-ZY)$ and $h(q)=aX+bZ+(1+e^{-iq})ZZ/2$. These follow from the word rule. Write $h=h(0)$, $r(q)=4\sin^2(q/2)$ and $`\chi_q=\|h(q)\|^2=\chi-r(q)/4`$ for real $q$. Fourier inversion of the translated pairing gives

```math
 S(q,t)=\langle h(q),e^{tA(q)}h(q)\rangle,\qquad
 |S(q,t)|\le\chi_q,\qquad S(0,t)=\chi .
 \tag{6}
```

In fact $`C(x,t)=\langle h_0,\tau_t(h_x)\rangle`$ is the integral of the right side times $e^{iqx}$. Continuity from (4) upgrades the Fourier identity to every real $q$. There is an entire extension in $q$ by bounded perturbation and by continuing the bra as $\langle h(\bar q),\cdot\rangle$.

## 2. An ordinary Euler limit and a ballistic bound

Let $P$ project onto $\ker A(0)$ and $`V=-i A'(0)=-2(T+T^*)`$. On $P\mathcal H$ put $V_0=PVP$. This is bounded self-adjoint. I claim that for $f\in P\mathcal H$,

```math
 e^{t A(u/t)} f\ \longrightarrow\ e^{iuV_0}f .
 \tag{7}
```

Replacing $t A(u/t)$ by $t A(0)+iu V$ costs $O_u(1/t)$ on an evolution interval of length 1 by (4) and Duhamel. The interaction term is bounded uniformly for $u$ in compact subsets of $\mathbb C$. Compare the perturbed evolution at $0\le s\le1$ to $g(s)=e^{isuV_0}f$ in the integral equations with free group $e^{stA(0)}$. The forcing error is

```math
 iu\int_0^s e^{(s-y)tA(0)}(1-P)V g(y)\,dy .
```

Approximate the continuous vector function in the integral uniformly by step functions valued in $(1-P)\mathcal H$. For each step vector the spectral multiplier of the integrated free group has modulus at most $\min(1,2/(t|\omega|))$ away from frequency zero. There is no atom at zero on that vector. Dominated convergence makes the error vanish uniformly in $s$, and the integral inequality for the remaining difference gives (7) by Gronwall. This works uniformly for $u$ in compact sets by uniform continuity and finite nets of the step values.

By (6) this proves (1) with $\nu$ the spectral probability measure of $V_0$ in $h/\sqrt{\chi}$. Evenness gives symmetry. Locally uniform complex convergence gives convergence of every derivative at zero, proving the spatial moment statement without any positivity assumption on $C$. Differentiating (5) at zero and projecting gives $V_0h=-PJ$. Consequently

```math
 \mathcal B=\|PJ\|^2/\chi
   =\chi^{-1}\inf_{f\ {\rm finite}}\|J-A(0)f\|^2 .
 \tag{8}
```

The last equality uses skew-adjointness and the core. In particular the Euler limit is identically one exactly when $\mathcal B=0$. Section 4 improves the bound $`\|V_0\|\le 2`$.

There is also a finite-time identity. By stationarity and (5),

```math
 2(\chi_q-S(q,t))=r(q)\left\|\int_0^t e^{sA(q)}J\,ds\right\|^2.
```

Take the second derivative at zero, using (4) for continuity of the integral. This gives

```math
 M(t):=\frac{1}{\chi}\sum_x x^2 C(x,t)
 =\frac{1}{2\chi}+\frac{1}{\chi}\left\|\int_0^t e^{sA(0)}J\,ds\right\|^2 .
 \tag{9}
```

### A finite witness for (3)

Use the trial vectors $`f=\sum_w f_w(w-w^{\rm rev})`$, for words of length at most 10 with an even number of $Y$ letters and $`w<w^{\rm rev}`$ lexicographically in $I,X,Y,Z$ order. Reversal commutes with $A(0)$ and every move changes the parity of the number of $Y$ letters. Take $U=2000$. Form the integer matrix $L$ of $UA(0)$ on these inputs, with output coordinates given by one representative of each antisymmetric pair. Concretely, for each output $v$ on $w$ with coefficient $c$, ignore palindromes, otherwise add $Uc$ to the row $v$ if $`v<v^{\rm rev}`$ and $-Uc$ to the row $v^{\rm rev}$ otherwise. Retain length 11 outputs. There are 195841 columns and 376000 rows including all touched rows.

The following integer recurrence specifies the witness without a long table. All divisions in brackets round to the nearest integer, ties toward $+\infty$, component by component. Set $N=10^{14}$, $x=p=0$, $R=2800 N e_{YZ}$ and $d_0=1$. Repeat 145 times, in the order displayed,

```math
 g=L^{\mathsf T}R,\quad s=g^{\mathsf T}g,\quad
 p=g+[s p/d_0],\quad y=Lp,\quad d=y^{\mathsf T}y,
```

```math
 x\gets x+[s p/d],\qquad R\gets R-[s y/d],\qquad d_0\gets s .
```

Stop early if $s$ or $d$ is zero. Put $`f_w=x_w/N`$. Direct summation (rebuilding the output in both orientations) gives

```math
 \begin{aligned}
 \frac{\|J-A(0)f\|^2}{\chi}
 &=\frac{5211588990650903451149650119441871}{18890601250000000000000000000000000}<0.276,\\
 \frac{\|f\|^2}{\chi}
 &=\frac{6596292418304825623582078239}{9445300625000000000000000000}<0.7 .
 \end{aligned}
```

Equivalently the two left sides are $`2\|2800Ne_{YZ}-Lx\|^2/(U^2N^2\chi)`$ and $`2\|x\|^2/(N^2\chi)`$. In particular the recursively updated $R$ need not be an exact residual. This proves (3) by (8), without any assumption on convergence of the recurrence. Integrating $A(0)f$ in (9) also gives

```math
 0\le M(t)-M(0)\le
 \min\left\{2a^2t^2/\chi,\ \left(\sqrt{0.276}|t|+2\sqrt{0.7}\right)^2\right\}.
 \tag{10}
```

One can bound the Fourier correlation itself with the same trial. Insert $`J=A(q)f+[J-A(q)f]`$ in the identity just before (9), integrate the first term exactly, and use (4). This yields the all-time bound

```math
 \frac{2(\chi_q-S(q,t))}{\chi}
 \le r(q)\left[2\sqrt{0.7}+|t|\left(\sqrt{0.276}+2\sqrt{0.7r(q)}\right)\right]^2 .
```

This is useful on the ballistic scale. It loses control at fixed nonzero $q^2t$ as $q\to0$.

## 3. A velocity inequality using three prefix letters

Here is the finite calculation responsible for the strict improvement in speed. For real $q$ put

```math
 W_q=2(e^{-iq}T+e^{iq}T^*),\qquad W_0=-V.
```

We prove that there is a bounded self-adjoint $Q_q$ with $`\|Q_q\|<12`$ and

```math
 \langle\psi,W_q\psi\rangle\le v_*\|\psi\|^2+
 \left.\frac{d}{dt}\langle e^{tA(q)}\psi,Q_q e^{tA(q)}\psi\rangle\right|_{t=0}
 \tag{11}
```

on the generator domain. In words, an instantaneous speed of 2 cannot persist. The correction on the right accounts for the evolution of the letters near the left endpoint.

### Prefix vectors

Regard a word as padded forever on the right with $I$. Let $R_w$ select strings beginning with $w$ and strip those letters, leaving a tail in the half-chain trace space, including the empty tail. Use all 63 prefixes $w$ of lengths 1 to 3 with first letter nonidentity, in increasing length and then lexicographic order. Set

```math
 F_w=e^{i|w|q}R_w\psi,\qquad G_{wv}=\mathrm{Re}\langle F_w,F_v\rangle .
```

The real symmetric Gram matrix $G$ is positive semidefinite, with $`\mathrm{tr}G=3\|\psi\|^2`$. Each length contributes one copy of the squared norm. On real symmetric matrices use $`B:G=\sum_{ij}B_{ij}G_{ij}`$. Denote the form $2G_{wv}$ by $E(w,v)$, counting the factor 2 also on the diagonal. Then

```math
 O=2 E(ZX,Y)-2 E(ZY,X),\qquad O:G=\langle\psi,W_q\psi\rangle .
```

For $|w|,|v|\le2$ the consistency forms obey

```math
 K(w,v)=E(w,v)-\sum_{c\in\{I,X,Y,Z\}} E(wc,vc),\qquad K(w,v):G=0 .
 \tag{12}
```

We next specify forms $D(w,v)$ satisfying

```math
 D(w,v):G=\left.\frac{d}{dt}G_{wv}(e^{tA(q)}\psi)\right|_{t=0}.
 \tag{13}
```

For one differentiated side use the following list to build $B(w,v)$, initially zero. The coefficients refer to **incoming** transitions of $A/2$. A replacement of $w$ by $u$ with coefficient $d$ adds $d E(u,v)$.

* For $w=Xz$ use $ZYz$ with $+1$, for $w=Yz$ use $ZXz$ with $-1$. For $w=ZX$ use $Y$ with $+1$, for $w=ZY$ use $X$ with $-1$. For the single letter $w=Z$ add $E(Y,vX)-E(X,vY)$.
* At each letter $c$ and each field $(p,h_p)=(X,a),(Z,b)$, skip $`c\in\{I,p\}`$. Replace $c$ by the third Pauli letter with coefficient $+h_p$ if $pc$ is $XY,YZ,ZX$, and $-h_p$ otherwise.
* For a pair containing exactly one $X$ or $Y$, define its bond replacement by interchanging $I\leftrightarrow Z$ and $X\leftrightarrow Y$, with sign $+1$ for a pair containing $X$ and $-1$ for one containing $Y$. Use this on the internal bond of a length-two $w$ if applicable. Discard a result beginning with $I$.
* For the crossing bond, loop over each letter $c$. Apply the same bond replacement to the last two letters of $wc$ if applicable. For result $u$ and sign $d$, add $d E(u,vc)$ unless $u$ begins with $I$.

Set $D(w,v)=B(w,v)+B(v,w)$. To verify this prescription, differentiate on finite inputs. Terms strictly inside the stripped tails cancel by skew-adjointness of the common half-chain evolution. The first rule is the left shift part of (4). Its phase cancels against the change of prefix length, and when $w=Z$ the newly prepended $X$ or $Y$ in the tail is moved to the other entry by the adjoint of prepending. The excluded inputs beginning with $I$ would double count left extension. The other rules are the transpose lookup of the word rule in Section 1, splitting both tails on the same next letter for a crossing bond. The 2 in $E$ restores the full generator. This proves (13) on a core and hence on the domain by graph-norm approximation.

### A sharp finite optimization bound

Loop over the first 15 prefixes $w$ and then all prefixes $v$ up to and including $w$. Append $K(w,v)$ and, if $|w|=2$, next append $D(w,v)$. Omit the very last derivative. This specifies a list $`C_1,\ldots,C_{233}`$ unrelated to the spatial correlation $C(x,t)$. The relaxation maximizes $O:G$ over real $G\succeq0$ with $\mathrm{tr}G=3$ and $C_j:G=0$ for all $j$.

The integer vector in the appendix, divided by $10^{30}$, gives $`(\gamma,y_1,\ldots,y_{233})`$. The exact checks are

```math
 \gamma<1.79265851,\quad \sum_{j\ \mathrm{derivative}} |y_j|<12,\qquad
 H_*=\gamma I/3-O+\sum_j y_j C_j\succ0 .
 \tag{14}
```

Pair (14) with the actual $G$ without imposing stationarity. The consistency terms vanish. The other terms are the derivative of the real quadratic form $`\sum_{j\ \mathrm{derivative}} y_j G_{w_jv_j}`$ by (13). Its norm is at most the indicated sum since each $R_w$ is a contraction. This defines $Q_q$ and proves (11). In particular (14) bounds the finite optimum above by $\gamma$.

For reproducibility here are the arithmetic details of the matching lower bound. They concern only the relaxation. Define $`L_j=U C_j`$ and $`\mathcal L z=\sum_j z_j L_j`$ with Frobenius norm on the image. Use $`M_*=3U10^{30}H_*`$. Form a symmetric integer trial matrix $X$ by approximately evaluating and rounding $`10^{60}(M_*^{-1}+M_*^{-\mathsf T})`$ entrywise. Approximate inversion suffices because only the following inequalities on the returned integers are used. Writing $G_0=3X/\mathrm{tr}X$, the checks give

```math
 \mathcal L^*\mathcal L\succ I,\quad \mathrm{tr}X>0,\quad
 G_0\succ 10^{-12} I,\quad
 \|\mathcal L^*G_0\|_2<10^{-15},\quad
 O:G_0>1.792658480 .
 \tag{15}
```

Consequently the Frobenius-orthogonal projection of $G_0$ onto $`\ker\mathcal L^*`$ changes it by at most $10^{-15}$, by the singular value bound in (15). The result stays positive definite and its trace changes by at most $`\sqrt{63}\,10^{-15}`$. As $`\|O\|_F=4`$, rescaling back to trace 3 gives a feasible value exceeding $1.79265847$.

All positive-definiteness checks in (14)–(15) admit the same short integer algorithm. Clear denominators by positive factors (use $10^{12}$ for $`\mathcal L^*\mathcal L-I`$). Require a positive leading pivot $p$. For each lower triangular entry $m_{ij}$ in the remaining block, add $`\lfloor-m_{i1}m_{j1}/p\rfloor`$, reflect symmetrically, and subtract the size of the remaining block from its diagonal. Continue on this smaller block. Each rounded block is below the exact Schur complement in semidefinite order, since the entrywise error before the diagonal subtraction has operator norm at most the block size. Thus success proves strict positivity by induction. The supplied verifier uses 60-digit decimal arithmetic solely to propose $X$ and checks (15) by integer operations. The upper bound does not depend on inversion.

## 4. From the certificate to propagation

Conjugation by the unitary multiplying a word by $(-1)^{\#Y}$ changes both $W_q$ and $A(q)$ to their negatives, by the word rule. Therefore (11) holds also with $-W_q$ on the left and a possibly different correction of the same norm on the right (the negative conjugate). On $\ker A(0)$ the derivative vanishes. This proves $`\|V_0\|\le v_*`$ as asserted.

To pass to (2), take real $q$ and $`\kappa>0`$ small. The Hermitian part of $A(q+i\kappa)$ is $(\sinh\kappa)W_q$ and

```math
 \|A(q+i\kappa)-A(q)\|\le 2(e^\kappa-1).
```

Both facts follow on the common domain from (4) and the orthogonal initial and final spaces. The direct estimate $`\|W_q\|=2`$ alone would give growth at most $e^{2|t|\sinh\kappa}$, hence a limiting cone speed of 2 by the contour argument below. For $\psi(t)=e^{tA(q+i\kappa)}\psi(0)$ put

```math
 E(t)=\|\psi(t)\|^2-2\sinh\kappa\,\langle\psi(t),Q_q\psi(t)\rangle .
```

It lies between $`(1\pm24\sinh\kappa)\|\psi(t)\|^2`$. In its derivative, the contribution of the real generator to the correction cancels the derivative in (11). The perturbation contributes at most $`2\|Q_q\|\,2(e^\kappa-1)`$ inside the parentheses below. Hence

```math
 E'(t)\le 2\sinh\kappa\left(v_*+48(e^\kappa-1)\right)\|\psi(t)\|^2.
```

These arguments hold first on the domain and then the norm estimates extend by density. The opposite tilt uses the inequality for $-W_q$ and negative times follow by the same parity conjugation. With

```math
 B_\kappa=\sqrt{\frac{1+24\sinh\kappa}{1-24\sinh\kappa}},\qquad
 v_\kappa=\frac{\sinh\kappa}{\kappa}
          \frac{v_*+48(e^\kappa-1)}{1-24\sinh\kappa},
```

we have for $`24\sinh\kappa<1`$

```math
 \|e^{tA(q\pm i\kappa)}\|\le B_\kappa e^{\kappa v_\kappa |t|},\qquad
 v_\kappa\longrightarrow v_* .
 \tag{16}
```

Shifting the Fourier contour in (6) in the direction giving $e^{-\kappa |x|}$ proves (2). The two energy vectors there have bounded norm on the shifted contour. This estimate is for the tracial correlations and word Hilbert space. It makes no operator-norm light-cone claim.

## 5. A uniform cutoff in word length

Let $\Pi_n$ select exact length $n$. First we bound the full solution with localized initial data. Take an initial individual word of length $\ell\le 2$ at left endpoint zero. By (16) and Fourier inversion, the norm of all amplitudes with left endpoint $j$ is at most $`B_\kappa e^{\kappa v_\kappa|t|-\kappa|j|}`$. Reflection about the midpoint of the input interval gives the same estimate with the displacement of the right endpoint. Thus the norm with both left endpoint $j$ and length $n$ fixed is at most

```math
 B_\kappa e^{\kappa v_\kappa|t|-\kappa\max(|j|,|j+n-\ell|)} .
```

The maximum equals $|n-\ell|/2+|j+(n-\ell)/2|$. Sum over $j$ by the triangle inequality to return to any real fiber, and sum the resulting geometric bound over $n\ge m$. For $m\ge 2$, $`u_q=h(q)/\sqrt{\chi_q}`$, this yields

```math
 \|\Pi_{\ge m}e^{tA(q)}u_q\|\le
 K_\kappa e^{-\kappa(m/2-v_\kappa |t|)} .
 \tag{17}
```

For example, using $\sqrt{\chi_q}\ge1$, one may take

```math
 K_\kappa=\frac{2(a+b+1)B_\kappa e^\kappa}{(1-e^{-\kappa})(1-e^{-\kappa/2})}.
```

This argument bounds the tails in each fiber, without averaging the real momentum.

Let $R$ be any coordinate projection retaining all words through length $m$ and a subset of length $m+1$, with no longer words. Write $A_R=RA(q)R$ on its range and $f(q,t)=S(q,t)/\chi_q$. The coupling $(1-R)A(q)R$ can have matrix elements only on lengths at least $m$ on the input side. The same minimum input length holds for $RA(q)(1-R)$. The latter may include cuts inside the length- $m+1$ block, with norm at most $C_0(m+2)$, since each row and column has absolute sum bounded by $2(a+b+1)(m+2)$ from the word rule. Duhamel applied to $Re^{sA(q)}u_q$ and (17), plus the omitted tail, gives

```math
 \|e^{sA(q)}u_q-e^{sA_R}u_q\|
 \le K_\kappa \big(1+C_0(m+2)/(\kappa v_\kappa)\big)
       e^{-\kappa(m/2-v_\kappa|s|)} .
```

Here the second vector is embedded by zero extension. Compare the inner products of the two vectors evolved to $-t/2$ and $t/2$, respectively. Both groups are unitary. We obtain

```math
 \left| f(q,t)-\langle u_q,e^{tA_R}u_q\rangle\right|
 \le 2 K_\kappa\big(1+C_0(m+2)/(\kappa v_\kappa)\big)
        e^{-\kappa(m-v_\kappa|t|)/2}.
 \tag{18}
```

This use of the two half-times is important for the constant. For any $`v>v_*`$ choose $\kappa$ with $`v_\kappa<v`$. The right side is at most $`K_v e^{-c_v m}`$ on $|t|\le m/v$, for some $`K_v,c_v>0`$, uniformly in $q$. In particular for $s$ in a bounded interval $[0,s_0]$ with $`s_0>0`$, $m=\lceil v s_0/\epsilon^2\rceil$ suffices at the requested times. The number of basis words is exponential in $m$. This estimate is for unitary compression by interval length, distinct from the numerical dissipation by number of occupied sites.

## 6. A finite variational criterion at the diffusive scale

Let $\rho_q$ be the spectral probability measure of $-iA(q)$ in $u_q$. It is even by the $Y$ parity conjugation, which fixes $u_q$. For $q\ne0$ close to zero let $\mu_q$ be its pushforward by $\omega\mapsto\omega/r(q)$. The proposal asks whether for a common $`0<D<\infty`$,

```math
 \lim_{\epsilon\downarrow0}\frac{S(\epsilon k,s/\epsilon^2)}{\chi}
   = e^{-Dk^2s}\qquad(k\in\mathbb R,\ s>0).
```

This is equivalent to weak convergence of $\mu_q$ to the centered Cauchy law of scale $D$, with density $D/(\pi(D^2+x^2))$. Indeed, at $k=1$ the characteristic function for scaling by $q^2$ instead of $r(q)$ would converge to $e^{-D|s|}$ by (6), time symmetry and $\chi_q\to\chi$. The characteristic function continuity theorem gives weak convergence and $r(q)/q^2\to1$ preserves it. Reflection handles either sign. Conversely weak convergence gives convergence of characteristic functions also at varying arguments tending to any fixed argument, by tightness, here $s r(\epsilon k)/\epsilon^2\to k^2s$. At $k=0$ use (6).

Two consequences isolate a gap even at zero momentum.

* Tightness of $\mu_q$ forces (1) to be identically one since $t r(u/t)\to0$. Thus $PJ=0$, or $J\in\overline{\mathrm{ran} A(0)}$.
* If $J=A(0)g$ for a domain vector, put $h_c(q)=h(q)-(e^{-iq}-1)g$. By (4)–(5), $`\|A(q)h_c(q)\|\le2r(q)\|g\|`$. Hence

```math
   \|(e^{tA(q)}-1)h(q)\|\le 2\sqrt{r(q)}\|g\|+2|t|r(q)\|g\|.
```

  At $t=s/q^2$, squaring and passing to the proposed limit gives $`2\chi(1-e^{-Ds})\le4s^2\|g\|^2`$. This is impossible for positive $D$ as $s\downarrow0$.

In particular $M(t)$ would have to be unbounded. Indeed if (9) stays bounded, the current measure for $-iA(0)$ has no zero atom and integrates $1/\omega^2$. To see the latter, average $|e^{it\omega}-1|^2/\omega^2$ on $[0,T]$ and use Fatou as $T\to\infty$. Spectral inversion would give such a $g$.

### Two finite bounds and their width

For real $`\lambda>0`$ set

```math
 F(q,\lambda)=\int\frac{\lambda^2}{\lambda^2+\omega^2}\,d\rho_q(\omega)
 =\lambda\int_0^\infty e^{-\lambda t} f(q,t)\,dt .
```

Write $`\mathcal E_m,\mathcal O_m`$ for the even and odd $Y$-parity word spans through length $m$. For $m\ge2$ put $B=A(q)/\lambda$ and define

```math
 \begin{aligned}
 F_m^- &=\max_{w\in\mathcal E_m}
  \left(2\mathrm{Re}\langle u_q,w\rangle-\|w\|^2-\|Bw\|^2\right),\\
 F_m^+ &=1-\max_{w\in\mathcal O_m}
  \left(2\mathrm{Re}\langle Bu_q,w\rangle-\|w\|^2-\|Bw\|^2\right).
 \end{aligned}
 \tag{19}
```

All images in the norms are full images, including outputs of length $m+1$. These are strictly concave quadratic optimizations. For the first, completing the square on the full form domain gives $F$ as the unrestricted optimum, by the scalar multiplier $(1+\omega^2/\lambda^2)^{-1}$. For the second the unrestricted maximum is $1-F$ by the extra factor $\omega^2/\lambda^2$ in the spectral integral. Parity holds for the optimizers since $B$ reverses parity and $`B^*B`$ preserves it. Thus $`F_m^-\le F\le F_m^+`$ and both bounds improve monotonically with $m$.

In finite dimensions the same calculation shows that $F_m^-$ equals the $\lambda$-weighted Laplace transform of the compressed autocorrelation on $`\mathcal E_m\oplus\mathcal O_{m+1}`$ and $F_m^+$ equals the corresponding transform on $`\mathcal E_{m+1}\oplus\mathcal O_m`$. Indeed the two trial spaces have their entire opposite-parity images in the indicated companion spaces, and $`Bu_q\in\mathcal O_2`$. Apply (18) through time $m/v$, then bound the remaining absolute difference by 2. This gives

```math
 0\le F_m^+-F_m^-\le
 2K_v e^{-c_v m}+4e^{-\lambda m/v}.
 \tag{20}
```

In particular the truncation error vanishes at $\lambda=z r(q)$ for any fixed $`z>0`$ as soon as $m r(q)\to\infty$.

### A countable test with no a priori mixing assumption

For integers $n\ge2$ put

```math
 q_n=2\arctan(1/(2\sqrt n)),\quad r_n=4/(4n+1),\quad
 m_n=n\lceil\log_2(n+1)\rceil,\qquad z_j=1+1/j\quad(j=1,2,\ldots).
```

The problem has a positive answer **if and only if** there is a common $`0<D<\infty`$ such that

```math
 \lim_{n\to\infty} F^-_{m_n}(q_n,z_j r_n)=\frac{z_j}{z_j+D}
 \qquad\text{for every }j .
 \tag{21}
```

Either side of the bracket gives the same criterion. Each test value is rational. The phase is $(4n-1+4i\sqrt n)/(4n+1)$. Solve (19) with $h(q_n)$ in place of $`u_{q_n}`$ and divide the quadratic maximum by $`\chi_{q_n}`$. The coefficients lie in $\mathbb Q(i\sqrt n)$ and the resulting real scalar lies in $\mathbb Q$.

To prove the criterion, (20) first removes the cutoff. For $`q_{n+1}\le q\le q_n`$, the difference of the two normalized time correlations at $q,q_n$ is bounded by $C(1+|t|)|q-q_n|$ by (4), Duhamel and smoothness of $u_q$. The gap is $O(n^{-3/2})$ and $r(q)\asymp1/n$. Integrating at $\lambda=z_j r(q)$ gives $O_j(n^{-1/2})$. Changing this $\lambda$ to $`z_j r_n`$ costs $o(1)$ uniformly, since $\lambda\partial_\lambda$ of the spectral multiplier is bounded and $r(q)/r_n\to1$. Thus the sequence suffices for all $q\to0$.

For $x\sim\mu_q$, $F(q,zr(q))$ is the expectation of $z^2/(z^2+x^2)$. Its value in the Cauchy law is $z/(z+D)$ by the Laplace transform of $e^{-D|t|}$. Conversely push forward by $y=1/(1+x^2)$ and take any weak subsequential limit on $[0,1]$. Its integrals of $z^2 y/(1+(z^2-1)y)$ agree with the Cauchy pushforward at $z=z_j$. After dividing by $z^2$ these are analytic near $z^2-1=0$. The power series determines all positive moments and the mass is one. Polynomial approximation proves equality of measures. There is no atom at $y=0$, so no escape to infinite frequency, and evenness recovers the whole law on $\mathbb R$. This proves weak convergence and the full unaveraged equivalence.

## 7. An equivalent optimal error curve for the energy current

The same current approximation problem that gives (8) admits a more precise formulation at the diffusive scale. Keep the explicit $`q_n,r_n,m_n`$ above. Define a dimensionless squared norm budget $`0<\beta<1`$ and set

```math
 R_n(\beta)=\min\left\{
 \frac{\|J-A(q_n)g\|^2}{r_n\chi_{q_n}}\ :\quad
 g\in\mathcal E_{m_n},\quad
 \frac{r_n\|g\|^2}{\chi_{q_n}}\le\beta\right\}.
 \tag{22}
```

Again take the full output of the commutator. Budget 1 permits zero error by (5). At smaller budgets the growth of a possible approximate inverse matters.

**The Gaussian limit holds with $`0<D<\infty`$ if and only if for all $`x>0`$**

```math
 \lim_{n\to\infty} R_n\!\left(\frac{x+2}{2(1+x)^2}\right)
   =D^2\frac{x^3}{2(1+x)^2}.
 \tag{23}
```

The statement for positive rational $x$ suffices by monotonicity and continuity of the proposed curve. In particular if the shape holds, $`D^2=8\lim_n R_n(3/8)`$. Checking only this one point would leave the shape unresolved.

To prove the claim, for $`p>0`$ penalize the squared norm budget in (22) with multiplier $p$, minimizing the sum of the two normalized quantities (the second multiplied by $p$) over all $`g\in\mathcal E_{m_n}`$. Call this minimum $H_n(p)$. With $q=q_n$, substitute $`w=u_q-(e^{-iq}-1)g/\sqrt{\chi_q}`$. The minimized expression becomes

```math
 \|A(q)w\|^2/r_n^2+p\|u_q-w\|^2.
```

Consequently (19) gives the exact identity

```math
 H_n(p)=p\left(1-F^-_{m_n}(q_n,\sqrt p\,r_n)\right)
       =\inf_{0\le\beta\le1}\big(R_n(\beta)+p\beta\big),
 \tag{24}
```

using the same definition at the endpoints. Budgets above 1 cannot improve the infimum. The minimizer is unique by strict convexity.

Under Gaussian convergence, Section 6 yields $H_n(p)\to H(p)=pD/(\sqrt p+D)$ for every $`p>0`$. If $b_n(p)$ is the budget used by the minimizer, evaluating that vector at $p\pm h$ bounds $b_n(p)$ between the forward and backward difference quotients of $H_n$ for $`0<h<p`$. Thus $b_n(p)\to H'(p)$. At $p=D^2 x^2$ we have

```math
 H'(p)=\frac{x+2}{2(1+x)^2},\qquad
 H(p)-p H'(p)=D^2\frac{x^3}{2(1+x)^2}.
```

For $\beta=H'(p)$, (24) gives $`\liminf_n R_n(\beta)\ge H(p)-p\beta`$. For the upper bound, the minimizer at fixed $`p'>p`$ eventually costs less than $\beta$ in squared norm budget because $H'$ is strictly decreasing. Its residual tends to $H(p')-p'H'(p')$. Let $p'\downarrow p$.

Conversely the curve $R$ on the right of (23), parametrized by $\beta=H'(p)$, satisfies $R'(\beta)=-p$, with $R(0+)=\infty$ and $R(1-)=0$. Hence $R(\beta)+p\beta$ has minimum $H(p)$ at the stated interior budget. Taking this fixed trial budget in (24) gives $\limsup H_n(p)\le H(p)$. For the lower bound pass to a subsequence along which minimizing budgets converge. If their limit is interior, sandwich $R_n$ between its values at fixed nearby budgets and use continuity. A limit of 0 is impossible by the same one-sided argument and $H_n(p)\le p$. A limit of 1 would give lower limit at least $`p>H(p)`$. This proves convergence in (24), hence (21) and the desired equivalence.

**Scope.** Equations (21) and (23) are reductions. I have not established their limiting values. Even vanishing of (8) remains open here. The speed bound and the explicit current residual exclude part of the possible ballistic behavior, while leaving room for both nonzero ballistic weight and a range of slower transport laws.

## Appendix. Integer certificate and replay

The following entries are in reading order, first the numerator of $\gamma$ and then the 233 numerators of the multipliers in Section 3. The common denominator is $10^{30}$. The table and the integer recurrence in Section 2 specify the finite computations independently of any optimizer.

<details>
<summary>All 234 integers</summary>

```text
 1792658508805769202411834536109  -468955876641077003597125726031
 -124060114898557820382703232394  -674345659885276779552530482169
   38424868746228901029012623021   390170556635334807584488486838
 -288717020654594367671988103648   -19744459862596217452885481290
   88005942681597314183032117463   -98414169103067841931778688102
    9390478515444186844990698633    44636137918239272657758471293
   22070838303451561257067531685    70923711341371815556572428288
 -166539336745159426231583193027   -24323406265477657057896046200
    5366908424929759058617789153   -79069185449745141481009357925
   61960470736267836235727190622    55359897616792923165378053105
   50209815256325593579104585048    14084883119765085948077145961
    7104919589814407198354778300   207107389992905609401135719836
 -214424877350842713227553924063    57365619786272348997905179097
 -101313021106731611453919634772    35285941502291959860215826522
   57468643675007797408149458560    -2243818558903173776731072651
    2651278414233768111926526369   147469974060740988000707298835
   15116334868823294488764294702   -56544179910915948206112875028
   17820977385488958601633959073   121209688780514732101330555310
 -205241827345996492816550423560    99985601711566105593837586650
  -39279676897922953654431709475   -45257249432743720891946892452
   -7403177652359343359233014304    54969561532254586671111022042
   12764539825373475117119712788   242975476280111039100149635019
   62376461431977080719920443483  -104685988402964516902711921565
  -26827341757201258249505812152   -80323264403888035533445465213
  -28834682983123899787300990891    27871831190348361583000464482
 -226379711391008855193640620280  -152546165267643636391637689436
  -36817446778471625120565981296    93303002736432724846794668320
  -69934056065082276662799713318   -12735371437431621733822983418
   41169641130640231299851611945   196951162375869272589213523326
  -31286173027089725137816095340   -18711251187328514554515633788
  -44357451436821004125487633303    23397423939257235149942459322
    8375723996530183653099375904  -219217812553160585812248882315
  -28789849731288497558814947933   123281120223246089067063534711
 -167859222079585180404856234637  -161620656424264870556277691765
   -9958165924356872581590512496   231722670537851834836806368440
 -168056581385933350836436269550  -161983328820424448727619672854
   99194160139345708172474488004    57478078008022081515019810709
   20243814676618109288109232628    86346093588842153723637827465
  172249333853175510757932944110   -56486365261465545082437620806
  -57530421783066314833647425782    61257070100373498311640159824
   33673109046764288490043349415   -79140465330622758711215850837
   39472537454269812253252427114    52495200510336733381681674371
 -419621585065339316212956236414   -88464653321338880787379659797
   39441524849546799793605558595    20463704354180108007300212597
  -13087340599464825321100308744    79008090616888116186904748201
  120418888800588265712601265066   -87283122667979492297109066187
    5540749504216181635710946268   -64948564647698289203723798082
  -15191160498670754969274015068   143231159032765647334439240011
  132861624519517395603368270358   -98064568933050482337518625576
  -31399431814600836439395229024  -114364998370219096074688350224
 -116976414770702818107852800913   -71209271533564624487876368548
  -14395356466684280100342086524    11342137557639379029426115890
 -442512689794130383922816725484  -235693061941058376841741492097
  -64187195047400792475218600116    53830248376076457503702339933
  -17187473378079006705116768037   -81010443819013567882696036302
    2766230938280400412530156857  -234125979172004657819416435890
   20647057817960807072240875641   108174866168078848609154507284
    1854962096754652974293975503   127473936544939358905219300389
   38940701771761642659507367363   402032254708795448808053263498
   65203892763297600217602890115    95980853426161650156123899893
 -171725695285822261200811196391   -69480538153223491512414921617
  -11347290260043815191879474287   155137790094532840824860215129
   59487115920332567249399154587   -25221682673352041357669096005
 -209613485851738285970232002020  -262855153664393480251495206711
  -89005319653188187916885393221   170253283948581300220236761328
   80922814685876148726387878060  -181227930573947069936154368780
  -78980876103761442042223375851   156081001119523798165868724345
  483467066038489828774634916333   122823063297059392438846359240
    6639517162079838052089187332   242237688233197513874177787235
   68610833021698887940711042159   -75400367708904792191752268001
   45553674205979796621583932600  -226344759063393072571028527281
   37551283895303151544145099408  -107409735260321305514603993395
  -36148091144257085302752277614   -31758489204782474928314255156
  126903066093023585033189189386  -180111636182322870841302843648
  138123358931184754702728471051  -312437762245553083160736681578
  101475350220737813762479475384   277015607062321469284810997601
  -39649199215097419905871222643  1869308051132831008895683922084
  428670091996285938189833338190  -717796955648313217486525932076
 -384362123040448145040425127787     -649849396432350494378355939
    -526911619856305456242151085    77355243567134027574518617937
  280268078660752355577872480455    57916745744642856181233240919
   47905039156624101504075505196   -34199217225254688522702246498
  -63919353274161085087340586497    -8328611467070509836285145109
   23406371691970265460368525916   283428967327495866798816447075
  508948444883042632659964332077    74373410586993533620068334975
  -54769434805559407476522132334   -35290822081875402119365564356
   67399532099417810938631755216  -211866546784277951077044952784
  -78888641339447357032980153210  -655120022109744646109577904679
 -176394508756746318550619967161 -1859940591155730176315181642461
 -246176041587263151696846318215   -89034077845269464696575689507
 -167297838568233466311898220067   486528147520296843226875105118
   54603944317400743663855987752  -106836362298294722209088436990
  -40077415079658331419442925394   104205669546110848161393586643
    1199490996706557782660614231   179122796154339183492108499557
  303959294469037301924634270874   315564296337682179318927761512
   71084912791502867443112154755   -42581361944697100747736784259
  119897198080456971560971463687   -81431429627013276149001274234
   22313558903022105435224489652   317342629201617882157562847169
  397191969190264886711200441389  -650195214093315037131354473088
 -248221501537021599989798943460  -514632993894022375430966890042
 -367957253106586033189545057449   184784376344922237839861273035
   90310886858863529945657106461  -756463388934952732855652115617
   -4990992784695978905817625129   503702552596728285757232445259
  152352343925132610831503020692   207000129252262684669283630143
   40443249811572732266393420456  -155121563661627165381336410713
   66781033973657276518421468507    91869134172903152999449487566
   97038692061518981738654547107   -51129272188600650036286783040
   26977042644034193875920732073    25236956841811962004702885320
   59211275091169103028271305397  -126499398239086438237908733221
  453077057270231564660672091616  -133929061867167596289465927357
  136341239046544911376834145563  -286250662591171994325118395927
 -116680554539636591411276976764  -462461276807441723508766184893
 -183651957176043569424456749534   339436461790580786698130026467
  167341453543058547055626328047  -225060789447456448373752699972
 -120196961927870887048296833015    25154468968359538077857289783
   -7004658646488071860233773799   589630181715528008971365968867
   37073595224842587868536667669  -580972017867494760218263157897
```

</details>

The accompanying standard-library verifier uses Python 3.10 or later. A single-threaded replay is

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 verify_all.py > verification_output.txt
```

It rejects optimized mode, compares the word rule with independent Pauli multiplication, checks the continuity equation, and compares all prefix forms against sample full evolutions at four phases at the derivative level. It verifies (14) and (15), rejects the same certificate with its speed lowered to $1.79$, and reconstructs the ten-site trial and its full eleven-site residual. These are finite checks. The infinite-volume estimates and limit arguments are analytical.
