# Can a planar medium be identified from the waves it sends straight back?

[The proposal](proposal.md) asks whether complex returns from plane waves at every positive frequency and every direction determine a bounded scalar contrast. The answer sought is a proof of injectivity or an exact pair of distinct media with identical data.

**The general problem remains open in the literature checked.** This note gives a way to rule out some proposed counterexamples. It also gives a pair that passes every one of those tests and still produces different returns.

- [Sources and equation checks](sources.md) identify the open question, the optical interpretation and two-dimensional low-frequency details.
- [Research log](log.md) records the search for later results and duplicates.
- [Verifier](verify_all.py) and [recorded output](verification_output.txt) reproduce the algebra below. The analytic arguments require review.

## Replay

Run from this directory with standard Python 3. No installation, input data or network is needed.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -B -IS -W error verify_all.py
python3 -B -IS -W error verify_all.py | diff -u verification_output.txt -
```

The first command after the export prints the results. The comparison should be silent. The verifier refuses optimized Python so that assertions remain active. It also runs eight deliberately failing tests.

## What the first two moments tell us

Use a disk $D$ centered at zero of radius $`R>0`$ containing both supports, with contrasts allowed to reach the boundary. Let $p_\theta(x)=e^{ik\theta\cdot x}$. In the normalization of [Guo and Liu, pp. 3–4](https://arxiv.org/pdf/2604.25583v1#page=3), put

```math
\begin{aligned}
G_k(x)&=\tfrac{i}{4}H_0^{(1)}(k|x|), &
T_k f(x)&=\int_D G_k(x-y)q(y)f(y)\,dy,\\
u&=(I-k^2T_k)^{-1}p_\theta, &
F_q(\theta,k)&=\frac{B_q(\theta,k)}{k^2 e^{i\pi/4}/\sqrt{8\pi k}}
=\int_D q(x)p_\theta(x)u(x)\,dx .
\end{aligned}
```

The second plane-wave factor has a **plus** sign because the observation direction is $-\theta$. No complex conjugation is taken. For small positive $k$, the [Hankel series](sources.md#kernel-check) bounds the kernel by $C_R(1+|\log k|+|\log |x-y||)$ on the disk off the diagonal. The spatial logarithm is uniformly integrable there by polar coordinates around $x$. Thus $T_k$ on bounded functions has norm $O(1+|\log k|)$. Write $L_k=1+|\log k|$. For small enough $k$, the norm of $k^2T_k$ is below $1/2$. The geometric series then gives

```math
A_k=(I-k^2T_k)^{-1}-I,\qquad
\lVert A_k\rVert_{\infty\to\infty}=O(k^2 L_k).
```

Consequently $`F_q=\int_D q p_\theta^2+O(k^2L_k)`$, uniformly in angle. Expanding the exponential yields

```math
F_q(\theta,k)=\int_D q(x)\,dx
+2ik\int_D(\theta\cdot x)q(x)\,dx+o(k).
```

Equal data force the difference $`d=q_1-q_2`$ to have zero mass and zero first moments, using the two coordinate directions. If $`d=c+a x_1+b x_2`$ on $D$, averaging $`d,x_1d,x_2d`$ gives $(c,R^2a/4,R^2b/4)$. Indeed, odd moments vanish by reflection and the mean of $|x|^2$ is $R^2/2$, split equally between coordinates. This proves the full-data affine case of [Theorem 2.1](https://arxiv.org/pdf/2604.25583v1#page=3). The unit disk matrix has determinant $1/16$.

## A test at every angular order

The following deduction from the integral equation is included for review. No priority claim is made. Let $\theta=(\cos t,\sin t)$ and $`z=x_1+i x_2`$. For $m\ge 0$ take the angular average of $e^{imt} F_q(\theta,k)$, denoted by $C_m(k)$. Then

```math
\lim_{k\downarrow0}\frac{m!}{(ik)^m} C_m(k)
=\int_D z^m q(x)\,dx .
```

To see this, use $2\theta\cdot x=z e^{-it}+\bar z e^{it}$. In $p_\theta^2$, every Taylor term of degree below $m$ has zero weighted average. The degree $m$ term contributes exactly $(ik)^m z^m/m!$. The higher terms are uniformly $O_m(k^{m+1})$ for fixed $R$.

It remains to control scattering beyond this term. In $`\int_D q p_\theta A_k p_\theta`$, expand both plane waves through degree $m$. The operator $A_k$ is independent of the angle. A product of degrees $a,b$ has no angular frequency larger than $a+b$ in magnitude, even after applying $A_k$ to the second factor. All terms of total degree below $m$ therefore drop out. The remaining finite sum is $`O_m(k^m\lVert A_k\rVert)`$ and terms containing a Taylor remainder are $`O_m(k^{m+1}\lVert A_k\rVert)`$. After division by $k^m$ they vanish. Reversing the sign of the angular weight gives the same identity with $\bar z^m$. This works for complex $q$.

In particular, a difference that is a harmonic polynomial on $D$ and zero outside is determined. Such a polynomial is a sum of powers of $z$ and $\bar z$ since $`\Delta=4\partial_z\partial_{\bar z}`$ excludes mixed terms. Its conjugate is another such sum, so the moment identities give $\int_D d\bar d=0$. This argument makes no claim for arbitrary polynomials.

## Why vanishing moments are insufficient

Compare the background $q_2=0$ to $q_1=q=|z|^2-1/2$ on the unit disk and zero outside. Both are admissible. Write $s=|z|^2$ and $\langle f\rangle=\pi^{-1}\int_D f$. For radial functions this is $\int_0^1 f(s)\thinspace ds$. The mean of $q$ is zero and $\langle q^2\rangle=1/12$. Angular integration kills every nonconstant harmonic moment.

Nevertheless the two returns differ. To compute the first nonzero coefficient, expand the resolvent through one interaction. Its remaining contribution to $F_q$ is $O(k^4 L_k^2)$. In the interaction term, replacing both plane waves by one costs $O(k^3 L_k)$. By the kernel expansion, $T_k1$ tends uniformly on $D$ to

```math
w(x)=-\frac{1}{2\pi}\int_D\log|x-y|\,q(y)\,dy .
```

Indeed the spatially constant part of the kernel multiplies zero mass. The residual after subtracting this constant and the logarithmic kernel is $O(k^2 L_k)$ uniformly since $r^2|\log r|$ is bounded for $`0<r\le 2`$.

This radial potential vanishes outside the disk. The circular average of $\log|x-y|$ for $`|x|>|y|`$ is $\log|x|$, by the mean value property. The kernel has unit source for $-\Delta$ by its flux on a circle. Inside, $w=-(1-s)^2/16$ solves $-4(sw''+w')=s-1/2$ with value and radial derivative zero at the boundary. The glued function agrees with the potential since the difference is harmonic on the plane and zero outside. Primes here denote derivatives with respect to $s$.

In the plane-wave term the constant and linear moments vanish. The quadratic coefficient averages to $-2\langle(\theta\cdot x)^2 q\rangle=-\langle s q\rangle$ by rotation symmetry. Combining terms gives

```math
\lim_{k\downarrow0}\frac{F_q(\theta,k)}{\pi k^2}
=-\langle s q\rangle+\langle q w\rangle
=-\frac1{12}+\frac1{192}=-\frac5{64}.
```

This is nonzero, whereas the background has identically zero return. The pair demonstrates exactly why the moment test cannot certify equality.

## Screening a polynomial difference

For the unit disk, pass a nonempty JSON list of rows `[a,b,c,d,h]`. Each row represents $(c+id)z^a\bar z^b/h$. Use integers with nonnegative exponents, positive denominator, a nonzero coefficient and distinct exponent pairs. The polynomial denotes the **difference** on the disk, extended by zero outside. A centered disk of radius $R$ can be rescaled by substituting $z=R\zeta$ before encoding.

```sh
printf '%s\n' '[[2,0,1,0,4],[0,2,1,0,4]]' > quadrupole.json
python3 -B -IS -W error verify_all.py --screen quadrupole.json
printf '%s\n' '[[1,1,1,0,1],[0,0,-1,0,2]]' > radial.json
python3 -B -IS -W error verify_all.py --screen radial.json
```

The first example exits 1 with two nonzero normalized moments. The radial example exits 0 with `UNDECIDED`. Invalid input exits 2. The program checks neither passivity of the individual media nor full scattering solutions.

For signed test index $m$, multiply by $z^m$ if $m\ge0$ and by $\bar z^{-m}$ otherwise. A monomial with exponents $a,b$ contributes only at $m=b-a$, where its disk average after multiplication is $1/(1+\max(a,b))$ times its coefficient. This finite rule handles all integer indices. The self-test independently expands monomials in Cartesian coordinates, using reflection for odd powers and the polar-coordinate average

```math
\langle x_1^{2a}x_2^{2b}\rangle
=\frac{(2a)!(2b)!}{4^{a+b}a!b!(a+b+1)!}.
```

The radial factor is $1/(1+a+b)$. Repeated integration by parts in the first quadrant reduces the angular factor by $(2a-1)/(2a+2b)$ when lowering $a$ by one, and likewise for $b$, starting from one for the normalized constant. The cross-check covers 25 exponent pairs and 11 signed indices, including complex coefficients.
