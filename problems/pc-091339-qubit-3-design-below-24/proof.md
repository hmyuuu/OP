# An exact equal-weight qubit 3-design needs at least 23 gates

**Problem.** OP-0065, issue #12150: *Can fewer than 24 rotations form an exact qubit 3-design?*

**Status: PARTIAL RESULT.** The sizes $N=21$ and $N=22$ are excluded. The size $N=23$ is not decided.

**Contributor.** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

A gate is $U=r_0I+i(r_1X+r_2Y+r_3Z)$ with $r\in S^3\subset\mathbb R^4$, up to sign. The gates $r_1,\dots,r_N$ form an exact unitary 3-design if and only if

$$\frac1N\sum_{j=1}^N f(r_j)=\int_{S^3}f\qquad\text{for every homogeneous polynomial } f \text{ of degree } 6. \tag{1}$$

Since $|r|^2=1$ on $S^3$, (1) then also holds for every even polynomial of degree at most 6. All weights are $1/N$. Repeated gates are allowed below, so the results are slightly stronger than needed.

Put $x_{ij}=r_i\cdot r_j$ and

$$K(x)=32x^3-12x .$$

**Theorem 1 (complementary vectors).** Let $N=20+r$ with $r\ge1$. Unit vectors $r_1,\dots,r_N\in S^3$ satisfy (1) if and only if there are unit vectors $u_1,\dots,u_N\in\mathbb R^{r}$ with

$$r\;u_i\cdot u_j=-K(r_i\cdot r_j)\qquad\text{for all } i\ne j. \tag{2}$$

There is no design with $N\le20$.

**Theorem 2.** There is no design with $N=21$. *(Proof by hand.)*

**Theorem 3.** There is no design with $N=22$. *(Computer-assisted proof in exact integer arithmetic.)*

**Corollary.** The smallest exact equal-weight qubit 3-design has 23 or 24 gates.

The upper value 24 is the Clifford group. The lower bound in Scott's Table I [1] is 21. A weighted design with 23 points exists ([1], Table I, [2]). So a bound of 24 would have to use the equal weights again.

**What is not proved.** Nothing here decides $N=23$. Section 8 gives only necessary conditions.

## 2. The complementary projection (proof of Theorem 1)

Let $H$ be the space of homogeneous cubic polynomials on $\mathbb R^4$, restricted to $S^3$. Its dimension is $\binom63=20$. It is the sum of the harmonics of degree 1 and 3. The harmonics of degree $k$ on $S^3$ have the reproducing kernel $(k+1)U_k(x)$, where $U_k$ is the Chebyshev polynomial of the second kind. So the reproducing kernel of $H$ is $2U_1(x)+4U_3(x)=4x+(32x^3-16x)=K(x)$, and $K(1)=20$.

Let $\varphi_1,\dots,\varphi_{20}$ be an orthonormal basis of $H$. Let $\Phi$ be the $N\times20$ matrix with entries $\varphi_a(r_j)$. Then $G:=\Phi\Phi^T$ has the entries $K(x_{ij})$.

*Design implies (2).* The products $\varphi_a\varphi_b$ are homogeneous of degree 6. By (1), $\Phi^T\Phi=N\,I_{20}$. This needs $N\ge20$. Also $G^2=NG$, so $G/N$ is a projection of rank 20. Hence $P=I-G/N$ is a projection of rank $r=N-20$. Its entries are

$$P_{ii}=1-\frac{20}N=\frac rN,\qquad P_{ij}=-\frac{K(x_{ij})}N\quad(i\neq j).$$

Write $P=WW^T$ with $W$ of size $N\times r$. The rows of $W$ have squared length $r/N$. Put $u_i=\sqrt{N/r}\,W_i$. This gives (2).

*(2) implies design.* Let $E$ be the Gram matrix with entries $r\,u_i\cdot u_j$. By (2), and because $K(1)+r=N$, we have $G+E=N I$. So $G$ and $E$ commute. Also $\operatorname{rank}G\le20$ and $\operatorname{rank}E\le r$. On $\ker E$, of dimension at least 20, $G$ equals $N$. On $\ker G$, of dimension at least $r$, $G$ equals 0. These dimensions add to at least $N$. So $G$ has the eigenvalue $N$ exactly 20 times, and otherwise 0. Then the $20\times20$ matrix $\Phi^T\Phi$ equals $N I$. The products of two cubic forms span the forms of degree 6, so (1) holds.

*The case $N=20$.* Here $P=0$, so $K(x_{ij})=4x_{ij}(8x_{ij}^2-3)=0$ for $i\ne j$. So $x_{ij}^2\in\{0,\frac38\}$. The average of $x^2$ over $S^3$ is $\frac14$. By (1), $\sum_{j\ne i}x_{ij}^2=\frac{20}4-1=4$. This needs $4/\frac38=\frac{32}3$ neighbours with $x^2=\frac38$. This is not an integer. ∎

The averages of $x^2,x^4,x^6$ on $S^3$ are $\frac14,\frac18,\frac5{64}$. So for every $i$ in a design

$$\sum_{j\ne i}x_{ij}^2=\frac N4-1,\qquad \sum_{j\ne i}x_{ij}^4=\frac N8-1,\qquad \sum_{j\ne i}x_{ij}^6=\frac{5N}{64}-1. \tag{3}$$

## 3. The case $N=21$ (proof of Theorem 2)

Here $r=1$ and $u_i=\pm1$. Replace $r_i$ by $u_ir_i$. This changes no gate. Since $K$ is odd, (2) becomes $K(x_{ij})=-1$ for all $i\ne j$. So every $x_{ij}$ with $i\ne j$ is a root of

$$32x^3-12x+1=0. \tag{4}$$

Put $y=2x$. Then $4y^3-6y+1=0$. The possible rational roots are $\pm1,\pm\frac12,\pm\frac14$. None of them is a root. So the cubic is irreducible over $\mathbb Q$.

Let $\alpha_1,\alpha_2,\alpha_3$ be the roots of (4). Fix $i$. Let $n_a$ be the number of $j\ne i$ with $x_{ij}=\alpha_a$. Then $n_1+n_2+n_3=20$. By (3),

$$n_1\alpha_1^2+n_2\alpha_2^2+n_3\alpha_3^2=\frac{21}4-1=\frac{17}4 .$$

The Galois group of an irreducible cubic contains a cyclic permutation of its roots. Apply its three powers to this equation and add. The right side is rational, so

$$(n_1+n_2+n_3)(\alpha_1^2+\alpha_2^2+\alpha_3^2)=\frac{51}4 .$$

By Vieta, $\sum\alpha_a=0$ and $\sum_{a<b}\alpha_a\alpha_b=-\frac{12}{32}$. So $\sum\alpha_a^2=\frac34$. The left side is $20\cdot\frac34=15$. But $15\ne\frac{51}4$. This is a contradiction. ∎

## 4. Sum rules with two or three fixed points

Let $r_1,r_2,r_3$ be three points of a design with Gram entries $t=x_{12}$, $y=x_{13}$, $z=x_{23}$. Let $p(b,c,d)=\sum_e p_e\,b^{e_1}c^{e_2}d^{e_3}$ be a polynomial whose monomials all have even degree at most 6. Then $r\mapsto p(r\cdot r_1,r\cdot r_2,r\cdot r_3)$ is an even polynomial of degree at most 6. By (1),

$$\sum_{j\ge4}p(x_{1j},x_{2j},x_{3j})=A_p(t,y,z):=N\int_{S^3}p-p(1,t,y)-p(t,1,z)-p(y,z,1). \tag{5}$$

The integral is a polynomial in $t,y,z$. For a monomial of degree $2m$ it is the sum, over all pairings of its $2m$ factors, of the products of Gram entries, divided by $4\cdot6\cdots(2m+2)$. This is Wick's formula for a Gaussian vector in $\mathbb R^4$, divided by the radial moment.

In the same way, for two fixed points and a polynomial $q(b,c)$ of this type,

$$\sum_{j\ge3}q(x_{1j},x_{2j})=B_q(t):=N\int_{S^3}q-q(1,t)-q(t,1). \tag{6}$$

*Use.* If $B_q(t)<0$, some $j\ge3$ has $q(x_{1j},x_{2j})<0$. If $A_p(t,y,z)<0$, some $j\ge4$ has $p(x_{1j},x_{2j},x_{3j})<0$.

## 5. $N=22$: angles instead of overlaps

Now $r=2$ and the $u_i$ are unit vectors in the plane. Write $u_i\cdot u_j=\cos\omega$. Then (2) says $K(x_{ij})=-2\cos\omega$. In particular $|K(x_{ij})|\le2$.

**Three branches.** The set $\{x\in[-1,1]:|K(x)|\le2\}$ consists of three intervals. With $\kappa=\frac{\sqrt3-1}4$ and $\lambda=\frac{\sqrt3+1}4$ they are

$$[\tfrac12,\lambda],\qquad[-\kappa,\kappa],\qquad[-\lambda,-\tfrac12],\qquad \kappa\approx0.1830,\ \lambda\approx0.6830 .$$

This follows from $K(x)+2=2(2x-1)(8x^2+4x-1)$ and $K(x)-2=2(2x+1)(8x^2-4x-1)$. On each interval $K$ is strictly monotone. So $K(x)=-2\cos\omega$ has exactly one root in each interval. Call the roots $\rho_0(\omega),\rho_1(\omega),\rho_2(\omega)$, in the above order. They are even functions of $\omega$ with period $2\pi$.

**Lipschitz constants.** Differentiation gives $\rho'(\omega)^2=\dfrac{4-K^2}{K'^2}$ at $x=\rho(\omega)$, with $K'=96x^2-12$. Put $s=x^2$.

- $\frac1{36}K'^2-(4-K^2)=16s\big((8s-2)^2+1\big)\ge0$. So $|\rho_i'|\le\frac16$ for all $i$.
- On $[\frac14,\lambda^2]$ the polynomial $\frac9{1024}K'^2-(4-K^2)$ in $s$ is positive. The verifier proves this with rational interval arithmetic. So $|\rho_0'|,|\rho_2'|\le\frac3{32}$.

**The closest pair.** Let $r_1,r_2$ be a pair with the largest value of $|x_{ij}|$. By (3) with $N=22$, $\sum_{j\ne i}x_{ij}^4=\frac74$ and $\sum_{j\ne i}x_{ij}^6=\frac{23}{32}$. Their ratio is $\frac{23}{56}$. So $\sum_{j\neq i}x_{ij}^4\,(x_{ij}^2-\frac{23}{56})=0$, and not all $x_{ij}$ are 0. Hence some $x_{ij}^2\ge\frac{23}{56}$. Choose signs so that $t=x_{12}>0$. Then

$$t^2\ge\tfrac{23}{56},\qquad |x_{ij}|\le t\ \text{ for all } i\ne j. \tag{7}$$

Since $t>\frac12$, $t=\rho_0(\varphi)$ for one $\varphi\in[0,\pi]$. The function $\rho_0$ increases on $[0,\pi]$. The lower bound for $t$ forces $\varphi>111^\circ$.

**Coordinates.** Rotate and reflect the plane so that $u_1$ has angle 0 and $u_2$ has angle $\varphi$. The sign of each other $r_j$ is free. A change of this sign also changes the sign of $u_j$. So $u_j$ has an angle in $[0,\pi)$. For a third point with angle $\theta$ and a fourth point with angle $\omega$:

$$y=\rho_i(\theta),\ z=\rho_j(\theta-\varphi);\qquad b=\rho_{a}(\omega),\ c=\rho_{a'}(\omega-\varphi),\ d=\rho_{a''}(\omega-\theta). \tag{8}$$

There are 9 branch pairs $(i,j)$ and 27 branch triples $(a,a',a'')$.

**Admissible points.** A real configuration also satisfies the following conditions.

- $|y|,|z|,|b|,|c|,|d|\le t$, by (7).
- Every $3\times3$ Gram determinant is $\ge0$.
- The $4\times4$ Gram determinant is $\ge0$.

## 6. $N=22$: the exclusion scheme

Let $\mathcal I=[\varphi_-,\varphi_+]$ be an interval of closest-pair angles. A **certificate** for $\mathcal I$ consists of a polynomial $q(b,c)$ and a finite list of boxes. Each box is a branch pair $(i,j)$, an interval $\Theta$ for $\theta$, and a polynomial $p(b,c,d)$. It has these properties:

- **(C1)** $B_q(\rho_0(\varphi))<0$ for all $\varphi\in\mathcal I$.
- **(C2)** $q(y,z)>0$ for every admissible third point (8) with $\varphi\in\mathcal I$ that lies in no box.
- **(C3)** For each box, $A_p(t,y,z)<0$ for all $\varphi\in\mathcal I$ and $\theta\in\Theta$.
- **(C4)** For each box, $p(b,c,d)>0$ for every admissible fourth point (8) with $\varphi\in\mathcal I$, $\theta\in\Theta$, $\omega\in[0,\pi]$.

**Lemma 4.** If $\mathcal I$ has a certificate, no design with $N=22$ has its closest-pair angle in $\mathcal I$.

*Proof.* By (C1) and (6), some third point has $q<0$. By (C2) it lies in a box. Call it $r_3$. By (C3) and (5), some $j\ge4$ has $p(x_{1j},x_{2j},x_{3j})<0$. This contradicts (C4). ∎

## 7. $N=22$: the certificate (proof of Theorem 3)

The file `verify_all.py` contains certificates for 34 intervals. They cover $[111^\circ,180^\circ]$ without gaps. Together they contain 750 boxes for third points. The polynomials $q$ and $p$ have integer coefficients, up to the common factors $2^{-24}$ and $2^{-15}$. The coefficients were found with a floating-point linear program. This step is only a search. The proof uses only (C1)–(C4), which are checked as follows.

1. **Angles.** All angles are multiples of $\frac1{64}$ of a degree. The program encloses $\pi$ and the cosines with 120-bit integers.
2. **Roots.** Each value $\rho_i$ on the grid is an integer $X$ in units of $2^{-28}$. An exact sign change of $K$ between $X-1$ and $X+1$, inside an interval where $K$ is monotone, proves that the root is within one unit.
3. **Boxes.** For an angle box with half-widths $h_\varphi,h_\theta,h_\omega$, the constants of Section 5 bound the changes. For example $d$ changes by at most $L_{a''}(h_\omega+h_\theta)$, with $L_1=\frac16$ and $L_0=L_2=\frac3{32}$.
4. **Lower bounds of polynomials.** On a box with centre $X$ and radii $R$, Taylor's theorem gives
$$f\ \ge\ f(X)-\sum_k|\partial_kf(X)|R_k-\tfrac12\sum_{k,l}|\partial_k\partial_lf(X)|R_kR_l-\tfrac16T_3\Big(\sum_kR_k\Big)^3 .$$
Here $T_3$ bounds all third partial derivatives for $|x_k|\le\frac34$. It is computed from the coefficients. The program checks that each box stays in $|x_k|\le\frac34$.
5. **Discarding boxes.** A box is dropped only if a condition for admissible points fails on the whole box. For the determinants a second-order Taylor bound is used. The $4\times4$ determinant is
$$1-\sum_e x_e^2+2\sum_{\text{4 triangles}}xxx+\sum_{\text{3 matchings}}(x_ex_{e'})^2-2\sum_{\text{3 four-cycles}}xxxx .$$
All its second partial derivatives have absolute value at most 5 for $|x_e|\le\frac34$.
6. **Subdivision.** If the lower bound is not positive, the box is halved along its widest angle and checked again. If this does not succeed at the smallest width, the check fails.
7. **Rounding.** All values are int64 integers. Every rounding error is bounded outward. An explicit test stops the program if an overflow is possible. The right-hand sides $A_p,B_q$ are evaluated with unbounded integers.

The verifier also checks that the first interval starts below the value forced by (7). It confirms (C1)–(C4) for all 34 intervals, with 1,612,532 boxes. By Lemma 4 there is no design with $N=22$. ∎

**Controls.** The sum rules (5) and (6) are tested exactly on the 24 Clifford gates with $N=24$. They fail there with $N=23$. The verifier rejects certificates with a missing interval, a missing box, a changed sign, a zero polynomial or an erased coefficient. It also rejects the $N=22$ certificate when the sum rules for $N=23$ or $N=24$ are used.

## 8. What is known about $N=23$

**Proposition 5.** A design with $N=23$ exists if and only if there are 23 points $r_i\in S^3$ and 23 unit vectors $u_i\in\mathbb R^3$ with $3\,u_i\cdot u_j=-K(r_i\cdot r_j)$ for all $i\neq j$. In such a design, the largest value $s$ of $x_{ij}^2$ satisfies

$$\tfrac{17}{40}\ \le\ s\ <\ \big(\tfrac{717}{1000}\big)^2 .$$

*Proof.* The first part is Theorem 1 with $r=3$. By (3), the ratio of $\sum_{j\ne i}x_{ij}^6$ to $\sum_{j\ne i}x_{ij}^4$ is $\frac{51}{64}/\frac{15}8=\frac{17}{40}$. This gives the lower bound, as in Section 5. Also $|K(x_{ij})|\le3$, while $K$ increases for $x\geq\frac{717}{1000}$ and $K(\frac{717}{1000})>3$. This gives the upper bound. ∎

**Why the method stops here (numerical observations, not proofs).** For $N=23$ the vectors $u_i$ lie on a sphere, not on a circle. With three fixed points, the other points can lie on a surface, not only on curves. In a floating-point test, the linear programs with three fixed points stayed feasible for most triples when the closest pair was near the upper bound. With four fixed points, about 80% of 203 random configurations were infeasible. A proof along these lines would need a search over a five-dimensional set. I did not do this search.

## 9. How to run the verifier

```
python -I -B verify_all.py
```

It needs Python 3.9 or later and `numpy`. The recorded output was made with Python 3.12.14 and numpy 2.6.0 by the command `work/v/bin/python -I -B verify_all.py`. The run takes about 7 seconds in one thread. The exit code is 0 only if all checks pass.

Part 5 of the program is a random test in floating-point arithmetic. It carries no proof weight.

## 10. References

1. A. J. Scott, *Optimizing quantum process tomography with unitary 2-designs*, J. Phys. A: Math. Theor. **41**, 055308 (2008), doi:10.1088/1751-8113/41/5/055308. Read as [arXiv:0711.1017](https://arxiv.org/abs/0711.1017). Table I, row $t=3$: Delsarte bound 20, lower bound 21, upper bound 23 (24). The footnotes say that a weighted 23-point design exists and that the projective Clifford group is an unweighted 3-design.
2. R. H. Hardin and N. J. A. Sloane, *Expressing $(a^2+b^2+c^2+d^2)^3$ as a sum of 23 sixth powers*, J. Combin. Theory Ser. A **68**, 481–485 (1994), doi:10.1016/0097-3165(94)90118-X. Only the Crossref record was opened, not the paper.
3. A. Elzenaar and S. Waldron, *Putatively optimal projective spherical designs with little apparent symmetry*, J. Combin. Des. **33**, 222–234 (2025), doi:10.1002/jcd.21979. Read as [arXiv:2405.19353](https://arxiv.org/abs/2405.19353). Table 1, row $t=3$, $d=4$: $n_w=23$, $n_e=24$, "as calculated numerically". This numerical value agrees with the results above. It is not used in the proofs.
