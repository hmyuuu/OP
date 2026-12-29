# An optimal measurement of eleven identical qubits needs exactly 48 outcomes

**Contributors.** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Problem.** OP-0059, issue #11978: can an optimal measurement of eleven identical qubits have only 46 outcomes?

**Answer.** No. Also 47 is impossible, and 48 is attained.

> **Theorem 1.** Let $x_1,\dots,x_n\in S^2$ be distinct, $w_r>0$, and let
> $\sum_r w_r f(x_r)=\int_{S^2} f\,d\sigma$ for every polynomial $f$ of degree at most $11$ ($\sigma(S^2)=1$).
> Then $n\ge 48$. A solution with $n=48$ exists. So $n_{\min}(11)=48$.

The value 46 of the 1998 formula is therefore false at $N=11$.

**What is computer assisted.** Section 3 uses an explicit certificate. `verify_all.py` contains it and checks it. The check is exact
arithmetic, plus one box cover in floating point with explicit error allowances. Lemma 6 uses exact rank computations. Everything else is
done by hand below, and the script checks the numbers. No result of a preprint is used. The certificate was found with a floating-point
solver, but the solver is not part of the proof.

---

## 1. Notation

$X=\{x_r\}$. We call $(X,w)$ a *solution*. $R_d$ is the space of real ternary forms of degree $d$, $\dim R_d=\binom{d+2}2$. $r^2=x^2+y^2+z^2$.
On $S^2$, a polynomial of degree $\le d$ whose terms have the parity of $d$ is the same as an element of $R_d$. $H_d\subset R_d$ is the space of harmonic
forms, $\dim H_d=2d+1$. Brackets $\langle f\rangle$ denote the average over $S^2$.

$Z\subset P^2(\mathbb R)$ is the set of lines $\pm x_r$, and $L=|Z|$. For $z\in Z$ with unit representative $z$ put
$m_z=w(z)+w(-z)>0$ and $c_z=w(z)-w(-z)$, where $w=0$ off $X$. Then

- (1.1) $\sum_z m_z f(z)=\langle f\rangle$ for all $f\in R_{10}$;
- (1.2) $\sum_z c_z f(z)=0$ for all $f\in R_{11}$.

**Two cases.** If $c=0$, then $X=-X$, the weights of $x$ and $-x$ agree, and $n=2L$. We call this the *antipodal case*. Section 3 shows $L\ge24$.
If $c\ne0$, Section 2 shows $n\ge48$. Every odd $n$ is in the second case.

---

## 2. The non-antipodal case: $c\neq0$ implies $n\ge48$

Assume $c\ne0$ and $n\le47$.

### 2.1 The Hilbert function of $Z$

$I_Z(d)\subset R_d$ is the space of forms that vanish on $Z$. $h_Z(d)=\dim R_d-\dim I_Z(d)$, and $a_d=h_Z(d)-h_Z(d-1)$.

**Lemma 2.** (a) $h_Z(5)=21$, so $a_d=d+1$ for $d\le5$. (b) $h_Z(6)\le n-21$, so $a_6\le n-42\le5$.
(c) $K:=I_Z(6)$ consists of harmonic forms, and $\dim K=7-a_6$. (d) $a_6\ge a_7\ge\dots$, and $L=21+\sum_{d\ge6}a_d$. (e) $a_{12}\ge1$.

*Proof.* (a) If $f\in I_Z(5)$, then $\langle f^2\rangle=\sum m_zf(z)^2=0$, so $f=0$.
(b) In $\mathbb R^n$ take the vectors $(\sqrt{w_r}f(x_r))_r$ for $f\in R_5$ and $(\sqrt{w_r}g(x_r))_r$ for $g\in R_6$. The first span has dimension $h_Z(5)=21$,
the second $h_Z(6)$. They are orthogonal, because $\sum w_rf(x_r)g(x_r)=\langle fg\rangle=0$ ($fg$ is odd of degree 11).
(c) If $p\in K$ and $q\in R_4$, then $\langle pq\rangle=\sum m_zp(z)q(z)=0$. So $p|_{S^2}$ is orthogonal to all harmonics of degree $0,2,4$, and $p\in H_6$.
(d) Let $\ell$ be a (complex) linear form without zeros on $Z$. Let $W_d$ be the image of $I_Z(d)$ in $\mathbb C[x,y,z]/\ell\cong\mathbb C[x,y]$.
Multiples of $\ell$ in $I_Z(d)$ are $\ell I_Z(d-1)$, so $\dim W_d=\dim I_Z(d)-\dim I_Z(d-1)=d+1-a_d$. If $W_d\neq0$, then $xW_d+yW_d\subset W_{d+1}$ has dimension at least
$\dim W_d+1$. So $a_{d+1}\le a_d$ for $d\ge6$, because $a_d\le5<d+1$ there. Finally $h_Z(d)=L$ for large $d$.
(e) By (1.2) the points of $Z$ do not impose independent conditions on $R_{11}$, so $h_Z(11)<L$. If $a_{12}=0$, then by (d) all later $a_d$ vanish and $h_Z(11)=L$. $\square$

The same argument gives, for every finite set $Y$: if $h_Y(d)=h_Y(d+1)$, then $h_Y(d)=|Y|$. (Fact S)

### 2.2 Flat steps force a common factor

The seven numbers $a_6\ge\dots\ge a_{12}$ lie in $\{1,\dots,5\}$. So $a_i=a_{i+1}=e$ for some $6\le i\le11$. Such a pair is called a *flat* of value $e$.

**Lemma 3.** Let $a_i=a_{i+1}=e$ with $6\le i\le11$. There is a real form $D$ of degree $e$ with the following properties. Let $Y=Z\setminus\{D=0\}$ and $t=6-e$.

1. $D$ divides every form in $I_Z(i)$, and $I_Z(i)=D\cdot I_Y(i-e)$. Also $K=D\cdot I_Y(t)$.
2. $h_Y(i-e)=|Y|=\sum_{d\ge6}(a_d-e)_++\tfrac12t(t+1)$.
3. No nonzero form of degree $t-1$ vanishes on $Y$.
4. $c_y=0$ for $y\in Y$. So both points $\pm y$ belong to $X$, and $n\ge 2|Y|+(L-|Y|)=L+|Y|$.

*Proof.* **Binary forms.** Let $W\ne0$ be a space of binary forms of degree $d$, $\dim W=k$. *Claim:* $\dim(xW+yW)\ge k+1$, with equality only if
$W=g\cdot\mathbb C[x,y]_{k-1}$ for a form $g$ of degree $d+1-k$. Divide by the gcd $g$ of $W$, so that $W$ has no common zero and has degree $\delta$.
Let $O_p$ be the set of the $k$ vanishing orders of elements of $W$ at $p\in P^1$. The orders of $xW+yW$ at $p$ contain $O_p\cup(O_p+1)$. This has at least $k+1$ elements, with
equality only if $O_p$ is an interval. As $0\in O_p$, equality gives $O_p=\{0,\dots,k-1\}$ for all $p$. Then the Wronskian of $W$, a nonzero form of degree $k(\delta+1-k)$, has
no zero. So $\delta=k-1$.

**Common factor.** With the notation of Lemma 2(d), $\dim W_i=i+1-e\ge2$ and $\dim W_{i+1}=\dim W_i+1$. By the claim $W_i$ has a gcd of degree $e$, and
$W_{i+1}=xW_i+yW_i$ has the same gcd. This holds for every $\ell$ that misses $Z$. Let $D$ be the gcd of $I_Z(i)$ and write $I_Z(i)=D V_0$. $V_0$ has finitely many
common zeros. Choose $\ell$ that also misses them. Then the gcd of $W_i$ is $D|_\ell$, so $\deg D=e$. The gcd of a real space can be taken real. The gcd of $I_Z(i+1)$ has
degree $e$ by the same argument, and it divides $D$ because $x f,yf,zf\in I_Z(i+1)$ for $f\in I_Z(i)$. So it is $D$.

**1.** $Df$ vanishes on $Z$ iff $f$ vanishes on $Y$. If $p\in K$, then $x^{i-6}p,\ y^{i-6}p\in I_Z(i)$, so $D\mid p$.
**2.** By 1, $h_Z(j)-h_Y(j-e)=\dim R_j-\dim R_{j-e}=\sum_{d\le j}\min(d+1,e)$ for $j=i,i+1$. Subtract: $h_Y(i+1-e)-h_Y(i-e)=a_{i+1}-e=0$. By Fact S, $h_Y(i-e)=|Y|$. The value is
$\sum_{d\le i}(a_d-\min(d+1,e))$.
**3.** If $f\in R_{t-1}$ vanishes on $Y$, then $Df\in I_Z(5)=0$.
**4.** By (1.2), $\sum_{y\in Y}c_yD(y)f(y)=0$ for $f\in R_{11-e}$. As $11-e\ge i-e$, $Y$ imposes independent conditions on $R_{11-e}$. So $c_yD(y)=0$. $\square$

**Enumeration.** Lemmas 2 and 3 leave finitely many sequences: $a_6\le n-42$, nonincreasing, $a_{12}\ge1$, and $L+|Y|\le47$ for every flat among $a_6,\dots,a_{12}$.
The script lists all 32 of them (check 2a). They are of these types:

| $(a_6,a_7,\dots)$ | flat used | $\lvert Y\rvert$ | $\dim K$ | removed by |
| --- | --- | --- | --- | --- |
| $a_6=a_7=e\le4$ | $e$ | $t(t+1)/2$ | $t+1$ | Lemma 5 |
| $(3,2,2,\dots)$ | $2$ | $11$ | $4$ | Lemma 6 |
| $(2,1,1,\dots)$ | $1$ | $16$ | $5$ | Prop. 8(i) |
| $(3,1,1,1,1,1,1)$ | $1$ | $17$ | $4$ | Prop. 8(ii) |
| $(4,3,3,3,3,2,1)$ | $3$ | $7$ | $3$ | Prop. 8(iii) |
| $(5,5,5,4,3,2,1)$ | $5$ | $1$ | $2$ | Prop. 8(iv) |

For $n\le46$ only the first three types occur.

### 2.3 Syzygies of harmonic sextics

Let $J=(J_x,J_y,J_z)=\mathbf r\times\nabla$. These operators generate rotations and preserve $H_6$.

**Lemma 4.** If $p_x,p_y,p_z\in H_6$ and $xp_x+yp_y+zp_z=0$, then there is a unique $u\in H_6$ with $p_a=J_au$.

*Proof.* The multiplication map $H_1\otimes H_6\to R_7$ is equivariant, and $H_1\otimes H_6\cong H_7\oplus H_6\oplus H_5$. Its image contains $(x+iy)^7\in H_7$. It is not contained in $H_7$, because $zp$ is not
harmonic when $\partial_zp\neq0$. $R_7$ does not contain a copy of $H_6$. So the image is $H_7\oplus r^2H_5$ and the kernel is irreducible of dimension 13. The map
$u\mapsto(J_xu,J_yu,J_zu)$ is injective on $H_6$, and $\sum_a aJ_au=\mathbf r\cdot(\mathbf r\times\nabla u)=0$. $\square$

**Lemma 5.** $a_6=a_7=e$ with $1\le e\le4$ is impossible.

*Proof.* Use $i=6$, $t=6-e\in\{2,\dots,5\}$. By Lemma 3, $|Y|=t(t+1)/2=h_Y(t)$, $\dim I_Y(t)=t+1$, and $\dim I_Y(t+1)=2t+3$. The multiplication $R_1\otimes I_Y(t)\to I_Y(t+1)$ has a kernel of dimension at
least $3(t+1)-(2t+3)=t$. Multiply by $D$: we get a $t$-dimensional space of relations $xp_x+yp_y+zp_z=0$ with $p_a\in K$. By Lemma 4 there is a real subspace $U\subset H_6$ with
$$\dim U=t,\qquad J_aU\subset K\ (a=x,y,z),\qquad \dim K=t+1 .$$

*Binary forms.* Restrict to the isotropic conic $Q=\{r^2=0\}\cong P^1$. No nonzero harmonic form is divisible by $r^2$, so $H_6\otimes\mathbb C$ becomes the space $V$ of binary forms of degree 12, and the $J_a$ span the
action of $\mathfrak{sl}_2$. $Q$ has no real point. So complex conjugation acts on $Q$ without fixed points, and the zero set on $Q$ of a real form is invariant.

Fix $p\in Q$. Let $O$ be the set of the $t$ vanishing orders at $p$ of elements of $U$. With $\xi=0$ at $p$, the operators $\eta\partial_\xi$, $\xi\partial_\eta$, $\xi\partial_\xi-\eta\partial_\eta$ change the order $o$ to $o-1$ (if $o\ge1$), to
$o+1$ (if $o\le11$), and keep it (if $o\ne6$). So the orders of $K$ at $p$ contain
$$N(O)=\big((O-1)\cup(O+1)\cup(O\setminus\{6\})\big)\cap[0,12].$$
*Count:* for $2\le|O|\le5$, $|N(O)|\ge|O|+1$, with equality only for $O=\{0,\dots,t-1\}$ and $O=\{13-t,\dots,12\}$. (There are 2366 sets. Check 2b runs through all of them.) As $|N(O)|\le\dim K=t+1$, $O$ is one of these two
sets for every $p$. If $O=\{0,\dots,t-1\}$ for all $p$, the Wronskian of $U$, a nonzero form of degree $t(13-t)>0$, would have no zero. So there is $p$ where all of $U$ vanishes to order $13-t$. By conjugation this also
holds at $\bar p\ne p$. So $2(13-t)\le12$ and $t\ge7$. This is a contradiction. $\square$

**Lemma 6.** For every nonzero real quadratic form $D$, the harmonic sextics divisible by $D$ form a space of dimension at most 3.

*Proof.* Rotate so that $D=ax^2+by^2+cz^2$. If $Dg\in H_6$, then $g\in R_4$ and $\langle Dgf\rangle=0$ for all $f\in R_4$. So $g$ is in the kernel of the symmetric $15\times15$ matrix $M_D$ of $(g,f)\mapsto\langle Dgf\rangle$. By parity $M_D$ splits into
one $6\times6$ block $B_0$ (even in $x,y,z$) and three $3\times3$ blocks $B_{xy},B_{xz},B_{yz}$ (on $xy\cdot\{x^2,y^2,z^2\}$, and so on). The entries are rational linear forms in $(a,b,c)$. Exact computation gives, for all $(a,b,c)\ne0$:

- each $3\times3$ block has corank $\le1$ (its $2\times2$ minors span all quadratic forms in $a,b,c$; check 2c);
- the three $3\times3$ blocks are never all singular (the ideal of the three determinants contains all forms of degree 7; check 2d);
- $B_0$ has corank $\le2$ (its $4\times4$ minors generate all forms of degree 5; check 2e);
- if $B_0$ has corank $2$, at most one $3\times3$ block is singular (check 2f: with any two of the determinants, the $5\times5$ minors generate all forms of degree 9).

A corank of 4 needs: three singular $3\times3$ blocks, or two and corank $B_0\ge2$, or corank $B_0\ge3$. All are excluded. (Ranks are computed modulo the prime $2^{31}-1$. Full rank modulo a prime implies full rank over $\mathbb Q$.) $\square$

In type $(3,2,2,\dots)$, $\dim K=4$ and $K$ is divisible by a real quadratic form. Lemma 6 excludes it.

### 2.4 The remaining four types

Put $\zeta=x+iy=\sin\theta\,e^{i\varphi}$ on $S^2$. $H_6$ has the basis $P_6(z)$, $\mathrm{Re}$ and $\mathrm{Im}$ of $\zeta^mP_6^{(m)}(z)$ with, up to factors,

$$P_6\sim231z^6-315z^4+105z^2-5,\quad P_6'\sim z(33z^4-30z^2+5),\quad P_6''\sim33z^4-18z^2+1,\quad P_6'''\sim z(11z^2-3),\quad P_6^{(4)}\sim11z^2-1,\quad P_6^{(5)}\sim z .$$

$w_{1,2}=(15\mp2\sqrt{15})/33$ are the two nonzero roots in $z^2$ of $P_6'$, and $z_k=\sqrt{w_k}$. $P(x,y,z)$ is the quintic form that equals $P_6'(z)$ on $S^2$. $P'''_6$ and $P^{(5)}_6$ do not vanish at $\pm z_k$ (check 2h).

**Facts on rings.** Let a finite set on the unit circle with points $\zeta_j$ carry positive weights with sum 1. Let $c_m=\sum_j\omega_j\zeta_j^m$. Let $q$ be the number of points and $\prod_j(\zeta-\zeta_j)=\zeta^q+\sum_{k<q}e_k\zeta^k$, so $|e_0|=1$. For every $s$, $\sum_j\omega_j\zeta_j^{-s}\prod=0$ gives a linear relation. If $c_1=\dots=c_7=0$, then:

- (R1) $q\ge8$. (Else a nonzero polynomial $f$ of degree $\le7$ vanishes on the points, but $\sum\omega_j|f(\zeta_j)|^2=\sum|\text{coeff}|^2$.)
- (R2) If $q=8$: the points form a regular octagon, $|c_8|=1$, $c_9=c_{10}=c_{11}=0$. ($s=1,\dots,7$ give $e_s=0$; $s=0$ gives $c_8=-e_0$; $\zeta_j^8=-e_0$.)
- (R3) If $|c_8|=1$, all $\zeta_j^8$ are equal and $q=8$.
- (R4) If $q=9$: $|c_9|=1-|c_8|^2$. ($s=8$: $e_8+e_0\bar c_8=0$. $s=0$: $c_9+e_8c_8+e_0=0$.) By (R3), $|c_8|<1$, so $c_9\neq0$.

**Lemma 7.** Let $D$ be a real cubic form without a real linear factor. Then no $u\in H_6\setminus\{0\}$ satisfies $D\mid J_au$ for $a=x,y,z$.

*Proof.* $D$ is irreducible over $\mathbb C$: a nonreal linear factor comes with its conjugate, and then the third factor is real and linear. $D$ is odd, so it changes sign on $S^2$ and its real zero set is infinite. A plane
irreducible curve has finitely many singular points. So there is a real arc $\Gamma\subset S^2$ with $D=0$, $dD\ne0$. On $\Gamma$ all $J_au$ vanish, so the tangential gradient of $u$ vanishes and $u=c$ is constant. So $F=u-cr^6$ and $dF$ vanish on $\Gamma$. $F$ vanishes on infinitely many
points of the irreducible curve $D=0$, so $F=DF_1$. $dF=F_1dD$ on $\Gamma$, so $F_1=0$ there and $D\mid F_1$. Hence $u=cr^6+\kappa D^2$ with a real $\kappa$. $\kappa\neq0$ because $r^6$ is not harmonic.

So for each $m\ge1$ the $e^{im\varphi}$-part of $D^2$ on $S^2$ is a multiple of $\zeta^mP_6^{(m)}(z)$, and the $m=0$ part is a multiple of $P_6$ plus a constant. Write $D=h_3+r^2h_1$ with harmonic $h_3,h_1$ and rotate so that $h_1=\beta z$. On $S^2$, with $p=5z^2-1$,
$$D=\mathrm{Re}(a_3\zeta^3)+\mathrm{Re}(a_2\zeta^2)z+\mathrm{Re}(a_1\zeta)p+D_0,\qquad D_0=\alpha(5z^3-3z)+\beta z .$$

*$m=4$:* $a_2^2z^2+2a_3a_1p\sim11z^2-1$, so $a_2^2=12a_3a_1$.

*If $a_3=0$:* then $a_2=0$, and $m=2$ gives $a_1^2p^2\sim33z^4-18z^2+1$, so $a_1=0$. Then $D=D_0$ is divisible by $z$. This is excluded.

*If $a_3\ne0$:* scale and rotate about the $z$-axis so that $a_3=1$. Put $a_2=b$, $a_1=b^2/12$.
*$m=3$:* $D_0+\frac12a_1a_2zp\sim11z^3-3z$ gives $11\beta-18\alpha+\frac16b^3=0$. So $b^3$ is real. A rotation by a multiple of $2\pi/3$ keeps $a_3=1$ and makes $b$ real.
*$m=2$:* $bzD_0+\frac14a_1^2p^2+\frac12a_1(1-z^2)p\sim33z^4-18z^2+1$. For $b\neq0$ this gives
$$\alpha=\frac{b^3}{360}-\frac{7b}{30},\qquad \beta-3\alpha=-\frac{b^3}{72}+\frac b2 .$$
Insert this in $11(\beta-3\alpha)+15\alpha+\frac16b^3=0$. The result is $\frac{b^3}{18}+2b=0$, so $b^2=-36$. This is a contradiction (check 2l).
So $b=0$, $a_1=a_2=0$, $\alpha=\frac{11}{18}\beta$ and $D_0=\frac{5\beta}{18}z(11z^2-3)$. The $m=0$ part of $D^2$ is $\gamma z^2(11z^2-3)^2+\frac12(1-z^2)^3$ with $\gamma\ge0$. Compare with $k(231z^6-315z^4+105z^2-5)+\text{const}$: $-66\gamma+\frac32=-315k$ and $9\gamma-\frac32=105k$.
So $\gamma=-\frac1{13}<0$. This is a contradiction. $\square$

**Proposition 8.** The types (i) $(2,1,1,\dots)$, (ii) $(3,1^6)$, (iii) $(4,3^4,2,1)$, (iv) $(5,5,5,4,3,2,1)$ are impossible.

*Proof.* **(i) and (ii), common part.** $D$ is linear. Rotate so that $D=z$. A harmonic form divisible by $z$ is odd in $z$ (its even part has zero Cauchy data on $z=0$). So $K$ lies in the 6-dimensional space $H_z$ spanned by $\mathrm{Re},\mathrm{Im}$ of $\zeta^mP_6^{(m)}(z)$, $m=1,3,5$.
For $y\in Y$ (so $z\ne0$) let $E(y)=(\zeta P_6',\zeta^3P_6''',\zeta^5P_6^{(5)})\in\mathbb C^3=\mathbb R^6$. $E(y)$ is annihilated by $K$. $E(y)=0$ only for the pole $y=(0,0,1)$, and otherwise the third entry is nonzero.

**(i)** $\dim K=5$. So all nonzero $E(y)$ are real multiples of each other. Take two points of $Y$ other than the pole, with azimuths $\varphi,\varphi'$. If the first entries are nonzero, $\varphi-\varphi'\in\pi\mathbb Z$. If they vanish, then $z^2\in\{w_1,w_2\}$ for both, the second and third entries are nonzero, and
$3(\varphi-\varphi'),5(\varphi-\varphi')\in\pi\mathbb Z$. Again $\varphi-\varphi'\in\pi\mathbb Z$. So $Y$ lies in one plane through the $z$-axis. Then a form of degree $4$ vanishes on $Y$. This contradicts Lemma 3.3.

**(ii)** $i=7$, $|Y|=17=h_Y(6)$ and $\dim I_Y(5)=\dim K=4$. $\dim I_Y(6)=28-17=11<3\cdot4$, so there is a nonzero relation $xg_x+yg_y+zg_z=0$ in $I_Y(5)$. By Lemma 4 there is $u\in H_6\setminus\{0\}$ with $J_au\in K$. Split $u=u_++u_-$ by parity in $z$. $J_z$ preserves this parity and $J_x,J_y$ reverse it.
All $J_au$ are odd in $z$. So $J_zu_+=0$ and $J_xu_-=J_yu_-=0$. Then $u_-$ is invariant under all rotations, so $u_-=0$. And $u=u_+$ is a multiple of the zonal harmonic. So $xP,yP\in K$, and every $y\in Y$ is the pole or has $z^2\in\{w_1,w_2\}$. Choose representatives with $z>0$. They form two *rings*, at heights $z_1,z_2$.

Modulo $xP,yP$, $K$ is a 2-dimensional space of functions $\mathrm{Re}(\beta_3\zeta^3P_6'''+\beta_5\zeta^5P_6^{(5)})$. On a ring each nonzero one is a nonzero trigonometric polynomial $f(\varphi)$ of degree $\leq5$ with $f(\varphi+\pi)=-f(\varphi)$. It has at most 10 zeros. If two independent ones had 9 common
zeros on a ring, they would have 10 by symmetry, and they would be proportional. So each ring has at most 8 points of $Y$. As $|Y|=17$, $Y$ is the pole and two rings of exactly 8 points, and each ring is invariant under $\varphi\mapsto\varphi+\pi$.

Let $W_k$ be the total weight ($m_y$) of ring $k$, and let $c_{k,m}$ be its normalized Fourier coefficients. (1.1) for $f=z^2\zeta^mq(z)$, $\deg q\le8-m$, $q$ of parity $m$, involves only the two rings ($m\ge1$). For $m\le6$ there are two such $q$ that separate the heights, so $c_{k,1}=\dots=c_{k,6}=0$. Now
$\prod(\zeta-\zeta_j)$ is even, so $e_1=0$. The relation $s=1$ gives $c_{k,7}=-e_1=0$, and $s=0$ gives $|c_{k,8}|=|e_0|=1$. For $m=8$, $q=1$: $\sum_kW_kw_k(1-w_k)^4c_{k,8}=0$. So $W_1w_1(1-w_1)^4=W_2w_2(1-w_2)^4$.
But (1.1) for $z^2(1-z^2)(z^2-w_{k'})$, $k'\ne k$, gives $W_kw_k(1-w_k)(w_k-w_{k'})=\langle z^2(1-z^2)(z^2-w_{k'})\rangle$. So the two sides are known numbers in $\mathbb Q(\sqrt{15})$. They are different: after multiplication by $|w_1-w_2|$ they are $0.0165\ldots$ and $0.00083\ldots$ (check 2i). This is a contradiction.

**(iii)** $e=3$, $i=7$, $|Y|=7=h_Y(4)$, $\dim I_Y(3)=\dim K=3$. $\dim I_Y(4)=15-7=8<9$. As in (ii) there is $u\in H_6\setminus\{0\}$ with $J_au\in K$, so $D\mid J_au$ for all $a$. By Lemma 7, $D$ has a real linear factor. Rotate so that it is $z$. On the circle $z=0$ of $S^2$ the tangential gradient of $u$ vanishes. So
$u(x,y,0)=c(x^2+y^2)^3$ and $\partial_zu(x,y,0)=0$. These Cauchy data are invariant under rotations about the $z$-axis, so $u$ is zonal, $u\sim P_6$, and $D$ divides $xP$ and $yP$. So $D\mid P\sim z(z^2-w_1r^2)(z^2-w_2r^2)$ and $D\sim z(z^2-w_kr^2)$ for some $k$. The space of harmonic sextics divisible by
this $D$ is invariant under rotations about the $z$-axis and lies in $H_z$. $P_6'''$ and $P_6^{(5)}$ do not vanish at $z_k$. So only $m=1$ occurs and the space has dimension 2. But $\dim K=3$. This is a contradiction.

**(iv)** Here $n=47$, $L=46$, $e=5$, $|Y|=1$, $\dim K=2$. Rotate so that $Y$ is the pole. By Lemma 3, $K=\langle xD,yD\rangle$. $\Delta(xD)=2\partial_xD+x\Delta D=0$ and $\Delta(yD)=2\partial_yD+y\Delta D=0$ give $(x\partial_y-y\partial_x)D=0$. So $D$ is zonal and $xD\in H_6$ has $m=1$. So $D\sim P$. The other 45 lines have $z^2\in\{0,w_1,w_2\}$.
As $n\ge L+|Y|=47$ is an equality, each of these lines carries exactly one point of $X$. So $X$ consists of the two poles and five rings at heights $0,\pm z_1,\pm z_2$ with 45 points in total.

Let ring $\rho$ have height $z_\rho$, total weight $W_\rho$, radius $\sin\theta_\rho=s_\rho$ and Fourier coefficients $c_{\rho,m}$. Put $\nu_\rho=\prod_{\rho'\ne\rho}(z_\rho-z_{\rho'})^{-1}$. Exactness for $\zeta^mq(z)$, $\deg q\le11-m$, says: the vector $(W_\rho s_\rho^mc_{\rho,m})_\rho$ is orthogonal to all polynomials of degree $\leq11-m$ at the five heights. So

- $c_{\rho,m}=0$ for $1\le m\le7$. By (R1) each ring has at least 8 points;
- $W_\rho s_\rho^8c_{\rho,8}=\lambda\nu_\rho$ for a constant $\lambda$;
- $W_\rho s_\rho^9c_{\rho,9}=\nu_\rho p_1(z_\rho)$ with a complex polynomial $p_1$ of degree $\le1$.

Put $R_\rho=W_\rho s_\rho^8/|\nu_\rho|$. Then $|c_{\rho,8}|=|\lambda|/R_\rho\le1$. The $m=0$ equations for $(1-z^2)(z^2-w_1)(z^2-w_2)$ and $(1-z^2)z(z\pm z_k)(z^2-w_{k'})$ give $R_\rho$ exactly:
$$R_0=\langle(1-z^2)(z^2-w_1)(z^2-w_2)\rangle,\qquad R_{\pm k}=(1-w_k)^3\,\big|\langle z^2(1-z^2)(z^2-w_{k'})\rangle\big| .$$
So $R_0=0.03694\ldots>R_{\pm1}=0.01650\ldots>R_{\pm2}=0.00083\ldots$ (check 2j).
Let $g$ be the number of rings with 8 points.

- *$g\ge2$.* By (R2), $p_1$ has two zeros, so $p_1=0$ and $c_{\rho,9}=0$ for all $\rho$. By (R4) no ring has 9 points. So $45\ge8g+10(5-g)$ and $g\ge3$. For these rings $R_\rho=|\lambda|$. Three rings have at least two different values of $|z_\rho|$. This contradicts the strict inequalities.
- *$g=1$.* For the octagon ring $R_\rho=|\lambda|\le R_{\rho'}$ for all $\rho'$. So its height is $z_2$ or $-z_2$. The mirror ring has the same $R$, so $|c_8|=1$ there, and by (R3) it is also an octagon. This contradicts $g=1$.
- *$g=0$.* All rings have at least 9 points, so all have exactly 9. By (R4), $|p_1(z_\rho)|=R_\rho s_\rho(1-|\lambda|^2/R_\rho^2)$. The right side is the same at $\pm z_k$. So for $p_1=a+bz$ we get $\mathrm{Re}(a\bar b)=0$ and $|p_1|^2=|a|^2+|b|^2z^2$. So $|p_1(0)|\le|p_1(z_1)|$. As $|\lambda|\le R_{\pm2}$,
$$R_0\Big(1-\frac{R_{\pm2}^2}{R_0^2}\Big)\le|p_1(0)|\le|p_1(z_1)|\le R_{\pm1}\sqrt{1-w_1} .$$
The left side is $0.0369\ldots$ and the right side is $0.0145\ldots$ (check 2k). This is a contradiction. $\square$

This finishes the case $c\ne0$: there is no solution with $n\le47$.

---

## 3. The antipodal case: at least 24 lines

Let $Z=\{\pm x_1,\dots,\pm x_L\}$ and weights $m_i>0$ satisfy (1.1). Put $t_{ij}=x_i\cdot x_j$, $s=\sum m_i^2$, $A=\sum m_i^3$. By Cauchy–Schwarz $s\ge1/L$. We show $s<1/23$. Then $L\geq24$.

### 3.1 Relations

$P_l$ are Legendre polynomials. The first three lines hold for even $l\le10$, and for $a\equiv b\equiv d\pmod2$, $0<a+b\le10$. They follow from (1.1) and $\langle P_a(x\cdot x_i)P_b(x\cdot x_j)\rangle=\delta_{ab}P_a(t_{ij})/(2a+1)$.

- (E1) $\sum_{i,j}m_im_jP_l(t_{ij})=\delta_{l0}$.
- (E2) $\sum_{i,j}m_i^2m_jP_l(t_{ij})=\delta_{l0}\,s$.
- (E3) $\sum_{i\ne j}m_im_jP_d(t_{ij})\Big[\sum_km_kP_a(t_{ik})P_b(t_{jk})-\delta_{ab}\frac{P_a(t_{ij})}{2a+1}\Big]=0$.
- (I1) $\sum_{i,j}m_im_jP_l(t_{ij})\ge0$ for all $l$.

For fixed $i$ use polar coordinates with pole $x_i$, and for $l\ge\mu$ put $F_{l}(x)=P_{l-\mu}(\cos\theta)\sin^\mu\theta\,e^{i\mu\varphi}$. This function has the parity of $l$.

- (I2) For each $\mu$ the matrix $X=\sum_im_i\,\mathrm{Re}\,(v_iv_i^*)$ is PSD. Here $v_i=\big(\sum_jm_jF_l(x_j)\big)_l$ with even $l$. For $\mu=0$ the entries $1$ and $m_i$ are added to $v_i$.
- (I3) Let $\mathcal K_0=P_0+5P_2+9P_4$ and $\mathcal K_1=3P_1+7P_3+11P_5$. The matrix $G_{jk}=\sqrt{m_jm_k}\,\mathcal K_\pi(t_{jk})$ is an orthogonal projection, because products of two harmonics of degree $\le5$ and of parity $\pi$ are integrated exactly. So $1-G$ is PSD. For fixed $i$ and $\mu$ apply it to the vectors
$(\sqrt{m_j}F_l(x_j))_j$, $l\equiv\pi$, and for $\mu=0$ also to $(\sqrt{m_i}\,\delta_{ij})_j$. The Gram matrix, multiplied by $m_i$, summed over $i$, with real part taken, is PSD. We call it $X$ again.

All entries of the matrices $X$ are sums over triples $(i,j,k)$ of $m_im_jm_k$ times polynomials in $t_{ij},t_{ik},t_{jk}$. To see this, use $\sin^\mu\theta_j\sin^\mu\theta_k\cos\mu(\varphi_j-\varphi_k)=C_\mu(t_{ij},t_{ik},t_{jk})$, where
$C_0=1$, $C_1=t-uv$, $C_{\mu+1}=2(t-uv)C_\mu-(1-u^2)(1-v^2)C_{\mu-1}$.

### 3.2 The certificate

Take a real multiplier for each relation (E1)–(E3), a multiplier $y_l\ge0$ for each (I1), and a PSD matrix $\mathcal Z$ for each matrix $X$ of (I2), (I3). Take the linear combination of all relations, and collect terms by the coincidences between $i,j,k$. This gives an identity, valid for every solution of (1.1):
$$h_s\,s+h_A\,A+\sum_{i\ne j}m_i^2m_jH_B(t_{ij})+\sum_{i,j,k\ \text{distinct}}m_im_jm_kH_3(t_{ij},t_{ik},t_{jk})+\sum_ly_l\sum_{i,j}m_im_jP_l(t_{ij})+\sum\langle\mathcal Z,X\rangle=\mathrm{val}.\tag{3.3}$$
$h_s,h_A,\mathrm{val}$ are numbers. $H_B$ and $H_3$ are polynomials. $H_3$ is symmetrized over the permutations of its arguments. All are explicit in the multipliers (function `build`). (E1) with $l=0$ contributes the constant, and so does the entry $1\cdot1$ of (I2).

> **Proposition 9.** If $h_s\ge1$, $h_A\ge0$, $y_l\ge0$, all $\mathcal Z\succeq0$, $H_B\ge0$ on $[-1,1]$, and $H_3\geq0$ on all triples of inner products of unit vectors, then $s\le\mathrm{val}$.

*Proof.* Every term on the left of (3.3) is nonnegative and the first is at least $s$. $\square$

`verify_all.py` contains rational multipliers (integers divided by $2^{44}$): 223 for (E3), degrees $l\le22$ in (I2), $l\le11$ in (I3), and 46 matrices of size at most 8. It checks:

- the matrices are positive definite, by exact elimination (1b);
- $\mathrm{val}=1/23.00978\ldots<1/23$, $h_s>1$, $h_A>0$, exactly (1c);
- $H_B>0$ on $[-1,1]$, by exact Bernstein subdivision in $t^2$ (1d);
- $H_3>0$ (1f), see 3.3.

So $1/L\le s<1/23$ and $L\ge24$. An antipodal solution has $n=2L\ge48$.

### 3.3 Positivity of $H_3$

$H_3$ is invariant under permutations of $(u,v,t)$, and under change of sign of two of them, because all its monomials have exponents of equal parity (1c'). So for unit vectors $x_1,x_2,x_3$ we may assume $u\ge v\ge|t|$. With $u=\cos\alpha$, $v=\cos\beta$, $t=\cos\alpha\cos\beta+\sin\alpha\sin\beta\cos\varphi$ this means
$0\le\alpha\le\beta\le\pi/2$, $0\le\varphi\le\pi$, $|t|\le\cos\beta$.

The script expands $H_3$ exactly as
$$H_3=\sum h_{kij}\cos(k\varphi)\,\{\cos i\alpha\cos j\beta\ (k\text{ even}),\ \sin i\alpha\sin j\beta\ (k\text{ odd})\},\qquad k\le26,\ i,j\le44,\qquad S=\sum|h_{kij}|=13.28\ldots$$

The domain is covered by boxes of half width $0.0491>\pi/64$. In each box every factor is replaced by its Taylor polynomial of degree 13 at the centre. The error of $\cos(k\varphi)$ and so on is at most $(k\cdot0.0491)^{14}/14!$. The sum of all resulting errors is below $1.1\cdot10^{-8}$. The local polynomial is bounded below by the least Bernstein coefficient
of its part of degree $\le4$ in each variable, minus the sum of the absolute values of all other coefficients. A box with a nonpositive bound is bisected in all three directions. Boxes that miss the domain are dropped. All 7008 boxes get a positive bound after the allowance $1.4\cdot10^{-7}$ is subtracted.

### 3.4 Rounding

The allowance contains $10^{-8}S$ for rounding. This is generous. The table $h$ is exact and is rounded once. The Taylor factors have row sums at most $e^{0.0491f}$ for frequency $f$. So all intermediate arrays have absolute sum at most $S e^{0.0491(26+44+44)}<300\,S$. Each stage is a matrix product with inner dimension at most 45 in double precision (unit roundoff $1.2\cdot10^{-16}$), and the factors have errors below $10^{-13}$. A bisection step does
not increase the absolute sum of the coefficients. So the total error is below $10^{-10}S$.

### 3.5 Tests of the bookkeeping

Identity (3.3) is linear algebra, but its bookkeeping is long. The script therefore evaluates the left side of (3.3) for a true design: Lebedev's 50-point rule (25 lines, rational weights). The matrices $X$ are computed there directly from the definitions (I2), (I3). The two sides agree to $10^{-15}$ (1h). For a perturbed set that is not a design, the identity fails (N6).

---

## 4. Existence of 48 outcomes

This is the construction from the proposal. Let $O$ be the group of the 24 rotations of the cube. The $O$-invariant harmonics have dimensions $1,0,0,0,1,0,1,0,1,1,1,0$ in degrees $0,\dots,11$ (3a). So the invariant polynomials on $S^2$ of degree $\le11$ are spanned by $1,p,q,p^2,J,pq$ with
$p=x^4+y^4+z^4$, $q=x^6+y^6+z^6$, $J=xyz(x^2-y^2)(y^2-z^2)(z^2-x^2)$. A union of $O$-orbits with constant weights on orbits is exact iff it is exact for these six.

Take two orbits with total weights $W_1,W_2$ and values $(p_k,q_k)$. Let $\bar p=\langle p\rangle$, $\bar q=\langle q\rangle$, $V=\langle p^2\rangle-\bar p^2=\frac{16}{525}$, $C=\langle pq\rangle-\bar p\bar q=\frac{16}{385}$. For $u>0$ put
$$W_1=\frac1{1+Vu^2},\quad W_2=1-W_1,\quad p_1=\bar p+Vu,\quad p_2=\bar p-\frac1u,\quad q_k=\bar q+\frac CV(p_k-\bar p).$$
Then $1,p,q,p^2,pq$ are integrated exactly. On $S^2$ the numbers $x^2,y^2,z^2$ are the roots of $T^3-T^2+e_2T-e_3$ with $e_2=\frac{1-p}2$, $e_3=\frac{q-1+3e_2}3$, and $J^2=e_3\cdot\mathrm{disc}$. $J$ changes sign under reflection. So the last equation $W_1J_1+W_2J_2=0$ can be solved iff
$W_1^2J_1^2=W_2^2J_2^2$. The difference of the two sides changes sign for $u$ between $6.0247744093$ and $6.0247744094$. On this interval $W_k,e_2,e_3,\mathrm{disc}>0$ (rational interval arithmetic, 3b). So there is a zero. There the roots are distinct and positive, both orbits have 24 points, and they are different because
$p_1\ne p_2$. This is a solution with $n=48$. Together with Sections 2 and 3 this proves Theorem 1. $\square$

---

## 5. Scope

- Theorem 1 answers the question of the issue completely. It gives the exact value $n_{\min}(11)=48$.
- The antipodal part says: $(x^2+y^2+z^2)^5$ is not a sum of 23 or fewer tenth powers of real linear forms.
- The proof depends on the correctness of `verify_all.py` for Lemma 6, the enumeration, the count in Lemma 5, and Section 3. The count and the enumeration are small enough to check by hand.
- The proof has not been reviewed by a second person. Whether 48-outcome solutions are unique is not studied here.

**Tools used.** Claude Code (`claude-opus-5-6`) for the proof, the certificate search and the verifier. Python 3 and NumPy.

**How to run.** `python3 verify_all.py` with NumPy installed, or `uv run verify_all.py`. It takes about 5 seconds and 0.5 GB. Saved output: `verification_output.txt`.
