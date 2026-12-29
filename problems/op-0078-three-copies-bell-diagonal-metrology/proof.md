# OP-0078: Three copies are always enough for Bell-diagonal states

**Status: full solution. The answer is YES.** The proof is computer-assisted.
One region of states is treated by hand (Lemma 4).
The remaining compact region is covered by 1716 boxes, each certified with exact integer arithmetic (Lemma 5).

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main theorem

Let $\rho$ be a Bell-diagonal state with weights $q=(q_I,q_X,q_Y,q_Z)$.

> **Theorem.** If $g(\rho^{\otimes n})>1$ for some $n$, then $g(\rho^{\otimes3})>1$.
> Equivalently: if $g_k^\pm(q)>1$ for one string $k$ of any length, then $g_{k'}^\pm(q)>1$ for some string $k'$ of length at most 3.

The number 3 cannot be lowered. The Werner state with $p=0.62$ is useless with 1 and 2 copies and useful with 3 (check 12).

"Check $j$" means line `PASS j` of `verify_all.py`.

## 1. Notation and finite form

$h(x,y)=xy/(x+y)$ and $h(0,0)=0$. A string $k\in\{X,Y,Z\}^n$ has $(a,b,c)$ sites with $X$, $Y$, $Z$. We write $t=(a,b,c)$ and $|t|=a+b+c=n$. "Substring" means componentwise $\le$.
As in the problem statement, $\mu(s)=\prod_iq_{s_i}$ and $sk$ is the sitewise Pauli product without phase.

**Theorem 0 (finite form).** $g(\rho^{\otimes n})=\max_{k,\pm}g_k^\pm(q)$ over strings $k\ne I\cdots I$ of length $n$, with

$$g_k^\pm=\sum_{s:\ \sigma_s\sigma_k=\pm\sigma_k\sigma_s}\frac{(\mu(s)-\mu(sk))^2}{\mu(s)+\mu(sk)} .$$

*Proof.* The eigenvectors of $\rho^{\otimes n}$ are $|\Phi_s\rangle=(\sigma_s\otimes1)|\Phi^+\rangle^{\otimes n}$.
Write $A=\sum_ka_k\sigma_k$ and $B^T=\sum_kb_k\sigma_k$ with real coefficients.
Then $\langle\Phi_t|H|\Phi_s\rangle=2^{-n}\mathrm{Tr}[\sigma_t(A\sigma_s+\sigma_sB^T)]$. Only $k=st$ contributes.
The modulus is $|a_k+b_k|$ if $\sigma_s,\sigma_k$ commute, and $|a_k-b_k|$ if they anticommute. So

$$F_Q=2\sum_k\bigl[(a_k+b_k)^2g_k^++(a_k-b_k)^2g_k^-\bigr]\le4N\max_{k,\pm}g_k^\pm,\qquad N=\sum_k(a_k^2+b_k^2)=\langle A^2\rangle+\langle B^2\rangle .$$

Shift $A$ and $B$ by constants, so that $\|A\|=c_1=(a_{\max}-a_{\min})/2$ and $\|B\|=c_2=(b_{\max}-b_{\min})/2$.
Then $N\le c_1^2+c_2^2$, and the denominator of $g$ is $4(c_1^2+c_2^2)$. This gives "$\le$".
For $A=\sigma_k$, $B=\pm\sigma_k^T$ we get $F_Q=8g_k^\pm$ and denominator 8. This gives "$\ge$". The string $I\cdots I$ gives 0. ∎ (Check 1 tests $F_Q=8g^\pm$ against the spectral definition.)

A site with $k_i=I$ has equal factors in $\mu(s)$ and $\mu(sk)$ and always commutes. It can be removed. So only $t=(a,b,c)$ matters.

**Order of the weights.** Relabelling $X,Y,Z$ permutes the strings. Replacing $q_s$ by $q_{sP}$ for a fixed Pauli $P$ at every site keeps each pair $\{\mu(s),\mu(sk)\}$. It changes all commutation signs with $k$ by one common factor. So it can only exchange $g_k^+$ and $g_k^-$. Hence we may assume

$$q=(q_0,q_1,q_2,q_3),\qquad q_0\ge q_1\ge q_2\ge q_3 ,$$

for $I,X,Y,Z$. We also write $x=q_0$, $z=q_2$, $y=q_3$.

If $q_0\le1/2$, then $\rho$ is separable (R. Horodecki and M. Horodecki, PRA 54, 1838 (1996)). Then $\rho^{\otimes n}$ is separable, and its gain is at most 1 for every $n$. The theorem is trivial there.

**From now on $q_0>1/2$.**

## 2. A supermultiplicative form

For a string $t$ define

$$s_t^\pm=2\!\!\sum_{s:\ \sigma_s\sigma_k=\pm\sigma_k\sigma_s}\!\!h(\mu(s),\mu(sk)),\qquad C_t=c_1^ac_2^bc_3^c,\quad c_j=2(q_0+q_j)-1 .$$

For the empty string, $s^+=1$, $s^-=0$ and $C=1$.

**Lemma 1.** $g_t^+=1+C_t-2s_t^+$ and $g_t^-=1-C_t-2s_t^-<1$. So $t$ is useful if and only if $s_t^+<\tfrac12C_t$.

*Proof.* Use $(u-v)^2/(u+v)=(u+v)-4h(u,v)$. Take one site with Pauli $j$. The commuting weights add up to $q_0+q_j$, and the others to $1-q_0-q_j$. Their difference is $c_j$. So the total weight of the commuting (anticommuting) strings $s$ is $(1\pm C_t)/2$. The map $s\mapsto sk$ keeps the class. So $\sum(\mu(s)+\mu(sk))=1\pm C_t$ on the two classes. Finally $c_j>0$, because $q_0>1/2$. So $C_t>0$ and $g_t^-<1$. ∎ (Check 2.)

**Lemma 2 (composition).** For strings $t,u$:

$$s^+_{t+u}\ge s_t^+s_u^++s_t^-s_u^-,\qquad s^-_{t+u}\ge s_t^+s_u^-+s_t^-s_u^+ .$$

This holds for all nonnegative weights, also without normalization.

*Proof.* For positive numbers, the harmonic–arithmetic mean inequality gives

$$h(xu,yv)+h(xv,yu)=xyuv\Bigl[\frac1{xu+yv}+\frac1{xv+yu}\Bigr]\ge\frac{4xyuv}{(x+y)(u+v)}=4h(x,y)h(u,v).$$

(Check 4 is the polynomial identity behind this step. If one weight is zero, the inequality is trivial.)
Take a string $s$ on the $t$ part and a string $s'$ on the $u$ part. The two parts multiply the commutation signs.
The map $s'\mapsto s'k'$ keeps the sign class. Average the sum over $s'$ and $s'k'$. The inequality gives $\sum_{s'}h(\mu(s)\mu(s'),\mu(sk)\mu(s'k'))\ge2h(\mu(s),\mu(sk))\sum_{s'}h(\mu(s'),\mu(s'k'))$. Sum over $s$, multiply by 2, and add the two sign combinations. ∎ (Check 3.)

**Lemma 3 (monotonicity).** For nonnegative weights without normalization, $s_t^\pm$ is nondecreasing in each $q_i$. It is homogeneous of degree $|t|$.

*Proof.* $\partial h/\partial x=y^2/(x+y)^2\ge0$, and each $\mu(s)$ is a monomial with coefficient 1. ∎ (Check 3.)

**Deletable strings.** Call a nonempty string $d$ *deletable* at $q$ if $s_d^+\ge C_d$.

**Reduction principle.** Fix $q$ with $q_0>1/2$. Suppose that every nonempty string contains a deletable substring or is useless. Then all strings are useless.

*Proof.* Use induction on $|t|$. Let $t$ contain a deletable $d$. By Lemma 2, $s_t^+\ge s_d^+s_{t-d}^+\ge C_d\,s_{t-d}^+$. By induction $s_{t-d}^+\ge\frac12C_{t-d}$. (If $t-d$ is empty, then $s^+=1=C$.) So $s_t^+\ge\frac12C_t$. ∎

If one copy is useless, then the string $Z$ gives $s^+_Z=4xy/(x+y)\ge\frac12c_3$. Put $x=\frac12+\delta$. Then $\delta+y\le4xy/(x+y)\le4y$, so

$$0<\delta\le3y .\tag{1}$$

So $y>0$. Also $y\le(1-x)/3$, so (1) gives $x-\frac12\le1-x$. Hence $x\le\frac34$.

## 3. The region $q_3\le1/64$

There is no uniform gap near $q_0=1/2$. This lemma removes that boundary.

**Lemma 4.** Let $q_0>1/2$ and $q_3\le1/64$, and let one copy be useless. Then all strings are useless.

*Proof.* Put $\sigma=y+z$. Then $q_1=\frac12-\delta-\sigma$. From $2z\le q_1+q_2=\frac12-\delta-y$ we get $z\le\frac14-\frac y2$ and $\sigma\le\frac14+\frac y2$.

*(a) $X$ is deletable.* The claim $s_X^+=4xq_1/(x+q_1)\ge c_1=2(\delta+q_1)$ is $2xq_1-(x+q_1)(\delta+q_1)\ge0$. The left side equals (check 5)

$$\tfrac\sigma2-\sigma^2-2\delta^2-2\delta\sigma .$$

By (1), and by $y\le\sigma/2$, we have $\delta\le\frac32\sigma$. So $2\delta^2\le9y\sigma$ and $2\delta\sigma\le6y\sigma$. The left side is at least $\sigma(\frac12-\sigma-15y)\ge\sigma(\frac14-\frac{31}2y)>0$ (check 8).

*(b) $ZZ$ is deletable.* Take the two strings $s=IZ$ and $s=ZI$. They commute with $ZZ$ and have $\mu(s)=\mu(sk)=xy$. So $s_{ZZ}^+\ge2xy\ge y$. By (1), $C_{ZZ}=4(\delta+y)^2\le64y^2\le y$.

*(c) $Y$ or $YY$ is deletable.* As in (b), $s_{YY}^+\ge2xz\ge z$, and $C_{YY}=4(\delta+z)^2$.
- If $z\le\frac1{64}$: $\delta\le3y\le3z$. So $C_{YY}\le64z^2\le z$.
- If $\frac1{64}\le z\le\frac9{64}$: $\delta\le\frac3{64}$. Then $z-4(z+\frac3{64})^2=4(z-\frac1{64})(\frac9{64}-z)\ge0$ (check 6). So $YY$ is deletable.
- If $\frac9{64}\le z\le\frac14$: $Y$ is deletable if $2xz-(x+z)(\delta+z)\ge0$. The left side equals $\frac z2-z^2-\frac\delta2-\delta^2$ (check 7). It increases with $z\le\frac14$ and decreases with $\delta\le\frac3{64}$. At $z=\frac9{64}$, $\delta=\frac3{64}$ it is positive (check 8).

So a nonempty string without deletable substring is $Y$, $Z$ or $YZ$. By the reduction principle it is enough that these three are useless. $Z$ is useless by assumption.

*(d) $Y$ is useless.* Put $f(w)=2(x+w)-1-8xw/(x+w)$. A one-site string with weight $w$ is useful if and only if $f(w)>0$. For $0\le w\le x$, $f'(w)=2-8x^2/(x+w)^2\le0$. So $f(z)\le f(y)\le0$.

*(e) $YZ$ is useless.* We must show $s^+_{YZ}\ge\frac12C_{YZ}=2(\delta+z)(\delta+y)$. By (1), the right side is at most $8y(\delta+z)$.
- Case $\delta+z\le\frac18$. The strings $IZ$ and $YI$ commute with $YZ$. They are exchanged by $s\mapsto sk$, with $\mu(IZ)=xy$ and $\mu(YI)=xz$. So $s_{YZ}^+\ge4h(xy,xz)=4x\frac{yz}{y+z}\ge2\frac{yz}{y+z}\ge y\ge8y(\delta+z)$.
- Case $\delta+z>\frac18$. Then $z>\frac18-\frac3{64}=\frac5{64}\ge5y$. Use Lemma 2: $s_{YZ}^+\ge s_Y^+s_Z^++s_Y^-s_Z^-$.
  - $s_Y^+=4z\frac{x}{x+z}\ge4z\cdot\frac23$, because $z\le\frac14\le\frac x2$. Also $s_Z^+=4y\frac{x}{x+y}\ge4y\cdot\frac{32}{33}$, because $y\le\frac1{64}\le\frac x{32}$. The product is at least $\frac{1024}{99}yz>10yz$.
  - $s_Y^-=4h(q_1,y)\ge4y\cdot\frac56$, because $q_1\ge z\ge5y$. Also $s_Z^-=4h(q_1,z)\ge2z$, because $q_1\ge z$. The product is at least $\frac{20}3yz>6yz$.

  Together $s_{YZ}^+\ge16yz\ge8y(z+\frac3{64})\ge8y(\delta+z)$, because $z\ge\frac3{64}$.

So all strings are useless. ∎ (Check 9 tests (a)–(e) on exact sample states. It is only a cross-check.)

Lemma 4 is stronger than needed. In this region one copy already decides.

## 4. The region $q_3\ge1/64$

By Section 2, the states that are not useful with one copy have $\frac12<x\le\frac34$. Also $\frac1{64}\le y\le z\le\frac14$. So they lie in the box

$$R=[\tfrac12,\tfrac34]\times[\tfrac1{64},\tfrac{17}{64}]\times[\tfrac1{64},\tfrac{17}{64}]\ni(x,y,z),\qquad q_1=1-x-y-z .$$

**Lemma 5.** Let $q\in R$ be ordered with $q_0>\frac12$. If all strings of length $\le3$ are useless, then all strings are useless.

*Proof (computer-assisted).* The program divides $R$ into 1716 boxes. Corners are integers over $D=2^{24}$. Let a box have corners $x^\mp,y^\mp,z^\mp$. Define

$$q^{lo}=(x^-,\ \max(1-x^+-y^+-z^+,\,z^-),\ z^-,\ y^-),\qquad q^{up}=(x^+,\ \min(1-x^--y^--z^-,\,x^+),\ z^+,\ y^+).$$

Every ordered state $q$ in the box satisfies $q^{lo}\le q\le q^{up}$ componentwise. By Lemma 3, $s_t^\pm(q^{lo})\le s_t^\pm(q)\le s_t^\pm(q^{up})$. In the same way

$$c_1\le1-2(y^-+z^-),\quad c_2\le2(x^++z^+)-1,\quad c_3\le2(x^++y^+)-1,\quad c_3\ge2(x^-+y^-)-1 .$$

This gives an upper bound $C_t^{up}$ for all $t$, and a lower bound $C_t^{lo}$ for $t=Z,ZZ,ZZZ$. Each box has one of three certificates.

1. **Outside (435 boxes).** $y^->z^+$, or $1-x^--y^--z^-<z^-$, or $1-x^+-y^+-z^+>x^+$. Then no point has $y\le z\le q_1\le x$.
2. **Useful (508 boxes).** $C_t^{lo}>2s_t^+(q^{up})$ for $t=Z$, $ZZ$ or $ZZZ$. Then at most three copies are enough at every point.
3. **Closed (773 boxes).** The program lists strings by length $n=1,2,\dots$ It keeps only strings without a known deletable substring.
   - If $s_t^+(q^{lo})\ge C_t^{up}$, then $t$ is deletable on the whole box.
   - Otherwise, for $n\ge4$, the program requires $2s_t^+(q^{lo})\ge C_t^{up}$. Then $t$ is useless on the whole box.
   - For $n\le3$ nothing is required, because uselessness is assumed in the lemma.

   The search ends when no string is left at some length. So every string of length $\ge4$ contains a deletable substring or is useless. Strings of length $\le3$ are useless by assumption. The reduction principle proves the claim at every point of the box.

If no certificate is found, the box is halved. The program ends with every box certified (check 10). It also proves that the boxes are disjoint, up to faces, and fill $R$ exactly (check 11).

*Arithmetic.* Weights are integers over $D$. By homogeneity both sides of each comparison carry the factor $D^n$. Each term of $s_t$ is rounded down for $q^{lo}$ and up for $q^{up}$. For strings of length above 7 the program first uses the lower bound of Lemma 2, built from shorter strings. If this is not enough, it uses direct evaluation. No floating-point number is used. ∎

**Proof of the main theorem.** Let no string of length $\le3$ be useful. If $q_0\le\frac12$, all gains are at most 1. If $q_0>\frac12$ and $q_3\le\frac1{64}$, use Lemma 4. If $q_0>\frac12$ and $q_3\ge\frac1{64}$, then $q\in R$ by Section 2, and Lemma 5 applies. So no string of any length is useful. By Theorem 0, $g(\rho^{\otimes n})\le1$ for all $n$. ∎

**Consequence.** A Bell-diagonal state can be activated by copies if and only if $g_t^\pm(q)>1$ for one of the 19 strings with $|t|\le3$. This is a finite exact test.

**Rank-3 face.** If $q_0>\frac12$ and $q_3=0$, then (1) fails. So one copy is already useful.

## 5. Negative controls and limits

- The same box test rejects the false claims "two copies are enough" (Werner $p=0.62$) and "one copy is enough" (Werner $p=0.635$). With three copies it accepts both points (checks 13–15).
- It rejects the undivided box $R$. The covering test rejects a partition with a missing, doubled or shrunken box (checks 16–19).
- Part (b) of Lemma 4 fails if $\frac1{64}$ is replaced by $\frac1{16}$ (check 20). The reversed form of Lemma 2 fails (check 21).
- Four proposed counterexamples are rejected (checks 22–25).
- The theorem covers Bell-diagonal states only, which up to local unitaries are the two-qubit states with maximally mixed marginals. The proposal shows that no finite number is enough for general two-qubit states with ancillas. There is no conflict.
- The proof depends on the correctness of the short program and of Python integer arithmetic. It is not formalized in a proof assistant.

## 6. How to run

`python3 -I -B verify_all.py` needs only the Python 3 standard library (3.9 or later). It exits 0 if and only if all checks pass. It uses up to 6 small worker processes. The output is in `verification_output.txt`.

## References

- Problem statement and earlier results: `PROBLEM.md` and `sources.md` of OP-0078. Theorem 0 and the scalar form of Lemma 2 come from there. The two-sign form, the deletion principle, Lemmas 4 and 5 and the main theorem are new here.
- G. Tóth, T. Vértesi, P. Horodecki, R. Horodecki, PRL 125, 020402 (2020): metrological gain and the separable limit.
- R. Horodecki, M. Horodecki, PRA 54, 1838 (1996): Bell-diagonal states and their separability.
