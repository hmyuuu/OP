# OP-0069: five local settings never identify every pure state of three qubits

**Status: PARTIAL RESULT.** The six-setting question is not decided here.

**Contributor (sole):** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Results

A *local setting* on $n$ qubits is a list $a=(a_1,\dots,a_n)$ of nonzero axes $a_p\in\mathbb R^3$. It returns $\langle\prod_{p\in J}\hat a_p\cdot\vec\sigma^{(p)}\rangle$ for every nonempty $J$. $N(n)$ is the smallest number of settings that identifies every pure state of $n$ qubits.

> **Theorem 1.** For every $n\ge2$, no set of $n+2$ local settings identifies every pure state of $n$ qubits. So $N(n)\ge n+3$. In particular $N(3)\ge6$.

> **Theorem 2.** Let $n=3$ and $s\ge1$. If $4+s$ settings contain $s$ settings with parallel axes on one qubit, they do not identify every pure state. In particular ($s=2$), an identifying set of six settings must use six pairwise non-parallel axes on each qubit.

> **Proposition 3.** If the axes used on one qubit do not span $\mathbb R^3$, the settings fail. This holds for any number of settings.

> **Corollary 4.** A set of six settings on three qubits fails in each of these cases:
> (a) it is closed under all permutations of the qubits, and some setting has axes that are not all parallel;
> (b) it is mapped to itself (axes up to sign) by a local rotation $(R_1,R_2,R_3)$ that moves some setting but keeps the axis line of that setting on some qubit.

With the certificate for seven settings in the problem statement, the known range changes from $5\le N(3)\le7$ to

$$6\le N(3)\le7 .$$

This settles the first partial result that the problem asks for ("prove that five settings always fail"). For $n=2$, Theorem 1 gives a new elementary proof of the bound $N(2)\ge5$ of Carmeli et al. [1, Section 7]. They use that $SO(3)$ does not embed in $\mathbb R^4$.

**What stays open.** Whether six settings with pairwise non-parallel axes on every qubit can identify every pure state of three qubits. If not, $N(3)=7$.

All ambiguous pairs in Theorems 1 and 2 are of GHZ type, $|u_1\cdots u_n\rangle\pm e^{i\varphi}|u_1^\perp\cdots u_n^\perp\rangle$.

## 1. GHZ-type matrices

We use the criterion of the problem statement. A set fails if and only if there is a nonzero traceless Hermitian $Q$ of rank 2 with zero data in every setting.

A *frame* is a vector $w=x+iy\in\mathbb C^3$ with $x,y\in\mathbb R^3$ orthonormal. Its normal is $\nu=x\times y$. Frames are, up to a positive factor, exactly the nonzero isotropic vectors ($w\cdot w=0$, bilinear product). The conjugate $\bar w$ is a frame with normal $-\nu$.

**Lemma 1.** Let $w_1,\dots,w_n$ be frames. Put $M=\bigotimes_p w_p\cdot\vec\sigma$ and $Q=\tfrac12(M+M^\dagger)$. Then $Q$ is Hermitian, traceless and of rank 2. For real $a_1,\dots,a_n$,

$$\mathrm{Tr}\Bigl[Q\prod_{p\in J}a_p\cdot\vec\sigma^{(p)}\Bigr]=\begin{cases}0,&J\ne\{1,\dots,n\},\\ 2^n\,\mathrm{Re}\prod_p a_p\cdot w_p,&J=\{1,\dots,n\}.\end{cases}$$

*Proof.* Rotate so that $w=e_1+ie_2$. Then $w\cdot\vec\sigma=2|0\rangle\langle1|$. So $M=2^n|U\rangle\langle U^\perp|$ with orthonormal product vectors $U,U^\perp$, and $Q$ has eigenvalues $\pm2^{n-1}$ and zeros. The data formula follows from $\mathrm{Tr}(w\cdot\vec\sigma)=0$ and $\mathrm{Tr}[(a\cdot\vec\sigma)(w\cdot\vec\sigma)]=2\,a\cdot w$. $\square$

So a set of settings $a^1,\dots,a^K$ fails if there are frames with

$$\mathrm{Re}\prod_p a^k_p\cdot w_p=0\qquad(k=1,\dots,K).\tag{1}$$

If $w_p$ has normal $\nu_p=\pm\hat a^k_p$, then $a_p^k\cdot w_p=0$, and equation $k$ holds. We say that qubit $p$ *kills* setting $k$.

**Openness.** The frames form a compact space, and (1) is continuous. If (1) has no solution for some settings, then it has no solution for all nearby settings. So, in a proof by contradiction, we may move the axes slightly to a general position.

## 2. Two quadratic forms

**Lemma 2.** Let $D$ be a complex symmetric $3\times3$ matrix with $r^TDr\ne0$ for all real $r\ne0$. Then there is $\theta\in\mathbb R$ such that $\mathrm{Re}(e^{i\theta}D)$ is positive definite.

*Proof.* Put $q(r)=r^TDr$ on the sphere $S^2$. It maps to $\mathbb C\setminus\{0\}$. The sphere is simply connected, so there is a continuous $\phi:S^2\to\mathbb R$ with $q=|q|e^{i\phi}$.

*$\phi$ is even.* Since $q(-r)=q(r)$, the difference $\phi(-r)-\phi(r)$ is a constant $2\pi m$. Exchanging $r$ and $-r$ gives $m=-m$, so $m=0$.

*The range of $\phi$ is shorter than $\pi$.* Suppose not. The range is an interval, so there are $r,r'$ with $\phi(r')=\phi(r)+\pi$. Multiply $D$ by a phase. Then $q(r)=a>0$ and $q(r')=-b<0$, and $r,r'$ are linearly independent. Let $r_t$ be the normalized vector $\cos t\,r+\sin t\,r'$ for $0\le t\le\pi$. Up to a positive factor,

$$q(r_t)=a\cos^2t-b\sin^2t+2B\cos t\sin t,\qquad B=r^TDr'.$$

If $\mathrm{Im}\,B=0$, this is real and changes sign on $[0,\pi/2]$. So $q$ has a zero, a contradiction. If $\mathrm{Im}\,B>0$, then $\mathrm{Im}\,q>0$ for $0<t<\pi/2$ and $\mathrm{Im}\,q<0$ for $\pi/2<t<\pi$. So $\phi(r_t)$ increases by $\pi$ on the first half and by $\pi$ on the second half. This gives $\phi(-r)=\phi(r)+2\pi$, which contradicts evenness. If $\mathrm{Im}\,B<0$, the same argument gives $-2\pi$.

*End.* By compactness the range is $[\alpha,\beta]$ with $\beta-\alpha<\pi$. Take $\theta=-(\alpha+\beta)/2$. Then $\mathrm{Re}(e^{i\theta}q)>0$ on $S^2$. $\square$

(The lemma is false for two variables: $q=(r_1+ir_2)^2$.)

## 3. The angle inequality

For three pairwise non-parallel axes $a^i_p,a^l_p,a^m_p$ on qubit $p$ define

$$u_p(i;l,m)\in[0,\tfrac\pi2]:\ \text{the angle between the planes }\langle a^i_p,a^l_p\rangle\text{ and }\langle a^i_p,a^m_p\rangle .$$

Equivalently, it is the angle between the lines spanned by the projections of $a_p^l$ and $a_p^m$ to the plane $(a_p^i)^\perp$.

**Lemma 3.** Let $f$ be a qubit. For each $p\ne f$ choose a setting $\sigma(p)$, and let qubit $p$ kill setting $\sigma(p)$. Suppose that exactly three settings $k,l,m$ are not killed. Assume general position: $a^k_p,a^l_p,a^m_p$ are pairwise non-parallel and not parallel to $a^{\sigma(p)}_p$ for $p\ne f$, and $a_f^k,a_f^l,a_f^m$ are linearly independent. If (1) has no solution, then for all signs

$$\Bigl|\sin\Bigl(\sum_{p\ne f}\pm u_p(\sigma(p);l,m)\Bigr)\Bigr|<\sin u_f(k;l,m).\tag{2}$$

*Proof.* For $p\ne f$ choose a frame $w_p$ with normal $\pm\hat a_p^{\sigma(p)}$. Put $c_h=\prod_{p\ne f}a^h_p\cdot w_p$ for $h\in\{k,l,m\}$. These numbers are not zero. Equations (1) for the killed settings hold. The other three are $\mathrm{Re}(c_h\,a^h_f\cdot w)=0$ for the frame $w=w_f$.

*Reduction.* Let $d_k,d_l,d_m$ be the dual basis of $a_f^k,a_f^l,a_f^m$. A vector $w\in\mathbb C^3$ satisfies the three equations if and only if $c_h\,a_f^h\cdot w=ir_h$ with real $r_h$, that is $w=i\sum_h(r_h/c_h)d_h$. Then

$$w\cdot w=-r^TDr,\qquad D_{gh}=\frac{d_g\cdot d_h}{c_gc_h}.$$

A real $r\ne0$ with $r^TDr=0$ would give a nonzero isotropic $w$, hence a frame that solves (1). So there is no such $r$. By Lemma 2 there is $\theta$ with $\mathrm{Re}(e^{i\theta}D)>0$.

*The block of $l,m$.* Write $c_h=|c_h|e^{i\gamma_h}$, $\delta=\gamma_l-\gamma_m$, $t=\theta-\gamma_l-\gamma_m$ and $G=d_l\cdot d_m/(|d_l||d_m|)$. After positive rescaling of rows and columns, the $2\times2$ block is

$$\begin{pmatrix}\cos(t-\delta)&G\cos t\\ G\cos t&\cos(t+\delta)\end{pmatrix}>0 .$$

Its determinant is positive, and $\cos(t-\delta)\cos(t+\delta)=\cos^2t-\sin^2\delta$. So $\sin^2\delta<(1-G^2)\cos^2t\le1-G^2$. Since $d_l\parallel a_f^m\times a_f^k$ and $d_m\parallel a_f^k\times a_f^l$, we have $|G|=\cos u_f(k;l,m)$. Hence $|\sin\delta|<\sin u_f(k;l,m)$.

*The phase $\delta$.* We have $\delta=\sum_{p\ne f}\delta_p$ with $\delta_p=\arg(a^l_p\cdot w_p)-\arg(a^m_p\cdot w_p)$. The number $a\cdot w_p$ is the projection of $a$ to the plane normal to $a_p^{\sigma(p)}$, written as a complex number. So $\delta_p\equiv\pm u_p(\sigma(p);l,m)\pmod\pi$. Replacing $w_p$ by $\bar w_p$ is allowed, because it only reverses the normal. It changes $\delta_p$ to $-\delta_p$. So all sign patterns occur. $\square$

**Lemma 5 (lines in a plane).** For $m$ lines through one point in a plane, the sum of the $\binom m2$ angles in $[0,\pi/2]$ is at most $\frac{\pi}{2}\lfloor m^2/4\rfloor$. For $m=3$ this is $\pi$, for $m=4$ it is $2\pi$.

*Proof.* Lines are points on a circle of length $\pi$, and the angle is the arc distance. Let the points have cyclic order $0,\dots,m-1$. For $1\le s<m/2$, the $m$ pairs $\{i,i+s\}$ have distances of sum at most $s\pi$, because the arcs cover the circle $s$ times. If $m$ is even, the $m/2$ pairs with $s=m/2$ have distance at most $\pi/2$ each. For $m$ even the total is at most $\pi\frac{(m/2-1)(m/2)}2+\frac{m\pi}4=\frac{\pi m^2}8$. For $m$ odd it is at most $\pi\frac{(m-1)(m+1)}{8}$. $\square$

## 4. Proof of Theorem 2

Suppose that such a set identifies every pure state. Then (1) has no solution. Let $S$ be the $s$ settings with parallel axes on qubit 1 and let $R$ be the other four. By openness we may assume general position: on every qubit all axes are pairwise non-parallel and any three are independent, except that the axes of $S$ on qubit 1 stay parallel.

Let qubit 1 kill all of $S$. Let $u_1(l,m)$ be the angle $u_1(i;l,m)$ with $i\in S$. Take a pair $\{l,m\}\subset R$ and write $R\setminus\{l,m\}=\{j,k\}$.

- Qubit 2 kills $j$ and qubit 3 is free. Lemma 3 gives $|\sin(u_1\pm u_2)|<\sin u_3$ with $u_1=u_1(l,m)$, $u_2=u_2(j;l,m)$, $u_3=u_3(k;l,m)$.
- Qubit 3 kills $k$ and qubit 2 is free. Lemma 3 gives $|\sin(u_1\pm u_3)|<\sin u_2$ with the same three angles.

(Lemma 3 is stated for one killed setting per qubit. Its proof only uses that exactly three settings remain, so qubit 1 may kill all of $S$.)

**Lemma 4.** Let $u_1,u_2,u_3\in[0,\pi/2]$ satisfy $|\sin(u_1\pm u_2)|<\sin u_3$ and $|\sin(u_1\pm u_3)|<\sin u_2$. Then $u_1+u_2+u_3>\pi$.

*Proof.* The hypotheses are symmetric in $u_2,u_3$, so let $u_2\le u_3$. If $u_1+u_3\le\pi/2$, then $\sin(u_1+u_3)\ge\sin u_3\ge\sin u_2$, a contradiction. So $\pi/2<u_1+u_3\le\pi$, and $\sin(\pi-u_1-u_3)<\sin u_2$ with both arguments in $[0,\pi/2]$. Hence $\pi-u_1-u_3<u_2$. $\square$

There are 6 pairs $\{l,m\}$ and 2 ways to order $(j,k)$. This gives 12 inequalities

$$u_1(l,m)+u_2(j;l,m)+u_3(k;l,m)>\pi .$$

Add them. Each $u_1(l,m)$ occurs twice. Each $u_2(j;l,m)$ and each $u_3(k;l,m)$ occurs once. So

$$2\sum_{\{l,m\}}u_1(l,m)+\sum_{q=2,3}\ \sum_{j\in R}\ \sum_{\{l,m\}\subset R\setminus j}u_q(j;l,m)>12\pi .$$

By Lemma 5 with four lines, the first sum is at most $2\pi$, so the first term is at most $4\pi$. By Lemma 5 with three lines, each inner sum over $\{l,m\}$ is at most $\pi$. So the second term is at most $2\cdot4\cdot\pi=8\pi$. The left side is at most $12\pi$, a contradiction. $\square$

The case $s=1$ says that five settings always fail for three qubits. The case $s=2$ is the statement about six settings.

## 5. Proof of Theorem 1

For $n=3$ this is Theorem 2 with $s=1$. Here is a proof for all $n\ge2$. Suppose that at most $n+2$ settings identify every pure state. Add settings until there are exactly $n+2$, and move them to general position. Then (1) has no solution.

Fix a pair $\{l,m\}$ and a bijection $\sigma$ from the qubits to the other $n$ settings. Put $u_p=u_p(\sigma(p);l,m)$ and $e_p=\pi/2-u_p\in[0,\pi/2]$. For each qubit $f$, let every qubit $p\ne f$ kill $\sigma(p)$. The remaining settings are $l$, $m$ and $k=\sigma(f)$. Lemma 3 gives, for every $f$ and all signs,

$$\Bigl|\sin\Bigl(\sum_{p\ne f}\pm u_p\Bigr)\Bigr|<\sin u_f=\cos e_f.\tag{3}$$

**Lemma 6.** If $n$ is even, (3) is impossible. If $n$ is odd, (3) implies $\sum_pe_p<\pi/2$.

*Proof.* Order the qubits so that $e_1\ge e_2\ge\dots\ge e_n$. We use one fact. If the numbers $e_{r+1}\ge\dots\ge e_n$ get alternating signs $+,-,+,\dots$, their sum lies in $[0,e_{r+1}]\subset[0,e_r]$ (it is 0 if there are none).

*$n$ even.* Take $f=1$ and alternating signs $s_p$ for $p\ge2$. Then $T=\sum_{p\ge2}s_pe_p\in[0,e_1]$. The number $n-1$ of terms is odd, so $\sum_{p\ge2} s_pu_p=(\text{odd})\frac\pi2-T$ and $|\sin\sum s_pu_p|=\cos T\ge\cos e_1$. This contradicts (3).

*$n$ odd.* Suppose $\sum_pe_p\ge\pi/2$. Let $r$ be the smallest index with $e_1+\dots+e_r\ge\pi/2$. Then $T_0=e_1+\dots+e_{r-1}\in[\frac\pi2-e_r,\frac\pi2)$. Take $f=r$, signs $+$ for $p<r$ and alternating signs for $p>r$. Then $T=\sum_{p\ne r}s_pe_p\in[\frac\pi2-e_r,\frac\pi2+e_r]$, so $\sin T\ge\cos e_r$. The number of terms is even, so $\sum_{p\ne r} s_pu_p=(\text{even})\frac\pi2-T$ and $|\sin\sum s_pu_p|=\sin T\ge\cos e_r$. This contradicts (3). $\square$

So Theorem 1 holds for even $n$. Let $n\ge3$ be odd. Write $e_p(i;l,m)=\pi/2-u_p(i;l,m)$. Average the inequality of Lemma 6 over all $n!$ bijections:

$$\frac1n\sum_p\sum_{i\ne l,m}e_p(i;l,m)<\frac\pi2 .$$

Sum over the $\binom{n+2}2$ pairs:

$$\sum_p\sum_i\sum_{\{l,m\}\not\ni i}e_p(i;l,m)<\frac\pi2\cdot\frac{n(n+2)(n+1)}2 .\tag{4}$$

For fixed $p$ and $i$, the inner sum runs over the pairs of $n+1$ lines in a plane, and $n+1$ is even. By Lemma 5 it is at least

$$\frac\pi2\Bigl[\binom{n+1}2-\frac{(n+1)^2}4\Bigr]=\frac\pi2\cdot\frac{(n+1)(n-1)}4 .$$

There are $n(n+2)$ choices of $(p,i)$. So the left side of (4) is at least $\frac\pi2\cdot\frac{n(n+2)(n+1)(n-1)}4$. For $n\ge3$ we have $\frac{n-1}4\ge\frac12$. This contradicts (4). $\square$

*Remark.* For $n=3$ the two sides of (4) are equal, so only the strict inequality in Lemma 3 gives the contradiction. The counting has no room left. It gives no information for six settings without shared axes.

## 6. Proposition 3 and Corollary 4

*Proof of Proposition 3.* Let $\nu\ne0$ be orthogonal to all axes used on qubit 1. Take any pure state $|v\rangle$ of the other qubits and put $Q=(\nu\cdot\vec\sigma)\otimes|v\rangle\langle v|$. It is traceless and Hermitian and has rank 2. If $1\in J$, its data contain the factor $\mathrm{Tr}[(a_1\cdot\vec\sigma)(\nu\cdot\vec\sigma)]=2a_1\cdot\nu=0$. If $1\notin J$, they contain the factor $\mathrm{Tr}(\nu\cdot\vec\sigma)=0$. $\square$

*Proof of Corollary 4.* (a) Let $(a,b,c)$ be a setting whose axes are not all parallel. Relabel the qubits so that $b\nparallel c$. Then $(a,c,b)$ is another setting of the set, and both have the axis $a$ on qubit 1. Apply Theorem 2 with $s=2$.
(b) The moved setting and its image are different settings with parallel axes on one qubit. Apply Theorem 2 with $s=2$. $\square$

## 7. Verification

`python3 -I -B verify_all.py` needs only the standard library. Its output is in `verification_output.txt`. The proofs above do not depend on it. It tests their ingredients exactly.

- **Lemma 1** on random rational frames. Planted sets of 5, 6 and 7 settings get an exact rational $Q$, checked with the original criterion.
- **Theorems 1 and 2** on random sets with rational unit axes. For each choice of killed settings, the form $D$ has rational entries. The program finds either a rational direction in which $D$ is positive definite, or positive weights with $\sum\lambda_hr_h^TDr_h=0$. The second certificate excludes a definite direction, so by Lemma 2 a solution of (1) exists. Every tested set had such a certificate.
- **Lemma 3**: the bound is checked in rational arithmetic for every definite form that was found.
- **Lemmas 4, 5, 6** on grids of rational multiples of $\pi$, in integer arithmetic, and the counts in Sections 4 and 5.
- **Negative controls**: a changed axis, forged certificates, Lemma 2 in two variables, and weakened hypotheses in Lemma 4.

Random and grid tests do not prove the theorems for all axes. The proofs in Sections 1 to 6 do.

## 8. Numerical observations on six settings (not a proof)

These are floating-point observations. They prove nothing.

- I searched for six settings without a solution of (1). The search used gradient descent on the size of the solution set and then random improvement. It covered sets without symmetry and 17 symmetry types.
- I kept 76 optimized sets of six. Each one has a GHZ-type ambiguous pair, with a sum of squared data differences below $10^{-20}$ for unit axes.
- As a control, the same method was used for seven settings. In minutes it found sets without a GHZ-type pair; for the best one the smallest residual found was about $10^{-2}$. Only GHZ-type pairs were tested there.

So the numerical evidence still points to $N(3)=7$. The search was short, and it does not exclude six.

## 9. Sources

1. C. Carmeli, T. Heinosaari, J. Schultz, A. Toigo, *How many orthonormal bases are needed to distinguish all pure quantum states?*, [arXiv:1504.01590](https://arxiv.org/abs/1504.01590). Section 7 was opened and read: four product bases, built from one basis per qubit, do not distinguish all pure states of two qubits. The journal version was not opened.
2. The problem statement of OP-0069 with `sources.md` and `verify_proposal.py` ([issue 12249](https://github.com/OpenRSI-Foundation/physics-commons/issues/12249), read as local copies). Used for the criterion and for $N(3)\le7$. Its verifier was run here: 30 passed, 0 failed.

One web search for lower bounds on local settings found no earlier statement of Theorem 1 or 2. This was not a full literature search.
