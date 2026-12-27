# PC-91133 · A finite-size bound and stability for signed Ising squeezing

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result and scope

Use the state, angle range, and squared Wineland parameter of [PC-91133](https://github.com/OpenRSI-Foundation/physics-commons/issues/9732). Thus $N=m^3$, $d=m^2$, and a real symmetric zero-diagonal array with at most $d$ nonzeros in each row and $`|\theta_{ij}|<\pi/2`$ acts on $|+\rangle^{\otimes N}$ by $`\exp(-i\sum_{i<j}\theta_{ij} Z_i Z_j/2)`$. Put

```math
\Phi(u)=e^u-u+u^3/6,\qquad F(u)=e^u\Phi(u)/u,\qquad
C_1=F(u_*)=\min_{u>0} F(u).
```

**Theorem.** For every integer $m\ge 1000$,

```math
\boxed{\quad C_1-10^{12}/m\ \le\ m^2 S_m\ \le\ m^2 S_m^+
                 \ \le\ C_1+1000/m .\quad}                                      \tag{1}
```

Here $S_m^+$ restricts all angles to be nonnegative. In particular the answer is yes, the full limit is $C_1$, and the possible sign advantage in the *unscaled* infimum is $O(m^{-3})$. The constants in (1) are deliberately loose.

For a given pulse write $`t_{ij}=\tan\theta_{ij}`$. Pad the list of nonzero tangents in row $i$ with zeros to length $d$, calling the list $t_i^{\rm pad}$. Set $\Delta=m^2\xi^2-C_1+10^{12}/m$. For every $m\ge2$ there is a global sign $`\varepsilon\in\{-1,1\}`$ such that

```math
\frac1N\sum_i\min\left\{1,\sum_{k=1}^d
 \left(\varepsilon t^{\rm pad}_{ik}-\frac{\sqrt{u_*}}m\right)^2\right\}
 \le 2100\Delta .                                                                  \tag{2}
```

In particular the fraction of the $Nd$ slots that are empty or have the wrong sign is at most $`2100\Delta/u_*`$. The truncation in (2) allows arbitrarily large tangents on exceptional rows.

**Relation to prior work.** The [problem note](https://github.com/DelicateNorman/signed-ising-squeezing/blob/082d3e0040cc864ccf2b6be51088330c861db7c7/proof.tex) gives the noise decomposition and upper-bound strategy. [Issue #10581](https://github.com/OpenRSI-Foundation/physics-commons/issues/10581) already claims the full signed limit and qualitative equality conditions. Its [pinned proof](https://github.com/sultan11th/physics-commons-research/blob/0ed8ff2854c365e553d3ce4ee6dca296036bdde9/pc-91133/proof.md) introduces the two projection tests used below and explicitly leaves rates open. The advances here are the explicit rate (1) and the coupling-level estimate (2). In particular we retain the decrease in the test norm when its diagonal is removed, approximate the entrywise square by a linear function of a polarization-weighted matrix, and charge the resulting error to a measured loss of polarization. We also sum the orders directly at finite $m$ and use fixed-size sampling for the upper bound. No asymptotic theorem from either source is assumed.

All averages below are uniform over sites unless indicated. Matrix and tensor norms without a subscript are Frobenius norms. The numerical checks and negative controls are in the accompanying single-threaded Python program. The inequalities over arbitrary dimensions are proved below.

## 1. Exact expansion and scalar minimum

For $`u>0`$ the function $f(u)=u^2 e^{-u} F'(u)$ satisfies

```math
 f(u)=e^u(2u-1)-u^2+(u^4+2u^3)/6,\qquad
 f'(u)=e^u(2u+1)-2u+(2u^3+3u^2)/3\ge1 .
```

As $f(0)=-1$ by continuation and $`f(1)>0`$, the minimizer is unique. For $`0<u\le1`$, integration using $e^u/u^2\ge1$ gives $`F(u)\ge C_1+(u-u_*)^2/2`$. Rational exponential enclosures give

```math
0.5693587021<u_*<0.5693587022,\qquad
3.8130396854<C_1<3.8130396855 .
```

Define $`p_i=\prod_j(1+t_{ij}^2)^{-1/2}`$, $M=\overline p$, $q=\overline{p^2}=M^2(1+s)$, $s\ge0$, and

```math
 z_{ij}=t_{ij}p_j,\quad s_i=\sum_j z_{ij},\quad c=\overline{s_i}
       =\overline{p_i\sum_j t_{ij}},\qquad e_i=s_i-c .
```

The last expression for $c$ uses symmetry. Write $`|S\rangle=\prod_{j\in S}Z_j|+\rangle^{\otimes N}`$ and $`t_{iS}=\prod_{j\in S}t_{ij}`$. Conjugating $Y_i$ gives $`Y_i\cos L_i+X_i\sin L_i`$ with $`L_i=\sum_j\theta_{ij}Z_j`$. Acting on the input this is

```math
 -i p_i\sum_{|S|\ {\rm even}}(-1)^{|S|/2} t_{iS}|S\cup\{i\}\rangle
 +p_i\sum_{|S|\ {\rm odd}}(-1)^{(|S|-1)/2}t_{iS}|S\rangle.
```

This follows by multiplying the factors $`\cos\theta_{ij}+iZ_j\sin\theta_{ij}`$ and using $`Y_i|+\rangle=-i Z_i|+\rangle`$. The labels are orthonormal. Both transverse means vanish and $\langle X_\Sigma\rangle=NM$ by the corresponding $`X_i\cos L_i-Y_i\sin L_i`$ formula. Let $V_k$ denote the squared norm divided by $N$ after summing order $|S|=k$ over centers. Orders are orthogonal in the real inner product by label size and the real or imaginary phase. Since $Z_i$ gives the singleton $`|\{i\}\rangle`$, the normalized transverse covariance and $`\xi^2=N\min_\phi\mathrm{Var}(Y_\Sigma\cos\phi+Z_\Sigma\sin\phi)/\langle X_\Sigma\rangle^2`$ satisfy

```math
 B=\begin{pmatrix}v+c^2&c\\ c&1\end{pmatrix},\qquad
 \xi^2=\lambda_{\min}(B)/M^2,\qquad
 v=\det B=q+\overline{e_i^2}+\sum_{k\ge2}V_k.                                      \tag{3}
```

There are at most $N\binom dk$ labels at order $k$. Cauchy–Schwarz on their amplitude sum gives, with $E_k$ the elementary symmetric polynomial and $`B_k=\overline{p_i E_k(t_i)}/m^k`$,

```math
 V_k\ge k! B_k^2\quad(0\le k\le d),\qquad
 6NV_3=\|A\|^2,\quad A_{jkn}=\sum_i p_i t_{ij}t_{ik}t_{in}
 \quad(j,k,n\ {\rm distinct}),                                                     \tag{4}
```

where $A$ vanishes on repeats. Take $`B_k=V_k=0`$ above $d$. Also $`\sum_S p_i^2 t_{iS}^2=1`$ by multiplication, so $|c|\le m$ by Cauchy–Schwarz on each row.

The lower bound and (2) are automatic for $`m<(300000)^2`$, since $`10^{12}/m>11`$ there. For the rest of the lower bound take $m\ge(300000)^2$, suppose $m^2\xi^2\le4$ and flip every sign if necessary so $c\ge0$. This flip leaves (3) invariant except for the off-diagonal sign. The trace bound on $\lambda_{\max}$ gives $M^2\le v\le4M^2(1+v+c^2)/d$. Thus $(d-4)v\le4(1+d)$ and $c^2\ge d/4-1-v$, whence

```math
 v\le5,\qquad c/m\ge0.499,\qquad \overline{e_i^2}\le5 .                            \tag{5}
```

The case $`m^2\xi^2>4`$ satisfies the lower bound and (2) immediately.

## 2. A finite generating-function estimate

Fix $b=300000$ and $m\ge b^2$. Split $`t_i=l_i+g_i`$ into disjoint supports, retaining $|t_{ij}|\le b/m$ in $l_i$ and calling the remaining positions large. Write

```math
 R_i=\|l_i\|^2,\quad x_i=m^{-1}\sum_j l_{ij},\quad
 w=\overline{p_i x_i}=My,\quad u=y^2,\quad
 p_i=a_i\kappa_i,\qquad \mu=\overline{1-\kappa_i},
```

where $`a_i,\kappa_i`$ are the cosine products on the retained and large positions. With $\alpha=1-b^2/(2d)\ge0.99$, $\log(1+r)\ge r-r^2/2$ for $r\ge0$ gives

```math
 x_i^2\le R_i,\quad a_i\le e^{-\alpha R_i/2},\quad
 a_i R_i\le1,\quad a_i\sqrt{R_i}\le 2/3 .
```

For use throughout put $`\sigma_i=\sum_j\sin^2\theta_{ij}`$, with $\sigma_i^g$ the large part. Then $`\sigma_i\le -2\log p_i`$ and $`|z_{ij}|\le|\sin\theta_{ij}|`$ by symmetry. In particular

```math
 p_i\sigma_i\le1,\quad p_i\sigma_i^{3/2}\le2,\quad
 \kappa_i\sigma_i^g\le2(1-\kappa_i),\quad
 \sigma_i^g e^{-\sigma_i^g/4}\le4(1-\kappa_i).
```

These follow by maximizing $r^\nu e^{-\gamma r}$ at $\nu/\gamma$, or from $e^x\ge1+x$ and $`\kappa_i\le e^{-\sigma_i^g/2}`$.

The absolute sum of coefficients containing a large position in $`p_i\prod_j(1+t_{ij}X/m)`$ is at most $32(1-\kappa_i)/b$. Indeed mark a large position. Each other factor in the absolute sum, including its cosine, is at most
$\exp(-\sin^2\theta_{ij}/4+1/d)$ by $\sqrt{1-r^2}\le1-r^2/2$ and $r/m\le r^2/4+1/d$ for $r=|\sin\theta_{ij}|$. Only the at most $d$ occupied positions are needed. The marked factors sum to at most $2\sigma_i^g/b$ since a large sine has magnitude at least $b/(2m)$. The other factors together are at most $e^{5/4-\sigma_i^g/4}$.

For the retained polynomial the absolute sum of coefficient errors relative to $`p_i e^{x_i X}`$ is at most $`p_i R_i e^{\sqrt{R_i}}/(2d)\le10/d`$. In the ordered $k$-tuple expansion mark a repeated pair of positions, giving the bound $`\binom{k}{2}(R_i/d)(\sum_j|l_{ij}|/m)^{k-2}/k!`$ before multiplying by $p_i$. Sum over all $k\ge2$ and use $\sqrt R\le R/4+1$. Thus

```math
 |c/m-w|\le32\mu/b,\qquad
 \sum_{k\ge0}\left|B_k-\overline{p_i x_i^k}/k!\right|\le32\mu/b+10/d .            \tag{6}
```

For the linear coefficient there is no repeat. In particular $w\ge0.498$ and $`y>0`$. Put

```math
 H=1-M e^{\alpha u/2},\quad
 T_i=R_i-2yx_i+u,\quad T=\overline{p_i T_i},\qquad S=H+s .
```

Each $T_i$ is exactly the squared distance of the padded retained row to the constant $y/m$ (using the original slots). The tangent inequality for the exponential gives

```math
 1-\mu=\overline{\kappa_i}\ge\overline{p_i e^{\alpha R_i/2}}
       \ge M e^{\alpha u/2}+(\alpha/2)e^{\alpha u/2} T,
 \qquad \mu\le H,\quad T\le3H .                                                     \tag{7}
```

Here $`\overline{p_i(R_i-u)}=T`$. We will also use the quadratic remainder. Since the second derivative of $e^x$ is at least one on the nonnegative axis, the same argument gives

```math
 2(H-\mu)\ \ge\ \alpha T+\frac{\alpha^2}{4}\overline{p_i(R_i-u)^2}.                \tag{7a}
```

The bound $0.498\le y e^{-\alpha y^2/2}$ forces $`y<2`$ by monotonicity beyond 2. In fact $`u<1`$. By (6) and weighted Cauchy–Schwarz, $B_2\ge Mu/2-32/b-10/d\ge0.999 Mu/2$ since $Mu\ge w^2$. Since $w\le1$ by $`a_i\sqrt{R_i}\le2/3`$, (6) yields $(c/m)^2+6/d\le w^2+64/b+6/d\le1.001w^2$. Equations (3)–(7) give

```math
 m^2\xi^2\ge\frac{v}{M^2((c/m)^2+6/d)}
 \ge\frac{e^{\alpha u}(1+0.998 u^2/2)}{1.001u}.
```

For $1\le u\le4$ this exceeds 4 since $e^{\alpha u}\ge0.999 e^u$ and $e^u/u\ge e$. Consequently

```math
 0.498\le w\le y<1,\qquad M\ge0.498 .                                             \tag{8}
```

For $G(r)=e^r-1-r-r^3/6$, $G''(r)=e^r-r\ge1$. Apply $`k!B_k^2\ge2My^k B_k-M^2y^{2k}/k!`$ for $k\ge2$, $k\ne3$, then use (6) and $`\overline{p_i G(yx_i)}\ge M G(u)`$ by convexity. This proves

```math
 \sum_{k\ge2,\ k\ne3}V_k\ge M^2 G(u)-64\mu/b-20/d .                                \tag{9}
```

## 3. Contraction and approximation of the repeated labels

Let $Z=(z_{ij})$, $P=\mathrm{diag}(p)$ and $W=Z^T P Z$. We first prove

```math
 \|W\|\le24 N/m.                                                                    \tag{10}
```

Multiply $A_{jkn}$ by $`p_j p_k p_n`$ and sum in $n$. The resulting matrix has norm at most $`\sqrt N\,\|A\|\le\sqrt{30}N`$. Off its diagonal it equals

```math
 c W_{jk}+\sum_i p_i e_i z_{ij}z_{ik}
             -\sum_i p_i(z_{ij}^2 z_{ik}+z_{ij}z_{ik}^2).
```

The error norms are bounded by $\sqrt5 N$ and $2N$, using the triangle inequality on outer products, $`p_i\|z_i\|^2\le1`$ and $|z_{ij}|\le1$. On the diagonal, $`W_{jj}\le p_j\sigma_j\le1`$ because $`p_i p_j\le\cos^2\theta_{ij}`$. Thus the missing diagonal of $cW$ costs at most $m\sqrt N\le N$. Division by (5) gives (10).

We need to control the diagonal produced by repeated leaves. Split the entrywise square of $l$ into
$`U_{ik}=l_{ik}^2\mathbf 1_{|l_{ik}|\le10/m}`$ and the remainder $`l_{ik}^2-U_{ik}`$. Set

```math
 B_i^{\rm tail}=\sum_k(l_{ik}^2-U_{ik})\le \tfrac54 T_i,\qquad
 D= Z^T P U,\quad J=\|D\|^2/N,\quad E=U-\frac y{mM} Z .
```

The tail inequality follows from $y\le1$ and $`|l_{ik}-y/m|\ge0.9|l_{ik}|`$ on the tail. Our estimate for the other part is

```math
 J\le11000/m+20000\sqrt{S/m}.                                                       \tag{11}
```

On the positions with $`0<|l_{ik}|\le10/m`$ use
$`E_{ik}=l_{ik}(l_{ik}-y/m)+(y/m)l_{ik}(1-p_k/M)`$.
The first term has squared norm with weights $p_i/N$ at most $100T/d$. The second has at most $100s/d$ by summing first in $i$ since each column has at most $d$ entries. Elsewhere $`E_{ik}=-yz_{ik}/(mM)`$ and the corresponding weighted squared norm is at most $(5T/4+2\mu)/(dM^2)$ by the tail inequality and $`p_i\sum_{k\ {\rm large}} z_{ik}^2\le\kappa_i\sigma_i^g`$. Thus

```math
 \|P^{1/2}E\|^2\le900 NS/d,\qquad
 \|P^{1/2}E\|_{\rm op}\le13 .
```

For the second bound, Cauchy–Schwarz gives
$`\sum_i p_i(\sum_k U_{ik}v_k)^2\le\sum_i p_iR_i\sum_k U_{ik}v_k^2\le100\|v\|^2`$
since each column sum of $U$ is at most $100$. For $P^{1/2} Z$ absolute row sums are at most $`m\sqrt{p_i\sigma_i}\le m`$. Absolute column sums are at most $`m\sqrt{p_j\sigma_j}\le m`$ since $`\sqrt{p_i}|z_{ij}|\le\sqrt{p_j}|\sin\theta_{ij}|`$. Its operator norm is therefore at most $m$ by Cauchy–Schwarz. Combine the bounds and use $10+y/M\le13$.

For $X=P^{1/2} Z$, $Y=P^{1/2} E$,

```math
 \|X^T Y\|^2=\langle XX^T,YY^T\rangle
 \le\|X^T X\|\,\|Y\|_{\rm op}\,\|Y\|.
```

Apply this with (10) to $D=yW/(mM)+X^TY$ and use $`\|a+b\|^2\le2\|a\|^2+2\|b\|^2`$. The two terms after division by $N$ are at most $2\cdot3^2\cdot24^2/m$ and $2\cdot24\cdot13\cdot30\sqrt{S/m}$, proving (11).

## 4. Two tests of the distinct-triple tensor

For each leaf $j$ let $\Pi_j$ project orthogonally onto the span of $l_i$ with $l_{ij}\ne0$. Its rank is at most $d$ by symmetry. Use

```math
 B^1_{jkn}=p_j p_k p_n,\qquad B^2_{jkn}=p_j(\Pi_j)_{kn}\mathbf 1_{k\ne n},
 \qquad L=\frac1{Nd}\sum_{j,k}p_j^2(\Pi_j)_{kk}^2 .
```

We leave $j=k$ and $j=n$ in the tests since $A$ vanishes there. As $`\|\Pi_j\|^2=\mathrm{rank}\Pi_j`$, the squared norms are $(Nq)^3$ and at most $Nd(q-L)$ respectively. Moreover $|\langle B^1,B^2\rangle|\le N^2$ because both $p^T\Pi_j p$ and its diagonal part lie in $[0,N]$.

**First test.** Write $P_1=\langle A,B^1\rangle/N^2$. In each center's cube $s_i^3$ the repeats, multiplied by $p_i$, cost at most $`3m p_i\sigma_i^{3/2}\le6m`$ by marking an equal pair. Also $`p_i|s_i^3-c^3|\le3d|e_i|`$ since $`p_i s_i^2\le d`$. As $N=m^3$, (5)–(6) give

```math
 P_1\ge M^4y^3-100\mu/b-10/m .                                                     \tag{12}
```

**Auxiliary bound.** For any real vector $r$, $`\kappa=\prod_k(1+r_k^2)^{-1/2}`$ and $0\le Q\le I$ symmetric,

```math
 \kappa\left|\sum_{k\ne n} r_k r_n Q_{kn}\right|
 \le\min\left\{\sqrt{2\kappa^2 E_2(r^2)},\ 3(1-\kappa)\right\}.                      \tag{13}
```

Here $r^2$ is entrywise. The traceless matrix $\kappa(rr^T-\mathrm{diag}(r^2))$ is nonpositive on $r^\perp$ and has at most one positive eigenvalue. The absolute trace against $Q$ is bounded by that eigenvalue (or zero), hence by the Frobenius norm and by $`\kappa\|r\|^2\le\kappa^{-1}-\kappa`$. The latter suffices for $\kappa\ge1/2$. Otherwise the norm is at most $\sqrt2$ since $\kappa^2 E_2(r^2)\le1$ by the subset identity.

**Second test.** Put $P_2=\langle A,B^2\rangle/(Nm)$. We claim

```math
 P_2\ge M^2 y^3-2H-90\mu/b-\sqrt J(\sqrt L/M+\sqrt s)-8/m .                       \tag{14}
```

Before normalization, the summands are $`p_i z_{ij}\Omega_{ij}`$, with
$`\Omega_{ij}=\sum_{k\ne n,\ k,n\ne j} t_{ik}t_{in}(\Pi_j)_{kn}`$.

* For large $j$, apply the first bound in (13) with position $j$ removed. In that row $\kappa^2 E_2(r^2)$ is the probability of exactly two successes in independent trials with success probabilities $\sin^2\theta_{ik}$, $k\ne j$. For their sum $K$, this is at most $4\mathbb E 2^{-K}\le4\exp(-(\sigma_i^g-1)/2)$. Thus $`p_i|z_{ij}\Omega_{ij}|\le4|\sin\theta_{ij}|e^{-\sigma_i^g/4}`$. Summing costs at most $32m(1-\kappa_i)/b$ per row.
* For $l_{ij}\ne0$, $`\Pi_j l_i=l_i`$ and $`l_i^T\Pi_j g_i=0`$. Subtracting the forbidden positions gives the exact identity

```math
 \Omega_{ij}=R_i-\sum_k l_{ik}^2(\Pi_j)_{kk}
 +\sum_{k\ne n}g_{ik}g_{in}(\Pi_j)_{kn}
 -2l_{ij}\big[l_{ij}(1-(\Pi_j)_{jj})+(\Pi_j g_i)_j\big].                           \tag{15}
```

* For the $R_i$ term, completing the $j$ sum to $s_i$ costs at most $4m(1-\kappa_i)/b$ per row. Indeed $`p_i R_i\sum_{j\ {\rm large}} |z_{ij}|\le a_iR_i\kappa_i(2m/b)\sigma_i^g`$. Replacing $s_i$ by $c$ costs at most $\sqrt5/m$ after normalization. Now $`\overline{p_iR_i}=Mu+T`$ and $`p_iR_i\le1`$, giving at least $M^2y^3+wT-32\mu/b$ after this replacement by (6).
* By (13) on $g_i$ the sum with two large factors in (15) costs at most $`3m a_i\sqrt{R_i}(1-\kappa_i)\le2m(1-\kappa_i)`$ per row. The last term costs at most $`2p_iR_i(b/m+\|g_i\|)\le4`$ per row, using $`\kappa_i\|g_i\|\le1`$.

**The diagonal in (15).** First take its $U$ part. Completing the $j$ sum to all positions costs at most $4\mu/b$ after normalization as for the $R_i$ term. What remains has magnitude at most

```math
 \frac1{Nm}\left|\sum_{j,k}D_{jk}(\Pi_j)_{kk}\right|
 \le\sqrt J\left(\sqrt L/M+\sqrt s\right).
```

Indeed insert $`1=p_j/M+(1-p_j/M)`$ and use Cauchy–Schwarz on the two terms, with $`\sum_k(\Pi_j)_{kk}^2\le d`$. This avoids dividing by any individual polarization.

The remaining diagonal is subtracted, so only positive $z_{ij}$ can hurt. Even summing over all $j$,

```math
 \sum_j(z_{ij})_+\le \tfrac12\left(c+|e_i|+m\sqrt{R_i}
                                      +\sum_{j\ {\rm large}} |z_{ij}|\right).
```

Multiply by $`p_i B_i^{\rm tail}/m`$ and average. Since $`B_i^{\rm tail}\le R_i`$, replacing $c/m$ by $w$, removing $|e_i|/m$ and removing the large sum together cost at most $(16+2)\mu/b+\sqrt5/(2m)$ by (5), (6) and the estimate for $R_i$. The remaining cost less the previously retained $wT$ is at most

```math
 \overline{p_i\left(\frac58\sqrt{R_i}-\frac38 w\right)T_i}\ \le\ 2(H-\mu).           \tag{15a}
```

For the last inequality put $r=\sqrt{R_i}$, $x=(r-1)_+$. Then $`(R_i-u)^2\ge x^2T_i`$ since $T_i\le(r+y)^2$ and, when $r\ge1$, $r-y\ge x$. Also

```math
 (5r-3w)/8\le(5-3\cdot0.498)/8+5x/8\le\alpha+\alpha^2x^2/4 .
```

The second inequality follows by completing the square, using $`(5-3\cdot0.498)/8+25/(64\cdot0.99^2)<0.99`$. Apply (7a). Thus the two main costs are $2(H-\mu)$ and $2\mu$, which add to $2H$. The coefficients of $\mu/b$ sum to $32+4+32+4+16+2=90$, and $`4+3\sqrt5/2<8`$. This proves (14).

**Using the removed diagonal.** Set $a=M^4y^3/q^3\le5$, $t=M^2 y^3/q\le1$. Expand $`\|A-aB^1/N-tB^2/m\|^2\ge0`$ and divide by $N$ to get

```math
 6V_3\ge 2aP_1-a^2q^3+2tP_2-t^2q+t^2L-10/m .
```

The term $t^2L$ absorbs $2t\sqrt{JL}/M$ at cost $J/M^2\le5J$. The error $2t\sqrt{Js}$ costs at most $0.16s+6.25J$. By (11) and completing a square,

```math
 12J\le 0.08 S+2\cdot10^{11}/m .
```

Indeed the constant needed is $12\cdot11000+(12\cdot20000)^2/(4\cdot0.08)$.

Thus (12) and (14) give, using $(1+s)^{-k}\ge1-ks$ for $k=1,3$,

```math
\begin{aligned}
 6V_3 &\ge M^2 u^3[(1+s)^{-3}+(1+s)^{-1}]
                 -4.09H-0.24s-2.1\cdot10^{11}/m\\
 &\ge M^2 u^3(2-4s)-4.09H-0.24s-2.1\cdot10^{11}/m .                                 \tag{16}
\end{aligned}
```

Keeping $t^2L$ is essential to this estimate. Bounding the mixed error by $\sqrt J$ alone would lose the rate.

## 5. Closing the estimate and proving stability

Combining (3), (9), (16) and $1+G(u)+u^3/3=\Phi(u)$ gives

```math
 v\ge M^2\Phi(u)+\overline{e_i^2}+0.04s-0.69H-4\cdot10^{10}/m .
```

Here the coefficient of $s$ is at least $`M^2/3-0.24/6>0.04`$, and $`4.09/6+64/b<0.69`$. Since $e^{\alpha y^2/2}/y$ decreases up to 1, $`M e^{\alpha u/2}\ge0.498e^{0.495}>0.8`$. Therefore

```math
 1-M^2e^u\ge1.8H-2/m,\quad
 4\ge M^2\Phi(u)\ge0.498^2(1/u+u/2+u^2/3)>0.44 .
```

For the first inequality use $1-(1-H)^2$ and $e^u-e^{\alpha u}\le e(1-\alpha)$, with $m\ge b^2$. For the last, $1/u\ge2-u$ gives a quadratic of minimum $29/16$. Multiplying these estimates shows that the polarization loss more than covers $0.69H$. Finally $v\le m^2\xi^2 M^2((c/m)^2+6/d)$, and replacing $(c/m)^2$ by $w^2$ costs at most $4\cdot64\mu/b$ on the right. We obtain

```math
 m^2\xi^2 M^2 w^2\ge M^4e^u\Phi(u)+\overline{e_i^2}+0.03 S-5\cdot10^{10}/m .
```

Since $`0.06<M^2 w^2\le1`$, this proves the lower bound of (1) and, more precisely,

```math
 \Delta\ge (u-u_*)^2/2+\overline{e_i^2}+0.03 S .                                    \tag{17}
```

At most a fraction $4s$ of rows have $`p_i<M/2`$. On each remaining row, by two applications of the squared triangle inequality, the loss in (2) is bounded by

```math
 4T_i+16(u-u_*)^2+8(1-\kappa_i).
```

Indeed $`(y-\sqrt{u_*})^2\le4(u-u_*)^2`$ and $`\min(1,\|g_i\|^2)\le4(1-\kappa_i)`$ by $`\|g_i\|^2\le\kappa_i^{-2}-1`$ (split at $\kappa_i=3/4$). The average is at most $`4s+8T/M+16(u-u_*)^2+8\mu\le60S+16(u-u_*)^2\le2100\Delta`$ by (7), (8), (17). Each empty or wrong-sign slot costs at least $`u_*/d`$, and even a truncated row pays this much per such slot since $`u_*<1`$. This proves (2).

## 6. Fixed-degree construction for every sufficiently large size

We give the upper bound for $m\ge1000$. On $\mathbb Z/N\mathbb Z$ discard differences equal to their own negatives. Choose $D/2$ of the remaining $B_0=\lfloor(N-1)/2\rfloor$ unordered pairs $`\{a,-a\}`$ uniformly without replacement, where $D=2\lfloor d/2\rfloor$. This gives a simple $D$-regular circulant. Write $a_x$ for the indicator of a selected difference and $`h_x=\sum_z a_z a_{z-x}`$ for codegree at $x\ne0$. Put $a_z=0$ at discarded differences.

Given that $r$ particular pairs are selected, the probability that two further specified distinct pairs are selected is at most $(D/(2B_0))^2$. Indeed, with $K=D/2$, the two successive conditional factors are $(K-r-j)/(B_0-r-j)$ for $j=0,1$, each at most $K/B_0$ when the event is possible. Each forced pair affects at most four summands in $h_x$, and at most two further summands can use the same pair twice since $2z=x$ has at most two solutions. Thus the conditional expectation is at most

```math
 N(D/(2B_0))^2+4r+2\le m+3+4r.
```

Expand $h_x^{k-1}$ into products of indicators. Each nonzero product conditions on at most $2(k-1)$ selected pairs. Applying the last estimate to the remaining factor recursively gives

```math
 \mathbb E h_x^3\le(m+20)^3,\quad \mathbb E h_x^5\le(m+40)^5,\quad
 \mathbb E(a_x h_x)\le\Pr(a_x=1)(m+7).                                             \tag{18}
```

Use the same tangent $\sqrt{w_0}$ on every edge, $`w_0=u_*/D`$, and set $`P_0=(1+w_0)^{-D}=M^2`$. Put $`\mathcal R(h)=((1+w_0)^h-(1-w_0)^h)/2`$. The exact identity from (3) is

```math
 c^2=P_0 D u_*,\qquad
 v=1-P_0 u_*+P_0\sum_{x\ne0}
     [\mathcal R(h_x)-h_x w_0+a_x w_0\mathcal R(h_x)] .                             \tag{19}
```

Indeed same-center squared norms sum to 1 after normalization. Different centers agree on odd subsets of common neighbors for real amplitudes. For imaginary amplitudes agreement requires adjacency, the other center and an odd common subset, giving the extra factor $`a_xw_0`$. Finally $`\sum_{x\ne0}h_x=D(D-1)`$.

Since $0\le h w_0\le1$, the odd binomial expansion gives $\mathcal R(h)\le2h w_0$ and $`\mathcal R(h)-hw_0\le(hw_0)^3/6+(hw_0)^5`$ by $\binom hk\le h^k/k!$. By (18) the expected sum in (19) is bounded by

```math
 \frac{N(m+20)^3 u_*^3}{6D^3}+\frac{N(m+40)^5}{D^5}+\frac{2(m+7)}D
 \le u_*^3/6+30/m .
```

For example, $D\ge m^2-1$ gives $N(m+20)^3/D^3\le1+70/m$, $N(m+40)^5/D^5\le2/m^2$ and $2(m+7)/D\le3/m$. Some graph attains at most this expected bound. Using $\lambda_{\max}\ge c^2$, $`P_0^{-1}\le e^{u_*}`$, $d/D\le1+2/d$ for that graph yields

```math
 m^2\xi^2\le\frac dD\frac{e^{u_*}}{u_*}(\Phi(u_*)+30/m)
            \le C_1+1000/m .
```

This proves (1) for both infima without an attainment assumption.

## Verification and negative controls

**Finite-size control.** On eight spins take differences $`\{\pm1,\pm2\}`$ modulo 8, with tangent $12/35$ on each edge. Then $M=(35/37)^4$, $c=4M(12/35)$ and $`v+c^2=1+M^2(12w_0+6w_0^2)`$ with $w_0=(12/35)^2$, by the same overlap calculation as (19). The exact determinant at $z=M^2/2$ is

```math
 \det(B-zI)=\frac{-4618284523873840054734911}{49350047656868665449096964}<0 .
```

Hence $`\lambda_{\min}<z`$ and $`4\xi^2<2<C_1`$. A uniform finite-size lower bound with no error term would fail even with a common sign.

**Reproduction.** Run `python3 -B verify_all.py` in this directory. The program uses integers and rational arithmetic, exponential series with a certified tail, polynomial identities and coefficient bounds. It checks the scalar estimates, the matrix and generating-function identities on exact instances, and the moment estimates and overlap identities in (18)–(19) on all $3+715$ fixed-degree circulants for $m=2,3$ in this sampling scheme. The small cases use exact sampling probabilities. The estimate $N(D/(2B_0))^2\le m+1$ is only invoked for $m\ge1000$. It also compares the label expansion to independent computational-basis amplitudes. The general arguments using orthogonality, Cauchy–Schwarz, convexity, the spectral theorem and conditional expectation are given in the proof. The program provides an arithmetic certificate and a regression suite. The general proof requires mathematical review.

In addition to the finite-size control, the checks require detection of cancellation of a signed common triple on a padded $K_{2,3}$, an erroneous all-positive replacement, the contribution from repeated indices, omission of the imaginary adjacency contribution, a faulty covariance sign, and bad proposed bounds on the minimum. The first of these is the obstruction from the problem note. They test failure modes of intermediate arguments and make no inference from small sizes to the limit.
