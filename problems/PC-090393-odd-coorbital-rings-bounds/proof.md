# Near-linear dependence on the mass ratio in PC-90393

## Result

In [OpenRSI PC-90393, proposal 3406](https://github.com/OpenRSI-Foundation/physics-commons/issues/3406), distinct sites on the circle at angles $`0,\pm x_1,\ldots,\pm x_n`$ have only one nonidentity orthogonal symmetry, reflection in the horizontal axis. A positive mass vector $m$ satisfies $Fm=0$, where $F_{ii}=0$ and

```math
F_{ij}=f(\theta_i-\theta_j),\qquad
 f(t)=\sin t\left((2|\sin(t/2)|)^{-3}-1\right)\quad(i\ne j).
```

For the reflected vector $m'$, write $`D=\Vert m-m'\Vert _1/(2\sum m_i)`$, $`R=\max m_i/\min m_i`$, and let $s$ count cyclic sign changes of $m-m'$ after zeros are removed. Zhang and Cui's [pinned note, §§9–12](https://github.com/DelicateNorman/odd-coorbital-masses/blob/200a683af8b877bdf19eab27f9561a913fc2225e/proof.md) proves $N\le C R^{201}s$ for $D\ge 1/10$. The question is whether a single bound on $R$ works for arbitrarily large odd $N$ with $D\ge1/10$.

**Theorem.** Under the same hypotheses, for an absolute constant $C$,

```math
N\le C\,R\,s\,\frac{T}{\log T},
               \qquad T=10^6+2\log R.                                      \tag{1}
```

All logarithms are natural. In particular $N\le C_\epsilon R^{1+\epsilon}s$ for every $`\epsilon>0`$. If $N/s\to\infty$, then

```math
R=\Omega\left(\frac Ns\frac{\log\log(N/s)}{\log(N/s)}\right).
```

For this last assertion one can split at $R=N/s$ and use monotonicity of $T/\log T$. The proof works for either parity and needs no restriction on other symmetries.

The main point is a *local* estimate. The short-distance contribution to the force across any cut at the largest atom scale is $O(1+\log R)$, even if $\log N$ is much larger. A second identity using the signed equilibrium charges the negative terms in a sum of squares only to cuts between opposite signs. The estimate is uniform over collision-free spacings.

This is a partial answer. For fixed $R$ it still allows a positive proportion of the sites to change sign. Sections 5–6 give an exact rank test at odd sizes and a new certified bound $`R_9<1.951`$. Section 7 proves a second asymptotic obstruction specific to odd sizes. Even with arbitrary sign alternation, a bounded-ratio family must have increasingly irregular gaps, as quantified in (18).

## 1. Forces across cuts

Normalize masses to sum to one and write positions on the length-one circle as $`p_i=\theta_i/(2\pi)`$. Let $\sigma=(m+m')/2$, $\nu=(m-m')/2$, where $m'$ denotes reflection. Since reflection conjugates $F$ to $-F$, both solve the angular equations. We have

```math
\sum\sigma_i=1,\quad \sum\nu_i=0,\quad |\nu_i|\le\sigma_i,\quad
 \sum|\nu_i|=D,\quad b=\min\sigma_i,\quad a=\max\sigma_i,\quad
 a/b\le R,\quad a\le R/N .
```

We also use $\sigma,\nu$ for the atomic measures.

Let $d=d_{ij}\in(0,1)$ be the **forward** distance from $i$ to $j$, and let $i\to j$ denote this arc. Sum over ordered pairs of distinct sites. Count each endpoint with weight $1/2$ for membership of a cut $x$ in this arc. For $`0<r\le1`$ put

```math
k_r(d)=\begin{cases}d^{-2}-3r^{-2}+2d r^{-3}&d<r,\\0&d\ge r,\end{cases}
 \qquad
 P_r^{u,v}(x)=\sum_{i\to j\,\ni x}
       \frac{u_i v_j+v_i u_j}{2} k_r(d_{ij}).
```

Write $`P_r(x)=P_r^{\sigma,\sigma}(x)`$, $`P(r)=\max_x P_r(x)`$. The kernel is nonnegative, decreasing in $d$, and

```math
\partial_r k_r(d)=6(r-d)_+/r^4 .
```

In particular $P$ is nondecreasing. A maximum is attained on a gap.

**Oscillation estimate.** For $u,v$ each chosen from $\sigma,\nu$,

```math
\mathrm{osc} P_1^{u,v}\le100.                                      \tag{2}
```

Indeed the jump at $p_i$ sums the pair coefficients times $`k_1(d_{ij})-k_1(1-d_{ij})`$. The same sum with $K(d)=4\pi^2 f(2\pi d)$ vanishes by the two equilibrium equations. The difference of these kernels has absolute value at most 100. To see this, use antisymmetry to take $d\le1/2$, and put $z=\pi d$. Then

```math
K(d)=\pi^2\cos z/\sin^2 z-4\pi^2\sin(2z),\qquad
 k_1(d)-k_1(1-d)=d^{-2}-(1-d)^{-2}+4d-2.
```

The inequalities $1-z^2/2\le\cos z\le1$, $z-z^3/6\le\sin z\le z$ give
$\left|\cos z/\sin^2 z-z^{-2}\right|\le 1$.
For the upper bound use $(1-z^2/6)^{-2}\le1+z^2$ for $z^2\le5/2$, by expansion. Thus the total error is at most $`5\pi^2+6<100`$. The absolute jumps sum to at most 100 since each pair coefficient is bounded by $`\sigma_i\sigma_j`$. Endpoint averaging preserves this bound. This argument includes the smooth $-\sin$ term of the actual force.

## 2. Two moment identities

For a restriction $\mu$ of $\sigma$ to any subset of sites and a moving window $[z,z+w)$, let $`x_i=\mu_i{\bf1}_{p_i\in[z,z+w)}/w`$, $X=\sum x_i$, and define

```math
B_j(\mu,r)=\int_0^r\int_{\mathbb R/\mathbb Z}
           \left(X^j-\sum_i x_i^j\right)dz\,\frac{dw}{w},
 \qquad j=2,3 .
```

The exact formulas are

```math
\begin{split}
 B_2(\mu,r)&=\int P_r^{\mu,\mu}(x)\,dx
      -\sum_{i\ne j}\mu_i\mu_j\,2(r-d_{ij})_+^2/r^3,\\
 B_3(\mu,r)&=\int P_r^{\mu,\mu}(x)\,d\mu(x).                              \tag{3}
\end{split}
```

For a nonconstant tuple of sites in a window, order its distinct sites from the window start. Given first $i$ and last $j$, the allowed start length is $`(w-d_{ij})_+`$ when all other tuple sites lie on that arc. This counts all possible cyclic orders even for $`w>1/2`$. For the square the kernel is $2\int_d^r(w-d)w^{-3}dw=d^{-1}-2/r+d/r^2$ for $`d<r`$. Subtracting it from $d k_r(d)$ gives the displayed correction. For the cube the weight is $`6\mu_i\mu_j`$ times the arc mass with half endpoints, because the repeated-endpoint terms have multiplicity three. The kernel is $`6\int_d^r(w-d)w^{-4}dw=k_r(d)`$.

Pointwise $`X^3-\sum x_i^3\ge(X^2-\sum x_i^2)^{3/2}`$, by $`\sum x_i^3\le X\sum x_i^2`$. If $H$ bounds the $dz\thinspace dw/w$ measure of windows containing at least two of the selected sites, Hölder gives

```math
B_2^3\le H B_3^2 .                                 \tag{4}
```

For the whole circle up to scale one, $H\le1+\log N$ by integrating $\min(1,Nw)$. For $n_I\ge1$ sites in an interval of length $t$, up to scale $q\le t$,

```math
H\le t(1+\log n_I)+q,                               \tag{5}
```

by integrating $\min(n_I w,t)+w$. These bounds require no minimum spacing.

In particular (2)–(4) give

```math
P(1)\le 307+\log N.                                 \tag{6}
```

Indeed $B_2\ge P(1)-102$, $B_3\le P(1)$. If $`P(1)>102`$, then
$(P(1)-102)^3/P(1)^2\ge P(1)-306$, which gives the bound.

**Arc discrepancy.** For any positive equilibrium probability $\sigma$ with ratio at most $R$, even without a mirror, and any arc $I$,

```math
\big|\sigma(I)-|I|\big|\log N\le 157+2\log(2R).                 \tag{6a}
```

For $t=|I|\le1/2$, $M=\sigma(I)$, apply (3) to $\mu=\sigma|_I$ up to scale $1/2$. Every contributing forward arc lies in $I$, so $B_2\le tP(1)$. The window density is supported on length at most $t+w$. Integrating $X^2\ge2X-1$ on this support and subtracting the diagonal costs at most $aM/w$ for that diagonal. Hence, for $a\le1/2$,

```math
(2M-t)\log(1/(2a))-1/2-M\le B_2\le t(307+\log N).
```

Since $1\le Na\le R$, this yields $2(M-t)\log N\le155+2\log(2R)$. Split longer arcs into two and use the same upper bound for complements to get (6a). For $`a>1/2`$, $`N<2R`$ suffices. Endpoint choices are arbitrary as long as the pieces are disjoint.

## 3. Local pressure bound

We prove

```math
P(2a)\le 10T\qquad (a\le1/4).                              \tag{7}
```

The constants below are chosen for simplicity. The key is to keep the leading coefficient of the logarithm in (4)–(5).

Put $L=\log(r/b)$, $L_0=10^6$, $B=40000$. On the range $r\le1,\ r\ge a^2/b,\ L\ge L_0$, claim

```math
P(r)<U(L)=2(L+B\log L).                            \tag{8}
```

First consider a possible contact $P=P(r)=U(L)$, so $2L\le P\le4L$. We will show that at a maximizing gap $x$

```math
r\partial_r P_r(x)>U'(L).                           \tag{9}
```

**Upper density bound at contact.** Every interval $I$ of length $r/L^4\le t\le r$ has mass $M=\sigma(I)\le16t$. For $\mu=\sigma|_I$, (3) gives $B_2(\mu,t)\le2tP$, because all contributing arcs lie in $I$ extended forward by $t$. For $a\le w\le t$ the window density integrates to $M$ and has support of length at most $2t$. Its diagonal square integral is at most $aM/w$. Thus

```math
2tP\ge B_2(\mu,t)\ge \frac{M^2}{2t}\log(t/a)-M
                       \ge\frac{L M^2}{8t}-M .
```

Here $\log(t/a)\ge L/2-4\log L\ge L/4$. Substituting $M\ge16t$ contradicts $P\le4L$.

**Pressure nearby.** For any point $y$ within forward or backward distance $r$ of $x$,

```math
P_q(y)\ge P-6000\log L,\qquad q=r/L^2.               \tag{10}
```

In fact $`0\le k_1(d)-k_r(d)\le\min(3/r^2,d^{-2})`$. At a site, the sum of this last majorant against the other masses in the forward direction is at most $16(3+\sum_{j\ge1}j^{-2})/r\le80/r$, by intervals of length $r$. The same holds backwards. Thus jumps of $`P_1-P_r`$ over an interval of length $r$ have total absolute value at most $160\cdot16$. By (2), $P_r(y)\ge P-2660$. For $q\le w\le r$, the derivative $`w\partial_w P_w(y)`$ is at most $6(16w)^2/w^2=1536$ by bounding the mass on each side of the cut. Integrating gives (10).

**Lower density bound at contact.** For an interval $I$ extending to either side from $x$, of length $r/L\le t\le r$, we claim

```math
M\ge t\sqrt{P/L}\,(1-6000\log L/L).                      \tag{11}
```

On removing length $q$ from each end, all arcs contributing to $P_q$ at remaining interior points are contained in $I$. Thus (3) and (10) yield

```math
B_2(\sigma|_I,q)\ge(t-2q)(P-6000\log L)-32M
                  \ge t(P-7000\log L).
```

Indeed the correction in (3) costs at most $2/q$ times $M\cdot16q$. Also $`B_3(\sigma|_I,q)\le PM`$. The interval must be nonempty, and $n_I\le M/b\le16r/b$, so (5) gives $H\le t(L+5)$. Consequently

```math
M\ge t\sqrt{P/L}\,(1-7000\log L/P)^{3/2}(1+5/L)^{-1/2}.
```

Using $P\ge2L$ and the tangent bounds for the two powers proves (11). Open endpoints can be used throughout, since removing the boundary still leaves the trimmed interior.

**Differentiation.** Write $M_\pm(h)$ for masses to the right and left of $x$ out to distance $h$. Directly from $`\partial_r k_r`$,

```math
r\partial_r P_r(x)=\frac6{r^2}\int_0^1 M_-(ur)M_+((1-u)r)\,du .
```

Each pair crossing the gap contributes over a fraction $(1-d/r)_+$ of this integral. Apply (11) on $1/L\le u\le1-1/L$. Since $6\int_0^1u(1-u)du=1$ and the omitted tails cost at most $6/L^2$, the derivative is at least

```math
P(1-13000\log L/L)>2(1+B/L).
```

For the strict inequality use $P=2(L+B\log L)\le4L$ and $`(B-26000)\log L>B`$. This proves (9).

**Starting the comparison.** At $r=1$, write $L=\log(1/b)\ge\log N$. If the range is nonempty, $L\ge L_0$. Equation (6) gives $`P(1)<2L`$.
The function $P(r)$ is a maximum of finitely many continuously differentiable gap values. If there were a largest contact below 1, any maximizing gap there would exceed the barrier just to its right by (9), a contradiction. This proves (8).

Finally take $`r_\ast=\max(2a,a^2/b,b e^{L_0})`$. If $r_\ast\le1$, then $\log(r_\ast/b)\le T$, and (8) and monotonicity prove (7). If $`r_\ast>1`$, then $\log N\le\log(1/b)\le T$, so (6) proves (7).

## 4. The signed equation and the cost of changes

Choose $s$ cuts in gaps between successive opposite nonzero signs. An arc containing opposite signs contains at least one such cut. Assume $a\le1/4$, the other case giving $N\le4R$ at once.

For each site $i$ and direction $+$ or $-$, put

```math
S_i^\pm(t)=\nu_i/2+\sum_{0<d^\pm_{ij}<t}\nu_j,\qquad
 d^+_{ij}=d_{ij},\quad d^-_{ij}=1-d_{ij},\quad
 w(t)=2/t^3-2 .
```

Since $\nu$ has total zero, (2) implies $|Q|\le100$ for $Q=\int P_1^{\sigma,\nu}\thinspace d\nu$. We now express this bounded quantity as an integral of squared partial sums with a diagonal correction.

```math
4Q=\int_0^1 w(t)\sum_i\sigma_i
       \sum_{\pm}\bigl((S_i^\pm(t))^2-\nu_i^2/4\bigr)\,dt.               \tag{12}
```

In fact the jump of a squared prefix at $j$ is twice $\nu_j$ times the signed arc mass with half endpoints. Integrating that jump multiplies it by $`\int_{d^\pm_{ij}}^1 w(t)dt=k_1(d^\pm_{ij})`$. The two directions give the two terms of the symmetrized pair weight.

For $`t<a`$, the expression in parentheses is bounded below by minus $|\nu_i|$ times the absolute mass of opposite signs in that prefix, by expanding the square. For $`d<a`$,

```math
\int_d^a w(t)dt\le d^{-2}\le 2 k_{2a}(d),
```

since $d^2 k_{2a}(d)=(1-d/(2a))^2(1+2d/(2a))\ge1/2$. Charging each opposite pair to a cut on its arc, and using $`|\nu_i|\le a,\ |\nu_j|\le\sigma_j`$, we bound the small-scale part of (12) below by $-4as P(2a)$. The factor four includes both directions. For $t\ge a$, the subtracted diagonal costs at most $(a^2/2) k_1(a)\le1/2$. It follows that

```math
\int_a^1 w(t)\sum_i\sigma_i\big((S_i^+(t))^2+(S_i^-(t))^2\big)dt
                  \le401+40asT .                                      \tag{13}
```

For a lower bound, every interval of length $a$ has mass at most $10a\sqrt T$. For total mass $`M>a`$, split just after the first site where the cumulative mass reaches $(M-a)/2$. Each side has mass at least $(M-a)/2$ since the overshoot is at most $a$. All cross pairs have $k_{2a}(d)\ge1/(2a^2)$. Hence $M\le a+a\sqrt{8P(2a)}$, giving the asserted bound by (7).

Fix $a\le t\le t_1=D/(100s\sqrt T)$. Partition the circle into $\lceil1/t\rceil\le2/t$ equal bins. Discard each bin within distance $t$ of a cut. For each cut these bins lie in an interval of length at most $4t$, of mass at most $50t\sqrt T$ by covering with intervals of length $a$. The total absolute signed mass retained is at least $D/2$. For each remaining bin of absolute signed mass $J$, and each of its sites $i$, both prefixes together include the whole bin and encounter no opposite signs. Hence $`(S_i^+)^2+(S_i^-)^2\ge J^2/2`$ for almost every such $t$. Weighting by $\sigma_i$ and summing gives at least

```math
\tfrac12\sum J^3\ge \tfrac12 (D/2)^3(t/2)^2=D^3t^2/64 .
```

Use $w(t)\ge t^{-3}$ on this range. Thus (13) yields the explicit inequality

```math
\displaystyle
 \frac{D^3}{64}\log_+\frac{D}{100sa\sqrt T}\le401+40saT,
 \qquad \log_+ x=\max(0,\log x).                                      \tag{14}
```

It holds also when the integration range is empty.

Set $z=sR/N\ge sa$. Since $D\ge1/10$,

```math
\log_+\frac{1}{1000z\sqrt T}\le64000(401+40zT).
```

If $z\ge T^{-3/4}$, then $zT\ge T^{1/4}\ge\log T$ for $T\ge10^6$. Otherwise the left side is at least $(\log T)/4-\log1000$, so $zT\ge c\log T$ for all sufficiently large $T$ with an absolute $`c>0`$. On the remaining bounded range of $T$, either $zT\ge1$ or the displayed logarithmic inequality bounds $z\sqrt T$ below by a positive absolute constant. Decreasing $c$ completes (1).

## 5. An independent obstruction at odd sizes

Here the sign changes can be arbitrarily frequent. Order the sites cyclically and use the forward-angle convention

```math
G_{ij}=g(\theta_j-\theta_i),\qquad
 g(t)=\frac{\cos(t/2)}{4\sin^2(t/2)}\quad(0<t<2\pi),\qquad G_{ii}=0 ,
```

with arguments reduced modulo $2\pi$. Put $`C_i=\cos\theta_i,\ S_i=\sin\theta_i`$, viewed as columns. The matrix with the same kernel as the question is

```math
-F=G-CS^t+SC^t .
```

For any odd set of distinct sites define

```math
\mathcal B=\begin{pmatrix}G&{\bf1}\\-{\bf1}^t&0\end{pmatrix},
 \qquad p=\mathrm{Pf}\mathcal B .
```

**Circular bordered positivity.** One has $`p>0`$ for every odd set, including all odd subsets in inherited cyclic order. Consequently $G$ has nullity exactly one and its kernel has a generator $k$ of sum one.

Here is a proof adapting the interval and twin-row argument in [W. Johnson, *Pfaffian Positivity for Convex Kernels and Optimal Matching Bounds*, §3](https://arxiv.org/pdf/2610.24371). We include the circular argument since the cyclic ordering and the border matter.

For a proper oriented arc $J$ put a $+1$ at $(i,j)$ if both sites lie on $J$ and $i$ precedes $j$ from its start, a $-1$ in the reverse order, and zero elsewhere, obtaining $E_J$. Take endpoints off the sites. For any finite family replace $G$ by $`\sum_J h_J E_J`$. The resulting bordered Pfaffian has nonnegative polynomial coefficients. To see this, use induction from one site, whose bordered Pfaffian is 1. A monomial for $2n+1$ sites has degree $n$, since the border occurs once. Set all variables outside its support to zero. At most $2n$ gaps contain endpoints of the remaining arcs. Rotate an untouched gap to lie between the first two sites. This rotation has even sign since the site count is odd. In every remaining arc the two sites either occur consecutively in that order or are both absent. Their rows agree off the two columns, including at the border. Subtracting one row and corresponding column from the other, or expanding the Pfaffian, therefore factors it into their entry $`\sum_{J\text{ containing both}} h_J`$ times the smaller bordered Pfaffian. The surviving arcs retain their start and end even if all surviving sites belong to an arc. This proves the assertion by induction.

For $`0<t<\pi`$,

```math
g(t)=-g'(\pi)(\pi-t)+\int_t^\pi (\ell-t)g''(\ell)\,d\ell,\quad
 -g'(\pi)=1/8,\quad
 g''(\ell)=\frac{\cos(\ell/2)(6-\sin^2(\ell/2))}{16\sin^4(\ell/2)}>0 .
```

Integrating $E_J$ over start angles of length $\ell$ arcs for $\ell\le\pi$ gives the entry $(\ell-t)_+$ at separation $`t<\pi`$, with the negative reversed entry and zero for antipodes. Thus $G$ is a nonnegative combination of these matrices. There are only finitely many ordered site lists, and arcs shorter than the minimum gap give zero. At most one gap has length at least $\pi$ for odd size at least three. Pair off consecutive sites leaving one unpaired, avoiding that gap. Every chosen pair occurs alone in arcs of positive weight, by placing the endpoints just outside it. Their product contributes with positive sign to the bordered Pfaffian, as can be seen by retaining only these pair matrices. This proves strict positivity. Invertibility of $\mathcal B$ excludes any nonzero zero-sum vector in $\ker G$, and odd skew symmetry gives the claimed nullity.

**Exact rank test.** Write $H$ for the top left block of $\mathcal B^{-1}$. Then $H^t=-H$, $H{\bf1}=0$, and $HG=I-k{\bf1}^t,\ GH=I-{\bf1}k^t$, by block multiplication. In particular all off-diagonal entries of $H$ are nonzero with

```math
\mathrm{sign} H_{ij}=(-1)^{i+j}\quad(i<j)
```

by the Pfaffian cofactor formula and positivity on the remaining odd subset.

For arbitrary odd geometry,

```math
\displaystyle
 \dim\ker F>1\quad\Longleftrightarrow\quad
 C^tk=S^tk=0\quad\text{and}\quad S^t H C=1 .                            \tag{15}
```

When these conditions hold, $\ker F=\mathrm{span}(k,HC,HS)$ has dimension exactly three. In fact a rank-two update gives nullity at most three. If nullity exceeds one, odd parity gives three. The moment map $v\mapsto(C^tv,S^tv)$ on this space has kernel contained in $\ker G$, so its kernel is precisely $\mathbb R k$ and it is onto. This forces both moments of $k$ to vanish. From $Gv=C(S^tv)-S(C^tv)$ obtain

```math
v=k({\bf1}^tv)+HC(S^tv)-HS(C^tv).
```

Taking the sine moment proves the scalar condition. Conversely the three displayed generators satisfy the equations directly, and their sums and moments show independence.

For a reflected geometry $k$ is even, so $S^tk=0$ automatically. A nonzero mirror difference $\nu$ forces nullity greater than one since $\sigma,\nu$ are independent. Since $\nu$ is odd,

```math
\nu=(S^t\nu)HC,\qquad S^t\nu\ne0 .                  \tag{16}
```

Thus the difference cannot hide its entire first harmonic, regardless of how rapidly it oscillates. Applying (6a) to $m$ and its reflection and integrating the sine against the cumulative signed mass gives

```math
0<|S^t\nu|\le\frac{4(157+2\log(2R))}{\log N},\qquad
 \|HC\|_1\ge\frac{D\log N}{4(157+2\log(2R))}.                          \tag{17}
```

Here 4 is the total variation of the sine function over a period. In particular a bounded-ratio construction must have an unbounded response $HC$ to the cosine vector. Equation (15) is a rank test only. Positivity and the specified total variation remain additional requirements.

## 6. A nine-site certificate with ratio below two

Here is a finite application of (15). Use $`t_j=\tan(x_j/4)`$ for the four upper sites. In order from the axis the nine parameters are

```math
0,\ t_1,\ t_2,\ t_3,\ t_4,\ 1/t_4,\ 1/t_3,\ 1/t_2,\ 1/t_1 .
```

The center for the four positive-side parameters is the following exact decimal vector.

    0.1076605755001134   0.22985847303193258   0.34935632434411606   0.5342885159722451

Fix the inner two entries of this list and vary $`t_1,t_4`$ in the closed maximum-norm box of radius $h=10^{-13}$. The two functions to set to zero are

```math
\Phi=(C^t k,\ S^t HC-1).
```

The other moment vanishes by reflection. At a root choose

```math
m=k-0.41099364\,HS+0.08645322\,HC .
```

This has sum one and satisfies all the angular equations by (15).

Here are details sufficient to reproduce the existence check in `verify_all.py`. For the half angle use $(\cos(\theta/2),\sin(\theta/2))=((1-t^2)/(1+t^2),2t/(1+t^2))$. Thus center data, including the half chords and $G$, are rational. Write $U=\mathcal B^{-1}$, whose last row begins with $k^t$. The code computes the center Jacobian using $`U_j=-U\mathcal B_j U`$ and the derivatives $\pm4/(1+t_j^2)$ of the two moving angles. For the reciprocal coordinates the minus sign follows from $`\theta_{-j}=2\pi-\theta_j`$.

Exact center checks give $`\Vert U\Vert _\infty<2.1`$, $`\Vert \Phi\Vert _\infty<6\cdot10^{-15}`$, $A=(D\Phi)^{-1}$ with $`\Vert A\Vert _\infty<2`$, and all half chords above $0.181$. Matrix norms here are maximum absolute row sums. On the box the half chords stay above $0.18$, since their change is at most $8h$. In particular there is no collision. Each first or second partial derivative of $\mathcal B$ has norm below 3000 or $10^6$, respectively. Indeed for $s_0=0.18$, one has $|g'|\le1/(4s_0^3)$, $|g''|\le6/(16s_0^4)$. Use bounds 8 and 16 for the first and second partials of angular differences and at most eight entries per row.

The inverse perturbation bound gives $`\Vert U\Vert \le2.1/(1-2.1\cdot 2h\cdot3000)<3`$. Differentiating the inverse once and twice gives bounds $27000$ and $495\cdot10^6$ on its partials. Each entry of $C,S$ has first and second partials bounded by 4 and 24. By the product rule each second partial of either component of $\Phi$ is bounded by

```math
9(495\cdot10^6+16\cdot27000+80\cdot3)<5\cdot10^9.
```

Consequently throughout the box $`\Vert I-A D\Phi\Vert _\infty\le 2\cdot4h\cdot5\cdot10^9<0.01`$. The factor four accounts for two variables and two columns. The center displacement under $t\mapsto t-A\Phi(t)$ is below $1.2\cdot10^{-14}$ in the free coordinates. This is a contraction into the box, proving existence and uniqueness there.

Each mass changes from its center value by at most $2h\cdot41000$, by the first derivative bounds and the sum of the absolute coefficients of $HS,HC$ being below $1/2$. With this error on each mass the script verifies positivity, all four upper masses greater than their partners, and

```math
R<1.951,\qquad D>0.10009,\qquad s=2.
```

The half chord of the gap through $\pi$ is above $0.85$ at the center, while every other adjacent half chord is below $0.4$. The gap therefore remains distinguished on the entire box. Every orthogonal symmetry must fix its midpoint, leaving just the identity and the prescribed reflection.

The script also checks another box near the proposal's nine-site example with the same estimates. That comparison uses separately rounded tangent coordinates and a different choice of coefficients for the masses. No optimality of the new bound is claimed.

## 7. Odd rings require irregular spacings

Use cyclic indices $0,\ldots,N-1$ and normalized gaps $`a_i=N(p_{i+1}-p_i)`$ with the last difference taken forward. These gaps have mean one. The subscripted $a_i$ here denote gaps, distinct from the maximum mass $a$ used above.

**Theorem.** For each fixed $K$, all sufficiently large odd rings with $R\le K$ and a nonzero mirror difference satisfy

```math
N\sum_i(a_{i+1}-a_i)^2
                      \ \ge\ c_K\sqrt{\log N}.                        \tag{18}
```

In particular even the condition $`D>0`$ is impossible on a family with bounded left side. Such families include samples $p_i=\varphi(i/N)$ of a fixed increasing circle parametrization with Lipschitz derivative, since consecutive normalized gaps then differ by $O(1/N)$.

We give a Fourier proof. First $`a_i\ge c>0`$ with $c$ depending only on $K$. In fact for $N\ge4K$, (7) applies. Any gap $d\le a$ has $P(2a)\ge b^2/(2d^2)$ from its two endpoints, and $b\ge1/(KN)$. Larger gaps already have $Nd\ge1$. For the rest of this section, constants in $O(\cdot)$ or $\lesssim$ depend only on this lower gap bound.

Put

```math
W=1+\left(N\sum_i(a_{i+1}-a_i)^2\right)^{1/2},\quad
 D_i=(a_{i-1}+a_i)/2,\quad {\cal D}=\mathrm{diag}(D_i).
```

We will prove $W^4\gtrsim\log N$ whenever $-F$ has nullity greater than one. Use the normalized Euclidean norm $`\Vert v\Vert _2^2=N^{-1}\sum|v_i|^2`$ and the orthonormal modes $e_m(i)=\exp(2\pi\mathrm{i}mi/N)$. By telescoping, Cauchy–Schwarz and the mean-one condition,

```math
\max a_i\le W,\qquad
 \|a_{\cdot+k}-a_\cdot\|_2\le W k/N,\qquad
 \|a_{\cdot+k}-a_\cdot\|_\infty\le W\sqrt{k/N}\quad(1\le k\le N).        \tag{19}
```

Define a circulant skew matrix $Q$ and the error $E$ in approximating the rescaled force by $Q$.

```math
{\cal D}(-F){\cal D}/N=Q+E,\qquad
 Q_{i,i+k}=\frac{N}{4\pi^2}
          \sum_{\ell\in\mathbb Z}\frac{\mathrm{sgn}(k+\ell N)}
                                        {(k+\ell N)^2}
 \quad(0<k<N),\qquad Q_{ii}=0.
```

The diagonal factors cancel the leading change in the singular kernel. We will bound all columns in Fourier coordinates by

```math
\|Ee_m\|_2\lesssim W^2\quad\text{for every }m,                         \tag{20}
```

and prove a stronger estimate for $J=N^{1/20}$ and $`H_\ast=\lbracem:|m-N/2|\le J\rbrace`$,

```math
|\langle e_m,Ee_l\rangle|\lesssim W^3 N^{-3/40}
                         \qquad (m,l\in H_*).                          \tag{21}
```

**Column estimate.** For $1\le k\le (N-1)/2$, write $`A_{ik}=k^{-1}\sum_{j=0}^{k-1}a_{i+j}`$. The forward distance $k A_{ik}/N$ is at most $1-c/2$. On this range $f(2\pi d)-(2\pi d)^{-2}$ is bounded, by Taylor expansion at zero. The terms $\ell\ne0$ in $Q$ cost $O(1/N)$. Hence

```math
E_{i,i+k}=\frac{N}{4\pi^2k^2}\left(\frac{D_iD_{i+k}}{A_{ik}^2}-1\right)
                 +O(W^2/N).
```

For $`u=D_i,\ v=D_{i+k},\ z=A_{ik}`$, expand the parentheses as

```math
\frac{u+v-2z}{u}+\frac{(u-z)(v-z)}{z^2}
                  +(u+v-2z)\frac{u-z}{zu}.
```

Both $u-z,v-z$ have normalized 2-norm $O(Wk/N)$ and sup norm $O(W\sqrt{k/N})$ by (19). The last two terms therefore have 2-norm $O(W^2(k/N)^{3/2})$. After multiplication by $N/k^2$, their norms sum to $O(W^2)$. For negative shifts use skew symmetry and the same expansion with $u$ always the diagonal factor at the row site.

For the linear numerator $`D_i+D_{i+k}-2A_{ik}`$, the Fourier multiplier on the gap sequence at frequency $\omega\in[-\pi,\pi]$ is

```math
L_k(\omega)=\tfrac12(1+e^{-\mathrm{i}\omega})(1+e^{\mathrm{i}k\omega})
              -\tfrac2k\sum_{j=0}^{k-1}e^{\mathrm{i}j\omega}.
```

Its constant and linear terms vanish, so $|L_k|\lesssim\min(k^2\omega^2,1)$ by the second-order Taylor remainder. The reverse numerator is a translate. Acting on $e_m$, the shift contributes only a unit phase after factoring out $e_m(i)$. The multiplier before the common division by $D_i$ is bounded by

```math
O\left(N\sum_{k\ge1} k^{-2}\min(k^2\omega^2,1)\right)
                         =O(N|\omega|).
```

This gives 2-norm $O(W)$ by Parseval, since $|\omega|\lesssim|e^{\mathrm{i}\omega}-1|$ and (19) holds at $k=1$. Division by $D_i\ge c$ is harmless. This proves (20).

**Interaction of the modes nearest $N/2$.** Let $\epsilon=N^{-1/8}$. For $k\le\epsilon N$ the preceding expansion gives
$`N^{-1}\sum_i|E_{i,i+k}|\lesssim W^2/k`$. Skew symmetry pairs the two oriented entries in the matrix element in (21), giving a phase difference

```math
e^{2\pi\mathrm{i}lk/N}-e^{-2\pi\mathrm{i}mk/N}=O(Jk/N)
```

because $m+l=N+O(J)$. Thus the short shifts cost $O(W^2 J\epsilon)$.

For $`\epsilon N<k\le(N-1)/2`$, the entries have size $O(W^2/(N\epsilon^2))$. At fixed row $i$, consecutive such entries differ by

```math
O\left(\frac{W^3}{N^{3/2}\epsilon^3}\right).
```

Indeed the angular arguments have forward circle distances between $c\epsilon$ and $1-c/2$ and change by at most $W/N$. The derivative of $f$ there is $O(\epsilon^{-3})$, the diagonal factor changes by $O(W/\sqrt N)$, and the difference for $Q$ is $O(1/(N^2\epsilon^3))$ by the defining series. The two phases in the last display with exponentials have bounded partial sums in $k$, since both frequencies are near $N/2$. Summation by parts bounds the long shifts by $O(W^3/(\sqrt N\epsilon^3))$, uniformly in $i$. This and $J\epsilon=N^{-3/40}$ prove (21).

**Spectral separation.** The eigenvalue of $Q$ on $e_m$ is

```math
\lambda_m=\frac{\mathrm{i}N}{2\pi^2}\sum_{j\ge1}\frac{\sin(jx)}{j^2},
 \qquad x=2\pi m/N.
```

For $`0<x<\pi`$ the sum equals

```math
\sin x\int_0^1\frac{-\log t}{1-2t\cos x+t^2}\,dt
```

by the geometric series and absolute integrability of the integrated series. It is at least $\sin x/4$. For $`0<x<1/2`$, restricting to $x\le1-t\le1/2$ also gives at least $(\sin x/2)\log(1/(2x))$, since the denominator is at most $2(1-t)^2$ there. Consequently

```math
\sum_{m\in H_*}|\lambda_m|^{-2}=O(1),\qquad
  \sum_{m\notin H_*,\,m\ne0}|\lambda_m|^{-2}
                =O((\log N)^{-2}+1/J).                                \tag{22}
```

Indeed for $1\le m\le\sqrt N$ use $|\lambda_m|\gtrsim m\log N$, then up to $N/4$ use $\gtrsim m$, and from $N/4$ to $N/2$ use $\gtrsim|m-N/2|$. The latter distances are positive half-integers because $N$ is odd. Reflect for the other half of the spectrum.

**Conclusion.** If nullity exceeds one, there exists $y\perp e_0$ of norm one with $(Q+E)y=0$. Decompose $`y=y_H+y_L`$ by projection onto $H_\ast$ and its complement. By skew symmetry, (20) bounds every Fourier row norm of $E$ as well. Divide the nonconstant Fourier equations by $\lambda_m$. Using (22) outside $H_\ast$ gives

```math
\|y_L\|_2\lesssim W^2(1/\log N+1/\sqrt J).
```

On $H_\ast$ use (20) on $y_L$ and (21) on $y_H$, whose Fourier coefficients have 1-norm at most $\sqrt{2J+2}$. Thus

```math
\|y_H\|_2\lesssim W^2\|y_L\|_2+W^3\sqrt{2J+2}\,N^{-3/40}.
```

Since $W\ge1$ and the other powers decay faster than $1/\log N$, these bounds give $1\lesssim W^4/\log N$, as claimed. This proves (18).

## Scope of verification and remaining question

The accompanying [standalone Python script](verify_all.py) uses only standard-library rational and integer arithmetic. Run it in this directory to reproduce [the saved output](verification_output.txt).

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -IS -W error verify_all.py
~~~

The script compares pressure sums with independent ordered-tuple integrals and squared-prefix integrals, checks the constants in the comparison argument, expands small circular Pfaffian polynomials, and verifies the nine-site certificates. It checks Fourier identities by reducing polynomials modulo $z^N-1$ and comparing finite symmetric truncations. Deliberate negative controls must fail. The all-size conclusions rely on the analytic arguments above.

**Remaining barrier.** A bounded-ratio family could have both linearly many sign changes and highly variable adjacent gaps. In this case the estimates (20)–(21) can be too large for the spectral argument. I have neither ruled out the rank conditions (15) in this regime nor constructed an infinite family satisfying them with the required positive masses and imbalance.
