# The two-point transition and fluctuations of the chromatic number at vanishing edge density

**PC-14896 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

Write $L=\log n$, $q=-\log(1-p)$ and $\chi=\chi(G(n,p))$. All logs are natural. Width means real interval length. Throughout, “polylogarithmic” allows a fixed power of $L$ with constants depending on the fixed parameters. Asymptotic statements are for $n\to\infty$. Concentration intervals are deterministic. The intermediate location estimate (2) explicitly uses a random center before deriving deterministic intervals. Here $a_n\gg b_n$ means $a_n/b_n\to\infty$.

The results below concern widths for individual densities and peaks along subsequences. The proof first establishes a common counting estimate, then derives the transition and the peak widths from it. Theorem B uses a separate comparison in graph order.

**Theorem D (two-point transition).** Assume $p\gg n^{-1/2+\delta}$ as in the question, $p\to0$. If

$$
           L^2(p-2/L)-17\log L\longrightarrow-\infty ,
$$

then two consecutive integers suffice with high probability. Conversely for the smooth densities

$$
           p=\frac{2}{L}+\frac{K\log L}{L^2}
$$

with any **fixed** $K\ge17$, two-point concentration fails on a subsequence. At $K=17$ there is a nondegenerate rounded normal subsequential limit after integer centering. For $K>17$ the subsequence has a normal limit on a scale of order $L^{(K-17)/4}$, which also suffices up to any diverging factor on the full sequence. These assertions concern the second term for this smooth family. They do not imply failure of two-point concentration on every sequence above the displayed boundary.

**Theorem A.** Suppose $qL\to c$, where $2<c<8/3$, and write $\lambda=1-2/c$.

* Put $W_n=\sqrt n\,e^{-1/q}L^{-17/4}=n^{\lambda/2+o(1)}$. For every $\omega(n)\to\infty$ there are intervals of length $\omega(n)W_n$ containing $\chi$ with probability tending to one.
* For the particular smooth choice $p=c/L$, we have $W_n\asymp n^{\lambda/2}L^{-17/4}$. There is a subsequence along which $\chi$, centered at a deterministic real number and divided by a deterministic quantity of order $W_n$, tends in distribution to a standard normal. Every interval of length little-oh of this divisor has probability tending to zero on this subsequence. To have probability tending to one the ratio of length to divisor must tend to infinity there.
* There are also subsequences for this same $p$ on which two consecutive integers suffice. A formula below gives the fluctuations up to integer rounding for **every** sequence in the stated range.

The normal subsequence at $p=c/L$ extends to every $2<c<4$. For $4\le c<8$ we obtain normal subsequences with smaller exponents specified in Section 5. We do not claim the full-sequence upper bound for $c\ge 8/3$.

In particular the upper bound for $2<c<8/3$ beats both scales in the question by a polynomial factor. For example $c=5/2$ gives exponent $1/10$.

**Theorem B.** Let $N$ run through powers of two. On $N\le n<2N$ fix $q=q_N\to0$, with $\liminf q_N\log N>2$. Put $p=1-e^{-q_N}$. For some $n$ in each sufficiently large block, every interval carrying probability at least $0.9$ has length at least

$$
 \sqrt N\,\exp\{-1/q_N-o(\log N)\}.
$$

If $q_N\le 1/(20\log\log N)$ the bound is $\Omega(\sqrt N\,e^{-1/q_N}q_N^{7/4}(\log N)^{-5/2})$. Thus, for example, $q_N=1/(20\log\log N)$ gives a match to $p\sqrt n$ up to powers of $\log n$ infinitely often. The density is constant **within** each block in this theorem.

The examples in A and B are admissible for every fixed $\delta$ in the card. Together they show why a single choice between the two suggested scales cannot describe the whole range, even in the sense of subsequence peaks. Theorems A and B do not determine the optimal widths throughout that range.

### Formula behind Theorem A

For A choose once and for all $2\lambda<\gamma<1/2$. For the more general version of the formula, take $qL\to c\in[2,8)$, $\lambda=1-2/c$, and any fixed $0<\gamma<1/2$.
Let $\mu_s=\binom ns e^{-q\binom s2}$, $a$ the first positive integer with $\mu_a\le n^\gamma$, $\mu=\mu_a$, and $H$ the number of independent $a$-sets. Use the cap $a-1$ in the following definition. For a set $I$ of allowed positive sizes put

$$
 w_s=e^{-q\binom s2}/s!,\qquad
 W(u)=\sum_{s\in I}w_s e^{su},\qquad
 \pi_s=w_s e^{su}/W(u).
$$

For positive real $x,k$ with $x/k$ in the interior of the convex hull of $I$, choose $u$ making the mean of $\pi$ equal to $x/k$, and set

$$
 F(x,k)=x(\log x-1)-k(\log k-1)+k\log W(u)-xu. \tag{1}
$$

Here $I=[1,a-1]\cap\mathbb Z$ and $q,I$ stay fixed in partial derivatives. Let $f$ be the local root $F(n,f)=0$ specified in Section 2. With $u$ evaluated at this root put

$$
 D=F_k(n,f),\quad b=f w_a e^{au}/W(u),\quad
 J=\log(1+b/\mu).
$$

In particular, $w_a$ is evaluated even though $a$ is outside the sum.

**Theorem C.** In the general setting $qL\to c\in[2,8)$ above suppose in addition that $\mu_{a-1}\ge n^\rho$ for some fixed $\rho>2\lambda$. This is automatic throughout A with $\rho=\gamma$. Then

$$
 d_{\rm TV}(\mathcal L(H),{\rm Pois}(\mu))=o(1),\qquad
 \boxed{\quad z_H-\varepsilon_n\le \chi\le z_H+1+\varepsilon_n
       \quad\text{with high probability},\qquad z_H=f+\tfrac{1}{2}-HJ/D \quad} \tag{2}
$$

for some deterministic $\varepsilon_n\to0$. Also $D\sim 2L^3/c$ and $b\asymp n e^{-2/q} L^{-5/2}=n^{\lambda+o(1)}$. Thus when $\sqrt\mu J/D\to\infty$, the normal limit holds with center $f+1/2-\mu J/D$ and divisor $\sqrt\mu J/D$.

Throughout Sections 2–5 “case A” includes these more general hypotheses of C unless explicitly restricted.

To see the scales in advance, $b$ is the predicted count of size-$a$ classes obtained by extending the tilted size weights one step. If $\mu$ is comparable to $b$, a fluctuation of order $\sqrt\mu$ in $H$ moves the center by order $\sqrt b/D$. Near $qL=2$ this has size $\sqrt n\,e^{-1/q}L^{-17/4}$. Here $L^{-5/4}$ comes from the square root of the expected class count factor $f\sqrt q$ and $L^{-3}$ comes from converting a change in the log count into a change in the number of colours. The crossing argument in Section 5 realizes this comparison of $\mu$ and $b$ for the smooth examples.

The key is to retain the choice of a subset of the $H$ sets. Counting only colourings that use them all would miss the logarithm in $J$. In the upper bound on $\chi$, pairs choosing different subsets have fewer common vertices in their residual colourings. Section 3 accounts for this deficit even at near-total overlap.

We will prove (2) also in a simpler case called **case S**, with $qL\le 2-\xi$ for a fixed $\xi>0$, $q\gg n^{-1/2+\delta}$, and no supply variable. Use all positive sizes, set $H=J=0$ and define $f,D$ with this unrestricted sum. Only the boxed location conclusion is asserted in S. Section 5 combines S with C to prove D.

## 2. Counting partitions

Let $T=T(n,q)$ solve

$$
                   \log(n/T)=qT/2.
$$

In cases A and B we use $q=o(1)$ and $qL$ bounded below by a positive constant, so $T\sim 2L/q$, $T=O(L^2)$ and $T/L\to\infty$. In S we instead use $T=2\log(n/T)/q$, $T=O(L/q)$ and $T\le n^{1/2-\delta/2}$ eventually. In all three cases $\log(n/T)\asymp L$. The next two supply estimates (3)–(5) are needed only in A and B. For $s=T+O(1/q)$, Stirling's formula gives

$$
 \log\mu_s=s\{1-\log(s/T)-q(s-T-1)/2\}+O(\log L). \tag{3}
$$

Here and below $(x)_s=x(x-1)\cdots(x-s+1)$ is the falling factorial, and replacing $(n)_s$ by $n^s$ costs $O(s^2/n)$ on the log scale. Near $s=T+2/q+O(1)$ the ratio $\mu_{s+1}/\mu_s=n^{-1}L^{O(1)}$ (the power notation permits either sign). Formula (3) at $s=T+2/q+y$, $y=O(1)$, is

$$
              (1-y)L-2/q+O(\log L). \tag{4}
$$

Indeed $s\log(s/T)=2/q+O(1+1/(qL))$ and $qs/2=L+O(\log L)$. The ratios decrease with $s$. Thus in A

$$
  a=T+2/q+O(1),\quad n^{\gamma-1-o(1)}\le\mu\le n^\gamma,
  \quad \mu_{a-1}>n^\gamma,\quad \mu_{a+1}=o(1).
  \tag{5}
$$

We give details of the saddle estimate to control rounding and the dependence on $n$. They apply both to the capped sum and to the unrestricted sum on positive sizes. Take $t=x/k$ within $1/2$ of $T(x,q)$ and assume the cap, if used, is $T(x,q)+2/q+O(1)$. Write $L_x=\log x$. The mean is strictly increasing in $u$, with derivative the variance, so the parameter exists uniquely. Write $\ell_x=\log(x/T(x,q))\asymp L_x$. Uniformly,

$$
 u=\log t+qt+O(q),\quad {\rm Var}_\pi(s)\asymp 1/q,\quad
 \log W=tu-t\log t+t-q\binom t2+O(\log L_x). \tag{6}
$$

For details, the successive probability ratios are $e^{u-qs}/(s+1)$. At $u_0=\log t+qt$ they cross one within two integers of $t$. At $u_0\pm B\sqrt q$ they cross at $t\pm (B+o(1))/\sqrt q+O(1)$ for fixed $B$, since $1/t=o(q)$. Around any of these modes (also for intermediate parameters), the log ratios decrease by at least $q$ per step and by at most $2q$ within $2/\sqrt q$ of the mode. Consequently the mass at the mode is between constant multiples of $\sqrt q$, by summing the upper Gaussian bound and the lower bound on that central range. The expected absolute distance to the mode is $O(1/\sqrt q)$ with an absolute constant, and two separated intervals there each have mass bounded below. Taking $B$ large brackets the required mean and proves the variance bounds. The same estimates give
$\mathbb E[(s-t)^2 e^{q|s-t|}]=O(1/q)$.
Shifting the sum one place yields

$$
 t=e^{u-qt}\left(\mathbb E e^{-q(s-t)}
     +e^{qt}/W-\mathbf{1}_{\rm capped}\,\pi_{\max I}e^{-q(\max I-t)}\right).
$$

The upper endpoint term is exponentially small in $1/q$ by the ratio bound, and $e^{qt}/W$ is even smaller by evaluating a term near $t$. Taylor expansion gives the expectation $1+O(q)$, proving the first estimate. Evaluation at $\lfloor t\rfloor$, which has mass $\asymp\sqrt q$, gives the last estimate of (6). In detail, the logarithm of the central summand is $tu-t\log t+t-q\binom t2-\frac12\log t+O(1)$ by Stirling, with bounded cost for the fractional part of $t$ by the first estimate of (6). Subtracting the log mass gives the correction $-\frac12\log(tq)+O(1)=O(\log L_x)$, including in S. For $|s-t|=O(\min\{1/q,\sqrt{L_x/q}\})$ the ratio calculation gives

$$
 \log(w_s e^{su}/W)=-q(s-t)^2/2+\tfrac{1}{2}\log q+O(1) \tag{7}
$$

even for terms outside the cap. Indeed, summing the log ratios from the central term costs errors $O(1+q|s-t|+(s-t)^2/t)=O(1)$. For tail sums we may more precisely use the upper bound
$C\sqrt q\exp[-q(s-t)^2/2+O(q|s-t|)]$ from the ratios and the now bounded mode displacement.

The envelope derivatives are

$$
 F_x=\log x-u,\qquad F_k=\log W-\log k.
$$

Also

$$
 F(x,k)/k=t\{\log(x/t)-qt/2\}
               -\{\log(x/t)-qt/2\}+O(\log L_x).
$$

This follows by (6), with the constant $1$ absorbed. In detail, the displayed main term is $(t-1)(\log(x/t)-qt/2)$, which vanishes at $t=T(x,q)$ and has derivative $-(1+o(1))\ell_x$ throughout this neighbourhood. In this range $F_k\sim t\ell_x$. Hence a unique root with $|t-T(x,q)|\le1/2$ exists, with $t=T(x,q)+O(\log L_x/L_x)$. In A and B all second derivatives of $F$ here are $O(L_x^{O(1)}/x)$, by differentiating the mean using the variance in (6). At the root

$$
 D=t(u-\log x+1)-1,\quad
 1/f'(x)=D/(u-\log x)=t+(t-1)/(u-\log x)
             = T(x,q)+2/q+O(\log L_x/L_x). \tag{8}
$$

The derivative holds at fixed $q,I$. Indeed $\log(x/t)-qt/2=O(\log L_x/t)$ at the root and $u-\log x=qt/2+O(q+\log L_x/t)$. In A and B, for integer $s=t+2/q+O(1)$, comparison to $\lfloor t\rfloor$ gives

$$
        w_s e^{su}/W(u)\asymp \sqrt q\, e^{-2/q}. \tag{8a}
$$

This follows from (7) since $qL_x$ is bounded below. This proves the estimate for $b$ in C since $f\asymp n/L^2$ there. Formula (6) proves the one for $D$. We also have the exact identity

$$
                  \log(b/\mu)=a(u-L)-D+\log(n^a/(n)_a). \tag{9}
$$

### From the saddle to one profile

For integer $x,k$, a profile $m_s$ has $\sum m_s=k$, $\sum s m_s=x$. Its expected number of unordered proper partitions is

$$
                 A=x!\prod_s \frac{w_s^{m_s}}{m_s!}. \tag{10}
$$

The sum over all such profiles on $I$ is at most $\exp(F+O(L_x))$, by the coefficient bound on $W^k/k!$. Equivalently the exact sum is $x!W^k e^{-xu}/k!$ times the probability that $k$ independent draws have sum $x$.

In A we will use $x=n+O(n^{\gamma+o(1)})$, $k=f+O(n^{\gamma+o(1)})$. Here $T(x,q)=T(n,q)+o(1)$ by implicit differentiation and $x/k=n/f+o(1)$, so the same cap and saddle estimates apply. There is one profile with

$$
 \log A\ge F-o(TL),\qquad
 T(x,q)-5/q\le s\le a-1\ \ (m_s>0),\qquad
 m_s\le x^{\lambda+o(1)}\quad(s=T(x,q)+2/q+O(1)). \tag{11}
$$

In S we use $x=n$ and $k=f+O(1)$, so $n/k$ differs from $n/f$ by $O(T^2/n)=o(1)$. Choose a fixed $\sqrt 2<C<2/\sqrt{2-\xi}$ (with $0<\xi<2$) and use the same log lower bound as (11) on the support $|s-t|\le C\sqrt{L/q}$. In particular this lies in $|s-T|\le (2-\xi')/q$ for some fixed $\xi'>0$.

Here is the construction in A and S. Discard sizes outside the indicated support. In A the discarded class mass times $k$ is at most $n^{1-25/(2c)+o(1)}=o(1)$ by the Gaussian tail. In S it is $O(k n^{-C^2/2+o(1)})=o(1)$. In both cases the discarded absolute first moment about $t$, times $k$, is $o(w)$, with $w=L$ in A and $w=\sqrt{L/q}$ in S. Indeed after the cutoff the ratio bound is a geometric tail with ratio at most $e^{-\Omega(qw)}$ in the direction away from the mode. The mass at its start is at most $O(\sqrt q)\exp(-qw_{\rm cut}^2/2+O(qw_{\rm cut}))$, with cutoff distance $w_{\rm cut}$. Summing the tail and its first moment gives these bounds.

Round down the cumulative sums of the remaining $k\pi_s$ and take successive differences. Each count changes by at most one, the total by $O(1)$, and the weighted total centered at $\lfloor t\rfloor$ by $O(w)$ by summation by parts. Correct the two constraints at $\lfloor t\rfloor,\lfloor t\rfloor+1$ with integer changes of $O(w)$. The determinant is one and the central means are $\asymp k\sqrt q\gg w$ since $nq^2/L^{3/2}\to\infty$. Stirling applied to (10) gives

$$
 \log A= F-\sum_s m_s\log(m_s/(k\pi_s))+O(wL).
$$

Terms with zero count are zero. Every retained $\pi_s\ge e^{-O(L)}$ by summing the log ratios on the support (the log ratio increments there are $O(q)$). Rounding up by at most one costs $O(L)$ in each positive summand, and the corrected entries cost $O(w)$. As $w=o(T)$, this proves both lower bounds. In A (7) also gives the last claim of (11), and for fixed $\eta>0$ the vertex mass at $|q(s-T(x,q))|>\eta$ is $o(x/L^{10})$. In S the corresponding mass is $o(x)$ by the Gaussian tail and $wT=o(x)$.

We record a version for B. At the unrestricted saddle, with $|t-T(x,q)|\le1/2$, there is a profile on $|s-T(x,q)|\le1/q$ with

$$
 \log A\ge F-O(k e^{-0.3/q})-L_x^{O(1)}. \tag{12}
$$

The discarded mass and absolute first moment about $t$ are $O(e^{-0.4/q})$ by the ratio bound. Correct the same two central entries after rounding. Since $\sqrt q\gg e^{-0.4/q}$ they remain positive. Their positive relative entropy terms cost at most a constant times their absolute changes, giving (12). In B the vertex mass at $|q(s-T(x,q))|>\eta$ is $O(x e^{-\eta^2/(4q)})+L_x^{O(1)}$ for each fixed $0<\eta<1$. Only an $o(x)$ estimate will be needed there.

## 3. A residual overlap estimate

This section proves the second moment estimate we need. It concerns ordinary uniform partitions, before any random graph is sampled. Write $x$ for their size, $T=T(x,q)$ and use $L=\log n\sim\log x$, with $|x-n|=n^{\gamma+o(1)}$ or smaller in A and $x=n$ in B and S. Put

$$
 R=\sum_s m_s\binom s2,\quad
 v_s=s!\exp(q\binom s2)x^{-s}.
$$

Take two independent uniform partitions of the same profile on two fixed $x$-sets with intersection of size $x-d$. Write $z_{ij}$ for intersection sizes of their classes, and $C_*=\sum_{ij}\binom{z_{ij}}2$. We may label the classes with prescribed sizes for this computation. Take $q\le Q\le q+O(pT/n)$. Write $B_0=1$ when there are no specified sets.

In case A let each vertex set result from removing $l$ of $h$ pairwise disjoint $a$-sets from the same $n$-set, the two choices independent and uniform. Assume $h\le n^{\gamma+o(1)}$, and put $B_l=\binom hl$. Use (11). In cases B and S use their respective profiles in Section 2 with $d=0$, $B_l=1$ and $t=T+O(1)$. We claim that, averaging also over the choices in A,

$$
 \mathbb E e^{Q C_*}
 \ \le\ (1+o(1))\exp\!\left((e^Q-1)\frac{2R^2}{x^2}\right)
               +\frac{\exp((Q-q)R+o(TL))}{B_l A}. \tag{13}
$$

The first term bounds the region where the sum of large overlap sizes is at most $0.99x$. The second bounds the complementary region. We need these bounds **separately for the actual intersection matrix**, since we will use different tilts. In the first region the marking expansion below may ignore some actual large cells. In the second we explicitly mark every actual large cell, using its full exponential weight. This preserves an upper bound and makes the regions used in the estimates valid. Use the constructed profiles, including their tail properties, throughout.

### Marking cells

The elementary cell expansion writes each factor as $1+(e^{Q\binom{z_{ij}}2}-1)$. A marked cell specifies its actual size $z\ge2$. To upper bound probabilities, count ways of selecting $z$ elements of that intersection. For a list of cells with total marked size $S$ the joint factorial moment, divided by $\prod z!$, is

$$
 \frac{(x-d)_S}{(x)_S^2}
       \frac{\prod_i(s_i)_{\rho_i}\prod_j(s'_j)_{\sigma_j}}{\prod z!},
 \tag{14}
$$

where $\rho_i,\sigma_j$ are marked row and column totals and $s_i,s'_j$ are the class sizes. This follows by choosing distinct common vertices then assigning them in each partition. The small-cell refinement below uses this same formula for disjoint groups even within one cell. Necessarily $S\le x-d$ and the first factor is at most $1/(x)_S$. If a list is exposed in stages, the same upper bound uses the remaining row and column capacities and remaining total slots at each stage. This follows by factoring the falling factorials, without conditioning on exact cell sizes.

Call sizes $z\ge T-40/q$ large, $z\le 60/q$ small and the intervening sizes medium. These ranges are disjoint eventually. Large cells are a matching because all class sizes are $T+O(1/q)$. No medium cell touches a large cell's row or column. Write $Z,M$ for the total sizes in large and medium cells. After these stages there are $r'=x-Z-M$ slots on each side. Introduce

$$
 D_x(S)=\log(x^S/(x)_S).
$$

Except for the common factor $\exp D_x(Z+M)$, large and medium cells can be bounded using the individual weights

$$
 V_{ijz}=x^{-z}\frac{(s_i)_z(s'_j)_z}{z!}e^{Q\binom z2}
 =\binom{s_i}z\binom{s'_j}z v_z\, e^{(Q-q)\binom z2}. \tag{15}
$$

The replacement of remaining capacities by original ones is an upper bound. Across all these cells the $Q-q$ correction costs at most $\exp((Q-q)R)$ by the row capacities, and per cell it is $\exp(O(pT^3/n))=1+o(1)$.

### Small cells

We give a common expansion for all cases, refining the preceding one. In any cell of actual size $z$ above $60/q$, expand the factor as $1+(e^{Q\binom z2}-1)$ as before, or mark it with its full weight if required by the second region. For a cell of actual size at most $60/q$, put $\tau=e^Q-1$ and expand $(1+\tau)^{\binom z2}$ over simple graphs on the common vertices. Mark each connected component of size at least two separately. For an unordered list of groups of sizes $z$ this gives (14) with weights

$$
       c_z=\sum_{G\ {\rm connected\ on}\ [z]}\tau^{e(G)}
       \le z^{z-1}\tau^{z-1} e^{Q\binom z2},\qquad c_2=\tau .
$$

Indeed each such graph has a spanning tree, and there are at most $z^{z-1}$ trees by recording each parent toward a fixed root. When summing over ordered lists of $j_0$ small groups, divide by $j_0!$, even if cells repeat, because the vertex groups are disjoint and distinct. Dropping actual size restrictions after specifying the groups gives an upper bound. A cell omitted in the large or medium expansion contributes just one. For the pointwise bound below we keep the eligibility condition on small cells.

Put $B=pT^2\asymp TL=o(\sqrt n)$. For any remaining capacities with totals $r'$, summing the small part costs at most $\exp(O(\min(r',B)))$. When $r'\ge x-2\sqrt x/L$ this improves to

$$
       \exp\{(e^Q-1)2R^2/x^2+o(1)\}. \tag{16}
$$

First the small part is bounded pointwise by $e^{31r'}$. Indeed fix the large and medium marks with their actual sizes and sum over small marks before replacing any indicators by factorial moments. In every contributing matrix the small cells have total size at most $r'$, and $Q\binom z2\le31z$ for each such cell. This proves the required bound when $r'=O(B)$.

For $r'\ge C_6 B$ with sufficiently large absolute $C_6$, use $(r')_j\ge(r'/e)^j$ by integration. With $s_{\max}=O(T)$, the sum of $(s_i^{\rm rem})_z$ is at most $r' s_{\max}^{z-1}$ on each side. Thus even with an additional factor $2^z$ the single-group sums are at most

$$
   \frac{2^z c_z (r's_{\max}^{z-1})^2}{z!(r'/e)^z}
                \le C_7^z B (B/r')^{z-2}
$$

for an absolute $C_7$, by $z!\ge(z/e)^z$, $\tau=O(p)$ and $Q\binom z2\le31z$. Their sum is $O(B)$, with $z\ge3$ costing $O(B^2/r')$. Exponentiation bounds all ordered lists with the factorial divisor, by using the same capacity bound for each successive group. This proves the first assertion.

For (16), the part with $j>\sqrt x/L$ is negligible by using the $2^z$ factors and paying $2^{-\sqrt x/L}$, since $B=O(TL)=o(\sqrt x/L)$. Below that cutoff $(r')_j=(r')^j(1+o(1))$ uniformly. The $z=2$ contribution to the exponent is at most $(e^Q-1)(2R)^2/(2(r')^2)$ as capacities can only decrease. Replacing $r'$ by $x$ costs $O(B/(\sqrt x L))=o(1)$ and $B^2/r'=o(1)$. This proves (16).

### Large and medium weights

Uniformly on the support, directly by Stirling,

$$
 \log v_s/s=-1+q(s-T)/2+o(1),\qquad v_s\ge e^{-3.6s}.
 \tag{17}
$$

In A, $v_s\le (1+o(1))n^{-\rho}$ since the least $\mu_s$ on the support occurs at $a-1$, and $x$ differs negligibly from $n$ in (3). In B, $v_s\le e^{-0.4s}$. In S, $v_s\le e^{-\xi' s/3}$.  For a large cell set $P_{ijz}=(s_i+s'_j)/2-z$. Then

$$
 V_{ijz}\le e^{(Q-q)\binom z2}\sqrt{v_{s_i}v_{s'_j}}\,
   (C_8 T/x)^{P_{ijz}} \frac{(C_8 T)^{2P_{ijz}}}{(s_i-z)!(s'_j-z)!}. \tag{18}
$$

Indeed $v_{y+1}/v_y=(y+1)e^{qy}/x\asymp x/T$ throughout the large range up to the maximum class size, and the factorials come from the binomials of (15). A coarser form, useful even when $T^3/x$ is large, is $V_{ijz}\le\sqrt{v_{s_i}v_{s'_j}}\exp(o(T))$. This follows since $s_i-z,s'_j-z=O(1/q)=o(T)$ and the binomials are $\exp(o(T))$.

For medium cells

$$
                  V_{ijz}\le n^{-10} e^{-8z}. \tag{19}
$$

For $z\le0.8T$ use $V_{ijz}\le(e s_{\max}^2/(xz))^z e^{Q\binom z2}$. Since $T/z=O(L)$ for $z>60/q$, the log per vertex is at most $-0.2\log(x/T)+O(\log L)\le-0.08L$ eventually, and $60/q\to\infty$. For $0.8T<z<T-40/q$, use $\log v_z/z=\log(z/T)-1+q(z-T-1)/2+O(\log z/z)$ and bound the two binomials by $2^{s_i+s'_j}$. Here $z/L\to\infty$.

The total single-cell sum of large weights is $o(1)$. In B and S this follows at once from (17), the support bounds and the coarser form of (18), as $T/L\to\infty$. In A,
$\sum_s m_s\sqrt{v_s}=o(1)$ since at $a-1,a-2,a-3,a-4$ the counts are $n^{\lambda+o(1)}$ or smaller and $\lambda<\rho/2$. At smaller sizes the four extra ratios from (18)'s proof give $v_s\le n^{-4-\rho+o(1)}$ (the same ratio estimate holds throughout the support). Now sum (18) using $T^3/x=o(1)$ in A, a geometric bound in the downward displacement of $z$ from its maximum. This proves the assertion.

### Below near-total overlap

For $Z\le0.99x$ convexity of the discrete sequence $D_x$ gives

$$
 D_x(Z+M)\le D_x(Z)+6M.
$$

Indeed the chord slope up to $x$ is at most $1+\log(x/(x-Z))$. Also

$$
 D_x(Z)= Z+(x-Z)\log(1-Z/x)+O(\log x)
$$

by Stirling. Put $s_0=\sqrt x/L$. For $Z,M\le s_0$ the stronger bound $D_x(Z+M)\le 4s_0(Z+M)/x$ follows by summing the increments. The single-cell sums are still $o(1)$ after this charge, since $s_0 T/x=o(1)$. With (16) this gives the first term of (13) for this region.

For $s_0<Z\le0.99x$ the product of large weights times $e^{D_x(Z)}$, summed over choices at fixed $Z$, has the following decay estimates.
* In B and S the coarser form of (18) gives $\exp(-c_8 Z)$ before $e^{D_x(Z)}$, with $c_8>0$. This suffices for $Z\le c_9 x$ with sufficiently small fixed $c_9$, since $D_x(Z)\le 2c_9 Z$.
* In A for $s_0<Z\le x/L^{10}$ we use instead $D_x(Z)\le 2 Z/L^{10}$. The single-cell sum after that charge is $o(1)$, so we may charge an additional factor of two per large cell to obtain a tail at most $\exp(-\Omega(Z/T))$ after summation. Here we claim this weaker decay only. It still absorbs $\exp(O(B))$ and polynomial factors as $T=O(L^2)$ in A.
* In the remaining ranges, the vertices of classes with $|q(s-T)|>0.01$ are $o(Z)$ by the profile tail estimates. Hence (17) and the coarser form of (18) give a product at most $\exp(-0.98 Z)$, since the sum of the half sizes of matched rows and columns is at least $Z$ and $O(Z)$. We have $D_x(Z)\le0.96 Z$ here by convexity and the endpoint formula. The number of choices in this and the first bullet is $\exp(O((Z/T)\log n))=\exp(o(Z))$, since there are $O(Z/T)$ cells.

The medium sum after the $6M$ charge is bounded by $\exp(o(1))$ by (19), and its part with $M>s_0$ is at most $\exp(-s_0+o(1))$ by charging one more unit per vertex. If $Z\le s_0$ and only $M$ exceeds the cutoff, use $D_x(Z)\le 2 Zs_0/x$ and the single-cell sum for that part. These savings absorb the crude small-cell cost and sums over totals because $B=o(s_0)$. This finishes the first region.

### Near-total overlap

Suppose $Z>0.99x$ and put $r=x-Z$. Let $U$ be half the sum of sizes of all unmatched rows and unmatched columns, and $P=\sum P_{ijz}$ over the large matching. Then $r=U+P$, $M\le U$, $d\le r$. The diagonal identity is

$$
             e^{D_x(x)}\prod_i v_{s_i}\prod_s m_s!=1/A. \tag{20}
$$

For the large cells keep their common $Q-q$ correction bounded by $\exp((Q-q)R)$ (the medium estimate already includes its own correction). By (17) the unmatched rows and columns cost at most $\exp(3.6U)$ relative to the product of all the $v_{s_i}$.

The factor $\prod_s m_s!$ in (20) matters. The number of choices of unmatched rows is at most $\exp(O(U\log n/T))=\exp(o(U))$ when nonempty. For each matched row record two nonnegative deficits $\alpha_i=s_i-z$, $\beta_i=s'_j-z$. These determine its cell size and required column size. Assigning distinct labelled columns with these sizes costs at most $\prod_s m_s!$, by injectivity within each size. Unused columns need no separate choice. The sum of deficits is $2P$. Summing (18) over all records uses

$$
 \sum_{\sum(\alpha_i+\beta_i)=2P}
       \prod_i\frac1{\alpha_i!\beta_i!}\le (2k)^{2P}/(2P)! ,
$$

where $k=\sum m_s=O(x/T)$ here. Thus after extracting the column factorials and the diagonal vertex weights, the deficit factor is at most

$$
             (C_{10}Tx/P^2)^P .
$$

This follows by multiplying by $(C_8T/x)^P(C_8T)^{2P}$ and using $(2P)!\ge(2P/e)^{2P}$. It is valid even if $T^3/x$ diverges.

For $r>0$ the loss in the factorial term is

$$
 D_x(x)-D_x(Z+M)=\log(x^{r-M}/(r-M)!)
 \ge (r-M)(1+\log(x/r))-O(\log x).
$$

Set $A_r=1+\log(x/r)>5.6$. Reserve $5(U-M)+A_r P$ from the right, and retain the additional $(A_r-5)(U-M)$. Pay $5M$ from (19), leaving a summable medium part. Relative to $e^{(Q-q)R}/A$ this gives an upper log cost at fixed totals of

$$
 -1.4U+o(U)-(A_r-5)(U-M)+P\log(C_{11}Tr/P^2)
                   +O(\min(r',B))+O(\log x). \tag{21}
$$

Use (20) directly if $r=0$ and interpret zero-times-log terms as zero. In case A, fixing the first subset, the probability of a second subset at distance $d=ja$ is $\binom lj\binom{h-l}j/B_l\le e^{2jL}/B_l$. Since $d\le r$ and $a/L\to\infty$, the extra log cost beyond $-\log B_l$ is $o(r)$.

To finish, $P\log(r/P)\le U$. After the additional $o(r)$ just noted, the terms before $O(\min(r',B))$ in (21) are bounded by

$$
       -0.3U-(A_r-5)(U-M)+P\log(C_{12}T/P).
$$

The positive part of the last term is $O(T)=o(B)$. If $r'\le B/\sqrt{\log L}$ this suffices. Otherwise either $P$ or $U-M$ is at least $B/(2\sqrt{\log L})$. In the former case $P\log(P/(C_{12}T))\gg B$ in the sense that its ratio to $B$ diverges. In the latter case, if $r\le x^{3/4}$ then $A_r-5=\Omega(L)$, which also absorbs $O(B)$. If $r>x^{3/4}$ then $U$ or $P$ is at least $x^{3/4}/2$, again more than enough. Thus the total excess log cost is $o(B)$, including the polynomially many choices of half-integer totals and distances. Since $B\asymp TL$, this proves the second term of (13).

## 4. Conditioning on the large independent sets in A

Fix $h\le n^{\gamma+o(1)}$ disjoint $a$-sets $\mathcal S$ and force them to be independent. Let $\mathcal E$ be the event that there are no other independent $a$-sets. Free pairs carry independent edges. We need three uniform facts.

1. With free edge probability $p$,
$\Pr(\mathcal E)=\exp(-\mu+o(1))$.
2. If any additional pairs are forced absent, and the remaining probability is $p'=p+O(L^{O(1)}/n)$, the probability is at most $\exp(-\mu+o(1))$.
3. Equality to this accuracy still holds in 2 if we force a single residual partition of profile (11) to be proper, provided each residual class meets every member of $\mathcal S$ in at most one vertex. The residual partition covers the complement of some $l$ members of $\mathcal S$.

We supply the estimates. For product measures, two increasing events are positively correlated, by induction on the coordinates using the nonnegative covariance of increasing functions of one bit. The same holds for two decreasing events, with reversed inequality for opposite directions. Thus for events $E_i$ of absence of specified edges, the probability of avoiding all is at least $\prod_i(1-\Pr E_i)$. An upper bound is

$$
 \exp\left(-\sum_i\Pr E_i+\sum_i\sum_{j<i,\ j\sim i}\Pr(E_i E_j)\right), \tag{22}
$$

where $\sim$ means sharing at least one random pair. Indeed condition first on avoiding earlier non-neighbours of $i$. This preserves $\Pr E_i$ and can only reduce each joint probability by opposite monotonicity. Subtract the sum of those joint probabilities for earlier neighbours, then divide by the conditional probability of avoiding these neighbours, at most one, to bound the conditional chance of $E_i$ from below (a negative bound is automatic). Multiplication gives (22).

For 2, by monotonicity we may remove **all** forcing and test every $a$-set except the specified $h$. Their total expectation is $\mu+o(1)$ since $\mu n^{-1} L^{O(1)}=o(1)$ and $h e^{-q\binom a2}=o(1)$. To check (22), we record an estimate also used in B. In the unforced graph, with $q'=-\log(1-p')$ and $\mu'=\binom na e^{-q'\binom a2}$, the ordered distinct-pair sum for overlaps of at least two is at most

$$
            (\mu')^2 n^{-2+o(1)}+\mu' n^{-1+o(1)}. \tag{23}
$$

Indeed $q'a=2L+O(\log L)$, $a=O(L^2)$. For overlap $2\le z\le 0.75a$ the normalized summand after division by $(\mu')^2$ is at most $(2a^2/n)^z e^{q'\binom z2}$. Its log is convex so the maximum is at an endpoint, giving $n^{-2+o(1)}$. For $z=a-j>0.75a$, $j\ge1$, divide by $\mu'$ instead and use $(an)^j\exp(-q'j(a-(j+1)/2))$. The same endpoint argument gives $n^{-1+o(1)}$. This proves (23) and 2.

For the lower bounds, the forced pairs form the union of cliques on the blocks of two families in the **absent-pair** graph. One family is $\mathcal S$, the other is the residual partition, possibly empty. Each family is disjoint internally and cross intersections have size at most one. The maximum degree in this graph is at most $2a$. We show that the sum of probabilities of other independent $a$-sets is at most $\mu+o(1)$ and their maximum probability times that sum is $o(1)$.

First consider candidate sets meeting no block in more than $0.75a$ vertices. For a uniform $a$-set $V$, let $e_F(V)$ count forced pairs inside. The expected contribution relative to $\mu'$ is bounded by

$$
 \mathbb E[\mathbf{1}_{\rm no\ large\ meeting}\exp(q'e_F(V))]
                       \le 1+n^{-1+o(1)}. \tag{24}
$$

To see this, decompose the induced forced graph into connected components on $V$. There are at most $n(2a)^{2(b_0-1)}$ possible connected vertex sets of size $b_0\ge2$, by walking a spanning tree twice. For a component of size $b_0$ the number of forced pairs is at most $\binom{b_0}2$ and at most $0.82ab_0/2$ for large $n$. For the latter bound, the block intersections of size above $0.02a$ number at most $100$ since the sum of incidences is at most $2b_0$. Their total size is at most $b_0+\binom{100}2$ by the cross condition. Each has size at most $0.75a$. Smaller intersections contribute at most $0.02a(2b_0)/2$ pairs. If there is a large intersection then $b_0>0.02a$, so the additive constant is harmless. If none exists, the small bound suffices.

Count unordered disjoint lists of nontrivial components, bounding the chance that their vertices occur in $V$ by $(a/n)^{\sum b_0}$. Dropping disjointness after this bound and exponentiating, the sum in the exponent is at most

$$
 \sum_{b_0=2}^a n(2a)^{2(b_0-1)}(a/n)^{b_0}
   \exp(q'\min\{\tbinom{b_0}2,0.82ab_0/2\}).
$$

The term $b_0=2$ is $n^{-1+o(1)}$. Up to $0.2a$ the log for $b_0\ge3$ is at most $[1-0.8 b_0+o(b_0)]L$, and above this cutoff at most $[1-0.18b_0+o(b_0)]L$. This proves (24). Every such candidate needs at least a constant times $a^2$ free pairs absent.

For a meeting of size $a-j>0.75a$, $j=0$ gives only a specified set, which is excluded. Each outside vertex has at most one forced pair into the meeting, by the intersection condition. Per block the bound is

$$
                 (an)^j\exp[-q'j(a-j-1)] .
$$

At $j=1$ this is $n^{-1+o(1)}$, and the number of eligible blocks is at most $h+n^{\lambda+o(1)}$ by (11). For $2\le j<a/4$ convexity gives $n^{-2+o(1)}$ per block, and there are at most $2n$ blocks. Thus these candidates contribute $o(1)$ and each requires at least $a-2$ free pairs absent. The maximum probability is at most $n^{-2+o(1)}$. Combining with (24) and the product lower bound proves 1 and 3, with relative error $1+o(1)$ throughout.

### Distribution of the supply

Summing over $\mathcal S$, the probability that the full list of independent $a$-sets has size $h$ and is disjoint is

$$
 \frac{(n)_{ah}}{(a!)^h h!} e^{-qh\binom a2} e^{-\mu+o(1)}
             =(1+o(1))e^{-\mu}\mu^h/h!. \tag{25}
$$

Here $(ah)^2/n=o(1)$. The errors are uniform, for example for $h\le L\mu$ (including zero). The Poisson mass in this range tends to one by Markov's inequality. Consequently disjointness holds with high probability and the total variation claim follows. Henceforth use $0\le h\le \sqrt L\mu$, still a high probability range by Markov. In particular on the conditioning event with this list no class can have size greater than $a$, since an independent $(a+1)$-set would contain overlapping $a$-sets.

### An upper bound for all residual profiles

For use in the first moment, residual classes need not respect the intersection restriction of fact 3. For a fixed choice of $l$ blocks and a uniform residual partition with any given profile of maximum size $a-1$ on $x=n-al$ vertices, let $C_{\mathcal S}$ count pairs shared with the unused blocks. Then

$$
                    \mathbb E e^{Q C_{\mathcal S}}\le \exp(o(TL))\qquad(q\le Q\le q+O(pT/n)). \tag{26}
$$

In the elementary cell expansion of Section 3, without splitting small cells, take the unused blocks as fixed rows, with all other vertices in singleton rows, and use the residual classes as columns. The total marked size is at most $ha$, so $x^S/(x)_S=1+o(1)$ uniformly. For each of at most $hn$ relevant cells and $2\le z\le 0.75a$, the weight is at most $(a^2/x)^z e^{Q\binom z2}\le n^{-2+o(1)}$. Above that cutoff write $z=a-j$, $j\ge1$. For $j\ge2$ the weight is at most

$$
       (1+o(1))a^{2j}v_{a-j}
       \le (1+o(1))\mu^{-1}a^{2j}
          x^j e^{-qj(a-(j+1)/2)}.
$$

We used $(a)_j\ge1$ and $v_a=(1+o(1))/\mu$. The last factors after $\mu^{-1}$ are at most $n^{-2+o(1)}$ by convexity. For $j=1$, the column must have size $a-1$, so the two binomials in (15) give only $a$. Thus its weight is $O(a v_{a-1})=O(\mu^{-1}a^2/n)$ since $e^{-q(a-1)}=O(a^2/n^2)$. There are at most $hn/(a-1)$ such cells. Since $h\le\sqrt L\mu$, the sum of all weights is $O(a\sqrt L)+o(1)=o(TL)$. Exponentiation proves (26).

## 5. Conditional location and fluctuations

In A keep $\mathcal S$ fixed and condition on its being exactly the full list. In S work unconditionally with $h=l=0$, $B_l=1$, $\mathcal S$ empty. Let $k=f-hJ/D+O(1)$ be integral. In A this is within $n^{\gamma+o(1)}$ of $f$ since $J=O(L)$. For $0\le l\le h$ put $x=n-al$, $k'=k-l$, taking $x=n$ in S. Uniformly,

$$
 F(x,k')=D(k-f)+l\log(b/\mu)+o(D). \tag{27}
$$

In S omit the $l$ term, and use $F_k\sim T\log(n/T)$ throughout this bounded displacement. In A the Hessian bound in Section 2 gives quadratic error $n^{2\gamma-1+o(1)}$, and (9) gives the linear coefficient with total error $O(la^2/n)=o(1)$. In both cases $D\sim qT^2/2\asymp TL$, where $T=T(n,q)$.

### Edge count and tilting

Let $m=\binom n2-h\binom a2$ be the number of free pairs ($m=\binom n2$ in S), $E$ the number of present edges, and define

$$
 \Phi(v)=1-p+p e^v,\qquad
 \mathcal G=\{|E-pm|\le w_0\},\qquad w_0=L^{1/4}\sqrt{mp}.
$$

Under the conditioning in A, $\mathcal G$ holds with probability $1-o(1)$. Indeed for $s=\pm 1/\sqrt{mp}$ the conditional moment of $e^{sE}$ is at most $(1+o(1))\Phi(s)^m$ by facts 1 and 2 in Section 4, since the tilted edge probability $p_s=p e^s/\Phi(s)$ differs from $p$ by $O(\sqrt p/n)$. Thus the centered exponential moments are bounded and Markov applies. In S this is immediate by Chebyshev.

More generally, requiring $r$ additional specified free pairs absent, the expectation of $e^{vE}$ times that indicator, for $v=O(T/n)$, is at most

$$
              (1+o(1))(1-p)^r\Phi(v)^{m-r}. \tag{28}
$$

Indeed changing measure on the remaining $m-r$ pairs gives the displayed product times the ratio of the probability of $\mathcal E$ after imposing the absences and tilting, to the original probability of $\mathcal E$ with only the list forced. In A the ratio is bounded by $1+o(1)$ by facts 1 and 2 since $p_v-p=O(pT/n)$, and in S there is no conditioning so the ratio is one. Equality to relative error $o(1)$ holds for a single partition of the constructed profile whose residual classes meet each unused specified set in at most one vertex, by fact 3. For that partition $r=R$. At $v=R/((1-p)m)$ the equality persists if we insert $\mathbf{1}_{\mathcal G}$. Indeed

$$
          (m-R)p_v=mp+O(pR^2/m)=mp+O(TL).
$$

Here $TL=o(\sqrt{mp})$ since $T=O(L/q)$ and $n p^{3/2}\gg L^2$. The centered moments under this tilted and restricted measure at $s=\pm 1/\sqrt{mp}$ are bounded by applying (28) at $v+s$ and dividing by its asymptotic equality at $v$ (in S use the exact formula for any tilt). The expansion of $\log\Phi$ at $v$ has second derivative $O(p)$ there. This proves the assertion.

For any $r_0\sim nT/2$, put $v_0=r_0/((1-p)m)$. We use

$$
 \frac{p r_0^2}{(1-p)m}\sim D,\qquad
 v_0 w_0=o(D),\qquad
 \log\Phi(v)=pv+\tfrac{1}{2}p(1-p)v^2+O(p|v|^3),\quad |v|\le 2v_0 .
$$

The aggregate Taylor errors $O(mp v_0^3+r_0 p v_0^2)$ are $O(pT^3/n)=o(1)$.

### First moment below the threshold

Count all partitions into exactly $k$ nonempty classes. Existence is equivalent to $\chi\le k$ here, since one can split classes. A choice of $l$ large classes has $B_l$ possibilities. Any residual profile has $R\ge r_0=x(x/k'-1)/2\sim nT/2$ by convexity. For each residual partition apply (28) with $r=R-C_{\mathcal S}$, $v=v_0$, and multiply by $e^{-v_0(pm-w_0)}$ to bound the probability it is proper and $\mathcal G$ holds. Relative to its unforced probability $(1-p)^R$ we get the upper factor

$$
  (1+o(1))\exp\{(q+\log\Phi(v_0)) C_{\mathcal S}
             +(m-r_0)\log\Phi(v_0)-v_0(pm-w_0)\}
      =\exp\{(q+\log\Phi(v_0)) C_{\mathcal S}-D/2+o(D)\}.
$$

Here $C_{\mathcal S}=0$ in S. By (26) the first exponent term costs $o(D)$ in the log after averaging partitions of any profile. Apply the coefficient bound, (27), and sum over $l$. The log first moment on $\mathcal G$ is at most

$$
               D(k-f)+hJ-D/2+o(D).
$$

Thus for any fixed $\varepsilon>0$ taking $k=\lfloor f+1/2-hJ/D-\varepsilon\rfloor$ gives nonexistence with high probability.

### Second moment above the threshold

Take $k=\lceil f+1/2-hJ/D+\varepsilon\rceil$. In A choose $l$ maximizing $B_l(b/\mu)^l$, at least $(1+b/\mu)^h/(h+1)$. Choose the single residual profile from Section 2. Then by (27)

$$
                 \log(B_l A)\ge D(k-f)+hJ-o(D)\ge (1/2+\varepsilon)D-o(D). \tag{29}
$$

Count only residual partitions meeting each unused member of $\mathcal S$ in at most one vertex. For each choice of subset this keeps a fraction $1-o(1)$, by a union bound $O(ha^2 s_{\max}/x)=o(1)$ in A. There is no restriction in S. Put

$$
     v=\frac{R}{(1-p)m},\quad Y=\mathbf{1}_{\mathcal G} e^{vE}
          (\text{number of retained proper partitions}).
$$

By (28) and the subsequent observation,

$$
             \mathbb E Y=(1+o(1)) B_l A\,\Phi(v)^{m-R}. \tag{30}
$$

Here and below the expectation is under the conditioning in A. For two partitions the union of required free pairs has size $2R-C_*$. We use two bounds. On the first overlap region of (13) drop $\mathbf{1}_{\mathcal G}$, and use (28) with $2v$. On the second use $\mathbf{1}_{\mathcal G}e^{2vE}\le e^{v(pm+w_0)}e^{vE}$ and (28) with $v$. Enlarge the nonnegative sums to all partition pairs after writing their bounds in terms of $C_*$. In fact for a pair with $C_*=z$ the edge factors at tilt $iv$ are $(1-p)^{2R-z}\Phi(iv)^{m-2R+z}$. Taking out the value at $z=0$ leaves exactly $e^{(q+\log\Phi(iv))z}$. For $i=2,1$ respectively, the contribution to the second moment divided by the square of (30) is bounded by

$$
 (1+o(1))e^{(2-i)v(pm+w_0)}
 \frac{\Phi(iv)^{m-2R}}{\Phi(v)^{2(m-R)}}
                  \mathbb E_{\rm part} [\mathbf{1}_{\rm region} e^{Q_i C_*}],
 \qquad Q_i=q+\log\Phi(iv). \tag{31}
$$

The partition experiment here is precisely that of (13).

For $i=2$ the log prefactor is

$$
          -2pRv+mp(1-p)v^2+o(1)
                 =-\frac{pR^2}{(1-p)m}+o(1).
$$

In (13) the leading exponent is $pR^2/((1-p)m)+o(1)$ because $e^{Q_2}-1=p/(1-p)+O(pT/n)$ and $pT^3/n=o(1)$. Replacing $x^2/2$ by $m$ costs $O(pT^2(1+ha)/n)=o(1)$ in A and $O(pT^2/n)=o(1)$ in S. The leading factors cancel, giving at most $1+o(1)$.

For $i=1$ the log prefactor is $v(pm+w_0)-m\log\Phi(v)=-D/2+o(D)$. The second estimate of (13) adds $(Q_1-q)R-\log(B_l A)+o(D)=D-\log(B_l A)+o(D)$. By (29) this entire contribution vanishes. Thus $\mathbb E Y^2/(\mathbb E Y)^2\le 1+o(1)$, and Cauchy–Schwarz gives existence with high probability.

The estimates are uniform on the lists retained in A. Taking $\varepsilon$ to zero sufficiently slowly by a diagonal choice proves the boxed assertion in (2). The same existence argument applies with no list in case B whenever the profile in (12) has $\log A\ge (1/2+\varepsilon)D$, since it uses only (13), $R\sim nT/2$ and independent edges in that case.

### Consequences for a smooth density

By the Poisson approximation, $(H-\mu)/\sqrt\mu$ is bounded in probability by Chebyshev's inequality. For every $y>0$ the quantity $\sqrt y\log(1+1/y)$ is bounded. Consequently $\sqrt\mu J=O(\sqrt b)$ and $\sqrt b/D\asymp W_n$. When $W_n\to\infty$, (2) proves the asserted diverging-factor upper bound with center $z_\mu=f+1/2-\mu J/D$. If $\sqrt\mu J/D$ is bounded below by a positive constant, necessarily $\mu\to\infty$ since $J=O(L)$. The centered, standardized Poisson law tends to the standard normal by expanding its characteristic function. When the divisor diverges, (2) gives the stated limit with a minus sign on the standardized count, leaving the normal law unchanged. Convergence of distribution functions to a continuous distribution is uniform, so on this scale an interval of bounded length cannot have limiting mass one, and one of vanishing length has vanishing mass, uniformly in its position.

For $p=c/L$, $1/q=L/c-1/2+O(1/L)$. Put $y_n=T(n,q)+2/q$. This sequence increases to infinity with increments $O(L/n)$ by implicit differentiation of $T$ and $q=-\log(1-c/L)$. We detail how to tune the supply. Fix $0<\theta<1/2$. For each sufficiently large integer $j$, consider the integer range in which $y_n$ passes from $j+\theta-\lambda-1/4$ to $j+\theta-\lambda+1/4$ (use the first crossing of each endpoint). By (4),

$$
             \log\mu_j=(\lambda+y_n-j)L+O(\log L).
$$

Thus $\mu_j/(n^\theta L^{-5/2})$ crosses one upwards in this range. Its log increments are $O(L^2/n)$ there since $\binom{n+1}j/\binom nj=(n+1)/(n+1-j)$ and $|dq/dn|=O(1/(nL^2))$, $j=O(L^2)$. Taking the first crossing inside the range gives $\mu_j\sim n^\theta L^{-5/2}$ along a subsequence. Choose $\theta<\gamma<1/2$. Since $\mu_{j-1}=n^{1+\theta+o(1)}$, $a=j$. The additional condition of C holds whenever $1+\theta>2\lambda$.

For $2<c<4$ take $\theta=\lambda$ and choose $\gamma$ as in A when applicable. Then $\mu\asymp b$, $J\asymp1$ and $\sqrt\mu J/D\asymp W_n$. For $4\le c<8$ take any $2\lambda-1<\theta<1/2$. Here $J\sim(\lambda-\theta)L$, and the normal divisor is of order $n^{\theta/2}L^{-13/4}$. Finally for the narrow subsequence in A take the first $n$ with $y_n\ge j-1/2$. Then $\log\mu_j=(\lambda-1/2+o(1))L$ and $\log\mu_{j-1}=(\lambda+1/2+o(1))L$, again giving $a=j$. Here $H=0$ with high probability and the deterministic interval (2) contains at most two integers eventually. This completes A.

### The transition in Theorem D

Under the first hypothesis of D, pass from any subsequence to a further one on which $qL$ converges to a point of $[0,2]$. If the limit is less than two use S. If it equals two, take C with $\lambda=0$, say $\gamma=\rho=1/4$. Since $1/q=1/p-1/2+O(p)$ and by convexity $1/p\ge L/2-(p-2/L)L^2/4$, the hypothesis gives $W_n\to0$. Then $z_H-z_\mu=o_{\Pr}(1)$, so a deterministic interval $[z_\mu-o(1),z_\mu+1+o(1)]$ suffices, containing at most two integers. This proves the full claim since the maximum probability on two consecutive integers must tend to one by the subsequence criterion.

Now take the smooth family of D with $K\ge17$. Here $1/q=L/2-(K/4)\log L-1/2+o(1)$, $b\asymp L^{K/2-5/2}$, and $W_n\asymp L^{(K-17)/4}$. The same crossing argument as above, now taking $y_n$ from $j-1/4$ to $j+1/4$ and crossing the level $\mu_j=L^{K/2-5/2}$, gives $\mu_j\sim L^{K/2-5/2}$. Indeed (4) gives log expectations $\mp L/4+O(\log L)$ at the endpoints, and the same derivative and increment estimates hold. Thus $a=j$, $\mu\asymp b$, $J\asymp1$ and $\sqrt\mu J/D\asymp W_n$. This proves D for $K>17$.

At equality pass to a further subsequence on which $\sqrt\mu J/D\to\sigma\in(0,\infty)$ and the fractional part of $z_\mu$ tends to $\alpha\in[0,1]$. By the Poisson limit,
$z_H-\lfloor z_\mu\rfloor$ converges to $\alpha+\sigma Z$ for a standard normal $Z$. The probability that $z_H$ lies within $\varepsilon_n$ of an integer tends to zero by tightness and continuity. Off this event (2) forces $\chi=\lceil z_H\rceil$ with high probability. Hence $\chi-\lfloor z_\mu\rfloor$ converges to $\lceil\alpha+\sigma Z\rceil$, which has positive mass at every integer. In particular even the best pair of integers misses a probability bounded away from zero, by considering any three fixed atoms. This completes D.

## 6. A different regime with large subsequence peaks

We now prove B. Use the unrestricted $f$ of Section 2. In this section all comparisons within a block are at fixed $q$. First,

$$
 \Pr\!\left\{|\chi-f(n)|\le
        C_2\frac{n}{T^2 L} e^{-0.3/q}+L^{C_3}\right\}=1-o(1)
                  \tag{32}
$$

for suitable constants, uniformly in a block. For the lower side use the unrestricted coefficient bound and $F_k\asymp TL$. For the upper side raise $k$ above $f$ by the displayed margin, rounding upwards. The mean $t=n/k$ moves by $O(e^{-0.3/q}/L)+o(1)$, so (12) applies. By taking $C_2,C_3$ large, (12) gives $\log A\ge D$. The unconditioned existence argument following (31) now applies. This proves (32). Uniformity here and below means the pointwise error probabilities are uniformly small, with no simultaneous event across all graphs needed.

Use $L_0=\log N$, $T_0=T(N,q)$ and choose

$$
 \eta=\begin{cases}
 1/L_0,&q\le1/(20\log L_0),\\
 (qL_0)^{-1/4},&q>1/(20\log L_0).
 \end{cases}
$$

We have $\eta=o(1)$ and

$$
                    e^{-0.3/q}=o(q L_0\eta^2). \tag{33}
$$

In the first case the left hand side of (33) is at most $L_0^{-6}$, and in the second $qL_0\eta^2\to\infty$.

For the unrestricted root let $g(x)=1/f'(x)$. Formula (8) implies $g(x)=T(x,q)+2/q+O(\log L_0/L_0)$ uniformly. Also

$$
 t'=\frac{t(t-1)}{xD}\asymp\frac1{xq},\qquad
 u'=t'/{\rm Var}_\pi(s)=O(1/x).
$$

Differentiating $g=t+(t-1)/(u-\log x)$ gives $g'=t'(1+O(1/L_0))$, so $0<g'\le C_4/(xq)$ and $g$ increases by $\asymp1/q$ on $[1.2N,1.6N]$. Choose a real $x_0$ there and an integer $a$ with $g(x_0)=a-4\eta$. On

$$
                  I_0=[x_0,x_0+Nq\eta/(2C_4)]
$$

we have $3\eta\le a-g(x)\le4\eta$. Thus

$$
        f'(x)\ge 1/a+c_0\eta/T_0^2
           \quad (x\in I_0) \tag{34}
$$

for an absolute $c_0>0$. Let $\Delta$ bound the right-hand margin of (32) plus two on this interval. Equation (33) gives

$$
                         \Delta=o(|I_0|\eta/T_0^2).
$$

For integer $x\in I_0$ put $b_x=f(x)w_a e^{au}/W(u)$ using the unrestricted sum. Since $a=t+2/q+O(1)$, (8a) gives $b_x\asymp N q^{3/2} e^{-2/q}/L_0$. By (9), which holds by algebra also for this sum, the log ratio of $b_x$ to $\mu_a(x)$ equals $(a-g(x))(u-\log x)+o(1)$. Therefore the minimum $\mu_*$ of the expectations on the integer interval satisfies

$$
 \mu_*\ge c_5 N q^{3/2}e^{-2/q} L_0^{-1}\exp(-C_5\eta L_0),\qquad
               N^{\Omega(1)}\le\mu_*\le N^{1+o(1)}. \tag{35}
$$

The same polynomial lower and upper estimates hold for all the expectations on the interval.

For completeness we prove the comparison used here. In a graph on $x$ vertices plant a uniform independent $a$-set, leaving the other pairs independent. Its density relative to the unplanted graph is $X/\mathbb E X$, for $X$ the number of such sets, by averaging the likelihood over the planted set. Total variation distance is at most $\sqrt{{\rm Var}X}/(2\mathbb E X)$. By (23) and independence at overlaps below two, the variance is at most $(1+o(1))\mathbb E X$. The subgraph off the planted set has law $G(x-a,p)$. A maximal coupling (matching the common probability mass pointwise) therefore gives, except with probability at most $(1+o(1))/(2\sqrt{\mu_*})$,

$$
                 \chi(G(x,p))\le \chi(G(x-a,p))+1.
$$

Take $r=\lfloor\sqrt{\mu_*}/4\rfloor$. Composing $r$ couplings by conditional probability kernels and using a union bound gives $\chi(G(x+ar,p))\le\chi(G(x,p))+r$ with probability above $0.8$ whenever both endpoints are in $I_0$.

For each integer there, choose a shortest closed interval $[s_x,t_x]$ of probability at least $0.9$ with integer endpoints, and intersect it with the location band (32). The intersection still has probability at least $0.89$ for large $N$. Use the endpoints of the intersections in the following inequalities. The coupling and the two mass bounds give $s_{x+ar}\le t_x+r$. If every original width were below $c_0 ar\eta/(2T_0^2)$, each increase in $s$ over a step $ar$ would be at most $r+c_0 ar\eta/(2T_0^2)$. By (34) the function $f-s$ would increase by at least $c_0 ar\eta/(2T_0^2)$ each step. Starting at the first integer and iterating while possible covers at least half the interval since $ar=N^{1/2+o(1)}$ or smaller and $|I_0|=N^{1-o(1)}$. This contradicts $|f-s|\le\Delta$. Thus some width is at least a constant times $r\eta/T_0$, which by (35) proves B. Integer endpoints suffice since $\chi$ is integer valued.

## 7. Scope and dependencies

The count-conditioned argument needs $\gamma<1/2$ for the disjoint list and the Taylor error, and $\rho>2\lambda$ for the small total of large-cell weights. To take $\rho=\gamma$ one needs $c<8/3$. This is the origin of the full-sequence restriction in Theorem A. Theorem B uses a different comparison and requires a common density during its graph-size steps. Neither argument supplies a universal lower bound of the proposed forms. No result here gives the complete width for arbitrary prescribed $p(n)\to0$ with $p\gg n^{-1/2+\delta}$, or decides the limiting atom probabilities when the center in (2) approaches an integer on the scale of its error.

The proof uses elementary counting, Stirling's formula, calculus, standard inequalities and the elementary Poisson normal limit. The product-measure estimates, planting comparison and overlap bounds used here are proved above. The benchmark upper bound is used only for context. Relevant public sources, identified by title, are as follows.

* [Physics Commons PC-14896](https://openrsi.foundation/openrsi-physics/commons/p/PC-014896/) and [On the concentration of the chromatic number of random graphs](https://arxiv.org/abs/2201.00906) give the problem and the benchmark.
* [How does the chromatic number of a random graph vary?](https://arxiv.org/abs/2103.14014), Sections 2.2–2.3, gives the fixed-density comparison framework adapted in Section 6. [Colouring random graphs: Tame colourings](https://arxiv.org/abs/2306.07253) develops profile second moments at fixed density.
* [Sharp Concentration of the Chromatic Number of Random Graphs up to the Lottery Onset](https://hexagonmath.org/2612.08071v1) reports a two-point result below $(2-\varepsilon)/\log n$ and moment obstructions above the transition. The distinction relevant here is that a large count variance alone does not imply a lower bound on the concentration width of $\chi$.
* [The Zigzag Conjecture for the chromatic number of G(n,1/2)](https://hexagonmath.org/2612.04864v1) and [Anti-Concentration of the Chromatic Number of a Dense Random Graph](https://hexagonmath.org/2611.00582v1) concern fixed density. The recent manuscripts are context only. No unverified result from them is assumed.

The companion finite verifier tests combinatorial and algebraic steps, including negative controls. The limiting arguments and uniform error estimates are mathematical claims for expert review.
