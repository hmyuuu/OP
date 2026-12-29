# Large even moments and nonzero atoms of sign determinants

**PC-14430 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statements

Write $D=\det M_n$ for independent uniform signs, $Y=\log(|D|/\sqrt{n!})$ with $\log 0=-\infty$, and $L=\log n$. All logs are natural. The [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-014430/) asks for an upper bound $n^{-(1/2-\varepsilon)n}$ on **every** nonzero atom for large $n$. This is the uniform version of [Conjecture 6.8](https://arxiv.org/pdf/2005.02797#page=10).

**Theorem 1 (upper range of the conjecture).** Put
$$
 b_*=\tfrac14-\tfrac12\log 2.
$$
For all sufficiently large $n$ and all real $d$ with
$$
 |d|\ \ge\ \sqrt{n!}\exp\{\sqrt n\,(\tfrac12 L+b_*)\},
$$
we have
$$
 \Pr(D=d)\ \le\ n^{-n/2}\exp(-c n/L)
 \tag{1}
$$
where $c>0$ is absolute. More precisely, for each fixed real $b$, setting $a=b+\log 2$,
$$
 \log\Pr\{Y\ge\sqrt n\,(\tfrac12 L+b)\}
 =-n\left[\tfrac12 L+2b+\log 2-\tfrac12
             +\frac{2a^2}{L}+O_b(L^{-2})\right].
 \tag{2}
$$
In particular $b_*$ is sharp among fixed shifts for bounding the **total** tail by $n^{-n/2}$. This does not imply a transition for individual atoms. For fixed $u>0$ the log tail at $Y\ge u\sqrt n\,L$ is $-(2u^2+o(1))nL$. Thus the covered range includes attainable targets. Divisibility alone gives zero probability at any fixed nonzero $d$ eventually, since subtracting the first row from the others gives $2^{n-1}\mid D$.

**Theorem 2 (nonzero atoms and conditioning).** For every $\gamma>0$,
$$
 \sup_{d\ne0}\Pr(D=d)\le C_\gamma n^{1+\gamma}2^{-n}.
 \tag{3}
$$
For every fixed $v>0$,
$$
 \sup_{d\in\mathbb R}\Pr(D=d\mid Y\ge v\sqrt{n L})\le 2^{-n+o(n)}.
 \tag{4}
$$
In particular at and above this threshold each atom has mass at most
$\exp[-(2v^2+\log 2+o(1))n]$. The conditioning event itself has mass $\exp[-(2v^2+o(1))n]$. Even on such a rare tail one needs at least $2^{n-o(n)}$ determinant values to carry a fixed positive fraction of its mass.

More generally for each constant $C>0$, uniformly over integers $1\le k\le C\sqrt{n/L}$, the measure with density $|D|^{2k}/\mathbb E|D|^{2k}$ also has maximum determinant atom at most $2^{-n+o(n)}$.

The [determinant remark after Theorem 1.1 of arXiv:2509.22577](https://arxiv.org/pdf/2509.22577#page=2) gives exponential decay and notes the portability of earlier methods to general targets. For comparison the zero atom is $(2+o(1))n^2 2^{-n}$ by [arXiv:2609.39463v2, Theorem 1.1](https://arxiv.org/abs/2609.39463v2). We use **Lemma 5.3 of that preprint** in Sections 6–8 to get an estimate with an arbitrarily small exponential error for nonzero atoms localized to events. The singularity asymptotic alone would give no such localization. Sections 2–5, including Theorem 1, are independent of that input.

**Theorem 3 (moment and deviation estimates).** For any fixed $B>0$, uniformly over integers $n^{1/4}\le k\le n^{3/4}$,
$$
 \log\frac{\mathbb E |D|^{2k}}
 {\prod_{r=1}^n\prod_{j=0}^{k-1}(r+2j)}
 =-k(k-1)+O_B(k^2 L^{-B}).
 \tag{5}
$$
The denominator is the Gaussian moment. The negative correction in (5) matters at order $n$ for $k\asymp\sqrt n$. For real $n^{1/3}\le t\le n^{2/3}$, put
$$
 x(t)=t\log(n/(2t)),\qquad
 I(t)=t^2\big(\log(n/(2t))-\tfrac12\big).
$$
Then
$$
 \log\Pr\{Y\ge x(t)\}=-I(t)+O_B(t^2 L^{-B}).
 \tag{6}
$$
Fixed low moments have been studied by permutation expansions, for example [arXiv:2206.11356](https://arxiv.org/abs/2206.11356) and [arXiv:2507.03651](https://arxiv.org/abs/2507.03651). Here the order grows with the dimension. The main steps are a comparison using repeated indices in one projected row and a column deletion inequality controlling the accumulated error under a changing probability measure.

## 2. Projected rows and a column deletion inequality

For an $m$ by $n$ sign matrix $A$, $0\le m\le n$, write $V(A)^2=\det(AA^\top)$ and use the empty determinant 1. Set
$$
 Z(n,m)=\mathbb E V(A)^{2k},\quad
 g(r)=\prod_{j=0}^{k-1}(r+2j),\quad
 G(n,m)=\prod_{r=n-m+1}^n g(r),\quad
 F(n,m)=\log(G(n,m)/Z(n,m)).
$$
Here $k$ stays fixed in all dimension changes. Sign matrices of full row rank exist since the cube spans the space. Let $\mathbb E_*$ denote expectation with density $V^{2k}/Z(n,m)$ at the indicated dimensions. On this measure $P=I-A^\top(AA^\top)^{-1}A$ is the orthogonal projection of rank $r=n-m$ onto the kernel, with
$p_i=P_{ii}$ and $S(P)=\sum_i p_i^2$.

For $r\ge1$ and an independent sign vector $\xi$ define
$$
 R(P)=\mathbb E_\xi(\xi^\top P\xi)^k/g(r).
$$
Gram–Schmidt gives
$$
 F(n,m+1)-F(n,m)=-\log \mathbb E_* R(P).
 \tag{7}
$$
Rank-deficient prefixes contribute zero. A standard normal vector in place of $\xi$ gives a chi-square variable with $r$ degrees of freedom, explaining $g$ and $G$.

**Deletion bound.** For $1\le s\le r$, $k\ge2$,
$$
 \mathbb E_* S(P)\le 2s+\frac{(r+2k)^2}{n}
 \exp\left(\frac{2[F(n,m)-F(n-s,m)]}{sk}\right).
 \tag{8}
$$

Indeed for any $s$-set $J$ the determinant identity for a low-rank update gives
$V(A_{\bar J})^2=V(A)^2\det P_{JJ}$, where the subscript on $A$ retains columns. Hence
$$
 \mathbb E_*(\det P_{JJ})^k=Z(n-s,m)/Z(n,m).
$$
The identity after taking expectations includes deficient matrices since deleting columns cannot increase rank.

To sum over ordered distinct columns, pivot successively on positive diagonal entries of $P$. Pivot $i$ changes it to $P'=P-Pe_ie_i^\top P/p_i$, a projection of rank one less with row and column $i$ zero. Its diagonal decreases by a total of 1 and lies in $[0,1]$, so $S(P')\ge S(P)-2$. The pivot product equals the principal determinant by Schur complementation. Branches hitting a zero pivot have zero determinant by positive semidefiniteness. At every depth below $s$ the sum of $k$th powers of available pivots is at least
$n^{1-k/2}(S(P)-2s)_+^{k/2}$ by the power mean inequality ($k\ge2$ throughout this argument). Multiplying down the tree and applying Jensen gives
$$
 n^{s(1-k/2)}(\mathbb E_*S(P)-2s)_+^{sk/2}
 \le (n)_{\underline s}\frac{Z(n-s,m)}{Z(n,m)}.
$$
Here $(u)_{\underline s}$ denotes a falling factorial. Use $(n)_{\underline s}\le n^s$ and
$$
 \frac{G(n-s,m)}{G(n,m)}
 =\prod_{j=0}^{k-1}\frac{(r+2j)_{\underline s}}{(n+2j)_{\underline s}}
 \le ((r+2k)/n)^{sk}
$$
to obtain (8). We only use (8) for $k\ge2$.

## 3. One row, uniformly over its projection

Let $\theta$ be uniform on the unit sphere of the range of $P$ and put $q_i=\theta_i^2$. Draw $j$ independent indices with probabilities $q_i$ and let $c_i$ be their counts. With $(-1)!!=1$, set
$$
 W(c)=\prod_i ((2c_i-1)!!)^{-1},\qquad R_j(q)=\mathbb E W(c).
$$
Then
$$
 R(P)=\mathbb E_\theta R_k(q),\qquad
 \mathbb E_\theta\sum_i q_i^2=\frac{3S(P)}{r(r+2)}.
 \tag{9}
$$
For the first identity, expand the $2k$th moment of $\theta\cdot\xi$ and divide by $(2k-1)!!$. Only even multiplicities $2c_i$ survive and their normalized coefficients are $k!W(c)/\prod_i c_i!$. On averaging over the direction, the $2k$th spherical moment of the first coordinate is $(2k-1)!!/g(r)$ by Gaussian radial decomposition. The second identity uses the same formula for fourth moments and $\|Pe_i\|^2=p_i$.

Thus $0<R(P)\le1$, making $F$ nonnegative and nondecreasing in $m$. Since $2h-1\le 3^{h-1}$ for integers $h\ge1$, $-\log W(c)\le\log(3)\sum_i\binom{c_i}{2}$. Jensen first in the indices and then in the direction gives
$$
 -\log R(P)\le 3\log(3)\binom{k}{2}\frac{S(P)}{r(r+2)}.
 \tag{10}
$$

We need the exact leading constant when $r$ is large. Take any fixed $A_0\ge 2$, $H=(\log n)^{A_0}$. Uniformly for $n^{1/5}\le k\le n^{4/5}$ and $r\ge n/H$ we claim
$$
 (1-O(H^{-1}))\frac{k(k-1)}n
 \ \le\ -\log R(P)\ \le\
 (1+O(H^{-1}))\,k(k-1)\frac{S(P)}{r(r+2)} .
 \tag{11}
$$
No randomness of $P$ is required.

### 3.1. Weighted draws

Let $\mu_j$ denote the index law reweighted by $W/R_j$. Write $b_j=1-R_{j+1}/R_j$. Inserting one index gives
$$
 b_j=\mathbb E_{\mu_j}\sum_i q_i\frac{2c_i}{2c_i+1}.
 \tag{12}
$$
Suppose the largest $k$ entries of $q$ sum to at most $1/H$. Then $0\le b_j\le 1/H$ for $0\le j<k$. Removing a marked draw gives, for $1\le j<k$,
$$
 \mathbb E_{\mu_j} c_i
 = j q_i (R_{j-1}/R_j)\mathbb E_{\mu_{j-1}}(2c_i+1)^{-1}
 \le j q_i/(1-1/H).
$$
Likewise $\mu_j(c_i=1)= j q_i (R_{j-1}/R_j)\mu_{j-1}(c_i=0)\ge j q_i(1-2j q_i)$, using $H\ge2$. In particular
$$
 b_j\le \frac{2j}{3(1-1/H)}\sum_i q_i^2,\qquad
 b_j\ge \frac{2j}{3}\sum_{q_i\le4H^2/r} q_i^2(1-2j q_i).
 \tag{13}
$$

### 3.2. Direction estimates

The top-$k$ mass condition fails with probability at most $\exp(-c n/H^2)$ for large $n$. Indeed write $\theta=Ug/\|g\|$ where $U$ has $r$ orthonormal columns spanning the range and $g$ is standard Gaussian in $\mathbb R^r$. The squared denominator is at least $r/2$ except with probability $\exp(-c r)$. For each set of $k$ coordinates the numerator on that set has squared norm dominated by $\chi^2_k$ since the restricted operator has norm at most 1 and rank at most $k$. The exponential moment at $1/4$ and a union bound cost at most $n^k2^{k/2}\exp(-r/(8H))$.

We next show that except with probability $\exp(-c n/H^{12})$,
$$
 \sum_{q_i\le4H^2/r} q_i^2\ \ge\ (3-O(H^{-1}))/n.
 \tag{14}
$$
Use $f(\theta)=\sum_i\theta_i^4\psi(|\theta_i|\sqrt r/H)$ with $\psi$ equal to 1 up to 1, linear down to 0 at 2 and zero thereafter. Each summand has Lipschitz constant at most $C H^3 r^{-3/2}$, so the Euclidean Lipschitz constant of $f$ is at most $C H^{9/2}/n$. Each coordinate has probability at most $C\exp(-cH^2)$ to exceed $H/\sqrt r$ in modulus by the Gaussian representation. Its eighth moment is $O(r^{-4})$ by the spherical formula. Hence the loss in mean from truncating is at most $C n r^{-2}\exp(-cH^2)$. By (9) and $S(P)\ge r^2/n$ the mean is at least $(3-O(H^{-1}))/n$. The standard sphere concentration inequality for a function of Lipschitz constant $K$, with two-sided bound $C\exp(-cr u^2/K^2)$ about its mean at distance $u$, gives (14) with $u=1/(nH)$. This form also follows by applying Gaussian concentration to a Lipschitz extension of $g\mapsto f(Ug/\|g\|)$ from $\|g\|\ge\sqrt{r/2}$, clipping to the range of $f$ and using the chi-square lower tail.

### 3.3. Conclusion of the comparison

On the top-mass event, sum $-\log(1-b_j)\le b_j/(1-1/H)$ using the first inequality of (13). Outside it use $-\log R_k(q)\le\log(3)\binom{k}{2}$ from the pair bound. Take expectations, apply Jensen and (9), and absorb the exponentially small error using $S(P)\ge r^2/n$. This proves the upper bound in (11).

On the intersection of the two good events use $-\log(1-b_j)\ge b_j$, (14), and $kH^2/r=o(1/H)$ in the second inequality of (13). This gives $R_k(q)\le\exp[-(1-O(1/H))k(k-1)/n]$. The exceptional probability is negligible even relative to this exponential times $k(k-1)/(nH)$ since $k\le n^{4/5}$. Averaging proves the lower bound in (11).

## 4. Accumulating the moment correction

We first work for $n^{1/5}\le k\le n^{4/5}$, with $H=L^{A_0}$ as before. Uniformly up to $m=n-\lceil n/H\rceil$,
$$
 F(n,m)=\frac{m}{n}k(k-1)(1+O(1/H)).
 \tag{15}
$$
The lower estimate follows by summing the lower bound in (11) via (7). For the upper estimate, suppose $F(n,m)\le 2k^2$, true initially. Choose $s=\lceil Hk\rceil$ in (8). Since $F(n-s,m)\ge0$, the exponential there is at most $\exp(4/H)$. Also $ns/r^2=O(H^3 k/n)=o(1/H)$ and $k/r=o(1/H)$. Thus
$\mathbb E_* S(P)\le(1+O(1/H))r^2/n$.
Jensen in (7) and (11) give an increment at most $(1+O(1/H))k(k-1)/n$. The sum of these bounds over at most $n$ increments is below $2k^2$ for large $n$, closing the induction.

Now restrict $k$ to $[n^{1/4},n^{3/4}]$. At $r_0=\lceil n/H\rceil$ the accumulated loss is $k(k-1)+O(k^2/H)$. We give the details for the remaining ranks because the point probability threshold in (2) requires errors much smaller than $k^2$.

**Down to $R=\lceil n^{9/10}\rceil$.** Use $s=k$ in (8) while $F(n,m)\le2k^2$. Then $\mathbb E_*S(P)\le 2k+e^4(r+2k)^2/n$. By Jensen in (7) and (10) the sum of increments for $R<r\le r_0$ is at most
$$
 C k^2\sum_{r=R+1}^{r_0}(k/r^2+1/n)
 =O(k^2/H).
$$
This bound applies to any initial part of the sum and ensures that $2k^2$ is never exceeded.

**Down to $k$.** Fix $C_0$ so that at $R$ the loss is at most $k(k-1)+C_0 k^2/H$. Set
$$
 s=\left\lceil\frac{k}{H\sqrt L}\right\rceil .
$$
For $2s\le r\le R$, $m=n-r$, we have
$$
 F(n-s,m)\ge k(k-1)-C_1 k^2/H.
 \tag{16}
$$
Indeed $k$ is in the wider range of (15) at dimension $n-s$, and $m\le n-s$. Apply (15) at the last prefix covered there and use monotonicity afterwards, since $R=o(n/H)$. While
$$
 F(n,m)\le k(k-1)+(C_0+1) k^2/H,
 \tag{17}
$$
(8) now gives $\mathbb E_*S(P)\le 2s+\exp(C\sqrt L)(r+2k)^2/n$. This comparison with the **deleted sign matrix** is what keeps the exponential factor subpolynomial. Using (10), the total cost for $k< r\le R$ is at most
$$
 C k^2(s/k+\exp(C\sqrt L)R/n)=o(k^2/H).
$$

**Between $2s$ and $k$.** Here a cost of order $k^2s/r^2$ per row would be too large. Instead, pivot away large diagonal entries. Under (17) the probability in the weighted measure that some $s$-set satisfies $\det P_{JJ}\ge n^{-s/10}$ is at most
$$
 n^s n^{sk/10}\exp(C k^2/H)((r+2k)/n)^{sk}
 \le \exp(-cskL).
 \tag{18}
$$
This uses the deletion identity, (16), $r+2k\le 3n^{3/4}$ and $skL\ge (k^2/H)\sqrt L$. Outside this event, successively pivoting on any diagonal entry at least $n^{-1/10}$ stops after $h<s$ steps. The remaining projection $Q\preceq P$ has rank $r-h$ and $S(Q)\le n^{-1/10}(r-h)$. By (10) and the pointwise ordering of the quadratic forms,
$$
 -\log R(P)
 \le\log\frac{g(r)}{g(r-h)}-\log R(Q)
 \le 2sk/r+C k^2 n^{-1/10}/r .
$$
For the first term use $\log(r/(r-h))\le2h/r$ in every factor. Restricting the expectation in (7) to these good projections adds at most $2\exp(-cskL)$ per row. Summing gives
$$
 O\big((sk+k^2 n^{-1/10})(1+\log(k/s))\big)=o(k^2/H).
$$
Together the last two ranges have cost less than the spare $k^2/H$ in (17) for all large $n$. A first crossing is impossible since each bound holds for every partial sum up to and including the increment that would cross.

**Final ranks.** For $1\le r<2s$, Jensen gives $\mathbb E_\xi(\xi^\top P\xi)^k\ge r^k$. The remaining loss is at most
$$
 k\sum_{r<2s}\log(1+2k/r)=O(ks(1+\log(k/s)))=o(k^2/H)
$$
by the factorial bound $j!\ge(j/e)^j$. Combining the upper bounds with monotonicity and (15) proves (5), taking $A_0\ge\max(2,B)$. The proof also gives the same error and correction for $m=n-1$.

## 5. From moments to tails

Write $\Lambda(k)=\log\mathbb E e^{2kY}$. Exactly,
$$
 G(n,n)/(n!)^k=\prod_{j=0}^{k-1}\binom{n+2j}{2j}.
 \tag{19}
$$
The log of the product is $k^2(\log(n/(2k))+3/2)+O(kL+k^3/n)$. Indeed the log of each factor with $j>0$ is $2j(\log(n/(2j))+1)+O(\log(2j+1)+j^2/n)$ by the factorial estimate with logarithmic remainder. Integrate the increasing main summand from 0 to $k$ at a cost $O(kL)$. Thus (5) gives, for every fixed $B>0$ in its range of integers,
$$
 \Lambda(k)=f(k)+O_B(k^2 L^{-B}),\qquad
 f(t)=t^2(\log(n/(2t))+1/2).
 \tag{20}
$$
We have $f'=2x$, $f''=2(\log(n/(2t))-1)$ and $2tx(t)-f(t)=I(t)$.

For $t$ in (6), exponential Markov at the nearest integer costs $O(L)$ in the exponent by Taylor's theorem, giving the upper bound. For the lower bound fix $B$, take $h=\lceil t/L^{B+3}\rceil$, $j=\lceil t\rceil+2h$ and change measure by the density $\exp(2jY-\Lambda(j))$. On $[t,j+h]$ we have $L/4\le x'\le L$ for all large $n$. Under the changed measure the event
$$
 x(t)\le Y\le x(t)+5hL
$$
has probability at least $1-2\exp(-c h^2 L)$. In fact the lower failure probability has log at most
$\Lambda(j-h)-\Lambda(j)+2hx(t)$, and the upper has log at most
$\Lambda(j+h)-\Lambda(j)-2h(x(t)+5hL)$.
Use (20) with exponent $2B+10$ to incur $o(h^2 L)$ errors, and integrate $f'=2x$ on each interval. For the first, $j-h\ge t+h$, and for the second, $j+h\le t+4h$. Reversing the density on the displayed event gives a log lower bound
$$
 \Lambda(j)-2j(x(t)+5hL)-\log 2
 \ge -I(t)-O_B(t h L).
$$
This proves (6) since $t h L=O_B(t^2/L^B)$. There is no assumption on gaps in the determinant support.

To get (2), solve $x(t)=\sqrt n(L/2+b)$ locally near $t_0=\sqrt n$, using strict increase. For $y=\sqrt n(L/2+b)$ the function $2ty-f(t)$ is maximized locally at this $t$. At $t_0$ it equals $n(L/2+2b+\log 2-1/2)$, has derivative $2\sqrt n\,a$ and second derivative $-L+O(1)$. The maximizer is $t=t_0+2\sqrt n\,a/L+O_b(\sqrt n/L^2)$ by the mean value theorem, with third derivative of the objective $2/t$. Taylor expansion increases the value by $2na^2/L+O_b(n/L^2)$. Apply (6) with $B=3$. At $b=b_*$ we have $a=1/4+(\log 2)/2>0$, proving (1). For $x(t)=u\sqrt n\,L$ we have $t\sim2u\sqrt n$, giving the other stated tail. For $x(t)=v\sqrt{nL}$ we have $t\sim2v\sqrt{n/L}$, giving
$$
 \Pr(Y\ge v\sqrt{nL})=\exp[-(2v^2+o(1))n].
 \tag{21}
$$
Consequently for **any** sequence $y_n/\sqrt{nL}\to+\infty$ we have $\Pr(Y\ge y_n)=\exp(-\omega(n))$ in the upper-bound sense. To obtain a prescribed exponential rate, first choose $v$ with $2v^2$ larger than that rate and then use monotonicity for all sufficiently large $n$. No uniformity of (21) in $v$ is needed.

The leading upper bound alone could be obtained by Gaussian comparison $R(P)\le1$. The matching lower bound and the location of the transition through order $n/L$ require the sign correction.

### An explicit finite range

For every $n\ge64$,
$$
 \Pr\{|D|\ge\sqrt{n!}(2\sqrt n)^{\sqrt n}\}
 \le n^{-n/2}\exp(-n/5).
 \tag{21a}
$$
Indeed put $w=\sqrt n$, $k=\lfloor w\rfloor$, $h=k/w\in[8/9,1]$. By $Z\le G$ and (19), $\Lambda(k)$ is at most
$$
 \int_0^k 2x(1+\log((n+2k)/(2x)))\,dx
 =k^2(3/2+\log((n+2k)/(2k))).
$$
Use $\binom Nj\le(eN/j)^j$ for $j>0$ and the increasing integrand with value 0 at 0. Exponential Markov gives, after dividing the log probability by $n$ and adding $\log w$, an upper bound
$$
 (1-h)^2\log w+h^2(3/2+\log(1/(2h)+1/w))-2h\log 2
 \le \frac{\log 8}{64}+h^2(3/2+\log(11/16))-2h\log 2 .
$$
Here $\log(w)/w^2$ decreases for $w\ge8$. The right side is convex in $h$ and below $-1/5$ at both endpoints. For example $0.693147<\log 2<0.693148$ and $-0.375<\log(11/16)<-0.374$ suffice. They follow by summing $2\sum_{j=0}^{17}z^{2j+1}/(2j+1)$ for $z=(x-1)/(x+1)$ and bounding the absolute remainder by $2|z|^{37}/(37(1-z^2))$. The threshold is exceeded, for instance at $n=256$ by the sign matrix formed by eight tensor factors of the order-two Hadamard matrix. Its determinant modulus is $256^{128}$.

## 6. Concentration of a row normal after deleting exceptional coordinates

Write $\mathcal L(z,u)=\sup_a\Pr(|\langle z,\xi\rangle-a|\le u)$ for independent signs of the required dimension. A unit vector in dimension $p$ is compressible if its Euclidean distance to vectors supported on at most $\delta p$ coordinates is at most $\nu$, and incompressible otherwise.

**Lemma 4.** Fix $A_1>0$ and $\gamma>0$. For all sufficiently large $n$ and an $(n-1)$ by $n$ independent sign matrix $B$, except on a set of probability at most $e^{-A_1 n}$, every nonzero $z\in\ker B$ satisfies one of
$$
 |\operatorname{supp} z|\le b,\qquad
 \mathcal L(z,0)\le C n^{1+\gamma}2^{-n},
 \tag{22}
$$
with $b,C$ depending only on $A_1,\gamma$.

We prove this with large fixed constants. Let $M>A_1+10$. Throughout we may exclude $\|B\|>K\sqrt n$ at probability at most $e^{-2Mn}$ by choosing $K$ large enough. Indeed $1/4$-nets on both unit spheres have cardinalities at most $9^n$ each, and each fixed bilinear form has tail at most $2\exp(-u^2/2)$ by the sign moment generating function. The norm is at most twice the maximum over the two nets. Write $\mathcal G$ for this norm bound.

For a fixed set $J$ of bounded size $s$, expose those columns. Put $W=\operatorname{span}(B_J)$, $p=n-s$, $B'=B_{\bar J}$. Every nonzero restriction $z_{\bar J}$ of a kernel vector gives a unit vector $x=z_{\bar J}/\|z_{\bar J}\|$ with $B'x\in W$. We will make statements uniform over all $J$ up to a fixed size, by polynomial union bounds. Conditionally $B'$ still has iid signs. All conditional estimates involving $\mathcal G$ bound the joint event with $\mathcal G$, without conditioning on it.

### 6.1. Incompressible restrictions

Here we use [arXiv:2609.39463v2, Lemma 5.3, equations (5.2), (5.3), (5.5)](https://arxiv.org/pdf/2609.39463v2#page=40) with alphabet $\{-1,1\}$. We specify the input so the strength of the exceptional probability is clear. For fixed $0<\delta\le 1/4$, $0<\nu\le1/2$, there are constants $L_0,C_0$ independent of $U\ge1$ and $D_0>1$. For large enough $p$ depending also on $U,D_0$, define
$$
 \tau(x)=\sup\{0<u\le1:\mathcal L(x,u)>L_0 u\}.
$$
For incompressible $x$, $0<\tau(x)\le\nu/\sqrt p$, and $\mathcal L(x,u)\le L_0 u$ for $u\ge\tau(x)$. When $0<T\le\nu/4$ and $N=\lfloor\nu/T\rfloor-1$ is between 1 and $2^p(p+1)^{-D_0}$, the vectors with $T/2<\tau(x)\le T$ admit integer approximants $y$ satisfying
$$
 \|y-\sqrt p\, x/\tau(x)\|_\infty\le1
$$
from a common set of size at most $e^{-Up}(C_0 N)^p$.

Take $D_0=1+\gamma$ and $t_p=(p+1)^{D_0}2^{-p}$. Use $T=2^\ell t_p$ from $\ell=1$ through the first scale reaching $\nu/\sqrt p$. The hypotheses on $N,T$ hold for large $p$. For each nonempty cell of vectors sharing an approximant choose a deterministic **original unit vector** $x_0$ in that cell. Both $x$ and $x_0$ are within $2T$ of $y/\|y\|$ by normalization, hence within $4T$ of each other. This choice retains concentration estimates for arbitrary translated intervals, needed for $W$.

If $B'x\in W$ on $\mathcal G$, then $B'x_0$ lies within $4KT\sqrt n$ of the radius $K\sqrt n$ ball of $W$. Net this ball at mesh $KT\sqrt n$ with at most $(3/T)^s$ points. For a fixed such point $w$, the event $\|B'x_0-w\|\le5KT\sqrt n$ has probability at most $(C_K T)^{n-1}$, where constants may also depend on $L_0$. In detail each coordinate difference $Z$ has $\Pr(|Z|\le uT)\le L_0 T\max(1,u)$ for $u\ge0$, so $\mathbb E\exp(-Z^2/T^2)\le C L_0 T$ by integration. Independence and the exponential Markov bound give the claim.

The per-scale union bound is therefore
$$
 e^{-Up}(C_0/T)^p(3/T)^s(C_K T)^{n-1}
 \le e^{-Up+C'n}T^{-1}.
$$
Since $p+s=n$, the loss is just one inverse power of $T$, even with the exposed columns. The sum of those inverse powers is at most $2^p$. Choosing $U$ sufficiently large gives probability at most $e^{-2Mn}$ for any such incompressible restriction with $\tau(x)>t_p$. Otherwise
$$
 \mathcal L(z,0)\le\mathcal L(x,0)\le L_0 t_p
$$
by conditioning on the signs on $J$. This gives (22) when $s$ is bounded.

### 6.2. Compressible restrictions

We give two estimates with different constants. First there is an absolute $c_0>0$ such that for a fixed bounded set $I$ disjoint from $J$, conditionally on $B_J$,
$$
 \Pr\big\{\|B_I\|\le K\sqrt n,\ 
  \exists u\in S^{|I|-1}:\operatorname{dist}(B_Iu,W)\le\sqrt n/64\big\}
 \le e^{-c_0 n}
 \tag{23}
$$
for all large $n$. Take a $1/(64K)$-net of the sphere and a $\sqrt n/64$-net of the radius $K\sqrt n$ ball of $W$. The sizes are bounded in $n$. For any fixed net pair $u_0,w$ the required distance is at most $3\sqrt n/64$. At each coordinate the difference $Z=\langle \xi,u_0\rangle-w_i$ has second moment $1+w_i^2$ and fourth moment at most $3(1+w_i^2)^2$ by expansion. Paley–Zygmund gives $\Pr(|Z|\ge1/2)\ge3/16$. The proposed distance allows fewer than $n/64$ such coordinates since $4(3/64)^2<1/64$. The independent indicators have this lower tail with exponentially small probability by Hoeffding, uniformly in $w$. The fixed nets can be absorbed in the exponent, giving (23). This event uses only $B_I$ and $B_J$.

Set $\eta=1/(256K)$, increasing $K$ to at least 1. Our second estimate is that we can fix an integer $q$ and choose $\delta,\nu$ for Section 6.1 such that, except with probability $e^{-2Mn}$ on $\mathcal G$, **every** compressible $x$ with $B'x\in W$ is within $\eta$ of a vector on at most $q$ coordinates. The estimate holds for any fixed bounded $J$ and is uniform in its exposed values.

To see this, choose a small constant $\lambda>0$ depending on $M,K,\eta$. Choose $q$ so large that $1/\sqrt q\le\lambda$, take $\nu\le\min(\eta/8,\lambda/(8K))$, and then choose $\delta$ small. A compressible $x$ still farther than $\eta$ from $q$-sparse vectors can be covered by a unit vector $u$ on at most $\delta p$ coordinates within $3\nu$, by normalizing a truncation and taking a $\nu$-net. There are at most $e^n$ choices when $\delta$ is small, by the support count $\sum_{j\le\delta p}\binom pj(1+2/\nu)^j$. Outside the largest $q$ coordinates of $u$ the norm is at least $\eta/2$ and the maximum modulus is at most $1/\sqrt q$. Conditional on the other signs, the Berry–Esseen inequality for the tail sum gives
$$
 \mathcal L(u,2\lambda)\le C(\lambda+1/\sqrt q)/\eta .
$$
Indeed the sum of third absolute moments is at most $1/\sqrt q$ times the tail variance, and the comparison normal has density bounded by $C/\eta$.

Net the radius $K\sqrt n$ ball of $W$ at mesh $\lambda\sqrt n/2$, costing a constant for bounded $s$. On $\mathcal G$ a pair $u,w$ then satisfies $\|B'u-w\|\le\lambda\sqrt n$. At least half of the $n-1$ coordinates must have modulus of the difference at most $2\lambda$. The probability per pair is at most $2^{n-1}(2C\lambda/\eta)^{(n-1)/2}$. Taking $\lambda$ sufficiently small before fixing $q,\nu,\delta$ proves the second estimate, including the nets.

### 6.3. Iteration

Fix an integer $l$ with $c_0 l>2M$ and consider all $J$ of size at most $lq$. The two exceptional bounds $e^{-2Mn}$ from Sections 6.1 and 6.2 can be summed over these polynomially many choices. For a given $z$ start with $J$ empty and stop if the restriction vanishes or is incompressible. In the compressible case the second estimate gives a nonempty set $I$ of at most $q$ remaining coordinates on which the normalized truncation is within $2\eta$ of $x$. On $\mathcal G$ this implies the event in (23) since $2K\eta<1/64$. Adjoin $I$ to $J$ and repeat.

For a prescribed sequence of $l$ disjoint sets the probability of all the events (23) is at most $e^{-c_0\,l\,n}$ by successive conditioning. There are at most polynomially many such sequences. This handles adaptive choices without ever conditioning on a chosen kernel vector. Except with probability $e^{-A_1 n}$ including the norm and net failures, the process stops before $l$ steps for every $z$. A vanishing restriction gives support at most $b=lq$, and an incompressible one gives (22), since $2^{n-p}\le2^b$. This proves Lemma 4.

## 7. Using several row deletions

Fix $A_2>0$ and $\gamma>0$. We claim there exist a constant integer $a$ and $C$ such that for all sufficiently large $n$, any events $E_i$ measurable off row $i$ ($1\le i\le a$), and any $d\ne0$,
$$
 \Pr\{D=d,\ \bigcap_{i=1}^a E_i\}
 \le C n^{1+\gamma}2^{-n}\sum_{i=1}^a\Pr(E_i)+e^{-A_2n}.
 \tag{24}
$$
Apply Lemma 4 with $A_1=A_2+2$ to the matrices $B_i$ obtained by deleting row $i$. On $D\ne0$ these matrices have full row rank and the cofactor vectors $z_i$ are nonzero kernel vectors. The identity $M_n z_i=D e_i$ shows that they are independent in the linear algebra sense.

Choose $a$ with $a\log 2>A_2+2$. The probability of $D\ne0$ and all these $a$ vectors having support at most $b$ is at most
$$
 n^{O_{a,b}(1)} 2^{-a(n-a)} .
$$
Indeed there are polynomially many possible lines for each such normal. On support of size $j$ the restricted $B_i$ has kernel dimension exactly 1, so $j-1$ sign rows on these coordinates determine the line. For any fixed independent choices of lines the last $n-a$ rows lie in a fixed codimension-$a$ subspace, which contains at most $2^{n-a}$ sign vectors by solving for pivot coordinates. Use independence of these rows before any conditioning. This step uses the nonzero target essentially.

Outside the exceptions at least one $i$ has $\mathcal L(z_i,0)\le C n^{1+\gamma}2^{-n}$. For each $i$ this condition and $E_i$ are measurable off row $i$. Conditional on the other rows, $D$ is the dot product of row $i$ with $z_i$. Summing the bounds proves (24), absorbing the exceptions for large $n$. Taking all $E_i$ certain and $A_2>\log 2$ gives (3), with a constant adjustment for small $n$.

## 8. Rare tails and power weights

For (4), take $y=v\sqrt{nL}$ and $E_i=\{\sqrt n V(B_i)\ge\sqrt{n!}\exp y\}$. These contain $\{Y\ge y\}$ since the last height is at most $\sqrt n$. For $k$ the nearest integer to $2v\sqrt{n/L}$, (19) and $Z\le G$ give
$$
 \log\Pr(E_i)\le kL-2ky+\log(G(n,n)/(n!)^k)
 \le -(2v^2+o(1))n.
$$
Here $G(n,n-1)\le G(n,n)$, and in (19) the leading log is $k^2(L/2+o(L))$. Apply (24) at every eligible target with $A_2>2v^2+\log 2+1$ and divide by (21).

For completeness let $\mathbb P_k$ denote the power-weighted law in Theorem 2. Let $\mathcal B$ be the exceptions used in the proof of (24), restricted to $D\ne0$. Their ordinary probability is at most $e^{-A_2n}$. Jensen and the second moment $\mathbb E D^2=n!$ (expand in permutations) give $Z(n,n)\ge(n!)^k$. By Cauchy–Schwarz and (19) with $2k$ in place of $k$,
$$
 \mathbb P_k(\mathcal B)
 \le e^{-A_2n/2}
 \left(\prod_{j=0}^{2k-1}\binom{n+2j}{2j}\right)^{1/2}
 \le e^{-A_2n/2+O_C(n)}
$$
for $1\le k\le C\sqrt{n/L}$. Choose $A_2$ sufficiently large. On each of the remaining row events with a good nonzero $z_i$, conditioning off that row in the weighted law changes its point probabilities by a factor at most $n^k$. In fact $|\langle\xi,z_i\rangle|^{2k}\le n^k\|z_i\|^{2k}$ and the conditional normalizer is at least $\|z_i\|^{2k}$ by Jensen. Summing over $a$ rows gives the claim since $kL=o(n)$ and $\mathbb P_k(D=0)=0$.

## 9. Scope

The only specialized external estimate in the nonzero-atom argument is the incompressible net stated in Section 6.1. Its constants are used at fixed parameters, even for (4). In particular (24) cannot be used here with $A_2$ growing like $\log n$. Moreover a single remaining row has only $2^n$ outcomes. The argument leaves open the uniform superexponential bound for targets below the range in (1), including values around $\sqrt{n!}$ and the smallest nonzero lattice values. Nothing in the upper-tail lower estimate identifies a most likely determinant.

The accompanying exact checks test finite identities, inequalities and the signs of the transition coefficients. The asymptotic arguments above, including the external net estimate, require mathematical review.
