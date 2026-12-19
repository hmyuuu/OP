# Reflection bounds for the product of the three plate imbalances

**Partial result for [PC-90146](https://github.com/OpenRSI-Foundation/physics-commons/issues/1793).** Write $V=L^3$, $N=V/8$, with $L\ge4$ even. Take all partitions of the labeled cubic torus into positive unit coordinate plaquettes, with equal weight. A plaquette has head $x$ when its vertices are $`x,x+e_j,x+e_k,x+e_j+e_k`$, even across a seam. Put

```math
 \ell_i=V^{-1}\sum_{\text{heads }x}(-1)^{x_i},
 \qquad M_L=(\ell_1\ell_2\ell_3)^2.
```

## Results

1. With $h=1742297822/16779772821=0.1038332187\ldots$, for each fixed $`\epsilon>0`$,

```math
   \Pr\{(\lvert\ell_1\rvert+\lvert\ell_2\rvert+\lvert\ell_3\rvert)/3>h+\epsilon\}
       \le C_\epsilon e^{-c_\epsilon L}.
```

   In particular $`\limsup\mathbb E M_L\le h^6<1.254\cdot10^{-6}`$.
2. For every even $L\ge4$, with $x_+=\max(x,0)$,

```math
   \mathbb E M_L\ \ge\ \frac{256}{243 V^6}\,(V/256-2)_+^3,
   \qquad
   \liminf V^3\,\mathbb E M_L\ \ge\ \frac{1}{87552}.
```

3. For $`0<\delta\le1`$, an absolute constant $C$ gives

```math
   \Pr\{ V^{3/2}|\ell_1\ell_2\ell_3|\le\delta\}
     \le C\left[V^{-1/2}+\delta(1+\log(1/\delta))^2\right].
```

   Thus simultaneous nonvanishing has probability tending to one. This controls the product down to the scale of ordinary volume fluctuations. It leaves open whether the product stays of order one.

### Comparison

[Rakala et al.](https://doi.org/10.1103/PhysRevE.107.064137) use this full-packing measure at equal weights and $`\omega=27\ell_1\ell_2\ell_3`$ in [Eqs. (2)–(5)](https://arxiv.org/abs/2109.02619v2). Their numerical evidence concerns a nonzero limiting signal. The double-plate statistic of their Eq. (12) differs from our target. [Mandal et al.](https://doi.org/10.1103/PhysRevE.107.064136) use the product of squares in [Eq. (17)](https://arxiv.org/abs/2109.02611v2) in an ensemble allowing vacancies. [He's Theorem 1.1](https://arxiv.org/abs/2611.34796v2) assumes positive lateral attraction and concerns columnar order.

The [proposal's bound](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/7a93422e716f25dcea7d028fb5bf1b3993ec828f/plates/bound.md) is $(25/186)^6$. The new upper bound is less than 21.26% of that value. The proposal has a stronger exponential speed $V$ at its larger threshold. We use reflection through bonds to control empirical frequencies at speed $L$, together with local rotations. No mixing, phase selection or access to other tilings by local moves is assumed.

## 1. Two tools

Call a unit cube (eight sites) **flippable** if it is filled by two plates. These are opposite faces, with three choices of common normal. For any fixed parity of its starting point in all three axes, the $N$ cubes partition the sites. Exposing all plates that are not contained in one of the cubes leaves independent uniform fillings in the flippable cubes. Indeed, the exposed plates determine which cubes are untouched, and the residual filling problem factors over cubes. This also holds for any fixed collection of disjoint cubes, with the plates outside them exposed.

We use $X\simeq Y$ for bounded empirical quantities when, for each fixed $`\eta>0`$, the probability of $`|X-Y|>\eta`$ is at most $`C_\eta e^{-c_\eta L}`$, with positive constants. Write $X\lesssim Y$ when the same bound holds for $`\Pr(X>Y+\eta)`$, and $Y\gtrsim X$ equivalently. Fixed finite sums, bounded scalar multiples with due regard to signs, and finite simultaneous uses are justified by union bounds.

**Local rotations.** Frequencies of fixed local events specifying one filling of a cube can be exchanged, up to $\simeq$, for frequencies specifying another filling with the same requirements on the exterior. Multiple specified disjoint cubes may be rotated too. For clarity, in one rotation group the event locations by cube parity, then color within each group so that the bounded neighborhoods read at locations of one color are disjoint. A bounded number of colors suffices by greedy coloring, since intersecting neighborhoods have bounded relative displacement. Expose the exterior of the selected cubes of one color. The difference of the two counts is a sum of independent centered variables in $[-1,1]$. The exponential moment of each is at most $\cosh t\le e^{t^2/2}$ by convexity and the power series. Exponential Markov bounds give tails $`O_\eta(e^{-c_\eta V})`$ at deviations $\eta N$. Sum over colors and change multiple cubes one at a time. In all applications the exterior tests specify plates disjoint from the rotated cube. In particular, the three filling frequencies within each parity class agree up to $\simeq$.

**Empirical reflection inequality.** Fix a normal direction $i$. A cut is the bond between two successive layers perpendicular to $i$. A cut state is the disjoint set of transverse dominoes formed by plates crossing the cut, recording the actual domino edges. Let $T_{ab}$ be the number of ways to fill one layer by squares normal to $i$ after deleting the sites occupied by the incoming and outgoing states $a,b$, with value zero if the states overlap. Then $T$ is real symmetric and the count of all tilings is $\mathrm{tr}T^L$. The two copies of a crossing domino specify one plate, so there is no extra matching factor.

At each cut of a fixed starting parity, take a uniformly bounded real test $f$ applied to the $k$ layers on one side read from the cut outward, including the cut state. Use the same test on the other side after reflection. Here $k$ is fixed. The test can have a transverse index $z$ over which we average, for instance all $2\times2$ footprints of a fixed transverse parity. The rule is identical at all cuts of the chosen parity. Write

```math
  g_c=\mathrm{avg}_z f_{c,z}^{\rm left} f_{c,z}^{\rm right}.
```

Then

```math
                    0\lesssim \mathrm{avg}_{c}g_c.                  \tag{1}
```

For a single cut, each individual reflected product also has nonnegative expectation whenever $2k\le L$.

To prove these claims, the matrix summing the weights $g_c$ over paths through the $2k$ layers is a positive semidefinite matrix $D$. For each central state and $z$ the two half-path sums give the same vector on outer states by reflection, and their outer product is positive semidefinite. Thus $\mathrm{tr}(D T^{L-2k})\ge0$ since the remaining power is even. This proves the expectation claim.

For the empirical assertion, select $m$ consecutive blocks of $2k$ layers, with $m$ the largest odd integer at most $L/(2k)$, leaving $r=L-2km$ layers. Use only $L\ge 2k$. The block centers all have the chosen cut parity if the first one does. Let $K\ge1$ bound $|g_c|$. For $`0<t\le1/(2K)`$, the weighted count with a factor $1-tg_c$ at each selected center is

```math
 \mathrm{tr}(B^m T^r),\qquad B=T^{2k}-tD.
```

This count is at most $\mathrm{tr}T^L$. Indeed, for a unit eigenvector $v$ of $B$ of eigenvalue $\lambda$, a negative $\lambda$ contributes a nonpositive term since $m$ is odd and $r$ even. Otherwise $`\lambda\le v^*T^{2k}v`$ and

```math
 \lambda^m v^*T^rv
 \le (v^*T^{2km}v)(v^*T^rv)
 \le v^*T^Lv.
```

The first inequality uses Jensen's inequality in the spectral measure of $|T|$ at $v$, and the second uses nonnegative covariance of two increasing powers of the same nonnegative variable (average the product of their differences on two independent copies). Summing over an orthonormal eigenbasis proves the count bound without a dimension factor.

Now $`\log(1-tg_c)\ge-tg_c-2t^2K^2`$ by the logarithm series. If the selected average is below $-\eta$, a sufficiently small fixed $`t>0`$ makes the product at least $e^{m t\eta/2}$. Its expectation is at most one. Averaging the selected averages over the $L/2$ starting cuts of the given parity gives the full average exactly. A union bound and $m$ of order $L$ give (1). The odd choice of $m$ avoids any divisibility condition on the torus beyond evenness.

## 2. Parity counts and the upper bound

Fix one choice of preferred head parity on each axis, calling it $+$ and the other $-$. For a normal $i$ and transverse head parities $b,c$, let $p_i(b,c)$ be the number of such plates divided by $2N$. This is the fraction of all possible positions with these transverse parities occupied by that plate. The transverse axes are identified by their labels. Denote by $P,Q,R$ the means of these twelve numbers within the classes with zero, one and two minus signs, respectively (class sizes $3,6,3$). Thus

```math
                P+2Q+R=1/3,\qquad m_0=Q+R.
```

There are $12N m_0$ minus signs on spanned axes of plates, counted with multiplicity. The head signs on the normal axis of the plates of each given normal sum to zero, since the total site sign sums to zero and plates spanning the axis cancel internally. Choosing preferred parities to match the signs of the $\ell_i$ therefore gives

```math
       M_L^{1/6}\le \tfrac13\sum_i|\ell_i|
       =\frac{4N-24N m_0}{3V}=\tfrac16-m_0.                          \tag{2}
```

We work with each fixed choice before taking a union over the eight choices.

For a full parity triple $\rho$, let $d_{\rho,i}$ be the number of cubes at that parity filled with two plates of normal $i$, divided by $N$. It agrees up to $\simeq$ with $`d_\rho=\frac13\sum_i d_{\rho,i}`$ by local rotations. Let $a,b$ denote the means of $d_\rho$ for triples having one and two minus signs, respectively.

### A first test

Use cuts starting at $-$ in axis $i$, with a $2\times2$ footprint $F$ of transverse parity $++$. There are $N$ cut-footprint positions per axis. Let $U$ indicate that no crossing domino meets $F$. On either side write $X$ for the indicator of a normal $i$ plate exactly on $F$ in the first layer. Then $XU=X$. The mean of the two single-side $X$'s averaged over positions and axes is $P$, and the mean of the product is $\simeq a$.

The average of $U$ is at most $1-2m_0$. Indeed, on each cut the footprints partition the plane, so their clear fraction is at most the clear site fraction. There are $4N$ cut sites per axis over the minus cuts. Each minus sign on a spanned axis accounts for two occupied cut sites, giving occupied fraction $2(12N m_0)/(3\cdot4N)$. Apply (1) to $X-dU$, where $`d>0`$, obtaining

```math
                  a\ \gtrsim\ 2dP-d^2(1-2m_0).                     \tag{3}
```

### A two-layer test

Now use minus cuts along $i$ with transverse signs minus on $j$ and plus on the remaining axis. Average over all six ordered choices $(i,j)$, each with $N$ positions. Write $`X_{-1},X_0,X_1,X_2`$ for the normal $i$ plate indicators at this same footprint in four consecutive layers with the cut between 0 and 1. These subscripts are relative layer indices. Define

```math
 \begin{split}
 t_3 &=\mathrm{avg}\tfrac12(X_{-1}X_0X_1+X_0X_1X_2),\\
 u &=\mathrm{avg}X_{-1}X_0X_1X_2,\qquad w=\mathrm{avg} U .
 \end{split}
```

The mean of $`(X_0+X_1)/2`$ is $Q$, that of $`X_0 X_1`$ is $\simeq b$, and that of $`(X_{-1}X_0+X_1X_2)/2`$ is $\simeq a$, since the two outer bonds start at plus. Three useful bounds are

```math
             u\le t_3,\qquad a+2t_3\lesssim Q,\qquad
             w\lesssim 1-4a+4u\lesssim 1-6a+2Q.                  \tag{4}
```

Here is the geometry of (4).

* For the middle inequality, count a plate at one endpoint of a **plus** bond, averaging both endpoints. It can have a normal plate at the other endpoint, contributing $a$ up to $\simeq$. A disjoint possibility is that the other endpoint and the next layer beyond it form a cube filled in either of the two orientations spanning $i$. Rotation to normal $i$ identifies each of these frequencies with the corresponding three-plate frequency. The third bond endpoint is reached over a minus cut. Averaging both directions gives exactly the two types of triples in $t_3$, hence the term $2t_3$. The first inequality follows pointwise.
* For the bound on $w$, look at the two cubes on the **same cut** with footprints $F-e_j$ and $F+e_j$. Their signs are minus only on $i$. They are disjoint, and each overlaps half of $F$ in projection. If either is filled in one of the two orientations spanning $i$, $U=0$. Each blocking event has frequency $\simeq 2a$. The intersection has frequency $\simeq 4u$. Indeed each of its four fillings can be rotated to the filling with both cubes normal to $j$. The result is four consecutive normal $j$ plates across a minus $j$ cut with transverse minus on $i$ and plus on the remaining axis. This is precisely the event counted by $u$ with the ordered pair interchanged. The reindexing is bijective, including at periodic seams. Inclusion-exclusion gives the bound.

Use (1) with $k=2$, taking on the left $`X_0+\lambda X_{-1}X_0-sU`$ and on the right $`X_1+\lambda X_1X_2-sU`$, for positive $s,\lambda$. Since a plate in the first layer entails $U=1$,

```math
            0\lesssim b+2\lambda t_3+\lambda^2 u
                       -2s(Q+\lambda a)+s^2 w.
```

Also $b\lesssim R$. Indeed for a plus cut with transverse signs $--$, two normal plates imply a plate on each endpoint. Average this inequality over both endpoints and all three axes, using local rotations to identify the mean double frequency with $b$ up to $\simeq$. Substituting this and (4) gives

```math
       R+fQ\gtrsim C_0 a-s^2,\quad
       K_0=\lambda+\lambda^2/2,\quad
       f=K_0-2s+2s^2,\qquad C_0=K_0+2s\lambda+6s^2.              \tag{5}
```

Take $\lambda=23/40,\ s=3/28,\ d=(1-f)/(2C_0)=6429/26582$. Inserting (3) into (5) and using $P=1/3-2Q-R$ gives equal coefficients for $Q,R$, since $f+2dC_0=1$. Consequently

```math
 m_0\gtrsim\frac{C_0(2d/3-d^2)-s^2}{1+C_0(2d-2d^2)}
      =\frac{702887321}{11186515214}.
```

The constants were chosen for the bound, with no claim of optimality. Equation (2) now proves the upper tail. Boundedness by $(1/6)^6$ and then $\epsilon\downarrow0$ give the limsup.

## 3. A finite-volume lower bound from the third-degree term

For any fixed cube, fix a normal $i$ and use the cut perpendicular to it. The two single-face probabilities are each $1/12$ by symmetry and the plate count. The probability the given footprint is clear of cut dominoes is at most $2/3$, by the site fraction argument or by considering one specified site. Indeed the $2N$ plates each span two axes, each span occupies two cut sites, and the $3V$ cut sites are symmetric. The single-cut expectation part of (1) applied to $X-dU$ with $d=1/8$ gives

```math
 \Pr(\text{cube filled normal to }i)\ge 2d/12-(2/3)d^2=1/96 .
```

Thus for any fixed partition by parity cubes the number $J$ flippable satisfies $\mathbb E J\ge N/32=V/256$.

Expose the exterior as in Section 1. Put $`S_i=V\ell_i`$, and let $\sigma_i$ be the actual head sign at the start of a partition cube on axis $i$. For each flippable cube $c$, set $`Y_{ci}=\mathbf1\{\text{normal }i\}-1/3`$. The remaining randomness is independent over cubes and

```math
                   S_i=A_i-2\sigma_i\sum_c Y_{ci}
```

with conditionally fixed $A_i$. In $`S_1 S_2 S_3`$ the sum of terms involving three distinct cubes is orthogonal in conditional mean square to every term involving at most two, by independence and centering. Different unordered triples are likewise orthogonal. For a given triple the sum over its six assignments of axes, before the common factor $`-8\sigma_1\sigma_2\sigma_3`$, has second moment

```math
       6\sum_{\pi\in\mathfrak S_3}\prod_i \mathbb E[Y_{ci}Y_{c,\pi(i)}]
       =6(8+6-2)/9^3=8/81 .
```

Here the covariance has diagonal $2/9$ and off-diagonal $-1/9$. Keeping just these terms gives

```math
  V^6\mathbb E[M_L\mid\text{exposure}]
       \ge 64(8/81)\binom J3
       =\frac{256}{243}J(J-1)(J-2).
```

Use $J(J-1)(J-2)\ge(J-2)_+^3$ for integers $J\ge0$, then Jensen, proving the finite-volume inequality in result 2. Alone this gives an asymptotic coefficient of $1/15925248$.

### Improving the asymptotic coefficient using all eight partitions

We can sum projections from different partitions if we account for overlaps. Let $W$ count all flippable cubes among the $V$ possible starts, so $\mathbb E W\ge V/32$. In this subsection $T$ denotes an unordered triple of cube starts at pairwise distance at least 3, using the maximum of the three cyclic coordinate distances. Order each triple arbitrarily for the formulas below. Let $`s_{ri}\in\{\pm1\}`$ be the starting sign of cube $r$ in axis $i$. If all three are flippable, denote their normals by $n_r$ and put

```math
 h(s,n)=\sum_{\pi\in\mathfrak S_3}\prod_{r=1}^3
 s_{r,\pi(r)}(3\mathbf1_{\{n_r=\pi(r)\}}-1),
 \qquad H_T=(-2/3)^3 h(s,n).
```

Otherwise put $H_T=0$. Write $`H=\sum_T H_T`$, $`F_0=S_1 S_2 S_3`$ and $c_0=64/3^9$. Conditional on the exterior of the three cubes, the argument above gives

```math
 \mathbb E[F_0 H_T\mid\text{exterior}]
 =\mathbb E[H_T^2\mid\text{exterior}]
 =\mathbf1_{\{\text{all three flippable}\}} c_0 D(s),
 \qquad D(s)=\sum_{n\in\{1,2,3\}^3} h(s,n)^2.
```

Indeed the term using all three cubes in $F_0$ is exactly $H_T$.

For a fixed tiling with $`W>0`$, draw three starts independently with replacement from its flippable cubes. The average $D(s)$ is at least 1296. To see this, let $w_{ij}$ be the average of $`s_i s_j`$ over those starts. For a single random row and independent uniform normal, the three entries $`s_i(3\mathbf1_{\{n=i\}}-1)`$ have second-moment matrix with diagonal 2 and off-diagonal $-w_{ij}$. Expanding the two permutation sums in $h^2$ and using independence of the rows gives

```math
 \mathrm{avg} D(s)
 =27\cdot6\left(8+2\sum_{i<j}w_{ij}^2-2w_{12}w_{13}w_{23}\right)
 \ge 1296,
```

since $|w_{ij}|\le1$. Removing ordered triples with any two starts within distance 2 costs $O(V^2)$, as $D$ is bounded. Thus

```math
             \mathbb E[F_0H]\ge c_0(1296/6)\mathbb E W^3-O(V^2).       \tag{7}
```

We bound $\mathbb E H^2$ by summing the cross terms against each fixed $T$. If one of its cubes is disjoint from every cube of $T'$, the expectation of $`H_T H_{T'}`$ vanishes by centering at that cube. Otherwise each cube in $T$ must be met, and no cube can meet two of them by the distance condition. This gives a unique pairing by intersection. There are only boundedly many possible partners per triple. The $T$'s with a pair at distance 3 or 4 thus contribute at most $O(V^2)$ in total. Fix a remaining $T$ with separations at least 5.

Two distinct intersecting flippable cubes have an intersection tiled by whole plates. Consequently they must share a face, and both normals must be the axis of displacement. Condition on the exterior of $T$ with all three cubes flippable. For cube $r$ and axis $i$ let $`z_{ri}\in\{0,1,2\}`$ count the shifts by $\pm e_i$ for which the new outer face is a plate in that exterior. A shifted cube is flippable exactly when that face is present and $n_r=i$. Its sign row is the old row with entry $i$ reversed. All choices of such partners have the required separations at least 3.

For a displacement list $`d\in\{0,1,2,3\}^3`$, use 0 for no shift, put $z_{r0}=1$, and let $s^d$ reverse the indicated nonzero entries in each row. For the paired terms the conditional row sum of products is $c_0 B(s,z)$, where

```math
 B(s,z)=\sum_d\left(\prod_r z_{r,d_r}\right)
  \sum_{\substack{n\in\{1,2,3\}^3\\ n_r=d_r\ \mathrm{if}\ d_r\ne0}}
       h(s,n)h(s^d,n).
```

When any cube of $T$ is unflippable the sum is zero. The two signs of displacement give the same sign reversal, accounting for their multiplicity in $z$.

Here is a small exhaustive arithmetic bound on $B$. It is affine separately in each of the nine free variables, so maxima occur at 0 or 2. Reversing an entire row or column multiplies both factors by $-1$, allowing the first row and column to be fixed at $+1$. The 16 sign matrices give the following table.

| $D(s)$ | $\max_z B(s,z)$ | Number of matrices |
|---:|---:|---:|
| 864 | 2432 | 6 |
| 1512 | 1992 | 9 |
| 1944 | 2424 | 1 |

For reproducibility, the entire enumeration is given by these loops, using the six terms of $h$ above.

~~~text
for the 16 fillings of the lower right 2 by 2 signs:
    initialize A[d] = 0 for all 64 displacement lists
    for each of 27 normal lists n:
        for each of 8 subsets I of the three rows:
            set d[r] = n[r] for r in I, 0 otherwise
            add h(s,n) * h(s^d,n) to A[d]
    for each of 512 subsets J of the nine row-axis positions:
        sum A[d] * 2^(number of nonzero entries of d) over d
            with every nonzero (r,d[r]) in J
    record A[(0,0,0)] and the largest of the 512 sums
~~~

Summing over $T$, at most $W^3/6$ unordered triples have all three cubes flippable. Thus

```math
                 \mathbb E H^2\le c_0(2432/6)\mathbb E W^3+O(V^2).
```

Together with (7), Cauchy–Schwarz and $\mathbb E W^3\ge (V/32)^3$ this yields

```math
   \liminf V^3\mathbb E M_L
   =\liminf\frac{\mathbb E F_0^2}{V^3}
   \ge\frac{64}{3^9}\frac{1296^2}{6\cdot2432\cdot32^3}
   =\frac1{87552}.
```

## 4. Simultaneous small values

First we show that, except on an event of probability $O(e^{-c L})$, two adjacent parity classes (differing in one sign) each have at least $N/300$ flippable cubes. Some $p_i(b,c)\ge1/12$ since the twelve sum to one. For each of these twelve choices use the one-layer test $X-U/12$ at both starting parities of the cut, averaging over this transverse parity. The two sides together sample all layers, and $U\le1$. Thus for either full parity $\rho$ extending $(b,c)$,

```math
             d_{\rho,i}\gtrsim 2p_i(b,c)/12-1/144 .
```

This suffices by a finite union bound, as $`1/144>1/300`$.

For each fixed such pair, independently of the tiling, mark each candidate cube in the two classes by a fair coin. Select it if marked and no intersecting candidate is marked. The selected cubes are disjoint. Every cube intersects just two in the opposite class, so selection has probability $1/8$. For any tiling with the stated counts there are, with probability $1-O(e^{-c' V})$, at least $N/4800$ selected flippable cubes in each class. For example color candidates according to overlaps of their sets of three coins. The dependency graph has bounded degree, so a fixed number of colors suffices. Within each color the indicators are independent, and the centered exponential estimate of Section 1 applies.

Fix the selection, then expose plates outside the selected cubes as before. The counts of selected flippable cubes are now known. Relabel axes so the two classes differ in axis 1. Multiply coordinates of $S$ by the first class's signs. Use two disjoint groups of cubes from the first class and one from the second, each of size $\lfloor N/10000\rfloor$ when the counts suffice. In these groups respectively, retain the two normal choices $(1,2),(2,3),(1,2)$. Reveal whether each normal belongs to its retained pair, revealing all unused choices. Except with probability $O(e^{-c'' V})$, each group has at least a fixed positive multiple of $V$ retained cubes, since retention has probability $2/3$. Given this information the signed vector is a fixed translate of the sum of three independent fair binomial counts times the respective columns

```math
                  2(1,-1,0),\qquad 2(0,1,-1),\qquad 2(-1,-1,0),
```

where the order of the two outcomes can be chosen for the indicated signs. These span $\mathbb R^3$.

A fair binomial with $n$ trials has maximal atom $O(n^{-1/2})$. For $n=2l$ its central probability is $\prod_{j=1}^l(1-1/(2j))\le(l+1)^{-1/2}$ by summing logarithms, and adding a trial cannot increase the maximum. For any $r$ coordinates of $S$, choose $r$ columns giving an invertible minor on them, and condition on the other counts. Each target value requires at most one tuple of the chosen counts. Hence uniformly in the target $y$ and coordinate set $I$,

```math
                       \Pr(S_I=y)\le C V^{-|I|/2}.                  \tag{6}
```

In passing to (6), bound the event of interest intersected with the original abundance event for a given pair by the probability of failed selection there plus the probability of the event of interest with sufficient selected counts. For the latter drop the original abundance condition before resampling. Then sum over the finitely many possible pairs and absorb the exponentially small errors. This order avoids conditioning the independent rotations on a property they may change.

The probability of any zero coordinate is $O(V^{-1/2})$. Otherwise put $`z_i=\min(1,|S_i|/\sqrt V)`$ and choose integers $k_i\ge0$ with $`2^{-k_i-1}<z_i\le2^{-k_i}`$. For each $`k_i>0`$ at most $`2\sqrt V\,2^{-k_i}`$ nonzero integer values are possible. Applying (6) to just these coordinates shows that each box has probability $O(2^{-\sum k_i})$. If $`|S_1 S_2 S_3|\le\delta V^{3/2}`$, then $`\prod_i z_i\le\delta`$, giving $`\sum_i k_i>\log_2(1/\delta)-3`$. There are $\binom{n+2}{2}$ boxes at sum $n$. Summing the geometric tail with this quadratic factor proves result 3.

## 5. Verification and remaining gap

Run `python3 -B verify_all.py` in this directory. The script checks the rational inequalities, cube and strip identities, binomial directions, a finite transfer calculation, and the full $4^3$ benchmark of the [proposal materials](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/7a93422e716f25dcea7d028fb5bf1b3993ec828f/plates). The benchmark fixes the plate at the origin, then multiplies by 12. Permutations and reflections fixing the origin act transitively on its incident plates. Reflections reverse a head sign only on plates spanning the reflected axis, and the other contribution on that axis sums to zero. Thus this reduction preserves the product of squares. The finite tests check ingredients, while the estimates in Sections 1–4 supply the argument for unbounded sizes.

The lower bounds allow fluctuations on the $V^{-1/2}$ scale in all three signed densities. To answer the proposal affirmatively one still needs a common fixed positive scale attained with probability bounded away from zero for all sufficiently large even sizes. Neither that assertion nor a subsequence with vanishing expectation follows here.

