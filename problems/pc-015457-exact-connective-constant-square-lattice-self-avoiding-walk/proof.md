# A fixed integral for the square-lattice connective constant

**PC-15457 · Proposed Full Solution**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement and scope

Here is an explicit finite characterization in the sense of the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015457/). The answer is the unique root of (7) below. Formula (8) also gives the number directly by quadrature. The root equation uses five real integration variables along the deepest branch of the formula. The direct expression uses six. The two local polynomials have 170 terms altogether before collecting like terms.

The definitions in Section 2 use only fixed finite sums, elementary functions, derivatives of order at most four, and ordinary definite integrals. In particular, there is no coefficient sequence supplied as data, no function defined by recursion, no limit of roots, and no dimension or matrix size to choose. The construction uses oscillations at very high frequencies. It makes no claim of a simple algebraic value, an integrable model, or an efficient numerical method.

The main steps of the proof are to integrate a logarithm to produce a local product, use one angular average to match all its factors, and remove an auxiliary spatial damping by a second angular average and a real integral. The damping is essential to justify the ordinary integrals. A bounded normalization makes the equation finite on the entire search interval, even on the supercritical side.

## 2. The finite expression

### 2.1 Two Laurent polynomials

Use $2\le m\le 3$ and $\zeta=\exp(i\pi/8)$. The following small table rule specifies polynomials $P_0,P_1$ in $U,V,H$ and $m^{-1}$. All summation ranges in the rule are constant.

Take seven bits $l,r,b,t,a,d,g$ and four values $w,e,s,n\in\{-1,0,1\}$. Discard a tuple unless it passes all the tests below.

* Require $bs=tn=0$, $lw\ge0$ and $re\ge0$.
* In $(-w,e,-s,n)$ the multiplicities of $+1$ and $-1$ must coincide, with common value $k\in\{0,1\}$. Put $\tau=0$ for $k=0$. For $k=1$, use the ordered list $((-1,0),(1,0),(0,-1),(0,1))$. Let $\mathbf u$ be the vector in the position where the flux tuple has $-1$, and $\mathbf v$ the vector where it has $+1$. Put $\tau=-\det(\mathbf u,\mathbf v)$.
* Require $b(a+d)=lg=(1-r)d=0$ and, when $b=t=0$, require $g=0$.
* With $[\cdot]$ equal to 1 for truth and 0 otherwise, form
  $$
  a'=\begin{cases}
       a+[w=1]&l=1,\\
       \max(a,[w=-1])&l=0,
      \end{cases}\qquad
  d'=d+r[e=1],\qquad
  g'=\begin{cases}
       \max(g,k)& b+t>0,\\
       0 & b+t=0 .
      \end{cases}
  $$
  Require $a',d'\le1$. If $t=1$ require $(a',d')=(1,r)$. If $r=1$ and $b+t>0$ require $g'=1$.

Define
$$
 h(j,f)=1+f+2(1+j+3(b+2t)),\qquad
 v(j,p,f)=1+p+2f+4(1+j+3(l+2r)).
$$
Set
$$
 W=(1-l)h(w,g),\quad E=(1-r)h(e,g'),\quad
 S=(1-b)v(s,a,d),\quad N=(1-t)v(n,a',d').
$$
For $j=0,1$ take
$$
 P_j(m;U,V,H)=
 \sum_{\text{retained tuples with }lb=j}
 m^{-k}\zeta^\tau U^E V^{25N}H^{-(W+25S)}.                 \tag{1}
$$
As checks, in lexicographic order of $lrbt$ the numbers retained are
$26,18,14,2,34,11,9,0,17,5,5,1,21,3,3,1$.
This gives 160 summands for $P_0$ and 10 for $P_1$.

### 2.2 Two spatial integrations

For real $x,y\ge0$ put
$$
 p(x,y)=\tfrac12(x+y)(x+y+1)+x,\qquad D(x,y)=(1+x+y)^2,
 \qquad L(x,y)=\exp\big(i\theta\,2048^{p(x,y)}\big).
$$
Both angles $\theta,\phi$ range from 0 to $2\pi$. Write
$$
 T_j(x,y)=P_j\big(m;L(x+1,y),L(x,y+1),L(x,y)\big),\qquad
 c=-32\log 2+i\phi,\qquad q=\exp(c).
$$
The logarithm below is principal. Use $c$ as written even for $\phi>\pi$. For a function of one variable define the explicit operation
$$
 \mathcal S f=\frac{f(0)}2+
 \frac{1}{2\pi}\int_0^\infty |\sin(\pi x)|
              \big(f''(x)+\pi^2 f(x)\big)\,dx.           \tag{2}
$$
Subscripts indicate the variable acted on. Define
$$
 f(x,y)=\log\!\left(1+\exp(c D(x,y))T_0(x,y)\right),\qquad
 B(m,\theta,\phi)=q T_1(0,0)
   \exp\!\big(\mathcal S_x\mathcal S_y f-f(0,0)\big).     \tag{3}
$$
In (2) only $f$ is differentiated. In particular no derivative of an absolute value is required.

### 2.3 Two angular integrations and the answer

Use the average
$$
 \langle F\rangle=\frac{1}{4\pi^2}
 \int_0^{2\pi}\int_0^{2\pi} F\,d\theta\,d\phi .          \tag{4}
$$
For $u\ge0$ define two real functions
$$
 A(u,m)=\operatorname{Re}\left\langle B\exp\big(u(q^{-1}-1)\big)\right\rangle,
                                                                    \tag{5}
$$
$$
 J(u,m)=\operatorname{Re}\left\langle
 B\,\frac{\exp\big(u(q^{-1}-1)\big)-1}{q^{-1}-1}\right\rangle .
                                                                    \tag{6}
$$
Since $|q|=2^{-32}$, the denominator never vanishes.

**Theorem.** The exact value $\mu_2$ is the unique $m\in[2,3]$ satisfying
$$
 \boxed{\displaystyle
    \int_0^\infty\frac{A(u,m)}{(1+J(u,m))^2}\,du=\frac12 .}          \tag{7}
$$
Alternatively, a definite-integral expression with no unknown parameter is
$$
 \boxed{\displaystyle
 \mu_2=\frac52+\int_0^\infty\int_2^3
 \frac{J(u,m)-1+u A(u,m)}
 {4\cosh^2\!\left(\tfrac12 u(J(u,m)-1)\right)}\,dm\,du .}         \tag{8}
$$
Every integral is absolutely convergent at its specified stage. In particular the last double integral in (8) is absolutely convergent **after** the angular averages. The order is spatial operations, then the exponential in (3), then angular averages, then real integrations in (7) or (8). There is no assertion of absolute convergence upon moving an angular integral outside the $u$ integral.

This completes the definition of both expressions. The remainder proves the theorem.

## 3. Why the spatial and angular integrals work

### 3.1 Sampling with an ordinary continuous kernel

On $[j,j+1]$ for an integer $j\ge0$, the weight $b_0(x)=|\sin(\pi x)|$ has $b_0''=-\pi^2 b_0$ in the interior, vanishes at both ends and has inward derivatives $\pi$ at both ends. Consequently
$$
 \int_j^{j+1} b_0(f''+\pi^2 f)\,dx
   =[b_0 f'-b_0'f]_{j+}^{(j+1)-}=\pi(f(j)+f(j+1)).
$$
Adding and taking the endpoint to infinity gives $\mathcal S f=\sum_{j\ge0}f(j)$ for smooth rapidly decreasing $f$ with rapidly decreasing derivatives through order two. The half term in (2) supplies the missing half weight at zero.

Here and below we need this argument for complex functions, where it applies to each part. To check the two-variable use, put $v=x+y$. The absolute value of the increment inside the logarithm in (3) is at most $1664\,2^{-32(1+v)^2}<1/2$. Indeed there are at most $16\cdot13\cdot8$ choices from the flags, fluxes and auxiliary bits, and all undamped terms have modulus at most one. The logarithm therefore stays on a single branch.

Every partial derivative of $f$ through total order four, including $f$ itself, is bounded uniformly in $m,\theta,\phi$ by a constant times
$$
 (1+v)^C\,2^{-32(1+v)^2}\,2048^{4(v+1)(v+4)/2}
 =(1+v)^C\,2^{-10v^2+46v+56}                              \tag{9}
$$
for some fixed $C$. To see this, the largest shifted $p$ is at most $(v+1)(v+4)/2$. Each differentiation of a phase costs at most one factor of 2048 to this power times a polynomial in $v$. The coefficients in (1) and $c$ are bounded. Differentiating the logarithm gives products with at least one damping factor and bounded reciprocal denominators. For order zero use $|\log(1+z)|\le2|z|$ for $|z|\le1/2$.

Thus all required axis terms and double integrals converge absolutely, and the mixed differentiations under the integral sign are justified. Sampling twice and removing the origin gives
$$
 B=qT_1(0,0)
   \prod_{(x,y)\in\mathbb Z_{\ge0}^2\setminus\{(0,0)\}}
     \left(1+q^{D(x,y)}T_0(x,y)\right).                     \tag{10}
$$
Only here have the variables become integers, so $\exp(cD)=q^D$ without any branch issue. The product expansion, including expansion of the polynomials, converges absolutely and uniformly in both angles. Its absolute sum is at most $10|q|\exp(160\sum_{x,y\ge0}|q|^{D(x,y)})$, which is finite by grouping sites by $x+y$. In particular the expansion can be integrated termwise for every fixed finite $u$, uniformly on compact $u$ intervals.

### 3.2 One phase matches the entire quadrant

An expanded term in (10) uses one retained tuple at the origin, and finitely many elsewhere, taking 1 at all remaining sites. Call a site with a tuple active, even if $k=0$. Inactive and exterior sites have all four codes zero. Write
$$
 \Delta_h(x,y)=E(x-1,y)-W(x,y),\qquad
 \Delta_v(x,y)=N(x,y-1)-S(x,y).
$$
Its angular frequency in $\theta$ is
$$
 \sum_{x,y\ge0}(\Delta_h(x,y)+25\Delta_v(x,y))\,2048^{p(x,y)} .
$$
The values of $p$ on successive diagonals start at triangular numbers and cover consecutive distinct nonnegative integers. The horizontal codes range from 0 to 24 and the vertical codes from 0 to 48. Thus a signed coefficient has magnitude at most $24+25\cdot48=1224<2048$. If any were nonzero, divide by the lowest nonzero power and reduce modulo 2048 to contradict zero frequency. Also $|\Delta_h|<25$, so the two differences must separately vanish at each position. Conversely these equalities give zero frequency. Integrating $\theta$ hence imposes exact matching of the codes, including against empty space. This works for arbitrarily many factors because each expanded term has finite support.

### 3.3 Geometry forced by the codes

Join neighboring active sites along their common positive codes. In each finite component a site minimizing $x+y$ has no west or south join. Thus $l=b=1$ there. Only the origin permits that choice, so there is just one component.

Positive horizontal matches propagate $b,t$, the signed horizontal flux and the horizontal bit. Positive vertical matches propagate $l,r$, the signed vertical flux and both vertical bits. This follows from the mixed-radix formulas for $h,v$ in Section 2.1. Starting at the origin, follow its row to the first $r=1$, which must occur by finiteness. The whole row has $b=1$ and a common $t$. If $t=0$, every site in that row has an upward join. The new row inherits the left and right flags at every column, so its horizontal joins run across precisely the same interval. Its $b$ is zero and its $t$ is again constant. Continuing gives a rectangle, since the final row must have $t=1$. All outer codes vanish, leaving no join to any further site. This includes width or height one. Denote the dimensions by $W_0,H_0$.

## 4. What survives the first angular average

### 4.1 Interpreting the local integers

Fluxes $w,e$ have positive direction east, and $s,n$ have positive direction north. Then $(-w,e,-s,n)$ are outward fluxes. A site with $k=1$ has exactly one incoming and one outgoing arrow on distinct ports. A site with $k=0$ is blank. The exterior south and north fluxes vanish. The left exterior admits only entries and the right exterior only exits. The flags and bit conditions have the following consequences.

* Read $a$ from bottom to top in each column, starting at 0 and requiring final value 1. In the first column its update counts entries from the left without overflow. There is exactly one. In every other column its update records whether any westward arrow crosses the cut just to its left. Every internal vertical cut therefore has a westward crossing.
* The bit $d$ counts exits in the last column, also without overflow and with final value 1. In all other columns it is fixed at 0.
* Read $g$ from left to right on the bottom and top rows, starting at 0 and requiring final value 1. Each must contain an occupied site. In height one this test is applied once. Other rows have $g=0$.

These are equivalences. Given the fluxes and the rectangle, there is precisely one consistent choice of the bits if these conditions hold, since each scan starts at 0 and each update is deterministic. In particular the tests impose no multiplicity for the choice of a witness on a row or cut.

In this finite directed graph the single entry must lead to the single exit. A first repetition along the path would require a second incoming arrow. Every occupied site outside this path belongs to a directed simple cycle. The drawing is planar because edges are unit grid edges, and no site can be shared.

### 4.2 Cancellation and the exterior turn

The exponent $\tau$ in (1) is the signed turn in quarter turns of the oriented strand at the site. Indeed the incoming direction is $-\mathbf u$ and the outgoing direction is $\mathbf v$ in the notation of Section 2.1. A simple rectilinear polygon has signed turn $4$ or $-4$, by the exterior-angle theorem.

Reversing a cycle preserves every test above. In particular its net horizontal flux across each vertical cut is zero, so the number of westward crossings contributed by that cycle is unchanged. The auxiliary bits are recomputed uniquely. The two cycle phases are $\zeta^4=i$ and $\zeta^{-4}=-i$. Pair terms by reversing the cycle with lexicographically least site among all cycle sites. This preserves the power of $m^{-1}$ and the sum of all $D$ in the rectangle. Thus every term containing any cycle cancels, including configurations in which a cycle alone supplied a required crossing or row contact.

For the open strand, include the incoming east step from $(-1,y_0)$ and the outgoing east step to $(W_0,y_1)$. Close it outside the rectangle by going down to height $-1$, left to $x=-1$, and up to the start. This polygon is simple and clockwise, as seen on its bottom edge. The four turns outside the rectangle are all right turns, including the return to the incoming east direction. They already supply the total $-4$. The sum inside the rectangle is therefore zero. The phase of the open strand is exactly one.

### 4.3 The surviving objects

A **bridge** here starts at the origin, has positive length $n$, is self-avoiding and satisfies $0<X_j\le X_n$ for every $1\le j\le n$, where $X_j$ is its horizontal coordinate. We call a bridge irreducible if it is not the concatenation of two positive-length bridges, translating the second to start at the end of the first.

Delete the final exterior step to $(W_0,y_1)$ and translate the incoming start to the origin. The strand becomes a bridge of span $W_0$. Each of its steps lands at one of the occupied sites, so the total $k$ equals its length. It is irreducible precisely when every internal cut has a westward crossing. Indeed for $1\le j<W_0$ the cut between translated columns $j$ and $j+1$ has net flux one to the east. If it has no westward crossing then the vertex immediately before the unique eastward crossing splits off a bridge of span $j$, and the remainder is a bridge. Conversely a split into bridges gives exactly this kind of cut. The entrance cut at 0 never supplies a positive first piece.

Conversely, place the vertices after the start of an irreducible bridge in the rectangle by subtracting 1 from their horizontal coordinates and subtracting their minimum height from their heights. Use exactly the rows from minimum to maximum. Include the entry and add a formal east exit. The bits then exist uniquely, and the two row tests rule out all extra empty padding. The first step is necessarily east, so including the start in the height range would give the same range. Thus each oriented bridge is represented exactly once, even in width one or height one. No rotations, reflections or choices of starting height have been divided out.

Let $\mathcal I$ be the set of such irreducible bridges. For $\beta\in\mathcal I$ write $n_\beta$ for its length and
$$
 M_\beta=\sum_{0\le x<W_0,\ 0\le y<H_0}(1+x+y)^2
$$
for the spatial degree of its unique rectangle. It includes the blank sites. The first angular average in (3) is now identified as
$$
 \frac1{2\pi}\int_0^{2\pi} B(m,\theta,\phi)\,d\theta
       =\sum_{\beta\in\mathcal I} m^{-n_\beta}q^{M_\beta}.           \tag{11}
$$
This identity is a conclusion from the local formula. Neither $\mathcal I$ nor its length or spatial statistics are inputs to (1)–(8).

For example, in width two and height three the internal cut requires three crossings, one in each row. A single strand must zigzag from bottom to top or from top to bottom. There are also four configurations in which the strand crosses just once along an extreme row, with the other two crossings on a square cycle. All six have spatial degree $1+4+4+9+9+16=43$ and length weight $m^{-6}$. Their total is $(2+2i-2i)q^{43}m^{-6}$. This illustrates why a cut test on the full configuration is sufficient even when the strand alone fails the test.

## 5. Removing the spatial degree

For a nonnegative integer $M$, expansion of the ordinary exponential gives
$$
 \frac{1}{2\pi}\int_0^{2\pi}q^M\exp\big(u(q^{-1}-1)\big)\,d\phi
      =e^{-u}\frac{u^M}{M!}.                                      \tag{12}
$$
The radius cancels because the constant mode requires precisely the power $q^{-M}$. The series converges uniformly on the fixed circle for bounded $u$. Equations (10)–(12) justify
$$
 A(u,m)=\sum_{\beta\in\mathcal I}m^{-n_\beta}
                e^{-u}\frac{u^{M_\beta}}{M_\beta!}\ge0,
 \qquad
 J(u,m)=\int_0^u A(v,m)\,dv.                                     \tag{13}
$$
The second equality follows also by differentiating (6) with $J(0,m)=0$. The real parts in the formula thus discard nothing. These functions are continuous at finite arguments and differentiable in $m$, since the bounds used for the marked expansion remain valid on a complex neighborhood of $[2,3]$ with $|m|>1$. Termwise $m$ derivatives are justified there by local uniform convergence, or by the same bounds with an extra factor for the number of active sites. In particular
$$
 -\partial_m J(u,m)\ \ge\ J(u,m)/m                                      \tag{14}
$$
because all lengths are positive.

By repeated integration by parts $\int_0^\infty e^{-u}u^M\,du=M!$. Nonnegative integration in (13) gives, in the extended reals,
$$
 \lim_{u\to\infty} J(u,m)= I(1/m),\qquad
 I(z)=\sum_{\beta\in\mathcal I} z^{n_\beta}.                      \tag{15}
$$
This step uses positivity **after** both projections. An absolute bound on the unprojected exponential for unbounded $u$ would not justify it. Spatial degree merely chooses a normalized density of integral one. There is no assumption that the spatially damped model has the same transition as an undamped model.

## 6. Connecting the critical point to unrestricted walks

For completeness we prove the needed classical bridge relation in these conventions. Let $c_n$ count the walks in the question, $c_0=1$. Submultiplicativity gives $\mu_2=\inf_{n\ge1}c_n^{1/n}$ by the subadditive lemma for $\log c_n$. The east/north walks and the bound of three choices after the first step give $2\le\mu_2\le3$. Put $R=1/\mu_2$. Then $C(z)=\sum c_n z^n$ is finite for $0\le z<R$ and $C(R)=\infty$, since every $c_nR^n\ge1$.

Write $G_j(z)$ for the total weight $z^{\mathrm{length}}$ summed over bridges of span $j\ge1$, $G(z)=1+\sum_{j\ge1}G_j(z)$, and $F(z)$ for the analogous sum over walks with all post-start horizontal coordinates strictly positive, including the empty walk. All statements of inequality below are for nonnegative weights.

Split an unrestricted walk at its **first** minimum of the horizontal coordinate. Reverse the prefix and translate it to start at zero. This is a strict half-plane walk, possibly empty. Translate the suffix to start at zero and prepend a single east step, shifting the suffix to begin at its end. The original suffix was weakly on the positive side, so this is a strict half-plane walk. This map is injective since the two step strings recover the original. Hence
$$
 z C(z)\le F(z)^2.
$$
For a nonempty strict half-plane walk, cut at the last attainment of the maximum horizontal coordinate. The first piece is a bridge. If a tail remains, its points after the cut lie strictly to the left of the cut, and all are strictly to the right of the original start. Reflect the tail horizontally about its starting vertical line to orient it to the right. It is a strict half-plane walk of strictly smaller maximum than the first span. Repetition yields a sequence of bridges of strictly decreasing positive spans. The sequence determines the walk by undoing the alternating horizontal reflections and concatenating. Thus
$$
 F(z)\le \prod_{j\ge1}(1+G_j(z)).
$$
Indeed each chosen set of distinct spans fixes their order. If $G(R)$ were finite the product would be bounded by $\exp(G(R)-1)$, contradicting $R C(R)=\infty$. Hence $G(R)=\infty$.

The cuts with a single eastward crossing from Section 4.3 occur in order, and splitting at all of them gives the unique irreducible decomposition. Conversely arbitrary bridge concatenations are self-avoiding because each new piece after its starting vertex lies strictly to the right of all earlier pieces. For $0<z<R$ one has $G(z)\le C(z)<\infty$ and
$$
 G(z)=1+I(z)G(z),\qquad I(z)=1-1/G(z).
$$
Monotone convergence up to $R$ now gives $I(R)=1$. This is the bridge relation in [Proposition 2.1 of the strip paper](https://arxiv.org/pdf/1008.4321#page=7), proved here to fix the normalization.

## 7. The bounded equation and the direct integral

By (13) the integrand of (7) is the derivative of $J/(1+J)$ in $u$. It is nonnegative, and its integral lies in $[0,1]$ for every $m$. From (15) the integral equals $I(1/m)/(1+I(1/m))$, with value 1 if the mass is infinite. No evaluation at a divergent argument is needed in the defining formula.

Since $I(R)=1$ and $n_\beta\ge1$, termwise comparison gives
$$
 \begin{array}{ll}
 I(1/m)\ge \mu_2/m>1 & (m<\mu_2),\\
 I(1/m)\le \mu_2/m<1 & (m>\mu_2).
 \end{array}
$$
This proves the unique root assertion, without assuming analytic continuation, finiteness to the left of the root in $m$, or continuity across it. In fact twice the left side of (7) minus one has magnitude at least $|m-\mu_2|/(m+\mu_2)$.

For (8) let $\sigma(t)=1/(1+e^{-t})$, so $\sigma'(t)=1/(4\cosh^2(t/2))\le e^{-|t|}$. The integrand is exactly
$$
 K(u,m)=\partial_u\,\sigma\big(u(J(u,m)-1)\big).
$$
At $u=0$ the primitive equals $1/2$. For $u\to\infty$ it tends to 1 for $m<\mu_2$ and 0 for $m>\mu_2$ by the strict comparisons above. Its value at the one remaining $m$ is immaterial. Integration over $[0,U]\times[2,3]$ followed by bounded convergence in $m$ therefore yields $(\mu_2-2)-1/2$ in the limit. This gives the constant $5/2$ in (8).

To prove absolute convergence, write $K_-=\max(0,-K)$. From $A\ge0$ this vanishes unless $J<1$, and there
$$
 K_-\le(1-J)e^{-u(1-J)}.
$$
For $J\le1/2$ the bound is at most $e^{-u/2}$. For $1/2<J<1$ use $v=1-J$ at fixed $u$. Inequality (14) gives $\partial_m v\ge1/6$ on that interval, so its contribution to the $m$ integral is at most $6\int_0^{1/2}v e^{-uv}\,dv\le6/u^2$ for $u\ge1$. On $0\le u\le1$ continuity suffices. The negative part is integrable. The signed integrals on finite rectangles are bounded by the primitive, hence the positive part is integrable as well. This proves (8) with no conditional cancellation in its outer double integral.

## 8. A uniform bound for the remaining integration

There is an explicit tail estimate for (8) that does not require the unknown constant or any critical exponent. For an integer $N\ge4$ and a real $U\ge1$ put
$$
 \epsilon(N,U)=\frac{1}{1+\frac12\log(N/3)}+\frac{4N^4}{U}.
$$
Then
$$
 \int_U^\infty\int_2^3 |K(u,m)|\,dm\,du
 \ \le\ 3\epsilon(N,U)+\frac{18}{U}+4e^{-U/2}.                    \tag{16}
$$
For example, take $U=N^5$. The bound is deliberately coarse.

To prove it, a subscript $\le N$ on a generating function now restricts **length** to at most $N$. The two injections of Section 6, retaining the restriction on each individual piece, give
$$
 \frac{N}{3}\le R C_{\le N-1}(R)
 \le F_{\le N}(R)^2
 \le \exp\big(2(G_{\le N}(R)-1)\big).
$$
Indeed $R\ge1/3$ and each term of the unrestricted sum at $R$ is at least 1. Every bridge in $G_{\le N}$ consists of irreducible pieces of length at most $N$. Dropping the bound on the total length gives
$G_{\le N}(R)\le 1/(1-I_{\le N}(R))$ whenever $I_{\le N}(R)<1$. It follows that
$$
 1-I_{\le N}(R)\le\big(1+\tfrac12\log(N/3)\big)^{-1},
$$
also true in the equality case $I_{\le N}(R)=1$.

For a bridge of length at most $N$ each side of its rectangle is at most $N$. Thus $M_\beta+1\le N^2(2N-1)^2+1\le4N^4$. The density in (13) has first moment $M_\beta+1$, so its mass beyond $U$ is at most $4N^4/U$. Summing with total critical weight at most one gives
$$
 0\le\delta:=1-J(U,\mu_2)\le\epsilon(N,U).
$$
In particular the remaining mass of (7) at its root is at most $\epsilon(N,U)/2$.

Set $b_*=\mu_2(1-\delta)$. For $m\le\mu_2$, (13) gives $J(U,m)\ge b_*/m$. For $m\ge\mu_2$, Section 7 gives $J(U,m)\le\mu_2/m$. The difference between $\sigma(U(J(U,m)-1))$ and the indicator of $m<\mu_2$ is therefore bounded in absolute value by

* $\exp(-U(b_*-m)/3)$ for $m<b_*$,
* 1 on the interval from $b_*$ to $\mu_2$, of length at most $3\delta$,
* $\exp(-U(m-\mu_2)/3)$ for $m>\mu_2$.

Intersect these intervals with $[2,3]$. Integration bounds the absolute value of the signed tail by $3\delta+6/U$. Section 7 bounds the integral of the negative part over the same tail by $2e^{-U/2}+6/U$. Adding twice that bound proves (16).

## 9. Interpretation and checks

Equations (7) and (8) use the same local polynomials and elementary phases. Formula (2) resolves a sum over sites in the proof, and the product expansion of (3) leads to a generating function after cancellations. This is how the characterization is proved, and also explains its numerical difficulty. The integrands themselves contain no walk counts, no growing finite-volume partition function, and no oracle for a lattice model. The claim is under the card's finite-characterization option. A demand for an algebraic answer or for a small set of familiar special-function values would be a stronger problem that this argument does not address.

The proof uses elementary planar turning, elementary Fourier orthogonality, subadditivity, and standard convergence and integration theorems. The orientation idea is classical in the loop model, as reviewed in [these lecture notes, discussion of local orientation weights](https://www.phys.ens.psl.eu/~jacobsen/AIMES/AIMES-complete-lecture-notes.pdf#page=110). For context on other integral representations see [Functional integral representations for self-avoiding walk](https://arxiv.org/abs/0906.0922). No external numerical bound, asymptotic exponent or conjectured scaling law enters the proof.

The finite audits in `verify_all.py` check both the packed frequencies and the decoded codes, including direct tests with all possible flag placements in a small box. They check the cycle phases before and after reduction, compare with two path enumerations, and check finite normalization identities. For $m=8/3$ they also check the derivative identities of (6)–(8) through Taylor order 95 at zero, using all spatial degrees that can contribute. They do not certify an improper integral by numerical quadrature. Sections 3–8 give the all-size and convergence arguments.
