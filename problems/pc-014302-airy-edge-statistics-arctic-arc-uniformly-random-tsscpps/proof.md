# Airy statistics on the open TSSCPP arc

**PC-14302 · Proposed Full Solution**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement and strategy

Take a uniform totally symmetric self-complementary plane partition in the cube of side \(A=2n\). Project a lifted surface vertex \((a,b,c)\) to
\[
 x=a-c,\qquad t=b-c .
\]
In the sector \(-n\le t\le0,\ -t\le x\le A+t\), read the Bernoulli paths from right to left as \(P_1,P_2,\ldots\). More precisely, path sites are the left ends of unit horizontal edges on which the lift coordinate \(a\) increases by one. Use linear interpolation in time. Section 2 gives an equivalent definition entirely by starts, steps and endpoints.

Put
\[
 F(u)=u/2+\sqrt{3-3u^2/4},\quad g_n(t)=nF(t/n),\qquad -1<u_0<0,
\]
\[
 l=F'(u_0),\quad q=F''(u_0)/2<0,\quad v=l(1-l),
 \quad s=(v^2/(4|q|))^{1/3},\quad r=(v/(2q^2))^{1/3}.
\]
Thus \(1/2<l<1,\ |q|r^2=s,\ vr=2s^2\).

**Theorem.** For \(T_n(w)=nu_0+rn^{2/3}w\),
\[
 \left(\frac{P_i(T_n(w))-g_n(T_n(w))}{s n^{1/3}}\right)_{i\ge1}
 \ \Longrightarrow\ (\mathcal A_i(w))_{i\ge1}
 \tag{1}
\]
in the topology of uniform convergence on each compact time interval for each finite set of indices. Only indices and times for which paths eventually exist are used. Here \(\mathcal A\) is the stationary Airy line ensemble. Tangent centering gives \(\mathcal A_i(w)-w^2\).

There is also a lattice local limit. Use finitely many distinct limiting times, with **one** integer row per limiting time, \(t_a=T_n(w_a)+o(n^{2/3})\). At these rows take any fixed number \(d\) of sites in total, with distinct limiting spatial coordinates within each row. Index the sites by \(b\), repeating the row and time in the notation. If \((x_b-g_n(t_b))/(s n^{1/3})\to y_b\), then
\[
 (s n^{1/3})^d\,\mathbb P\{\text{every }(x_b,t_b)\text{ is a path site}\}
 \longrightarrow \det[K(w_b,y_b;w_c,y_c)]_{b,c=1}^d ,
 \tag{2}
\]
where
\[
 K(w,y;w',y')=\begin{cases}
 \int_0^\infty e^{(w'-w)z}\operatorname{Ai}(y+z)\operatorname{Ai}(y'+z)\,dz,&w\ge w',\\
 -\int_{-\infty}^0 e^{(w'-w)z}\operatorname{Ai}(y+z)\operatorname{Ai}(y'+z)\,dz,&w<w'.
 \end{cases}
\]
These are the usual space-time correlations of the tiling paths. The theorem concerns neither entrywise convergence of an inverse Kasteleyn matrix in a particular gauge nor collision limits on finer scales.

The equilateral metric is \(dx^2-dx\,dt+dt^2\). In the normalization of [C, Conjecture 3.5](https://arxiv.org/pdf/2012.12623), the similarity mapping the center, side midpoint and vertex to the three specified corners is
\[
 X=-(x-t)/n,\qquad Y=-(x+t)/(\sqrt3 n).
\]
The midpoint is \((n,-n)\) and the vertex is \((2n,0)\). Thus \(X^2+Y^2=4\) on \(x=g_n(t)\). Bounded lattice offsets in choosing a site or the order convention for the graph have no effect. The whole open arc occurs as \(u_0\) varies. Other sectors follow by symmetry.

**Idea.** First compare heights, allowing an additive error much smaller than any fixed positive power of the size. For this we pass through a half hexagon and use a discrete superposition identity on its diameter. Even a unit height error could hide an entire stray top path. We rule that out separately by resampling around a maximum above the circle, including a free-end version of the argument. We can then use the local comparison with two ordinary hexagons from [AH, §3.5](https://doi.org/10.1017/fmp.2024.16). Finally we prove (2) by a log-concavity and anti-concentration argument. Weak convergence alone would not give (2).

**Inputs.** We use [AH, Theorem 3.10 and Proposition 3.13, with Theorem 2.10 and Eq. (2.9) in the published version](https://doi.org/10.1017/fmp.2024.16) only for ordinary regular hexagons of side \(2n\). These give simultaneous height error at most \(n^\epsilon\) for any fixed \(\epsilon>0\) with overwhelming probability, exact freezing outside the \(n^{1/3+\epsilon}\) neighborhood of the liquid region, and the continuous Airy limit with the constants above. Here and below overwhelming means failure \(O_D(n^{-D})\) for every fixed \(D\). We check the shape hypotheses below. For full support we use [the Brownian Gibbs theorem for the Airy line ensemble, Theorem 3.1](https://arxiv.org/pdf/1108.2291). Other standard inputs are the finite four functions theorem, the nonintersecting path determinant lemma, elementary concentration inequalities for sampling with or without replacement and Stirling's bounds. Details of the model-specific applications follow.

**Normalization of the ordinary input.** In published AH (2.10) the argument of the path uses the time multiplier \(\mathfrak r\) but the displayed linear centering lacks that multiplier. Literal use at a fixed \(\mathfrak r\ne1\) would even contradict rigidity. We only need the following specialization of the variable-side hexagon result, Proposition 3.13 and Remark 3.14. For an ordinary side \(2N\) take the large parameter \(M=\operatorname{round}(r^{3/2}N)\) and all three macroscopic side lengths \(2N/M\). These satisfy precisely the boundedness and integrality conditions of that proposition. Use the same relative point of the inscribed circle (translate the hexagon by \((2N,2N)\) for AH's coordinates). In the new units the slope is \(l\), the quadratic coefficient is \(qM/N\), and by (2.9)
\[
 \mathfrak r=r(N/M)^{2/3}=1+O(N^{-1}),\qquad
 \mathfrak s=s(N/M)^{1/3}.
\]
Thus \(\mathfrak r M^{2/3}=rN^{2/3}\), \(\mathfrak s M^{1/3}=sN^{1/3}\), and even the printed subtraction \(lM^{2/3}w\) differs from the true tangent subtraction by \(O(N^{-1/3})\) on compacts before spatial scaling. The point stays uniformly regular. Formally, for a parameter indexed by every integer \(M\), one can partition \(N\) into finitely many residue classes so that \(M\) increases strictly on each, filling unused \(M\) with nearest admissible sides. This is the only Airy specialization used. We use the independent height theorem in the original units.

## 2. Height domains and path laws

In the hexagon \(D=\{|x|,|t|,|x-t|\le A\}\) put \(H=a\). Then the lift is \((H,H-x+t,H-x)\). Along lattice directions \((1,0),(0,1),(1,1)\) the allowed increments are respectively \(\{0,1\},\{-1,0\},\{0,1\}\). These give precisely the lozenge height description. Indeed in each elementary triangle exactly one projected edge is missing from the stepped surface (the lifted step on it is the negative of the sum of two coordinate steps, up to reversal). Pair the two triangles incident to each missing edge. The ordinary outer rim has every edge present, with the lift fixed by the cube. Equivalently at each row the left and right end heights are 0 and \(A\), with the two extreme rows fully occupied. This also gives the converse by lifting the lozenges to coordinate faces. It is the height convention of [AH, §2](https://arxiv.org/abs/2108.12874), up to translation. The row increments mark \(A\) particles. The inequalities
\[
 H(x,t+1)\le H(x,t)\le H(x+1,t+1)
\]
say precisely that each particle moves by 0 or 1, since the height counts particles strictly to the left. Extend a row constantly beyond its ends for this comparison. Thus ordinary paths start packed at \(-A,\ldots,-1\) at \(-A\) and finish packed at \(0,\ldots,A-1\) at \(A\).

Reflection in \(t=0\) exchanges \(b,c\), preserving \(H\). A half domain \(D^- = D\cap\{t\le0\}\) with no further constraints along the diameter can always be reflected. Call the uniform filling of this domain the half law. Reflection in \(x+t=0\) acts on lifts by
\((a,b,c)\mapsto(A-b,A-a,A-c)\), and on the lattice by \((x,t)\mapsto(-t,-x)\). These two reflections generate the required group (their product has order six, its cube is complementation). Accordingly the sector
\[
 S=D^-\cap\{x+t\ge0\}
\]
has the usual outer rim and two pinned rows of vertices along the oblique cut,
\[
 H(k,-k)=n+k,\quad H(k+1,-k)=n+k+1
 \tag{3}
\]
where present. The first follows at fixed vertices. For the second, the difference across the edge from \((k,-k-1)\) to \((k+1,-k)\) is \(2H(k+1,-k)-A-2k-1\), odd and in \(\{0,1\}\). Conversely these pins suffice. Reflect the sector by the group, with the lift transformed as above. At mirror vertices the lifts agree. The only edges crossing a mirror without touching a mirror vertex are the images of the edge just checked, since changes in \(t\) have size at most one and changes in \(x+t\) at most two. The boundary lifts on the rim agree by symmetry. This proves bijectivity, including at the center. Hence the sector law is uniform over the height constraints with (3) and no additional diameter condition.

On row \(-k\) there are \(n-k\) particles from \(k\) to \(A-k-1\), the first from the left being at \(k\) if nonempty. Reading consecutive rows inserts a new leftmost site and moves each existing particle by 0 or 1, by the same inequalities with the left count offset in (3). In particular the law is uniform on strictly ordered Bernoulli walks
\[
 P_i(-(n-i))=n-i,\quad 1\le i\le n,
 \qquad \text{end time }0\text{ free}.
 \tag{4}
\]
The starts and steps already impose the outer bounds. On an interval after their starts, a prefix of paths conditioned on everything else is uniform on nonintersecting bridges above the next path. If the interval includes the free end and that end is left unspecified, it is uniform with free exit. This follows by counting completions in (4).

We recall the finite four functions inequality used several times below. On a finite box of integers, for nonnegative functions satisfying
\[
 f(x)g(y)\le h(x\wedge y)k(x\vee y)
 \quad\text{one has}\quad
 (\textstyle\sum f)(\sum g)\le(\sum h)(\sum k).
\]
For one bit the diagonal terms are immediate. The two cross terms \(u,v\) on the left are each at most \(B=h(0)k(1)\) and their product is at most \(B h(1)k(0)\) by the diagonal inequalities. Expanding \((B-u)(B-v)\ge0\) proves the required sum bound if \(B>0\), and zero is trivial. Sum out one bit at a time by applying this argument with all other coordinates fixed to \(x,y,x\wedge y,x\vee y\), respectively. For general boxes embed each chain as initial segments of a finite set and extend by zero, which works because the image is closed under meet and join.

All our integer arrays have constraints of the form \(z_i-z_j\le b\) with integer constants, together with pins or one-site bounds, including the strict ordering written with gap one. They are closed under coordinatewise minimum and maximum. Ordered boundary data give stochastic ordering of the uniform fillings, including the case of a free exit common to both systems. Indeed for a lower and an upper filling, their minimum is admissible for the lower data and maximum for the upper. Apply the inequality to the two indicators, restricting the lower input and the maximum output to any increasing event. This implies the stochastic inequality and hence a monotone coupling (in the finite transport graph connecting \(x\) to \(y\ge x\), every subset of lower states has mass at most the upper mass of its upward closure, so max-flow min-cut applies). For heights in a common domain, boundary discrepancies at most \(B\) therefore allow comparison from both sides by translating one law vertically by \(\pm\lceil B\rceil\). We need only the two one-sided comparisons. If the boundary data are random, first sample the data, then couple conditional laws on the event of ordered data, using an arbitrary coupling otherwise. This argument never conditions the interior to satisfy a good fluctuation event.

## 3. An ordinary row, the shape, and a quantitative rank bound

At row \(-k\), \(0\le k<A\), write \(u=x+A,\ N=2A-k-1\), so \(0\le u\le N\). Write \(\Delta\) for the positive Vandermonde on increasing tuples. For packed starts \(0,\ldots,h-1\), length \(L\) and increasing targets \(z_j\in[0,L+h-1]\), the path count is
\[
 \det[\tbinom L{z_j-i}]_{0\le i<h,\,1\le j\le h}
 =\frac{\Delta(z)\prod_{i=0}^{h-1}(L+i)!}
 {\prod_j z_j!(L+h-1-z_j)!}.
 \tag{5}
\]
Indeed clearing column denominators gives polynomials of degree at most \(h-1\) after taking out \(L!\), by the falling factorial formula. Evaluate the remaining constant at packed targets starting at 0. The determinant counts by path cancellation.

The ordinary row has weight
\[
 \Delta(u)^2\prod_j w(u_j),\quad
 w(u)=\frac{1}{u!(N-u)!(u+k)!(N+k-u)!}.
 \tag{6}
\]
Use (5) twice, the second time in reverse and with \(x\mapsto-1-x\). The half law at \(k=0\) has the first factor from (5) alone. For a subset \(U\subset\{0,\ldots,N\}\),
\[
 \Delta(U)\prod_{u\in U}[u!(N-u)!]^{-1}
 =\Delta(U^c)/\Delta(0,\ldots,N).
 \tag{7}
\]
This follows by separating pairs. Consequently at the diameter the **holes** have weights \(\Delta\) and \(\Delta^2\) for half and ordinary laws.

Here are useful details establishing the ordinary scale and a bound used later at slowly growing ranks. Under (6) the sites form a projection process onto polynomials of degree below \(A\) times \(\sqrt w\). Indeed orthonormalizing the weighted monomials gives a squared minor, and determinant expansion with site multipliers gives the generating function \(\det(I+\mathrm{diag}(z)\Pi)\) for \(\mathbb E\prod_{u\text{ occupied}}(1+z_u)\), where \(\Pi\) is the projection. In particular a count on a set has mean the restricted trace and variance at most the mean.

Put \(B(u)=(N-u)(N+k-u)\), \(D_0(u)=u(u+k)\). The operator
\[
 B(u)(f(u)-f(u+1))+D_0(u)(f(u)-f(u-1))
\]
is symmetric with weight \(w\) by detailed balance. On degree \(j\) its leading multiplier is \(\lambda_j=j(2N+2k+1-j)\), strictly increasing through \(N\). Thus after conjugation by \(\sqrt w\) its symmetric matrix \(J\), diagonal \(B+D_0\) and off-diagonal \(-a_u=-\sqrt{B(u)D_0(u+1)}\), has \(\Pi=1_{J<\lambda_A}\), \(\lambda_A=3A^2-A\).

For macroscopic \(t/n=U\le0,\ Z=(x-t/2)/n\), set
\[
 b=(2-Z)^2-U^2/4,\qquad d_0=(2+Z)^2-U^2/4 .
\]
At any interior row site with limiting coordinates in the interior of the hexagon, the limiting occupancy is
\[
 \rho=\frac1\pi\arccos\left[\frac{b+d_0-12}{2\sqrt{bd_0}}\right]_{[-1,1]},
 \tag{8}
\]
where brackets clip the argument. Indeed diagonal moments of \(J/n^2\) converge by finite walks to those of the constant-coefficient matrix with symbol \(b+d_0-2\sqrt{bd_0}\cos\theta\) for uniform \(\theta\in[0,\pi]\). Spectra are uniformly bounded and the limiting measure has no atom at 12. Integrating (8) in the row gives the macroscopic height by bounded convergence and the variance bound. The other half follows by reflection. This identifies the ordinary variational limit (or use [AH, Lemma 2.1](https://arxiv.org/abs/2108.12874) for uniqueness).

The discriminant, writing \(E=4+Z^2-U^2/4\), is
\[
 (b+d_0-12)^2-4bd_0=(2E-12)^2-4(E^2-16Z^2)=16Z^2+12U^2-48.
\]
Thus the liquid disk has radius \(\sqrt3\) in the equilateral metric. To see the full gradient criterion, apply the same argument after cyclically permuting the lift coordinates. The three directional edge-presence densities are \(H_x,1+H_t,1-H_x-H_t\) for the scaled limit, by the three increment rules. The row integrals in the rotated charts give these continuous directional derivatives in the interior. All three are strictly between zero and one inside the disk and saturated outside. This verifies [AH, Assumption 2.8](https://doi.org/10.1017/fmp.2024.16) since the circle has only simple tangencies to the six sides and no singularities. On the right for \(-1<U\le0\), \(\rho=0\) beyond \(F(U)\), the height there is 2 in units of \(n\), and the same height holds on the exterior sliver up to the tangency at \(-1\). Denote the scaled height by \(h\). Uniformly for \(U\) in a compact subinterval of \((-1,0)\),
\[
 2-h(F(U)-z,U)=c(U)z^{3/2}(1+O(z)),\quad z\downarrow0,
 \tag{9}
\]
where \(c\) is smooth and positive. Indeed at \(Z_*=F(U)-U/2\) the argument of arccos reaches 1, with derivative \(4Z_* /(1-U^2)^2\) by the discriminant and \(bd_0=(1-U^2)^2\) there. Integrating the square-root expansion gives
\[
 c(U)=\frac{2\sqrt{8Z_*}}{3\pi(1-U^2)}.
\]
As a normalization check \(q=-9/(8 Z_*^3)\) and \(v=3(1-U^2)/(4Z_*^2)\) at \(U=u_0\), hence \(c(u_0)=2/(3\pi s^{3/2})\).

**Rank estimate.** Write \(\sigma=n^{1/3}\). In an ordinary hexagon at such rows, for \(1\le j\le C_0\log n\), the \(j\)-th particle from the right lies above \(g_n(t)-C(j+1)\sigma\) with probability at least \(1-\eta\), for any fixed \(\eta>0\) with suitable \(C\). We include the proof to avoid requiring a uniform-in-rank Airy approximation.

Use the strip of distances \([R\sigma/2,R\sigma]\) to the left of \(g_n\), \(R=C(j+1)\). In a fixed macroscopic neighborhood of the edge the two rates are uniformly positive after division by \(n^2\). The quadratic form of \(J\) is
\[
 \sum a_u|f(u+1)-f(u)|^2+\sum V_u|f(u)|^2,\quad
 V_u=B(u)+D_0(u)-a_u-a_{u-1}
 = n^2(\sqrt b-\sqrt{d_0})^2+O(n).
\]
In the strip, \(\lambda_A-V_u\ge c_1 R n^{4/3}\), since the lower symbol endpoint crosses 12 transversely. Also \(|V_{u+1}-V_u|+|a_{u+1}-a_u|=O(n)\) there by the explicit formulas. Take disjoint blocks of length \(\lfloor\sigma\rfloor\) inside the strip and on each a unit vector sampled from the same smooth nonzero bump supported in the middle half, normalized in counting norm. Its first and second differences have norms \(O(\sigma^{-1}),O(\sigma^{-2})\). Hence for block center \(u_*\)
\[
 \|(J-V_{u_*})f\|\le C_1(n^2/\sigma^2+n/\sigma+n\sigma)\le C_2 n^{4/3}.
\]
The spectral theorem implies \(\|(1-\Pi)f\|\le C_2/(c_1R)\). There are at least \(R/4\) orthogonal such vectors for large \(R,n\), so the expected count is at least \(R/8\). The variance bound and Chebyshev prove the assertion.

## 4. Free diameter and the transfer of height rigidity

**Superposition lemma.** On an interval of consecutive integers take independent samples of sizes \(m,m-1\) with probabilities proportional to \(\Delta\). Sort their multiset union. The odd positions \(z_1,z_3,\ldots,z_{2m-1}\) have probability proportional to \(\Delta^2\) on \(m\)-subsets of that same interval.

To prove this, for ordered slots one has
\[
 \sum_{|I|=m}\Delta(z_I)\Delta(z_{I^c})
 =2^{m-1}\Delta(z_{\rm odd})\Delta(z_{\rm even}).
 \tag{10}
\]
Expand the determinant whose row \(i\) consists of \(1,z_i,\ldots,z_i^{m-1}\) followed by \((-1)^i(1,z_i,\ldots,z_i^{m-2})\). All minor signs agree. Adding and subtracting matching columns separates the two parities, with determinant factor \(2^{m-1}\) in the change of columns. The resulting \(2m-2\) columns each have a factor 2 and the degree \(m-1\) column must serve the odd rows. This gives (10), including ties. Each double slot in the union requires division by two to recover the actual sample weights, as either assignment to slots gives the same pair. Higher multiplicities give zero.

Fix the odd sites \(a_1<\cdots<a_m\). Sum the even Vandermonde on the intervening closed integer intervals with weight \(1/2\) at each endpoint and 1 in each interior. Even-even coincidences contribute zero. By multilinearity this is the determinant of the interval sums of \(1,x,\ldots,x^{m-2}\). The column for \(x^j\) is \(Q_j(a_{i+1})-Q_j(a_i)\) where
\[
 Q_j(x+1)-Q_j(x)=(x^j+(x+1)^j)/2.
\]
The polynomial primitive has leading term \(x^{j+1}/(j+1)\) by triangularity of differencing. Restoring a constant column and subtracting consecutive rows evaluates the determinant as \(\Delta(a)/(m-1)!\). This proves the lemma. The consecutive support and the half weights matter.

We need centering for the individual sample. For any initial interval, the expected counts of the size \(m,m-1\) laws differ by between 0 and 1. Indeed the density of the first \(m-1\) coordinates of a size \(m\) sample relative to the smaller law is proportional to
\(\sum_{z>x_{m-1}}\prod_i(z-x_i)\), decreasing in every coordinate. For the last \(m-1\) coordinates it is proportional to \(\sum_{z<x_1}\prod_i(x_i-z)\), increasing. The smaller law is positively associated by the finite lattice inequality, since each pair factor \(x_j-x_i\) on increasing tuples is log-supermodular (crossing the two choices increases the product under sorting by minimum and maximum). More explicitly the allowed tuples form a sublattice and in a crossed pair the product gain is \(|x_i-y_i||x_j-y_j|\). The four functions theorem gives positive association by putting two increasing events on the two inputs and their intersection on the maximum. Thus the smaller sample lies stochastically between these two projections, proving the count assertion.

Take \(m=A\) and support of size \(2A\). Write \(X,Y\) for the independent counts of holes on a given initial interval and \(Z\) for the odd-slot count. Then \(0\le2Z-X-Y\le1\). By (7) and AH, \(Z\) is within \(n^\epsilon\) of the deterministic ordinary hole count (interval length minus the corresponding \(nh\)) with overwhelming probability. Counts are bounded by \(2A\), so the expectation comparison puts \(\mathbb EX\) within \(n^\epsilon+2\) of that same center for large \(n\). Replace \(X\) by an independent copy \(X'\) using the same \(Y\). Both sums are concentrated, whence \(|X-X'|\le 4n^\epsilon+2\) with overwhelming probability. For example, condition on \(X\), use Markov on the conditional bad probability with threshold \(n^{-2}\), and average \(X'\) on its complement and the bad set. This bounds \(|X-\mathbb EX|\) by \(4n^\epsilon+3\) with overwhelming probability. A union bound gives simultaneous diameter height rigidity under the half law.

Next sample independent diameter data from the half law and the ordinary law. Their restrictions below the diameter conditional on these data are uniform with the same outer rim. Compare heights as in §2, shifting the ordinary heights by the discrepancy bound. Together with ordinary height rigidity this gives simultaneous rigidity under the half law on all of \(D^-\). Finally restrict the half law to \(S\) conditional on its values on \(x+t=0,1\) and the exterior. These layers separate the remaining sites from the exterior, since a lattice edge changes \(x+t\) by at most two. The unpinned part of \(t=0\) is free in both fillings. By ordinary symmetry the macroscopic lift satisfies \(h(k/n,-k/n)=1+k/n\) (reflect the deterministic limit), and the next layer differs by at most \(1/n\) in scaled units. Thus (3) is within \(O(n^\epsilon)\) of the half data with overwhelming probability. Applying height comparison again and decreasing the initial exponent proves
\[
 \max_{(x,t)\in S}|H(x,t)-nh(x/n,t/n)|\le n^\epsilon
 \quad\text{with overwhelming probability for every }\epsilon>0 .
 \tag{11}
\]
Only data on the stated separating layers are needed for the last comparison. In both comparisons the probability of an interior failure in the reference law is averaged over its original data.

## 5. Excluding outliers, including at the free end

We show that for each sufficiently small fixed \(\gamma>0\), with overwhelming probability
\[
 \max_{-n+1\le t\le0}(P_1(t)-g_n(t))<n^{1/3+\gamma}
 \tag{12}
\]
on integer times. Write \(g=g_n\). On \([-n,0]\),
\[
 c/n\le -g''\le C/n,\qquad g'(-n)=1,\quad g'(0)=1/2 .
\]
Take \(p=\lfloor n^{\gamma/4}\rfloor\). By (11) with exponent \(\gamma/8\), when path \(p+1\) exists it is at most \(g+2\), simultaneously. Indeed the height deficit at \(\lceil g\rceil\) counts all sites from there to the right and its limit value is zero. Here \(-t\le g(t)\le A+t\) on the sector.

Suppose a maximum \(M\ge n^{1/3+\gamma}\) occurs at \(t_*\). For the probability estimate we union bound over deterministic pairs \(t_*,P_1(t_*)\), hence \(M\), of which there are \(O(n^2)\). The outer bound \(P_1(t)\le A+t-1\) and Taylor expansion from \(-n\) give \(M\le C(t_*+n)^2/n\). Choose \(L=\lfloor\alpha\sqrt{nM}\rfloor\) with a sufficiently small fixed \(\alpha>0\). Then \(a=t_*-L\ge -n+p+1\) for large \(n\).

If \(t_*+L\le0\), resample the top \(p\) bridges on \([a,b]\), \(b=t_*+L\), holding both ends fixed. Otherwise resample them from \(a\) to 0 with **free** exit. In either case require of the conditioning data only that the lower path is at most \(g+2\) and that each fixed end has top at most \(g+M\). These are necessary on the event being bounded together with the good floor event. In particular we do not condition the resampled paths to attain a maximum.

Dominate the resampling by using packed ends with top \(\lfloor g+M\rfloor\) at each fixed end, keeping the lower path. In the bridge case the common displacement is feasible since \(0\le g'\le1\). First ignore all avoidance and the floor. Sample independent uniform bridges between the packed ends or independent fair walks from the packed starts in the free case. The top mean line is the chord of \(g+M\) with rounding error at most 1, or the line of slope \(1/2\) from the rounded start. In the chord case the gap of \(g\) over its chord is at most \(CL^2/n\) throughout and at least \(cL^2/(2n)\) at the middle. In the free case use \(g(t)-t/2\), whose derivative vanishes at 0 and whose second derivative is \(g''\). Its increase from \(a\) to \(t_*\) is at least \(cL^2/(2n)\) and from \(a\) to 0 at most \(2CL^2/n\). Thus for small fixed \(\alpha\) all means clear the floor by at least \(M/2\), and the top mean at \(t_*\) falls short of \(g(t_*)+M\) by at least \(c_\alpha M\).

For completeness the probability of mutual avoidance without the floor is at least \(\exp[-C'p^2\log n]\). For length \(B\le2L\) and common displacement \(d\), (5) divided by \(\binom Bd^p\) gives
\[
 \prod_{i=0}^{p-1}
 \frac{i!(B+i)!\,d!\,(B-d)!}{B!\,(d+i)!\,(B-d+i)!}
 \ \ge (B+p)^{-p(p-1)}.
\]
For free walks first require all displacements to be \(\lfloor B/2\rfloor\), costing at most a factor \((B+1)^p\) in the denominator. On the other hand the probability of any floor hit, or of the top reaching the proposed value at \(t_*\), is at most \(Cnp\exp(-c_\alpha' M^2/L)\) before conditioning by the binomial or hypergeometric Hoeffding bound. Since
\[
 M^2/L\ge c M^{3/2}/\sqrt n\ge c n^{3\gamma/2},
\]
the lower bound on avoidance still holds up to a factor two upon imposing the floor. This proves feasibility of the dominating data and leaves overwhelming decay for the high value after conditioning. The conditional distribution is uniform as required. Monotonicity and the union bound prove (12). This argument uses no endpoint fluctuation theorem.

## 6. Local comparison and convergence of lines

We give the comparison explicitly to separate the use of the ordinary theorem from any hypothesis on symmetric tilings. Fix \(\delta=1/1000\), and set
\[
 m=\lfloor n^{10\delta}\rfloor,\quad T=\lfloor n^{2/3+20\delta}\rfloor,\quad
 t_0=\lfloor nu_0\rfloor,\quad e=n^{-20\delta}.
\]
Use two ordinary hexagons of side \(2N_\pm\) with \(N_\pm=\lfloor n(1\pm e)\rfloor\), at rows \(t_\pm=\lfloor N_\pm u_0\rfloor\). Translate the ordinary path coordinates by an integer so the translated center \(g_{N_\pm}(t_\pm)\) is within 1 of \(g_n(t_0)\pm n^{1/3-\delta}\). Use the time variable \(a\in[-T,T]\) relative to each center row. Call the three center functions \(G_\pm(a)\) (translated) and \(G_0(a)=g_n(t_0+a)\). Taylor's formula, uniformly over this interval, gives
\[
 G_\pm(a)-G_0(a)=\pm n^{1/3-\delta}
 +q(1/N_\pm-1/n)a^2+O(1+T/n+T^3/n^2).
 \tag{13}
\]
The quadratic difference has the indicated ordering because \(q<0\). Its size at either endpoint is asymptotic to \(|q| n^{1/3+20\delta}\).

For each of the three ensembles, let \(N\) be the appropriate size parameter and \(G\) the corresponding center. By (9), (11) and ordinary rigidity, the position of rank \(m+1\) from the right, in translated coordinates, is
\[
 G(a)-N^{1/3}(m/c(u_0))^{2/3}+o(n^{1/3-\delta})
 \tag{14}
\]
simultaneously with overwhelming probability. Indeed invert (9) at counts \(m+O(n^\delta+1)\), using the two adjacent sites at the particle. The error is bounded by a constant times
\[
 1+n^{1/3}m^{-1/3}(1+n^\delta)+
 n^{1/3}m^{2/3}\big(T/n+(m/n)^{2/3}\big).
\]
The height deficit is the count starting at the test site, in all three models. The test sites are interior to the sector for large \(n\). Changing \(N\) in the depth term costs \(O(e n^{1/3}m^{2/3})\). All these errors and the remainder in (13) are \(o(n^{1/3-\delta})\). The top rank is at most \(G+n^{1/3+2\delta}\) with overwhelming probability, by (12) with \(\gamma=\delta\) and ordinary exact freezing (distance to the arc is comparable to horizontal distance here). Thus the floors (rank \(m+1\)) are ordered throughout and **all** top \(m\) entrance and exit positions are ordered at the two ends, by (13)–(14).

Sample the three exterior data sets independently and condition on them. The uniform bridge comparison of §2 couples the respective top \(m\) curves in order with failure probability smaller than any power. Two ordered couplings can be joined over their common middle marginal. Use arbitrary couplings on bad data. Both translated ordinary systems converge after the scaling in (1) to the same ensemble by AH. In fact \(N_\pm/n\to1\), the integer time errors are bounded, and the difference of centers in (13) is \(o(n^{1/3})\) on bounded rescaled intervals. Linear interpolation preserves the order. On any fixed finite collection of lines and compact interval the two outer laws are tight. In any joint subsequential limit the two systems are ordered with identical laws, hence equal almost surely by checking a countable dense set of times. Their supremum distance therefore tends to zero in probability, which proves (1) by squeezing. Taylor expansion gives the claimed tangent centering.

One consequence used below is that on any fixed finite list of rows within \(O(n^{2/3})\) of \(t_0\), for any \(\eta>0\) and \(C_0<\infty\),
\[
 \mathbb P\{P_j(t)<g_n(t)-C(j+1)\sigma\}<\eta,\quad
 1\le j\le C_0\log n.
 \tag{15}
\]
Use the lower ordinary comparison, (13) in this smaller window and the rank estimate of §3. Constants may depend on the window and \(\eta,C_0\). No simultaneous claim over growing lists is needed.

## 7. From line convergence to lattice correlations

We include details because (2) probes cells of vanishing size and sums over unbounded labels. Throughout this section the finitely many rows are as in (2), indexed without repetition when taking unions over rows. Constants may depend on the limiting times, their separation, and \(d\). The spatial unit in estimates is \(\sigma=n^{1/3}\), or \(s\sigma\) when identifying the final density.

### 7.1. Log-concavity of labelled laws and counts

Let \(p(x)\) be the probability mass function of any selected coordinates of an integer array uniform under the difference constraints of §2. For integer \(b\ge0\), with \(\mathbf1\) the all-ones vector,
\[
 p(x)p(y)\le p(x\wedge(y+b\mathbf1))\,p((x-b\mathbf1)\vee y).
 \tag{16}
\]
Indeed compare the array and a second array shifted by \(b\), with their respective pins (or absolute bounds) shifted too. Minimum and maximum preserve the lower and upper constraints and force the selected coordinates displayed. Apply the four functions theorem on the finite box of remaining coordinates, subtracting \(b\) from the upper output. This works separately in the height and path descriptions.

Here is a useful precise extension of (16). Extend \(\log p\), with value \(-\infty\) at zeros, by affine interpolation on the unit simplices whose vertices are chains in a unit cube (sort the fractional parts, using only vertices of positive barycentric weight). The extension is concave. For a finite list of positive-mass vectors, balance any pair having a coordinate difference at least 2, oriented with the larger coordinate first, using (16) with \(b=1\). This preserves the sum, increases the product weakly and strictly decreases the integer sum of squares. At termination every coordinate has range at most 1. Sort the list coordinatewise by a common sorting network of min-max comparators using \(b=0\). The resulting chain represents the average by exactly the simplex weights, so the interpolated log at the average is at least the average log. This proves the assertion for rational combinations of lattice sites. For a fixed finite collection, all such averages have representing chain vertices of positive mass. The finite union of the corresponding closed faces contains their convex hull by density, and the finite affine interpolants agree continuously on common faces. This gives the assertion for real combinations and, by expanding simplex weights, concavity everywhere on its effective domain.

At one site both a labelled position and a height (thus the count \(A-H\)) have log-concave lattice laws. Their upper tails are log-concave too, e.g. sum the four functions inequality for \(p(x)1_{x\ge k}\) at two thresholds with the same shift, or use that consecutive mass ratios decrease and thus the hazard \(p(k)/\sum_{i\ge k}p(i)\) increases on the support. Consequently, uniformly on the stated finite list of rows, for constants \(C,c>0\),
\[
 \begin{split}
 \mathbb P(P_1(t)>g_n(t)+z\sigma)&\le C e^{-cz}\quad (z\ge0),\\
 \mathbb P(P_j(t)\ge g_n(t)-B\sigma)&\le C_B e^{-c_B j}\quad (j\ge1).
 \end{split}
 \tag{17}
\]
For the first use tightness from (1) to put upper tails at levels \(-K,K\) in scaled units above \(3/4\) and below \(1/4\) respectively, and iterate the ratio bound at that spacing, rounding to integers. For the second the event is that the count at or to the right of \(\lceil g_n-B\sigma\rceil\) is at least \(j\). These counts are tight by (1) applied first to a fixed high rank, since the Airy process at a row has finitely many points above any fixed level almost surely (integrable diagonal there). Use tail 1 at zero and at most \(1/2\) at some fixed rank, then iterate. Absent ranks have probability zero.

### 7.2. A spread estimate for a prefix

We will use a lower bound on how far a selected rank can be raised at a single row while all later coordinates in an ordered list of observations are kept fixed. Fix \(1\le J\le C_0\log n\), \(i\le J\). Take an interval \([t-L,t+L]\) about a sampled row, \(L=\lfloor c_0 n^{2/3}\rfloor\) with fixed \(c_0>0\) sufficiently small that it contains no other sampled row. Suppose rank \(i\) at the two ends is at least \(g_n-C(J+1)\sigma\) with \(g_n\) evaluated at those ends. For \(1\le K\le C'(1+J)^{C'}\), the conditional probability, resampling the top \(i\) as in §2, satisfies
\[
 \mathbb P\{P_i(t)\ge g_n(t)+K\sigma\mid\text{exterior}\}
 \ge \exp[-C''(1+J)^{C''}].
 \tag{18}
\]
The constants are independent of the exterior. To see this, compare from below with no floor and \(i\) consecutive positions at each end with top
\(\lfloor g_n(t\pm L)-(C(J+1)+2)\sigma\rfloor\). The two packed ends are feasible because the common slope tends to \(l\in(0,1)\). They are below the actual ends.

We give the uniform determinant estimate behind (18). Write \(h=i,\ m_0=h(h-1)/2\). Use independent Bernoulli walks of parameter \(l\), then condition on packed targets and avoidance. For a segment of length \(B=L\) or \(2L\) with packed initial sites \(0,\ldots,h-1\), the unconditioned probability of reaching ordered sites \(z\) without intersection equals
\[
 \Delta(z)\,[l(1-l)]^{-m_0}
 \frac{\prod_{a=0}^{h-1}(B+a)!}{((B+h-1)!)^h}
 \prod_{j=1}^h \mathbb P\{\mathrm{Bin}(B+h-1,l)=z_j\}.
 \tag{19}
\]
This is (5) with the step probabilities included. Translate the start as needed. Reversing time and negating positions gives the same formula for the segment ending packed. The factorial ratio is between \((B+h)^{-m_0}\) and \(B^{-m_0}\). Each binomial mass is at most \(C/\sigma\), and at least \(\sigma^{-1}\exp[-C(1+J)^C]\) within \(C(1+J)^C\sigma\) of its mean, by Stirling and the quadratic relative entropy bound on a compact subinterval of \((0,1)\). The interval is applicable for large \(n\) since \(J\le C_0\log n\).

Place the \(h\) increasing middle sites in separate intervals of length \(\sigma\) with gaps \(\sigma\), starting at \(\lceil g_n(t)+K\sigma\rceil\). In (19) each is within the prescribed polynomial times \(\sigma\) of its mean from either end, since \(g_n(t\pm L)-g_n(t)\mp lL=O(\sigma)\). Their Vandermonde is at least \((\sigma/2)^{m_0}\) for large \(n\). Each segment thus costs at least \(\sigma^{-h-m_0}\exp[-C(1+J)^C]\) in probability. Sum the product over at least \((\sigma/2)^h\) middle choices. The full packed-to-packed denominator from (19) is at most \(\sigma^{-h-2m_0}\exp[C(1+J)^C]\) since its Vandermonde is \(\prod_{a<h}a!\). All powers of \(\sigma\) cancel. This proves (18).

### 7.3. A summable bound for the labelled local masses

Choose \(d\) labels at the specified rows, distinct at the same row, ordered by row and then by increasing rank. Let \(J\) be the largest rank chosen. Write \(p\) for the joint mass of the selected positions and use coordinates \(\xi_b=(x_b-g_n(t_b))/\sigma\). We claim that for any fixed box \(|\xi_b|\le B\) and \(J\le C_0\log n\),
\[
 \sigma^d p(x)\le C(1+J)^C e^{-cJ}.
 \tag{20}
\]
To prove this we construct \(d+1\) lattice points with probabilities at least
\(\sigma^{-d}\exp[-C(1+J)^C]\), with scaled coordinates polynomially bounded in \(1+J\), whose scaled simplex contains a ball of radius at least \(1/[C(1+J)^C]\). All polynomial degrees below are fixed independently of \(n,J\).

By (15), (17) and a union bound, with probability at least \(3/4\) the observed coordinates are within \(R=C(1+J)\) of zero in scaled units and the needed prefix ends in §7.2 are above \(-R\) in those units. This involves only a bounded number of observations. Pigeonholing the observed lattice vector gives a base point \(z^0\) in the box with the required probability. Here \(z^a\) denotes scaled coordinates of an actual lattice vector.

For each \(a\), separately under the original law, resample down to the rank of coordinate \(a\) as in (18). Coordinates later in the list are exterior, either at another row or below this prefix. Requiring only that they are in the box and the two ends are high enough has probability at least \(3/4\). For a polynomially bounded \(K_a\) chosen below, (18) then puts mass at least \((3/4)\exp[-C(1+J)^C]\) on \(\xi_a\ge K_a\) with later coordinates still in the box. At the same row the earlier ranks are above this value. At other rows we can and do retain the box condition for **all** observations there since they too are exterior. By (17) we can impose a polynomial upper cutoff on every coordinate losing at most half this mass. Pigeonholing again gives \(z^a\) with the claimed mass.

For clarity about the geometry, choose the witnesses in **decreasing** order \(a=d,d-1,\ldots,1\). Form the matrix with columns \(z^a-z^0\). The entries below the diagonal have absolute value at most \(2R\). Suppose the trailing square on indices \(a+1,\ldots,d\) is \(D\) with polynomially bounded inverse. In the new trailing square the row \(b\) to the right of the diagonal is already bounded by the previously chosen witnesses. Choose \(K_a>R+1+2R\|bD^{-1}\|_1\) with polynomial size, using zero for the last term at \(a=d\). The Schur complement of \(D\) is then at least 1, since the new column below the diagonal is bounded by \(2R\). Its entries above the diagonal, however large, are polynomially bounded after the cutoff and will be used only in subsequent choices. Block inversion proves the induction. Thus the full matrix and its inverse are polynomially bounded, giving the stated ball by mapping the standard simplex.

Take the convex combinations of the given \(\xi\) with this simplex using a total weight \(\tau=1/[C_1(1+J)^{C_1}]\) on the simplex. For sufficiently large fixed \(C_1\) we have \(\tau\le1/2\), the combinations stay in the box of radius \(B+1\), and the polynomial loss in the witness log-masses times \(\tau\) is at most 1. This smaller simplex contains at least \(\sigma^d/[C(1+J)^C]\) lattice sites, by the ball bound and \(J\le C_0\log n\). At each such site §7.1 gives mass at least
\[
 \sigma^{-d} e^{-1}(\sigma^d p(x))^{1-\tau}.
\]
Their total mass is at most \(C e^{-cJ}\) by the second bound of (17) for the coordinate of rank \(J\). Rearranging proves (20).

### 7.4. Identification of the density

For fixed labels, (1) gives weak convergence of the scaled vector, including along the specified moving rows. Its limiting support contains the entire open chamber of strictly ordered coordinates at each row. Indeed choose a finite number of top Airy curves including the observed ones, large enough that with positive probability the next curve is below every target at the sampled times. Such a choice exists by local finiteness above a level. Apply the Brownian Gibbs property after parabolic shift and constant scaling on an interval strictly containing the times. Given this exterior, fill in the missing ranks at the sampled times in strict order above the lower curve. Continuous strictly ordered interpolants above that curve exist by interpolating the positive gaps above it, including the endpoint data. Independent bridges have positive probability in a sufficiently small open tube about these interpolants, and the same holds conditional on avoidance. This proves support.

For the fixed labels, use the concave extension of \(\log((s\sigma)^d p)\) in coordinates scaled by \(s\sigma\). It is uniformly bounded above on compact sets by (20) and interpolation. It is locally bounded below inside the open chamber. Indeed enclose any interior point strictly in a small simplex in the chamber. Small neighborhoods of its vertices each receive mass bounded below by weak convergence and support. Each neighborhood therefore has a lattice site of scaled mass bounded below, since it has \(O(\sigma^d)\) sites. Choose the neighborhoods small enough for every resulting simplex to contain a fixed neighborhood of the point, and use concavity. Finite covers give the local bounds, and one-dimensional secant inequalities on slightly larger balls give local equicontinuity. Every subsequential locally uniform limit after exponentiation is a density of the weak limit on the chamber, by Riemann sums against compactly supported continuous tests. Such a continuous density is unique. This proves local uniform convergence of the scaled labelled masses there.

Sort the specified sites in each row from right to left. Their inclusion event is the disjoint union over increasing rank lists in each row. For \(J>C_0\log n\) the whole remainder is bounded by a sum over the finitely many rows of the count tails in (17), which is \(o(\sigma^{-d})\) on taking \(C_0\) large. Below that cutoff there are at most \(d(1+J)^d\) lists per largest rank, so (20) allows summation of the local limits uniformly on compact subsets of the chamber. The sum of the limiting densities is the Airy factorial density there, by counting the unique ranks at each row and monotone integration. The defining Airy determinantal formula gives the determinant in (2) almost everywhere. Both sides are continuous there, hence they agree everywhere. This finishes the proof.

## 8. Scope and references

The argument applies to a fixed interior arc point, with any fixed finite list of distinct scaled times and the usual distinct-site convention on a row. It does not describe the crossover when the base point itself approaches the free end or side tangency with \(n\). There is no assumption on an asymptotic expansion of the TSSCPP Pfaffian kernel. The finite verifier accompanying this proof checks identities and specializations and is independent of the external asymptotic theorems. It does not certify the analytic proof.

* [Problem and conventions, PC-14302](https://openrsi.foundation/openrsi-physics/commons/p/PC-014302/) and [C, Correlations in totally symmetric self-complementary plane partitions, §2 and Conjecture 3.5](https://arxiv.org/abs/2012.12623).
* [AH, Edge Statistics for Lozenge Tilings of Polygons, II, published article](https://doi.org/10.1017/fmp.2024.16) and [preprint](https://arxiv.org/abs/2108.12874). We use the two ordinary theorems stated in §1. The two-curvature comparison in §6 adapts the method of AH §3.5.
* [Brownian Gibbs property for Airy line ensembles](https://arxiv.org/abs/1108.2291), Theorem 3.1.
* [Asymptotic shapes with free boundaries](https://arxiv.org/pdf/0908.1630), §5.2.4, already discusses the TSSCPP macroscopic shape by symmetry. Our use of symmetry needs the quantitative estimate (11) and the separate outlier estimate (12). For related half-hexagon results see [Lozenge tilings with free boundaries](https://arxiv.org/abs/1408.0417).
* For background on free-end reflection identities see [A reflection principle for nonintersecting paths and lozenge tilings with free boundaries](https://arxiv.org/abs/2508.12135), Theorem 1.3. The consecutive-site decimation used in §4 is proved here. The proof makes no priority claim for the Vandermonde identities in isolation.
