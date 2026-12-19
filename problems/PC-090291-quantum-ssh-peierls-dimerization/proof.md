# Dimer order in the spinful optical SSH chain

## Result

Consider the periodic chain in [PC-90291, proposal 2864](https://github.com/OpenRSI-Foundation/physics-commons/issues/2864).
There are $L$ electrons on $L$ sites, $L$ even, two spin states per site,
and a separate harmonic oscillator on each bond. Write

```math
 B_j=\sum_s(c_{j+1,s}^\dagger c_{j,s}+c_{j,s}^\dagger c_{j+1,s}),
 \qquad \epsilon_j=(-1)^j,\qquad D_L=L^{-1}\sum_j\epsilon_j B_j .
```

The Hamiltonian is

```math
 H_{L,h}=\sum_j\left\{\omega b_j^\dagger b_j
 -[t+h\epsilon_j-g(b_j+b_j^\dagger)]B_j\right\}.
```

**Theorem.** For positive $t,g,\omega$ satisfying

```math
 \boxed{\quad \frac{t\omega}{4g^2}\le 2^{-26},\qquad
                  \frac{\omega}{t}\le 2^{-23}\quad}
 \tag{1}
```

one has

```math
 \liminf_{h\downarrow0}\ \liminf_{\substack{L\to\infty\\ L\ {\rm even}}}
 \ \inf_{\rho\ {\rm ground\ state\ of}\ H_{L,h}}
              {\rm Tr}(\rho D_L)\ \ge\ \frac23 .
 \tag{2}
```

For example take $g/t=1/2,\ \omega/t=2^{-28}$. Strict inequalities
in (1) give an open region. All parameters stay fixed in the limits.

The proof uses a positive measure on **entire oscillator paths**. In a spin
representation, each phonon on a spatial reflection plane can be integrated
out in the expansion in hops across the plane. Its mixed moments have the
right sign even though the instantaneous hopping can be negative. A static
energy estimate and a Brownian fluctuation estimate then control defects
on a two-dimensional space-time torus. The field is introduced only after
this zero-field estimate.

## 1. Units, operators and boundary conditions

Use the energy unit $J=4g^2/\omega$, and put

```math
 a=t/J,\quad \nu=\omega/J,\quad f=h/J,\quad u_j=a+f\epsilon_j .
```

Thus $`0<a\le 2^{-26}`$ and $`0<\nu\le 2^{-23}a`$.
All energies below are in units of $J$. In the oscillator representation
$q=(b+b^\dagger)/\sqrt 2$ change variables to
$`x_j=u_j-\sqrt{\nu/2}\,q_j`$. Including the unitary Jacobian gives

```math
 \mathcal H_C(f)=\sum_j\left\{-\frac{\nu^2}{4}\partial_{x_j}^2
           +(x_j-u_j)^2-\frac{\nu}{2}-x_j C_j\right\}.
 \tag{3}
```

Initially $`C_j=B_j`$. We also use other finite matrices with
$`C_j=C_j^\dagger,\ \|C_j\|\le 2`$. For $B_j$ this norm bound follows
by looking at the one-particle swap for each species.

For each finite $L$ take the domain of the sum of the uncoupled oscillator
number operators tensored with the finite electronic space, transformed by
the coordinate change in (3). For the uncoupled oscillator sum $K$
the oscillator form gives $`\|x_j\psi\|\le c\|(K+1)^{1/2}\psi\|`$
with a finite constant at fixed parameters and volume. Thus the perturbation
has relative operator bound zero. In particular the sum is self-adjoint
on that domain with the same cores, including smooth compactly supported
vectors. Indeed at sufficiently large imaginary spectral parameter the
perturbation times the free resolvent has norm less than one, so the
resolvent exists in both half planes and is compact. Lower bounds and
finite heat traces follow by comparison to a confining oscillator, since
$(x-u)^2-2|x|\ge x^2/2-c(u)$. These arguments also apply after
restriction to any conserved particle sector. There is no phonon cutoff.

For the auxiliary spin ring, use two copies of a two-state system at
each site. With $S^+=|1\rangle\langle0|$ and $`S^-=(S^+)^*`$, put

```math
 C_j=\sum_{s=1}^2(S^+_{j,s}S^-_{j+1,s}+S^-_{j,s}S^+_{j+1,s}).
 \tag{4}
```

Let $E_L(f)$ be the lowest energy on this **unrestricted** spin ring.
Let $E_L^{\rm el}(f)$ denote the original dimensionless energy at
exactly $L$ electrons.

Here are the boundary comparisons we will use.

* Deleting a bond, retaining its oscillator uncoupled, changes either
  ground energy in a fixed sector by at most $1+2|u_j|$. For the lower
  bound complete the square with center $`u_j+C_j/2`$. The shifted
  oscillator has bottom zero after subtracting $\nu/2$, and the
  remaining term is $`-u_j C_j-C_j^2/4`$. For the upper bound use the
  removed oscillator in its free ground state.
* On an open chain (4) is precisely the occupation basis representation
  of the fermionic bonds. Order the modes first by species, then by site.
  An adjacent hop has matrix element $+1$ when allowed. On closing
  the ring, the fermion hop across the seam has the extra sign
  $(-1)^{n-1}$ for a species containing $n$ particles, by counting
  the occupied intervening modes. We use open chains to compare energies
  and keep track of both possible signs in the static estimate below.
* The limit $`e(f)=\lim_{L\to\infty,\ L\ {\rm even}}E_L^{\rm el}(f)/L`$
  exists. For open chains of even length at half filling, concatenation
  of two ground states and a free oscillator costs at most
  $2(a+|f|)$ above the sum. The alternation starts again with the
  same parity. Thus adding this constant to the open energies makes
  them subadditive in $L/2$. They are bounded below linearly by
  the completed square. Dividing a long length into equal fixed blocks
  plus a bounded remainder gives convergence to the infimum of the
  adjusted energies per site. The single seam comparison gives the
  same limit on the periodic chain.

We will show that the unrestricted spin bottom occurs at total occupation
$L$. Consequently the open-chain identification and the two seam costs
will imply

```math
 |E_L(f)-E_L^{\rm el}(f)|\le 2+4(a+|f|).
 \tag{5}
```

## 2. Positive path measure and half filling

Let $`Z_f={\rm Tr}\exp[-\beta\mathcal H_C(f)]`$ for (4). The length
$\beta$ is in inverse dimensionless energy units. For one coordinate
write $\mathcal W_\beta$ for the free loop measure

```math
 \frac{dz}{\nu\sqrt{\pi\beta}}\ {\rm Law}(z+w(s),\,0\le s\le\beta),
 \quad w(s)=W_s-(s/\beta)W_\beta ,
 \qquad {\rm Var}(W_s)=\nu^2 s/2 ,
 \tag{6}
```

where $W$ is Brownian motion starting at zero. The law in (6) is
integrated over $z\in\mathbb R$. Use independent copies on the bonds.
For one species let $U(x)$ be the evolution from 0 to $\beta$
with generator $`\sum_j x_j(s) C_j^{(1)}`$, the first copy in (4),
acting on the left, later times to the left. Then

```math
 Z_f=e^{\nu\beta L/2}\int
 e^{-\int_0^\beta\sum_j(x_j-u_j)^2\,ds}
       ({\rm Tr}\,U(x))^2\ \prod_j d\mathcal W_\beta(x_j).
 \tag{7}
```

The real square makes the normalized integrand a probability measure.
At $f=0$ denote it by $\mathbb P$, with expectation $\mathbb E$.

For clarity, the kernel argument for (7) is as follows. For the matrix
potential $V$ in (3), multiply the free transition density by the
bridge expectation of the ordered exponential of $-V$ along the path
from input to output. This matrix has norm bounded by $e^{c s}$ at
time $s$, since $V\ge-cI$, by differentiation of the squared vector
norm. Bridge concatenation gives the semigroup law, and path reversal
gives adjunction. In its action on functions one can equivalently start
Brownian motion at the evaluation point and use the reversed ordering,
with the factor $R_s$ solving $`dR_s=-R_s V(X_s)\,ds`$.
The semigroup is strongly continuous by the free heat bound and
continuity on compactly supported test functions (use path continuity
on compact sets and the Gaussian heat tail outside). Applying the
Brownian product rule to $`R_s\phi(X_s)`$ for such smooth $\phi$
gives drift $`R_s[(\nu^2/4)\Delta-V]\phi(X_s)\,ds`$.
Integration identifies the generator on the core in Section 1, hence
identifies the semigroup. The trace is the integral of the diagonal
trace, by splitting at half time and taking the squared Hilbert-Schmidt
norm. The free diagonal kernel gives (6). The scalar potential factors
out and the two identical spin evolutions tensor together, yielding
(7). All ordered expansions used below are absolutely integrable.
For example replacing each hop by its norm costs at most
$`\exp(4\int\sum_j |x_j|)`$ even when expanding the four directed,
species-specific terms of (4) separately. This is absorbed by half the quadratic confinement
and a finite constant. For $`c>0`$ the useful free-loop bound is

```math
 \int e^{-c\int_0^\beta x(s)^2\,ds}\,d\mathcal W_\beta(x)
 \le \frac1{\nu\beta\sqrt c}.
 \tag{8}
```

Indeed $\int (z+w)^2\ge\beta(z+\bar w)^2$ with $\bar w$ the time
average. Integrating $z$ gives the same bound times the bridge
expectation if a nonnegative function of $w$ is inserted.

In sectors of occupations $n,m$ in the two copies, replace the square
in (7) by $`{\rm Tr}_n U\,{\rm Tr}_m U`$. Cauchy-Schwarz gives
$`Z_{nm}^2\le Z_{nn}Z_{mm}`$. Taking $\beta\to\infty$ at fixed
$L$ gives $`E_{nm}\ge(E_{nn}+E_{mm})/2`$, using discreteness and
finite heat traces. Flipping all two-state systems of the second species
exchanges $S^+,S^-$, preserves (4), and maps $n,n$ to $n,L-n$.
This proves the assertion preceding (5), including for $f\ne0$.

From here on take $L\ge8$. At zero field a useful lower bound is

```math
 Z_0\ \ge\ e^{\beta L(1/2+a)} .
 \tag{9}
```

Put each species on each even bond in
$(|10\rangle+|01\rangle)/\sqrt2$, take the product over dimers,
and displace the even oscillators from center $a$ to $a+1$.
Odd bonds have vanishing spin expectation. The energy per even bond
including displacement cost is $1-2(a+1)$, which proves (9) by
the variational principle.

## 3. A static estimate with a local defect cost

For the pair $`p_i=(x_{i-1},x_i)`$ let
$d_i$ be the Euclidean distance to $`\{\pm e_1,\pm e_2\}`$
in two dimensions and $\Delta_i$ the distance to $`\{e_1,e_2\}`$.
We claim, for real $x$, the matrix bound

```math
 \sum_j(x_j-a)^2 I-\sum_j x_j C_j
 \ \ge\
 \left[-(1/2+a+2^{12}a^2)L+a^2\sum_j x_j^2+
                  \frac a8\sum_i\Delta_i^2\right]I .
 \tag{10}
```

For one species, in each occupation sector the spin hopping is the
fermionic hopping with one of the two seam signs from Section 1.
Let $A$ be the real symmetric single-particle adjacency matrix with
entries $x_j$ on successive edges, allowing that sign on the last
edge. The energy of $-A$ filled in any sector is bounded below by
$-{\rm Tr}|A|/2$, since the sum of the positive eigenvalues of
$A$ is ${\rm Tr}|A|/2$ by zero trace. This follows by diagonalizing
the one-body matrix and using occupations zero or one. Thus for two
species we may subtract the larger of the two ${\rm Tr}|A|$.
The following bound holds for either sign.

Write $`R_i=\|(|A|-I)e_i\|`$, now using the site basis. We have

```math
 \sum_j x_j^2-{\rm Tr}|A|=-L/2+\tfrac12\sum_i R_i^2,\qquad
 \big|\|p_i\|-1\big|\le R_i .
 \tag{11}
```

The first identity uses $`{\rm Tr}\,A^2=2\sum_jx_j^2`$, and the
second uses $`\||A|e_i\|=\|Ae_i\|`$.
There is exactly one two-step path from $i-1$ to $i+1$, so

```math
 |x_{i-1}x_i|=|(A^2)_{i-1,i+1}|
 \le R_{i-1}+R_{i+1}+R_{i-1}R_{i+1}
```

by expanding the inner product of the two columns of $|A|$
about the identity.

In particular $`d_i\le9(R_{i-1}+R_i+R_{i+1})`$.
To see this put $`r=\|p_i\|`$, and let $u\ge v$ be the two
absolute components. If $`r<1/2`$, use $`d_i\le1+r\le3R_i`$.
If either neighbor has $R\ge1$, use $`d_i\le 2+R_i`$.
Otherwise $r\ge1/2$ gives $u\ge1/(2\sqrt2)$, hence

```math
 d_i\le|1-r|+2v\le R_i+6uv\le R_i+9(R_{i-1}+R_{i+1}).
```

Here $r-u\le v$ and the product of the two neighboring errors
is at most half their sum. Squaring and summing gives
$`\sum_i d_i^2\le729\sum_i R_i^2\le2^{10}\sum_i R_i^2`$.

Choose a closest signed well to $p_i$, and let $I_i$ indicate that
its sign is negative. Then

```math
 x_{i-1}+x_i\le 1-2I_i+\sqrt2\,d_i,\qquad
 \Delta_i^2\le 2d_i^2+8I_i .
```

On expanding the scalar wells $(x_j-a)^2$ in (10), their linear
term is $`-a\sum_i(x_{i-1}+x_i)`$. Using (11) and
$`\sqrt2 a d_i\le 2^{-12}d_i^2+2^{11}a^2`$, the left side of (10)
is bounded below by

```math
 -(1/2+a+2^{11}a^2)L+\sum_i(2^{-12}d_i^2+2a I_i)
 \ \ge\ -(1/2+a+2^{11}a^2)L+\frac a4\sum_i\Delta_i^2 .
```

We used $a\le2^{-11}$. Since
$`\Delta_i^2\ge \|p_i\|^2/2-1`$, reserving $`a^2\sum_i\Delta_i^2`$
for confinement proves (10).

For varying $x(s)$, the full two-species evolution has norm at most
$`\exp(\int\lambda_{\max}(\sum_j x_j(s) C_j)\,ds)`$, by differentiating
the squared norm. Its trace is at most $4^L$ times this bound. Thus
(7), (9) and (10) give, for any path event $F$,

```math
 \mathbb P(F)\le
 4^L e^{\beta L(2^{12}a^2+\nu/2)}
 \int {\bf1}_F\,\exp\left\{-\int_0^\beta
     \left(a^2\sum_j x_j^2+\frac a8\sum_i\Delta_i^2\right)ds\right\}
                   \prod_j d\mathcal W_\beta(x_j).
 \tag{12}
```

This estimate will be used on events repeated throughout space-time.

## 4. Reflections and a chessboard estimate

We now use $L$ a multiple of 8. Put

```math
 n=L,\qquad T=1/\nu,\quad \beta=nT,\quad
 I_k=[kT,(k+1)T]\quad (k\ {\rm mod}\ n)
```

on the time circle. At vertex $(j,k)$ of the $L\times n$ torus
call the triple of paths on bonds $j,j+1,j+2$ **good** if throughout
$I_k$ it stays within sup distance $\delta=1/8$ of one fixed triple
$(1,0,1)$ or $(0,1,0)$. Otherwise call it **bad**, an event
$F_{j,k}$. Endpoints are included. In particular reversal of time or
of the triple preserves the bad test.

We give both reflection arguments for (7) at $f=0$. For a reflection
$\theta$ below, and real bounded functions $P,Q$ on one half,
the unnormalized pairing integrating $`P\,\theta Q`$ is symmetric and
positive semidefinite. In particular it satisfies Cauchy-Schwarz.

**Time.** Reflect at two opposite time cuts. The time origin is arbitrary
by cyclicity of the trace and the cyclic product of free heat kernels
in the finite-dimensional distributions of (6). Condition on the spatial
vectors of endpoint coordinates at the cuts, using the free bridge
densities. The two halves then have the same free measure when both
are read from the first cut to the second. The scalar weights split
between the halves. In the full spin space the evolution on a reversed
path is the transpose, because each instantaneous matrix is real
symmetric. Thus at fixed endpoints the pairing is the matrix inner
product $`{\rm Tr}(M_P^t M_Q)`$, with $M_P$ the integral of the
half evolution times $P$ and the scalar weight, and likewise for
$Q$. Integration over endpoints with positive densities preserves
the assertion.

**Space.** Reflect the site ring through the midpoints of two opposite
bonds. The two cut oscillators belong to neither half. Functions $P,Q$
may use the paths on all bonds internal to their respective halves,
and must omit the cut oscillators. Expand the spin evolution in the
hops on just the two cut bonds. More explicitly, between ordered
insertion times the evolution is the tensor product of the two
internal evolutions. At each insertion choose a cut bond $b$, a
species, and a sign, so that the factor is

```math
 x_b(s)\, S^{\pm}_{\rm left}\otimes S^{\mp}_{\rm right}.
```

There is no permutation sign in this spin representation. For a fixed
list with fixed times the full trace therefore factors into two
half traces times the scalar factors. The spatial mirror followed by
flipping the two-state spins of both species maps every left insertion
to the corresponding right insertion and preserves the internal hopping
rule. It does not reverse time. In detail, write $\gamma$ for an
ordered list, $`0<s_1<\cdots<s_m<\beta`$ for its times and $D_i$
for its left insertions. With $U_-$ the left internal evolution
(both species) define

```math
 A_\gamma(P)=\int P\ {\rm Tr}\!\left[
 U_-(\beta,s_m)D_m U_-(s_m,s_{m-1})\cdots
 D_1 U_-(s_1,0)\right]\,d\mu_- ,
```

where $d\mu_-$ is the product of internal left loop measures including
the weights $e^{-\int(x-a)^2}$. For the empty list use the unbroken
evolution. Relabeling the right paths and conjugating by the above
mirror and flip gives exactly $A_\gamma(Q)$ on the right. The pairing,
up to the common positive zero-point factor, is therefore the sum and
ordered time integral of

```math
 A_\gamma(P)A_\gamma(Q)
 \prod_{b\ {\rm cut}}\int \left(\prod_{i:\,b_i=b} x_b(s_i)\right)
       e^{-\int_0^\beta(x_b-a)^2ds}\,d\mathcal W_\beta(x_b) ,
```

where $b_i$ labels the cut used by insertion $i$.

The remaining coefficient is nonnegative. In fact for a cut bond it
is a positive normalization times a mixed moment of $x(s)$ under
$e^{-\int (x-a)^2}d\mathcal W_\beta$. To see the sign, approximate
the integral in this weight by positive Riemann sums on a circle mesh
containing the insertion times. The free transition kernels give a
Gaussian density with exponent, up to constants,

```math
 -\sum_l\frac{(x_{l+1}-x_l)^2}{\nu^2 h_l}
 -\sum_l h_l(x_l-a)^2 ,
```

where $`h_l>0`$ are the successive mesh lengths. The mean is $a$
and the precision is a weighted graph Laplacian plus a strictly positive
diagonal. Its inverse is entrywise nonnegative, since a negative minimum
of a vector forces a negative entry of its image there. The Gaussian
moment generating function $\exp(m^t y+y^t K y/2)$, with mean $m$
and covariance $K$, has nonnegative Taylor coefficients. This proves
the sign on every mesh. Convergence follows from continuity and dominated
convergence in (6). For instance the integrand is bounded by a polynomial
in $|z|+\sup|w|$ times
$`\exp[-\beta (|z-a|-\sup|w|)_+^2]`$, integrable by the Gaussian maximum
tail. The cut paths are independent under their scalar weights. Summing
and integrating the resulting nonnegative multiples of products of
linear functionals proves spatial positivity. Absolute convergence was
noted after (7). This step is why one must leave the cut paths untested.

**Dissemination.** Fix a starting residue $j_0$ modulo 4. Tile space
by disjoint four-site blocks starting at $j=j_0+4l$. Each test on
such a block uses exactly the three internal bonds. Pair these blocks
with the $n$ slabs to obtain $N=Ln/4$ tiles. In either direction
the number of tiles is even. A reflection in tile boundaries sends
tests to tests and meets the requirements just proved.

If the probability that **all** $N$ tests are bad is at most $p^N$,
$`0<p<1`$, then for any subset $A$ of these tiles

```math
 \mathbb P(\text{all tests in }A\text{ bad})\le p^{|A|}.
 \tag{13}
```

Indeed maximize the ratio of the two sides over subsets, equivalently
over binary marked arrays. Reflecting either half of the array onto
the other gives two arrays whose mark counts sum to $2|A|$.
Cauchy-Schwarz bounds the squared ratio by the product of their ratios,
so both new arrays are maximizers whenever the original one is.
Among maximizers minimize the number of unequal neighboring columns,
counting cyclically. If a change occurs, cut there and opposite.
The two reflected arrays have in total twice the original number of
changes internal to the halves, strictly less than twice the minimum,
a contradiction. Thus all columns agree. Within such maximizers apply
the same argument to rows, which preserves column equality. The final
array is either empty or full, both with ratio at most one. This proves
(13).

## 5. The probability of specified defects

Take $L$ large enough that $aL\ge1$. We show that (13) holds
with $p=2^{-1024}$, uniformly in the residue. Put $r=\delta/2=1/16$.
If a tile is bad, either some internal path has range at least $r$
during the slab, or

```math
 \Delta_{j+1}(s)^2+\Delta_{j+2}(s)^2\ge r^2
 \quad\text{at every time in the slab}.
```

Indeed if both pair distances were less than $r$ at some time, their
common entry would force agreement of the nearest positive wells.
Ranges less than $r$ would then give a good tile throughout. The
pair costs just used are disjoint among tiles of this tiling, up to
time endpoints. In (12) the all-bad indicator times the exponential of
the pair costs is therefore bounded by the product over tiles of

```math
 e^{-aTr^2/8}+
 \sum_{b=j}^{j+2}{\bf1}\{ {\rm range}_{I_k} x_b\ge r\}.
 \tag{14}
```

These factors are invariant under adding constants to the individual
paths. Integrating the starting values by (8) costs at most
$(a\nu\beta)^{-L}=(aL)^{-L}\le1$, leaving independent bridges $w$.

For one bridge and $m\ge1$ specified distinct slabs, we claim

```math
 {\rm Prob}(\text{range at least }r\text{ in each})
 \ \le\ (6e^{-b_*})^m,\qquad b_*=\frac{r^2}{16\nu^2 T}.
 \tag{15}
```

Use (6) and write $\sigma^2=\nu^2/2$.
Either $|W_\beta|\ge nr/2$, of probability at most
$`2\exp[-nr^2/(8\sigma^2 T)]`$, or on each specified slab the
Brownian increment from its initial time must have absolute maximum
at least $r/4$. These increment events are independent with probability
at most $`4\exp[-r^2/(32\sigma^2 T)]`$ each, by reflecting Brownian
motion after first passage of either level and using the normal tail.
Since $n\ge m$, the sum of the two bounds is at most
$`(2^m+4^m)e^{-mb_*}\le(6e^{-b_*})^m`$.
In expanding (14), a bond-slab pair can be selected at most once.
Applying (15) bond by bond and summing the expansion gives

```math
 \mathbb P(\text{all bad})^{1/N}
 \le 4^{4/n}
 \exp(2+2^{14}a^2/\nu)
 \left(e^{-2^{-11}a/\nu}+18e^{-2^{-12}/\nu}\right)
 \le 76 \exp(2-2048) < 2^{-1024}.
 \tag{16}
```

Here $2^{-12}\ge2^{-11}a$,
$2^{-11}-2^{14}a\ge 2^{-12}$, and $a/\nu\ge2^{23}$.
The finite spin entropy and the zero-point constant have both been
included.

Return to the overlapping tests on the entire $L\times L$ torus.
For any set of vertices $A$ one residue class contains at least
$|A|/4$ of them. Applying (13) to just that class gives

```math
 \boxed{\quad\mathbb P\left(\bigcap_{v\in A} F_v\right)
              \le q^{|A|},\qquad q=2^{-256}.\quad}
 \tag{17}
```

## 6. From contours to a macroscopic path average

Give a good vertex $v=(j,k)$ the label
$`\eta_v={\rm sign}(\epsilon_j(x_j-x_{j+1}))`$ on its slab.
This is well defined and constant there. Give bad vertices label $+1$.
Neighboring good vertices agree, by overlap in space or by the shared
endpoint in time. Thus each edge with different endpoint labels touches
a bad vertex.

For any two fixed vertices $u,v$,

```math
 \mathbb P(\eta_u\ne\eta_v)<2^{-50}.
 \tag{18}
```

Here are details of the counting on the torus. The dual edges crossing
changes of label form an even graph, by parity around each primal face.
Decompose it into edge-disjoint simple cycles by successively removing
cycles. A primal path from $u$ to $v$ in case of disagreement has
odd crossing number with at least one such cycle. For length
$`\ell<L`$, a simple dual cycle lifts to a closed simple polygon in the
plane since any nonzero winding requires length at least $L$.
Its bounding box has each side of length at most $\ell/2$, so its
filled polygon projects injectively to a disk. Odd crossing requires
one endpoint inside. A starting dual vertex can therefore be chosen
within periodic sup distance $\ell+1$ of one of the two endpoints.
There are at most $2(2\ell+3)^2\le50\ell^2$ choices. For lengths
$\ell\ge L$ simply allow all $L^2\le\ell^2$ starting points,
including for winding cycles. Allow at most $4^\ell$ walks per start.

For any one cycle choose one bad primal endpoint per crossed edge.
There are at most $2^\ell$ choices, each requiring at least
$\ell/4$ distinct bad vertices because degree is four. Thus (17)
bounds the disagreement probability by

```math
 50\sum_{\ell\ge1}\ell^2 (8q^{1/4})^\ell
 \le \frac{50}{2^{59}-1}<2^{-50},
```

using $\ell^2\le4^\ell$. This proves (18).

Define the space-time quantities

```math
 M=\frac1{\beta L}\int_0^\beta\sum_j\epsilon_j x_j(s)\,ds
   =\frac1{2\beta L}\int_0^\beta\sum_j\epsilon_j(x_j-x_{j+1})\,ds,
 \qquad
 R=\frac1{\beta L}\int_0^\beta\sum_j x_j^2\,ds .
```

The unbounded values in bad regions are harmless because
$\mathbb E R\le64$. Indeed, insert $e^{\beta LR/4}$ into (7).
The norm bound of Section 3 with $`\|C_j\|\le2`$ and

```math
 (x-a)^2-2|x|-x^2/4\ \ge\ x^2/4-8
```

gives, by (8) and $Z_0\ge1$,

```math
 \mathbb E e^{\beta LR/4}
 \le4^L e^{(8+\nu/2)\beta L}(2/L)^L .
```

Jensen's inequality gives the stated bound since $`\beta\ge1,\nu<1`$.

Fix a reference vertex $u$. For any vertex $v$, the probability
that it is bad or has label different from $\eta_u$ is at most
$`P_*=2^{-49}`$ by (17) and (18). Off this exceptional event
$`\eta_u\epsilon_j(x_j-x_{j+1})/2\ge(1-2\delta)/2=3/8`$.
Average over the paths and a uniformly sampled bond and time. The
mean square of $`(x_j-x_{j+1})/2`$ in this average is at most
$\mathbb E R$. Hence Cauchy-Schwarz gives

```math
 \mathbb E|M|\ \ge\ \mathbb E(\eta_u M)
 \ \ge\ \tfrac38(1-P_*)-8\sqrt{P_*}\ >\ \tfrac13 .
 \tag{19}
```

## 7. Selecting the order and taking the limits

In the $x$ coordinates all the field dependence of (7) is in the
quadratic wells. Translation by one site makes $M$ symmetric in law
at zero field. For $`f>0`$, using $`\sum_j\epsilon_j=0`$ and (19),

```math
 \frac{Z_f}{Z_0}
 = e^{-f^2\beta L}\,\mathbb E\cosh(2 f\beta L M)
 \ \ge\ \tfrac12\exp[\beta L(2 f/3-f^2)] .
 \tag{20}
```

The inequality uses $\cosh y\ge e^{|y|}/2$ and Jensen's inequality.

For each fixed $f$ the free energy per site here differs from
$E_L(f)/L$ by $O_f(1/\beta)$ with parameters fixed. Indeed
$E_L(f)\le0$ by the empty spin state and the free oscillators.
At inverse temperature 1, (7), the norm bound and
$(x-u_j)^2-2|x|\ge x^2/2-2(1+a+|f|)^2$, with (8), give
$`Z_f(1)\le C_f^L`$ for a finite $C_f\ge1$ independent of $L$.
Thus

```math
 1\le e^{\beta E_L(f)}Z_f(\beta)\le e^{E_L(f)}Z_f(1)\le C_f^L
 \quad (\beta\ge1).
```

Let $L\to\infty$ through multiples of 8 with $\beta=L/\nu$.
By (5) and the existence of the all-even limit in Section 1, (20)
implies

```math
 e(0)-e(f)\ \ge\ 2 f/3-f^2.
```

Finally in the original, field-independent oscillator representation
$`H_{L,h}/J=H_{L,0}/J-fLD_L`$. For **every** ground-state density
matrix at field $`h>0`$, the zero-field variational principle gives

```math
 {\rm Tr}(\rho D_L)\ge
 \frac{E_L^{\rm el}(0)-E_L^{\rm el}(f)}{fL}.
```

Taking the lower limit over all even lengths first gives at least
$2/3-f$. Then $h\downarrow0$ proves (2).

## Scope and comparison

[Kennedy and Lieb, Phys. Rev. Lett. 59, 1309 (1987)](https://doi.org/10.1103/PhysRevLett.59.1309)
prove exact dimerization for infinitely massive atoms. The static
estimate here is derived directly, with a local remainder suited to
quantum paths. [Weber, Assaad and Hohenadler, Phys. Rev. B 91, 245147
(2015)](https://doi.org/10.1103/PhysRevB.91.245147), in particular
[Eq. (3) and the spinful discussion](https://arxiv.org/abs/1504.05207),
study the optical model by quantum Monte Carlo. Their numerical
conclusions have wider parameter scope than (1).
[Catalogue entry 047](https://github.com/jgmcm/problems/blob/main/catalogue/problems/047_ssh_quantum_phonon_dimerization.txt)
raises the fixed-frequency question and suggests reflection positivity.
The result here concerns the spinful optical choice of the proposal,
with no extra elastic constraint. It establishes a sufficient region
and makes no assertion about weak coupling, spinless fermions, acoustic
modes, uniqueness, or a spectral gap.

The accompanying Python verifier checks rational inequalities and
finite algebraic and combinatorial identities used above. The
continuum argument and the passage to the limits are analytic parts
of the proof.
