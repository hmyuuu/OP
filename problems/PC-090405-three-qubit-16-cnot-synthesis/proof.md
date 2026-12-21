# Sixteen CNOTs suffice for every three-qubit unitary

## Result and scope

Let $`k_3^*`$ be the largest, over $U\in U(8)$, of the minimum
numbers of CNOTs implementing $U$ up to global phase. Arbitrary
one-qubit unitaries are free, every ordered pair of wires is available,
and there are no ancillas, measurements or feedforward. In this
single-copy model of [PC-90405](https://github.com/OpenRSI-Foundation/physics-commons/issues/3515), I obtain

```math
                       14\ \le k_3^*\ \le 16.
```

The upper bound allows one fixed ordered list of 16 CNOTs with variable
one-qubit gates. It uses only the three data qubits. No diagonal, permutation,
or change of basis remains to be performed. Concurrent work by Dong and Fan
([V1, Theorem 1.1](https://doi.org/10.5281/zenodo.25332391)) establishes the
exact unrestricted count $`k_3^* = 14`$ in the same model; accordingly, this
manuscript contributes an independent fixed 16-CNOT universal template
construction together with the sharp 8-CNOT worst-case theorem for $4+4$
block-diagonal unitaries.

The construction starts with a cosine-sine decomposition. The key step is
to choose the **input and output bases of the first qubit jointly**. Two
spectral conditions then hold at once. Each saves one CNOT in a different
outer multiplexor. The reason the conditions must coincide is that otherwise
two determinant curves would give incompatible winding numbers for a
single circle-valued map. This first step alone gives 17.

The second step saves one more gate. It gives an independent synthesis
of **every** $4+4$ block diagonal unitary with eight CNOTs. I represent
two-qubit gates by real rotations in six dimensions. A mod-two
calculation on a sequence of real projective bundles guarantees the
existence of the rotation factors. The calculation is given explicitly
in Section 7 and reproduced by the verifier. Section 8 proves that
the eight-CNOT worst case for block diagonal targets is sharp even
when intermediate gates may mix the branches.

### Comparison

* Concurrent work by [Dong and Fan, V1, Theorem 1.1](https://doi.org/10.5281/zenodo.25332391)
  establishes the exact unrestricted count $`k_3^* = 14`$ in the same
  three-qubit model. Our fixed 16-CNOT template is therefore presented as an
  independent universal construction (not a current unrestricted record
  improvement), alongside the sharp 8-CNOT block-diagonal worst-case theorem
  in Section 8.
* [Shende, Bullock and Markov, Table 1 and Appendix A](https://arxiv.org/abs/quant-ph/0406176v5)
  give the optimized quantum Shannon count 20 and describe the migration of
  two-qubit diagonal factors used below.
* [Krol and Al-Ars, §§4–5](https://arxiv.org/abs/2403.13692v2)
  ([journal version](https://doi.org/10.1103/PhysRevApplied.22.034019))
  get 19. In their accounting the four two-qubit blocks cost $2+2+2+3$
  and the other gates cost $3+4+3$. Here the latter sum first becomes
  $2+4+2$, then the middle of the circuit is synthesized differently.
* [Kang and Oh, Table 1 and Corollary 3.9](https://arxiv.org/abs/2611.37362v2)
  give 17 up to a permutation and diagonal and 19 for the full three-qubit
  task. Here 16 covers the full task. The proof needs no conjecture on
  inverse eigenvalue problems. [Pawlowski, Theorem 5.4](https://arxiv.org/abs/2512.18049v2)
  concerns the real subgroup $\mathrm{SO}(8)$.
* The lower bound is the [Shende–Markov–Bullock dimension bound](https://doi.org/10.1103/PhysRevA.69.062321).
  In brief, modulo phase there are nine initial local parameters. At each
  CNOT the spectator's gate and rotations about $Z$ on the control and
  $X$ on the target commute through it. Thus a local layer modulo this
  commuting subgroup costs at most four more real parameters, using local
  smooth charts for the quotient and absorbing the commuting part into
  the next layer. With 13 CNOTs this gives at most 61, below 63. A smooth
  image of lower dimension has measure zero by covering compact coordinate
  boxes by small cubes. Finitely many choices of CNOTs cannot cover the
  projective unitary group. Full differential rank at 14, as studied in
  the proposal, leaves global coverage undecided.

## 1. The two spectral tests

Write $X,Y,Z$ for the Pauli matrices and $H$ for the Hadamard. The
first qubit is the pivot. Use matrix multiplication order, with the right
factor acting first. For a nonsingular matrix set
$\mathcal P(M)=M(M^\dagger M)^{-1/2}$, its unitary polar factor.

Choose arbitrary input and output frames on the pivot. In these frames
write the target as

```math
       U'=\begin{pmatrix}A&B\\ C&D\end{pmatrix}.
```

For now take $A,B$ invertible. Then

```math
 U'=\mathrm{diag}(L_0,L_1)
    \begin{pmatrix}Q&iS\\iS&Q\end{pmatrix}
    \mathrm{diag}(R_0,R_1),                                  \tag{1}
```

where $Q,S$ are positive diagonal, $Q^2+S^2=I_4$, and the four
outside blocks are unitary. Indeed take an SVD $`A=L_0 Q R_0`$.
The row and column norm identities give $`B=iL_0 S R_1`$ and
$`C=iL_1 S R_0`$ with unitary $`R_1,L_1`$. Here $S$ is invertible
by the assumption on $B$, and column orthogonality gives $`D=L_1 Q R_1`$.
The center of (1) is $`H_p M H_p`$ with
$`H_p=H\otimes I_4`$ and $M=\mathrm{diag}(Q+iS,Q-iS)$.

Define the relative operators

```math
 V=L_0 L_1^\dagger=i\mathcal P(A)\mathcal P(C)^\dagger,\qquad
 W=R_0^\dagger R_1=-i\mathcal P(A)^\dagger\mathcal P(B).             \tag{2}
```

These are continuous even at repeated singular values. For $T\in U(4)$
the test is

```math
       f(T)=\mathrm{Im}\frac{(\mathrm{tr}T)^2}
                                      {\sqrt{\det T}}=0.             \tag{3}
```

Either sign of the square root gives the same zero set. Passing (3)
means that, up to a scalar, the spectrum can be listed as
$e^{iu},e^{-iu},e^{iv},e^{-iv}$.
Indeed, divide by a fourth root of the determinant. The normalized trace
is real or purely imaginary, and a further factor of $i$, if needed,
makes it real with determinant still one. For a unitary of determinant
one the elementary symmetric functions satisfy
$`e_{4-j}=\overline{e_j}`$, by taking complementary subsets of the
eigenvalues. Thus the characteristic polynomial is real. Nonreal roots
pair with their conjugates and both $1,-1$ have even multiplicity if
present. The converse follows immediately.

## 2. Why passing both tests suffices

For $`T_0,T_1\in U(4)`$, write $`T_0T_1^\dagger=E\Delta^2 E^\dagger`$
with $\Delta$ diagonal unitary. Then

```math
 \mathrm{diag}(T_0,T_1)=(I_2\otimes E)
    \mathrm{diag}(\Delta,\Delta^\dagger)(I_2\otimes F),
 \qquad F=\Delta E^\dagger T_1.                                    \tag{4}
```

When (3) holds for $`T_0T_1^\dagger`$, label the eigenvectors by
the two remaining bits $b,c$ and choose the square roots so that

```math
    \Delta_{bc}=\exp i\big(p+(-1)^b q+(-1)^{b+c}r\big).
```

For eigenvalues with common phase $e^{2ip}$ and paired angles $u,v$,
take $q=(u+v)/4,\ r=(u-v)/4$. This is just a choice of columns of $E$.

Let $Z(t)=e^{itZ}$ on the pivot and let $`N_b,N_c`$ denote CNOTs
onto the pivot from the indicated bits. Put

```math
       J=Z(p)N_b Z(q)N_c Z(r),\qquad
       P=\mathrm{diag}(I_4,Z\otimes Z).
```

On the $bc$ sector, commuting the two flips to the right leaves
$Z(p+(-1)^b q+(-1)^{b+c}r)X^{b+c}$.
As $XH=HZ$, we have exactly

```math
       \mathrm{diag}(\Delta,\Delta^\dagger) H_p=J H_p P.     \tag{5}
```

The correction $P$ is block diagonal on the pivot.

Apply (4)–(5) to $`\mathrm{diag}(L_0,L_1)H_p`$ and to
$`\mathrm{diag}(R_0^\dagger,R_1^\dagger)H_p`$, taking the
adjoint for the right side of (1). The two tests needed are precisely
those on $V,W$. With subscripts $\ell,r$ on the two sets of factors,
the result is

```math
 U'=(I_2\otimes E_\ell)J_\ell H_p
     \underbrace{P(I_2\otimes F_\ell) M (I_2\otimes F_r^\dagger)P}_{K}
     H_p J_r^\dagger (I_2\otimes E_r^\dagger).                       \tag{6}
```

The entire $K$ is block diagonal. Apply (4) to it without a spectral
restriction. Four arbitrary angles have the expansion
$a+(-1)^b d+(-1)^{b+c}e+(-1)^c h$, by the four orthogonal sign
vectors. Thus its diagonal multiplexor is

```math
                  Z(a)N_b Z(d)N_c Z(e)N_b Z(h)N_c.                  \tag{7}
```

The total flip is zero. The two $P$'s in (6) cost nothing extra,
since (4) was applied to $K$ including them.

This leaves four two-qubit unitaries on $b,c$, separated only by
gates that preserve the computational labels $b,c$. Section 5 proves
that a two-qubit unitary uses two CNOTs up to a diagonal on its left,
or three in full. Starting at the right, commute each of the first
three extracted diagonals left to the next two-qubit unitary and
multiply it in. Implement the last unitary in full. The count is

```math
                   2+4+2 + 2+2+2+3 =17.                            \tag{8}
```

This proves the intermediate bound independently of Sections 6–7.

For the improvement, return to (6). Implement $E_\ell$ up to a
diagonal on its **right** (apply the extraction to its adjoint),
and $E_r^\dagger$ up to a diagonal on its **left**. Both diagonals
commute inward through the pivot gates and are included in $K$.
This still leaves a completely general block diagonal unitary.
Use the eight-CNOT lemma in Sections 6–7 on this modified $K$.
With $`t=\mathrm{CNOT}_{b,c}`$, $`u=\mathrm{CNOT}_{p,b}`$, where
the subscript $p$ denotes the pivot, the entire list in matrix
multiplication order is

```math
 \boxed{t\ t\ N_b\ N_c\quad
        t\ u\ t\ u\ t\ t\ u\ t\quad
        N_c\ N_b\ t\ t}.                                            \tag{8a}
```

Arbitrary one-qubit layers are allowed between and outside the gates.
The total is $4+8+4=16$. Undoing the frame choices is free.

## 3. Simultaneous vanishing

Use input ket line $x\in\mathbb{CP}^1$ and output **bra** line
$y\in\mathbb{CP}^1$, with their complex orientations. Each projective
line is a sphere. Locally choose unit representatives $x,y$ and
complete them as first column and first row of determinant-one unitary
frames, respectively. In particular $`x^\perp=(-\bar x_1,\bar x_0)^t`$.
Then $`A=(y\otimes I_4)U(x\otimes I_4)`$, with $B$ given by
replacing $x$ by $x^\perp$. Let

```math
 \mathcal A=\{\det A=0\},\qquad \mathcal B=\{\det B=0\},\qquad
 \Omega=(\mathbb{CP}^1\times\mathbb{CP}^1)
                   \setminus(\mathcal A\cup\mathcal B).
```

In homogeneous coordinates the first equation has bidegree $(4,4)$.
The second is its pullback by the orientation-reversing antipodal
map on the $x$ sphere.

For a dense set of targets the first equation cuts out a smooth
connected curve with nonvanishing differential, the second does too
as a real surface, and the two meet in at most finitely many points.
Section 4 proves these assertions and the slice properties used below.
Fix such a target.

On $\Omega$ put $a=\det\mathcal P(A)$, $b_0=\det\mathcal P(B)$,
and $u_0=\det U$. The determinants of the frames are one. Taking
determinants in (1) gives

```math
 \det\mathcal P(C)=u_0/b_0,\qquad
 \det V=a b_0/u_0,\qquad \det W=b_0/a .
```

Fix $\rho^2=u_0$ once. Choose a local square root $s^2=b_0/a$.
Use the real pair

```math
     F=\mathrm{Im}\frac{\rho(\mathrm{tr}V)^2}{a s},
       \qquad G=\mathrm{Im}\frac{(\mathrm{tr}W)^2}{s}. \tag{9}
```

These are the two tests with linked signs. Changing $s$ negates
both. Rephasing $x,y$ by $e^{i\xi},e^{i\eta}$ multiplies
$a,b_0$ by $e^{4i(\eta+\xi)},e^{4i(\eta-\xi)}$, respectively,
and $V,W$ by $e^{2i\eta},e^{-2i\xi}$, respectively. Hence
$s\mapsto e^{-4i\xi}s$ preserves both entries and the other choice
negates both.

Assume there is no simultaneous zero. On all of $\Omega$ we can
then define a continuous map to the circle by

```math
                    h=\frac{(F+iG)^2}{F^2+G^2}.                    \tag{10}
```

Around a point of $\mathcal A\setminus\mathcal B$ take a small
normal circle oriented so that $\det A$ has winding $+1$ in
local frames extending over the disk. The winding of $b_0/a$
is $-1$, so the continued square root returns with opposite sign.
The nonzero complex number $F+iG$ consequently changes its argument
by an odd multiple of $\pi$. Thus $h$ has **odd** winding on
the circle. The same holds around $\mathcal B\setminus\mathcal A$
using $\det B$ for the positive normal orientation.

Each surface with the finitely many intersection points removed is
path connected. The winding on positive normal circles is therefore
a single integer $m_A$ on the first and $m_B$ on the second.
Indeed the circles deform along any such path using local coordinates
with determinant as normal coordinate. Frame changes multiply that
coordinate by a smooth unit phase, preserving its orientation.

Now restrict (10) to two punctured spheres.

* Fix a generic $x$ and vary $y$. The two determinants each have
  four distinct simple zeros, disjoint from one another. Both are
  holomorphic in homogeneous $y$ before normalization. Hence the sum
  of the windings on small positively oriented circles is
  $`4m_A+4m_B`$.
* Fix a generic $y$ and vary $x$. Again there are four simple
  zeros of each kind, disjoint. Only the second determinant reverses
  complex orientation. The sum is $`4m_A-4m_B`$.

On either punctured sphere the sum is zero. For example, cut the sphere
with the small open disks removed along connecting arcs to a disk.
The map on its boundary has winding zero since it extends over the
disk, and the two copies of each arc cancel. The two equations force
$`m_A=m_B=0`$, contradicting oddness. This proves the required
simultaneous vanishing in $\Omega$.

## 4. Genericity and extension to all targets

Here are details justifying the geometry in Section 3. We use two
elementary measure facts for smooth maps in coordinate charts.
Lower-dimensional images are null, by the cube argument of the lower
bound. For a map between spaces of the same dimension $d$, the
critical values are null as well. On a compact box subdivide into
cubes of side $\delta$. In a cube containing a critical point, expand
there to first order. The image lies within $O(\delta^2)$ of a
disk of radius $O(\delta)$ in a hyperplane, by bounded second
derivatives. Its volume is $O(\delta^{d+1})$, so the sum tends to
zero. Countably many boxes suffice.

### Smoothness and finite intersection

In the space of triples $(U,x,y)$, of real dimension $64+4$,
the strata with

```math
                 k=\dim\ker A,\qquad l=\dim\ker B
```

are smooth of real codimension $2(k^2+l^2)$ when nonempty.
To see this use local frames and let $T$ be the image of the first
input four-plane under $U'$. Write $`F_0,F_1`$ for the two output
four-planes. Then $\dim(T\cap F_1)=k$, and
$\dim(T\cap F_0)=l$ since $T^\perp\cap F_1$ is the orthogonal
complement in $F_1$ of the projection of $T$ onto $F_1$.
Choose these two intersections, then choose the remaining
$r=4-k-l$ plane in the quotient by their sum, requiring it to
meet the two quotient summands trivially, an open condition.
The complex dimension is

```math
             k(4-k)+l(4-l)+4r=16-k^2-l^2 .
```

These are smooth coordinates in Grassmannian charts, where a plane
near a fixed one is the graph of a matrix, and constant-rank kernels
depend smoothly on the matrix. Passing from $U'$ to $T$ is a
submersion, since local orthonormal bases of the plane and its
complement give smooth local lifts. This proves the codimension claim.

Thus for almost every $U$ no point has $k\ge2$ or $l\ge2$.
The stratum $k=l=1$ has real dimension 64. Its projection to
$U(8)$ has discrete fibers at regular values by the inverse function
theorem, and hence finite fibers there once higher defects are excluded,
since the common zero set is compact. The two measure facts above
justify both exclusions.

At $k=1$ take unit right and left null vectors $v,w$ of $A$.
The derivative of $\det A$ in direction $E$ is a nonzero scalar
times $w^\dagger E v$ by the adjugate formula. Varying the input
column and output row in local complex coordinates gives directions
$B,C$, up to multiples of $A$ and nonzero factors. Therefore a
singular point of the first equation would require

```math
                     w^\dagger Bv=w^\dagger Cv=0.                  \tag{11}
```

These impose four further real conditions on each $k=1$ stratum.
Indeed $B^\dagger w,Cv$ are unit vectors by unitarity. Keeping $A$
fixed, right multiplication of $U'$ by $`\mathrm{diag}(I_4,T_1)`$
and left multiplication by $`\mathrm{diag}(I_4,T_2)`$ rotate the
two vectors independently by arbitrary unitaries, preserving the
stratum. At orthogonality each inner product has differential onto
$\mathbb C$, by perturbing the vector toward either complex direction
along its orthogonal test vector. The null vectors can be chosen smoothly
locally from $A$. Hence the exceptional triples have dimension at most
$68-2-4=62$, so their projection is null. This proves smoothness
with nonzero differential. The antipodal substitution gives the
corresponding assertion for $\mathcal B$.

### Connectedness and slices

Let $p(x,y)=\det A$ in unnormalized homogeneous coordinates.
For the targets just obtained it is a nonzero bihomogeneous polynomial
of bidegree $(4,4)$ with nonsingular zero set. It cannot vanish on
a whole coordinate fiber. Otherwise the corresponding linear factor
divides $p$, and the remaining factor has degree four along the fiber
and so vanishes somewhere there. The product would be singular.

Both projections of $\mathcal A$ are thus finite. On each component
they are nonconstant holomorphic maps of compact smooth complex curves,
with only finitely many critical points since zeros of the derivative
are isolated. Away from the critical values there are four simple
roots in the other variable, by the fundamental theorem of algebra.
The same slice counts apply after the antipodal substitution. Discard
also the projections of the finite intersection to obtain the slices
used in Section 3.

For completeness, suppose $\mathcal A$ is disconnected. Split its
components into two nonempty groups. Over regular $x$ the four
$y$-roots split accordingly into nonempty sets $`S_1,S_2`$ of
constant sizes, since each component projects openly and compactly onto
the sphere. Choose an affine coordinate on the $y$ sphere with infinity
avoiding all roots over the finitely many critical values of $x$.
On regular fibers with finite roots the function

```math
                      g(x)=\prod_{s\in S_1,\ t\in S_2}(s-t)^{-1}
```

is single valued and holomorphic since permutations within groups do
not change it. At a critical value it stays bounded because roots from
different groups cannot meet. At a fiber containing infinity exactly
one root tends to infinity and the others remain finite and distinct,
so $g$ tends to zero. Such a fiber exists by degree four in $x$.
The bounded isolated singularities are removable. This gives a
holomorphic function on a sphere with a zero and a nonzero value,
contrary to the maximum principle. This proves connectedness, also
for $\mathcal B$ by the antipodal substitution.

### Closure

The exclusions have measure zero, so the good targets are dense.
The circuits of (8) and (8a) have fixed CNOT orders, using the
constructions below. With all one-qubit gates allowed in every
gap, including the ends, each image is compact as a continuous image of
a finite product of $U(2)$'s. A global phase can be included in
one gate. The image contains the dense set just proved and therefore
all of $U(8)$. In particular the proof does not require finding
nonsingular frames at exceptional targets. This gives a universal
template, without a claim of an efficient parameter solver.

## 5. Two-qubit synthesis details

We include the argument behind the two-CNOT test of
[Shende, Bullock and Markov, Proposition III.3](https://arxiv.org/abs/quant-ph/0308045).
Normalize a two-qubit gate $T$ to determinant one by a scalar. Put
$J_0=Y\otimes Y$ and
$`\tau(T)=\mathrm{tr}(T J_0 T^t J_0)`$, with ordinary transpose.
We show that real $\tau(T)$ suffices for two CNOTs.

Take the four real Bell vectors
$(|00\rangle\pm|11\rangle)/\sqrt2,(|01\rangle\pm|10\rangle)/\sqrt2$
and multiply each negative eigenvector of $J_0$ by $i$.
The resulting unitary basis matrix $B_0$ satisfies $`B_0 B_0^t=J_0`$.
In this basis local $SU(2)\otimes SU(2)$ acts as $SO(4)$.
Indeed $aYa^t=Y$ for $a\in SU(2)$, so the transformed matrices
are unitary and complex orthogonal, hence real with determinant one.
The map has full six-dimensional differential since
$A\otimes I+I\otimes B=0$ for traceless $A,B$ forces both zero
by partial traces. The image is an open subgroup of the connected
$SO(4)$ and is therefore all of it. Connectedness also follows by
reducing orthogonal matrices of determinant one by plane rotations.

Write $`T'=B_0^\dagger T B_0`$. The symmetric unitary $T'T'^t$
has trace $\tau(T)$. Its real and imaginary parts are commuting
real symmetric matrices, so a real special orthogonal change of basis
diagonalizes it in any chosen order (adjust a column sign if needed).
Consequently two gates in $SU(4)$ with the same such spectrum differ
by local gates on the left and right. Indeed first align the symmetric
products by left multiplication, after which the right quotient is
unitary and orthogonal with determinant one.

For real trace, the complementary-subset argument in Section 1 gives
eigenvalues $e^{\pm iu},e^{\pm iv}$. The gate
$\exp(i(\alpha X\otimes X+\beta Z\otimes Z))$ is diagonal in the
chosen basis with all four sign combinations in its exponents. Its
symmetric product has this spectrum for
$\alpha=(u+v)/4,\ \beta=(u-v)/4$. The gate is a CNOT from $b$
to $c$, the local $e^{i\alpha X}\otimes e^{i\beta Z}$, and the
same CNOT again, by Pauli conjugation. This proves the sufficiency.

For extraction on the left let $D(t)=\exp(it Z\otimes Z)$.
Since $J_0$ commutes with $D(t)$, cyclicity gives
$\tau(D(t+\pi/2)T)=-\tau(D(t)T)$.
By continuity some $D(t)T$ passes the real-trace test, leaving only
the diagonal $D(-t)$ on the left.

For the last gate use $E(N)=\exp(i\pi Z\otimes N/4)$ for a unit
Pauli direction $N=\mathbf n\cdot(X,Y,Z)$, $`\|\mathbf n\|=1`$.
This costs one CNOT since $N$ can be rotated to $Z$ locally and
$D(\pi/4)$ equals a controlled $Z$ up to local phases, as seen
from its four entries. Moreover $E(-N)=(-i Z\otimes N)E(N)$.
For $a,b\in U(2)$ the identity $aYa^t=(\det a)Y$ gives
$\tau((a\otimes b)T)=\det(a)\det(b)\tau(T)$.
Thus the two endpoint traces for $E(N)T,E(-N)T$ are negatives.
Vary $N$ continuously to its antipode to find a real trace.
Implement $E(N)T$ with two CNOTs and undo $E(N)$ with one.
All pair CNOTs can use the same direction, and all discarded global
phases are free.

## 6. Eight CNOTs for an arbitrary block diagonal unitary

**Lemma.** For any $`K_0,K_1\in U(4)`$, the gate
$`\mathrm{diag}(K_0,K_1)`$ has a circuit with ordered CNOTs
$`t\,u\,t\,u\,t\,t\,u\,t`$ as defined in (8a).

### Rotations and gates

We need the two-qubit six-dimensional rotation representation
(see also [Havel and Doran](https://arxiv.org/abs/quant-ph/0403136)).
The following direct Lie algebra description avoids any choice of
sign for a lift. Let $\mathbb R^6=D\oplus D^\perp$ have ordered
orthonormal bases $`e_1,e_2,e_3`$ and $`f_1,f_2,f_3`$ in its two
summands. Set $`(\sigma_1,\sigma_2,\sigma_3)=(X,Y,Z)`$. Identify
real bases of $\mathfrak{su}(4)$ and $\mathfrak{so}(6)$ according
to the table

```math
\begin{array}{c|c}
 -i\sigma_j\otimes I/2 & e_j\times(\cdot)\text{ on }D\\
 -i I\otimes\sigma_k/2 & f_k\times(\cdot)\text{ on }D^\perp\\
 -i\sigma_j\otimes\sigma_k/2 & e_j f_k^t-f_k e_j^t .
\end{array}                                                        \tag{12}
```

The first two kinds act by zero on the other summand. The correspondence
preserves brackets. Indeed the first two triples commute with one
another and act by the ordinary cross products on the respective
indices of the third kind. For the third kind $C_{jk}$, writing
$`A_j,B_k`$ for the first two, both brackets equal

```math
 [C_{jk},C_{lm}]=\delta_{jl}\sum_n\epsilon_{kmn} B_n+
                  \delta_{km}\sum_n\epsilon_{jln} A_n
```

by Pauli multiplication or elementary matrix multiplication.

Pair exponentials via (12), and pair their products in the same order.
Paired products give identical conjugation actions under the
identification, since conjugation by $\exp T$ is $`\exp([T,\cdot])`$.
Every special unitary is such an exponential by diagonalization and
adjusting a logarithm by multiples of $2\pi i$ to have trace zero.
Thus we may choose rotations $`Q_0,Q_1\in SO(6)`$ for $`K_0,K_1`$
after removing scalar phases. Realizing these rotations by paired
gates suffices. Indeed unitaries with the same conjugation action on
$\mathfrak{su}(4)$ differ by a scalar, since their quotient commutes
with every traceless matrix. Separate block scalars are a free diagonal
on the pivot.

The three gate rules we use follow from (12).

1. Common local gates on $b,c$ realize all rotations preserving
   $D$ and its orientation, namely $SO(3)\times SO(3)$.
2. A quarter turn in a plane spanned by a unit vector of $D$
   and a unit vector of $D^\perp$ costs one $t$. Local rotations
   reduce it to $\exp(\pm i\pi Z\otimes Z/4)$.
3. The rotation $I-2\Pi_L$, where $\Pi_L$ is orthogonal projection
   onto any two-plane $L\subset D$, is a half turn in $D$.
   Applied only on branch 1 it costs one $u$, since the gate there
   is a Pauli direction on $b$ times a scalar. Rotate the target
   basis of the CNOT and use a pivot phase.

Call a move of three-planes an **exchange** if it removes a line in
the current plane and replaces it by a line perpendicular to that
plane, leaving the other two dimensions fixed. The relation is
symmetric. For a common prefix product $G$ in matrix order, the
current plane is $G D$. Appending a quarter turn on the right
performs any desired exchange by pulling its lines back by $G^{-1}$.
The two signs give opposite induced orientations on the new plane.
Similarly appending a branch-1 half turn gives a factor $I-2\Pi_L$
in the relative product for any $L\subset G D$, since the appended
rotation is conjugated by $G$ when moved to the left of that prefix.
More explicitly if the branches so far are $G,TG$, appending the
conditional $J$ yields $G,T(GJG^{-1})G$.

Put $`R=Q_1Q_0^{-1}`$. It therefore suffices to find five exchanges

```math
 D=H_0\longrightarrow H_1\longrightarrow H_2\longrightarrow H_3
        \longrightarrow H_4\longrightarrow H_5=Q_0 D
```

and two-planes $`L_1\subset H_1,\ L_2\subset H_2,\ L_3\subset H_4`$
such that

```math
             R=(I-2\Pi_{L_1})(I-2\Pi_{L_2})(I-2\Pi_{L_3}).          \tag{13}
```

Choose the sign of the last quarter turn to agree with the orientation
from $Q_0$. Then $G^{-1}Q_0$ preserves the oriented $D$, and
appending it costs no CNOTs. This gives precisely the stated order.

For the two middle exchanges it is sufficient that
$`\dim(H_2\cap H_4)\ge1`$. Keep one common line, and in its orthogonal
complement write the remaining two-planes as
$`\langle a_1,a_2\rangle`$ and
$`\langle\cos\theta_j\,a_j+\sin\theta_j\,b_j:j=1,2\rangle`$
with an orthonormal four-frame. This follows by taking an SVD of
the projection between the two-planes and normalizing the orthogonal
remainders, completing arbitrarily at zero sine. Use
$`\langle a_1,b_1\rangle`$ as intermediate two-plane. Each step
is an exchange, including when an angle is $0$ or $\pi/2$.

### Equations for the three half turns

First suppose $I-R$ invertible. Put $S=(I-R)^{-1}$, so
$S+S^t=I$ by orthogonality. Seek planes satisfying

```math
\begin{aligned}
 &(S-S^t)|_{L_i\times L_i}=0 &&(1\le i\le3),\\
 &S|_{L_i\times L_j}=0 &&(i>j),\\
 &\det(H_2\longrightarrow H_4^\perp)=0 . &&
\end{aligned}                                                       \tag{14}
```

Here the first two lines use the bilinear form $v^t S w$ or its
skew part, and the last uses orthogonal projection. The last condition
gives the desired common line. To verify the others, concatenate
orthonormal column frames $B_i$ of $L_i$ to form $B$. The
matrix $T=B^t S B$ is block upper triangular with diagonal blocks
$I_2/2$ and upper blocks $`B_i^t B_j`$ for $`i<j`$, using
$S+S^t=I$. In particular $B$ is invertible. Now

```math
 I-R=B T^{-1} B^t
     =2\sum_i P_i-4\sum_{i<j}P_iP_j+8P_1P_2P_3,\qquad P_i=B_iB_i^t.
```

Indeed $T^{-1}=2I-4N+8N^2$ for $N=T-I/2$, since $N^3=0$.
This proves (13).

Section 7 shows that (14) always has a solution for fixed $`H_0,H_5`$.
For $R$ with eigenvalue one take a limit of rotations without
eigenvalue one, keeping $Q_0$ fixed. Such rotations are dense by
decomposing a special orthogonal matrix in even dimension into plane
rotations and perturbing zero angles. The incidence conditions on the
planes, the exchanges and (13) are closed conditions in compact spaces
(an exchange can be recorded by its two lines). The limiting planes
therefore suffice. This proves the lemma subject to the calculation below.

## 7. Existence certificate for (14)

The base of the calculation is a tower of nine choices of unoriented
lines in real rank-three bundles. Every choice has fiber
$\mathbb{RP}^2$. Write $x,y,z,w,a,b,p,q,r$ for the lines in this
order, also using the letters for their first Stiefel–Whitney classes.
The letters here are local to this calculation.

* Choose $`x\subset H_0,\ y\subset H_0^\perp`$. Exchange $x$ for
  $y$ to form $H_1$.
* Choose $`z\subset H_1,\ w\subset H_1^\perp`$. Exchange $z$ for
  $w$ to form $H_2$.
* Working backwards from $H_5$, choose $`a\subset H_5,\ b\subset H_5^\perp`$. Exchange $a$ for $b$ to form $H_4$.
* Choose $`p\subset H_1,\ q\subset H_2,\ r\subset H_4`$. Their
  orthogonal complements **inside these respective planes** are
  $`L_1,L_2,L_3`$.

This is a compact 18-dimensional manifold. The equations (14) are a
continuous section of a real rank-16 vector bundle on it, the direct sum
of

```math
 \bigoplus_i \Lambda^2 L_i^*,\qquad
 \bigoplus_{i>j}L_i^*\otimes L_j^*,\qquad
 (\det H_2)^*\otimes\det(H_4^\perp).                               \tag{15}
```

The ranks are $3,12,1$, respectively. In particular the last equation
does not require choosing orientations.

### The topological rules

Here are the rules used, with their justification. Work in ordinary
cohomology with $\mathbb F_2$ coefficients. For background on
Stiefel–Whitney classes see
[Milnor and Stasheff, *Characteristic Classes*](https://press.princeton.edu/books/paperback/9780691081229/characteristic-classes).
Write $`c(E)=1+c_1(E)+\cdots+c_d(E)`$ for the **total Stiefel–Whitney
class** of a real bundle of rank $d$, using $c_i$ here to avoid
confusion with the line $w$.

* For a line $s$, $c_1(s)$ records the sign changes of unit
  representatives around loops. Thus tensoring lines adds their
  classes and dualizing leaves them unchanged.
* For the space of lines in $E$, let $s$ denote the class of the
  tautological line. Its cohomology is free over the base with basis
  $1,s,\ldots,s^{d-1}$. Indeed these restrict to the usual basis of
  the fiber $\mathbb{RP}^{d-1}$ (powers of the hyperplane class,
  represented by successive coordinate hyperplanes). The map from
  the direct sum of shifted base cohomology groups, multiplying
  pullbacks by those powers, is an isomorphism over a contractible
  trivializing open set, and hence globally by Mayer–Vietoris and
  the five lemma on a finite good cover. For the induction, the
  intersection of the last set with the union of previous sets is
  covered by the corresponding intersections, again a smaller good
  cover. Compact smooth manifolds admit such covers by small convex
  coordinate balls.
* Equivalently define the classes by the unique homogeneous relation
  $`s^d+c_1(E)s^{d-1}+\cdots+c_d(E)=0`$. They are natural by
  uniqueness. If $E$ is a sum of lines of classes $t_i$, the
  relation is $`\prod_i(s+t_i)=0`$. Indeed projection to the
  $i$-th line is nonzero on an open set where $s+t_i$ restricts
  to zero, and these sets cover the projective bundle. Lift each
  class to cohomology relative to its open set and take their cup
  product, which is zero relative to the whole space. Thus
  $`c(E)=\prod_i(1+t_i)`$. Any finite list of bundles splits into
  lines after successively pulling back to spaces of lines and
  taking orthogonal complements. Each pullback is injective by the
  free basis above. This proves the product rule for direct sums
  and permits computing any tensor expression by splitting.
* In particular a nowhere-zero section splits off a trivial line,
  forcing the top class $c_d(E)$ to vanish. A nonzero top class
  therefore proves existence of a zero for **every** section,
  with no regularity condition on the zero set.

### Exact polynomial computation

Denote the three positive-degree classes of a three-plane $H$ by
$[A,B,C]$. For a line $s$ chosen in $H$, the reduction rule and
the two classes of $H\ominus s$ are

```math
       s^3=A s^2+B s+C,\qquad
       u=A+s,\qquad v=B+su .                                      \tag{16}
```

Exchanging $s$ for $t$ gives $[u+t,v+tu,tv]$. Update
the complementary plane by the reverse exchange. Both endpoints
and their complements start as $[0,0,0]$ since they are fixed.
The nine relations make the monomials with each exponent at most
two a basis, by successive application of the free basis rule.

Write $`(u_i,v_i)=(c_1(L_i),c_2(L_i))`$. The rank-four tensor factor
for a pair with classes $(u,v),(f,g)$ has top class

```math
                T((u,v),(f,g))=(v+g)^2+(u+f)(ug+fv).              \tag{17}
```

Indeed if the roots of the two bundles are $`s_1,s_2`$ and $`t_1,t_2`$,
multiply the four $`s_i+t_j`$ and collect the sums and products.
Thus the top class of (15) is

```math
 \mathcal E=(x+y+z+w+a+b)\,u_1u_2u_3\,T_{12}T_{13}T_{23}.           \tag{18}
```

The first factor follows because $`c_1(H_2)=x+y+z+w`$ and
$`c_1(H_4^\perp)=a+b`$. The $u_i$ are the classes of the
determinant lines.

For explicit reproducibility, the following is the reduction of
(18). Write $M=x^2y^2z^2w^2a^2b^2p^2q^2r^2$. The normal form is
the sum of the 18 monomials obtained by **deleting** the indicated
two letters from $M$, once for each entry of the array

```math
\begin{array}{rrrrrr}
 xz&xp&xq&yz&yp&yq\\
 zw&za&zq&zr&wp&wq\\
 ap&aq&pq&pr&qq&qr .
\end{array}
```

In particular it is nonzero. Here is pseudocode for the small finite
calculation, with all coefficients reduced modulo two.

~~~text
For each exchange (H, K, s, t) in the tower, K the complement of H
    record the old triples of H, K as rules for s, t
    form the new triples by (16) in both directions, using the old triples
Record the rules for p, q, r from H1, H2, H4
Compute the three pairs (u_i, v_i) by (16)
Start with polynomial 1
For factor in [x+y+z+w+a+b, u1, u2, u3, T12, T13, T23]
    multiply by factor
    for s in [r,q,p,b,a,w,z,y,x]
        while some term is divisible by s^3
            replace that occurrence by A*s^2 + B*s + C using its recorded rule
            cancel equal pairs of monomials
    the successive numbers of terms are 6, 16, 46, 112, 403, 562, 18
~~~

All right sides involve lower powers of the selected variable and
earlier variables only. This both terminates and computes the unique
basis expansion. As another check $xz\mathcal E=M$. The nonzero
class forces a zero of (14). This completes the eight-CNOT lemma
and hence the bound (8a).

## 8. Sharpness for the middle block in isolation

**Proposition.** Almost every $`\mathrm{diag}(K_0,K_1)`$ with
$K_i\in U(4)$ needs at least eight CNOTs in the original unrestricted
circuit model. Together with Section 6 this determines the exact
worst case for this subgroup.

Work modulo phase, so the block diagonal subgroup has dimension
$2\cdot16-1=31$. Write $`D=K_0K_1^\dagger`$. We may assume
$D$ has four distinct eigenvalues and fails (3). These exclusions
are null. Indeed in the spectral parametrization of $D$ there
are 12 parameters for an ordered orthonormal eigenbasis modulo
column phases and four eigenangles. A coincidence or equal products
of complementary pairs of eigenvalues imposes at least one linear
equation on these angles modulo $2\pi$. Condition (3) implies
the equal-product property. One can independently choose $K_1$
modulo its overall phase.

Fix a template of $k\le7$ CNOTs with arbitrary local layers.
Use the reduced parameter charts from the lower bound, of dimension
at most $9+4k\le37$. They retain all differential directions of
the unreduced circuit. To see this, locally factor each local layer
as a smooth representative of a coset times a commuting element of
the five-dimensional subgroup at the next CNOT. Move the commuting
element through and multiply it into the next layer. Repeat in
matrix order. These factorizations are smooth locally by the inverse
function theorem using a complementary tangent subspace. Thus the
unreduced map locally factors smoothly through the reduced one, and
countably many such charts suffice.

At a parameter point giving $`K=\mathrm{diag}(K_0,K_1)`$,
consider the upper-right $4\times4$ complex block of
$`\delta K\,K^\dagger`$, as a real vector space. This is a normal
coordinate for the tangent space of the block diagonal subgroup
and ignores infinitesimal global phases. We claim that the circuit
differential spans at least **seven real dimensions** in that block.
Free pivot gates on the far left and far right already give
$\mathbb C I_4+\mathbb C D$, four real dimensions.

There must be a CNOT incident on the pivot since $D$ is nonscalar.
Write the leftmost such gate in matrix order as
$\exp(i\pi Z\otimes Z_j/4)$, absorbing local equivalences into
the free layers, with $Z_j$ acting on its other wire. The prefix
to its left is $A\otimes T$ with $A$ one-qubit and $T$
two-qubit. Set $P=A Z A^\dagger$, $Q=T Z_j T^\dagger$.
Complete $Q$ to a Pauli triple $`Q,Q_1,Q_2`$ by using $`X_j,Y_j`$
with the same $T$.

Vary local gates immediately on the **right** of this gate. Their
directions, transported through the gate and the prefix, include

```math
  i P'\otimes Q\quad(P'\text{ any Pauli direction perpendicular to }P),
       \qquad i P\otimes Q_1,\qquad i P\otimes Q_2 .
```

This follows by conjugating a Pauli that anticommutes with the
exponent's Pauli product, which multiplies it by $i Z\otimes Z_j$.
If $P\ne\pm Z$, the last two directions have nonzero upper-right
blocks, and at least one choice of $P'$ has a nonzero upper-right
entry. These three blocks are independent even over $\mathbb C$.
Their complex span meets $\mathbb C I_4+\mathbb C D$ trivially.
Every complex combination of the triple is traceless and squares
to a scalar by anticommutation. If $(aI_4+bD)^2$ is scalar then
$b=0$, since a nonconstant quadratic cannot take one value at four
distinct eigenvalues. This proves the claim in the tilted case.
The same argument on the adjoint circuit handles a tilted rightmost
gate, since inversion preserves the subgroup and normal rank and
$D$ is replaced by a conjugate of $D^\dagger$.

In the remaining case both pivot axes are $\pm Z$. The pivot
variations above now give the entire complex line $\mathbb C Q$
on the left and, by right variation, $\mathbb C D Q'$ on the right
for another traceless Hermitian involution $Q'$ on the pair.
We show that $I_4,Q,D,DQ'$ are complex independent. A dependence
would give

```math
                  D(sI_4+tQ')=u I_4+v Q
```

with both $sI_4+tQ'$ and $u I_4+v Q$ nonzero. If
$Q'=\pm Q$, then $D$ acts as a scalar on at least one
two-dimensional eigenspace, impossible. Otherwise taking each
side's adjoint times itself and comparing traceless parts gives
$\mathrm{Re}(\bar s t)=\mathrm{Re}(\bar u v)=0$.
Both factors are then proportional to unitaries with the same
positive norm. Up to a phase each normalized factor is
$`\cos\theta\, I_4+i\sin\theta\, Q'`$ or its $Q$ counterpart,
of determinant one. Their quotient has real trace since both
involutions are traceless and $\mathrm{tr}(Q Q')$ is real.
This would give (3), a contradiction. Thus in this case the normal
rank is at least eight.

At every preimage under consideration seven real components of the
off-diagonal constraint have independent differentials. Indeed the
actual upper-right block differential differs from the one used above
by right multiplication by $K_1$, an invertible transformation.
By the implicit function theorem the preimage locally lies in a
smooth manifold of dimension at most $37-7=30$. Its image has
zero 31-dimensional measure, by the same cube estimate, and
countably many local patches and finitely many templates suffice.
This proves the proposition. It does not make the CNOT costs
additive across the three portions of (8a). An unrestricted circuit
for a general target need not use any of these portions separately.

## Verification and limitations

Run the following in the deliverable directory with Python 3.8 or later.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -W error -B verify_all.py
~~~

The verifier carries out all of (16)–(18) over $\mathbb F_2$ and
compares the full normal form. It checks the Lie brackets (12),
an example of the half-turn expansion and both branch conjugation
actions. It also checks the frame weights and winding arithmetic,
the gate identities on constructed examples over the Gaussian
rationals, and dense matrix reconstructions for (8) and (8a).
For exact arithmetic the Hadamard in these examples includes a scalar
$e^{i\pi/4}$ that cancels against the adjoint. The 17-gate example
uses explicit positive cosine and sine factors. The 16-gate example
tests (6) with an independently assembled block diagonal center,
including both parity corrections and the migrated diagonals.

As a separate consistency check, the verifier computes the ranks of
lists of conjugated Pauli generators, varying the local layers at
fixed rational unitary choices. In the middle circuit it allows only
$Z$ rotations on the pivot. Dropping a common factor of $i$,
the matrices have entries in $\mathbb Q(i)$. Reducing them modulo
1009 with a square root of $-1$ gives ranks 31 and 63 for the middle
and full templates respectively. The code checks the prime, root and
denominator inverses. A nonzero minor after reduction was nonzero
before reduction, so these are also full ranks over the reals for
the corresponding tangent vectors.

These are arithmetic certificates and consistency checks. Global
coverage relies on the geometric arguments in the proof. Rejecting
a circuit with a deleted gate tests equality up to phase and gives
no lower bound against other gate lists. As noted above, concurrent work by
[Dong and Fan, V1, Theorem 1.1](https://doi.org/10.5281/zenodo.25332391)
establishes the exact unrestricted count $`k_3^* = 14`$; the contributions of
this manuscript are the independent fixed 16-CNOT universal template
construction and the sharp 8-CNOT worst-case theorem for $4+4$ block-diagonal
three-qubit unitaries.
