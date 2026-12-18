# PC-90252 · An exact family and a quantitative local minimum

**Scope.** The construction gives the exact upper bound

```math
\mu(6,4)\le c=\frac{1+\sqrt{33}}{16}
=0.42153516540862679124066321676368308238876652862392\ldots .
```

It is **above** $0.421535$. I do not claim a record under that cutoff or a global lower bound. The main additional result is a local lower bound for **arbitrary unitary perturbations** with an explicit radius covering the polar factors of the pinned L3 triple. Any strict improvement must leave that neighborhood, even if the fourth basis is free to move arbitrarily.

The [Raynal–Lü–Englert paper](https://arxiv.org/pdf/1103.1025) motivated this calculation. [literature.md](literature.md) derives the exact minimax value within their two-angle family. Below is a separate direct construction and an exact, computer-assisted proof. It requires no nonexistence theorem about MUBs.

## 1. A circle of triples

Set $s=(1-c)/\sqrt3$, $\omega=e^{2\pi i/3}$, $z=e^{i\phi}$, and

```math
D=\begin{pmatrix}c&s\\-s&c\end{pmatrix},\qquad
P=\begin{pmatrix}1&-i\\-i&-1\end{pmatrix}.
```

Let $S_{ab}=1$ for $b-a=1\bmod 3$, with all other entries zero. For $j=1,2,3$ put

```math
G_j=I_3\otimes D+c z\omega^j S\otimes P
  -c\bar z\omega^{-j} S^T\otimes\bar P .
```

Then $G_j^\dagger G_j=I$ and $G_1G_2G_3=I$. To verify both identities, set $k=12\tan(\phi/2)$ and

```math
z=\frac{144-k^2+24ik}{144+k^2}.
```

Clearing denominators gives polynomials of degree at most six. The routine `numerator` in [exact_tube.py](exact_tube.py) checks the identities at the nine integers from $-4$ through $4$ in $\mathbb Q(\sqrt3,\sqrt{11},i)$. Continuity covers $\phi=\pi$.

Take $A=I,\ B=G_1,\ C=G_3^\dagger$. Their cyclic cross-Grams are exactly $G_1,G_2,G_3$. The equation $8c^2-c-1=0$ gives $5c^2+s^2=1$. Each row of each cross-Gram has five moduli $c$ and one modulus $s<c$. This yields 90 tight entries and 18 smaller ones for every angle. The phase is genuine for labeled triples. The product of three entries along a triangle visiting three successive distinct block indices is proportional to $z^3$ and is invariant under column phases.

### A fourth basis at $\phi=0$

Use zero-based indices $a,k\in\lbrace 0,1,2\rbrace$ and $p,q\in\lbrace 0,1\rbrace$. Define

```math
H_{2a+p,2k+q}=6^{-1/2}\omega^{ak}\big((-1)^q\eta_k\big)^p,\quad
\eta_0=\eta_2=\frac{-2c+is}{\sqrt{1-c^2}},\qquad
\eta_1=\frac{\sqrt3s-c-i(s+\sqrt3c)}{2\sqrt{s^2+c^2}}.
```

The $\eta_k$ have unit modulus. The three Fourier modes are orthogonal, with an orthonormal pair in each, so $H$ is unitary. All its entries have modulus $1/\sqrt6$.

On Fourier mode $k$, the blocks of $B,C$ are $F_{k+1},F_k^\dagger$, respectively, where

```math
F_j=D+2ic\begin{pmatrix}
\sin(2\pi j/3)&-\cos(2\pi j/3)\\
-\cos(2\pi j/3)&-\sin(2\pi j/3)
\end{pmatrix}.
```

For a first column $(u,v)^T$ the qubit test is $\mathrm{Re}(\bar\eta_k\bar u v)=0$. For $k=1$ the two values of $\bar u v$ are opposite and equal up to sign to $c(1+i\sqrt3)(-s+ic)$. For $k=0,2$ they are, up to signs and order, $c(s+2ic)$ and $c(1-i\sqrt3)(-s+ic)$. These last two numbers are real multiples because $2\sqrt3c^2-3sc-\sqrt3s^2=0$. The test holds in each case and unitarity gives the second column. Multiplication by the Fourier coordinate of modulus $1/\sqrt3$ gives modulus $1/\sqrt6$ in the full cross-Grams. This proves the upper bound. The exact matrices have zero unitarity error.

## 2. The local theorem

For any ordered triple of exact bases $U_1,U_2,U_3$, normalize it to
$(I,U_1^\dagger U_2,U_1^\dagger U_3)$. Use the product distance to the model pair $(B,C)$

```math
d=\min\left(\frac{\|X\|_F^2+\|Y\|_F^2}{2}\right)^{1/2},
\qquad (B e^X,C e^Y)=(U_1^\dagger U_2,U_1^\dagger U_3)
```

where the minimum allows all $\phi$, individual column permutations and phases on the three original bases, and simultaneous complex conjugation. The logarithms $X,Y$ are skew-Hermitian with angles of least absolute value. These operations preserve coherence. Compactness gives a nearest model. This is the usual product geodesic distance with a factor $1/\sqrt2$.

**Theorem.** For $0<d\le 1/125=0.008$, the triple alone has

```math
\mu(U_1,U_2,U_3)^2>c^2+\frac{d^2}{1000}.
```

At distance zero it has coherence $c$. In particular, any quadruple with coherence below $c$ must have **every** triple outside this closed neighborhood. A continuous path from the model to such a quadruple must cross distance $1/125$ from the family for the starting triple.

### Normal directions at a nearest model

The angles here are strictly below $\pi$. By first variation, $(X,Y)$ is orthogonal to the model tangent directions in right coordinates for the inner product $\tfrac12\mathrm{Re}\thinspace \mathrm{Tr}(X^\dagger X'+Y^\dagger Y')$. Indeed the derivative of the squared log norm for a base moving by $B e^{tL}$ is $-\mathrm{Re}\thinspace \mathrm{Tr}(X^\dagger L)$ with this normalization, by differentiating the trace of the squared logarithm. Right phases give zero diagonals of $X,Y$.

Let $x\in\mathbb R^{60}$ collect the upper triangular real parts and then imaginary parts of each of $X,Y$, so $\Vert x\Vert_2=d$. Let $b_\ell$ be the same coordinates of
$(B^\dagger iE_{\ell\ell} B,C^\dagger iE_{\ell\ell} C)$ for the six elementary diagonal projectors, and $b_6$ those of $(B^\dagger\partial_\phi B,C^\dagger\partial_\phi C)$. Common row phases and the free angle give $b_\ell\cdot x=0$ for all seven vectors.

### A weighted identity

Write $V_1,V_2,V_3$ for the cyclic cross-Grams of an arbitrary triple $(I,B',C')$. In each matrix assign weights $w$ to squared overlaps. Give weight zero to the six small positions of the model, $\rho=(9-\sqrt{33})/6$ to the six diagonal entries, and one to all 24 entries outside the three diagonal blocks. Write $p=1-w$ entrywise, $W=\sum w=72+18\rho<82$, and

```math
E=I_3\otimes\frac12\begin{pmatrix}1&\sqrt3\\-\sqrt3&1\end{pmatrix},\qquad
\tau=\frac{2(1-c)}{3}.
```

Then $p\circ G_j=\tau E,\ E^3=-I,\ \mathrm{Re}\thinspace \mathrm{Tr}(E^\dagger G_j)=3$. Expansion using $E^2=-E^\dagger$ gives

```math
\|E+C'E^\dagger-B'\|_F^2=18-2\sum_j\mathrm{Re}\,\mathrm{Tr}(E^\dagger V_j).
```

In particular $E+CE^\dagger-B=0$. Set $\Delta=|V|^2-|G|^2$ entrywise over the three matrices. Since their Frobenius norms are fixed,

```math
\sum w\Delta=\tau\|E+C'E^\dagger-B'\|_F^2-\sum p|V-G|^2. \tag{1}
```

This gives a strictly positive first-order multiplier on every active constraint.

For $B'=Be^{tX}, C'=Ce^{tY}$ the derivatives at zero are

```math
L_1=G_1X,\quad L_2=G_2Y-XG_2,\quad L_3=-YG_3.
```

Let $Jx=2\mathrm{Re}(\bar G\circ L)$ on the 90 active entries. The coefficient of $t^2$ in (1) is

```math
Q(x)=\tau\|CY E^\dagger-BX\|_F^2-\sum p|L|^2.
```

### Exact coercivity calculation

For every $\phi$ and every nonzero $x$, the finite certificate [exact_tube.py](exact_tube.py) verifies

```math
Q(x)+20\|Jx\|_2^2+4\sum_{\ell=0}^6(b_\ell\cdot x)^2>\tfrac34\|x\|_2^2. \tag{2}
```

The following details specify the calculation independently.

1. Rephase the common block indices by $\mathrm{diag}(1,\omega,\omega^2)\otimes I_2$ to shift $\phi$ by $-2\pi/3$. Complex conjugation followed by reversing the cyclic block indices shifts $\phi$ by $\pi$. These operations preserve the forms and norms up to orthogonal changes of coordinates. Hence $|\phi|\le\pi/6$ suffices, covered by $-4\le k=12\tan(\phi/2)\le4$.
2. Put $N=96(144+k^2)$. The matrices $NG_j$ have polynomial entries of degree at most two with coefficients in $\mathbb Z[\sqrt3,\sqrt{11},i]$. Angular differentiation of an off-block entry multiplies it by $i$ or $-i$, leaving that degree bound intact. Subtract the right side of (2) and multiply by $96N^4$. The resulting real symmetric $60\times60$ matrix is polynomial of degree at most eight. The implementation adds outer products of coefficient vectors of the real and imaginary parts of each linear form.
3. Evaluate at the nine integers above. On each of $[-4,0],[0,4]$ interpolate in the degree-eight Bernstein basis. For an interval $[a,b]$, substitute $k=a(1-t)+bt$ into the Lagrange polynomial for node $j$. After multiplying by $8!$, this polynomial becomes

```math
(-1)^{4-j}\binom8{4+j}\prod_{\ell\ne j}\big((a-\ell)(1-t)+(b-\ell)t\big).
```

The coefficient of $t^m(1-t)^{8-m}$ is the Bernstein coefficient times $8!\binom8m$, a positive factor. All 18 scaled matrices pass the following positive-definiteness test. The Bernstein basis is nonnegative and sums to one, proving (2) on the entire intervals.
4. Field entries use the ordered basis $1,\sqrt3,\sqrt{11},\sqrt{33}$. Multiply by $10^{30}$ and round each scaled square root down by integer square root. Each entry error is bounded by the largest coefficient 1-norm $e$ among entries. Subtracting $60eI$ gives a lower bound in positive-semidefinite order. Use strictly positive pivots and successive Schur complements. Rounding the quotient down before subtraction introduces entry errors below one. Subtracting $60I$ after each step again gives a lower bound. Induction proves strict positivity using only integer operations.

### From the quadratic certificate to an explicit radius

At $t=1$ write $D_j'=V_j-G_j$ and set $u=\Vert X\Vert_F,\ v=\Vert Y\Vert_F,\ h=(u,u+v,v)$. Then $\max h_j\le2d,\ \sum h_j^2\le6d^2$. Along the exponential path the first and second derivatives of $V_j$ are bounded in Frobenius norm by $h_j,h_j^2$ respectively, by the product rule, unitarity and submultiplicativity. Consequently

```math
\|D_j'\|_F,\ \|L_j\|_F\le h_j,\qquad
\|D_j'-L_j\|_F\le h_j^2/2.
```

The same bounds apply with $u+v$ to the residual $E+C'E^\dagger-B'$, initially zero. In each squared norm the difference from its linearized squared norm is at most $h_j^3$, including when coordinates are weighted by $0\le p\le1$. By (1),

```math
\sum w\Delta\ge-6d^2,\qquad
\left|\sum w\Delta-Q(x)\right|
\le\sum h_j^3+\tau(u+v)^3<16d^3.
```

Assume now that the squared coherence is at most $c^2+\delta$, where $\delta=d^2/1000$. On the active set $T$ all $\delta-\Delta_i$ are nonnegative, so

```math
\|\Delta_T\|_2\le\sqrt{90}\,\delta+
\sum_{i\in T}(\delta-\Delta_i)
\le\sqrt{90}\,\delta+(82\delta+6d^2)/\rho .
```

The exact expansion of squared moduli gives

```math
\|\Delta_T-Jx\|_2\le (1+c)\left(\sum h_j^4\right)^{1/2}
\le (1+c)\sqrt{24}\,d^2<7d^2.
```

Here the quadratic part $|D_j'|^2$ contributes at most $h_j^2$ in entrywise Euclidean norm and the linearization error contributes at most $c h_j^2$. Since $\rho>0.54$, these estimates imply $\Vert Jx\Vert_2<19d^2+165\delta$. The normality equations kill the final sum in (2). Thus

```math
\tfrac34d^2 < 82\delta+16d^3+20(19d^2+165\delta)^2 .
```

After division by $d^2$, the right side is at most
$0.082+16/125+20(19.165/125)^2<0.681$.
This contradiction proves the theorem.

## 3. Connection with the pinned L3 data

[align_l3.py](align_l3.py) checks the SHA-256 of [L3](https://github.com/radiatus-generis/approx-mub-coherence/blob/7890cdfa42bc554f8d438a0cc832273fa0311e89/submissions/L3_challenger.json), reads its decimal literals as rationals, conjugates its three supplied bases, permutes the columns and applies explicit rational unit phases $(1+it)/(1-it)$ or $-1$. The alignment parameters in the script are witnesses. Their discovery by a numerical phase fit is unnecessary for verification. Integer square roots bound the field entries in the exact matrices. Every cyclic Gram entry differs from its model value at $\phi=0$ by less than $2.5\cdot10^{-7}$. Every unitarity defect entry is below $10^{-15}$.

For each supplied matrix $M$ let $U$ be its unitary polar factor. Each squared singular value differs from one by at most $6\cdot10^{-15}$ by the Frobenius bound. Thus $\Vert M-U\Vert_2\le6\cdot10^{-15}$ in operator norm, changing each cross-Gram entry by less than $1.3\cdot10^{-14}$. Each of the two normalized bases is within $1.51\cdot10^{-6}$ of its model in Frobenius norm. By $|\theta|\le(\pi/2)|e^{i\theta}-1|$ for principal angles, the distance $d$ is below $2.4\cdot10^{-6}$. This justifies applying the theorem to the corrected L3 triple. The literal finite-precision L3 matrices need not lie exactly on the circle.

## 4. Additional rank checks

These independent computations help explain the 90 tight overlaps. The uniform proof above does not need them.

* At $\phi=0$, [exact_local.py](exact_local.py) fixes the first basis and removes the diagonal generators of the other two. Of the 60 remaining coordinates it drops the real upper-triangular coordinates numbered $0,1,2,3,4,9$ in lexicographic order from zero. The five nontrivial common row phases and the angular motion span those six coordinates, as checked by exact elimination. These directions annihilate the active differential. The remaining $90\times54$ Jacobian has rank 51, and the weighted quadratic form on its three-dimensional kernel has positive leading minors. Thus the 90 constraints are highly dependent.
* At $\sin(3\phi)\ne0$, the rank in the 60 coordinates is 54. To see this, an infinitesimal motion preserving every active modulus also preserves the one remaining modulus per row by unitarity. Write $\dot G_j=iH_j\circ G_j$ for real $H_j$. For indices $a,b,c'$ write $T H=H_1(a,b)+H_2(b,c')+H_3(c',a)$, and $`p_{abc'}=(G_1)_{ab}(G_2)_{bc'}(G_3)_{c'a}`$. The vector $T^Tp$ consists of squared moduli by the cyclic identities. Differentiating yields $T^T\mathrm{diag}(p)TH=0$. A triangle visits either three distinct blocks, contributing a factor $e^{\pm3i\phi}$, or fewer, contributing no phase.
* Stacking real and imaginary parts gives a matrix $L+R\cos(3\phi)+Y\sin(3\phi)$. Put $K_0=\mathbb R^{108}$, $K_{j+1}=\lbrace h:Lh\in R K_j+Y K_j\rbrace$. Every solution belongs to each space by induction. [exact_phase.py](exact_phase.py) projects these linear systems by field elimination and finds successive dimensions $45,30,24$. On $K_3$ the image ranks of $L,R,Y,[L\ R],[R\ Y]$ are $6,6,6,6,12$. Hence $LK_3=RK_3$ and $YK_3$ meets this image only at zero. When $\sin(3\phi)\ne0$, solutions lie in $\ker Y\cap K_3$, of dimension 18. The 17 independent column phases of the three bases modulo a common scalar and the angular motion already give 18 independent phase motions. Indeed all entries are nonzero, and an oriented triangle detects the angular motion. Fixing the first basis, the two remaining matrices have 72 real tangent coordinates, with an injective map to cyclic Gram variations. The differential thus has rank $72-18=54$, unchanged by dropping the twelve diagonal generators. The exceptional angles are equivalent to zero by the shifts used for (2).

## Reproduction

**Pure Python standard library (zero external packages, Python 3.10+):**

```sh
OMP_NUM_THREADS=1 python3 -IS exact_local.py
OMP_NUM_THREADS=1 python3 -IS exact_phase.py
OMP_NUM_THREADS=1 python3 -IS exact_tube.py
OMP_NUM_THREADS=1 python3 -IS align_l3.py
```

**Full decimal + exact proof + negative-control verifier (requires `mpmath`):**

`OMP_NUM_THREADS=1 python3 -I verify_all.py --proof` — verbatim output is saved in [verification_output.txt](verification_output.txt) (ends in `PASS`). `python3 -I verify_all.py --require-record` is **expected to exit 1** on this reference. The optional `--official` run against the pinned `7890cdf` checker (requires NumPy and the upstream checkout) is saved separately in [official_check_output.txt](official_check_output.txt).

