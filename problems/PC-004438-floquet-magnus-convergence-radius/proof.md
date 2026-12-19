# PC-4438. The first phase wrap and the Magnus radius

## Scope and results

Use a periodic spin- $1/2$ chain with Pauli matrices, $3\mid L$, $L/3$ down spins and invariance under the full dihedral group (zero momentum and even reflection). Put

```math
 H_{\rm nn}=\sum_j\big[\sigma^z_j\sigma^z_{j+1}-
 (\sigma^x_j\sigma^x_{j+1}+\sigma^y_j\sigma^y_{j+1})/2\big],
 \quad Z=\sum_j \sigma^z_j\sigma^z_{j+2},\quad H_\pm=(1\pm1/5)H_{\rm nn}+4Z/5 .
```

Write $t=T/\hbar$, $H=H_{\rm nn}+4Z/5$, and $`W=\lambda_{\max}(H)-\lambda_{\min}(H)`$ **in this sector**. We study the Taylor radius $`\rho_L=R_L/\hbar`$ of $`i\log(e^{-itH_+/2}e^{-itH_-/2})/t`$ in operator norm with log zero at zero.

This is a partial solution. The results are as follows.

1. For all sufficiently large multiples of three, one may take $c=10^{-5}$ in

```math
       \boxed{\quad \rho_L\ \ge\ 2\pi/W+c/L^3,\qquad
       \limsup_{3\mid L,\ L\to\infty}\rho_L\ \le\ 1.1928.\quad}
```

   The limit $w=\lim W/L$ exists. The lower bound uses the width of the **average** Hamiltonian and improves even on its first wrap time.
2. There is a real, explicitly defined truncated-series wrap time
   $`t_* = 2\pi/W+\Theta(L^{-3})`$.
   For some $`a>0`$, put $\epsilon_L=\exp(-aL\log L)$. Then

```math
       \rho_L\ge t_*-\epsilon_L.
```

   If $`\rho_L>t_*+\epsilon_L`$, the real propagator has an **exact** repeated eigenvalue within $\epsilon_L$ of $`t_*`$, with two analytic-log phases differing by $2\pi$. In particular, exclusion of such a real crossing for all large sizes would imply $`\rho_L=t_*+O(\epsilon_L)`$ and $L\rho_L\to2\pi/w$.
   More strongly, any fixed factor excess $`\rho_L>(1+\delta)2\pi/W`$ forces exponentially many real crossing pairs counted with multiplicity. A prediction $\rho_L\asymp L^{-1/2}$ would require this phenomenon for every sufficiently large size. The proof leaves open whether the required exact crossings occur.
3. The following are **two-sided certificates for the Taylor radius**, with no assumption of genericity. In every row the nearest singularities are a quartet off the real axis from the two edge levels. The last column gives the scale of the imaginary part in **frequency** $q=2\pi/t$. The verification transcript gives tighter radius endpoints.

| $L$ | dimension | lower $\rho_L$ | upper $\rho_L$ | bounds on $`\lvert\mathrm{Im} q\rvert`$ |
|---:|---:|---:|---:|---:|
| 6 | 3 | 0.77611364078836 | 0.77611364078837 | (0.307, 0.308) |
| 9 | 7 | 0.45044965119500 | 0.45044965119501 | (0.00345, 0.00346) |
| 12 | 29 | 0.28716322990 | 0.28716324410 | $`(1.8,2.7)\,10^{-5}`$ |
| 15 | 111 | 0.21151936166282 | 0.21151936166337 | $`(1.28,1.82)\,10^{-9}`$ |
| 18 | 561 | 0.16724271457675615 | 0.16724271457675622 | $`(2.21,3.13)\,10^{-13}`$ |
| 21 | 2829 | 0.138278301727941500629 | 0.138278301727941500631 | $`(4.49,6.35)\,10^{-18}`$ |

### Relation to the sources

[D’Alessio and Rigol, §§II–IV and Fig. 2](https://arxiv.org/abs/1402.5141) distinguish the bandwidth time $T_1$ from the density-of-states time $T_2$ and suggest a radius of order $T_2$ from real spectral statistics. At the six sizes above, $\rho_L W/(2\pi)$ lies between 0.9995 and 1.0003. The extremely small imaginary parts explain why a real spectral plot can miss the obstruction. Neither this agreement with $T_1$ nor a fit proves an asymptotic law. For a reproducible descriptive fit, least squares of $\log \rho_L$ against $\log W$ and against $\log L$ are reported at the end.

[Kuwahara, Mori and Saito, Lemma 1 and the transient-dynamics theorems](https://arxiv.org/abs/1508.05797) bound coefficients and errors of truncation. [Ho, Mori, Abanin and Dalla Torre, Theorems 1–2](https://arxiv.org/abs/2212.00041) discuss quasi-conservation and approximation of local dynamics. Such estimates alone do not bound the exact radius from above by a vanishing sequence. Here one-dimensional locality also allows continuation estimates for the **exact logarithm if analytic**. The distinction between eigenvalue coincidences and logarithmic singularities is important in [Moan and Niesen](https://arxiv.org/abs/math/0609198) and [Casas](https://arxiv.org/abs/0711.2381). The arguments below supply their own branch tests.

## 1. Conventions and static estimates

We can use the symmetric propagator

```math
 U_s(t)=e^{-itH_+/4}e^{-itH_-/2}e^{-itH_+/4}.
```

It is related to the stated product by an entire invertible similarity, in both directions. The phase $\Phi=i\log U_s$ is odd and Hermitian for real $t$ near zero, since $`U_s(-t)=U_s(t)^{-1}`$. Thus it is Hermitian on the real part of its whole Taylor disk. Division by $t$ at a removable zero leaves the radius unchanged.

In the binary word basis a down spin is 1. A hop interchanges different neighbors and has matrix element $-1$ for $H$. With $N_j$ the number of occupied pairs at separation $j$, the diagonal is

```math
       -3L/5+4N_1+(16/5)N_2 .
```

If there are $k$ runs of ones, then $N_1=L/3-k$ and there are $2k$ hops. The absolute off-diagonal row sum plus the diagonal is at most $9L/5-2k$. A contiguous cluster of ones, symmetrized over its orbit, has energy $9L/5-O(1)$. The upper edge divided by $L$ thus tends to $9/5$.

The connected hopping graph and nonpositive off-diagonals imply a unique strictly positive ground vector in the full fixed-weight space. Indeed, take absolute values in the minimizing quadratic form, then use the eigenvalue equation and connectivity to exclude zeros. Two independent ground vectors would give one with a zero. The positive vector is invariant under all the symmetries. The ground energies on lengths $3m$ are subadditive up to an absolute additive constant by taking products and changing only the terms across the two joins. Adding that constant gives a subadditive sequence bounded below linearly, so division with remainder by any fixed block size gives a limiting density. This proves existence of $w$.

For an explicit variational estimate take a product of three-site states with one down spin in each block, amplitudes proportional to $(x,1,x)$. Putting $u=1+2x^2$, the energy density for $x=1/3$ is

```math
 -3/5+\tfrac13\left(-4x/u+(4x^4+32x^2/5)/u^2\right)=-131/165.
```

Here the only hopping expectation is internal to the block and the pair energies come from neighboring blocks. The bottom is at least $-3L/5-2L/3$ by rows. Thus $W\le46L/15$ and $428/165\le w\le46/15$.

We need a uniform strict inequality. Delete all hops changing $Z$, leaving $H_{\rm n}$ with the original diagonal. Then

```math
                    H_{\rm n}\ \ge\ -23L/30 .
```

To check this, in a six-bit window $a,b,c,d,e,f$ the middle hop is retained precisely when $`I=1_{\{c\ne d,\ a+e=b+f\}}`$ is one. For a five-bit word use the index with first bit least significant. Use the potential

```math
 p=(10,25,40,35,5,0,0,0,10,20,8,3,5,13,0,0,
       10,25,35,25,15,0,0,0,10,20,18,3,5,3,0,0).
```

The 64 direct substitutions, also checked in the verifier, give

```math
 p(bcdef)-p(abcde)\ge 10 I-40cd-32ce+40c-15 .
```

Summing around the circle bounds the number of retained hops minus $`4N_1+(16/5)N_2`$ by $L/6$. The claim follows by the row bound.

## 2. An unconditional upper bound

Let $\tau$ be normalized sector trace and subtract the respective scalar means from $H_\pm$ in this section. This changes the log by a linear scalar term. Set

```math
 B_L=\tfrac12\tau(H_+^2+H_-^2),\qquad
 C_L=\tau([H_+,H_-]^*[H_+,H_-]).
```

We claim $`\rho_L^2\le192B_L/C_L`$ whenever $`C_L>0`$.

In a unitary triangularizing basis of the final $U_s(t)$, evolve the basis through the three segments and perform continuous QR factorization with positive real diagonal in the triangular factor. For a segment of fractional duration $ds$ generated by $A$, the logarithmic diagonal rates are $`(\mathrm{Im} t)(Q^*A Q)_{jj}`$, by taking real diagonals in the differentiated factorization. At the end the diagonal moduli are those of the eigenvalues, as the final matrix in the starting basis is triangular. By Cauchy–Schwarz in time and the sum of squares of all entries, the mean square of the log moduli is at most $B_L(\mathrm{Im}t)^2$. These log moduli are the imaginary parts of the eigenvalues of $\Phi$, including multiplicities. Hence

```math
            \mathrm{Re}\tau\Phi(t)^2\ge-B_L(\mathrm{Im}t)^2.
```

The coefficient of $t^4$ in $\tau\Phi^2$ is $-C_L/192$. Indeed the terms through degree three of $\log(e^X e^Y)$, obtained by multiplying power series, are
$`X+Y+[X,Y]/2+([X,[X,Y]]+[Y,[Y,X]])/12`$.
Cyclicity gives degree four of the traced square as $-\tau[X,Y]^2/12$, and $X,Y=-itH_\pm/2$, with a further minus from $i^2$. On $`|t|=r<\rho_L`$ the nonnegative function $\mathrm{Re}\tau\Phi^2+B_Lr^2\sin^2\theta$ has mean $B_Lr^2/2$. Its fourth Fourier coefficient has modulus $C_Lr^4/384$, proving the claim.

Here $B_L/L\to1208/675$ and $C_L/L\to32768/50625$. Details follow to justify use of the symmetry sector. For any trace of these fixed-degree products the dihedral projection is an average of traces with permutations. A nonidentity rotation has at most $L/2$ cycles, and a reflection at most $L/2+1$. Words contributing to each such trace differ from their image in only a bounded number of bits. Specifying those defects and one bit per cycle bounds their number by a polynomial times $2^{L/2+1}$, exponentially negligible compared with $\binom L{L/3}$ by the factorial formula or Stirling's estimate. The same holds for the normalization. It suffices to use the uniform fixed-weight ensemble.

For $p=1/3$, write $`y_j=n_j-p`$ with $n_j$ the occupation. For either separation the fluctuating part of a spin-pair sum is $`4\sum y_i y_{i+j}`$ up to centering. For distinct sites the moments $`m_k=\mathbb E(y_1\cdots y_k)`$ satisfy

```math
 (L-k+1)m_k=-(k-1)\big((1-2p)m_{k-1}+p(1-p)m_{k-2}\big)
```

by $\sum y_i=0$ and the quadratic identity for $y_i$. Thus distinct disjoint pairs contribute $O(1)$ in total to a covariance, as do pairs sharing just one site. Equal pairs give limiting variance per site $16p^2(1-p)^2=64/81$. Hopping adds $2p(1-p)=4/9$ to the nearest-neighbor variance and has zero trace against a diagonal. This gives $B_L/L\to(26/25)(100/81)+(16/25)(64/81)$. Finally $`[H_+,H_-]=(8/25)[H_{\rm nn},Z]`$. Conditional on unequal neighbors, the change in $Z$ is up to sign $4(a+e-b-f)$ in the six-bit notation. Its limiting mean square is $16\cdot4p(1-p)$ by sampling without replacement. Multiplying by $4/9$ and $(8/25)^2$ gives the claimed commutator limit.

### Strengthening the upper bound with coefficients through degree 18

There is a much smaller uniform bound available using the same nonnegative function. Let $a_m$ be the large- $L$ limit of the coefficient of $t^{2m}$ in $\tau(\Phi(t)^2)/L$, still centered. We use $1\le m\le9$ only. We have $a_1=100/81+(16/25)(64/81)$, $a_2=-512/151875$. Put $B=1208/675$. If $`\rho_L>r`$ along an infinite sequence, the following real symmetric Toeplitz matrix must be positive semidefinite,

```math
 T_{ij}=c_{|i-j|}\quad(0\le i,j\le9),\qquad
 c_0=B,\quad c_1=a_1-B/2,\quad c_m=a_m r^{2m-2}\quad(2\le m\le9).
```

Indeed integrate the nonnegative function above against $`|\sum_{j=0}^9 u_j e^{2ij\theta}|^2`$, multiply the normalized integral by $2/(Lr^2)$, and pass to the limit through this sequence. There is no interchange with an infinite Taylor series in the thermodynamic limit. Only the first nine nonconstant even Fourier coefficients enter.

At $r=1.1928$, for

```math
 u=(1000,-445,353,-176,65,65,-176,353,-445,1000)
```

the rational calculation gives $`-242<u^{\mathsf T} T u<-241`$. Thus $\limsup \rho_L\le1.1928$. Here is a derivation of all coefficients used in this finite check.

Use the two letters $A=H_{\rm nn}, B'=Z$, encoded by bits 0,1. In the following word calculation write $X=6A+4B'$, $Y=4A+4B'$, $s=-it/10$, $U=e^{sX}e^{sY}$, $P=\log U$. Means can be suppressed for degrees above two, as subtracting scalar means adds only a linear scalar to $P$ and $\tau P$ is linear. Formal differentiation and cyclicity give

```math
 \frac{d}{ds}\tau P^2=2\tau(P U'U^{-1})=2\tau(P(X+Y)).
```

For the first identity expand the differentiated exponential $U=e^P$ and use cyclicity with $P$. For the second use $U'=XU+UY$ and $[U,P]=0$.

Let $\ell(w)$ be the ordinary associative word coefficient of $P$ at degree $j=2m-1$, without its $s^j$. Let $C(v)$ denote the left-nested commutator of the letters in $v$. The word identity proved in §3 gives $`P_j=\sum_w\ell(w)C(w)/j`$. Move the last $m-1$ letters across the trace pairing via $`\tau([F,G]J)=\tau(F[G,J])`$. The resulting right-nested commutator is $(-1)^{m-1}$ times the left-nested one with reversed order. The first length- $m$ bracket has adjoint sign $(-1)^{m-1}$, canceling that sign. With $v$ a single bit, $`b_0=10,b_1=8`$ the coefficients of $X+Y$, we obtain

```math
 a_m=\frac{(-1)^{m+1}}{10^{2m}m j}
 \sum_{w,v}\ell(w)b_v\,G(w_1\cdots w_m,\ v w_j\cdots w_{m+1}),\qquad
 G(l,r)=\lim_{L\to\infty}\frac1L\tau(C(l)^*C(r)).
```

The sign uses $\Phi^2=-P^2$ up to similarity. All brackets here have length at least two.

The integer implementation in **momentpoly** evaluates this expression as follows.

* For a block $w$ of length $h$, $h!$ times its coefficient in $U$ is
  $`\sum_{k=0}^h\binom hk 4^{h-k}\prod_{i=1}^k (6-2w_i)`$.
  Split each prefix into nonempty blocks. In **log_word**, entry $(i,k)$ stores $i!$ times the prefix coefficient in $(U-I)^k$ by appending the last block with a binomial factor. Summing with $(-1)^{k-1}/k$ computes $\ell$, scaled by $j!\mathrm{lcm}(1,\ldots,j)$. The program keeps only brackets starting in 01. Starting in 10 negates the bracket and equal initial letters give zero. The four choices for the first two letters of the two brackets are restored by the two sign factors in **lw**. The last letter of $w$ is $1-v$ whenever the second bracket survives. The symmetric Gram matrix permits combining the two orientations of each unordered pair.
* To compute $G$, first discard the dihedral trace correction as in §2. Expand each bracket into sums of translates of local brackets. At fixed degree their support lengths are bounded, since every added term must overlap. Every individual local bracket preserves the occupation on its support and has trace zero in **each** occupation block there, by cyclicity at the final commutator. Thus for two disjoint supports their product has trace zero even under the fixed total occupation constraint. Only a fixed finite number of relative translations contribute per site. Each such trace tends to the product-state trace with independent occupations of probability $1/3$, by the fixed-size sampling formula. This proves existence of the limit and permits computing it in that product state.
* Use on-site matrices $`I,n=|1\rangle\langle1|,P_+=|1\rangle\langle0|,P_-=P_+^*`$, numbered $0,1,2,3$. The multiplication table uses code 4 for $I-n$ and $-1$ for zero. Up to constants and total occupation, $A$ has translated strings $`4nn-P_+P_--P_-P_+`$ on neighbors, and $B'$ has $4nIn$. Total occupation commutes with the generators. **local_comm** appends a two-site term in all overlapping positions, subtracts the reverse product, expands $I-n$, and strips outside identities to identify translates. **grow** iterates this procedure. A length- $m$ bracket has at most $m+1$ nonidentity sites in each string.
* **orth** replaces $n$ by $(I+(3n-I))/3$ and scales each bracket by $3^{m+1}$. In the new basis the single-site matrices are orthogonal in the product-state inner product, with squared norms $1,2,2/3,1/3$. The pure identity coefficient vanishes and is checked. Distinct strings after stripping cannot match at any translation. Identical nonempty strings match in exactly one relative translation, so the Gram sum uses just the product of squared norms on matching strings. The code multiplies these weights by $3^{m+1}$ and restores the combined denominator $3^{3m+3}$. This explains all integer scalings in the coefficient check.

The verifier prints the exact fractions and checks degree four independently against the elementary commutator count. This procedure gives a hierarchy of upper bounds. No growth estimate for arbitrarily high coefficients is inferred from the nine computed terms.

## 3. A superexponentially accurate polynomial on the bandwidth scale

Use $z=Lt$. Fix a sufficiently large constant $A$, for instance 20 for the first wrap. Write $K(z)$ for the formal phase Taylor series through degree

```math
                   N=\lfloor \kappa L\log L\rfloor
```

in $z$, with $`\kappa>0`$ a sufficiently small fixed constant depending only on $A$. Any such choice works. In this section $\Phi$ still denotes a function of $t$.

Here are the bounds used below, uniform on $|z|\le A$ for large $L$,

```math
 \begin{split}
 K(z)/z &= H/L + O(L^{-2}),\\
 K(z)/z &= H/L + z^2 K_3 + O(L^{-4}),\\
 \|U_s(z/L)-e^{-iK(z)}\| &\le \exp(-b L\log L)
 \end{split}                                                    \tag{1}
```

for a constant $`b>0`$, where $K_3$ is the coefficient of $z^3$. The first two estimates hold also after differentiation of the remainders. These are bounds on full operators. We give the counting argument because the extra logarithm in the exponent permits union bounds even over all pairs of levels.

Write the two Hamiltonians as sums of a bounded number of bounded translates per site, each supported on an interval of length at most three. In two free letters the absolute coefficient sum in degree $n$ of the log of the symmetric product is bounded by $C^n$. Replacing coefficients by absolute values before expanding $\log(1+X)$ gives the scalar majorant $\sum_{k\ge1}(e^x-1)^k/k$, convergent near zero.

Each word of this homogeneous log can be replaced by its left-nested commutator divided by $n$, with the replacement applied linearly to the whole degree. For completeness, give each letter coproduct $x\otimes1+1\otimes x$ extended multiplicatively. The product of exponentials then has coproduct $U\otimes U$, so its formal log has coproduct $P\otimes1+1\otimes P$ by commutativity of the two factors in separate slots. Apply signed reversal $S$ on the left and degree multiplication $Y$ on the right, then multiply the slots. On such a homogeneous $P$ the result is $nP$. On a word $v$ write the result as $D(v)$. Appending a letter $x$ gives $`D(vx)=[D(v),x]`$ for nonempty $v$, since multiplying the slots after applying $S$ alone on the left gives zero on nonempty words (by the same append recursion starting from 1). Also $D(x)=x$.

In a nonzero nested commutator each added interval must meet the previous union. Starting with $O(L)$ choices, an interval extending the current arc has only $O(1)$ choices, including when it closes the circle. With $k$ extensions, the other choices are bounded by $C(k+1)$ each. The commutator norm loses at most a constant per step. Thus the coefficient at $t^n$ has norm at most

```math
 L C_1^n\max_{0\le k\le n-1}(k+1)^{n-1-k}
 \ \le\ L\left(\frac{C_2 n}{\log(n+1)}\right)^n .
```

Indeed the maximum of $(n-x)\log x$ has $x(1+\log x)=n$, so $x\le 2n/\log(n+1)$ by taking logarithms. Binomial choices of the extension steps are absorbed in $C_1$. The argument is on the full chain before restriction. To make the polynomial choice concrete, each letter can use one interval of length three per site, of norm below 4. There are at most four extending starts and at most $3(k+1)$ internal starts. Use $4^n$ for the free-word bound by evaluating the majorant at $1/4$, $8^n$ for the nested norm, $2^n$ for extension patterns and $4^n$ for the constant part of the position count. Thus $`C_1=256,C_2=512`$ suffice, and one may take $\kappa=1/(10^5 A)$.

On $|z|\le 4A$, choose $\kappa$ so $`4A C_2 n/(L\log(n+1))<1/2`$ through $N$ for large $L$. For $n\ge m$, keep $m$ factors of this expression and bound the rest by $2^{m-n}$. The sum starting at any fixed $m$ is $O(L^{1-m})$. Oddness and Cauchy's estimates give the first two bounds in (1). Both exponentials in the last estimate are bounded there uniformly in $L$, and agree through degree $N$. The Taylor tail bound on the smaller disk gives (1).

### Why the first wrap moves to the right

Reparametrize the cycle on $0\le s\le1$ so its Hamiltonian is $H+f'(s)Z$. On the first and last segments of length $3/10$ use $f'=-2/15$, and on the middle segment of length $2/5$ use $f'=1/5$. This keeps each pulse exponential unchanged. With $f(0)=0$, the endpoint is zero and $f$ is uniformly distributed on $[-1/25,1/25]$ in $s$. The periodic change of state $\psi=e^{-it fZ}\chi$ gives the Hamiltonian

```math
                 B_t(s)=e^{it f(s)Z}H e^{-it f(s)Z}.
```

Put $`\bar B_t=\int_0^1 B_t(s)\,ds`$. Each hopping entry is multiplied by $\mathrm{sinc}(t\Delta Z/25)$, where $\mathrm{sinc} x=\sin x/x$ with value 1 at zero. For real small $t$ the top eigenvalue cannot increase under this averaging. All remaining hopping weights are positive in magnitude, so the ground vector of $\bar B_t$ is positive in the full weight space and belongs to our sector. By the row bound, $`\|\bar B_t-H\|=O(Lt^2)`$. Thus its ground energy is below $-0.79L$ for small $t$, uniformly for large $L$. In this normalized ground vector, the retained part $H_{\rm n}$ contributes at least $-23L/30$. The deleted hops, with their sinc factors, therefore contribute below $-0.02L$. All their unweighted contributions are nonpositive. For these hops $4\le|\Delta Z|\le 8$, so $1-\mathrm{sinc}(t\Delta Z/25)\ge c_0t^2$ for an absolute $`c_0>0`$. Comparing on this vector with $H$ raises the ground energy by at least $0.02 c_0 Lt^2$.

To transfer the estimate to $K$, set $C=i[Z,H]$. Through degree two in the phase divided by $t$, expansion of the ordered exponential gives

```math
 \frac{K(Lt)}{t}=\bar B_t+t^2\alpha i[H,C]+O(Lt^4),
 \quad
 \alpha=-\tfrac12\int_{s>u}(f(u)-f(s))\,ds\,du,                   \tag{2}
```

for bounded $Lt$. Indeed $B_t(s)=H+t f(s)C+O(t^2)$. The second log term divided by $t$ is $`-it\int_{s>u}[B_t(s),B_t(u)]/2`$, and the nested third term vanishes with all arguments $H$. Odd powers in the divided phase and in $\bar B_t$ vanish. The remainder follows from the preceding coefficient estimate starting at degree five, or the sinc row bound for $\bar B_t$. The commutator in (2) is exactly the correction from conjugating $\bar B_t$ by $e^{-i\alpha t^2 C}$ to this order. For real $t$, the conjugation remainder is $O(Lt^4)$ by integrating the double commutator, whose norm is $O(L)$ by fixed-range locality. Likewise $`[C,\bar B_t-H]=O(Lt^2)`$ since the changed hopping amplitude depends on only six sites.

For real $z$ in any fixed positive compact interval containing $2\pi L/W$ in its interior, the width of $K(z)$ is therefore

```math
                    z W/L-\Theta(z^3/L^2).                       \tag{3}
```

Define $`z_*`$ by the first positive width $2\pi$, and $`t_*=z_*/L`$. These definitions use only a finite polynomial. Existence and $`t_*=2\pi/W+\Theta(L^{-3})`$ follow from (1) and (3). For uniqueness in this neighborhood, every ordered eigenvalue of $K(x)/x$ on the real interval has Lipschitz constant $O(L^{-2})$ by (1) and the min-max principle. Hence every difference of ordered eigenvalues of $K(x)$ increases with slope bounded below by a positive constant wherever that difference is near $2\pi k$, $k\ge1$ fixed, on $`0<x\le A`$. This statement about slopes follows directly by finite differences, even with multiplicities.

For an explicit lower correction one can take $c_0=16/(7\cdot625)$ by the sinc expansion. After (2) the width loss at $`t_*`$ is at least $`3\cdot10^{-5}Lt_*^3`$ for large $L$. Thus

```math
 t_*-2\pi/W\ge 3\cdot10^{-5}(L/W)t_*^3> 2\cdot10^{-5} L^{-3}
```

using $W\le46L/15$. The error from §4 is smaller than $10^{-5}L^{-3}$ eventually.

## 4. From analyticity to exact crossings

We give details of the continuation step. A tiny error in the exponential alone need not control a logarithm through a resonance. Take $\eta=e^{-\gamma L\log L}$ with $`0<\gamma<b/20`$, decreasing $b$ in (1) if necessary. All matrix-space derivative bounds here use the Hilbert–Schmidt norm, with its induced norm for linear maps. Conversion of the error in (1) costs at most $2^{L/2}$.

Consider the equation $e^{-iX}=U_s(z/L)$ near $X=K(z)$. The derivative on an increment $Y$ is

```math
    -i e^{-iK} \int_0^1 e^{isK}Y e^{-isK}\,ds .
```

The inverse of the integral operator is the function $iu/(e^{iu}-1)$ of $\mathrm{ad}_K=[K,\cdot]$, removable at zero. Its norm is $O(1/\eta)$ if all the resolvents of $\mathrm{ad}_K$ at the finitely many nonzero $2\pi k$ in a disk of radius $`2\sup\|K\|+2`$ are $O(1/\eta)$. In fact subtract their simple principal parts and use the absolutely converging power series for the remainder on the operator norm ball. The prefactor is uniformly invertible.

There are two useful regions of this estimate.

* If $|\mathrm{Im}z|\ge\eta$, divide the resolvent equation by $z$. The imaginary part of $\mathrm{ad}_{K(z)/z}$ has norm $O(L^{-2}|\mathrm{Im}z|)$ by (1) and reality on the real axis. The scalar $2\pi k/z$ has imaginary part of magnitude $`2\pi |k|\,|\mathrm{Im}z|/|z|^2`$. Taking the imaginary part of the inner product against any unit vector proves the bound after rescaling.
* On a real radius $r\in[0,A]$ call the radius good if all differences of eigenvalues of $K(r)$ stay more than $C\eta$ from the specified nonzero multiples. Take $C$ a sufficiently large fixed constant. Since $\mathrm{ad}_{K(r)}$ is self-adjoint, the same resolvent bound holds on $`|z|=r,\ |\mathrm{Im}z|<\eta`$ by perturbing from $r$ or $-r$ through distance at most $2\eta$. The same reasoning applies throughout a disk of good radii.

In either region there is a locally holomorphic solution within $\eta^2$ of $K$, unique in that ball. Indeed apply the inverse derivative at $K$ to the equation after removing the linear part. The nonlinear remainder on the ball has Lipschitz constant $O(\eta^2)$, by the exponential series and uniform operator norm bound. The resulting fixed-point map contracts with factor $O(\eta)$, with displacement at the center $O(2^{L/2}e^{-bL\log L}/\eta)=o(\eta^2)$. Iteration proves holomorphy locally, with slack in the estimates, and uniqueness glues the solutions. A fixed small disk at the origin is all good.

There are at most $O(4^L)$ bad intervals of length $O(\eta)$ by the slope estimate after (3) and oddness. In particular all radii below $`z_*-O(\eta)`$ are good. This proves the asserted lower bound. Also, **if the exact phase is analytic through a good circle**, then

```math
                 \|\Phi(z/L)-K(z)\|\le \eta^2
                     \qquad (|z|\le r).                          \tag{4}
```

Indeed reach the circle along the imaginary axis from the small disk and continue the nearby solution around the circle. Uniqueness of analytic continuation identifies it with the given phase there. Apply the maximum principle to matrix elements. This use of the circle avoids any assumption about inverse derivatives inside it.

The same construction localizes every nearest singularity on the bandwidth scale. If $`L\rho_L<A`$, a singular point $z$ of modulus $L\rho_L$ must have $`|\mathrm{Im} z|<\eta`$ and a bad radius. Otherwise the nearby solution above continues the germ locally through that point. For a good radius use the imaginary axis followed by the circle, and for a point with $|\mathrm{Im} z|\ge\eta$ use the imaginary axis and the arc on which this inequality persists. In each case the connecting arc can first be taken just inside the Taylor disk by local slack. Thus the modulus is within $O(\eta)$ of a real polynomial phase difference reaching a nonzero multiple of $2\pi$, by the slope estimate (extending the estimates slightly past $A$ if needed).

For $`a>0`$ small enough, $4^L\eta=o(\epsilon_L)$. If $`\rho_L>t_*+\epsilon_L`$, choose a good radius in $`(z_*+L\epsilon_L/2,z_*+L\epsilon_L)`$. Equation (4) and the slope bound force the Hermitian phase width to pass through $2\pi$ within the claimed window. The extremal eigenvectors are independent and have identical propagator eigenvalue there. This is the exact crossing condition in the results.

For the multiplicity claim take $`0<\delta\le1`$, reducing it if needed. Choose a good radius between $(1+\delta/3)2\pi L/W$ and $(1+2\delta/3)2\pi L/W$. Exponentially many ordered eigenvalues of $H$ are within $\xi L$ of the top for any fixed small $`\xi>0`$. To see this, use the span of orbit sums of words with $k=\lfloor \xi L/30\rfloor$ runs. There are at least
$\binom{L/3-1}{k-1}\binom{2L/3-1}{k-1}/(2L)$
orbits by compositions of the runs and intervening gaps. Here $N_2\ge L/3-2k$ and the absolute hopping row sum is $2k$, giving a quadratic form lower bound $9L/5-(4+32/5+2)k$ on the span. Use min-max. For sufficiently small $\xi$ depending on $\delta$, (1) and (4) now put each of those ordered phases more than $2\pi$ above the bottom at the good radius. Each must have attained equality on the way. This counts ordered level pairs, allowing simultaneous equalities at a single time.

In particular this argument does not assume that nonintegrability implies real level repulsion. Proving enough absence of exact degeneracies in this particular deterministic chain is the unresolved step.

## 5. Finite certification. Isolating the two relevant levels

This part is independent of the asymptotic estimates. Denote the bottom and top of $H$ by $a,b$, so $W=b-a$, and write $\mu=(a+b)/2$. The following parameters are rational. The number $g$ is a lower bound on both gaps from the respective extreme to the rest.

| $L$ | $g$ | $d$ | $r$ |
|---:|---:|---:|---:|
| 6 | 3.39 | 1.30 | .649 |
| 9 | 3.49 | .65 | .045 |
| 12 | 2.79 | .65 | .030 |
| 15 | 2.39 | .42 | .022 |
| 18 | 2.09 | .42 | .019 |
| 21 | 1.84 | .42 | .017 |

### 5.1 Static certificates

In orbit coordinates each word of orbit $i$ has the same amplitude, with weight $s_i$ the orbit size in the inner product. The integer matrix $h=5H$ is formed from the diagonal spin sums and $-5$ for every allowed swap, including swaps within an orbit. The diagonal $v$ stores $Z$. Weighted symmetry is checked. In particular, absolute row-sum bounds on a matrix whose absolute entries have this symmetry bound its weighted operator norm. This follows by applying Cauchy–Schwarz with the absolute entries as weights and summing with weights $s_i$.

The code constructs two real trial vectors by polynomial filtering, in units $1/S$, $S=2^{128}$. The only facts used are the direct integer checks of their squared norms within $10^{-30}$ of one and residuals for $H$ less than $10^{-27}/5$ at rational estimates $\hat a,\hat b$. Each estimate is within .002 of the respective entry $`a_0,b_0`$ of the code's data table divided by 1000. Below we use $`a_0,b_0`$ in those divided units.

For each of $H,-H$ the routine **negative** checks one negative pivot at shifts $`a_0+g+.010,-b_0+g+.010`$, respectively. To see the error allowance, let $`D_s=\mathrm{diag}(s_i)`$. The initial integer matrix is

```math
          1000\cdot 2^{48} D_s(\pm H-\text{shift}\cdot I)
```

up to simultaneous permutation. Each scalar Schur step rounds each symmetric trailing correction down to an integer, with error less than one per entry. The computed inertia is exact for the starting matrix plus the sum of all these errors padded with zeros. Indeed an additive error in the trailing Schur complement is realized by adding the same error to the trailing submatrix before elimination, leaving that pivot and its column unchanged. Induct backwards. No pivot is zero. After conjugating by $D_s^{-1/2}$ and undoing the scale, the perturbation norm is at most $`n^2/(1000\cdot2^{48})<10^{-10}`$, where $n$ is the dimension. Inertia and the min-max principle prove the gaps in the table and identify the trial eigenvalues. For $L=9$ the same test encloses every ordered eigenvalue in the intervals ending at

```math
 (-7.745,-4.200,-1.460,-.955,.940,2.430,6.205)
```

of length .005, enlarged by $10^{-10}$ at both ends.

Consequently the error of $\widehat W=\hat b-\hat a$ is less than $10^{-25}$. Expanding a trial vector in an orthonormal eigenbasis shows that its component off the true extreme has norm at most $2.01\cdot10^{-28}/g$. After choosing signs, each trial vector is within $2\cdot10^{-28}$ of the true unit vector. This also bounds errors in the commutator tests below, since $`\|[Z,H]\|\le 8\cdot 2L/3\le112`$ by rows.

### 5.2 Fourier representation and separation

Take $q=2\pi/t$, $\mathrm{Re}q\ge0$, $|q|\ge W-d$. On periodic vector functions of $s$ consider

```math
       \mathcal A(q)= -\frac{iq}{2\pi}\partial_s+B_{2\pi/q}(s)
       =\mathcal A_0(q)+V,\qquad
       \mathcal A_0(q)=\bigoplus_{j\in\mathbb Z}(H+jq).
```

The domain is periodic $H^1$, and $B_t$ is the exact gauge of §3. The unperturbed operator is normal. The diagonal Fourier resolvent is compact, and a Neumann series applies off the unperturbed spectrum at distance greater than $`\|V\|`$. On a separating contour the integral of the resolvent divided by $2\pi i$ is an analytic finite-rank projection. This follows from the resolvent identity (idempotence by two nested contours), compactness, and local Neumann expansion. Its rank remains constant under continuous perturbations keeping the contour free of spectrum, since projections less than one apart have equal rank. The same contour integrals with weights $\lambda,\lambda^2$ give the compressed power sums by taking traces.

At **each** $q$ a matrix $F_0$ with $`e^{-it F_0}=U_s(t)`$ exists by taking a scalar log at each nonzero eigenvalue and a finite nilpotent series in Jordan form. If $Y$ is the fundamental evolution for $B_t$, multiplication by $Y(s)e^{ist F_0}$ is invertible and periodic and conjugates $`-iq\partial_s/(2\pi)+F_0`$ to $\mathcal A$. Thus the spectrum consists of lifts of the propagator eigenvalues, with all $q$-translates and with Jordan multiplicities preserved, choosing the same scalar log on equal eigenvalues. This identity requires no prior global log branch.

Here are the details of the uniform perturbation estimates used by **isolation**. Set

```math
 z_0=\frac{2\pi}{25(W-d)},\quad
 D_k=\max_i\sum_j |h_{ij}|\,|v_i-v_j|^k,\quad
 D_v=\max_{h_{ij}\ne0}|v_i-v_j|.
```

Use an upper endpoint for $z_0$ throughout. With $u=25 f(s)$, uniformly distributed on $[-1,1]$, the linear term of $V$ is $it f[Z,H]$. Its remainder has norm bounded by $m u^2$, where

```math
 m=\frac{D_2 z_0^2}{10}\left(1+\frac{D_v z_0}{1-D_v z_0/2}\right),
 \qquad M=D_1 z_0/5+m.
```

Indeed the entrywise exponential remainder is bounded by the quadratic term times $`e^{D_v z_0}`$, and $j!\ge2^{j-1}$ for $j\ge1$. Hence $`\|V(s)\|\le M |u|`$. The checks give

```math
               g-d>2M,\qquad d>2r,\qquad W>4d .
```

The interior levels in each harmonic are separated as a group from all edge levels and from other harmonics' interior levels even after thickening their locations by $M$. This uses the reverse triangle inequality, with a loss of at most $d$ on an adjacent harmonic. The only possible meeting between different harmonics is between $b+jq$ and $a+(j+1)q$, since $|q+W|\ge |q|$. Resolve these as pairs.

For $L=6$, $`M<r`$ suffices. Otherwise use the two-dimensional orthogonal projection $P_0$ onto the unperturbed pair, say $b,a+q$, and $`Q_0=I-P_0`$. With normalized static edge vectors $x,y$, define

```math
 A_1=(\|[Z,H]x\|^2+\|[Z,H]y\|^2)^{1/2},
 \quad A_2=|\langle x,[Z,H]y\rangle| .
```

The code increases the computed upper estimates by $10^{-25}$ for static vector error. One has

```math
 \begin{split}
 \|VP_0\|,\ \|P_0 V\| &\le E=z_0 A_1/\sqrt3 +m/\sqrt5,\\
 \|P_0VP_0\| &\le J=z_0 A_2/\sqrt3+2m/3.
 \end{split}
```

For the linear term, bound the action on a linear combination by Cauchy–Schwarz in the two coefficients, and integrate $u^2$. The remainder acts on a vector of constant pointwise norm, so integrates with $u^4$. These arguments apply to the adjoint too. In the compression the linear diagonal vanishes, and the off-diagonal Fourier coefficient uses the same $1/\sqrt3$ bound. Each compressed remainder entry is at most $m/3$.

On the boundary of the union of radius $r$ disks about the pair, the distance to the other unperturbed levels is at least $g-d-r$. The code checks

```math
          g-d-r>M,\qquad J+\frac{E^2}{g-d-r-M}<r .
```

Thus the complementary block is invertible there and elimination changes the pair block by less than $r$. The same holds for every homotopy $\mathcal A_0+\lambda V$, $0\le\lambda\le1$. The union of the disks therefore contains two eigenvalues counting multiplicity, one per disk when disjoint. Together with the coarse $M$ inclusion and rank counts for the interior groups, this accounts for all the spectrum. Tangencies can be handled by arbitrarily small increases of $r$ using strict slack.

For $L=9$ the five interior levels are separately simple throughout this region. On a radius .2 circle about each interior level, compress to its **whole harmonic**. The complementary distance before perturbation is at least $g-d-.2$. The mean perturbation has norm at most $m/3$, the two coupling norms are at most $M/\sqrt3$, and the check is

```math
                 m/3+\frac{M^2}{3(g-d-.2-M)}<.2 .
```

The static intervals above have mutual distances greater than .4. The contour homotopy proves the assertion. For $L=6$ there is only one interior level.

### 5.3 Why the pair determines a Taylor singularity

On $|q-W|\le d$ let

```math
       \mathcal D(q)=(\lambda_1-\lambda_2)^2
```

for the pair near $b,a+q$. This is analytic by the power sums $`2\sum\lambda_j^2-(\sum\lambda_j)^2`$, using local separating contours. It is real nonnegative on the real axis there and respects conjugation. On $|q-W|=d$ the pair disks are disjoint throughout the homotopy. By the argument principle there are exactly **two** zeros counted with multiplicity in this disk, since at zero perturbation the discriminant is $(q-W)^2$. Outside this disk in the specified half-annulus the two levels are separated.

Suppose, as proved below, that the zeros are simple and conjugate $`q_c,\overline{q_c}`$, off the real axis. Then

```math
                        \rho_L=2\pi/|q_c|.                         \tag{5}
```

Start with small $t$ and select the lifts in harmonic zero. They give exactly the germ, since the lifts stay bounded as $q\to\infty$. Continue radially toward any point with $`|q|>|q_c|`$ in the right half-plane. Interior lifts stay isolated from all their other translates. Coincident interior lifts in the same group can use a common local scalar logarithm of the propagator, since no two distinct lifts in that group differ by a nonzero multiple of $q$. Indeed such a coincidence would meet a translated group. The two edge lifts can be followed separately, continuing one member of each adjacent pair, with their translates determined by addition of $q$. Within the disk about $W$, along the path the two distinct roots can be labeled locally and followed until a zero of $\mathcal D$. The lifts used for the two edge phases are the two roots of the same pair with **one shifted down by $q$**, as they were on entry. In particular they define local scalar logs on disjoint spectral groups before collision. Applying each scalar log by its contour integral against the matrix resolvent gives a local analytic matrix log there, including at coincident interior lifts. This describes continuation through every point on each such radial segment. The left half follows by oddness. Equivalently, if the Taylor disk ended earlier, radial continuation would extend it locally through every point of its boundary, impossible by compactness and uniqueness on overlaps.

Approaching $q_c$ along its ray, the two phase eigenvalues still have limiting difference $2\pi$ up to sign. If the phase extended holomorphically, on the isolated rank-two propagator subspace it would have two distinct simple eigenvalues at the collision. They would be holomorphic locally by the simple-root theorem. After undoing the shift one would obtain two holomorphic roots for the unshifted pair, contradicting the simple zero of their squared difference. The conjugate point and negatives work identically. This proves (5) and excludes any other nearest point. The proof also explains why a bare search for repeated eigenvalues, without tracking the lifts, would be insufficient.

## 6. Locating the two zeros

All computations in the verifier use integers or rational numbers. Square root upper bounds use integer square root and one unit of outward rounding. Bounds on $\pi$ use the alternating series for $\arctan$ in $16\arctan(1/5)-4\arctan(1/239)$, an identity obtained by tangent addition with the angles in the first quadrant.

### 6.1 Dimensions 3 and 7

For these rows the interior has no coincidences. Use the full discriminant in the $t$-plane

```math
     F(t)=\det[\mathrm{Tr}(U(t)^{j+k})]_{j,k=0}^{n-1}
          =\prod_{j<k}(\nu_j-\nu_k)^2 ,
```

where $\nu_j$ are the eigenvalues, by the Vandermonde determinant. The small-root centers in the verifier are exact Gaussian rationals with denominator $10^{70}$. The test at each center $t_0$ gives

```math
 |\widehat F(t_0)|<10^{-60},\qquad
 \left|\mathrm{Re}
 \frac{\widehat F(t_0+10^{-55})-\widehat F(t_0)}{10^{-55}}\right|>10
```

(up to a final rounding below $2\cdot10^{-165}$). We detail a conservative error budget.

* The fixed-point unit is $10^{-165}$. The code bounds $`\|H_\pm/2\|\le20`$ by rows. Both evaluations have $`|t|<.81,\ |\mathrm{Im}t|<.03`$. The degree 300 Horner exponential has tail bounded by $`e^{17}17^{301}/301!<10^{-200}`$. Each floor in a complex matrix entry introduces modulus error below two units. A whole matrix of such errors has weighted operator norm below $100$ units by diagonal similarity and $n\le7,\ \max s_i\le18$. Summing local errors with amplification at most $e^{17}$ gives exponential error below $10^{-154}$.
* True factors have norm below $`e^{.6}<2`$. The rounded product error is below $10^{-152}$. True and computed product norms are below 4. Propagating errors by multiplication through powers up to 12 costs at most $12\cdot4^{12}$ times the product error plus rounded matrix products. Trace errors are below $10^{-140}$, and each trace has modulus below $2\cdot10^8$. In the permutation sum even $7!\cdot 7(2\cdot10^8)^6$ times twice the trace error is below $10^{-80}$, covering the scalar multiplications as well. Thus both function errors are below $10^{-80}$.
* On the .01 disk around the center, $`\|U\|\le e^{1.6}<5`$, so $|F|\le10^{42}$. By Cauchy the error of the exact forward difference as a derivative is at most $2\cdot10^{46}10^{-55}$. Thus $`|F'(t_0)|>9`$. On the circle of radius $10^{-47}$ the Taylor remainder after the linear term is at most $2\cdot10^{46}10^{-94}$. The linear term dominates the constant and remainder. Rouché's theorem gives a simple zero within $10^{-47}$.

The center check places $2\pi/t_0$ inside $`|q-W|<d-.009`$ allowing for the static and $\pi$ rounding errors. The whole tiny disk therefore maps inside the pair region. This zero must be a pair coincidence. Its conjugate in $q$ supplies the second distinct zero, exhausting the count of §5.3. The reported radius uses the center modulus with $2\cdot10^{-45}$ allowance before decimal formatting.

### 6.2 Dimensions 29 through 2829

Here the verifier needs only two **real** trial states at a single real $q_0$. Denote their energy parameters by $`e_1,e_2`$, let $`\beta=|e_1-e_2|/2`$, and put $`t_0=2\pi/q_0`$. The actual target lifts are $`q_0/2+e_j`$. The direct checks give

```math
 \begin{split}
 &20<q_0<46,\quad |q_0-W|<.005,\quad |e_j-\mu|<.006,
 \qquad 10^{-18}<\beta<1.1\cdot10^{-5},\\
 &1<\|x_j\|<2,\qquad
 \|\mathrm{Re}(P_j x_j)\|<\pi\beta/(20000q_0),\\
 &P_j=e^{-it_0(H_--e_j I)/4}e^{-it_0(H_+-e_j I)/4}.
 \end{split}                                                     \tag{6}
```

Subtraction from a matrix here means a scalar times the identity. The real part is taken in the real word basis. To construct the trials, **solve** starts with the sum and difference of the static edge vectors, corrects projected residuals by a polynomial approximate inverse of the static cosine, and adjusts $q,e_j$ from their edge components. None of the checks depend on convergence of this iteration.

For the actual checks the code uses 43 Horner steps per factor with scale $S$. The function **F** uses $25H_\pm=rh+4(5-r)Z$, with $r=6,4$, respectively. Each exponent has norm at most 2 by the direct row tests. Each real coefficient $k/S$ in the routine differs from $\pi/(50 q_0)$ by at most $2/S$. The induced change of the exponent is less than $5000/S$, since $`\|25(H_\pm-e_j I)\|\le100 q_0/\pi`$. Every complex-vector floor error has norm less than $500/S$ because the sum of orbit weights is at most 116280. A degree-43 exponential has truncation error below $e^2 2^{44}/44!$. The coefficient perturbation costs at most $e^3\cdot5000/S$ in operator norm by telescoping powers. Floor errors in a factor sum to at most $e^3\cdot500/S$. With input norms below 2 and true factors unitary, these estimates are well within the added $10^{-29}$ for the two factors, and also for the intermediate vector. All tests are performed on unnormalized vectors before using $`\|x_j\|>1`$.

The transpose with respect to the real weighted inner product satisfies $`P_j^{\mathsf T}P_j=e^{it_0 e_j}U_s(t_0)`$. Since $P_j$ is unitary and $x_j$ is real,

```math
 \|(e^{it_0 e_j}U_s(t_0)+I)x_j\|=2\|\mathrm{Re}(P_j x_j)\|.
```

For lift distances $0\le l\le q_0/2$ the chord length is $`2\sin(\pi l/q_0)\ge4l/q_0`$. The spectral theorem and (6) give an actual lift within $\beta/10000$ of each target. Both are in the isolated pair by §5, and they are distinct. All other lifts modulo $q_0$ are at distance greater than $1.99\beta$ from each respective target. Thus each normalized trial has projection off its true eigenspace of norm below $\pi/(10000\cdot4\cdot1.99)$. After a phase choice its distance from the corresponding unit eigenvector is below .00006.

We also need a first derivative. For a true normalized eigenvector $x$ at a simple real eigenphase $\theta(t)$, let $R=e^{-itH_+/4}$. Differentiation of the three factors in $U_s$ gives

```math
       \theta'(t)=\tfrac12\langle x,H_+x\rangle+
                    \tfrac12\langle Rx,H_-Rx\rangle .
```

Indeed the outer two derivatives use the eigenvector on opposite sides, and the middle pulse commutes with $H_-$. For the lift $q/2+e(q)$, $\theta=\pi+t e(q)$ modulo $2\pi$, so $e'(q)=(e-\theta')/q$. The routine **moment** evaluates the quadratic forms times 25, using the intermediate half-step vector in (6), whose extra scalar phase is immaterial. The computed trial slopes differ by less than .005. The row checks give $`\|H_\pm\|<q_0`$, so the unit-vector error changes either slope by at most $2\cdot .00006$, plus less than $10^{-8}$ for energy and arithmetic errors. The true slope difference is less than .006. Since the same $q/2$ is added to each lift, we conclude

```math
           3.99\beta^2<\mathcal D(q_0)<4.01\beta^2,
                 \qquad |\mathcal D'(q_0)|<.03\beta.              \tag{7}
```

It remains to control the complex continuation without resolving a complex spectrum numerically. On $|q-W|=d$ there is one root in each $r$-disk. Thus

```math
             |\mathcal D(q)-(q-W)^2|\le 4r(d+r)
```

there and throughout the disk by the maximum principle. Write $X=q-q_0$, $D_0=d-.005\ge .415$. The code checks $`4r(d+r)/D_0^2<.24`$. By Cauchy,

```math
 \mathcal D(q_0+X)=c_0+c_1 X+c_2 X^2+\sum_{j\ge3}c_j X^j,\quad
 .76<c_2<1.24,\quad |c_j|\le .24D_0^{2-j}\ (j\ge3)
```

with real coefficients. For $|X|\le3\beta$ the tail has modulus below $.001\beta^2$ by summing the geometric series. Equation (7) shows quadratic dominance on that circle. On the real diameter the polynomial through degree two is positive even after the tail error, by (7). Hence both zeros lie inside and form a simple nonreal conjugate pair.

At either zero, $`3.899\beta^2<c_2|X|^2<4.101\beta^2`$. Moreover the absolute imaginary part of the tail divided by $|\mathrm{Im}X|$ is bounded by
$`\sum_{j\ge3}j\, .24 D_0^{2-j}(3\beta)^{j-1}<.001\beta`$.
The imaginary part equation then gives

```math
       |\mathrm{Re}X|<.021\beta,\qquad
             1.7\beta<|\mathrm{Im}X|<2.4\beta .
```

In particular $`||q_c|-q_0|<\beta/20`$. Formula (5) yields exactly the interval used in **root**. In the largest row, the verifier works with a half-gap near $2.64\cdot10^{-18}$. An unqualified floating-point eigenvalue coincidence at this precision would give no branch certificate.

## 7. Reproduction and interpretation

Run **python3 verify_all.py** with Python 3.10 or newer. The code is standalone and single-threaded. The output file is its standard output, with decimal radius bounds rounded outwards. The printed $W,q_0,\beta$ and center values are truncated display values. The actual checks use the underlying rational numbers. The zero-potential control must fail one of the 64 inequalities. The proof uses ordinary analysis and linear algebra in addition to these finite checks. It has not been formalized in Lean.

For the suggested empirical fit, use the six midpoints of the radius intervals in the transcript, and the displayed bandwidths. For $u=\log W$ or $\log L$, $v=\log\rho_L$, the fitted slope is $\sum (u-\bar u)v/\sum(u-\bar u)^2$ and the prefactor is $\exp(\bar v-\mathrm{slope}\cdot\bar u)$. Rounded descriptive fits are

```math
        \rho_L\simeq 6.27955\,W^{-0.999816},
        \qquad
        \rho_L\simeq 9.41938\,L^{-1.39418}.
```

The bandwidth per site is still growing from about 1.35 to 2.16 in this sample. A direct size exponent from these six rows is therefore particularly sensitive to finite-size effects. The asymptotic theorem and the finite certificates together narrow the issue to the exact behavior of crossings. They do not determine whether $\rho_L$ tends to zero.

