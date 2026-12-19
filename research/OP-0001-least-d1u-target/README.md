# OP-0001 · The least abelian target for an exact basis design

**Author:** Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)  
**Proposal package for Physics Commons, 19 December 2026.** [Issue text](proposal.md) · [Sources and duplication check](sources.md) · [Research log](log.md) · [Verifier](verify_all.py) · [Captured run](verification_output.txt) · [AI trajectory](trace/)

For finite abelian groups $A,B$ of orders $d,n$, write $D_a f(x)=f(x+a)-f(x)$. The parameter $N(d)$ minimizes $n$ over both groups and all maps whose $D_a f$ are injective for $a\ne0$. We ask for its exact value when neither successive integer $d,d+1$ is a prime power. The general problem remains open in the sources checked.

| $d$ | Certified interval for $N(d)$ | Remaining smaller orders than the witness | Witness basis count |
|---:|:---|:---|---:|
| 14 | $N(14)=20$ | None | 21 |
| 20 | $23\le N(20)\le31$ | 23–30 | 32 |
| 21 | $25\le N(21)\le31$ | 25–30 | 32 |
| 33 | $35\le N(33)\le61$ | 35–60 | 62 |

The advance over [review #3301](https://github.com/OpenRSI-Foundation/physics-commons/issues/3301) is the exclusion of orders 23 and 24 in dimension 21. These finite computations are supplied for review. No claim of priority or of an exhaustive literature search is made. All four upper bounds use earlier maps. The intervals make no assumption that feasibility is monotone in target order.

**Form selection.** The research question grew out of OP-0001 and the accepted [#3243](https://github.com/OpenRSI-Foundation/physics-commons/issues/3243). The strongest prior-art concern is [McConnell–Gross, p. 2](https://arxiv.org/pdf/0710.1502#page=2). The small-target challenge is old. Their formal parameter fixes the domain, whereas this proposal lets its isomorphism type vary at fixed order. We found no earlier explicit statement of this exact two-group minimum over the requested range. The distinction disappears for squarefree inputs. Editors may regard this as a literature problem, so the overlap is stated in the issue text.

The [proposal](proposal.md) follows the live [newly posed problem form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-newly-posed-problem.yml). The [log](log.md) records the methods and searches; [trace/](trace/) holds the sanitized timestamped trajectory.

## Reproduce the checks

Run from the package directory with CPython 3.10 or newer. No packages, downloads, local research files or compiled extensions are required.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -B -IS -W error verify_all.py
```

The reference run took about 39 seconds on one thread. Six expected `REJECT` lines precede the finite exclusions. The run must end in `PASS` and return status 0. The script refuses optimized execution. The verifier checks the finite statements below. Theorems imported for general $d$ have separate citations and arguments.

### Check a proposed construction

```sh
python3 -B -IS -W error verify_all.py --check-map '{"A":[3],"B":[3],"f":[0,1,1]}'
python3 -B -IS -W error verify_all.py --check-map '{"A":[2,2],"B":[7],"f":[0,1,2,4]}'
```

`--check-map` accepts a JSON literal, a file path, or `-` for standard input. The arrays `A` and `B` list orders of cyclic factors. Elementary divisors and unsplit cyclic factors such as `[20]` both work. Each factor is an integer at least two. The empty product is trivial and the source order must be at least two. Use lexicographic input order with the last coordinate varying fastest. Each value is a coordinate array of the target rank with residues from zero to one below each modulus. A single cyclic target also accepts scalar residues. Extra metadata is ignored. Booleans, floating-point coordinates, duplicate keys, malformed shapes and out-of-range residues are rejected. The checker verifies injectivity of each nonzero derivative, allowing repeated outputs of $f$ itself. It certifies an upper bound only.

An invalid candidate returns status 1. A collision report names the shift, two inputs and common difference. The following deliberate failure commands should also return 1. Omitting the control name runs all six.

```sh
python3 -B -IS -W error verify_all.py --fail-control constant
python3 -B -IS -W error verify_all.py --fail-control local
```

## Witnesses and base cases

Write $C_r=\mathbb Z/r\mathbb Z$. The four witnesses have cyclic source and target. The formulas reproduce the corresponding value lists in [the pinned materials for #3243](https://github.com/hmyuuu/OP/tree/d73ef1126fb867f9d89ae73db3a780ad3b85b276/problems/PC-011808-weighted-2-design-bases/submission). Index from zero.

- $14\to20$ uses `[0,4,1,12,4,18,8,3,3,19,17,16,9,15]`. This witness attains the minimum already reported by McConnell and Gross.
- $20\to31$ uses $f(2k)=15^k$ and $f(2k+1)=11\cdot15^k$ modulo 31.
- $21\to31$ uses `[0,22,12,8,25,7,30,18,23,16,19,19,16,23,18,30,7,25,8,12,22]`.
- $33\to61$ uses $f(i+11j)=c_i47^j$ modulo 61 for $`0\le i<11`$ with `c=[1,2,24,54,50,6,34,48,21,4,45]`.

Necessarily $n\ge d$. If $d$ is even, Cauchy's theorem supplies $a\ne0$ with $2a=0$. Since $`D_a f(x+a)=-D_a f(x)`$, no value in $`B[2]=\lbrace b:2b=0\rbrace`$ is possible. Thus $n\ge d+|B[2]|=d+1+t_2(B)$, counting only elements of exact order two in $t_2$. This is Lemma 6.1 of the [earlier proof](https://github.com/hmyuuu/OP/blob/d73ef1126fb867f9d89ae73db3a780ad3b85b276/problems/PC-011808-weighted-2-design-bases/proof.md).

For an odd prime power $d$, squaring on the additive group of the field works since the derivative has nonzero slope $2a$. Hence $N(d)=d$. For even $d$ with $q=d+1$ a prime power, take a generator $g$ of $\mathbb F_q^\ast$ and use $f(i)=g^i$ from $C_d$ to the additive field. Multiplication by $g^a-1$ is invertible, so $N(d)=d+1$. The verifier checks the former at 3 and 9 and the latter at 2, 4, 6, 10, 12, 16 and 18.

## Why this counts indexed bases

Use the standard basis and, for each character $\delta$ of $B$, the basis with entries $\gamma(x)\delta(f(x))/\sqrt d$ indexed by characters $\gamma$ of $A$. The standard vectors have individual weight $1/[d(d+1)]$, all others $1/[n(d+1)]$. Each twisted Fourier matrix is unitary. After scaling the weighted second moment by $d(d+1)$, character orthogonality gives its matrix entry with indices $(i,j;k,l)$ as

```math
[i=j=k=l]+[i+j=k+l]\,[f(i)+f(j)=f(k)+f(l)] .
```

The required entry is $[i=k,j=l]+[i=l,j=k]$. These agree precisely when unordered graph sums, including doubles, are unique. Rearranging a collision yields a repeated directed difference and conversely. This proves equivalence for these weights and this family. [Roy–Scott, Theorem 4.2](https://arxiv.org/pdf/quant-ph/0703025#page=9) supplies the construction.

In general the bases are indexed and repetitions can occur. For the four witnesses $`n<2d`$. If two distinct twists shared a ray, their quotient character would be constant on each derivative image, so a proper kernel coset of size at most $n/2$ would contain $d$ elements. The standard basis has no flat ray. Thus the displayed witness counts are also counts of distinct bases. For unrestricted designs only $m(d)\le N(d)+1$ follows.

### A Fourier constraint

Put $S(\gamma,\delta)=\sum_{x\in A}\gamma(x)\delta(f(x))$. Write $E$ for the number of ordered quadruples with equal graph pair sums. Expanding the fourth powers and summing the characters yields $dnE$. Diagonal and swapped pairs account for $2d^2-d$ quadruples. Every other quadruple is a collision, so the following equality characterizes d1u.

```math
\sum_{\gamma,\delta}|S(\gamma,\delta)|^4=dn(2d^2-d).
```

For each fixed $\delta$, Parseval gives $\sum_\gamma |S|^2=d^2$. At the trivial twist the fourth powers sum to $d^4$. Subtracting this row and expanding the square gives

```math
\sum_{\delta\ne 1}\sum_\gamma (|S(\gamma,\delta)|^2-d)^2
=d^2(d-1)(n-d).
```

Hence at $n=d$ every nontrivial twist has flat Fourier magnitudes $\sqrt d$. This gives mutual unbiasedness of the character bases. At $`n>d`$ at least one squared magnitude differs from $d$ by at least $\sqrt{d(d-1)(n-d)/(n-1)}$. The variance alone does not rule out the remaining orders.

The verifier counts graph pair sums and separately evaluates the character expressions. For group exponent $L$ it finds a prime $p\equiv1\bmod L$ larger than $nd^5$ by trial division and verifies a root of exact order $L$ modulo $p$. It replaces each conjugated root by its inverse. Orthogonality makes the complete sums integers, and the number of terms and $|S|\le d$ put the second moment, fourth moment and squared-deviation sum below $p$. Reduction therefore determines the integers exactly.

## General bounds in the question's range

An equal-order map is planar because an injection between equal finite sets is bijective. [Blokhuis–Jungnickel–Schmidt, *Proc. Amer. Math. Soc.* 130, 1473–1476 (2002), Corollary 1.3](https://doi.org/10.1090/S0002-9939-01-06388-2) forces a prime power. At $n=d+1$ every derivative omits the same element $t=\sum_{b\in B}b$ by telescoping. If $t=0$ the map is injective. This is exactly the circular Costas situation of [Rubio–Torres, Theorem 24](https://arxiv.org/pdf/2210.16661#page=12), forcing $n$ to be a prime power.

For clarity, the remaining case $t\ne0$ needs more than the Costas theorem. Here is a version of the argument of [Zhang and Cui, pp. 7–8](https://github.com/DelicateNorman/pc-11808/blob/14eb5c75bde7fb429ebc3d137cdcc02f5108d2c7/proof.pdf). Pairing inverses shows that $t$ is the unique involution. Write $n=2m$. At most one of each pair $y,y+t$ is occupied. The fiber counts $c_y$ have sum $2m-1$ and sum of squares $4m-3$, since each nonzero derivative uses zero once. This is the minimum sum of squares on $m$ slots with that sum, by moving a unit from a larger slot to a smaller one whenever they differ by at least two. Thus there are $m-1$ doubles and one singleton. Translate the singleton to zero and let $D$ indicate occupied positions, so $c=2D-[\thinspace \cdot=0]$.

Counting differences gives $`\sum_y c_{y+z}c_y=d[z=0]+(d-1)[z\ne t]`$. Modulo four, this says $D(z)+D(-z)\equiv m-1\bmod 2$ off $0,t$. For every character $\chi$ with $\chi(t)=-1$, we get $|\widehat c(\chi)|^2=4m-3$ using $`\widehat c(\chi)=\sum_y c_y\chi(y)`$. Summing the transforms on this half of the dual against $\overline{\chi(z)}$ gives $`m(c_z-c_{z+t})`$.

- If $m$ is odd, $c$ is even as a function. Its transforms here are real, hence $\pm\sqrt{4m-3}$. At zero, $m$ is an integer multiple of that square root. Therefore $4m-3$ divides $m^2$ and also $9$, giving $m\le3$.
- If $m$ is even, $D(z)+D(-z)=1+[z=0]-[z=t]$. Hence the real part of $\widehat D$ is one on this half of the dual and $\widehat D-1=\pm i\sqrt{m-1}$. Apply the same half-dual sum to $D-[\thinspace \cdot=0]$ at any nonzero occupied position. Then $m/(i\sqrt{m-1})$ is a sum of signed roots of unity, hence an algebraic integer. Its rational square must be integral, forcing $m-1$ to divide $m^2$, or $m=2$.

Thus $`d>5`$ excludes the noninjective case, proving $N(d)\ge d+2$ in the requested range.

For the linear upper bound let $p$ be the least odd prime at least $d-1$. Use $x^2\bmod p$ for $`0\le x<d`$ on the cyclic domain. Add a first coordinate $x\bmod 2$ for odd $d$, or $[x\ge d/2]\bmod 3$ for even $d$. It suffices to examine shifts $1\le a\le d/2$. The added coordinate distinguishes the inputs wrapping past $d-1$ from the rest. Within each part the quadratic difference is affine in $x$, with slope $2a$ or $2(a-d)$ modulo $p$. Each part has at most $p$ inputs with distinct residues. A zero slope can occur only on a singleton in this range. This proves the bounds in the draft directly, following [McConnell–Gross, Propositions 8 and 10](https://arxiv.org/pdf/0710.1502#page=3).

## Reproducible finite obstructions

### Small projections for dimensions 20, 21 and 33

The numerical lower bounds below can be checked independently of the general classification. These tests rework [#3301](https://github.com/OpenRSI-Foundation/physics-commons/issues/3301) using only integer vectors. All targets of orders 21, 22, 33 and 34 are cyclic since those orders are squarefree. Both sources of order 20 have a nontrivial sign character.

For $(d,n,r)=(21,21,7)$ or $(33,33,3)$, project the outputs into $C_r$. Let $v_i$ be the number over residue $i$ minus $h=n/r$. Every nonzero-shift derivative is a permutation, so before centering the correlation at lag $j$ is $d[j=0]+(d-1)h$. Subtracting the mean yields

```math
\sum_i v_i=0,\qquad \sum_i v_i v_{i+j}=n[j=0]-h .
```

For $(20,21,7)$ each derivative omits zero. Let $v_i$ instead sum the source signs over inputs going to residue $i$. Its total vanishes. The diagonal contributes $d[j=0]$, and each shift $a\ne0$ contributes its sign times $h-[j=0]$. Summing the nonidentity signs gives $-1$, hence exactly the same equations. The verifier enumerates every zero-sum integer vector of squared length $n-h$ by bounding the remaining sum using Cauchy–Schwarz. For $r=7$ all 3,066 fail the off-zero tests. For $r=3$ the sphere is already empty.

For the three remaining cases use $g(x)=(-1)^{f(x)}$. Each derivative sums to zero in the target, so omitted elements sum to $n/2$. For $20\to22$ the pair has opposite parities. For $21\to22$ and $33\to34$ the missing singleton is odd. Thus $\sum_x g(x+a)g(x)$ for $a\ne0$ equals zero, one and one respectively. Summing over all shifts requires the integer square $(\sum_x g(x))^2$ to equal 20, 41 or 65, respectively. This excludes all three.

### Dimension 14

The full list of possible targets at orders 14–19 is in `order14`. The involution test removes order 14 and all four noncyclic groups of order 16. For each of the six others, `check14` identifies the source with $`C_7\times C_2`$. Write its two rows as seven ordered columns $`(u_i,v_i)`$ and $`t_i=v_i-u_i`$. The vertical derivative requires 14 distinct values $\pm t_i$.

1. For cyclic targets set $e=1$. For $`C_2\times C_3^2`$ set $e=(1,0,1)$. The automorphism orbit of $e$ contains more than $n-14$ elements, checked using units or invertible two-by-two matrices over the field of order three. Some signed vertical difference belongs to it. By swapping rows, translating the target and applying a target automorphism the corresponding column becomes $(0,e)$.
2. The affine group on $C_7$ acts transitively on ordered pairs of distinct indices. Among **all** normalizations in step 1 and choices of second column take the lexicographically least second column. Put the two at indices zero and one. For every unordered column pair, `least` in both orders computes the smallest possible normalized second column for that pair, with a sentinel above all values if neither can be first. This minimum must be at least the chosen threshold. Conversely the first two columns themselves realize the threshold. Sorting compatible pairs by threshold is only a speedup.
3. Enumerate the remaining columns in index order. Exclude equal or opposite $t_i$. For a pair $(u,v),(r,s)$ record $(r-u,s-v)$ for unchanged row and $(s-u,r-v)$ for changed row. Negate both lists if needed to orient the horizontal shift into $`\lbrace 1,2,3\rbrace`$. The two entries in each list are distinct by the vertical test. For each shift and row type reject repeated target differences. The bit masks `block` preclude collisions with already placed pairs, and `bm` also checks collisions between pairs created in the same step. Every extension with distinct differences survives these checks.

No branch reaches seven columns. The transcript records counts of thresholds followed by counts of prefixes of lengths two through six.

### Dimension 21, target 23

Both groups are cyclic. Each nonzero derivative misses two distinct elements summing to zero, hence a pair $\pm t$ with $t\ne0$. In particular it uses zero once. For a **fixed** nonzero output difference $b$, if input difference $a$ realizes it, then the same derivative also takes $-b$. Reversing this latter pair realizes $b$ at $-a$. No nonzero $a$ equals $-a$. The input differences realizing $b$ are thus distinct, even in number, and sum to zero.

Let $F_i=f^{-1}(i)$, $`c_i=|F_i|`$, and $`s_i=\sum_{x\in F_i}x`$ in $C_{21}$. Counting pairs gives

```math
\sum_i c_i=21,\qquad \sum_i \binom{c_i}{2}=10,\qquad
R_b=\sum_i c_i c_{i+b}\in\lbrace 0,2,\ldots,20\rbrace
\quad(b\ne0).
```

Summing the corresponding input differences imposes a second constraint.

```math
\sum_i (c_{i-b}-c_{i+b})s_i=0\pmod {21}
\quad(b\ne0),\qquad \sum_i s_i=0\pmod {21}.
```

The verifier applies the following complete search.

1. `profiles` enumerates odd-weight parity masks of length 23 containing position zero. This loses no case by translation. The all-ones mask exceeds 21. Each nontrivial cyclic overlap must have even size by $R_b$. It suffices to check shifts 1–11 by reversal. Of 1,057 such anchored masks, five remain up to affine permutations of the target. Keeping a largest rotation first is safe because its first bit is one.
2. Lift each parity mask by increments of two at nondecreasing indices. Increasing an entry $k$ by two consumes $2k+1$ of the ten unordered equal-output pairs. Each future increment costs at least one. Check all $R_b$ and remove affine duplicates. There are 1,721 surviving lists before this last reduction and 230 after it.
3. Every list has a singleton, checked explicitly. Translate the input to put the first singleton at zero. Solve the displayed equations for the occupied labels with this normalization by elimination modulo 3 and 7, then combine every pair of solutions by the Chinese remainder theorem. There are 3,684 solutions. Distinct singleton labels need distinct inputs, leaving 173.
4. For each solution enumerate every subset of $C_{21}$ of the specified size and sum for each fiber. Demand disjointness. Record every unordered input pair by the graph difference oriented to first coordinate in $`\lbrace 1,\ldots,10\rbrace`$. Reject any repeated record, including repetitions internal to a fiber or between the same two fibers. Since there are 21 inputs in total, a full placement would give a map. None of the 1,203,670 recursive calls reaches one.

### Dimension 21, target 24

The candidates are $C_3\times H$ with $`H=C_8,C_4\times C_2,C_2^3`$. Projection onto a quotient of order $k$ permits at most $24/k$ occurrences of any derivative value. We need only the successive quotients of $H$ of orders 2, 4 and 8. Use the low bits of $C_8$, the $C_4$ coordinate of $`C_4\times C_2`$, or successive coordinates of $C_2^3$. Check shifts 1–10 throughout by reversal.

1. Complement the binary projection to have support size $w\le10$. For each shift the number of bit changes is even and between 9 and 12, hence 10 or 12. Its sum over all shifts is $2w(21-w)\ge200$, giving $8\le w\le10$. Translate the support to contain zero and take representatives under all affine input permutations. This leaves 41 classes, split as 3, 17 and 21.
2. For each low bit $X$ enumerate the next bit $Y$. Require $Y(0)=0$ by translation. Also set $Y(j)=0$ at the first position with $X(j)=0$. The transformation $Y\mapsto Y+X+1$ over the binary field toggles that bit and fixes $Y(0)$. It lifts to multiplication by three followed by addition of two on the cyclic coordinate, or an affine shear on binary coordinates. The second difference bit is the XOR of the two $Y$ bits, with a borrow for a low-bit transition from one to zero in the cyclic case. Applying the cap six leaves 19 cyclic and 40 binary quotient maps.
3. When a quotient difference occurs six times the third bit must split its occurrences three and three. The XOR of those six high differences is one. This gives constraints over the binary field on the high bits, including a borrow exactly for $C_8$ when the low residue decreases. Fix the high bit at input zero to zero by translation. Eliminate by highest pivot and enumerate all free variables, solving pivots in increasing order. Finally check **every** split against the cap three, including groups smaller than six. No order-eight projection survives.

The proof uses only necessary quotient conditions. No assumptions about the remaining $C_3$ coordinate are needed. The arguments above establish the table without searching any target of order 25 or larger in dimension 21.
