# OP-0072: the shortest universal pulse sequence of order 4 has 13 pulses

**Status: PARTIAL RESULT.** The question "is there a sequence with $N\le 23$ pulses of order 6?" stays open.
This file settles the listed partial goal $n(4)=13$ and excludes palindromes of 13 and 15 pulses at order 6.

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Method:** computer-assisted. The algebra is checked exactly. The exclusion is a finite box search in double precision with explicit error margins. The program is `verify_all.py`.

## 1. Results

One pulse is

$$U(\phi)=\begin{pmatrix} a & b\,e^{i\phi}\\ -b^*e^{-i\phi} & a^*\end{pmatrix},\qquad a=qe^{i\alpha},\quad b=pe^{i\beta},\quad p=\sqrt{1-q^2}.$$

A sequence has **order $r$** if $[U(\phi_N)\cdots U(\phi_1)]_{11}=O(q^{r+1})$ for all $\alpha,\beta$. Let $n(r)$ be the smallest length of a sequence of order $r$.

**Theorem 1.** $n(4)=13$. No sequence of 12 or fewer pulses has order 4. The phases need not be symmetric.

**Theorem 2.** No palindromic sequence ($\phi_{N+1-k}=\phi_k$) of $N=13$ or $N=15$ pulses has order 6. With Theorem 1, a palindromic sequence of order 6 needs at least 17 pulses.

**Corollary.** $n(r)\ge 13$ for every $r\ge4$. In particular $13\le n(6)\le25$ and $13\le n(8)\le25$. So lengths up to 12 are excluded in the target problem.

The bounds known before, in the problem statement, were $11\le n(4)\le 13$ and $11\le n(6)\le 25$.

**Not proved here:**

- whether a sequence with $13\le N\le 23$ and order 6 exists;
- whether a non-palindromic sequence of 13 or 15 pulses has order 6;
- anything about palindromes with 17 to 23 pulses.

## 2. The equations

**Paths.** Expand the $(1,1)$ entry over paths through the two levels. At each pulse a path *stays* or *flips*. A stay gives $a$ in level 1 and $a^*$ in level 2. A flip gives $be^{i\phi_k}$ or $-b^*e^{-i\phi_k}$. The path starts and ends in level 1. So both flip types occur equally often, and $\beta$ drops out.

I read the product in the order $U(\phi_1)\cdots U(\phi_N)$. The other order is the same problem for the reversed phase list. This does not change $n(r)$, and it does not change palindromes.

A path with $d$ stays has $N-d$ flips, an even number. Let $c_{ij}$ be the coefficient of $a^i(a^*)^j$ after the factor $p^{N-i-j}$ is removed. Then

$$U_{11}=\sum_{i,j}c_{ij}\,p^{N-i-j}q^{i+j}e^{i(i-j)\alpha}.$$

For fixed $i+j$ the frequencies $i-j$ differ. $p^{N-i-j}$ is a power series in $q^2$ with constant term 1. Go upward in degree. Order $r$ holds exactly when $c_{ij}=0$ for all $i+j\le r$.

*Even $N$.* The path without stays gives $|c_{00}|=1$. So no even length works. From now on $N$ is odd, and only odd degrees occur.

**Angles.** Put $A_k=\sum_{l<k}(-1)^{l-1}\phi_l$, $T=A_{N+1}$, $\theta_k=A_k+A_{k+1}-T$ and $u_k=e^{i\theta_k}$.

A stay reverses the sign pattern of the later flips. For stays $k_1<\dots<k_d$ with $d$ odd, the flips contribute the phase

$$A_{k_1}-(A_{k_2}-A_{k_1+1})+(A_{k_3}-A_{k_2+1})-\dots-(T-A_{k_d+1})=\theta_{k_1}-\theta_{k_2}+\theta_{k_3}-\dots+\theta_{k_d}.$$

Stay number $t$ is in level 1 exactly when the number $k_t-t$ of earlier flips is even. So it gives $a$ when $k_t+t$ is even, and $a^*$ otherwise. Hence

$$c_{ij}=(-1)^{(N-d)/2}\sum_{k_1<\dots<k_d}u_{k_1}\bar u_{k_2}u_{k_3}\cdots u_{k_d},\qquad d=i+j, \tag{1}$$

where the sum runs over stays with exactly $i$ factors $a$. Checks 1 and 2 confirm (1) in exact Gaussian rationals.

**Degree 1.** The equations say $\sum_{k\ \mathrm{odd}}u_k=0$ and $\sum_{k\ \mathrm{even}}u_k=0$.

**Reduced sums.** Fix the types and the inner stays $k_2,\dots,k_{d-1}$. The sum over $k_1$ is a sum of $u_k$ over $k<k_2$ in one parity class. By degree 1 it equals minus the sum over $k\ge k_2$ in that class. Use the shorter one. Do the same for $k_d$. Then merge with $u_k\bar u_k=1$. Call the result $F_{ij}$. At a solution $F_{ij}=0$. Checks 3 and 4 confirm the reduction: after elimination of $u_N$ and $u_{N-1}$ by the degree-1 equations, both sides are the same integer polynomial.

At $N=11$ the four degree-3 sums have 17, 34, 30 and 8 monomials.

**Symmetries.**

1. *Rotations.* Multiply all odd-position $u_k$ by one unit number and all even-position $u_k$ by another. Each $c_{ij}$ gets a common phase. Proof: a factor $a$ comes from an odd position with $u$, or from an even position with $\bar u$. A factor $a^*$ comes from an even position with $u$, or from an odd position with $\bar u$. There are $(d+1)/2$ factors $u$ and $(d-1)/2$ factors $\bar u$. So the net power of the odd rotation is $i-(d-1)/2$, and that of the even rotation is $j-(d-1)/2$. Both depend only on $(i,j)$.
2. *Conjugation.* $\theta\to-\theta$ conjugates all $c_{ij}$.

So for free phases we may set $\theta_2=0$, one odd-position angle to 0, and $\theta_4\in[0,\pi]$.

**Palindromes.** If $\phi_{N+1-k}=\phi_k$ with $N$ odd, then $A_{N+2-k}=T-A_k$. So $\theta_{N+1-k}=-\theta_k$, and the middle angle is 0. The $(N-1)/2$ angles $\theta_1,\dots,\theta_{(N-1)/2}$ remain. Conjugation allows $\theta_2\in[0,\pi]$. At a solution $\operatorname{Re}F_{ij}=0$. Only this real part is used.

## 3. Upper bound

The published sequence U13a [1, Table I] has phases

$$(0,9,42,11,8,37,2,37,8,11,42,9,0)\,\pi/24 .$$

Check 5 expands it exactly in $\mathbb Z[\zeta_{48}]$. All $c_{ij}$ with $i+j\le4$ vanish, and some coefficient of degree 5 does not. So $n(4)\le13$. The bound $n(6)\le n(8)\le25$ comes from U25a in the same table (check 6).

## 4. Lower bound

**$N=1,3$.** One degree-1 sum has a single term of modulus 1.

**$N=5$.** The reduced sum $F_{03}$ is a single unit number (check 11). So degree 3 cannot vanish.

**$N=7,9,11$ (order 4) and $N=13,15$ palindromic (order 6).** These use the box search below. A *box* is $\theta=x+(h_1t_1,\dots,h_nt_n)$ with $|t_i|\le1$. The start box covers the whole space after the symmetries. Three steps are applied. Each step keeps every solution in the box.

**Step A: closing discs.** For $h\le\pi/2$ the arc $\{e^{i(x+s)}:|s|\le h\}$ lies in the disc with centre $\cos h\,e^{ix}$ and radius $\sin h$. Proof: the squared distance is $1+\cos^2h-2\cos h\cos s\le\sin^2h$. For larger $h$ take the unit disc. By degree 1, $u_k$ is minus the sum of the other units in its class. So it lies in a disc $|u_k-c|\le\rho$. This gives

$$\cos(\theta_k-\arg c)\ge\frac{1+|c|^2-\rho^2}{2|c|}.$$

If this contradicts the current arc, remove the box. Otherwise shorten the arc. This is done only if the two arcs cannot meet a second time around the circle, that is, if the distance of the centres plus both half-widths is below $2\pi$.

**Step B: preconditioned second-order test.** Let $F=\sum_\tau C_\tau e^{ie_\tau\cdot\theta}$ be one reduced sum. Taylor's formula along the segment from $x$ gives, for the real and imaginary parts,

$$F_c=V_c+\sum_iJ_{ci}t_i+\sum_{i\le j}Q_{c,ij}t_it_j+\rho_c,\qquad|\rho_c|\le T_c=\frac16\sum_\tau|C_\tau|\Bigl(\sum_i|e_{\tau i}|h_i\Bigr)^3. \tag{2}$$

At a solution $\sum_cy_cF_c=0$ for **every** real vector $y$. Let $v,L,Q$ be the combined coefficients for $y$. Since $t_i^2\in[0,1]$,

$$\Bigl|v+\tfrac12\sum_iQ_{ii}\Bigr|\le\sum_i|L_i|+\tfrac12\sum_i|Q_{ii}|+\sum_{i<j}|Q_{ij}|+\sum_c|y_c|T_c. \tag{3}$$

If (3) fails, the box holds no solution and is removed. The combination is formed before the absolute values. So cancellations between equations count.

The same bound applied to $t_i=t_i-\sum_cy_cF_c$ gives an interval for $t_i$. The box is shortened to it, or removed if it is empty.

The program takes $y$ from a regularised least-squares solution. The proof does not depend on this choice, because every $y$ is allowed.

**Step C: splitting.** Cut the box into two halves along one angle.

**End of the search.** If no box is left, there is no solution. Results of `verify_all.py`:

| Case | Equations | Boxes | Smallest box width reached |
|---|---|---|---|
| $N=7$, free phases | degrees 1, 3 | 20 | 0.786 |
| $N=9$, free phases | degrees 1, 3 | 31,399 | 0.147 |
| $N=11$, free phases | degrees 1, 3 | 10,465,869 | 0.063 |
| $N=13$, palindromic | degrees 1, 3, 5 | 949,371 | 0.048 |
| $N=15$, palindromic | degrees 1, 3, 5 | 56,601,259 | 0.049 |

"Width" is the largest half-width $h_i$ of a box, in radian. No box is left in any case. The $N=15$ row comes from the longer run with the option `--palindrome15`. With section 3 this proves Theorems 1 and 2. $\square$

## 5. Rounding errors

The search uses IEEE double precision, with unit roundoff $u\approx1.1\cdot10^{-16}$. It assumes that the library functions sin, cos, exp, arccos and angle are accurate to a few units in the last place. The margins are:

- **Rows (2).** Centres satisfy $|x_i|<20$; the program stops otherwise. A phase $e_\tau\cdot x$ has at most 5 unit contributions. Its error is below $2\cdot10^{-13}$. In all systems used $\sum|C_\tau|\le808$. A row is used only if every $h_i\le0.75$. So the sum of value, gradient and second-order terms has absolute error below $808\cdot12\cdot2\cdot10^{-13}<2\cdot10^{-9}$. The program adds $10^{-8}$ to $T_c$.
- **Combinations (3).** Each is a sum of fewer than 200 products. Its relative error is below $10^{-13}$ of the sum of absolute values. The program adds $10^{-11}$ times that sum, plus $10^{-11}$.
- **Discs.** Radii, cosines and arc widths get $10^{-9}$. Division by $|c|$ is done only for $|c|>10^{-3}$. So the rounding error is below $10^{-11}$.
- **Boxes.** Each new half-width is enlarged by $10^{-11}$.
- **NaN.** A non-finite bound stops the program. It cannot remove a box.

This is an a-priori error analysis, not directed-rounding interval arithmetic. The margins exceed the estimated errors by a factor of 5 or more.

## 6. Tests against false exclusion

A wrong program could remove too much. These checks would show it:

- **Planted solutions.** The right-hand sides are shifted so that a random closed configuration is an exact solution. 12,800 boxes around such solutions are all kept, and each solution stays inside after contraction (check 9).
- **Model (2).** It encloses 5,000 sampled values for each of two systems (checks 7 and 8).
- **Real solution.** For $N=13$ and order 4 the same code keeps 800 boxes around U13a. The searches near U13a, and over all palindromes, end with a surviving box.
- **Fewer equations.** With degree 1 only, or without the two mixed degree-3 equations, the $N=11$ search does not exclude.
- **Order 6 near U13a.** With degree 5 added, the neighbourhood of U13a is excluded. This agrees with its exact order 4.
- **Wrong data.** A changed phase and a wrong sign in one reduced term are both detected exactly.

## 7. Why the method stops here

These are estimates from random probing of the search tree with a non-rigorous prototype. They are not results.

- $N=13$, free phases, order 6: about $2\cdot10^{10}$ boxes.
- Palindromes, order 6: about $4\cdot10^9$ boxes for $N=17$, and $2\cdot10^{11}$ or more for $N=19$.

The near miss at $N=23$ (sum of squares $7\cdot10^{-12}$, from the problem statement) is far outside this range. A decision for $N\le23$ needs a new idea.

## 8. Reproduce

```
uv run --no-project --with numpy python -I -B verify_all.py
```

The run needs numpy, one thread, and about two minutes. Its output is in `verification_output.txt`. The option `--palindrome15` adds the $N=15$ palindrome search. That run takes 31 minutes (25 checks). Its output is in `verification_output_palindrome15.txt`.

Check 4 tests the reduced degree-5 sums only for $N=13$. For $N=15$ the same exact test is a separate command. It prints `True`:

```
uv run --no-project --with numpy python -B -c "import verify_all as V; print(all(V.reduction_is_exact(15,i,d-i) for d in (3,5) for i in range(d+1)))"
```

## 9. Source

1. G. T. Genov, D. Schraft, T. Halfmann, N. V. Vitanov, *Correction of Arbitrary Field Errors in Population Inversion of Quantum Systems by Universal Composite Pulses*, Phys. Rev. Lett. **113**, 043001 (2014), [doi:10.1103/PhysRevLett.113.043001](https://doi.org/10.1103/PhysRevLett.113.043001). Opened as [arXiv:1403.1201v2](https://arxiv.org/abs/1403.1201) (HTML), where the title says "Arbitrary Errors". Used: the pulse model (Eq. 1) and the phases of U5a, U13a and U25a (Table I). The caption gives $j_0=2$ for 5 to 11 pulses, $4$ for 13 and $8$ for 25. The paper does not claim that these lengths are the shortest. The journal page was not opened; the journal title, volume and article number are taken from the problem's source notes.

The bound $n(4)\ge11$ was already proved in the problem's source notes. The searches for $N=7$ and $N=9$ here prove it again by a different method.
