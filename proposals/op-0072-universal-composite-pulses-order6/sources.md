# Proofs, sources and candidate format

Scope: this file proves the bounds in `proposal.md`. It does not decide whether 11 to 23 pulses can reach order 6.

## 1. From the propagator to finitely many equations

Put $`a=qe^{i\alpha}`$ and $`b=pe^{i\beta}`$. The $k$-th pulse has rows $`(a,\ be^{i\phi_k})`$ and $`(-b^{\ast}e^{-i\phi_k},\ a^{\ast})`$.

Expand $`U_{11}`$ as a sum over paths through the two levels. At each pulse the path either **stays** or **flips**.

- A stay gives $a$ in level 1 and $`a^{\ast}`$ in level 2.
- A flip from 1 to 2 gives $`be^{i\phi_k}`$. A flip from 2 to 1 gives $`-b^{\ast}e^{-i\phi_k}`$.

The path starts and ends in level 1. So the two kinds of flip occur equally often, and $\beta$ drops out. A path with $d$ stays has $N-d$ flips. This number is even. For odd $N$, $d$ is therefore odd. A path with $d$ stays carries $`p^{N-d}=(1-q^2)^{(N-d)/2}`$, which is a polynomial in $`q^2`$ with constant term 1.

Let $`c_{ij}`$ be the coefficient of $`a^i(a^{\ast})^j`$ after removing the factor $`p^{N-i-j}`$. Then

```math
U_{11}=\sum_{i,j} c_{ij}\,p^{\,N-i-j}\,q^{\,i+j}\,e^{i(i-j)\alpha}.
```

For fixed $i+j$, different pairs give different frequencies in $\alpha$. Work upward in degree. $`U_{11}=O(q^{r+1})`$ for every $\alpha$ holds exactly when $`c_{ij}=0`$ for all $i+j\le r$. For $r=2,4,6,8$ this is 2, 6, 12, 20 complex equations.

The order of the matrix product does not matter for $n(r)$. Reversing the phase list exchanges the two conventions.

**Free phases.** Adding a constant to all phases, or adding $k\delta$ to $`\phi_k`$, only changes $\beta$ and $\alpha$. So $N-2$ phases are useful. A symmetric (palindromic) sequence has $`\theta_{N+1-k}=-\theta_k`$ in the notation of section 2. Reversing a path then conjugates its phase, so every coefficient is real up to a common phase. The number of real equations halves, and $(N-1)/2$ phases are useful.

## 2. Polygon form of the equations up to degree 3

Let $`A_k=\sum_{l<k}(-1)^{l-1}\phi_l`$, $`T=A_{N+1}`$, and

```math
\theta_k=A_k+A_{k+1}-T,\qquad u_k=e^{i\theta_k}.
```

Take a path with stays at $`k_1<\dots<k_d`$. The flips before $`k_1`$ contribute the phase $`A_{k_1}`$. Each stay reverses the sign pattern of the later flips. The total phase is therefore $`\theta_{k_1}-\theta_{k_2}+\theta_{k_3}-\cdots`$. The sign is $`(-1)^{(N-d)/2}`$ for all paths with $d$ stays.

The first stay gives $a$ if $`k_1`$ is odd. The second gives $a$ if $`k_2`$ is even. The third gives $a$ if $`k_3`$ is odd. The pattern continues.

Write $N=2m+1$. Rename the odd-position numbers $`p_0,\dots,p_m`$ and the even-position numbers $`q_1,\dots,q_m`$. All are complex numbers of modulus 1.

**Degree 1.** $`\sum p_j=0`$ and $`\sum q_j=0`$. Both sets are closed polygons with unit steps.

**Degree 3.** Let $`P_j=p_0+\dots+p_{j-1}`$ and $`Q_j=q_1+\dots+q_j`$. Use the degree-1 equations to remove tails. Up to a common sign the four coefficients are

```math
\begin{aligned}
a^3:&\quad \sum_{j=1}^{m} q_j^{\ast}P_j^2,\\
(a^{\ast})^3:&\quad \sum_{j=1}^{m-1} p_j^{\ast}Q_j^2,\\
a^2a^{\ast}:&\quad \sum_{j=0}^{m}\bigl(p_j^{\ast}P_j^2+2P_j\bigr)+2\sum_{j=1}^{m}P_jq_j^{\ast}Q_{j-1},\\
a(a^{\ast})^2:&\quad \sum_{j=1}^{m}q_j^{\ast}Q_{j-1}^2+2\sum_{j=0}^{m}P_jp_j^{\ast}Q_j+2\sum_{j=0}^{m}Q_j .
\end{aligned}
```

Example: for $`a^3`$ the stays sit at an odd, an even and an odd position. The sum over $q_j$ in the middle is $`P_j\,q_j^{\ast}\,(P_{m+1}-P_j)=-q_j^{\ast}P_j^2`$. The others follow in the same way. The verifier compares all four with the direct expansion for $m=2,\dots,6$.

**Two free rotations.** Every equation keeps its form if all $p_j$ are multiplied by one phase and all $q_j$ by another. A common shift of all $`\theta_k`$ makes $`\sum(-1)^k\theta_k=0`$, and then the phases $`\phi_k`$ can be recovered. So we may set one $p_j$ and one $q_j$ equal to 1.

**Conjugation.** Complex conjugation of all $p_j,q_j$ maps solutions to solutions.

## 3. Lower bounds

**Claim A. $n(2)=5$.** For $N=1$ the only $p$ is not zero. For $N=3$ the even polygon is the single number $`q_1`$, which is not zero. The sequence U5a reaches order 2.

**Claim B. No $N\le9$ reaches order 4. So $n(r)\ge11$ for every $r\ge4$.**

*N = 1, 3.* These fail at order 2.

*N = 5.* Here $`q=(1,-1)`$. The $`(a^{\ast})^3`$ equation is $`p_1^{\ast}=0`$. This is impossible.

*N = 7.* Three unit numbers with sum 0 form an equilateral triangle. After rotation and conjugation $`q=(1,\omega,\omega^2)`$ with $`\omega=e^{2\pi i/3}`$. The $`(a^{\ast})^3`$ equation is $`p_1^{\ast}+\omega p_2^{\ast}=0`$. Set $`p_2=1`$. Then $`p_1=-\omega^{\ast}`$. Four unit numbers with sum 0 split into two opposite pairs. The pair $`\{p_1,p_2\}`$ is not opposite. Two cases remain:

```math
p=(\omega^{\ast},-\omega^{\ast},1,-1),\qquad p=(-1,-\omega^{\ast},1,\omega^{\ast}).
```

Exact arithmetic in $\mathbb Q(\omega)$ shows that each violates another degree-3 equation (check 14).

*N = 9.* Four unit numbers $q_j$ split into two opposite pairs. Set $`q_1=1`$. With $`y=e^{i\eta}`$ there are three types:

```math
(1,-1,y,-y),\qquad (1,y,-1,-y),\qquad (1,y,-y,-1).
```

Conjugation allows $0\le\eta\le\pi$. Set $`p_1=1`$. In all types $`|Q_3|=|q_4|=1`$. The $`(a^{\ast})^3`$ equation then fixes

```math
p_3=-\bigl(1+p_2^{\ast}Q_2^2\bigr)^{\ast}Q_3^2 .
```

The closing condition fixes $`p_4=-(p_0+1+p_2+p_3)`$. Three angles remain: $\eta$ and the angles of $p_2$ and $p_0$.

The verifier covers all three angles with boxes. For each box it computes a disc that contains every possible value of $`p_3`$, $`p_4`$ and the three remaining coefficients. A box is removed if $`|p_3|=1`$ or $`|p_4|=1`$ is impossible, or if some coefficient cannot be 0. Other boxes are cut into smaller boxes. All boxes are removed after about 171,000 steps. The discs use ordinary floating point with an extra margin of $`10^{-9}`$. Each disc needs a few hundred operations on numbers of size below about 100, so the rounding error is far below the margin. $\square$

**Claim C. $n(r)\ge r+3$ for even $r\ge2$.** The monomial $`(a^{\ast})^{N-2}`$ comes from one path only: flip, stay $N-2$ times, flip. Its coefficient has modulus 1. So $N-2>r$, and $N$ is odd. This gives 11 at order 8 without a computer.

## 4. Upper bounds

**Published sequences.** The phases of U5a, U5b, U13a, U13b, U25a and U25b come from Table I of [1]. The verifier expands them in exact cyclotomic arithmetic. They cancel through orders 2, 2, 4, 4, 8, 8, and not further.

**Nesting.** Let $S$ be a sequence of order $r$ and $`S'`$ one of order $`r'`$. Adding $\phi$ to all phases of $S$ gives again a matrix of the form $U(\phi)$, with a new error $`q_S=O(q^{r+1})`$ and new unknown angles. $`S'`$ works for any angles. Put $S$ inside $`S'`$. The error is $`O(q^{(r+1)(r'+1)})`$. Two 5-pulse sequences give 25 pulses and error $`O(q^9)`$. The verifier confirms that U25a is exactly U5a inside U5b.

Hence $n(6)\le n(8)\le25$ and $n(4)\le13$.

## 5. Numerical search (not a proof)

Program: `search_universal.c`. It is a Levenberg–Marquardt search with exact first derivatives and random starting phases.

```
cc -O3 -o search search_universal.c -lm
./search DEGREES N SYMMETRIC SECONDS SEED      # DEGREES = r + 1
```

$S$ is the sum of $`|c_{ij}|^2`$ over the equations of the given order.

| Order | $N$ | All phases free: smallest $S$ | Symmetric: smallest $S$ |
|---|---|---|---|
| 4 | 9 | 1.91e-2 | 1.91e-2 |
| 4 | 11 | 1.15e-3 | 1.15e-3 |
| 4 | 13 | below 1e-29, about 10% of starts | below 1e-29, about 65% of starts |
| 6 | 11 | 1.57 | 1.57 |
| 6 | 13 | 8.28e-2 | 8.28e-2 |
| 6 | 15 | 9.80e-2 | 1.62e-1 |
| 6 | 17 | 8.45e-3 | 8.45e-3 |
| 6 | 19 | 2.02e-4 | 1.46e-4 |
| 6 | 21 | 6.12e-6 | 4.95e-6 |
| 6 | 23 | 6.63e-7 | 7.158e-12 |
| 6 | 25 | below 1e-26, 1 start in 3,838 | below 1e-26, about 20% of starts |
| 8 | 23 | not run | 3.57e-2 |
| 8 | 25 | 5.49e-2 (missed the known solution) | below 1e-24, about 1 start in 3,000 |

`proposal.md` lists the smaller of the two values. A symmetric sequence is also allowed when all phases are free, so for $N=19,21,23$ the free search missed the better symmetric minimum. At order 8 with 25 pulses it also missed the known exact solution. **So the free search is weak evidence for long sequences.**

**The 23-pulse near miss.** Six symmetric runs, about 6,000 starts each, gave 7.158e-12 as the smallest value in five of them. I then started all-phase searches near this point, with random changes up to $0.3$ radian. They returned 7.158e-12 again. So it behaves like a true local minimum with $S>0$. This is not proved.

**Calibration.** At order 8 with 25 pulses there are 20 real equations for 12 useful phases in the symmetric case. The search still found exact solutions with phases that are multiples of $\pi/6$. It found them in all three runs. So it can find some special solutions. It does not guarantee that it finds all.

## 6. Candidate format

A "yes" answer is a JSON file. `python3 -I -B verify_proposal.py --candidate FILE` prints `ACCEPTED` (exit 0) or `REJECTED` (exit 1).

**Roots of unity.** $`\phi_j=2\pi k_j/M`$, with $M\le5000$:

```json
{"format": "roots_of_unity", "M": 12, "k": [0, 5, 2, 5, 0]}
```

**Real number field.** `f` lists rational coefficients, lowest degree first. `root_interval` holds two rationals where `f` has opposite signs, so a real root $g$ exists between them. Each entry of `cos_sin` gives $`\cos\phi_j`$ and $`\sin\phi_j`$ as polynomials in $g$:

```json
{"format": "real_field", "f": ["-3", "0", "1"], "root_interval": ["1", "2"],
 "cos_sin": [[["1"], ["0"]], [["0", "-1/2"], ["1/2"]], [["1/2"], ["0", "1/2"]],
             [["0", "-1/2"], ["1/2"]], [["1"], ["0"]]]}
```

The checker works modulo `f`. An identity modulo `f` holds at every root, so `f` need not be irreducible. Both examples are U5a. The checker rejects them because they stop at order 2.

The equations have rational coefficients in the cosines and sines. If any real solution exists, one with algebraic cosines and sines exists too. So the second format can express a "yes" answer.

A "no" answer is a proof. The program does not check it.

## 7. Literature notes

1. **Genov, Schraft, Halfmann, Vitanov, PRL 113, 043001 (2014)**, DOI [10.1103/PhysRevLett.113.043001](https://doi.org/10.1103/PhysRevLett.113.043001). Peer reviewed. Opened as arXiv:1403.1201v2. The DOI resolves to the APS page. Used: Eq. (1) (pulse model), Eq. (4) (error $`O(q^{2j_0+2})`$ in the population), Table I (phases) and its caption: $`j_0=0`$ for $n=3$, 2 for $n=5$ to 11, 4 for $n=13$, 8 for $n=25$. The authors restrict themselves to symmetric sequences. The text makes no claim that the lengths are shortest. The arXiv title says "Arbitrary Errors". The journal title says "Arbitrary Field Errors".
2. **Genov, Hain, Vitanov, Halfmann, PRA 101, 013827 (2020)**, DOI [10.1103/PhysRevA.101.013827](https://doi.org/10.1103/PhysRevA.101.013827). Peer reviewed. Opened in part as arXiv:2002.08321. Table I repeats $`j_0=4`$ for $n=13$ and $`j_0=8`$ for $n=25$. It explains the free linear phase used in section 1.
3. **Genov, Schraft, Vitanov, Halfmann, PRL 118, 133202 (2017)**, DOI [10.1103/PhysRevLett.118.133202](https://doi.org/10.1103/PhysRevLett.118.133202). Peer reviewed. Opened in part as arXiv:1609.09416v2. It treats even-length sequences that return the qubit to its state. There the number of pulses "grows only linearly" with the order. It does not treat inversion with odd length.
4. **Tonchev, Chernev, Rangelov, Vitanov, arXiv:2612.18435 (December 2026)**. Preprint. Opened in part. It extends [1] to half inversion. It shows that four pulses are the minimum at first order for that target. It does not treat full inversion at order 6.
5. **Tonchev, Vitanov, arXiv:2604.21594 (2026)**. Preprint. Opened in part. Gates for joint amplitude and detuning errors in a rectangular-pulse model, up to 15 pulses. It uses U13 as a comparison. Not cited in the proposal.

DOI records of items 1–3 (title, authors, volume, article number) were checked against Crossref. The journal PDFs were not opened. The arXiv versions were read.

Web searches on 29 December 2026 covered universal composite pulses with 15 to 23 pulses, minimum lengths, lower bounds, and papers that cite [1]. They found no order-6 sequence with fewer than 25 pulses and no proof that 25 is needed. A search cannot prove that no such paper exists.
