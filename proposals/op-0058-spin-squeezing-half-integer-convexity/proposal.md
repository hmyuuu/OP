# [New problem] Is the extreme spin-squeezing bound convex for every half-integer spin?

### Field

Quantum metrology — spin squeezing and entanglement-depth bounds.

### Statement

Let $`J_x,J_y,J_z`$ be the spin operators for spin $J$, with $\hbar=1$. For $0\le X\le1$ define the smallest variance of $`J_x`$ at a fixed polarization:

```math
F_J(X)=\frac1J\min_{\rho:\ \langle J_z\rangle_\rho=JX}\left(\langle J_x^2\rangle_\rho-\langle J_x\rangle_\rho^2\right),\qquad G_J(X)=F_J(\sqrt X).
```

The minimum is over all density matrices $\rho$ of one spin $J$.

**Is $`G_J`$ convex on $[0,1]$ for every half-integer $J\ge3/2$?** Prove it, or give one half-integer $J$ for which it fails.

**Equivalent matrix problem.** For real $c$ and $\lambda>0$ let

```math
E_J(c,\lambda)=\lambda_{\min}\left[(J_x-c)^2-\lambda J_z\right],\qquad e_J(\lambda)=\min_{c\in\mathbb R}E_J(c,\lambda).
```

Then $`G_J`$ is convex exactly when $`s\mapsto e_J(\sqrt s)`$ is convex on $s>0$. In the $`J_x`$ basis the matrix is tridiagonal, of size $2J+1$. Its diagonal is $(m-c)^2$. Its squared off-diagonals are $s\thinspace[J(J+1)-m(m+1)]/4$.

*Proof of the equivalence.* Since $`\mathrm{Var}(J_x)=\min_c\langle(J_x-c)^2\rangle`$, we have $`e_J(\lambda)/J=\min_X[F_J(X)-\lambda X]`$.

- *If $`G_J`$ is convex.* It is also nondecreasing, so $`G_J(Y)=\max_{p\ge0}[pY-G_J^*(p)]`$, with a supremum if the maximum is not attained. Exchange the minimum over $X$ with the supremum over $p$. This gives $`e_J(\sqrt s)/J=\sup_p[h_p(s)-G_J^*(p)]`$, where $`h_p(s)=\min_{0\le X\le1}(pX^2-\sqrt s\thinspace X)`$. Here $`h_p(s)=-s/4p`$ for $\sqrt s\le2p$, and $`h_p(s)=p-\sqrt s`$ otherwise. Each $`h_p`$ is convex, so the supremum is convex.
- *If $`e_J(\sqrt s)`$ is convex.* The function $`e_J`$ is concave in $\lambda$, so both properties together make it differentiable. The minimizer $`X(\lambda)=-e_J'(\lambda)/J`$ is then unique and continuous, and it covers $(0,1)$. So $`F_J`$ is convex with slope $\lambda$ at $X(\lambda)$. Convexity in $s$ says that $X(\lambda)/\lambda$ is nonincreasing. So $`G_J'=\lambda/2X`$ is nondecreasing. $\square$

### Best known result

**Published status for half-integer $J$: numerical evidence only.**

- Sørensen and Mølmer [1] (2001) introduced $`F_J`$. They argue that $`F_J`$ is convex for integer spin, and for half-integer spin only at large $`|\langle J_z\rangle|`$. At smaller $`|\langle J_z\rangle|`$ the optimal state splits into two states with $`\langle J_x\rangle\ne0`$. There they rely on the plotted curves. For $J<100$ they place the splitting at $`0.83<\langle J_z\rangle/J<0.88`$.
- Vitagliano et al. [2] (2017) introduced $`G_J`$. For mixed states they "observe numerically that $`G_J(X)`$ is convex". For half-integer spin their Appendix B.3 says that the integer-spin ideas "cannot be used", and makes the same convexity statement "based on numerics".
- Fadel and Gessner [3] (2020) list the properties of $`F_J`$ only for integer spin, and refer to [1] for other spins.

I found no later proof or counterexample (searched 28 December 2026).

**Cases that are not open**

| Case | Convex $`G_J`$? | Reason |
| --- | --- | --- |
| $J=1/2$ | Yes, linear | $`F_{1/2}(X)=X^2/2`$, so $`G_{1/2}(X)=X/2`$ |
| $J=1$ | Yes | $`G_1(X)=(1-\sqrt{1-X})/2`$ |
| Integer $J$ | Yes | Short argument below, made for this proposal |
| **Half-integer $J\ge3/2$** | **Open** | |

*Integer $J$.* This argument is mine and is not peer reviewed. It has two steps.

1. *Fixed $c$.* For every spin and every fixed real $c$, the function $`s\mapsto E_J(c,\sqrt s)`$ is convex.
   - Build spin $J$ from $2J$ spins 1/2. On the symmetric space, $`J_x^2=J(J+1)-J_y^2-J_z^2`$.
   - The Hamiltonian $`-J_y^2-J_z^2-2cJ_x-\lambda J_z`$ meets the conditions of the Suzuki–Fisher theorem [4]: ferromagnetic pair couplings, and any real transverse field. So the zeros of its partition function $Z$ lie on the imaginary $\lambda$ axis.
   - $Z$ is even in $\lambda$. So $`Z=Z(0)\prod_k(1+s/a_k)`$ with $`a_k>0`$, and $-\log Z$ is convex in $s$. The zero-temperature limit keeps this property.
   - In the $`J_x`$ product basis the off-diagonal terms are nonpositive and connected. So the ground state is symmetric, and the limit is $`E_J(c,\sqrt s)`$ up to a constant.
2. *Integer spin has $c=0$.* Realize spin $J$ on real homogeneous polynomials $f(v)$ of degree $2J$ in two variables.
   - Here $`e^{\tau\lambda J_z}`$ and $`e^{itJ_x}`$ act by real linear changes of $v$. The factor $`e^{-\tau(J_x-c)^2}`$ is a Gaussian average of $`e^{it(J_x-c)}`$.
   - So the evolution at $c$ is bounded pointwise by the evolution at $c=0$ of $|f|$.
   - For integer $J$, $|f|\le C|v|^{2J}$, and $|v|^{2J}$ is itself in the space. Hence $`E_J(c,\lambda)\ge E_J(0,\lambda)`$.

**Why half-integer spin is different.** For half-integer $J$, $|v|^{2J}$ is not a polynomial, and step 2 fails. The optimal $c$ really moves: it tends to $\pm1/2$ as $\lambda\to0$ and reaches $0$ only above a finite $\lambda$. A minimum over $c$ of convex functions need not be convex. So the missing part is the branch with $c\ne0$.

**Evidence made for this proposal**

- *Certified in exact arithmetic.* For $J=3/2,5/2,7/2,9/2$, strict convexity of $`e_J(\sqrt s)`$ holds on all 11 consecutive triples of a 13-point grid, $1/4\le\lambda J\le6$. This includes points on both sides of the splitting.
- *Floating point only.* A scan of $`\lambda e_J''-e_J'\ge0`$ found no violation for selected half-integer spins up to $201/2$.

### Why it matters

$`F_J`$ and $`G_J`$ turn measured collective spins into a certified entanglement depth, for squeezed states [1] and for Dicke states [2]. The step from pure to mixed states uses convexity. If convexity fails for some $J$, the bound must be replaced by its convex hull, as [2] notes. For groups of $k$ spin-1/2 atoms, $J=k/2$, so half-integer spin means every odd $k$.

Convexity of $`G_J`$ also gives convexity of $`F_J`$, because $`F_J(X)=G_J(X^2)`$ and $`G_J`$ is nondecreasing. So a proof would settle both numerical observations.

### How an answer can be checked

**A proof** must cover every half-integer $J\ge3/2$ and all $s>0$. Expert review or a Lean proof is suitable. A certificate for one $J$ is a finite computation and is only a partial result.

**A counterexample** is finite. Submit $J$ and rationals $`s_1<s_2<s_3`$ such that $`e_J(\sqrt{s_2})`$ lies above the chord. Then run

`python3 -I verify_proposal.py --counterexample J s1 s2 s3`

The program brackets $`e_J`$ in rational arithmetic. Sylvester's criterion certifies the upper bound. A Sturm count certifies the lower bound for all real $c$ at once. Exit code 0 means that the counterexample is certified. The brackets have width $2\times10^{-9}$, so a smaller violation needs a tighter setting of `EPS`.

**Partial results.** Three useful steps are:

- convexity of $`F_J`$ alone for all half-integer $J$;
- a proof that the optimal $c\ge0$ is unique and continuous in $\lambda$;
- a proof for all sufficiently large half-integer $J$.

None of these settles the question.

The default run checks the solvable cases, the small-$\lambda$ coefficient $J(J+1)/2-1/8$ and the certified grid. It includes 8 negative controls. One is a tridiagonal matrix without spin weights that violates convexity, so the property is not automatic. The run does not decide the question.

### Sources

1. A. S. Sørensen and K. Mølmer, [Entanglement and Extreme Spin Squeezing](https://doi.org/10.1103/PhysRevLett.86.4431), *Physical Review Letters* **86**, 4431 (2001). Author manuscript read: [arXiv:quant-ph/0011035](https://arxiv.org/abs/quant-ph/0011035).
2. G. Vitagliano, I. Apellaniz, M. Kleinmann, B. Lücke, C. Klempt and G. Tóth, [Entanglement and extreme spin squeezing of unpolarized states](https://doi.org/10.1088/1367-2630/19/1/013027), *New Journal of Physics* **19**, 013027 (2017). Published open-access version read: footnote 5, Section 3 and Appendix B.3.
3. M. Fadel and M. Gessner, [Relating spin squeezing to multipartite entanglement criteria for particles and modes](https://doi.org/10.1103/PhysRevA.102.012412), *Physical Review A* **102**, 012412 (2020). Author manuscript read: [arXiv:2004.01591](https://arxiv.org/abs/2004.01591), Appendix F.
4. M. Suzuki and M. E. Fisher, [Zeros of the Partition Function for the Heisenberg, Ferroelectric, and General Ising Models](https://doi.org/10.1063/1.1665583), *Journal of Mathematical Physics* **12**, 235 (1971). Only the abstract was read. It states the theorem and its conditions.

### Materials

Prepared locally and not yet published: `proposal.md`, `sources.md`, `duplicate_check.md`, `verify_proposal.py`, `verification_output.txt`.

### Tools used

Claude Code (`claude-opus-5-6`) for the literature search, duplicate screening, problem formulation, the integer-spin argument and the verifier. Python 3 standard library for the exact checks. NumPy and SciPy for the floating-point scan.

### AI trajectory

To be added by the proposer before posting: a link to the redacted session trace.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
