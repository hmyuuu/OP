# [New problem] What is the sharp Nagaoka–Hayashi to Holevo ratio for four qutrit parameters?

### Field

Quantum Estimation and Quantum Metrology — multiparameter quantum state estimation

### Statement

How large can the Nagaoka–Hayashi bound be relative to the Holevo bound when estimating four real parameters of a three-level system? Determine the exact constant

```math
R_{3,4}=\sup_{\rho,D_1,\ldots,D_4}
\frac{C_{\mathrm{NH}}(\rho,D)}{C_{\mathrm{H}}(\rho,D)}.
```

Here $\rho$ is any positive definite $3\times3$ complex density matrix of trace one. The $D_i$ are any four traceless Hermitian $3\times3$ matrices linearly independent over the reals. They specify the local model $`\rho_\theta=\rho+\sum_i\theta_i D_i`$ at $\theta=0$, which is physical on a sufficiently small open neighborhood. The loss is the sum of the four variances. The directions need not be orthogonal or equally scaled.

Let $`X=(X_1,\ldots,X_4)^\top`$ be a block column of Hermitian matrices satisfying

```math
\mathrm{Tr}(\rho X_j)=0,\qquad \mathrm{Tr}(D_i X_j)=\delta_{ij}.
```

Set $`Z_{ij}=\mathrm{Tr}(\rho X_iX_j)`$. With entrywise imaginary part and trace norm $`\|M\|_1=\mathrm{Tr}\sqrt{M^\dagger M}`$, define

```math
C_{\mathrm{H}}=\inf_X\bigl(\mathrm{Tr} Z+\|\mathrm{Im}\,Z\|_1\bigr),
\qquad
C_{\mathrm{NH}}=\inf_{X,L}\sum_{i=1}^4\mathrm{Tr}(\rho L_{ii}),
```

where the second infimum requires $`L_{ij}=L_{ji}=L_{ij}^\dagger`$ and $L-XX^\dagger\succeq0$ as a $12\times12$ matrix. In particular $`(XX^\dagger)_{ij}=X_iX_j`$. The two optimizations choose $X$ independently.

Give a universal upper bound and a matching model or sequence of models. The supremum allows approaches to a singular state or a degenerate tangent family through admissible models. No attainment assumption is intended.

### Best known result

Das et al. (2025), Theorem 1, give $R_{3,4}\le4$. Indeed, $`L=4\,\mathrm{diag}(X_1^2,\ldots,X_4^2)`$ is feasible by $`\|\sum_i X_i v_i\|^2\le4\sum_i\|X_i v_i\|^2`$. Their discussion on p. 13 identifies this case as open and reports 3.25. The question is whether the factor four can be approached and, if it cannot, what replaces it.

**Additional lower bound derived for this proposal.** The following certificate gives

```math
\frac{5+\sqrt5}{2}\le R_{3,4}\le4.
```

For $`0<s<1`$ and $`t>0`$, take $G=\mathrm{diag}(t,t,1)$, $N=1+2t^2$, $\rho=G^2/N$, $x=(1+s)/2$. With $E_{ij}$ the matrix units in levels $1,2,3$ and $`\sigma_1,\sigma_2,\sigma_3`$ the usual Pauli matrices in $x,y,z$ order, choose

```math
X_1=x(\sigma_1\oplus0),\quad X_2=x(\sigma_2\oplus0),\quad
X_3=\mathrm{diag}(1,-s,(s-1)t^2),\quad X_4=t(E_{13}+E_{31}).
```

Let $e=(1,0)^\top$. Define four $4\times3$ isometries and a matrix $F$ by

```math
U_i=\begin{pmatrix}\sigma_i&0\\0&-\sigma_i e\end{pmatrix}\ (1\le i\le3),\qquad
U_4=\begin{pmatrix}0&e\\ I_2&0\end{pmatrix},\qquad
F=\sum_i U_iG X_i.
```

Write $A=3+s$, $B=1+2s$, $C=(2-s)t$. Then $F$ has first three rows $`t\,\mathrm{diag}(A,B,C)`$ and zero last row. Put $`H_i=(G U_i^\dagger F+F^\dagger U_i G)/2`$. Direct multiplication gives $\mathrm{Tr} H_i=0$ and $`\mathrm{Tr}(H_i X_j)=c_i\delta_{ij}`$ with

```math
(c_1,c_2,c_3,c_4)=t^2\bigl(x(A+B),x(A+B),A+sB+(1-s)tC,A+tC\bigr).
```

Thus $`D_i=H_i/c_i`$ are valid independent tangents. The displayed $X$ is centered and locally unbiased, with $`\mathrm{Im}\,Z=0`$.

To bound **every** NH candidate $(Y,L)$ for these tangents, set $`V=[U_1G\ \cdots\ U_4G]`$. The Gram matrix $V^\dagger V$ has diagonal blocks $G^2$ and skew-Hermitian off-diagonal blocks. Block symmetry of $L$ cancels the cross terms. Consequently

```math
N\sum_i\mathrm{Tr}(\rho L_{ii})=\mathrm{Tr}(VLV^\dagger)
\ge\|VY\|_F^2\ge\|F\|_F^2,
```

where $`\|M\|_F^2=\mathrm{Tr}(M^\dagger M)`$. The last inequality follows by expanding around $VX=F$ since the cross term is $`2\sum_i\mathrm{Tr}(H_i(Y_i-X_i))=0`$ by local unbiasedness. Using $X$ as a Holevo trial point now yields

```math
\frac{C_{\mathrm{NH}}}{C_{\mathrm{H}}}
\ge \frac{A^2+B^2+C^2}{3+2s+2s^2+(2-2s+s^2)t^2}.
```

At $s=(\sqrt5-1)/2$, the right side tends to $3+s$ as $t\downarrow0$. Each positive $t$ gives a full-rank state. The missing step is the sharp value over all admissible models.

### Why it matters

The Holevo bound describes the asymptotic precision limit for collective measurements. The NH bound gives a lower limit on the cost of individual measurements. Das et al. single out four parameters at the crossover between the parameter count and the conjectured dimension bound. The sharp ratio would quantify how much separation these two bounds can certify, even when a single-copy measurement cannot attain the NH bound.

### How an answer can be checked

A complete proof must cover arbitrary full-rank states and tangent directions. A lower certificate can pair a feasible Holevo trial point with an NH dual bound valid for every locally unbiased estimator, as above. For an upper certificate, prove the uniform inequality on the full domain, including sequences approaching its boundary. An isolated numerical optimum cannot certify the supremum.

The accompanying exact arithmetic check recovers $13/4$ as a lower bound at $(s,t)=(3/5,1)$ and $44549/12329$ at $(3/5,1/10)$. It tests the benchmark and rejects two invalid certificates. The global comparison requires a proof.

### Sources

A. Das, L. O. Conlon, J. Suzuki, S. K. Yung, P. K. Lam and S. M. Assad, [*Holevo Cramér-Rao bound: How close can we get without entangling measurements?*](https://doi.org/10.22331/q-2025-09-30-1867), Quantum **9**, 1867 (30 September 2025). See Eqs. (4)–(6), (9)–(10), Theorem 1, Fig. 4 and the [explicit open question on p. 13](https://quantum-journal.org/papers/q-2025-09-30-1867/pdf/#page=13).

### Materials

Local draft package with `sources.md`, `duplicate_check.md`, `verify_proposal.py` and `verification_output.txt`. No public upload. Run `python3 verify_proposal.py` with the standard library.

### Tools used

OpenAI Codex, web and PDF search, GitHub issue search, curl and Python 3 standard-library rational arithmetic.

### AI trajectory

See the preparation record in `sources.md` for the literature search, choice of question, certificate construction and checks. It is a summary. No session transcript is attached.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
