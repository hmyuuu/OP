# PC-91217 (OP-0041): phase information preserved by one noiseless ancilla under bit-flip noise

Contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Status: partial result

The exact constant is **not** determined. The following is proved, with a computer-assisted exact check.

> **Theorem.** For p = 1/10 and one noiseless memory qubit,
> $$10.88395 < c_1 \le 14.13 .$$

The bounds in the problem statement are 10.33307446 and 18. A second result concerns an explicit family, the *code class* (Section 2). Let $\Lambda_N$ be its optimal value at $N$ calls. Then

$$10.88395<\limsup_N \Lambda_N/N\le 11.66,\qquad c_1\ge\limsup_N\Lambda_N/N .$$

| Claim | Status |
|---|---|
| Moment recursion and $F_Q\le m_N$ for every protocol | proved (Section 1) |
| Code class reaches $m_N$ by a vanishing known bias | proved (Section 2) |
| $c_1>10.88395$ | proved, exact evaluation (Section 3) |
| $c_1\le14.13$ for all U(4) controls; code class $\le11.66$ | proved, exact certificate (Section 4) |
| $c_1$ equals the code-class constant, about 10.884 | **open**, numerical evidence only (Section 5) |
| Closed form or matching bounds for $c_1$ | **open** |

## 0. Conventions

A known single-qubit change of basis maps $X\to Z$ and $Z\to Y$. In the new axes one call is: a $Z$ flip with probability $p$, then $e^{-i\theta Y/2}$ on the probe. Put $\eta=1-2p=4/5$.

- $\mathcal N$ is the averaged flip. It keeps the two probe-diagonal blocks of a matrix and multiplies the off-diagonal blocks by $\eta$.
- For a matrix $A$, write $A_D$ for the block-diagonal part and $A_O$ for the block-off-diagonal part. So $\mathcal N(A)=A_D+\eta A_O$.
- $V=-iY\otimes 1$. It is unitary and block-off-diagonal.
- $\|\cdot\|$ is the Frobenius norm.

The SLD formula of the problem is $F_Q=\sup_{L=L^\dagger}\{2\operatorname{Tr}\dot\rho L-\operatorname{Tr}\rho L^2\}$. This form shows that $F_Q$ is convex in $(\rho,\dot\rho)$ and cannot increase under a parameter-independent channel. By convexity a pure input suffices. The last control can be absorbed in the measurement.

## 1. Moments and a universal bound

For an error string $e$, let $\psi_e$ be the final vector at $\theta=0$, including the square root of its probability. Let $\phi_e=2\,\partial_\theta\psi_e|_0$. One call followed by $U$ maps (up to the probability weight)

$$\psi\mapsto UZ^{e}\psi,\qquad \phi\mapsto U(Z^{e}\phi+VZ^{e}\psi).$$

Define $X=\sum_e\psi_e\psi_e^\dagger$, $Y=\sum_e\phi_e\psi_e^\dagger$, $m=\sum_e\|\phi_e\|^2$. Then

$$X'=U\mathcal N(X)U^\dagger,\quad Y'=U(\mathcal N(Y)+V\mathcal N(X))U^\dagger,\quad m'=m+1+2\operatorname{Re}\operatorname{Tr}V^\dagger\mathcal N(Y), \tag{1}$$

with $X_0=|\psi_0\rangle\langle\psi_0|$, $Y_0=0$, $m_0=0$.

**Lemma 1.** $F_Q\le m_N$ for every protocol with a pure input.

*Proof.* $\rho_\theta$ is the partial trace of the pure state $\sum_e\psi_e(\theta)\otimes|e\rangle$. Its QFI is at most $4\sum_e\|\partial_\theta\psi_e\|^2=m_N$. Partial trace cannot increase $F_Q$. ∎

## 2. The code class

Let $s_0=|00\rangle$, $s_1=|11\rangle$, $k_0=|01\rangle$, $k_1=|10\rangle$ (probe first). The noise preserves the code space $\mathrm{span}(s_0,s_1)$ and the leakage space $\mathrm{span}(k_0,k_1)$. The signal generator maps each space to the other. Use controls $U\oplus W$ with arbitrary $U,W\in \mathrm U(2)$ on these two spaces, and start in $s_0$. All such gates are two-qubit unitaries.

Now $\psi_e$ stays in the code space and $\phi_e$ stays in the leakage space. Recursion (1) holds with $2\times2$ matrices, with $Y'=W(\cdot)U^\dagger$, and with $V=\begin{pmatrix}0&-1\\1&0\end{pmatrix}$. Let $\Lambda_N$ be the supremum of $m_N$ over these controls.

**Lemma 2.** $\sup F_Q\ge\Lambda_N$ at every $N$.

*Proof.* Fix the controls and let $\Pi(\varepsilon)$ be the probability of the leakage space when the signal angle is $\varepsilon$ in every call. $\Pi$ is analytic in $\varepsilon$. At $\varepsilon=0$ there is no leakage, and the leaked vector is $\varepsilon\phi_e/2+O(\varepsilon^2)$. So $\Pi(\varepsilon)=m_N\varepsilon^2/4+O(\varepsilon^3)$.

Append the known rotation $e^{-i\delta Y/2}$ to every call. It is part of the control. The parity measurement now has probability $\Pi(\theta+\delta)$. Its Fisher information at $\theta=0$ is

$$\frac{\Pi'(\delta)^2}{\Pi(\delta)(1-\Pi(\delta))}\xrightarrow[\delta\to0]{}\frac{(m_N\delta/2)^2}{m_N\delta^2/4}=m_N .$$

Classical Fisher information is at most $F_Q$. ∎

At $\delta=0$ exactly, the pointwise SLD value is smaller. The nonzero bias is needed, as in the ancilla-free case.

## 3. Lower bound

### 3.1 Weak-control limit

Put $h=N^{-1/2}$. Within one block of calls use constant gates $U=e^{hu}U_0$, $W=e^{hw}U_0$ with

$$u=\begin{pmatrix}0&-\bar c_s\\c_s&0\end{pmatrix},\quad w=\begin{pmatrix}0&-\bar c_k\\c_k&0\end{pmatrix},\quad U_0=\mathrm{diag}(1,z),\ |z|=1 .$$

The angle $\omega=\arg z$ does **not** shrink with $N$. A constant diagonal phase frame on the leakage space changes $V$ to $V_{\rm lab}$ with any chosen phases on its two entries. Choose the frame so that $U_0V_{\rm lab}U_0^\dagger=\begin{pmatrix}0&b\\1&0\end{pmatrix}=:V$ with $|b|=1$. When $b$ or $z$ changes between blocks, one extra diagonal gate on the leakage space changes the frame. That gate commutes with the noise and is an allowed control.

Follow the vector $\xi=(X,\ hY,\ h^2m)$. Set $\hat A=U_0\mathcal N(A)U_0^\dagger$. This multiplies the 01 entry by $\eta\bar z$ and the 10 entry by $\eta z$. One call plus control acts by $T(h)=T_0+hT_1+h^2T_2+O(h^3)$. With $(X,Y,m)$ now denoting the components of $\xi$:

- $T_0(X,Y,m)=(\hat X,\hat Y,m)$.
- $T_1(X,Y,m)=(u\hat X+\hat Xu^\dagger,\ V\hat X+w\hat Y+\hat Yu^\dagger,\ 2\operatorname{Re}\operatorname{Tr}V^\dagger\hat Y)$.
- $T_2$ has $X$ part $\tfrac12u^2\hat X+\tfrac12\hat Xu^{\dagger2}+u\hat Xu^\dagger$.
- $T_2$ has $Y$ part $\tfrac12w^2\hat Y+\tfrac12\hat Yu^{\dagger2}+w\hat Yu^\dagger+wV\hat X+V\hat Xu^\dagger$.
- $T_2$ has $m$ part $\operatorname{Tr}\hat X$.

Let $\Pi$ project on the *slow* variables: the diagonals of $X$ and $Y$, and $m$. Let $\bar\Pi=1-\Pi$.

**Lemma 3.** For $n=\lfloor\tau N\rfloor$ and an initial vector with $\bar\Pi\xi=O(h)$, $T(h)^{n}\xi=e^{\tau L}\Pi\xi+O(h)$, where
$$L=\Pi\left[T_2+T_1(1-T_0)^{-1}\bar\Pi T_1\right]\Pi .$$

*Proof.* $T_0$ is the identity on slow variables. On fast variables it is diagonal with entries of modulus $\eta<1$. A product of a diagonal and an off-diagonal $2\times2$ matrix is off-diagonal, so $\Pi T_1\Pi=0$. Write $s=\Pi\xi$, $f=\bar\Pi\xi$. Then

$$s_{j+1}=s_j+h\Pi T_1f_j+h^2\Pi T_2s_j+O(h^2|f_j|+h^3|\xi_j|),\qquad f_{j+1}=T_0f_j+h\bar\Pi T_1s_j+O(h|f_j|+h^2|\xi_j|).$$

Geometric summation gives $|f_j|\le Ch\max_{i\le j}|s_i|+C\eta^j|f_0|$ for small $h$. Hence $|s|$ grows by a factor at most $1+C'h^2$ per step, up to a summable initial term, and stays bounded for $O(h^{-2})$ steps. Also $s_{j+1}-s_j=O(h^2)$. Set $g_j=f_j-h(1-T_0)^{-1}\bar\Pi T_1s_j$. Then $g_{j+1}=T_0g_j+O(h^2)$, so $g_j=O(h^2+h\eta^j)$. Here a change of rate $\eta$ to a rate slightly above it absorbs the $O(h|f_j|)$ perturbation. Substitution gives $s_{j+1}=(1+h^2L)s_j+O(h^3+h^2\eta^j)$. The errors sum to $O(h)$ over $O(h^{-2})$ steps. ∎

The lemma applies block after block, because the fast part is $O(h)$ at each switch. For blocks with durations $\tau_1+\dots+\tau_K=1$, the slow vector converges to $e^{\tau_KL_K}\cdots e^{\tau_1L_1}\xi_0$. Its last component is $\lim m_N/N$. With Lemma 2 this limit is a lower bound for $c_1$.

### 3.2 Certified value

`ROWS` in `verify_all.py` lists 80 blocks. Each row has a rational duration, rational $c_k,c_s$, and rational tangents of half the angles of $b$ and $z$. So every entry of every $7\times7$ real matrix $L_i$ is an exact rational number. The verifier builds $L_i$ from $T_0,T_1,T_2$ and checks $\Pi T_1\Pi=0$. It evaluates each exponential by an exact Taylor sum of degree $K$ and rounds to $10^{-100}$.

In the sup norm, with $\beta=\|\tau_iL_i\|_\infty$, the tracked error is
$$\mathrm{err}\leftarrow e^{\beta}\,\mathrm{err}+e^{\beta}\frac{\beta^{K+1}}{(K+1)!}\|v\|+10^{-100}.$$

The final error is below $10^{-20}$ and the last component is $10.8839583\ldots$. Therefore $c_1>10.88395$. ∎

In the certified solution the code population moves slowly from $s_0$ towards the even mixture. The coherences $Y_D$ first grow. They are later converted into leakage. The middle part uses a nonzero $\omega$ of up to about 0.14 rad per call. The best value found numerically with $\omega=0$ was about 10.83.

## 4. Upper bound

This section treats $d=4$ (all protocols) and $d=2$ (code class) together. It uses a potential that depends only on $(X,Y)$.

### 4.1 The potential

Let $\sigma(X)=\tfrac12(1-\operatorname{Tr}X^2)\in[0,\tfrac12(1-\tfrac1d)]$. Let $\mu>0$ and let $g$ be continuous and strictly increasing with $g(0)=0$. Define

$$h(X)=\mu X+g(\sigma(X))\,1,\qquad b(X,Y)=\sup_R\{2\operatorname{Re}\operatorname{Tr}RY^\dagger-\operatorname{Tr}R\,h(X)R^\dagger\}.$$

This is $\operatorname{Tr}Yh(X)^{-1}Y^\dagger$ when $h(X)$ is invertible. It is finite for all $(X,Y)$ in (1), because $Y=\sum\phi_e\psi_e^\dagger$ vanishes on $\ker X$. Taking $R=0$ gives $b\ge0$. Also $b(X_0,0)=0$. Finally $b(UXU^\dagger,WYU^\dagger)=b(X,Y)$ for all unitaries $U,W$, so controls do not change $b$.

**Proposition 4.** Suppose that for every density matrix $X$ and every $Y$ in (1)
$$1+2\operatorname{Re}\operatorname{Tr}V^\dagger\mathcal N(Y)+b(\mathcal N(X),\mathcal N(Y)+V\mathcal N(X))-b(X,Y)\le c .\tag{2}$$
Then $m_N\le cN$ for every protocol.

*Proof.* The sum $m_j+b(X_j,Y_j)$ starts at 0 and grows by at most $c$ per call. At the end $b\ge0$. ∎

### 4.2 One-call identity

Let $R'$ be any trial matrix in the supremum for the new pair. Write $D=R'_D$, $O=R'_O$, $Z=X_D$, $H=h(X)$. In the supremum for the old pair use $R=\mathcal N(R')+\eta V$. This choice cancels $Y$ completely, including the payoff term $2\eta\operatorname{Re}\operatorname{Tr}V^\dagger Y$. Let

$$\sigma'=\sigma(\mathcal N(X)),\quad \Delta g=g(\sigma')-g(\sigma),\quad \sigma'-\sigma=\tfrac12(1-\eta^2)\|X_O\|^2 .$$

Then $h(\mathcal N(X))=\mathcal N(H)+\Delta g\,1$ and $H_O=\mu X_O$. Expansion shows that the left side of (2) is at most the supremum over $D,O$ of

$$1+\eta^2\operatorname{Tr}H+2\operatorname{Re}\operatorname{Tr}O(Z+\eta^2H_D)V^\dagger+2\eta(1+\mu)\operatorname{Re}\operatorname{Tr}DX_OV^\dagger-(1-\eta^2)\operatorname{Tr}OH_DO^\dagger-\Delta g(\|D\|^2+\|O\|^2).\tag{3}$$

The verifier checks this identity exactly on random rational input. The point of the scalar function $g$ is the term $\Delta g\|D\|^2$. It controls the large slow part $D$, and it is available exactly when $X_O\ne0$.

### 4.3 Maximization

**The $D$ part.** By Cauchy–Schwarz, $|\operatorname{Tr}DX_OV^\dagger|\le\|D\|\,\|X_O\|$. So the $D$ part is at most
$$\frac{\eta^2(1+\mu)^2\|X_O\|^2}{\Delta g}=\frac{2\eta^2(1+\mu)^2}{(1-\eta^2)\,\bar s},\qquad\bar s=\frac{g(\sigma')-g(\sigma)}{\sigma'-\sigma}.$$
It is zero if $X_O=0$.

**The $O$ part.** Put $H'=\mu Z+g(\sigma')1$. The quadratic form satisfies $(1-\eta^2)H_D+\Delta g\,1\ge(1-\eta^2)H'$. Also $H_D\le H'$, and all of these commute with $Z$. Completing the square gives at most
$$\frac{\operatorname{Tr}(Z+\eta^2H')^2H'^{-1}}{1-\eta^2}=\frac{\operatorname{Tr}Z^2H'^{-1}+2\eta^2+\eta^4\operatorname{Tr}H'}{1-\eta^2}.$$

**The purity term.** Let $x=\operatorname{Tr}Z^2$. The function $t\mapsto t/(\mu t+g)$ is concave. Jensen's inequality with the eigenvalues of $Z$ as weights gives $\operatorname{Tr}Z^2H'^{-1}\le x/(\mu x+g(\sigma'))$. This is increasing in $x$. Exactly,
$$x=1-2\sigma'-\eta^2\|X_O\|^2=1-2\sigma'-\tfrac{2\eta^2}{1-\eta^2}(\sigma'-\sigma)\ \ge\ \tfrac1d .$$

With $\kappa=\eta^2/(1-\eta^2)=16/9$, (2) therefore holds if for all admissible $\sigma\le\sigma'$

$$\Phi=1+\kappa\big(\mu+2+d\,g(\sigma')\big)+\frac{1}{1-\eta^2}\,\frac{x}{\mu x+g(\sigma')}+\frac{2\kappa(1+\mu)^2}{\bar s}\ \le\ c .\tag{4}$$

If $\sigma=\sigma'$, the last term is absent, so nothing new is needed.

### 4.4 Certificate

Take $g$ piecewise linear on 450 intervals with rational nodes $(\sigma_i,g_i)$. Take $\mu=7/20$ for $d=4$ and $\mu=23/50$ for $d=2$. The verifier covers all pairs $(\sigma,\sigma')$ by boxes $[\sigma_i,\sigma_{i+1}]\times[\sigma_j,\sigma_{j+1}]$, $i\le j$. On each box:

- $g(\sigma')$ is replaced by its right value in the increasing term and by its left value in the denominator.
- $x$ is replaced by its largest value, $1-2\sigma_j-2\kappa(\sigma_j-\sigma_{i+1})_+$. If that is below $1/d$, the box is empty.
- $\bar s$ is replaced by its smallest value. For $i=j$ it is the slope of the interval. For $i<j$ the secant slope is a linear-fractional function of each variable separately. So its infimum is at the corners. If $i+1=j$, the corner $\sigma=\sigma'$ is excluded. Near it the secant slope is a weighted mean of the two adjacent interval slopes, and both slopes occur at other corners.

All comparisons are rational. The results are $\max\Phi=14.12005\ldots\le14.13$ for $d=4$ and $\max\Phi=11.65304\ldots\le11.66$ for $d=2$.

Lemma 1, convexity and Proposition 4 give $F_Q\le14.13\,N$ for every $N$, every input density matrix and every sequence in U(4). The controls may be complex and time-dependent, and the outputs may be rank-deficient. The same argument with $2\times2$ matrices gives $\Lambda_N\le11.66N$. ∎

## 5. What remains open

**The gap.** The interval $(10.88395,\,14.13]$ is not closed. No closed form is claimed.

**Conjecture (not proved).** $c_1=\limsup_N\Lambda_N/N\approx10.884$. The evidence is floating-point optimization by local search. It is not part of the verifier and is not a certificate.

| Quantity (best value found, per call) | N=25 | N=50 | N=100 | N=1600 |
|---|---:|---:|---:|---:|
| Code class $\Lambda_N/N$ | 8.5584 | 9.7937 | 10.3778 | 10.8541 |
| True $F_Q/N$, all U(4) gates, started near the code optimum | 8.5579 | 9.7936 | not run | not run |
| True $F_Q/N$, all U(4) gates, started near the $m_N$ optimum | 8.5536 | 9.7142 | not run | not run |
| $m_N/N$, all U(4) gates | 8.5735 | 9.8868 | 10.5834 | not run |

The $F_Q$ runs used a small regularization, so they approach the code value from below.

**Limits of the method.** Two losses are visible.

1. Lemma 1 is not tight for general controls. The last table row is above the code class.
2. The potential $b$ is invariant when $\psi$ and $\phi$ get *different* U(4) controls. That larger problem already reached 12.557 per call at N=100 in numerical search. No potential with this invariance can prove a bound below the limit of that larger problem.

A sharp proof would have to use both that $\psi$ and $\phi$ share one U(4) control and that $F_Q<m_N$ away from the rank boundary.

## 6. Relation to the literature

This comparison uses the source record supplied with the proposal (dated 28 December 2026). No new literature search was made for this solution.

- S. Zhou, *Phys. Rev. Lett.* **133**, 170801 (2024), proves linear growth for fixed noiseless memory and unital controls. The prefactor there is not claimed to be sharp. The present work uses the linear regime but gives independent proofs of both numerical bounds.
- Q. Liu and Y. Yang, *Quantum* **8**, 1571 (2024), report finite-N numerical one-ancilla unitary strategies above the ancilla-free value 9. They do not give an asymptotic converse.
- The proposal itself proves $10.33307446\le c_1\le18$. Its lower bound also uses a weak-gate limit and a parity readout. The new elements here are the code-class moment formula, the finite phase rotation $\omega$, the 80-block protocol, and the potential of Section 4.

## 7. Verification

Run `python3 verify_all.py` (standard library, one thread, a few seconds of CPU time). It checks:

1. The change of axes, recursion (1) against all $2^5$ error strings, the parity expansion in the physical two-qubit channel, and Lemma 1 on exact examples.
2. The certified value of Section 3. Two lines marked DIAGNOSTIC simulate the full two-qubit channel in floating point at finite $N$. They are a consistency check and prove nothing.
3. Certificate (4) for $d=4$ and $d=2$, identity (3) on random rational matrices, and inequality (2) on random and adversarial states.

Negative controls must fail, and do: a nonunitary gate, the protocol without phases, a flipped control sign, an excessive lower claim, a weakened $g$ (scalar test and an actual violating state), a too-small upper claim for the same table, and a wrong sign in identity (3).

The limit argument (Lemma 3) and the inequalities in Sections 4.1–4.3 are written proofs. The program does not check them formally. They need expert review.

Tools used: Claude, Python 3, and NumPy, SciPy and JAX for exploratory optimization only.
