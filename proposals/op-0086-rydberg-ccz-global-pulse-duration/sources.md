# Proofs, literature audit and file format

Notation follows `proposal.md`. $S=T\,\Omega_{\max}$, and system $k$ has Hamiltonian $\frac{\sqrt k}{2}(u|g\rangle\langle r|+\bar u|r\rangle\langle g|)$ with $|u|\le1$.

## 1. Gate identity

An exact pulse multiplies an input of weight $w$ by $(1,z,-z^2,z^3)_w$. Apply $\mathrm{diag}(1,-\bar z)$ to every qubit. The factors become $(1,-1,-1,-1)$, which is $2|000\rangle\langle000|-1$. Conjugation by $X^{\otimes3}$ gives $2|111\rangle\langle111|-1=-\mathrm{CCZ}$. ∎

The minimum exists. The set $|u|\le1$ is convex and compact, the dynamics are linear in $u$, and the target set is closed. Filippov's theorem then gives an optimal pulse.

## 2. Lower bounds

**Reduction to CZ.** Drop system 3. The remaining conditions are $r_1=r_2=0$ and $g_2=-g_1^2$. These are the conditions for an exact two-atom CZ gate under the same drive. So $S_{\min}$ is at least the minimum CZ time. The numerical value of that bound comes from issues #1029 and #291. It is imported here, not re-proved.

**Elementary bound, self-contained.** One system alone reaches $g_k=e^{i\alpha}$, $r_k=0$ with $0\le\alpha<2\pi$ only if

$$S\ge 2\sqrt{\alpha(2\pi-\alpha)/k}.$$

*Proof.*
1. A fastest pulse exists by Filippov's theorem, so it obeys the Pontryagin principle. Let the costate be the vector $M(t)\in\mathfrak{su}(2)$. It precesses about the drive, which lies in the $xy$ plane.
2. The principle makes $u$ parallel to $(M_x,M_y)$. Hence $M_z$ is constant and $|(M_x,M_y)|$ is constant.
3. If $(M_x,M_y)=0$, then $M_z\ne0$. Keeping $(M_x,M_y)=0$ needs $u=0$, which only wastes time. So $|u|=1$, and the phase of $u$ turns at a constant rate $\omega$.
4. In the rotating frame the Hamiltonian is constant, with rotation frequency $\sqrt{k+\omega^2}$. The state returns to $|g\rangle$ after $m\ge1$ turns, when $S=2\pi m/\sqrt{k+\omega^2}$.
5. Put $\alpha'=\pi m+\omega S/2$, up to the sign of $\omega$. The final phase is $\alpha'$ modulo $2\pi$, with $0<\alpha'<2\pi m$. Direct substitution gives $kS^2/4=\alpha'(2\pi m-\alpha')$.
6. Write $\alpha'=\alpha+2\pi j$ with $0\le j\le m-1$. Then $\alpha'(2\pi m-\alpha')\ge\alpha(2\pi-\alpha)$, with equality at $m=1$. ∎

For $z=e^{i\theta}$ the three phases are $\theta$, $2\theta+\pi$ and $3\theta$. With $f(x)=x(2\pi-x)$ on $[0,2\pi)$, extended periodically,

$$S_{\min}\ge\min_\theta 2\sqrt{\max\{f(\theta),\,f(2\theta+\pi)/2,\,f(3\theta)/3\}}=2\pi\sqrt{4\sqrt{3/2}-9/2}\approx3.969.$$

The minimum is where $f(\theta)=f(2\theta+\pi)/2$, at $\theta=\pi(\sqrt{3/2}-1)$ or its mirror image. The verifier confirms the minimum on a grid. This bound is weaker than the CZ reduction. It is included because it needs no imported certificate.

## 3. Upper bound $S_{\min}\le10.81435$

The verifier stores 240 phases, each held for time $S/240$. The unknowns are the 240 phases and $S$. The eight equations $F=0$ are

- $\mathrm{Re}\,r_k=\mathrm{Im}\,r_k=0$ for $k=1,2,3$;
- $\mathrm{Im}\,U=\mathrm{Im}\,V=0$, with $U=-g_2\bar g_1^2$ and $V=g_3\bar g_1^3$.

If $F=0$ then $|g_k|=1$, so $U,V\in\{1,-1\}$. Both are within $0.1$ of $1$ at the centre and change far less than that inside the ball below. So $U=V=1$, and the gate is exact with $z=g_1$.

**Contraction test.** Let $x_0$ be the refined point, $J=F'(x_0)$, and $A$ a numerical right inverse of $J$. Let $H$ bound $\|F''\|$. If

$$|F(x_0)|+(\|1-JA\|+H\|A\|^2\rho)\rho\le\rho,$$

then $y\mapsto y-F(x_0+Ay)$ maps the ball $|y|\le\rho$ into itself. Brouwer's theorem gives an exact zero within $\|A\|\rho$ of $x_0$.

**The constant $H$.** Let $N=240$ and $S\le11$. Put $a_k=\sqrt k\cdot11/(2N)$ and $M_k=a_k\sqrt N+\sqrt k/2$.

- A phase derivative of one segment has norm $\sin(\sqrt kS/2N)\le a_k$. The $S$ derivative of the full evolution has norm at most $\sqrt k/2$. So the first derivative is at most $M_k$.
- Products of two first derivatives contribute at most $M_k^2$. Two derivatives on the same phase add at most $a_k$. A phase and an $S$ derivative on the same segment add at most $\sqrt k/N$. So the second derivative is at most $E_k=M_k^2+a_k+\sqrt k/N$.
- The product rule gives $\|U''\|\le E_2+2E_1+4M_2M_1+2M_1^2$ and $\|V''\|\le E_3+3E_1+6M_3M_1+6M_1^2$.
- $H$ is the Euclidean norm of these five bounds, about $18.8$.

The verifier also compares selected columns of $J$ with central differences in 60-digit arithmetic.

The arithmetic uses 60 digits. A slack of $10^{-45}$ is added to the residual and to $\|1-JA\|$. It is far above the accumulated rounding error of about $10^5$ operations on numbers below $10^3$. This is a rounding-error margin, not formal interval arithmetic. The result is $S=10.814344859729\ldots$ with radius below $10^{-42}$.

## 4. Numerical exploration (evidence only)

| Segments | Best duration found |
|---:|---:|
| 40 | 10.84812 |
| 60 | 10.82870 |
| 100 | 10.81888 |
| 160 | 10.815534 |
| 240 | 10.814345 |

The last two rows, with an error proportional to $1/N^2$, extrapolate to about $10.8134$.

- **Starts.** With 50 segments I used 1,475 random starts: 382 reached a short exact gate, all at $S=10.835$ to three decimals. One run ended at a meaningless long duration, and 1,092 did not converge.
- **Fixed duration, 120 segments, about 170–185 starts each.** The best weighted squared error was $3.5\times10^{-4}$ at $S=8.5$, $5.3\times10^{-5}$ at $9.5$, $2.9\times10^{-7}$ at $10.5$ and $1.4\times10^{-9}$ at $10.75$. The error vanishes smoothly, so a small error does not show that an exact gate exists.
- **Restriction.** All searches used $|u|=1$ with piecewise-constant phase. They did not vary the amplitude.

## 5. Literature audit

| Source | What was opened | What it supports |
|---|---|---|
| Jandura, Pupillo, *Quantum* 6, 712 (2022) | arXiv PDF, which is the accepted version; journal page | $S=16.426439$ and $16.532211$ for the unflipped gate, Table 1 |
| Evered et al., *Nature* 622, 268 (2023) | arXiv:2304.05420v1 PDF; Crossref record. The journal page returned an error | Sign applied to $\lvert000\rangle$; time-optimal $\Omega T/2\pi=1.72$, and $2.61$ for the unflipped gate (Extended Data Fig. 10); parameterized pulse with $1.75$; experimental use |
| Fromonteil et al., *Phys. Rev. Research* 6, 033333 (2024) | Journal PDF and arXiv v1 | Three-system problem; "Although ensuring global optimality is a more difficult task in this case, we are still able to find (at least locally) optimal trajectories…" |
| Locher et al., *PRX Quantum* 7, 020354 (2026) | Journal PDF and arXiv v2 | $S=10.83264840$ (14 parameters) and $10.97094681$ (8 parameters); $S=10.8$ attributed to Evered et al.; "likely to converge to suboptimal solutions" |
| Issues #291 and #1029 | Issue text and maintainer comments | CZ bounds. Both are labelled accepted. I did not rerun their proofs |

The rounded value $1.72$ of Evered et al. means $10.78\le S\le10.84$. It is consistent with the pulse found here and does not settle whether $S<10.8$ is possible.

The value $10.96$ is the one printed by Fromonteil et al. for the target $2|000\rangle\langle000|-1$, which is the target used here.

**Checked for a later solution.** These items do not settle the question:

- arXiv:2512.13549, Astolfi, Jandura and Pupillo: state-to-state transfers, not gates.
- arXiv:2611.07388: a lower bound on Rydberg exposure for the two-atom CZ gate, not on duration.
- Zenodo 24587058 (abstract read): encloses a two-atom CZ extremal. It states that global optimality of the CZ pulse is not proved there.
- R. Bubulis, Eindhoven student thesis, 2026 (abstract read through OpenAlex): reports that black-box optimization failed to find the optimal C2Z pulse, and suggests polynomial optimization.
- arXiv:2611.24078 and arXiv:2612.40177: finite-interaction or auxiliary-level gates, with no time lower bound for this model.

The searches covered arXiv, OpenAlex citations of Fromonteil et al., and the web, up to 29 December 2026. They cannot exclude an unindexed result.

## 6. Candidate file format

**Faster pulse (JSON).**

```json
{"type": "pulse", "S": "10.79", "phases_microrad": [0, 961, 3009]}
```

Segments have equal length, $|u|=1$ and $u=e^{i\phi_j}$. The checker runs the test of Section 3 with $N$ set to the list length. It accepts if the certified duration is below $10.8$. The three phases shown only illustrate the format.

**Lower bound (JSON).** Give rational coefficients of $V$ on each time cell, and a rational Gram matrix for each sum-of-squares identity. The checker expands the identities exactly and tests that the Gram matrices are positive semidefinite. It must reject any certificate that also excludes $S=10.81435$, because an exact gate exists there.
