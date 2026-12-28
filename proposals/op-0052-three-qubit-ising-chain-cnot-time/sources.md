# What is the fastest CNOT between the end qubits of a three-qubit Ising chain?

**Literature check, 28 December 2026.** For free, unlimited local control on all three qubits, the evidence leaves $1/2\le J\thinspace T_{\min}\le\sqrt{3/2}$. I found no proof that the upper value is optimal and no faster protocol.

## What was opened

| Source | Metadata checked | Text read |
| --- | --- | --- |
| Khaneja et al., [PRA **75**, 012322 (2007)](https://doi.org/10.1103/PhysRevA.75.012322) | Crossref: journal article, American Physical Society, 22 January 2007 | Publisher abstract page and author manuscript [quant-ph/0605071v1](https://arxiv.org/abs/quant-ph/0605071) |
| Carlini et al., [J. Phys. A **44**, 145302 (2011)](https://doi.org/10.1088/1751-8113/44/14/145302) | Crossref: journal article, IOP Publishing, 8 March 2011 | Author manuscript [1009.5968v2](https://arxiv.org/abs/1009.5968) |
| Carlini and Koike, [J. Phys. A **46**, 045307 (2013)](https://doi.org/10.1088/1751-8113/46/4/045307) | Crossref: journal article, IOP Publishing, 10 January 2013 | Author manuscript [1209.0404v1](https://arxiv.org/abs/1209.0404) |
| Yuan et al., [PRA **89**, 042315 (2014)](https://doi.org/10.1103/PhysRevA.89.042315) | Crossref: journal article, American Physical Society, 17 April 2014 | Author manuscript [1309.3837v1](https://arxiv.org/abs/1309.3837) |

The typeset journal PDFs were **not** opened. Section, equation and page references are to the arXiv manuscripts. The first manuscript has a different title, "The Quantum Gate Design Metric". Its authors, abstract and results match the PRA article.

## What the papers establish

- **Khaneja et al., Section 2.** The chain has $`J_{12}=J_{23}=J`$ and $J_{13}=0$. Local operations take negligible time. The authors seek the optimal local control for the fastest gates and focus on CNOT(1,3). They then restrict the controls to the coupling and pulses on spin 2, and steer $I_{1x}$ to $`-2I_{1x}I_{3z}`$ in two symmetric stages. This gives $T=2\tau=1.253/J$. They quote $0.5/J$ as the minimum for a CNOT between adjacent spins.
- **Carlini et al.** The coupling is the same. The only control is a field on qubit 2, and the field energy is finite. The abstract and Eq. (49) give $T=\sqrt{3/2}/J$ for a gate locally equivalent to CNOT(1,3). Optimality is derived within that model.
- **Carlini and Koike, after Eq. (35).** They state that $\sqrt{3/2}/J$ is shorter than the value in Khaneja et al., whose controls can address every qubit instantly. They conclude that the earlier procedure is not time-optimal and say its authors had already cautioned about this.
- **Yuan et al.** They treat trilinear couplings and other gates between spins 1 and 3. They do not give a lower bound for this CNOT.

The field-only model of Carlini et al. is a special case of the control set in the proposal. Their value is thus an upper bound here, not a proven minimum.

## Exact benchmark

Write $`s_1,s_3=\pm1`$ for the values of $`Z_1,Z_3`$. The coupling and any field on qubit 2 act separately in each of the four sectors. The benchmark uses

```math
H=\frac{\pi J}{2}\left(Z_1Z_2+Z_2Z_3-Z_2+\sqrt{5/3}\thinspace X_2\right).
```

In a sector, $TH=\pi\thinspace g_s\cdot(X,Y,Z)$. At $JT=\sqrt{3/2}$ the vectors are

| $`(s_1,s_3)`$ | $g_s$ | length | factor $e^{-iTH}$ |
| --- | --- | ---: | ---: |
| $(+,+)$ | $(\sqrt{10}/4,0,\sqrt6/4)$ | 1 | $-1$ |
| $(+,-)$ and $(-,+)$ | $(\sqrt{10}/4,0,-\sqrt6/4)$ | 1 | $-1$ |
| $(-,-)$ | $(\sqrt{10}/4,0,-3\sqrt6/4)$ | 2 | $+1$ |

The product is minus the controlled-Z gate on qubits 1 and 3, with the identity on qubit 2. This constant-field form was worked out for the proposal. It has the same duration as the solution of Carlini et al., and its $X_2$ amplitude equals their $|B_0|=\sqrt5\thinspace\pi J/(2\sqrt3)$ in Eq. (50).

## Lower bound of one half

Let $U(t)$ be the evolution and $O(t)=U(t)X_1U(t)^\dagger$, normalized to Hilbert–Schmidt norm one. Let $r$ be the norm of the part of $O$ supported on qubit 1 alone. Local pulses do not change $r$. Under $H_c$, terms flow into this part only from terms supported on qubits 1 and 2, through $`Z_1Z_2`$. The flow map has norm $\pi J$. Hence $|\dot r|\le\pi J\sqrt{1-r^2}$. The CNOT sends $X_1$ to $`X_1X_3`$, so $r$ goes from one to zero. This requires $\pi JT\ge\pi/2$. The final value is unaffected by local gates.

## Why the open part involves the end qubits

**Claim.** Suppose intermediate pulses act on qubit 2 only, with free local gates before and after. Then the minimum time is exactly $\sqrt{3/2}/J$.

**Reduction.** Use the frame that follows the qubit-2 pulses. Set $t=\pi J\times$ time. The sectors $(+,-)$ and $(-,+)$ do not move. The other two obey

```math
\dot U_\pm=\mp i\thinspace (n(t)\cdot\sigma)U_\pm ,\qquad U_\pm(0)=I,\qquad |n(t)|=1 .
```

The final gate must be a product of a gate on qubit 2 and a diagonal gate on qubits 1 and 3 that is locally equivalent to a controlled-Z. The first condition makes $U_+$ and $U_-$ scalar, so each is $\pm I$. The second makes the product of the two signs $-1$.

**Form of a minimizer.** Allow $|n|\le1$, which cannot increase the minimum time. A minimizer then exists by compactness and convexity. The maximum principle gives vectors $M_\pm$, not both zero, with $`\dot M_\pm=\pm2\thinspace n\times M_\pm`$, and $n$ maximizes $`n\cdot(M_+-M_-)`$. Put $`S=M_++M_-`$ and $`D=M_+-M_-`$.

- If $D\ne0$, then $n=D/|D|$ and $|n|=1$. Also $\dot S=2\thinspace n\times D=0$ and $\dot D=2\thinspace n\times S$. Thus $|D|$ is constant and $n$ turns about the fixed vector $S$ at a constant rate.
- The maximized value $|D|$ is constant in time, so $D$ vanishes either always or never. If $D=0$ always, then $\dot D=2\thinspace n\times S=0$ with $S\ne0$, so $n$ stays on the line of $S$.

In the second case, and whenever $n$ stays on one line, $`U_-=U_+^{-1}`$. Two signs with $`U_-=U_+^{-1}`$ are equal, so their product is $+1$. This case is excluded.

**Integer condition.** Otherwise there are fixed vectors $a$ and $p$ with $|p|=t$ such that, at the final time,

```math
U_+=e^{-i(a+p)\cdot\sigma}e^{ia\cdot\sigma},\qquad U_-=e^{-i(a-p)\cdot\sigma}e^{ia\cdot\sigma}.
```

If $e^{ia\cdot\sigma}$ is not scalar, then $U_+=\pm I$ forces $a+p$ to be parallel to $a$. All factors commute and the previous exclusion applies. So $|a+p|=\pi n_1$, $|a-p|=\pi n_2$ and $|a|=\pi n_3$ for integers $n_i\ge0$. The sign condition says that $`n_1+n_2`$ is odd. The parallelogram identity gives

```math
n_1^2+n_2^2-2n_3^2=\frac{2t^2}{\pi^2}=2(JT)^2=:N .
```

So $N$ is a positive odd integer. If $N=1$, the triangle inequality gives $`|n_1-n_3|\le1/\sqrt2`$ and $`|n_2-n_3|\le1/\sqrt2`$. Then $`n_1=n_2=n_3`$, which contradicts the parity. Hence $N\ge3$ and $JT\ge\sqrt{3/2}$. The benchmark attains it with $`(n_1,n_2,n_3)=(1,2,1)`$, up to exchange of $n_1$ and $n_2$. This completes the proof.

Pulses on qubits 1 and 3 can reverse the sign of either coupling during the gate and can mix the four sectors. The argument above then no longer applies. This is the open part.

## Exploratory numerics, not a certificate

A single-threaded gradient search used free local gates on all three qubits between $m$ coupling intervals of free length. The total time was fixed. The figure is $1-|\mathrm{Tr}(V^\dagger U)|^2/64$ for the CNOT $V$.

| $JT$ | $m$ | starts | best value |
| ---: | ---: | --- | ---: |
| 1.3 | 6 | 32 random | $1.3\times10^{-11}$ |
| 1.2247449 | 24 | 3 near the known pulse | $1.0\times10^{-5}$ |
| 1.21 | 24 | 3 near the known pulse | $6.0\times10^{-4}$ |
| 1.21 | 8 | 147 random | $3.8\times10^{-3}$ |
| 1.2 | 24 | 3 near the known pulse | $1.5\times10^{-3}$ |
| 1.2 | 10 | 77 random | $5.7\times10^{-3}$ |
| 1.15 | 12 | 15 random | $2.1\times10^{-2}$ |
| 1.1 | 12 | 18 random | $4.4\times10^{-2}$ |
| 1.0 | 16 | 8 perturbed | $9.3\times10^{-2}$ |

The value at the known time falls as $m$ grows, which is consistent with replacing a smooth field by a finite number of pulses. The random starts used few intervals and the finer runs used few starts, so a distant faster family could have been missed. The search code is not part of the deliverables, and the proposal does not rely on it.

## Later work and limits

Semantic Scholar listed 47 works citing Khaneja et al. and 24 citing Carlini et al. All titles were screened, and the closest texts or abstracts were read. General speed-limit papers such as [2304.06617](https://arxiv.org/abs/2304.06617) and [1710.02579](https://arxiv.org/abs/1710.02579) do not settle this gate. The second compares with a three-spin Ising formula for a different, trilinear propagator. Searches for work from 2024 to 2026 found no resolution.

**One relevant paper was not read.** Wei et al., [Chem. Phys. Lett. **612**, 143–150 (2014)](https://doi.org/10.1016/j.cplett.2014.08.007), report numerical searches for the shortest SWAP, planar SWAP and effective coupling gates between spins 1 and 3 in this chain. Only Crossref metadata and a search-engine summary of the abstract were available. The effective coupling may include the present gate up to local operations. A numerical search would not prove optimality, but it could contain a shorter time. **Check its reported durations before submission.** The paper is not cited in the proposal.

## Verifier

Run `python3 -BIS -W error verify_proposal.py`. It checks the benchmark in the field generated by $\sqrt6$ and $\sqrt{10}$, the Pauli flow behind the lower bound, and the integer condition below 60. A floating-point check reproduces the 2007 pulse from its rounded parameters. The negative controls shorten the gate by 1%, remove a field, remove a coupling, use a conserved operator, drop the triangle inequality and break the 2007 pulse. The minimality proof for all integers is the argument above, not the finite search.
