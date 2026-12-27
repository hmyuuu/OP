# [New problem] Can exact Hamiltonian qubit routing take time sublinear in graph diameter?

### Field

Quantum information — quantum control, Hamiltonian routing and quantum speed limits

### Statement

Let $G=(V,E)$ be a finite connected simple undirected graph with at least two vertices. Write $D(G)$ for its diameter in edges. Every vertex holds one unknown qubit. For a permutation $p$ of $V$, let $P_p$ send the input at $v$ to the output at $p(v)$.

Set $\hbar=1$. Allow arbitrarily fast one-qubit unitaries and time-dependent two-qubit interactions along edges. In a local rotating frame the Hamiltonian is

```math
H(t)=\sum_{e\in E} K_e(t), \qquad
\|K_e(t)\|_{\mathrm{op}}\le 3\pi/4.
```

Each $K_e$ is a measurable Hermitian interaction on its two endpoints with both partial traces zero. This removes one-site terms and scalar shifts from the interaction budget. The bound applies separately on each edge, including when several active edges share a vertex. There are no auxiliary systems, measurements, prearranged states or free relabelings.

For each $p$ choose controls independently. Let $T(G,p)$ be the infimum of times to realize $P_p$ up to a single global phase on the entire $2^{|V|}$-dimensional Hilbert space. Define $T(G)=\max_p T(G,p)$. One isolated SWAP takes one time unit.

**Can we find a sequence of such graphs** with $D(G_j)\to\infty$ for which

```math
\lim_{j\to\infty}\frac{T(G_j)}{D(G_j)}=0\,?
```

Equivalently, a negative answer would establish absolute constants $`c>0`$ and $D_0$ such that $T(G)\ge cD(G)$ whenever $D(G)\ge D_0$. The degree may grow arbitrarily fast.

### Best known result

[Bapat et al. (2023), Sec. II.B, Theorems II.8 and II.12](https://aniruddhabapat.com/papers/quantumrouting/paper.pdf#page=7) give

```math
T(G)=\Omega\!\left(\max\left\{\frac{D(G)}{\Delta(G)},\frac{1}{h(G)}\right\}\right),
\qquad
h(G)=\min_{0<|S|\le |V|/2}\frac{|E(S,V\setminus S)|}{|S|},
```

where $\Delta$ is the maximum degree and $E(S,V\setminus S)$ is the set of crossing edges. Thus a positive example must have both $\Delta\to\infty$ and $Dh\to\infty$.

For example, arrange $2k$ cliques of size $m$ in a chain, joining consecutive cliques by all possible edges. For $k\ge2$ the diameter is $2k-1$, the maximum degree is $3m-1$ and $h=m/k$. As both parameters grow, each term in the displayed lower bound is $o(D)$. The cut calculation is in the accompanying source notes. Whether faster controls exist remains open.

[Devulapalli et al. (2026)](https://doi.org/10.1103/7b1x-hjcy) strengthen bounds for particular vertex bottlenecks under control restrictions. [Yin (2025, revised 2026)](https://arxiv.org/abs/2509.25345v2) achieves fast parallel gate simulation with initialized auxiliary qubits and an error allowance. Neither result settles the exact permutation question.

### Why it matters

A circuit of two-qubit gates on disjoint edges needs at least $D$ layers for a permutation exchanging diametrically opposite sites [by Theorem II.1](https://aniruddhabapat.com/papers/quantumrouting/paper.pdf#page=3). The question asks whether driving many interactions incident on the same qubit can reduce that distance cost by an unbounded factor even when every site stores data.

### How an answer can be checked

A positive answer should establish a graph family and admissible controls with a uniform $o(D)$ bound covering **every** permutation. Check all edge norms, the actual elapsed time and the full unitary identity. One exact certificate verifies conjugation of each $`X_v,Z_v`$ to $`X_{p(v)},Z_{p(v)}`$ by $U(\cdot)U^\dagger$. These generators determine the unitary up to global phase.

A negative answer should prove the stated uniform lower bound, allowing the hard permutation to depend on the graph. Expert review is needed for the asymptotic argument. The accompanying test verifies all amplitudes of a chain reversal and rejects a hidden relative phase. On seven sites, it finds schedules of duration at most $16/3$ for all $5{,}040$ permutations using parallel reversals of disjoint intervals. This finite upper bound alone cannot decide the limit.

### Sources

- Aniruddha Bapat, Andrew M. Childs, Alexey V. Gorshkov and Eddie Schoute, [Advantages and Limitations of Quantum Routing](https://doi.org/10.1103/PRXQuantum.4.010313), *PRX Quantum* **4**, 010313 (2023). [Explicit open question on p. 010313-7, right column after Eq. (43)](https://aniruddhabapat.com/papers/quantumrouting/paper.pdf#page=7). [Author manuscript](https://arxiv.org/abs/2206.01766).
- Dhruv Devulapalli et al., [Quantum Routing and Entanglement Dynamics Through Bottlenecks](https://doi.org/10.1103/7b1x-hjcy), *PRX Quantum* **7**, 010310 (2026).
- Chao Yin, [Fast quantum computation with all-to-all Hamiltonians](https://arxiv.org/abs/2509.25345v2), preprint, especially Theorem 6.1.
- Robert Raussendorf, [Quantum computation via translation-invariant operations on a chain of qubits](https://doi.org/10.1103/PhysRevA.72.052301), *Phys. Rev. A* **72**, 052301 (2005), Eqs. (1) and (3) for the finite benchmark.

### Materials

The accompanying files are `sources.md`, `duplicate_check.md`, `verify_proposal.py` and `verification_output.txt`. Run `python3 verify_proposal.py` with Python 3.9 or later. Only the standard library is required.

### Tools used

OpenAI Codex, web and scholarly search, Crossref, OpenAlex, GitHub issue search and Python 3 exact arithmetic.

### AI trajectory

See the redacted activity summary in `sources.md` under “AI trajectory”. It records the source checks, duplicate screening and verification runs.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
