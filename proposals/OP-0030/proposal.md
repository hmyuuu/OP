### Field

Quantum information and computation — quantum computing architecture and Hamiltonian routing

### Statement

**Can a star with one central qubit route an arbitrary permutation of its qubits in worst-case time $o(n)$, where $n$ is the number of leaves?**

Let the hub be site $0$ and the leaves be sites $1,\ldots,n$. Each of the $n+1$ sites holds one unknown data qubit, including the hub. Use no auxiliary systems, measurements, prearranged resource states or free relabeling of sites. Set $\hbar=1$.

For a requested permutation $p$ of the sites, choose time-dependent Hermitian controls

```math
H(t)=\sum_{j=1}^n h_{0j}(t)+\sum_{j=0}^n h_j(t),\qquad \|h_{0j}(t)\|_{\rm op}\le 1.
```

Each term acts only on the sites in its subscript. The norm bound applies separately to each hub–leaf interaction. All edges may be active simultaneously. Allow integrable controls, with no uniform strength bound on the one-site terms and no minimum switching interval.

Write $U_p$ for the unitary taking the input at site $j$ to site $p(j)$. Require exact equality on the entire qubit Hilbert space. Define

```math
T_n=\max_p\inf\left\{T\ge0\ \middle|\ \mathcal T\exp\!\left(-i\int_0^T H(t)\,dt\right)=U_p\ \text{for admissible } H\right\},
```

where $\mathcal T$ denotes time ordering. Does $T_n/n\to0$? This is the star question explicitly left open in [Devulapalli et al., §VI, p. 010310-16](https://journals.aps.org/prxquantum/pdf/10.1103/7b1x-hjcy#page=16), using [their general model in §II.A](https://journals.aps.org/prxquantum/pdf/10.1103/7b1x-hjcy#page=4).

### Best known result

[Devulapalli et al., PRX Quantum 7, 010310 (15 January 2026)](https://doi.org/10.1103/7b1x-hjcy) report a linear upper bound for qubits. Explicitly, $T_n\le(\pi/2)\lfloor3n/2\rfloor$. A cycle containing the hub uses one hub swap per participating leaf. A cycle of $k\ge2$ leaves uses $k+1$ hub swaps, returning the hub's state. For edge SWAP $S$, the interaction $-S$ and a one-site identity term give $H=I-S$, which realizes $S$ in time $\pi/2$.

[Corollary 1, p. 010310-12](https://journals.aps.org/prxquantum/pdf/10.1103/7b1x-hjcy#page=12) gives a lower bound $\Omega(n^{1/2-\delta})$ for each fixed $`0<\delta\le1/3`$ and sufficiently large $n$ **under extra restrictions**. It uses piecewise constant controls of minimum segment width $1/\sqrt n$ and [the coefficient bounds of Eq. (37)](https://journals.aps.org/prxquantum/pdf/10.1103/7b1x-hjcy#page=11). Its conclusion does not cover the full control class above. The paper's square-root-time construction applies to free-particle modes.

For the general model a direct bound is $T_n\ge1$. Consider a permutation moving leaf $j$ and delete its edge term to obtain a second propagator $V$. Integrating the derivative of $V^\dagger U$ gives $`\|U(T)-V(T)\|_{\rm op}\le T`$. Conjugating the leaf Pauli $Z_j$ by these two propagators gives observables on distinct sites. Their difference has norm two, bounded above by $2T$.

### Why it matters

In the gate model every two-qubit operation on a star occupies the hub, so worst-case routing needs linear depth. A sublinear Hamiltonian protocol would show that simultaneously driving edges incident on one qubit changes the scaling of the routing cost on the same hardware graph [as discussed in Table I and §VI](https://journals.aps.org/prxquantum/pdf/10.1103/7b1x-hjcy#page=15).

### How an answer can be checked

A **yes** answer must prove that all permutations admit exact protocols within one common $o(n)$ time bound. A **no** answer must give a constant $`c>0`$ and arbitrarily large $n$ for which some permutation requires at least $cn$ time under every allowed control. A lower bound confined to nonoverlapping gates or slowly switched controls leaves the main question open.

For a finite piecewise constant construction, submit segment durations and the individual one-site and edge terms. A checker can validate supports and norms, multiply the exact propagators in chronological order, and compare every column, including phase, against $U_p$. Both the asymptotic bound and any reduction from continuous controls require proof. State transfer in the one-excitation sector alone is insufficient.

### Sources

- **Primary source.** Dhruv Devulapalli, Chao Yin, Andrew Y. Guo, Eddie Schoute, Andrew M. Childs, Alexey V. Gorshkov and Andrew Lucas, [Quantum Routing and Entanglement Dynamics Through Bottlenecks](https://doi.org/10.1103/7b1x-hjcy), *PRX Quantum* **7**(1), 010310 (2026). [Published open question](https://journals.aps.org/prxquantum/pdf/10.1103/7b1x-hjcy#page=16) · [arXiv counterpart](https://arxiv.org/abs/2505.16948v1).
- Aniruddha Bapat, Andrew M. Childs, Alexey V. Gorshkov and Eddie Schoute, [Advantages and Limitations of Quantum Routing](https://doi.org/10.1103/PRXQuantum.4.010313), *PRX Quantum* **4**, 010313 (2023). [Star comparison, author manuscript p. 12](https://arxiv.org/pdf/2206.01766v1#page=12).

### Materials

### Tools used

OpenAI Codex, APS and arXiv search, GitHub connector, curl, JavaScript and Python 3 standard library.

### AI trajectory

`log.md` in the local review package contains the redacted activity record.

### Contributors

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
