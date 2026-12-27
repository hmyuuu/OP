# Source and open-status audit for OP-0040

Checked 28 December 2026 in Taipei. The published question is whether exact worst-case Hamiltonian routing on simple graphs can have vanishing time divided by graph diameter. I found no proof or counterexample in the sources screened below.

## Published question

Aniruddha Bapat, Andrew M. Childs, Alexey V. Gorshkov and Eddie Schoute, [Advantages and Limitations of Quantum Routing](https://doi.org/10.1103/PRXQuantum.4.010313), *PRX Quantum* **4** (1), 010313 (2023). The [published PDF hosted by the first author](https://aniruddhabapat.com/papers/quantumrouting/paper.pdf#page=1) records acceptance on 5 January and publication on 1 February 2023. The title, authors, journal, article number and DOI agree with the [Crossref deposit](https://api.crossref.org/works/10.1103/PRXQuantum.4.010313) and [arXiv journal reference](https://arxiv.org/abs/2206.01766). Crossref normalizes case in its DOI field. The APS primary resource and printed article use **10.1103/PRXQuantum.4.010313**.

On [p. 010313-7, Sec. II.B, right column after Eq. (43)](https://aniruddhabapat.com/papers/quantumrouting/paper.pdf#page=7) the authors write, with math typeset here,

> It is an open question whether a Hamiltonian routing protocol on a simple graph can have a routing time that is upper bounded by $o(\mathrm{diam}(G))$.

The surrounding paragraph contrasts this with parallel edges between two vertices, where several copies of an interaction can run together. Such an edge multiplicity is excluded.

| Location in the opened journal PDF | What the proposal uses |
| --- | --- |
| [Sec. II and Theorem II.1, Eq. (3), p. 010313-3](https://aniruddhabapat.com/papers/quantumrouting/paper.pdf#page=3) | Vertices carry qubits. A gate circuit has worst-case depth at least the diameter. |
| [Sec. II.B, Eqs. (39)–(40), p. 010313-7](https://aniruddhabapat.com/papers/quantumrouting/paper.pdf#page=7) | Maximize over permutations after optimizing each control. In local Pauli axes an interaction is $`\sum_{j=x,y,z}\mu_j\sigma_j\otimes\sigma_j`$ with $`\sum_j\lvert\mu_j\rvert\le3\pi/4`$. The cost unit is an isolated SWAP. |
| [Theorem II.8, Eqs. (41)–(43), p. 010313-7](https://aniruddhabapat.com/papers/quantumrouting/paper.pdf#page=7) | The commutator estimate gives $\mathrm{hqrt}(G)=\Omega(D/\Delta)$. The maximum degree remains in the denominator. |
| [Eq. (45), p. 010313-7](https://aniruddhabapat.com/papers/quantumrouting/paper.pdf#page=7) and [Theorem II.12, Eqs. (57)–(59), p. 010313-9](https://aniruddhabapat.com/papers/quantumrouting/paper.pdf#page=9) | $\mathrm{hqrt}(G)\ge 8/(3\pi\alpha h(G))$ for the universal small incremental entangling constant $\alpha$ in the paper. The proof uses external Bell references as witnesses. A routing protocol cannot control those references. |
| [Sec. IV](https://aniruddhabapat.com/papers/quantumrouting/paper.pdf#page=15) | The separations there grant extra resources, including auxiliary qubits or rapid operations within vertex sets. The proposal uses the original Sec. II.B model. |

The draft writes $T$ for $\mathrm{hqrt}$, takes an infimum over exact protocols and treats one-qubit rotations as free. Removing scalar and one-site components leaves a real $3\times3$ Pauli coefficient matrix on each edge. Local changes of axes give its signed singular-value form for evaluating the norm. The three diagonal Pauli products commute, and their Bell eigenvalue triples have product $-1$. Either the signs of the three coefficients or their simultaneous negatives occur among those triples, with zero coefficients unrestricted. Thus the interaction norm equals $`\sum_j|\mu_j|`$. Different edges need not admit the same diagonalizing axes at their shared vertex.

## Scope of the asymptotic question

The following two arguments clarify the draft. They are elementary deductions included here, separate from the published results.

**Growing diameter.** The paper uses little-o without specifying the graph sequence. Requiring growing diameter preserves the existence question even if one also allows bounded diameters. To see this, any positive sequence with unbounded diameters has a subsequence with $D\to\infty$. A bounded-diameter example with growing order $m$ would have $T\to0$, so the complete graph $K_m$ would also have $`t_m=T(K_m)\to0`$ along those sizes by keeping unused edges off. Theorem II.8 guarantees $`t_m>0`$ for each fixed $m$.

Build a chain of $L$ cliques of size $m$ with all edges between neighboring cliques. Each neighboring pair induces $K_{2m}$. Every permutation on the pair takes at most six calls to a permutation on $m$ sites. Indeed, each cycle factors into two reflections of its cyclic order (on indices modulo the cycle length use $i\mapsto-i$ followed by $i\mapsto1-i$). Combining cycles yields two matchings. Each matching of at most $m$ swaps splits into at most three batches of $\lfloor m/2\rfloor$ swaps for $m\ge2$. Fill out any unused places in each call with fixed points holding arbitrary data.

Fill the leftmost clique by sweeping from the right, moving all tokens destined for that clique one block left at each step. At most $m$ such tokens ever need to fit in one block. Finalize their internal order and repeat on the remaining suffix. This uses $O(L^2)$ calls in total. Each call takes at most $2t_m$ by the infimum definition. Taking $L=\lceil t_m^{-1/2}\rceil$ gives diameter $L-1$ and time divided by diameter $O(Lt_m)\to0$. No fast complete-graph protocol is assumed to exist in the draft.

**Edge expansion example.** For $L=2k$ and $k\ge2$, a middle cut gives $h\le m^2/(km)=m/k$. To prove the reverse inequality send one unit of fractional flow per unordered vertex pair. Within a clique use its direct edge. Between cliques use a monotone path with independent uniform choices of intermediate vertices. Each edge between blocks $i$ and $i+1$ carries $i(2k-i)$ units, since $i(2k-i)m^2$ pairs pass that interface and symmetry divides the load equally. An internal edge carries one unit. Consequently at most $k^2$ units traverse any edge. For $`0<|S|\le km`$ the $|S|(2km-|S|)$ units with separated endpoints must cross the cut. This gives $|\partial S|/|S|\ge m/k$. Diameter and maximum degree follow by counting blocks and neighbors. These flows compute a graph invariant only.

## Later literature

I screened the [expanded OpenAlex citation list for W4319047544](https://api.openalex.org/works?filter=cites:W4319047544&per_page=100&include_xpac=true&select=id,doi,title,publication_year). Its 39 records included 10 dated 2024, 10 dated 2025 and 12 dated 2026. The default list contained 37. Expansion added a 2022 dissertation and Yin's 2025 paper. I checked titles, available abstracts and the relevant full-text passages listed below. I also screened the [four citing records for the 2026 bottleneck paper](https://api.openalex.org/works?filter=cites:W4417209999&per_page=100&select=id,doi,title,publication_year).

| Source checked | Scope relative to the question |
| --- | --- |
| D. Devulapalli, E. Schoute, A. Bapat, A. M. Childs and A. V. Gorshkov, [Quantum Routing with Teleportation](https://doi.org/10.1103/PhysRevResearch.6.033313), *Phys. Rev. Research* **6**, 033313 (2024), [abstract](https://arxiv.org/abs/2204.04185) | Its protocols use entanglement distribution, local operations and classical communication. These resources change how distance constrains propagation. |
| C. Yin, A. Lucas and D. T. Stephen, [Frobenius light cone and the shift unitary](https://doi.org/10.1103/PhysRevA.109.052419), *Phys. Rev. A* **109**, 052419 (2024), [abstract](https://arxiv.org/abs/2402.07990) | Single shift on a one-dimensional ring, with locality or power-law assumptions. |
| D. Yuan et al., [Time Independence Does Not Limit Information Flow. I. The Free-Particle Case](https://arxiv.org/abs/2505.18249) (2025) | Free-particle transfer with controllable error. It does not implement arbitrary qubit permutations on the full tensor product. |
| C. Yin, [Fast quantum computation with all-to-all Hamiltonians](https://arxiv.org/abs/2509.25345v2) (2025, revised 6 July 2026), [PDF pp. 35–37, Theorems 6.1 and 6.4](https://arxiv.org/pdf/2509.25345v2#page=35) | The parallel simulation uses $N$ ancillas for $2N$ data qubits and allows error. The exact two-data-qubit gate in Theorem 6.4 also uses initialized auxiliaries. This distinction matters even on a complete graph. |
| D. Devulapalli, C. Yin, A. Y. Guo, E. Schoute, A. M. Childs, A. V. Gorshkov and A. Lucas, [Quantum Routing and Entanglement Dynamics Through Bottlenecks](https://doi.org/10.1103/7b1x-hjcy), *PRX Quantum* **7**, 010310 (2026), [manuscript p. 10, Theorem 4.1, Eq. (38)](https://arxiv.org/pdf/2505.16948#page=10) | This bound needs a vertex bottleneck and a minimum segment width. The paper also treats smooth time dependence and free particles. None implies a degree-independent diameter bound for arbitrary measurable qubit controls. |
| T. Upadhyaya, Y. Hong, T. C. Mooney and A. V. Gorshkov, [Robustness–Run-Time Trade-Off for Quantum State Transfer](https://doi.org/10.1103/15lg-dl56) (2026), [manuscript](https://arxiv.org/abs/2602.22312) | Studies one-site transfer and tolerance of errors in the initial states of intermediate qubits under power-law interactions. |
| S.-J. Ran, [Interface Capacity and Architectural Replenishment Determine Entanglement-Generation Speed in Quantum Networks](https://arxiv.org/abs/2608.19020) (2026), [Appendix E](https://arxiv.org/pdf/2608.19020#page=10) | Bounds entanglement generation with interface constraints. Large entanglement alone does not certify where arbitrary unknown inputs arrive. |
| W. Dür, [Enhancing quantum processor capabilities during idle times](https://arxiv.org/abs/2606.20841), and L. Shou and A. Vikram, [Depth-3 volume-law entanglement in many-body dynamics on graphs](https://arxiv.org/abs/2612.00128) (2026) | The first uses stored entanglement with auxiliary systems. The second studies entanglement in random circuits and optical networks. |

Additional web and scholarly searches included `"Hamiltonian routing" "diameter"`, `"Hamiltonian routing time" diameter quantum lower bound`, `"Hamiltonian quantum routing" graph 2026 "speedup"`, `"qubit permutation" "Hamiltonian routing"` and `"all-to-all Hamiltonians" "ancillas" 2026 "Chao Yin"`. The companion duplicate audit covers recent community submissions. Searches cannot rule out unpublished work or indexing delays.

## Finite benchmark

Robert Raussendorf, [Quantum computation via translation-invariant operations on a chain of qubits](https://doi.org/10.1103/PhysRevA.72.052301), *Phys. Rev. A* **72**, 052301 (2005), [opened manuscript p. 1, Eqs. (1) and (3)](https://arxiv.org/pdf/quant-ph/0505122#page=1), gives the reflection identity “$T^{N+1}=R$”. Here $T$ is one update, unrelated to the routing-time symbol in the proposal. Each update first applies one Hadamard per qubit, then controlled-Z on all neighboring pairs.

A. Bapat, A. M. Childs, A. V. Gorshkov, S. King, E. Schoute and H. Shastri, [Quantum routing with fast reversals](https://doi.org/10.22331/q-2021-08-31-533), *Quantum* **5**, 533 (2021), [manuscript pp. 2–3](https://arxiv.org/pdf/2103.03264#page=2), explain fast path reversals and their routing use. The checker uses the discrete update above. Its cost is $(n+1)/3$, which can differ from the time-independent protocol in their Eq. (2).

Each controlled-Z equals $`\exp[i\pi(-I+Z_u+Z_v-Z_uZ_v)/4]`$. The commuting $ZZ$ interactions all run for $1/3$ at strength $3\pi/4$. One-site corrections are free. Integer Hadamard butterflies omit a common denominator $2^{n(n+1)/2}$ over the full mirror. The test checks every column including its sign, then computes shortest times over synchronous layers of disjoint interval reversals with integer costs in thirds. These are constructive upper bounds on continuous control time. On seven sites the worst library time is $16/3$ and a single whole-path reversal takes $8/3$. Neither number is asserted optimal among arbitrary Hamiltonians.

## AI trajectory

Redacted activity summary for 28 December 2026, UTC+8. This is a record of work performed, with local paths and account details omitted.

- 01:40–01:43 — Read the brief, retrieved the live catalogs, screened measurement and control topics, excluded an existing steering question, and located the published routing question. Checked the APS article against Crossref and OpenAlex.
- 01:43–01:46 — Retrieved the current issue form, searched open and closed GitHub issues, compared neighboring catalog records and inspected the later bottleneck and dense-control results.
- 01:46–01:48 — Checked the published mirror protocol, wrote and ran the Python verifier, and tested a phase error and a repeated edge. Expanded the citation search.
- 01:49 onward — Drafted the issue, cross-checked the four main GitHub searches against the public search API, and assembled the source and duplicate audits.
