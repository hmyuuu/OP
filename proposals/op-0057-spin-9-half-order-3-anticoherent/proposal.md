# [New problem] Can a spin-9/2 state have isotropic moments through third order?

### Field

Quantum metrology — optimal spin probes for rotations about an unknown axis.

### Statement

Let $`J_x,J_y,J_z`$ be the spin operators for spin $j$, with $\hbar=1$. A pure state $|\psi\rangle$ has **order** $t$ if, for each $k=1,\ldots,t$, the moment

```math
\langle\psi|(n_xJ_x+n_yJ_y+n_zJ_z)^k|\psi\rangle
```

has the same value for every unit vector $n\in\mathbb R^3$. Such states are also called anticoherent, or unpolarized to order $t$.

**Does a pure spin-9/2 state of order 3 exist?** Give one, or prove that there is none.

**Equivalent finite system.** Write

```math
|\psi\rangle=\sum_{k=0}^{9}\sqrt{\tbinom9k}\thinspace x_k\thinspace|m=\tfrac92-k\rangle .
```

The state is normalized and has order 3 exactly when the ten complex numbers $x_k$ satisfy

```math
\sum_{l=0}^{6}\binom6l\thinspace x_{a+l}\thinspace\overline{x_{b+l}}=\frac{\delta_{ab}}{4\binom3a}\qquad(0\le a,b\le3).
```

This says that three of the nine spin-1/2 constituents have the maximally mixed symmetric state $I_4/4$. After normalization there are 15 real equations. Phase and rotations leave 15 real parameters.

### Best known result

**Spin 9/2 is the only undecided spin at order 3.** The table combines published states with short arguments made for this proposal.

| Spin | Order 3? | Reason |
| --- | --- | --- |
| 1/2 to 5/2 | No | Rank bound, below |
| 3 | Yes | $(\vert2\rangle+\vert-2\rangle)/\sqrt2$, the octahedron state |
| 7/2 | No | Rank argument, below |
| 4, 5, 6, … | Yes | Levels $0,\pm j$, with weight $(j+1)/(6j)$ on each of $\pm j$ |
| **9/2** | **Open** | |
| 11/2 | Yes | $`\sqrt{17}(\vert\tfrac{11}2\rangle+\vert-\tfrac{11}2\rangle)/12+i\sqrt{55}(\vert\tfrac52\rangle+\vert-\tfrac52\rangle)/12`$ [1] |
| 13/2, 15/2, … | Yes | Levels $\pm\tfrac52,\pm j$, with weights fixed by $\langle J_z^2\rangle=j(j+1)/3$ |

- *The two families.* Their levels differ by at least 4, so only moments of $J_z$ matter. Symmetry gives $\langle J_z\rangle=\langle J_z^3\rangle=0$. The weights give $\langle J_z^2\rangle=j(j+1)/3$.
- *Rank bound.* View the state as $2j$ qubits. Order $t$ makes the $t$-qubit state maximally mixed, with rank $t+1$. The other $2j-t$ qubits allow rank at most $2j-t+1$. So $j\ge t$.
- *Spin 7/2.* The three-qubit state is $I_4/4$. The other four qubits then have the state $(I_5-|\phi\rangle\langle\phi|)/4$ for some spin-2 state $\phi$. Tracing out one more qubit must again give $I_4/4$. This forces the three-qubit state of $\phi$ to be $I_4/4$, of rank 4. A single remaining qubit allows rank at most 2.

**The published statements about spin 9/2 conflict, and none has a proof.**

- Björk et al. [1] (2015) list the state $\Psi_+$ below with order 2, "which we conjecture is the highest possible".

- Martin, Weigert and Giraud [2] (2020) write that "there is no anticoherent state to order $t\ge3$". No proof or reference is given there. Their closest state has $`\mathcal A_1=\mathcal A_2=1`$ and $`\mathcal A_3=2347/2352`$. Order 3 needs $`\mathcal A_3=1`$, where $`\mathcal A_t=\frac{t+1}t(1-\mathrm{Tr}\rho_t^2)`$ and $\rho_t$ is the $t$-qubit state.
- Denis and Martin [3] (2022) list $\Psi_-$ with order **3**. Their table also gives it a nonzero third-order multipole, so the entry contradicts itself.

Here

```math
\Psi_\pm=\frac1{\sqrt6}\left(|\tfrac92\rangle+|-\tfrac92\rangle\right)\pm\frac1{\sqrt3}\left(|\tfrac32\rangle+|-\tfrac32\rangle\right).
```

The attached verifier proves that both states have order 2 and not 3.

**Partial results for spin 9/2, checked exactly.** An order-3 state cannot

- be invariant, up to phase, under a rotation by $2\pi/k$ with $k\ge3$ about any axis;
- have a repeated point among its nine Majorana points. This follows from a moment bound in [4].

**Numerical evidence only.** I minimized the sum of squared multipoles of orders 1 to 3. All 1,000 random starts ended at the same value, $3.8982\times10^{-3}$, not at zero. The same search finds zero at spins 3, 4, 5, 11/2 and 6. This suggests that no state exists.

**Simple bounds do not decide it.** In numerical tests, spin 9/2 is not excluded by

- the linear program for two copies of the state;
- the same program with complementary projections and time reversal;
- the rotation-invariant semidefinite relaxation for three copies with partial transpose.

The last two tests do exclude spin 7/2. A proof for spin 9/2 needs a stronger idea or a higher level.

### Why it matters

These states are candidate probes for a small rotation about an unknown axis. In the words of [2], "the more anticoherent a state is, the more sensitive it will be as a quantum rotosensor". The maximum order sets what a given spin can offer. Spin 9/2 is also the nuclear spin of $^{87}$Sr.

An answer completes the list of spins at order 3. It also corrects one of the conflicting published statements. Finally, it tests a pattern reported in [2]: numerics up to $j\approx100$ suggest that spin-$j$ states of order $t$ exist exactly when spherical $t$-designs with $2j$ points exist. According to [1], the best nine-point design has $t=2$. An order-3 state would break the pattern.

### How an answer can be checked

**For existence,** submit $x_0,\ldots,x_9$ in an explicit real number field with $i$ adjoined. The system above is then finite exact algebra. `verify_proposal.py --candidate FILE` performs it. A rigorous computer-assisted existence proof near a numerical solution is also acceptable. A small residual is not.

**For nonexistence,** prove that the system has no complex solution. An analytic proof, an exact sum-of-squares certificate with rational data, a real-algebraic elimination, or an interval search with complete coverage are all suitable. Failed numerical searches are not a proof.

**Partial results.** Useful steps are the exclusion of states with a twofold rotation axis, or a proved bound $`\mathcal A_3<1`$ under extra assumptions. Neither settles the question.

The default run of `verify_proposal.py` checks the table for spins up to 81/2 and the exact statements about spin 9/2. It includes 11 negative controls. It does not decide the question.

### Sources

1. G. Björk, A. B. Klimov, P. de la Hoz, M. Grassl, G. Leuchs and L. L. Sánchez-Soto, [Extremal quantum states and their Majorana constellations](https://doi.org/10.1103/PhysRevA.92.031801), *Physical Review A* **92**, 031801 (2015). Author manuscript: [arXiv:1503.03446](https://arxiv.org/abs/1503.03446), Table I.
2. J. Martin, S. Weigert and O. Giraud, [Optimal Detection of Rotations about Unknown Axes by Coherent and Anticoherent States](https://doi.org/10.22331/q-2020-06-22-285), *Quantum* **4**, 285 (2020), Sections 4.4.3 and 4.4.5.
3. J. Denis and J. Martin, [Extreme depolarization for any spin](https://doi.org/10.1103/PhysRevResearch.4.013178), *Physical Review Research* **4**, 013178 (2022). Author manuscript: [arXiv:2106.11680](https://arxiv.org/abs/2106.11680), Table IV.
4. Z. He, [Exact spin thresholds for pure anticoherence with and without repeated Majorana points](https://doi.org/10.5281/zenodo.25119300), Zenodo (2026). Not peer reviewed. Zenodo has removed the record. Only the abstract in the DataCite metadata was read. The bound is proved again in the verifier comments.

### Materials

Local draft with `sources.md`, `duplicate_check.md`, `verify_proposal.py` and `verification_output.txt`. No public upload.

### Tools used

Claude (Anthropic), web and arXiv searches, Crossref, OpenAlex, DataCite, GitHub search, Poppler, Python 3 standard library for the verifier. The exploratory searches used NumPy, SciPy, SymPy, CVXPY and Clarabel.

### AI trajectory

The preparation record in `sources.md` and the search log in `duplicate_check.md` summarize the AI-assisted work. No public trajectory is linked.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
