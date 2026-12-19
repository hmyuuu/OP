# [New problem] Does a single flat step set the global gap of every sufficiently long periodic colored Motzkin chain?

### Field

Condensed matter physics · strongly correlated quantum spin chains · spectral gaps

### Statement

For integers $s\ge 2$ and $N\ge 3$, put a spin with orthonormal basis $`f,u_1,\ldots,u_s,d_1,\ldots,d_s`$ at each site of an $N$-site ring. Here $f$ is a flat step, and $`u_c,d_c`$ are up and down steps of color $c$. Use the full tensor product $(\mathbb C^{2s+1})^{\otimes N}$.

For two distinct two-site words $a,b$, write

```math
P(a,b)=\frac{1}{2}(|a\rangle-|b\rangle)(\langle a|-\langle b|).
```

Define the oriented bond interaction and the periodic Hamiltonian by

```math
h_s=\sum_{c=1}^s\big[P(fu_c,u_c f)+P(fd_c,d_c f)+P(ff,u_c d_c)\big]
+\sum_{\substack{1\le c,r\le s\\c\ne r}}|u_c d_r\rangle\langle u_c d_r|,
```

```math
H_{N,s}=\sum_{j=1}^N(h_s)_{j,j+1},\qquad N+1\equiv 1.
```

The last bond is ordered from site $N$ to site $1$. The pair terms act on an up step followed by a down step. Every term is positive semidefinite and annihilates the all- $u_1$ state, so the ground energy is zero. Define $\Delta_s(N)$ as the **smallest strictly positive eigenvalue** across the entire Hilbert space, including sectors with no ground state.

**Prove or disprove the following eventual equality**, with all quantifiers over integers.

```math
\forall s\ge 2\quad\exists N_0(s)\ge 3\quad\forall N\ge N_0(s)
\qquad
\Delta_s(N)=g_N,\qquad
g_N=1-\cos\!\left(\frac{2\pi}{N(N-1)}\right).
```

Ties are allowed. The threshold may depend on $s$. Matching just the leading asymptotic coefficient would leave the question open.

### Best known result

[Srinivasan, Kundu and Balram, 11 December 2026, Sec. III.G.1, Eqs. (38)–(41)](https://arxiv.org/pdf/2612.18751v1#page=11) give $`\Delta_s(N)\le g_N`$ for every $s\ge2$ and $N\ge3$. Take one $f$ and $N-1$ up steps, of which exactly one has color 2 and the rest color 1. Only the two swaps next to $f$ act. After $N$ clockwise swaps the flat step is back and the color list has rotated once. Its period is $N-1$, giving a cycle of $M=N(N-1)$ configurations. On that cycle $H$ has diagonal 1 and neighboring entries $-1/2$. Its first positive Fourier energy is $g_N\sim 2\pi^2/N^4$.

The authors’ [finite-size spectra, Fig. 4](https://arxiv.org/pdf/2612.18751v1#page=10) show the crossover at $N=6$ for $s=2$ and $N=8$ for $s=3$. They [explicitly leave the comparison with all other excitations unproved in Sec. IV, p. 13](https://arxiv.org/pdf/2612.18751v1#page=13). The accompanying small-ring checks certify $`\Delta_2(5)<g_5`$ and $`\Delta_2(6)=g_6`$.

### Why it matters

With a color sequence of full period, the flat step must circle the ring repeatedly before the colors return to their initial positions. This produces a low energy of order $N^{-4}$ from ordinary nearest-neighbor hopping. The question is whether the interacting sectors, where neighboring flat steps can turn into colored pairs, support an even lower excitation. [Sec. III.G and Fig. 5](https://arxiv.org/pdf/2612.18751v1#page=11)

### How an answer can be checked

Write $H=H_{N,s}$. Since $H$ is positive semidefinite and $g_N$ is an eigenvalue, equality is equivalent to

```math
H^2-g_N H\succeq 0.
```

Indeed, the polynomial takes the value $E(E-g_N)$ on an energy- $E$ state. This test automatically handles the degenerate kernel.

* A proof must establish the inequality for all sufficiently large $N$ at each fixed $s\ge2$. A decomposition into invariant blocks must cover every block, including those with a mismatched-color penalty.
* A disproof can fix one $s\ge2$ and exhibit an unbounded sequence of lengths with vectors $v_N$ satisfying $`\|Hv_N\|^2<g_N\langle v_N,Hv_N\rangle`$. A proof that such vectors exist also suffices. Finitely many exceptional sizes are compatible with the conjecture.

For fixed sizes, a checker can construct $2H$ with integers and evaluate witnesses using exact algebraic arithmetic for the cosine or certified bounds. Expert or formal review must verify the argument over unbounded lengths.

### Sources

Adishree Srinivasan, Ritajit Kundu and Ajit C. Balram, [*MacMahon necklaces meet Motzkin spin chains*](https://arxiv.org/abs/2612.18751v1), arXiv:2612.18751v1, 11 December 2026. See [pp. 2–4, Eqs. (5)–(8), (10), (13)](https://arxiv.org/pdf/2612.18751v1#page=2) for the model and [p. 13, Sec. IV](https://arxiv.org/pdf/2612.18751v1#page=13) for the open question.

### Materials

Local review package with a standalone Python checker and its recorded output. No public materials link has been created.

### Tools used

OpenAI Codex, web and GitHub searches, Python 3 standard library.

### AI trajectory

The local package includes a redacted work log at `log.md` covering the searches, rejected candidate, derivation checks and verification runs.

### Contributors

[Full name] | [Affiliation] | | | proposer

### Confirmation

- [ ] I confirm the statement is in my own words or quotations are marked and attributed, and every source is real.
- [ ] I agree to CC BY 4.0 publication and the linked-materials archiving and licensing terms in the Physics Commons form.

### Credit consent

- [ ] All listed contributors agree to authorship credit according to contribution on OpenRSI-Physics follow-up papers.
- [ ] The website may display contributors' names and affiliations.
