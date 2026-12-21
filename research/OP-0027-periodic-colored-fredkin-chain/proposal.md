# [New problem] Which local-move classes support ground states on a periodic colored Fredkin chain?

### Field

Condensed matter physics, strongly correlated quantum spin chains and frustration-free Hamiltonians.

### Statement

Find a complete combinatorial label for the connected components of the periodic colored Fredkin chain, with a rule telling which labels support a zero-energy state. The quantitative target is the exact ground-state degeneracy $D_s(N)$ for every integer $s\ge 2$ and $N\ge 3$.

There are $N$ **numbered** sites on a ring, with local orthonormal basis $`u_a,d_a`$ for $1\le a\le s$. A vertex of the move graph is any length- $N$ word in these $2s$ letters. Write $`P_a=u_a d_a`$ for a same-color peak. The only edges are the following reversible replacements on consecutive sites, with indices taken modulo $N$.

```math
P_a x \longleftrightarrow x P_a,\qquad
P_a \longleftrightarrow P_b \quad (a\ne b).
```

Here $x$ is any one letter, of any color. Mark a word if it contains a neighboring $`u_a d_b`$ with $a\ne b$, including across the last bond. Keep marked words in the graph. Translation of the entire ring is a symmetry. Two translates count as connected only if the moves connect them.

For precision, each replacement $v\leftrightarrow w$ contributes the local projector $(|v\rangle-|w\rangle)(\langle v|-\langle w|)/2$, and each mismatched pair contributes the projector onto $`|u_a d_b\rangle`$. Sum these terms over the ring, with identity on spectator sites and no boundary fields. This uses the matched-peak rule of [Movassagh, Eq. (8) and accompanying definitions](https://arxiv.org/pdf/1609.09160v2#page=16).

Each term is positive semidefinite. A state has zero energy exactly when its amplitudes agree along every edge and vanish at every mark. Thus each component free of marks contributes one independent equal-amplitude ground state. All-up words are examples of isolated, unmarked vertices. In particular,

```math
D_s(N)=\#\{C\text{ a connected component}\mid C\text{ contains no marked word}\}.
```

Give a label computable from a word without enumerating its orbit, prove that labels agree **if and only if** the words are connected, and count the surviving labels by a formula or recurrence. The classification must include frozen words and components containing marks. A search through all $(2s)^N$ words at each size supplies a finite test only.

### Best known result

For one color, the Salberger–Korepin result as stated in [Pronko, Theorem 1 and footnote 1, p. 5 (2025)](https://arxiv.org/pdf/2507.18291v2#page=5) gives $N+1$ ground states for odd $N$ and $N+2$ for even $N$. The extra even-length state occurs at equal up and down counts. [Movassagh (2018)](https://doi.org/10.4310/AMSA.2018.v3.n2.a5) treats colored moves with open boundaries. [Srinivasan, Kundu and Balram (11 December 2026), Sec. IV, p. 13](https://arxiv.org/pdf/2612.18751v1#page=13) explicitly leave the connected classes of the periodic colored Fredkin chain open after solving the related Motzkin counting problem.

### Why it matters

The label would say exactly which product states the local dynamics can connect and how much of that fragmentation survives the energy penalties. The [periodic Motzkin result](https://arxiv.org/pdf/2612.18751v1#page=13) uses a mobile flat step, absent here. Even the [uncolored Fredkin ring](https://arxiv.org/pdf/2507.18291v2#page=5) distinguishes two balanced classes.

### How an answer can be checked

An expert should check invariance of the label under each move, a constructive connection or equivalent proof of completeness for equal labels, and the mark criterion and counting argument for arbitrary $s,N$. A program can independently form the move graph, compare partitions up to label renaming and propagate marks across entire components.

For example, $`u_1u_1d_1d_2`$ has no local mismatch but can move to $`u_1d_1u_1d_2`$, which has one. At $N=4$, the two translates $`P_1P_1`$ and $`d_1u_1d_1u_1`$ lie in distinct surviving classes. The following exact finite counts were computed for this proposal.

| Colors | Sites | Components | Zero modes |
|---:|---:|---:|---:|
| 2 | 3 | 44 | 20 |
| 2 | 4 | 150 | 42 |
| 2 | 5 | 484 | 76 |
| 2 | 6 | 1672 | 158 |
| 2 | 7 | 5524 | 284 |
| 2 | 8 | 19088 | 590 |
| 3 | 3 | 168 | 60 |
| 3 | 4 | 914 | 182 |
| 3 | 5 | 4870 | 514 |
| 3 | 6 | 26678 | 1568 |

### Sources

- Adishree Srinivasan, Ritajit Kundu and Ajit C. Balram, [*MacMahon necklaces meet Motzkin spin chains*](https://arxiv.org/abs/2612.18751v1), 2026. [Sec. IV, p. 13, left column](https://arxiv.org/pdf/2612.18751v1#page=13) poses the question.
- Ramis Movassagh, [*The gap of Fredkin quantum spin chain is polynomially small*](https://doi.org/10.4310/AMSA.2018.v3.n2.a5), 2018. [Fig. 3](https://arxiv.org/pdf/1609.09160v2#page=6) and [p. 16](https://arxiv.org/pdf/1609.09160v2#page=16) specify the local rules.
- Olof Salberger and Vladimir Korepin, [*Fredkin Spin Chain*](https://arxiv.org/abs/1605.03842v1), 2016. [§2.4.1](https://arxiv.org/pdf/1605.03842v1#page=11) treats the uncolored ring.
- Andrei G. Pronko, [*Symmetries of the periodic Fredkin chain*](https://doi.org/10.1088/1751-8121/ae1644), 2025. [Theorem 1 and footnote 1](https://arxiv.org/pdf/2507.18291v2#page=5) give the corrected counts.

### Materials

Local verification package only. No public link.

### Tools used

OpenAI Codex, arXiv and web search, GitHub read-only search and API, Poppler and Python 3 standard library.

### AI trajectory

[Redacted local work log](log.md)

### Contributors

[Full name] | [Affiliation] | [Optional profile] | [Optional GitHub handle] | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
