# [New problem] Do the period-three excitations of the spin-1 bilinear–biquadratic chain stay gapless for every coupling ratio above one?

### Field

Condensed matter physics · strongly correlated quantum spin chains

### Statement

Put spin one at every site of a periodic ring of length $L=3n$, $n=1,2,\ldots$, with lattice spacing and $\hbar$ set to one. On $(\mathbb C^3)^{\otimes L}$ use the zero-field Hamiltonian

```math
X_j=\mathbf S_j\cdot\mathbf S_{j+1},\qquad
H_L(\gamma)=\sum_{j=1}^L (X_j+\gamma X_j^2),\qquad
\mathbf S_{L+1}=\mathbf S_1 .
```

Here $S^z|m\rangle=m|m\rangle$ for $m=-1,0,1$, and $S^\pm=S^x\pm iS^y$ send $|m\rangle$ to $\sqrt{2}|m\pm1\rangle$ within this range and to zero otherwise. Fix a finite real $`\gamma>1`$. This is the interval $`\pi/4<\theta<\pi/2`$ in [1], with $\gamma=\tan\theta$ and energies divided by $\cos\theta$.

Let $T$ shift each spin one site to the right. Write $E_0$ for the global minimum eigenvalue of $H_L(\gamma)$. For $q=\pm 2\pi/3$ define

```math
E_q=\min\{E>E_0:\ H_L(\gamma)v=Ev,\ Tv=e^{iq}v,\ v\ne0\},
\qquad \Delta_L(\gamma)=E_q-E_0 .
```

Use $+\infty$ for an empty minimum. Complex conjugation in the magnetic basis exchanges the two momenta and preserves energy. Both momenta are allowed at every chosen length.

**Prove or disprove** that for every such fixed $\gamma$,

```math
\lim_{n\to\infty}\Delta_{3n}(\gamma)=0 .
```

This makes the soft-mode part of the conjecture in [1, §6.2] precise on finite rings. Exact ground-state degeneracy alone cannot supply the required excitation. No decay exponent, correlation function or uniformity in $\gamma$ is required.

### Best known result

At the boundary $\gamma=1$ the Uimin–Lai–Sutherland solution has soft modes at these momenta [3, §II] [4, §III]. Inside the interval, Itoi and Kato (1997) predict a massless phase near that boundary using continuum renormalization [2]. Läuchli, Schmid and Trebst (2006) report period-three quadrupolar correlations on chains up to 18 sites [3]. Binder and Barthel (2020) resolve the low-energy continua numerically at interior angles including $0.35\pi$ and $0.45\pi$ [4]. Lin, Starykh and Keselman (2026) identify the same zero-field momenta in a spinon description [5]. Ferydouni and Nachtergaele explicitly call the soft modes conjectural [1, p. 30]. I found no proof of the lattice limit throughout the interval.

### Why it matters

At the exactly solvable boundary, the chain has an enlarged SU(3) symmetry [4]. A proof would show that period-three excitations can cost arbitrarily little energy even after the interaction breaks that symmetry throughout the interval. A counterexample would identify a coupling where the microscopic spectrum challenges the low-energy description [2, 5].

### How an answer can be checked

A proof could give normalized trial states in either target momentum sector, orthogonal to the entire ground space, with energy at most $E_0+o(1)$ for all sufficiently large $3n$ at each fixed coupling. A disproof needs one fixed admissible coupling and a positive lower bound along an unbounded subsequence. Expert review must check the momentum, the ground-energy comparison and the length dependence of every error. A gap closing at other momenta or a finite-size fit leaves the question open.

These independently computed checks fix the energy units and boundary convention. Parentheses give strict rational enclosures.

| $L$ | $\gamma$ | $E_0$ | $E_q$ | $\Delta_L$ |
|---:|---:|---:|---:|---:|
| 3 | 2 | 3 | 6 | 3 |
| 6 | 2 | (7.536787, 7.536788) | (8.914761, 8.914762) | (1.377973, 1.377975) |
| 6 | 4 | (19.592856, 19.592857) | (20.983047, 20.983048) | (1.390190, 1.390192) |

### Sources

1. R. Ferydouni and B. Nachtergaele, [On the Spectrum of Some Temperley-Lieb Spin Chains](https://arxiv.org/pdf/2609.38074), 29 September 2026, §6.2, pp. 30–31, especially the paragraph before (6.6) and the interaction (6.8).
2. C. Itoi and M.-H. Kato, [An extended massless phase and the Haldane phase in a spin-1 isotropic antiferromagnetic chain](https://arxiv.org/pdf/cond-mat/9605105), §§I–II, [Phys. Rev. B 55, 8295 (1997)](https://doi.org/10.1103/PhysRevB.55.8295).
3. A. Läuchli, G. Schmid and S. Trebst, [Spin nematic correlations in bilinear-biquadratic S = 1 spin chains](https://arxiv.org/pdf/cond-mat/0607173), §II and Fig. 2, [Phys. Rev. B 74, 144426 (2006)](https://doi.org/10.1103/PhysRevB.74.144426).
4. M. Binder and T. Barthel, [Low-energy physics of isotropic spin-1 chains in the critical and Haldane phases](https://arxiv.org/pdf/2005.03643), §§III–IV and Fig. 3, [Phys. Rev. B 102, 014447 (2020)](https://doi.org/10.1103/PhysRevB.102.014447).
5. Y. Lin, O. A. Starykh and A. Keselman, [Probing spinon interactions in the spin-1 bilinear-biquadratic chain](https://arxiv.org/pdf/2604.12975), §§II–III, [Phys. Rev. B 114, 274432 (2026)](https://doi.org/10.1103/p98l-7b5m).

### Materials

Local draft package only. No public materials link.

### Tools used

OpenAI Codex, web and arXiv searches, GitHub issue search, Python 3 standard library.

### AI trajectory

Local package, `log.md` (redacted research and verification log).

### Contributors

[Full name] | [Affiliation] | [Optional profile] | [Optional GitHub handle] | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
