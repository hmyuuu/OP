# [New problem] Can tilted spins beat up/down spins for sending a direction without entanglement?

### Field

Quantum estimation and quantum metrology — direction estimation and reference-frame transmission with unentangled probes ("quantum orienteering").

### Statement

Alice holds $N$ spin-1/2 particles in a fixed pure product state

$$|\psi\rangle=|s_1\rangle\otimes|s_2\rangle\otimes\cdots\otimes|s_N\rangle ,$$

where $s_i\in S^2$ is the Bloch vector of spin $i$. The vectors $s_i$ are free. They need not lie along one axis.

A rotation $R$ is drawn from the Haar measure on $SO(3)$. Alice rotates all spins together and sends $U(R)^{\otimes N}|\psi\rangle$. The direction to be communicated is $n=R\hat z$. Bob does not know $R$. He makes any joint measurement (POVM) on the $N$ spins and announces a unit vector $g$. The score is the mean fidelity

$$F(\psi)=\max_{\rm POVM}\ \mathbb E\left[\frac{1+n\cdot g}{2}\right].$$

Let $F_{\rm prod}(N)=\max F(\psi)$ over all product states. Let $F_A(N)$ be the score of the balanced word, with $\lceil N/2\rceil$ spins up and $\lfloor N/2\rfloor$ spins down along $\hat z$.

**Question.** Is $F_{\rm prod}(N)=F_A(N)$ for every $N\ge 3$?

An answer is one of the following:

- a proof for every $N\ge3$;
- one $N\ge 3$ and one product state with $F(\psi)>F_A(N)$.

The first unsettled case is $N=3$, where the question is whether $F_{\rm prod}(3)=38/45$. A proof for one fixed $N\ge3$ is a partial result.

### Best known result

**Published.** Bagan, Baig and Muñoz-Tapia (Phys. Rev. A 64, 022305, 2001) ask which product states are best for this task. They require the signal to be an eigenstate of $n\cdot S$. Their product states are therefore up/down words along $n$. Among words, the smallest $|m|$ is best, where $m$ is the eigenvalue. With $J=N/2$, and $m=0$ (even $N$) or $m=1/2$ (odd $N$),

$$F_A(N)=\frac12+\frac12\left[\sum_{j=m}^{J}\frac{m^2}{j(j+1)}a_j^2+2\sum_{j=m+1}^{J}\frac{j^2-m^2}{j\sqrt{4j^2-1}}\,a_ja_{j-1}\right],\qquad a_j^2=\frac{2j+1}{J+1+j}\,\frac{(J-m)!\,(J+m)!}{(J-j)!\,(J+j)!},$$

where the $j=0$ term of the first sum is zero. If entanglement is allowed, the optimum over eigenstates of $n\cdot S$ is $F_O(N)=(1+x_N)/2$. Here $x_N$ is the largest zero of the Legendre polynomial $P_{N/2+1}$ (even $N$) or the Jacobi polynomial $P^{(0,1)}_{(N+1)/2}$ (odd $N$) (Phys. Rev. A 63, 052309, 2001).

| $N$ | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|
| $F_A$ | 0.788675 | 0.844444 | 0.884773 | 0.906893 | 0.923549 | 0.934157 |
| $F_O$ | 0.788675 | 0.844949 | 0.887298 | 0.911412 | 0.930568 | 0.942896 |

So $F_A(N)\le F_{\rm prod}(N)\le F_O(N)$. The case $N=2$ is settled because the two ends agree. For $N=3$ the open window is $38/45\le F_{\rm prod}(3)\le(6+\sqrt6)/10$, of width $5.05\times10^{-4}$.

**New bounds with proofs in `sources.md`.**

1. If at most one spin is off the $\hat z$ axis, then $F(\psi)\le F_A(N)$. A counterexample needs at least two tilted spins.
2. Every product state obeys an explicit ceiling, and $\lim_{N\to\infty}N\,(1-F_{\rm prod}(N))=1/2$. Tilting therefore cannot improve the leading term of $F_A(N)=1-1/(2N)+\cdots$. The open part is the exact value at finite $N$.
3. The simplest proof idea fails. Suppose Bob is also told the value of $S_z$ in Alice's frame. For a tilted three-spin state with exact rational Bloch vectors, his score is then at least $0.844874>38/45$. The true score of that state is below $0.78783$. A proof must use the missing coherence between different $S_z$ values.

**Numerical evidence, not a proof.** An alternating search over the measurement and the product state was run for $N=3,\ldots,8$ with 1158, 575, 306, 131, 52 and 14 random starts. The best value equalled $F_A(N)$ to $10^{-8}$ in every case. No start exceeded it.

**Why the usual symmetry argument does not settle it.** For unrestricted signals one may assume an eigenstate of $S_z$ without loss of generality (see Rev. Mod. Phys. 79, 555, 2007). Averaging a state over rotations about $\hat z$ keeps its score and gives a mixture of its $S_z$ components, so the best component is at least as good. For a product state with two or more tilted spins, those components are in general entangled. The argument then leaves the set of product states.

I found no source that states or settles the question for tilted spins. The published optimality claim covers words only.

### Why it matters

Product states are the signals that a laboratory can prepare most easily, which is the stated reason for the 2001 study. Orienteering with parallel and antiparallel pairs has been demonstrated with photons (Phys. Rev. Lett. 124, 060502, 2020), and antiparallel signals are still being analysed (Phys. Rev. A 114, 022466, 2026). An answer would give the exact advantage of entangled signals over all unentangled ones, not only over up/down words.

### How an answer can be checked

**Counterexample.** Submit a JSON file with the exact rational unit Bloch vectors of all spins:

`{"N": 3, "bloch": [["52/677","0","675/677"], ["1","0","0"], ["52/677","0","-675/677"]]}`

This example has the right format, and the checker rejects it because its score is too low. Run `python3 -I -B verify_proposal.py candidate.json`. The program builds a feasible measurement and a feasible dual matrix, so it encloses $F(\psi)$ from both sides. It accepts only if the lower end exceeds $F_A(N)+10^{-8}$. It covers $3\le N\le7$ and takes about 90 s at $N=7$. The arithmetic is double precision with residuals charged to the bound; an accepted candidate should then be confirmed in interval or exact arithmetic. For larger $N$, submit the measurement seed as well.

Rational unit vectors are dense on the sphere and $F$ is continuous. Any strict counterexample can therefore be put in this format.

**Proof.** By Lemma 1 in `sources.md`, the claim is a finite statement for each $N$. For every product state there must be Hermitian matrices $Y_j$ with

$$\bigoplus_j \mathbf 1_{2j+1}\otimes Y_j\ \ge\ B(\psi),\qquad \sum_j(2j+1)\,{\rm Tr}\,Y_j\ \le\ 2F_A(N)-1 .$$

For fixed $N$, a sum-of-squares certificate or a certified branch-and-bound over the Bloch vectors can be checked by a program. A proof for all $N$ needs expert review or a Lean proof.

### Sources

All were opened. The arXiv versions were read, except for Jeffrey et al., which was read in the published version.

- E. Bagan, M. Baig, R. Muñoz-Tapia, *Communication of spin directions with product states and finite measurements*, Phys. Rev. A **64**, 022305 (2001), https://doi.org/10.1103/PhysRevA.64.022305 (arXiv:quant-ph/0012045). Poses the question of the best product states and answers it for words.
- E. Bagan, M. Baig, A. Brey, R. Muñoz-Tapia, R. Tarrach, *Optimal encoding and decoding of a spin direction*, Phys. Rev. A **63**, 052309 (2001), https://doi.org/10.1103/PhysRevA.63.052309 (arXiv:quant-ph/0012006). Gives the entangled optimum.
- N. Gisin, S. Popescu, *Spin flips and quantum information for antiparallel spins*, Phys. Rev. Lett. **83**, 432 (1999), https://doi.org/10.1103/PhysRevLett.83.432 (arXiv:quant-ph/9901072). The $N=2$ effect.
- A. Peres, P. F. Scudo, *Entangled quantum states as direction indicators*, Phys. Rev. Lett. **86**, 4160 (2001), https://doi.org/10.1103/PhysRevLett.86.4160 (arXiv:quant-ph/0010085).
- E. R. Jeffrey, J. B. Altepeter, M. Colci, P. G. Kwiat, *Optical implementation of quantum orienteering*, Phys. Rev. Lett. **96**, 150503 (2006), https://doi.org/10.1103/PhysRevLett.96.150503.
- J.-F. Tang et al., *Experimental optimal orienteering via parallel and antiparallel spins*, Phys. Rev. Lett. **124**, 060502 (2020), https://doi.org/10.1103/PhysRevLett.124.060502 (arXiv:2002.07364).
- S. D. Bartlett, T. Rudolph, R. W. Spekkens, *Reference frames, superselection rules, and quantum information*, Rev. Mod. Phys. **79**, 555 (2007), https://doi.org/10.1103/RevModPhys.79.555 (arXiv:quant-ph/0610030). Review; relevant passages read. It cites the 2001 product-state paper for this task.
- M. F. Sacchi, *Full-state information-disturbance tradeoff for direction estimation with antiparallel spin-coherent pairs*, Phys. Rev. A **114**, 022466 (2026), https://doi.org/10.1103/bgxx-s3qj (arXiv:2606.18040). Recent work on antiparallel signals; it treats two spins of size $j$, not tilted products.

### Materials

`sources.md` (proofs and literature audit), `verify_proposal.py` (Python 3 standard library), `verification_output.txt` (54 checks), `duplicate_check.md`. No public link exists yet.

### Tools used

Claude Code (Claude Opus 5.6) for the literature search, derivations, numerical search and verifier. NumPy was used for the search only.

### AI trajectory

Not yet exported. The local Claude Code session is available for a redacted pc-trace/1 export.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
