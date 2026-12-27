# [New problem] Do singlet-like probes maximize quantum Fisher information over PPT states?

### Field

Quantum Estimation and Quantum Metrology — single-parameter phase estimation with bipartite probes.

### Statement

Alice and Bob each have a sensing qubit and a local ancilla of dimension $d$. For every integer $d\ge 2$, use the bipartition $AA':BB'$ with $A,B$ the qubits and $A',B'$ the ancillas. Write basis vectors in the order $|a b i j\rangle$ for $A,B,A',B'$. The allowed probes are all density matrices $\rho$ satisfying

```math
\rho\succeq0,\qquad \mathrm{Tr}\,\rho=1,\qquad \rho^{T_{BB'}}\succeq0.
```

The last inequality requires a positive partial transpose (PPT). The map $T_{BB'}$ transposes both of Bob's registers in the displayed basis. Encode one common phase by $\rho_\theta=e^{-i\theta H}\rho e^{i\theta H}$, where

```math
H=(Z\otimes I_2+I_2\otimes Z)\otimes I_{d^2},
\qquad Z=\mathrm{diag}(1,-1).
```

Allow arbitrary joint readout. For $`\rho=\sum_r\lambda_r|r\rangle\langle r|`$, define the quantum Fisher information by the ordered sum

```math
F_Q(\rho,H)=2\sum_{r,s:\,\lambda_r+\lambda_s>0}
\frac{(\lambda_r-\lambda_s)^2}{\lambda_r+\lambda_s}
|\langle r|H|s\rangle|^2.
```

**Prove or disprove Conjecture 1 of Pál et al. [1].** Does every allowed probe satisfy

```math
F_Q(\rho,H)\ \le\ B_d=\frac{16\sqrt d}{1+\sqrt d}\,?
```

The generator is fixed. The probe may be complex, rank deficient, and different from its partial transpose. One strict violation at any finite $d$ refutes the conjecture.

### Best known result

In 2021, Pál et al. [1] constructed probes attaining $B_d$ for every $d$. Here is their first family. Set $p=\sqrt d/(1+\sqrt d)$ and $U_{ij}=e^{2\pi \mathrm{i}ij/d}/\sqrt d$, with all ancilla indices running from $0$ to $d-1$. Define

```math
|v_{ij}\rangle=\frac{|00ij\rangle+\sqrt d\,\overline{U_{ij}}|11ji\rangle}{\sqrt2},
\qquad
|w_i\rangle=\frac{|01ii\rangle+\sum_j\overline{U_{ij}}|10jj\rangle}{\sqrt2}.
```

Then $`\rho_*=(p/d^2)\sum_{ij}|v_{ij}\rangle\langle v_{ij}|+((1-p)/d)\sum_i|w_i\rangle\langle w_i|`$. Partial transpose exchanges the two groups of off-diagonal terms with equal coefficients. The generator annihilates each $w_i$ and maps each $v_{ij}$ to twice a unit vector in the kernel, giving $F_Q=16p$.

Separable probes attain at most $8$, and the unrestricted maximum is $16$ [1]. One can also exclude $16$ for PPT probes at finite $d$. Equality in $`F_Q\le4\mathrm{Var}_\rho(H)\le16`$ would force support on qubit sectors $00,11$. The $00,11$ coherence would move under partial transpose into the $01,10$ block with zero diagonal, so positivity forces that coherence to vanish. The resulting state commutes with $H$ and has zero information.

The numerical searches of Tóth and Vértesi [2] agree with $B_d$ at local dimensions $4,6,8,10,12$. In 2026, Lukács et al. [3] described this agreement as evidence for global optimality. The missing step is the dimension-dependent upper bound over **all** PPT probes.

### Why it matters

A positive partial transpose precludes distilling a pure entangled pair by local operations and classical communication, yet these probes approach the pair's phase sensitivity as the local ancillas grow [1,4]. The conjecture would fix the exact information deficit at $16/(1+\sqrt d)$ and quantify the cost of finite ancilla dimension.

### How an answer can be checked

For a proof, establish the inequality uniformly in $d$, including states with zero eigenvalues. Any reduction to a symmetric family needs justification because averaging can decrease quantum Fisher information. The matching construction above already supplies sharpness.

For a refutation, submit $d$, a density matrix and certificates of both positive semidefinite constraints. A Hermitian witness $X$ can certify a violation without diagonalizing $\rho$. With $\dot\rho=-i[H,\rho]$, it suffices to verify

```math
2\mathrm{Tr}(\dot\rho X)-\mathrm{Tr}(\rho X^2)>B_d.
```

Indeed, if a Hermitian $L$ satisfies $(\rho L+L\rho)/2=\dot\rho$, the left side equals $F_Q-\mathrm{Tr}(\rho(X-L)^2)$. Exact factorizations or rigorous error bounds must establish feasibility and the strict inequality. Finite searches alone cannot certify the universal claim.

### Sources

1. K. F. Pál, G. Tóth, E. Bene and T. Vértesi, [Bound entangled singlet-like states for quantum metrology](https://doi.org/10.1103/PhysRevResearch.3.023101), *Phys. Rev. Research* **3**, 023101 (2021), Conjecture 1, Eqs. (1)–(3), Secs. IV and VII B. [Published PDF, p. 2](https://www.gtoth.eu/Publications/PRR21.pdf#page=2).
2. G. Tóth and T. Vértesi, [Quantum States with a Positive Partial Transpose are Useful for Metrology](https://doi.org/10.1103/PhysRevLett.120.020506), *Phys. Rev. Lett.* **120**, 020506 (2018), Eq. (4) and Table II.
3. Á. Lukács, R. Trényi, T. Vértesi and G. Tóth, [Iterative optimization in quantum metrology and entanglement theory using semidefinite programming](https://doi.org/10.1088/2058-9565/ae24a6), *Quantum Sci. Technol.* **11**, 015042 (2026), [Appendix D, p. 17 of the author version](https://arxiv.org/pdf/2206.02820v5#page=17).
4. B. C. Hiesmayr, C. Popp and T. C. Sutter, [Bipartite bound entanglement](https://doi.org/10.1142/S0219749925300037), *Int. J. Quantum Inf.* **23**, 2530003 (2025), [Sec. 5.5, Eq. (86) in the author version](https://arxiv.org/pdf/2406.13491#page=38).

### Materials

The accompanying files `verify_proposal.py` and `verification_output.txt` give exact benchmarks. Run `python3 verify_proposal.py` with Python 3.8 or later. The source and duplicate checks are in `sources.md` and `duplicate_check.md`.

### Tools used

OpenAI Codex, web and GitHub searches, citation indexes and Python 3 standard-library arithmetic.

### AI trajectory

See `sources.md` under “Preparation record” and the search log in `duplicate_check.md`.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
